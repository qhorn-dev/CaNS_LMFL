#!/usr/bin/env python3
"""Full CPU solver regression: baseline, decomposition, restart and inlet replay.
CANS_IBM_EXE must name the built src_ibm solver. CANS_BASELINE_EXE optionally
names a solver built from unchanged src, enabling a bitwise IBM-off check.
"""
from pathlib import Path
import os
import re
import shutil
import struct
import subprocess
import tempfile
import numpy as np
from netCDF4 import Dataset

SRC=Path(__file__).resolve().parents[1]
EXE=Path(os.environ['CANS_IBM_EXE']).resolve()
BASELINE=os.environ.get('CANS_BASELINE_EXE')
BASE=(SRC/'input_cube.nml').read_text()
GRID=(64,48,32)
ENV=dict(os.environ,OMP_NUM_THREADS='1',OMPI_MCA_rmaps_base_oversubscribe='1')

def deck(step=8,dims='2,2',pencil=1,ibm=True,restart=False):
    s=BASE.replace('nstep = 2000',f'nstep = {step}').replace('icheck = 20, iout0d = 20','icheck = 1, iout0d = 0')
    s=s.replace('iout3d = 100, isave = 500','iout3d = 0, isave = 4')
    s=s.replace('dims(1:2) = 0,0, ipencil_axis = 1',f'dims(1:2) = {dims}, ipencil_axis = {pencil}')
    if not ibm:s=s.replace('is_ibm = T','is_ibm = F')
    if restart:s=s.replace('restart = F','restart = T')
    return s

def run(case,text,ranks=4,exe=EXE):
    (case/'data').mkdir(parents=True,exist_ok=True)
    (case/'input.nml').write_text(text)
    r=subprocess.run(['mpiexec','-n',str(ranks),str(exe)],cwd=case,env=ENV,capture_output=True,text=True,timeout=90)
    (case/'run.log').write_text(r.stdout+r.stderr)
    assert r.returncode==0 and '*** Fim ***' in r.stdout,r.stdout+r.stderr
    values=re.findall(r'Velocity divergence norms:.*?Maximum =\s*([^\s]+)',r.stdout)
    assert values and max(float(v) for v in values)<1.e-10,r.stdout
    raw=(case/'data/fld.bin').read_bytes()
    count=int(np.prod(GRID))
    assert len(raw)==4*count*8+16
    fields=np.frombuffer(raw[:-16],dtype='=f8').reshape((4,*GRID[::-1]))
    assert np.isfinite(fields).all()
    if 'is_ibm = T' in text:
        diagnostic=np.loadtxt(case/'data/ibm_velocity.out',ndmin=2)
        assert np.isfinite(diagnostic).all()
        assert diagnostic[-1,2]<.3 and diagnostic[-1,3]<.4,diagnostic
        assert (case/'data/ibm_box.vtk').exists()
    return raw,fields.copy()

with tempfile.TemporaryDirectory(prefix='cans-ibm-solver-') as tmp:
    root=Path(tmp)
    reference,_=run(root/'one',deck(dims='1,1'),ranks=1)
    target=np.frombuffer(reference[:-16],dtype='=f8')
    for name,dims,pencil in [('y','4,1',1),('yz','2,2',1),('xz','2,2',2)]:
        raw,_=run(root/name,deck(dims=dims,pencil=pencil))
        np.testing.assert_allclose(np.frombuffer(raw[:-16],dtype='=f8'),target,atol=2.e-11,rtol=2.e-11)
    print('PASS full solver with box across MPI partitions, both pencil axes and strict divergence checks',flush=True)
    half=root/'restart';run(half,deck(step=4))
    raw,_=run(half,deck(restart=True))
    np.testing.assert_allclose(np.frombuffer(raw[:-16],dtype='=f8'),target,atol=2.e-11,rtol=2.e-11)
    assert struct.unpack('=2d',raw[-16:])==(8*.002,8.)
    print('PASS grouped checkpoint restart with rebuilt IBM geometry',flush=True)
    if BASELINE:
        original,_=run(root/'original',deck(ibm=False),exe=Path(BASELINE).resolve())
        disabled,_=run(root/'disabled',deck(ibm=False))
        assert original==disabled,'IBM-off fields must be bitwise identical to src'
        assert original!=reference,'box must change the solution'
        print('PASS IBM disabled is bitwise identical to original src; enabled box changes flow',flush=True)
    inlet=root/'inlet';inlet.mkdir()
    with Dataset(inlet/'planes.nc','w') as ds:
        for name,length in [('time',2),('y',48),('z',32)]:ds.createDimension(name,length)
        ds.createVariable('time','f8',('time',))[:]=[0.,1.]
        z=(np.arange(32)+.5)/32
        for c in 'uvw':
            v=ds.createVariable(c,'f4',('time','z','y'))
            v[:]=np.broadcast_to((6*z*(1-z))[:,None],(2,32,48)) if c=='u' else 0.
    s=deck().replace("inivel = 'poi'","inivel = 'inl'")
    for c in (1,2,3):
        s=s.replace(f"cbcvel(0:1,1:3,{c}) = 'P','P'",f"cbcvel(0:1,1:3,{c}) = "+("'I','A'" if c==1 else "'D','N'"))
    s=s.replace("cbcpre(0:1,1:3) = 'P','P'","cbcpre(0:1,1:3) = 'N','D'")
    s+=f"\n&inlet_replay\nis_inlet_replay=T, inlet_directory='{inlet}', inlet_buffer_planes=2, inlet_readers=2\n/\n"
    (root/'replay/data').mkdir(parents=True)
    np.savetxt(root/'replay/data/u_adv',np.ones(32))
    run(root/'replay',s)
    print('PASS prescribed inlet replay plus wall-mounted box with implicit diffusion',flush=True)
    # A time-dependent inlet and advective outlet must restart without a
    # discontinuity. Check pressure too: a wrong halo pollutes the projection.
    with Dataset(inlet/'planes.nc','a') as ds:
        ds['u'][1,:,:] *= 1.25
    s=s.replace('is_ibm = T','is_ibm = F')
    replay_full=root/'replay-full'
    replay_split=root/'replay-split'
    for case in (replay_full,replay_split):
        (case/'data').mkdir(parents=True)
        np.savetxt(case/'data/u_adv',np.ones(32))
    _,continuous=run(replay_full,s)
    run(replay_split,s.replace('nstep = 8','nstep = 4'))
    _,resumed=run(replay_split,s.replace('restart = F','restart = T'))
    np.testing.assert_allclose(resumed,continuous,rtol=0.,atol=2.e-11)
    print('PASS time-dependent inlet and advective outlet continue across restart',flush=True)
