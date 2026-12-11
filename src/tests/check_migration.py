#!/usr/bin/env python3
"""Run the built solver on four ranks; verify custom I/O and restart compatibility.
Requires a double precision CPU build, NumPy and netCDF4.
"""
from pathlib import Path
import os
import re
import struct
import subprocess
import tempfile
import numpy as np
from netCDF4 import Dataset

REPO = Path(__file__).resolve().parents[2]
EXE = Path(os.environ.get('CANS_TEST_EXE',str(REPO/'run/cans'))).resolve()
BASE = (REPO/'tests/poisson/input-even.nml').read_text()
ENV = dict(os.environ, OMP_NUM_THREADS='1', OMPI_MCA_rmaps_base_oversubscribe='1')
GRID = (8, 10, 12)

def deck(updates=None, extra=''):
    values = {
        'inivel': "'tgv'", 'l(1:3)': '6.283185307179586, 6.283185307179586, 6.283185307179586',
        'nstep': '4, time_max=1., tw_max=1.', 'cfl': '0.5, dtmax=1., dt_f=0.001',
        'dims(1:2)': '2,2, ipencil_axis=1',
        'icheck': '1, iout0d=0, iout1d=0, iout2d=0, iout3d=2, isave=2',
        'restart': 'F, is_overwrite_save=F, nsaves_max=0',
        'is_debug': 'T, is_debug_poisson=F, is_timing=F',
    }
    values.update(updates or {})
    result = BASE
    for key, value in values.items():
        result, n = re.subn(r'^'+re.escape(key)+r'\s*=.*$', key+' = '+value, result, flags=re.M)
        assert n == 1, key
    return result+extra

def run(path, text):
    (path/'data').mkdir(parents=True, exist_ok=True)
    (path/'input.nml').write_text(text)
    log = subprocess.run(['mpiexec','-n','4',str(EXE)],cwd=path,env=ENV,
                         capture_output=True,text=True,timeout=60)
    (path/'run.log').write_text(log.stdout+log.stderr)
    assert log.returncode == 0 and '*** Fim ***' in log.stdout and 'ERROR:' not in log.stdout, log.stdout+log.stderr

def field(path, component, step=4, simple=False):
    raw = (path/'data'/f'fld_{step:07d}.bin').read_bytes()
    dtype = '=f4' if simple else '=f8'
    field_bytes = int(np.prod(GRID))*np.dtype(dtype).itemsize
    assert len(raw) == 4*field_bytes+16
    time, istep = struct.unpack('=2d',raw[-16:])
    np.testing.assert_allclose(time,step*.001,atol=1e-15,rtol=0)
    assert istep == step
    offset = 'uvwp'.index(component)*field_bytes
    return np.frombuffer(raw[offset:offset+field_bytes],dtype=dtype).reshape(GRID,order='F')

with tempfile.TemporaryDirectory(prefix='cans-migration-') as tmp:
    root = Path(tmp)
    for simple in (False,True):
        case = root/str(simple)
        run(case,deck({'restart': f'F, is_overwrite_save=F, nsaves_max=0, is_simple_writing={"T" if simple else "F"}'},'''
&save_plans
is_inlet_record=T, save_freq=2, ix0=3
/
&save_crop
iout3dcrop=2, imin=2, imax=6, jmin=7, jmax=10, kmin=2, kmax=8
/
'''))
        fields = {c:field(case,c,simple=simple) for c in 'uvwp'}
        u = fields['u']
        dtype = '=f4' if simple else '=f8'
        cropped = np.fromfile(case/'data/vex_fld_crop_0000004.bin',dtype=dtype).reshape((5,4,7),order='F')
        np.testing.assert_array_equal(cropped,u[1:6,6:10,1:8])
        full = np.fromfile(case/'data/vex_fld_0000004.bin',dtype=dtype).reshape(GRID,order='F')
        np.testing.assert_array_equal(full,u)
        raw = (case/'it3_4_3.bin').read_bytes()
        assert raw[:8] == b'CANSINL2'
        assert struct.unpack('=6i',raw[8:32]) == (10,12,2,3,3,4)
        saved = np.frombuffer(raw[32:],dtype='=f4').reshape((5,10,2,12))
        expected = [u[2],u[1],fields['v'][2],fields['w'][2],fields['p'][2]]
        for actual, reference in zip(saved[:,:,1,:],expected):
            np.testing.assert_array_equal(actual,reference.astype('f4'))
        assert (case/'it1_2_3.bin').stat().st_size == len(raw)
        # Read an old grouped checkpoint, then compare with the uninterrupted run.
        restart = root/f'legacy-{simple}'
        (restart/'data').mkdir(parents=True)
        grouped = (case/'data/fld_0000002.bin').read_bytes()
        (restart/'data/fld.bin').write_bytes(grouped)
        run(restart,deck({'restart': f'T, is_overwrite_save=F, nsaves_max=0, is_simple_writing={"T" if simple else "F"}'}))
        for c in 'uvwp':
            np.testing.assert_allclose(field(restart,c,simple=simple),fields[c],rtol=0,atol=2e-6 if simple else 1e-13)
        print('PASS recorded planes, crop without rank zero, binary precision and legacy restart:',dtype,flush=True)
    gridcase=root/'custom-grid';(gridcase/'data').mkdir(parents=True)
    faces=(np.arange(13)/12.)**1.5
    (gridcase/'zgrid.txt').write_text(''.join(f'{i} {z:.17g} 0.\n' for i,z in enumerate(faces)))
    run(gridcase,deck({'gtype':'6, gr=0.', 'inivel':"'zer'", 'l(1:3)':'1.,1.3,1.'}))
    actual=np.fromfile(gridcase/'data/grid.bin',dtype='=f8').reshape((12,4),order='F')
    np.testing.assert_allclose(actual[:,1],np.diff(faces),rtol=0,atol=2e-15)
    np.testing.assert_allclose(actual[:,3],faces[1:],rtol=0,atol=2e-15)
    print('PASS external grid retains nonuniform spacing with gr=0',flush=True)
    # Exercise I/A boundaries, inl initialization, mapped implicit BCs and replay restart in the full solver.
    inlet = root/'inlets';inlet.mkdir()
    for c,value in [('u',1.),('v',0.),('w',0.)]:
        with Dataset(inlet/f'{c}.nc','w') as ds:
            for dim,length in [('time',6),('y',10),('z',12)]:ds.createDimension(dim,length)
            ds.createVariable('time','f8',('time',))[:] = np.arange(6)*.001
            ds.createVariable(c,'f4',('time','z','y'))[:] = value
    for implicit in (False,True):
        case=root/f'replay-{implicit}';(case/'data').mkdir(parents=True)
        (case/'data/u_adv').write_text('1.\n'*12)
        params={'inivel':"'inl'",'is_impdiff':f'{"T" if implicit else "F"}, is_impdiff_1d=F',
                'cbcvel(0:1,1:3,1)':"'I','A', 'P','P', 'P','P'",
                'cbcvel(0:1,1:3,2)':"'D','D', 'P','P', 'P','P'",
                'cbcvel(0:1,1:3,3)':"'D','D', 'P','P', 'P','P'",
                'cbcpre(0:1,1:3)':"'N','D', 'P','P', 'P','P'"}
        extra=f"\n&inlet_replay\nis_inlet_replay=T, inlet_directory='{inlet}', inlet_buffer_planes=3, inlet_readers=2\n/\n"
        run(case,deck(params,extra))
        np.testing.assert_allclose(field(case,'u'),1.,rtol=0,atol=2e-12)
        params.update({'restart':'T, is_overwrite_save=F, nsaves_max=0','nstep':'5, time_max=1., tw_max=1.'})
        run(case,deck(params,extra))
        np.testing.assert_allclose(field(case,'u',step=5),1.,rtol=0,atol=2e-12)
        print('PASS full solver replay/initialization/restart, implicit diffusion:',implicit,flush=True)
print('PASS migration integration')
