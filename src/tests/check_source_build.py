#!/usr/bin/env python3
"""Compile and link the CPU solver in isolation against real 2DECOMP/MPI/NetCDF."""
from pathlib import Path
import shlex
import subprocess
import tempfile

SRC = Path(__file__).resolve().parents[1]
REPO = SRC.parent
subprocess.run(['make','libs'],cwd=REPO,check=True)
DECOMP = REPO/'dependencies/2decomp-fft'
with tempfile.TemporaryDirectory(prefix='mn5-compile-') as tmp:
    root = Path(tmp)
    flags=['-cpp','-ffree-line-length-none','-fallow-argument-mismatch','-I'+str(SRC),'-I/usr/include','-I'+str(DECOMP/'mod'),
           *shlex.split(subprocess.check_output(['nf-config','--fflags'],text=True))]
    subprocess.run(['cc','-std=c11','-pthread','-Wall','-Wextra','-Werror','-c',str(SRC/'inlet_async.c')],cwd=root,check=True)
    sources=['posix','types','param','common_mpi','utils','inlet_replay','bound','fftw','fft','solver','solve_helmholtz',
             'scal','mom','rk','chkdiv','chkdt','correc','fillps','initflow','initgrid','initmpi','initsolver',
             'load','plan','output','debug','sanity','nvtx','timer','updatep','main']
    for source in sources:
        result=subprocess.run(['mpifort',*flags,'-c',str(SRC/(source+'.f90'))],cwd=root,text=True,capture_output=True)
        if result.returncode:
            raise RuntimeError(source+'\n'+result.stdout+result.stderr)
    objects = sorted(map(str,root.glob('*.o')))
    libs = shlex.split(subprocess.check_output(['nf-config','--flibs'],text=True))
    subprocess.run(['mpifort',*objects,'-L'+str(DECOMP),'-ldecomp2d','-lfftw3','-pthread',*libs,'-o','cans'],cwd=root,check=True)
    print('PASS complete CPU solver compilation and link with real 2DECOMP/MPI/NetCDF')
