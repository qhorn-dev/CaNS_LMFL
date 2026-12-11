#!/usr/bin/env python3
"""Build this source snapshot with GNU/MPI and an already built 2DECOMP.
Example: python3 tools/build_cpu.py --decomp /path/to/2decomp-build --output /tmp/cans-ibm
Uses a temporary object directory; never consumes stale .mod/.o files.
"""
from pathlib import Path
import argparse
import re
import shlex
import subprocess
import tempfile

SRC=Path(__file__).resolve().parents[1]

def build(decomp, output, source=SRC):
    decomp=Path(decomp).resolve();output=Path(output).resolve()
    include=next((p for p in (decomp/'include',decomp/'mod') if (p/'decomp_2d.mod').is_file()),None)
    library=next(iter(decomp.rglob('libdecomp2d.a')),None)
    if include is None or library is None:
        raise RuntimeError('Expected decomp_2d.mod in include/ or mod/ and libdecomp2d.a under --decomp')
    ncflags=shlex.split(subprocess.check_output(['nf-config','--fflags'],text=True))
    nclibs=shlex.split(subprocess.check_output(['nf-config','--flibs'],text=True))
    flags=['-cpp','-ffree-line-length-none','-fallow-argument-mismatch','-fopenmp','-O1','-g',
           '-fcheck=bounds','-I'+str(source),'-I/usr/include','-I'+str(include),*ncflags]
    files=sorted(source.glob('*.f90'))
    modules={};uses={}
    for path in files:
        code=subprocess.check_output(['mpifort','-E',*flags,str(path)],text=True)
        names=re.findall(r'^\s*module\s+(?!procedure\b|function\b|subroutine\b)(\w+)',code,re.M|re.I)
        modules.update({name.lower():path for name in names})
        uses[path]=[x.lower() for x in re.findall(r'^\s*use\s+(?:,\s*\w+\s*::\s*)?(\w+)',code,re.M|re.I)]
    remaining={p:{modules[m] for m in uses[p] if m in modules and modules[m]!=p} for p in files}
    order=[]
    while remaining:
        ready=[p for p,dependencies in remaining.items() if not dependencies]
        if not ready: raise RuntimeError('Circular Fortran dependencies: '+str(remaining))
        for path in ready:
            order.append(path);del remaining[path]
        for dependencies in remaining.values(): dependencies.difference_update(ready)
    with tempfile.TemporaryDirectory(prefix='cans-ibm-objects-') as tmp:
        cwd=Path(tmp)
        subprocess.run(['cc','-std=c11','-pthread','-O1','-c',str(source/'inlet_async.c')],cwd=cwd,check=True)
        for path in order:
            result=subprocess.run(['mpifort',*flags,'-J'+str(cwd),'-I'+str(cwd),'-c',str(path)],cwd=cwd,capture_output=True,text=True)
            if result.returncode: raise RuntimeError(path.name+'\n'+result.stdout+result.stderr)
        output.parent.mkdir(parents=True,exist_ok=True)
        subprocess.run(['mpifort','-fopenmp',*[str(p) for p in cwd.glob('*.o')],str(library),'-lfftw3_threads','-lfftw3',
                        '-pthread',*nclibs,'-o',str(output)],cwd=cwd,check=True)
    print('Built CPU solver:',output)
    return output

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--decomp',required=True,type=Path)
    parser.add_argument('--output',required=True,type=Path)
    parser.add_argument('--source',default=SRC,type=Path)
    args=parser.parse_args()
    build(args.decomp,args.output,args.source.resolve())
