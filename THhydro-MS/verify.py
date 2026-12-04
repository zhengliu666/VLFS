"""Build and run the three archived manuscript cases in fresh temporary directories."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

root=Path(__file__).resolve().parent
cases={'finite40':2,'deep12':1,'finite60modes':1}
parser=argparse.ArgumentParser()
parser.add_argument('case',choices=['all',*cases],default='all',nargs='?')
args=parser.parse_args()
subprocess.run([sys.executable,root/'build_gnu.py'],check=True)
exe=root/'gnu_build/THhydro_MS.exe'
for case,threads in cases.items():
    if args.case not in ('all',case):continue
    with tempfile.TemporaryDirectory(prefix='thhydro_') as tmp:
        run=Path(tmp)
        shutil.copytree(root/'examples'/case,run,dirs_exist_ok=True)
        (run/'results').mkdir()
        with (run/'solver.log').open('wb') as log:
            p=subprocess.run([exe],cwd=run,env=dict(os.environ,OMP_NUM_THREADS=str(threads),OMP_STACKSIZE='64M'),stdout=log,stderr=log)
        if p.returncode:raise RuntimeError((run/'solver.log').read_bytes()[-2000:])
        for f in sorted((root/'validation'/case).glob('*.tec')):
            digest=hashlib.sha256((run/'results'/f.name).read_bytes()).digest()
            if digest!=hashlib.sha256(f.read_bytes()).digest():raise RuntimeError(f'{case}/{f.name}: output differs from archive')
            print(case,f.name,'OK',flush=True)
