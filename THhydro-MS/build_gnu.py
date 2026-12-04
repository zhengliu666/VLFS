import re,subprocess,os
from pathlib import Path
src=Path(__file__).resolve().parent
build=src/'gnu_build';build.mkdir(exist_ok=True)
sources=[p for folder in ('Common','Solver','preProcessor','postProcessor') for p in (src/folder).iterdir() if p.name != 'linpack_aux.f90' and p.suffix.lower() in ('.f90','.f')]+[src/'Main.f90']
defs={};uses={}
for p in sources:
 t=p.read_bytes().decode('latin1').lower()
 for m in re.findall(r'^\s*module\s+(\w+)',t,re.M):defs[m]=p
 uses[p]=set(re.findall(r'^\s*use\s+(\w+)',t,re.M))
order=[]
while len(order)<len(sources):
 group=[p for p in sources if p not in order and all(defs[m] in order or defs[m]==p for m in uses[p] if m in defs)]
 if not group:raise RuntimeError('cyclic dependencies')
 order.extend(group)
cmd=['gfortran','-O2','-cpp','-DGNUFORT','-fopenmp','-std=legacy','-ffree-line-length-none','-fallow-argument-mismatch','-Wl,--stack,134217728','-o','THhydro_MS.exe']+[os.path.relpath(p,build) for p in order]
subprocess.run(cmd,cwd=build,check=True)
