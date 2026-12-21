"""Run from drafts/ with Python 3.12 and the dependencies in requirements.txt."""
from pathlib import Path
from subprocess import run
import sys,os
root=Path(__file__).resolve().parent
if not __debug__: raise SystemExit("Enable assertions")
n=0
for f in sorted(root.glob('0*/replay/*.py')):
    print(f.relative_to(root),flush=True)
    run([sys.executable,'-B',f.name],cwd=f.parent,check=True,
        env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
    n+=1
print(n,"programs completed")
