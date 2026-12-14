"""Rebuild the complete certificate. No cached results are read."""
from pathlib import Path
import subprocess,sys

HERE=Path(__file__).resolve().parent
JOBS=('geometry','endpoints','square','triangle','density','weak','cycles','inserted','sectors')
if __name__=='__main__':
    if not __debug__ or sys.flags.optimize:
        raise RuntimeError('Python assertions required')
    for name in JOBS:
        print('Checking',name,flush=True)
        subprocess.run([sys.executable,'-B',str(HERE/(name+'.py'))],check=True)
        print('PASS',name,flush=True)
    print('PASS all nine stages')
