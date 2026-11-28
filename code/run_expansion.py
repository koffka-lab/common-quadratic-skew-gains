"""Reproduce the v5.3 expansion; timings run without other concurrent jobs."""
from pathlib import Path
import subprocess,sys,os
root=Path(__file__).resolve().parents[1]
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
for name in ['verify_revision_v531.py','verify_kernel_v53.py','verify_anisotropic_v53.py','verify_euler_v53.py','benchmark_kernel_v53.py','format_expansion_figures.py']:
    subprocess.run([sys.executable,str(root/'code'/name)],cwd=root,env=env,check=True)
