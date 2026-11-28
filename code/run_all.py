"""Reproduce all checks and figures; CPU only, fixed random seeds."""
from pathlib import Path
import subprocess,sys
root=Path(__file__).resolve().parents[1]
for name in ('verify_base.py','verify_metric_rigidity.py','verify_extensions.py','format_figures.py','verify_revision_v52.py','verify_revision_v521.py','run_expansion.py'):
    subprocess.run([sys.executable,str(root/'code'/name)],cwd=root,check=True)

