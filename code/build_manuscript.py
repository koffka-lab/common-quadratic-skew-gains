"""Build with a working TeX Live installation after running run_all.py."""
from pathlib import Path
import shutil,subprocess
root=Path(__file__).resolve().parents[1];source=root/'source'
for p in (root/'figures').glob('Fig*.pdf'):shutil.copy2(p,source/p.name)
for cmd in [['pdflatex','-interaction=nonstopmode','-halt-on-error','manuscript.tex'],['bibtex','manuscript'],['pdflatex','-interaction=nonstopmode','-halt-on-error','manuscript.tex'],['pdflatex','-interaction=nonstopmode','-halt-on-error','manuscript.tex']]:
    subprocess.run(cmd,cwd=source,check=True)

