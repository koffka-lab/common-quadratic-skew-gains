"""Assemble the current Acta package after building the manuscript.
Author documents in submission/ are maintained alongside the source.
"""
from pathlib import Path
import shutil,zipfile
root=Path(__file__).resolve().parents[1]; out=root/'dist';out.mkdir(exist_ok=True)
source=root/'source';pdf=source/'manuscript.pdf'
if not pdf.is_file(): raise SystemExit('Build source/manuscript.tex first')
shutil.copyfile(pdf,out/'Common_Quadratic_Skew_Gains_Acta.pdf')
with zipfile.ZipFile(out/'Acta_LaTeX_Source_v532.zip','w',zipfile.ZIP_DEFLATED) as z:
    for f in sorted(source.iterdir()):
        if f.suffix in {'.tex','.bib','.bbl','.pdf','.eps'}:z.write(f,f.name)
with zipfile.ZipFile(out/'Acta_Skew_Gains_Submission_Package_v532.zip','w',zipfile.ZIP_DEFLATED) as z:
    for name in ['Common_Quadratic_Skew_Gains_Acta.pdf','Acta_LaTeX_Source_v532.zip']:z.write(out/name,name)
    for f in sorted((root/'submission').iterdir()):
        if f.suffix in {'.txt','.pdf'}:z.write(f,f.name)
print(out/'Acta_Skew_Gains_Submission_Package_v532.zip')
