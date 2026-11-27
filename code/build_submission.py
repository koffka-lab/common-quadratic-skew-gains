from pathlib import Path
import re
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from xml.sax.saxutils import escape
root=Path(__file__).resolve().parents[1];out=root/'submission';out.mkdir(exist_ok=True)
title='Common quadratic metrics and sharp strength bounds for state-dependent skew gains'
paras=['27 November 2026','The Editors\nDifferential Equations and Dynamical Systems','Dear Editors,',f'Please consider my manuscript, "{title}", as an Original Research article in Differential Equations and Dynamical Systems.','The paper studies quadratic stability certificates for triangular nonlinear aggregates with state-dependent rotating skew gains. It characterizes the full constant-metric cone common to every finite resolvent-strength window under explicit periodicity, spanning and root-saturation hypotheses. It also gives exact finite-window block-metric conditions and an inverse-square-root description of the contraction of their admissible ratios.','A separate radial update inequality yields a sufficient explicit-Euler step bound independent of gain strength. The analysis covers bounded schedules and certain growing deterministic or predictable stochastic schedules through an accumulated-drift condition. Exact Euclidean certificate boundaries and translated-interaction examples distinguish metric failure, loss of uniform radial coercivity and actual local instability.','The contribution is a theoretical nonlinear-stability analysis, with symbolic and numerical checks supplied for reproducibility. It does not claim an acceleration or covariance advantage over existing skew adjustments. The paper fits the journal\'s scope in differential equations and dynamical systems theory.','The manuscript and editable sources accompany this submission package. Code, synthetic input settings and generated results are in the private repository https://github.com/koffka-lab/common-quadratic-skew-gains, version v5.0.3-deds. Access is available on request from me; supporting materials will be made public upon publication. Funding, competing-interest and AI-assistance statements are included in the manuscript.','Thank you for considering the manuscript.','Yours sincerely,\nDr. Koffka Khan\nDepartment of Computing and Information Technology\nThe University of the West Indies, St. Augustine\nkoffka.khan@sta.uwi.edu']
(out/'Cover_Letter.txt').write_text('\n\n'.join(paras)+'\n')
style=ParagraphStyle('Body',fontName='Times-Roman',fontSize=11,leading=14,spaceAfter=10)
SimpleDocTemplate(str(out/'Cover_Letter.pdf'),pagesize=A4,rightMargin=52,leftMargin=52,topMargin=45,bottomMargin=45,title='Cover letter',author='Koffka Khan').build([Paragraph(escape(p).replace('\n','<br/>'),style) for p in paras])
main=(root/'source/manuscript.tex').read_text();abstract=main.split('\\begin{abstract}')[1].split('\\end{abstract}')[0].strip()
metadata=f'''Title: {title}
Target journal: Differential Equations and Dynamical Systems
Article type: Original Research
Author and corresponding author: Koffka Khan
Affiliation: Department of Computing and Information Technology, Faculty of Science and Technology, The University of the West Indies, St. Augustine Campus, Trinidad and Tobago
Email: koffka.khan@sta.uwi.edu
Publishing route: Subscription (no APC)
Version: v5.0.3-deds

Abstract
{abstract}

Keywords
Common quadratic Lyapunov function; nonlinear stability; gain scheduling; skew-symmetric gain; stochastic approximation; explicit Euler method.

MSC 2020
34D20; 62L20; 93D05; 65L20.

Author contribution
Koffka Khan: conceptualization, methodology, analysis, software, validation, and writing.

Competing interests
None.

Funding
None.

Data and code availability
All numerical inputs are synthetic. Sources, code, settings and results: https://github.com/koffka-lab/common-quadratic-skew-gains, version v5.0.3-deds. Private; access available on request from Dr. Koffka Khan. Supporting materials will be made public upon publication.

AI assistance
OpenAI ChatGPT assisted with mathematical development, manuscript revision and preparation of computational scripts for this revision. The author is responsible for checking the arguments, references and results and for the final submitted content.
'''
(out/'Submission_Metadata.txt').write_text(metadata)
(root/'submission/UPLOAD_README.txt').write_text('Upload Common_Quadratic_Skew_Gains_Revised.pdf as the manuscript and DEDS_LaTeX_Source_v5.zip as editable sources. Cover_Letter.pdf is the cover letter. Copy relevant metadata/declarations from Submission_Metadata.txt into the submission system. No code/results supplement is required for this upload; the manuscript points to the private repository. Confirm the submission system\'s originality and exclusive-submission declarations based on the actual submission status. This package has not been submitted to the journal.\n')
print('Abstract words:',len(abstract.split()))
