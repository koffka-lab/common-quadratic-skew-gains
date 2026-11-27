# Common quadratic metrics and sharp strength bounds for state-dependent skew gains

Koffka Khan, The University of the West Indies, St. Augustine.
Revision v5.0.3-deds, 27 November 2026.
Target: Differential Equations and Dynamical Systems (Springer), Original Research, subscription route.

The manuscript characterizes all constant common metrics under the stated periodic spanning hypotheses, exact finite-window block metrics, Euclidean strength boundaries, and deterministic/stochastic schedule conditions.

## Files

- `source/manuscript.tex`: complete editable paper with included proof sections and bibliography.
- `manuscript/Common_Quadratic_Skew_Gains_Revised.pdf`: compiled paper.
- `code/`: reproducible symbolic and numerical checks, and build scripts.
- `inputs/settings.json`: experiment settings and input-generation provenance.
- `results/`: regenerated CSV/JSON outputs, including failures of inadmissible certificates.
- `figures/`: regenerated plots.
- `submission/`: cover letter and submission metadata.
- `RELEASE_NOTES.md`: substantive changes, target rationale and validation scope.

## Reproduce

Use Python 3.12 and install `requirements.txt`. Run `python code/run_all.py` from any directory. A standard TeX Live installation with pdfLaTeX and BibTeX builds the paper via `python code/build_manuscript.py`. No external dataset or GPU is needed. Results record the tested software versions and fixed seeds. Floating-point values can vary slightly across platforms; elapsed times are not deterministic.

Sixteen symbolic identities and the rational witness check specific algebraic steps. Numerical screens, endpoint residuals and trajectories do not constitute formal proof verification. The written proofs establish the universal claims under their assumptions.

## Access

This repository is private. Access is available on request from Dr. Koffka Khan, koffka.khan@sta.uwi.edu. Supporting materials will be made public upon publication. No public release of repository access is performed in this revision.

The v5.0.2-deds minor revision adds `code/energy_check.py` and `results/euler_residuals.csv`. Resolution-limited checks are flagged, not counted as relative verification. Table 1 and Figure 3 distinguish the admissible and full polynomial-root widths. See RELEASE_NOTES.md for the three corrections.

The v5.0.3-deds journal-preparation revision uses full DOI links, journal-style captions and legible vector artwork. `code/format_figures.py` generates the four manuscript figures from the stored CSV results as Fig1–Fig4 in PDF and EPS formats (Matplotlib). It runs last in the reproduction workflow.
