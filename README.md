# Common quadratic metrics and sharp strength bounds for state-dependent skew gains

Koffka Khan, The University of the West Indies, St. Augustine.
Revision **v5.3.2-acta**, 28 November 2026.
Target: **Acta Applicandae Mathematicae**.

The expansion proves the common-metric characterization for constant symmetric positive-definite transverse drift A, with common metrics proportional to diag(A,b). It gives exact finite-window conditions for drift-aligned metrics and an anisotropic sufficient Euler comparison. Two-sided inverse-square-root interval collapse is restricted to 0<S<2b; critical and supercritical regimes are stated separately. The scalar-family sharp constants and Euclidean strength intervals remain separately stated.

## Replacement evaluator and limitations

`code/certified_resolvent.py` is the default gain evaluator in the expanded experiments. It uses exact rational intermediates for supplied finite binary64 inputs, then verifies each finite output's nearest-even rounding. Output overflow is an explicit exception. Genuine final underflow is permitted; field evaluation and outer-step errors are outside the guarantee. The implementation is substantially slower than the binary64 alternatives in the recorded timings. Rational-operation counts are not bit-complexity bounds.

`code/stable_resolvent.py` is the historical scaled binary64 baseline. It is retained to reproduce earlier results and the documented projection/intermediate-underflow failures. It is not the replacement or a universally reliable implementation.

## Exact revision and reproduction

Before regenerating outputs, run `python code/verify_archive.py` to verify every supplied payload file against `REVISION_MANIFEST.json`. Rebuilt PDF timestamps and timing measurements need not reproduce byte-for-byte. The manifest excludes itself and build intermediates.

Use Python 3.12 and install `requirements.txt`. The recorded environment uses Python 3.12.14. With a working TeX Live installation:

```
python code/run_expansion.py
python code/build_manuscript.py
python code/build_submission.py
```

For the complete historical and expanded pipeline, use `python code/run_all.py` first. Timings use one BLAS thread and should run without competing CPU jobs.

- `source/anisotropic.tex`: complete anisotropic common-metric cone, finite windows and consequences.
- `source/certified_kernel.tex`: exact-input contract, accuracy/cost comparisons and expanded experiments.
- `code/verify_kernel_v53.py`: 141-input accuracy panel, exact residuals, rounding cells, ties and output overflow.
- `code/verify_anisotropic_v53.py`: symbolic, finite-window and nonlinear-state checks.
- `code/benchmark_kernel_v53.py`: complete-call timings at six dimensions and three strengths.
- `code/verify_euler_v53.py`: 24 matched trajectories, 72,000 updates, full per-update energy/resolution traces.
- `inputs/expansion_v53.json`: new fixed settings and seed.
- `results/*v53*`: raw and summarized expansion outputs.
- `results/revision_v52*` and `results/revision_v521*`: retained earlier revision studies.
- `source/Fig1` through `source/Fig6`: manuscript artwork.
- `manuscript/Common_Quadratic_Skew_Gains_Revised.pdf`: matching compiled manuscript.
- `submission/`: aligned author documents.

The replacement's 21 correctly underflowed components and five all-zero output vectors remain counted. Its full-panel maximum relative norm error is one; the small reported maximum for normal-scale reference norms is a separately restricted statistic. The scaled and dense comparison methods' unavailable and inaccurate results are retained. The 11,824 resolution-limited new Euler checks are excluded from the 60,176 resolved checks. These counts are numerical evidence, not proof of universal finite-precision convergence.

## Public supplementary materials

The materials are publicly available at [https://github.com/koffka-lab/common-quadratic-skew-gains](https://github.com/koffka-lab/common-quadratic-skew-gains). The exact version accompanying the manuscript is [release v5.3.2-acta](https://github.com/koffka-lab/common-quadratic-skew-gains/releases/tag/v5.3.2-acta). Download the computational archive from `downloads/Acta_Computational_Revision_v532.zip`, or clone the repository and check out tag `v5.3.2-acta`. Run `python code/verify_archive.py` before regenerating outputs. No access request is required.

## Minor-revision checks

Run `python code/verify_revision_v531.py` for the exact coupling-boundary checks and 48 independent rational solves. The timing panel was refreshed for v5.3.1; its JSON records processor and NumPy BLAS/LAPACK build metadata. Other v5.3 study outputs retain their original version labels. The 72,000 updates are trajectory observations, not independent accuracy trials.

## Publication of the supplement

Version v5.3.2 changes public access and repository references only. Its scientific content and recorded results match v5.3.1. The current archive manifest covers the delivered revision; older checksum lists and historical notes retained in the repository concern earlier versions.
