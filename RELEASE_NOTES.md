# v5.0.3-deds — journal preparation, 27 November 2026

Checked the current target-journal scope and author instructions. Retained the theorem-led nonlinear-stability framing and all mathematical qualifications. Converted DOI entries to full hyperlinks; set figure labels and captions to the journal style; prepared Fig1–Fig4 as vector PDF/EPS artwork with embedded fonts, readable lettering, panel labels and distinct line patterns. The plotting script uses the recorded CSV data without changing numerical results. Confirmed abstract length, keyword count, author information, declarations and complete editable sources. Recompiled and inspected the final PDF; the computational validation from v5.0.2 remains applicable.

# v5.0.2-deds — minor revision, 27 November 2026

Implemented the three requested review corrections:

1. Corrected mixed absolute–relative tolerance wording; added a scale-normalized decrease residual, resolution guards, scale-invariance and deliberate-violation controls, and per-schedule residual outputs. All 40,000 steps are resolved, with no positive residuals; maximum signed residual -5.9160039181592415e-5. Resolution-limited checks are explicitly excluded from relative verification claims.
2. Table 1 and Figure 3 now distinguish the actual admissible width from the untruncated polynomial-root width. At maximum strength 8 these are 6.351748 and 6.469519 after scaling; both share the stated large-strength limit.
3. The growing-envelope stochastic theorem explicitly assumes deterministic gamma_n > 0 for every n.

Reran the affected extension suite; unchanged base-suite results are retained from the previous verified revision. The theorem scope, restrictions and exclusions of acceleration/covariance claims are preserved. This is an author-requested revision, not an authenticated editorial acceptance.

## Earlier revision history

# v5.0.1-deds

Prepared 27 November 2026 from NARWA_Skew_Gains_Submission_Package_v4 (latest available source package, modified 9 November 2026). The user reports rejection by Journal of Mathematical Analysis and Applications. This is a new-journal revision, not a response to an authenticated external referee report or a claim of editorial acceptance.

## Substantive additions

1. Exact finite-window cone within H = diag(rho I, kappa), with two necessary-and-sufficient endpoint tests, an explicit sufficient global drift constant, and root-saturation necessity.
2. Exact normalized ratio interval and inverse-square-root asymptotic collapse toward the canonical metric. This improves quantitative understanding beyond the prior sufficient perturbation radius; it does not characterize all finite-window symmetric matrices.
3. Strength-independent radial update inequality and a sufficient fixed Euler step restriction, with a complete global decrease proof.
4. Deterministic and continuous-time convergence for growing strength schedules with divergent accumulated drift.
5. Almost-sure and mean-square stochastic convergence under a deterministic growing envelope; the expectation proof avoids assuming uniform integrability.
6. Recomputed original diagnostics plus independent symbolic determinant checks, high-precision endpoints, finite-window parameter screens, four Euler schedules, and predictable growing-strength stochastic simulations.

## Target selection

Differential Equations and Dynamical Systems is selected for its explicit coverage of ordinary differential equations and dynamical systems theory, including stability-oriented control analysis. Its scope requires strong theory for numerical papers; this manuscript is theorem-led and makes no measured-application claim. The subscription route has no APC. Aims, author instructions and publication options were checked on 27 November 2026:

- https://link.springer.com/journal/12591/aims-and-scope
- https://link.springer.com/journal/12591/submission-guidelines
- https://link.springer.com/journal/12591/how-to-publish-with-us

The mathematical content may also be relevant to broader nonlinear-analysis journals, but the narrower dynamical-systems audience is the preferred next submission. Fit is an editorial judgment; acceptance and novelty judgments cannot be guaranteed.

## Validation and scope

All three verification scripts completed successfully. The base suite retains 27,200 sector checks, 5,000 nonlinear states, dimension checks and 2,464,461 translated-interaction grid points. New checks cover 1,200 parameter cases (546 admitted, 654 endpoint failures), 54,600 interior sector tuples, four symbolic identities (16 total with the original 12), 70-digit endpoint residuals and 10,000-step simulations. Read results/extensions.json for the actual outputs.

The sufficient Euler bound is not optimal. Numerical margins are not global infima. No acceleration, covariance improvement, pairwise contraction, or nonlinear instability at a certificate boundary is inferred. The original complete-metric characterization retains its periodicity, nowhere-zero, positivity, spanning, dimensional and root-saturation hypotheses.

The manuscript links only to the repository for reproducibility. No numbered external supplement is required to follow the proofs. The journal upload package excludes the code/results archive. AI assistance is disclosed accurately for this substantive revision.

## Packaging correction

The v5.0.1-deds release preserves the exact generated CSV bytes so the repository and downloadable reproducibility archive match SHA256SUMS.json. The earlier v5.0.0-deds upload normalized CSV line endings; numerical values were unchanged. Use v5.0.1-deds for this final revision.
