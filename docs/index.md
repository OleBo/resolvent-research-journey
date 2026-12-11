# The Resolvent Research Journey

A chronological archive of the development of a goal-oriented, full-order-verified resolvent analysis workflow.

\[
H(z)=C(zE-A)^{-1}B+D,
\qquad
\gamma(\omega)=\sigma_{\max}(H(i\omega)).
\]

The progression is from efficient approximations of the input–output response, through verified shifted invertibility and continuous-band enclosures, to reduced-order prediction coupled to full-order verification. The final milestone documents a native ANDES extraction path, but its actual dynamic IEEE39 run remains pending.

<figure markdown="span">
  ![Research timeline](assets/figures/research_timeline.png){ width="100%" }
  <figcaption>Chronology of the research milestones, reconstructed from the supplied source archives and experiment reports.</figcaption>
</figure>

## Start with the journey report

[Download the integrated journey report (PDF)](assets/reports/research_journey_summary.pdf){ .md-button .md-button--primary }

## Milestones

| Stage | Contribution | Report |
|---|---|---|
| M00 | Goal-oriented matrix-free prototype | [PDF](assets/reports/m00_goal_oriented_prototype.pdf) |
| M01 | Verified shifted-resolvent lower bounds | [PDF](assets/reports/m01_verified_shifted_bounds.pdf) |
| M02 | Continuous-band gain certification | [PDF](assets/reports/m02_continuous_band_certification.pdf) |
| M03 | Adaptive large-scale computation and mixed precision | [PDF](assets/reports/m03_adaptive_large_scale.pdf) |
| M04 | Comparisons with established H∞/rational-Krylov approaches | [PDF](assets/reports/m04_hinf_method_comparisons.pdf) |
| M05 | Hybrid predictor/verifier on a reduced IEEE39 swing DAE | [PDF](assets/reports/m05_hybrid_ieee39_swing.pdf) |
| M06 | Native ANDES DAE extraction harness | [PDF](assets/reports/m06_native_andes_extraction.pdf) |

## How to read the evidence

The repository separates three kinds of output:

- **Approximation:** sampled frequency sweeps, reduced transfer models and predicted peaks.
- **A posteriori diagnostics:** floating-point residuals, conditional error indicators and comparisons against sampled references.
- **Verified enclosures:** bounds whose component quantities are enclosed using outward-rounded arithmetic and which cover the complete stated frequency interval.

Only the third category supports a certificate claim. The reports state explicitly when a method has not completed, a frequency band remains unresolved, or a native model has not been executed.

Start with [the chronology](chronology.md), then follow the [reproducibility guide](reproducibility.md). The detailed limitations are collected in [limitations](limitations.md).
