# Results and figures

This page condenses the principal numerical findings. The milestone reports and raw JSON/CSV files remain the authoritative records.

## M00 — Initial goal-oriented prototype

Fresh small sparse demo: 120 states, 3 channels, basis dimension 36 and seven frequencies. The largest left/right singular residuals were about \(1.42\times10^{-12}\) and \(1.60\times10^{-12}\); maximum ROM relative gain difference against the direct dense diagnostic was about \(1.38\times10^{-16}\). All these are floating-point diagnostics, not certificates.

![M00 frequency gain](assets/figures/m00_frequency_gain.png)

## M01 — Shifted-resolvent verification

A 5,000-state bidiagonal chain has a verified Hermitian-part lower bound approaching 1 for every real frequency. Anchor-based interval checks were also executed. Independent mpmath spot checks covered 60 centre matrices and 60 interval-frequency samples; they corroborate, but do not replace, the interval proof.

![M01 frequency bounds](assets/figures/m01_frequency_bounds.png)

## M02 — Continuous-band gain enclosure

The 3-state, 2-input/2-output non-normal example returned the following enclosure over \([-1,2]\):

\[
4.5639346848806\;\leq\;\sup_{\omega\in[-1,2]}\sigma_{\max}(H(i\omega))
\;\leq\;4.6519316671165.
\]

The reported gap is approximately 0.087997, below the requested 0.1. The computation used 61 cells and 119 point evaluations. The sampled peak is not the certificate.

![M02 continuous band](assets/figures/m02_continuous_band.png)

## M03 — Adaptive computation and mixed precision

The five-repeat 5,000-state timing run recorded median times of approximately 1.187 s for direct FP64, 0.856 s for adaptive FP64, and 0.636 s for automatic mixed precision. The maximum relative gain difference against the direct FP64 reference was approximately \(2.26\times10^{-10}\). These results use a matched requested output workload, not identical algorithmic work, and the adaptive residual monitor is conditional rather than a global interval certificate.

![M03 convergence](assets/figures/m03_adaptive_convergence.png)

![M03 timing](assets/figures/timing_matched_workload_rerun.png)

## M04 — Comparative methods

On the specially structured sparse oscillatory chain, the exact global norm is 0.5. The verified interval method achieved a coarse 10% enclosure for dimensions 8, 16 and 32, but the strict 0.1% run at dimension 32 did not complete within the recorded budget. The rational-Krylov estimate failed sharply at 1,024 states because of compact projection ill-conditioning. The SMV-style code is only a floating-point diagnostic, and official HINORM/LINORM was not run.

![M04 accuracy](assets/figures/m04_accuracy.png)

![M04 runtime](assets/figures/m04_runtime.png)

## M05 — Reduced IEEE39 swing DAE

The 58-coordinate reduced model contains 20 differential machine states and 38 algebraic angles. The hybrid predictor/verifier and uniform verifier each certified the local band \([7.4,7.9]\) rad/s. They used 11 versus 10 final cells and 14 point evaluations each; repeated median timings were essentially indistinguishable. The larger \([4,10]\) rad/s band remains unresolved. The result is a local certificate on a reduced swing-network model, not a global \(H_\infty\) certificate for a native dynamic IEEE39 model.

![M05 IEEE39 local band](assets/figures/m05_ieee39_local_band.png)

## M06 — Native ANDES extraction

Two synthetic smoke fixtures—standard and index-1 descriptor—were certified by both hybrid and uniform paths. These validate the software contract only. They are not native grid simulations. The ANDES package was unavailable during assembly, so no native power-flow/TDS initialization, Jacobian export, or real IEEE39 certificate has been produced.

![M06 synthetic smoke tests](assets/figures/m06_synthetic_smoke.png)

## Reports and raw data

All report PDFs are in [the reports collection](assets/reports/). Every figure has a corresponding source experiment and/or result JSON/CSV in the milestone workspace. The pages site exposes summary figures; the downloadable repository archive contains the full raw files.
