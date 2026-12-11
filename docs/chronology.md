# Chronology and milestones

This chronology follows the methodological dependency of the project. Individual experiments were conducted over overlapping dates; the milestone order is not a claim about exact commit timestamps.

## M00 — Goal-oriented sparse resolvent prototype

**9 December 2026**

The starting point was the input–output response rather than an exhaustive eigenvalue calculation. The prototype combined shifted sparse solves, primal and adjoint actions, leading singular-triplet iteration, frequency-shared block Arnoldi and a goal-oriented residual correction.

A small deterministic demo was added for quick reruns; the original 1,200-state results remain in `results/recorded/`. The large run suggested that a shared block basis can reduce online work, but the quick demo's residuals and corrections are floating-point diagnostics, not certificates.

[Milestone details](milestones/m00.md) · [Report PDF](assets/reports/m00_goal_oriented_prototype.pdf)

## M01 — Verified shifted-resolvent lower bounds

**9–10 December 2026**

The central numerical question became: how can one establish a lower bound for \(\sigma_{\min}(i\omega E-A)\) that remains valid over an interval? The implementation added outward-rounded residual checks for approximate inverses and perturbation estimates extending a centre-frequency bound to a complete cell.

A sparse 5,000-state chain demonstrates the structural Hermitian-part coercivity route. Independent high-precision spot checks test the numerical lower bounds but are not the proof; the interval-arithmetic implementation is the proof mechanism for the documented examples.

[Milestone details](milestones/m01.md) · [Report PDF](assets/reports/m01_verified_shifted_bounds.pdf)

## M02 — Continuous-band gain certification

**10 December 2026**

The project moved from shifted invertibility to a bound on the maximum singular value of the transfer matrix over a full frequency band. Primal/dual residual identities and a derivative estimate are combined with a Taylor remainder bound on each frequency cell. A complete interval cover yields a finite-band enclosure.

The small non-normal MIMO example returned an 80-digit interval enclosure over \([-1,2]\), with 61 cells and a reported absolute gap below the requested threshold. Its dense sampled curve is an illustration and independent sanity check, not the certificate.

[Milestone details](milestones/m02.md) · [Report PDF](assets/reports/m02_continuous_band_certification.pdf)

## M03 — Adaptive large-scale computation and mixed precision

**9–11 December 2026**

The next issue was cost. An adaptive basis shares information across frequencies; mixed-precision iterative refinement is used when a condition surrogate allows it, with higher-precision residual checks and fallback.

The 5,000-state experiment includes five repetitions under recorded thread settings. The adaptive modes are accurate against the direct FP64 reference on the validation workload, and the timing run is promising. However, the conditional residual monitor is not a continuous-band interval certificate; the comparison also measures matched requested output workloads rather than identical algorithmic work.

[Milestone details](milestones/m03.md) · [Report PDF](assets/reports/m03_adaptive_large_scale.pdf)

## M04 — Method comparisons

**10–11 December 2026**

The experiments compare peak estimation and band enclosure on a sparse oscillatory chain with an exact norm of 0.5. The interval method achieves its coarse target through 32 states, while the strict target becomes expensive and the 32-state run does not complete within the recorded budget. Rational Krylov produces accurate estimates over much of the tested range but breaks down at 1,024 states because of compact projection ill-conditioning.

The SMV-style translation is explicitly a floating-point diagnostic, not a faithful implementation of the published certified method; official HINORM/LINORM software was not run. No computational superiority claim is made.

[Milestone details](milestones/m04.md) · [Report PDF](assets/reports/m04_hinf_method_comparisons.pdf)

## M05 — Hybrid predictor and full-order verifier on reduced IEEE39 swing DAE

**11 December 2026**

The adaptive rational-Krylov predictor was combined with a full-order interval verifier. The predictor only proposes frequencies. All cell bounds are calculated on the full descriptor model.

The benchmark uses a 58-coordinate reduced classical swing/network model: 20 differential machine states and 38 algebraic bus-angle variables. The hybrid method and uniform verifier both certified a local interval around a dominant mode. The full \([4,10]\) band remained unresolved, and the current heuristic showed no speedup over uniform verification.

This is not a complete native ANDES dynamic model: detailed excitation, governor, reactive and dynamic-load models are omitted.

[Milestone details](milestones/m05.md) · [Report PDF](assets/reports/m05_hybrid_ieee39_swing.pdf)

## M06 — Native ANDES extraction path

**11 December 2026**

The final step prepared an extraction harness for the native ANDES DAE representation. It checks power-flow convergence, TDS initialization residuals, model/Jacobian dimensions and matrix provenance before exporting \(f_x,f_y,g_x,g_y,T_f\). It preserves the singular mass matrix and constructs the descriptor pencil without treating zero-mass directions as differential states.

The harness is tested with fake ANDES interfaces and synthetic standard/index-1 DAE fixtures. ANDES was not installed in the original environment, so no native IEEE39 dynamic case has been solved or exported. This is an integration-ready path, not a completed native validation.

[Milestone details](milestones/m06.md) · [Report PDF](assets/reports/m06_native_andes_extraction.pdf)
