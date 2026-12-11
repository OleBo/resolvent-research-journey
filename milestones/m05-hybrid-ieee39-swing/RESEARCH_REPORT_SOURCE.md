# Research report: adaptive rational-Krylov predictor with full-order interval verifier

**Date:** 11 December 2026  
**Status:** prototype demonstration; not a global H-infinity certification result.

## Executive result

A Galerkin adaptive tangential rational-Krylov predictor has been connected to the existing full-order interval verifier. The predictor contributes only frequency partition breakpoints. All gain lower/upper bounds, shifted invertibility tests, residual calculations and interval coverage checks are performed using the original full-order descriptor matrices.

On an IEEE39-based 58-coordinate descriptor model, the hybrid workflow certifies the full local interval `[7.4, 7.9] rad/s`. A matched uniform verifier also certifies that interval. The hybrid result is slightly narrower, but the hybrid did not reduce runtime, cell count or full-order point evaluations in this run. The wider `[4, 10] rad/s` interval remains unresolved: the verifier correctly declines certification on a complete interval cover where some cells lack positive verified invertibility margins or have too-loose gain upper bounds.

## A. Predictor/verifier separation

Let the full-order descriptor transfer matrix be

\[
H(s)=C(sE-A)^{-1}B+D.
\]

The predictor builds a reduced Galerkin model from full-order shifted solves, evaluates its reduced transfer function, and extracts peak candidates. The candidate locations are transformed into two additional interval edges around each predicted internal peak. The predictor's gains, reduced residuals and reduced error indicators are not passed to the certificate arithmetic.

The verifier then receives the original `A,E,B,C,D`; builds its own initial mesh; certifies each shifted system; forms pointwise gain enclosures; propagates them across each complete cell; and checks exact gap-free coverage. If the predictor raises an error, the wrapper runs the same uniform full-order verifier without extra edges.

The predictor is a compact Galerkin adaptive tangential rational-Krylov implementation. It is not claimed to reproduce the DSZ algorithm or the authors' software.

## B. Descriptor-specific verified perturbation estimate

At an anchor frequency `w0`, set `M0 = i*w0*E - A`. If an approximate left inverse `X` is accompanied by an outward-rounded residual bound `eta >= ||I - X M0||_2` with `eta < 1`, then

\[
M_0^{-1}=(I-R)^{-1}X,\quad R=I-XM_0,
\]

and therefore

\[
\|M_0^{-1}E\|_2\leq\frac{\|XE\|_2}{1-\eta}=:q.
\]

Since

\[
M(\omega)=M_0\left(I+i(\omega-\omega_0)M_0^{-1}E\right),
\]

for `|omega-w0| <= h` and `h q < 1`,

\[
\sigma_{\min}(M(\omega))\geq\beta_0(1-hq),
\]

where `beta0` is itself a verified anchor lower bound. Products, matrix norms, residuals and scalar bounds are evaluated with outward-rounded interval arithmetic. The implementation takes the strongest positive lower bound between this relative perturbation route and the standard Weyl estimate `beta0 - h ||E||_2`. Failure of both bounds marks a cell unresolved; it does not trigger an approximate fallback.

## C. Descriptor benchmark

The model is 58-dimensional, comprising 10 rotor angles, 10 speed states and 38 algebraic bus-angle variables (bus 39 is the angle reference). The mass matrix has rank 20 and the algebraic block is checked nonsingular, giving an index-1 semi-explicit DAE by construction.

Three inputs are load disturbances at buses 15, 20 and 23; ten outputs are generator speed deviations at buses 30--39. Network phasors, lines and transformers are derived from the CURENT/ANDES IEEE39 RAW case. Inertia values and nominal damping follow a published IEEE39 parameterization. `Xd_prime = 0.10 p.u.` is an explicit modelling assumption. Baseline bus injections are assumed to balance the retained lossless linearized equations; the code does not re-solve a full AC power flow or demonstrate exact consistency with every RAW load record.

The certificate encloses calculations for the stored binary64 matrices only; it does not enclose uncertainty in source data, parameter estimates, model construction or the physical simplifications. This is a reduced classical swing / lossless active-power network model, not the full dynamic ANDES case. Detailed machine subtransient dynamics, exciters, governors, reactive power and dynamic loads are omitted. The ordinary generalized eigensolve identifies 20 finite and 38 infinite eigenvalues and a maximum finite real part of about `-0.01`; this is a floating-point diagnostic, not a validated regular-pencil or stability proof.

## D. Local continuous-band result

Interval band: `[7.4, 7.9] rad/s`; decimal precision: 40; absolute tolerance: `1e-4`; relative tolerance: `0.15`; maximum cells: 24; maximum depth: 8; block size: 58.

| Quantity | Predictor + verifier | Uniform full-order verifier |
|---|---:|---:|
| Runtime (median of 5 observations) | 12.067 s | 12.041 s |
| Cells | 11 | 10 |
| Point evaluations | 14 | 14 |
| Subdivisions | 3 | 4 |
| Lower bound | 0.00278397076388502146556 | 0.00278159025725062910153 |
| Upper bound | 0.00322708623858251382308 | 0.00326001194976005317481 |
| Gap | 0.00044311547469749235752 | 0.00047842169250942407328 |
| Target gap | 0.00051759561458275320917 | 0.00051723853858759435458 |
| Certified | yes | yes |
| Target met | yes | yes |

The local adaptive predictor converged to a reduced candidate near `7.66853 rad/s`. A wider-band predictor run (`[4,10] rad/s`, 30-dimensional basis budget) identifies four internal candidate branches near 5.676, 6.659, 7.669 and 8.012 rad/s. An independent full-order point sweep on 301 samples has local maxima near 5.68, 6.66, 7.66 and 8.02 rad/s. Both peak lists are diagnostic only; neither is an upper bound.

The algebraic Schur-complement reference reduces the 58-coordinate descriptor model to 20 differential coordinates. Across eight check frequencies, the descriptor and Schur-reduced transfer matrices agree to a maximum relative difference of about `6.3e-15`; the 20 finite generalized eigenvalues match to about `1.3e-14` under optimal pairing. These are floating-point consistency diagnostics, not interval proof steps.

The two local intervals are valid full-order finite-band enclosures. Across five timing observations per method, the hybrid runtime mean was 12.180 s and median 12.067 s; the uniform mean was 12.103 s and median 12.041 s. The timing differences are negligible relative to run-to-run variation, and the sample is too small to support a speedup claim. The hybrid did not demonstrate a computational advantage; the slightly narrower interval comes at essentially the same cost and with one additional final cell.

## E. Wider-band diagnostic

Two coarse full-band pilots on `[4,10] rad/s` give gap-free interval covers but cannot certify every cell. In the 8-cell base mesh pilot, three intervals have no positive verified interval lower bound at their current widths. In the 20-cell mesh pilot, three smaller intervals remain unresolved and several other cells have certified but excessively large gain upper bounds. A deeper 32-cell attempt did not return within the 240-second command limit. The adaptive predictor identifies peaks around 5.676, 6.659, 7.669 and 8.012 rad/s as ROM candidates, matching the four local maxima visible in the 301-point full-order sweep; this list is only a way to guide further partitioning. The verifier still needs to resolve all intervals, including between peaks.

The wider-band attempt was stopped as unresolved under the test budgets; no global H-infinity norm or global certificate is claimed.

## F. Tests

The five new tests cover:

1. IEEE39 reduced predictor candidates and explicit non-certificate labelling;
2. descriptor rank, finite and infinite generalized eigenvalues (ordinary floating-point structural diagnostic);
3. positive verified descriptor-aware relative perturbation bound on a local interval;
4. predictor-failure fallback to uniform full-order verification;
5. Schur-complement transfer/eigenvalue equivalence between the 58-coordinate descriptor realization and its 20-coordinate differential reference.

The broader archive regression tests also pass when run separately against the patched verifier: 32 main tests and 5 comparator tests. They are run separately to avoid Python top-level module-name collisions.

## G. Main conclusions and open research tasks

- The predictor-to-full-order-verifier architecture is implemented and safety-separated.
- The descriptor-relative perturbation bound improves local shifted-invertibility estimates when `||E||`-based Weyl bounds are too blunt.
- A local interval enclosure is demonstrated on a physically structured 58-coordinate descriptor model.
- The current hybrid partition heuristic has not reduced cost versus uniform verification.
- The full `[4,10]` band remains open because interval lower bounds and gain upper bounds are conservative near several resonant branches.
- The next model should be a full ANDES dynamic IEEE39 DAE. Its equilibrium Jacobian blocks can be exported from `fx, fy, gx, gy`; the dynamic and algebraic variables can then be linearized from that model rather than from the reduced classical approximation.
- A global H-infinity claim additionally requires validated regularity, stability, properness and a rigorous high-frequency tail.
