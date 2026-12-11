# Limitations, evidence boundaries and open research questions

This project is a research journey with meaningful intermediate results. It is not a finished production-grade global \(H_\infty\) solver.

## Claims that are currently supported

- Matrix-free and reduced-order resolvent estimates can be highly accurate on the documented sparse examples.
- Outward-rounded approximate-inverse residuals can establish shifted-invertibility lower bounds for the documented systems.
- The primal/dual residual workflow and interval-cell Taylor argument can produce a finite-band enclosure on the small MIMO example.
- The hybrid predictor/verifier architecture keeps approximation and certification logically separate: the reduced model proposes locations, while the original full-order operator is used in verification.
- A local interval was certified on the reduced 58-coordinate IEEE39 swing-network benchmark.

## Claims not established

- No general computational advantage of the hybrid predictor/verifier over uniform full-order verification has been shown. In the local IEEE39 band run, the hybrid required slightly more cells and comparable time.
- The complete \([4,10]\) rad/s band on the reduced IEEE39 model remains unresolved. Its sampled frequency response is diagnostic only.
- The large-scale adaptive/mixed-precision error monitor is conditional floating-point evidence, not a rigorous continuous-frequency certificate.
- The SMV-style comparison is not a faithful reproduction of the published certified structured-pencil method. Official HINORM/LINORM was not executed.
- A global \(H_\infty\) certificate for a singular descriptor pencil requires a verified treatment of regularity, finite and infinite eigenstructure, properness, stability and the out-of-band tail. The current native ANDES path does not supply these proofs.
- No native ANDES IEEE39 dynamic model has been executed in the environment in which this repository was assembled.

## Model boundaries

The M05 network case is a reduced classical swing-equation/lossless active-power model. It omits detailed subtransient machine states, excitation systems, governors, reactive-power dynamics and dynamic loads. Its assumptions are recorded in the benchmark source and report.

M06 implements an extraction harness for ANDES DAE blocks but was validated only using synthetic test fixtures and fake system interfaces. A real operating point, full Jacobians and mass matrix are still required.

## Next research tasks

1. Run the native ANDES dynamic case on a supported environment and validate equilibrium residuals, Jacobian dimensions, mass matrix and operating-point reproducibility.
2. Compare the exported full descriptor transfer against ANDES' Schur-reduced state matrix at independent complex frequencies.
3. Establish a verified regular-pencil/stability argument and the finite/infinite eigenstructure needed for a global descriptor transfer bound.
4. Improve interval preconditioning and local resolvent lower bounds to reduce conservative cells around resonance branches.
5. Establish a descriptor-specific out-of-band tail and attempt a full-band enclosure.
6. Compare against the official structured-pencil/rational-approximation implementations at matched tolerances and include all preprocessing and offline costs.
7. Consider a physically detailed load input model, including constant-power/current/impedance effects, rather than only additive injection ports.

Negative and unresolved results are retained. They are part of the scientific record, not problems to hide by substituting sampled maxima for certified bounds.
