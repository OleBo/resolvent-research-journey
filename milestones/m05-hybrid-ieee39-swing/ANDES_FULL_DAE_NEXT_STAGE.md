# Next-stage protocol: full ANDES IEEE39 DAE export and validation

This protocol describes the next benchmark upgrade. It is not yet implemented or executed in the current environment. The current benchmark remains the reduced classical swing/algebraic network model described in `README.md`.

## 1. Obtain and solve the detailed dynamic case

Use an ANDES IEEE39 case with explicit dynamic data for the synchronous generators and the chosen controls/loads (for example generator transient/subtransient models, excitation systems, turbine governors and dynamic loads). Record the exact ANDES release, case file checksums, dynamic data file, solver options, operating point and all model enable/disable flags. Do not mix the static `ieee39.raw` operating point with a separate dynamic case without checking parameter consistency and base conversions. The current reduced benchmark assumes the retained lossless linearized equations are balanced at the base point; it does not claim exact residual consistency with every RAW load record.

The current environment used for this prototype did not have ANDES installed, so a native `ss.dae` extraction has not yet been run.

## 2. Linearize the native DAE

ANDES documents its DAE in the form

\[
  T_f\dot x=f(x,y,u),\qquad 0=g(x,y,u),
\]

with sparse Jacobian blocks `fx`, `fy`, `gx`, `gy`. At a converged equilibrium \((x_0,y_0,u_0)\), extract the sparse blocks

\[
 f_x,\ f_y,\ g_x,\ g_y,
\]

and form

\[
E=\begin{bmatrix}T_f&0\\0&0\end{bmatrix},\qquad
A=\begin{bmatrix}f_x&f_y\\g_x&g_y\end{bmatrix}.
\]

For declared exogenous disturbance channels `u`, derive the input matrix from

\[
B=\begin{bmatrix}f_u\\g_u\end{bmatrix},
\]

using analytic model derivatives, automatic differentiation, or a separately validated derivative construction. Avoid treating finite-difference input columns as exact model data without a truncation/roundoff enclosure. Define outputs as `o=h(x,y,u)` and extract

\[
C=\begin{bmatrix}h_x&h_y\end{bmatrix},\qquad D=h_u.
\]

The sign convention above follows the ANDES residual convention `M xdot=f`, `0=g`; check the actual library Jacobians against finite-difference diagnostics at the selected equilibrium before using them.

## 3. Descriptor index and Schur complement

If `gy` is nonsingular, the linearized DAE is index-1 in the semi-explicit form. Eliminate algebraic variables:

\[
 y=-g_y^{-1}(g_xx+g_uu).
\]

Then define

\[
\begin{aligned}
A_s&=f_x-f_yg_y^{-1}g_x, & B_s&=f_u-f_yg_y^{-1}g_u,\\
C_s&=h_x-h_yg_y^{-1}g_x, & D_s&=h_u-h_yg_y^{-1}g_u.
\end{aligned}
\]

The transfer becomes

\[
H(s)=C_s(sT_f-A_s)^{-1}B_s+D_s.
\]

This gives an independent reduced transfer reference and an explicit high-frequency feedthrough `D_s`. If `gy` is singular, do not use this elimination: run a descriptor staircase/Kronecker-like analysis and establish pencil regularity and index first. Any conditioning or nonsingularity claim used in proof must itself be validated.

For nonsingular differential mass matrix `Tf`, set `A_d=Tf^{-1}A_s` and `B_d=Tf^{-1}B_s`. If a verified norm is available and `|omega| > ||A_d||_2`, then

\[
\|H(i\omega)\|_2\leq \|D_s\|_2+
\frac{\|C_s\|_2\|B_d\|_2}{|\omega|-\|A_d\|_2}.
\]

This is a candidate tail estimate; all matrix norms and transformations must be outwardly bounded to use it as a certificate.

## 4. Inputs and outputs should have a physical interpretation

Recommended first input channels:

- active-power load disturbances at selected buses or load groups;
- generator mechanical-power reference perturbations;
- selected excitation-reference perturbations.

Recommended outputs:

- generator speed/frequency deviations;
- selected bus voltage-angle or voltage-magnitude deviations;
- tie-line active-power deviations.

Apply physical unit scaling and positive-definite input/output weights before interpreting the largest singular value. Keep the chosen disturbance channels and output sensor set fixed and publish them with the benchmark. Distinguish a physically meaningful I/O gain from an arbitrary state-resolvent norm.

## 5. Required checks before running the verifier

1. Newton equilibrium residuals for both `f` and `g`.
2. Jacobian directional derivative checks for `fx, fy, gx, gy`, `fu, gu`, `hx, hy, hu`.
3. Sparsity pattern and matrix checksums.
4. Index-1 check through validated `gy` nonsingularity, or descriptor staircase analysis if higher index.
5. Regularity of `(A,E)` and finite/infinite eigenstructure diagnostics; validated proof if a global result is claimed.
6. Finite pole stability and properness, including the descriptor infinite structure.
7. Transfer equality between full descriptor solve and Schur-reduced standard system at independent frequencies.
8. Full-order interval certificates for local bands, followed by a validated tail bound before a global H-infinity claim.

## 6. Baseline comparison

Use the same full-order matrices, I/O channels, frequency interval, precision, and enclosure tolerance for:

- uniform verifier partition;
- predictor-guided partition;
- a structured-pencil/eigenvalue-exclusion global H-infinity method where executable and faithful.

Account for predictor construction, all full-order validation and interval verification, matrix factorization/reuse, peak search, and memory. Report failure to certify as a first-class outcome. Never count the ROM's peak estimate as a proof result.
