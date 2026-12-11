# Descriptor linearization and I/O channel derivation

## 1. DAE sign convention

ANDES documents its dynamic equations as

\[
T_f\dot x=f(x,y,u),\qquad 0=g(x,y,u).
\]

Linearizing at a solved equilibrium gives

\[
T_f\,\Delta\dot x=f_x\Delta x+f_y\Delta y+f_u\Delta u,
\]
\[
0=g_x\Delta x+g_y\Delta y+g_u\Delta u.
\]

With \(z=(\Delta x,\Delta y)\), this is exactly

\[
E\dot z=Az+Bu,
\quad
E=\begin{bmatrix}T_f&0\\0&0\end{bmatrix},
\quad
A=\begin{bmatrix}f_x&f_y\\g_x&g_y\end{bmatrix},
\quad
B=\begin{bmatrix}f_u\\g_u\end{bmatrix}.
\]

The resolvent transfer is

\[
H(s)=C(sE-A)^{-1}B+D.
\]

The sign of the algebraic input block is not an arbitrary extra minus sign: it is the derivative \(g_u\) in the equation \(0=g\), after writing the dynamics as \((sE-A)z=Bu\).

## 2. Active-load perturbations

The ANDES Bus model identifies its power-balance convention as load minus injection. We define an independent additive active-load disturbance port \(u_j\) at bus \(b_j\), in per unit on the system base. By definition, this port is added directly to the active-power algebraic residual, so

\[
\frac{\partial g_{a(b_j)}}{\partial u_j}=+1.
\]

The exported input column therefore has a single `+1` in the `Bus.a` residual row for that bus. This is a declared exogenous load-disturbance port, not automatically the derivative with respect to the static PQ parameter `p0`. ANDES' PQ model may redistribute the load between constant-power, constant-current and constant-impedance components before TDS; a `p0` sensitivity requires differentiating those configured conversion equations at the operating point. Dynamic load models and governor/exciter reference perturbations likewise require their own explicit ports.

## 3. Speed outputs

For each selected synchronous generator, output is its speed deviation:

\[
o_j=\Delta\omega_j.
\]

It is a direct state coordinate, so its row in `C` is a unit selector at the state address exposed by the model's `omega` variable. No direct feedthrough exists, hence `D=0` for these outputs. The exporter finds these selectors in the registered synchronous-generator group and rejects duplicate or out-of-range addresses.

## 4. Zero-mass states

A zero entry in `Tf` does not mean the corresponding variable is absent. Its equation is algebraic. The reference Schur reduction therefore groups together zero-`Tf` state coordinates and the original algebraic variables. If this combined block is nonsingular, ordinary block elimination yields a reduced standard differential system and a Schur transfer reference. The numerical factorization is used only as a consistency diagnostic; rigorous index-1 verification requires a validated nonsingularity bound for the combined block.

## 5. Proof boundary

The interval verifier can prove an enclosure for the transfer function of the exact stored coefficient matrices (the binary64 values are treated as exact rationals/decimals in the verification arithmetic). This is not yet a proof for the nonlinear ANDES physical model. To lift the result to that model, one must also enclose the operating point, Jacobians, disturbance derivatives, output derivatives, descriptor pencil structure and stability data.

## 6. ANDES Jacobian model set

After `TDS.init()`, refresh Jacobian values using `system.j_update(system.exist.pflow_tds)`. The TDS model set includes static power-flow network/load equations that remain in the DAE as well as dynamic states. Calling the Jacobian updater with only `system.exist.tds` can omit PFlow-enabled models that are not independently TDS-flagged.
