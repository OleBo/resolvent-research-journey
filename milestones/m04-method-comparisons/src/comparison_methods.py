"""Reference comparators for resolvent H-infinity experiments.

This file intentionally separates:
  * a dense Hamiltonian-pencil threshold diagnostic (not a verified sparse
    implementation of Schwerdtner--Mengi--Voigt);
  * a transparent two-sided adaptive tangential rational-Krylov projection
    baseline (not a bit-for-bit reproduction of Druskin--Simoncini--Zaslavsky);
  * exact structured benchmark formulas for independent validation.

The implementations are research comparators, not production solvers.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
import time
from typing import Any

import numpy as np
import scipy.linalg as la
import scipy.optimize as opt
import scipy.sparse as sp
import scipy.sparse.linalg as spla


@dataclass
class ArnoldiRecord:
    order: int
    shift_omega: float
    rom_peak: float
    rom_peak_frequency: float
    relative_hinf_error: float
    max_grid_transfer_error: float
    right_dimension: int
    left_dimension: int
    shifted_factorizations: int
    shifted_rhs_solves: int
    elapsed_seconds: float


@dataclass
class ArnoldiResult:
    converged: bool
    reason: str
    true_hinf: float
    reduced_hinf: float
    relative_hinf_error: float
    order: int
    shifts: list[float]
    records: list[ArnoldiRecord]
    elapsed_seconds: float
    rom_A: np.ndarray | None
    rom_E: np.ndarray | None
    rom_B: np.ndarray | None
    rom_C: np.ndarray | None
    rom_D: np.ndarray | None

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        for k in ("rom_A", "rom_E", "rom_B", "rom_C", "rom_D"):
            if d[k] is not None:
                d[k] = {"shape": list(np.asarray(d[k]).shape)}
        return d


def make_oscillatory_chain(
    nblocks: int,
    damping: float = 1.0,
    coupling: float = 0.85,
    omega0: float = 1.2,
    io_scale: float = 2.0,
) -> tuple[sp.csr_matrix, sp.csr_matrix, np.ndarray, np.ndarray, np.ndarray]:
    """Real sparse MIMO chain with an exactly known H-infinity norm.

    A = I kron (-d I + omega0 J) + coupling S kron I_2,
    with S the first superdiagonal shift and J=[[0,-1],[1,0]].
    B injects at the last block and C observes the first block.

    The transfer matrix is io_scale**2 * coupling**(N-1) *
    ((s+d)I-omega0*J)**(-N). Its largest singular value is
      g(w) = io_scale**2 k**(N-1) /
             (d**2 + (abs(w)-omega0)**2)**(N/2),
    so ||H||_Hinf = io_scale**2 k**(N-1)/d**N, attained at w=+/-omega0.
    """
    if nblocks < 2:
        raise ValueError("nblocks must be >= 2")
    if damping <= 0 or coupling <= 0 or omega0 < 0 or io_scale <= 0:
        raise ValueError("invalid model parameters")
    J = np.array([[0.0, -1.0], [1.0, 0.0]])
    T = -damping * np.eye(2) + omega0 * J
    I = sp.eye(nblocks, format="csr", dtype=np.float64)
    S = sp.diags(np.ones(nblocks - 1), 1, shape=(nblocks, nblocks), format="csr")
    A = (sp.kron(I, sp.csr_matrix(T), format="csr")
         + coupling * sp.kron(S, sp.eye(2, format="csr"), format="csr"))
    E = sp.eye(2 * nblocks, format="csr", dtype=np.float64)
    B = np.zeros((2 * nblocks, 2), dtype=np.float64)
    B[-2:, :] = io_scale * np.eye(2)
    C = np.zeros((2, 2 * nblocks), dtype=np.float64)
    C[:, :2] = io_scale * np.eye(2)
    D = np.zeros((2, 2), dtype=np.float64)
    return A.tocsr(), E, B, C, D


def exact_chain_gain(omega: float, nblocks: int, damping: float,
                     coupling: float, omega0: float, io_scale: float) -> float:
    den = damping**2 + (abs(float(omega)) - omega0) ** 2
    return io_scale**2 * coupling ** (nblocks - 1) / den ** (nblocks / 2)


def exact_chain_hinf(nblocks: int, damping: float, coupling: float,
                     io_scale: float) -> float:
    return io_scale**2 * coupling ** (nblocks - 1) / damping**nblocks


def chain_operator_norm_upper(damping: float, coupling: float, omega0: float) -> float:
    """Analytic upper bound ||A||_2 <= ||T||_2 + coupling ||S||_2."""
    return float(np.hypot(damping, omega0) + coupling)


def chain_global_beta(damping: float, coupling: float, nblocks: int) -> float:
    """Exact lower bound for sigma_min(i*w I-A), all real w.

    Hermitian part of i*w I-A is dI - (k/2)(S+S^T) kron I2.
    The largest eigenvalue of (S+S^T)/2 is cos(pi/(N+1)).
    """
    return float(damping - coupling * np.cos(np.pi / (nblocks + 1)))


def chain_tail_upper(W: float, damping: float, coupling: float,
                     omega0: float, io_scale: float) -> float:
    """For |w|>=W>||A||, ||H(iw)|| <= ||C||||B||/(W-||A||)."""
    a_upper = chain_operator_norm_upper(damping, coupling, omega0)
    if W <= a_upper:
        return float("inf")
    return io_scale**2 / (W - a_upper)


def direct_transfer(A: sp.spmatrix, B: np.ndarray, C: np.ndarray,
                    D: np.ndarray, omega: float) -> np.ndarray:
    n = A.shape[0]
    M = (1j * omega) * sp.eye(n, format="csc", dtype=np.complex128) - A.astype(np.complex128).tocsc()
    lu = spla.splu(M)
    return C @ lu.solve(B) + D


def _append_orthonormal(Q: np.ndarray, x: np.ndarray,
                        tol: float = 1e-11) -> tuple[np.ndarray, bool]:
    """Twice-reorthogonalized append to an orthonormal column basis."""
    x = np.asarray(x, dtype=np.complex128).reshape(-1, 1)
    nx = la.norm(x)
    if nx == 0:
        return Q, False
    y = x.copy()
    if Q.size:
        y -= Q @ (Q.conj().T @ y)
        y -= Q @ (Q.conj().T @ y)
    ny = la.norm(y)
    if ny <= tol * nx:
        return Q, False
    q = y / ny
    return np.column_stack((Q, q)), True


def _biorthogonalize(V: np.ndarray, W: np.ndarray,
                     rank_tol: float = 1e-10) -> tuple[np.ndarray, np.ndarray]:
    if V.shape[1] == 0 or W.shape[1] == 0:
        raise la.LinAlgError("empty projection basis")
    G = W.conj().T @ V
    U, s, Vh = la.svd(G, full_matrices=False)
    if s.size == 0 or s[0] == 0:
        raise la.LinAlgError("singular cross Gram matrix")
    keep = s > rank_tol * s[0]
    if not np.any(keep):
        raise la.LinAlgError("cross Gram matrix numerically rank deficient")
    invsqrt = np.diag(1.0 / np.sqrt(s[keep]))
    Vr = V @ Vh.conj().T[:, keep] @ invsqrt
    Wr = W @ U[:, keep] @ invsqrt
    return Vr, Wr


def _rom_matrices(A: sp.csr_matrix, B: np.ndarray, C: np.ndarray,
                  D: np.ndarray, V: np.ndarray, W: np.ndarray):
    Vb, Wb = _biorthogonalize(V, W)
    Ar = Wb.conj().T @ (A @ Vb)
    Er = Wb.conj().T @ Vb
    Br = Wb.conj().T @ B
    Cr = C @ Vb
    return Ar, Er, Br, Cr, D.copy(), Vb, Wb


def _rom_transfer(Ar: np.ndarray, Er: np.ndarray, Br: np.ndarray,
                  Cr: np.ndarray, D: np.ndarray, omega: float) -> np.ndarray:
    s = 1j * float(omega)
    return Cr @ la.solve(s * Er - Ar, Br, assume_a="gen") + D


def _peak_on_grid(Ar, Er, Br, Cr, D, grid: np.ndarray) -> tuple[float, float, np.ndarray, np.ndarray]:
    vals = np.empty(grid.size)
    for i, w in enumerate(grid):
        H = _rom_transfer(Ar, Er, Br, Cr, D, float(w))
        vals[i] = la.svdvals(H)[0]
    idx = int(np.argmax(vals))
    lo = float(grid[max(0, idx - 1)])
    hi = float(grid[min(grid.size - 1, idx + 1)])
    if hi > lo:
        def obj(w):
            return -la.svdvals(_rom_transfer(Ar, Er, Br, Cr, D, w))[0]
        res = opt.minimize_scalar(obj, bounds=(lo, hi), method="bounded",
                                  options={"xatol": 1e-10, "maxiter": 80})
        wopt = float(res.x)
        gain = float(-res.fun)
    else:
        wopt = float(grid[idx]); gain = float(vals[idx])
    Hopt = _rom_transfer(Ar, Er, Br, Cr, D, wopt)
    U, s, Vh = la.svd(Hopt, full_matrices=False)
    return gain, wopt, U[:, 0], Vh.conj().T[:, 0]


def adaptive_tangential_rational_arnoldi(
    A: sp.spmatrix,
    B: np.ndarray,
    C: np.ndarray,
    D: np.ndarray,
    omega_band: tuple[float, float],
    true_hinf: float,
    *,
    max_steps: int = 12,
    gain_rtol: float = 1e-4,
    grid_size: int = 801,
    initial_omega: float = 0.0,
) -> ArnoldiResult:
    """Two-sided adaptive tangential rational-Krylov interpolation baseline.

    The reduced-model peak selects the next interpolation frequency. At that
    shift, the leading left/right singular directions determine tangential
    right and adjoint basis vectors. Real-system conjugate pairs are added.

    This is a transparent comparator inspired by adaptive tangential rational
    Krylov/model-reduction literature; it is not asserted to reproduce the
    exact Druskin--Simoncini shift-selection formula or a named software package.
    """
    t0 = time.perf_counter()
    A = A.astype(np.complex128).tocsr()
    B = np.asarray(B, dtype=np.complex128)
    C = np.asarray(C, dtype=np.complex128)
    D = np.asarray(D, dtype=np.complex128)
    n = A.shape[0]
    if A.shape != (n, n) or B.shape[0] != n or C.shape[1] != n:
        raise ValueError("incompatible model dimensions")
    lo, hi = omega_band
    grid = np.linspace(lo, hi, grid_size)
    V = np.empty((n, 0), dtype=np.complex128)
    W = np.empty((n, 0), dtype=np.complex128)
    shifts: list[float] = []
    records: list[ArnoldiRecord] = []
    factor_count = 0
    rhs_count = 0
    last_rom = (None, None, None, None, None)
    converged = False
    reason = "maximum adaptive steps reached"

    def add_shift(omega: float, u: np.ndarray | None = None,
                  v: np.ndarray | None = None) -> None:
        nonlocal V, W, factor_count, rhs_count
        s = 1j * float(omega)
        M = (s * sp.eye(n, format="csc", dtype=np.complex128)
             - A.tocsc())
        lu = spla.splu(M)
        factor_count += 1
        if u is None or v is None:
            H0 = C @ lu.solve(B) + D
            U0, _, Vh0 = la.svd(H0, full_matrices=False)
            u = U0[:, 0]
            v = Vh0.conj().T[:, 0]
        x = lu.solve(B @ v)
        y = lu.solve(C.conj().T @ u, trans="H")
        rhs_count += 2
        V, _ = _append_orthonormal(V, x)
        W, _ = _append_orthonormal(W, y)
        shifts.append(float(omega))
        if abs(omega) > 1e-10:
            # For real A,B,C,D, the negative-frequency tangential data are
            # the complex conjugates of the positive-frequency data.
            V, _ = _append_orthonormal(V, np.conjugate(x))
            W, _ = _append_orthonormal(W, np.conjugate(y))
            shifts.append(float(-omega))

    try:
        add_shift(initial_omega)
        for step in range(max_steps):
            Ar, Er, Br, Cr, Dr, Vb, Wb = _rom_matrices(A, B, C, D, V, W)
            last_rom = (Ar, Er, Br, Cr, Dr)
            peak, wpeak, u, v = _peak_on_grid(Ar, Er, Br, Cr, Dr, grid)
            # Independent validation on a dense grid against the supplied
            # exact/reference H-infinity value; this is a benchmark metric,
            # not part of the adaptive algorithm's shift selection.
            grid_gain = np.array([
                la.svdvals(_rom_transfer(Ar, Er, Br, Cr, Dr, float(w)))[0]
                for w in grid
            ])
            rom_peak_sample = float(np.max(grid_gain))
            relerr = abs(peak - true_hinf) / max(true_hinf, np.finfo(float).tiny)
            # Full-transfer grid error is measured separately and is expensive;
            # this comparator uses analytic benchmark values in the driver.
            rec = ArnoldiRecord(
                order=int(Ar.shape[0]), shift_omega=float(wpeak),
                rom_peak=float(peak), rom_peak_frequency=float(wpeak),
                relative_hinf_error=float(relerr), max_grid_transfer_error=float("nan"),
                right_dimension=int(V.shape[1]), left_dimension=int(W.shape[1]),
                shifted_factorizations=int(factor_count), shifted_rhs_solves=int(rhs_count),
                elapsed_seconds=float(time.perf_counter() - t0),
            )
            records.append(rec)
            if relerr <= gain_rtol:
                converged = True
                reason = "reduced H-infinity peak met requested relative gain tolerance"
                break
            if Ar.shape[0] >= n:
                reason = "projection reached full state dimension"
                break
            # Recompute the full transfer at the reduced-model peak, then use
            # its dominant singular directions for tangential interpolation.
            s = 1j * wpeak
            M = (s * sp.eye(n, format="csc", dtype=np.complex128) - A.tocsc())
            lu = spla.splu(M)
            factor_count += 1
            Hfull = C @ lu.solve(B) + D
            Ufull, _, Vhfull = la.svd(Hfull, full_matrices=False)
            add_shift(wpeak, Ufull[:, 0], Vhfull.conj().T[:, 0])
    except (la.LinAlgError, RuntimeError, ValueError) as exc:
        reason = f"rational Arnoldi breakdown: {exc}"

    elapsed = time.perf_counter() - t0
    if last_rom[0] is not None:
        Ar, Er, Br, Cr, Dr = last_rom
        # Evaluate a fresh final peak for the result.
        try:
            reduced_peak, _, _, _ = _peak_on_grid(Ar, Er, Br, Cr, Dr, grid)
        except Exception:
            reduced_peak = float("nan")
    else:
        reduced_peak = float("nan")
    relative = abs(reduced_peak - true_hinf) / max(true_hinf, np.finfo(float).tiny)
    return ArnoldiResult(
        converged, reason, float(true_hinf), float(reduced_peak), float(relative),
        0 if last_rom[0] is None else int(last_rom[0].shape[0]), shifts, records,
        float(elapsed), *last_rom,
    )


def hamiltonian_threshold_test(
    A: np.ndarray | sp.spmatrix,
    B: np.ndarray,
    C: np.ndarray,
    gamma: float,
    *,
    imag_axis_tolerance: float = 1e-9,
) -> tuple[bool, float, float]:
    """Dense Hamiltonian imaginary-axis test for standard stable D=0 systems.

    For E=I and D=0, imaginary-axis eigenvalues of
      H_gamma = [[A, BB^T/gamma],[-C^T C/gamma,-A^T]]
    encode frequencies at which a transfer singular value equals gamma.

    Returns (detected_on_axis, min_abs_real_part, elapsed). This is a dense
    eigensolver reference baseline, NOT the structure-preserving sparse
    shift-and-invert Arnoldi implementation in Schwerdtner--Mengi--Voigt.
    """
    t0 = time.perf_counter()
    A0 = A.toarray() if sp.issparse(A) else np.asarray(A)
    A0 = np.asarray(A0, dtype=np.float64)
    B0 = np.asarray(B, dtype=np.float64)
    C0 = np.asarray(C, dtype=np.float64)
    if np.any(np.asarray(B0).imag if np.iscomplexobj(B0) else False):
        raise ValueError("this baseline currently requires real data")
    if np.any(np.asarray(C0).imag if np.iscomplexobj(C0) else False):
        raise ValueError("this baseline currently requires real data")
    if gamma <= 0:
        raise ValueError("gamma must be positive")
    H = np.block([
        [A0, (B0 @ B0.T) / gamma],
        [-(C0.T @ C0) / gamma, -A0.T],
    ])
    eig = la.eigvals(H, check_finite=False, overwrite_a=True)
    min_real = float(np.min(np.abs(eig.real)))
    return min_real <= imag_axis_tolerance, min_real, float(time.perf_counter() - t0)


def hamiltonian_hinf_bisection(
    A: np.ndarray | sp.spmatrix,
    B: np.ndarray,
    C: np.ndarray,
    lower: float,
    upper: float,
    *,
    rel_tol: float = 1e-6,
    imag_axis_tolerance: float = 1e-9,
    max_iter: int = 60,
) -> dict[str, Any]:
    """Dense Hamiltonian threshold bisection; result is diagnostic, not proof."""
    t0 = time.perf_counter()
    lo, hi = float(lower), float(upper)
    if not 0 < lo < hi:
        raise ValueError("require 0 < lower < upper")
    rows = []
    ntests = 0
    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        on_axis, min_real, elapsed = hamiltonian_threshold_test(
            A, B, C, mid, imag_axis_tolerance=imag_axis_tolerance)
        ntests += 1
        rows.append({"gamma": mid, "imaginary_axis_detected": on_axis,
                     "min_abs_real_part": min_real, "elapsed_seconds": elapsed})
        if on_axis:
            lo = mid
        else:
            hi = mid
        if hi - lo <= rel_tol * max(hi, 1.0):
            break
    return {
        "lower": lo, "upper": hi,
        "relative_width": (hi - lo) / max(hi, 1.0),
        "tests": ntests,
        "elapsed_seconds": float(time.perf_counter() - t0),
        "imag_axis_tolerance": imag_axis_tolerance,
        "classification": "dense floating-point Hamiltonian eigenvalue diagnostic; not interval-certified",
        "history": rows,
    }
