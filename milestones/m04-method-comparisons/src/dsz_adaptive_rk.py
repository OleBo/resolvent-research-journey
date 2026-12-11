"""Reference implementation of the adaptive tangential rational Krylov strategy
of Druskin, Simoncini & Zaslavsky (2014), Algorithm 1, for stable standard
systems. It is a transparent Python reimplementation, not the authors' code.

The shift is selected by maximizing the projected MIMO residual norm over a
sampled boundary of the convex hull of mirrored reduced Ritz values and two
initial spectral-region estimates. The tangential direction is the leading
right singular vector of that residual. Complex shifts are added with their
conjugates to preserve a real-system invariant subspace.
"""
from __future__ import annotations
import time
from dataclasses import dataclass, asdict
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial import ConvexHull
from scipy.optimize import minimize_scalar

@dataclass
class DSZStep:
    basis_dimension: int
    selected_shift: complex
    residual_score: float
    added_directions: int
    cumulative_factorizations: int
    reduced_hinf: float
    reduced_peak_frequency: float
    relative_hinf_error: float
    elapsed_seconds: float


def _append_qr(V: np.ndarray, X: np.ndarray, tol: float = 1e-12) -> np.ndarray:
    X = np.asarray(X, dtype=np.complex128)
    if X.ndim == 1:
        X = X[:, None]
    if V.size:
        X = X - V @ (V.conj().T @ X)
        X = X - V @ (V.conj().T @ X)
    if X.size == 0:
        return V
    U, s, _ = la.svd(X, full_matrices=False)
    keep = s > tol * max(1.0, s[0] if s.size else 1.0)
    if not np.any(keep):
        return V
    Q = U[:, keep]
    return np.column_stack((V, Q)) if V.size else Q


def _boundary_samples(points: np.ndarray, samples_per_edge: int = 24) -> np.ndarray:
    points = np.asarray(points, dtype=np.complex128)
    xy = np.column_stack((points.real, points.imag))
    xy = np.unique(np.round(xy, 13), axis=0)
    if xy.shape[0] < 3:
        return points
    try:
        hull = ConvexHull(xy)
        vertices = xy[hull.vertices]
    except Exception:
        # Degenerate spectral hull: use the supplied points as candidates.
        return points
    candidates = []
    for i in range(len(vertices)):
        p = vertices[i]
        q = vertices[(i + 1) % len(vertices)]
        for t in np.linspace(0.0, 1.0, samples_per_edge, endpoint=False):
            candidates.append((1-t)*p + t*q)
    out = np.asarray(candidates)
    z = out[:, 0] + 1j*out[:, 1]
    # The reflected stable spectrum should lie in the open right half-plane.
    z = z[z.real > 1e-10]
    return z if z.size else points


def _rom_peak(A, B, C, D, V, band, grid_size=501):
    Ar = V.conj().T @ (A @ V)
    Br = V.conj().T @ B
    Cr = C @ V
    lo, hi = band
    grid = np.linspace(lo, hi, grid_size)
    vals = np.empty(grid.size)
    def H(w):
        return Cr @ la.solve(1j*w*np.eye(Ar.shape[0])-Ar, Br) + D
    for j,w in enumerate(grid):
        vals[j] = la.svdvals(H(w))[0]
    j = int(np.argmax(vals))
    a, b = grid[max(0,j-1)], grid[min(grid.size-1,j+1)]
    if b > a:
        opt = minimize_scalar(lambda w: -la.svdvals(H(w))[0], bounds=(a,b), method='bounded',
                              options={'xatol':1e-10,'maxiter':80})
        gain = float(-opt.fun)
        wopt = float(opt.x)
    else:
        gain = float(vals[j])
        wopt = float(grid[j])
    return gain, wopt


def adaptive_dsz_trksm(A, B, C, D, band, true_hinf, *,
                       max_basis=80, gain_rtol=1e-5,
                       initial_shift=0.0+0.0j,
                       spectral_seed=1.0+1.2j,
                       samples_per_edge=24,
                       grid_size=501):
    """Adaptive tangential rational Krylov, following DSZ Algorithm 1.

    The pole/direction selection uses the DSZ residual maximization criterion
    over a discretized boundary of the convex hull of mirrored reduced Ritz
    values and two initial spectral-region estimates. The compact residual
    formula from Proposition 4.2 is used, reducing the pole search to p-by-p
    matrix calculations. Complex shifts are added with conjugate directions.

    `true_hinf` is used only for post-hoc benchmark reporting and optional
    stopping. Set gain_rtol=0 to force the requested maximum basis dimension;
    in that mode the known norm does not affect the algorithm's decisions.
    """
    t0 = time.perf_counter()
    A = sp.csc_matrix(A, dtype=np.complex128)
    B = np.asarray(B, dtype=np.complex128)
    C = np.asarray(C, dtype=np.complex128)
    D = np.asarray(D, dtype=np.complex128)
    n, p = B.shape
    I = sp.eye(n, format='csc', dtype=np.complex128)
    factorizations = 0
    solves = 0

    # Algorithm 1: initial full block V_1 = QR((A-s_0 I)^(-1) B).
    lu = spla.splu(A - initial_shift*I)
    factorizations += 1
    K = np.asarray(lu.solve(B), dtype=np.complex128)
    solves += p
    V = _append_qr(np.empty((n, 0), dtype=np.complex128), K)
    # D_m stores the tangential directions that generated the columns of K.
    Dm = np.eye(p, dtype=np.complex128)
    shifts = [complex(initial_shift)] * p
    records = []

    while V.shape[1] < max_basis:
        step_t = time.perf_counter()
        AV = A @ V
        T = V.conj().T @ AV
        VB = V.conj().T @ B

        # K = V R. R need not be explicitly triangular for the compact
        # residual formula, provided it is nonsingular and the factorization
        # is evaluated consistently.
        R = V.conj().T @ K
        try:
            # Thin QR of the input block orthogonal to the current space.
            Bperp = B - V @ VB
            QL, L = la.qr(Bperp, mode='economic', pivoting=False)
            # Deflate numerically negligible columns of the residual block.
            if L.size:
                Uq, svL, VhL = la.svd(L, full_matrices=False)
                rank = int(np.sum(svL > 1e-13 * max(1.0, svL[0]))) if svL.size else 0
            else:
                rank = 0
            if rank == 0:
                break
            QL = QL[:, :rank]
            L = Uq[:, :rank] @ np.diag(svL[:rank]) @ VhL[:rank, :]
        except la.LinAlgError:
            break

        points = list(-la.eigvals(T)) + [initial_shift, np.conj(initial_shift),
                                          spectral_seed, np.conj(spectral_seed)]
        candidates = _boundary_samples(np.asarray(points), samples_per_edge)
        if candidates.size == 0:
            break
        best_score = -np.inf
        best_s = None
        best_d = None
        for z in candidates:
            z = complex(z)
            try:
                Y = la.solve(T - z*np.eye(T.shape[0]), VB, assume_a='gen')
                Z = la.solve(R, Y, assume_a='gen')
            except la.LinAlgError:
                continue
            small_residual = L @ (Dm @ Z - np.eye(p, dtype=np.complex128))
            Ures, sres, Vhres = la.svd(small_residual, full_matrices=False)
            score = float(sres[0]) if sres.size else 0.0
            if score > best_score:
                best_score = score
                best_s = z
                best_d = Vhres.conj().T[:, 0]

        if best_s is None or best_score <= 1e-14:
            break

        # Tangential update v=(A-sI)^(-1) B d.
        lu = spla.splu(A - best_s*I)
        factorizations += 1
        v = np.asarray(lu.solve(B @ best_d), dtype=np.complex128)
        solves += 1
        Vnew = _append_qr(V, v)
        raw_cols = [v]
        dir_cols = [best_d]
        added = Vnew.shape[1] - V.shape[1]
        if abs(best_s.imag) > 1e-10:
            vconj = np.conj(v)
            Vnew2 = _append_qr(Vnew, vconj)
            if Vnew2.shape[1] > Vnew.shape[1]:
                raw_cols.append(vconj)
                dir_cols.append(np.conj(best_d))
                Vnew = Vnew2
        added = Vnew.shape[1] - V.shape[1]
        if added == 0:
            break
        K = np.column_stack((K, *raw_cols))
        Dm = np.column_stack((Dm, *dir_cols))
        V = Vnew
        shifts.append(best_s)
        if abs(best_s.imag) > 1e-10 and len(raw_cols) == 2:
            shifts.append(np.conj(best_s))

        gain, peak_frequency = _rom_peak(A, B, C, D, V, band, grid_size=grid_size)
        relerr = abs(gain-true_hinf)/true_hinf
        records.append(DSZStep(V.shape[1], best_s, best_score, added,
                               factorizations, gain, peak_frequency, relerr,
                               time.perf_counter()-step_t))
        if gain_rtol > 0 and relerr <= gain_rtol:
            break

    elapsed = time.perf_counter()-t0
    return {
        'converged_posthoc': bool(records and records[-1].relative_hinf_error <= gain_rtol)
                             if gain_rtol > 0 else None,
        'basis_dimension': int(V.shape[1]),
        'reduced_hinf': float(records[-1].reduced_hinf if records else 0.0),
        'reduced_peak_frequency': float(records[-1].reduced_peak_frequency if records else 0.0),
        'relative_hinf_error': float(records[-1].relative_hinf_error if records else np.inf),
        'factorizations': int(factorizations),
        'shifted_rhs_solves': int(solves),
        'selected_shifts': [(float(s.real), float(s.imag)) for s in shifts],
        'steps': [asdict(r) for r in records],
        'elapsed_seconds': float(elapsed),
        'algorithm_note': 'DSZ residual-driven adaptive tangential RKS reimplementation; uses compact Proposition 4.2 residual formula, sampled convex-hull boundary, one principal direction per pole, and conjugate closure. It is not the authors\' original software.',
    }
