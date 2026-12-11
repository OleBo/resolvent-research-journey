"""Adaptive rational-Krylov peak prediction + full-order interval verification.

The reduced model is used *only* to propose frequency breakpoints.  No ROM
transfer values, residuals, peak estimates, or reduced error indicators enter
the certificate arithmetic.  The verifier always receives the original
full-order (A, E, B, C, D) and covers the complete requested frequency band.

This is a Galerkin tangential rational-Krylov predictor, not the DSZ algorithm
or the authors' software.  The independent interval verifier is the
outward-rounded full-order implementation copied from the prototype archive.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any, Sequence
import warnings

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks

try:
    from .certified_gain_band import GainBandCertificate, certify_maximum_gain_on_band
except ImportError:  # standalone script usage
    from certified_gain_band import GainBandCertificate, certify_maximum_gain_on_band


@dataclass(frozen=True)
class PredictedPeak:
    frequency: float
    reduced_gain: float
    grid_index: int
    kind: str = "local_maximum"


@dataclass(frozen=True)
class PredictorResult:
    status: str
    band: tuple[float, float]
    basis_dimension: int
    iterations: int
    reduced_grid_size: int
    peaks: tuple[PredictedPeak, ...]
    reduced_gain_history: tuple[float, ...]
    peak_frequency_history: tuple[float, ...]
    solve_count: int
    message: str

    def to_json_dict(self) -> dict[str, Any]:
        return {
            "status": self.status,
            "band": list(self.band),
            "basis_dimension": self.basis_dimension,
            "iterations": self.iterations,
            "reduced_grid_size": self.reduced_grid_size,
            "peaks": [asdict(p) for p in self.peaks],
            "reduced_gain_history": list(self.reduced_gain_history),
            "peak_frequency_history": list(self.peak_frequency_history),
            "solve_count": self.solve_count,
            "message": self.message,
            "role": "frequency prediction only; not a certificate",
        }


def _orthogonal_append(
    V: np.ndarray,
    X: np.ndarray,
    *,
    tolerance: float = 1e-11,
) -> np.ndarray:
    """Append numerically independent columns using two-pass MGS + SVD."""
    X = np.asarray(X, dtype=np.complex128)
    if X.ndim == 1:
        X = X[:, None]
    if X.size == 0:
        return V
    R = X.copy()
    if V.size:
        for _ in range(2):
            R -= V @ (V.conj().T @ R)
    U, s, _ = la.svd(R, full_matrices=False, check_finite=True)
    if not s.size:
        return V
    scale = max(float(s[0]), np.finfo(float).tiny)
    keep = s > tolerance * scale
    if not np.any(keep):
        return V
    Q = U[:, keep]
    return np.column_stack((V, Q)) if V.size else Q


class AdaptiveTangentialRKPredictor:
    """Frequency-focused Galerkin rational-Krylov predictor for descriptor pencils.

    Parameters are prediction budgets, not proof tolerances.  A predictor
    failure or an unconverged ROM never prevents the independent verifier
    from running over its baseline full-band cover.
    """

    def __init__(
        self,
        *,
        max_basis: int = 36,
        max_iterations: int = 12,
        grid_size: int = 401,
        peak_count: int = 4,
        peak_rtol: float = 2e-4,
        frequency_rtol: float = 2e-3,
        rank_tolerance: float = 1e-11,
    ) -> None:
        if max_basis < 1 or max_iterations < 0 or grid_size < 21 or peak_count < 1:
            raise ValueError("invalid predictor budget")
        self.max_basis = int(max_basis)
        self.max_iterations = int(max_iterations)
        self.grid_size = int(grid_size)
        self.peak_count = int(peak_count)
        self.peak_rtol = float(peak_rtol)
        self.frequency_rtol = float(frequency_rtol)
        self.rank_tolerance = float(rank_tolerance)

    @staticmethod
    def _as_csc(M: sp.spmatrix | np.ndarray, name: str) -> sp.csc_matrix:
        S = sp.csc_matrix(M, dtype=np.complex128)
        S.sum_duplicates()
        S.eliminate_zeros()
        if S.shape[0] != S.shape[1] or not np.all(np.isfinite(S.data)):
            raise ValueError(f"{name} must be finite and square")
        return S

    def _snapshot(
        self,
        A: sp.csc_matrix,
        E: sp.csc_matrix,
        B: np.ndarray,
        omega: float,
        direction: np.ndarray,
    ) -> np.ndarray:
        shifted = (1j * float(omega)) * E - A
        lu = spla.splu(shifted)
        return lu.solve(B @ np.asarray(direction, dtype=np.complex128))

    @staticmethod
    def _reduced_matrices(A, E, B, C, D, V):
        AV = A @ V
        EV = E @ V
        Ar = V.conj().T @ AV
        Er = V.conj().T @ EV
        Br = V.conj().T @ B
        Cr = C @ V
        return Ar, Er, Br, Cr, D

    @staticmethod
    def _transfer(omega, Ar, Er, Br, Cr, D):
        Mr = 1j * float(omega) * Er - Ar
        # A reduced pencil may be ill-conditioned at some sampled frequencies.
        # Such a value is a predictor diagnostic only; it is never passed to
        # the verifier.  Retain finite solves and let the full-order interval
        # stage decide the certificate.  Exact singularity still raises.
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", la.LinAlgWarning)
            Xr = la.solve(Mr, Br, assume_a="gen", check_finite=True)
        return Cr @ Xr + D

    def _evaluate(self, matrices, grid):
        Ar, Er, Br, Cr, D = matrices
        gains = np.empty(grid.size, dtype=float)
        for j, w in enumerate(grid):
            Hj = self._transfer(float(w), Ar, Er, Br, Cr, D)
            gains[j] = float(la.svdvals(Hj, check_finite=True)[0])
        if not np.all(np.isfinite(gains)):
            raise FloatingPointError("non-finite reduced transfer gain")
        return gains

    def _peak_candidates(self, matrices, grid, gains) -> tuple[PredictedPeak, ...]:
        local, _ = find_peaks(gains, prominence=max(1e-12, 1e-7 * float(np.max(gains))))
        idxs = set(int(i) for i in local)
        idxs.update((0, int(grid.size - 1), int(np.argmax(gains))))
        refined: list[PredictedPeak] = []
        for i in idxs:
            if i == 0 or i == grid.size - 1:
                refined.append(PredictedPeak(float(grid[i]), float(gains[i]), i, "band_endpoint"))
                continue
            a, b = float(grid[i - 1]), float(grid[i + 1])
            try:
                opt = minimize_scalar(
                    lambda w: -float(la.svdvals(self._transfer(w, *matrices), check_finite=True)[0]),
                    bounds=(a, b), method="bounded", options={"xatol": 1e-9, "maxiter": 80},
                )
                w_star = float(opt.x)
                gain_star = float(-opt.fun)
                if np.isfinite(gain_star):
                    refined.append(PredictedPeak(w_star, gain_star, i))
                else:
                    refined.append(PredictedPeak(float(grid[i]), float(gains[i]), i))
            except Exception:
                refined.append(PredictedPeak(float(grid[i]), float(gains[i]), i))
        refined.sort(key=lambda p: p.reduced_gain, reverse=True)
        # Merge peaks closer than one grid cell to avoid duplicate breakpoints.
        merged: list[PredictedPeak] = []
        min_sep = float(grid[1] - grid[0])
        for p in refined:
            if all(abs(p.frequency - q.frequency) > min_sep for q in merged):
                merged.append(p)
            if len(merged) >= self.peak_count:
                break
        return tuple(merged)

    def predict(
        self,
        A: sp.spmatrix | np.ndarray,
        E: sp.spmatrix | np.ndarray | None,
        B: np.ndarray,
        C: np.ndarray,
        D: np.ndarray | None,
        band: tuple[float, float],
    ) -> PredictorResult:
        lo, hi = map(float, band)
        if not np.isfinite(lo) or not np.isfinite(hi) or not lo < hi:
            raise ValueError("band must satisfy finite omega_min < omega_max")
        A0 = self._as_csc(A, "A")
        n = A0.shape[0]
        E0 = sp.eye(n, format="csc", dtype=np.complex128) if E is None else self._as_csc(E, "E")
        if E0.shape != A0.shape:
            raise ValueError("A and E shape mismatch")
        B0 = np.asarray(B, dtype=np.complex128)
        C0 = np.asarray(C, dtype=np.complex128)
        if B0.ndim != 2 or B0.shape[0] != n or C0.ndim != 2 or C0.shape[1] != n:
            raise ValueError("B and C dimensions do not match A")
        D0 = np.zeros((C0.shape[0], B0.shape[1]), complex) if D is None else np.asarray(D, dtype=np.complex128)
        if D0.shape != (C0.shape[0], B0.shape[1]):
            raise ValueError("D dimensions do not match B and C")

        real_data = all(np.max(np.abs(M.imag), initial=0.0) < 1e-14 for M in (A0.data, E0.data, B0, C0, D0))
        center = lo + 0.5 * (hi - lo)
        V = np.zeros((n, 0), dtype=np.complex128)
        solve_count = 0
        # Initial block snapshot at the band centre ensures all input channels
        # are represented before tangential adaptation starts.
        seed_directions = np.eye(B0.shape[1], dtype=np.complex128)
        Xseed = self._snapshot(A0, E0, B0, center, seed_directions)
        solve_count += 1
        V = _orthogonal_append(V, Xseed, tolerance=self.rank_tolerance)
        if real_data and abs(center) > 0:
            V = _orthogonal_append(V, np.conjugate(Xseed), tolerance=self.rank_tolerance)
        if V.shape[1] > self.max_basis:
            V = V[:, : self.max_basis]

        grid = np.linspace(lo, hi, self.grid_size)
        gain_history: list[float] = []
        freq_history: list[float] = []
        best_peaks: tuple[PredictedPeak, ...] = ()
        stable_count = 0
        message = "prediction completed within the requested reduced-basis budget"
        status = "completed"
        iterations = 0
        for k in range(self.max_iterations + 1):
            if V.shape[1] == 0:
                raise RuntimeError("initial rational Krylov basis is empty")
            mats = self._reduced_matrices(A0, E0, B0, C0, D0, V)
            gains = self._evaluate(mats, grid)
            best_peaks = self._peak_candidates(mats, grid, gains)
            gain_star = best_peaks[0].reduced_gain
            freq_star = best_peaks[0].frequency
            gain_history.append(gain_star)
            freq_history.append(freq_star)
            iterations = k
            if k == self.max_iterations or V.shape[1] >= self.max_basis:
                break
            if len(freq_history) > 1:
                prev_g, prev_w = gain_history[-2], freq_history[-2]
                gain_change = abs(gain_star - prev_g) / max(1.0, abs(gain_star))
                freq_change = abs(freq_star - prev_w) / max(1.0, abs(freq_star))
                if gain_change <= self.peak_rtol and freq_change <= self.frequency_rtol:
                    stable_count += 1
                else:
                    stable_count = 0
                if stable_count >= 2:
                    status = "prediction_stabilized"
                    message = "reduced peak location/value stabilized; this is a predictor stop only"
                    break
            # Tangential direction from the reduced model's leading right
            # singular vector.  This directs basis construction only.
            Hstar = self._transfer(freq_star, *mats)
            _, _, Vh = la.svd(Hstar, full_matrices=False, check_finite=True)
            direction = Vh.conj().T[:, 0]
            Xnew = self._snapshot(A0, E0, B0, freq_star, direction)
            solve_count += 1
            before = V.shape[1]
            V = _orthogonal_append(V, Xnew, tolerance=self.rank_tolerance)
            if real_data and abs(freq_star) > 1e-13:
                V = _orthogonal_append(V, np.conjugate(Xnew), tolerance=self.rank_tolerance)
            if V.shape[1] == before:
                status = "basis_breakdown"
                message = "new tangential snapshot did not enlarge the reduced space; verification remains independent"
                break
            if V.shape[1] > self.max_basis:
                V = V[:, : self.max_basis]

        return PredictorResult(
            status=status,
            band=(lo, hi),
            basis_dimension=int(V.shape[1]),
            iterations=iterations,
            reduced_grid_size=self.grid_size,
            peaks=best_peaks,
            reduced_gain_history=tuple(float(x) for x in gain_history),
            peak_frequency_history=tuple(float(x) for x in freq_history),
            solve_count=solve_count,
            message=message,
        )


def breakpoints_from_prediction(
    prediction: PredictorResult,
    band: tuple[float, float],
    *,
    initial_cells: int = 8,
    peak_count: int = 4,
    neighborhood_fraction: float = 0.10,
) -> list[float]:
    """Map predicted peaks to extra partition points; no gains are used."""
    lo, hi = map(float, band)
    if initial_cells < 1 or not 0 < neighborhood_fraction < 1:
        raise ValueError("invalid breakpoint settings")
    step = (hi - lo) / initial_cells
    points: set[float] = set()
    for peak in prediction.peaks[:peak_count]:
        w = float(peak.frequency)
        if not lo < w < hi or not np.isfinite(w):
            continue
        # A peak at (or within roundoff of) an existing uniform edge does
        # not need another breakpoint.  In particular, do not insert two
        # nearly coincident points when a bounded optimizer returns 4.0 as
        # 3.999999999999996: those create numerically degenerate cells.
        scaled = (w - lo) / step
        nearest_edge = lo + round(scaled) * step
        edge_tol = 64.0 * np.finfo(float).eps * max(1.0, abs(lo), abs(hi), abs(w))
        if abs(w - nearest_edge) <= edge_tol:
            continue

        # Put the proposed peak inside a dedicated verifier cell.
        k = min(initial_cells - 1, max(0, int(scaled)))
        grid_left = lo + k * step
        grid_right = lo + (k + 1) * step
        room = min(w - grid_left, grid_right - w)
        if room <= edge_tol:
            continue
        radius = min(neighborhood_fraction * step, 0.45 * room)
        if radius > edge_tol:
            points.add(float(w - radius))
            points.add(float(w + radius))
    return sorted(points)


@dataclass(frozen=True)
class HybridCertificateResult:
    predictor: PredictorResult | None
    predictor_error: str | None
    verifier: GainBandCertificate
    initial_breakpoints: tuple[float, ...]
    predictor_used_for: str
    proof_data_source: str

    def to_json_dict(self) -> dict[str, Any]:
        return {
            "predictor": None if self.predictor is None else self.predictor.to_json_dict(),
            "predictor_error": self.predictor_error,
            "verifier": self.verifier.to_json_dict(),
            "initial_breakpoints": list(self.initial_breakpoints),
            "predictor_used_for": self.predictor_used_for,
            "proof_data_source": self.proof_data_source,
            "certificate_rule": (
                "Only the full-order verifier result is a certificate. Reduced-model values,"
                " residuals and error indicators are not used in certificate arithmetic."
            ),
        }


def run_hybrid_predict_verify(
    A: sp.spmatrix,
    E: sp.spmatrix | None,
    B: np.ndarray,
    C: np.ndarray,
    D: np.ndarray | None,
    omega_min: float,
    omega_max: float,
    *,
    predictor: AdaptiveTangentialRKPredictor | None = None,
    predictor_peak_count: int = 4,
    **verifier_options: Any,
) -> HybridCertificateResult:
    """Run adaptive ROM prediction followed by independent full-order verification.

    The verifier's initial uniform mesh covers the entire band.  Predicted
    peak centres only add partition points.  If the predictor errors, a
    uniform-only full-order verification is still attempted.
    """
    if "initial_breakpoints" in verifier_options:
        raise ValueError("initial_breakpoints is controlled by the hybrid wrapper")
    lo, hi = float(omega_min), float(omega_max)
    if not np.isfinite(lo) or not np.isfinite(hi) or not lo < hi:
        raise ValueError("invalid target band")
    initial_cells = int(verifier_options.get("initial_cells", 8))
    pred = predictor or AdaptiveTangentialRKPredictor()
    prediction: PredictorResult | None = None
    predictor_error: str | None = None
    try:
        prediction = pred.predict(A, E, B, C, D, (lo, hi))
        max_cells = int(verifier_options.get("max_cells", 256))
        allowed_peak_count = max(0, min(predictor_peak_count, (max_cells - initial_cells) // 3))
        points = breakpoints_from_prediction(
            prediction, (lo, hi), initial_cells=initial_cells,
            peak_count=allowed_peak_count,
        )
    except Exception as exc:  # predictor is intentionally non-critical
        predictor_error = f"{type(exc).__name__}: {exc}"
        points = []
    verifier = certify_maximum_gain_on_band(
        A, E, B, C, D, lo, hi,
        initial_breakpoints=points,
        **verifier_options,
    )
    return HybridCertificateResult(
        predictor=prediction,
        predictor_error=predictor_error,
        verifier=verifier,
        initial_breakpoints=tuple(points),
        predictor_used_for="additional frequency partition points only",
        proof_data_source="original full-order A, E, B, C, D and outward-rounded verifier arithmetic",
    )
