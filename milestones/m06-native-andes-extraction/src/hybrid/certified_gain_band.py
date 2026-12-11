"""Verified enclosures of max-frequency input-output resolvent gain.

For M(w) = i*w*E - A and H(w) = C M(w)^(-1) B + D, this module
constructs a certified enclosure

    gamma_lower <= sup_{w in [w_min,w_max]} sigma_max(H(w)) <= gamma_upper.

The proof combines:
  * verified lower bounds beta_I <= sigma_min(M(w)) on each frequency cell;
  * a goal-oriented primal/dual residual identity at each cell center;
  * a derivative bound for sigma_max(H(w)); and
  * adaptive interval subdivision.

The implementation is deliberately conservative.  It treats stored IEEE-754
coefficients as exact data, encloses the arithmetic used for residuals and
small transfer matrices with directed-rounded Decimal intervals, and uses
ordinary floating point only to generate candidate solutions and singular
vectors.  Candidate generation is not trusted by the certificate.

This is a finite-dimensional sparse-matrix implementation.  It is not a
verified descriptor-pencil H-infinity solver for unbounded frequency bands.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
import heapq
import json
from pathlib import Path
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

try:
    from .verified_resolvent_bounds import (
        _CI, _RI, _add_down, _add_up, _canonical_csr, _csr_rows_point,
        _ci_abs_upper, _ci_add, _ci_mul, _ci_sub, _div_down,
        _frequency_shift_rows, _mul_down, _mul_up, _point_matrix_norm_bounds,
        _real_scalar_interval, _sqrt_up, _sub_down, certify_frequency_interval,
    )
except ImportError:  # standalone script usage
    from verified_resolvent_bounds import (
        _CI, _RI, _add_down, _add_up, _canonical_csr, _csr_rows_point,
        _ci_abs_upper, _ci_add, _ci_mul, _ci_sub, _div_down,
        _frequency_shift_rows, _mul_down, _mul_up, _point_matrix_norm_bounds,
        _real_scalar_interval, _sqrt_up, _sub_down, certify_frequency_interval,
    )


def _div_up(a: Decimal, b: Decimal, p: int) -> Decimal:
    if b <= 0:
        raise ValueError("denominator must be positive")
    with localcontext() as ctx:
        ctx.prec = p
        ctx.rounding = ROUND_CEILING
        return a / b


def _sqrt_down(a: Decimal, p: int) -> Decimal:
    if a < 0:
        raise ValueError("square root argument must be nonnegative")
    if a == 0:
        return Decimal(0)
    # Decimal.sqrt is correctly rounded to nearest; one predecessor is a
    # guaranteed lower endpoint, including when the root is exactly rounded.
    with localcontext() as ctx:
        ctx.prec = p
        root = a.sqrt()
        return root.next_minus(ctx)


def _ci_point(z: complex) -> _CI:
    return _CI.point(complex(z))


def _ci_conj(z: _CI) -> _CI:
    return _CI(z.re, _RI(-z.im.hi, -z.im.lo))


def _ri_min_abs(x: _RI) -> Decimal:
    if x.lo <= 0 <= x.hi:
        return Decimal(0)
    return min(x.lo.copy_abs(), x.hi.copy_abs())


def _ci_abs_lower(z: _CI, p: int) -> Decimal:
    re = _ri_min_abs(z.re)
    im = _ri_min_abs(z.im)
    re2 = _mul_down(re, re, p)
    im2 = _mul_down(im, im, p)
    return _sqrt_down(_add_down(re2, im2, p), p)


def _frobenius_upper(X: list[list[_CI]], p: int) -> Decimal:
    acc = Decimal(0)
    for row in X:
        for z in row:
            a = _ci_abs_upper(z, p)
            acc = _add_up(acc, _mul_up(a, a, p), p)
    return _sqrt_up(acc, p)


def _matrix_2norm_upper(X: list[list[_CI]], p: int) -> Decimal:
    if not X or not X[0]:
        return Decimal(0)
    m, n = len(X), len(X[0])
    row_sums: list[Decimal] = []
    col_sums = [Decimal(0) for _ in range(n)]
    fro_sq = Decimal(0)
    for i in range(m):
        rs = Decimal(0)
        for j in range(n):
            a = _ci_abs_upper(X[i][j], p)
            rs = _add_up(rs, a, p)
            col_sums[j] = _add_up(col_sums[j], a, p)
            fro_sq = _add_up(fro_sq, _mul_up(a, a, p), p)
        row_sums.append(rs)
    infn = max(row_sums, default=Decimal(0))
    one = max(col_sums, default=Decimal(0))
    induced = _sqrt_up(_mul_up(one, infn, p), p)
    fro = _sqrt_up(fro_sq, p)
    return min(induced, fro)


def _vector_norm_lower(v: list[_CI], p: int) -> Decimal:
    acc = Decimal(0)
    for z in v:
        a = _ci_abs_lower(z, p)
        acc = _add_down(acc, _mul_down(a, a, p), p)
    return _sqrt_down(max(Decimal(0), acc), p)


def _vector_norm_upper(v: list[_CI], p: int) -> Decimal:
    acc = Decimal(0)
    for z in v:
        a = _ci_abs_upper(z, p)
        acc = _add_up(acc, _mul_up(a, a, p), p)
    return _sqrt_up(acc, p)


def _point_array(X: np.ndarray) -> list[list[_CI]]:
    arr = np.asarray(X, dtype=np.complex128)
    if arr.ndim != 2:
        raise ValueError("matrix input must be two-dimensional")
    return [[_ci_point(arr[i, j]) for j in range(arr.shape[1])] for i in range(arr.shape[0])]


def _zero_ci_matrix(m: int, n: int) -> list[list[_CI]]:
    z = _CI.point(0.0 + 0.0j)
    return [[z for _ in range(n)] for _ in range(m)]


def _primal_residual_interval(
    M_rows: list[dict[int, _CI]], X: np.ndarray, B: np.ndarray, p: int
) -> list[list[_CI]]:
    """Outward interval enclosure of F = B - M X."""
    n, nrhs = X.shape
    out = _zero_ci_matrix(n, nrhs)
    Xp = _point_array(X)
    Bp = _point_array(B)
    zero = _CI.point(0.0 + 0.0j)
    for i, row in enumerate(M_rows):
        for k in range(nrhs):
            acc = zero
            for j, mij in row.items():
                acc = _ci_add(acc, _ci_mul(mij, Xp[j][k], p), p)
            out[i][k] = _ci_sub(Bp[i][k], acc, p)
    return out


def _adjoint_residual_interval(
    M_rows: list[dict[int, _CI]], Y: np.ndarray, C: np.ndarray, p: int
) -> list[list[_CI]]:
    """Outward interval enclosure of G = C^* - M^* Y."""
    n, nrhs = Y.shape
    Cp = np.asarray(C, dtype=np.complex128)
    out = _zero_ci_matrix(n, nrhs)
    acc = _zero_ci_matrix(n, nrhs)
    Yp = _point_array(Y)
    zero = _CI.point(0.0 + 0.0j)
    for i, row in enumerate(M_rows):
        for j, mij in row.items():
            cm = _ci_conj(mij)
            for k in range(nrhs):
                acc[j][k] = _ci_add(acc[j][k], _ci_mul(cm, Yp[i][k], p), p)
    for j in range(n):
        for k in range(nrhs):
            out[j][k] = _ci_sub(_ci_point(np.conjugate(Cp[k, j])), acc[j][k], p)
    return out


def _adjoint_times_primal_residual(
    Y: np.ndarray, F: list[list[_CI]], p: int
) -> list[list[_CI]]:
    """Enclose Y^* F; Y is n-by-q and F is n-by-p."""
    n, q = Y.shape
    pcols = len(F[0]) if F else 0
    Yp = _point_array(Y)
    out = _zero_ci_matrix(q, pcols)
    for a in range(q):
        for b in range(pcols):
            acc = _CI.point(0.0 + 0.0j)
            for i in range(n):
                acc = _ci_add(acc, _ci_mul(_ci_conj(Yp[i][a]), F[i][b], p), p)
            out[a][b] = acc
    return out


def _sparse_times_dense_interval(
    rows: list[dict[int, _CI]], X: np.ndarray, p: int
) -> list[list[_CI]]:
    """Outward interval enclosure of sparse-matrix times dense matrix."""
    n, nrhs = X.shape
    Xp = _point_array(X)
    out = _zero_ci_matrix(len(rows), nrhs)
    zero = _CI.point(0.0 + 0.0j)
    for i, row in enumerate(rows):
        for k in range(nrhs):
            acc = zero
            for j, aij in row.items():
                acc = _ci_add(acc, _ci_mul(aij, Xp[j][k], p), p)
            out[i][k] = acc
    return out


def _dense_adjoint_times_interval(
    Y: np.ndarray, Z: list[list[_CI]], p: int
) -> list[list[_CI]]:
    """Outward interval enclosure of Y^* Z."""
    n, q = Y.shape
    pcols = len(Z[0]) if Z else 0
    Yp = _point_array(Y)
    out = _zero_ci_matrix(q, pcols)
    for a in range(q):
        for b in range(pcols):
            acc = _CI.point(0.0 + 0.0j)
            for i in range(n):
                acc = _ci_add(acc, _ci_mul(_ci_conj(Yp[i][a]), Z[i][b], p), p)
            out[a][b] = acc
    return out


def _ci_times_minus_i(z: _CI, p: int) -> _CI:
    return _ci_mul(z, _CI.point(-1.0j), p)


def _point_array_frobenius_upper(X: np.ndarray, p: int) -> Decimal:
    return _frobenius_upper(_point_array(np.asarray(X, dtype=np.complex128)), p)


def _transfer_matrix_interval(
    C: np.ndarray, X: np.ndarray, D: np.ndarray, p: int
) -> list[list[_CI]]:
    """Enclose the exact C X + D formed from stored binary64 coefficients."""
    C = np.asarray(C, dtype=np.complex128)
    X = np.asarray(X, dtype=np.complex128)
    D = np.asarray(D, dtype=np.complex128)
    q, n = C.shape
    _, m = X.shape
    Cp, Xp, Dp = _point_array(C), _point_array(X), _point_array(D)
    out = _zero_ci_matrix(q, m)
    for i in range(q):
        for j in range(m):
            acc = Dp[i][j]
            for k in range(n):
                acc = _ci_add(acc, _ci_mul(Cp[i][k], Xp[k][j], p), p)
            out[i][j] = acc
    return out


def _certified_transfer_gain_enclosure(
    T_interval: list[list[_CI]], T_float: np.ndarray, p: int
) -> tuple[Decimal, Decimal, np.ndarray]:
    """Enclose sigma_max(T) using a fixed test vector and norm upper bound."""
    q, m = np.asarray(T_float).shape
    if q == 0 or m == 0:
        raise ValueError("transfer matrix must be nonempty")
    # SVD only selects a test direction. The selected binary64 vector is
    # treated as exact and all subsequent norm calculations are enclosed.
    _, _, vh = np.linalg.svd(np.asarray(T_float, dtype=np.complex128), full_matrices=False)
    v = np.asarray(vh[0, :].conj(), dtype=np.complex128)
    vp = [_ci_point(x) for x in v]
    y: list[_CI] = []
    for i in range(q):
        acc = _CI.point(0.0 + 0.0j)
        for j in range(m):
            acc = _ci_add(acc, _ci_mul(T_interval[i][j], vp[j], p), p)
        y.append(acc)
    y_lower = _vector_norm_lower(y, p)
    v_upper = _vector_norm_upper(vp, p)
    sigma_lower = _div_down(y_lower, v_upper, p) if v_upper > 0 else Decimal(0)
    sigma_upper = _matrix_2norm_upper(T_interval, p)
    return sigma_lower, sigma_upper, v


def _decimal(value: Decimal | str | float | int) -> Decimal:
    if isinstance(value, Decimal):
        return value
    if isinstance(value, str):
        return Decimal(value)
    if isinstance(value, float):
        return Decimal.from_float(value)
    return Decimal(value)


def _array_norm2_upper(X: np.ndarray, p: int) -> Decimal:
    mat = sp.csr_matrix(np.asarray(X, dtype=np.complex128))
    return _point_matrix_norm_bounds(mat, p)[2]


@dataclass(frozen=True)
class PointGainCertificate:
    certified: bool
    omega: float
    beta_anchor_lower: str | None
    primal_residual_fro_upper: str | None
    adjoint_residual_fro_upper: str | None
    dual_correction_2_upper: str | None
    transfer_error_upper: str | None
    derivative_matrix_norm_upper: str | None
    primal_state_fro_upper: str | None
    adjoint_state_fro_upper: str | None
    approximate_gain_lower: str | None
    approximate_gain_upper: str | None
    gain_lower: str | None
    gain_upper: str | None
    precision_digits: int
    message: str

    @property
    def lower(self) -> Decimal | None:
        return None if self.gain_lower is None else Decimal(self.gain_lower)

    @property
    def upper(self) -> Decimal | None:
        return None if self.gain_upper is None else Decimal(self.gain_upper)


@dataclass(frozen=True)
class FrequencyCellCertificate:
    certified: bool
    left: float
    right: float
    center: float
    radius: float
    beta_interval_lower: str | None
    derivative_upper: str | None
    center_gain: PointGainCertificate | None
    cell_gain_upper: str | None
    depth: int
    message: str

    @property
    def upper(self) -> Decimal | None:
        return None if self.cell_gain_upper is None else Decimal(self.cell_gain_upper)


@dataclass(frozen=True)
class GainBandCertificate:
    certified: bool
    target_met: bool
    coverage_ok: bool
    omega_min: float
    omega_max: float
    gain_lower: str | None
    gain_upper: str | None
    absolute_gap: str | None
    target_gap: str
    cells: tuple[FrequencyCellCertificate, ...]
    evaluations: int
    subdivisions: int
    precision_digits: int
    message: str

    def to_json_dict(self) -> dict[str, Any]:
        return asdict(self)


def _point_gain_from_verified_anchor(
    A: sp.spmatrix,
    E: sp.spmatrix | None,
    B: np.ndarray,
    C: np.ndarray,
    D: np.ndarray | None,
    omega: float,
    beta_anchor_lower: Decimal,
    *,
    precision_digits: int = 80,
) -> PointGainCertificate:
    """Certify sigma_max(H(i*omega)) at one frequency.

    The primal/dual residual identity is

        H - (C X + D) = Y^* F + G^* M^{-1} F,

    where F = B-MX and G = C^*-M^*Y. Thus

        ||H-Hhat||_2 <= ||Y^*F||_2 + ||G||_F ||F||_F / beta.

    No full correction solve M Z=F is needed. The approximate state solves
    and the candidate inverse are computed in complex128; all residual,
    transfer-matrix and norm enclosures are then recomputed with directed
    Decimal interval arithmetic for the exact stored binary64 coefficients.
    """
    if precision_digits < 40:
        raise ValueError("precision_digits must be at least 40")
    A_csr = _canonical_csr(A, "A")
    n = A_csr.shape[0]
    E_csr = sp.eye(n, format="csr", dtype=np.complex128) if E is None else _canonical_csr(E, "E")
    if E_csr.shape != A_csr.shape:
        raise ValueError("A and E must have identical square shapes")
    B0 = np.asarray(B, dtype=np.complex128)
    C0 = np.asarray(C, dtype=np.complex128)
    if B0.ndim != 2 or B0.shape[0] != n:
        raise ValueError("B must have shape (n, m)")
    if C0.ndim != 2 or C0.shape[1] != n:
        raise ValueError("C must have shape (q, n)")
    q, m = C0.shape[0], B0.shape[1]
    D0 = np.zeros((q, m), dtype=np.complex128) if D is None else np.asarray(D, dtype=np.complex128)
    if D0.shape != (q, m):
        raise ValueError("D must have shape (q, m)")
    if not all(np.all(np.isfinite(v.real)) and np.all(np.isfinite(v.imag)) for v in (B0, C0, D0)):
        raise ValueError("B, C and D must contain finite values")
    omega = float(omega)
    if not np.isfinite(omega):
        raise ValueError("omega must be finite")

    beta = _decimal(beta_anchor_lower)
    if not beta.is_finite() or beta <= 0:
        raise ValueError("beta_anchor_lower must be a positive verified lower bound")

    # Numerical candidates only. Their actual residuals are re-enclosed below.
    M_float = (1j * omega) * E_csr - A_csr
    try:
        lu = spla.splu(M_float.tocsc())
        X = np.asarray(lu.solve(B0), dtype=np.complex128)
        Y = np.asarray(lu.solve(C0.conj().T, trans="H"), dtype=np.complex128)
        if not (np.all(np.isfinite(X.real)) and np.all(np.isfinite(X.imag))
                and np.all(np.isfinite(Y.real)) and np.all(np.isfinite(Y.imag))):
            raise FloatingPointError("candidate primal/adjoint solve returned non-finite values")
    except (RuntimeError, ValueError, FloatingPointError) as exc:
        return PointGainCertificate(
            False, omega, str(beta), None, None, None, None, None, None,
            None, None, None, None, precision_digits,
            f"Candidate primal/adjoint shifted solve failed: {exc}",
        )

    p = int(precision_digits)
    M_rows = _frequency_shift_rows(A_csr, E_csr, omega, p)
    F = _primal_residual_interval(M_rows, X, B0, p)
    G = _adjoint_residual_interval(M_rows, Y, C0, p)
    Ff = _frobenius_upper(F, p)
    Gf = _frobenius_upper(G, p)
    YstarF = _adjoint_times_primal_residual(Y, F, p)
    dual_correction = _matrix_2norm_upper(YstarF, p)
    remainder = _div_up(_mul_up(Gf, Ff, p), beta, p)
    epsilon = _add_up(dual_correction, remainder, p)

    # Goal-oriented derivative estimate at the anchor. For exact primal and
    # dual states X_* = M^{-1}B, Y_* = M^{-*}C^*,
    #
    #   H'(w) = -i Y_*^* E X_*.
    #
    # The residuals imply ||X_*-X||_F <= ||F||_F/beta and
    # ||Y_*-Y||_F <= ||G||_F/beta. This bounds the error in the
    # derivative matrix without a derivative correction solve.
    E_rows = _csr_rows_point(E_csr)
    EX_interval = _sparse_times_dense_interval(E_rows, X, p)
    YstarEX = _dense_adjoint_times_interval(Y, EX_interval, p)
    Hprime_approx = [[_ci_times_minus_i(YstarEX[i][j], p)
                      for j in range(len(YstarEX[i]))]
                     for i in range(len(YstarEX))]
    Hprime_approx_upper = _matrix_2norm_upper(Hprime_approx, p)
    enorm = _point_matrix_norm_bounds(E_csr, p)[2]
    xnorm = _point_array_frobenius_upper(X, p)
    ynorm = _point_array_frobenius_upper(Y, p)
    x_error = _div_up(Ff, beta, p)
    y_error = _div_up(Gf, beta, p)
    xtrue_upper = _add_up(xnorm, x_error, p)
    ytrue_upper = _add_up(ynorm, y_error, p)
    derivative_error_1 = _mul_up(_mul_up(y_error, enorm, p), xtrue_upper, p)
    derivative_error_2 = _mul_up(_mul_up(ynorm, enorm, p), x_error, p)
    derivative_error = _add_up(derivative_error_1, derivative_error_2, p)
    derivative_upper = _add_up(Hprime_approx_upper, derivative_error, p)

    T_interval = _transfer_matrix_interval(C0, X, D0, p)
    T_float = C0 @ X + D0
    approx_lower, approx_upper, _ = _certified_transfer_gain_enclosure(T_interval, T_float, p)
    gain_lower = max(Decimal(0), _sub_down(approx_lower, epsilon, p))
    gain_upper = _add_up(approx_upper, epsilon, p)
    return PointGainCertificate(
        True, omega, str(beta), str(Ff), str(Gf), str(dual_correction), str(epsilon),
        str(derivative_upper), str(xtrue_upper), str(ytrue_upper),
        str(approx_lower), str(approx_upper), str(gain_lower), str(gain_upper),
        p, "Verified pointwise transfer-gain and derivative-matrix enclosures from primal/dual residuals.",
    )


def certify_point_gain(
    A: sp.spmatrix,
    E: sp.spmatrix | None,
    B: np.ndarray,
    C: np.ndarray,
    D: np.ndarray | None,
    omega: float,
    *,
    block_size: int = 1,
    precision_digits: int = 80,
) -> PointGainCertificate:
    """Certify sigma_max(H(i*omega)) at one frequency.

    This public wrapper first obtains a verified lower bound for the shifted
    matrix, then delegates to the primal/dual residual estimator. In a band
    computation the interval certificate already includes the anchor bound,
    so the internal routine is called directly to avoid repeating that work.
    """
    A_csr = _canonical_csr(A, "A")
    n = A_csr.shape[0]
    E_csr = sp.eye(n, format="csr", dtype=np.complex128) if E is None else _canonical_csr(E, "E")
    anchor = certify_frequency_interval(
        A_csr, E_csr, float(omega), 0.0,
        block_size=block_size, precision_digits=precision_digits,
    )
    if not anchor.anchor_certificate.verified or anchor.anchor_certificate.beta is None:
        return PointGainCertificate(
            False, float(omega), anchor.anchor_certificate.beta_lower,
            None, None, None, None, None, None, None, None, None, None, None,
            precision_digits, "No verified positive lower bound at the anchor frequency.",
        )
    return _point_gain_from_verified_anchor(
        A_csr, E_csr, B, C, D, float(omega), anchor.anchor_certificate.beta,
        precision_digits=precision_digits,
    )


def _cell_center_radius(left: float, right: float) -> tuple[float, float]:
    center = left + (right - left) * 0.5
    radius = max(center - left, right - center)
    radius = float(np.nextafter(radius, np.inf)) if radius > 0 else 0.0
    return float(center), radius


def _make_cell(
    A: sp.csr_matrix,
    E: sp.csr_matrix,
    B: np.ndarray,
    C: np.ndarray,
    D: np.ndarray,
    left: float,
    right: float,
    depth: int,
    *,
    block_size: int,
    precision_digits: int,
    global_beta_lower: Decimal | str | float | None = None,
    use_goal_curvature: bool = True,
) -> FrequencyCellCertificate:
    center, radius = _cell_center_radius(left, right)
    if global_beta_lower is None:
        interval = certify_frequency_interval(
            A, E, center, radius, block_size=block_size,
            precision_digits=precision_digits,
        )
        anchor = interval.anchor_certificate
        if not anchor.verified or anchor.beta is None:
            return FrequencyCellCertificate(
                False, left, right, center, radius, None, None, None, None, depth,
                "No positive verified lower bound could be established at the cell center.",
            )
        beta_anchor = anchor.beta
        beta_interval = interval.beta_interval
        beta_interval_lower = interval.beta_interval_lower
        norm_E2_upper = interval.norm_E2_upper
    else:
        # The caller supplies a globally verified beta satisfying
        # sigma_min(i*w*E-A) >= beta for every real w. It is not an
        # unverified numerical estimate: see the public API contract below.
        beta_anchor = _decimal(global_beta_lower)
        if not beta_anchor.is_finite() or beta_anchor <= 0:
            raise ValueError("global_beta_lower must be positive and verified")
        _, _, e2 = _point_matrix_norm_bounds(E, precision_digits)
        beta_interval = beta_anchor
        beta_interval_lower = str(beta_anchor)
        norm_E2_upper = str(e2)
    point = _point_gain_from_verified_anchor(
        A, E, B, C, D, center, beta_anchor,
        precision_digits=precision_digits,
    )
    if not point.certified or point.upper is None or point.lower is None:
        return FrequencyCellCertificate(
            False, left, right, center, radius, beta_interval_lower,
            None, point, None, depth,
            "Pointwise transfer-gain enclosure could not be established.",
        )
    if beta_interval is None or beta_interval <= 0:
        return FrequencyCellCertificate(
            False, left, right, center, radius, beta_interval_lower,
            None, point, None, depth,
            "The interval lower bound is nonpositive; subdivide.",
        )

    p = precision_digits
    # Taylor enclosure around the cell center. The first derivative is
    # estimated goal-orientedly from primal/dual states and their residuals.
    # The second derivative is bounded uniformly over the complete cell:
    #
    #   ||H''(w)|| <= 2 ||C|| ||E||^2 ||B|| / beta_I^3.
    bnorm = _array_norm2_upper(B, p)
    cnorm = _array_norm2_upper(C, p)
    enorm = Decimal(norm_E2_upper)
    beta_i = beta_interval
    assert beta_i is not None and beta_i > 0
    d1 = Decimal(point.derivative_matrix_norm_upper)
    h_dec = Decimal.from_float(radius)
    first_order = _mul_up(d1, h_dec, p)
    beta_cubed = _mul_down(_mul_down(beta_i, beta_i, p), beta_i, p)
    second_numerator = _mul_up(_mul_up(cnorm, _mul_up(enorm, enorm, p), p), bnorm, p)
    second_order_coefficient_generic = _div_up(second_numerator, beta_cubed, p)
    # Goal-oriented local curvature. For exact states X*=M^-1 B and
    # Y*=M^{-*} C*, the point residuals give verified center bounds
    # ||X*||_F <= xtrue and ||Y*||_F <= ytrue. Perturbation from the
    # center to any point in the cell multiplies each state bound by
    # beta_anchor/beta_interval. Since ||H''||/2 <= ||Y*|| ||E||^2
    # ||R|| ||X*||, this yields the coefficient below.
    xtrue = Decimal(point.primal_state_fro_upper)
    ytrue = Decimal(point.adjoint_state_fro_upper)
    beta0 = Decimal(point.beta_anchor_lower)
    goal_num = _mul_up(_mul_up(enorm, enorm, p), _mul_up(xtrue, ytrue, p), p)
    goal_num = _mul_up(goal_num, _mul_up(beta0, beta0, p), p)
    second_order_coefficient_goal = _div_up(goal_num, beta_cubed, p)
    # Both are valid upper bounds. Keep the sharper one.
    second_order_coefficient = (
        min(second_order_coefficient_generic, second_order_coefficient_goal)
        if use_goal_curvature else second_order_coefficient_generic
    )
    second_order = _mul_up(second_order_coefficient, _mul_up(h_dec, h_dec, p), p)
    variation = _add_up(first_order, second_order, p)
    derivative = _add_up(d1, _mul_up(_decimal(2), _mul_up(second_order_coefficient, h_dec, p), p), p)
    cell_upper = _add_up(point.upper, variation, p)
    return FrequencyCellCertificate(
        True, left, right, center, radius, beta_interval_lower,
        str(derivative), point, str(cell_upper), depth,
        "Certified gain upper bound over the complete cell.",
    )


def _exact_leaf_cover_ok(
    cells: list[FrequencyCellCertificate], omega_min: float, omega_max: float
) -> bool:
    if not cells:
        return False
    ordered = sorted(cells, key=lambda cell: cell.left)
    endpoints = [(Fraction.from_float(c.left), Fraction.from_float(c.right)) for c in ordered]
    if endpoints[0][0] != Fraction.from_float(float(omega_min)):
        return False
    if endpoints[-1][1] != Fraction.from_float(float(omega_max)):
        return False
    return all(endpoints[i][1] == endpoints[i + 1][0] for i in range(len(endpoints) - 1))


def certify_maximum_gain_on_band(
    A: sp.spmatrix,
    E: sp.spmatrix | None,
    B: np.ndarray,
    C: np.ndarray,
    D: np.ndarray | None,
    omega_min: float,
    omega_max: float,
    *,
    abs_tol: float = 1e-4,
    rel_tol: float = 1e-4,
    initial_cells: int = 4,
    max_cells: int = 256,
    max_depth: int = 24,
    block_size: int = 1,
    precision_digits: int = 80,
    global_beta_lower: Decimal | str | float | None = None,
    use_goal_curvature: bool = True,
    initial_breakpoints: Sequence[float] | None = None,
) -> GainBandCertificate:
    """Certify a lower/upper enclosure of max_{omega in band} sigma_max(H(iw)).

    The algorithm partitions the requested finite band, certifies one point
    gain and a positive shifted-matrix lower bound per cell, and extends the
    point gain using the derivative estimate

      |d sigma_max(H(iw))/dw| <= ||C||_2 ||E||_2 ||B||_2 / beta_I^2.

    It repeatedly bisects the cell with the largest unresolved upper bound.
    The returned enclosure is valid for the entire real interval, not only
    for its sampled centers, provided all cells are certified.

    If `global_beta_lower` is supplied, the caller must provide a previously
    verified bound satisfying sigma_min(i*w*E-A) >= global_beta_lower for
    every real frequency. In that case the same lower bound is used on every
    cell. Otherwise the routine constructs and verifies a local approximate-
    inverse bound for each cell.

    The cell curvature uses the sharper of a global norm bound and a
    goal-oriented bound based on the verified center primal/dual state norms.

    This is a conservative Taylor branch-and-bound method. It does not claim
    optimal complexity and may fail to close the gap near poles or when
    verified norm bounds are too pessimistic.
    """
    A_csr = _canonical_csr(A, "A")
    n = A_csr.shape[0]
    E_csr = sp.eye(n, format="csr", dtype=np.complex128) if E is None else _canonical_csr(E, "E")
    if E_csr.shape != A_csr.shape:
        raise ValueError("A and E must have identical shapes")
    B0 = np.asarray(B, dtype=np.complex128)
    C0 = np.asarray(C, dtype=np.complex128)
    if B0.ndim != 2 or B0.shape[0] != n or C0.ndim != 2 or C0.shape[1] != n:
        raise ValueError("B or C has incompatible dimensions")
    D0 = np.zeros((C0.shape[0], B0.shape[1]), dtype=np.complex128) if D is None else np.asarray(D, dtype=np.complex128)
    if D0.shape != (C0.shape[0], B0.shape[1]):
        raise ValueError("D has incompatible dimensions")
    if not all(np.all(np.isfinite(v.real)) and np.all(np.isfinite(v.imag)) for v in (B0, C0, D0)):
        raise ValueError("B, C and D must contain finite values")
    lo, hi = float(omega_min), float(omega_max)
    if not np.isfinite(lo) or not np.isfinite(hi) or not lo < hi:
        raise ValueError("require finite omega_min < omega_max")
    if not np.isfinite(abs_tol) or not np.isfinite(rel_tol) or abs_tol < 0 or rel_tol < 0:
        raise ValueError("tolerances must be finite and nonnegative")
    if initial_cells < 1 or max_cells < initial_cells or max_depth < 0:
        raise ValueError("invalid cell/depth limits")
    if precision_digits < 40:
        raise ValueError("precision_digits must be at least 40")

    base_edges = list(np.linspace(lo, hi, initial_cells + 1, dtype=np.float64))
    if initial_breakpoints is not None:
        extra = [float(x) for x in initial_breakpoints]
        if not all(np.isfinite(x) and lo < x < hi for x in extra):
            raise ValueError("initial_breakpoints must be finite and strictly inside the frequency interval")
        edges = np.asarray(sorted(set(base_edges + extra)), dtype=np.float64)
    else:
        edges = np.asarray(base_edges, dtype=np.float64)
    if len(edges) - 1 > max_cells:
        raise ValueError("initial_breakpoints create more cells than max_cells")
    cells: list[FrequencyCellCertificate] = []
    for i in range(len(edges) - 1):
        cells.append(_make_cell(
            A_csr, E_csr, B0, C0, D0, float(edges[i]), float(edges[i + 1]), 0,
            block_size=block_size, precision_digits=precision_digits,
            global_beta_lower=global_beta_lower,
            use_goal_curvature=use_goal_curvature,
        ))
    evaluations = len(cells)
    subdivisions = 0

    def current_bounds(items: list[FrequencyCellCertificate]) -> tuple[Decimal | None, Decimal | None]:
        valid_lowers = [c.center_gain.lower for c in items if c.center_gain and c.center_gain.certified and c.center_gain.lower is not None]
        if not valid_lowers:
            return None, None
        lower = max(valid_lowers)
        if any(not c.certified or c.upper is None for c in items):
            return lower, None
        upper = max(c.upper for c in items if c.upper is not None)
        return lower, upper

    while True:
        lower, upper = current_bounds(cells)
        if lower is not None and upper is not None:
            gap = upper - lower
            target = _decimal(abs_tol) + _decimal(rel_tol) * lower
            if gap <= target:
                break
        if len(cells) >= max_cells:
            break
        splittable = [
            (float("inf") if c.upper is None else float(c.upper), idx)
            for idx, c in enumerate(cells)
            if c.depth < max_depth and c.right > c.left
        ]
        if not splittable:
            break
        _, idx = max(splittable, key=lambda x: x[0])
        parent = cells.pop(idx)
        mid = parent.left + (parent.right - parent.left) * 0.5
        if mid <= parent.left or mid >= parent.right:
            cells.insert(idx, parent)
            break
        left_cell = _make_cell(
            A_csr, E_csr, B0, C0, D0, parent.left, mid, parent.depth + 1,
            block_size=block_size, precision_digits=precision_digits,
            global_beta_lower=global_beta_lower,
            use_goal_curvature=use_goal_curvature,
        )
        right_cell = _make_cell(
            A_csr, E_csr, B0, C0, D0, mid, parent.right, parent.depth + 1,
            block_size=block_size, precision_digits=precision_digits,
            global_beta_lower=global_beta_lower,
            use_goal_curvature=use_goal_curvature,
        )
        cells.extend((left_cell, right_cell))
        evaluations += 2
        subdivisions += 1

    lower, upper = current_bounds(cells)
    if lower is None or upper is None:
        coverage_ok = _exact_leaf_cover_ok(cells, lo, hi)
        return GainBandCertificate(
            False, False, coverage_ok, lo, hi, None if lower is None else str(lower),
            None if upper is None else str(upper), None,
            str(_decimal(abs_tol)), tuple(cells), evaluations, subdivisions,
            precision_digits,
            "A complete finite upper/lower enclosure could not be established; at least one cell remains uncertified.",
        )
    gap = upper - lower
    target_gap = _decimal(abs_tol) + _decimal(rel_tol) * lower
    coverage_ok = _exact_leaf_cover_ok(cells, lo, hi)
    enclosure_valid = all(c.certified for c in cells) and coverage_ok
    target_met = gap <= target_gap
    return GainBandCertificate(
        enclosure_valid, target_met, coverage_ok, lo, hi, str(lower), str(upper), str(gap), str(target_gap),
        tuple(sorted(cells, key=lambda c: c.left)), evaluations, subdivisions,
        precision_digits,
        ("Certified enclosure of the continuous-band maximum; requested gap achieved."
         if enclosure_valid and target_met else
         "A valid certified enclosure was obtained, but the requested gap was not reached within the cell/depth budget."),
    )


def save_certificate_json(cert: GainBandCertificate, path: str | Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(cert.to_json_dict(), indent=2), encoding="utf-8")
