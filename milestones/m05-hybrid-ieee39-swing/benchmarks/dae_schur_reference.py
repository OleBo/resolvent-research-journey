"""Index-1 descriptor elimination used only as an independent diagnostic.

This transformation does not feed the interval certificate.  It provides an
independent standard-state-space reference transfer for the IEEE39 benchmark.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp


@dataclass(frozen=True)
class SchurReducedSystem:
    A: np.ndarray
    E: np.ndarray
    B: np.ndarray
    C: np.ndarray
    D: np.ndarray
    algebraic_condition_number: float


def eliminate_index1_algebraic_block(
    A: sp.spmatrix | np.ndarray,
    E: sp.spmatrix | np.ndarray,
    B: np.ndarray,
    C: np.ndarray,
    D: np.ndarray,
    n_differential: int,
    *,
    condition_limit: float = 1e12,
) -> SchurReducedSystem:
    """Eliminate algebraic coordinates from a semi-explicit index-1 pencil.

    For
      E_d xdot = A11 x + A12 y + B1 u,
      0        = A21 x + A22 y + B2 u,
      o        = C1 x + C2 y + D u,
    with nonsingular A22, return the exactly Schur-complemented descriptor
    transfer.  The caller must independently establish that A22 is
    nonsingular; this routine only reports a floating-point condition number.
    """
    A0 = sp.csr_matrix(A).toarray() if sp.issparse(A) else np.asarray(A)
    E0 = sp.csr_matrix(E).toarray() if sp.issparse(E) else np.asarray(E)
    B0, C0, D0 = np.asarray(B), np.asarray(C), np.asarray(D)
    n = A0.shape[0]
    if A0.shape != (n, n) or E0.shape != (n, n):
        raise ValueError("A and E must be square and have equal shape")
    if not 0 < n_differential < n:
        raise ValueError("n_differential must split differential and algebraic coordinates")
    nd = int(n_differential)
    if B0.ndim != 2 or B0.shape[0] != n or C0.ndim != 2 or C0.shape[1] != n:
        raise ValueError("B or C has incompatible dimensions")
    if D0.shape != (C0.shape[0], B0.shape[1]):
        raise ValueError("D has incompatible dimensions")

    A11, A12 = A0[:nd, :nd], A0[:nd, nd:]
    A21, A22 = A0[nd:, :nd], A0[nd:, nd:]
    B1, B2 = B0[:nd], B0[nd:]
    C1, C2 = C0[:, :nd], C0[:, nd:]
    cond = float(np.linalg.cond(A22))
    if not np.isfinite(cond) or cond > condition_limit:
        raise la.LinAlgError(f"algebraic block is singular or ill-conditioned: cond={cond:g}")

    A22_inv_A21 = la.solve(A22, A21, assume_a="gen")
    A22_inv_B2 = la.solve(A22, B2, assume_a="gen")
    Aeff = A11 - A12 @ A22_inv_A21
    Beff = B1 - A12 @ A22_inv_B2
    Ceff = C1 - C2 @ A22_inv_A21
    Deff = D0 - C2 @ A22_inv_B2
    Eeff = E0[:nd, :nd]
    return SchurReducedSystem(Aeff, Eeff, Beff, Ceff, Deff, cond)
