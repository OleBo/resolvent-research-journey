import sys
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from hybrid.certified_gain_band import certify_maximum_gain_on_band, certify_point_gain


def dense_gain(A, E, B, C, D, w, dps=80):
    mp.mp.dps = dps
    A0 = mp.matrix([[mp.mpc(complex(x).real, complex(x).imag) for x in row] for row in np.asarray(A)])
    E0 = mp.matrix([[mp.mpc(complex(x).real, complex(x).imag) for x in row] for row in np.asarray(E)])
    B0 = mp.matrix([[mp.mpc(complex(x).real, complex(x).imag) for x in row] for row in np.asarray(B)])
    C0 = mp.matrix([[mp.mpc(complex(x).real, complex(x).imag) for x in row] for row in np.asarray(C)])
    D0 = mp.matrix([[mp.mpc(complex(x).real, complex(x).imag) for x in row] for row in np.asarray(D)])
    M = 1j * mp.mpf(w) * E0 - A0
    X = mp.matrix(B0.rows, B0.cols)
    for j in range(B0.cols):
        rhs = mp.matrix([B0[i, j] for i in range(B0.rows)])
        sol = mp.lu_solve(M, rhs)
        for i in range(B0.rows):
            X[i, j] = sol[i]
    T = C0 * X + D0
    # Compute the largest eigenvalue of the Hermitian Gram matrix.
    gram = T.H * T
    if T.rows == 1 and T.cols == 1:
        return abs(T[0, 0])
    vals = mp.eig(gram, left=False, right=False)
    return mp.sqrt(max(mp.re(v) for v in vals))


def test_point_gain_scalar_matches_high_precision_reference():
    A = sp.csr_matrix([[-2.0]])
    E = sp.eye(1, format="csr")
    B = np.array([[3.0 + 0.2j]])
    C = np.array([[0.7 - 0.1j]])
    D = np.array([[0.05 + 0.03j]])
    w = 0.4
    cert = certify_point_gain(A, E, B, C, D, w, precision_digits=90)
    true = dense_gain(A.toarray(), E.toarray(), B, C, D, w)
    assert cert.certified
    assert mp.mpf(cert.gain_lower) <= true <= mp.mpf(cert.gain_upper)


def test_band_certificate_encloses_dense_high_precision_samples():
    # Stable, non-normal upper triangular system with a nontrivial MIMO map.
    A = sp.csr_matrix(np.array([
        [-2.0, 7.0, 0.0],
        [0.0, -1.5, 3.0],
        [0.0, 0.0, -3.0],
    ], dtype=np.complex128))
    E = sp.eye(3, format="csr", dtype=np.complex128)
    B = np.array([[1.0, 0.2j], [0.5, 1.0], [0.3j, 0.7]], dtype=np.complex128)
    C = np.array([[1.0, 0.0, 0.4], [0.0, 0.8, 1.0j]], dtype=np.complex128)
    D = np.array([[0.03, 0.0], [0.0, 0.02j]], dtype=np.complex128)
    cert = certify_maximum_gain_on_band(
        A, E, B, C, D, -1.0, 2.0,
        abs_tol=0.15, rel_tol=0.0,
        initial_cells=3, max_cells=80, max_depth=12,
        block_size=3, precision_digits=80,
    )
    assert cert.gain_lower is not None
    assert cert.gain_upper is not None
    assert cert.coverage_ok
    assert cert.certified
    assert all(c.certified for c in cert.cells)
    lo, hi = mp.mpf(cert.gain_lower), mp.mpf(cert.gain_upper)
    # The global lower endpoint is attained as a lower enclosure at one of
    # the certified cell centers, not necessarily at every sampled frequency.
    max_center_true = mp.mpf("0")
    for cell in cert.cells:
        true_center = dense_gain(A.toarray(), E.toarray(), B, C, D, cell.center, dps=70)
        assert mp.mpf(cell.center_gain.gain_lower) <= true_center <= mp.mpf(cell.center_gain.gain_upper)
        max_center_true = max(max_center_true, true_center)
    assert lo <= max_center_true
    for w in np.linspace(-1.0, 2.0, 31):
        true = dense_gain(A.toarray(), E.toarray(), B, C, D, float(w), dps=70)
        assert true <= hi


def test_near_singular_frequency_returns_no_false_global_certificate():
    # M(i*w) = i*w - 0 has a singularity at w=0.
    A = sp.csr_matrix([[0.0]])
    E = sp.eye(1, format="csr")
    B = np.array([[1.0]])
    C = np.array([[1.0]])
    cert = certify_maximum_gain_on_band(
        A, E, B, C, None, -0.1, 0.1,
        initial_cells=2, max_cells=16, max_depth=4,
        block_size=1, precision_digits=60,
    )
    assert not cert.certified


def test_direct_feedthrough_is_included_in_gain_enclosure():
    A = sp.csr_matrix([[-1.0]])
    E = sp.eye(1, format="csr")
    B = np.array([[0.0]])
    C = np.array([[0.0]])
    D = np.array([[2.5 + 0.1j]])
    cert = certify_maximum_gain_on_band(
        A, E, B, C, D, -2.0, 2.0,
        abs_tol=1e-8, rel_tol=1e-8,
        initial_cells=2, max_cells=32, max_depth=8,
        precision_digits=60,
    )
    assert cert.certified
    assert float(cert.gain_lower) <= abs(D[0, 0]) <= float(cert.gain_upper)


def test_invalid_empty_band_rejected():
    A = sp.csr_matrix([[-1.0]])
    with pytest.raises(ValueError):
        certify_maximum_gain_on_band(A, None, np.ones((1, 1)), np.ones((1, 1)), None, 1, 1)


def test_goal_oriented_derivative_bound_dominates_reference_derivative():
    A = sp.csr_matrix(np.array([[-2.0, 5.0], [0.0, -1.0]], dtype=np.complex128))
    E = sp.csr_matrix(np.array([[1.0, 0.1], [0.1, 1.5]], dtype=np.complex128))
    B = np.array([[1.0, 0.2j], [0.3, 1.0]], dtype=np.complex128)
    C = np.array([[1.0, 0.2], [0.0, 0.7j]], dtype=np.complex128)
    D = np.zeros((2, 2), dtype=np.complex128)
    w = 0.35
    cert = certify_point_gain(A, E, B, C, D, w, block_size=2, precision_digits=80)
    assert cert.certified
    M = 1j * w * E.toarray() - A.toarray()
    R = np.linalg.inv(M)
    derivative = -1j * C @ R @ E.toarray() @ R @ B
    true_norm = np.linalg.svd(derivative, compute_uv=False)[0]
    assert true_norm <= float(cert.derivative_matrix_norm_upper) * (1 + 1e-12)


def test_nonhermitian_descriptor_mass_matrix_interval_enclosure():
    A = sp.csr_matrix(np.array([[-3.0, 2.0, 0.0], [0.0, -2.0, 1.0], [0.2, 0.0, -4.0]], complex))
    E = sp.csr_matrix(np.array([[1.0, 0.2, 0.0], [0.0, 1.0, 0.1], [0.0, 0.0, 0.8]], complex))
    B = np.array([[1.0], [0.3j], [0.4]], complex)
    C = np.array([[0.7, 0.2, 1.0j]], complex)
    cert = certify_maximum_gain_on_band(
        A, E, B, C, None, -0.5, 1.5,
        abs_tol=0.25, rel_tol=0.0, initial_cells=2,
        max_cells=80, max_depth=12, block_size=3, precision_digits=80,
    )
    assert cert.certified
    lo, hi = mp.mpf(cert.gain_lower), mp.mpf(cert.gain_upper)
    for w in np.linspace(-0.5, 1.5, 21):
        val = dense_gain(A.toarray(), E.toarray(), B, C, np.zeros((1, 1)), float(w), dps=70)
        assert val <= hi
    assert lo <= hi


def test_valid_enclosure_is_distinguished_from_target_gap():
    A = sp.csr_matrix(np.array([[-2.0, 0.0], [0.0, -3.0]], complex))
    E = sp.eye(2, format="csr", dtype=complex)
    B = np.array([[1.0], [0.5]], complex)
    C = np.array([[0.2, 1.0]], complex)
    cert = certify_maximum_gain_on_band(
        A, E, B, C, None, -1.0, 1.0,
        abs_tol=1e-12, rel_tol=0.0, initial_cells=2,
        max_cells=2, max_depth=0, block_size=2, precision_digits=60,
    )
    assert cert.certified
    assert cert.coverage_ok
    assert not cert.target_met
    assert cert.gain_lower is not None and cert.gain_upper is not None
    assert float(cert.gain_lower) <= float(cert.gain_upper)
