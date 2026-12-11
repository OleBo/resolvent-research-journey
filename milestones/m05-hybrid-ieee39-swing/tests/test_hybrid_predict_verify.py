import numpy as np
import scipy.linalg as la
import scipy.sparse as sp

from hybrid_predict_verify import (
    AdaptiveTangentialRKPredictor,
    run_hybrid_predict_verify,
)
from ieee39_swing_dae import build_ieee39_swing_dae
from verified_resolvent_bounds import certify_frequency_interval


def test_predictor_finds_ieee39_band_peaks_as_candidates_only():
    model = build_ieee39_swing_dae()
    predictor = AdaptiveTangentialRKPredictor(
        max_basis=20, max_iterations=6, grid_size=101, peak_count=3
    )
    result = predictor.predict(model.A, model.E, model.B, model.C, model.D, (4.0, 10.0))
    assert result.status in {"completed", "prediction_stabilized", "basis_breakdown"}
    assert 0 < result.basis_dimension <= 20
    assert len(result.peaks) >= 2
    assert all(4.0 <= peak.frequency <= 10.0 for peak in result.peaks)
    assert "not a certificate" in result.to_json_dict()["role"]


def test_ieee39_descriptor_structure_and_finite_spectrum():
    model = build_ieee39_swing_dae()
    assert model.A.shape == (58, 58)
    assert model.E.shape == (58, 58)
    assert np.linalg.matrix_rank(model.E.toarray()) == 20
    assert model.B.shape == (58, 3)
    assert model.C.shape == (10, 58)
    eigs = la.eigvals(model.A.toarray(), model.E.toarray())
    finite = eigs[np.isfinite(eigs)]
    infinite_count = int(np.count_nonzero(~np.isfinite(eigs)))
    assert finite.size == 20
    assert infinite_count == 38
    # Ordinary generalized-eigenvalue diagnostic, not an interval stability proof.
    assert float(np.max(finite.real)) < 0.0


def test_descriptor_relative_perturbation_bound_is_verified():
    model = build_ieee39_swing_dae()
    cert = certify_frequency_interval(
        model.A, model.E, omega_center=7.7, radius=0.1,
        block_size=model.A.shape[0], precision_digits=40,
    )
    assert cert.certified
    assert cert.beta_interval is not None and cert.beta_interval > 0
    assert cert.norm_MinvE_upper is not None
    assert "relative perturbation" in cert.perturbation_method


def test_predictor_failure_falls_back_to_full_order_uniform_verification():
    class FailingPredictor:
        def predict(self, *args, **kwargs):
            raise RuntimeError("synthetic predictor failure")

    A = sp.diags([-1.0, -2.0, -3.0], format="csr")
    E = sp.eye(3, format="csr")
    B = np.array([[1.0], [0.4], [0.2]])
    C = np.array([[1.0, 0.2, 0.1]])
    D = np.zeros((1, 1))
    result = run_hybrid_predict_verify(
        A, E, B, C, D, 0.0, 2.0,
        predictor=FailingPredictor(),
        initial_cells=4, max_cells=24, max_depth=8,
        abs_tol=1e-3, rel_tol=0.15, precision_digits=40, block_size=3,
    )
    assert result.predictor is None
    assert "synthetic predictor failure" in result.predictor_error
    assert result.initial_breakpoints == ()
    assert result.verifier.certified
    assert result.verifier.coverage_ok
    assert result.verifier.target_met


def test_index1_schur_reference_matches_full_descriptor_transfer():
    from dae_schur_reference import eliminate_index1_algebraic_block

    model = build_ieee39_swing_dae()
    reduced = eliminate_index1_algebraic_block(
        model.A, model.E, model.B, model.C, model.D, n_differential=20
    )
    assert reduced.A.shape == (20, 20)
    assert reduced.E.shape == (20, 20)
    assert reduced.algebraic_condition_number < 1e8
    for omega in (0.5, 4.0, 5.68, 6.66, 7.66, 8.02, 10.0, 20.0):
        Hfull = model.C @ la.solve(
            (1j * omega * model.E - model.A).toarray(), model.B,
            assume_a="gen", check_finite=False,
        ) + model.D
        Hred = reduced.C @ la.solve(
            1j * omega * reduced.E - reduced.A, reduced.B,
            assume_a="gen", check_finite=False,
        ) + reduced.D
        assert np.allclose(Hfull, Hred, rtol=2e-9, atol=2e-11)
    full_eigs = la.eigvals(model.A.toarray(), model.E.toarray())
    full_finite = full_eigs[np.isfinite(full_eigs)]
    reduced_eigs = la.eigvals(reduced.A, reduced.E)
    from scipy.optimize import linear_sum_assignment
    rows, cols = linear_sum_assignment(np.abs(full_finite[:, None] - reduced_eigs[None, :]))
    assert np.max(np.abs(full_finite[rows] - reduced_eigs[cols])) < 1e-10
