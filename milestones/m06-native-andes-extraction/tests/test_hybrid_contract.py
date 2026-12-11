from types import SimpleNamespace

import numpy as np
import scipy.sparse as sp

from hybrid import hybrid_predict_verify as hpv


def _prediction(frequency):
    return hpv.PredictorResult(
        status="completed",
        band=(3.0, 4.7),
        basis_dimension=4,
        iterations=2,
        reduced_grid_size=101,
        peaks=(hpv.PredictedPeak(frequency, 5.0, 60),),
        reduced_gain_history=(4.8, 5.0),
        peak_frequency_history=(frequency, frequency),
        solve_count=3,
        message="unit-test prediction only",
    )


def test_predicted_breakpoints_are_interior_and_not_degenerate():
    interior = hpv.breakpoints_from_prediction(
        _prediction(4.0), (3.0, 4.7), initial_cells=4, peak_count=1,
    )
    assert len(interior) == 2
    assert 3.0 < interior[0] < 4.0 < interior[1] < 4.7

    # A peak at an existing mesh boundary, including optimizer roundoff,
    # must not add nearly coincident points.
    boundary_prediction = _prediction(3.9999999999999964)
    boundary = hpv.breakpoints_from_prediction(
        boundary_prediction, (3.0, 5.0), initial_cells=4, peak_count=1,
    )
    assert boundary == []


def test_rom_only_supplies_breakpoints_full_order_data_goes_to_verifier(monkeypatch):
    A = sp.csr_matrix([[-1.0, 0.1], [0.0, -2.0]])
    E = sp.eye(2, format="csr")
    B = np.array([[1.0], [0.0]])
    C = np.array([[1.0, 0.0]])
    D = np.zeros((1, 1))
    captured = {}

    class FixedPredictor:
        def predict(self, *args):
            captured["predictor_args"] = args
            return _prediction(4.0)

    fake_verifier = SimpleNamespace(
        certified=True, target_met=True, coverage_ok=True,
        to_json_dict=lambda: {"certified": True},
    )

    def fake_certifier(A_arg, E_arg, B_arg, C_arg, D_arg, lo, hi, **kwargs):
        captured["verifier_args"] = (A_arg, E_arg, B_arg, C_arg, D_arg, lo, hi)
        captured["verifier_options"] = kwargs
        return fake_verifier

    monkeypatch.setattr(hpv, "certify_maximum_gain_on_band", fake_certifier)
    result = hpv.run_hybrid_predict_verify(
        A, E, B, C, D, 3.0, 4.7,
        predictor=FixedPredictor(), predictor_peak_count=1,
        initial_cells=4, max_cells=20,
    )
    args = captured["verifier_args"]
    assert args[0] is A and args[1] is E and args[2] is B and args[3] is C and args[4] is D
    assert args[5:7] == (3.0, 4.7)
    assert captured["verifier_options"]["initial_breakpoints"] == list(result.initial_breakpoints)
    assert result.predictor_used_for == "additional frequency partition points only"
    assert "original full-order" in result.proof_data_source
    assert result.verifier is fake_verifier
