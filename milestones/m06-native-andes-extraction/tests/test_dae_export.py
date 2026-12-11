from types import SimpleNamespace

import numpy as np
import pytest
import scipy.sparse as sp

from andes_native_ieee39.dae_export import (
    andes_sparse_to_scipy,
    assemble_descriptor,
    build_load_speed_io,
    load_descriptor_export,
    schur_reference,
    validate_full_vs_schur,
)


class FakeCvxoptSparse:
    """Minimal CVXOPT/ANDES triplet interface for conversion tests."""

    def __init__(self, rows, cols, values, shape):
        self.I = rows
        self.J = cols
        self.V = values
        self.size = shape


def _small_descriptor():
    # Coordinates are (two differential states, one zero-Tf state, one y).
    A = sp.csr_matrix([
        [-1.0, 0.0,  1.0,  1.0],
        [ 0.0,-2.0,  2.0,  0.5],
        [ 0.2, 0.0, -1.0,  1.0],
        [ 0.0, 0.3,  1.0, -2.0],
    ])
    E = sp.diags([2.0, 3.0, 0.0, 0.0], format="csr")
    B = np.array([[1.0], [0.2], [0.3], [1.0]])
    C = np.array([[1.0, 0.0, 0.0, 0.0], [0.0, 0.1, 0.0, 1.0]])
    D = np.array([[0.0], [0.05]])
    return A, E, B, C, D


def test_sparse_triplet_conversion_and_duplicates():
    obj = FakeCvxoptSparse([0, 0, 1], [1, 1, 0], [1.0, 2.0, -4.0], (2, 2))
    got = andes_sparse_to_scipy(obj, name="fake")
    np.testing.assert_array_equal(got.toarray(), [[0.0, 3.0], [-4.0, 0.0]])


def test_descriptor_block_assembly():
    fx = sp.csr_matrix([[-1.0, 0.2], [0.0, -2.0]])
    fy = sp.csr_matrix([[1.0], [0.5]])
    gx = sp.csr_matrix([[0.3, 0.4]])
    gy = sp.csr_matrix([[-3.0]])
    A, E = assemble_descriptor(fx, fy, gx, gy, [2.0, 0.0])
    assert A.shape == (3, 3)
    assert E.shape == (3, 3)
    np.testing.assert_array_equal(E.diagonal(), [2.0, 0.0, 0.0])
    np.testing.assert_array_equal(A.toarray(), [[-1.0, 0.2, 1.0], [0.0, -2.0, 0.5], [0.3, 0.4, -3.0]])


def test_load_speed_io_sign_and_coordinate_mapping():
    dae = SimpleNamespace(n=3, m=4)
    bus = SimpleNamespace(
        idx=SimpleNamespace(v=np.array([1, 2, 3, 4])),
        a=SimpleNamespace(a=np.array([0, 1, 2, 3])),
    )
    pq = SimpleNamespace(n=2, bus=SimpleNamespace(v=np.array([2, 3])))
    genrou = SimpleNamespace(
        n=2,
        group="SynGen",
        omega=SimpleNamespace(a=np.array([0, 1])),
        bus=SimpleNamespace(v=np.array([30, 31])),
        idx=SimpleNamespace(v=np.array(["G1", "G2"])),
    )
    system = SimpleNamespace(dae=dae, Bus=bus, PQ=pq, models={"GENROU": genrou})
    B, C, D, in_labels, out_labels = build_load_speed_io(system, load_buses=[2, 3])
    assert B.shape == (7, 2)
    assert B[4, 0] == 1.0  # nx + Bus.a[bus 2]
    assert B[5, 1] == 1.0  # nx + Bus.a[bus 3]
    assert np.count_nonzero(B) == 2
    np.testing.assert_array_equal(C[:, :3], [[1, 0, 0], [0, 1, 0]])
    assert np.count_nonzero(C[:, 3:]) == 0
    assert D.shape == (2, 2) and np.count_nonzero(D) == 0
    assert len(in_labels) == 2 and len(out_labels) == 2


def test_load_io_rejects_bus_without_pq_load():
    system = SimpleNamespace(
        dae=SimpleNamespace(n=1, m=2),
        Bus=SimpleNamespace(idx=SimpleNamespace(v=[1, 2]), a=SimpleNamespace(a=[0, 1])),
        PQ=SimpleNamespace(n=1, bus=SimpleNamespace(v=[1])),
        models={"GENROU": SimpleNamespace(
            n=1, group="SynGen", omega=SimpleNamespace(a=[0]),
            bus=SimpleNamespace(v=[9]), idx=SimpleNamespace(v=["G9"]),
        )},
    )
    with pytest.raises(ValueError, match="no active PQ load"):
        build_load_speed_io(system, load_buses=[2])




def test_load_speed_io_excludes_disabled_synchronous_machines():
    dae = SimpleNamespace(n=2, m=2)
    bus = SimpleNamespace(
        idx=SimpleNamespace(v=np.array([1, 2])),
        a=SimpleNamespace(a=np.array([0, 1])),
    )
    pq = SimpleNamespace(n=2, bus=SimpleNamespace(v=np.array([1, 2])))
    genrou = SimpleNamespace(
        n=2, group="SynGen",
        omega=SimpleNamespace(a=np.array([0, -1])),
        bus=SimpleNamespace(v=np.array([30, 31])),
        idx=SimpleNamespace(v=np.array(["G30", "G31"])),
        ue=SimpleNamespace(v=np.array([1, 0])),
    )
    system = SimpleNamespace(dae=dae, Bus=bus, PQ=pq, models={"GENROU": genrou})
    B, C, D, _, labels = build_load_speed_io(system, load_buses=[1, 2])
    assert C.shape == (1, 4)
    assert C[0, 0] == 1.0
    assert len(labels) == 1 and "G30" in labels[0]


def test_schur_transfer_matches_full_descriptor():
    A, E, B, C, D = _small_descriptor()
    reference = schur_reference(A, E, B, C, D, n_state_variables=3)
    assert reference.diagnostics["differential_coordinates"] == 2
    assert reference.diagnostics["zero_mass_state_coordinates"] == 1
    assert reference.diagnostics["algebraic_coordinates"] == 1
    assert len(reference.diagnostics["finite_poles_real_imag"]) == 2
    assert reference.diagnostics["stability_status"].startswith("ordinary floating-point")
    report = validate_full_vs_schur(A, E, B, C, D, reference, [0.1, 0.8, 2.0, 5.0])
    assert report["max_relative_transfer_error"] < 1e-12


def test_schur_requires_explicit_state_boundary():
    A, E, B, C, D = _small_descriptor()
    with pytest.raises(ValueError, match="n_state_variables"):
        schur_reference(A, E, B, C, D, n_state_variables=0)


def test_export_bundle_round_trip(tmp_path):
    from scipy.sparse import save_npz
    A, E, B, C, D = _small_descriptor()
    save_npz(tmp_path / "A.npz", A)
    save_npz(tmp_path / "E.npz", E)
    np.save(tmp_path / "B.npy", B)
    np.save(tmp_path / "C.npy", C)
    np.save(tmp_path / "D.npy", D)
    (tmp_path / "metadata.json").write_text('{"schema_version":"1.0"}', encoding="utf-8")
    loaded = load_descriptor_export(tmp_path)
    np.testing.assert_array_equal(loaded.A.toarray(), A.toarray())
    np.testing.assert_array_equal(loaded.E.toarray(), E.toarray())
    np.testing.assert_array_equal(loaded.B, B)
    np.testing.assert_array_equal(loaded.C, C)
    np.testing.assert_array_equal(loaded.D, D)


def test_descriptor_export_requires_andes_only_at_runtime(monkeypatch, tmp_path):
    # The package intentionally does not import ANDES at module import time.
    # This allows the pure matrix-construction and Schur tests to run without it.
    from andes_native_ieee39 import dae_export
    import builtins

    real_import = builtins.__import__

    def no_andes(name, *args, **kwargs):
        if name == "andes":
            raise ImportError("blocked for unit test")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", no_andes)
    with pytest.raises(RuntimeError, match="ANDES is not installed"):
        dae_export.export_from_andes("not-a-case.xlsx", tmp_path)


def test_export_from_andes_pipeline_with_test_double(tmp_path, monkeypatch):
    """Exercise the full exporter control flow without pretending to run ANDES."""
    import sys
    import types

    from andes_native_ieee39.dae_export import export_from_andes

    case_file = tmp_path / "mock_dynamic_case.xlsx"
    case_file.write_bytes(b"mock case bytes for exporter plumbing test")
    fx = sp.csr_matrix([[-1.0, 0.1], [0.2, -1.5]])
    fy = sp.csr_matrix([[0.1, 0.0], [0.0, 0.3]])
    gx = sp.csr_matrix([[0.2, 0.0], [0.0, 0.2]])
    gy = sp.csr_matrix([[-2.0, 0.1], [0.1, -2.5]])

    genrou = SimpleNamespace(
        n=1,
        group="SynGen",
        omega=SimpleNamespace(a=np.array([0])),
        bus=SimpleNamespace(v=np.array([30])),
        idx=SimpleNamespace(v=np.array(["GENROU_30"])),
    )
    dae = SimpleNamespace(
        n=2, m=2, Tf=np.array([1.0, 0.0]),
        fx=fx, fy=fy, gx=gx, gy=gy,
        f=np.zeros(2), g=np.zeros(2),
    )
    system = SimpleNamespace(
        dae=dae,
        Bus=SimpleNamespace(
            idx=SimpleNamespace(v=np.array([1, 2])),
            a=SimpleNamespace(a=np.array([0, 1])),
        ),
        PQ=SimpleNamespace(n=2, bus=SimpleNamespace(v=np.array([1, 2]))),
        models={"GENROU": genrou},
        exist=SimpleNamespace(
            tds={"GENROU": genrou},
            pflow_tds={"GENROU": genrou, "Bus": object(), "Line": object()},
        ),
        PFlow=SimpleNamespace(converged=True, run=lambda: True),
        TDS=SimpleNamespace(
            initialized=False, test_ok=None,
            config=SimpleNamespace(tol=1e-4, test_init=1),
        ),
        j_update=lambda models: captured_jacobian_models.append(models),
    )
    def _fake_tds_init():
        system.TDS.initialized = True
        system.TDS.test_ok = True
    system.TDS.init = _fake_tds_init

    captured_jacobian_models = []
    andes_module = types.ModuleType("andes")
    andes_module.__version__ = "unit-test-double"
    andes_module.load = lambda *args, **kwargs: system
    monkeypatch.setitem(sys.modules, "andes", andes_module)

    out = tmp_path / "exported"
    model = export_from_andes(
        str(case_file), out, load_buses=[1, 2],
        validation_frequencies=[0.1, 0.5, 1.0],
    )
    assert model.A.shape == (4, 4)
    assert model.E.shape == (4, 4)
    assert model.B.shape == (4, 2)
    assert model.C.shape == (1, 4)
    assert model.metadata["operating_point"]["equilibrium_residual_pass"]
    assert model.metadata["transfer_consistency"]["max_relative_transfer_error"] < 1e-12
    assert len(captured_jacobian_models) == 1
    assert "Bus" in captured_jacobian_models[0] and "Line" in captured_jacobian_models[0]
    assert (out / "metadata.json").exists()
    assert (out / "schur_reference.npz").exists()

    reloaded = load_descriptor_export(out)
    np.testing.assert_array_equal(reloaded.A.toarray(), model.A.toarray())
    np.testing.assert_array_equal(reloaded.B, model.B)
    altered = model.B.copy()
    altered[0, 0] += 1.0
    np.save(out / "B.npy", altered)
    with pytest.raises(ValueError, match="checksum mismatch"):
        load_descriptor_export(out)
