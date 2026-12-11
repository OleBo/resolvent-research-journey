"""Export a native ANDES equilibrium DAE as an input-output descriptor system.

The exporter is intentionally strict about the interface it assumes:

    Tf xdot = f(x,y,u),       0 = g(x,y,u)

and about the ANDES bus convention ``load - injection = 0``.  It extracts the
Jacobian blocks after a successful power flow and TDS initialization.  The
input matrix represents positive active-load increments (per unit) added to
the active-power balance residual at selected buses.  Outputs are synchronous
generator speed deviations (per unit).

The descriptor matrices are the stored binary64 coefficients.  Sparse-LU
checks and transfer comparisons are numerical diagnostics, not interval proofs
of pencil regularity, index, or stability.
"""
from __future__ import annotations

from dataclasses import dataclass
from hashlib import sha256
import importlib.metadata
import json
from pathlib import Path
import platform
from typing import Any, Iterable, Sequence

import numpy as np
import scipy
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla


@dataclass(frozen=True)
class DescriptorIO:
    A: sp.csr_matrix
    E: sp.csr_matrix
    B: np.ndarray
    C: np.ndarray
    D: np.ndarray
    metadata: dict[str, Any]


def andes_sparse_to_scipy(matrix: Any, *, name: str = "matrix") -> sp.csr_matrix:
    """Convert SciPy or ANDES/CVXOPT-style sparse matrices to canonical CSR."""
    if sp.issparse(matrix):
        out = matrix.tocsr().astype(np.float64, copy=True)
    elif all(hasattr(matrix, attr) for attr in ("I", "J", "V", "size")):
        shape = tuple(int(v) for v in matrix.size)
        rows = np.asarray(matrix.I, dtype=np.int64)
        cols = np.asarray(matrix.J, dtype=np.int64)
        data = np.asarray(matrix.V, dtype=np.float64)
        if not (rows.size == cols.size == data.size):
            raise ValueError(f"{name}: inconsistent sparse triplet arrays")
        out = sp.coo_matrix((data, (rows, cols)), shape=shape).tocsr()
    else:
        arr = np.asarray(matrix, dtype=np.float64)
        if arr.ndim != 2:
            raise ValueError(f"{name}: expected a two-dimensional matrix")
        out = sp.csr_matrix(arr)
    out.sum_duplicates()
    out.eliminate_zeros()
    if not np.all(np.isfinite(out.data)):
        raise ValueError(f"{name}: contains non-finite entries")
    return out


def assemble_descriptor(
    fx: Any, fy: Any, gx: Any, gy: Any, tf: Sequence[float]
) -> tuple[sp.csr_matrix, sp.csr_matrix]:
    """Assemble A=[[fx,fy],[gx,gy]], E=diag(Tf,0) from ANDES Jacobians."""
    fx = andes_sparse_to_scipy(fx, name="fx")
    fy = andes_sparse_to_scipy(fy, name="fy")
    gx = andes_sparse_to_scipy(gx, name="gx")
    gy = andes_sparse_to_scipy(gy, name="gy")
    tf = np.asarray(tf, dtype=np.float64).reshape(-1)
    n, m = fx.shape[0], gy.shape[0]
    if fx.shape != (n, n) or fy.shape != (n, m) or gx.shape != (m, n) or gy.shape != (m, m):
        raise ValueError(
            f"incompatible Jacobian block shapes: fx={fx.shape}, fy={fy.shape}, "
            f"gx={gx.shape}, gy={gy.shape}"
        )
    if tf.size != n or not np.all(np.isfinite(tf)) or np.any(tf < 0):
        raise ValueError("Tf must be a finite nonnegative vector of length n_x")
    A = sp.bmat([[fx, fy], [gx, gy]], format="csr", dtype=np.float64)
    E = sp.block_diag((sp.diags(tf, format="csr"), sp.csr_matrix((m, m))), format="csr")
    if A.shape != E.shape or A.shape != (n + m, n + m):
        raise RuntimeError("descriptor assembly produced inconsistent dimensions")
    return A, E


def _index_number(value: Any) -> int:
    """Convert ANDES IdxParam values to integer bus/device identifiers."""
    if isinstance(value, bytes):
        value = value.decode()
    return int(float(str(value).strip()))


def _values(variable: Any, field: str) -> np.ndarray:
    if not hasattr(variable, field):
        raise AttributeError(f"ANDES variable {variable!r} has no {field!r} attribute")
    return np.asarray(getattr(variable, field)).reshape(-1)


def _max_abs(value: Any) -> float:
    arr = np.asarray(value, dtype=np.float64).reshape(-1)
    return float(np.max(np.abs(arr), initial=0.0))


def _model_inventory(system: Any) -> list[dict[str, Any]]:
    result = []
    models = getattr(system, "models", {})
    if isinstance(models, dict):
        items = models.items()
    else:
        items = ((name, getattr(system, name, None)) for name in dir(system))
    for name, model in items:
        count = getattr(model, "n", None)
        if count is None:
            continue
        try:
            count = int(count)
        except (TypeError, ValueError):
            continue
        if count:
            result.append({"model": str(name), "count": count, "group": str(getattr(model, "group", ""))})
    return sorted(result, key=lambda x: x["model"])


def _synchronous_speed_states(system: Any, nx: int) -> tuple[list[int], list[str]]:
    """Collect omega state addresses from registered synchronous-generator models."""
    addresses: list[int] = []
    labels: list[str] = []
    models = getattr(system, "models", {})
    if isinstance(models, dict):
        items = models.items()
    else:
        items = ((name, getattr(system, name, None)) for name in dir(system))
    for name, model in items:
        if model is None or int(getattr(model, "n", 0) or 0) == 0:
            continue
        group = str(getattr(model, "group", ""))
        # ANDES synchronous generator models are registered in SynGen.
        if "SynGen" not in group and str(name).upper() not in {
            "GENROU", "GENCLS", "GENSAL", "GENROE", "GENSAE", "GENROE", "GENROA"
        }:
            continue
        omega = getattr(model, "omega", None)
        bus = getattr(model, "bus", None)
        idx = getattr(model, "idx", None)
        if omega is None or bus is None or idx is None or not hasattr(omega, "a"):
            continue
        addr = np.asarray(omega.a, dtype=int).reshape(-1)
        buses = _values(bus, "v")
        device_ids = _values(idx, "v")
        if not (addr.size == buses.size == device_ids.size):
            raise ValueError(f"{name}: omega/bus/idx arrays have inconsistent lengths")

        # Exclude disabled devices when ANDES exposes an effective or raw
        # status vector. DAE compaction may assign them negative addresses.
        active = None
        for status_name in ("ue", "u"):
            status_obj = getattr(model, status_name, None)
            if status_obj is not None and hasattr(status_obj, "v"):
                status_values = np.asarray(status_obj.v).reshape(-1)
                if status_values.size == addr.size:
                    active = np.asarray(status_values, dtype=float) > 0.5
                    break
        if active is not None:
            addr = addr[active]
            buses = buses[active]
            device_ids = device_ids[active]

        for a, b, dev in zip(addr, buses, device_ids):
            a = int(a)
            if not 0 <= a < nx:
                raise ValueError(f"{name}.{dev}: omega address {a} outside 0..{nx-1}")
            addresses.append(a)
            labels.append(f"{name}:{dev}@bus{_index_number(b)}.omega")
    if not addresses:
        raise RuntimeError(
            "No synchronous-generator omega states were found. The selected case may be a "
            "power-flow-only case; choose an IEEE39 workbook containing dynamic SynGen models."
        )
    if len(set(addresses)) != len(addresses):
        raise RuntimeError("duplicate omega state addresses found across generator models")
    return addresses, labels


def build_load_speed_io(
    system: Any,
    *,
    load_buses: Sequence[int] = (15, 20, 23),
) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[str], list[str]]:
    """Build B,C,D for additive load-disturbance ports and speed outputs.

    The disturbance is an independent additive port in the active-power
    balance residual, not an asserted derivative with respect to PQ.p0. ANDES
    documents the Bus balance as ``load - injection = 0``, so its coefficient
    in the selected Bus.a residual row is +1. This definition is independent
    of the TDS constant-power/current/impedance conversion of the static PQ
    model. The selected bus must nevertheless contain a PQ load so the port
    has an unambiguous physical interpretation as an incremental load input.
    """
    dae = system.dae
    nx, ny = int(dae.n), int(dae.m)
    buses = system.Bus
    bus_ids = [_index_number(v) for v in _values(buses.idx, "v")]
    bus_a_rows = np.asarray(buses.a.a, dtype=int).reshape(-1)
    if len(bus_ids) != bus_a_rows.size:
        raise ValueError("Bus.idx and Bus.a address arrays have inconsistent lengths")
    bus_address = dict(zip(bus_ids, bus_a_rows.tolist()))

    # Require the selected input bus to contain an active static PQ load.
    pq = getattr(system, "PQ", None)
    pq_buses = set()
    if pq is not None and int(getattr(pq, "n", 0) or 0) > 0:
        pq_bus_values = _values(pq.bus, "v")
        pq_status = getattr(pq, "u", None)
        if pq_status is not None and hasattr(pq_status, "v"):
            status_values = np.asarray(pq_status.v).reshape(-1)
            if status_values.size == pq_bus_values.size:
                pq_bus_values = pq_bus_values[np.asarray(status_values, dtype=float) > 0.5]
        pq_buses = {_index_number(v) for v in pq_bus_values}

    load_buses = tuple(int(v) for v in load_buses)
    if not load_buses or len(set(load_buses)) != len(load_buses):
        raise ValueError("load_buses must be a nonempty sequence without duplicates")
    missing = [b for b in load_buses if b not in bus_address]
    if missing:
        raise ValueError(f"input bus numbers do not exist in this case: {missing}")
    no_load = [b for b in load_buses if b not in pq_buses]
    if no_load:
        raise ValueError(
            f"selected buses have no active PQ load in this case: {no_load}; "
            f"available PQ buses include {sorted(pq_buses)[:25]}"
        )
    input_rows = [int(bus_address[b]) for b in load_buses]
    if any(r < 0 or r >= ny for r in input_rows):
        raise ValueError("Bus.a equation addresses are outside the algebraic residual vector")

    B = np.zeros((nx + ny, len(load_buses)), dtype=np.float64)
    for j, row in enumerate(input_rows):
        B[nx + row, j] = 1.0

    omega_addr, output_labels = _synchronous_speed_states(system, nx)
    C = np.zeros((len(omega_addr), nx + ny), dtype=np.float64)
    C[np.arange(len(omega_addr)), omega_addr] = 1.0
    D = np.zeros((len(omega_addr), len(load_buses)), dtype=np.float64)
    input_labels = [f"+1 pu additive active-load disturbance at bus {b}" for b in load_buses]
    return B, C, D, input_labels, output_labels


@dataclass
class SchurReference:
    differential_indices: np.ndarray
    algebraic_state_indices: np.ndarray
    mass_diagonal: np.ndarray
    A_s: np.ndarray
    B_s: np.ndarray
    C_s: np.ndarray
    D_s: np.ndarray
    algebraic_block_lu: Any
    diagnostics: dict[str, Any]


def schur_reference(
    A: sp.spmatrix, E: sp.spmatrix, B: np.ndarray, C: np.ndarray, D: np.ndarray,
    *, n_state_variables: int,
) -> SchurReference:
    """Numerically eliminate zero-mass states and algebraics (index-1 test).

    This is an ordinary sparse-LU consistency diagnostic.  Successful LU is
    not a validated nonsingularity proof.
    """
    A = A.tocsr()
    E = E.tocsr()
    n = A.shape[0]
    # The original ANDES state/algebraic boundary must be passed explicitly:
    # zero-Tf states may occur at the end of the state block and cannot be
    # distinguished from appended algebraic variables by E's diagonal alone.
    nx = int(n_state_variables)
    if not A.shape[0] == A.shape[1] or E.shape != A.shape:
        raise ValueError("A and E must be square and have identical shapes")
    if not 0 < nx <= A.shape[0]:
        raise ValueError("n_state_variables is outside the descriptor dimension")
    B = np.asarray(B, dtype=np.float64)
    C = np.asarray(C, dtype=np.float64)
    D = np.asarray(D, dtype=np.float64)
    if B.ndim != 2 or B.shape[0] != A.shape[0]:
        raise ValueError("B has incompatible dimensions")
    if C.ndim != 2 or C.shape[1] != A.shape[0]:
        raise ValueError("C has incompatible dimensions")
    if D.shape != (C.shape[0], B.shape[1]):
        raise ValueError("D has incompatible dimensions")
    if not all(np.all(np.isfinite(v)) for v in (B, C, D)):
        raise ValueError("B, C and D must be finite")
    diag = E.diagonal()
    tf = np.asarray(diag[:nx], dtype=float)
    if np.any(np.abs(diag[nx:]) > 0):
        raise ValueError("appended algebraic coordinates must have zero mass")
    if np.any(tf < 0) or not np.all(np.isfinite(tf)):
        raise ValueError("mass diagonal must be finite and nonnegative")
    dx = np.flatnonzero(tf != 0)
    zx = np.flatnonzero(tf == 0)
    ay = np.arange(nx, n, dtype=int)
    # Aaa coordinates are x_z followed by all algebraic y coordinates.
    alg = np.concatenate((zx, ay))
    Add = A[dx, :][:, dx].toarray()
    Ada = A[dx, :][:, alg].toarray()
    Aad = A[alg, :][:, dx].tocsr()
    Aaa = A[alg, :][:, alg].tocsc()
    if Aaa.shape[0] == 0:
        raise ValueError("empty algebraic block: unexpected pure ODE descriptor")
    try:
        lu = spla.splu(Aaa)
    except RuntimeError as exc:
        raise RuntimeError(
            "The zero-mass/algebraic block is numerically singular; cannot form an index-1 Schur reference."
        ) from exc
    Aad_dense = Aad.toarray()
    inv_Aad = lu.solve(Aad_dense)
    inv_Ba = lu.solve(np.asarray(B, dtype=np.float64)[alg, :])
    As = Add - Ada @ inv_Aad
    Bs = np.asarray(B, dtype=np.float64)[dx, :] - Ada @ inv_Ba
    C_d = np.asarray(C, dtype=np.float64)[:, dx]
    C_a = np.asarray(C, dtype=np.float64)[:, alg]
    Cs = C_d - C_a @ inv_Aad
    Ds = np.asarray(D, dtype=np.float64) - C_a @ inv_Ba
    # Generalized eigenvalues of (A_s, T_d) give finite-pole diagnostics
    # for the Schur-reduced differential dynamics. This dense QZ result is
    # descriptive only; it is not a validated stability proof.
    poles = la.eigvals(As, np.diag(tf[dx]), check_finite=True)
    spectral_abscissa = float(np.max(poles.real, initial=-np.inf))
    diagnostics = {
        "differential_coordinates": int(dx.size),
        "zero_mass_state_coordinates": int(zx.size),
        "algebraic_coordinates": int(ay.size),
        "algebraic_block_shape": list(Aaa.shape),
        "algebraic_block_nnz": int(Aaa.nnz),
        "sparse_lu_succeeded": True,
        "index_one_status": "numerically consistent with index-1; no validated nonsingularity proof",
        "finite_poles_real_imag": [[float(v.real), float(v.imag)] for v in poles],
        "spectral_abscissa": spectral_abscissa,
        "numerically_hurwitz": bool(spectral_abscissa < 0.0),
        "stability_status": "ordinary floating-point generalized-eigenvalue diagnostic only; not a validated Hurwitz proof",
    }
    return SchurReference(dx, zx, tf[dx], As, Bs, Cs, Ds, lu, diagnostics)


def validate_full_vs_schur(
    A: sp.spmatrix, E: sp.spmatrix, B: np.ndarray, C: np.ndarray, D: np.ndarray,
    reference: SchurReference, frequencies: Sequence[float],
) -> dict[str, Any]:
    """Compare full descriptor transfer and independently Schur-reduced transfer."""
    A = A.tocsc()
    E = E.tocsc()
    full_errors = []
    full_gains = []
    red_gains = []
    for omega in frequencies:
        M = 1j * float(omega) * E - A
        x = spla.splu(M).solve(np.asarray(B, dtype=np.complex128))
        H_full = np.asarray(C, dtype=np.complex128) @ x + D
        Mr = 1j * float(omega) * np.diag(reference.mass_diagonal) - reference.A_s
        xr = la.solve(Mr, reference.B_s.astype(np.complex128), assume_a="gen")
        H_red = reference.C_s @ xr + reference.D_s
        den = max(float(la.norm(H_full, 2)), np.finfo(float).tiny)
        full_errors.append(float(la.norm(H_full - H_red, 2) / den))
        full_gains.append(float(la.svdvals(H_full)[0]))
        red_gains.append(float(la.svdvals(H_red)[0]))
    return {
        "frequencies_rad_s": [float(v) for v in frequencies],
        "relative_transfer_errors": full_errors,
        "max_relative_transfer_error": max(full_errors, default=0.0),
        "full_descriptor_sampled_gains": full_gains,
        "schur_reference_sampled_gains": red_gains,
        "status": "floating-point structural consistency check only",
    }


def _sha256_file(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _matrix_sha256(M: sp.spmatrix) -> str:
    M = M.tocsr()
    h = sha256()
    h.update(np.asarray(M.shape, dtype=np.int64).tobytes())
    h.update(M.indptr.astype(np.int64, copy=False).tobytes())
    h.update(M.indices.astype(np.int64, copy=False).tobytes())
    h.update(M.data.astype(np.float64, copy=False).tobytes())
    return h.hexdigest()


def export_from_andes(
    case: str,
    output_dir: str | Path,
    *,
    load_buses: Sequence[int] = (15, 20, 23),
    validation_frequencies: Sequence[float] = (0.25, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0, 20.0),
) -> DescriptorIO:
    """Load, solve, initialize and export a dynamic ANDES case.

    ANDES is imported inside the function so unit tests for the matrix
    conversion layer can run without an ANDES installation.
    """
    try:
        import andes
    except ImportError as exc:
        raise RuntimeError(
            "ANDES is not installed. Install it with `python -m pip install andes`, "
            "then run `andes prepare` before this export."
        ) from exc

    case_path = Path(case).expanduser()
    if not case_path.exists():
        case_path = Path(andes.get_case(case))
    if not case_path.exists():
        raise FileNotFoundError(f"ANDES case file not found: {case}")

    system = andes.load(str(case_path), setup=True, no_output=True, default_config=True)
    if not system.PFlow.run() or not bool(getattr(system.PFlow, "converged", False)):
        raise RuntimeError("ANDES power flow did not converge; no DAE export was produced")
    # Require ANDES' initialization residual test; without it the extracted
    # Jacobian might describe a point that is not an equilibrium.
    if hasattr(getattr(system.TDS, "config", None), "test_init"):
        system.TDS.config.test_init = 1
    system.TDS.init()
    if not bool(getattr(system.TDS, "initialized", False)):
        raise RuntimeError("ANDES TDS initialization did not complete")
    if getattr(system.TDS, "test_ok", None) is not True:
        raise RuntimeError(
            "ANDES TDS equilibrium residual test did not pass; no descriptor export was produced"
        )

    # Recompute the complete TDS Jacobian at the initialized equilibrium.
    # ANDES TDS uses the `pflow_tds` model set here: it includes both dynamic
    # models and the static network/load models whose equations remain part
    # of the descriptor DAE. Using only `exist.tds` would omit contributions
    # from models that are PFlow-enabled but not separately TDS-flagged.
    system.j_update(system.exist.pflow_tds)
    dae = system.dae
    fx = andes_sparse_to_scipy(dae.fx, name="dae.fx")
    fy = andes_sparse_to_scipy(dae.fy, name="dae.fy")
    gx = andes_sparse_to_scipy(dae.gx, name="dae.gx")
    gy = andes_sparse_to_scipy(dae.gy, name="dae.gy")
    tf = np.asarray(dae.Tf, dtype=np.float64).reshape(-1)
    A, E = assemble_descriptor(fx, fy, gx, gy, tf)
    B, C, D, input_labels, output_labels = build_load_speed_io(system, load_buses=load_buses)

    f_residual = _max_abs(dae.f)
    g_residual = _max_abs(dae.g)
    max_residual = max(f_residual, g_residual)
    equilibrium_tolerance = float(getattr(system.TDS.config, "tol", 1e-4))
    equilibrium_residual_pass = bool(
        system.TDS.test_ok is True and max_residual < equilibrium_tolerance
    )
    if not equilibrium_residual_pass:
        raise RuntimeError(
            f"post-initialization residual check failed: max={max_residual:g}, "
            f"TDS tolerance={equilibrium_tolerance:g}"
        )
    schur = schur_reference(A, E, B, C, D, n_state_variables=int(dae.n))
    transfer_check = validate_full_vs_schur(A, E, B, C, D, schur, validation_frequencies)

    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    sp.save_npz(out / "A.npz", A)
    sp.save_npz(out / "E.npz", E)
    np.save(out / "B.npy", B)
    np.save(out / "C.npy", C)
    np.save(out / "D.npy", D)
    np.savez_compressed(
        out / "schur_reference.npz",
        differential_indices=schur.differential_indices,
        algebraic_state_indices=schur.algebraic_state_indices,
        mass_diagonal=schur.mass_diagonal,
        A_s=schur.A_s,
        B_s=schur.B_s,
        C_s=schur.C_s,
        D_s=schur.D_s,
    )
    try:
        andes_version = importlib.metadata.version("andes")
    except importlib.metadata.PackageNotFoundError:
        andes_version = str(getattr(andes, "__version__", "unknown"))

    inventory = _model_inventory(system)
    metadata: dict[str, Any] = {
        "schema_version": "1.0",
        "case_argument": str(case),
        "case_path": str(case_path.resolve()),
        "case_sha256": _sha256_file(case_path),
        "andes_version": andes_version,
        "python_version": platform.python_version(),
        "numpy_version": np.__version__,
        "scipy_version": scipy.__version__,
        "operating_point": {
            "pflow_converged": bool(system.PFlow.converged),
            "tds_initialized": bool(system.TDS.initialized),
            "max_abs_f_residual": f_residual,
            "max_abs_g_residual": g_residual,
            "max_abs_residual": max_residual,
            "equilibrium_tolerance": equilibrium_tolerance,
            "andes_test_init_passed": bool(system.TDS.test_ok is True),
            "equilibrium_residual_pass": equilibrium_residual_pass,
        },
        "model_inventory": inventory,
        "dimensions": {
            "n_differential_state_variables": int(dae.n),
            "n_algebraic_variables": int(dae.m),
            "descriptor_order": int(A.shape[0]),
            "rank_E_by_exact_nonzero_Tf_count": int(np.count_nonzero(tf)),
            "zero_Tf_state_count": int(np.count_nonzero(tf == 0.0)),
            "n_inputs": int(B.shape[1]),
            "n_outputs": int(C.shape[0]),
            "A_nnz": int(A.nnz),
            "E_nnz": int(E.nnz),
        },
        "input_definition": {
            "kind": "additive positive active-load disturbance port",
            "units": "per unit on the ANDES system base",
            "buses": [int(v) for v in load_buses],
            "labels": input_labels,
            "residual_convention": "ANDES Bus power balance is load minus injection = 0; an additive positive load disturbance enters the selected Bus.a residual with +1",
            "parameter_derivative_note": "B is an additive exogenous port, not automatically the derivative with respect to the PQ.p0 parameter; native PQ.p0 sensitivity must account for the configured TDS constant-P/I/Z conversion weights.",
        },
        "output_definition": {
            "kind": "synchronous generator speed deviation",
            "units": "per unit",
            "labels": output_labels,
        },
        "descriptor_convention": "Tf*xdot=f(x,y,u), 0=g(x,y,u); A=[[fx,fy],[gx,gy]], E=diag(Tf,0), B=[fu;gu]",
        "schur_diagnostics": schur.diagnostics,
        "transfer_consistency": transfer_check,
        "claims": {
            "index_one": "not certified; sparse-LU success is a floating-point diagnostic",
            "pencil_regularity": "not interval-certified",
            "stability": "not interval-certified",
            "global_hinf": "not certified by this export step",
            "interval_coefficients": "exact binary64 data exported; subsequent verifier treats stored coefficients as exact inputs",
        },
        "matrix_sha256": {
            "A": _matrix_sha256(A),
            "E": _matrix_sha256(E),
            "B": sha256(np.asarray(B, dtype=np.float64).tobytes()).hexdigest(),
            "C": sha256(np.asarray(C, dtype=np.float64).tobytes()).hexdigest(),
            "D": sha256(np.asarray(D, dtype=np.float64).tobytes()).hexdigest(),
        },
    }
    (out / "metadata.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    return DescriptorIO(A, E, B, C, D, metadata)


def load_descriptor_export(directory: str | Path) -> DescriptorIO:
    """Load a previously exported ANDES descriptor bundle."""
    directory = Path(directory)
    metadata = json.loads((directory / "metadata.json").read_text(encoding="utf-8"))
    A = sp.load_npz(directory / "A.npz").tocsr()
    E = sp.load_npz(directory / "E.npz").tocsr()
    B = np.load(directory / "B.npy", allow_pickle=False)
    C = np.load(directory / "C.npy", allow_pickle=False)
    D = np.load(directory / "D.npy", allow_pickle=False)
    if A.shape[0] != A.shape[1] or E.shape != A.shape:
        raise ValueError("stored A and E must be square and have identical shapes")
    for name, mat in (("A", A), ("E", E)):
        if not np.all(np.isfinite(mat.data)):
            raise ValueError(f"invalid stored matrix {name}: non-finite coefficients")
    if B.ndim != 2 or C.ndim != 2 or D.shape != (C.shape[0], B.shape[1]):
        raise ValueError("invalid stored B, C, or D dimensions")
    if A.shape[0] != B.shape[0] or A.shape[1] != C.shape[1]:
        raise ValueError("stored descriptor matrices have inconsistent dimensions")
    if not all(np.all(np.isfinite(v)) for v in (B, C, D)):
        raise ValueError("stored B, C, or D contains non-finite coefficients")

    # When checksums are present, verify the exported payload before any
    # predictor or certifier consumes it. Older/synthetic test bundles may
    # intentionally omit checksums.
    expected = metadata.get("matrix_sha256", {})
    if expected:
        actual = {
            "A": _matrix_sha256(A),
            "E": _matrix_sha256(E),
            "B": sha256(np.asarray(B, dtype=np.float64).tobytes()).hexdigest(),
            "C": sha256(np.asarray(C, dtype=np.float64).tobytes()).hexdigest(),
            "D": sha256(np.asarray(D, dtype=np.float64).tobytes()).hexdigest(),
        }
        mismatches = [name for name, digest in actual.items()
                      if expected.get(name) != digest]
        if mismatches:
            raise ValueError(f"stored matrix checksum mismatch: {mismatches}")
    return DescriptorIO(A, E, B, C, D, metadata)
