"""IEEE 39-bus-based classical swing / algebraic-network descriptor model.

This is a deliberately declared reduced dynamic model, not the full ANDES
GENROU/TGOV1/IEEEX1 DAE.  It uses the public IEEE 39-bus (New England)
operating-point bus voltages/angles and branch/transformer reactances distributed
with CURENT/ANDES.  The 10 generator inertias and nominal damping are taken from
a published IEEE 39-bus swing-model parameterization.  To make the classical
internal-emf coupling reproducible, a uniform Xd_prime=0.10 p.u. on the 100-MVA
system base is adopted here as an explicit scenario assumption; it is not
claimed to be the native dynamic data of ANDES.

Variables z = [delta(10), speed(10), theta_bus(38)]. Bus 39 is the angle
reference.  The DAE is E z_dot = A z + B u, with 38 algebraic bus-angle rows.
Inputs are incremental active-load demands at buses 15, 20 and 23; outputs are
generator speed deviations.  The lossless active-power angle Jacobian neglects
line conductance, line charging, voltage-magnitude dynamics, excitation,
governor and load dynamics.  This makes it suitable as a transparent first
physical descriptor benchmark, not as a substitute for a full validated DAE.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
import scipy.sparse as sp


# Bus numbers 1..39; magnitudes (p.u.) and angles (degrees) in the public
# CURENT/ANDES IEEE39 RAW operating-point file.
VM = np.array([
    1.03145, 1.00247, .95348, .93103, .91744, .91858, .86255, .87995,
    .97880, .95616, .94295, .94491, .95234, .94651, .95647, .97673,
    .97495, .96520, 1.02958, .97981, .99298, 1.02902, 1.02329, .98714,
    1.02124, 1.01034, .98758, 1.02015, 1.02428, 1.00458, .90644,
    .97522, .99720, 1.01230, 1.04930, 1.06350, 1.02780, 1.02650, 1.03000,
], dtype=float)
VA_DEG = np.array([
    -12.2668, -14.3363, -19.1513, -19.2658, -17.4681, -16.7257,
    -18.6341, -19.0320, -14.0303, -14.6962, -15.4844, -17.2039,
    -15.5933, -17.3550, -17.9924, -16.4894, -17.6268, -18.6881,
    -11.6791, -13.1611, -13.9098, -9.2532, -9.4586, -16.3712,
    -13.4991, -15.2439, -17.5932, -11.5383, -8.6481, -11.6965,
    -9.0711, -6.1171, -6.4145, -7.9444, -4.1911, -1.4621,
    -6.5254, -1.4812, -10.9600,
], dtype=float)

# (from_bus, to_bus, series_r, series_x, line_charging_b); only X is used
# in the lossless active-power-angle Jacobian below.
LINES = (
    (1, 2, .0035, .0411, .6987), (1, 39, .0010, .0250, .7500),
    (2, 3, .0013, .0151, .2572), (2, 25, .0070, .0860, .1460),
    (3, 4, .0013, .0213, .2214), (3, 18, .0011, .0133, .2138),
    (4, 5, .0008, .0128, .1342), (4, 14, .0008, .0129, .1382),
    (5, 6, .0002, .0026, .0434), (5, 8, .0008, .0112, .1476),
    (6, 7, .0006, .0092, .1130), (6, 11, .0007, .0082, .1389),
    (7, 8, .0004, .0046, .0780), (8, 9, .0023, .0363, .3804),
    (9, 39, .0010, .0250, 1.2000), (10, 11, .0004, .0043, .0729),
    (10, 13, .0004, .0043, .0729), (13, 14, .0009, .0101, .1723),
    (14, 15, .0018, .0217, .3660), (15, 16, .0009, .0094, .1710),
    (16, 17, .0007, .0089, .1342), (16, 19, .0016, .0195, .3040),
    (16, 21, .0008, .0135, .2548), (16, 24, .0003, .0059, .0680),
    (17, 18, .0007, .0082, .1319), (17, 27, .0013, .0173, .3216),
    (21, 22, .0008, .0140, .2565), (22, 23, .0006, .0096, .1846),
    (23, 24, .0022, .0350, .3610), (25, 26, .0032, .0323, .5130),
    (26, 27, .0014, .0147, .2396), (26, 28, .0043, .0474, .7802),
    (26, 29, .0057, .0625, 1.0290), (28, 29, .0014, .0151, .2490),
)

# (from_bus, to_bus, series_x, off-nominal tap), from the RAW transformer data.
TRANSFORMERS = (
    (2, 30, .0181, 1.025), (31, 6, .0250, .900),
    (10, 32, .0200, 1.070), (12, 11, .0435, 1.006),
    (12, 13, .0435, 1.006), (19, 20, .0138, 1.060),
    (19, 33, .0142, 1.070), (20, 34, .0180, 1.009),
    (22, 35, .0143, 1.025), (23, 36, .0272, 1.000),
    (25, 37, .0232, 1.025), (29, 38, .0156, 1.025),
)

# Bus 30..39. H is the system-base inertia coefficient used in 2H*d(speed)/dt.
GEN_BUSES = np.arange(30, 40, dtype=int)
GEN_P_MW = np.array([250.0, 572.93, 650.0, 632.0, 508.0,
                     650.0, 560.0, 540.0, 830.0, 720.876])
H_SYS = np.array([42.0, 30.3, 35.8, 28.6, 26.0,
                  34.8, 26.4, 24.3, 34.5, 500.0])
DAMPING = np.full(10, 20.0)


@dataclass(frozen=True)
class IEEE39DAE:
    A: sp.csr_matrix
    E: sp.csr_matrix
    B: np.ndarray
    C: np.ndarray
    D: np.ndarray
    metadata: dict


def build_ieee39_swing_dae(
    *,
    xd_prime: float = 0.10,
    damping_scale: float = 1.0,
    load_buses: tuple[int, ...] = (15, 20, 23),
    output_generators: tuple[int, ...] | None = None,
    frequency_hz: float = 60.0,
) -> IEEE39DAE:
    """Construct an index-1 IEEE39-based classical swing-network DAE.

    ``xd_prime`` and ``damping_scale`` are transparent scenario parameters.
    Machine powers set the internal generator-to-terminal tie offsets. The
    linearization assumes baseline bus injections balance the retained lossless
    network equations; it does not re-solve the full AC power flow or claim that
    the linearized base residual exactly matches every RAW load record.
    """
    if not np.isfinite(xd_prime) or xd_prime <= 0:
        raise ValueError("xd_prime must be finite and positive")
    if not np.isfinite(damping_scale) or damping_scale <= 0:
        raise ValueError("damping_scale must be finite and positive")
    if not np.isfinite(frequency_hz) or frequency_hz <= 0:
        raise ValueError("frequency_hz must be finite and positive")
    if any(b <= 0 or b > 39 for b in load_buses) or 39 in load_buses:
        raise ValueError("load_buses must be valid non-reference buses 1..38")

    theta = np.deg2rad(VA_DEG)
    # Physical bus network Laplacian from lossless synchronizing coefficients.
    L = np.zeros((39, 39), dtype=float)
    edge_records = []
    for i, j, _r, x, _b in LINES:
        ii, jj = i - 1, j - 1
        kij = VM[ii] * VM[jj] / x * np.cos(theta[ii] - theta[jj])
        if kij <= 0:
            raise ValueError(f"nonpositive branch synchronizing coefficient on {i}-{j}")
        L[ii, ii] += kij
        L[jj, jj] += kij
        L[ii, jj] -= kij
        L[jj, ii] -= kij
        edge_records.append({"from": i, "to": j, "x_pu": x, "kij": float(kij), "kind": "line"})
    for i, j, x, tap in TRANSFORMERS:
        ii, jj = i - 1, j - 1
        kij = VM[ii] * VM[jj] / (x * tap) * np.cos(theta[ii] - theta[jj])
        if kij <= 0:
            raise ValueError(f"nonpositive transformer synchronizing coefficient on {i}-{j}")
        L[ii, ii] += kij
        L[jj, jj] += kij
        L[ii, jj] -= kij
        L[jj, ii] -= kij
        edge_records.append({"from": i, "to": j, "x_pu": x, "tap": tap,
                             "kij": float(kij), "kind": "transformer"})

    # Internal machine emf to terminal-bus synchronizing ties.  The phase
    # offset is selected so Pe_i = Pm_i at the declared operating point.
    gen_bus0 = GEN_BUSES - 1
    p_mw_base = 100.0  # IEEE39 RAW power base, MVA
    Pm = GEN_P_MW / p_mw_base
    k0 = VM[gen_bus0] ** 2 / xd_prime
    ratio = Pm / k0
    if np.any(np.abs(ratio) >= 1):
        raise ValueError("chosen Xd' does not support a positive-cosine equilibrium tie")
    delta_offset = np.arcsin(ratio)
    k_tie = k0 * np.cos(delta_offset)

    # Bus 39 is the reference angle and is removed from algebraic coordinates.
    nonref = np.array([b for b in range(39) if b != 38], dtype=int)
    bus_to_alg = {int(b): j for j, b in enumerate(nonref)}
    Lr = L[np.ix_(nonref, nonref)]
    T = np.zeros((10, len(nonref)), dtype=float)
    for g, b0 in enumerate(gen_bus0):
        if b0 in bus_to_alg:
            T[g, bus_to_alg[int(b0)]] = k_tie[g]
    Lalg = Lr + T.T @ T

    ng, nb = 10, len(nonref)
    n = 2 * ng + nb
    omega_s = 2.0 * np.pi * frequency_hz
    A = np.zeros((n, n), dtype=float)
    E = np.zeros((n, n), dtype=float)
    # Angle kinematics: d(delta)/dt = omega_s * speed_deviation.
    A[:ng, ng:2*ng] = omega_s * np.eye(ng)
    E[:ng, :ng] = np.eye(ng)
    # Swing dynamics: 2H * d(speed)/dt = -K_tie*delta - D*speed + T*theta.
    A[ng:2*ng, :ng] = -np.diag(k_tie)
    A[ng:2*ng, ng:2*ng] = -np.diag(DAMPING * damping_scale)
    A[ng:2*ng, 2*ng:] = T
    E[ng:2*ng, ng:2*ng] = np.diag(2.0 * H_SYS)
    # Algebraic active-power balance: T^T delta - (L_bus + T^T T) theta = -dP_load.
    A[2*ng:, :ng] = T.T
    A[2*ng:, 2*ng:] = -Lalg

    B = np.zeros((n, len(load_buses)), dtype=float)
    for q, bus in enumerate(load_buses):
        B[2*ng + bus_to_alg[bus - 1], q] = -1.0
    if output_generators is None:
        output_generators = tuple(int(b) for b in GEN_BUSES)
    if any(b not in set(int(x) for x in GEN_BUSES) for b in output_generators):
        raise ValueError("output_generators must be selected from buses 30..39")
    C = np.zeros((len(output_generators), n), dtype=float)
    for row, bus in enumerate(output_generators):
        gen_idx = int(bus - 30)
        C[row, ng + gen_idx] = 1.0
    D = np.zeros((C.shape[0], B.shape[1]), dtype=float)

    # Equilibrate the speed coordinates before interval verification.  Let
    # z = T z_scaled with T_speed = diag(1/(2H)); then E_scaled = E T has
    # unit entries on both differential blocks.  The transfer is unchanged
    # when A,E,C are right-multiplied by T and B is left unchanged.  This is
    # a coordinate transformation, not an approximation; it materially
    # improves the verifier's perturbation term radius*||E||_2.
    Tscale = np.eye(n)
    Tscale[ng:2*ng, ng:2*ng] = np.diag(1.0 / (2.0 * H_SYS))
    A = A @ Tscale
    E = E @ Tscale
    C = C @ Tscale

    # Basic structure checks.
    if not np.allclose(E, E.T) or np.linalg.matrix_rank(E) != 2 * ng:
        raise RuntimeError("unexpected descriptor mass-matrix structure")
    if np.linalg.matrix_rank(Lalg) != nb:
        raise RuntimeError("reduced algebraic network block is singular; check connectivity")

    metadata = {
        "name": "IEEE 39-bus New England system — classical swing/algebraic-network linearization",
        "system_base_mva": p_mw_base,
        "frequency_hz": frequency_hz,
        "n_bus": 39,
        "n_generators": ng,
        "n_algebraic_bus_angles": nb,
        "state_dimension": n,
        "finite_descriptor_index": "index-1 by construction if Lalg is nonsingular",
        "reference_bus": 39,
        "generator_buses": GEN_BUSES.tolist(),
        "mechanical_power_pu": Pm.tolist(),
        "inertia_H_system_base": H_SYS.tolist(),
        "damping_nominal": (DAMPING * damping_scale).tolist(),
        "xd_prime_pu_system_base_assumption": xd_prime,
        "load_disturbance_buses": list(load_buses),
        "output_generator_buses": list(output_generators),
        "line_count": len(LINES),
        "transformer_count": len(TRANSFORMERS),
        "ignored_effects": [
            "line resistance and conductance", "line charging and reactive-power equations",
            "voltage-magnitude dynamics", "GENROU subtransient states",
            "excitation systems", "turbine governors", "dynamic loads",
        ],
        "model_status": "physically grounded reduced benchmark; not the full native ANDES dynamic DAE",
        "operating_point_source": "CURENT/ANDES IEEE39 RAW case (bus phasors and network reactances)",
        "dynamic_parameter_source": "published IEEE39 swing-model parameterization (H and nominal D)",
        "assumption": "uniform Xd_prime=0.10 p.u.; baseline injections are assumed to balance the retained lossless active-power equations, without a new full AC power-flow solve",
        "coordinate_scaling": "z = T z_scaled, T_speed = diag(1/(2H)); transfer function invariant and ||E_scaled||_2 = 1",
        "edge_coefficients": edge_records,
        "generator_tie_k": k_tie.tolist(),
        "generator_delta_offset_rad": delta_offset.tolist(),
    }
    return IEEE39DAE(
        A=sp.csr_matrix(A), E=sp.csr_matrix(E), B=B, C=C, D=D, metadata=metadata
    )
