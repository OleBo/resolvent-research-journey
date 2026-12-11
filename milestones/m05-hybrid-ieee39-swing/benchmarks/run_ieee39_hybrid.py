#!/usr/bin/env python3
"""Reproduce the IEEE39-based hybrid predictor/full-order verifier experiment.

The reported certificate applies only to [7.4, 7.9] rad/s.  The 301-point
[4, 10] rad/s sweep and generalized eigenvalues are ordinary floating-point
diagnostics and are explicitly not certificates.

Run from the project root:
  PYTHONPATH=src:benchmarks OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    python benchmarks/run_ieee39_hybrid.py
"""
from __future__ import annotations

import csv
import json
import os
import platform
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import scipy
import scipy.linalg as la
import scipy.sparse.linalg as spla
from scipy.signal import find_peaks
from scipy.optimize import linear_sum_assignment

from ieee39_swing_dae import build_ieee39_swing_dae
from dae_schur_reference import eliminate_index1_algebraic_block
from hybrid_predict_verify import (
    AdaptiveTangentialRKPredictor,
    run_hybrid_predict_verify,
)
from certified_gain_band import certify_maximum_gain_on_band

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
RESULTS.mkdir(parents=True, exist_ok=True)


def run_point_sweep(A, E, B, C, D, omega: np.ndarray) -> tuple[np.ndarray, list[dict[str, float]]]:
    gains = np.empty(omega.size, dtype=float)
    for k, w in enumerate(omega):
        M = (1j * float(w)) * E - A
        lu = spla.splu(M.tocsc())
        X = lu.solve(np.asarray(B, dtype=np.complex128))
        gains[k] = float(la.svdvals(C @ X + D, check_finite=False)[0])
    pk, _ = find_peaks(gains)
    peak_rows = [
        {"omega_rad_s": float(omega[i]), "sampled_gain": float(gains[i])}
        for i in sorted(pk, key=lambda i: gains[i], reverse=True)
    ]
    return gains, peak_rows


def cert_summary(cert) -> dict[str, Any]:
    return {
        "certified": cert.certified,
        "target_met": cert.target_met,
        "coverage_ok": cert.coverage_ok,
        "omega_interval_rad_s": [cert.omega_min, cert.omega_max],
        "gain_lower": cert.gain_lower,
        "gain_upper": cert.gain_upper,
        "absolute_gap": cert.absolute_gap,
        "target_gap": cert.target_gap,
        "cells": len(cert.cells),
        "evaluations": cert.evaluations,
        "subdivisions": cert.subdivisions,
        "precision_digits": cert.precision_digits,
        "message": cert.message,
        "cell_details": cert.to_json_dict()["cells"],
    }


def main() -> int:
    model = build_ieee39_swing_dae()
    A, E, B, C, D = model.A, model.E, model.B, model.C, model.D

    # Independent Schur-complement reference for the semi-explicit index-1
    # DAE. This is a diagnostic only; the interval verifier still uses 58x58.
    schur = eliminate_index1_algebraic_block(A, E, B, C, D, n_differential=20)
    schur_frequencies = (0.5, 4.0, 5.68, 6.66, 7.66, 8.02, 10.0, 20.0)
    transfer_rel_errors = []
    for w in schur_frequencies:
        Hfull = C @ la.solve((1j * w * E - A).toarray(), B, assume_a="gen", check_finite=False) + D
        Hred = schur.C @ la.solve(1j * w * schur.E - schur.A, schur.B, assume_a="gen", check_finite=False) + schur.D
        transfer_rel_errors.append(float(la.norm(Hfull - Hred, 2) / max(la.norm(Hfull, 2), 1e-30)))
    full_finite_eigs = la.eigvals(A.toarray(), E.toarray())
    full_finite_eigs = full_finite_eigs[np.isfinite(full_finite_eigs)]
    schur_eigs = la.eigvals(schur.A, schur.E)
    row_ind, col_ind = linear_sum_assignment(np.abs(full_finite_eigs[:, None] - schur_eigs[None, :]))
    eigenvalue_match_error = float(np.max(np.abs(full_finite_eigs[row_ind] - schur_eigs[col_ind])))

    predictor = AdaptiveTangentialRKPredictor(
        max_basis=20,
        max_iterations=6,
        grid_size=151,
        peak_count=3,
    )

    # Hybrid workflow: ROM may only nominate initial partition points.
    start = time.perf_counter()
    hybrid = run_hybrid_predict_verify(
        A, E, B, C, D, 7.4, 7.9,
        predictor=predictor,
        predictor_peak_count=3,
        initial_cells=6,
        max_cells=24,
        max_depth=8,
        abs_tol=1e-4,
        rel_tol=0.15,
        precision_digits=40,
        block_size=A.shape[0],
    )
    hybrid_seconds = time.perf_counter() - start

    # Matched uniform-only control: same full-order verifier and tolerances.
    start = time.perf_counter()
    uniform = certify_maximum_gain_on_band(
        A, E, B, C, D, 7.4, 7.9,
        initial_cells=6,
        max_cells=24,
        max_depth=8,
        abs_tol=1e-4,
        rel_tol=0.15,
        precision_digits=40,
        block_size=A.shape[0],
    )
    uniform_seconds = time.perf_counter() - start

    # Wider-band reduced predictor diagnostic. These four branch candidates
    # are not a norm enclosure and do not enter either local certificate.
    broad_predictor = AdaptiveTangentialRKPredictor(
        max_basis=30, max_iterations=10, grid_size=301, peak_count=6,
    )
    start = time.perf_counter()
    broad_prediction = broad_predictor.predict(A, E, B, C, D, (4.0, 10.0))
    broad_predictor_seconds = time.perf_counter() - start

    # Full-order pointwise sweep: diagnostic only, never used in certification.
    omega = np.linspace(4.0, 10.0, 301)
    start = time.perf_counter()
    sampled_gain, sampled_peaks = run_point_sweep(A, E, B, C, D, omega)
    sweep_seconds = time.perf_counter() - start
    imax = int(np.argmax(sampled_gain))

    # Generalized eigenvalue count/stability diagnostic in ordinary FP64.
    # This is not a validated global stability proof.
    eig_start = time.perf_counter()
    eig = la.eigvals(A.toarray(), E.toarray(), check_finite=True)
    eig_seconds = time.perf_counter() - eig_start
    finite_eigs = eig[np.isfinite(eig)]
    infinite_count = int(np.count_nonzero(~np.isfinite(eig)))

    hybrid_dict = hybrid.to_json_dict()
    result = {
        "schema_version": "1.0",
        "experiment": "IEEE39 reduced classical swing-network DAE; adaptive RK predictor + full-order interval verifier",
        "run_timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "environment": {
            "python": sys.version,
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "thread_environment": {
                key: os.environ.get(key)
                for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
            },
        },
        "model": {
            key: value for key, value in model.metadata.items()
            if key != "edge_coefficients"
        } | {
            "dimension": int(A.shape[0]),
            "A_nnz": int(A.nnz),
            "E_nnz": int(E.nnz),
            "rank_E_float64_diagnostic": int(np.linalg.matrix_rank(E.toarray())),
            "B_shape": list(B.shape),
            "C_shape": list(C.shape),
            "D_shape": list(D.shape),
            "descriptor_structure_note": "58 variables: 20 differential coordinates and 38 algebraic bus-angle coordinates; rank(E)=20. Index-1 follows from the model's nonsingular algebraic Laplacian block, checked during construction.",
        },
        "index1_schur_reference_diagnostic_only": {
            "reduced_dimension": int(schur.A.shape[0]),
            "algebraic_block_condition_number_float64": schur.algebraic_condition_number,
            "differential_mass_matrix_norm_from_identity": float(la.norm(schur.E - np.eye(schur.E.shape[0]), 2)),
            "transfer_check_frequencies_rad_s": list(schur_frequencies),
            "maximum_relative_transfer_difference": max(transfer_rel_errors),
            "relative_transfer_differences": transfer_rel_errors,
            "finite_generalized_eigenvalue_match_max_abs_error": eigenvalue_match_error,
            "warning": "Floating-point Schur reduction is an independent structural diagnostic only; it is not used in the full-order interval certificate or as a validated algebraic-block nonsingularity proof.",
        },
        "hybrid_predict_then_verify": {
            "runtime_seconds": hybrid_seconds,
            "predictor": hybrid_dict["predictor"],
            "predictor_error": hybrid_dict["predictor_error"],
            "initial_breakpoints_rad_s": hybrid_dict["initial_breakpoints"],
            "predictor_used_for": hybrid_dict["predictor_used_for"],
            "proof_data_source": hybrid_dict["proof_data_source"],
            "certificate_rule": hybrid_dict["certificate_rule"],
            "verifier": cert_summary(hybrid.verifier),
        },
        "uniform_full_order_control": {
            "runtime_seconds": uniform_seconds,
            "verifier": cert_summary(uniform),
        },
        "wide_band_predictor_diagnostic_only": {
            "runtime_seconds": broad_predictor_seconds,
            "prediction": broad_prediction.to_json_dict(),
            "warning": "Reduced-model branch locations are candidates only; they do not prove that all peaks have been found and are not used in certificate arithmetic.",
        },
        "full_order_sampled_diagnostic_only": {
            "band_rad_s": [4.0, 10.0],
            "grid_points": int(omega.size),
            "runtime_seconds": sweep_seconds,
            "sampled_max_frequency_rad_s": float(omega[imax]),
            "sampled_max_gain": float(sampled_gain[imax]),
            "local_peaks_sorted_by_gain": sampled_peaks[:10],
            "warning": "Sampled full-order point evaluations are not a continuous-band upper bound and are not part of the certificate.",
        },
        "generalized_eigenvalue_diagnostic_only": {
            "runtime_seconds": eig_seconds,
            "finite_eigenvalues": int(finite_eigs.size),
            "infinite_eigenvalues": infinite_count,
            "maximum_finite_real_part": float(np.max(finite_eigs.real)) if finite_eigs.size else None,
            "warning": "Ordinary generalized eigensolve only; not an outward-rounded pencil regularity or stability certificate.",
        },
        "interpretation": {
            "local_band_certificate": "The verifier, not the predictor, certifies the complete interval [7.4, 7.9] rad/s.",
            "global_hinf_status": "Not certified. The wider [4, 10] band contains other resonant branches and remains an open verification task.",
            "efficiency_status": "No speedup demonstrated: compare matched runtime, number of cells, and evaluations in hybrid and uniform sections.",
        },
    }

    json_path = RESULTS / "ieee39_local_band_hybrid.json"
    json_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    csv_path = RESULTS / "ieee39_full_order_sampled_curve.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["omega_rad_s", "sampled_sigma_max_gain", "status"])
        writer.writerows((float(w), float(g), "diagnostic_only") for w, g in zip(omega, sampled_gain))

    print(f"Hybrid runtime:  {hybrid_seconds:.3f} s")
    print(f"Uniform runtime: {uniform_seconds:.3f} s")
    print(f"Hybrid cert:     {hybrid.verifier.certified}, target={hybrid.verifier.target_met}, cells={len(hybrid.verifier.cells)}, evals={hybrid.verifier.evaluations}")
    print(f"Uniform cert:    {uniform.certified}, target={uniform.target_met}, cells={len(uniform.cells)}, evals={uniform.evaluations}")
    print(f"Hybrid bounds:   [{hybrid.verifier.gain_lower}, {hybrid.verifier.gain_upper}]")
    print(f"Uniform bounds:  [{uniform.gain_lower}, {uniform.gain_upper}]")
    print(f"Sampled peak:    omega={omega[imax]:.6f}, gain={sampled_gain[imax]:.12g} (diagnostic only)")
    print(f"Wrote: {json_path}")
    print(f"Wrote: {csv_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
