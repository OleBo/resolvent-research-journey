#!/usr/bin/env python3
"""Reproducible non-normal MIMO continuous-band gain enclosure demo."""
from __future__ import annotations

import json
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

from certified_gain_band import certify_maximum_gain_on_band, save_certificate_json


def main() -> None:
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
        A, E, B, C, D,
        omega_min=-1.0,
        omega_max=2.0,
        abs_tol=0.1,
        rel_tol=0.0,
        initial_cells=3,
        max_cells=256,
        max_depth=16,
        block_size=3,
        precision_digits=80,
    )
    save_certificate_json(cert, ROOT / "results" / "band_certificate.json")

    # Dense floating-point sampling is only an independent sanity check and
    # illustration; the theorem and interval proof are the certification.
    omega = np.linspace(-1.0, 2.0, 801)
    gains = []
    for w in omega:
        M = 1j * w * E - A
        H = C @ np.linalg.solve(M.toarray(), B) + D
        gains.append(float(np.linalg.svd(H, compute_uv=False)[0]))
    gains = np.asarray(gains)
    sample_max_idx = int(np.argmax(gains))
    sampled_max = float(gains[sample_max_idx])
    if cert.certified and sampled_max > float(cert.gain_upper) + 1e-12:
        raise AssertionError("diagnostic dense sweep exceeded the certified upper bound")
    summary = {
        "certified_enclosure": cert.certified,
        "coverage_verified": cert.coverage_ok,
        "requested_gap_met": cert.target_met,
        "omega_interval": [-1.0, 2.0],
        "certified_lower": cert.gain_lower,
        "certified_upper": cert.gain_upper,
        "certified_gap": cert.absolute_gap,
        "target_gap": cert.target_gap,
        "sampled_max_gain_noncertifying_diagnostic": sampled_max,
        "sampled_max_frequency_noncertifying_diagnostic": float(omega[sample_max_idx]),
        "cells": len(cert.cells),
        "evaluations": cert.evaluations,
        "subdivisions": cert.subdivisions,
        "precision_digits": cert.precision_digits,
        "note": "The sampled maximum is diagnostic only. The certified enclosure is established by interval residual bounds and the Taylor majorant over each cell.",
    }
    (ROOT / "results" / "demo_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    fig, ax = plt.subplots(figsize=(9.0, 4.8))
    ax.plot(omega, gains, label=r"sampled $\sigma_{\max}(H(i\omega))$ (diagnostic)")
    lower = float(cert.gain_lower) if cert.gain_lower is not None else np.nan
    upper = float(cert.gain_upper) if cert.gain_upper is not None else np.nan
    ax.axhline(lower, linestyle="--", label="certified global lower bound")
    ax.axhline(upper, linestyle="--", label="certified global upper bound")
    for cell in cert.cells:
        if cell.cell_gain_upper is not None:
            ax.hlines(float(cell.cell_gain_upper), cell.left, cell.right, linewidth=1.2, alpha=0.5)
    ax.set_xlabel(r"frequency $\omega$")
    ax.set_ylabel(r"largest singular value")
    ax.set_title("Continuous-band resolvent gain enclosure")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    fig.savefig(ROOT / "results" / "figures" / "certified_gain_band_demo.png", dpi=180)
    plt.close(fig)

    print(json.dumps(summary, indent=2))
    if not cert.certified:
        raise SystemExit("The demo did not establish a complete certified enclosure.")


if __name__ == "__main__":
    main()
