#!/usr/bin/env python3
"""Run reduced-order peak prediction and full-order interval verification."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from andes_native_ieee39.dae_export import load_descriptor_export  # noqa: E402
from hybrid.certified_gain_band import certify_maximum_gain_on_band  # noqa: E402
from hybrid.hybrid_predict_verify import (  # noqa: E402
    AdaptiveTangentialRKPredictor,
    run_hybrid_predict_verify,
)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=ROOT / "data" / "andes_ieee39")
    parser.add_argument("--band", type=float, nargs=2, default=[0.1, 30.0], metavar=("OMEGA_MIN", "OMEGA_MAX"))
    parser.add_argument("--abs-tol", type=float, default=1e-4)
    parser.add_argument("--rel-tol", type=float, default=1e-3)
    parser.add_argument("--initial-cells", type=int, default=12)
    parser.add_argument("--max-cells", type=int, default=256)
    parser.add_argument("--max-depth", type=int, default=24)
    parser.add_argument("--precision", type=int, default=50)
    parser.add_argument("--basis", type=int, default=36)
    parser.add_argument("--grid-size", type=int, default=501)
    parser.add_argument("--uniform-only", action="store_true", help="skip the reduced predictor")
    parser.add_argument("--output", type=Path, default=ROOT / "results" / "hybrid_full_band.json")
    args = parser.parse_args()

    model = load_descriptor_export(args.data)
    lo, hi = args.band
    shared = dict(
        abs_tol=args.abs_tol, rel_tol=args.rel_tol,
        initial_cells=args.initial_cells, max_cells=args.max_cells,
        max_depth=args.max_depth, precision_digits=args.precision,
    )
    payload = {
        "experiment": "native ANDES IEEE39 DAE: full-order interval verification",
        "band_rad_s": [lo, hi],
        "data_directory": str(args.data.resolve()),
        "matrix_provenance": model.metadata.get("matrix_sha256"),
        "proof_rule": "Only interval calculations on exported full-order A,E,B,C,D certify gain bounds; ROM outputs only propose partition breakpoints.",
    }

    if not args.uniform_only:
        predictor = AdaptiveTangentialRKPredictor(
            max_basis=args.basis, grid_size=args.grid_size,
        )
        t0 = perf_counter()
        hybrid = run_hybrid_predict_verify(
            model.A, model.E, model.B, model.C, model.D, lo, hi,
            predictor=predictor, predictor_peak_count=4, **shared,
        )
        payload["hybrid"] = hybrid.to_json_dict()
        payload["hybrid_runtime_seconds"] = perf_counter() - t0
        payload["hybrid_certificate_status"] = {
            "enclosure_valid": bool(hybrid.verifier.certified),
            "target_met": bool(hybrid.verifier.target_met),
            "coverage_ok": bool(hybrid.verifier.coverage_ok),
            "message": hybrid.verifier.message,
        }

    t0 = perf_counter()
    uniform = certify_maximum_gain_on_band(
        model.A, model.E, model.B, model.C, model.D, lo, hi, **shared,
    )
    payload["uniform"] = uniform.to_json_dict()
    payload["uniform_runtime_seconds"] = perf_counter() - t0
    payload["uniform_certificate_status"] = {
        "enclosure_valid": bool(uniform.certified),
        "target_met": bool(uniform.target_met),
        "coverage_ok": bool(uniform.coverage_ok),
        "message": uniform.message,
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(json.dumps({
        "output": str(args.output.resolve()),
        "hybrid": payload.get("hybrid_certificate_status", "skipped"),
        "uniform": payload["uniform_certificate_status"],
        "hybrid_runtime_seconds": payload.get("hybrid_runtime_seconds"),
        "uniform_runtime_seconds": payload["uniform_runtime_seconds"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
