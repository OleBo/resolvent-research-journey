#!/usr/bin/env python3
"""Solve an ANDES case and export its full-order input-output descriptor model."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from andes_native_ieee39.dae_export import export_from_andes  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case", default="ieee39/ieee39_full.xlsx",
        help="ANDES packaged case name or local .xlsx/.raw path; default: %(default)s",
    )
    parser.add_argument("--output", type=Path, default=ROOT / "data" / "andes_ieee39")
    parser.add_argument("--load-buses", type=int, nargs="+", default=[15, 20, 23])
    parser.add_argument(
        "--validation-frequencies", type=float, nargs="+",
        default=[0.25, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0, 20.0],
    )
    args = parser.parse_args()

    model = export_from_andes(
        args.case, args.output, load_buses=args.load_buses,
        validation_frequencies=args.validation_frequencies,
    )
    print(json.dumps({
        "output": str(args.output.resolve()),
        "A_shape": model.A.shape,
        "A_nnz": model.A.nnz,
        "E_nnz": model.E.nnz,
        "B_shape": model.B.shape,
        "C_shape": model.C.shape,
        "D_shape": model.D.shape,
        "operating_point": model.metadata["operating_point"],
        "schur_diagnostics": model.metadata["schur_diagnostics"],
        "transfer_consistency": model.metadata["transfer_consistency"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
