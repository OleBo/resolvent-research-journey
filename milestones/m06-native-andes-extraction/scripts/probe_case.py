#!/usr/bin/env python3
"""Inspect an ANDES case and report whether it contains dynamic models."""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", default="ieee39/ieee39_full.xlsx")
    args = parser.parse_args()
    try:
        import andes
    except ImportError as exc:
        raise SystemExit(
            "ANDES is not installed. Install the project requirements before running this probe."
        ) from exc

    case_path = Path(args.case).expanduser()
    if not case_path.exists():
        case_path = Path(andes.get_case(args.case))
    system = andes.load(str(case_path), setup=True, no_output=True, default_config=True)
    inventory = []
    for name, model in getattr(system, "models", {}).items():
        n = int(getattr(model, "n", 0) or 0)
        if n:
            inventory.append({"model": name, "count": n, "group": str(getattr(model, "group", ""))})
    dynamic = [x for x in inventory if x["group"] in {"SynGen", "TurbineGov", "Exciter"} or
               x["model"].upper() in {"GENROU", "GENCLS", "GENSAL", "GENROE", "ESST1A", "TGOV1"}]
    print(json.dumps({
        "andes_version": getattr(andes, "__version__", "unknown"),
        "case_argument": args.case,
        "case_path": str(case_path.resolve()),
        "model_inventory": inventory,
        "candidate_dynamic_models": dynamic,
        "has_synchronous_generator_model": any("SynGen" in x["group"] for x in dynamic),
        "note": "This is a load/setup probe only; it does not solve power flow or initialize the dynamic DAE.",
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
