#!/usr/bin/env python3
"""Run each milestone's pytest suite in its own project directory."""
from __future__ import annotations
import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MILESTONES = sorted((ROOT / "milestones").glob("m[0-9][0-9]-*"))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--milestone", action="append", help="milestone folder prefix, e.g. m02; repeat to select several")
    parser.add_argument("--quiet", action="store_true", help="use pytest -q (default)")
    args = parser.parse_args()

    selected = MILESTONES
    if args.milestone:
        selected = [p for p in MILESTONES if any(p.name.startswith(x) for x in args.milestone)]
        missing = [x for x in args.milestone if not any(p.name.startswith(x) for p in MILESTONES)]
        if missing:
            parser.error(f"unknown milestone selector(s): {', '.join(missing)}")
    if not selected:
        parser.error("no milestones selected")

    failures = []
    for project in selected:
        print(f"\n{'=' * 76}\n{project.name}\n{'=' * 76}", flush=True)
        cmd = [sys.executable, "-m", "pytest", "-q"]
        result = subprocess.run(cmd, cwd=project, check=False)
        if result.returncode:
            failures.append((project.name, result.returncode))
    print("\nTEST SUMMARY")
    print(f"Milestones run: {len(selected)}")
    print(f"Failures: {len(failures)}")
    for name, code in failures:
        print(f"  - {name}: exit {code}")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
