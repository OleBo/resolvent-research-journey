#!/usr/bin/env python3
"""Run reproducible milestone experiments and post-processing steps.

The default workflow avoids the longest historical runs. Add --include-large
for the 5,000-state timing sweep and --include-ieee39-full for the longer M05
reduced swing DAE benchmark. It never labels the M06 synthetic smoke tests as
an ANDES case run.
"""
from __future__ import annotations
import argparse
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PY = sys.executable


def run(cwd: Path, args: list[str], env_extra: dict[str, str] | None = None) -> None:
    env = os.environ.copy()
    if env_extra:
        env.update(env_extra)
    pretty = " ".join(args)
    print(f"\n$ (cd {cwd.relative_to(ROOT)} && {pretty})", flush=True)
    subprocess.run(args, cwd=cwd, env=env, check=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--quick", action="store_true", help="run all inexpensive demos and analysis refreshes")
    ap.add_argument("--include-large", action="store_true", help="also repeat the 5,000-state adaptive timing benchmark")
    ap.add_argument("--include-ieee39-full", action="store_true", help="also attempt the longer reduced IEEE39 hybrid benchmark")
    ap.add_argument("--skip-m06-smokes", action="store_true", help="do not re-run the synthetic M06 descriptor smoke fixtures")
    args = ap.parse_args()
    if not (args.quick or args.include_large or args.include_ieee39_full):
        ap.error("choose --quick, --include-large, or --include-ieee39-full")

    m00 = ROOT / "milestones/m00-goal-oriented-prototype"
    m01 = ROOT / "milestones/m01-verified-shifted-bounds"
    m02 = ROOT / "milestones/m02-continuous-band-certification"
    m03 = ROOT / "milestones/m03-adaptive-large-scale"
    m04 = ROOT / "milestones/m04-method-comparisons"
    m05 = ROOT / "milestones/m05-hybrid-ieee39-swing"
    m06 = ROOT / "milestones/m06-native-andes-extraction"

    if args.quick:
        run(m00, [PY, "experiments/run_quick_demo.py", "--n", "120", "--channels", "3", "--basis", "36"])
        run(m01, [PY, "experiments/verify_demo.py", "--n", "5000", "--precision", "60", "--output", "results/rerun_2026-12-11/frequency_bound_demo_n5000.json"], {"PYTHONPATH": "src"})
        run(m01, [PY, "experiments/validate_with_mpmath.py"], {"PYTHONPATH": "src"})
        run(m01, [PY, "experiments/plot_frequency_certificates.py"], {"PYTHONPATH": "src"})
        run(m02, [PY, "run_gain_band_demo.py"])
        run(m04, [PY, "make_plots.py"])
        run(m05, [PY, "experiments/validate_recorded_ieee39.py"])
        if not args.skip_m06_smokes:
            run(m06, [PY, "scripts/run_hybrid.py", "--data", "data/synthetic_smoke", "--band", "0.2", "0.3", "--initial-cells", "4", "--max-cells", "64", "--precision", "40", "--output", "results/rerun_2026-12-11/synthetic_smoke_hybrid.json"])
            run(m06, [PY, "scripts/run_hybrid.py", "--data", "data/synthetic_index1_smoke", "--band", "0.2", "0.3", "--initial-cells", "4", "--max-cells", "64", "--precision", "40", "--output", "results/rerun_2026-12-11/synthetic_index1_smoke_hybrid.json"])
            run(m06, [PY, "experiments/summarise_synthetic_smokes.py"])

    if args.include_large:
        run(m03, [PY, "src/repeat_timing_benchmark_matched.py"], {
            "PYTHONPATH": "src", "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"
        })
        run(m03, [PY, "experiments/plot_timing.py"])

    if args.include_ieee39_full:
        run(m05, [PY, "benchmarks/run_ieee39_hybrid.py"], {"PYTHONPATH": "src:benchmarks"})
        run(m05, [PY, "experiments/validate_recorded_ieee39.py"])

    print("\nExperiment workflow completed. Inspect each milestone results/ folder and retain the generated JSON/CSV/figures.")
    print("M06 runs synthetic fixtures only. A native ANDES experiment must be executed separately with ANDES installed and a dynamic case available.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
