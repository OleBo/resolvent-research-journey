# Reproducibility

## Test every milestone

From the repository root:

```bash
python -m pip install -r requirements-dev.txt
python scripts/run_tests.py
```

The runner enters each milestone directory and calls its own pytest suite. Milestones retain their own `pyproject.toml` files so the project dependencies and test paths stay local to each research stage.

## Re-run experiments

Quick deterministic demos and fast post-processing:

```bash
python scripts/run_experiments.py --quick
```

Include the longer 5,000-state adaptive timing rerun:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python scripts/run_experiments.py --quick --include-large
```

For exact commands and experiment parameters, see each `milestones/mXX-*/README.md` and the corresponding report source in `reports/milestones/`.

## Milestone-level commands

### M00 — Goal-oriented prototype

```bash
cd milestones/m00-goal-oriented-prototype
python -m pip install -e '.[test]'
pytest -q
python experiments/run_quick_demo.py --n 120 --channels 3 --basis 36
```

Outputs: `results/rerun_quick/frequency_sweep.csv`, `summary.json` and `frequency_gain.png`.

### M01 — Verified shifted bounds

```bash
cd milestones/m01-verified-shifted-bounds
python -m pip install -e '.[test]'
pytest -q
PYTHONPATH=src python experiments/verify_demo.py --n 5000 --precision 60 \
  --output results/rerun_2026-12-11/frequency_bound_demo_n5000.json
PYTHONPATH=src python experiments/validate_with_mpmath.py
PYTHONPATH=src python experiments/plot_frequency_certificates.py
```

The high-precision comparison checks selected finite-dimensional instances independently. The interval-arithmetic residual checks supply the certificate on the examples.

### M02 — Continuous-band certification

```bash
cd milestones/m02-continuous-band-certification
python -m pip install -e '.[test]'
pytest -q
python run_gain_band_demo.py
```

The demo checks an 80-digit enclosure over the full requested band. The sampled sweep is diagnostic only.

### M03 — Adaptive large-scale computation

```bash
cd milestones/m03-adaptive-large-scale
python -m pip install -e '.[test]'
pytest -q
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  PYTHONPATH=src python src/repeat_timing_benchmark_matched.py
python experiments/plot_timing.py
```

This is a longer 5,000-state, five-repeat experiment. Timings are hardware- and library-dependent. Adaptive residual indicators in this milestone are conditional numerical estimates, not complete continuous-band certificates.

### M04 — Method comparisons

```bash
cd milestones/m04-method-comparisons
python -m pip install -e '.[test]'
pytest -q
python make_plots.py
```

The plots are regenerated from retained raw benchmark JSON. The SMV-style comparator is a floating-point diagnostic translation; it must not be described as the published validated global certifier.

### M05 — Reduced IEEE39 swing DAE

```bash
cd milestones/m05-hybrid-ieee39-swing
python -m pip install -e '.[test]'
pytest -q
python experiments/validate_recorded_ieee39.py
```

The quick, reproducible action validates and replots the archived local-band result. It does not repeat the expensive complete model run. The full recorded \([4,10]\) interval is unresolved. The model is a reduced classical swing DAE, not a native ANDES dynamic case.

To attempt the full archived benchmark on a capable machine:

```bash
PYTHONPATH=src:benchmarks python benchmarks/run_ieee39_hybrid.py
```

Use the report and stored JSON as the reference for the run configuration.

### M06 — Native ANDES extraction harness

```bash
cd milestones/m06-native-andes-extraction
python -m pip install -e '.[test]'
pytest -q
```

For synthetic integration tests and post-processing, no ANDES installation is needed. A true native case export additionally requires a supported ANDES installation and a dynamic IEEE39 case containing synchronous machine models. Then run:

```bash
andes prepare
python scripts/probe_case.py --case ieee39/ieee39_full.xlsx
python scripts/export_case.py --case ieee39/ieee39_full.xlsx \
  --load-buses 15 20 23 --output data/andes_ieee39
python scripts/run_hybrid.py --data data/andes_ieee39 \
  --band 4.0 10.0 --initial-cells 12 --max-cells 256 \
  --precision 50 --output results/ieee39_4_10.json
```

**Do not treat synthetic M06 results as a native ANDES IEEE39 result.** The environment used to assemble this repository did not have ANDES installed; no native dynamic case is included or claimed to have been run.

## Historical records and fresh reruns

Under `results/`, `recorded/` means data from the earlier experiment archives. `rerun_*` means a fresh run was executed during the repository assembly. `reproduced_analysis/` means a script validated or replotted the stored output; it does not mean the underlying expensive solver was rerun.

## Assembly validation record

The repository assembly test and experiment snapshot is kept in [`ASSEMBLY_CHECKS.md`](../ASSEMBLY_CHECKS.md). It records the exact 75-test result, representative experiment reruns, report compilation and the fact that the local MkDocs executable was not available during assembly.

## Determinism and timing

Seeds and model parameters are recorded by the experiments. Floating-point timing values will not match exactly across machines. The key reproducibility checks are the mathematical result flags, interval coverage, enclosure width, residual conditions, and consistency checks—not equality of wall times.
