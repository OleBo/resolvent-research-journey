# ROM predictor with full-order interval verification on a reduced IEEE39 swing DAE

**Milestone date:** Dec 11, 2026  
**Status:** research prototype; claims and limitations are stated in the report

A rational-Krylov predictor only adds candidate partition points. The full-order interval verifier certifies a local frequency band on a 58-coordinate reduced classical swing-network descriptor model. The wider band remains unresolved and no speedup is demonstrated.

## Reproduce

From this directory:

```bash
python -m pip install -e ".[test]"
pytest -q
```

The `experiments/` directory contains the reproducible run scripts. The `results/` directory separates original recorded runs (`recorded/`) from fresh local reruns. Timings are descriptive and hardware-dependent. Sampled curves and ROM peaks are diagnostic and are not certificates.

See the corresponding milestone report under `../../reports/milestones/`.

## Reproduce the archived result analysis

```bash
python -m pip install -e ".[test]"
pytest -q
python experiments/validate_recorded_ieee39.py
```

This validates stored certificate flags and regenerates comparison tables/figures from the archived run. It is not a fresh execution of the expensive full benchmark. The local interval is certified; the wider band remains unresolved and no speedup is shown.

To attempt the full reduced swing experiment on a capable machine: `PYTHONPATH=src:benchmarks python benchmarks/run_ieee39_hybrid.py`.

**Report:** [Milestone 05 PDF](../../reports/milestones/m05_hybrid_ieee39_swing.pdf)
