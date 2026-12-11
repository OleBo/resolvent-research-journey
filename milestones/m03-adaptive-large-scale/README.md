# Adaptive large-scale resolvent computation and mixed precision

**Milestone date:** Dec 9–11, 2026  
**Status:** research prototype; claims and limitations are stated in the report

Frequency-shared online basis enrichment and conditional residual monitoring are tested on a 5,000-state sparse non-normal chain. Mixed precision is accepted only with higher-precision residual checks and fallback.

## Reproduce

From this directory:

```bash
python -m pip install -e ".[test]"
pytest -q
```

The `experiments/` directory contains the reproducible run scripts. The `results/` directory separates original recorded runs (`recorded/`) from fresh local reruns. Timings are descriptive and hardware-dependent. Sampled curves and ROM peaks are diagnostic and are not certificates.

See the corresponding milestone report under `../../reports/milestones/`.

## Reproducible experiment

```bash
python -m pip install -e ".[test]"
pytest -q
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  PYTHONPATH=src python src/repeat_timing_benchmark_matched.py
python experiments/plot_timing.py
```

The runner records five repetitions, environment and operation counts in `results/n5000/timing_matched_workload.json`. Timings are local and hardware-dependent. The error indicator is conditional, not a continuous-band interval certificate.

**Report:** [Milestone 03 PDF](../../reports/milestones/m03_adaptive_large_scale.pdf)
