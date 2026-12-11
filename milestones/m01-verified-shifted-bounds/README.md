# Outward-rounded shifted-resolvent lower bounds

**Milestone date:** Dec 9–10, 2026  
**Status:** research prototype; claims and limitations are stated in the report

Adds interval-based approximate-inverse residual checks, frequency-interval perturbation bounds, and a global Hermitian-part coercivity certificate. Includes a 5,000-state sparse chain and independent high-precision spot checks.

## Reproduce

From this directory:

```bash
python -m pip install -e ".[test]"
pytest -q
```

The `experiments/` directory contains the reproducible run scripts. The `results/` directory separates original recorded runs (`recorded/`) from fresh local reruns. Timings are descriptive and hardware-dependent. Sampled curves and ROM peaks are diagnostic and are not certificates.

See the corresponding milestone report under `../../reports/milestones/`.

## Reproducible experiments

```bash
python -m pip install -e ".[test]"
pytest -q
PYTHONPATH=src python experiments/verify_demo.py --n 5000 --precision 60 \
  --output results/rerun_2026-12-11/frequency_bound_demo_n5000.json
PYTHONPATH=src python experiments/validate_with_mpmath.py
PYTHONPATH=src python experiments/plot_frequency_certificates.py
```

The experiment regenerates interval lower bounds and an independent 90-digit `mpmath` spot-check record. These spot checks corroborate the verified interval implementation; they are not themselves a proof.

**Report:** [Milestone 01 PDF](../../reports/milestones/m01_verified_shifted_bounds.pdf)
