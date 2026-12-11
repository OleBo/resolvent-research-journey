# Continuous-band maximum input-output gain enclosure

**Milestone date:** Dec 10, 2026  
**Status:** research prototype; claims and limitations are stated in the report

Combines primal/dual transfer-error identities, derivative bounds and a cell-wise Taylor majorant to enclose the maximum singular value continuously over a finite frequency band.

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
python run_gain_band_demo.py
```

The script writes the interval certificate JSON, summary and sampled diagnostic figure under `results/`. The certified enclosure is the interval result, not the sampled curve.

**Report:** [Milestone 02 PDF](../../reports/milestones/m02_continuous_band_certification.pdf)
