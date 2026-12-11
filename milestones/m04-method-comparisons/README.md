# Comparison with global H-infinity and adaptive rational-Krylov methods

**Milestone date:** Dec 10–11, 2026  
**Status:** research prototype; claims and limitations are stated in the report

Synthetic benchmark comparisons distinguish approximate peak finding from continuous-band enclosures and from the structured-pencil/eigenvalue-exclusion literature. The Python SMV-style translation is a diagnostic, not a faithful implementation of the published certifier.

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
python make_plots.py
```

`make_plots.py` regenerates the runtime, accuracy and exact-reference figures from the retained benchmark JSON. The SMV-style translation is a diagnostic implementation, not the published verified certifier; the official HINORM/LINORM package was not run.

**Report:** [Milestone 04 PDF](../../reports/milestones/m04_hinf_method_comparisons.pdf)
