# Native ANDES DAE extraction harness

**Milestone date:** Dec 11, 2026  
**Status:** native execution pending

Implements a native ANDES extraction harness, tests its control flow against fake systems and synthetic standard/index-1 descriptor fixtures. ANDES was unavailable in the build environment; no native IEEE39 export or certificate is claimed.

## Reproduce

From this directory:

```bash
python -m pip install -e ".[test]"
pytest -q
```

The `experiments/` directory contains the reproducible run scripts. The `results/` directory separates original recorded runs (`recorded/`) from fresh local reruns. Timings are descriptive and hardware-dependent. Sampled curves and ROM peaks are diagnostic and are not certificates.

See the corresponding milestone report under `../../reports/milestones/`.


For a real native ANDES case run, install the optional extra with `python -m pip install -e ".[andes]"`. The default test extra intentionally does not install ANDES, so the synthetic and test-double tests remain runnable without the simulator.

## Reproducible tests and native-run requirements

```bash
python -m pip install -e ".[test]"
pytest -q
```

The default test extra does not install ANDES. It tests the exporter via test doubles and synthetic standard/index-1 descriptor fixtures. For a real extraction, install the optional simulator dependency with `python -m pip install -e ".[andes]"`, then follow `scripts/probe_case.py`, `scripts/export_case.py` and `scripts/run_hybrid.py` in the root reproducibility guide.

**Important:** no native ANDES IEEE39 power flow/TDS solve or descriptor export was performed in the original environment. Synthetic smoke results are not native grid results.

**Report:** [Milestone 06 PDF](../../reports/milestones/m06_native_andes_extraction.pdf)
