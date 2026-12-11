# Native IEEE39 DAE milestone — implementation status

**Date:** 11 December 2026  
**Status:** extraction and hybrid harness implemented; native ANDES solve/export blocked by unavailable dependency in this runtime.

## What is implemented

- ANDES case preflight inventory (`scripts/probe_case.py`).
- Strict native export path: power flow → TDS initialization residual test → full `pflow_tds` Jacobian refresh → sparse descriptor assembly.
- Physical I/O channel construction: additive positive load-disturbance ports at selected PQ buses and synchronous-machine speed outputs.
- Correct retention of zero-mass state variables as algebraic coordinates in the Schur reference; the original state/algebraic boundary is passed explicitly.
- Full descriptor versus Schur-transfer comparison at independent frequencies.
- SHA-256 checksums for exported matrices and verification of those checksums when loading the bundle.
- Numerical finite-pole/spectral-abscissa diagnostics, clearly separated from validated stability claims.
- Hybrid predictor/full-order verifier command-line path, with the ROM allowed only to propose partition breakpoints.
- Fallback to the uniform full-order verifier if the predictor fails.
- Degenerate predictor mesh-edge handling.

## Validation performed

1. **33 automated tests passed.** The suite includes original interval-verifier regression tests, local descriptor assembly/Schur tests, a fake-ANDES exporter control-flow test, and hybrid proof-separation tests.
2. **Two end-to-end hybrid CLI smoke tests passed** on synthetic test fixtures: one standard system and one singular-$E$ system with an index-1 algebraic block. Both the predictor-guided and uniform verifier returned valid continuous-band enclosures and met the configured tolerance.
3. The fake-ANDES exporter test confirms that the Jacobian updater receives `system.exist.pflow_tds`, not only `system.exist.tds`. This is required to include the static network and load equations alongside dynamic models.
4. The fake-ANDES exporter test confirms that export refuses failed TDS initialization residual tests and that exported matrix checksums are checked before downstream use.

## Why a native numerical result is not reported

The current container is Python 3.13.5 with NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0 and pytest 9.0.2, but it does not have the `andes` package. Attempts to install the project normally were blocked because the Python package index could not be reached. The local project itself was installed in editable mode without build isolation or dependency installation, and its tests passed. No native case solve or extraction occurred.

The default candidate case is `ieee39/ieee39_full.xlsx` in the CURENT/ANDES case library. A preflight script is provided because it must be confirmed that the selected workbook contains dynamic synchronous-generator models. An ordinary IEEE39 power-flow workbook must not be used as if it were a dynamic DAE case.

## Next execution in an ANDES environment

```bash
python -m pip install -e .
andes prepare
python scripts/probe_case.py --case ieee39/ieee39_full.xlsx
python scripts/export_case.py --case ieee39/ieee39_full.xlsx \
  --load-buses 15 20 23 --output data/andes_ieee39
python scripts/run_hybrid.py --data data/andes_ieee39 \
  --band 4.0 10.0 --initial-cells 12 --max-cells 256 \
  --precision 50 --output results/ieee39_4_10.json
```

The run must retain `metadata.json`, matrix hashes, the original case file hash, the operating-point residual check, the Schur-transfer comparison, the full hybrid result JSON, and a matched uniform-verifier result.

## What would constitute success

The first native success criterion is not speedup. It is a reproducible native operating point, consistent Jacobian extraction, an independent Schur transfer match, and at least one local continuous-frequency interval whose full-order certificate closes. After that, widen the frequency interval, compare hybrid and uniform work at matched tolerances, and establish pencil regularity/stability and an out-of-band tail before making any global \(H_\infty\) claim.
