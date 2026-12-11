# Environment and reproducibility notes

## Intended environment

- Python: 3.11–3.13
- NumPy: >= 2.0 for the latest hybrid/native integration packages (earlier milestone projects declare their own compatible ranges)
- SciPy: >= 1.14
- mpmath: >= 1.3
- Matplotlib: >= 3.8
- pytest: >= 8
- ANDES: >= 1.9, required only for a native M06 case run
- LuaLaTeX: required to rebuild the supplied research reports
- MkDocs Material: required for local documentation builds

The milestone-specific `pyproject.toml` files remain the authoritative dependency declarations for each package. `requirements-dev.txt` is a convenience environment for the cross-milestone test runner; it deliberately does not install ANDES.

## Verification snapshot at archive assembly

The test runner executes every milestone in isolation. The recorded result at assembly was 75 passing tests in seven packages. Re-run `python scripts/run_tests.py` for the current machine's result.

Some numerical outputs are freshly regenerated, some are retained from previous runs and revalidated, and the M06 smoke fixtures are synthetic. Each output contains a status field or note to preserve this distinction.

## CPU and timing results

Timing tables are descriptive measurements, not universal performance claims. The 5,000-state tests use sparse iterative solvers and can be affected by CPU, BLAS implementation, thread count, Python/SciPy versions, memory hierarchy and background load. Exact byte equality of timings is neither expected nor required.

For matched-workload timing runs, pin BLAS/OpenMP thread counts explicitly, for example:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python src/repeat_timing_benchmark_matched.py
```

Record the output JSON, not only the plotted median.

## Report builds

The supplied PDFs were generated with LuaLaTeX. `scripts/build_reports.sh` runs the compiler in the report directory so relative figure paths resolve. The GitHub report workflow installs the TeX Live components required for a clean build.

## Native ANDES caveat

ANDES was not installed in the original execution environment, and network package installation was unavailable. The M06 package therefore includes a tested extraction harness, API notes, synthetic standard/index-1 smoke fixtures and explicit instructions for a future native run, but no real ANDES IEEE39 matrices or certificates. Never describe its synthetic tests as a native power-system DAE result.
