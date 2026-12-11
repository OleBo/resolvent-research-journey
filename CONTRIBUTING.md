# Contributing to the research archive

This repository is intended to keep a chronological scientific record. Changes should preserve the distinction between approximations, diagnostics and verified statements.

## Add a new experiment

1. Place the code inside the milestone where it belongs, or create a new chronologically numbered milestone if it introduces a genuinely new stage.
2. Add a Python package configuration and isolated tests.
3. Provide a deterministic experiment entry point with explicit seeds, parameters and output paths.
4. Store raw machine-readable results (JSON/CSV/NPZ) and generate figures from those outputs.
5. Document software versions, hardware/thread settings for timing experiments and all benchmark assumptions.
6. State whether the result is fresh, recorded, post-processed, synthetic, diagnostic or verified.
7. Update the milestone report and integrated journey summary if the research interpretation changes.

## Certification language

Do not label a result “certified” merely because it was evaluated at many frequencies or because a reduced model matched a sampled reference. A certificate requires a complete frequency-interval cover and verified enclosures of all quantities used in the proof. In particular:

- sampled frequency sweeps are diagnostics;
- reduced-order peak values are predictors;
- floating-point residuals and heuristic error estimates are diagnostics or conditional estimates;
- verified residual and norm enclosures plus a complete interval argument may establish a certificate.

## Before opening a pull request

```bash
python scripts/run_tests.py
python scripts/run_experiments.py --quick
python -m pip install -r requirements-docs.txt
mkdocs build --strict
```

When report sources change, also run `bash scripts/build_reports.sh` and include refreshed PDFs in `docs/assets/reports/`.
