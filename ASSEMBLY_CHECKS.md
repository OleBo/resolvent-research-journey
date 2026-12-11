# Assembly validation snapshot

**Date:** 11 December 2026  
**Python:** 3.13.5  
**Platform:** Linux-6.18.64-x86_64-with-glibc2.41

## Automated tests

`python scripts/run_tests.py` completed all seven milestone test suites:

| Milestone | Passed |
|---|---:|
| M00 | 5 |
| M01 | 13 |
| M02 | 8 |
| M03 | 6 |
| M04 | 5 |
| M05 | 5 |
| M06 | 33 |
| **Total** | **75** |

## Reproducible experiments

- M00 quick run regenerated the seven-frequency 120-state demo and output JSON/CSV/PNG.
- M01 re-ran the 5,000-state global shifted-bound demonstration at 60 decimal digits; the Hermitian-part certificate verified for every real frequency. The independent mpmath check covered 60 centre matrices and 12 frequency intervals (60 interval samples).
- M02 re-ran the 80-digit continuous-band gain enclosure on `[-1, 2]`; it verified full coverage in 61 cells and met the requested absolute gap.
- M03 re-ran five matched-workload repetitions at 5,000 states. Median times: direct FP64 1.187s; adaptive FP64 0.856s; adaptive automatic mixed precision 0.636s. The maximum relative gain difference to the direct FP64 reference was 2.261e-10. The conditional error monitor is not a continuous-band certificate.
- M04 regenerated the recorded comparison plots from retained raw JSON; it did not rerun every comparator.
- M05 revalidated and replotted the archived local-band result; it did not repeat the expensive full reduced IEEE39 experiment. The wider band remains unresolved.
- M06 re-ran synthetic standard and index-1 descriptor smoke fixtures. Both hybrid and uniform paths returned valid interval enclosures. These are synthetic software tests, not a native ANDES system run.

## Reports and documentation

- Eight reports compiled with LuaLaTeX: seven milestone reports plus the journey summary.
- Local Markdown links checked by `scripts/check_docs_links.py`.
- GitHub Actions workflow YAML and MkDocs configuration parsed successfully as YAML.
- MkDocs itself was not installed in the offline assembly environment, so a local `mkdocs build --strict` was not run. The CI and Pages workflows install `mkdocs-material` and execute that build on GitHub Actions.

## Important uncompleted validation

ANDES was not installed and package-index access was unavailable during assembly. No native ANDES IEEE39 power-flow/TDS initialization, DAE Jacobian export, or native interval certificate is present. The M06 harness and synthetic tests are explicitly labelled accordingly.
