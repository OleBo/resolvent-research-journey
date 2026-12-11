# The Resolvent Research Journey

**A chronological, reproducible research record — 9–11 December 2026**  
**Author:** Olaf Bochmann  
**Status:** research archive and prototype; not a claim of a completed general-purpose global \(H_\infty\) algorithm.

This repository records the development of a goal-oriented resolvent workflow, from matrix-free input–output response computation to shifted-invertibility bounds, continuous-frequency enclosures, adaptive rational Krylov prediction, and a descriptor-system validation path based on the IEEE 39-bus network.

The central object is the transfer resolvent

\[
H(z)=C(zE-A)^{-1}B+D,
\]

and the frequency-dependent input–output gain is

\[
\gamma(\omega)=\sigma_{\max}\!\left(H(i\omega)\right).
\]

The research question is not simply how to estimate a peak of \(\gamma\), but how to connect efficient approximation with a trustworthy statement about an entire frequency interval.

> **Evidence rule:** a reduced model may suggest where to compute; only validated calculations on the full-order operator may certify a bound. Sampled curves, ROM peaks, ordinary floating-point residuals, and conditional error indicators are labelled as diagnostics or estimates, not certificates.

## Research chronology

| Milestone | Date | Main contribution | Evidence status |
|---|---|---|---|
| [M00 — Goal-oriented prototype](docs/milestones/m00.md) | 9 Dec 2026 | Matrix-free primal/adjoint resolvent actions, block Krylov sharing, goal-oriented residual correction | Floating-point estimates; no interval certificate |
| [M01 — Verified shifted bounds](docs/milestones/m01.md) | 9–10 Dec | Outward-rounded approximate-inverse residuals and lower bounds for shifted invertibility | Verified bounds for documented sparse examples |
| [M02 — Continuous-band certification](docs/milestones/m02.md) | 10 Dec | Primal–dual transfer error identities, frequency derivatives, interval-cell Taylor bounds | Finite-band certificate on the small MIMO example |
| [M03 — Adaptive large-scale computation](docs/milestones/m03.md) | 9–11 Dec | Frequency-shared adaptive basis construction and mixed-precision iterative refinement | Large-scale accuracy/timing evidence; indicators remain conditional |
| [M04 — Method comparisons](docs/milestones/m04.md) | 10–11 Dec | Comparison with rational Krylov, SMV-style threshold scans and verified band enclosures | Diagnostic comparison; no superiority claim |
| [M05 — IEEE39 reduced swing DAE](docs/milestones/m05.md) | 11 Dec | Hybrid ROM predictor with full-order interval verifier on a 58-coordinate reduced swing model | Local band certified; wider band unresolved; no speedup shown |
| [M06 — Native ANDES extraction path](docs/milestones/m06.md) | 11 Dec | Native DAE extraction harness, descriptor matrix construction and synthetic integration tests | Harness tested; native ANDES run not executed in this environment |

The order above follows the research development. Some experiments overlap in calendar time; the milestones are ordered by dependency and methodological progression, not by commit timestamp.

## Start here

- **[Journey summary report (PDF)](docs/assets/reports/research_journey_summary.pdf)** — integrated narrative, milestone table, figures and limitations.
- **[Chronology and key findings](docs/chronology.md)** — what changed at each stage and why.
- **[Reproducibility guide](docs/reproducibility.md)** — environments, test commands, experiments and provenance.
- **[Assembly validation snapshot](docs/ASSEMBLY_CHECKS.md)** — final test counts, rerun highlights and known environment limitations.
- **[Results and figures](docs/results.md)** — the principal numerical findings and visualizations.
- **[Limitations and open questions](docs/limitations.md)** — what is and is not established.

## Repository structure

```text
.
├── milestones/                 # Seven self-contained milestone workspaces
│   ├── m00-goal-oriented-prototype/
│   ├── m01-verified-shifted-bounds/
│   ├── m02-continuous-band-certification/
│   ├── m03-adaptive-large-scale/
│   ├── m04-method-comparisons/
│   ├── m05-hybrid-ieee39-swing/
│   └── m06-native-andes-extraction/
├── reports/
│   ├── milestones/              # LaTeX source and compiled report per milestone
│   ├── journey/                 # Journey-level report source and figures
│   └── original/                # Earlier research reports retained as provenance
├── docs/                        # MkDocs / GitHub Pages documentation
├── scripts/                     # Shared test, experiment, report and publishing tools
├── provenance/                  # Archive inventory and source notes
└── .github/workflows/           # CI, report build, experiment and Pages workflows
```

Each milestone has its own `pyproject.toml`, `src/`, `tests/`, `experiments/` and `results/`. The projects deliberately retain their own implementation boundaries and dependencies rather than pretending that the research prototypes have already become one stable library.

## Reproduce the test suite

Python 3.11–3.13 is the intended environment. Install the shared development dependencies:

```bash
python -m pip install -r requirements-dev.txt
python scripts/run_tests.py
```

The runner executes each milestone's tests from its own directory. At the time this archive was assembled, the combined suite passed **75 tests across seven milestones**. M06 tests the exporter and hybrid integration contract using fake ANDES interfaces and synthetic descriptor fixtures; it does not require the ANDES package and does not constitute a native power-system run.

## Reproduce experiments

The full commands and expected outputs are documented in [the reproducibility guide](docs/reproducibility.md) and each milestone README. A convenience runner supports quick experiments and optional longer runs:

```bash
python scripts/run_experiments.py --quick
python scripts/run_experiments.py --include-large
```

`--quick` runs deterministic, small or inexpensive demonstrations and post-processes stored benchmark records. `--include-large` additionally runs the 5,000-state timing experiment and other longer routines. The original, recorded and fresh rerun outputs are kept in distinct locations under each milestone's `results/` folder.

Some runs are deliberately not repeated by the default command:

- M04 contains slow or non-faithful comparator experiments; its figures are regenerated from retained raw JSON.
- M05's full IEEE39 reduced-swing hybrid experiment can be expensive; its archived full raw output is revalidated and replotted rather than silently being described as a new run.
- M06's native ANDES extraction is pending. ANDES was unavailable in the original build environment. Only standard/index-1 synthetic smoke tests are rerun here.

## Publication reports

Seven milestone reports and one journey-level report are supplied as both LaTeX sources and PDFs:

- [`reports/milestones/`](reports/milestones/)
- [`reports/original/`](reports/original/) — earlier reports preserved rather than overwritten.

Rebuild the current reports (requires LuaLaTeX and the packages listed in `ENVIRONMENT.md`):

```bash
bash scripts/build_reports.sh
```

The compiled PDFs are also copied into `docs/assets/reports/` for direct access from GitHub Pages.

## GitHub Pages

The documentation is built with MkDocs Material. The Pages workflow deploys on pushes to `main` and on manual dispatch. After creating the remote repository, enable **Settings → Pages → Build and deployment → Source: GitHub Actions**. The first deployment then publishes the documentation site.

## Creating the remote repository

The source ZIP contains the full working tree. The adjacent Git bundle preserves the local Git history and `main` branch. To recreate the committed local repository, clone the bundle:

```bash
git clone /path/to/resolvent-research-journey.bundle resolvent-research-journey
cd resolvent-research-journey
```

The available GitHub connection in this workspace does not expose a create-repository action, so this handoff does not claim that a remote GitHub repository has already been created.

The initial assembly commit uses a generic build identity. Before publishing, you may set your Git identity and amend the commit, for example:

```bash
git config user.name "Your Name"
git config user.email "your-github-noreply-address"
git commit --amend --reset-author --no-edit
```

With GitHub CLI installed and authenticated (`gh auth login`), run:

```bash
bash scripts/publish_to_github.sh public
```

Use `private` instead of `public` to create a private repository (subject to your GitHub Pages plan). The script creates `resolvent-research-journey`, adds `origin`, and pushes `main`.

## Licensing and reuse

No software license was assigned in the source research archives. This repository therefore does **not** invent an MIT/BSD license or imply that all included code is free to reuse. See [LICENSE_STATUS.md](LICENSE_STATUS.md) before redistribution. Third-party software, benchmark models and source cases retain their upstream license and citation requirements.

## Citation

See [`CITATION.cff`](CITATION.cff). The repository currently has no DOI or archival release identifier.
