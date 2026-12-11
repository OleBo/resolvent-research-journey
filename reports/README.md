# Research reports

This directory contains publication-style milestone reports and the integrated research journey summary.

- `milestones/m00_*.tex/.pdf` through `milestones/m06_*.tex/.pdf`: one report per milestone.
- `milestones/research_journey_summary.tex/.pdf`: integrated account of the research progression.
- `milestones/figures/`: local figures consumed by the LaTeX reports.
- `original/`: earlier reports from the supplied research archive, retained as provenance rather than overwritten by the consolidated report series.

Build the current series with `bash scripts/build_reports.sh` from the repository root. The command uses LuaLaTeX and copies the resulting PDFs to `docs/assets/reports/` for the Pages site.
