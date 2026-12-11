#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REPORT_DIR="$ROOT/reports/milestones"
cd "$REPORT_DIR"
for tex in m00_goal_oriented_prototype.tex m01_verified_shifted_bounds.tex m02_continuous_band_certification.tex m03_adaptive_large_scale.tex m04_hinf_method_comparisons.tex m05_hybrid_ieee39_swing.tex m06_native_andes_extraction.tex research_journey_summary.tex; do
  echo "Building $tex"
  lualatex -interaction=nonstopmode -halt-on-error -file-line-error "$tex" >/dev/null
  lualatex -interaction=nonstopmode -halt-on-error -file-line-error "$tex" >/dev/null
done
mkdir -p "$ROOT/docs/assets/reports"
cp ./*.pdf "$ROOT/docs/assets/reports/"
echo "Built eight reports and refreshed docs/assets/reports/"
