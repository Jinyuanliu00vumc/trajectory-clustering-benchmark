#!/bin/sh
# Rebuild published simulation summaries and figures from the included fit records.
set -eu
cd "$(dirname "$0")/.."
python3 scripts/verify_inputs.py
python3 scripts/summarize_saved_fits.py
python3 scripts/summarize_feasibility.py
mkdir -p output/figures
Rscript --vanilla scripts/build_figures_1_to_3.R output/figures
Rscript --vanilla scripts/build_figure_4.R output/figures
