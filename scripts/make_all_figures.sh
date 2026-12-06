#!/bin/bash
# Rebuild the WHAM profiles and every figure of this repository (from the repository root).
set -e
cd "$(dirname "$0")/.."
bash scripts/build_wham.sh
bash scripts/run_wham.sh
python3 scripts/plot_results.py
