#!/usr/bin/env bash
set -euo pipefail

python scripts/01_build_matrices.py --raw-dir data/raw --samples config/samples.tsv --out-dir data/processed
python scripts/02_qc.py --processed-dir data/processed --samples config/samples.tsv --out-dir results/qc
python scripts/03_deseq2_factorial.py --processed-dir data/processed --samples config/samples.tsv --out-dir results/de --n-cpus 4
python scripts/04_effect_size_diagnostics.py --de-dir results/de/cornea --out-dir results/figures
python scripts/05_kegg.py --de-dir results/de --out-dir results/kegg
python scripts/06_make_figures_and_tables.py --de-dir results/de --out-figures results/figures --out-tables results/tables
