#!/bin/bash
# Run from project lab root, with pinned release artifacts under bin/
set -euo pipefail
export BLAST_USAGE_REPORT=false NCBI_DONT_USE_NCBIRC=1 NCBI_DONT_USE_LOCAL_CONFIG=1 RUST_MIN_STACK=8388608 LC_ALL=C
python3 bench/measure.py whole blastp-fast --label extended --build release-local --modes 'dev off L F G M ALL B10n B10 M5 M10n M10 M15 M20 M30 ALL10' --diagnose 'off M M10 M20 ALL10'
python3 bench/aggregate.py extended
python3 bench/measure.py whole blastp --label extended --build release-local --modes 'dev M M10 M20 ALL10' --diagnose 'M10'
python3 bench/aggregate.py extended
