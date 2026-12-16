#!/usr/bin/env bash
# Score every candidate point with the control and each Model C variant (70-4-2 style network), then report.
# Run the steps one at a time: together they need more than 15 GB of memory.
set -euo pipefail
cd "$(dirname "$0")/.."
python3 scripts/followup.py score --runs data/runs_gap --tag gap --archs h4
python3 scripts/wctx.py score --runs data/runs_wP --tag wP   --ctx P --check-points data/wctx/pts_orig_P
python3 scripts/wctx.py score --runs data/runs_wP --tag wP2  --ctx P --ctx-tag wP
python3 scripts/wctx.py score --runs data/runs_wX --tag wXo  --ctx X --check-points data/wctx/pts_orig_X
python3 scripts/wctx.py score --runs data/runs_wX --tag wXp  --ctx P
python3 scripts/wctx.py score --runs data/runs_wX --tag wXp2 --ctx P --ctx-tag wXp
python3 scripts/wctx.py score --runs data/runs_wX --tag wXp3 --ctx P --ctx-tag wXp2
python3 scripts/wctx.py seq --runs data/runs_wS --tag wS
python3 scripts/wctx.py seq --runs data/runs_wX --tag wXs
python3 scripts/wctx.py missed      # why crystal waters are missed
python3 scripts/wctx.py swaptune    # swap step setting, X-ray folds f0-f1 only
python3 scripts/wctx.py bound       # what separates the upper bound from the method
python3 scripts/wctx.py report      # -> results_wctx/wctx.{md,json}, wctx_gain.png
