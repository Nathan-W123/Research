#!/usr/bin/env bash
# EARLIER WORK (X-ray-trained networks, see EARLIER.md). Not part of the Complex-I-only pipeline (run_all.sh).
# The scripts named below for its inputs (run_wctx_strict.sh, run_mine.sh) were removed from the branch; they are in
# commit eb70401. scripts/position.py is kept because scripts/ci_only.py uses its second-stage inputs and settings.
#
# Second stage for water placement (scripts/position.py): a classifier that tells a water site from the points
# around it re-orders the reference model's p >= 0.5 points. No network is trained here.
# Needs the reference pipeline's scores (data/followup/shellhn_*), the X-ray-only fold models' scores (s1x_*, from
# scripts/run_wctx_strict.sh) and the pair models' scores (s2x_*, from scripts/run_mine.sh).
# About 25 minutes on 4 cores. Run the steps one after another: together they exceed 15 GB.
set -euo pipefail
cd "$(dirname "$0")/.."

python3 scripts/position.py tune              # 12 configurations on X-ray folds f0-f1 -> results_position/chosen.json
python3 scripts/position.py run               # the chosen one on every partition -> results_position/position.json
python3 scripts/position.py run --shuffle     # control: shuffled training labels -> results_position/control.json
python3 scripts/position.py selfcheck
python3 scripts/position.py importance        # which inputs the second stage uses (X-ray folds f0-f1)
python3 scripts/position.py ensemble          # q averaged over five refits, stored for scripts/waterlist2.py (~4 min)
python3 scripts/position.py fuller            # Complex I against the waters of all five structures
python3 scripts/position.py extra             # inputs left out, 5 refit seeds, position vs ranking, waters gained and lost, other radii (~6 min)
python3 scripts/position.py report            # results_position/position.md, position_curves.png
