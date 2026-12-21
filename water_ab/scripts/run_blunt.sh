#!/usr/bin/env bash
# The final pipeline with the Dowser energy capped from above (train.py input code Bc<k>: E' = min(E, -k) kcal/mol), on 2 CPUs:
# first stage with one and with two structures held out, their score files, the second stage, then the yardstick (energy_soft.py).
#   scripts/run_blunt.sh Bc6 "capped at -6"        # -> data/cionly/scores/v2_Bc6_h4.npz, v2pair_Bc6_h4.npz, data/cionly/stage2_v2-Bc6_rest.npz
set -euo pipefail
cd "$(dirname "$0")/.."
CODE="${1:?input code, e.g. Bc6}"
R=data/runs_cionlysoft_blunt
T=(--features data/features --workers 2 --train-features "data/cionly/v2/{fold}" --archs h4 --inputs "$CODE")
step() { local t0=$SECONDS; echo "== $(date +%T) $*"; "$@"; echo "== took $((SECONDS - t0)) s"; }
step python3 scripts/train.py "${T[@]}" --runs $R --splits ci_only
step python3 scripts/train.py "${T[@]}" --runs ${R}pair --splits ci_pair
step python3 scripts/ci_only.py score --runs $R --name v2 --inputs "$CODE" --archs h4
step python3 scripts/ci_only.py score --runs ${R}pair --split ci_pair --name v2pair --inputs "$CODE" --archs h4
OMP_NUM_THREADS=2 step python3 scripts/ci_only.py stage2 --name v2 --first "$CODE" --targets rest
