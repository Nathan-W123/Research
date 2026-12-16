#!/usr/bin/env bash
# Strict check for the Complex I held-out split: Model C (two-pass) trained with context waters placed by
# first-pass models that never saw Complex I (X-ray folds, no Complex I in training).
set -euo pipefail
cd "$(dirname "$0")/.."
python3 scripts/train.py --features data/features --train-features data/features_shellhn --runs data/runs_s1x --inputs B --archs h4 --splits xray_only
python3 scripts/followup.py score --runs data/runs_s1x --tag s1x --archs h4
python3 scripts/wctx.py build --xray-ctx s1x:xray_only:data/runs_s1x --suffix _strict --kinds P
python3 scripts/train.py --features data/wctx/pts_orig_P_ciout --train-features data/wctx/pts_gap_P_strict --runs data/runs_wPx --inputs B --archs h4 --splits ci_out
python3 scripts/wctx.py score --runs data/runs_wPx --tag wPx  --ctx P --splits ci_out --check-points data/wctx/pts_orig_P
python3 scripts/wctx.py score --runs data/runs_wPx --tag wPx2 --ctx P --ctx-tag wPx --splits ci_out
