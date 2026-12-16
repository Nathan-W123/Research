#!/usr/bin/env bash
# Train the control (Model B on the gap point set) and Model C with each kind of context.
#   scripts/run_wctx_train.sh "h4"          # 70-4-2 style network only
#   scripts/run_wctx_train.sh "h4 h64-32"   # both networks
set -euo pipefail
cd "$(dirname "$0")/.."
ARCHS=${1:-"h4 h64-32"}
KINDS=${2:-"P S X"}
python3 scripts/train.py --features data/features --train-features data/features_gap --runs data/runs_gap --inputs B --archs $ARCHS
for k in $KINDS; do
  # the Complex I test points of the ci_out split take their context from the X-ray-only first-pass models
  t=data/wctx/pts_orig_$k; [ -d ${t}_ciout ] && tc=${t}_ciout || tc=$t
  python3 scripts/train.py --features $t  --train-features data/wctx/pts_gap_$k --runs data/runs_w$k --inputs B --archs $ARCHS --splits xray_cv ci_loso
  python3 scripts/train.py --features $tc --train-features data/wctx/pts_gap_$k --runs data/runs_w$k --inputs B --archs $ARCHS --splits ci_out
done
