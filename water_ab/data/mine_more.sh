#!/usr/bin/env bash
# X-ray-only mining arm for the X-ray folds, then the 64-32 capacity check
set -euo pipefail
cd "$(dirname "$0")/.."
python3 scripts/mine.py build --arms blkx --splits xray_cv
python3 scripts/mine.py train --arms blkx --splits xray_cv
python3 scripts/followup.py score --runs data/runs_mine_blkx --tag mblkx --archs h4
data/mine_cap.sh
echo MORE_DONE
