#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python3 scripts/followup.py score --runs data/runs_s2x --tag s2x --archs h4
python3 scripts/mine.py score-ci
python3 scripts/mine.py build --splits xray_cv ci_loso
python3 scripts/mine.py train --splits xray_cv ci_loso
for arm in blk hi both; do python3 scripts/followup.py score --runs data/runs_mine_$arm --tag m$arm --archs h4; done
echo FULL_DONE
