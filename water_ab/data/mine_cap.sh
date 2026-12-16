#!/usr/bin/env bash
# capacity check: 64-32 network, Complex I held out, reference set vs mined sets
set -euo pipefail
cd "$(dirname "$0")/.."
python3 scripts/train.py --features data/features --train-features data/features_shellhn --runs data/runs_s64 --inputs B --archs h64-32 --splits ci_out
python3 scripts/mine.py train --arms blk both --splits ci_out --arch h64-32 --runs-root data/runs_mine64
python3 scripts/followup.py score --runs data/runs_s64 --tag s64 --archs h64-32
python3 scripts/followup.py score --runs data/runs_mine64_blk --tag m64blk --archs h64-32
python3 scripts/followup.py score --runs data/runs_mine64_both --tag m64both --archs h64-32
python3 scripts/mine.py fit --arch h64-32 --fit-runs reference=data/runs_s64 blk=data/runs_mine64_blk both=data/runs_mine64_both
python3 scripts/mine.py capacity --arms blk both
echo CAP_DONE
