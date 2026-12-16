#!/usr/bin/env bash
# Mined near-miss negatives: miners, mined training sets, retraining, checks, report (about 1 h on 4 cores).
# Needs the reference runs (data/runs_shellhn, with their scores in data/followup) and the X-ray-only fold
# models of scripts/run_wctx_strict.sh (data/runs_s1x). The steps run one after another on purpose:
# several of them need a few GB of memory each.
set -euo pipefail
cd "$(dirname "$0")/.."
# miners for the X-ray folds: X-ray proteins minus two folds, no Complex I (50 models)
python3 scripts/train.py --features data/features --train-features data/features_shellhn --runs data/runs_s2x --inputs B --archs h4 --splits xray_pair
python3 scripts/followup.py score --runs data/runs_s2x --tag s2x --archs h4
python3 scripts/mine.py oracle
python3 scripts/mine.py score-ci
# three mined sets for all 11 test folds (165 models), and blockers mined on X-ray proteins only for the X-ray folds (25)
python3 scripts/mine.py build
python3 scripts/mine.py train
python3 scripts/mine.py build --arms blkx --splits xray_cv
python3 scripts/mine.py train --arms blkx --splits xray_cv
for arm in blk hi both blkx; do python3 scripts/followup.py score --runs data/runs_mine_$arm --tag m$arm --archs h4; done
python3 scripts/mine.py fit
# the same test with the 64-32 network, Complex I held out (15 models)
python3 scripts/train.py --features data/features --train-features data/features_shellhn --runs data/runs_s64 --inputs B --archs h64-32 --splits ci_out
python3 scripts/mine.py train --arms blk both --splits ci_out --arch h64-32 --runs-root data/runs_mine64
python3 scripts/followup.py score --runs data/runs_s64 --tag s64 --archs h64-32
for arm in blk both; do python3 scripts/followup.py score --runs data/runs_mine64_$arm --tag m64$arm --archs h64-32; done
python3 scripts/mine.py fit --arch h64-32 --fit-runs reference=data/runs_s64 blk=data/runs_mine64_blk both=data/runs_mine64_both
python3 scripts/mine.py capacity --arms blk both
python3 scripts/mine.py probe
python3 scripts/mine.py selfcheck
python3 scripts/mine.py selfcheck --arms blkx --splits xray_cv
python3 scripts/mine.py report
