#!/usr/bin/env bash
# Full reproduction. Needs DowserPy's bin/dowser (reform, placeWat, atomdict.db, atomparms.db)
# and DowserNN's test_data/ (the 5 Complex I PDBs).
#   DOWSER_DIR=/path/to/DowserPy/bin/dowser CI_DIR=/path/to/DowserNN/test_data ./run_all.sh
set -euo pipefail
cd "$(dirname "$0")"
: "${DOWSER_DIR:?set DOWSER_DIR to DowserPy/bin/dowser}"
: "${CI_DIR:?set CI_DIR to DowserNN/test_data}"
export DOWSER_DIR
python scripts/select_dataset.py                                   # -> data/xray_candidates.csv
python scripts/build_features.py --part vocab      --ci-dir "$CI_DIR"
python scripts/build_features.py --part points     --ci-dir "$CI_DIR"   # train/test point sets
python scripts/train.py                                            # 3 splits x 2 inputs x 2 archs x 5 seeds
python scripts/build_features.py --part candidates --ci-dir "$CI_DIR"   # all grid points (slow: Dowser)
python scripts/evaluate.py                                         # -> results/
