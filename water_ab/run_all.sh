#!/usr/bin/env bash
# The Complex I water-site network, start to finish: trained on Complex I structures only.
# Needs DowserPy's bin/dowser (reform, placeWat, atomdict.db, atomparms.db) and the five Complex I models
# (8OM1, 7O71, 7R44, 7ZMB, 6YJ4 as <ID>.pdb; DowserNN's test_data/).
#   DOWSER_DIR=/path/to/DowserPy/bin/dowser CI_DIR=/path/to/DowserNN/test_data ./run_all.sh
# 4 CPUs, no GPU. The slow steps are the candidate grids (Dowser energy at every cavity point) and the map download.
set -euo pipefail
cd "$(dirname "$0")"
: "${DOWSER_DIR:?set DOWSER_DIR to DowserPy/bin/dowser}"
: "${CI_DIR:?set CI_DIR to DowserNN/test_data}"
export DOWSER_DIR
T="--features data/features --workers 4"

# 1. inputs of every point: the 70-number descriptor and the 5 physics inputs
mkdir -p data/features
cp scripts/vocab.json data/features/vocab.json                                    # fixed numbering of atom and residue names
python scripts/build_features.py --part points     --only-ci --ci-dir "$CI_DIR"   # deposited internal waters + random empty points
python scripts/build_features.py --part candidates --only-ci --ci-dir "$CI_DIR"   # every cavity grid point (slow)
python scripts/build_hardneg.py --dst data/features_shellhn --frac 0 --shell-frac 0.33   # a third of the empty points -> points beside a water

# 2. evidence, used for the training labels and for judging: waters of the other structures, density peaks of each map
python scripts/mapcheck.py fetch --ci-dir "$CI_DIR"                               # the five EMDB maps -> data/maps (3.5 GB)
python scripts/ci_only.py evidence --ci-dir "$CI_DIR"                             # -> data/cionly/evidence.npz
python scripts/ci_only.py build                                                   # training sets per held-out structure (labels v1, v2, v3)

# 3. first stage: four structures in, the fifth held out, five seeds each (about 5 minutes per 50 networks)
python scripts/train.py $T --train-features data/features_shellhn --runs data/runs_cionly_v0 --splits ci_only --archs h4 --inputs A B Ae Ap Ad Aa Ab Apdab
for v in v1 v3; do
  python scripts/train.py $T --train-features "data/cionly/$v/{fold}" --runs data/runs_cionly_$v --splits ci_only --archs h4 --inputs B
done
python scripts/train.py $T --train-features "data/cionly/v2/{fold}" --runs data/runs_cionly_v2 --splits ci_only --archs h4 h64-32 --inputs A B
python scripts/train.py $T --train-features "data/cionly/v2/{fold}" --runs data/runs_cionly_v2 --splits ci_only --archs h4 --inputs Apdab   # no Dowser energy: for the second list (step 7)
python scripts/train.py $T --train-features "data/cionly/v2/{fold}" --runs data/runs_cionly_v2pair --splits ci_pair --archs h4 --inputs B Apdab   # two held out: for the second stage
python scripts/ci_only.py score --runs data/runs_cionly_v0 --name v0 --inputs A B Ae Ap Ad Aa Ab Apdab
for v in v1 v3; do python scripts/ci_only.py score --runs data/runs_cionly_$v --name $v --inputs B; done
python scripts/ci_only.py score --runs data/runs_cionly_v2 --name v2 --inputs A B --archs h4 h64-32
python scripts/ci_only.py score --runs data/runs_cionly_v2 --name v2 --inputs Apdab --archs h4
python scripts/ci_only.py score --runs data/runs_cionly_v2pair --split ci_pair --name v2pair --inputs B Apdab --archs h4

# 4. second stage, trained on Complex I only, and its shuffled-label controls (about 25 minutes)
python scripts/ci_only.py stage2 --name v2
python scripts/ci_only.py stage2 --name v2 --shuffle
python scripts/ci_only.py stage2 --name v2 --targets rest --seed0 5                # a second set of five refits: how much the list depends on them
python scripts/ci_only.py stage2 --name v2 --first Apdab --targets rest           # the second stage of the no-energy list (step 7): no Dowser energy among its inputs either
python scripts/ci_only.py stage2 --name v2 --first Apdab --targets rest --shuffle

# 5. tables, figure, water list, self-check
python scripts/ci_only.py report --final-stage2 --ci-dir "$CI_DIR"                # -> results_cionly/cionly.md, cionly.json, cionly_curves.png
# -> results_cionly/waters/: the final list and the no-energy list; each says where the other one places the same water
python scripts/ci_only.py waters --name v2 --ci-dir "$CI_DIR" --list stage2:stage2_v2_rest --also stage2:stage2_v2-Apdab_rest --also-name no_energy
python scripts/ci_only.py waters --name v2 --ci-dir "$CI_DIR" --first Apdab --list stage2:stage2_v2-Apdab_rest --also stage2:stage2_v2_rest --also-name final --suffix _no_energy
python scripts/ci_only.py selfcheck --ci-dir "$CI_DIR"

# 6. Dowser energy as an input: accuracy, independence, bias (stored scores only, about 1 minute)
python scripts/energy_input.py run                                                # -> results_cionly/energy/
python scripts/energy_input.py selfcheck

# 7. a second water list from networks that never see Dowser's energy, read against the final list (stored lists only, about 1 minute)
python scripts/independent.py run                                                 # -> results_cionly/independent/
python scripts/independent.py selfcheck

# 8. the manuscript's own test: points made its way, both networks trained and tested on them (about 45 minutes)
python scripts/paper_test.py build --ci-dir "$CI_DIR"                             # needs the group's cavity files in CI_DIR
python scripts/paper_test.py run
python scripts/paper_test.py stored                                               # the stored networks of step 3 on the same points
python scripts/paper_test.py boost --ci-dir "$CI_DIR"                             # gradient boosting on the same points (about 3 minutes)
python scripts/paper_test.py report --ci-dir "$CI_DIR"                            # -> results_cionly/paper_test/
python scripts/paper_test.py selfcheck --ci-dir "$CI_DIR"

# 9. the tables of README.md, between its two marker lines
python scripts/ci_only.py readme
