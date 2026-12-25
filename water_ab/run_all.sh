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
S2="--seeds 1034 1035 1036 1037 1038"                                             # the networks trained again with other seeds: the noise level (step 8)
python scripts/train.py $T --train-features "data/cionly/v2/{fold}" --runs data/runs_cionly_v2 --splits ci_only --archs h4 --inputs B $S2
python scripts/train.py $T --train-features "data/cionly/v2/{fold}" --runs data/runs_cionly_v2pair --splits ci_pair --archs h4 --inputs B $S2
python scripts/ci_only.py score --runs data/runs_cionly_v0 --name v0 --inputs A B Ae Ap Ad Aa Ab Apdab
for v in v1 v3; do python scripts/ci_only.py score --runs data/runs_cionly_$v --name $v --inputs B; done
python scripts/ci_only.py score --runs data/runs_cionly_v2 --name v2 --inputs A B --archs h4 h64-32
python scripts/ci_only.py score --runs data/runs_cionly_v2 --name v2 --inputs Apdab --archs h4
python scripts/ci_only.py score --runs data/runs_cionly_v2pair --split ci_pair --name v2pair --inputs B Apdab --archs h4
python scripts/ci_only.py score --runs data/runs_cionly_v2 --name v2 --inputs B --archs h4.s2                       # .s2 = the second set of seeds
python scripts/ci_only.py score --runs data/runs_cionly_v2pair --split ci_pair --name v2pair --inputs B --archs h4.s2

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

# 8. a stronger first stage: gradient boosting in place of the 4-node network; both pipelines trained twice for the noise level (about 45 minutes).
#    Run the commands one after another: each uses every CPU. The final list is not changed.
python scripts/boost1.py fit --inputs B Apdab                                     # -> data/cionly/scores/v2_<inputs>_hgb.npz, v2pair_...
python scripts/boost1.py fit --inputs A Ag An --splits ci_only                    # 70 inputs; their distances and angles only; their names only
python scripts/boost1.py fit --inputs B --seed-set 2
python scripts/ci_only.py stage2 --name v2 --arch hgb --targets rest              # the boosted list
python scripts/ci_only.py stage2 --name v2 --arch hgb --targets rest --shuffle
python scripts/ci_only.py stage2 --name v2 --arch hgb --first Apdab --targets rest
python scripts/ci_only.py stage2 --name v2 --arch h4.s2 --targets rest --seed0 5  # run 2 of the final pipeline
python scripts/ci_only.py stage2 --name v2 --arch hgb.s2 --targets rest --seed0 5 # run 2 of the boosted pipeline
python scripts/boost1.py run                                                      # -> results_cionly/boost/
python scripts/ci_only.py waters --name v2 --arch hgb --ci-dir "$CI_DIR" --list stage2:stage2_v2.hgb_rest --also stage2:stage2_v2_rest --also-name final --suffix _boost
python scripts/boost1.py selfcheck

# 8b. the neighbours' names as one input each (train.py input code O) in place of the cos / sin of a number; the final pipeline and the
#     new-coding pipeline each trained three times (about 75 minutes). Run the commands one after another: each uses every CPU. The final list is not changed.
V='--train-features data/cionly/v2/{fold}'
S3="--seeds 1039 1040 1041 1042 1043"
python scripts/train.py $T $V --runs data/runs_cionly_v2 --splits ci_only --archs h4 --inputs Ag An O Opdab Oepdab   # each half of the 70 inputs; one input per name with 0, 4 and 5 physics inputs
python scripts/train.py $T $V --runs data/runs_cionly_v2 --splits ci_only --archs h64-32 --inputs O
python scripts/train.py $T $V --runs data/runs_cionly_v2pair --splits ci_pair --archs h4 --inputs O Opdab Oepdab     # two held out: for the second stage
python scripts/train.py $T $V --runs data/runs_cionly_v2 --splits ci_only --archs h4 --inputs Oepdab $S2             # run 2
python scripts/train.py $T $V --runs data/runs_cionly_v2pair --splits ci_pair --archs h4 --inputs Oepdab $S2
python scripts/train.py $T $V --runs data/runs_cionly_v2 --splits ci_only --archs h4 --inputs Oepdab B $S3           # run 3, and the third run of the final pipeline's networks
python scripts/train.py $T $V --runs data/runs_cionly_v2pair --splits ci_pair --archs h4 --inputs Oepdab B $S3
python scripts/ci_only.py score --runs data/runs_cionly_v2 --name v2 --inputs Ag An O Opdab Oepdab --archs h4
python scripts/ci_only.py score --runs data/runs_cionly_v2 --name v2 --inputs O --archs h64-32
python scripts/ci_only.py score --runs data/runs_cionly_v2pair --split ci_pair --name v2pair --inputs O Opdab Oepdab --archs h4
python scripts/ci_only.py score --runs data/runs_cionly_v2 --name v2 --inputs Oepdab --archs h4.s2
python scripts/ci_only.py score --runs data/runs_cionly_v2pair --split ci_pair --name v2pair --inputs Oepdab --archs h4.s2
python scripts/ci_only.py score --runs data/runs_cionly_v2 --name v2 --inputs Oepdab B --archs h4.s3                 # .s3 = the third set of seeds
python scripts/ci_only.py score --runs data/runs_cionly_v2pair --split ci_pair --name v2pair --inputs Oepdab B --archs h4.s3
python scripts/ci_only.py stage2 --name v2 --first Oepdab --targets rest                                # the new-coding list, runs 1 to 3
python scripts/ci_only.py stage2 --name v2 --first Oepdab --arch h4.s2 --targets rest --seed0 5
python scripts/ci_only.py stage2 --name v2 --first Oepdab --arch h4.s3 --targets rest --seed0 10
python scripts/ci_only.py stage2 --name v2 --arch h4.s3 --targets rest --seed0 10                       # run 3 of the final pipeline
python scripts/ci_only.py stage2 --name v2 --first Opdab --targets rest                                 # without Dowser's energy
python scripts/ci_only.py stage2 --name v2 --first O --targets rest                                     # without any physics input
python scripts/names1.py run                                                      # -> results_cionly/names/
python scripts/names1.py selfcheck

# 9. the manuscript's own test: points made its way, both networks trained and tested on them (about 45 minutes)
python scripts/paper_test.py build --ci-dir "$CI_DIR"                             # needs the group's cavity files in CI_DIR
python scripts/paper_test.py run
python scripts/paper_test.py stored                                               # the stored networks of step 3 on the same points
python scripts/paper_test.py boost --ci-dir "$CI_DIR"                             # gradient boosting on the same points (about 3 minutes)
python scripts/paper_test.py report --ci-dir "$CI_DIR"                            # -> results_cionly/paper_test/
python scripts/paper_test.py selfcheck --ci-dir "$CI_DIR"

# 10. the final list across the five structures: sites, candidate new sites as viewer files, what each candidate would link (about 10 minutes;
#     the three checks with --tamper take about an hour). Run the commands one after another. The scripts were written for the earlier list
#     (EARLIER.md); ci_sites.py writes the final list in the layout they read. The earlier folders are not touched.
python scripts/ci_sites.py compat --ci-dir "$CI_DIR"                              # -> data/cionly/sites_list, results_cionly/sites_list/
python scripts/ci_sites.py check --tamper --rebuild --ci-dir "$CI_DIR"            # the same waters as results_cionly/waters, row by row
NOTE="$(python scripts/ci_sites.py note)"                                         # the paragraph about the list that the three pages print
L=(--ci-dir "$CI_DIR" --list data/cionly/sites_list --list-name results_cionly/waters --list-note "$NOTE")
SI=("${L[@]}" --store data/cionly/sites_store --out results_cionly/sites --ci-scores data/cionly/scores/v2_B_h4.npz)
CA=("${L[@]}" --sites results_cionly/sites --store data/cionly/sites_store --out results_cionly/candidates)
WI=("${L[@]}" --candidates results_cionly/candidates --out results_cionly/wires)
python scripts/sites.py carry "${SI[@]}"                                          # every water carried into the other four structures
python scripts/sites.py run "${SI[@]}"                                            # -> results_cionly/sites/
python scripts/candidates.py run "${CA[@]}"                                       # -> results_cionly/candidates/
python scripts/wires.py run "${WI[@]}"                                            # -> results_cionly/wires/
python scripts/sites.py check --tamper "${SI[@]}"
python scripts/candidates.py check --tamper "${CA[@]}"
python scripts/wires.py check --tamper "${WI[@]}"

# 11. a model for a Complex I structure outside the five: the final pipeline trained on all five, stored in model/ as plain arrays
#     (about 5 minutes; the check about 45 minutes, most of it the cavity grid of 7R44 built again from its PDB file).
#     Use: python scripts/predict.py NEW.pdb --out out_dir   (15 to 30 minutes for a Complex I model). The final list is not changed.
python scripts/model5.py labels                                                   # training points with nothing held out -> data/cionly/v2/all
python scripts/train.py $T --train-features "data/cionly/v2/{fold}" --runs data/runs_model5 --splits ci_all --archs h4 --inputs B
python scripts/model5.py build                                                    # second stage on all five; -> model/
python scripts/model5.py check --tamper --equiv all --rebuild 7R44 --ci-dir "$CI_DIR"
# two structures outside the five (mmCIF or PDB files from the PDB, here in data/outside/): results_cionly/model5/outside.md
#   python scripts/predict.py data/outside/9SMI.cif.gz --out data/outside/9SMI_out --name 9SMI
#   python scripts/model5.py outside --run-dir data/outside/9SMI_out --name 9SMI --note "bovine, 2.01 A. The same enzyme as 7R44, which is among the training structures: not a new protein"
#   python scripts/predict.py data/outside/7Z7V.pdb --out data/outside/7Z7V_out --name 7Z7V
#   python scripts/model5.py outside --run-dir data/outside/7Z7V_out --name 7Z7V --note "E. coli, 2.29 A. No bacterial structure is among the training structures"

# 12. the new waters of 7R44 held against 9SMI, the same enzyme at 2.01 A (needs data/outside/9SMI.pdb from the PDB; under a minute):
#     results_cionly/missed/missed.md. No training, label or evidence step reads 9SMI.
#   python scripts/missed.py run --ci-dir "$CI_DIR"
#   python scripts/missed.py check --tamper --ci-dir "$CI_DIR"

# 13. where the waters of step 12 sit in 7R44: subunit, nearest residues, links in the network of titratable side chains and deposited waters,
#     a file for PyMOL (about a minute; the check with its broken copies about 25 minutes): results_cionly/where/where.md
#   python scripts/where.py run --ci-dir "$CI_DIR"
#   python scripts/where.py check --tamper --ci-dir "$CI_DIR"

# 13a. the breaks of the membrane arm's network of 7R44 that 9SMI's waters close, and how many of them the new waters of step 12 close, beside
#      random points with the same surroundings; three link distances, a file for PyMOL (about 5 minutes; the check about 10 minutes, with its
#      broken copies about 65 minutes): results_cionly/bridges/bridges.md. Reads the results of steps 12 and 13.
#   python scripts/bridges.py run --ci-dir "$CI_DIR"
#   python scripts/bridges.py check --tamper --ci-dir "$CI_DIR"

# 13b. softened Dowser-energy inputs (train.py input codes Bx50 / Bx80: energy hidden in that share of the training rows; Bc6 / Bc12: energy
#      capped from above at -6 / -12 kcal/mol), each through both stages and one yardstick (about 35 minutes per code on 2 CPUs).
#      results_cionly/energy_soft/energy_soft.md; the final list is not changed. blind_spot.py: what surrounds the waters at sites Dowser dislikes.
#   H="--features data/features --workers 4 --archs h4 --train-features data/cionly/v2/{fold}"
#   for c in Bx50 Bx80; do
#     python scripts/train.py $H --inputs $c --runs data/runs_cionlysoft_hide --splits ci_only
#     python scripts/train.py $H --inputs $c --runs data/runs_cionlysoft_hidepair --splits ci_pair
#     python scripts/ci_only.py score --runs data/runs_cionlysoft_hide --name v2 --inputs $c --archs h4
#     python scripts/ci_only.py score --runs data/runs_cionlysoft_hide --name v2 --inputs $c --archs h4 --hide-energy   # the same networks, energy withheld: code ${c}h
#     python scripts/ci_only.py score --runs data/runs_cionlysoft_hidepair --split ci_pair --name v2pair --inputs $c --archs h4
#     python scripts/ci_only.py stage2 --name v2 --first $c --targets rest
#   done
#   H80="$H --inputs Bx80 --seeds 1034 1035 1036 1037 1038 1039 1040 1041 1042 1043"   # the 80% variant with the two other sets of seeds: runs 2 and 3
#   python scripts/train.py $H80 --runs data/runs_cionlysoft_hide --splits ci_only
#   python scripts/train.py $H80 --runs data/runs_cionlysoft_hidepair --splits ci_pair
#   python scripts/ci_only.py score --runs data/runs_cionlysoft_hide --name v2 --inputs Bx80 --archs h4.s2 h4.s3
#   python scripts/ci_only.py score --runs data/runs_cionlysoft_hidepair --split ci_pair --name v2pair --inputs Bx80 --archs h4.s2 h4.s3
#   python scripts/ci_only.py stage2 --name v2 --first Bx80 --arch h4.s2 --targets rest --seed0 5
#   python scripts/ci_only.py stage2 --name v2 --first Bx80 --arch h4.s3 --targets rest --seed0 10
#   scripts/run_blunt.sh Bc6; scripts/run_blunt.sh Bc12
#   python scripts/blunt_check.py --code Bc6                                       # the cap acted where it should and nowhere else
#   python scripts/energy_soft.py --out results_cionly/energy_soft --confirm "hidden in 80% of training rows" --lists \
#     "hidden in 80% of training rows: list, run 2 (other seeds)=stage2:stage2_v2-Bx80.h4.s2_rest_s5" \
#     "hidden in 80% of training rows: list, run 3 (other seeds)=stage2:stage2_v2-Bx80.h4.s3_rest_s10" \
#     "hidden in 50% of training rows: list=stage2:stage2_v2-Bx50_rest" "hidden in 50%: first stage=scores:v2_Bx50_h4" \
#     "hidden in 50%, and withheld at test time: first stage=scores:v2_Bx50h_h4" \
#     "hidden in 80% of training rows: list=stage2:stage2_v2-Bx80_rest" "hidden in 80%: first stage=scores:v2_Bx80_h4" \
#     "hidden in 80%, and withheld at test time: first stage=scores:v2_Bx80h_h4" \
#     "capped at -6: list=stage2:stage2_v2-Bc6_rest" "capped at -6: first stage=scores:v2_Bc6_h4" \
#     "capped at -12: list=stage2:stage2_v2-Bc12_rest" "capped at -12: first stage=scores:v2_Bc12_h4"
#   python scripts/blind_spot.py --ci-dir "$CI_DIR"                                 # -> results_cionly/blind_spot/

# 13c. how far the networks' p is from a probability, and a side comparison: the water list with the log-odds of p halved (the stored
#      log-odds times 0.5 for the three runs, times 0.65 for run 1, and an unchanged copy that has to give the final list back). No network
#      is trained again; the second stage is fitted again on each changed score file (about 12 minutes each). The final list, the networks
#      and model/ are not changed. results_cionly/calibration/calibration.md (toy one to two minutes, run about a minute, check two).
#      --dowserpy is the folder of the DowserPy pipeline, two levels above DOWSER_DIR: with it run reads the pipeline's scripts and its
#      stored model, and the committed page was made with it; without it those rows are printed as stored and marked as not read again.
#   python scripts/calibration.py toy                                              # made-up data with a known answer, the installed Keras
#   python scripts/calibration.py scores                                           # the changed score files, under tags of their own
#   python scripts/ci_only.py stage2 --name v2 --arch h4same --targets rest
#   python scripts/ci_only.py stage2 --name v2 --arch h4half --targets rest
#   python scripts/ci_only.py stage2 --name v2 --arch h4half.s2 --targets rest --seed0 5
#   python scripts/ci_only.py stage2 --name v2 --arch h4half.s3 --targets rest --seed0 10
#   python scripts/ci_only.py stage2 --name v2 --arch h4t65 --targets rest
#      Keras 2.10.0 (added after the second review, T-24, 2026-12-24). The group's stored model was saved by Keras 2.10.0, which the
#      interpreter of this file does not have. A separate environment is made once, in a folder K2ENV outside the repository (Python 3.10.20,
#      tensorflow-cpu 2.10.0, keras 2.10.0, numpy 1.23.5, h5py 3.16.0: the versions that keras2.json records. With another patch version of
#      Python or another h5py the file's words on its versions differ, and the check's second run, which has to give every value of the
#      stored file again, then fails), and the wheel of that Keras is fetched into it, so that the quoted lines can
#      be held against the release (its sha256 is typed in both scripts). calibration_keras2.py is run with that environment's interpreter
#      (-I: it imports nothing of this project) and writes results_cionly/calibration/keras2.json (half a minute); run reads that file from
#      the output folder, and the committed page was made with it. Without --keras2-python the check tests keras2.json as stored and prints
#      NOT RUN for the second run; without --keras2-wheel it prints that the quoted lines were not read in the wheel.
#   uv venv --python 3.10.20 "$K2ENV"
#   uv pip install --python "$K2ENV/bin/python" tensorflow-cpu==2.10.0 keras==2.10.0 numpy==1.23.5 h5py==3.16.0
#   python -m pip download keras==2.10.0 --no-deps -d "$K2ENV/wheel"
#   "$K2ENV/bin/python" -I scripts/calibration_keras2.py --ci-dir "$CI_DIR" --dowserpy "$(dirname "$(dirname "$DOWSER_DIR")")" \
#     --wheel "$K2ENV/wheel/keras-2.10.0-py2.py3-none-any.whl"
#      The mirror-image test (added after the third review, T-26, 2026-12-25). With the same environment, fresh 70-4-2 networks are trained
#      under Keras 2.10.0 on the group's four published arrays in CI_DIR: twelve runs and a pilot of three, each in a process of its own
#      with one thread, three at a time. Added after the fourth review (T-26, 2026-12-25): six more runs, of two arms that stand beside
#      the rule of the test. Times were measured on four cores and differed from run to run, up to twofold; why was not looked into.
#      The 21 runs took 34 minutes (2,027 s) when the record was made and about 16 minutes when the check trained them again (the
#      round before had said about ten minutes, for its fifteen runs). The line below writes results_cionly/calibration/mirror.json;
#      run reads that file from the output folder, and the committed page was made with it. With --keras2-python the check trains
#      the short version again (the arm with few steps and the pilot whole, every other run to epoch 30; about a minute) and holds
#      every value against the file. The short version does not train the last readings again, on which the verdicts S1, S2 and S4
#      of the test and the counts of the two arms beside the rule rest. Only --mirror-full beside --keras2-python does: the check
#      then trains all 21 runs again. The check command below has had --mirror-full since that round; with its broken copies it took
#      23 minutes (1,361 s) in the run in which the training took 16, and with training as slow as when the record was made it would
#      take about 40 (not measured). Without --mirror-full the last readings are tested as stored; without --keras2-python the
#      check prints NOT RUN for that line.
#   "$K2ENV/bin/python" -I scripts/calibration_keras2.py --mirror full --ci-dir "$CI_DIR"
#   python scripts/calibration.py run --ci-dir "$CI_DIR" --dowserpy "$(dirname "$(dirname "$DOWSER_DIR")")"
#   python scripts/calibration.py check --tamper --ci-dir "$CI_DIR" --dowserpy "$(dirname "$(dirname "$DOWSER_DIR")")" \
#     --keras2-python "$K2ENV/bin/python" --keras2-wheel "$K2ENV/wheel/keras-2.10.0-py2.py3-none-any.whl" --mirror-full

# 14. the tables of README.md, between its two marker lines
python scripts/ci_only.py readme
