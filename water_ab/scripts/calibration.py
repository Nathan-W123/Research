#!/usr/bin/env python3
"""How far the networks' p is from a probability, and whether the water list would change with a halved p.

The networks end in Dense(2, activation="softmax") and are trained with loss="binary_crossentropy" (train.py, build).
Keras gives binary cross-entropy the two raw outputs of the softmax layer, each through a sigmoid of its own. The
training therefore fits each raw output to the log-odds of a water; the softmax output p has the difference of the two
as its log-odds, about twice what was fitted. p is over-confident. "Halved" below always means: the log-odds of p
divided by two, p_halved = sigmoid(log-odds / 2).

What this script does
  toy     made-up data with a known answer, three output layers, the installed Keras: is the output's log-odds
          doubled, and does halving mend it?  -> <out>/toy.json  (trains six one-input networks, one to two minutes);
          it also records the sums of the pairs of last-layer weights before and after training, and no wall-clock time
  scores  writes the changed score files (the stored log-odds times 0.5 for the three runs, times 0.65 for run 1, and an
          unchanged copy) under model tags of their own; `ci_only.py stage2` is then run on each (run_all.sh, step 13c)
  run     (1) the 75 stored networks on the test points of the structure each never saw: cross-entropy, Brier score and
              calibration error of p as output and halved, the best single factor; the five-network averages; the
              dependence on the mix of points; the candidate grid; the points with five-network p >= 0.5.
          (2) the second-stage lists that were fitted on changed score files (log-odds times 0.5 for the three runs,
              times 0.65 for run 1, an unchanged copy), scored with the yardstick of energy_soft.py and the 9SMI test of
              missed.py beside four reference lists; paired differences, the rule and the expectations F1-F8 that were
              fixed before these lists existed; how many waters the lists share.
          (3) a note for the group: the lines of the installed Keras and of their scripts, where the size of p matters,
              and (with --dowserpy) the last layer of the model stored with the pipeline, read with h5py as data.
          Added after an independent review of the first version, none of it part of the rule: what a training set
          holds; how much of the possible gain in cross-entropy halving reaches; the 9SMI result counted in other
          ways; the final second stage with only the halved p in the order q x p.
          Added after a second independent review, none of it part of the rule either: the share of the gain in both
          ways of averaging and by held-out structure; the split of a training set's empty points; standard errors for
          the waters only one list has; the last layers of the 75 networks; where each quoted place of the pipeline acts.
          Added after that second review (T-24, 2026-12-24): <out>/keras2.json, when it is there, is read as toy.json
          is: it is the record that calibration_keras2.py wrote with an interpreter that has Keras 2.10.0, the version
          that saved the group's stored model (its lines, its own loss beside the losses by hand, the made-up data
          trained under it, the stored model loaded by it). It is put under one key of calibration.json and on the page.
          Added after a third review (T-26, 2026-12-25): <out>/mirror.json, when it is there, is read in the same way: it is
          the record of calibration_keras2.py --mirror, fresh 70-4-2 networks trained under Keras 2.10.0 on the group's
          published arrays, with the last layer read at fixed epochs. run counts what a rule fixed beforehand (commit
          bdc73fe of the brief) makes of it: which runs end with a last layer as exact a mirror image as the stored
          model's, and the one sentence the rule allows. It is put under one key of calibration.json (mirror) and on the page.
          -> <out>/calibration.json, calibration.md
  check   the numbers again from the inputs with other code, every number of the page traced to one of them, in
          numbered lines; with --tamper each broken copy is put in the place the lines read, every line that reads
          that place is run again, and the line the copy is aimed at has to fail. It ends with the lines that no copy
          set off. The group's repository is taken as the parent folder of --ci-dir unless --dowsernn names it.
          keras2.json is tested as stored; with --keras2-wheel its quoted lines are read in the wheel, and with
          --keras2-python calibration_keras2.py is run again into a temporary folder and held against it.
          mirror.json is tested as stored too; with --keras2-python its short version is trained again (about a minute),
          with --mirror-full beside it the full version (16 to 34 minutes were measured on four cores, see run_all.sh),
          and every value has to be equal.

What it does not do
  It trains no network of the project and fits no second stage: the changed score files and the second-stage lists
  made from them are read from <work> (they were written by ci_only.py stage2 on score files that hold the stored
  log-odds times one factor). It changes no file of the final pipeline: the final list, the networks and the stored
  model stay as they are. It does not call the halved p calibrated, and it does not turn p, in any version, into the
  chance that a cavity grid point or a listed water is a real water.

  python scripts/calibration.py toy
  python scripts/calibration.py scores
  python scripts/calibration.py run   --ci-dir "$CI_DIR" [--dowserpy <folder of the pipeline>]
  <python with Keras 2.10.0> scripts/calibration_keras2.py --ci-dir "$CI_DIR" [--dowserpy <folder of the pipeline>] [--wheel <the wheel>]
  <python with Keras 2.10.0> scripts/calibration_keras2.py --mirror full --ci-dir "$CI_DIR"
  python scripts/calibration.py check [--tamper] --ci-dir "$CI_DIR" [--dowserpy <folder of the pipeline>]
                                      [--keras2-python <python with Keras 2.10.0>] [--keras2-wheel <the wheel>] [--mirror-full]
"""
import argparse
import ast
import copy
import hashlib
import importlib.metadata
import importlib.util
import io
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
import zipfile
from fractions import Fraction
from types import SimpleNamespace

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.spatial import cKDTree
from scipy.special import expit

HERE = os.path.dirname(os.path.abspath(__file__))
# Added after the second review (T-24, 2026-12-24): line 46 of the check (the files changed since the expectations were committed) has ONE named exemption,
# decided on 2026-12-24. These three files of another page are let through only if SINCE_EXEMPT_COMMIT, that page's own fix round after its second review, is
# the only commit since COMMIT that touched them (git is asked per path), and only while this page reads none of them. Every other path is treated as before.
SINCE_EXEMPT = ("water_ab/results_cionly/bridges/bridges.json", "water_ab/results_cionly/bridges/bridges.md", "water_ab/scripts/bridges.py")
SINCE_EXEMPT_COMMIT = "b2271689e572f83aa22823f243ece11edbe6b7e6"
# That this page reads none of them is tested, not only said (page_reads): every file this process opens with Python's own open is noted here, from before the
# project's modules are imported, and `run` and the check ask whether one of them belongs to that page. The hook only notes; it never stops an open.
_TOP = os.path.realpath(os.path.join(HERE, "..", ".."))
OTHER_PAGE = {"folder": os.path.join(_TOP, os.path.dirname(SINCE_EXEMPT[0])), "script": os.path.join(_TOP, SINCE_EXEMPT[2])}
OTHER_WORD = os.path.splitext(os.path.basename(SINCE_EXEMPT[2]))[0]   # the name of that page's script and folder: no string of this page's scripts or of the modules they import may hold it, but for the three paths above
OPENED = {"files": 0, "other_page": []}


def _note(event, args):
    if event != "open":
        return
    try:
        if args and isinstance(args[0], (str, bytes, os.PathLike)):
            OPENED["files"] += 1
            path = os.path.realpath(os.fsdecode(args[0]))
            if path == OTHER_PAGE["script"] or path.startswith(OTHER_PAGE["folder"] + os.sep):
                OPENED["other_page"].append(path)
    except Exception:   # noqa: BLE001  a note that cannot be taken must not stop the work
        pass


sys.addaudithook(_note)
sys.path.insert(0, HERE)
import ci_only as CO  # noqa: E402
import energy_soft as ES  # noqa: E402
import energy_input as EI  # noqa: E402
import xstruct as X  # noqa: E402
from evaluate import MATCH_R  # noqa: E402
from followup import MIN_SEP, ens_p, greedy, margin  # noqa: E402
from train import CI_IDS, inputs  # noqa: E402

# ----------------------------------------------------------------------------- what is fixed
RUN_SEEDS = {1: [1029, 1030, 1031, 1032, 1033], 2: [1034, 1035, 1036, 1037, 1038], 3: [1039, 1040, 1041, 1042, 1043]}
RUN_TAG = {1: "h4", 2: "h4.s2", 3: "h4.s3"}                      # model tags of the stored score files
HALF_TAG = {1: "h4half", 2: "h4half.s2", 3: "h4half.s3"}         # the same scores, log-odds times 0.5
T65_TAG, SAME_TAG, T65 = "h4t65", "h4same", 0.65                # run 1 times 0.65 (float64, stored float32); run 1 unchanged
FINAL = {1: "stage2_v2_rest", 2: "stage2_v2.h4.s2_rest_s5", 3: "stage2_v2.h4.s3_rest_s10"}   # the final list and its two other runs
REFIT = "stage2_v2_rest_s5"                                      # run 1, second stage fitted with the refit seeds 5-9
HALVED = {1: "stage2_v2.h4half_rest", 2: "stage2_v2.h4half.s2_rest_s5", 3: "stage2_v2.h4half.s3_rest_s10"}
LIST65, SAME = "stage2_v2.h4t65_rest", "stage2_v2.h4same_rest"
REF_LABELS = ("final list, run 1", "final list, run 2", "final list, run 3", "run 1, refit seeds 5-9")
REF_FILES = (FINAL[1], FINAL[2], FINAL[3], REFIT)
HALF_LABELS = ("halved, run 1", "halved, run 2", "halved, run 3")
L65 = "factor 0.65, run 1"
SOFT_RUNS = ES.RUNS                                              # the names of the three runs in energy_soft.json
TARGET, REF9 = "7R44", "9SMI"
TIE_9SMI = {"new": 2366, "comparable": 2204, "on": 704}          # results_cionly/missed: the published list of 7R44
BINS = 10
T_LO, T_HI = 0.4, 0.6                                            # "near one half" for a best factor
T_BOUNDS = (0.01, 5.0)
# the yardstick's measures (key of energy_soft.measure, name on the page, unit); the 9SMI share is the seventh
MEASURES = (("found", "deposited internal waters found", "waters"), ("map_found", "map waters found", "waters"),
            ("new_density", "new waters on a density peak", "waters"), ("deposited_poor_found", "blind spot: deposited waters found", "waters"),
            ("map_poor_found", "blind spot: map waters found", "waters"), ("near_energy", "placed waters beside an energy-alone water", "points"))
M9 = ("share_9smi", "9SMI: confirmed share of 7R44's comparable new waters", "points")
ALL_MEASURES = MEASURES + (M9,)
VERDICT = ("moved up", "moved down", "not moved")
HELD = ("held", "did not hold")
# what the block "Expectations" of current.md fixed before any changed list existed (2026-12-24, D-59); copied, not computed.
# The four reference values and the gap G of each yardstick measure are not typed here: they are read from the committed text (block_reference)
FIXED = {"forecast_found": 15, "F7_same": (60, 90), "F7_within": 90, "F7_guess": (75, 94), "F8_measures": 4,
         "scale": {"two final runs, identical": (53, 58), "two final runs, within": (88.6, 90.1), "refit, identical": 73.2, "refit, within": 93.8, "copy": 100}}
# what the pilot found and this script has to give again
PILOT = {"pooled best factor": {"1": 0.6493, "2": 0.6519, "3": 0.6653}, "lowest best factor of the 75": 0.5506, "highest best factor of the 75": 0.8243,
         "networks of 75 with a best factor of 0.4 to 0.6": 19, "pool of run 1, as output": 460391, "pool of run 1, halved": 460837,
         "pool of run 1, leave": 493, "pool of run 1, enter": 939}
UNCHANGED = "unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change)"
CUTOFF = "changes (a cut-off other than 0.5: 0.9 as output is 0.75 halved, 0.8 is 0.667)"
SUMMED = "changes (a sum or a mean of p)"
PICKED = "changes, and the waters kept can change with it (the set with the highest sum of p is kept; halving can change which set that is)"
OTHER = "changes (another function of the size of p: exp(−(0.5 − p)²))"
ALWAYS = "unchanged, and no test of p: exp(−(0.5 − p)²) is above 0.77 for every p between 0 and 1, so P > 0.5 counts every water"
CALLS = "the call of the function that holds the rows of lines 234 to 264"
# the places the pilot found (file, first line, last line, the code there, what halving does); verified against the files at run time
GROUP_HEAD = [("train_model.py", 221, 221, 'model.add(Dense(2, activation="softmax"))', "the output layer"),
              ("train_model.py", 224, 225, "model.compile(optimizer=Adam(learning_rate=learning_rate), ⏎ loss=\"binary_crossentropy\", metrics=['accuracy'])", "the loss"),
              ("rotation_test.py", 91, 91, 'model.add(Dense(2, activation="softmax"))', "the output layer"),
              ("rotation_test.py", 94, 95, "model.compile(optimizer=Adam(learning_rate=learning_rate), ⏎ loss=\"binary_crossentropy\", metrics=['accuracy'])", "the loss")]
GROUP_ROWS = [("train_model.py", 73, 74, "accuracy_threshold = 0.5 ⏎ num_above_threshold = np.sum(accuracy_values > accuracy_threshold)", UNCHANGED),
              ("train_model.py", 131, 133, 'accuracy_threshold = 0.5 ⏎ water_index = np.where(accuracy_values < accuracy_threshold)[0] ⏎ print(f"{water_index.shape[0]} waters have accuracy lower than" +', UNCHANGED),
              ("test_model.py", 17, 18, "accuracy_threshold = 0.5 ⏎ num_above_threshold = np.sum(accuracy_values > accuracy_threshold)", UNCHANGED),
              ("test_model.py", 46, 47, "accuracy_threshold = 0.5 ⏎ water_index = np.where(accuracy_values < accuracy_threshold)[0]", UNCHANGED),
              ("dock_water.py", 30, 30, "hits = np.sum(docking_result[:, 0] > 0.5)", UNCHANGED),
              ("rotation_test.py", 18, 18, "accuracy_threshold = 0.9", CUTOFF),
              ("rotation_test.py", 47, 47, "accuracy_threshold = 0.8", CUTOFF)]
# the rows of lines 229-230, 236, 240, 250, 264, 320 and 175-176 were added after the review, and line 95 was marked apart from the printouts
PIPE_ROWS = [("python_scripts/nn_evaluate.py", 229, 230, "def gaussian(energies, cutoff=-4): ⏎ return np.exp(-(cutoff - energies) ** 2)", OTHER),
             ("python_scripts/nn_evaluate.py", 234, 234, "accuracy_threshold = 0.5", UNCHANGED),
             ("python_scripts/nn_evaluate.py", 236, 236, "P_threshold = 0.5", ALWAYS),
             ("python_scripts/nn_evaluate.py", 240, 240, "P = gaussian(acc_and_bfactors[:, 0], cutoff=accuracy_threshold)", OTHER),
             ("python_scripts/nn_evaluate.py", 248, 248, "percent_above_threshold_acc = np.sum(accuracy_values > accuracy_threshold) / num_of_water", UNCHANGED),
             ("python_scripts/nn_evaluate.py", 250, 250, "percent_above_threshold_P = np.sum(P > P_threshold) / num_of_water", ALWAYS),
             ("python_scripts/nn_evaluate.py", 264, 264, "ax[2].bar(np.arange(num_of_water), P)", OTHER),
             ("python_scripts/nn_evaluate.py", 310, 310, "print(f'mean accuracy: {accuracy_values.mean():.2%}, ' +", SUMMED),
             ("python_scripts/nn_evaluate.py", 311, 311, "f'waters above 0.5: {np.sum(accuracy_values > 0.5)}/{len(accuracy_values)}')", UNCHANGED),
             ("python_scripts/nn_evaluate.py", 320, 320, "plot_water_data(acc_and_bfactors, figname, sort_key)", CALLS),
             ("python_scripts/nn_prune_clashes.py", 30, 30, "MIN_SCORE = 0.5         # retained waters scoring below this are removed too", UNCHANGED),
             ("python_scripts/nn_prune_clashes.py", 95, 95, "key = (round(float(np.sum(score(keep, removed))), 6),", PICKED),
             ("python_scripts/nn_prune_clashes.py", 119, 121, "if not kept or scores.min() >= threshold: ⏎ return kept, scores ⏎ removed.add(kept[int(np.argmin(scores))])", UNCHANGED),
             ("python_scripts/nn_prune_clashes.py", 173, 174, "total = float(np.sum(score(kept, removed))) ⏎ print(f'pass {n_pass}: removed {len(removed)} waters, total score {total:.2f}')", SUMMED),
             ("python_scripts/nn_prune_clashes.py", 175, 176, "if best[0] is None or total > best[0] + 1e-9: ⏎ best = (total, set(removed))", PICKED)]
# none of the kinds above: p is stored or drawn as it is (found while the pilot's places were verified, and more of them after the review)
SHOWN_ROWS = [("dowsernn", "dock_water.py", 19, 20, "d.write(format_water_oxygen_xyz(i, cavities_xyz[i], ⏎ docking_result[i][0]))"),
              ("dowsernn", "dock_water.py", 28, 28, "plt.plot(docking_result[:, 0])"),
              ("dowsernn", "train_model.py", 78, 78, "ax.bar(np.arange(num_of_water), accuracy_values)"),
              ("dowsernn", "train_model.py", 137, 137, 'entry.append(f"{water_index[i]} {accuracy_values[water_index[i]]}")'),
              ("dowsernn", "train_model.py", 139, 139, "np.savetxt('low_accuracy_water.txt', np.array(entry), fmt='%s')"),
              ("dowsernn", "test_model.py", 22, 22, "ax.bar(np.arange(num_of_water), accuracy_values)"),
              ("dowsernn", "test_model.py", 52, 52, 'entry.append(f"{water_index[i]} {accuracy_values[water_index[i]]}")'),
              ("dowsernn", "test_model.py", 54, 54, "np.savetxt('low_accuracy_water.txt', np.array(entry), fmt='%s')"),
              ("dowsernn", "rotation_test.py", 23, 23, "ax.bar(np.arange(num_of_water), accuracy_values)"),
              ("dowsernn", "find_low_accuracy_waters.py", 10, 10, "water_accuracy = water_data[:, 1].astype(float)"),
              ("dowsernn", "find_low_accuracy_waters.py", 15, 16, 'one_water = water_info[i][0:61] + f"{water_accuracy[i]:1.2f} " +\\ ⏎ water_info[i][66:]'),
              ("dowserpy", "python_scripts/nn_evaluate.py", 252, 252, "ax[0].bar(np.arange(num_of_water), accuracy_values)"),
              ("dowserpy", "python_scripts/nn_evaluate.py", 313, 313, "write_occupancies(water_file_records, accuracy_values, output_pdb)"),
              ("dowserpy", "python_scripts/nn_prune_clashes.py", 185, 185, "write_occupancies([water_records[i] for i in kept], scores, output_pdb)")]
# added after the second review. In three of the group's scripts the value named accuracy_values is the probability given to the true label of a point, not the water output
ACC_ROWS = [("train_model.py", 113, 113, "accuracy_values[i] = y_predicted[i].dot(y_validate[i].T)", "the probability given to the true label"),
            ("test_model.py", 40, 40, "accuracy_values[i] = y_predicted[i].dot(y_validate[i].T)", "the probability given to the true label"),
            ("rotation_test.py", 41, 41, "accuracy_values[i] = y_predicted[i].dot(y_validate[i].T)", "the probability given to the true label")]
# where each quoted place of the pipeline acts: the lines that decide it (in the order of the names C_...), and the rows of nn_evaluate.py by where they act
PIPE_CONTEXT = [("main.py", 38, 38, "internal_pdb_mc_nn_eval = evaluate_waters(input_pdb, internal_pdb_mc)[0]", "the pipeline's own call of evaluate_waters: no plot option"),
                ("python_scripts/nn_evaluate.py", 233, 233, "def plot_water_data(acc_and_bfactors, figname, sorted_by='accuracy'):", "the function that makes the plot"),
                ("python_scripts/nn_evaluate.py", 238, 238, "if sorted_by == 'accuracy':", "the default sort key: only then is P formed from p"),
                ("python_scripts/nn_evaluate.py", 275, 275, "def write_occupancies(records, values, output_pdb):", "the next function: where the one that makes the plot ends"),
                ("python_scripts/nn_evaluate.py", 287, 288, "def evaluate_waters(protein_pdb, water_pdb, output_pdb=None, model_path=DEFAULT_MODEL, ⏎ n=10, plot=False, sort_key='accuracy'):",
                 "the function the pipeline calls: plot is off unless asked for"),
                ("python_scripts/nn_evaluate.py", 316, 316, "if plot:", "the plot is made only under this line"),
                ("python_scripts/nn_evaluate.py", 322, 322, "return output_pdb, accuracy_values", "the end of the function the pipeline calls")]
C_MAIN, C_PLOT_DEF, C_SORT, C_NEXT_DEF, C_EVAL_DEF, C_IF_PLOT, C_RETURN = range(7)
EVAL_FILE, PRUNE_FILE = "python_scripts/nn_evaluate.py", "python_scripts/nn_prune_clashes.py"
ACT_PLOT = (229, 234, 236, 240, 248, 250, 252, 264, 320)   # first lines of the quoted rows of nn_evaluate.py that act only with the plot option of evaluate_waters
ACT_RUN = (310, 311, 313)                                  # those that act in every call of evaluate_waters, so in a run of the pipeline as main.py starts it
ACT_NAMES = ("plot_water_data", "gaussian", "evaluate_waters")   # the functions whose calls are searched in the pipeline's Python files
# which versions are which: the line of the group's repository that names the TensorFlow it asks for, and the model stored with the pipeline
VERSION_ROWS = [("pixi.toml", 11, 11, 'tensorflow = ">=2.6.2,<3"', "the TensorFlow version the repository asks for")]
MODEL_FILE = "python_scripts/train_data_CAVs-beyond3.5L/Training_CAVs-beyond3.5L_b0.7_Adam_32_1000_adapt_restart_acc94.h5"
MIRROR_SUM, MIRROR_WEIGHT = 1e-5, 1.0   # "mirror images" for a stored last layer: every sum of a pair of weights below the first, beside a weight above the second
TRAIN_SET = "v2"                         # <work>/v2/<held-out>/: the training sets of the stored networks (ci_only.py build)
CUTS = (2000, 2300, 2800, 3100)          # other numbers of waters to cut 7R44's lists to (the yardstick cuts to CO.N_REF)
ONE_WATER = (("halved, run 2", -1), ("run 1, refit seeds 5-9", +1))   # the two one-water changes shown as rows; all fourteen are counted
ONLY = ("not_identical", "none_within")  # two definitions of a water that only one of two lists has
SEP = " ⏎ "  # between the lines of a place that spans several lines
TOY = {"n": 20000, "sd_x": 2.0, "hidden": 8, "epochs": 40, "lr": 1e-3, "batch": 32, "seeds": [1029, 1030]}
HEADS = {"1": "softmax of two outputs, binary cross-entropy (the project's train.build; the group's train_model.py)",
         "2": "softmax of two outputs, categorical cross-entropy", "3": "one sigmoid output, binary cross-entropy"}
BANDS = {"slope ratio of head 1 to head 3": (1.9, 2.1), "best factor of head 1": (0.45, 0.55), "best factor of heads 2 and 3": (0.9, 1.1), "Keras's loss against the two-sigmoid loss": 1e-4}
# ---- added after the second review (T-24, 2026-12-24): Keras 2.10.0, the version that saved the group's stored model, read and run by calibration_keras2.py
K2_FILE, K2_SCRIPT = "keras2.json", "calibration_keras2.py"   # the record of that version in the output folder, and the script that writes it (with an interpreter that has that version)
OWN_SCRIPTS = ("water_ab/scripts/calibration.py", "water_ab/scripts/" + K2_SCRIPT)   # the two scripts of this page
T24 = "T-24, 2026-12-24"                  # how the page marks what this round added
# the sentences on the independent review of the T-24 round (set after that review, in the fix round that followed it)
T24_REVIEWED = ("An independent review of that round was made by the reader who had first read and run Keras 2.10.0 on its own. It counted the new numbers again with code of its own and found none wrong, "
                "and it reproduced the step of `run_all.sh`. It found broken copies that the check passed (numbers of the record changed at the digits printed, a second run that differed, a quoted line "
                "moved to a second line with the same text, a renamed file) and sentences that said more than the numbers show (which ways of writing the softmax keep the raw outputs; a clipped "
                "cross-entropy called the cross-entropy of p; the sizes of the test network). These were fixed in one further round on the same day, which has not been reviewed.")
K2_HEADS = ("1", "2")                     # the pairings trained under Keras 2.10.0: the first pairing and the same layer with the matching loss
K2_BANDS = {"slope ratio of head 1 to head 2": (1.9, 2.1)}   # that version has no row of head 3; the other bands are those of BANDS
K2_APART = 0.05                           # how far Keras 2's own loss has to lie from the losses of the other kind
# Keras 2's own loss (float32) against the loss by hand (float64): how many spacings of float32 at the value it may lie away. For a loss that Keras works out from the raw
# outputs, and for one it works out from probabilities (its clip and its constant come in): each is the smallest whole number of spacings that is at least K2_MARGIN
# times the largest difference in the committed record (the line of the sentence k2_spacings tests that and prints the two largest differences)
K2_SPACINGS, K2_MARGIN = {"raw": 2, "probabilities": 4}, 1.9
K2_OUT = 1e-6                             # the output of a network trained on the made-up data against the sigmoid of its log-odds (a number of the record that only Keras 2 can make)
# the six ways of writing the last layer that calibration_keras2.py runs, typed a second time: (as it is written, the softmax is a layer of its own, Keras's own softmax
# activation function made the output). The third value is what decides which loss Keras 2 computes; the check holds the record's own answers to these
K2_WAYS = (('Dense(2, activation="softmax")', False, True), ("Dense(2, activation=keras.activations.softmax)", False, True), ('Dense(2), Activation("softmax")', True, True),
           ("Dense(2), Softmax()", True, False), ("Dense(2, activation=tf.nn.softmax)", False, False), ("Dense(2), Activation(tf.nn.softmax)", True, False))
K2_BATCH = 32                             # the batch size of the project's own training (train.py), for the step counts of its networks
# the cases of the test of saved names, as calibration_keras2.py names them, each with whether the optimizer's record was restored from a file before the file was saved
K2_SAVED = (("built, trained for one batch and saved", False), ("that file loaded and saved again", True), ("loaded, trained for one batch and saved", True),
            ("loaded without its training record, compiled afresh, trained for one batch and saved", False))
K2_HAND, K2_PREDICT = 1e-9, 1e-5          # a number by hand against the same number worked out again from the stored weights; predict against the softmax of the raw outputs
K2_WHEEL_SHA256 = "26a6e2c2522e7468ddea22710a99b3290493768fc08a39e75d1173a0e3452fdf"   # the wheel's digest in PyPI's record of the release, typed a second time (calibration_keras2.py has it too)
K2_EPS = 1e-7                             # Keras's constant in its formulas for a loss worked out from probabilities
# ---- added after the third review (T-26, 2026-12-25): the mirror-image test. calibration_keras2.py --mirror trains fresh networks under Keras 2.10.0 and writes MR_FILE, which run
#      reads from the output folder. The rule that judges them was committed before any run of the test (MR_COMMIT); mr_passes, mr_verdict, mr_s4 and mr_sentence are that rule
MR_FILE = "mirror.json"
T26 = "T-26, 2026-12-25"                  # how the page marks what this round added
# what the page says of an independent review of the T-26 round, from this one constant (set anew after the fourth review, which was that review)
T26_REVIEWED = ("The round of T-26 was reviewed independently (the fourth review). That review found no wrong number and gave whole runs of the record again with a script of its own. "
                "It found that the page's sentence was taken to mean more than the test separates, sentences that covered one side only, and edits that the check let pass. "
                "One further round put these right; it is listed below and has not been reviewed.")
# how long the 21 runs of --mirror full took on the four cores of the machine that made the record: 2,027 s for the run that made the record, and about 940 s when the check
# trained them again (its lines with that second run took 1,042 s, the whole check with its broken copies 1,361 s). The times differed from run to run; why was not looked into
MR_FULL_TIME = "34 minutes for the run that made the record and about 16 minutes when the check trained them again"
T26F = "added after the fourth review"
T26F_UP = "is printed rounded up since the fourth review"          # the mark of a number that the round after the fourth review rounds up
T26F_WORDED = "worded for this outcome after the fourth review"    # the mark of a wording that that round gave to an outcome other than this run's
T26F_REWORDED = "Reworded after the fourth review"                 # the mark of sentences of an earlier paragraph that that round reworded    # how the page marks what the round after that review added or reworded, with T26 behind it
MR_COMMIT = "bdc73fe"                     # the commit that fixed the rule, in BRIEF, before any run of the test
MR_QUOTES = ("S1,", "S2,", "S3,", "S4,", "The sentence the page may print:")   # the items of that brief that are the rule; the page quotes them word for word
MR_TESTS = (("S1", "A", "steps with the rate held"), ("S2", "B", "steps with the rate lowered to the stored one"), ("S3", "C", "the lowered rate at few steps"))   # as the brief names them
MR_CARRY = ("S4", "M", "the matching loss")   # a carry-over from the made-up data, not a test
MR_WORDS = ("yes", "no", "mixed")         # what S1, S2 and S3 can be
MR_PASS = ("passes", "does not pass")     # a last layer against the bound
MR_HOLDS = ("holds", "does not hold")     # S4
MR_ONLY = "the pilot below is the only run made so far"   # the words of the committed brief on the runs made before the rule was fixed
MR_FAR = 0.001                            # S4: no pair sum of the arm of the matching loss further than this from its start, at any reading
MR_SENTENCES = {"steps": "explained by training steps under this pairing",   # the four sentences of the committed item 'The sentence the page may print', by a name of this script
                "low": "explained by training steps with the rate lowered at the end, not by steps at the held rate",
                "few": "the lowered rate does it without many steps", "not": "not explained by steps or by the rate"}
# the plan of the runs, typed a second time (calibration_keras2.py has it as MIRROR): run and the check hold the record's settings against this copy
_mr_long = [0, 1, 3, 10, 30, 100, 300, 1000, 1277, 1280, 1287, 1307, 1377, 1577, 2000, 2554]
MR_PLAN = {"sources": ["6YJ4", "7O71", "7R44", "7ZMB"], "keep_seed": 20261225, "ratio": 0.7, "no_spread_below": 1e-8,
           "inputs": 70, "hidden": 4, "batch": 32, "rate": 0.0005, "rate_low": 0.00001, "seeds": [1029, 1030, 1031],
           "steps_per_execution": 334, "threads": {"intra_op": 1, "inter_op": 1}, "op_determinism": True,
           "arms": {"A": {"loss": "binary_crossentropy", "epochs": 2554, "low_after": None, "readings": _mr_long},
                    "B": {"loss": "binary_crossentropy", "epochs": 2554, "low_after": 1277, "readings": _mr_long},
                    "C": {"loss": "binary_crossentropy", "epochs": 90, "low_after": 45, "readings": [0, 1, 3, 10, 30, 45, 48, 55, 75, 90]},
                    "M": {"loss": "categorical_crossentropy", "epochs": 2554, "low_after": None, "readings": _mr_long}},
           "pilot": {"seed": 999, "epochs": 30, "readings": [0, 1, 3, 10, 30],
                     "runs": [["binary_crossentropy", "unscaled"], ["binary_crossentropy", "scaled"], ["categorical_crossentropy", "scaled"]]},
           "short": {"whole": ["C"], "epochs": 30}}
# added after the fourth review (T-26): the two arms beside the plan, typed a second time (calibration_keras2.py has them as MIRROR_EXTRA). They are no part of the rule
MR_EXTRA = {"L": {"loss": "binary_crossentropy", "inputs": "scaled", "epochs": 2554, "low_after": 0, "readings": _mr_long},
            "U": {"loss": "binary_crossentropy", "inputs": "unscaled", "epochs": 2554, "low_after": None, "readings": _mr_long}}
# the runs of the record: those of the plan with its pilot, as the round after the third review made them, and with the two arms beside the plan
MR_RUNS_PLAN = len(MR_PLAN["arms"]) * len(MR_PLAN["seeds"]) + len(MR_PLAN["pilot"]["runs"])
MR_RUNS_ALL = MR_RUNS_PLAN + len(MR_EXTRA) * len(MR_PLAN["seeds"])
# the counts of the committed design: the rows of the four arrays, the rows kept, the steps of an epoch
MR_COUNTS = {"rows": 254510, "inputs": 70, "water_rows": 4389, "empty_rows": 250121, "empty_rows_kept": 6270, "kept_rows": 10659, "steps_per_epoch": 334}
MR_ACTIVE_FEW, MR_ACTIVE_ALL = 0.01, 0.30   # the pilot in words: a hidden unit 'hardly ever active' is active on under the first share of the rows; 'stays active' is on at least the second


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


# ----------------------------------------------------------------------------- the calibration measures (run's own; the check has others)
def sg(m):
    return 1.0 / (1.0 + np.exp(-m))


def logit(p):
    p = np.clip(p, 1e-15, 1 - 1e-15)
    return np.log(p) - np.log1p(-p)


def ce(y, m):
    """cross-entropy of sigmoid(m) against the labels y, from the log-odds m: the mean of -log(probability given to what was seen)"""
    return float(np.mean(np.logaddexp(0, m) - y * m))


def best_factor(y, m):
    """the factor t that makes the cross-entropy of sigmoid(t x log-odds) smallest"""
    return float(minimize_scalar(lambda t: ce(y, t * m), bounds=T_BOUNDS, method="bounded", options={"xatol": 1e-6}).x)


def brier(y, m):
    return float(np.mean((sg(m) - y) ** 2))


def ece(y, p, bins=BINS):
    """expected calibration error: over equal bins of p, the share of points in the bin times |mean p - share of waters|"""
    b = np.minimum((p * bins).astype(int), bins - 1)
    return float(sum((b == k).mean() * abs(p[b == k].mean() - y[b == k].mean()) for k in range(bins) if (b == k).any()))


def measures(y, m):
    """m = log-odds of the probability judged, as it is and halved"""
    return {"n": int(len(y)), "share": float(y.mean()), "ce": ce(y, m), "ce_half": ce(y, m / 2), "t": best_factor(y, m),
            "brier": brier(y, m), "brier_half": brier(y, m / 2), "ece": ece(y, sg(m)), "ece_half": ece(y, sg(m / 2))}


def spread(v):
    return [float(np.mean(v)), float(np.min(v)), float(np.max(v))]


# ----------------------------------------------------------------------------- toy: made-up data with a known answer
def keras_lines(backend):
    """where the installed Keras keeps the raw input of a softmax and where binary cross-entropy picks it up: found by reading the
    installed package (no file below the two folders and no line number is written in this script). Rows of file, line, function, text"""
    root = os.path.dirname(importlib.util.find_spec("keras").origin)
    want = [("src/activations", "softmax", r"_keras_logits\s*=", "the softmax activation stores its raw input on its output"),
            (f"src/backend/{backend}", "softmax", r"_keras_logits\s*=", "the backend's softmax does the same"),
            (f"src/backend/{backend}", "_get_logits", r"=\s*output\._keras_logits", "a loss that asks for the raw input gets it back"),
            (f"src/backend/{backend}", "binary_crossentropy", r"_get_logits\(", "binary cross-entropy asks for the raw input"),
            (f"src/backend/{backend}", "binary_crossentropy", r"sigmoid_cross_entropy_with_logits\(", "and puts each raw output through a sigmoid of its own")]
    parsed, rows = {}, []
    for sub, fn, pat, what in want:
        hit = None
        for folder, _, files in sorted(os.walk(os.path.join(root, sub))):
            for f in sorted(x for x in files if x.endswith(".py")):
                path = os.path.join(folder, f)
                if path not in parsed:
                    src = open(path).read()
                    parsed[path] = (src.split("\n"), [n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef)])
                lines, defs = parsed[path]
                for node in defs:
                    k = next((k for k in range(node.lineno, node.end_lineno + 1) if re.search(pat, lines[k - 1])), None) if node.name == fn else None
                    if k and hit is None:
                        hit = {"what": what, "file": "keras/" + os.path.relpath(path, root), "function": fn, "line": k, "text": lines[k - 1].strip()}
        rows.append(hit or {"what": what, "file": None, "function": fn, "line": None, "text": None})
    return rows


def toy_data(seed):
    n = TOY["n"]
    rng = np.random.default_rng([seed, 1])
    x = rng.normal(0.0, TOY["sd_x"], 2 * n)
    y = (rng.random(2 * n) < sg(x)).astype(np.float32)
    return x[:n, None].astype(np.float32), y[:n], x[n:, None].astype(np.float32), y[n:]


def cmd_toy(a):
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    import tensorflow as tf
    import keras
    from keras import layers
    from train import build as project_build  # the project's own output layer and loss, as trained
    tf.config.threading.set_intra_op_parallelism_threads(2)
    tf.config.threading.set_inter_op_parallelism_threads(1)
    t0 = time.time()
    H, LR = TOY["hidden"], TOY["lr"]

    def other(units, act, loss):
        m = keras.Sequential([keras.Input((1,)), layers.Dense(H, activation="relu", kernel_initializer="he_normal", bias_initializer="zeros"), layers.Dense(units, activation=act)])
        m.compile(optimizer=keras.optimizers.Adam(learning_rate=LR), loss=loss, steps_per_execution=16)
        return m

    def raw(model, x):
        """the raw outputs of the last layer, from the weights (float64)"""
        W = [l.get_weights() for l in model.layers]
        h = x.astype(np.float64)
        for w, b in W[:-1]:
            h = np.maximum(h @ w + b, 0)
        return h @ W[-1][0] + W[-1][1]

    two = lambda y: np.stack([y == 1, y == 0], 1).astype(np.float32)  # noqa: E731  column 0 = y, as train.py ([1, 0] = water)
    rows, fresh = [], {}
    for seed in TOY["seeds"]:
        xtr, ytr, xte, yte = toy_data(seed)
        x64, y64 = xte[:, 0].astype(np.float64), yte.astype(np.float64)
        ce_true = ce(y64, x64)
        fresh[str(seed)] = {"n": int(len(yte)), "share": float(yte.mean()), "ce_true": ce_true}
        for head in HEADS:
            keras.utils.set_random_seed(seed)
            t1 = time.time()
            if head == "1":
                model, Ytr, Yte = project_build(1, [H], lr=LR), two(ytr), two(yte)
            elif head == "2":
                model, Ytr, Yte = other(2, "softmax", "categorical_crossentropy"), two(ytr), two(yte)
            else:
                model, Ytr, Yte = other(1, "sigmoid", "binary_crossentropy"), ytr[:, None], yte[:, None]
            cfg = model.layers[-1].get_config()
            w0 = [v.astype(np.float64) for v in model.layers[-1].get_weights()]   # the last layer before training (reading it draws no random number)
            model.fit(xtr, Ytr, epochs=TOY["epochs"], batch_size=TOY["batch"], shuffle=True, verbose=0)
            w1 = [v.astype(np.float64) for v in model.layers[-1].get_weights()]
            z = raw(model, xte)
            out = model.predict(xte, batch_size=4096, verbose=0).astype(np.float64)
            m = z[:, 0] - z[:, 1] if z.shape[1] == 2 else z[:, 0]  # log-odds of the output p (column 0 of the softmax, or the sigmoid)
            slope, icpt = np.polyfit(x64, m, 1)
            r = {"seed": seed, "head": head, "last_layer": f"Dense({cfg['units']}, activation=\"{cfg['activation']}\")", "loss": str(model.loss),
                 "slope": float(slope), "intercept": float(icpt), "ce_output": ce(y64, m), "ce_halved": ce(y64, m / 2), "ce_true": ce_true, "t": best_factor(y64, m),
                 "keras_loss": float(model.evaluate(xte, Yte, batch_size=4096, verbose=0)), "max_abs_output_minus_sigmoid_of_log_odds": float(np.abs(sg(m) - out[:, 0]).max())}
            if z.shape[1] == 2:
                s, d = z[:, 0] + z[:, 1], z[:, 0] - z[:, 1]
                r["two_sigmoid_ce"] = 0.5 * (ce(y64, z[:, 0]) + ce(1 - y64, z[:, 1]))  # binary cross-entropy of each raw output through its own sigmoid, mean of the two
                r["mirror"] = {"corr": float(np.corrcoef(z[:, 0], z[:, 1])[0, 1]), "sum_mean": float(s.mean()), "sum_sd": float(s.std()), "sum_max_abs": float(np.abs(s).max()),
                               "diff_sd": float(d.std()), "slope_z0": float(np.polyfit(x64, z[:, 0], 1)[0]), "slope_z1": float(np.polyfit(x64, z[:, 1], 1)[0])}
                # the last layer's weights (not its outputs): the sum of each pair of weights that leave one hidden unit, and of the two biases, before and after training
                side = lambda w: {"weight_sum_max_abs": float(np.abs(w[0].sum(1)).max()), "bias_sum_abs": float(abs(w[1].sum())), "weight_max_abs": float(np.abs(w[0]).max())}  # noqa: E731
                r["pairs"] = {"start": side(w0), "end": side(w1), "weight_sum_change_max_abs": float(np.abs(w1[0].sum(1) - w0[0].sum(1)).max()), "bias_sum_change_abs": float(abs(w1[1].sum() - w0[1].sum()))}
            rows.append(r)
            print(f"seed {seed} head {head} ({time.time() - t1:.0f} s): slope {r['slope']:.4f}  cross-entropy output {r['ce_output']:.4f} halved {r['ce_halved']:.4f} true {ce_true:.4f}  "
                  f"best factor {r['t']:.4f}  Keras's loss {r['keras_loss']:.4f}" + (f"  two-sigmoid loss {r['two_sigmoid_ce']:.4f}  corr of the raw outputs {r['mirror']['corr']:+.4f}  "
                                                                                     f"largest sum of a pair of last-layer weights {r['pairs']['start']['weight_sum_max_abs']:.4f} at the start, "
                                                                                     f"{r['pairs']['end']['weight_sum_max_abs']:.4f} at the end (largest change {r['pairs']['weight_sum_change_max_abs']:.1e})" if "mirror" in r else ""), flush=True)
    # no wall-clock time is stored: toy.json, and calibration.json which holds it, are the same bytes from one run to the next
    J = {"keras": keras.__version__, "tensorflow": tf.__version__, "backend": keras.config.backend(), "settings": TOY, "heads": HEADS, "fresh": fresh, "rows": rows,
         "keras_lines": keras_lines(keras.config.backend())}
    for k in J["keras_lines"]:
        print(f"{k['file']}:{k['line']} in {k['function']}: {k['text']}   ({k['what']})")
    bad = toy_bands(J)
    print("bands: " + ("all met" if not bad else "; ".join(bad)))
    os.makedirs(a.out, exist_ok=True)
    json.dump(J, open(os.path.join(a.out, "toy.json"), "w"), indent=1)
    print("wrote", os.path.join(a.out, "toy.json"), f"({time.time() - t0:.0f} s)")


def toy_bands(T):
    """what of toy.json lies outside the stated bands ([] = nothing)"""
    bad = []
    by = {(r["seed"], r["head"]): r for r in T["rows"]}
    for seed in T["settings"]["seeds"]:
        lo, hi = BANDS["slope ratio of head 1 to head 3"]
        q = by[(seed, "1")]["slope"] / by[(seed, "3")]["slope"]
        bad += [f"seed {seed}: slope of head 1 over head 3 is {q:.4f}, not in {lo} to {hi}"] if not lo <= q <= hi else []
        lo, hi = BANDS["best factor of head 1"]
        bad += [f"seed {seed}: best factor of head 1 is {by[(seed, '1')]['t']:.4f}, not in {lo} to {hi}"] if not lo <= by[(seed, "1")]["t"] <= hi else []
        lo, hi = BANDS["best factor of heads 2 and 3"]
        bad += [f"seed {seed}: best factor of head {h} is {by[(seed, h)]['t']:.4f}, not in {lo} to {hi}" for h in ("2", "3") if not lo <= by[(seed, h)]["t"] <= hi]
        d = abs(by[(seed, "1")]["keras_loss"] - by[(seed, "1")]["two_sigmoid_ce"])
        bad += [f"seed {seed}: Keras's loss of head 1 differs from the two-sigmoid loss by {d:.1e}"] if not d <= BANDS["Keras's loss against the two-sigmoid loss"] else []
    return bad


# ----------------------------------------------------------------------------- keras2: the record of Keras 2.10.0 (written by calibration_keras2.py, read here)
def data_sha(*arrays):
    """one sha256 over the bytes of the arrays, in their order (float32, C order): calibration_keras2.py stores this of its made-up points"""
    h = hashlib.sha256()
    for v in arrays:
        h.update(np.ascontiguousarray(v, dtype=np.float32).tobytes())
    return h.hexdigest()


def keras2_record(out):
    """keras2.json as it is on disk: what calibration_keras2.py recorded under Keras 2.10.0. None if the folder does not hold it"""
    path = os.path.join(out, K2_FILE)
    return json.load(open(path)) if os.path.isfile(path) else None


def keras2_part(a):
    """the one key of calibration.json that holds the record of Keras 2.10.0: the record as it is, and the checksum of the made-up points from this script's own
    generator, which has to be the checksum the record stores (the networks of both versions were then trained on the same points). None without the record"""
    T2 = keras2_record(a.out)
    if T2 is None:
        return None
    mine = {str(s): data_sha(*toy_data(s)) for s in TOY["seeds"]}
    if mine != T2["toy"]["data_sha256"]:
        raise SystemExit(f"STOP: the made-up points of {K2_FILE} are not the points of this script's generator: {T2['toy']['data_sha256']} against {mine}")
    return {"record": T2, "data_sha256": mine, "own_steps": own_steps(a)}


def own_steps(a):
    """the step count that each of the project's 75 networks records in its own file (the first of the optimizer's variables in model.weights.h5, read with h5py),
    beside the stored model's: the lowest and the highest, and in how many it is the number of epochs of the network's training record times the batches of an epoch"""
    import h5py
    steps, fits = [], 0
    for pid in CI_IDS:
        for seeds in RUN_SEEDS.values():
            for seed in seeds:
                base = os.path.join(a.runs, pid, f"B_h4_s{seed}")
                with zipfile.ZipFile(base + ".keras") as z, h5py.File(io.BytesIO(z.read("model.weights.h5")), "r") as h:
                    steps.append(int(h["optimizer"]["vars"]["0"][()]))
                rec = np.load(base + ".npz")
                fits += steps[-1] == len(rec["loss"]) * math.ceil(int(rec["n_train"]) / K2_BATCH)
    return {"networks": len(steps), "lowest": min(steps), "highest": max(steps), "batch": K2_BATCH, "epochs_times_batches": int(fits),
            "network_files_in_the_runs_folder": sum(f.endswith(".keras") for _, _, fs in os.walk(a.runs) for f in fs)}


# ----------------------------------------------------------------------------- mirror: the mirror-image test (added after the third review, T-26; written by calibration_keras2.py --mirror)
MR_UNREADABLE = (ValueError, KeyError, TypeError, IndexError, AttributeError)   # what a file that is no record of the test raises when it is read as one (a cut-off file: ValueError)


def mirror_record(out):
    """mirror.json as it is on disk: every reading of the fresh networks that calibration_keras2.py --mirror trained under Keras 2.10.0. None if the folder does not hold it"""
    path = os.path.join(out, MR_FILE)
    return json.load(open(path)) if os.path.isfile(path) else None


def mr_committed():
    """the items of the brief that are the rule, as they were committed before any run of the test (git show MR_COMMIT:BRIEF), in the order of MR_QUOTES. None if they cannot be read"""
    top = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
    r = subprocess.run(["git", "-C", top or HERE, "show", f"{MR_COMMIT}:{BRIEF}"], capture_output=True, text=True)
    if r.returncode:
        return None
    items = [ln.strip()[2:] for ln in r.stdout.split("\n") if ln.strip().startswith("- ")]
    got = [[x for x in items if x.startswith(q)] for q in MR_QUOTES]
    return [g[0] for g in got] if all(len(g) == 1 for g in got) else None


MR_BRIEF_PILOT = r"Pilot \(seed (\d+),.* with scaled inputs all four stay active on (\d+)% to (\d+)% of rows; .* under the matching loss it stays at ([0-9.]+) \(moved by ([0-9.]+)\)\.$"


def mr_brief_pilot():
    """the figures that the committed brief gives for the pilot that was run before the commit (added after the fourth review, T-26): its seed, the lowest and the highest share of rows
    on which a hidden unit was active with scaled inputs (percent), and how far a pair sum moved under the matching loss. None if the brief's item does not read so"""
    top = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
    r = subprocess.run(["git", "-C", top or HERE, "show", f"{MR_COMMIT}:{BRIEF}"], capture_output=True, text=True)
    items = [ln.strip()[2:] for ln in r.stdout.split("\n") if ln.strip().startswith("- Pilot (seed")] if r.returncode == 0 else []
    m = re.match(MR_BRIEF_PILOT, items[0]) if len(items) == 1 else None
    return {"seed": int(m.group(1)), "active_percent": [int(m.group(2)), int(m.group(3))], "stays_at": float(m.group(4)), "moved": float(m.group(5))} if m else None


def mr_passes(kernel, bias):
    """the bound of the stored model's test on a last layer (the mirror part of c_model): no sum of a pair of weights, nor the sum of the two biases, above MIRROR_SUM, beside a largest
    weight of at least MIRROR_WEIGHT. The sums are taken as c_model takes them: in plain floats, from the float32 values"""
    sums = [abs(w[0] + w[1]) for w in kernel] + [abs(bias[0] + bias[1])]
    return bool(max(sums) <= MIRROR_SUM and max(abs(v) for w in kernel for v in w) >= MIRROR_WEIGHT)


def mr_verdict(passing, seeds):
    """S1, S2 and S3 of the committed rule: yes if the arm passes in all of its seeds, no if in none, mixed otherwise"""
    return MR_WORDS[0] if passing == seeds else MR_WORDS[1] if passing == 0 else MR_WORDS[2]


def mr_s4(passing, furthest):
    """S4 of the committed rule: the arm of the matching loss passes in none of its seeds, and no pair sum is further than MR_FAR from its start at any reading"""
    return bool(passing == 0 and furthest <= MR_FAR)


def mr_sentence(s1, s2, s3):
    """'The sentence the page may print' of the committed rule: the names (in MR_SENTENCES) of what the three verdicts allow; () = the counts are printed and no reason is named.
    The rule says what the page may print. The item says that the sentence on the lowered rate 'is added if S3 is yes, and then steps are not named as the reason': it takes the place of
    a sentence that names steps. Where S3 is yes and neither sentence on steps applies (S1 and S2 both no, or a mixed verdict), the item can be read in more than one way, and nothing is
    allowed here: the counts are printed and no reason is named"""
    yes, no = MR_WORDS[0], MR_WORDS[1]
    base = "steps" if s1 == yes else "low" if (s1, s2) == (no, yes) else "not" if (s1, s2) == (no, no) else None
    if s3 == yes:
        return ("few",) if base in ("steps", "low") else ()   # 'and then steps are not named as the reason'
    return (base,) if base else ()


def mr_pair_sums(kernel):
    return [w[0] + w[1] for w in kernel]


def mr_layer(kernel, bias):
    """the figures of one last layer: the pair with the largest size of its sum, that size, the same in float32 spacings of the pair's larger weight, the size of the sum of the two
    biases, the largest weight, and whether the layer passes the bound (and whether it does with the sums formed in float32 arithmetic)"""
    sums = [abs(v) for v in mr_pair_sums(kernel)]
    i = sums.index(max(sums))
    big = max(abs(v) for w in kernel for v in w)
    f32 = lambda x, y: abs(float(np.float32(x) + np.float32(y)))  # noqa: E731
    return {"pair": i, "pair_sum_max_abs": sums[i], "pair_sum_in_spacings": sums[i] / float(np.spacing(np.float32(max(abs(kernel[i][0]), abs(kernel[i][1]))))),
            "bias_sum_abs": abs(bias[0] + bias[1]), "weight_max_abs": big, "passes": mr_passes(kernel, bias),
            "passes_in_float32": bool(max([f32(*w) for w in kernel] + [f32(*bias)]) <= MIRROR_SUM and big >= MIRROR_WEIGHT)}


def mr_from(flags):
    """the place of the first entry from which on every entry holds; None if the last one does not"""
    k = len(flags)
    while k > 0 and flags[k - 1]:
        k -= 1
    return k if k < len(flags) else None


def mirror_beside(R):
    """what stands beside the rule's outcome (added after the fourth review, T-26), from the stored weights of every reading. No number here enters S1 to S4 or the rule's sentence.
    counts: for each arm, of the plan and beside it, the seeds that pass the bound at each reading. A: the reading from which on all seeds of arm A pass (None if not all pass at
    the last), the first reading at which one passes, the reading before it, the readings from that first one up to where all pass, and for each seed the reading from which on it
    passes. B: the seeds that pass at the last reading before its rate is lowered, and at the end; how many came to pass after it, and how many stopped passing. C: the largest pair sum of each seed at the reading where its rate is lowered and
    at the end. L, U: the seeds that pass at the last reading; for each seed of arm U the hidden unit of its largest pair, the rows it is active on at the end, from which reading
    on it is active on no row, and from which reading on its pair sum is the one of the last reading. pilot_unscaled: at the last two readings of the pilot with unscaled inputs,
    the rows and the pair sum of each hidden unit that is hardly ever active at the end"""
    plan, kept = R["settings"], R["data"]["kept_rows"]
    every = R["runs"] + R["extra"]["runs"]
    of = lambda arm: [r for r in every if r["arm"] == arm]  # noqa: E731
    arms = list(plan["arms"]) + list(R["extra"]["settings"])
    flags = {arm: [[mr_passes(x["kernel"], x["bias"]) for x in r["readings"]] for r in of(arm)] for arm in arms}
    counts = {arm: [{"epoch": x["epoch"], "steps": x["steps"], "pass": sum(1 for f in flags[arm] if f[k])} for k, x in enumerate(of(arm)[0]["readings"])] for arm in arms}
    seeds = len(plan["seeds"])
    since = lambda arm: [{"seed": r["seed"], **{key: (None if mr_from(f) is None else counts[arm][mr_from(f)][key]) for key in ("epoch", "steps")}} for r, f in zip(of(arm), flags[arm])]  # noqa: E731
    big = lambda x: max(abs(v) for v in mr_pair_sums(x["kernel"]))  # noqa: E731
    cA = counts["A"]
    any_ = next((k for k, c in enumerate(cA) if c["pass"] > 0), None)
    all_ = mr_from([c["pass"] == seeds for c in cA])
    A = {"pass_last": cA[-1]["pass"], "all_from": None if all_ is None else cA[all_], "first_any": None if any_ is None else cA[any_], "last_none": cA[any_ - 1] if any_ else None,
         "partial": [] if any_ is None else cA[any_:len(cA) if all_ is None else all_], "first_by_seed": since("A")}
    kb = next(k for k, c in enumerate(counts["B"]) if c["epoch"] == plan["arms"]["B"]["low_after"])
    then, now = [f[kb] for f in flags["B"]], [f[-1] for f in flags["B"]]
    B = {"low_after": counts["B"][kb], "pass_before": counts["B"][kb]["pass"], "pass_last": counts["B"][-1]["pass"], "came": sum(1 for x, y in zip(then, now) if y and not x),
         "went": sum(1 for x, y in zip(then, now) if x and not y), "first_by_seed": since("B")}
    kc = next(k for k, c in enumerate(counts["C"]) if c["epoch"] == plan["arms"]["C"]["low_after"])
    C = {"low_after": counts["C"][kc], "last": counts["C"][-1], "by_seed": [{"seed": r["seed"], "at_switch": big(r["readings"][kc]), "at_end": big(r["readings"][-1])} for r in of("C")]}
    C["fell"] = sum(1 for x in C["by_seed"] if x["at_end"] < x["at_switch"])

    def unit(r):
        sums = [[v for v in mr_pair_sums(x["kernel"])] for x in r["readings"]]
        i = [abs(v) for v in sums[-1]].index(max(abs(v) for v in sums[-1]))
        rows = [x["active_rows"][i] for x in r["readings"]]
        place = lambda k: None if k is None else {key: counts["U"][k][key] for key in ("epoch", "steps")}  # noqa: E731
        return {"seed": r["seed"], "unit": i, "rows_last": rows[-1], "no_row_from": place(mr_from([v == 0 for v in rows])), "sum_same_from": place(mr_from([v[i] == sums[-1][i] for v in sums]))}

    pu = next(r for r in R["pilot"] if (r["loss"], r["inputs"]) == ("binary_crossentropy", "unscaled"))
    mid, end = pu["readings"][-2], pu["readings"][-1]
    return {"seeds": seeds, "counts": counts, "A": A, "B": B, "C": C,
            "L": {"pass": counts["L"][-1]["pass"], "last": counts["L"][-1], "rate": of("L")[0]["readings"][-1]["rate"]},
            "U": {"pass": counts["U"][-1]["pass"], "last": counts["U"][-1], "by_seed": [unit(r) for r in of("U")]},
            "pilot_unscaled": {"epochs": [mid["epoch"], end["epoch"]],
                               "units": [{"unit": k, "rows": [mid["active_rows"][k], end["active_rows"][k]], "pair_sums": [mr_pair_sums(mid["kernel"])[k], mr_pair_sums(end["kernel"])[k]]}
                                         for k, v in enumerate(end["active_rows"]) if v < MR_ACTIVE_FEW * kept]}}


def mirror_rule(R, sm):
    """what the rule makes of a record. For each run: the largest size of a pair sum at every reading; the figures of its last layer at the last reading (mr_layer) with the share of rows
    on which the hidden unit of the largest pair is active; and the furthest any pair sum is from its start at any reading. The pilot's runs in the same way, and what the page says of
    them. For each arm the number of its seeds that pass, then S1 to S4 and the sentence the rule allows. The stored model's last layer (sm; None if it was not read) by the same figures"""
    kept = R["data"]["kept_rows"]

    def one(r):
        first, last = r["readings"][0], r["readings"][-1]
        L = mr_layer(last["kernel"], last["bias"])
        return {"arm": r["arm"], "seed": r["seed"], "loss": r["loss"], "inputs": r["inputs"],
                "series": [{"epoch": x["epoch"], "steps": x["steps"], "rate": x["rate"], "pair_sum_max_abs": max(abs(v) for v in mr_pair_sums(x["kernel"])), "active_rows": x["active_rows"]}
                           for x in r["readings"]],
                "last": {"epoch": last["epoch"], "steps": last["steps"], "rate": last["rate"], **L, "active_share_of_that_pair": last["active_rows"][L["pair"]] / kept},
                "pair_sum_furthest_from_start": max(abs(v - v0) for x in r["readings"] for v, v0 in zip(mr_pair_sums(x["kernel"]), mr_pair_sums(first["kernel"])))}

    runs, pilot = [one(r) for r in R["runs"]], [one(r) for r in R["pilot"]]
    extra = [one(r) for r in R["extra"]["runs"]]   # added after the fourth review: the arms beside the plan, by the same figures; they enter no count of the rule
    arms = {}
    for arm in dict.fromkeys(r["arm"] for r in runs):
        mine = [r["last"] for r in runs if r["arm"] == arm]
        arms[arm] = {"seeds": len(mine), "pass": sum(1 for x in mine if x["passes"]), "pass_in_float32": sum(1 for x in mine if x["passes_in_float32"])}
    rule = {name: {"arm": arm, "pass": arms[arm]["pass"], "seeds": arms[arm]["seeds"], "verdict": mr_verdict(arms[arm]["pass"], arms[arm]["seeds"])} for name, arm, _ in MR_TESTS}
    name, arm, _ = MR_CARRY
    furthest = max(r["pair_sum_furthest_from_start"] for r in runs if r["arm"] == arm)
    rule[name] = {"arm": arm, "pass": arms[arm]["pass"], "seeds": arms[arm]["seeds"], "furthest_from_start": furthest, "bound": MR_FAR, "holds": mr_s4(arms[arm]["pass"], furthest)}
    by = {(r["loss"], r["inputs"]): r for r in pilot}
    pu, ps, pm = (by[k] for k in (("binary_crossentropy", "unscaled"), ("binary_crossentropy", "scaled"), ("categorical_crossentropy", "scaled")))
    shares = lambda r: [v / kept for x in r["series"] for v in x["active_rows"]]  # noqa: E731
    ends = lambda r: [r["series"][0]["pair_sum_max_abs"], r["series"][-1]["pair_sum_max_abs"]]  # noqa: E731
    summary = {"unscaled": {"units": len(pu["series"][0]["active_rows"]), "active_rows_at_the_end": pu["series"][-1]["active_rows"],
                            "rarely_active": {str(x["epoch"]): sum(1 for v in x["active_rows"] if v < MR_ACTIVE_FEW * kept) for x in pu["series"]}},
               "scaled": {"active_share": [min(shares(ps)), max(shares(ps))], "pair_sum_max_abs": ends(ps), "steps": ps["series"][-1]["steps"]},
               "matching": {"active_share": [min(shares(pm)), max(shares(pm))], "pair_sum_max_abs": ends(pm), "furthest_from_start": pm["pair_sum_furthest_from_start"]}}
    stored = None
    if sm and sm.get("kernel"):   # the stored model's last layer as this part holds it (a copy of what the page shows in the table of the stored model), and its figures
        stored = {"kernel": sm["kernel"], "bias": sm["bias"], **mr_layer(sm["kernel"], sm["bias"])}
        stored["fresh_that_pass_at_or_below_it"] = sum(1 for r in runs if r["last"]["passes"] and r["last"]["pair_sum_max_abs"] <= stored["pair_sum_max_abs"])
    return {"runs": runs, "pilot": pilot, "pilot_summary": summary, "arms": arms, "rule": rule,
            "sentence": [MR_SENTENCES[k] for k in mr_sentence(*(rule[n]["verdict"] for n, _, _ in MR_TESTS))], "stored_model": stored,
            "extra": extra, "beside": mirror_beside(R)}


def mirror_part(a, sm):
    """the one key of calibration.json that holds the mirror-image test (added after the third review, T-26): the record as it is, what the rule makes of it, and the rule's items as they
    were committed. None without the record"""
    try:
        R = mirror_record(a.out)
        if R is None:
            return None
        full = (R.get("kind") == "full" and R.get("settings") == json.loads(json.dumps(MR_PLAN))
                and (R.get("extra") or {}).get("settings") == json.loads(json.dumps(MR_EXTRA)))   # the second: added after the fourth review
        made = mirror_rule(R, sm) if full else None
    except MR_UNREADABLE as e:
        raise SystemExit(f"STOP: {MR_FILE} cannot be read as the record that {K2_SCRIPT} --mirror writes ({type(e).__name__}: {str(e)[:120]}); the page is not written")
    if not full:
        raise SystemExit(f"STOP: {MR_FILE} is not the full record of the plan typed in this script with the two arms beside it (its kind is {R.get('kind')!r}, its parts "
                         f"{list(R)}); the page is not written")
    items = mr_committed()
    if items is None:
        raise SystemExit(f"STOP: git show {MR_COMMIT}:{BRIEF} does not give the {len(MR_QUOTES)} items of the rule to quote")
    figures = mr_brief_pilot()
    if figures is None:
        raise SystemExit(f"STOP: git show {MR_COMMIT}:{BRIEF} does not give the figures of the brief's pilot to quote")
    return {"record": R, **made, "committed": {"commit": MR_COMMIT, "items": items, "pilot": figures}}


# The sides of the wordings that stand beside the rule (added after the fourth review, T-26): one function for each, and the page words every side by them
def mr_so(a, l, u, n):
    """which conclusion the last readings allow beside the rule's sentence: a, l and u of n seeds pass in arm A, in arm L (the lowered rate from the first step) and in arm U
    (unscaled inputs). 'rate': arm A in all and arm L in none, so it is steps at the held rate that were enough, not the step count alone; 'rate_any_inputs': the same with
    arm U in all; 'count': arm L in all too; 'mixed': arm L in some; 'not_all': arm A not in all"""
    if a != n:
        return "not_all"
    return ("rate_any_inputs" if u == n else "rate") if l == 0 else "count" if l == n else "mixed"


def mr_enough_side(verdicts, passing):
    """what the test can be said to show: 'enough' if one of S1 to S3 is yes (an arm passes in all of its seeds); 'none' if no network of these arms passes; 'some' otherwise"""
    return "enough" if MR_WORDS[0] in verdicts else "none" if passing == 0 else "some"


def mr_b_side(before, came, went, n):
    """what S2 shows of steps at the lowered rate: of n seeds of arm B, `before` had passed at the last reading before the rate was lowered, `came` to pass after it and `went`
    stopped passing. 'only_not_undone': all had passed and none stopped; 'none_came': no seed came to pass at the lowered rate; 'some_came' otherwise"""
    return "only_not_undone" if before == n and went == 0 else "none_came" if came == 0 else "some_came"


def mr_range_side(highest, first_any):
    """the step counts of this project's networks against the first reading at which a seed of arm A passes (first_any: its step count, None if no seed passes at any reading):
    'below' if the highest of them is under it, 'not_below' if not, 'never' if there is no such reading"""
    return "never" if first_any is None else "below" if highest < first_any else "not_below"


def mr_enough(MR):
    """mr_enough_side for what the rule made of a record; with it, how many of the networks of S1 to S3 pass, and how many there are"""
    arms_ = [arm for _, arm, _ in MR_TESTS]
    mine = [r["last"]["passes"] for r in MR["runs"] if r["arm"] in arms_]
    return mr_enough_side([MR["rule"][n_]["verdict"] for n_, _, _ in MR_TESTS], sum(1 for v in mine if v)), sum(1 for v in mine if v), len(mine)


def mr_clause(MR):
    """what the page may say, in any of its places, of why a last layer can be as exact a mirror image as the stored one: the sentence that the rule allows for the outcome, in the rule's
    own words between quotation marks, and nothing more; where the rule allows none, that it names no reason"""
    said = [f"'{x}'" for x in MR["sentence"]]
    if not said:
        return "The rule fixed before the runs names no reason for these counts"
    return "By the rule fixed before the runs, " + (said[0] if MR["sentence"] == [MR_SENTENCES["few"]] else "a last layer that exact is " + " and ".join(said))


def k2_parts(D):
    """the record of Keras 2.10.0 as the page uses it: (the record or None, its part on the stored model or None). The stored model's part is used only if
    this run read the stored model too and the record loaded it"""
    k2 = D.get("keras2")
    R2 = k2["record"] if k2 else None
    m2 = R2.get("stored_model") if R2 and D["group"]["stored_model"] else None
    return R2, (m2 if m2 and m2.get("loaded") else None)


def k2_tol(value, kind):
    """how far Keras 2's own float32 loss may lie from the loss by hand `value`: K2_SPACINGS[kind] spacings of float32 at that value"""
    return K2_SPACINGS[kind] * float(np.spacing(np.float32(abs(value))))


def k2_spacings(keras, hand):
    """the difference of Keras's own loss from the loss by hand, in spacings of float32 at the value"""
    return abs(keras - hand) / float(np.spacing(np.float32(abs(hand))))


def k2_ways(R2):
    """the six ways of writing the last layer, each with the weights of the first network: (as written, the softmax is a layer of its own, Keras's own softmax
    function made the output, mode, Keras's own loss, the loss by hand it has to be, the loss by hand it must not be, how far it may lie from the first)"""
    F = R2["fresh"]
    sig, prob = F["by_hand"]["sigmoid_each"], F["by_hand"]["softmax_binary"]
    return [(w["written"], w["softmax_is_a_layer_of_its_own"], w["made_by_keras_softmax_function"], mode, v, sig if w["made_by_keras_softmax_function"] else prob,
             prob if w["made_by_keras_softmax_function"] else sig, k2_tol(sig, "raw") if w["made_by_keras_softmax_function"] else k2_tol(prob, "probabilities"))
            for w in F["ways"] for mode, v in w["evaluate"].items()]


def k2_cases(R2, m2):
    """every case in which the record gives Keras 2's own loss for the first pairing beside the losses by hand: (what, Keras's own loss, the loss with a sigmoid on
    each raw output, the losses worked out from p, how far Keras's own loss may lie from the first)"""
    F, out = R2["fresh"], []
    for mode, r in F["keras"].items():
        out += [(f"untrained network, {mode} mode, {call}", r[call], F["by_hand"]["sigmoid_each"], [F["by_hand"]["softmax_binary"], F["by_hand"]["cross_entropy_p"]], k2_tol(F["by_hand"]["sigmoid_each"], "raw")) for call in ("evaluate", "train_on_batch", "fit")]
    out += [(f"made-up data, seed {r['seed']}", r["keras_loss"], r["two_sigmoid_ce"], [r["ce_output"]], k2_tol(r["two_sigmoid_ce"], "raw")) for r in R2["toy"]["rows"] if r["head"] == "1"]
    if m2:
        out.append(("the stored model", m2["evaluate"], m2["by_hand"]["sigmoid_each"], [m2["by_hand"]["softmax_binary"], m2["by_hand"]["cross_entropy_p"]], k2_tol(m2["by_hand"]["sigmoid_each"], "raw")))
    return out


def k2_control(R2):
    """the control, in which the softmax is a layer of its own: (what, Keras's own loss, the loss by Keras's formula from the two softmax probabilities, the loss with a
    sigmoid on each raw output, how far Keras's own loss may lie from the first)"""
    F = R2["fresh"]
    return [(f"control, {mode} mode, {call}", r[call], F["by_hand"]["softmax_binary"], [F["by_hand"]["sigmoid_each"]], k2_tol(F["by_hand"]["softmax_binary"], "probabilities")) for mode, r in F["control"]["keras"].items()
            for call in ("evaluate", "train_on_batch", "fit")]


def k2_largest(R2, m2):
    """the largest difference of Keras 2's own float32 loss from the loss by hand in the record, in spacings of float32 at the value:
    {"raw": where the raw outputs enter the loss, "probabilities": where the two softmax probabilities do}"""
    raw = [k2_spacings(k, h) for _, k, h, _, _ in k2_cases(R2, m2)] + [k2_spacings(r["keras_loss"], r["ce_output"]) for r in R2["toy"]["rows"] if r["head"] == "2"] + \
          [k2_spacings(c[4], c[5]) for c in k2_ways(R2) if c[2]] + ([k2_spacings(m2["evaluate_categorical"], m2["by_hand"]["cross_entropy_p"])] if m2 else [])
    return {"raw": max(raw), "probabilities": max([k2_spacings(k, h) for _, k, h, _, _ in k2_control(R2)] + [k2_spacings(c[4], c[5]) for c in k2_ways(R2) if not c[2]])}


def k2_script(R2):
    """the group's present script as the record has it: ({name: row}, the stored model's part of the record or None)"""
    gs = R2.get("group_script")
    return ({r["key"]: r for r in gs["rows"]} if gs else None), gs


def round_up(x, d):
    """x rounded up to d decimals (for 'within'), and round_down() rounded down (for 'more than'): the printed bound then holds for the number itself"""
    return math.ceil(x * 10 ** d - 1e-9) / 10 ** d


def round_down(x, d):
    return math.floor(x * 10 ** d + 1e-9) / 10 ** d


# ----------------------------------------------------------------------------- run, part 1: how far off p is
def read_points(a):
    """the test points of each structure (features), its points in the training-like mix (mix), its cavity grid and waters"""
    P = {}
    for pid in CI_IDS:
        tp, mx = np.load(os.path.join(a.features, f"{pid}_points.npz")), np.load(os.path.join(a.mix, f"{pid}_points.npz"))
        c = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
        P[pid] = {"Z": inputs(tp["X"], tp["phys"], "B"), "y": tp["y"].astype(np.float64), "xyz": tp["xyz"].astype(np.float64),
                  "grid": c["xyz"].astype(np.float64), "water": c["water_xyz"].astype(np.float64), "pos": c["pos_xyz"].astype(np.float64),
                  "mixZ": inputs(mx["X"], mx["phys"], "B"), "mixy": mx["y"].astype(np.float64), "hard": mx["hard"]}
    return P


def read_networks(a, P):
    """the log-odds of every network's output on its held-out structure's test points, from the stored weights (as ci_only.py score does it),
    and for the networks of run 1 on the same structure's points in the training-like mix. Also the largest difference to the stored p"""
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    import keras
    M, MM, LL, worst = {}, {}, {}, 0.0
    for pid in CI_IDS:
        for run, seeds in RUN_SEEDS.items():
            for seed in seeds:
                base = os.path.join(a.runs, pid, f"B_h4_s{seed}")
                d = np.load(base + ".npz")
                W = [l.get_weights() for l in keras.models.load_model(base + ".keras").layers]
                assert pid not in set(d["train_pids"]) and len(d["train_pids"]) == 4 and (d["pid"] == pid).all(), f"{base}: not a network that never saw {pid}"
                assert np.array_equal(d["y"], P[pid]["y"].astype(np.int8)), f"{base}: its labels are not those of {a.features}"
                m = margin(P[pid]["Z"], d["mu"], d["sd"], W).astype(np.float64)
                worst = max(worst, float(np.abs(sg(m) - d["p"]).max()))
                M[(pid, seed)] = m
                LL[(pid, seed)] = W[-1]   # the last layer as Keras loads it: the weights from the hidden units to the two raw outputs, and the two biases
                if run == 1:
                    MM[(pid, seed)] = margin(P[pid]["mixZ"], d["mu"], d["sd"], W).astype(np.float64)
    return M, MM, LL, worst


def last_layers(LL):
    """added after the second review. The last layer of each of the project's 75 networks, which were all trained under the first pairing (float32 as stored; the sums in
    float64): the largest size of the sum of a pair of weights that leave one hidden unit, the size of the sum of the two biases, the largest weight, and whether the layer
    passes the bound that the stored model's last layer is held against (no sum above MIRROR_SUM beside a weight of MIRROR_WEIGHT or more)"""
    rows = []
    for pid in CI_IDS:
        for run, seeds in RUN_SEEDS.items():
            for seed in seeds:
                w, b = (np.asarray(v, np.float64) for v in LL[(pid, seed)])
                r = {"pid": pid, "run": run, "seed": seed, "weight_sum_max_abs": float(np.abs(w.sum(1)).max()), "bias_sum_abs": float(abs(b.sum())), "weight_max_abs": float(np.abs(w).max())}
                r["passes"] = bool(max(r["weight_sum_max_abs"], r["bias_sum_abs"]) <= MIRROR_SUM and r["weight_max_abs"] >= MIRROR_WEIGHT)
                rows.append(r)
    lhm = lambda k: [float(np.min([r[k] for r in rows])), float(np.max([r[k] for r in rows])), float(np.median([r[k] for r in rows]))]  # noqa: E731  lowest, highest, median
    return {"networks": len(rows), "rows": rows, "weight_sum_max_abs": lhm("weight_sum_max_abs"), "bias_sum_abs": lhm("bias_sum_abs"), "weight_max_abs": lhm("weight_max_abs"),
            "pass": int(sum(r["passes"] for r in rows))}


def points_table(P):
    out = {}
    for pid in CI_IDS:
        q, y = P[pid], P[pid]["y"]
        out[pid] = {"points": int(len(y)), "waters": int((y == 1).sum()), "empty": int((y == 0).sum()), "share": float(y.mean()),
                    "internal_waters": int(len(q["pos"])), "deposited_waters": int(len(q["water"])),
                    "water_to_internal_max": float(cKDTree(q["pos"]).query(q["xyz"][y == 1])[0].max()),
                    "empty_to_water_min": float(cKDTree(q["water"]).query(q["xyz"][y == 0])[0].min()),
                    "empty_to_grid_max": float(cKDTree(q["grid"]).query(q["xyz"][y == 0])[0].max())}
    out["all"] = {k: int(sum(out[p][k] for p in CI_IDS)) for k in ("points", "waters", "empty")}
    out["all"]["share"] = out["all"]["waters"] / out["all"]["points"]
    return out


def reliability(y, p):
    b = np.minimum((p * BINS).astype(int), BINS - 1)
    return [{"n": int((b == k).sum()), "mean_p": float(p[b == k].mean()) if (b == k).any() else None, "share": float(y[b == k].mean()) if (b == k).any() else None} for k in range(BINS)]


def summary(rows):
    """over a set of networks: mean, lowest, highest of each measure; how many have a best factor near one half; how many improve when halved"""
    t = np.array([r["t"] for r in rows])
    out = {k: spread([r[k] for r in rows]) for k in ("ce", "ce_half", "t", "brier", "brier_half", "ece", "ece_half")}
    out.update({"n": len(rows), "t_near_half": int(((t >= T_LO) & (t <= T_HI)).sum()), "ce_better_halved": int(sum(r["ce_half"] < r["ce"] for r in rows)),
                "brier_better_halved": int(sum(r["brier_half"] < r["brier"] for r in rows)), "ece_better_halved": int(sum(r["ece_half"] < r["ece"] for r in rows))})
    return out


def gain(c, c_half, c_best):
    """the share of the possible gain in cross-entropy that halving reaches: (as output - halved) / (as output - at the best factor).
    One means halving is as good as the best factor; below zero means halved is worse than the output as it is"""
    return float((c - c_half) / (c - c_best))


def pooled(ys, ms):
    y, m = np.concatenate(ys), np.concatenate(ms)
    r = {"n": int(len(y)), "share": float(y.mean()), "ce": ce(y, m), "ce_half": ce(y, m / 2), "t": best_factor(y, m), "ece": ece(y, sg(m)), "ece_half": ece(y, sg(m / 2))}
    r["ce_best"] = ce(y, r["t"] * m)
    r["gain_share"] = gain(r["ce"], r["ce_half"], r["ce_best"])
    return r


def calib(P, M, MM):
    """every number of part 1 that comes from the networks' held-out predictions"""
    Y = {pid: P[pid]["y"] for pid in CI_IDS}
    nets = [{"pid": pid, "run": run, "seed": seed, **measures(Y[pid], M[(pid, seed)])} for pid in CI_IDS for run, seeds in RUN_SEEDS.items() for seed in seeds]
    per_run = {str(run): summary([r for r in nets if r["run"] == run]) for run in RUN_SEEDS}
    ens = []
    for run, seeds in RUN_SEEDS.items():
        for pid in CI_IDS:
            mm = np.stack([M[(pid, s)] for s in seeds])
            for v, lo in (("mean of the five p", logit(sg(mm).mean(0))), ("mean of the five halved p", logit(sg(mm / 2).mean(0))), ("sigmoid of half the mean log-odds", mm.mean(0) / 2)):
                ens.append({"run": run, "pid": pid, "version": v, "n": int(len(Y[pid])), "ce": ce(Y[pid], lo), "brier": brier(Y[pid], lo), "ece": ece(Y[pid], sg(lo)), "t": best_factor(Y[pid], lo)})
                ens[-1]["ce_best"] = ce(Y[pid], ens[-1]["t"] * lo)
    ens_run = {str(run): {v: {k: spread([r[k] for r in ens if r["run"] == run and r["version"] == v]) for k in ("ce", "brier", "ece", "t", "ce_best")} for v in ENS} for run in RUN_SEEDS}
    pool = {str(run): pooled([Y[pid] for pid in CI_IDS for s in seeds], [M[(pid, s)] for pid in CI_IDS for s in seeds]) for run, seeds in RUN_SEEDS.items()}
    # how much of the possible gain halving reaches: the networks of a run taken together, and the five-network average the pipeline uses
    # (the mean over the five held-out structures, as in the table of the averages; halved = the mean of the five halved p, what the halved score files give)
    em = lambda run, v, k: float(np.mean([r[k] for r in ens if r["run"] == run and r["version"] == v]))  # noqa: E731
    reach = {}
    for run in RUN_SEEDS:
        c, h, b = em(run, ENS[0], "ce"), em(run, ENS[1], "ce"), em(run, ENS[0], "ce_best")
        reach[str(run)] = {"single": {"ce": pool[str(run)]["ce"], "ce_half": pool[str(run)]["ce_half"], "ce_best": pool[str(run)]["ce_best"], "share": pool[str(run)]["gain_share"]},
                           "average": {"ce": c, "ce_half": h, "ce_best": b, "share": gain(c, h, b)}, "average_ece": [em(run, ENS[0], "ece"), em(run, ENS[1], "ece")]}
    y1 = np.concatenate([Y[pid] for pid in CI_IDS for s in RUN_SEEDS[1]])
    m1 = np.concatenate([M[(pid, s)] for pid in CI_IDS for s in RUN_SEEDS[1]])
    mix, mix_points = {}, {}
    for pid in CI_IDS:
        y, hard = P[pid]["mixy"], P[pid]["hard"]
        mix_points[pid] = {"points": int(len(y)), "waters": int((y == 1).sum()), "near_miss": int(((y == 0) & (hard == 2)).sum()), "random": int(((y == 0) & (hard != 2)).sum())}
    for name, sel in MIXES.items():
        rows, ys, ms = [], [], []
        for pid in CI_IDS:
            y, s = P[pid]["mixy"], sel(P[pid]["mixy"], P[pid]["hard"])
            for seed in RUN_SEEDS[1]:
                m = MM[(pid, seed)]
                rows.append({"ce": ce(y[s], m[s]), "ce_half": ce(y[s], m[s] / 2), "t": best_factor(y[s], m[s])})
                ys.append(y[s])
                ms.append(m[s])
        t = np.array([r["t"] for r in rows])
        mix[name] = {"networks": len(rows), **{k: spread([r[k] for r in rows]) for k in ("ce", "ce_half", "t")}, "t_near_half": int(((t >= T_LO) & (t <= T_HI)).sum()), "pooled": pooled(ys, ms)}
    # added after the second review: the gain in the other way of averaging for each of the two rows, the gain by held-out structure, and which networks are worse halved
    at_own = {(r["pid"], r["seed"]): ce(Y[r["pid"]], r["t"] * M[(r["pid"], r["seed"])]) for r in nets}   # each network at its own best factor
    both, by = {}, {}
    for run, seeds in RUN_SEEDS.items():
        rows = [r for r in nets if r["run"] == run]
        c, h, b = float(np.mean([r["ce"] for r in rows])), float(np.mean([r["ce_half"] for r in rows])), float(np.mean([at_own[(r["pid"], r["seed"])] for r in rows]))
        ya = np.concatenate([Y[pid] for pid in CI_IDS])
        a0 = np.concatenate([logit(sg(np.stack([M[(pid, s)] for s in seeds])).mean(0)) for pid in CI_IDS])       # the five-network average on all five structures, as output
        a1 = np.concatenate([logit(sg(np.stack([M[(pid, s)] for s in seeds]) / 2).mean(0)) for pid in CI_IDS])   # the mean of the five halved p
        ta = best_factor(ya, a0)
        ca, ha, ba = ce(ya, a0), ce(ya, a1), ce(ya, ta * a0)
        both[str(run)] = {"together": {"single": dict(reach[str(run)]["single"]), "average": {"ce": ca, "ce_half": ha, "ce_best": ba, "share": gain(ca, ha, ba), "t": ta, "n": int(len(ya))}},
                          "own": {"single": {"ce": c, "ce_half": h, "ce_best": b, "share": gain(c, h, b)}, "average": dict(reach[str(run)]["average"])}}
    for pid in CI_IDS:
        rows, runs = [r for r in nets if r["pid"] == pid], {}
        for run, seeds in RUN_SEEDS.items():
            y5, m5 = np.concatenate([Y[pid]] * len(seeds)), np.concatenate([M[(pid, s)] for s in seeds])
            t5 = best_factor(y5, m5)
            c, h, b = ce(y5, m5), ce(y5, m5 / 2), ce(y5, t5 * m5)
            e0, e1 = (next(r for r in ens if r["run"] == run and r["pid"] == pid and r["version"] == v) for v in ENS[:2])
            runs[str(run)] = {"single": {"ce": c, "ce_half": h, "ce_best": b, "share": gain(c, h, b), "t": t5},
                              "average": {"ce": e0["ce"], "ce_half": e1["ce"], "ce_best": e0["ce_best"], "share": gain(e0["ce"], e1["ce"], e0["ce_best"]), "t": e0["t"]}}
        by[pid] = {"networks": len(rows), "ce_worse_halved": int(sum(r["ce_half"] > r["ce"] for r in rows)), "t": [float(min(r["t"] for r in rows)), float(max(r["t"] for r in rows))], "runs": runs}
    worse = [{"pid": r["pid"], "run": r["run"], "seed": r["seed"]} for r in nets if r["ce_half"] > r["ce"]]
    t = np.array([r["t"] for r in nets])
    return {"networks": nets, "per_run": per_run, "all": {"n": len(nets), "t": spread(t), "t_near_half": int(((t >= T_LO) & (t <= T_HI)).sum()),
                                                           "t_below_one": int((t < 1).sum()), "ce_better_halved": int(sum(r["ce_half"] < r["ce"] for r in nets)),
                                                           "ce_worse_halved": int(sum(r["ce_half"] > r["ce"] for r in nets))},
            "ensembles": ens, "ensembles_per_run": ens_run, "pooled": pool, "reliability": {"as output": reliability(y1, sg(m1)), "halved": reliability(y1, sg(m1 / 2))},
            "mix": mix, "mix_points": mix_points, "gain": reach, "gain_both": both, "gain_by_structure": by, "worse_halved": worse}


ENS = ("mean of the five p", "mean of the five halved p", "sigmoid of half the mean log-odds")
CONVENTIONS = (("together", "all predictions together, one best factor"), ("own", "unweighted mean, each with a best factor of its own"))   # the two ways of averaging a run in the table of the gain
MIXES = {"waters and all empty points, near-misses included (the shares of a training set, without its carried waters)": lambda y, hard: np.ones(len(y), bool),
         "waters and random empty points only": lambda y, hard: (y == 1) | (hard != 2),
         "waters and near-miss empty points only": lambda y, hard: (y == 1) | (hard == 2)}


def training_sets(a, mix_points):
    """what a training set holds, for each held-out structure: the points of <work>/v2/<held-out>/ (written by ci_only.py build; kind as ci_only.py names
    it), the n_train + n_val of the fifteen networks trained on it, and beside them the points of the mix files (<mix>) of the same four structures.
    Added after the second review: the empty points of the mix files that are found again in the training set (the same coordinates, value for value),
    those that are not (replaced when the set was built), and the empty points of the training set that are not in the mix files"""
    out = {}
    as_set = lambda xyz: set(map(bytes, np.ascontiguousarray(xyz)))  # noqa: E731  the points as a set of coordinate triples
    for held in CI_IDS:
        four = [p for p in CI_IDS if p != held]
        t = dict.fromkeys(("points", "waters", "deposited", "carried", "other_waters", "empty", "near_miss"), 0)
        again = dict.fromkeys(("mix_empty_kept", "mix_empty_replaced", "empty_new"), 0)
        for pid in four:
            z = np.load(os.path.join(a.work, TRAIN_SET, held, f"{pid}_points.npz"))
            y, kind = z["y"], z["kind"]
            mx = np.load(os.path.join(a.mix, f"{pid}_points.npz"))
            te, me = as_set(z["xyz"][y == 0]), as_set(mx["xyz"][mx["y"] == 0])
            if len(te) != int((y == 0).sum()) or len(me) != int((mx["y"] == 0).sum()):
                raise SystemExit(f"STOP: two empty points of {pid} share their coordinates (held out {held}): they cannot be matched by coordinates")
            for key, n in (("mix_empty_kept", len(te & me)), ("mix_empty_replaced", len(me - te)), ("empty_new", len(te - me))):
                again[key] += int(n)
            for key, n in (("points", len(y)), ("waters", (y == 1).sum()), ("deposited", (kind == CO.K_WATER).sum()), ("carried", (kind == CO.K_CARRIED).sum()),
                           ("other_waters", ((y == 1) & (kind != CO.K_WATER) & (kind != CO.K_CARRIED)).sum()), ("empty", (y == 0).sum()), ("near_miss", (kind == CO.K_NEAR).sum())):
                t[key] += int(n)
        sizes = sorted({int(d["n_train"]) + int(d["n_val"]) for seeds in RUN_SEEDS.values() for s in seeds for d in [np.load(os.path.join(a.runs, held, f"B_h4_s{s}.npz"))]})
        t.update({"networks": sum(len(v) for v in RUN_SEEDS.values()), "networks_n_train_plus_n_val": sizes, "mix_points": sum(mix_points[p]["points"] for p in four),
                  "mix_waters": sum(mix_points[p]["waters"] for p in four), "mix_near_miss": sum(mix_points[p]["near_miss"] for p in four),
                  "mix_empty": sum(mix_points[p]["near_miss"] + mix_points[p]["random"] for p in four), **again})
        out[held] = t
    return out


def grid_tables(a, P):
    """the candidate grid by bins of the five-network p (run 1, as output and halved), and the points with five-network p >= 0.5 under each version"""
    S = {k: np.load(os.path.join(a.work, "scores", f"v2_B_{RUN_TAG[k]}.npz")) for k in RUN_TAG}
    H = {k: np.load(os.path.join(a.work, "scores", f"v2_B_{HALF_TAG[k]}.npz")) for k in HALF_TAG}
    S65 = np.load(os.path.join(a.work, "scores", f"v2_B_{T65_TAG}.npz"))
    bins = {v: np.zeros((BINS, 3), np.int64) for v in ("as output", "halved")}
    per, pool = {}, {str(k): {} for k in RUN_TAG}
    for pid in CI_IDS:
        grid = P[pid]["grid"]
        on, on_int = cKDTree(P[pid]["water"]).query(grid)[0] <= MATCH_R, cKDTree(P[pid]["pos"]).query(grid)[0] <= MATCH_R
        per[pid] = {"points": int(len(grid)), "on_a_water": int(on.sum()), "on_an_internal_water": int(on_int.sum())}
        for v, p in (("as output", ens_p(S[1][pid])), ("halved", ens_p(H[1][pid]))):
            b = np.minimum((p.astype(np.float64) * BINS).astype(int), BINS - 1)
            bins[v][:, 0] += np.bincount(b, minlength=BINS)
            bins[v][:, 1] += np.bincount(b, weights=on, minlength=BINS).astype(np.int64)
            bins[v][:, 2] += np.bincount(b, weights=on_int, minlength=BINS).astype(np.int64)
        for k in RUN_TAG:
            o, h = ens_p(S[k][pid]) >= 0.5, ens_p(H[k][pid]) >= 0.5
            pool[str(k)][pid] = {"as_output": int(o.sum()), "halved": int(h.sum()), "leave": int((o & ~h).sum()), "enter": int((h & ~o).sum()),
                                 "on_a_water_as_output": int((o & on).sum()), "on_a_water_halved": int((h & on).sum())}
            if k == 1:
                f = ens_p(S65[pid]) >= 0.5
                pool["1"][pid].update({"at_0.65": int(f.sum()), "leave_0.65": int((o & ~f).sum()), "enter_0.65": int((f & ~o).sum())})
    for k in pool:
        pool[k]["all"] = {key: int(sum(pool[k][p][key] for p in CI_IDS)) for key in pool[k][CI_IDS[0]]}
    per["all"] = {key: int(sum(per[p][key] for p in CI_IDS)) for key in per[CI_IDS[0]]}
    return {"grid": per, "bins": {v: [{"points": int(n), "on_a_water": int(w), "on_an_internal_water": int(wi)} for n, w, wi in t] for v, t in bins.items()}, "pool": pool}


# ----------------------------------------------------------------------------- run, part 2: would the list change
def changed(m, f):
    """a stored array of log-odds times one factor, as the changed score files were written (scratch make_scores.py):
    one half in float32 (exact); 0.65 in float64, stored as float32; 1 = the array itself"""
    return m * np.float32(0.5) if f == 0.5 else m if f == 1.0 else (m.astype(np.float64) * f).astype(np.float32)


CHANGES = [(RUN_TAG[1], HALF_TAG[1], 0.5), (RUN_TAG[2], HALF_TAG[2], 0.5), (RUN_TAG[3], HALF_TAG[3], 0.5), (RUN_TAG[1], T65_TAG, T65), (RUN_TAG[1], SAME_TAG, 1.0)]


def score_files(a):
    """each changed score file against the stored one times its factor: arrays, arrays that are equal value for value, the largest difference"""
    out = {}
    for src, dst, f in CHANGES:
        n = eq = 0
        worst = 0.0
        for head in ("v2_B_", "v2pair_B_"):
            z, c = np.load(os.path.join(a.work, "scores", head + src + ".npz")), np.load(os.path.join(a.work, "scores", head + dst + ".npz"))
            if sorted(z.files) != sorted(c.files):
                raise SystemExit(f"{head}{dst}.npz does not hold the arrays of {head}{src}.npz")
            for k in z.files:
                want, got = changed(z[k], f), c[k]
                n += 1
                eq += bool(want.dtype == got.dtype and want.shape == got.shape and np.array_equal(want, got))
                worst = max(worst, float(np.abs(want.astype(np.float64) - got).max()) if want.shape == got.shape else float("inf"))
        out[dst] = {"from": src, "factor": f, "arrays": n, "equal": eq, "largest_difference": worst}
    return out


def identity(Z):
    """the list fitted on the unchanged copy of the scores against the final list: every array of every structure"""
    return {T: {k: bool(np.array_equal(Z[SAME][f"{T}|{k}"], Z[FINAL[1]][f"{T}|{k}"])) for k in ("i", "s", "pool", "q")} | {"placed": int(len(Z[FINAL[1]][f"{T}|i"]))} for T in CI_IDS}


def yard_setup(a):
    A = SimpleNamespace(work=a.work, features=a.features, cache=a.cache)
    E = CO.Evidence(a.work, a.features)
    en = {p: np.load(os.path.join(a.features, f"{p}_candidates.npz"))["phys"][:, 0].astype(np.float64) for p in CI_IDS}
    se = {kind: {p: EI.site_energy(E.cand[p]["xyz"], en[p], pts(E, p)) for p in CI_IDS} for kind, pts in ES.KINDS.items()}
    xe = {p: E.cand[p]["xyz"][CO.cut(CO.load_list(E, A, "energy:")[p], n=CO.N_REF[p])] for p in CI_IDS}
    return {"A": A, "E": E, "en": en, "se": se, "xe": xe}


def smi_setup(a, E):
    import missed as MZ
    A, B = X.load_structure(TARGET, a.ci_dir), X.load_structure(REF9, a.ref_dir)  # 9SMI.pdb is read as data by the loader of xstruct.py
    m, chains = X.match_chains(A, B)
    return {"A": A, "B": B, "m": m, "tree": cKDTree(A["ca"]), "xyz": E.cand[TARGET]["xyz"], "dw": E.cand[TARGET]["dw"], "chains": len(chains), "MZ": MZ}


def smi_count(S, idx):
    """the new waters of a list of 7R44 (grid indices) held against 9SMI by the rules of missed.py: new = more than 2.4 A from every
    deposited water of 7R44 (own_class); comparable = the surroundings fit and the place has room for a water in 9SMI (carry);
    confirmed = a water of 9SMI within 1.0 A (tally)"""
    MZ = S["MZ"]
    new = idx[MZ.own_class(S["dw"][idx]) == 2]
    ok, d, _, _, fitted = X.carry(S["A"], S["B"], S["m"], S["xyz"][new], S["tree"])
    t = MZ.tally({"ok": ok, "d": d, "fitted": fitted})
    return {"placed": int(len(idx)), "new": t["n"], "comparable": t["comparable"], "on": t["on"], "share": MZ.share(t)}


def smi_more(S, Z, smi):
    """the 9SMI result of 7R44's lists counted in other ways. All of it was counted after the lists had been seen: none of it is part of the rule.
    smi: the counts of the lists cut to the yardstick's number (smi_count). Each row is what rule() gives for that way of counting"""
    labs = list(REF_LABELS) + list(HALF_LABELS)
    files = {**dict(zip(REF_LABELS, REF_FILES)), **{HALF_LABELS[k - 1]: HALVED[k] for k in (1, 2, 3)}}
    idx = {lab: Z[files[lab]][f"{TARGET}|i"] for lab in labs}
    by = lambda v: rule([v[lab] for lab in REF_LABELS], [v[lab] for lab in HALF_LABELS])  # noqa: E731
    share = {lab: smi[lab]["share"] for lab in labs}
    rows = {"committed": by(share)}
    one = []   # one confirmed water fewer or more in one of the seven lists, everything else as it is
    for lab in labs:
        for step in (-1, +1):
            one.append({"list": lab, "confirmed": smi[lab]["on"], "with": smi[lab]["on"] + step, **by({**share, lab: 100.0 * (smi[lab]["on"] + step) / smi[lab]["comparable"]})})
    rows["of_new"] = by({lab: 100.0 * smi[lab]["on"] / smi[lab]["new"] for lab in labs})   # confirmed as a share of all new waters
    rows["confirmed"] = by({lab: smi[lab]["on"] for lab in labs})                         # the number of confirmed waters
    three = [share[lab] for lab in REF_LABELS[:3]]                                        # the gap from the three final runs alone, the refit list left out
    G3, c = max(three) - min(three), rows["committed"]
    rows["gap_of_three_runs"] = {**c, "G": G3, "verdict": VERDICT[2] if not (c["one_sign"] and abs(c["mean"]) > G3) else VERDICT[0] if c["mean"] > 0 else VERDICT[1]}
    cuts = {}
    for n in CUTS:
        if min(len(idx[lab]) for lab in labs) < n:
            raise SystemExit(f"STOP: a list of {TARGET} holds fewer than {n} waters")
        cc = {lab: smi_count(S, idx[lab][:n]) for lab in labs}
        cuts[str(n)] = {"counts": cc, **by({lab: cc[lab]["share"] for lab in labs})}
    n0, xyz, only = CO.N_REF[TARGET], S["xyz"], {}
    for k in (1, 2, 3):
        ih, fi = idx[HALF_LABELS[k - 1]][:n0], idx[REF_LABELS[k - 1]][:n0]
        dh, df = cKDTree(xyz[fi]).query(xyz[ih])[0], cKDTree(xyz[ih]).query(xyz[fi])[0]
        only[str(k)] = {ONLY[0]: {"halved": smi_count(S, ih[~np.isin(ih, fi)]), "final": smi_count(S, fi[~np.isin(fi, ih)])},
                        ONLY[1]: {"halved": smi_count(S, ih[dh > MATCH_R]), "final": smi_count(S, fi[df > MATCH_R])}}
    comp = [smi[lab]["comparable"] for lab in labs]
    return {"lists": labs, "waters_per_point": [min(comp) / 100.0, max(comp) / 100.0], "margin": c["G"] - abs(c["mean"]), "one_water": one,
            "one_water_turn": int(sum(r["verdict"] != c["verdict"] for r in one)), "rows": rows, "cuts": cuts, "only": only,
            "cut_off": smi_count(S, idx[REF_LABELS[0]][n0:])}   # the waters of the published list of 7R44 that the cut leaves out


def only_se(S, Z, NM):
    """added after the second review, and counted after the lists were seen like the rows it stands beside. Per run and definition of 'only': the difference of the two confirmed
    shares (halved minus final, % points), its binomial standard error (p(1 - p)/n of each side, added, the root taken) and the difference divided by it; and whether the
    waters of definition B (none of the other list within 1.0 A) are all among those of definition A (not the identical grid point), which makes the two rows of a run dependent"""
    n0, xyz, out = CO.N_REF[TARGET], S["xyz"], {}
    for k in (1, 2, 3):
        ih, fi = Z[HALVED[k]][f"{TARGET}|i"][:n0], Z[FINAL[k]][f"{TARGET}|i"][:n0]
        dh, df = cKDTree(xyz[fi]).query(xyz[ih])[0], cKDTree(xyz[ih]).query(xyz[fi])[0]
        row = {"B_in_A": bool(np.isin(ih[dh > MATCH_R], ih[~np.isin(ih, fi)]).all() and np.isin(fi[df > MATCH_R], fi[~np.isin(fi, ih)]).all())}
        for key in ONLY:
            h, f = NM["only"][str(k)][key]["halved"], NM["only"][str(k)][key]["final"]
            ph, pf = h["on"] / h["comparable"], f["on"] / f["comparable"]
            se = 100.0 * math.sqrt(ph * (1 - ph) / h["comparable"] + pf * (1 - pf) / f["comparable"])
            row[key] = {"d": 100.0 * (ph - pf), "se": se, "in_se": 100.0 * (ph - pf) / se}
        out[str(k)] = row
    return out


def order_names():
    return {k: pair_name(f"final second stage, halved p in the order only, run {k}", f"final list, run {k}") for k in (1, 2, 3)}


def order_only(a, P, E, Z):
    """the final second stage with only the order changed: the final list's own pool and q, placed in the order q x halved p (2.4 A apart), cut, and held
    against the final list of the same run. With the unhalved p the same code has to give the final list back (the second value returned)"""
    out, back = {}, {}
    for k in (1, 2, 3):
        S_, H, z = np.load(os.path.join(a.work, "scores", f"v2_B_{RUN_TAG[k]}.npz")), np.load(os.path.join(a.work, "scores", f"v2_B_{HALF_TAG[k]}.npz")), Z[FINAL[k]]
        by, same = {}, True
        for p in CI_IDS:
            pool, q, final = z[f"{p}|pool"], z[f"{p}|q"].astype(np.float64), z[f"{p}|i"]
            place = lambda pp: greedy(P[p]["grid"], pool[np.argsort(-(q * pp[pool].astype(np.float64)), kind="stable")], MIN_SEP)  # noqa: E731
            same &= bool(np.array_equal(place(ens_p(S_[p])), final))
            by[p] = overlap(E.cand[p]["xyz"], place(ens_p(H[p]))[:CO.N_REF[p]], final[:CO.N_REF[p]])
        by["all"] = {key: int(sum(by[p][key] for p in CI_IDS)) for key in ("placed", "identical", "within")}
        out[order_names()[k]], back[str(k)] = by, same
    return out, back


def cut_lists(Z):
    return {name: {p: z[f"{p}|i"][:CO.N_REF[p]] for p in CI_IDS} for name, z in Z.items()}


def overlap(xyz, ia, ib):
    """of the waters ia: how many are the identical grid point of ib, how many have a water of ib within 1.0 A (<= MATCH_R)"""
    return {"placed": int(len(ia)), "identical": int(len(np.intersect1d(ia, ib))), "within": int((cKDTree(xyz[ib]).query(xyz[ia])[0] <= MATCH_R).sum())}


PAIRS = ([(HALF_LABELS[k - 1], HALVED[k], f"final list, run {k}", FINAL[k]) for k in (1, 2, 3)] + [(L65, LIST65, REF_LABELS[0], FINAL[1]), ("unchanged copy, run 1", SAME, REF_LABELS[0], FINAL[1]),
         (REF_LABELS[0], FINAL[1], REF_LABELS[3], REFIT), (REF_LABELS[0], FINAL[1], REF_LABELS[1], FINAL[2]), (REF_LABELS[0], FINAL[1], REF_LABELS[2], FINAL[3]),
         (REF_LABELS[1], FINAL[2], REF_LABELS[2], FINAL[3])])


def pair_name(la, lb):
    return f"{la} against {lb}"


def overlaps(E, C):
    out = {}
    for la, fa, lb, fb in PAIRS:
        by = {p: overlap(E.cand[p]["xyz"], C[fa][p], C[fb][p]) for p in CI_IDS}
        by["all"] = {k: int(sum(by[p][k] for p in CI_IDS)) for k in ("placed", "identical", "within")}
        out[pair_name(la, lb)] = by
    return out


def rule(ref, half):
    """the rule fixed before the lists existed. ref: the four reference values; half: the three halved lists' values (runs 1, 2, 3).
    G = highest minus lowest reference value; d_k = halved list of run k minus final list of run k; moved only if the three d_k have one sign
    and the size of their mean is above G"""
    G = max(ref) - min(ref)
    d = [half[k] - ref[k] for k in range(3)]
    mean = sum(d) / 3
    one = all(x > 0 for x in d) or all(x < 0 for x in d)
    return {"G": G, "d": d, "mean": mean, "one_sign": bool(one), "verdict": VERDICT[2] if not (one and abs(mean) > G) else VERDICT[0] if mean > 0 else VERDICT[1]}


def expectations(vals, R, OV):
    """F1-F8 of the block fixed in current.md, as written there. vals: measure -> label -> value; R: measure -> rule(); OV: overlaps()"""
    key = {m[0]: m[1] for m in ALL_MEASURES}
    out = {}

    def not_moved(tag, ms):
        out[tag] = {"measures": [key[m] for m in ms], "verdicts": [R[m]["verdict"] for m in ms], "held": all(R[m]["verdict"] == VERDICT[2] for m in ms)}

    not_moved("F1", ["found"])
    not_moved("F2", ["map_found"])
    not_moved("F3", ["new_density"])
    not_moved("F4", ["deposited_poor_found", "map_poor_found"])
    not_moved("F5", ["near_energy"])
    not_moved("F6", ["share_9smi"])
    out["forecast"] = {"mean_d_found": R["found"]["mean"], "within": FIXED["forecast_found"], "held": bool(abs(R["found"]["mean"]) <= FIXED["forecast_found"])}
    lo, hi = FIXED["F7_same"]
    rows = []
    for k in (1, 2, 3):
        t = OV[pair_name(HALF_LABELS[k - 1], f"final list, run {k}")]["all"]
        rows.append({"list": HALF_LABELS[k - 1], "placed": t["placed"], "identical": t["identical"], "within": t["within"],
                     "identical_ok": bool(lo * t["placed"] <= 100 * t["identical"] <= hi * t["placed"]), "within_ok": bool(100 * t["within"] >= FIXED["F7_within"] * t["placed"])})
    cells = []   # the sentence is judged on the totals; these are the structure-by-run cells that lie outside its bounds taken alone
    for k in (1, 2, 3):
        for p in CI_IDS:
            t = OV[pair_name(HALF_LABELS[k - 1], f"final list, run {k}")][p]
            a_ok, b_ok = bool(lo * t["placed"] <= 100 * t["identical"] <= hi * t["placed"]), bool(100 * t["within"] >= FIXED["F7_within"] * t["placed"])
            if not (a_ok and b_ok):
                cells.append({"list": HALF_LABELS[k - 1], "pid": p, "placed": t["placed"], "identical": t["identical"], "within": t["within"], "identical_ok": a_ok, "within_ok": b_ok})
    out["F7"] = {"lists": rows, "held": all(r["identical_ok"] and r["within_ok"] for r in rows), "cells": 3 * len(CI_IDS), "cells_outside": cells}
    s65, s50 = OV[pair_name(L65, REF_LABELS[0])]["all"]["identical"], OV[pair_name(HALF_LABELS[0], REF_LABELS[0])]["all"]["identical"]
    d65 = {m: vals[m][L65] - vals[m][REF_LABELS[0]] for m, _, _ in MEASURES}
    smaller = [key[m] for m, _, _ in MEASURES if abs(d65[m]) <= abs(R[m]["d"][0])]
    out["F8"] = {"identical_0.65": s65, "identical_halved": s50, "more_identical": bool(s65 > s50), "d_0.65": d65, "d_halved": {m: R[m]["d"][0] for m, _, _ in MEASURES},
                 "smaller_or_equal": smaller, "needed": FIXED["F8_measures"], "held": bool(s65 > s50 and len(smaller) >= FIXED["F8_measures"])}
    return out


COMMIT, BRIEF = "57351e2", ".claude/goatedbackendloop/current.md"   # the commit that fixed the expectations, and the file that holds them
QUOTES = ("Lists:", "Reference lists, four:", "Rule:", "F1-F6:", "F7:", "F8:", "Known from the pilot", "What the page may claim:")   # all eight items of the block


def committed_block():
    """the block "Expectations" as it was committed before any changed list existed (git show), or None"""
    top = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
    r = subprocess.run(["git", "-C", top or HERE, "show", f"{COMMIT}:{BRIEF}"], capture_output=True, text=True)
    if r.returncode:
        return None
    m = re.search(r"^- Expectations.*?(?=^## )", r.stdout, re.S | re.M)
    return m.group(0) if m else None


def block_items(block):
    """the items of the committed block: its lines that start with '- ', below its heading line"""
    return [x.strip()[2:] for x in block.split("\n")[1:] if x.strip().startswith("- ")]


def block_reference(block):
    """the four reference values and the gap G of the six yardstick measures as the committed text has them (its item 'Reference lists, four:'):
    six groups 'a / b / c / d' and the six gaps after 'highest minus lowest of the four:', both in the order of MEASURES. None if it does not read so"""
    item = next((x for x in block_items(block) if x.startswith("Reference lists, four:")), "")
    num = lambda x: float(x.replace(",", "")) if "." in x else int(x.replace(",", ""))  # noqa: E731
    groups = re.findall(r"((?:\d[\d,.]* / ){3}\d[\d,]*(?:\.\d+)?)", item)
    gaps = re.search(r"highest minus lowest of the four: ([\d., ]+?) points", item)
    if len(groups) != len(MEASURES) or not gaps or len(gaps.group(1).split(", ")) != len(MEASURES):
        return None
    return {"reference": {m: [num(x) for x in g.split(" / ")] for (m, _, _), g in zip(MEASURES, groups)}, "G": {m: num(x) for (m, _, _), x in zip(MEASURES, gaps.group(1).split(", "))}}


def quotes(block):
    """the items of the block, which the page quotes word for word, by the words they start with; the block has to hold these items and no other"""
    if len(block_items(block)) != len(QUOTES):
        raise SystemExit(f"the committed block has {len(block_items(block))} items where {len(QUOTES)} are quoted")
    out = {}
    for q in QUOTES:
        ln = next((x.strip()[2:] for x in block.split("\n") if x.strip().startswith("- " + q)), None)
        if ln is None:
            raise SystemExit(f"the committed block has no line that starts with {q!r}")
        out[q] = ln
    return out


def read_places(folder, rows):
    """the stored places against the files: for each (file, first line, last line, code, ...) the first lines at which that code stands in the file now"""
    out = []
    for row in rows:
        file, first, last, text = row[:4]
        path = os.path.join(folder, file)
        r = {"file": file, "first": first, "last": last, "text": text, "effect": row[4] if len(row) > 4 else None, "found_at": None}
        if folder and os.path.exists(path):
            lines = [x.strip() for x in open(path, errors="replace").read().split("\n")]
            parts = [x.strip() for x in text.split(SEP)]
            r["found_at"] = [k + 1 for k in range(len(lines) - len(parts) + 1) if lines[k:k + len(parts)] == parts]
        out.append(r)
    return out


def stored_model(folder):
    """the model stored with the pipeline, read with h5py as data (Keras is not asked to load it and nothing of it is run): the Keras version that saved
    it, its layers, the loss of its training configuration, and its last layer (float32 as stored; the sums in float64). None without the folder"""
    path = os.path.join(folder, MODEL_FILE) if folder else ""
    if not path or not os.path.isfile(path):
        return None
    import h5py
    txt = lambda v: v.decode() if isinstance(v, bytes) else str(v)  # noqa: E731
    with h5py.File(path, "r") as h:
        cfg, tr = json.loads(txt(h.attrs["model_config"])), json.loads(txt(h.attrs["training_config"]))
        layers = [{"class": l["class_name"], "units": l["config"].get("units"), "activation": l["config"].get("activation")} for l in cfg["config"]["layers"] if l["class_name"] != "InputLayer"]
        last = txt(h["model_weights"].attrs["layer_names"][-1])
        W, b = h["model_weights"][last][last]["kernel:0"][()].astype(np.float64), h["model_weights"][last][last]["bias:0"][()].astype(np.float64)
        return {"file": MODEL_FILE, "sha256": sha(path), "keras_version": txt(h.attrs["keras_version"]), "backend": txt(h.attrs["backend"]), "layers": layers, "loss": tr["loss"],
                "kernel": W.tolist(), "bias": b.tolist(), "sum_max_abs": float(np.abs(W.sum(1)).max()), "bias_sum": float(b.sum()), "weight_max_abs": float(np.abs(W).max())}


def uses_of(folder, names):
    """every line of the pipeline's Python files (read as text) that calls one of the named functions, the name followed by an opening bracket, the line of its own def
    left out: 'file:line' for each name. None without the folder"""
    if not (folder and os.path.isdir(folder)):
        return None
    out = {n: [] for n in names}
    for root, _, files in os.walk(folder):
        for f in files:
            if not f.endswith(".py"):
                continue
            rel = os.path.relpath(os.path.join(root, f), folder)
            for k, ln in enumerate(open(os.path.join(root, f), errors="replace").read().split("\n"), 1):
                for n in names:
                    if re.search(r"(?<![\w.])" + re.escape(n) + r"\(", ln) and not re.match(r"\s*def\s", ln):
                        out[n].append(f"{rel}:{k}")
    return {n: sorted(v) for n, v in out.items()}


def group_note(a, T):
    g = {"head": read_places(a.dowsernn, GROUP_HEAD), "dowsernn": read_places(a.dowsernn, GROUP_ROWS), "dowserpy": read_places(a.dowserpy, PIPE_ROWS),
         "shown": [dict(r, repo=row[0]) for row in SHOWN_ROWS for r in read_places(a.dowsernn if row[0] == "dowsernn" else a.dowserpy, [row[1:]])],
         "dowsernn_read": bool(os.path.isdir(a.dowsernn)), "dowserpy_read": bool(a.dowserpy and os.path.isdir(a.dowserpy)),
         "versions": read_places(a.dowsernn, VERSION_ROWS), "stored_model": stored_model(a.dowserpy)}
    g["own"] = own_build()
    # added after the second review: what accuracy_values is in three of the group's scripts, and where each quoted place of the pipeline acts
    g["accuracy"] = read_places(a.dowsernn, ACC_ROWS)
    g["pipeline_acts"] = {"context": read_places(a.dowserpy, PIPE_CONTEXT), "uses": uses_of(a.dowserpy, ACT_NAMES)}
    return g


def own_build():
    """the project's own output layer and loss: the lines of train.py's build, found by reading the file"""
    lines = open(os.path.join(HERE, "train.py")).read().split("\n")
    node = next(n for n in ast.parse("\n".join(lines)).body if isinstance(n, ast.FunctionDef) and n.name == "build")
    pick = lambda pat: next(({"line": k, "text": lines[k - 1].strip()} for k in range(node.lineno, node.end_lineno + 1) if re.search(pat, lines[k - 1])), None)  # noqa: E731
    return {"def": node.lineno, "softmax": pick(r"Dense\(2, activation=\"softmax\"\)"), "loss": pick(r"loss=\"binary_crossentropy\"")}


def compute(a):
    """every number of calibration.json and of the page; writes nothing"""
    T = json.load(open(os.path.join(a.out, "toy.json")))
    t0 = time.time()
    say = lambda *x: print(*x, f"[{time.time() - t0:.0f} s]", flush=True)  # noqa: E731
    files = score_files(a)
    bad = [k for k, v in files.items() if v["equal"] != v["arrays"]]
    if bad:
        raise SystemExit(f"STOP: changed score files that are not the stored scores times their factor: {bad}")
    say("changed score files: the stored arrays times their factor", {k: f"{v['equal']} of {v['arrays']}" for k, v in files.items()})
    names = list(REF_FILES) + list(HALVED.values()) + [LIST65, SAME]
    missing = [n for n in names if not os.path.exists(os.path.join(a.work, n + ".npz"))]
    if missing:
        raise SystemExit(f"STOP: second-stage lists not on disk yet: {missing}")
    Z = {n: np.load(os.path.join(a.work, n + ".npz")) for n in names}
    ident = identity(Z)
    if not all(v for T_ in ident.values() for k, v in T_.items() if k != "placed"):
        raise SystemExit(f"STOP: the list fitted on the unchanged copy of the scores is not the final list: {ident}. Nothing after this can be read.")
    say("identity: the list fitted on the unchanged copy equals the final list in every array of every structure")
    P = read_points(a)
    M, MM, LL, worst = read_networks(a, P)
    say(f"75 networks read; forward pass within {worst:.1e} of the stored predictions")
    J = {"settings": {"MATCH_R": MATCH_R, "MIN_SEP": MIN_SEP, "N_REF": CO.N_REF, "placed": sum(CO.N_REF.values()), "bins": BINS, "t_near_half": [T_LO, T_HI], "t_bounds": list(T_BOUNDS),
                      "run_seeds": {str(k): v for k, v in RUN_SEEDS.items()}, "neg_excl": CO.NEG_EXCL, "factor_0.65": T65,
                      "lists": {**dict(zip(REF_LABELS, REF_FILES)), **{HALF_LABELS[k - 1]: HALVED[k] for k in (1, 2, 3)}, L65: LIST65, "unchanged copy, run 1": SAME}},
         "toy": T, "points": points_table(P), "forward_pass_largest_difference": worst, **calib(P, M, MM)}
    J["training_sets"] = training_sets(a, J["mix_points"])
    J["own_last_layers"] = last_layers(LL)
    say("calibration of the networks and of the five-network averages; the training sets; the last layers of the 75 networks")
    J.update(grid_tables(a, P))
    say("candidate grid and pools")
    Y = yard_setup(a)
    E = Y["E"]
    lists = {**dict(zip(REF_LABELS, REF_FILES)), **{HALF_LABELS[k - 1]: HALVED[k] for k in (1, 2, 3)}, L65: LIST65}
    yard = {lab: ES.measure(E, Y["A"], Y["en"], Y["se"], Y["xe"], "stage2:" + f) for lab, f in lists.items()}
    soft = json.load(open(a.soft))
    tie = [f"{lab}: {k}" for lab, name in zip(REF_LABELS[:3], SOFT_RUNS) for k in yard[lab] if yard[lab][k] != soft["lists"][name][k] or soft["sources"][name] != "stage2:" + lists[lab]]
    if tie:
        raise SystemExit(f"STOP: the reference rows are not those of {a.soft}: {tie}")
    say("yardstick: eight lists scored; the three runs' rows equal the stored ones")
    S = smi_setup(a, E)
    C = cut_lists(Z)
    pub = smi_count(S, Z[FINAL[1]][f"{TARGET}|i"])
    stored = json.load(open(a.missed))["rows"]["model|new"]
    if {k: pub[k] for k in TIE_9SMI} != TIE_9SMI or (stored["n"], stored["comparable"], stored["on"]) != (pub["new"], pub["comparable"], pub["on"]):
        raise SystemExit(f"STOP: the 9SMI count of the published list is {pub}, not {TIE_9SMI}: the function is wrong")
    smi = {lab: smi_count(S, C[f][TARGET]) for lab, f in lists.items()}
    say(f"9SMI: the published list gives {pub['on']} of {pub['comparable']}; eight lists counted")
    vals = {m: {lab: yard[lab][m] for lab in lists} for m, _, _ in MEASURES}
    vals[M9[0]] = {lab: smi[lab]["share"] for lab in lists}
    R = {m: rule([vals[m][lab] for lab in REF_LABELS], [vals[m][lab] for lab in HALF_LABELS]) for m, _, _ in ALL_MEASURES}
    for m in R:
        R[m]["d_0.65"] = vals[m][L65] - vals[m][REF_LABELS[0]]
    OV = overlaps(E, C)
    more = smi_more(S, Z, smi)
    say("9SMI counted in other ways (after the lists were seen; not part of the rule)")
    order, back = order_only(a, P, E, Z)
    if not all(back.values()):
        raise SystemExit(f"STOP: the final list's pool and q placed in the order q x unhalved p do not give the final list back: {back}")
    say("the final second stage with only the halved p in the order; with the unhalved p the same code gives the final list back")
    block = committed_block()
    if block is None:
        raise SystemExit(f"STOP: git show {COMMIT}:{BRIEF} gives no block of expectations to quote")
    ref = block_reference(block)
    if ref is None:
        raise SystemExit("STOP: the committed block's item 'Reference lists, four:' does not read as six groups of four values and six gaps")
    J.update({"score_files": files, "identity": ident, "yardstick": yard, "ninesmi": {"published list": pub, **smi}, "values": vals, "rule": R, "overlap": OV,
              "ninesmi_more": more, "ninesmi_only_se": only_se(S, Z, more), "order_only": order, "order_only_control": back, "committed_reference": ref,
              "expectations": expectations(vals, R, OV), "quotes": quotes(block), "commit": COMMIT,
              "fixed_reference_met": {m: bool([round(vals[m][lab], 2) for lab in REF_LABELS] == ref["reference"][m] and round(R[m]["G"], 2) == ref["G"][m]) for m, _, _ in MEASURES},
              "group": group_note(a, T),
              "sha256": {n: sha(os.path.join(a.work, n + ".npz")) for n in names}})
    J["pilot"] = pilot(J)
    say("rule, overlaps, expectations, the group's lines")
    J["keras2"] = keras2_part(a)   # added after the second review (T-24): the one new key, after all the others
    say(f"the record of Keras 2 ({K2_FILE}): " + ("not in the output folder" if J["keras2"] is None else f"read, written by Keras {J['keras2']['record']['versions']['keras']}; its made-up points are this script's"))
    J["mirror"] = mirror_part(a, J["group"]["stored_model"])   # added after the third review (T-26): the one new key of that round, after all the others
    say(f"the record of the mirror-image test ({MR_FILE}): " + ("not in the output folder" if J["mirror"] is None else
        f"read; seeds that pass the bound, by arm: {', '.join(k + ' ' + str(v['pass']) + ' of ' + str(v['seeds']) for k, v in J['mirror']['arms'].items())}"))
    J = json.loads(json.dumps(J))
    wrong = [what for _, what, ok in word_claims(J) if not ok]
    if wrong:
        raise SystemExit(f"STOP: sentences of the page that do not hold for these numbers (the page is not written): {wrong}")
    return J


def pilot(J):
    """the pilot's values beside what this run gives"""
    got = {"pooled best factor": {k: round(J["pooled"][k]["t"], 4) for k in ("1", "2", "3")}, "lowest best factor of the 75": round(J["all"]["t"][1], 4),
           "highest best factor of the 75": round(J["all"]["t"][2], 4), "networks of 75 with a best factor of 0.4 to 0.6": J["all"]["t_near_half"],
           "pool of run 1, as output": J["pool"]["1"]["all"]["as_output"], "pool of run 1, halved": J["pool"]["1"]["all"]["halved"],
           "pool of run 1, leave": J["pool"]["1"]["all"]["leave"], "pool of run 1, enter": J["pool"]["1"]["all"]["enter"]}
    return {"pilot": PILOT, "here": got, "reproduced": bool(got == PILOT)}


def cmd_run(a):
    J = compute(a)
    reads = page_reads()["faults"]   # line 46 of the check lets three files of another page through because this page reads none of them
    if reads:
        raise SystemExit(f"STOP: this page's scripts read, import or name a file of another page that the check takes as not read: {reads[:3]}")
    page = render(J)  # before any file is opened
    os.makedirs(a.out, exist_ok=True)
    json.dump(J, open(os.path.join(a.out, "calibration.json"), "w"), indent=1)
    open(os.path.join(a.out, "calibration.md"), "w").write(page)
    print(page)
    print("\n".join(brief(J)))


def brief(J):
    """the main results once more, in a few lines, after the page"""
    R, OV, EX = J["rule"], J["overlap"], J["expectations"]
    f = lambda m, x: f"{x:+,d}" if m in COUNTS else f"{x:+.2f}"  # noqa: E731
    g = lambda m, x: f"{x:,d}" if m in COUNTS else f"{x:.2f}"  # noqa: E731
    out = ["", "IN SHORT", "identity: the list fitted on the unchanged copy of the scores equals the final list in every array of every structure: "
           + str(all(v for t in J["identity"].values() for k, v in t.items() if k != "placed")),
           f"pilot values reproduced: {J['pilot']['reproduced']}" + ("" if J["pilot"]["reproduced"] else f" {J['pilot']}"),
           "paired differences (halved list minus final list of the same run): d of runs 1, 2, 3 | mean | gap G | verdict | factor 0.65 minus final list, run 1"]
    out += [f"  {name}: {', '.join(f(m, x) for x in R[m]['d'])} | {R[m]['mean']:+.2f} | {g(m, R[m]['G'])} | {R[m]['verdict']} | {f(m, R[m]['d_0.65'])}" for m, name, _ in ALL_MEASURES]
    out += [f"overlap of the {J['settings']['placed']:,} waters, first list against second list: identical grid points | with a water of the second list within {J['settings']['MATCH_R']} A"]
    out += [f"  {k}: {v['all']['identical']:,} ({100 * v['all']['identical'] / v['all']['placed']:.1f} %) | {v['all']['within']:,} ({100 * v['all']['within'] / v['all']['placed']:.1f} %)" for k, v in OV.items()]
    out += ["expectations: " + ", ".join(f"{k} {HELD[0] if EX[k]['held'] else HELD[1]}" for k in ("F1", "F2", "F3", "F4", "F5", "F6", "forecast", "F7", "F8"))]
    NM, GN, TS = J["ninesmi_more"], J["gain"], J["training_sets"][TARGET]
    line = lambda r, whole=False: (", ".join(f"{x:+,d}" if whole else f"{x:+.2f}" for x in r["d"]) + f" | {r['mean']:+.2f} | " + (f"{r['G']:,d}" if whole else f"{r['G']:.4f}") + f" | {r['verdict']}")  # noqa: E731
    out += ["9SMI in other ways of counting (after the lists were seen; not part of the rule): d of runs 1, 2, 3 | mean | gap G | what the same rule would say",
            "  as committed: " + line(NM["rows"]["committed"]) + f"  (G minus the size of the mean: {NM['margin']:.4f})", "  % of all new waters: " + line(NM["rows"]["of_new"]),
            "  number of confirmed waters: " + line(NM["rows"]["confirmed"], True), "  gap from the three final runs alone: " + line(NM["rows"]["gap_of_three_runs"])]
    out += [f"  lists cut to {int(n):,}: " + line(r) for n, r in NM["cuts"].items()]
    out += [f"  one confirmed water fewer or more in one list turns the verdict in {NM['one_water_turn']} of {len(NM['one_water'])} cases: "
            + "; ".join(f"{r['list']} {r['with']} for {r['confirmed']}" for r in NM["one_water"] if r["verdict"] != NM["rows"]["committed"]["verdict"])]
    out += ["  waters only one list has (new / comparable / confirmed / %), halved | final: " + "; ".join(
        f"run {k} {key}: " + " | ".join(f"{c['new']}/{c['comparable']}/{c['on']}/{c['share']:.1f}" for c in (v[key]["halved"], v[key]["final"])) for k, v in NM["only"].items() for key in ONLY)]
    out += [f"  the waters the cut leaves out of the published list of {TARGET}: {NM['cut_off']['placed']} placed, {NM['cut_off']['new']} new, {NM['cut_off']['comparable']} comparable, {NM['cut_off']['on']} confirmed"]
    out += ["share of the gain reached by halving (as output, halved, at the best factor, %): " + "; ".join(
        f"run {k}: single {g['single']['ce']:.4f} {g['single']['ce_half']:.4f} {g['single']['ce_best']:.4f} {100 * g['single']['share']:.1f}, "
        f"average {g['average']['ce']:.4f} {g['average']['ce_half']:.4f} {g['average']['ce_best']:.4f} {100 * g['average']['share']:.1f}" for k, g in GN.items())
        + f"; networks worse halved: {J['all']['ce_worse_halved']} of {J['all']['n']}"]
    out += ["final second stage with only the halved p in the order (identical | within): " + "; ".join(
        f"run {k + 1}: {v['all']['identical']:,} ({100 * v['all']['identical'] / v['all']['placed']:.1f} %) | {v['all']['within']:,} ({100 * v['all']['within'] / v['all']['placed']:.1f} %)" for k, v in enumerate(J["order_only"].values()))
        + f"; with the unhalved p the final list comes back: {all(J['order_only_control'].values())}"]
    out += [f"training set with {TARGET} held out: {TS['points']:,} points, {TS['waters']:,} waters = {TS['deposited']:,} deposited + {TS['carried']:,} carried; mix files of the same four structures: {TS['mix_points']:,} points"]
    sm = J["group"]["stored_model"]
    out += [f"stored model: Keras {sm['keras_version']}, largest sum of a pair of weights {sm['sum_max_abs']:.2e}, largest weight {sm['weight_max_abs']:.4f}, biases {sm['bias'][0]:+.6f} {sm['bias'][1]:+.6f}" if sm else
            "stored model: not read (no --dowserpy)"]
    # ---- counted after the second review
    GB, BY, LLs, SE = J["gain_both"], J["gain_by_structure"], J["own_last_layers"], J["ninesmi_only_se"]
    out += ["AFTER THE SECOND REVIEW", "share of the gain reached by halving, % (runs 1, 2, 3), single networks | five-network average: " + "; ".join(
        f"{name}: " + " | ".join(", ".join(f"{100 * GB[k][conv][who]['share']:.1f}" for k in GB) for who in ("single", "average")) for conv, name in CONVENTIONS)]
    out += ["by held-out structure (networks worse halved; share for the five networks of a run together, runs 1 to 3 | for their average): " + "; ".join(
        f"{p} {v['ce_worse_halved']} of {v['networks']}: " + " | ".join(", ".join(f"{100 * v['runs'][k][who]['share']:.1f}" for k in v["runs"]) for who in ("single", "average")) for p, v in BY.items())]
    out += ["networks worse halved: " + ", ".join(f"{w['pid']} run {w['run']} seed {w['seed']}" for w in J["worse_halved"])]
    out += [f"training set with {TARGET} held out, its empty points: {TS['mix_empty_kept']:,} of the mix files' {TS['mix_empty']:,} found again, {TS['mix_empty_replaced']:,} replaced, {TS['empty_new']:,} not in the mix files; "
            f"{TS['deposited']:,} + {TS['carried']:,} + {TS['mix_empty_kept']:,} + {TS['empty_new']:,} = {TS['deposited'] + TS['carried'] + TS['mix_empty_kept'] + TS['empty_new']:,}"]
    out += ["waters only one list has, halved minus final (difference, its standard error, the difference in standard errors): " + "; ".join(
        f"run {k} {key}: {v[key]['d']:+.2f} {v[key]['se']:.2f} {v[key]['in_se']:+.2f}" for k, v in SE.items() for key in ONLY) + f"; definition B within A: {all(v['B_in_A'] for v in SE.values())}"]
    out += [f"last layers of the {LLs['networks']} networks: largest sum of a pair of weights {LLs['weight_sum_max_abs'][0]:.3e} to {LLs['weight_sum_max_abs'][1]:.4f} (median {LLs['weight_sum_max_abs'][2]:.5f}), "
            f"sum of the biases {LLs['bias_sum_abs'][0]:.3e} to {LLs['bias_sum_abs'][1]:.4f}, largest weight {LLs['weight_max_abs'][0]:.3f} to {LLs['weight_max_abs'][1]:.3f}; "
            f"{LLs['pass']} of {LLs['networks']} pass the bound of the stored model's test"]
    out += ["made-up data, largest sum of a pair of last-layer weights at the start -> at the end: " + "; ".join(
        f"seed {r['seed']} head {r['head']}: {r['pairs']['start']['weight_sum_max_abs']:.4f} -> {r['pairs']['end']['weight_sum_max_abs']:.4f} (largest change {r['pairs']['weight_sum_change_max_abs']:.2e})"
        for r in J["toy"]["rows"] if "pairs" in r)]
    return out


# ----------------------------------------------------------------------------- the page
TOL, TOL_T = 1e-7, 2e-5   # how far the check's own value may lie from a printed number before rounding: any number; a best factor (two root finders)
BETTER_UP = ("found", "map_found", "new_density", "deposited_poor_found", "map_poor_found", "share_9smi")  # measures where more is better


class Num:
    """a number of the page: its value, how it is printed, and how far the check's own value may lie from the printed one before rounding"""
    __slots__ = ("v", "fmt", "tol")

    def __init__(self, v, fmt, tol):
        self.v, self.fmt, self.tol = v, fmt, tol


def N(v, fmt=",d", tol=None):
    whole = fmt.endswith("d")
    return Num(int(round(v)) if whole else float(v), fmt, (0.0 if whole else TOL) if tol is None else tol)


def NT(v, fmt=".4f"):
    """a best factor"""
    return Num(float(v), fmt, TOL_T)


def show(x):
    return format(x.v, x.fmt).replace("-", "−") if isinstance(x, Num) else x


def P(template, *items):
    """a line of the page as parts: the words of the template, and at each {} a number (Num), a word or a list of parts"""
    pieces = template.split("{}")
    assert len(pieces) == len(items) + 1, (template, len(items))
    out = [pieces[0]]
    for it, s in zip(items, pieces[1:]):
        out += (list(it) if isinstance(it, list) else [it]) + [s]
    return out


def glue(parts, sep):
    out = []
    for k, p in enumerate(parts):
        out += ([sep] if k else []) + (list(p) if isinstance(p, list) else [p])
    return out


def pc(x, n, fmt=".1f"):
    return N(100.0 * x / n, fmt)


def code(text):
    return "`" + text + "`"


def f_items(Q):
    """the six items of the sentence F1-F6 and its forecast, the first sentence of F7, and F8: cut out of the committed sentences, not reworded"""
    m = re.match(r"F1-F6: (none of the seven measures moves) \((.*?)\)\. (Forecast size of the mean d for deposited waters found: within 15 either way)\.$", Q["F1-F6:"])
    items = m.group(2).split(", ") if m else []
    if not m or len(items) != 6:
        raise SystemExit("the committed sentence F1-F6 does not read as six items and a forecast")
    return {"items": items, "none": m.group(1), "forecast": m.group(3), "F7": Q["F7:"][len("F7: "):].split(". For scale:")[0], "F7_scale": "For scale:" + Q["F7:"].split(". For scale:")[1],
            "F8": Q["F8:"][len("F8: "):].rstrip(".")}


def page(D):
    """the page as lines; each line is (kind, parts), a part is a word string or a Num. render() prints them; the check holds its own numbers against them"""
    L, n_tab, tn = [], [0], {}
    S, T, V, R, OV = D["settings"], D["toy"], D["values"], D["rule"], D["overlap"]
    GN, NM, TS, OO = D["gain"], D["ninesmi_more"], D["training_sets"], D["order_only"]
    GB, BY, LLs, SE = D["gain_both"], D["gain_by_structure"], D["own_last_layers"], D["ninesmi_only_se"]   # added after the second review
    r1, half = N(S["MATCH_R"], ".1f"), N(0.5, ".1f")

    def add(kind, parts):
        L.append((kind, parts if isinstance(parts, list) else [parts]))

    def para(*a):
        add("p", P(*a))
        add("blank", [""])

    def h2(text):
        add("h", ["## " + text])
        add("blank", [""])

    def table(above, head, rows, below, key):
        """key: the name by which other lines of the page refer to this table (written §key§, replaced by 'Table N' at the end)"""
        n_tab[0] += 1
        tn[key] = n_tab[0]
        add("above", [f"**Table {n_tab[0]}.** "] + above)
        add("blank", [""])
        add("head", ["| " + " | ".join(head) + " |"])
        add("sep", ["|" + "---|" * len(head)])
        for r in rows:
            assert len(r) == len(head), (n_tab[0], len(r), len(head))
            add("row", ["| "] + glue(r, " | ") + [" |"])
        add("blank", [""])
        add("below", ["What to take from it: "] + below)
        add("blank", [""])

    mlh = lambda v, f=".4f", n=N: P("{} ({} to {})", n(v[0], f), n(v[1], f), n(v[2], f))  # noqa: E731  mean (lowest to highest)
    toy = {(r["seed"], r["head"]): r for r in T["rows"]}
    seeds = T["settings"]["seeds"]
    A, PR, PO = D["all"], D["per_run"], D["pooled"]
    hv = [OV[pair_name(HALF_LABELS[k - 1], f"final list, run {k}")]["all"] for k in (1, 2, 3)]
    same_pct, near_pct = [100.0 * o["identical"] / o["placed"] for o in hv], [100.0 * o["within"] / o["placed"] for o in hv]
    moved = [(m, name, R[m]["verdict"]) for m, name, _ in ALL_MEASURES if R[m]["verdict"] != VERDICT[2]]
    signed = [(m, name) for m, name, _ in ALL_MEASURES if R[m]["one_sign"] and R[m]["verdict"] == VERDICT[2]]   # one sign, mean not above G
    said = glue([f"{name} {v}" for _, name, v in moved], "; ")

    # ------------------------------------------------------------------ lead
    add("h", ["# The networks' p is over-confident: by how much, and would a halved p change the water list?"])
    add("blank", [""])
    r9, measures_ = R[M9[0]], [m for m, _, _ in ALL_MEASURES]
    big = [(m, x) for m in measures_ for x in R[m]["d"] if abs(x) > R[m]["G"]]          # single differences larger than their gap
    big_m = [m for m in measures_ if any(b == m for b, _ in big)]
    mixed = [m for m in big_m if not R[m]["one_sign"]]
    ece_worse = sum(GN[k]["average_ece"][1] > GN[k]["average_ece"][0] for k in GN)    # runs in which the five-network average has a higher calibration error halved
    pct = lambda x: N(100.0 * x, ".0f")  # noqa: E731
    pct1 = lambda x: N(100.0 * x, ".1f")  # noqa: E731
    scale = lambda nm: 100.0 * OV[nm]["all"]["identical"] / OV[nm]["all"]["placed"]  # noqa: E731
    runs = [scale(pair_name(REF_LABELS[i], REF_LABELS[j])) for i, j in ((0, 1), (0, 2), (1, 2))]
    ways = [NM["rows"][k] for k in ("of_new", "confirmed", "gap_of_three_runs")] + [NM["cuts"][n] for n in NM["cuts"]]   # the other ways of counting; the one-water rows are not among them
    says = [sum(r["verdict"] == v for r in ways) for v in VERDICT]
    said_ways = P("{} say {}, {} say {} and {} say {}", N(says[1]), VERDICT[1], N(says[2]), VERDICT[2], N(says[0]), VERDICT[0])
    top = max(CI_IDS, key=lambda p: BY[p]["ce_worse_halved"])   # the held-out structure with the most networks that are worse halved
    rest_worse, rest_nets = sum(BY[p]["ce_worse_halved"] for p in CI_IDS if p != top), sum(BY[p]["networks"] for p in CI_IDS if p != top)
    up = [name for m, name, v in moved if v == VERDICT[0] and m in BETTER_UP]
    way = "fell in all three runs" if all(x < 0 for x in r9["d"]) else "rose in all three runs" if all(x > 0 for x in r9["d"]) else "went both ways in the three runs"
    # added after the second review (T-24): the record of Keras 2.10.0 (None without keras2.json), its part on the stored model (None if that model is not shown), and the two versions as the page prints them
    R2, m2 = k2_parts(D)
    v3, v2 = code(T["keras"]), code(R2["versions"]["keras"]) if R2 else None
    MR = D.get("mirror")   # added after the third review (T-26): the mirror-image test (None without mirror.json)

    def mr_said():
        """the counts of the three questions of the rule and what the rule allows the page to say of them: the same words in every place that speaks of it"""
        cnt = lambda n: [N(MR["rule"][n]["pass"]), N(MR["rule"][n]["seeds"])]  # noqa: E731
        return P("Fresh networks were trained under the first pairing. With the learning rate held, {} of {} seeds pass the bound of the stored model's test; with the rate lowered half way, "
                 "{} of {}; with it lowered after few steps, {} of {}. {} (§mr_rule§).", *cnt("S1"), *cnt("S2"), *cnt("S3"), mr_clause(MR)) + [" "] + mr_beside()

    def mr_reached():
        """from how many steps on the seeds of arm A pass: the same words in the qualification and in the paragraph on what stands beside the rule"""
        A, n = MR["beside"]["A"], MR["beside"]["seeds"]
        if not A["all_from"]:
            return P("{} of {} seeds pass at the last reading, so there is no step count from which on all pass", N(A["pass_last"]), N(n))
        before = [P("{} of {} at {} steps", N(c["pass"]), N(n), N(c["steps"])) for c in ([A["last_none"]] if A["last_none"] else []) + A["partial"]]
        return P("all {} seeds pass from {} steps on", N(n), N(A["all_from"]["steps"])) + (([" ("] + glue(before, ", ") + [")"]) if before else [])

    def mr_beside():
        """what is to be read with the rule's sentence wherever that sentence stands (added after the fourth review, T-26): one function, from the record. At which rate and with which
        inputs the steps of the test were made; from how many steps on all seeds of arm A pass; what the two arms beside the rule give, with what they are; what that allows
        (mr_so); and that the stored model's rates are not known. Where S4 does not hold, that stands first: the rule does not tie its sentence to S4"""
        Bs, MS_, m2_ = MR["beside"], MR["record"]["settings"], k2_parts(D)[1]
        O_ = m2_["optimizer"] if m2_ and m2_["optimizer"]["steps"] is not None else None
        n, a, l, u = Bs["seeds"], Bs["A"]["pass_last"], Bs["L"]["pass"], Bs["U"]["pass"]
        rate, low = (lambda: N(MS_["rate"], ".4f")), (lambda: N(MS_["rate_low"], ".5f"))  # noqa: E731
        out = [] if MR["rule"][MR_CARRY[0]]["holds"] else P("{} does not hold in this record; the rule does not tie its sentence to {}. ", MR_CARRY[0], MR_CARRY[0])
        out += P("To be read with it ({}, {}): the steps of the test were steps at a learning rate of {} with scaled inputs. In arm A {}. ", T26F, T26, rate(), mr_reached())
        out += P("Two arms beside the rule were added after that review. The reviewer had run both and reported the outcome before they were run for the record, so their outcome was known beforehand: "
                 "they are a described extra, not a test under a rule fixed in advance. "
                 "Arm L, the first pairing at a rate of {} from the first step" + (", the rate that the stored model's file holds," if O_ and Bs["L"]["rate"] == O_["learning_rate"] else "") +
                 " for {} steps: {} of {} seeds pass. Arm U, arm A's schedule with the inputs unscaled: {} of {} seeds pass. ", low(), N(Bs["L"]["last"]["steps"]), N(l), N(n), N(u), N(n))
        so = mr_so(a, l, u, n)
        out += (P("So in these runs it is steps at a rate like {} with scaled inputs that were enough, not the step count alone. ", rate()) if so == "rate" else
                P("So in these runs it is steps at a rate like {} that were enough, with scaled inputs and with unscaled ones, not the step count alone. ", rate()) if so == "rate_any_inputs" else
                P("So in these runs that step count was enough at either rate. ") if so == "count" else
                P("So in these runs steps at a rate of {} were enough in every seed, and as many steps at {} in only {} of {}. ", rate(), low(), N(l), N(n)) if so == "mixed" else
                P("So in these runs steps at a rate of {} were enough in {} of {} seeds, and as many steps at {} in {} of {}. ", rate(), N(a), N(n), low(), N(l), N(n)))
        return out + ["At which rates and for how long the stored model was trained is not known" + (": its file holds only the last rate." if O_ else ".")]

    def mr_shows(where):
        """what the test shows and what it does not, by its counts (mr_enough): a wording for each side, in the item below the lead and the limit ('item') and in the paragraph on it"""
        side, k, m = mr_enough(MR)
        if where == "item":
            return (["The test shows what is enough for such a last layer, not how the stored model was trained."] if side == "enough" else
                    [f"No fresh network of the test passes: it does not show what is enough for such a last layer, nor how the stored model was trained ({T26F_WORDED}, {T26})."] if side == "none" else
                    P("{} of the {} fresh networks under the first pairing pass, and no arm in all of its seeds: the test shows what was enough in those runs, not what is enough in every run, "
                      "and not how the stored model was trained (" + f"{T26F_WORDED}, {T26}).", N(k), N(m)))
        return (["So the test shows what is enough for a last layer that exact; it does not show how the stored model was trained. "] if side == "enough" else
                [f"No fresh network of the test has a last layer that exact. So the test does not show what is enough for one, and it does not show how the stored model was trained ({T26F_WORDED}, {T26}). "]
                if side == "none" else
                P("{} of the {} fresh networks under the first pairing have a last layer that exact, and no arm has one in all of its seeds. "
                  "So the test shows what was enough in those runs, not what is enough in every run; it does not show how the stored model was trained (" + f"{T26F_WORDED}, {T26}). ", N(k), N(m)))
    toy2 = {(r["seed"], r["head"]): r for r in R2["toy"]["rows"]} if R2 else {}
    tested = (P("this was tested for a softmax named by the string {} as the layer's {}, with Keras {}, the version installed here, and with Keras {}", code('"softmax"'), code("activation"), v3, v2) +
              ([", the version that saved the group's stored model"] if D["group"]["stored_model"] else [])) if R2 else P("this was tested with Keras {}, the version installed here", v3)
    # the lead: at most six sentences, no part between two full stops or semicolons above 40 words (the check counts both); the numbers that do not fit stand in the list below it
    lead = P("Each first-stage network gives a point a number p: its estimate of the probability that a point of its training set is labelled a water, not the chance that a grid point or a listed water is real. "
             "This p is too sure of itself: the output layer and the loss are paired so that its log-odds, the logarithm of p over one minus p, come out about twice what training fitted; "
             "on made-up data with a known answer, halving them gives the true probability back; {}. "
             "On the {} real networks, each judged on the structure it never saw, the factor that fits the log-odds best is not one half but {} to {}; "
             "halving reaches only part of the possible gain in cross-entropy, and for the five-network average the pipeline uses it can be worse than the output as it is. ",
             tested, N(A["n"]), NT(A["t"][1], ".2f"), NT(A["t"][2], ".2f"))
    shares = P("it shares {} to {} % of its grid points with the final list of its run. ", N(min(same_pct), ".1f"), N(max(same_pct), ".1f"))
    if not moved:
        lead += P("A water list made with the halved p did not shift consistently in any of the {} measures by the rule fixed beforehand; ", N(len(ALL_MEASURES))) + shares
    else:
        lead += ["A water list made with the halved p differs from the final list by the rule fixed beforehand ("] + said + ["); "] + shares
    lead += P("The 9SMI test, the share of 7R44's comparable new waters that the better-resolved structure 9SMI confirms, {} and by the rule ", way)
    lead += P("did not move, by {} of a point; ", N(NM["margin"], ".2f")) if r9["verdict"] == VERDICT[2] else [r9["verdict"] + "; "]
    lead += P("counted afterwards in {} other ways, ", N(len(ways))) + said_ways + [". "]
    lead += (["By the rule, nothing on this page favours the halved p for the list, and nothing of the final pipeline changes: this is a side comparison."] if not up else
             ["By the rule the halved p gives a better list for " + ", ".join(up) + " and for nothing else, and nothing of the final pipeline changes: this is a side comparison."])
    add("p", lead)
    add("blank", [""])
    # ------------------------------------------------------------------ the results behind the lead, with their numbers
    sm0 = D["group"]["stored_model"]
    slope = lambda h: [toy[(s_, h)]["slope"] for s_ in seeds]  # noqa: E731
    three = lambda conv, who: glue([pct1(GB[k][conv][who]["share"]) for k in ("1", "2", "3")], ", ")  # noqa: E731
    items = [P("Made-up data with a known answer: with the pairing of the networks the log-odds of the output are {} to {} times the true ones, and halved they give the cross-entropy of the true probability "
               "to within {}; with the two other pairings they are {} to {} times the true ones (§toy§).", N(min(slope("1")), ".2f"), N(max(slope("1")), ".2f"),
               N(max(abs(toy[(s_, "1")]["ce_halved"] - toy[(s_, "1")]["ce_true"]) for s_ in seeds), ".4f"), N(min(slope("2") + slope("3")), ".2f"), N(max(slope("2") + slope("3")), ".2f")),
             P("The {} networks: the best factor is {} to {}, where one half is the theory and one means that p is right as it is; {} of the {} have a higher cross-entropy halved than as output, "
               "{} of the {} networks judged on {} and {} of the {} judged on the other structures (§gain_by§).", N(A["n"]), NT(A["t"][1], ".2f"), NT(A["t"][2], ".2f"), N(A["ce_worse_halved"]), N(A["n"]),
               N(BY[top]["ce_worse_halved"]), N(BY[top]["networks"]), top, N(rest_worse), N(rest_nets)),
             ["The share of the possible gain in cross-entropy that halving reaches, in runs 1, 2 and 3 (below zero: worse than the output as it is), compared like with like. "
              "All predictions of a run taken together, with one best factor: "] + three("together", "single") + [" % for single networks and "] + three("together", "average") +
             [" % for the five-network average. Unweighted means over the five structures, each with its own best factor: "] + three("own", "single") + [" % for single networks and "] +
             three("own", "average") + [" % for the five-network average (§gain§)."],
             P("The calibration error of the five-network average is higher halved in {} of the {} runs (§ens§).", N(ece_worse), N(len(GN))),
             (P("By the rule fixed beforehand none of the {} measures moved. ", N(len(ALL_MEASURES))) if not moved else ["By the rule fixed beforehand, "] + said + ["; no other measure moved. "]) +
             P("{} of the {} single differences are larger than the gap between the reference lists; they lie in {} measures, and in {} of these the signs of the three differences disagree (§paired§).",
               N(len(big)), N(3 * len(ALL_MEASURES)), N(len(big_m)), N(len(mixed))),
             P("A halved list shares {} to {} % of its grid points with the final list of its run: fewer than a second stage fitted again with other seeds leaves ({} %) and more than a full new run ({} to {} %); "
               "{} to {} % of its waters have a water of the final list within {} Å (§same§ and §near§).", N(min(same_pct), ".1f"), N(max(same_pct), ".1f"),
               N(scale(pair_name(REF_LABELS[0], REF_LABELS[3])), ".1f"), N(min(runs), ".1f"), N(max(runs), ".1f"), N(min(near_pct), ".1f"), N(max(near_pct), ".1f"), r1),
             P("9SMI: the three differences are {}, {} and {} points, a mean of {} against a gap of {}, so by the rule the share ", *[N(x, "+.2f") for x in r9["d"]], N(r9["mean"], "+.2f"), N(r9["G"], ".2f")) +
             (P("did not move, by {} of a point. ", N(NM["margin"], ".2f")) if r9["verdict"] == VERDICT[2] else [r9["verdict"] + ". "]) +
             P("Counted after the lists had been seen, and not part of the rule: of {} other ways of counting, ", N(len(ways))) + said_ways +
             P(", and one confirmed water fewer or more in one of the {} lists turns the verdict in {} of the {} possible cases (§smi_more§).", N(len(NM["lists"])), N(NM["one_water_turn"]), N(len(NM["one_water"])))]
    if sm0:
        items.append(P("The model stored with the pipeline: its file records the same pair of output layer and loss, and the two columns of its last layer are mirror images to within {} "
                       "(the largest sum of a pair of weights). That fits the first pairing; it is far more exact than in the {} networks trained here under that pairing ({} to {}" +
                       ("), and why is not known from this page (§model§)." if not MR else
                        "; §model§). A test of this was added after the third review ({}). {} {}"),
                       N(sm0["sum_max_abs"], ".8f"), N(LLs["networks"]), N(LLs["weight_sum_max_abs"][0], ".6f"), N(LLs["weight_sum_max_abs"][1], ".2f"), *([T26, mr_said(), mr_shows("item")] if MR else [])))
    if R2:
        cases = k2_cases(R2, m2)
        sl2 = lambda h: [toy2[(s_, h)]["slope"] for s_ in seeds]  # noqa: E731
        ctl, wys = k2_control(R2), k2_ways(R2)
        w_yes, w_no = ([w for w in R2["fresh"]["ways"] if w["made_by_keras_softmax_function"] is f_] for f_ in (True, False))
        items.append(P("Keras {}{}, read and run after the second review ({}): its source takes the same path as that of Keras {} (§keras2§); run, its own loss for this pair of output layer and loss is the loss "
                       "with a sigmoid on each raw output in all {} cases tried, within {} of that loss worked out by hand and more than {} from every loss worked out from p (§k2loss§ and §k2toy§); "
                       "on the made-up data it gives log-odds {} to {} times the true ones under the first pairing and {} to {} times under the matching loss (§k2toy§); "
                       "and this holds where Keras's own softmax activation function made the output, which is what the string {} names in your script and in this project's script (§pairing§): "
                       "of {} ways of writing the last layer that were run with the same weights, the {} in which that function made the output give this loss, whether the softmax is the layer's {} or "
                       "a layer of its own, and the {} others give the loss worked out from the two softmax probabilities, each within {} of that loss by hand in all {} rows, graph and eager mode "
                       "(§k2loss§; rewritten in the fix round after the review of {}).",
                       v2, ", the version that saved the stored model" if sm0 else "", T24, v3, N(len(cases)), N(round_up(max(abs(k - h) for _, k, h, _, _ in cases), 6), ".6f"),
                       N(round_down(min(abs(k - o) for _, k, _, others_, _ in cases for o in others_), 2), ".2f"), N(min(sl2("1")), ".2f"), N(max(sl2("1")), ".2f"), N(min(sl2("2")), ".2f"), N(max(sl2("2")), ".2f"),
                       code('"softmax"'), N(len(R2["fresh"]["ways"])), N(len(w_yes)), code("activation"), N(len(w_no)),
                       N(round_up(max(abs(c[4] - c[5]) for c in wys), 6), ".6f"), N(len(wys)), T24))
    add("p", ["The results behind these sentences, with their numbers (a number counted after the second review is marked as such where its table or paragraph stands):"])
    add("blank", [""])
    for it in items:
        add("p", ["- "] + it)
    add("blank", [""])

    # ------------------------------------------------------------------ 1 what goes wrong
    h2("1. What goes wrong: the output layer and the loss do not match")
    para("The last layer of each network has two raw outputs, one for water and one for empty. Softmax turns them into p, and the log-odds of p are the difference of the two raw outputs. "
         "The loss named binary cross-entropy is meant for one output. Given two, the installed Keras does not look at p: it takes the two raw outputs and puts each through a sigmoid of its own. "
         "Training therefore makes each raw output, alone, the log-odds of its own label. The two become mirror images, and their difference, the log-odds of p, is twice what was fitted.")
    para("Three terms. Log-odds are another way to write a probability: the logarithm of p divided by one minus p. Halving them pulls p towards one half: a p of {} becomes {}, a p of {} becomes {}. "
         "Cross-entropy is the score that training makes small: the mean of minus the logarithm of the probability given to what was seen. Lower is better, and the true probabilities have the lowest. "
         "The best factor is the one number t for which sigmoid(t × log-odds) has the lowest cross-entropy: one means p is right as it is, one half means the log-odds are doubled.",
         N(0.9, ".1f"), N(sg(logit(0.9) / 2), ".2f"), N(0.99, ".2f"), N(sg(logit(0.99) / 2), ".3f"))

    def toy_table():
        rows = [[T["heads"][h], N(s, "d"), N(toy[(s, h)]["slope"], ".4f"), N(toy[(s, h)]["ce_output"], ".4f"), N(toy[(s, h)]["ce_halved"], ".4f"), N(toy[(s, h)]["ce_true"], ".4f"), NT(toy[(s, h)]["t"])]
                for h in T["heads"] for s in seeds]
        table(P("Made-up data with a known answer ({} training points and {} fresh points; x drawn from a normal distribution of spread {}; the true probability of the label is sigmoid(x), so x is the true log-odds): "
                "three output layers, two seeds each, judged on the fresh points.", N(T["settings"]["n"]), N(T["settings"]["n"]), N(T["settings"]["sd_x"], ".1f")),
              ["output layer and loss", "seed", "slope of the output's log-odds on the true log-odds", "cross-entropy of the output", "cross-entropy, log-odds halved", "cross-entropy of the true probability", "best factor"],
              rows, ["only the first pairing, the project's and the group's, doubles the log-odds (slope about two, best factor about one half): halved, its cross-entropy is that of the true probability, "
                     "and the two other pairings are right as they are."], "toy")

    toy_table()
    table(["What Keras itself reports as the loss on the fresh points, beside two losses computed by hand from the same network, and how closely the two raw outputs mirror each other: "
           "the first pairing, and the same layer with the loss that matches it."],
          ["output layer and loss", "seed", "Keras's own loss", "by hand: mean of the two raw outputs' own sigmoid cross-entropies", "by hand: cross-entropy of the output p", "correlation of the two raw outputs",
           "largest size of their sum", "spread of their sum", "spread of their difference"],
          [[T["heads"][h], N(s, "d"), N(toy[(s, h)]["keras_loss"], ".4f", 5e-6), N(toy[(s, h)]["two_sigmoid_ce"], ".4f"), N(toy[(s, h)]["ce_output"], ".4f"), N(toy[(s, h)]["mirror"]["corr"], "+.4f"),
            N(toy[(s, h)]["mirror"]["sum_max_abs"], ".4f"), N(toy[(s, h)]["mirror"]["sum_sd"], ".4f"), N(toy[(s, h)]["mirror"]["diff_sd"], ".4f")] for h in ("1", "2") for s in seeds],
          ["for the first pairing Keras's loss is the mean of the two per-output sigmoid losses, not the cross-entropy of the output p, and the two raw outputs are mirror images "
           "(their sum stays near zero while their difference is wide); with the matching loss Keras's loss is the cross-entropy of p, and the two raw outputs do not mirror each other."], "mirror")

    # ------------------------------------------------------------------ 2 the real networks
    h2("2. How far off the real networks are")
    para("Each of the {} networks is judged on the test points of the structure it never saw: five structures held out in turn, three runs of five networks each. "
         "The {} rows, network by network, are in {}; the tables below sum them up.", N(A["n"]), N(A["n"]), code("calibration.json"))
    pts = D["points"]
    table(P("The test points of each held-out structure: its deposited internal waters (label water) and random empty cavity grid points at least {} Å from every deposited water (label empty).", N(S["neg_excl"], ".1f")),
          ["held-out structure", "test points", "deposited internal waters", "random empty points", "share of waters", "nearest deposited water to an empty point (Å)"],
          [[p, N(pts[p]["points"]), N(pts[p]["waters"]), N(pts[p]["empty"]), N(pts[p]["share"], ".4f"), N(pts[p]["empty_to_water_min"], ".2f")] for p in CI_IDS] +
          [["all five", N(pts["all"]["points"]), N(pts["all"]["waters"]), N(pts["all"]["empty"]), N(pts["all"]["share"], ".4f"), "–"]],
          P("about four test points in ten are waters (share {}) and every empty point is far from every water: this mix is much richer in waters, and easier, than the cavity grid.", N(pts["all"]["share"], ".2f")), "points")
    para("Two more measures are used beside the cross-entropy. The Brier score is the mean squared distance between p and the label (one for water, zero for empty); lower is better. "
         "The calibration error sorts the points into ten equal bins of p, compares in each bin the mean p with the share of waters found there, and averages the gaps, weighted by the size of the bin; zero is perfect.")
    table(P("The {} networks of each run on their held-out test points: mean (lowest to highest) of each measure, with p as output and with its log-odds halved.", N(PR["1"]["n"])),
          ["run", "cross-entropy, as output", "cross-entropy, halved", "best factor", f"networks with a best factor of {T_LO} to {T_HI}", "Brier score, as output", "Brier score, halved",
           "calibration error, as output", "calibration error, halved", "networks better when halved: cross-entropy", "Brier score", "calibration error"],
          [[f"run {k}", mlh(PR[k]["ce"]), mlh(PR[k]["ce_half"]), mlh(PR[k]["t"], ".4f", NT), P("{} of {}", N(PR[k]["t_near_half"]), N(PR[k]["n"])), mlh(PR[k]["brier"]), mlh(PR[k]["brier_half"]),
            mlh(PR[k]["ece"]), mlh(PR[k]["ece_half"]), P("{} of {}", N(PR[k]["ce_better_halved"]), N(PR[k]["n"])), P("{} of {}", N(PR[k]["brier_better_halved"]), N(PR[k]["n"])),
            P("{} of {}", N(PR[k]["ece_better_halved"]), N(PR[k]["n"]))] for k in ("1", "2", "3")],
          P("{} of the {} networks have a best factor below one ({} to {}), so p is over-confident in all of them; halving lowers the cross-entropy of {} networks, "
            "but only {} have a best factor of {} to {}, near the theory's one half.", N(A["t_below_one"]), N(A["n"]), NT(A["t"][1]), NT(A["t"][2]), N(A["ce_better_halved"]), N(A["t_near_half"]), N(T_LO, ".1f"), N(T_HI, ".1f")),
          "per_run")
    table(P("The {} networks of a run taken together ({} predictions per run): one cross-entropy, one best factor and one calibration error for all of them.", N(PR["1"]["n"]), N(PO["1"]["n"])),
          ["run", "predictions", "share of waters", "cross-entropy, as output", "cross-entropy, halved", "best factor", "calibration error, as output", "calibration error, halved"],
          [[f"run {k}", N(PO[k]["n"]), N(PO[k]["share"], ".4f"), N(PO[k]["ce"], ".4f"), N(PO[k]["ce_half"], ".4f"), NT(PO[k]["t"]), N(PO[k]["ece"], ".4f"), N(PO[k]["ece_half"], ".4f")] for k in ("1", "2", "3")],
          P("one factor for all networks would be {} to {}: between one half (the theory) and one (the output as it is), and nearer one half.", NT(min(PO[k]["t"] for k in PO), ".2f"), NT(max(PO[k]["t"] for k in PO), ".2f")),
          "pooled")
    ro, rh = D["reliability"]["as output"], D["reliability"]["halved"]
    table(P("Run 1, its {} networks taken together: the predictions sorted into ten bins of p, with the mean p and the share of waters in each bin, as output and halved.", N(PR["1"]["n"])),
          ["bin of p", "as output: predictions", "mean p", "share of waters", "halved: predictions", "mean p", "share of waters"],
          [[f"{k / BINS:.1f} to {(k + 1) / BINS:.1f}", N(ro[k]["n"]), N(ro[k]["mean_p"], ".4f"), N(ro[k]["share"], ".4f"), N(rh[k]["n"]), N(rh[k]["mean_p"], ".4f"), N(rh[k]["share"], ".4f")] for k in range(BINS)],
          P("as output, the top bin says {} and {} of its points are waters; halved, the top bin says {} and {} are waters, but the lowest bin says {} where {} are waters: "
            "halving mends the confident end and goes too far at the other.", N(ro[-1]["mean_p"], ".3f"), N(ro[-1]["share"], ".3f"), N(rh[-1]["mean_p"], ".3f"), N(rh[-1]["share"], ".3f"),
            N(rh[0]["mean_p"], ".3f"), N(rh[0]["share"], ".3f")), "reliability")
    ER = D["ensembles_per_run"]
    table(["The pipeline does not use one network but the average of five; here that average is judged on the same test points, per held-out structure, in three versions: mean (lowest to highest) over the five structures."],
          ["run", "version of the five-network average", "cross-entropy", "Brier score", "calibration error", "best factor"],
          [[f"run {k}", v + (" (what the pipeline uses)" if v == ENS[0] else ""), mlh(ER[k][v]["ce"]), mlh(ER[k][v]["brier"]), mlh(ER[k][v]["ece"]), mlh(ER[k][v]["t"], ".4f", NT)] for k in ("1", "2", "3") for v in ENS],
          P("averaging five networks already removes part of the over-confidence (mean best factor {} to {} over the three runs, against {} to {} for single networks), "
            "and the two halved versions have a mean best factor of {} to {}: halving the average goes too far.",
            NT(min(ER[k][ENS[0]]["t"][0] for k in ER), ".2f"), NT(max(ER[k][ENS[0]]["t"][0] for k in ER), ".2f"), NT(min(PR[k]["t"][0] for k in PR), ".2f"), NT(max(PR[k]["t"][0] for k in PR), ".2f"),
            NT(min(ER[k][v]["t"][0] for k in ER for v in ENS[1:]), ".2f"), NT(max(ER[k][v]["t"][0] for k in ER for v in ENS[1:]), ".2f")), "ens")
    four = lambda g: [N(g["ce"], ".4f"), N(g["ce_half"], ".4f"), N(g["ce_best"], ".4f"), N(100.0 * g["share"], ".1f")]  # noqa: E731
    rng_share = lambda conv, who: (pct(min(GB[k][conv][who]["share"] for k in GB)), pct(max(GB[k][conv][who]["share"] for k in GB)))  # noqa: E731
    table(P("How much of the possible gain halving reaches: the cross-entropy as output, halved and at the best factor, and the share of the gain reached by halving, "
            "(as output − halved) divided by (as output − at the best factor), for single networks and for the five-network average the pipeline uses (halved: the mean of the five halved p), "
            "each averaged in two ways, all predictions of a run taken together with one best factor ({} predictions for single networks, {} for the average) and the unweighted mean over the five held-out structures "
            "with a best factor of its own for each network or each average; a first version of this table gave single networks in the first way only and the average in the second way only, "
            "and the two other rows were counted after the second review.", N(PO["1"]["n"]), N(GB["1"]["together"]["average"]["n"])),
          ["run", "how the run is averaged", "single networks: as output", "halved", "at the best factor", "share of the gain reached by halving (%)", "five-network average: as output", "halved", "at its best factor",
           "share of the gain reached by halving (%)"],
          [[f"run {k}", name] + four(GB[k][conv]["single"]) + four(GB[k][conv]["average"]) for k in ("1", "2", "3") for conv, name in CONVENTIONS],
          P("like with like: taken together with one best factor, halving reaches {} to {} % of the possible gain for single networks and {} to {} % for the five-network average; "
            "as unweighted means with best factors of their own, {} to {} % and {} to {} %; a share below zero means worse than the output as it is, "
            "and the calibration error of the five-network average is higher halved in {} of the {} runs (§ens§).",
            *rng_share("together", "single"), *rng_share("together", "average"), *rng_share("own", "single"), *rng_share("own", "average"), N(ece_worse), N(len(GN))), "gain")
    by_share = lambda who, ps: [100.0 * BY[p]["runs"][k][who]["share"] for p in ps for k in ("1", "2", "3")]  # noqa: E731
    others = [p for p in CI_IDS if p != top]
    below = lambda who: sum(x < 0 for x in by_share(who, [top]))  # noqa: E731  runs in which halving is worse than the output for the structure with the most such networks
    odd = [w for w in D["worse_halved"] if w["pid"] != top]
    table(P("Counted after the second review: the same share by held-out structure, for the five networks of a run on that structure taken together with one best factor and for their "
            "five-network average with its own, beside the number of the structure's {} networks that have a higher cross-entropy halved than as output and the range of their best factors.",
            N(BY[top]["networks"])),
          ["held-out structure", "networks with a higher cross-entropy halved", "best factor of its networks (lowest to highest)", "single networks, share of the gain reached by halving (%): run 1", "run 2", "run 3",
           "five-network average, share of the gain reached by halving (%): run 1", "run 2", "run 3"],
          [[p_, P("{} of {}", N(BY[p_]["ce_worse_halved"]), N(BY[p_]["networks"])), P("{} to {}", NT(BY[p_]["t"][0]), NT(BY[p_]["t"][1]))] +
           [N(100.0 * BY[p_]["runs"][k][who]["share"], ".1f") for who in ("single", "average") for k in ("1", "2", "3")] for p_ in CI_IDS],
          P("{} of the {} networks have a higher cross-entropy halved, and {} of them are networks judged on {} ({} of its {})", N(A["ce_worse_halved"]), N(A["n"]), N(BY[top]["ce_worse_halved"]), top,
            N(BY[top]["ce_worse_halved"]), N(BY[top]["networks"])) +
          ((["; the " + ("other is " if len(odd) == 1 else "others are ")] + glue([P("{}, run {}, seed {}", w["pid"], N(w["run"], "d"), N(w["seed"], "d")) for w in odd], " and ")) if odd else []) +
          P("; on {} the share is below zero in {} of the {} runs for single networks and in {} of the {} for the average, and in the {} other structures it is {} to {} % for single networks "
            "and {} to {} % for the average.", top, N(below("single")), N(len(RUN_SEEDS)), N(below("average")), N(len(RUN_SEEDS)), N(len(others)),
            N(min(by_share("single", others)), ".0f"), N(max(by_share("single", others)), ".0f"), N(min(by_share("average", others)), ".0f"), N(max(by_share("average", others)), ".0f")), "gain_by")
    MX, MP = D["mix"], D["mix_points"]
    sh = CO.SHELL
    table(P("The {} networks of run 1 on other mixes of points of the same held-out structures: each structure's deposited waters with all its sampled empty points, of which {} of the {} are near-misses "
            "({} to {} Å from a water), and that mix's two halves; the first row is the test points of §points§ again.",
            N(PR["1"]["n"]), N(sum(MP[p]["near_miss"] for p in CI_IDS)), N(sum(MP[p]["near_miss"] + MP[p]["random"] for p in CI_IDS)), N(sh[0], ".1f"), N(sh[1], ".1f")),
          ["points judged", "predictions, all networks", "share of waters", "cross-entropy, as output", "cross-entropy, halved", "best factor", f"networks with a best factor of {T_LO} to {T_HI}", "best factor, all networks together"],
          [["test points: waters and random empty points", N(PO["1"]["n"]), N(PO["1"]["share"], ".4f"), mlh(PR["1"]["ce"]), mlh(PR["1"]["ce_half"]), mlh(PR["1"]["t"], ".4f", NT),
            P("{} of {}", N(PR["1"]["t_near_half"]), N(PR["1"]["n"])), NT(PO["1"]["t"])]] +
          [[name, N(MX[name]["pooled"]["n"]), N(MX[name]["pooled"]["share"], ".4f"), mlh(MX[name]["ce"]), mlh(MX[name]["ce_half"]), mlh(MX[name]["t"], ".4f", NT),
            P("{} of {}", N(MX[name]["t_near_half"]), N(MX[name]["networks"])), NT(MX[name]["pooled"]["t"])] for name in MIXES],
          P("the best factor depends on the mix of points: taken together it is {} where the mix holds near-misses, as a training set does, and {} to {} where every empty point is random.",
            NT(MX[list(MIXES)[0]]["pooled"]["t"], ".2f"), NT(min(PO["1"]["t"], MX[list(MIXES)[1]]["pooled"]["t"]), ".2f"), NT(max(PO["1"]["t"], MX[list(MIXES)[1]]["pooled"]["t"]), ".2f")), "mix")
    ts, car = TS[TARGET], [100.0 * TS[p]["carried"] / TS[p]["waters"] for p in CI_IDS]
    new_pct = [100.0 * TS[p]["empty_new"] / TS[p]["empty"] for p in CI_IDS]
    para("A training set is not the first of these mixes with waters added: it holds other empty points as well. With {} held out it has {} points (the number that each of the {} networks trained on it reports): "
         "{} deposited waters; {} waters carried over from the other training structures and labelled water; {} of the {} empty points of the mix files of the same four structures, "
         "the other {} having been replaced when the set was built; and {} empty points that are not in the mix files. The mix files of the same four structures have {} points. "
         "Over the five training sets {} to {} % of the waters are carried and {} to {} % of the empty points are not in the mix files; the share of waters ({} against {} in the mix files) "
         "and the near-miss share of the empty points ({} against {}) are the same. The split of the empty points was counted after the second review, by matching coordinates.",
         TARGET, N(ts["points"]), N(ts["networks"]), N(ts["deposited"]), N(ts["carried"]), N(ts["mix_empty_kept"]), N(ts["mix_empty"]), N(ts["mix_empty_replaced"]), N(ts["empty_new"]), N(ts["mix_points"]),
         N(min(car), ".1f"), N(max(car), ".1f"), N(min(new_pct), ".1f"), N(max(new_pct), ".1f"),
         N(ts["waters"] / ts["points"], ".4f"), N(ts["mix_waters"] / ts["mix_points"], ".4f"), N(ts["near_miss"] / ts["empty"], ".3f"), N(ts["mix_near_miss"] / ts["mix_empty"], ".3f"))

    # ------------------------------------------------------------------ 3 what p is not
    h2("3. What p is not")
    G, B, PL = D["grid"], D["bins"], D["pool"]
    para("A p of these networks, as output or halved, is about the points of a training set (deposited waters, carried waters and sampled empty points), of which about four in ten are labelled water. "
         "The cavity grid is another mix: "
         "of its {} points, {} % lie within {} Å of a deposited water. So no version of p is the chance that a grid point is a water, and none is the chance that a water of the list is real.",
         N(G["all"]["points"]), pc(G["all"]["on_a_water"], G["all"]["points"]), r1)
    bo, bh = B["as output"], B["halved"]
    cell = lambda b, key: pc(b[key], b["points"], ".2f") if b["points"] else "–"  # noqa: E731
    table(P("All {} candidate grid points of the five structures, each scored by five networks of run 1 that never saw it, sorted into ten bins of the five-network p as output and halved: "
            "the number of grid points, and the share that lies within {} Å of a deposited water (any deposited water; internal waters only).", N(G["all"]["points"]), r1),
          ["bin of the five-network p", "as output: grid points", "% within 1.0 Å of a deposited water", "% within 1.0 Å of an internal one", "halved: grid points", "% within 1.0 Å of a deposited water", "% within 1.0 Å of an internal one"],
          [[f"{k / BINS:.1f} to {(k + 1) / BINS:.1f}", N(bo[k]["points"]), cell(bo[k], "on_a_water"), cell(bo[k], "on_an_internal_water"), N(bh[k]["points"]), cell(bh[k], "on_a_water"), cell(bh[k], "on_an_internal_water")]
           for k in range(BINS)] + [["all", N(G["all"]["points"]), pc(G["all"]["on_a_water"], G["all"]["points"], ".2f"), pc(G["all"]["on_an_internal_water"], G["all"]["points"], ".2f"),
                                     N(G["all"]["points"]), pc(G["all"]["on_a_water"], G["all"]["points"], ".2f"), pc(G["all"]["on_an_internal_water"], G["all"]["points"], ".2f")]],
          P("in the top bin, where p is {} or more, {} % of the grid points lie within {} Å of a deposited water as output and {} % halved: "
            "both versions order the grid points, and neither is the share of grid points that are waters.", N((BINS - 1) / BINS, ".1f"), cell(bo[-1], "on_a_water"), r1, cell(bh[-1], "on_a_water")), "grid")
    p1 = PL["1"]
    table(P("The grid points with a five-network p of {} or more, the only points the second stage sees: how many there are with p as output, halved and with the factor {}, "
            "and how many leave and enter against the output.", half, N(S["factor_0.65"], ".2f")),
          ["structure, run", "as output", "halved", "leave", "enter", "factor 0.65", "leave", "enter"],
          [[f"{p}, run 1", N(p1[p]["as_output"]), N(p1[p]["halved"]), N(p1[p]["leave"]), N(p1[p]["enter"]), N(p1[p]["at_0.65"]), N(p1[p]["leave_0.65"]), N(p1[p]["enter_0.65"])] for p in CI_IDS + ["all"]] +
          [[f"all, run {k}", N(PL[k]["all"]["as_output"]), N(PL[k]["all"]["halved"]), N(PL[k]["all"]["leave"]), N(PL[k]["all"]["enter"]), "–", "–", "–"] for k in ("2", "3")],
          P("halving cannot move one network's p across {}, and the average of five moves little: of {} points in run 1, {} leave and {} enter, "
            "so the second stage sees nearly the same points; the list changes all the same, partly through the order q × p and partly because the second stage, fitted again on the changed p, "
            "gives another q (§same§ and §near§).", half, N(p1["all"]["as_output"]), N(p1["all"]["leave"]), N(p1["all"]["enter"])), "pool")

    # ------------------------------------------------------------------ 4 would the list change
    h2("4. Would the list change")
    SF, ID = D["score_files"], D["identity"]
    para("How the lists were made. The stored log-odds of every network were multiplied by one half and written as new score files, for all three runs; by {} for run 1; and once copied unchanged. "
         "The second stage was fitted again on each of them, with the refit seeds of the run it stands beside. No network was trained again. "
         "As in the final pipeline, waters are placed in the order q × p, {} Å apart (q is the second stage's score), and every list is cut to the same {} waters.",
         N(S["factor_0.65"], ".2f"), N(S["MIN_SEP"], ".1f"), N(S["placed"]))
    table(["The changed score files against the stored ones: every array (five networks × grid points, for each structure and each nested fold) made again from the stored array and compared value for value."],
          ["changed score files", "made from", "factor on the log-odds", "arrays", "arrays equal to the stored array times the factor", "largest difference"],
          [[code(k), code(SF[k]["from"]), N(SF[k]["factor"], ".2f"), N(SF[k]["arrays"]), N(SF[k]["equal"]), N(SF[k]["largest_difference"], ".1f")] for k in SF],
          ["the lists below differ from the final pipeline's by the factor on the log-odds and by nothing else."], "files")
    ok_id = all(v for T_ in ID.values() for k, v in T_.items() if k != "placed")
    para("The unchanged copy gives the final list back: its four stored arrays (the placed points in order, their scores, the points with p of {} or more, q) are {} in all five structures ({} placed waters before the cut).",
         half, "equal to the final list's" if ok_id else "NOT equal to the final list's", N(sum(ID[p]["placed"] for p in CI_IDS)))

    def mfmt(m, x, signed=False):
        return N(x, ("+" if signed else "") + (",d" if m in COUNTS else ".2f"))

    def yard_row(lab):
        return [lab] + [mfmt(m, V[m][lab]) for m, _, _ in ALL_MEASURES]

    sep = N(S["MIN_SEP"], ".1f")
    para("The measures, each in one line. Deposited internal waters found: waters of the structure's own deposited model that lie inside the protein and have a placed water within {} Å. "
         "Map waters: peaks of the structure's own cryo-EM map with no deposited water within {} Å, that is, waters the map shows and the deposited model lacks. "
         "New waters on a density peak: placed waters more than {} Å from every deposited water (new waters) that sit on a peak of that map which no deposited water explains. "
         "Blind spot: the sites that Dowser's energy dislikes (lowest Dowser energy within {} Å above {} kcal/mol), where a list that uses the energy finds fewer waters. "
         "Energy-alone water: a water of the list that Dowser's energy gives without any network; the share of placed waters within {} Å of one says how closely a list follows the energy. "
         "Comparable in 9SMI: a new water of 7R44 whose surroundings can be fitted onto 9SMI, a better-resolved structure of the same enzyme that no training step has read, and that has room for a water there; "
         "it is confirmed if 9SMI has a water within {} Å.", r1, sep, sep, r1, N(ES.POOR, ".0f"), r1, r1)
    mhead = [name + (" (%)" if unit == "points" else "") for _, name, unit in ALL_MEASURES]
    table(P("The four reference lists on the yardstick of the softened-energy page, and the 9SMI test: the final list's three runs, and run 1 with the second stage fitted with other seeds; "
            "the gap G of a measure is its highest minus its lowest value among the four, and every list holds {} waters.", N(S["placed"])),
          ["list"] + mhead, [yard_row(lab) for lab in REF_LABELS] + [["gap G"] + [mfmt(m, R[m]["G"]) for m, _, _ in ALL_MEASURES]],
          ["G is how much a measure changes when the same pipeline is fitted again; a difference that is not above G says nothing."], "refs")
    side = list(HALF_LABELS) + [L65]
    out_of = sum(not (min(V[m][lab] for lab in REF_LABELS) <= V[m][s] <= max(V[m][lab] for lab in REF_LABELS)) for m, _, _ in ALL_MEASURES for s in side)
    table(P("The lists made with a changed p on the same yardstick: log-odds halved (three runs), and multiplied by {} (run 1).", N(S["factor_0.65"], ".2f")),
          ["list"] + mhead, [yard_row(lab) for lab in side],
          P("{} of these {} values lie outside the range of the four reference lists of the table above; whether a measure moved is read from the paired differences below, not from this table.",
            N(out_of), N(len(side) * len(ALL_MEASURES))), "side")
    table(P("Paired differences d: the halved list of a run minus the final list of the same run (same networks, same refit seeds), their mean, the gap G, and the verdict by the rule fixed beforehand: "
            "a measure has moved only if the three d have one sign and the size of their mean is above G; the last column is the same difference for the list with the factor {}.", N(S["factor_0.65"], ".2f")),
          ["measure", "d, run 1", "d, run 2", "d, run 3", "mean d", "gap G", "one sign", "verdict", "factor 0.65 minus final list, run 1"],
          [[name + (" (% points)" if unit == "points" else "")] + [mfmt(m, x, True) for x in R[m]["d"]] + [N(R[m]["mean"], "+.2f"), mfmt(m, R[m]["G"]), "yes" if R[m]["one_sign"] else "no", R[m]["verdict"], mfmt(m, R[m]["d_0.65"], True)]
           for m, name, unit in ALL_MEASURES],
          P("no measure moved by the rule; {} of the {} single differences are larger than their gap", N(len(big)), N(3 * len(ALL_MEASURES))) +
          ((["; the three differences share a sign for "] + glue([P("{} (mean {}, G {})", name, N(R[m]["mean"], "+.2f"), mfmt(m, R[m]["G"])) for m, name in signed], " and for ") +
            [", and there the size of the mean is not above G."]) if signed else ["."]) if not moved else
          ["by the rule, "] + said + P("; no other measure moved, and {} of the {} single differences are larger than their gap", N(len(big)), N(3 * len(ALL_MEASURES))) +
          (["; for " + ", ".join(up) + ", and for nothing else, the halved p gives a better list."] if up else ["."]), "paired")
    NS = D["ninesmi"]
    table(P("The 9SMI test of 7R44's new waters, list by list: the new waters (more than {} Å from every deposited water of 7R44), how many of them can be compared in 9SMI, and how many have a water of 9SMI within {} Å; "
            "the first row is the published list of 7R44, as a tie to the 9SMI page, and the other lists are cut to {} waters.", N(S["MIN_SEP"], ".1f"), r1, N(S["N_REF"][TARGET])),
          ["list", "placed in 7R44", "new waters", "comparable in 9SMI", "confirmed", "confirmed, % of comparable"],
          [[lab, N(NS[lab]["placed"]), N(NS[lab]["new"]), N(NS[lab]["comparable"]), N(NS[lab]["on"]), N(NS[lab]["share"], ".2f")] for lab in ["published list"] + list(REF_LABELS) + side],
          P("the first row is the stored result of the 9SMI page ({} of {}), so the rows below are counted the same way.", N(NS["published list"]["on"]), N(NS["published list"]["comparable"])), "smi")
    cut0, pub0, off = NS[REF_LABELS[0]], NS["published list"], NM["cut_off"]
    para("On this page a list is always the list cut to the yardstick's number of waters ({} in all, {} in {}), and that holds for the final list too; the published list of {} is not cut and holds {} waters. "
         "That is why 9SMI confirms {} % of the comparable new waters of the cut final list and {} % of the published one: the {} waters that the cut leaves out, the last placed, "
         "hold {} confirmed among {} comparable new waters.",
         N(S["placed"]), N(S["N_REF"][TARGET]), TARGET, TARGET, N(pub0["placed"]), N(cut0["share"], ".2f"), N(pub0["share"], ".2f"), N(off["placed"]), N(off["on"]), N(off["comparable"]))
    para("The 9SMI measure differs from the six yardstick measures in one respect: its four reference values and its gap G were not numbers fixed beforehand. "
         "The committed block says they come from the script, counted the same way (section 5). The next two tables were counted after the lists had been seen; they show how narrowly its verdict holds.")

    def nrow(label, r, whole=False):
        f = ",d" if whole else ".2f"
        return [label] + [N(x, "+" + f) for x in r["d"]] + [N(r["mean"], "+.2f"), N(r["G"], f), r["verdict"]]

    ow = {(r["list"], r["with"] - r["confirmed"]): r for r in NM["one_water"]}
    rows9 = [nrow(P("as committed: confirmed, % of the comparable new waters; lists cut to {} waters", N(S["N_REF"][TARGET])), NM["rows"]["committed"])]
    rows9 += [nrow(P("as committed, with one confirmed water {} in the list '{}' ({} for {})", "fewer" if step < 0 else "more", lab, N(ow[(lab, step)]["with"]), N(ow[(lab, step)]["confirmed"])), ow[(lab, step)])
              for lab, step in ONE_WATER]
    rows9 += [nrow("confirmed, % of all new waters", NM["rows"]["of_new"]), nrow("number of confirmed waters", NM["rows"]["confirmed"], True),
              nrow("as committed, with the gap taken from the three final runs alone", NM["rows"]["gap_of_three_runs"])]
    rows9 += [nrow(P("as committed, the lists cut to {} waters", N(int(n))), NM["cuts"][n]) for n in NM["cuts"]]
    shown_turn = sum(ow[x]["verdict"] != NM["rows"]["committed"]["verdict"] for x in ONE_WATER)   # of the one-water rows shown, those that turn the verdict
    table(["Counted after the lists were seen; not part of the rule: the 9SMI result of §paired§ in other ways of counting, each row with its three differences d (halved list minus final list of the same run), "
           "their mean, the gap G among the reference lists and what the same rule would say; the first row is the committed one."],
          ["way of counting", "d, run 1", "d, run 2", "d, run 3", "mean d", "gap G", "what the same rule would say"], rows9,
          (P("by the committed rule the share did not move, by {} of a point (mean {} against a gap of {})", N(NM["margin"], ".2f"), N(r9["mean"], "+.2f"), N(r9["G"], ".2f")) if r9["verdict"] == VERDICT[2] else
           P("by the committed rule the share {} (mean {} against a gap of {})", r9["verdict"], N(r9["mean"], "+.2f"), N(r9["G"], ".2f"))) +
          P("; of the {} other ways of counting (the rows that are neither the committed one nor a row with one confirmed water changed), ", N(len(ways))) + said_ways +
          P("; one percentage point is {} to {} confirmed waters, and one confirmed water fewer or more in one of the {} lists turns the verdict in {} of the {} possible cases, "
            "of which the {} rows with one confirmed water changed show {}, picked as examples.", N(NM["waters_per_point"][0], ".1f"), N(NM["waters_per_point"][1], ".1f"),
            N(len(NM["lists"])), N(NM["one_water_turn"]), N(len(NM["one_water"])), N(len(ONE_WATER)), N(shown_turn)), "smi_more")
    ON = NM["only"]
    four9 = lambda c: [N(c["new"]), N(c["comparable"]), N(c["on"]), N(c["share"], ".1f")]  # noqa: E731
    lower = lambda key: N(sum(ON[k][key]["halved"]["share"] < ON[k][key]["final"]["share"] for k in ON))  # noqa: E731
    comp = [ON[k][key][w]["comparable"] for k in ON for key in ONLY for w in ("halved", "final")]
    table(P("Also counted after the lists were seen; not part of the rule: per run, the new waters of 7R44 that only the halved list has and those that only the final list has, by two definitions of 'only' "
            "(A: not the identical grid point of any water of the other list; B: no water of the other list within {} Å), with how many of them are comparable in 9SMI and confirmed there, both lists cut to {} waters; "
            "the last two columns were counted after the second review and give the binomial standard error of each difference (for each side its share times one minus its share, divided by its number of "
            "comparable waters; the two added and the root taken) and the difference divided by it.",
            r1, N(S["N_REF"][TARGET])),
          ["run", "definition", "only in the halved list: new waters", "comparable in 9SMI", "confirmed", "confirmed, % of comparable", "only in the final list: new waters", "comparable in 9SMI", "confirmed",
           "confirmed, % of comparable", "halved minus final (% points)", "standard error of that difference (% points)", "difference in standard errors"],
          [[f"run {k}", name] + four9(ON[k][key]["halved"]) + four9(ON[k][key]["final"]) + [N(ON[k][key]["halved"]["share"] - ON[k][key]["final"]["share"], "+.1f"), N(SE[k][key]["se"], ".1f"), N(SE[k][key]["in_se"], "+.2f")]
           for k in ON for key, name in zip(ONLY, ("A", "B"))],
          P("9SMI confirms a smaller share of the waters that only the halved list has than of those that only the final list has in {} of the {} runs by definition A and in {} of the {} by definition B, "
            "but none of the {} differences is larger than {} of its own standard errors, and the waters of definition B are among those of definition A, so the two rows of a run are not independent; "
            "these are {} to {} comparable waters a side, and no gap exists for this count, so the rule cannot be applied to it.", lower(ONLY[0]), N(len(ON)), lower(ONLY[1]), N(len(ON)),
            N(len(ON) * len(ONLY)), N(max(abs(SE[k][key]["in_se"]) for k in SE for key in ONLY), ".2f"), N(min(comp)), N(max(comp))),
          "smi_only")
    names = [pair_name(la, lb) for la, _, lb, _ in PAIRS]
    refs = names[5:]
    OA, shown = {**OV, **OO}, names[:3] + list(OO) + names[3:]   # the three rows of the final second stage with only the order changed stand below the halved lists
    ident = lambda nm, p: P("{} ({} %)", N(OA[nm][p]["identical"]), pc(OA[nm][p]["identical"], OA[nm][p]["placed"]))  # noqa: E731
    near = lambda nm, p: P("{} ({} %)", N(OA[nm][p]["within"]), pc(OA[nm][p]["within"], OA[nm][p]["placed"]))  # noqa: E731
    rng = lambda key, nms: (N(min(100.0 * OA[x]["all"][key] / OA[x]["all"]["placed"] for x in nms), ".1f"), N(max(100.0 * OA[x]["all"][key] / OA[x]["all"]["placed"] for x in nms), ".1f"))  # noqa: E731
    table(["How much of a list is the same waters, counted as identical grid points: the waters of the first list that are the identical grid point of the second list, per structure and in all; "
           "the first three rows hold the halved lists against the final list of their run, the next three the final second stage (the final list's own pool and q) with only the halved p in the order q × p, "
           "then the two other lists made with a changed p, and the last four rows pairs of reference lists."],
          ["first list against second list"] + CI_IDS + ["all"], [[nm] + [ident(nm, p) for p in CI_IDS + ["all"]] for nm in shown],
          P("a halved list shares {} to {} % of its grid points with the final list of its run, and the final second stage with only the halved p in the order {} to {} %, "
            "so part of the change comes from the order and part from the second stage fitted again on the changed p; fitting the second stage again with other seeds leaves {} %, "
            "and training everything again leaves {} to {} %.",
            *rng("identical", names[:3]), *rng("identical", list(OO)), pc(OV[refs[0]]["all"]["identical"], OV[refs[0]]["all"]["placed"]), *rng("identical", refs[1:])), "same")
    table(P("How much of a list is the same waters, counted as waters close by: the waters of the first list that have a water of the second list within {} Å (that distance included), for the same pairs.", r1),
          ["first list against second list"] + CI_IDS + ["all"], [[nm] + [near(nm, p) for p in CI_IDS + ["all"]] for nm in shown],
          P("{} to {} % of a halved list's waters have a water of the final list of its run within {} Å, and {} to {} % with only the order changed; with other refit seeds it is {} %, "
            "and between two full runs {} to {} %.",
            *rng("within", names[:3]), r1, *rng("within", list(OO)), pc(OV[refs[0]]["all"]["within"], OV[refs[0]]["all"]["placed"]), *rng("within", refs[1:])), "near")

    # ------------------------------------------------------------------ 5 expectations
    h2("5. The expectations, and how they came out")
    Q, EX = D["quotes"], D["expectations"]
    F = f_items(Q)
    para("The rule and the expectations were written down and committed (commit {}) before any second stage had been fitted on changed scores. "
         "The eight items of the committed block are quoted here in full, word for word.", code(D["commit"]))
    for q in QUOTES:
        add("q", ["> " + Q[q]])
        add("blank", [">"] if q != QUOTES[-1] else [""])

    def came(m):
        return P("d {}, {}, {}; mean {}; G {}: {}", *[mfmt(m, x, True) for x in R[m]["d"]], N(R[m]["mean"], "+.2f"), mfmt(m, R[m]["G"]), R[m]["verdict"])

    word = lambda ok: HELD[0] if ok else HELD[1]  # noqa: E731
    f7 = glue([P("{}: {} % identical, {} % within {} Å", r["list"], pc(r["identical"], r["placed"]), pc(r["within"], r["placed"]), r1) for r in EX["F7"]["lists"]], "; ")
    out7 = EX["F7"]["cells_outside"]
    f7 += P("; the sentence is judged on the totals of the five structures; taken one structure and one run at a time, {} of the {} cells " + ("lies" if len(out7) == 1 else "lie") + " outside its bounds", N(len(out7)), N(EX["F7"]["cells"]))
    f7 += ([" ("] + glue([P("{}, {}: {} % identical, {} % within {} Å", c["pid"], c["list"], pc(c["identical"], c["placed"]), pc(c["within"], c["placed"]), r1) for c in out7], "; ") + [")"]) if out7 else []
    f8 = EX["F8"]
    rows = [["F1", F["items"][0] + ": does not move", came("found"), word(EX["F1"]["held"])],
            ["F2", F["items"][1] + ": does not move", came("map_found"), word(EX["F2"]["held"])],
            ["F3", F["items"][2] + ": does not move", came("new_density"), word(EX["F3"]["held"])],
            ["F4", F["items"][3] + ": do not move", ["deposited: "] + came("deposited_poor_found") + ["; map: "] + came("map_poor_found"), word(EX["F4"]["held"])],
            ["F5", F["items"][4] + ": does not move", came("near_energy"), word(EX["F5"]["held"])],
            ["F6", F["items"][5] + ": does not move", came("share_9smi"), word(EX["F6"]["held"])],
            ["F1-F6, forecast", F["forecast"], P("mean d {}", N(EX["forecast"]["mean_d_found"], "+.2f")), word(EX["forecast"]["held"])],
            ["F7", F["F7"], f7, word(EX["F7"]["held"])],
            ["F8", F["F8"], P("identical grid points: {} for the factor 0.65, {} halved; size of d smaller or equal in {} of {} measures", N(f8["identical_0.65"]), N(f8["identical_halved"]),
                              N(len(f8["smaller_or_equal"])), N(len(MEASURES))), word(f8["held"])]]
    n_held = sum(r[3] == HELD[0] for r in rows)
    table(["Each expectation beside what came out; the quoted item names F1 to F6 together for seven measures, so they are read here in the order of its list, the two blind-spot counts together as F4, "
           "and the forecast of a size as a row of its own; the second column holds short forms cut from the quoted items, not the items themselves."],
          ["expectation", "what was expected (short form of the quoted item)", "what came out", "held or did not hold"], rows,
          P("{} of the {} rows held", N(n_held), N(len(rows))) + (["; did not hold: " + ", ".join(r[0] for r in rows if r[3] == HELD[1]) + "."] if n_held < len(rows) else ["."]), "expect")
    PI = D["pilot"]
    known = [[k if not isinstance(v, dict) else f"{k}, run {kk}", (NT(vv) if isinstance(vv, float) else N(vv)), (NT(hh) if isinstance(hh, float) else N(hh)), "yes" if vv == hh else "NO"]
             for k, v in PI["pilot"].items() for kk, vv, hh in ([(kk, v[kk], PI["here"][k][kk]) for kk in v] if isinstance(v, dict) else [("", v, PI["here"][k])])]
    fm = D["fixed_reference_met"]
    four = lambda m, v, g: P("{} / {} / {} / {}; G {}", *[mfmt(m, x) for x in v], mfmt(m, g))  # noqa: E731
    CR = D["committed_reference"]
    table(["Values that were known before the lists existed, counted again by this script: the pilot's values, and the four reference values and the gap G of each yardstick measure, read from the committed text "
           "of the quoted item on the reference lists (runs 1, 2 and 3, then run 1 with other refit seeds)."],
          ["value", "known before", "this script", "the same"],
          known + [[name + (" (%)" if unit == "points" else ""), four(m, CR["reference"][m], CR["G"][m]), four(m, [V[m][lab] for lab in REF_LABELS], R[m]["G"]), "yes" if fm[m] else "NO"] for m, name, unit in MEASURES],
          ["every value known beforehand comes out again."] if PI["reproduced"] and all(fm.values()) else ["NOT every value known beforehand comes out again: see the rows marked NO."], "known")

    # ------------------------------------------------------------------ 6 note for the group
    h2("6. A note for the group")
    GR = D["group"]
    para("What happens, in plain words. Your networks end in a softmax layer with two outputs and are trained with the loss named binary cross-entropy. "
         "Keras then does not give the loss the softmax output p: it gives it the two raw numbers behind p, each through a sigmoid of its own. "
         "So training fits each raw number as the log-odds of its own label, and the two end up as mirror images. "
         "The reported p is the softmax of the two, and its log-odds are their difference: twice what was fitted. "
         "The network's ranking of points is not affected, and neither is a cut-off of {}; what is affected is the size of p: {} as output is {} after halving the log-odds, {} is {}.",
         half, N(0.9, ".1f"), N(sg(logit(0.9) / 2), ".2f"), N(0.8, ".1f"), N(sg(logit(0.8) / 2), ".3f"))
    para("The made-up data of §toy§ show it: of the three pairings only this one doubles the log-odds, and §mirror§ shows its two raw outputs as mirror images.")
    vr, sm = GR["versions"][0], GR["stored_model"]
    asks = P("Your repository asks for {} ({}, line {}{}), ", code(vr["text"]), code(vr["file"]), N(vr["first"], "d"),
             "" if not GR["dowsernn_read"] or (vr["found_at"] and vr["first"] in vr["found_at"]) else ", NOT at this line in this run") + (
        P("and the model stored with the pipeline was saved by Keras {} (read from the file's attributes).", code(sm["keras_version"])) if sm else
        ["and the model stored with the pipeline was not read in this run, because the pipeline's folder was not given."])
    if R2:
        V2, (gsr0, gs0) = R2["versions"], k2_script(R2)
        para("Which versions are which (rewritten after the second review, {}, when Keras {} was read and run). What is said above was tested for two versions of Keras. "
             "Keras {} is the version installed here: §keras§ gives its lines, and the made-up data of §toy§ were trained with it. {} "
             "Keras {} was installed in a separate environment (Python {}, TensorFlow {}, numpy {}; {}, step 13c, says how it is made) and was read and run there by {}: "
             "§keras2§ gives its lines, §k2loss§ its own loss beside the losses by hand, and §k2toy§ the made-up data trained with it beside those trained with Keras {}. "
             "The two versions do the same with this pair of output layer and loss: binary cross-entropy takes back the raw outputs behind the softmax and puts each through a sigmoid of its own. "
             "This holds where Keras's own softmax activation function made the output ({}, which the string {} names): that function is what keeps the raw outputs, and your script and this "
             "project's script name it by that string, as the layer's {} (§pairing§). Whether the softmax is the layer's activation or a layer of its own does not decide it: of {} ways of writing "
             "the last layer, run with the same weights (§k2loss§), {} give the loss with a sigmoid on each raw output ({}) and {} the loss worked out from the two softmax probabilities ({}); "
             "these were run with Keras {} only. "
             "This is what the code of each version does and what it gives when it is run; that your networks were trained with this pair rests on your script (§pairing§)"
             + (" and on the stored model's own record (§model§)" if sm else "") + ", not on a run of your training.{}",
             T24, v2, v3, asks, v2, code(V2["python"]), code(V2["tensorflow"]), code(V2["numpy"]), code("run_all.sh"), code(K2_SCRIPT), v3,
             code("keras.activations.softmax"), code('"softmax"'), code("activation"), N(len(R2["fresh"]["ways"])), N(len(w_yes)), glue([code(w["written"]) for w in w_yes], "; "),
             N(len(w_no)), glue([code(w["written"]) for w in w_no], "; "), v2,
             P(" Your present {}, as it stands, is not what produced the stored model, and it is not written for Keras {}: it sets {} (line {}) where the stored model's first layer has {} units, and its line {} asks {} "
               "for {}, which Keras {} does not have (the paragraph on the script, after §model§, gives the lines; the script was read, not run).",
               code(gs0["file"]), v2, code(gsr0["hidden_dim"]["text"]), N(gsr0["hidden_dim"]["line"], "d"), N(next(x["units"] for x in sm["layers"] if x["class"] == "Dense")), N(gsr0["load"]["line"], "d"),
               code("keras.saving"), code("load_model"), v2) if gs0 and m2 else "")
    else:
        para("Which versions are which. This page tested Keras {}, the version installed here: the lines below are its lines, and the made-up data were trained with it. "
             "{} The record of Keras 2 ({}, which {} writes with an interpreter that has that version) was not in the output folder in this run, so how that version applies this pair of output layer "
             "and loss is not shown on this page" + ("; what the stored model's file records of the pair, and its last layer, which fits the first pairing, are given below (§model§)." if sm else "."),
             v3, asks, code(K2_FILE), code(K2_SCRIPT))
    kl = T["keras_lines"]
    table(P("The lines of the installed Keras (version {}, backend {}) that do this, found by searching the installed package.", code(T["keras"]), code(T["backend"])),
          ["file", "line", "function", "code", "what it does"], [[code(r["file"]), N(r["line"], "d"), code(r["function"]), code(r["text"]), r["what"]] for r in kl],
          ["the softmax keeps its raw input, and binary cross-entropy uses that raw input, one sigmoid per output, in place of p."], "keras")
    if R2:   # added after the second review (T-24): Keras 2.10.0 read (its lines), run (its own loss beside the losses by hand) and trained on the made-up data
        W2, F2, TY2 = R2["lines"]["wheel"], R2["fresh"], R2["toy"]
        as_wheel = lambda r: "not compared" if not W2 else "yes" if W2["files"][r["file"]]["as_installed"] else "NO"  # noqa: E731
        table(P("Added after the second review ({}): the lines of Keras {} that do the same, found by {} by searching the package installed in the separate environment", T24, v2, code(K2_SCRIPT)) + (
            P("; the {} files that hold them were held against the same files inside the wheel {} ({} bytes, sha256 {}), whose digest {} the one typed into that script from PyPI's record of the release "
              "(PyPI was not asked).", N(len(W2["files"])), code(W2["name"]), N(W2["bytes"]), code(W2["sha256"]), "is" if W2["is_typed"] else "is NOT") if W2 else
            ["; the installed files were not held against a wheel."]),
              ["file", "line", "function", "code", "what it does", "sha256 of the file as in the wheel"],
              [[code(r["file"]), N(r["line"], "d"), code(r["function"]), code(r["text"]), r["what"], as_wheel(r)] for r in R2["lines"]["rows"]],
              P("in Keras {} too the softmax keeps its raw input, and binary cross-entropy takes it back and uses it, one sigmoid per output, in place of p: the same path as in §keras§, "
                "in other files and at other lines.", v2), "keras2")
        hand = lambda b: [N(b[k], ".6f") for k in ("sigmoid_each", "softmax_binary", "cross_entropy_p")]  # noqa: E731
        WY = F2["ways"]
        yn = lambda v: "–" if v is None else "yes" if v else "no"  # noqa: E731
        fl = lambda w: [yn(w["softmax_is_a_layer_of_its_own"]), yn(w["made_by_keras_softmax_function"])]  # noqa: E731
        modes = {"graph": "graph (the default)", "eager": "eager"}
        own3 = lambda r: [N(r[c], ".6f") for c in ("evaluate", "train_on_batch", "fit")]  # noqa: E731
        layers_ = lambda ls: ", ".join(" ".join(str(x[k]) for k in ("class", "units", "activation") if x[k] is not None) for x in ls)  # noqa: E731
        w_main, w_ctl = WY[0], next(w for w in WY if w["last_layer"] == F2["control"]["layers"][-1]["class"])   # the first network and the control among the six ways
        rows_l = [[P("the statements of {} in {}, not trained: last layer {}", code("build_NN"), code(GR["head"][0]["file"]), code(w_main["written"]))] + fl(w_main) + [modes.get(mode, mode)] + own3(r)
                  + hand(F2["by_hand"]) for mode, r in F2["keras"].items()]
        rows_l += [[P("control, the same weights: last layer {}", code(w_ctl["written"]))] + fl(w_ctl) + [modes.get(mode, mode)] + own3(r) + hand(F2["by_hand"]) for mode, r in F2["control"]["keras"].items()]
        rows_l += [[P("the same weights: last layer {}", code(w["written"]))] + fl(w) + [modes.get(mode, mode), N(v, ".6f"), "–", "–"] + hand(F2["by_hand"])
                   for w in WY if w is not w_main and w is not w_ctl for mode, v in w["evaluate"].items()]
        rows_l += [[P("the stored model, loaded by Keras {}: last layer {}, as its file records", v2, " ".join(str(sm_l[k]) for k in ("class", "units", "activation")))] +
                   [yn(m2["layers"][-1]["class"] != "Dense"), yn(m2["last_layer_made_by_keras_softmax_function"]), modes["graph"], N(m2["evaluate"], ".6f"), "–", "–"] + hand(m2["by_hand"])
                   for sm_l in [[x for x in m2["layers"] if x["class"] == "Dense"][-1]]] if m2 else []
        c_w = k2_ways(R2)
        c_l, c_c = [c for c in cases if not c[0].startswith("made-up data")], k2_control(R2)
        table(P("Added after the second review ({}), rewritten in the fix round after its review: what Keras {} itself reports as the loss, beside three losses worked out by hand from the same weights, "
                "for a network built and compiled with the statements of {} in your {} at sizes of this test's own (layers {}, loss {}; §pairing§ quotes the two lines), not trained and given "
                "a learning rate of {} so that no call changes its weights, on {} made-up points; as a control, for the same weights in a network that differs in one statement (layers {}); "
                "for the same weights with the last layer written in {} further ways{}.",
                T24, v2, code("build_NN"), code(GR["head"][0]["file"]), layers_(F2["layers"]), code(F2["compile"]["loss"]), N(F2["compile"]["learning_rate"], ".1f"),
                N(F2["settings"]["points"]), layers_(F2["control"]["layers"]), N(len(WY) - 2),
                P("; and for the model stored with the pipeline, loaded by that version with the loss and the optimizer its file stores, on {} made-up inputs", N(m2["settings"]["points"])) if m2 else ""),
              ["network", "the softmax is a layer of its own", "Keras's own softmax activation function made the output", "mode", "Keras's own loss: `evaluate`", "`train_on_batch`", "`fit`, one batch",
               "by hand: a sigmoid on each raw output", "by hand: Keras's formula for binary cross-entropy from probabilities, with its clip and its constant, given the two softmax outputs",
               "by hand: cross-entropy of the softmax output p, without a clip"], rows_l,
              P("where Keras's own softmax activation function made the output, Keras {}'s own loss is the loss with a sigmoid on each raw output, in all {} cases of the first network{} "
                "within {} of that loss worked out by hand and more than {} away from both losses worked out from p, and in the {} rows of the {} ways of writing that keep that function within {}, "
                "one of them with the softmax as a layer of its own; where another softmax made the output it is the loss by Keras's formula from the two softmax probabilities, "
                "within {} in all {} cases of the control and in the {} rows of the {} such ways, and more than {} away from the loss with a sigmoid on each raw output; "
                "the untrained weights were the same in every row of theirs, and no call changed them.",
                v2, N(len(c_l)), " and the stored model" if m2 else "", N(round_up(max(abs(k - h) for _, k, h, _, _ in c_l), 6), ".6f"),
                N(round_down(min(abs(k - o) for _, k, _, others_, _ in c_l for o in others_), 2), ".2f"), N(sum(1 for c in c_w if c[2])), N(len({c[0] for c in c_w if c[2]})), N(round_up(max(abs(c[4] - c[5]) for c in c_w if c[2]), 6), ".6f"),
                N(round_up(max([abs(k - h) for _, k, h, _, _ in c_c] + [abs(c[4] - c[5]) for c in c_w if not c[2]]), 6), ".6f"), N(len(c_c)),
                N(sum(1 for c in c_w if not c[2])), N(len({c[0] for c in c_w if not c[2]})),
                N(round_down(min([abs(k - o) for _, k, _, others_, _ in c_c for o in others_] + [abs(c[4] - c[6]) for c in c_w if not c[2]]), 2), ".2f")), "k2loss")
        # how to read the table (fix round after the review of T-24): the sizes of the test network, the two columns worked out from p, which calls were made
        sizes = [x["units"] for x in F2["layers"]]
        gd = gs0["data"] if gs0 else None
        para("How to read §k2loss§ (added in the fix round after the review of {}). The statements of the test network are those of {} in your {}; its sizes are this test's own: {} inputs and layers of {} units"
             + (", where your script sets {} (line {}) and takes the number of inputs from its data ({}, line {}): the {} files of your {} whose names end with {} have {} columns. " if gd else "{}{}{}{}{}{}{}{}. ") +
             "Each of the {} ways of writing the last layer was run by {} in graph and in eager mode; the first network and the control were also run by {} and {}. "
             "Keras gives each loss as a float32 number, and the check holds it to the loss by hand, worked out in float64, within {} spacings of float32 at the value where the raw outputs enter the loss "
             "and within {} where the two softmax probabilities do: the smallest whole numbers of spacings that are at least {} times the largest differences in this record ({} and {} spacings). "
             "The second column by hand is Keras's formula for binary cross-entropy from probabilities as that version works it out: each p is clipped to the range from {} to one minus {}, and the same "
             "constant is added inside the logarithms. The third is the cross-entropy of p without a clip, from the logarithm of the softmax. For the untrained network the clip changes p at {} of the {} points"
             + (", and for the stored model at {} of the {} made-up inputs ({} %), which is why its second column ({}) lies far below its third ({}); Keras {} itself, given the same file compiled with the loss {}, "
                "reports {}." if m2 else "{}{}{}{}{}{}{}{}."),
             T24, code("build_NN"), code(GR["head"][0]["file"]), N(F2["settings"]["input_dim"]), glue([N(u) for u in sizes[:-1]], ", ") + [" and ", N(sizes[-1])],
             *([code(gsr0["hidden_dim"]["text"]), N(gsr0["hidden_dim"]["line"], "d"), code(gsr0["input_dim"]["text"]), N(gsr0["input_dim"]["line"], "d"), N(gd["files"]), code(gd["folder"]), code(gd["ends_with"]),
                glue([N(c_) for c_ in gd["columns"]], " or ")] if gd else [""] * 8),
             N(len(WY)), code("evaluate"), code("train_on_batch"), code("fit"), N(K2_SPACINGS["raw"]), N(K2_SPACINGS["probabilities"]), N(K2_MARGIN, ".1f"),
             N(k2_largest(R2, m2)["raw"], ".2f"), N(k2_largest(R2, m2)["probabilities"], ".2f"), N(K2_EPS, ".7f"), N(K2_EPS, ".7f"), N(F2["clipped_points"]), N(F2["settings"]["points"]),
             *([N(m2["clipped_points"]), N(m2["settings"]["points"]), pc(m2["clipped_points"], m2["settings"]["points"]), N(m2["by_hand"]["softmax_binary"], ".6f"), N(m2["by_hand"]["cross_entropy_p"], ".6f"),
                v2, code("categorical_crossentropy"), N(m2["evaluate_categorical"], ".6f")] if m2 else [""] * 8))
        vrow = lambda ver, r: [T["heads"][r["head"]], N(r["seed"], "d"), ver, N(r["slope"], ".4f"), N(r["ce_output"], ".4f"), N(r["ce_halved"], ".4f"), N(r["ce_true"], ".4f"), NT(r["t"]),  # noqa: E731
                               N(r["keras_loss"], ".4f"), N(r["two_sigmoid_ce"], ".4f"), N(r["mirror"]["corr"], "+.4f"), N(r["pairs"]["start"]["weight_sum_max_abs"], ".4f"),
                               N(r["pairs"]["end"]["weight_sum_max_abs"], ".4f")]
        two_ = lambda h, f, fmt=".4f", n=N: glue([n(f(toy2[(s_, h)]), fmt) for s_ in seeds], " and ")  # noqa: E731
        table(P("Added after the second review ({}): the made-up data of §toy§ and §mirror§ trained under Keras {} with the same settings and seeds, beside the rows of Keras {}, for the first pairing and "
                "for the same layer with the matching loss; the points are the same, by a checksum of them that {} stored and that {} and the check each work out again from a generator of their own.",
                T24, v2, v3, code(K2_SCRIPT), code("run")),
              ["output layer and loss", "seed", "Keras", "slope of the output's log-odds on the true log-odds", "cross-entropy of the output", "cross-entropy, log-odds halved", "cross-entropy of the true probability",
               "best factor", "Keras's own loss", "by hand: mean of the two raw outputs' own sigmoid cross-entropies", "correlation of the two raw outputs", "largest sum of a pair of last-layer weights: at the start",
               "at the end"],
              [row for h in K2_HEADS for s_ in seeds for row in (vrow(v3, toy[(s_, h)]), vrow(v2, toy2[(s_, h)]))],
              P("under Keras {} too only the first pairing doubles the log-odds, with a slope of {} and a best factor of {}, against a slope of {} and a best factor of {} under the matching loss; "
                "under the first pairing its own loss is the mean of the two per-output sigmoid losses and the two raw outputs are mirror images, and under the matching loss neither is so; "
                "with the same seed the last layer starts with the same largest pair sum under both versions, and the trained networks are not the same.",
                v2, two_("1", lambda r: r["slope"]), two_("1", lambda r: r["t"], ".4f", NT), two_("2", lambda r: r["slope"]), two_("2", lambda r: r["t"], ".4f", NT)), "k2toy")
        para("What is not the same code in the two runs of the made-up data (added after the second review, {}). Every setting of §toy§ has a counterpart in Keras {}: the layers and how their weights start, "
             "Adam with the same learning rate, the batch size, the number of epochs, {} steps in one call of the training function, and the call that sets the seed. None was replaced. Three things differ. "
             "The network of the first pairing is built by a copy of this project's {} that is written into {}, because the separate environment cannot import the project's modules. "
             "The best factor is found there as the root of the derivative of the cross-entropy, by halving the bounds, because that environment has no scipy; the check works every measure of these rows out again "
             "from the stored weights, and its own best factor has to agree within {}. And {} is the class {} in Keras {}.",
             T24, v2, N(TY2["steps_per_execution"]), code("train.build"), code(K2_SCRIPT), N(TOL_T, ".5f"), code("keras.optimizers.Adam"), code(TY2["optimizer"]), v2)
    lines_of = lambda r: [N(r["first"], "d")] + (["-", N(r["last"], "d")] if r["last"] != r["first"] else [])  # noqa: E731
    seen = lambda r, was_read: ("not read again in this run" if not was_read else "yes" if r["found_at"] and r["first"] in r["found_at"] else "NOT at this line")  # noqa: E731
    own = GR["own"]
    table(["The output layer and the loss in your scripts, and the same pair in this project's own training script."],
          ["script", "line", "code", "what it is", "found at this line in this run"],
          [[code(r["file"]), lines_of(r), code(r["text"]), r["effect"], seen(r, GR["dowsernn_read"])] for r in GR["head"]] +
          [[code("scripts/train.py") + " (this project)", N(own["softmax"]["line"], "d"), code(own["softmax"]["text"]), "the output layer", "yes"],
           [code("scripts/train.py") + " (this project)", N(own["loss"]["line"], "d"), code(own["loss"]["text"]), "the loss", "yes"]],
          ["the pairing is the same in both scripts, so the doubled log-odds shown on made-up data are to be expected of networks trained by either; "
           "the factors measured on this page are those of this project's networks."], "pairing")
    prs = lambda h, when: glue([N(toy[(s_, h)]["pairs"][when]["weight_sum_max_abs"], ".4f") for s_ in seeds], " and ")  # noqa: E731
    para("Counted after the second review: the weights of the last layer, which are not the raw outputs of §mirror§. Raw outputs can mirror each other on the data without the weights being mirror images. "
         "On the made-up data the largest sum of a pair of last-layer weights (the two weights that leave one hidden unit) is {} at the start of training (two seeds; the two pairings start from the same weights). "
         "Under the first pairing it is {} at the end, although the raw outputs mirror each other (correlation {} and {}, §mirror§). "
         "Under the matching loss it is {} at the end, where it started: the largest change of any pair sum in training is {}, because there the gradients with respect to the two raw outputs sum to zero. "
         "So with a random start a mirror-image last layer cannot come from the matching loss. "
         "In the {} networks of this project, all trained under the first pairing, the largest sum of a pair is {} to {} (median {}) beside largest weights of {} to {}, and the sum of the two biases has a size of {} to {}; "
         "{} of the {} pass the bound that the check applies to the stored model's last layer (no sum above {} beside a weight of {} or more).",
         prs("1", "start"), prs("1", "end"), N(toy[(seeds[0], "1")]["mirror"]["corr"], "+.4f"), N(toy[(seeds[1], "1")]["mirror"]["corr"], "+.4f"), prs("2", "end"),
         N(max(toy[(s_, "2")]["pairs"]["weight_sum_change_max_abs"] for s_ in seeds), ".6f"), N(LLs["networks"]), N(LLs["weight_sum_max_abs"][0], ".6f"), N(LLs["weight_sum_max_abs"][1], ".2f"),
         N(LLs["weight_sum_max_abs"][2], ".3f"), N(LLs["weight_max_abs"][0], ".2f"), N(LLs["weight_max_abs"][1], ".2f"), N(LLs["bias_sum_abs"][0], ".5f"), N(LLs["bias_sum_abs"][1], ".2f"),
         N(LLs["pass"]), N(LLs["networks"]), N(MIRROR_SUM, ".5f"), N(MIRROR_WEIGHT, ".0f"))
    if sm:
        rows_m = [[P("hidden unit {}", N(k + 1, "d")), N(w[0], "+.4f"), N(w[1], "+.4f"), N(w[0] + w[1], "+.8f")] for k, w in enumerate(sm["kernel"])]
        rows_m += [["bias", N(sm["bias"][0], "+.4f"), N(sm["bias"][1], "+.4f"), N(sm["bias_sum"], "+.8f")]]
        table(P("The model stored with the pipeline ({}), read with h5py as data{}; the file records for itself that it was saved by Keras {}, with the layers {} and with the loss {} "
                "in its stored training configuration, which is the same pair of output layer and loss by the file's own record: the weights of its last layer from each hidden unit to the two raw outputs, "
                "the two biases, and the sum of each pair.",
                code(sm["file"]), P(" for this table, and after the second review ({}) also loaded and evaluated by its own version, Keras {} (§k2loss§)", T24, v2) if m2 else " and not run",
                code(sm["keras_version"]), ", ".join(f"{x['class']} {x['units']} {x['activation']}" for x in sm["layers"]), code(str(sm["loss"]))),
              ["into the last layer from", "to the first raw output (water)", "to the second raw output", "sum of the two"], rows_m,
              P("the two columns are mirror images to within {} (the largest sum of a pair of weights) beside weights of up to {}, and the biases are {} and {}: "
                "this fits the first pairing in direction, and it is not a measurement of the model's p.",
                N(sm["sum_max_abs"], ".8f"), N(sm["weight_max_abs"], ".2f"), N(sm["bias"][0], "+.4f"), N(sm["bias"][1], "+.4f")), "model")
        para("What this last layer says, and what it does not (written after the second review). It cannot come from the matching loss with a random start, which keeps every pair sum where it started. "
             "It fits the first pairing in direction: that loss asks the two raw outputs to mirror each other on the training points. "
             "But it is far more exact than in " + ("any network trained here under that pairing" if not MR else "the networks that this project trained under that pairing") +
             ": its largest pair sum is {}, against {} to {} in the {} networks of this project, of which {} pass the bound. " +
             ("Why it is that exact is not known from this page." if not MR else
              "Why a last layer can be that exact was tested after the third review ({}). {} The test, its rule and what it does not show follow.") + ("" if m2 else " {}"),
             N(sm["sum_max_abs"], ".8f"), N(LLs["weight_sum_max_abs"][0], ".6f"), N(LLs["weight_sum_max_abs"][1], ".2f"), N(LLs["networks"]), N(LLs["pass"]), *([T26, mr_said()] if MR else []),
             *([] if m2 else [P("How Keras {} applies the pair is given above for a network of its own (§k2loss§); the stored model itself was not loaded by that version in this run.", code(sm["keras_version"])) if R2 else
                              P("How Keras {} applies the pair was not read, and the model was not run.", code(sm["keras_version"]))]))
    if MR:   # added after the third review (T-26): the mirror-image test, read from mirror.json and judged by the rule that was committed before its runs
        MRr, RL, SMm, PS = MR["record"], MR["rule"], MR["stored_model"], MR["pilot_summary"]
        MD, MS, vm, dash = MRr["data"], MRr["settings"], code(MRr["versions"]["keras"]), "–"
        run_of = {(r["arm"], r["seed"]): r for r in MR["runs"]}
        at = lambda arm, e: N(next(x["steps"] for x in run_of[(arm, MS["seeds"][0])]["series"] if x["epoch"] == e))  # noqa: E731  the optimizer's step count at the end of an epoch
        A_, B_, C_, M_ = (MS["arms"][k] for k in ("A", "B", "C", "M"))
        rate, low = N(MS["rate"], ".4f"), N(MS["rate_low"], ".5f")
        O2_ = m2["optimizer"] if m2 and m2["optimizer"]["steps"] is not None else None
        MX, Bs, EX = MRr["extra"]["settings"], MR["beside"], MR["extra"]   # added after the fourth review (T-26): the arms beside the plan, and what stands beside the rule
        nS = lambda: N(Bs["seeds"])  # noqa: E731
        listed = lambda v: v[0] if len(v) == 1 else glue(v[:-1], ", ") + [" and "] + (v[-1] if isinstance(v[-1], list) else [v[-1]])  # noqa: E731
        last_rows = MD["kept_rows"] - (MD["steps_per_epoch"] - 1) * MS["batch"]
        epoch_rows = P(" of {} rows", N(MS["batch"])) if last_rows == MS["batch"] else P(": {} of {} rows and a last one of {} rows", N(MD["steps_per_epoch"] - 1), N(MS["batch"]), N(last_rows))
        para("A test of why a last layer can be that exact (added after the third review, {}). Fresh networks of the stored model's shape ({} inputs, {} hidden units, two outputs) were trained under Keras {}. "
             "The training rows come from your four published arrays ({}): all {} water rows and {} of the {} empty rows, drawn once. "
             "Each input was scaled to mean zero and spread one over these {} rows; {} columns have no spread there and were centred only. One epoch is {} steps{}. "
             "The rule has four arms, each run with the seeds {}. "
             "Arm A: the first pairing, the learning rate held at {} for {} epochs ({} steps). "
             "Arm B: the first pairing, {} for {} epochs ({} steps), then {} to epoch {}. "
             "Arm C: the first pairing, {} for {} epochs, then {} for {} more ({} steps in all). "
             "Arm M: the matching loss, the rate held at {} for {} epochs. " +
             ("The stored file's optimizer record holds a step count of {} and a learning rate of {} (below): the steps counted when the file was saved and its last rate, nothing of the rates before. "
              "Arms A, B and M were given about that step count, and arm B that last rate; this does not repeat the stored model's training. " if O2_ else "{}{}") +
             "Every run had a process of its own, one thread and deterministic operations ({} with {}; its record is {}). "
             "The bound and the rule were committed before any run of these four arms (commit {}). The brief of that commit says that a pilot with another seed was the only run made until then. "
             "Two arms beside the rule were {} ({}): arm L, the first pairing at a rate of {} from the first step for {} epochs, and arm U, arm A's schedule with the inputs as the arrays hold them. "
             "They were run after the commit. The reviewer had run both and reported the outcome before they were run for the record, so their outcome was known beforehand: "
             "they are a described extra, not a test under a rule fixed in advance. " + T26F_REWORDED + f" ({T26}) in this paragraph: the sentence on the steps of an epoch, " +
             ("the two sentences on the stored file's optimizer record and on what arms A, B and M were given, " if O2_ else "") +
             "and the sentence on what the bound and the rule were committed before.",
             T26, N(MS["inputs"]), N(MS["hidden"]), vm, ", ".join(MS["sources"]), N(MD["water_rows"]), N(MD["empty_rows_kept"]), N(MD["empty_rows"]), N(MD["kept_rows"]),
             N(len(MD["columns_without_spread"])), N(MD["steps_per_epoch"]), epoch_rows, glue([N(x, "d") for x in MS["seeds"][:-1]], ", ") + [" and ", N(MS["seeds"][-1], "d")],
             rate, N(A_["epochs"]), at("A", A_["epochs"]), rate, N(B_["low_after"]), at("B", B_["low_after"]), low, N(B_["epochs"]),
             rate, N(C_["low_after"]), low, N(C_["epochs"] - C_["low_after"]), at("C", C_["epochs"]), rate, N(M_["epochs"]),
             *([N(O2_["steps"]), N(O2_["learning_rate"], ".5f")] if O2_ else ["", ""]), code(K2_SCRIPT), code("--mirror full"), code(MR_FILE), code(MR["committed"]["commit"]),
             T26F, T26, N(MS["rate_low"], ".5f"), N(MX["L"]["epochs"]))
        epochs_ = sorted({x["epoch"] for r in MR["runs"] for x in r["series"]})
        exact = lambda v, f=".8f": N(v, f, 0.0)  # noqa: E731  a number that run and the check form in the same way from the stored float32 values: no tolerance beyond the printed rounding
        cell = lambda r, e: next((exact(x["pair_sum_max_abs"]) for x in r["series"] if x["epoch"] == e), dash)  # noqa: E731
        ends = lambda arm, k: [r["series"][k]["pair_sum_max_abs"] for r in MR["runs"] if r["arm"] == arm]  # noqa: E731
        span = lambda v, f=".8f": P("{} to {}", exact(min(v), f), exact(max(v), f))  # noqa: E731
        table(P("Added after the third review ({}): the largest pair sum of the last layer of each fresh network at the end of the epochs fixed for the readings, by arm and seed "
                "(a dash where an arm has no reading at that epoch).", T26),
              ["epoch", "steps"] + [f"arm {r['arm']}, seed {r['seed']}" for r in MR["runs"]],
              [[N(e), next(N(x["steps"]) for r in MR["runs"] for x in r["series"] if x["epoch"] == e)] + [cell(r, e) for r in MR["runs"]] for e in epochs_],
              P("at the start the largest pair sums are {}; at the last reading they are {} in arm A, {} in arm B, {} in arm C and {} in arm M.",
                span(ends("A", 0), ".2f"), span(ends("A", -1)), span(ends("B", -1)), span(ends("C", -1), ".4f"), span(ends("M", -1), ".4f")), "mr_steps")
        layer = lambda x: [exact(x["pair_sum_max_abs"]), N(x["pair_sum_in_spacings"], ",.1f"), exact(x["bias_sum_abs"]), N(x["weight_max_abs"], ".2f"), MR_PASS[0] if x["passes"] else MR_PASS[1]]  # noqa: E731
        rows_r = [[f"arm {r['arm']}, seed {r['seed']}", N(r["last"]["steps"]), N(r["last"]["rate"], ".5f")] + layer(r["last"]) +
                  [P("{} of {}", N(MR["arms"][r["arm"]]["pass"]), N(MR["arms"][r["arm"]]["seeds"])), dash if r["last"]["passes"] else N(100.0 * r["last"]["active_share_of_that_pair"], ".1f")] for r in MR["runs"]]
        if SMm:
            rows_r.append(["the stored model", N(O2_["steps"]) if O2_ else dash, N(O2_["learning_rate"], ".5f") if O2_ else dash] + layer(SMm) + [dash, dash])
        OS_ = D["keras2"]["own_steps"] if D.get("keras2") else None
        rows_r.append([P("the {} networks of this project, lowest to highest", N(LLs["networks"])), P("{} to {}", N(OS_["lowest"]), N(OS_["highest"])) if OS_ else dash, dash,
                       P("{} to {}", N(LLs["weight_sum_max_abs"][0], ".6f"), N(LLs["weight_sum_max_abs"][1], ".2f")), dash,
                       P("{} to {}", N(LLs["bias_sum_abs"][0], ".5f"), N(LLs["bias_sum_abs"][1], ".2f")), P("{} to {}", N(LLs["weight_max_abs"][0], ".2f"), N(LLs["weight_max_abs"][1], ".2f")),
                       P("{} of {} pass", N(LLs["pass"]), N(LLs["networks"])), dash, dash])
        table(P("Added after the third review ({}): the last reading of each fresh network against the bound of the stored model's test, which is no sum of a pair of weights and no sum of the two biases "
                "above {} beside a largest weight of at least {}, with {}the {} networks of this project below them.",
                T26, N(MIRROR_SUM, ".5f"), N(MIRROR_WEIGHT, ".1f"), ("the stored model (its steps and learning rate as its file holds them) and " if O2_ else "the stored model and ") if SMm else "", N(LLs["networks"])),
              ["network", "steps", "learning rate at the last reading", "largest pair sum", "that sum in float32 spacings of the pair's larger weight", "sum of the two biases", "largest weight",
               "against the bound", "seeds of the arm that pass", "rows on which the hidden unit of the largest pair is active, %"], rows_r,
              P("{} of the {} fresh networks pass the bound at their last reading, {} of {} in arm A, {} of {} in arm B, {} of {} in arm C and {} of {} in arm M; "
                "these {} networks are {} starts ({}, {}), since for each seed the arms begin from the same weights and see the same order of rows for as long as their settings agree: "
                "arm B is arm A up to epoch {}, arm C is arm A at every reading that both have up to epoch {}, and arm M starts where arm A starts" +
                ("; the stored model's largest pair sum is {}, and {} of the fresh networks that pass end at or below it." if SMm else "{}{}."),
                N(sum(v["pass"] for v in MR["arms"].values())), N(len(MR["runs"])), *[N(MR["arms"][k_][f_]) for k_ in ("A", "B", "C", "M") for f_ in ("pass", "seeds")],
                N(len(MR["runs"])), N(len(MS["seeds"])), T26F, T26, N(B_["low_after"]), N(max(e for e in C_["readings"] if e <= C_["low_after"] and e in A_["readings"])),
                *([exact(SMm["pair_sum_max_abs"]), N(SMm["fresh_that_pass_at_or_below_it"])] if SMm else ["", ""])), "mr_rule")
        tests = []
        for n_, arm_, what in MR_TESTS:
            tests += P("{}, {}: arm {} passes in {} of {} seeds, so {} is {}. ", n_, what, arm_, N(RL[n_]["pass"]), N(RL[n_]["seeds"]), n_, RL[n_]["verdict"])
        n4, in32 = MR_CARRY[0], [x for k_ in MR["arms"] for x in (N(MR["arms"][k_]["pass_in_float32"]), N(MR["arms"][k_]["seeds"]), k_)]
        para("How the test came out, by the rule fixed beforehand (added after the third review, {}). {}"
             "{}, {} (a carry-over from the made-up data, not a test): arm {} passes in {} of {} seeds, and no pair sum is further than {} from its start at any reading (bound {}), so {} {}. "
             "{}. {} The sums are formed in plain floats from the float32 weights, as for the stored model; formed in float32 arithmetic they give " +
             ("the same counts" if all(v["pass"] == v["pass_in_float32"] for v in MR["arms"].values()) else "other counts") + " ({}). "
             f"The furthest that a pair sum of arm {MR_CARRY[1]} is from its start {T26F_UP} ({T26}).",
             T26, tests, n4, MR_CARRY[2], MR_CARRY[1], N(RL[n4]["pass"]), N(RL[n4]["seeds"]), N(round_up(RL[n4]["furthest_from_start"], 6), ".6f", 0.0), N(RL[n4]["bound"], ".3f"), n4,
             MR_HOLDS[0] if RL[n4]["holds"] else MR_HOLDS[1], mr_clause(MR), mr_beside(), glue([P("{} of {} in arm {}", *in32[k_:k_ + 3]) for k_ in range(0, len(in32), 3)], ", "))
        para("The rule as it was committed before the runs (added after the third review, {}; commit {}): the items S1 to S4 of the brief and its item on the sentence the page may print, "
             "word for word.", T26, code(MR["committed"]["commit"]))
        for k_, it in enumerate(MR["committed"]["items"]):
            add("q", ["> " + it])
            add("blank", [">"] if k_ < len(MR["committed"]["items"]) - 1 else [""])
        # added after the fourth review (T-26): what the readings and the two arms beside the rule show. No number of this part enters S1 to S4 or the rule's sentence
        A_s, B_s, C_s, arms_x = Bs["A"], Bs["B"], Bs["C"], list(Bs["counts"])
        exact8 = lambda v: N(v, ".8f", 0.0)  # noqa: E731
        extra_terms = ("arms L and U are no part of the rule: the reviewer had run both and reported the outcome before they were run for the record, so their outcome was known beforehand, "
                       "and they are a described extra, not a test under a rule fixed in advance")
        beside = P("What stands beside the rule's outcome ({}, {}). No number of this paragraph, of §mr_pass§ or of §mr_extra§ enters S1 to S4 or the rule's sentence. "
                   "§mr_pass§ counts, for each arm, the seeds that pass at each reading. In arm A {}; seed by seed, {}. ", T26F, T26, mr_reached(),
                   glue([P("seed {} passes at every reading from {} steps on", N(x["seed"], "d"), N(x["steps"])) if x["steps"] is not None else
                         P("seed {} does not pass at the last reading", N(x["seed"], "d")) for x in A_s["first_by_seed"]], ", "))
        if OS_:
            side_r = mr_range_side(OS_["highest"], A_s["first_any"]["steps"] if A_s["first_any"] else None)
            beside += P("This project's {} networks were trained for {} to {} steps", N(LLs["networks"]), N(OS_["lowest"]), N(OS_["highest"]))
            beside += (["; no seed of arm A passes at any reading. "] if side_r == "never" else
                       P(": " + ("all below" if side_r == "below" else "not all below") + " the {} steps of the first reading at which a seed of arm A passes" +
                         ("; the last reading before it, at which none passes, is at {} steps, and there is no reading between the two. " if A_s["last_none"] else "{}, which is its first reading. "),
                         N(A_s["first_any"]["steps"]), N(A_s["last_none"]["steps"]) if A_s["last_none"] else ""))
        side_b = mr_b_side(B_s["pass_before"], B_s["came"], B_s["went"], Bs["seeds"])
        beside += P("In arm B {} of {} seeds had passed at {} steps, the last reading before its rate was lowered, and {} of {} pass at the end; {} came to pass after the rate was lowered and {} "
                    "stopped passing. ", N(B_s["pass_before"]), nS(), N(B_s["low_after"]["steps"]), N(B_s["pass_last"]), nS(), N(B_s["came"]), N(B_s["went"]))
        beside += (["S2 then shows only that lowering the rate afterwards does not undo it; it is no evidence about steps at the lowered rate. "] if side_b == "only_not_undone" else
                   ["No seed came to pass at the lowered rate: S2 is then no evidence that steps at the lowered rate are enough. "] if side_b == "none_came" else
                   ["For the seeds that came to pass, the steps at the lowered rate are part of what S2 counts. "])
        beside += P("In arm C the largest pair sum goes from {} between {} steps, where its rate is lowered, and {} steps: it falls in {} of {} seeds, and {} of {} pass at the end. ",
                    glue([P("{} to {} (seed {})", exact(x["at_switch"]), exact(x["at_end"]), N(x["seed"], "d")) for x in C_s["by_seed"]], ", "), N(C_s["low_after"]["steps"]), N(C_s["last"]["steps"]),
                    N(C_s["fell"]), nS(), N(C_s["last"]["pass"]), nS())
        lx_, ux_ = [r for r in EX if r["arm"] == "L"], [r for r in EX if r["arm"] == "U"]
        beside += P("Arms L and U were added after the fourth review. The reviewer had run both and reported the outcome before they were run for the record, so their outcome was known beforehand: "
                    "they are a described extra, not a test under a rule fixed in advance, and they have no part in S1 to S4 or in the rule's sentence. "
                    "Arm L is the first pairing at a rate of {} from the first step, for {} steps: {} of {} seeds pass, with largest pair sums of {} and sums of the two biases of {} at the last reading (§mr_extra§). "
                    "Arm U is arm A's schedule with the inputs as the arrays hold them: {} of {} seeds pass, with largest pair sums of {}. ",
                    N(MS["rate_low"], ".5f"), N(Bs["L"]["last"]["steps"]), N(Bs["L"]["pass"]), nS(), listed([exact(r["last"]["pair_sum_max_abs"]) for r in lx_]),
                    listed([exact(r["last"]["bias_sum_abs"]) for r in lx_]), N(Bs["U"]["pass"]), nS(), listed([exact(r["last"]["pair_sum_max_abs"]) for r in ux_]))
        for r, q in zip(ux_, Bs["U"]["by_seed"]):
            if r["last"]["passes"]:
                beside += P("In seed {}, which passes, the hidden units are active on {} rows at the end. ", N(r["seed"], "d"), listed([N(v) for v in r["series"][-1]["active_rows"]]))
            elif q["no_row_from"]:
                still = q["sum_same_from"]["steps"] >= r["last"]["steps"]
                beside += P("In seed {}, which does not pass, the hidden unit of the largest pair is active on no row from {} steps on, and that pair sum " +
                            ("still changed before the last reading{}. " if still else "is the same at every reading from {} steps on. "),
                            N(r["seed"], "d"), N(q["no_row_from"]["steps"]), "" if still else N(q["sum_same_from"]["steps"]))
            else:
                beside += P("In seed {}, which does not pass, the hidden unit of the largest pair is active on {} rows at the end. ", N(r["seed"], "d"), N(q["rows_last"]))
        beside[-1] = beside[-1].rstrip()
        add("p", beside)
        add("blank", [""])
        epochs_x = sorted({c["epoch"] for cs in Bs["counts"].values() for c in cs})
        steps_x = {c["epoch"]: c["steps"] for cs in Bs["counts"].values() for c in cs}
        table(P("{} ({}): how many of the {} seeds of each arm pass the bound at the end of each epoch fixed for the readings, with a dash where an arm has no reading; " + extra_terms + ".",
                T26F.capitalize(), T26, nS()),
              ["epoch", "steps"] + [f"arm {k_}" for k_ in arms_x],
              [[N(e), N(steps_x[e])] + [next((N(c["pass"]) for c in Bs["counts"][k_] if c["epoch"] == e), dash) for k_ in arms_x] for e in epochs_x],
              P("the seeds that pass at the last reading of their arm: {}.", glue([P("{} of {} in arm {}", N(Bs["counts"][k_][-1]["pass"]), nS(), k_) for k_ in arms_x], ", ")), "mr_pass")
        table(P("{} ({}): the last reading of each network of arms L and U against the bound of §mr_rule§; " + extra_terms + ".", T26F.capitalize(), T26),
              ["network", "steps", "learning rate at the last reading", "largest pair sum", "that sum in float32 spacings of the pair's larger weight", "sum of the two biases", "largest weight",
               "against the bound", "seeds of the arm that pass", "rows on which the hidden unit of the largest pair is active, %"],
              [[f"arm {r['arm']}, seed {r['seed']}", N(r["last"]["steps"]), N(r["last"]["rate"], ".5f")] + layer(r["last"]) +
               [P("{} of {}", N(Bs[r["arm"]]["pass"]), nS()), dash if r["last"]["passes"] else N(100.0 * r["last"]["active_share_of_that_pair"], ".1f")] for r in EX],
              P("{} of {} seeds pass in arm L and {} of {} in arm U.", N(Bs["L"]["pass"]), nS(), N(Bs["U"]["pass"]), nS()), "mr_extra")
        fails_ = [r["last"]["active_share_of_that_pair"] for r in MR["runs"] if not r["last"]["passes"]]
        para("What the test shows, and what it does not (added after the third review, {}). These are fresh networks, trained on your published arrays with scaled inputs under Keras {}. "
             "The stored model's own data and its schedule are not at hand. {}"
             "It is one data set, with {} seeds for each arm. "
             "For a network that does not pass, the last column of §mr_rule§ gives the share of rows on which the hidden unit of its largest pair is active: "
             "a hidden unit that is active on no row passes no gradient to its pair of weights. " +
             ("In the {} networks that do not pass, that share is {} to {} %. " if fails_ else "{}{}{}") + "The column is printed for the reader; it is not part of a verdict.",
             T26, vm, mr_shows("para"), N(len(MS["seeds"])), *([N(len(fails_)), N(100 * min(fails_), ".1f"), N(100 * max(fails_), ".1f")] if fails_ else ["", "", ""]))
        PU, PSc, PM = PS["unscaled"], PS["scaled"], PS["matching"]
        e_mid, e_end = (str(MS["pilot"]["readings"][k_]) for k_ in (-2, -1))
        PUx = Bs["pilot_unscaled"]
        still_ = P("The {} units that were active on under {} % of the rows at the end, at the end of epoch {} and of epoch {} ({}, {}): {}. "
                   "A unit with no active row at both readings has the same pair sum at both. ",
                   N(len(PUx["units"])), N(100 * MR_ACTIVE_FEW, ".0f"), N(PUx["epochs"][0]), N(PUx["epochs"][1]), T26F, T26,
                   glue([P("unit {} was active on {} and {} rows, with a pair sum of {} and {}", N(x["unit"] + 1), N(x["rows"][0]), N(x["rows"][1]), exact8(x["pair_sums"][0]), exact8(x["pair_sums"][1]))
                         for x in PUx["units"]], "; "))
        BP = MR["committed"].get("pilot")
        shares_ = [[int(round(100 * v)) for v in x["active_share"]] for x in (PSc, PM)]
        same_ = bool(BP) and (BP["active_percent"] in shares_ + [[min(x[0] for x in shares_), max(x[1] for x in shares_)]] and round(PM["furthest_from_start"], 6) == BP["moved"])
        brief_ = P(" The brief of commit {} gives, for the pilot that was run before the commit ({}, {}): with scaled inputs all four units active on {} % to {} % of rows, and under the matching "
                   "loss a pair sum that moved by {}. The run of the record gives {} % to {} % under the first pairing, {} % to {} % under the matching loss, and {}: " +
                   ("the same at the brief's rounding." if same_ else
                    "these differ. The fourth review gives the reason: the run made before the commit scaled the inputs after the cast to float32, and the run of the record scales them before "
                    "the cast. The check does not test that reason."),
                   code(MR["committed"]["commit"]), T26F, T26, N(BP["active_percent"][0]), N(BP["active_percent"][1]), N(BP["moved"], ".6f", 0.0),
                   pc(PSc["active_share"][0], 1), pc(PSc["active_share"][1], 1), pc(PM["active_share"][0], 1), pc(PM["active_share"][1], 1),
                   N(PM["furthest_from_start"], ".7f")) if BP else []
        para("The pilot (added after the third review, {}; seed {}, {} epochs; not part of any verdict). A pilot was run before the rule was committed, and it is why the test scales its inputs. "
             "The numbers here are from a run of the same seed made for the record, by the script of the test. "
             "With the inputs as the arrays hold them, under the first pairing, {} of the {} hidden units were active on under {} % of the {} rows at the end of epoch {}. "
             "At the end of epoch {} it was {} of them, and the units were active on {} rows. {}"
             "With scaled inputs every hidden unit was active on {} to {} % of the rows at every reading under the first pairing; under the matching loss, on {} to {} %. "
             "With scaled inputs the largest pair sum went from {} to {} in {} steps under the first pairing; under the matching loss it was {} at the start and {} at the end "
             "(no pair sum moved by more than {}). " + f"That number {T26F_UP} ({T26})." + "{}",
             T26, N(MS["pilot"]["seed"], "d"), N(MS["pilot"]["epochs"]), N(PU["rarely_active"][e_mid]), N(PU["units"]), N(100 * MR_ACTIVE_FEW, ".0f"), N(MD["kept_rows"]), N(int(e_mid)),
             N(int(e_end)), N(PU["rarely_active"][e_end]), glue([N(v) for v in PU["active_rows_at_the_end"][:-1]], ", ") + [" and ", N(PU["active_rows_at_the_end"][-1])], still_,
             N(100 * PSc["active_share"][0], ".1f"), N(100 * PSc["active_share"][1], ".1f"), N(100 * PM["active_share"][0], ".1f"), N(100 * PM["active_share"][1], ".1f"),
             exact(PSc["pair_sum_max_abs"][0], ".4f"), exact(PSc["pair_sum_max_abs"][1], ".4f"), N(PSc["steps"]), exact(PM["pair_sum_max_abs"][0], ".4f"), exact(PM["pair_sum_max_abs"][1], ".4f"),
             N(round_up(PM["furthest_from_start"], 7), ".7f", 0.0), brief_)
    if sm and m2:   # added after the second review (T-24): the stored model loaded and evaluated by its own version
        O2, S2, OS, SN = m2["optimizer"], R2["search"], D["keras2"]["own_steps"], R2["saved_names"]
        para("The stored model loaded and evaluated by its own version (added after the second review, {}). Keras {}, given the file with the loss and the optimizer that the file stores ({}; {}, learning rate {}), "
             "reports a loss of {} on {} made-up inputs. That is the loss with a sigmoid on each raw output ({} by hand, from the weights as the file holds them) and not a loss worked out from p ({} by Keras's formula with its clip, "
             "{} without a clip); "
             "and what the loaded model gives as its output is the softmax of its raw outputs, within {} (§k2loss§). "
             "This shows which loss that version computes for this file when the model is evaluated with what the file stores; for the untrained network of §k2loss§ the calls that train gave the same loss "
             "as the call that evaluates. "
             "It does not show on which data or for how long the model was trained, it is not a measurement of the model's p on real points, and it does not explain why the last layer is so exact a mirror image" +
             (" (the test above, added after the third review, is about that)." if MR else "."),
             T24, v2, code(str(m2["loss"])), O2["class"], N(O2["learning_rate"], ".6f"), N(m2["evaluate"], ".6f"), N(m2["settings"]["points"]), N(m2["by_hand"]["sigmoid_each"], ".6f"),
             N(m2["by_hand"]["softmax_binary"], ".6f"), N(m2["by_hand"]["cross_entropy_p"], ".6f"), N(round_up(m2["predict_minus_softmax_max_abs"], 6), ".6f"))
        if O2["steps"] is not None and O2["names"]:
            names, pre = O2["names"], SN["prefix"]
            ends = lambda t: sum(1 for n in names if n.endswith(t))  # noqa: E731
            arrays = 2 * sum(1 for x in sm["layers"] if x["class"] == "Dense")
            case = {c["case"]: c for c in SN["cases"]}
            c1, c2, c3, c4 = (case[k] for k, _ in K2_SAVED)
            para("The stored file's optimizer record (added after the second review, {}). Read with h5py, it holds a step count of {} ({}) and {} further arrays, {} with names that end in {} and {} in {}" +
                 (", one of each for each of the model's {} weight arrays. " if ends("/m:0") == ends("/v:0") == arrays else "{}. ") +
                 "The file does not say over which data or with which learning rates these steps were taken. "
                 "Beside it, the {} networks that this page judges (the first-stage networks of its three runs, files named {}; the runs folder holds {} network files of all comparisons) record {} to {} "
                 "steps in their own files (in {} of them the count is the number of epochs in the network's training record times the batches of {} in an epoch). "
                 "Of the stored file's {} names, {} start with {}. In a test under Keras {}, made with the first network of §k2loss§ (one call of `train_on_batch` stands for the batch "
                 "of training: at that network's learning rate it makes the optimizer's record and leaves the weights as they are), a network {} has {} in front of {} of its {} names and a step count of {}; "
                 "{} has it in front of {} of {}, with a step count of {}; {}, in front of {} of {}, with a step count of {}; and {}, in front of {} of {}, with a step count of {}. "
                 "What the test shows: in the {} cases in which the optimizer's record was restored from a file before saving, no name has the prefix and the step count goes on from the file's; "
                 "in the {} others every name has it, and after a load without the training record the count starts again. "
                 "The stored file's names are without the prefix, as in the first kind (sentence rewritten in the fix round after the review of {}); "
                 "other ways to such names were not looked for, and the test says nothing about what was done with the stored model.",
                 T24, N(O2["steps"]), code(next(n for n in names if "/" not in n)), N(len(names) - 1), N(ends("/m:0")), code("m:0"), N(ends("/v:0")), code("v:0"),
                 N(arrays) if ends("/m:0") == ends("/v:0") == arrays else "", N(OS["networks"]), code("B_h4_s<seed>.keras"), N(OS["network_files_in_the_runs_folder"]),
                 N(OS["lowest"]), N(OS["highest"]), N(OS["epochs_times_batches"]), N(OS["batch"]),
                 N(len(names)), N(sum(1 for n in names if n.startswith(pre))), code(pre), v2, c1["case"], code(pre), N(c1["with_prefix"]), N(len(c1["names"])), N(c1["steps"]),
                 c2["case"], N(c2["with_prefix"]), N(len(c2["names"])), N(c2["steps"]), c3["case"], N(c3["with_prefix"]), N(len(c3["names"])), N(c3["steps"]),
                 c4["case"], N(c4["with_prefix"]), N(len(c4["names"])), N(c4["steps"]), N(sum(1 for _, r_ in K2_SAVED if r_)), N(sum(1 for _, r_ in K2_SAVED if not r_)), T24)
        both_read = bool(S2 and S2["dowsernn"] and S2["dowserpy"])
        hits = lambda k: S2[k]["found_in"]  # noqa: E731
        found = [f for k in ("dowsernn", "dowserpy") for f in hits(k)] if both_read else []
        gsr, gs = k2_script(R2)
        ql = lambda k: P("{} (line {})", code(gsr[k]["text"]), N(gsr[k]["line"], "d"))  # noqa: E731  a quoted line of the group's script with its number
        para("The script that trained the stored model is not at hand (added after the second review, {}). The file's training record names {} metric classes that Keras {} does not have, {}; "
             "each was given a stand-in that returns zero when the model was loaded." +
             (" As text, these names stand in {} of the {} files of your repository and in {} of the {} files of the pipeline's folder" +
              (": in no file but the stored model itself." if found else ".") if both_read else "{}{}{}{}") +
             (" Your present {} (its sha256 begins {}; read as text by {}, not run) builds another network and compiles other metrics: it sets {}, {}, {} and {}, where the stored model has a first layer of {} units, "
              "a stored learning rate of {} and, beside accuracy, the metric classes named above. And it is not written for Keras {}: it has {}, and {} stands in a {} (line {}) whose only handler is {} (line {}). "
              "Keras {} has a {} without {}: asking for it raises {} in that environment, which that handler does not catch. So under Keras {} that line, once the script reaches it, would stop the script. "
              "This is inferred from the attribute test; your script itself was not run under either version." if gs else "{}" * 21),
             T24, N(len(m2["stand_ins"])), v2, glue([code(n) for n in m2["stand_ins"]], " and "),
             *([N(len(hits("dowsernn"))), N(S2["dowsernn"]["files"]), N(len(hits("dowserpy"))), N(S2["dowserpy"]["files"])] if both_read else ["", "", "", ""]),
             *([code(gs["file"]), code(gs["sha256"][:12]), code(K2_SCRIPT), ql("hidden_dim"), ql("learning_rate"), ql("epochs"), ql("metrics"), N(next(x["units"] for x in sm["layers"] if x["class"] == "Dense")),
                N(O2["learning_rate"], ".6f"), v2, ql("saving"), ql("load"), code(gs["try"]["text"]), N(gs["try"]["line"], "d"), code(gs["try"]["handlers"][0]["text"]), N(gs["try"]["handlers"][0]["line"], "d"),
                v2, code("keras.saving"), code("load_model"), code(str(gs["keras_saving"]["raises"])), v2] if gs else [""] * 21))
    if not sm:
        para("The last layer of the model stored with the pipeline was not read in this run, because the pipeline's folder was not given; with it, the page shows that layer here.")
    place = lambda repo, r, was_read: [repo, code(r["file"]), lines_of(r), code(r["text"]), r["effect"], seen(r, was_read)]  # noqa: E731
    picked = [r for r in GR["dowserpy"] if r["effect"] == PICKED]
    table(["Every place found in your training repository (dowsernn) and in the pipeline's scripts (DowserPy) where the size of p matters, and what halving the log-odds does there."],
          ["repository", "file", "line", "code", "effect of halving the log-odds", "found at this line in this run"],
          [place("dowsernn", r, GR["dowsernn_read"]) for r in GR["dowsernn"]] + [place("DowserPy", r, GR["dowserpy_read"]) for r in GR["dowserpy"]],
          P("counts made with a cut-off of {} on one network stay as they are; the cut-offs of {} and {}, and every sum, mean or other function of p, depend on the doubled log-odds; "
            "and where the pruning keeps the set of waters with the highest sum of p ({}, lines ", half, N(0.9, ".1f"), N(0.8, ".1f"), code(picked[0]["file"].split("/")[-1])) +
          glue([lines_of(r) for r in picked], " and ") + ["), the waters that are kept can change"] +
          (["."] if GR["dowserpy_read"] else ["; the pipeline's rows are printed as stored, because its folder was not given to this run."]), "places")
    PA, AC = GR["pipeline_acts"], GR["accuracy"]
    cx = PA["context"]
    at = lambda k: [N(cx[k]["first"], "d")] + ([] if not GR["dowserpy_read"] or (cx[k]["found_at"] and cx[k]["first"] in cx[k]["found_at"]) else [" (NOT at this line in this run)"])  # noqa: E731
    span = lambda v: P("{} to {}", N(min(v), "d"), N(max(v), "d"))  # noqa: E731
    in_fn = [x for x in ACT_PLOT if cx[C_PLOT_DEF]["first"] < x < cx[C_NEXT_DEF]["first"]]   # the quoted rows inside the function that makes the plot
    para("Where each place of the pipeline acts (added after the second review). The pipeline's {} calls {} without its plot option (line {}), and {} is called only under {} (line {} of {}). "
         "So the rows of lines {} of {} (§places§ and §shown§), which lie inside {}, the row of line {} that calls it, and the function of line {} that only it uses act only when {} is asked for a plot; "
         "and P = exp(−(0.5 − p)²) (line {}) is formed from p only with the default sort key (line {}). In a run of the pipeline as {} starts it, the places that act are lines {} of {} and those of {}."
         + ("" if GR["dowserpy_read"] else " These lines are printed as stored, because the pipeline's folder was not given to this run."),
         code("main.py"), code("evaluate_waters"), at(C_MAIN), code("plot_water_data"), code(cx[C_IF_PLOT]["text"]), at(C_IF_PLOT), code(EVAL_FILE.split("/")[-1]),
         span(in_fn), code(EVAL_FILE.split("/")[-1]), code("plot_water_data"), N(max(ACT_PLOT), "d"), N(min(ACT_PLOT), "d"), code("evaluate_waters"),
         N(next(r["first"] for r in GR["dowserpy"] if r["text"].startswith("P = gaussian(")), "d"), at(C_SORT), code("main.py"), span(ACT_RUN), code(EVAL_FILE.split("/")[-1]), code(PRUNE_FILE.split("/")[-1]))
    para("A word used loosely above (added after the second review). In {} (line {}), {} (line {}) and {} (line {}) the value named {} is the probability that the network gives to the true label of a point ({}), "
         "not the water output p; for a point labelled water the two are the same, and for a point labelled empty it is one minus p. Halving the log-odds acts on it as on p, so the effects in §places§ stand as written.",
         code(AC[0]["file"]), N(AC[0]["first"], "d"), code(AC[1]["file"]), N(AC[1]["first"], "d"), code(AC[2]["file"]), N(AC[2]["first"], "d"), code("accuracy_values"), code(AC[0]["text"]))
    table(["Places where p is stored or drawn as it is, with no cut-off, no sum and no other function of it."],
          ["repository", "file", "line", "code", "found at this line in this run"],
          [["dowsernn" if r["repo"] == "dowsernn" else "DowserPy", code(r["file"]), lines_of(r), code(r["text"]), seen(r, GR["dowsernn_read"] if r["repo"] == "dowsernn" else GR["dowserpy_read"])] for r in GR["shown"]],
          ["a reader of these files and plots sees a p whose log-odds are doubled."], "shown")
    para("Two one-line ways to get an output that is not doubled in new training: keep the softmax layer of two outputs and use {}; or use one output, {}, with {}. "
         "On the made-up data of §toy§ both give a slope of one and a best factor of one.", code('loss="categorical_crossentropy"'), code('Dense(1, activation="sigmoid")'), code('loss="binary_crossentropy"'))
    h2s = lambda *ps: sum(sg(logit(x) / 2) for x in ps)  # noqa: E731  the sum of p of a set of waters after halving the log-odds
    assert 0.99 + 0.6 < 0.9 + 0.8 and h2s(0.99, 0.6) > h2s(0.9, 0.8)   # the example below: the pair with the lower sum of p has the higher sum after halving
    para("For networks that are already trained, halving the log-odds is the theory's answer. It is the answer on made-up data. It is not exactly the answer on the real networks: "
         "on the held-out test points their best factor is {} to {}, and it depends on the mix of points. "
         "This page does not say that the group's results are wrong. A count made with a cut-off of {} on one network's p is the same before and after, because halving the log-odds does not change their sign. "
         "The waters that the pipeline's pruning keeps can differ, though: among clashing waters it keeps the set with the highest sum of p, and halving can change which set that is. "
         "Two waters of p {} and {} sum to {}, less than two of {} and {} ({}); after halving they sum to {}, more than the other two ({}). "
         "This page did not run the pipeline and does not know how often that happens.",
         NT(A["t"][1], ".2f"), NT(A["t"][2], ".2f"), half, N(0.99, ".2f"), N(0.6, ".1f"), N(0.99 + 0.6, ".2f"), N(0.9, ".1f"), N(0.8, ".1f"), N(0.9 + 0.8, ".2f"), N(h2s(0.99, 0.6), ".2f"), N(h2s(0.9, 0.8), ".2f"))

    # ------------------------------------------------------------------ 7 limits, 8 the check
    h2("7. Limits")
    for s in LIMITS[:-1] + ((LIMITS[-1],) if sm and not MR else () if sm else (NO_MODEL,)):
        add("static", ["- " + s])
    if sm and MR:   # rewritten after the third review (T-26): the last limit says what the rule's outcome allows, where it had said 'than any network trained here'
        add("p", ["- "] + P("The stored model's last layer (§model§) fits the first pairing; it does not show how that model was trained. It is a far more exact mirror image than any of the {} networks "
                            "of this project. A test of this was added after the third review ({}). {} The test used fresh networks on your published arrays, with scaled inputs, under Keras {}. "
                            "The stored model's own data and schedule are not at hand. {} "
                            "Its p was not measured here: no factor of this page is a factor of the group's model.", N(LLs["networks"]), T26, mr_said(), code(MR["record"]["versions"]["keras"]), mr_shows("item")))
    elif MR:
        add("p", ["- "] + P("Added after the third review ({}): a test of why a last layer can be as exact a mirror image as the stored one. {} The test used fresh networks on your published arrays, "
                            "with scaled inputs, under Keras {}. {}", T26, mr_said(), code(MR["record"]["versions"]["keras"]), mr_shows("item")))
    if R2:   # added after the second review (T-24): what is still not known now that Keras 2.10.0 was read and run
        gs_ = k2_script(R2)[1]
        add("p", ["- "] + P("Added after the second review ({}). Keras {} was read and run (§keras2§, §k2loss§, §k2toy§), so what that version does with the pair of output layer and loss is shown above, "
                            "for a softmax that Keras's own softmax activation function made, which is what the string {} names in your script and in this project's script. Still not known: ",
                            T24, v2, code('"softmax"')) +
            (P("the stored model's p on real points was not measured; the script that trained it is not at hand, since the file's training record names metric classes that are in neither repository" +
               (" and your present script builds other layers and compiles other metrics; that a line of your present script would stop under Keras {} is inferred from an attribute test, "
                "the script was not run; " if gs_ else "{}; ") +
               ("the file's optimizer record counts {} steps, and the file does not say over which data or with which learning rates they were taken; " if m2["optimizer"]["steps"] is not None else "{}"),
               v2 if gs_ else "", N(m2["optimizer"]["steps"]) if m2["optimizer"]["steps"] is not None else "") if m2 else
             ["the stored model was not loaded by that version in this run, and its p on real points was not measured; "]) +
            P("reading and running the version says what that code does with the pair, not on which data or for how long the group trained; and the runs of Keras {} were made in "
              "a separate environment that {} describes (step 13c), not by the interpreter that made the rest of this page.", v2, code("run_all.sh")))
    else:
        add("static", ["- " + NO_KERAS2])
    add("blank", [""])
    h2("8. What the check covers")
    add("static", [CHECK_INTRO])
    add("blank", [""])
    for k, s in enumerate(COVERS):
        add("static", [f"{k + 1}. {s}"])
    add("blank", [""])
    add("static", [DEPENDENT_TEXT])
    add("blank", [""])
    first, kinds_, groups = copies_text(COPIES)
    add("static", [first])
    add("blank", [""])
    add("static", [kinds_])
    add("blank", [""])
    add("static", ["The copies, by what they break, with the number in each group:"])
    add("blank", [""])
    for g in groups:
        add("static", [g])
    add("blank", [""])
    add("static", ["Not covered:"])
    add("blank", [""])
    for s in NOT_COVERED:
        s = s if isinstance(s, str) else s[bool(R2)]   # a pair: without and with the record of Keras 2; an empty one is left out
        why = next((w for w in NC_WHY if w in s), None) if MR else None
        if why:   # rewritten after the third review (T-26): with the mirror-image test this item says what the rule's outcome allows, where it had said 'is not known'
            before, after = s.split(why)
            add("p", ["- " + before] + P("Rewritten after the third review ({}): why a last layer can be that exact was tested. {} How the stored model itself was trained is not known: "
                                         "its data and its schedule are not at hand.", T26, mr_said()) + [after])
        elif s:
            add("static", ["- " + s])
    for s in NOT_COVERED_T26 + NOT_COVERED_T26F if MR else (NO_MIRROR,):
        add("static", ["- " + s])
    add("blank", [""])
    add("static", [REVIEW + " " + REVIEW_T24 + " " + T24_REVIEWED])
    add("blank", [""])
    add("static", [f"What that further round changed (the fix round of {T24}; not reviewed):"])
    add("blank", [""])
    for s in REVIEW_FIX:
        add("static", ["- " + s])
    add("blank", [""])
    add("static", [REVIEW_T26 + " " + T26_REVIEWED])
    add("blank", [""])
    add("static", [f"What that further round changed ({T26F[len('added '):]}, {T26}; not reviewed):"])
    add("blank", [""])
    for s in REVIEW_T26F:
        add("static", ["- " + s])
    ref = lambda m: f"Table {tn[m.group(1)]}" if m.group(1) in tn else "a table that this run could not make"  # noqa: E731  the references to tables, written §key§ above, become 'Table N'
    return [(kind, [re.sub(r"§(\w+)§", ref, x) if isinstance(x, str) else x for x in parts]) for kind, parts in L]


COUNTS = ("found", "map_found", "new_density", "deposited_poor_found", "map_poor_found")   # measures that are numbers of waters; the two others are per cent
LIMITS = ("One factor for a whole network is a simple correction: it cannot mend a p that is wrong in one way where p is small and in another where p is large (§reliability§ shows such a case).",
          "The best factor depends on the mix of points (§mix§). No mix of labelled points stands for the cavity grid, so no factor found here is the right one for the grid.",
          "The factor 0.65 was fitted on the held-out test points' own labels. Its list is a sensitivity row, not a forecast: it shows whether the result depends on the factor.",
          "Deposited models are incomplete, so points labelled empty can be real waters. Every cross-entropy here is against the deposited labels, and the shares of §grid§ count deposited waters only.",
          "The second stage was fitted again on the changed scores with the same refit seeds. Nothing was trained again: no network was trained with a loss that matches its output layer, "
          "so this page does not say what such networks would give.",
          "Three runs. Three differences of pure noise share a sign one time in four, which is why the rule also asks for a mean above the gap G; G itself comes from four lists only.",
          "The 9SMI test covers one structure, 7R44, and its share is counted on lists cut to the yardstick's number of waters, not on the published list. Its verdict holds by a hundredth of a point: "
          "it turns with one confirmed water in one list and with other ways of counting (§smi_more§). Those other ways were chosen after the lists had been seen, so they are a description, not a test.",
          "The stored model's last layer (§model§) fits the first pairing; it does not show how that model was trained, and it is a far more exact mirror image than any network trained here. "
          "Its p was not measured here: no factor of this page is a factor of the group's model.")
NO_MODEL = "The model stored with the pipeline was not read in this run (its folder was not given), so this page shows nothing about it; no factor of this page is a factor of the group's model."
NO_KERAS2 = (f"The record of Keras 2 (`{K2_FILE}`, which `{K2_SCRIPT}` writes with an interpreter that has the version that saved the stored model) was not in the output folder in this run: "
             "how that version applies the pair of output layer and loss is not shown on this page.")
CHECK_INTRO = ("`python scripts/calibration.py check` counts the page again from the inputs with code of its own and compares three things: its own numbers with `calibration.json`; "
               "every line of this page with the same line laid out from its own numbers (each number has to be the check's number at the printed rounding; words, labels and quoted code have to be the same text); "
               "and the page with the page that `calibration.json` gives, character for character. Its numbered lines cover:")


def render(J):
    return "\n".join("".join(show(x) for x in parts) for _, parts in page(J)) + "\n"


def toy_mirror(T):
    """made-up data, the two raw outputs of the last layer: what does not fit 'mirror images under the first pairing, not under the matching loss' ([] = all fits)"""
    by, bad = {(r["seed"], r["head"]): r for r in T["rows"]}, []
    for seed in T["settings"]["seeds"]:
        one, two = by[(seed, "1")], by[(seed, "2")]
        bad += [] if one["mirror"]["corr"] < -0.999 and one["mirror"]["sum_max_abs"] < one["mirror"]["diff_sd"] / 50 else [f"seed {seed}: the raw outputs of head 1 are not mirror images"]
        bad += [] if two["mirror"]["corr"] > -0.9 and two["mirror"]["sum_sd"] >= two["mirror"]["diff_sd"] / 2 else [f"seed {seed}: the raw outputs of head 2 mirror each other"]
        bad += [] if abs(two["keras_loss"] - two["ce_output"]) <= 1e-4 else [f"seed {seed}: Keras's loss of head 2 is not the cross-entropy of p"]
    return bad


def c_model(sm):
    """a stored model against 'trained under the same pairing': a last layer Dense(2, softmax), binary cross-entropy as the loss of its training configuration, and
    two columns that are mirror images (no sum of a pair of weights, nor of the two biases, above MIRROR_SUM, beside a largest weight above MIRROR_WEIGHT). [] = all fits"""
    last, bad = sm["layers"][-1], []
    bad += [] if (last["class"], last["units"], last["activation"]) == ("Dense", 2, "softmax") else [f"the last layer is {last}"]
    bad += [] if sm["loss"] == "binary_crossentropy" else [f"the loss is {sm['loss']}"]
    sums, big = [abs(w[0] + w[1]) for w in sm["kernel"]] + [abs(sm["bias"][0] + sm["bias"][1])], max(abs(v) for w in sm["kernel"] for v in w)
    bad += [] if max(sums) <= MIRROR_SUM and big >= MIRROR_WEIGHT else [f"the largest sum of a pair is {max(sums):.1e} beside a largest weight of {big:.2f}"]
    return bad


def toy_weights(T):
    """made-up data, the weights of the last layer (not its outputs): what does not fit 'the matching loss keeps every sum of a pair of weights where it started, and a
    random start is no mirror image; the first pairing starts from the same weights and its raw outputs mirror each other without the weights doing so' ([] = all fits)"""
    by, bad = {(r["seed"], r["head"]): r for r in T["rows"]}, []
    for seed in T["settings"]["seeds"]:
        one, two = by[(seed, "1")], by[(seed, "2")]
        bad += [] if two["pairs"]["weight_sum_change_max_abs"] <= 1e-4 and two["pairs"]["bias_sum_change_abs"] <= 1e-4 else [f"seed {seed}: a pair sum of head 2 changed in training"]
        bad += [] if min(two["pairs"]["start"]["weight_sum_max_abs"], two["pairs"]["end"]["weight_sum_max_abs"]) > 0.1 else [f"seed {seed}: head 2 starts or ends as a mirror image"]
        bad += [] if one["pairs"]["start"] == two["pairs"]["start"] else [f"seed {seed}: the two pairings do not start from the same last layer"]
        bad += [] if one["pairs"]["end"]["weight_sum_max_abs"] > 0.1 and one["mirror"]["corr"] < -0.999 else [f"seed {seed}: head 1 does not end with mirrored outputs beside weights that are not mirrored"]
    return bad


def c_acts(G):
    """where the quoted places of the pipeline act, against the lines found in its files: what does not fit ([] = all fits). The function that makes the plot is called once,
    under 'if plot:' inside the function the pipeline calls; the function gaussian is used only inside it; the pipeline's own call names no plot option; and every quoted row of
    nn_evaluate.py is either one that acts only with the plot option (inside the plotting function, its call, or the def of gaussian) or one that acts in every call"""
    cx, uses, bad = G["pipeline_acts"]["context"], G["pipeline_acts"]["uses"], []
    at = [r["first"] if r["found_at"] and r["first"] in r["found_at"] else None for r in cx]
    if uses is None or None in at:
        return ["the lines that decide it were not found in the pipeline's files"]
    line_of = lambda u: int(u.rsplit(":", 1)[1])  # noqa: E731
    bad += [] if uses["plot_water_data"] == [f"{EVAL_FILE}:{max(ACT_PLOT)}"] and at[C_IF_PLOT] < max(ACT_PLOT) < at[C_RETURN] and at[C_EVAL_DEF] < at[C_IF_PLOT] else [f"plot_water_data is called at {uses['plot_water_data']}"]
    bad += [] if uses["gaussian"] and all(u.startswith(EVAL_FILE + ":") and at[C_PLOT_DEF] < line_of(u) < at[C_NEXT_DEF] for u in uses["gaussian"]) else [f"gaussian is used at {uses['gaussian']}"]
    bad += [] if f"{PIPE_CONTEXT[C_MAIN][0]}:{at[C_MAIN]}" in uses["evaluate_waters"] and "plot" not in cx[C_MAIN]["text"] else ["the pipeline's own call of evaluate_waters is not as quoted"]
    bad += [] if at[C_PLOT_DEF] < at[C_SORT] < next(r["first"] for r in G["dowserpy"] if r["text"].startswith("P = gaussian(")) < at[C_NEXT_DEF] else ["the sort key is not tested above the line that forms P"]
    for r in G["dowserpy"] + [x for x in G["shown"] if x["repo"] != "dowsernn"]:
        if r["file"] != EVAL_FILE:
            continue
        k = r["first"]
        plot = at[C_PLOT_DEF] < k < at[C_NEXT_DEF] or at[C_IF_PLOT] < k < at[C_RETURN] or r["text"].startswith("def gaussian(")
        always = at[C_EVAL_DEF] < k < at[C_IF_PLOT]
        bad += [] if (plot, always) == (k in ACT_PLOT, k in ACT_RUN) and plot != always else [f"line {k} is not where the page says it acts"]
    return bad


NOT_READ = "NOT tested: the pipeline's folder was given neither to run nor to this check"
CLAIMS = ("toy_doubles", "toy_mirror", "toy_loss", "toy_weights", "four_in_ten", "below_one", "pooled_half", "reliability", "average_factor", "gain_part", "mix", "grid", "pool",
          "training_set", "training_split", "shares", "order_between", "order_back", "only_subset", "acts", "model", "model_exact")   # the sentences in words, in the order of the check's lines
# the sentences in words about Keras 2.10.0 (added after the second review, T-24); their lines stand at the end of the check, so that the earlier lines keep their numbers
CLAIMS_K2 = ("k2_path", "k2_same_loss", "k2_control", "k2_toy_doubles", "k2_same_start", "k2_names", "k2_script_other", "k2_prefix", "k2_ways", "k2_spacings")
NO_K2 = f"NOT tested: {K2_FILE} is not in the output folder"
CLAIMS_MR = ("mr_pilot", "mr_float32", "mr_stored_steps")   # the sentences in words on the mirror-image test (added after the third review, T-26)
CLAIMS_MRF = ("mrf_pilot_still", "mrf_stored_rate")           # those that the round after the fourth review added (T-26)
NO_MR = f"NOT tested: {MR_FILE} is not in the output folder"
NO_K2_MODEL = f"NOT tested: {K2_FILE} holds no stored model that was loaded"


def word_claims(D):
    """the sentences of the page that say something in words about the numbers, each with its name, the bound it is tested with and whether it holds for the numbers D.
    run stops if one does not hold; the check tests them on its own numbers. Where the page gives the numbers themselves, those are compared as numbers, not here"""
    T, A, PR, PO, ER, MX = D["toy"], D["all"], D["per_run"], D["pooled"], D["ensembles_per_run"], D["mix"]
    TS, OV, OO, placed, sm = D["training_sets"], D["overlap"], D["order_only"], D["settings"]["placed"], D["group"]["stored_model"]
    GB, LLs, SE, GR = D["gain_both"], D["own_last_layers"], D["ninesmi_only_se"], D["group"]
    toy = {(r["seed"], r["head"]): r for r in T["rows"]}
    ro, rh, B, pts = D["reliability"]["as output"], D["reliability"]["halved"], D["bins"], D["points"]
    rising = lambda rows: all(a["on_a_water"] * b["points"] < b["on_a_water"] * a["points"] for a, b in zip(rows, rows[1:]))  # noqa: E731
    mixes = list(MIXES)
    same = lambda la, lb: OV[pair_name(la, lb)]["all"]["identical"]  # noqa: E731
    hv, oo = [same(HALF_LABELS[k - 1], f"final list, run {k}") for k in (1, 2, 3)], [v["all"]["identical"] for v in OO.values()]
    refit, full = same(REF_LABELS[0], REF_LABELS[3]), [same(REF_LABELS[i], REF_LABELS[j]) for i, j in ((0, 1), (0, 2), (1, 2))]
    near = lambda x, y: abs(x - y) <= 0.005  # noqa: E731
    shares = [GB[k][c][w]["share"] for k in GB for c in GB[k] for w in GB[k][c]]
    acts = c_acts(GR) if GR["dowserpy_read"] else None
    out = [("toy_doubles", "made-up data: only the first pairing doubles the log-odds (slope of head 1 over head 3 in 1.9 to 2.1; best factor of head 1 in 0.45 to 0.55, of heads 2 and 3 in 0.9 to 1.1), "
            "and halved it has the cross-entropy of the true probability (within 0.001)",
            not toy_bands(T) and all(abs(toy[(s, "1")]["ce_halved"] - toy[(s, "1")]["ce_true"]) < 1e-3 for s in T["settings"]["seeds"])),
           ("toy_mirror", "made-up data: the two raw outputs are mirror images under the first pairing (correlation below -0.999; largest size of their sum under a fiftieth of the spread of their difference) "
            "and not under the matching loss (correlation above -0.9; spread of their sum at least half the spread of their difference), where Keras's own loss is the cross-entropy of p (within 0.0001)",
            not toy_mirror(T)),
           ("toy_loss", "made-up data: under the first pairing Keras's loss is not the cross-entropy of p (which is more than 0.05 higher)",
            all(toy[(s, "1")]["ce_output"] - toy[(s, "1")]["keras_loss"] > 0.05 for s in T["settings"]["seeds"])),
           ("toy_weights", "made-up data, the weights of the last layer: under the matching loss no sum of a pair of weights, nor of the two biases, changes by more than 0.0001 in training, and the largest "
            "pair sum is above 0.1 at the start and at the end (a random start is no mirror image); the first pairing starts from the same last layer and ends with a largest pair sum above 0.1 "
            "although its raw outputs mirror each other (correlation below -0.999)", not toy_weights(T)),
           ("four_in_ten", "about four test points in ten are waters (share 0.35 to 0.45 in every structure), and every empty test point is at least 3.0 A from every deposited water",
            all(0.35 <= pts[p]["share"] <= 0.45 and pts[p]["empty_to_water_min"] >= CO.NEG_EXCL for p in CI_IDS)),
           ("below_one", "every one of the 75 best factors is below one and above one half, and halving lowers the cross-entropy of more than half of the networks",
            A["t_below_one"] == A["n"] and A["t"][1] > 0.5 and 2 * A["ce_better_halved"] > A["n"]),
           ("pooled_half", "the best factor of a run's networks taken together is nearer one half than one (below 0.75 in every run)", all(PO[k]["t"] < 0.75 for k in PO)),
           ("reliability", "run 1 taken together: halving brings the top bin's mean p nearer its share of waters and takes the lowest bin's further away (the two distances of each bin compared)",
            abs(rh[-1]["mean_p"] - rh[-1]["share"]) < abs(ro[-1]["mean_p"] - ro[-1]["share"]) and abs(rh[0]["mean_p"] - rh[0]["share"]) > abs(ro[0]["mean_p"] - ro[0]["share"])),
           ("average_factor", "the mean best factor of the five-network average is above that of single networks in every run, and above one for both halved versions",
            all(ER[k][ENS[0]]["t"][0] > PR[k]["t"][0] and ER[k][ENS[1]]["t"][0] > 1 and ER[k][ENS[2]]["t"][0] > 1 for k in PR)),
           ("gain_part", "the lead: halving reaches only part of the possible gain (every share of the gain, in both ways of averaging, for single networks and for the five-network average, in every run, "
            "is below 100 %), and for the five-network average it can be worse than the output as it is (a share below zero in at least one run)",
            max(shares) < 1 and min(GB[k][c]["average"]["share"] for k in GB for c in GB[k]) < 0),
           ("mix", "the best factor, all networks together, is lower on the two mixes with near-misses than on the two with random empty points only (by more than 0.05)",
            max(MX[mixes[0]]["pooled"]["t"], MX[mixes[2]]["pooled"]["t"]) + 0.05 < min(MX[mixes[1]]["pooled"]["t"], PO["1"]["t"])),
           ("grid", "candidate grid: the share of points on a deposited water rises from every bin of p to the next, as output and halved, and stays below one half",
            all(rising(B[v]) and 2 * B[v][-1]["on_a_water"] < B[v][-1]["points"] for v in B)),
           ("pool", "the points that leave or enter the pool when p is halved are under one per cent of the pool, in every run",
            all(100 * (D["pool"][k]["all"]["leave"] + D["pool"][k]["all"]["enter"]) < D["pool"][k]["all"]["as_output"] for k in D["pool"])),
           ("training_set", "a training set (all five): its waters are deposited and carried waters and nothing else; each of the 15 networks trained on it reports its number of points; its share of waters and "
            "the near-miss share of its empty points are those of the mix files of the same four structures (within 0.005)",
            all(t["waters"] == t["deposited"] + t["carried"] and t["other_waters"] == 0 and t["networks_n_train_plus_n_val"] == [t["points"]] and t["carried"] > 0 and
                near(t["waters"] / t["points"], t["mix_waters"] / t["mix_points"]) and near(t["near_miss"] / t["empty"], t["mix_near_miss"] / t["mix_empty"]) for t in TS.values())),
           ("training_split", "a training set (all five), its empty points: those of the mix files found again and those replaced are all the empty points of the mix files; those found again and the new ones "
            "are all its empty points; so its points are its deposited waters, its carried waters, the empty points found again and the new ones",
            all(t["mix_empty_kept"] + t["mix_empty_replaced"] == t["mix_empty"] and t["mix_empty_kept"] + t["empty_new"] == t["empty"] and
                t["deposited"] + t["carried"] + t["mix_empty_kept"] + t["empty_new"] == t["points"] for t in TS.values())),
           ("shares", "a halved list shares fewer grid points with the final list of its run than run 1 shares with its refit (by at least 5 % of the list, every run), and more than any two full runs share",
            all(refit - x >= 0.05 * placed for x in hv) and min(hv) > max(full)),
           ("order_between", "the final second stage with only the halved p in the order lies between the stored halved list and the final list: at least 10 % of the list nearer the final list than the halved list "
            "of the same run, and at least 10 % short of it, in every run (so the order and the second stage fitted again each account for part of the change)",
            all(o - h >= 0.10 * placed and placed - o >= 0.10 * placed for o, h in zip(oo, hv))),
           ("order_back", "with the unhalved p the order-only code gives the final list back in every run", all(D["order_only_control"].values())),
           ("only_subset", "the waters that only one list has: those of definition B (no water of the other list within 1.0 A) are all among those of definition A (not the identical grid point), in every run and for both lists",
            all(v["B_in_A"] is True for v in SE.values())),
           ("acts", "where the quoted places of the pipeline act: its own call of evaluate_waters names no plot option; plot_water_data is called once, under 'if plot:'; gaussian is used only inside it; the sort key "
            "is tested above the line that forms P; and every quoted row of nn_evaluate.py lies where the page says it acts" + ("" if acts is not None else f" ({NOT_READ})"), not acts),
           ("model", "the stored model's last layer: a softmax layer of two outputs, binary cross-entropy in the training configuration, and two columns that are mirror images "
            f"(no sum of a pair of weights, nor of the two biases, above {MIRROR_SUM:.5f}, beside a largest weight above {MIRROR_WEIGHT:.0f})" + ("" if sm else f" ({NOT_READ})"), not sm or not c_model(sm)),
           ("model_exact", "'far more exact': the largest sum of a pair of weights in the stored model's last layer is under a tenth of the smallest such value among the last layers of the project's 75 networks"
            + ("" if sm else f" ({NOT_READ})"), not sm or (sm["kernel"] is not None and 10 * sm["sum_max_abs"] < LLs["weight_sum_max_abs"][0]))]
    out += k2_claims(D)
    out += mr_claims(D) + mrf_claims(D)
    assert tuple(c for c, _, _ in out) == CLAIMS + CLAIMS_K2 + CLAIMS_MR + CLAIMS_MRF
    return out


def mr_claims(D):
    """the sentences in words about the mirror-image test (added after the third review, T-26), as word_claims gives its own: (name, the sentence with its bounds, whether it holds for D)"""
    MR = D.get("mirror")
    if not MR:
        return [(c, f"the mirror-image test: {NO_MR}", True) for c in CLAIMS_MR]
    PS, plan, kept = MR["pilot_summary"], MR["record"]["settings"], MR["record"]["data"]["kept_rows"]
    PU, PSc, PM = PS["unscaled"], PS["scaled"], PS["matching"]
    late = [str(e) for e in plan["pilot"]["readings"] if e >= 10]
    m2 = k2_parts(D)[1]
    O2_ = m2["optimizer"] if m2 and m2["optimizer"]["steps"] is not None else None
    last = lambda arm: [r["last"] for r in MR["runs"] if r["arm"] == arm]  # noqa: E731
    return [("mr_pilot", f"the pilot of the mirror-image test (one seed, not part of any verdict): 'why the test scales its inputs': with the inputs as the arrays hold them, all but one of the hidden "
             f"units are active on under {100 * MR_ACTIVE_FEW:.0f} % of the rows at the readings from epoch 10 on; with scaled inputs every hidden unit is active on at least {100 * MR_ACTIVE_ALL:.0f} % "
             "of the rows at every reading, under both losses; and with scaled inputs the largest pair sum falls by more than 0.3 under the first pairing while under the matching loss no pair sum "
             f"moves by more than {MR_FAR}",
             all(PU["rarely_active"][e] == PU["units"] - 1 for e in late) and min(PSc["active_share"][0], PM["active_share"][0]) >= MR_ACTIVE_ALL
             and PSc["pair_sum_max_abs"][0] - PSc["pair_sum_max_abs"][1] > 0.3 and PM["furthest_from_start"] <= MR_FAR),
            ("mr_float32", "the mirror-image test: 'formed in float32 arithmetic they give the same counts': in every arm as many seeds pass the bound with each sum formed in float32 arithmetic "
             "as with the sums formed in plain floats from the float32 weights, and each run passes in the one way if and only if it passes in the other",
             all(v["pass"] == v["pass_in_float32"] for v in MR["arms"].values()) and all(r["last"]["passes"] == r["last"]["passes_in_float32"] for r in MR["runs"])),
            ("mr_stored_steps", "the mirror-image test: 'arms A, B and M were given about that step count, and arm B that last rate' (reworded after the fourth review): the last step count of every run of arms A, B and M is within one "
             f"epoch ({MR_COUNTS['steps_per_epoch']} steps) of the step count in the stored file's optimizer record, and the last learning rate of every run of arm B is the stored learning rate to the last digit"
             + ("" if O2_ else f" ({NO_K2_MODEL})"),
             not O2_ or (all(abs(x["steps"] - O2_["steps"]) <= MR_COUNTS["steps_per_epoch"] for arm in ("A", "B", "M") for x in last(arm))
                         and all(x["rate"] == O2_["learning_rate"] for x in last("B"))))]


def mrf_claims(D):
    """the sentences in words that the round after the fourth review added to the mirror-image test (T-26), as word_claims gives its own: (name, the sentence with its bounds, whether it holds for D)"""
    MR = D.get("mirror")
    if not MR:
        return [(c, f"the mirror-image test: {NO_MR}", True) for c in CLAIMS_MRF]
    none_ = [x for x in MR["beside"]["pilot_unscaled"]["units"] if x["rows"] == [0, 0]]
    m2 = k2_parts(D)[1]
    O2_ = m2["optimizer"] if m2 and m2["optimizer"]["steps"] is not None else None
    runs_l = [r for r in MR["extra"] if r["arm"] == "L"]
    return [("mrf_pilot_still", "the pilot of the mirror-image test (one seed, not part of any verdict): 'a unit with no active row at both readings has the same pair sum at both': in the run with the "
             "inputs as the arrays hold them, at least one hidden unit is active on no row at the end of both of its last two readings, and every such unit has the same pair sum at both, to the last digit",
             bool(none_) and all(x["pair_sums"][0] == x["pair_sums"][1] for x in none_)),
            ("mrf_stored_rate", "the mirror-image test: 'the rate that the stored model's file holds' and 'its file holds only the last rate': the learning rate that every run of arm L holds at "
             "every reading after its start is the stored learning rate to the last digit, the last step count of each is within one epoch "
             f"({MR_COUNTS['steps_per_epoch']} steps) of the step count in the stored file's optimizer record, and that record holds one learning rate, one step count and, beside them, only "
             "arrays whose names end in m:0 or v:0" + ("" if O2_ else f" ({NO_K2_MODEL})"),
             not O2_ or (all(x["rate"] == O2_["learning_rate"] for r in runs_l for x in r["series"][1:]) and all(abs(r["last"]["steps"] - O2_["steps"]) <= MR_COUNTS["steps_per_epoch"] for r in runs_l)
                         and isinstance(O2_["learning_rate"], float) and isinstance(O2_["steps"], int)
                         and all(n_ == "iter:0" or n_.endswith(("/m:0", "/v:0")) for n_ in O2_["names"])))]


def k2_claims(D):
    """the sentences in words about Keras 2.10.0 (added after the second review, T-24), as word_claims gives its own: (name, the sentence with its bounds, whether it holds for D)"""
    R2, m2 = k2_parts(D)
    if not R2:
        return [(c, f"Keras 2: {NO_K2}", True) for c in CLAIMS_K2]
    T, F, TY, rows = D["toy"], R2["fresh"], R2["toy"], R2["lines"]["rows"]
    v = R2["versions"]["keras"]
    toy, toy2 = {(r["seed"], r["head"]): r for r in T["rows"]}, {(r["seed"], r["head"]): r for r in TY["rows"]}
    seeds = TY["settings"]["seeds"]
    found = lambda rs: all(r["file"] and r["line"] and r["text"] for r in rs)  # noqa: E731
    row = lambda fn, word: next((r for r in rows if r["function"] == fn and r["text"] and word in r["text"]), None)  # noqa: E731
    keeps, calls, asks, each, told = row("softmax", "_keras_logits"), row("binary_crossentropy", "backend.binary_crossentropy("), row("binary_crossentropy", "_get_logits("), \
        row("binary_crossentropy", "sigmoid_cross_entropy_with_logits("), row("_get_logits", "from_logits_ = True")
    path = bool(found(rows) and found(T["keras_lines"]) and keeps and calls and asks and each and told and asks["file"] == each["file"] == told["file"] and asks["line"] < each["line"])
    cases, ctl = k2_cases(R2, m2), k2_control(R2)
    holds = lambda cs: all(abs(k - h) <= tol and all(abs(k - o) > K2_APART for o in others) for _, k, h, others, tol in cs)  # noqa: E731
    kept = lambda rs, *flags: all(r[f] is True for r in rs.values() for f in flags)  # noqa: E731
    lo12, hi12 = K2_BANDS["slope ratio of head 1 to head 2"]
    in_band = lambda x, name: BANDS[name][0] <= x <= BANDS[name][1]  # noqa: E731
    sp_raw, sp_p = (f"{K2_SPACINGS[k]} spacings of float32 at the value" for k in ("raw", "probabilities"))
    doubles = all(lo12 <= toy2[(s, "1")]["slope"] / toy2[(s, "2")]["slope"] <= hi12 and in_band(toy2[(s, "1")]["t"], "best factor of head 1") and in_band(toy2[(s, "2")]["t"], "best factor of heads 2 and 3")
                  and abs(toy2[(s, "1")]["ce_halved"] - toy2[(s, "1")]["ce_true"]) < 1e-3 and abs(toy2[(s, "2")]["keras_loss"] - toy2[(s, "2")]["two_sigmoid_ce"]) > K2_APART
                  and abs(toy2[(s, "2")]["keras_loss"] - toy2[(s, "2")]["ce_output"]) <= k2_tol(toy2[(s, "2")]["ce_output"], "raw") for s in seeds)
    wys = k2_ways(R2)
    w_form = tuple((w["written"], w["softmax_is_a_layer_of_its_own"], w["made_by_keras_softmax_function"]) for w in F["ways"]) == K2_WAYS
    n_yes, n_no = (len({c[0] for c in wys if c[2] is f_}) for f_ in (True, False))
    ways_claim = ("k2_ways", f"which way of writing the softmax keeps the raw outputs under Keras {v}: of the {len(F['ways'])} ways run with the weights of the first network, by evaluate in graph and in eager "
                  f"mode, the {n_yes} in which Keras's own softmax activation function made the output give the loss with a sigmoid on each raw output (within {sp_raw} of that loss by hand) and the {n_no} "
                  f"others the loss by Keras's formula from the two softmax probabilities (within {sp_p}), each more than {K2_APART} from the other loss; a softmax that is a layer of its own "
                  "stands on both sides, and so does a softmax given as the layer's activation, so that is not what decides",
                  w_form and all(abs(c[4] - c[5]) <= c[7] and abs(c[4] - c[6]) > K2_APART for c in wys) and all(w["weights_of_the_first_network"] is True and list(w["evaluate"]) == ["graph", "eager"] for w in F["ways"])
                  and all({c[1] for c in wys if c[2] is f_} == {True, False} for f_ in (True, False)))
    cl = F["control"]["layers"]
    out = [("k2_path", f"Keras {v} takes the same path as the installed Keras: every searched line was found in both ({len(rows)} and {len(T['keras_lines'])} lines); in Keras {v} the softmax activation stores "
            "its raw input, the loss named binary_crossentropy hands the output to the backend's function, and inside that function the line that asks for the raw input stands above the line that puts "
            "each raw output through a sigmoid, in the file that also tells the loss that it holds raw outputs", path),
           ("k2_same_loss", f"Keras {v}'s own loss for the first pairing, softmax named by its string as the layer's activation, is the loss with a sigmoid on each raw output in every case tried ({len(cases)}: "
            "the untrained network by evaluate, train_on_batch and fit in graph and in eager mode, the made-up data of each seed" + (", the stored model" if m2 else "") + f"): within {sp_raw} of that loss "
            f"by hand and more than {K2_APART} from every loss worked out from p; the untrained network had the same weights "
            "in both modes, a learning rate of zero, and no call changed its weights",
            holds(cases) and F["same_weights_in_both_modes"] is True and kept(F["keras"], "weights_unchanged") and F["compile"]["learning_rate"] == 0 and
            [r["run_eagerly"] for r in F["keras"].values()] == [False, True]),
           ("k2_control", f"the control comes out the other way: with Softmax() as a layer of its own after Dense(2) and the weights of the first network, Keras {v}'s own loss is in every case ({len(ctl)}) "
            f"within {sp_p} of the loss by Keras's formula from the two softmax probabilities and more than {K2_APART} from the loss with a sigmoid on each raw output; no call changed the weights",
            holds(ctl) and kept(F["control"]["keras"], "weights_unchanged", "weights_of_the_first_network") and [r["run_eagerly"] for r in F["control"]["keras"].values()] == [False, True] and
            (cl[-1]["class"], cl[-2]["class"], cl[-2]["units"], cl[-2]["activation"]) == ("Softmax", "Dense", 2, "linear") and
            [(x["class"], x["units"]) for x in cl[:-1]] == [(x["class"], x["units"]) for x in F["layers"]] and F["layers"][-1]["activation"] == "softmax"),
           ("k2_toy_doubles", f"made-up data under Keras {v}: only the first pairing doubles the log-odds (slope of head 1 over head 2 in {lo12} to {hi12}; best factor of head 1 in 0.45 to 0.55, of head 2 in "
            "0.9 to 1.1), and halved it has the cross-entropy of the true probability (within 0.001); the two raw outputs are mirror images under the first pairing and not under the matching loss "
            f"(the bounds of the line on the installed Keras), where Keras's own loss is the cross-entropy of p (within {sp_raw}) and not the mean of the two per-output sigmoid losses (more than {K2_APART} away)",
            doubles and not toy_mirror(TY)),
           ("k2_same_start", f"made-up data: with the same seed the last layer starts with the same three figures (largest pair sum of the weights, sum of the biases, largest weight) under Keras {v} and "
            "under the installed Keras, for both pairings and both seeds, and the trained networks are not the same (every slope differs by more than 0.0001)",
            all(toy2[k]["pairs"]["start"] == toy[k]["pairs"]["start"] and abs(toy2[k]["slope"] - toy[k]["slope"]) > 1e-4 for k in toy2))]
    S, gs = R2.get("search"), R2.get("group_script")
    big = k2_largest(R2, m2)
    last = [ways_claim, ("k2_spacings", f"the tolerances for Keras {v}'s own float32 losses, {K2_SPACINGS['raw']} spacings of float32 at the value where the raw outputs enter the loss and "
                         f"{K2_SPACINGS['probabilities']} where the two softmax probabilities do, are the smallest whole numbers of spacings that are at least {K2_MARGIN} times the largest difference "
                         f"in the record ({big['raw']:.2f} and {big['probabilities']:.2f} spacings)", all(K2_SPACINGS[k_] == math.ceil(K2_MARGIN * big[k_]) for k_ in K2_SPACINGS))]
    if not m2:
        return out + [(c, f"Keras {v}: {NO_K2_MODEL}", True) for c in CLAIMS_K2[len(out):-len(last)]] + last
    hits = [f for k in ("dowsernn", "dowserpy") for f in (S[k]["found_in"] if S and S[k] else [{"the_stored_model": False}])]
    out.append(("k2_names", f"the {len(m2['stand_ins'])} metric classes that the stored model's training record names and Keras {v} does not have ({', '.join(m2['stand_ins'])}) stand, as text, in no file of the "
                "group's repository and in no file of the pipeline's folder but the stored model itself (both folders were searched)",
                bool(m2["stand_ins"] and S and S["dowsernn"] and S["dowserpy"] and not S["dowsernn"]["found_in"] and all(f["the_stored_model"] for f in hits) and S["names"] == m2["stand_ins"])))
    if gs:
        g, ks, tr = {r["key"]: r for r in gs["rows"]}, gs["keras_saving"], gs["try"]
        units = next(x["units"] for x in m2["layers"] if x["class"] == "Dense")
        other = (all(len(r["found_at"]) == 1 for r in gs["rows"]) and float(g["hidden_dim"]["value"]) != units and float(g["learning_rate"]["value"]) != m2["optimizer"]["learning_rate"]
                 and not any(n in g["metrics"]["text"] for n in m2["stand_ins"]) and ks["imported"] is True and ks["has_load_model"] is False and ks["raises"] == "AttributeError"
                 and ks["caught_by_the_try"] is False and tr is not None and tr["line"] < g["load"]["line"] < tr["handlers"][0]["line"] and [h["catches"] for h in tr["handlers"]] == ["ValueError"])
    out.append(("k2_script_other", f"the group's present train_model.py is not the script of the stored model and is not written for Keras {v}: each quoted line stands once in it; its hidden_dim is not the "
                "stored model's first layer, its learning rate is not the stored one, and its metrics line names none of the metric classes that Keras lacks; the call that loads a model stands in a try "
                f"statement whose only handler is for ValueError; and Keras {v}'s keras.saving can be imported, has no load_model, and asking for it raises an AttributeError, which that handler does not catch"
                + ("" if gs else " (NOT tested: the record holds no reading of the group's script)"), not gs or other))
    names, SN = m2["optimizer"]["names"] or [], R2["saved_names"]
    pre, cs = SN["prefix"], SN["cases"]
    out.append(("k2_prefix", f"the names of the stored file's optimizer record: none of them starts with {pre}; in the test under Keras {v}, in the cases in which the optimizer's record was restored from "
                "a file before saving (that file loaded and saved again, with or without a batch of training in between) no name starts with it and the step count goes on from the file's; in the others "
                "(built, trained for one batch and saved; loaded without its training record, compiled afresh, trained for one batch and saved) every name starts with it and the step count is that of one batch",
                bool(names) and not any(n.startswith(pre) for n in names) and tuple(c["case"] for c in cs) == tuple(k for k, _ in K2_SAVED)
                and all(c["names"] and c["with_prefix"] == sum(n.startswith(pre) for n in c["names"]) and c["with_prefix"] == (0 if restored else len(c["names"])) for c, (_, restored) in zip(cs, K2_SAVED))
                and [c["steps"] for c in cs] == [1, 1, 2, 1]))
    out += last
    assert tuple(c for c, _, _ in out) == CLAIMS_K2
    return out


assert math.exp(-0.25) > 0.77   # the lowest value of exp(-(0.5 - p)^2) for p from 0 to 1, as the effect ALWAYS says


# ----------------------------------------------------------------------------- check: every number once more, with code of its own
def k_ce(y, m):
    ls = lambda z: np.minimum(z, 0) - np.log1p(np.exp(-np.abs(z)))  # noqa: E731  log of sigmoid(z)
    return float(-(y * ls(m) + (1 - y) * ls(-m)).sum() / y.size)


def k_t(y, m):
    """the best factor as the root of the derivative of the cross-entropy: mean((sigmoid(t m) - y) m) = 0"""
    g = lambda t: float(((expit(t * m) - y) * m).sum())  # noqa: E731
    lo, hi = T_BOUNDS
    return lo if g(lo) >= 0 else hi if g(hi) <= 0 else float(brentq(g, lo, hi, xtol=1e-12))


def k_bins(p):
    return np.clip(np.floor(np.asarray(p, np.float64) * BINS), 0, BINS - 1).astype(int)


def k_ece(y, p):
    b = k_bins(p)
    n, sp, sy = (np.bincount(b, weights=w, minlength=BINS) for w in (None, p, y))
    return float(sum(abs(sp[k] - sy[k]) for k in range(BINS) if n[k]) / y.size)


def k_rel(y, p):
    b = k_bins(p)
    return [{"n": int((b == k).sum()), "mean_p": float(p[b == k].sum() / (b == k).sum()) if (b == k).any() else None,
             "share": float(y[b == k].sum() / (b == k).sum()) if (b == k).any() else None} for k in range(BINS)]


def k_gain(y, m, t):
    """the cross-entropy at the best factor t, and the share of the possible gain that halving reaches"""
    c, h, b = k_ce(y, m), k_ce(y, m / 2), k_ce(y, t * m)
    return {"ce_best": b, "gain_share": (c - h) / (c - b)}


def k_row(y, m):
    return {"n": int(y.size), "share": float(y.sum() / y.size), "ce": k_ce(y, m), "ce_half": k_ce(y, m / 2), "t": k_t(y, m), "brier": float(np.square(expit(m) - y).sum() / y.size),
            "brier_half": float(np.square(expit(m / 2) - y).sum() / y.size), "ece": k_ece(y, expit(m)), "ece_half": k_ece(y, expit(m / 2))}


def k_mlh(v):
    v = np.asarray(v, np.float64)
    return [float(v.sum() / v.size), float(v.min()), float(v.max())]


def k_weights(path):
    """the two layers of a stored network, read from the .keras file without Keras"""
    import h5py
    with zipfile.ZipFile(path) as z, h5py.File(io.BytesIO(z.read("model.weights.h5")), "r") as h:
        names = sorted((k for k in h["layers"] if k.startswith("dense")), key=lambda s: int(s.split("_")[1]) if "_" in s else 0)
        return [(h["layers"][n]["vars"]["0"][()], h["layers"][n]["vars"]["1"][()]) for n in names]


def k_margin(Z, mu, sd, W):
    h = ((Z - mu) / sd).astype(np.float32)
    for k, (w, b) in enumerate(W):
        h = h.dot(w) + b
        if k < len(W) - 1:
            h = np.where(h > 0, h, np.float32(0))
    return (h[:, 0] - h[:, 1]).astype(np.float64)


def k_dmin(A, B):
    """for each point of A the distance to the nearest point of B, by brute force"""
    out = np.empty(len(A))
    for s in range(0, len(A), 256):
        out[s:s + 256] = np.sqrt(((A[s:s + 256, None, :] - B[None, :, :]) ** 2).sum(-1)).min(1)
    return out


def k_points_table(P):
    out = {}
    for pid in CI_IDS:
        q, y = P[pid], P[pid]["y"]
        w, e = q["xyz"][y == 1], q["xyz"][y == 0]
        lattice = set(map(bytes, np.ascontiguousarray(q["grid"])))
        off = np.array([bytes(v) not in lattice for v in np.ascontiguousarray(e)])
        out[pid] = {"points": int(y.size), "waters": int(len(w)), "empty": int(len(e)), "share": float(len(w) / y.size), "internal_waters": int(len(q["pos"])), "deposited_waters": int(len(q["water"])),
                    "water_to_internal_max": float(k_dmin(w, q["pos"]).max()), "empty_to_water_min": float(k_dmin(e, q["water"]).min()),
                    "empty_to_grid_max": float(k_dmin(e[off], q["grid"]).max()) if off.any() else 0.0}
    out["all"] = {k: sum(out[p][k] for p in CI_IDS) for k in ("points", "waters", "empty")}
    out["all"]["share"] = out["all"]["waters"] / out["all"]["points"]
    return out


def k_networks(a, P):
    """the check's own forward pass of the 75 networks; how many of them never saw the structure they are judged on; the largest difference to the stored p"""
    M, MM, worst, unseen = {}, {}, 0.0, 0
    for pid in CI_IDS:
        for run, seeds in RUN_SEEDS.items():
            for seed in seeds:
                base = os.path.join(a.runs, pid, f"B_h4_s{seed}")
                d, W = np.load(base + ".npz"), k_weights(base + ".keras")
                unseen += int(pid not in [str(x) for x in d["train_pids"]] and len(set(d["train_pids"])) == 4 and bool((d["y"] == P[pid]["y"]).all()) and bool((d["pid"] == pid).all()))
                M[(pid, seed)] = k_margin(P[pid]["Z"], d["mu"], d["sd"], W)
                worst = max(worst, float(np.abs(expit(M[(pid, seed)]) - d["p"]).max()))
                if run == 1:
                    MM[(pid, seed)] = k_margin(P[pid]["mixZ"], d["mu"], d["sd"], W)
    return M, MM, worst, unseen


def k_calib(P, M, MM):
    Y = {pid: P[pid]["y"] for pid in CI_IDS}
    near = lambda ts: sum(1 for x in ts if T_LO <= x <= T_HI)  # noqa: E731
    cat = lambda rows: (np.concatenate([r[0] for r in rows]), np.concatenate([r[1] for r in rows]))  # noqa: E731
    slim = lambda r: {k: v for k, v in r.items() if k not in ("brier", "brier_half")}  # noqa: E731
    both = lambda y, m: (lambda r: {**slim(r), **k_gain(y, m, r["t"])})(k_row(y, m))  # noqa: E731  a row of predictions taken together, with the share of the gain
    lo = lambda p: (lambda c: np.log(c / (1 - c)))(np.minimum(np.maximum(p, 1e-15), 1 - 1e-15))  # noqa: E731  log-odds of a probability
    nets = [dict(pid=pid, run=run, seed=seed, **k_row(Y[pid], M[(pid, seed)])) for pid in CI_IDS for run, seeds in RUN_SEEDS.items() for seed in seeds]
    per_run = {}
    for run in RUN_SEEDS:
        rows = [r for r in nets if r["run"] == run]
        per_run[str(run)] = {**{k: k_mlh([r[k] for r in rows]) for k in ("ce", "ce_half", "t", "brier", "brier_half", "ece", "ece_half")}, "n": len(rows), "t_near_half": near(r["t"] for r in rows),
                             **{k + "_better_halved": sum(1 for r in rows if r[k + "_half"] < r[k]) for k in ("ce", "brier", "ece")}}
    ens = []
    for run, seeds in RUN_SEEDS.items():
        for pid in CI_IDS:
            mm, y = np.array([M[(pid, s)] for s in seeds]), Y[pid]
            for v, x in zip(ENS, (lo(expit(mm).sum(0) / len(seeds)), lo(expit(mm / 2).sum(0) / len(seeds)), mm.sum(0) / len(seeds) / 2)):
                t = k_t(y, x)
                ens.append({"run": run, "pid": pid, "version": v, "n": int(y.size), "ce": k_ce(y, x), "brier": float(np.square(expit(x) - y).sum() / y.size), "ece": k_ece(y, expit(x)), "t": t, "ce_best": k_ce(y, t * x)})
    ens_run = {str(run): {v: {k: k_mlh([r[k] for r in ens if r["run"] == run and r["version"] == v]) for k in ("ce", "brier", "ece", "t", "ce_best")} for v in ENS} for run in RUN_SEEDS}
    pool = {str(run): both(*cat([(Y[pid], M[(pid, s)]) for pid in CI_IDS for s in seeds])) for run, seeds in RUN_SEEDS.items()}
    over5 = lambda run, v, k: math.fsum(r[k] for r in ens if r["run"] == run and r["version"] == v) / len(CI_IDS)  # noqa: E731  the mean over the five held-out structures
    reach = {}
    for run in RUN_SEEDS:
        c, h, b, one = over5(run, ENS[0], "ce"), over5(run, ENS[1], "ce"), over5(run, ENS[0], "ce_best"), pool[str(run)]
        reach[str(run)] = {"single": {"ce": one["ce"], "ce_half": one["ce_half"], "ce_best": one["ce_best"], "share": (one["ce"] - one["ce_half"]) / (one["ce"] - one["ce_best"])},
                           "average": {"ce": c, "ce_half": h, "ce_best": b, "share": (c - h) / (c - b)}, "average_ece": [over5(run, ENS[0], "ece"), over5(run, ENS[1], "ece")]}
    y1, m1 = cat([(Y[pid], M[(pid, s)]) for pid in CI_IDS for s in RUN_SEEDS[1]])
    mix, mix_points = {}, {}
    for pid in CI_IDS:
        y, hard = P[pid]["mixy"], P[pid]["hard"]
        mix_points[pid] = {"points": int(y.size), "waters": int((y == 1).sum()), "near_miss": int(((y == 0) & (hard == 2)).sum()), "random": int(((y == 0) & (hard != 2)).sum())}
    for name, which in zip(MIXES, ("all", "random", "near")):
        rows = []
        for pid in CI_IDS:
            y, hard = P[pid]["mixy"], P[pid]["hard"]
            s = np.ones(y.size, bool) if which == "all" else (y == 1) | ((hard != 2) if which == "random" else (hard == 2))
            rows += [(y[s], MM[(pid, seed)][s]) for seed in RUN_SEEDS[1]]
        one = [{"ce": k_ce(y, m), "ce_half": k_ce(y, m / 2), "t": k_t(y, m)} for y, m in rows]
        mix[name] = {"networks": len(one), **{k: k_mlh([r[k] for r in one]) for k in ("ce", "ce_half", "t")}, "t_near_half": near(r["t"] for r in one), "pooled": both(*cat(rows))}
    ts = [r["t"] for r in nets]
    # the gain in both ways of averaging, by held-out structure, and the networks that are worse halved (the check's own formulas; sums by math.fsum)
    part = lambda c, h, b: {"ce": c, "ce_half": h, "ce_best": b, "share": (c - h) / (c - b)}  # noqa: E731
    mean_of = lambda v: math.fsum(v) / len(v)  # noqa: E731
    both, by = {}, {}
    for run, seeds in RUN_SEEDS.items():
        mine = [(Y[pid], M[(pid, s)], k_t(Y[pid], M[(pid, s)])) for pid in CI_IDS for s in seeds]
        ya, a0, a1 = [], [], []
        for pid in CI_IDS:
            mm = np.array([M[(pid, s)] for s in seeds])
            ya, a0, a1 = ya + [Y[pid]], a0 + [lo(expit(mm).sum(0) / len(seeds))], a1 + [lo(expit(mm / 2).sum(0) / len(seeds))]
        ya, a0, a1 = np.concatenate(ya), np.concatenate(a0), np.concatenate(a1)
        ta = k_t(ya, a0)
        both[str(run)] = {"together": {"single": dict(reach[str(run)]["single"]), "average": {**part(k_ce(ya, a0), k_ce(ya, a1), k_ce(ya, ta * a0)), "t": ta, "n": int(ya.size)}},
                          "own": {"single": part(mean_of([k_ce(y, m) for y, m, _ in mine]), mean_of([k_ce(y, m / 2) for y, m, _ in mine]), mean_of([k_ce(y, t * m) for y, m, t in mine])),
                                  "average": dict(reach[str(run)]["average"])}}
    for pid in CI_IDS:
        rows, runs = [r for r in nets if r["pid"] == pid], {}
        for run, seeds in RUN_SEEDS.items():
            y5, m5 = cat([(Y[pid], M[(pid, s)]) for s in seeds])
            t5 = k_t(y5, m5)
            e = {r["version"]: r for r in ens if r["run"] == run and r["pid"] == pid}
            runs[str(run)] = {"single": {**part(k_ce(y5, m5), k_ce(y5, m5 / 2), k_ce(y5, t5 * m5)), "t": t5},
                              "average": {**part(e[ENS[0]]["ce"], e[ENS[1]]["ce"], e[ENS[0]]["ce_best"]), "t": e[ENS[0]]["t"]}}
        by[pid] = {"networks": len(rows), "ce_worse_halved": sum(1 for r in rows if r["ce_half"] > r["ce"]), "t": [min(r["t"] for r in rows), max(r["t"] for r in rows)], "runs": runs}
    return {"networks": nets, "per_run": per_run, "all": {"n": len(nets), "t": k_mlh(ts), "t_near_half": near(ts), "t_below_one": sum(1 for x in ts if x < 1), "ce_better_halved": sum(1 for r in nets if r["ce_half"] < r["ce"]),
                                                           "ce_worse_halved": sum(1 for r in nets if r["ce_half"] > r["ce"])},
            "ensembles": ens, "ensembles_per_run": ens_run, "pooled": pool, "reliability": {"as output": k_rel(y1, expit(m1)), "halved": k_rel(y1, expit(m1 / 2))}, "mix": mix, "mix_points": mix_points,
            "gain": reach, "gain_both": both, "gain_by_structure": by, "worse_halved": [{"pid": r["pid"], "run": r["run"], "seed": r["seed"]} for r in nets if not r["ce_half"] <= r["ce"]]}


def k_training_sets(a, P):
    """a training set counted another way: deposited and carried waters from the notes each file carries (meta), the near-misses from the array hard,
    the mix files' counts from the arrays the check has read. The split of its empty points also comes from the notes: of the empty points the file
    started from (note 'empty'), 'empty_replaced' were replaced and the rest kept; the new ones are the replacements and the 'empty_added'.
    run matches the points by their coordinates instead"""
    out = {}
    for held in CI_IDS:
        four = [p for p in CI_IDS if p != held]
        t = {"points": 0, "waters": 0, "deposited": 0, "carried": 0, "other_waters": 0, "empty": 0, "near_miss": 0}
        again = {"mix_empty_kept": 0, "mix_empty_replaced": 0, "empty_new": 0}
        for pid in four:
            z = np.load(os.path.join(a.work, "v2", held, pid + "_points.npz"))
            note, y = json.loads(str(z["meta"])), z["y"]
            w = int(np.count_nonzero(y == 1))
            t["points"], t["waters"], t["empty"] = t["points"] + int(y.size), t["waters"] + w, t["empty"] + int(y.size) - w
            t["deposited"], t["carried"] = t["deposited"] + int(note["waters"]), t["carried"] + int(note["waters_added_carried"])
            t["other_waters"] += w - int(note["waters"]) - int(note["waters_added_carried"])
            t["near_miss"] += int(np.count_nonzero(z["hard"] == 2))
            again["mix_empty_kept"] += int(note["empty"]) - int(note["empty_replaced"])
            again["mix_empty_replaced"] += int(note["empty_replaced"])
            again["empty_new"] += int(note["empty_replaced"]) + int(note["empty_added"])
        sizes = set()
        for seeds in RUN_SEEDS.values():
            for seed in seeds:
                d = np.load(os.path.join(a.runs, held, f"B_h4_s{seed}.npz"))
                sizes.add(int(d["n_train"]) + int(d["n_val"]))
        my = [(P[p]["mixy"], P[p]["hard"]) for p in four]
        t.update({"networks": 15, "networks_n_train_plus_n_val": sorted(sizes), "mix_points": sum(int(y.size) for y, _ in my), "mix_waters": sum(int(np.count_nonzero(y == 1)) for y, _ in my),
                  "mix_near_miss": sum(int(np.count_nonzero((y == 0) & (h == 2))) for y, h in my), "mix_empty": sum(int(np.count_nonzero(y == 0)) for y, _ in my), **again})
        out[held] = t
    return out


def k_net_records(a):
    """the last layer of each of the project's 75 networks as its .keras file holds it (the layers and the loss from its config.json, the weights without Keras),
    in the form of the stored model's record, so that the same test (c_model) can be applied to it"""
    out = []
    for pid in CI_IDS:
        for run, seeds in RUN_SEEDS.items():
            for seed in seeds:
                path = os.path.join(a.runs, pid, f"B_h4_s{seed}.keras")
                with zipfile.ZipFile(path) as z:
                    cfg = json.loads(z.read("config.json"))
                w, b = k_weights(path)[-1]
                out.append({"pid": pid, "run": run, "seed": seed, "loss": cfg["compile_config"]["loss"],
                            "layers": [{"class": l["class_name"], "units": l["config"]["units"], "activation": l["config"]["activation"]} for l in cfg["config"]["layers"] if "units" in l["config"]],
                            "kernel": [[float(x), float(y)] for x, y in w], "bias": [float(b[0]), float(b[1])]})
    return out


def k_last_layers(nets):
    """the sums of the 75 last layers, pair by pair in plain floats, and how many pass the test that the stored model's last layer is held against (c_model)"""
    rows = [{"pid": n["pid"], "run": n["run"], "seed": n["seed"], "weight_sum_max_abs": max(abs(x + y) for x, y in n["kernel"]), "bias_sum_abs": abs(n["bias"][0] + n["bias"][1]),
             "weight_max_abs": max(abs(v) for pr in n["kernel"] for v in pr), "passes": not c_model(n)} for n in nets]

    def lhm(k):
        v = sorted(r[k] for r in rows)
        return [v[0], v[-1], v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2]

    return {"networks": len(rows), "rows": rows, "weight_sum_max_abs": lhm("weight_sum_max_abs"), "bias_sum_abs": lhm("bias_sum_abs"), "weight_max_abs": lhm("weight_max_abs"),
            "pass": sum(1 for r in rows if r["passes"])}


def k_p5(m):
    """the five-network p as the pipeline forms it: the mean of the five float32 probabilities"""
    x = np.clip(np.asarray(m, np.float32), -80, 80)
    return (1.0 / (1.0 + np.exp(-x))).astype(np.float32).mean(axis=0)


def k_scores(a, tag, head="v2_B_"):
    return np.load(os.path.join(a.work, "scores", head + tag + ".npz"))


def k_grid(a, P):
    S, H, S65 = {k: k_scores(a, RUN_TAG[k]) for k in RUN_TAG}, {k: k_scores(a, HALF_TAG[k]) for k in HALF_TAG}, k_scores(a, T65_TAG)
    grid, pool, bins = {}, {str(k): {} for k in RUN_TAG}, {v: [[0, 0, 0] for _ in range(BINS)] for v in ("as output", "halved")}
    for pid in CI_IDS:
        g = P[pid]["grid"]
        tree = cKDTree(g)

        def near(w):
            f = np.zeros(len(g), bool)
            for ix in tree.query_ball_point(w, MATCH_R):
                f[ix] = True
            return f

        on, on_i = near(P[pid]["water"]), near(P[pid]["pos"])
        grid[pid] = {"points": int(len(g)), "on_a_water": int(on.sum()), "on_an_internal_water": int(on_i.sum())}
        for v, src in (("as output", S[1]), ("halved", H[1])):
            b = k_bins(k_p5(src[pid]))
            for k in range(BINS):
                s = b == k
                for j, f in enumerate((s, s & on, s & on_i)):
                    bins[v][k][j] += int(f.sum())
        for k in RUN_TAG:
            o, h = k_p5(S[k][pid]) >= 0.5, k_p5(H[k][pid]) >= 0.5
            pool[str(k)][pid] = {"as_output": int(o.sum()), "halved": int(h.sum()), "leave": int((o & ~h).sum()), "enter": int((~o & h).sum()), "on_a_water_as_output": int((o & on).sum()), "on_a_water_halved": int((h & on).sum())}
            if k == 1:
                f = k_p5(S65[pid]) >= 0.5
                pool["1"][pid].update({"at_0.65": int(f.sum()), "leave_0.65": int((o & ~f).sum()), "enter_0.65": int((~o & f).sum())})
    for k in pool:
        pool[k]["all"] = {key: sum(pool[k][p][key] for p in CI_IDS) for key in pool[k][CI_IDS[0]]}
    grid["all"] = {key: sum(grid[p][key] for p in CI_IDS) for key in grid[CI_IDS[0]]}
    return {"grid": grid, "bins": {v: [{"points": n, "on_a_water": w, "on_an_internal_water": wi} for n, w, wi in t] for v, t in bins.items()}, "pool": pool}


def k_same(x, y):
    return bool(x.dtype == y.dtype and x.shape == y.shape and (x == y).all())


def k_score_files(a, only=None, swap=None):
    """each changed score file against the stored one: every array made again as float32(float64(stored) x factor). swap: a broken array to put in place of one (tamper)"""
    out = {}
    for src, dst, f in CHANGES:
        if only and dst != only:
            continue
        n = eq = 0
        worst = 0.0
        for head in ("v2_B_", "v2pair_B_"):
            z, c = k_scores(a, src, head), k_scores(a, dst, head)
            if set(z.files) != set(c.files):
                return {dst: {"from": src, "factor": f, "arrays": None, "equal": 0, "largest_difference": None}}
            for k in z.files:
                want, got = (z[k].astype(np.float64) * f).astype(np.float32), c[k]
                if swap and swap[0] == (head, dst, k):
                    got = swap[1](z[k], got)
                n += 1
                eq += k_same(want, got)
                worst = max(worst, float(np.abs(want.astype(np.float64) - got).max()) if want.shape == got.shape else float("inf"))
        out[dst] = {"from": src, "factor": f, "arrays": n, "equal": eq, "largest_difference": worst}
    return out


def k_identity(Z, other=None):
    z = other or Z[SAME]
    return {pid: {**{k: k_same(z[f"{pid}|{k}"], Z[FINAL[1]][f"{pid}|{k}"]) for k in ("i", "s", "pool", "q")}, "placed": int(Z[FINAL[1]][f"{pid}|i"].size)} for pid in CI_IDS}


MADE = [(HALVED[1], HALF_TAG[1]), (HALVED[2], HALF_TAG[2]), (HALVED[3], HALF_TAG[3]), (LIST65, T65_TAG), (SAME, SAME_TAG)]   # each side list and the changed scores it has to follow from


def k_made(a, P, z, tag, pid):
    """a stored list of one structure against what its changed scores give: the points with a five-network p of 0.5 or more, and the greedy placing
    (2.4 A apart) in the order of stored q x changed five-network p, as ci_only.stage2_fit does it. Returns what does not fit ([] = all fits)"""
    p = k_p5(k_scores(a, tag)[pid])
    pool = np.flatnonzero(p >= 0.5)
    if not k_same(pool, z[f"{pid}|pool"]):
        return [f"{pid}: the stored pool is not the points with p >= 0.5 of {tag}"]
    sc = z[f"{pid}|q"].astype(np.float64) * p[pool].astype(np.float64)
    acc = greedy(P[pid]["grid"], pool[np.argsort(-sc, kind="stable")], MIN_SEP)
    if not k_same(acc, z[f"{pid}|i"]):
        return [f"{pid}: placing q x p of {tag} does not give the stored waters in their order"]
    worst = float(np.abs(sc[np.searchsorted(pool, acc)] - z[f"{pid}|s"]).max())
    return [] if worst <= 1e-6 else [f"{pid}: the stored scores differ from q x p of {tag} by {worst:.1e}"]


def k_smi(S, idx):
    """the 9SMI count with the check's own counting: new = more than 2.4 A from every deposited water of 7R44; comparable and the distance to the
    nearest water of 9SMI from xstruct.carry (the building block of the 9SMI page); confirmed = comparable and a 9SMI water within 1.0 A"""
    new = idx[S["dw"][idx] > MIN_SEP]
    ok, d = X.carry(S["A"], S["B"], S["m"], S["xyz"][new], S["tree"])[:2]
    on = int(np.count_nonzero(ok & (d <= MATCH_R)))
    return {"placed": int(idx.size), "new": int(new.size), "comparable": int(np.count_nonzero(ok)), "on": on, "share": 100.0 * on / int(np.count_nonzero(ok))}


def k_overlap(xyz, ia, ib):
    return {"placed": int(ia.size), "identical": int(np.isin(ia, ib).sum()), "within": int((k_dmin(xyz[ia], xyz[ib]) <= MATCH_R).sum())}


def k_rule(ref, half):
    d = [h - r for h, r in zip(half, ref)]   # the three halved lists against the three final lists; the fourth reference value has no partner
    G = sorted(ref)[-1] - sorted(ref)[0]
    mean = math.fsum(d) / len(d)
    one = {(x > 0) - (x < 0) for x in d} in ({1}, {-1})
    return {"G": G, "d": d, "mean": mean, "one_sign": one, "verdict": "not moved" if not (one and abs(mean) > G) else "moved up" if mean > 0 else "moved down"}


def k_expect(vals, R, OV):
    """the expectations with the numbers of the committed block typed in here: none moves; mean d of deposited waters within 15; 60 to 90 % identical
    and at least 90 % within 1.0 A; the 0.65 list has more identical points and a smaller or equal size of d in at least 4 of 6 measures"""
    name = {m: n for m, n, _ in ALL_MEASURES}
    nm = lambda *ms: {"measures": [name[m] for m in ms], "verdicts": [R[m]["verdict"] for m in ms], "held": not any(R[m]["verdict"] != "not moved" for m in ms)}  # noqa: E731
    out = {"F1": nm("found"), "F2": nm("map_found"), "F3": nm("new_density"), "F4": nm("deposited_poor_found", "map_poor_found"), "F5": nm("near_energy"), "F6": nm("share_9smi"),
           "forecast": {"mean_d_found": R["found"]["mean"], "within": 15, "held": -15 <= R["found"]["mean"] <= 15}}
    rows = []
    for k in (1, 2, 3):
        t = OV[f"halved, run {k} against final list, run {k}"]["all"]
        same, close = Fraction(t["identical"], t["placed"]), Fraction(t["within"], t["placed"])
        rows.append({"list": f"halved, run {k}", "placed": t["placed"], "identical": t["identical"], "within": t["within"], "identical_ok": Fraction(60, 100) <= same <= Fraction(90, 100), "within_ok": close >= Fraction(90, 100)})
    cells = []
    for k in (1, 2, 3):
        for pid in CI_IDS:
            t = OV[f"halved, run {k} against final list, run {k}"][pid]
            a_ok, b_ok = Fraction(60, 100) <= Fraction(t["identical"], t["placed"]) <= Fraction(90, 100), Fraction(t["within"], t["placed"]) >= Fraction(90, 100)
            cells += [] if a_ok and b_ok else [{"list": f"halved, run {k}", "pid": pid, "placed": t["placed"], "identical": t["identical"], "within": t["within"], "identical_ok": a_ok, "within_ok": b_ok}]
    out["F7"] = {"lists": rows, "held": all(r["identical_ok"] and r["within_ok"] for r in rows), "cells": 15, "cells_outside": cells}
    a65, a50 = OV["factor 0.65, run 1 against final list, run 1"]["all"]["identical"], OV["halved, run 1 against final list, run 1"]["all"]["identical"]
    six = [m for m, _, _ in MEASURES]
    d65 = {m: vals[m]["factor 0.65, run 1"] - vals[m]["final list, run 1"] for m in six}
    sm = [name[m] for m in six if abs(d65[m]) <= abs(R[m]["d"][0])]
    out["F8"] = {"identical_0.65": a65, "identical_halved": a50, "more_identical": a65 > a50, "d_0.65": d65, "d_halved": {m: R[m]["d"][0] for m in six}, "smaller_or_equal": sm, "needed": 4, "held": a65 > a50 and len(sm) >= 4}
    return out


def k_committed(commit=COMMIT):
    """the items of the block Expectations straight from a commit (git show, run from the repository root): its lines that start with '- ' below the heading. [] if it cannot be read or is not there"""
    top = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
    txt = subprocess.run(["git", "show", f"{commit}:{BRIEF}"], capture_output=True, text=True, cwd=top or HERE).stdout.split("\n")
    start = next((k for k, ln in enumerate(txt) if ln.startswith("- Expectations")), None)
    if start is None:
        return []
    end = next((k for k in range(start + 1, len(txt)) if txt[k].startswith("## ")), len(txt))
    return [ln.strip()[2:] for ln in txt[start + 1:end] if ln.strip().startswith("- ")]


def k_quotes(items):
    """the quoted items: for each opening of QUOTES the item of the commit that starts with it"""
    return {q: next((x for x in items if x.startswith(q)), None) for q in QUOTES}


REF_NAMES = (("found", "deposited internal waters found"), ("map_found", "map waters found"), ("new_density", "new waters on a density peak"), ("deposited_poor_found", "blind spot, deposited"),
             ("map_poor_found", "blind spot, map"), ("near_energy", "placed waters beside an energy-alone water"))   # the measures as the committed sentence names them


def k_reference(items):
    """the four reference values of each yardstick measure and the six gaps as the committed text has them, found by the names the sentence gives the measures. None if it does not read so"""
    item = next((x for x in items if x.startswith("Reference lists, four:")), None)
    val = lambda t: float(t.replace(",", "")) if "." in t else int(t.replace(",", ""))  # noqa: E731
    one = r"(\d[\d,]*(?:\.\d+)?)"
    hits = {m: re.search(re.escape(name) + " " + " / ".join([one] * 4), item or "") for m, name in REF_NAMES}
    gaps = re.search(r"Gap G of a measure = highest minus lowest of the four: (.*?) points\.", item or "")
    if not all(hits.values()) or not gaps or len(gaps.group(1).split(", ")) != len(REF_NAMES):
        return None
    return {"reference": {m: [val(x) for x in h.groups()] for m, h in hits.items()}, "G": {m: val(x) for (m, _), x in zip(REF_NAMES, gaps.group(1).split(", "))}}


def k_stored_model(folder):
    """the model stored with the pipeline once more, by walking the file with h5py (data only): the one kernel with two columns and the one bias of two values"""
    path = os.path.join(folder, MODEL_FILE) if folder else ""
    if not path or not os.path.isfile(path):
        return None
    import h5py
    found = {}
    with h5py.File(path, "r") as h:
        h["model_weights"].visititems(lambda name, obj: found.__setitem__(name, obj[()]) if isinstance(obj, h5py.Dataset) else None)
        at = {k: (v.decode() if isinstance(v, bytes) else str(v)) for k, v in h.attrs.items()}
    W = [v for k, v in found.items() if k.endswith("kernel:0") and v.ndim == 2 and v.shape[1] == 2]
    b = [v for k, v in found.items() if k.endswith("bias:0") and v.shape == (2,)]
    if len(W) != 1 or len(b) != 1:
        return {"file": MODEL_FILE, "kernel": None}
    pairs = [[float(x), float(y)] for x, y in W[0]]
    layers = [{"class": c["class_name"], "units": c["config"]["units"], "activation": c["config"]["activation"]} for c in json.loads(at["model_config"])["config"]["layers"] if "units" in c["config"]]
    return {"file": MODEL_FILE, "sha256": hashlib.sha256(open(path, "rb").read()).hexdigest(), "keras_version": at["keras_version"], "backend": at["backend"], "layers": layers,
            "loss": json.loads(at["training_config"])["loss"], "kernel": pairs, "bias": [float(b[0][0]), float(b[0][1])], "sum_max_abs": max(abs(x + y) for x, y in pairs),
            "bias_sum": float(b[0][0]) + float(b[0][1]), "weight_max_abs": max(abs(v) for pr in pairs for v in pr)}


def k_places(folder, rows):
    out = []
    for row in rows:
        file, first, last, text = row[:4]
        r = {"file": file, "first": first, "last": last, "text": text, "effect": row[4] if len(row) > 4 else None, "found_at": None}
        path = os.path.join(folder, file) if folder else ""
        if path and os.path.isfile(path):
            src, want = [s.strip() for s in open(path, errors="replace").read().split("\n")], [s.strip() for s in text.split(SEP)]
            r["found_at"] = [n for n in range(1, len(src) - len(want) + 2) if src[n - 1:n - 1 + len(want)] == want]
        out.append(r)
    return out


def k_uses(folder, names):
    """the calls of the named functions in the pipeline's Python files, found another way: every .py file below the folder, each line cut at the name"""
    if not (folder and os.path.isdir(folder)):
        return None
    out, stack = {n: [] for n in names}, [folder]
    while stack:
        d = stack.pop()
        for e in os.scandir(d):
            if e.is_dir(follow_symlinks=False):
                stack.append(e.path)
            elif e.name.endswith(".py"):
                for k, ln in enumerate(open(e.path, errors="replace").read().split("\n"), 1):
                    for n in names:
                        at = ln.find(n + "(")
                        while at >= 0:
                            before = ln[at - 1] if at else " "
                            if not (before.isalnum() or before in "_.") and not ln.lstrip().startswith("def "):
                                out[n].append(os.path.relpath(e.path, folder) + ":" + str(k))
                                break
                            at = ln.find(n + "(", at + 1)
    return {n: sorted(v) for n, v in out.items()}


def k_group(a):
    src = open(os.path.join(HERE, "train.py")).read().split("\n")
    d = next(k for k, s in enumerate(src, 1) if s.startswith("def build("))
    end = next((k for k in range(d + 1, len(src) + 1) if src[k - 1].startswith("def ")), len(src) + 1)
    pick = lambda word: next(({"line": k, "text": src[k - 1].strip()} for k in range(d, end) if word in src[k - 1]), None)  # noqa: E731
    return {"head": k_places(a.dowsernn, GROUP_HEAD), "dowsernn": k_places(a.dowsernn, GROUP_ROWS), "dowserpy": k_places(a.dowserpy, PIPE_ROWS),
            "shown": [dict(r, repo=row[0]) for row in SHOWN_ROWS for r in k_places(a.dowsernn if row[0] == "dowsernn" else a.dowserpy, [row[1:]])],
            "dowsernn_read": os.path.isdir(a.dowsernn), "dowserpy_read": bool(a.dowserpy) and os.path.isdir(a.dowserpy),
            "versions": k_places(a.dowsernn, VERSION_ROWS), "stored_model": k_stored_model(a.dowserpy),
            "own": {"def": d, "softmax": pick('Dense(2, activation="softmax")'), "loss": pick('loss="binary_crossentropy"')},
            "accuracy": k_places(a.dowsernn, ACC_ROWS), "pipeline_acts": {"context": k_places(a.dowserpy, PIPE_CONTEXT), "uses": k_uses(a.dowserpy, ACT_NAMES)}}


def k_smi_more(S, Z, smi):
    """the 9SMI result in the other ways of counting, with the check's own count (k_smi), rule (k_rule) and distances (all pairs)"""
    labs = list(REF_LABELS) + list(HALF_LABELS)
    idx = {lab: Z[f][TARGET + "|i"] for lab, f in zip(labs, list(REF_FILES) + [HALVED[1], HALVED[2], HALVED[3]])}
    by = lambda v: k_rule([v[lab] for lab in REF_LABELS], [v[lab] for lab in HALF_LABELS])  # noqa: E731
    share = {lab: smi[lab]["share"] for lab in labs}
    rows, one = {"committed": by(share)}, []
    for lab in labs:
        for step in (-1, 1):
            v = dict(share)
            v[lab] = 100.0 * (smi[lab]["on"] + step) / smi[lab]["comparable"]
            one.append({"list": lab, "confirmed": smi[lab]["on"], "with": smi[lab]["on"] + step, **by(v)})
    rows["of_new"] = by({lab: 100.0 * smi[lab]["on"] / smi[lab]["new"] for lab in labs})
    rows["confirmed"] = by({lab: smi[lab]["on"] for lab in labs})
    c, three = rows["committed"], sorted(share[lab] for lab in REF_LABELS[:3])
    G3 = three[-1] - three[0]
    rows["gap_of_three_runs"] = {**c, "G": G3, "verdict": "not moved" if not (c["one_sign"] and abs(c["mean"]) > G3) else "moved up" if c["mean"] > 0 else "moved down"}
    cuts = {}
    for n in (2000, 2300, 2800, 3100):
        cc = {lab: k_smi(S, idx[lab][:n]) for lab in labs}
        cuts[str(n)] = {"counts": cc, **by({lab: cc[lab]["share"] for lab in labs})}
    n0, xyz, only = CO.N_REF[TARGET], S["xyz"], {}
    for k in (1, 2, 3):
        ih, fi = idx[f"halved, run {k}"][:n0], idx[f"final list, run {k}"][:n0]
        in_f, in_h = set(fi.tolist()), set(ih.tolist())
        dh, df = k_dmin(xyz[ih], xyz[fi]), k_dmin(xyz[fi], xyz[ih])
        only[str(k)] = {"not_identical": {"halved": k_smi(S, ih[[i not in in_f for i in ih.tolist()]]), "final": k_smi(S, fi[[i not in in_h for i in fi.tolist()]])},
                        "none_within": {"halved": k_smi(S, ih[dh > MATCH_R]), "final": k_smi(S, fi[df > MATCH_R])}}
    comp = sorted(smi[lab]["comparable"] for lab in labs)
    return {"lists": labs, "waters_per_point": [comp[0] / 100.0, comp[-1] / 100.0], "margin": c["G"] - abs(c["mean"]), "one_water": one,
            "one_water_turn": sum(1 for r in one if r["verdict"] != c["verdict"]), "rows": rows, "cuts": cuts, "only": only, "cut_off": k_smi(S, idx[REF_LABELS[0]][n0:])}


def k_only_se(S, Z, NM):
    """the standard errors of the waters only one list has, with exact fractions for the two shares; the sets of the two definitions held against each other as sets"""
    n0, xyz, out = CO.N_REF[TARGET], S["xyz"], {}
    for k in (1, 2, 3):
        ih, fi = Z[HALVED[k]][TARGET + "|i"][:n0].tolist(), Z[FINAL[k]][TARGET + "|i"][:n0].tolist()
        dh, df = k_dmin(xyz[ih], xyz[fi]), k_dmin(xyz[fi], xyz[ih])
        a_h, a_f = set(ih) - set(fi), set(fi) - set(ih)
        b_h, b_f = {i for i, d in zip(ih, dh) if d > MATCH_R}, {i for i, d in zip(fi, df) if d > MATCH_R}
        row = {"B_in_A": b_h <= a_h and b_f <= a_f}
        for key in ("not_identical", "none_within"):
            h, f = NM["only"][str(k)][key]["halved"], NM["only"][str(k)][key]["final"]
            ph, pf = Fraction(h["on"], h["comparable"]), Fraction(f["on"], f["comparable"])
            var = ph * (1 - ph) / h["comparable"] + pf * (1 - pf) / f["comparable"]
            se = 100 * math.sqrt(var)
            row[key] = {"d": float(100 * (ph - pf)), "se": se, "in_se": float(100 * (ph - pf)) / se}
        out[str(k)] = row
    return out


def k_order_only(a, P, E, Z):
    """the final list's own pool and q placed in the order q x halved five-network p, cut, against the final list of the run; and the same with the unhalved p,
    which has to give the final list back, water for water"""
    out, back = {}, {}
    for k in (1, 2, 3):
        un, hv, z = k_scores(a, RUN_TAG[k]), k_scores(a, HALF_TAG[k]), Z[FINAL[k]]
        by, same = {}, True
        for pid in CI_IDS:
            pool, q, final, n = z[pid + "|pool"], z[pid + "|q"].astype(np.float64), z[pid + "|i"], CO.N_REF[pid]
            placed = {v: greedy(P[pid]["grid"], pool[np.argsort(-(q * k_p5(src[pid])[pool].astype(np.float64)), kind="stable")], MIN_SEP) for v, src in (("un", un), ("half", hv))}
            same = same and k_same(placed["un"], final)
            by[pid] = k_overlap(E.cand[pid]["xyz"], placed["half"][:n], final[:n])
        by["all"] = {key: sum(by[pid][key] for pid in CI_IDS) for key in ("placed", "identical", "within")}
        out[f"final second stage, halved p in the order only, run {k} against final list, run {k}"], back[str(k)] = by, same
    return out, back


def k_lists():
    return {**dict(zip(REF_LABELS, REF_FILES)), **{HALF_LABELS[k - 1]: HALVED[k] for k in (1, 2, 3)}, L65: LIST65}


def k_part2(a, X_):
    """the check's own numbers of part 2 from the lists on disk. X_: what the check has read (P, Z, E, the yardstick's and the 9SMI test's inputs)"""
    Z, E, Yd, S9 = X_["Z"], X_["E"], X_["Yd"], X_["S9"]
    lists = k_lists()
    yard = {lab: ES.measure(E, Yd["A"], Yd["en"], Yd["se"], Yd["xe"], "stage2:" + f) for lab, f in lists.items()}
    cut = {f: {p: Z[f][f"{p}|i"][:CO.N_REF[p]] for p in CI_IDS} for f in Z}
    smi = {"published list": k_smi(S9, Z[FINAL[1]][f"{TARGET}|i"]), **{lab: k_smi(S9, cut[f][TARGET]) for lab, f in lists.items()}}
    vals = {m: {lab: yard[lab][m] for lab in lists} for m, _, _ in MEASURES}
    vals[M9[0]] = {lab: smi[lab]["share"] for lab in lists}
    R = {m: k_rule([vals[m][lab] for lab in REF_LABELS], [vals[m][lab] for lab in HALF_LABELS]) for m, _, _ in ALL_MEASURES}
    for m in R:
        R[m]["d_0.65"] = vals[m][L65] - vals[m][REF_LABELS[0]]
    OV = {}
    for la, fa, lb, fb in PAIRS:
        by = {p: k_overlap(E.cand[p]["xyz"], cut[fa][p], cut[fb][p]) for p in CI_IDS}
        by["all"] = {k: sum(by[p][k] for p in CI_IDS) for k in ("placed", "identical", "within")}
        OV[f"{la} against {lb}"] = by
    X_["cut"] = cut
    order, back = k_order_only(a, X_["P"], E, Z)
    ref = k_reference(X_["committed"])
    return {"yardstick": yard, "ninesmi": smi, "values": vals, "rule": R, "overlap": OV, "expectations": k_expect(vals, R, OV),
            "ninesmi_more": (more := k_smi_more(S9, Z, smi)), "ninesmi_only_se": k_only_se(S9, Z, more), "order_only": order, "order_only_control": back, "committed_reference": ref,
            "fixed_reference_met": {m: m not in c_reference(ref, vals, R) for m, _, _ in MEASURES}}


def k_pilot(K):
    got = {"pooled best factor": {k: round(K["pooled"][k]["t"], 4) for k in ("1", "2", "3")}, "lowest best factor of the 75": round(K["all"]["t"][1], 4), "highest best factor of the 75": round(K["all"]["t"][2], 4),
           "networks of 75 with a best factor of 0.4 to 0.6": K["all"]["t_near_half"], **{f"pool of run 1, {w}": K["pool"]["1"]["all"][key] for w, key in (("as output", "as_output"), ("halved", "halved"), ("leave", "leave"), ("enter", "enter"))}}
    return {"pilot": PILOT, "here": got, "reproduced": got == PILOT}


# ---- the record of Keras 2.10.0 (keras2.json) once more: added after the second review (T-24)
K2_KEYS = ("versions", "backend", "wanted", "lines", "fresh", "toy", "stored_model", "search", "group_script", "saved_names")   # what keras2.json holds, in its order
# the lines of Keras 2 that the record has to hold, in their order: (function, words of the line, what the page says the line does), typed a second time
# (calibration_keras2.py searches by patterns of its own; the third entry is the fixed text of the page's column 'what it does', which the record has to give word for word)
K2_LINE_WORDS = (("softmax", "._keras_logits = x", "the softmax activation stores its raw input on its output"),
                 ("binary_crossentropy", "backend.binary_crossentropy(", "the loss named binary_crossentropy hands the output to the backend's function"),
                 ("binary_crossentropy", "_get_logits(", "which asks for the raw input"), ("_get_logits", 'hasattr(output, "_keras_logits")', "the raw input is looked for on the output"),
                 ("_get_logits", "= output._keras_logits", "and taken where it is found"), ("_get_logits", "from_logits_ = True", "and the loss is told that it holds raw outputs"),
                 ("binary_crossentropy", "sigmoid_cross_entropy_with_logits(", "so each raw output is put through a sigmoid of its own"))
# the lines of the group's present script that the record has to hold: (name, words by which the check finds the line), typed a second time
K2_SCRIPT_WORDS = (("saving", "import saving"), ("load", "saving.load_model("), ("hidden_dim", "hidden_dim ="), ("learning_rate", "learning_rate=0"), ("epochs", "epochs ="), ("metrics", "metrics="),
                   ("x_file", "X_file = training_pdb +"), ("input_dim", "input_dim = X_data.shape[1]"))


def k_k2_sha(*arrays):
    return hashlib.sha256(b"".join(np.asarray(v, "<f4").tobytes(order="C") for v in arrays)).hexdigest()


def k_k2_points(seed):
    """the made-up points once more (numpy's generator, as `toy`; the labels from scipy's sigmoid, where run and calibration_keras2.py write the formula out)"""
    n = TOY["n"]
    g = np.random.default_rng([seed, 1])
    x = g.normal(0.0, TOY["sd_x"], 2 * n)
    y = (g.random(2 * n) < expit(x)).astype(np.float32)
    return x[:n, None].astype(np.float32), y[:n], x[n:, None].astype(np.float32), y[n:]


def k_k2_batch(S):
    """the made-up batch of the direct test from its recorded settings: inputs of the recorded spread, and one-hot labels"""
    g = np.random.default_rng(S["data_seed"])
    x = (S["sd_x"] * g.normal(size=(S["points"], S["input_dim"]))).astype(np.float32)
    lab = g.integers(0, 2, S["points"])
    y = np.zeros((S["points"], 2), np.float32)
    y[np.arange(S["points"]), lab] = 1.0
    return x, y


def k_k2_raw(weights, x):
    """the raw outputs of the last layer from the weights [kernel, bias, kernel, bias, ...], in float64: a relu after every layer but the last"""
    h, pairs = np.asarray(x, np.float64), list(zip(weights[0::2], weights[1::2]))
    for k, (w, b) in enumerate(pairs):
        h = np.einsum("ni,ij->nj", h, np.asarray(w, np.float64)) + np.asarray(b, np.float64)
        h = np.where(h > 0, h, 0.0) if k + 1 < len(pairs) else h
    return h


def k_k2_hand(z, y):
    """the three losses by hand from the raw outputs z and the one-hot labels y, by formulas of the check's own: a sigmoid on each raw output (from the logarithm of
    the sigmoid); Keras's formula for binary cross-entropy from probabilities, given the two softmax outputs, with its clip and its constant K2_EPS; the cross-entropy of
    the softmax output p without a clip, from the logarithm of the softmax (the raw output minus the logarithm of the sum of the exponentials)"""
    z, y = np.asarray(z, np.float64), np.asarray(y, np.float64)
    ls = lambda v: np.minimum(v, 0) - np.log1p(np.exp(-np.abs(v)))  # noqa: E731  log of sigmoid(v)
    top = z.max(axis=1, keepdims=True)
    logp = z - top - np.log(np.exp(z - top).sum(axis=1, keepdims=True))
    p = np.minimum(np.maximum(np.exp(logp), K2_EPS), 1 - K2_EPS)
    return {"sigmoid_each": float(-(y * ls(z) + (1 - y) * ls(-z)).sum() / z.size), "softmax_binary": float(-(y * np.log(p + K2_EPS) + (1 - y) * np.log(1 - p + K2_EPS)).sum() / z.size),
            "cross_entropy_p": float(-(y * logp).sum() / len(z))}


def k_k2_clipped(z):
    """at how many points Keras's clip changes a softmax output, counted the check's own way: the smaller of the two outputs lies below K2_EPS or the larger above 1 - K2_EPS"""
    z = np.asarray(z, np.float64)
    p1 = 1.0 / (1.0 + np.exp(-(z[:, 0] - z[:, 1])))   # the softmax of two raw outputs is the sigmoid of their difference
    lo, hi = np.minimum(p1, 1 - p1), np.maximum(p1, 1 - p1)
    return int(np.count_nonzero((lo < K2_EPS) | (hi > 1 - K2_EPS)))


def k_k2_toy_row(r, xte, yte):
    """every measure of a row of the made-up data that follows from its stored weights and the test points, by the check's own formulas (the slope of a straight line from
    sums of products; cross-entropies and the best factor as everywhere in the check)"""
    x, y = xte[:, 0].astype(np.float64), yte.astype(np.float64)
    z = k_k2_raw(r["weights"], xte)
    m, s = z[:, 0] - z[:, 1], z[:, 0] + z[:, 1]
    dev = lambda v: v - v.sum() / v.size  # noqa: E731
    fit = lambda v: float((dev(x) * dev(v)).sum() / np.square(dev(x)).sum())  # noqa: E731
    sd = lambda v: float(math.sqrt(np.square(dev(v)).sum() / v.size))  # noqa: E731
    w0, w1 = [np.asarray(v, np.float64) for v in r["last_layer_start"]], [np.asarray(v, np.float64) for v in r["weights"][-2:]]
    pair = lambda w: w[0][:, 0] + w[0][:, 1]  # noqa: E731
    side = lambda w: {"weight_sum_max_abs": float(np.abs(pair(w)).max()), "bias_sum_abs": float(abs(w[1][0] + w[1][1])), "weight_max_abs": float(np.abs(w[0]).max())}  # noqa: E731
    slope = fit(m)
    return {"slope": slope, "intercept": float(m.sum() / m.size - slope * x.sum() / x.size), "ce_output": k_ce(y, m), "ce_halved": k_ce(y, m / 2), "ce_true": k_ce(y, x), "t": k_t(y, m),
            "two_sigmoid_ce": 0.5 * (k_ce(y, z[:, 0]) + k_ce(1 - y, z[:, 1])),
            "mirror": {"corr": float((dev(z[:, 0]) * dev(z[:, 1])).sum() / math.sqrt(np.square(dev(z[:, 0])).sum() * np.square(dev(z[:, 1])).sum())), "sum_mean": float(s.sum() / s.size), "sum_sd": sd(s),
                       "sum_max_abs": float(np.abs(s).max()), "diff_sd": sd(m), "slope_z0": fit(z[:, 0]), "slope_z1": fit(z[:, 1])},
            "pairs": {"start": side(w0), "end": side(w1), "weight_sum_change_max_abs": float(np.abs(pair(w1) - pair(w0)).max()), "bias_sum_change_abs": float(abs((w1[1][0] + w1[1][1]) - (w0[1][0] + w0[1][1])))}}


def k_own_steps(a):
    """the step counts of the project's 75 networks once more: the one whole-number scalar among the optimizer's variables of each file, found by walking the file;
    and in how many it is the epochs of the network's training record (the length of its loss history) times the batches of an epoch"""
    import h5py
    steps, fits = [], 0
    for pid in CI_IDS:
        for seeds in RUN_SEEDS.values():
            for seed in seeds:
                base, found = os.path.join(a.runs, pid, f"B_h4_s{seed}"), []
                with zipfile.ZipFile(base + ".keras") as z, h5py.File(io.BytesIO(z.read("model.weights.h5")), "r") as h:
                    h["optimizer"].visititems(lambda name, obj: found.append(int(obj[()])) if isinstance(obj, h5py.Dataset) and obj.shape == () and obj.dtype.kind in "iu" else None)
                assert len(found) == 1, (base, found)
                with np.load(base + ".npz") as rec:
                    epochs, batches = int(rec["loss"].shape[0]), -(-int(rec["n_train"]) // K2_BATCH)
                steps.append(found[0])
                fits += found[0] == epochs * batches
    import pathlib
    return {"networks": len(steps), "lowest": min(steps), "highest": max(steps), "batch": K2_BATCH, "epochs_times_batches": int(fits),
            "network_files_in_the_runs_folder": len([x for x in pathlib.Path(a.runs).rglob("*.keras") if x.is_file()])}


def k_keras2(a):
    """the check's own side of calibration.json's key keras2: the record as it stands in the output folder, the checksums of the made-up points from the check's own
    generator, and the step counts of the project's networks from the check's own walk of their files. None without the record"""
    path = os.path.join(a.out, K2_FILE)
    if not os.path.isfile(path):
        return None
    return {"record": json.load(open(path)), "data_sha256": {str(s_): k_k2_sha(*k_k2_points(s_)) for s_ in TOY["seeds"]}, "own_steps": k_own_steps(a)}


def k_k2_wheel(path, files):
    """the wheel as the check reads it: its name, size and sha256, and for each named file inside it the sha256 and the lines. None without the wheel"""
    if not path:
        return None
    out = {"name": os.path.basename(path), "bytes": os.path.getsize(path), "sha256": hashlib.sha256(open(path, "rb").read()).hexdigest(), "files": {}}
    with zipfile.ZipFile(path) as z:
        for f in sorted(set(files)):
            data = z.read(f) if f in z.namelist() else None
            out["files"][f] = None if data is None else {"sha256": hashlib.sha256(data).hexdigest(), "lines": data.decode().split("\n")}
    return out


def k_k2_search(folder, names, model=None):
    """the names as text in every file below the folder, once more (pathlib, nothing below a folder named .git, no links): the number of files, and the files that hold a name"""
    import pathlib
    if not (folder and os.path.isdir(folder)):
        return None
    root, files, found = pathlib.Path(folder), 0, []
    for q in sorted(root.rglob("*")):
        if ".git" in q.relative_to(root).parts[:-1] or q.is_symlink() or not q.is_file():
            continue
        files += 1
        data = q.read_bytes()
        hit = [n for n in names if data.find(n.encode()) >= 0]
        if hit:
            found.append({"file": q.relative_to(root).as_posix(), "names": hit, "the_stored_model": bool(model) and q.relative_to(root).as_posix() == model})
    return {"files": files, "found_in": sorted(found, key=lambda f: f["file"])}


def k_k2_model_file(folder):
    """the stored model's file once more, by walking it with h5py (data only): every kernel and bias in the order of the layers, the optimizer record's names and
    its step count, and the classes of the metrics in its training configuration. None without the folder"""
    path = os.path.join(folder, MODEL_FILE) if folder else ""
    if not path or not os.path.isfile(path):
        return None
    import h5py
    txt = lambda v: v.decode() if isinstance(v, bytes) else str(v)  # noqa: E731
    got, opt = {}, {}
    with h5py.File(path, "r") as h:
        h["model_weights"].visititems(lambda name, obj: got.__setitem__(name, obj[()]) if isinstance(obj, h5py.Dataset) else None)
        if "optimizer_weights" in h:
            h["optimizer_weights"].visititems(lambda name, obj: opt.__setitem__(name, obj[()]) if isinstance(obj, h5py.Dataset) else None)
        order = [txt(n) for n in h["model_weights"].attrs["layer_names"]]
        tc = json.loads(txt(h.attrs["training_config"]))
    weights = [v for n in order for part in ("kernel:0", "bias:0") for k, v in got.items() if k.split("/")[0] == n and k.endswith(part)]
    whole = [int(v) for v in opt.values() if v.shape == () and v.dtype.kind in "iu"]
    classes = sorted(set(re.findall(r'"class_name": "(\w+)"', json.dumps(tc.get("metrics")))))
    rates = re.findall(r'"learning_rate": ([-+0-9.eE]+)', json.dumps(tc.get("optimizer_config")))   # the learning rate of the training record, found in its text
    return {"weights": [w.astype(np.float64).tolist() for w in weights], "names": sorted(opt), "steps": whole[0] if len(whole) == 1 else None, "metric_classes": classes,
            "learning_rate": float(rates[0]) if len(rates) == 1 else None}


def k_k2_script_file(folder, data_folder=""):
    """the group's present script as the check reads it: its sha256 and its lines; and the columns of its input files in the group's data folder, read from the
    header of each file whose name ends as the script's X_file line says (the check's own reading: the header alone, by numpy's format module). None without the file"""
    path = os.path.join(folder, "train_model.py") if folder else ""
    if not path or not os.path.isfile(path):
        return None
    data = open(path, "rb").read()
    lines = data.decode().split("\n")
    ends = [ln.split('"')[1] for ln in lines if ln.strip().startswith("X_file =") and ln.count('"') == 2]
    cols, files = set(), 0
    if len(ends) == 1 and data_folder and os.path.isdir(data_folder):
        for f in sorted(os.listdir(data_folder)):
            if f.endswith(ends[0]):
                with open(os.path.join(data_folder, f), "rb") as h:
                    major, _ = np.lib.format.read_magic(h)
                    shape = (np.lib.format.read_array_header_1_0 if major == 1 else np.lib.format.read_array_header_2_0)(h)[0]
                files, cols = files + 1, cols | {int(shape[1])}
    return {"sha256": hashlib.sha256(data).hexdigest(), "lines": lines,
            "data": {"folder": os.path.basename(os.path.normpath(data_folder)) if data_folder else None, "ends_with": ends[0] if len(ends) == 1 else None, "files": files, "columns": sorted(cols)}}


def k_k2_again(a):
    """calibration_keras2.py run again by the interpreter of --keras2-python into a temporary folder, with the folders and the wheel this check was given: the record
    it writes, or {"failed": why}. None without --keras2-python"""
    if not a.keras2_python:
        return None
    with tempfile.TemporaryDirectory() as d:
        cmd = [a.keras2_python, "-I", os.path.join(HERE, K2_SCRIPT), "--out", d, "--ci-dir", a.ci_dir, "--dowsernn", a.dowsernn]
        cmd += (["--dowserpy", a.dowserpy] if a.dowserpy else []) + (["--wheel", a.keras2_wheel] if a.keras2_wheel else [])
        r = subprocess.run(cmd, capture_output=True, text=True)
        path = os.path.join(d, K2_FILE)
        if r.returncode != 0 or not os.path.isfile(path):
            return {"failed": (r.stderr or r.stdout).strip().split("\n")[-1][:300]}
        return json.load(open(path))


def k2_again_faults(R, A, given):
    """the stored record R against a second run A: (what differs, {"n": the values compared, "differ": how many of them differ, "largest": the largest difference between
    two numbers that differ}). Every value has to be equal: words, whole numbers, flags, the form, and every number with a decimal point to its last digit.
    A part that the second run could not make (the wheel or the pipeline's folder was not given to this check) is left out"""
    R, A = copy.deepcopy(R), copy.deepcopy(A)
    for X_ in (R, A):
        if not given["wheel"]:
            X_["lines"]["wheel"] = None
        if not given["dowserpy"]:
            X_["wanted"]["stored_model_records"] = X_["stored_model"] = X_["search"] = None
    bad, st = [], {"n": 0, "differ": 0, "largest": 0.0}

    def walk(x, y, path):
        if isinstance(x, dict) and isinstance(y, dict):
            for k in sorted(set(x) | set(y)):
                walk(x[k], y[k], f"{path}/{k}") if k in x and k in y else bad.append(f"{path}/{k}: only in one of the two")
        elif isinstance(x, list) and isinstance(y, list):
            bad.extend([f"{path}: {len(x)} against {len(y)} entries"] if len(x) != len(y) else [])
            for k, (u, v) in enumerate(zip(x, y)):
                walk(u, v, f"{path}/{k}")
        else:
            st["n"] += 1
            if x != y or type(x) is not type(y):
                st["differ"] += 1
                bad.append(f"{path}: {x!r} against {y!r}")
                if all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in (x, y)):
                    st["largest"] = max(st["largest"], abs(x - y))
    walk(R, A, "")
    return bad, st


# ---- the mirror-image test (added after the third review, T-26): the check's own side. The bound, the verdicts and the sentence are written here a second time, from the sentences
#      of the committed brief; the made-up cases below are typed from those sentences too, and are given to the run's functions and to these alike
K_MR_KEYS = ("form", "kind", "versions", "wanted", "settings", "data", "pilot", "runs", "extra")   # what mirror.json holds, in its order ("extra": added after the fourth review, T-26)
# the two arms beside the plan, typed from the brief of the round after the fourth review: (arm, loss, inputs, epochs, the epoch after which its rate is the lowered one; None: never)
K_MR_EXTRA_ARMS = (("L", "binary_crossentropy", "scaled", 2554, 0), ("U", "binary_crossentropy", "unscaled", 2554, None))
K_MR_RUN = ("arm", "seed", "loss", "inputs", "epochs", "low_after", "readings", "first_layer_at_the_end")
K_MR_READING = ("epoch", "steps", "rate", "kernel", "bias", "pair_sums", "bias_sum", "largest_weight", "pair_sums_in_spacings", "loss", "active_rows", "active_share")
K_MR_KERAS = "2.10.0"
K_MR_SAY = ("explained by training steps under this pairing", "explained by training steps with the rate lowered at the end, not by steps at the held rate",
            "the lowered rate does it without many steps", "not explained by steps or by the rate")   # the four sentences of the committed item, typed a second time
K_MR_NONE = "names no reason for these counts"   # what a place of the page says where the rule allows no sentence
# a made-up case for each outcome that the committed item names, and two that it leaves to 'every other case':
# (what it is; how many of the three seeds of arms A, B and C pass; what S1, S2 and S3 then are; what the page may print)
K_MR_OUTCOMES = (("S1 is yes", (3, 1, 0), ("yes", "mixed", "no"), [K_MR_SAY[0]]),
                 ("S1 is no and S2 is yes", (0, 3, 0), ("no", "yes", "no"), [K_MR_SAY[1]]),
                 ("S1 is no and S2 is yes, and S3 is yes", (0, 3, 3), ("no", "yes", "yes"), [K_MR_SAY[2]]),
                 ("S1 and S2 are both no", (0, 0, 0), ("no", "no", "no"), [K_MR_SAY[3]]),
                 ("another case: S1 is mixed", (2, 3, 0), ("mixed", "yes", "no"), []),
                 ("another case: S1 is no and S2 is mixed", (0, 1, 0), ("no", "mixed", "no"), []),
                 # added after the fourth review (T-26): the outcome of this run had no typed case; and S1 yes with S3 yes, typed by the reading that section 8 states
                 # ('is added if S3 is yes, and then steps are not named as the reason': the sentence of the lowered rate stands in place of the sentence on steps)
                 ("S1 and S2 are both yes", (3, 3, 0), ("yes", "yes", "no"), [K_MR_SAY[0]]),
                 ("S1, S2 and S3 are all yes", (3, 3, 3), ("yes", "yes", "yes"), [K_MR_SAY[2]]),
                 ("S1 is yes and S2 is no, and S3 is yes", (3, 0, 3), ("yes", "no", "yes"), [K_MR_SAY[2]]))
# a made-up last layer for each clause of the bound: (what it is; the kernel; the two biases; whether it passes)
_mr_k, _mr_b = [[1.5, -1.5], [-0.75, 0.75], [2.0, -2.0], [0.5, -0.5]], [0.25, -0.25]
K_MR_LAYERS = (("an exact mirror image with a largest weight of 2.0", _mr_k, _mr_b, True),
               ("the same with one pair sum of 0.00002", [_mr_k[0], [-0.75, 0.75002]] + _mr_k[2:], _mr_b, False),
               ("the same with a sum of the two biases of 0.00002", _mr_k, [0.25, -0.24998], False),
               ("the same with every weight divided by four, so that the largest is 0.5", [[u / 4, v / 4] for u, v in _mr_k], _mr_b, False),
               ("the same with one pair sum of 0.000005, which is under the bound", [_mr_k[0], [-0.75, 0.750005]] + _mr_k[2:], _mr_b, True),
               ("the same with every weight halved, so that the largest is 1.0", [[u / 2, v / 2] for u, v in _mr_k], _mr_b, True))
K_MR_VERDICTS = ((3, 3, "yes"), (0, 3, "no"), (1, 3, "mixed"), (2, 3, "mixed"))   # 'yes if the arm passes in 3 of 3 seeds, no if in 0 of 3, mixed otherwise'
K_MR_S4 = ((0, 0.0005, True), (0, 0.002, False), (1, 0.0005, False))   # 'passes in 0 of 3 and no pair sum is further than 0.001 from its start at any reading'
# the places of the page that speak of why the stored last layer is so exact: (what the place is; the words its line starts with, one of them; whether it is there only with the stored model)
K_MR_PLACES = (("the item on the stored model in the list below the lead", ("- The model stored with the pipeline:",), True),
               ("the paragraph after the table of the stored model", ("What this last layer says, and what it does not",), True),
               ("the paragraph on how the test came out", ("How the test came out, by the rule fixed beforehand",), False),
               ("the limit on the stored model in section 7", ("- The stored model's last layer (", f"- Added after the third review ({T26}): a test of why"), False),
               ("the item on the stored model in the list of what is not covered", ("- The stored model's p on real points was not measured", "- The stored model was not run"), False))
K_MR_OLD = ("why is not known", "that exact is not known", "any network trained here")   # the wordings these places had before the test
K_MR_NOT_HOW = ("what is enough", "how the stored model was trained")
# where the page has to say what the test does not show, whatever the outcome: (the words its line starts with; whether it is there only with the stored model; the words it has to hold)
K_MR_ENOUGH = (("- The model stored with the pipeline:", True, K_MR_NOT_HOW),
               ("What the test shows, and what it does not", False, K_MR_NOT_HOW + ("fresh networks", "your published arrays", "scaled inputs", "under Keras", "are not at hand", "one data set", "seeds for each arm")),
               ("- The stored model's last layer (", True, K_MR_NOT_HOW + ("fresh networks", "your published arrays", "scaled inputs", "under Keras", "are not at hand")),
               ("The pilot (added after the third review", False, ("not part of any verdict", "With the inputs as the arrays hold them", "With scaled inputs")))


# ---- added after the fourth review (T-26): what stands beside the rule. The mark of that round in its two forms, the terms in which the page has to describe the two arms beside
# the rule, and for each wording that has sides a made-up case for every side, typed from the brief of that round
K_MRF_MARKS = ("added after the fourth review, T-26, 2026-12-25", "dded after the fourth review (T-26, 2026-12-25)")
K_MRF_TERMS = ("reported the outcome before they were run for the record", "known beforehand", "a described extra, not a test under a rule fixed in advance")
# (how many seeds pass in arm A, in arm L, in arm U; of how many) -> what the last readings allow: 'when L does not pass in any seed ... steps at a rate like 0.0005 that were enough,
# not the step count alone'; 'wordings for the other sides too (L passes in all seeds; mixed)'; and arm A not in all seeds
K_MRF_SO = (((3, 0, 1, 3), "rate"), ((3, 0, 0, 3), "rate"), ((3, 0, 3, 3), "rate_any_inputs"), ((3, 3, 1, 3), "count"), ((3, 3, 3, 3), "count"), ((3, 1, 1, 3), "mixed"), ((3, 2, 3, 3), "mixed"),
            ((2, 0, 1, 3), "not_all"), ((0, 0, 0, 3), "not_all"), ((0, 3, 3, 3), "not_all"))
# (S1, S2, S3; how many networks of their arms pass) -> what the test shows: 'when nothing passes, the page must not say "So the test shows what is enough"'
K_MRF_ENOUGH = ((("yes", "mixed", "no"), 4, "enough"), (("no", "no", "yes"), 3, "enough"), (("no", "no", "no"), 0, "none"), (("no", "mixed", "no"), 1, "some"), (("mixed", "mixed", "mixed"), 5, "some"))
# (seeds of arm B that had passed before its rate was lowered, that came to pass after it, that stopped passing; of how many) -> what S2 shows: 'if all had: S2 then shows only that
# lowering the rate afterwards does not undo it, and is no evidence about steps at the lowered rate; if not: what it then shows'
K_MRF_B = (((3, 0, 0, 3), "only_not_undone"), ((3, 0, 1, 3), "none_came"), ((2, 0, 0, 3), "none_came"), ((0, 0, 0, 3), "none_came"), ((2, 1, 0, 3), "some_came"), ((0, 3, 0, 3), "some_came"),
           ((2, 1, 1, 3), "some_came"))
# (the highest step count of this project's networks, the steps of the first reading at which a seed of arm A passes) -> 'all below the first passing reading', and its opposite
K_MRF_RANGE = (((58350, 100200), "below"), ((58350, 33400), "not_below"), ((58350, 58350), "not_below"), ((58350, None), "never"))
# a number that stands after 'no further than' or 'no more than' is rounded up: (the number, the decimals, what has to be printed)
K_MRF_UP = ((0.0000593998, 6, 0.00006), (0.0000050962, 7, 0.0000051), (0.0000591, 6, 0.00006), (0.00006, 6, 0.00006), (0.0000050001, 7, 0.0000051))
# the words by which the page has to say each side, typed a second time; no place may hold the words of another side of the same wording
K_MRF_SAY = {"so": {"rate": "with scaled inputs that were enough, not the step count alone", "rate_any_inputs": "that were enough, with scaled inputs and with unscaled ones, not the step count alone",
                    "count": "that step count was enough at either rate", "mixed": "were enough in every seed, and as many steps at", "not_all": "seeds, and as many steps at"},
             "b": {"only_not_undone": "S2 then shows only that lowering the rate afterwards does not undo it; it is no evidence about steps at the lowered rate",
                   "none_came": "No seed came to pass at the lowered rate: S2 is then no evidence that steps at the lowered rate are enough",
                   "some_came": "For the seeds that came to pass, the steps at the lowered rate are part of what S2 counts"},
             "range": {"below": ": all below the", "not_below": ": not all below the", "never": "; no seed of arm A passes at any reading"},
             "enough": {"enough": "shows what is enough for", "none": "does not show what is enough for", "some": "shows what was enough in those runs, not what is enough in every run"}}
K_MRF_UP_MARK = "is printed rounded up since the fourth review (T-26, 2026-12-25)"         # beside each of the two numbers that are rounded up
K_MRF_WORDED = "(worded for this outcome after the fourth review, T-26, 2026-12-25)"       # beside 'what the test shows' wherever the wording is not that of 'enough'
K_MRF_REWORDED = "Reworded after the fourth review (T-26, 2026-12-25) in this paragraph: "  # in the paragraph on the design
K_MRF_NONE_FIRST = "No fresh network of the test"   # how the wording for 'nothing passes' begins, in the item below the lead, the paragraph and the limit
RUN_ALL = "run_all.sh"   # the file that documents the steps; it stands beside the folder of the scripts
K_MRF_COMMAND = ("--tamper", "--dowserpy", "--keras2-python", "--keras2-wheel", "--mirror-full")   # what the check command that it documents for this page has to hold
K_MRF_S4 = "S4 does not hold in this record; the rule does not tie its sentence to S4."
K_MRF_RULE_WORDS = ("By the rule fixed before the runs, ", "The rule fixed before the runs names no reason")   # how the rule's sentence is brought in, wherever it stands outside the quoted rule
# a made-up record for each side: (what it is; what is made up, see k_mrf_made; the sides that it has to show, by the brief)
# the made-up records of the line on the places: each starts from this base, whatever the stored record's own outcome is (seeds that pass at the last reading of each arm; seeds of
# arm B that pass at its last reading before its rate is lowered; seeds of arm A that pass at its earlier readings: none before epoch 300, two at epoch 300, all after), and
# changes what its entry names
K_MRF_BASE = {"A": 3, "B": 3, "C": 0, "L": 0, "U": 1, "b_before": 3}
K_MRF_BASE_A = (300, 2)
K_MRF_PAGES = (("arm L passes in every seed", {"L": 3}, {"so": "count"}),
               ("arm L passes in one seed of three", {"L": 1}, {"so": "mixed"}),
               ("arm U passes in every seed", {"U": 3}, {"so": "rate_any_inputs"}),
               ("arm A passes in two seeds of three", {"A": 2}, {"so": "not_all"}),
               ("no fresh network passes", {"A": 0, "B": 0, "C": 0, "L": 0, "U": 0, "b_before": 0, "a_at": "never"}, {"so": "not_all", "enough": "none", "b": "none_came", "range": "never"}),
               ("one seed of arm B passes and no arm in all seeds", {"A": 0, "B": 1, "C": 0}, {"so": "not_all", "enough": "some", "b": "none_came"}),
               ("a pair sum of arm M lies 0.002 from its start", {"far": True}, {"s4": False, "so": "rate", "enough": "enough", "b": "only_not_undone", "range": "below"}),
               ("one seed of arm B had not passed before its rate was lowered", {"b_before": 2}, {"b": "some_came"}),
               ("one seed of arm B stops passing after its rate is lowered", {"B": 2}, {"b": "none_came"}),
               ("a seed of arm A passes at 33,400 steps", {"a_at": {100: 1}}, {"range": "not_below"}),
               ("no seed of arm A passes at any reading", {"a_at": "never"}, {"range": "never", "so": "not_all"}))
# the lines of the page that give numbers of the two arms beside the rule, by the words they start with: each has to carry the mark of the round and the terms
K_MRF_LINES = ("A test of why a last layer can be that exact", "What stands beside the rule's outcome", "**Table {mr_pass}.** ", "**Table {mr_extra}.** ")


def k_mrf_so(a, l, u, n):
    """the check's own reading of the brief's item on the qualification: see mr_so"""
    if a < n:
        return "not_all"
    if l == n:
        return "count"
    if l > 0:
        return "mixed"
    return "rate_any_inputs" if u == n else "rate"


def k_mrf_enough(verdicts, passing):
    """see mr_enough_side"""
    if "yes" in verdicts:
        return "enough"
    return "some" if passing else "none"


def k_mrf_b(before, came, went, n):
    """see mr_b_side"""
    if before == n and not went:
        return "only_not_undone"
    return "some_came" if came else "none_came"


def k_mrf_range(highest, first_any):
    """see mr_range_side"""
    if first_any is None:
        return "never"
    return "not_below" if highest >= first_any else "below"


def k_mr_bound(kernel, bias):
    """the committed sentence 'a last layer passes if no sum of a pair of weights nor the sum of the two biases is above 0.00001, beside a largest weight of at least 1.0'"""
    if any(abs(u + v) > 0.00001 for u, v in kernel) or abs(bias[0] + bias[1]) > 0.00001:
        return False
    return max(max(abs(u), abs(v)) for u, v in kernel) >= 1.0


def k_mr_word(passing, seeds):
    """'yes if the arm passes in 3 of 3 seeds, no if in 0 of 3, mixed otherwise'"""
    return {seeds: "yes", 0: "no"}.get(passing, "mixed")


def k_mr_may_print(s1, s2, s3):
    """the check's own reading of the committed item 'The sentence the page may print': a sentence that names steps if S1 is yes, or if S1 is no and S2 is yes; if S3 is yes the sentence on
    the lowered rate in its place, and steps are not named; 'not explained' if S1 and S2 are both no and S3 is not yes; in every other case nothing"""
    names_steps = K_MR_SAY[0] if s1 == "yes" else K_MR_SAY[1] if (s1 == "no" and s2 == "yes") else None
    if s3 == "yes":
        return [K_MR_SAY[2]] if names_steps else []
    if names_steps:
        return [names_steps]
    return [K_MR_SAY[3]] if (s1 == "no" and s2 == "no") else []


def k_mr_spacing(v):
    """the spacing of float32 at a float32 value v that is not zero: two to the power of its exponent, less 23"""
    return 2.0 ** (math.frexp(abs(v))[1] - 24)


def k_mr_layer(kernel, bias):
    """the figures of one last layer, the check's own way: see mr_layer"""
    sums = [abs(u + v) for u, v in kernel]
    top = max(sums)
    i = next(j for j, v in enumerate(sums) if v == top)
    big = max(max(abs(u), abs(v)) for u, v in kernel)
    in32 = [abs(float(np.add(np.float32(u), np.float32(v), dtype=np.float32))) for u, v in list(kernel) + [bias]]
    return {"pair": i, "pair_sum_max_abs": top, "pair_sum_in_spacings": top / k_mr_spacing(max(abs(kernel[i][0]), abs(kernel[i][1]))), "bias_sum_abs": abs(bias[0] + bias[1]),
            "weight_max_abs": big, "passes": k_mr_bound(kernel, bias), "passes_in_float32": bool(max(in32) <= 0.00001 and big >= 1.0)}


def k_mr_beside(R):
    """what stands beside the rule (added after the fourth review, T-26), the check's own way: see mirror_beside. Every 'passes' is the check's own bound on the stored float32 weights"""
    n, every = len(R["settings"]["seeds"]), R["runs"] + R["extra"]["runs"]
    rows = {}
    for r in every:
        rows.setdefault(r["arm"], []).append((r, [k_mr_bound(x["kernel"], x["bias"]) for x in r["readings"]]))
    counts = {arm: [{"epoch": x["epoch"], "steps": x["steps"], "pass": len([1 for _, f in got if f[k]])} for k, x in enumerate(got[0][0]["readings"])] for arm, got in rows.items()}

    def onward(flags):
        """the first place from which every flag holds; None if the last does not"""
        k = None
        for i in range(len(flags) - 1, -1, -1):
            if not flags[i]:
                break
            k = i
        return k

    at = lambda arm, k, keys=("epoch", "steps"): None if k is None else {key: counts[arm][k][key] for key in keys}  # noqa: E731
    by_seed = lambda arm: [{"seed": r["seed"], **(at(arm, onward(f)) or {"epoch": None, "steps": None})} for r, f in rows[arm]]  # noqa: E731
    cA = counts["A"]
    some = [k for k, c in enumerate(cA) if c["pass"]]
    k_any, k_all = (some[0] if some else None), onward([c["pass"] == n for c in cA])
    A = {"pass_last": cA[-1]["pass"], "all_from": None if k_all is None else cA[k_all], "first_any": None if k_any is None else cA[k_any], "last_none": cA[k_any - 1] if k_any else None,
         "partial": [] if k_any is None else cA[k_any:(len(cA) if k_all is None else k_all)], "first_by_seed": by_seed("A")}
    iB = [c["epoch"] for c in counts["B"]].index(R["settings"]["arms"]["B"]["low_after"])
    was, now = [f[iB] for _, f in rows["B"]], [f[-1] for _, f in rows["B"]]
    B = {"low_after": counts["B"][iB], "pass_before": was.count(True), "pass_last": now.count(True), "came": len([1 for w, v in zip(was, now) if v and not w]),
         "went": len([1 for w, v in zip(was, now) if w and not v]), "first_by_seed": by_seed("B")}
    iC = [c["epoch"] for c in counts["C"]].index(R["settings"]["arms"]["C"]["low_after"])
    top = lambda x: max(abs(u + v) for u, v in x["kernel"])  # noqa: E731
    C = {"low_after": counts["C"][iC], "last": counts["C"][-1], "by_seed": [{"seed": r["seed"], "at_switch": top(r["readings"][iC]), "at_end": top(r["readings"][-1])} for r, _ in rows["C"]]}
    C["fell"] = len([1 for x in C["by_seed"] if x["at_end"] < x["at_switch"]])
    units = []
    for r, _ in rows["U"]:
        sums = [[u + v for u, v in x["kernel"]] for x in r["readings"]]
        i = max(range(len(sums[-1])), key=lambda j: (abs(sums[-1][j]), -j))
        act = [x["active_rows"][i] for x in r["readings"]]
        units.append({"seed": r["seed"], "unit": i, "rows_last": act[-1], "no_row_from": at("U", onward([c == 0 for c in act])), "sum_same_from": at("U", onward([v[i] == sums[-1][i] for v in sums]))})
    pu = [r for r in R["pilot"] if r["loss"] == "binary_crossentropy" and r["inputs"] == "unscaled"][0]
    mid, end = pu["readings"][-2:]
    return {"seeds": n, "counts": counts, "A": A, "B": B, "C": C, "L": {"pass": counts["L"][-1]["pass"], "last": counts["L"][-1], "rate": rows["L"][0][0]["readings"][-1]["rate"]},
            "U": {"pass": counts["U"][-1]["pass"], "last": counts["U"][-1], "by_seed": units},
            "pilot_unscaled": {"epochs": [mid["epoch"], end["epoch"]],
                               "units": [{"unit": k, "rows": [mid["active_rows"][k], c], "pair_sums": [sum(mid["kernel"][k]), sum(end["kernel"][k])]}
                                         for k, c in enumerate(end["active_rows"]) if c < 0.01 * R["data"]["kept_rows"]]}}


def k_mr_brief_pilot(lines):
    """the figures that the commit's brief gives for the pilot made before the commit, read the check's own way from the items that git shows (see mr_brief_pilot). None if they do not read so"""
    its = [x for x in lines or [] if x.startswith("Pilot (seed ")]
    try:
        t, = its
        low, high = t.split("with scaled inputs all four stay active on ")[1].split(" of rows")[0].split(" to ")
        at, moved = t.split("under the matching loss it stays at ")[1].rstrip(".").rstrip(")").split(" (moved by ")
        return {"seed": int(t[len("Pilot (seed "):].split(",")[0]), "active_percent": [int(low.rstrip("%")), int(high.rstrip("%"))], "stays_at": float(at), "moved": float(moved)}
    except (IndexError, ValueError):
        return None


def k_mr_rule(R, sm, may_print=None):
    """what the rule makes of a record, the check's own way: see mirror_rule. Every sum is formed again from the stored float32 weights; nothing is taken from the sums that the record stores.
    may_print: the check's own function for the sentence, where a line takes it from the place that a broken copy can change (k_mr_may_print otherwise)"""
    kept = R["data"]["kept_rows"]

    def one(r):
        rd = r["readings"]
        start = [u + v for u, v in rd[0]["kernel"]]
        far = 0.0
        for x in rd:
            for (u, v), s0 in zip(x["kernel"], start):
                far = max(far, abs((u + v) - s0))
        L = k_mr_layer(rd[-1]["kernel"], rd[-1]["bias"])
        return {"arm": r["arm"], "seed": r["seed"], "loss": r["loss"], "inputs": r["inputs"],
                "series": [{"epoch": x["epoch"], "steps": x["steps"], "rate": x["rate"], "pair_sum_max_abs": max(abs(u + v) for u, v in x["kernel"]), "active_rows": x["active_rows"]} for x in rd],
                "last": {"epoch": rd[-1]["epoch"], "steps": rd[-1]["steps"], "rate": rd[-1]["rate"], **L, "active_share_of_that_pair": rd[-1]["active_rows"][L["pair"]] / kept},
                "pair_sum_furthest_from_start": far}

    runs, pilot, arms = [one(r) for r in R["runs"]], [one(r) for r in R["pilot"]], {}
    for r in runs:
        c = arms.setdefault(r["arm"], {"seeds": 0, "pass": 0, "pass_in_float32": 0})
        c["seeds"], c["pass"], c["pass_in_float32"] = c["seeds"] + 1, c["pass"] + int(r["last"]["passes"]), c["pass_in_float32"] + int(r["last"]["passes_in_float32"])
    rule = {n: {"arm": arm, "pass": arms[arm]["pass"], "seeds": arms[arm]["seeds"], "verdict": k_mr_word(arms[arm]["pass"], arms[arm]["seeds"])} for n, arm in (("S1", "A"), ("S2", "B"), ("S3", "C"))}
    far = max(r["pair_sum_furthest_from_start"] for r in runs if r["arm"] == "M")
    rule["S4"] = {"arm": "M", "pass": arms["M"]["pass"], "seeds": arms["M"]["seeds"], "furthest_from_start": far, "bound": 0.001, "holds": bool(arms["M"]["pass"] == 0 and far <= 0.001)}
    pu, ps, pm = (next(r for r in pilot if (r["loss"], r["inputs"]) == k) for k in (("binary_crossentropy", "unscaled"), ("binary_crossentropy", "scaled"), ("categorical_crossentropy", "scaled")))
    share = lambda r: sorted(c / kept for x in r["series"] for c in x["active_rows"])  # noqa: E731
    summary = {"unscaled": {"units": len(pu["series"][0]["active_rows"]), "active_rows_at_the_end": pu["series"][-1]["active_rows"],
                            "rarely_active": {str(x["epoch"]): len([c for c in x["active_rows"] if c < 0.01 * kept]) for x in pu["series"]}},
               "scaled": {"active_share": [share(ps)[0], share(ps)[-1]], "pair_sum_max_abs": [ps["series"][0]["pair_sum_max_abs"], ps["series"][-1]["pair_sum_max_abs"]], "steps": ps["series"][-1]["steps"]},
               "matching": {"active_share": [share(pm)[0], share(pm)[-1]], "pair_sum_max_abs": [pm["series"][0]["pair_sum_max_abs"], pm["series"][-1]["pair_sum_max_abs"]],
                            "furthest_from_start": pm["pair_sum_furthest_from_start"]}}
    stored = None
    if sm and sm.get("kernel"):
        stored = {"kernel": sm["kernel"], "bias": sm["bias"], **k_mr_layer(sm["kernel"], sm["bias"])}
        stored["fresh_that_pass_at_or_below_it"] = len([r for r in runs if r["last"]["passes"] and r["last"]["pair_sum_max_abs"] <= stored["pair_sum_max_abs"]])
    return {"runs": runs, "pilot": pilot, "pilot_summary": summary, "arms": arms, "rule": rule, "sentence": (may_print or k_mr_may_print)(*(rule[n]["verdict"] for n in ("S1", "S2", "S3"))),
            "stored_model": stored, "extra": [one(r) for r in R["extra"]["runs"]], "beside": k_mr_beside(R)}


def k_mr_committed(top=None):
    """the brief as git shows it at the commit of the rule: its lines that start with a dash, without the dash. None if git does not show it"""
    top = top or subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
    r = subprocess.run(["git", "show", f"{MR_COMMIT}:{BRIEF}"], capture_output=True, text=True, cwd=top or HERE)
    return [ln[2:].rstrip() for ln in r.stdout.split("\n") if ln.startswith("- ")] if r.returncode == 0 else None


def k_mirror(a, sm):
    """the check's own side of calibration.json's key mirror: the record as it stands in the output folder, what the rule makes of it by the check's own code, and the rule's items
    as the check reads them from the commit. None without the record. Where the file cannot be read as a record of the test, {"unreadable": why}: the check then goes on
    without it, and its lines on the record's form and on calibration.json's copy fail and say why"""
    path = os.path.join(a.out, MR_FILE)
    if not os.path.isfile(path):
        return None
    lines = k_mr_committed() or []
    try:
        R = json.load(open(path))
        made = k_mr_rule(R, sm)
    except (ValueError, KeyError, TypeError, IndexError, AttributeError) as e:
        return {"unreadable": f"{type(e).__name__}: {str(e)[:120]}"}
    return {"record": R, **made, "committed": {"commit": MR_COMMIT, "items": [next((x for x in lines if x.startswith(q)), None) for q in MR_QUOTES], "pilot": k_mr_brief_pilot(lines)}}


def k_mr_added(top, path):
    """the commits that added the record (path: its place in the repository at top), by git log --full-history --diff-filter=A, oldest last; whether the commit of the rule is an
    ancestor of each of them (git merge-base --is-ancestor), and of HEAD. None where git does not run; 'added' is empty where the file is in no commit of the repository
    (an output folder outside the repository among these cases)"""
    if not top:
        return None
    log = subprocess.run(["git", "log", "--full-history", "--diff-filter=A", "--format=%H", "--", path], capture_output=True, text=True, cwd=top) if not path.startswith("..") else None
    if log is not None and log.returncode != 0:
        return None
    before = lambda c: subprocess.run(["git", "merge-base", "--is-ancestor", MR_COMMIT, c], capture_output=True, cwd=top).returncode == 0  # noqa: E731
    added = log.stdout.split() if log is not None else []
    return {"added": added, "rule_before_it": all(before(c) for c in added) if added else None, "rule_before_head": before("HEAD")}


def k_mr_path(a, top):
    """the record's place in the repository at top"""
    return os.path.relpath(os.path.realpath(os.path.join(a.out, MR_FILE)), os.path.realpath(top)) if top else ".."


def k_mr_added_elsewhere(a, top):
    """a real git state for a broken copy: the repository at top is cloned into a temporary folder (the committed state; no remote), there a branch is started at the parent of the commit
    of the rule, the record is added on it by a commit, and the branch is merged into the branch that was checked out. git is then asked what k_mr_added asks, and the folder is removed"""
    import shutil
    path, tmp = k_mr_path(a, top), tempfile.mkdtemp(prefix="calibration_git_")
    try:
        git = lambda *a_: subprocess.run(["git", "-C", tmp, "-c", "user.name=check", "-c", "user.email=check@example.invalid", *a_], capture_output=True, text=True, check=True)  # noqa: E731
        subprocess.run(["git", "clone", "-q", top, tmp], capture_output=True, text=True, check=True)
        git("remote", "remove", "origin")
        git("checkout", "-q", "-b", "calibration_side", MR_COMMIT + "~1")
        os.makedirs(os.path.dirname(os.path.join(tmp, path)), exist_ok=True)
        shutil.copyfile(os.path.join(a.out, MR_FILE), os.path.join(tmp, path))
        git("add", "-f", path)
        git("commit", "-q", "-m", "a broken copy of the check: never pushed, removed with its folder")
        git("checkout", "-q", "-")
        git("merge", "-q", "--no-edit", "-X", "ours", "calibration_side")
        return k_mr_added(tmp, path)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def k_mr_data(a, plan=None):
    """the rows of the mirror-image test made again from the group's arrays, with this interpreter: the sha256 of the eight files, the counts, the kept rows, the inputs (scaled, and as they
    are) and the labels, as the record stores them; and the two sets of inputs themselves (the float32 values, held as float64). None if one of the arrays is not in the folder of --ci-dir"""
    plan = plan or MR_PLAN
    names = [f"{s_}_CI_{k}.npy" for s_ in plan["sources"] for k in ("X", "y")]
    paths = [os.path.join(a.ci_dir, n) for n in names]
    if not all(os.path.isfile(x) for x in paths):
        return None
    digest = lambda b: hashlib.sha256(b).hexdigest()  # noqa: E731
    files = {n: digest(open(x, "rb").read()) for n, x in zip(names, paths)}
    inputs_, labels = np.concatenate([np.load(x) for x in paths[0::2]]), np.concatenate([np.load(x) for x in paths[1::2]])   # numpy's default: no pickled object is read
    water, empty = np.flatnonzero(labels[:, 0] == 1), np.flatnonzero(labels[:, 0] == 0)
    drawn = np.random.default_rng(plan["keep_seed"]).choice(empty, int(round(len(water) / plan["ratio"])), replace=False)
    keep = np.sort(np.concatenate([water, drawn]))
    kept = inputs_[keep].astype(np.float64)
    mean, spread = kept.mean(axis=0), kept.std(axis=0)
    flat = spread < plan["no_spread_below"]
    scaled, as_is, y = ((kept - mean) / np.where(flat, 1.0, spread)).astype("<f4"), kept.astype("<f4"), labels[keep].astype("<f4")
    data = {"files": files, "rows": int(len(inputs_)), "inputs": int(inputs_.shape[1]), "water_rows": int(len(water)), "empty_rows": int(len(empty)), "empty_rows_kept": int(len(drawn)),
            "kept_rows": int(len(keep)), "steps_per_epoch": int(math.ceil(len(keep) / plan["batch"])),
            "labels_one_of_two": bool(np.isin(labels, (0, 1)).all() and (labels.sum(axis=1) == 1).all()), "columns_without_spread": np.flatnonzero(flat).tolist(),
            "keep_sha256": digest(keep.astype("<i8").tobytes()), "x_scaled_sha256": digest(scaled.tobytes()), "x_unscaled_sha256": digest(as_is.tobytes()), "y_sha256": digest(y.tobytes())}
    return {"numpy": np.__version__, "data": data, "x": {"scaled": scaled.astype(np.float64), "unscaled": as_is.astype(np.float64)}}


def k_mr_active(x, R):
    """from the first layer that the record stores for the end of each run, on how many of the rows x (as k_mr_data made them again) each hidden unit is active: counted in float64, with the
    number of rows that lie nearer to zero than the rounding of a float32 sum of these products can reach"""
    out = []
    for r in R["runs"] + R["pilot"] + R["extra"]["runs"]:
        xs = x[r["inputs"]]
        w, b = np.asarray(r["first_layer_at_the_end"]["kernel"], dtype=np.float64), np.asarray(r["first_layer_at_the_end"]["bias"], dtype=np.float64)
        h = xs @ w + b
        reach = 2.0 ** -23 * (xs.shape[1] + 1) * (np.abs(xs) @ np.abs(w) + np.abs(b))   # twice the bound on the rounding of a float32 sum of 70 products and a bias
        out.append({"rows": (h > 0).sum(axis=0).tolist(), "too_close": (np.abs(h) <= reach).sum(axis=0).tolist()})
    return out


def k_mr_again(a):
    """calibration_keras2.py --mirror run again by the interpreter of --keras2-python into a temporary folder: the short version (the arm with few steps and the pilot whole, every other
    run to epoch 30), or with --mirror-full all of it. The record it writes, or {"failed": why}. None without --keras2-python"""
    if not a.keras2_python:
        return None
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, MR_FILE)
        r = subprocess.run([a.keras2_python, "-I", os.path.join(HERE, K2_SCRIPT), "--mirror", "full" if a.mirror_full else "short", "--ci-dir", a.ci_dir, "--mirror-out", path], capture_output=True, text=True)
        if r.returncode != 0 or not os.path.isfile(path):
            return {"failed": (r.stderr or r.stdout).strip().split("\n")[-1][:300]}
        return json.load(open(path))


def k_mr_again_faults(R, A):
    """the stored record R against a run trained again, A: (what differs, {"n": the values compared, "differ": how many differ, "readings": the readings compared, "kind": A's kind}).
    Every value that A covers has to be equal, to the last digit. The full version covers all of R. The short version covers the versions, the settings, the data, the pilot, every run
    that it trains whole, and of every other run the readings up to its last epoch (the first layer at the end of such a run is that of another epoch and is left out)"""
    bad, st = [], {"n": 0, "differ": 0, "readings": 0, "kind": A.get("kind")}

    def walk(x, y, path):
        if isinstance(x, dict) and isinstance(y, dict):
            for k in sorted(set(x) | set(y)):
                walk(x[k], y[k], f"{path}/{k}") if k in x and k in y else bad.append(f"{path}/{k}: only in one of the two")
        elif isinstance(x, list) and isinstance(y, list):
            bad.extend([f"{path}: {len(x)} against {len(y)} entries"] if len(x) != len(y) else [])
            for k, (u, v) in enumerate(zip(x, y)):
                walk(u, v, f"{path}/{k}")
        else:
            st["n"] += 1
            if x != y or type(x) is not type(y):
                st["differ"] += 1
                bad.append(f"{path}: {x!r} against {y!r}")

    if tuple(A) != K_MR_KEYS or A["kind"] not in ("short", "full") or len(A["runs"]) != len(R["runs"]) or len(A["extra"]["runs"]) != len(R["extra"]["runs"]):
        return [f"the run trained again holds {list(A)[:9]}, kind {A.get('kind')!r}"], st
    for k in ("form", "versions", "wanted", "settings", "data", "pilot"):
        walk(R[k], A[k], k)
    walk(R["extra"]["settings"], A["extra"]["settings"], "extra/settings")
    st["readings"] += sum(len(r["readings"]) for r in A["pilot"])
    for r, q in list(zip(R["runs"], A["runs"])) + list(zip(R["extra"]["runs"], A["extra"]["runs"])):
        tag = f"runs/{q['arm']} {q['seed']}"
        if q["epochs"] == r["epochs"]:
            walk(r, q, tag)
            st["readings"] += len(q["readings"])
            continue
        if A["kind"] == "full" or [q[k] for k in ("arm", "seed", "loss", "inputs", "low_after")] != [r[k] for k in ("arm", "seed", "loss", "inputs", "low_after")]:
            bad.append(f"{tag}: not the run of the record")
            continue
        mine = {x["epoch"]: x for x in r["readings"]}
        for x in q["readings"]:
            st["readings"] += 1
            walk(mine.get(x["epoch"]), x, f"{tag}/epoch {x['epoch']}")
    return bad, st


def k_mr_form(R, sm):
    """the record's form against the plan typed in this script: its parts, the version that wrote it, its settings and counts, the runs in the plan's order, and at every reading the
    optimizer's step count (the epoch times the steps of an epoch), its rate (the plan's rate at that epoch, as the float32 that the optimizer holds), a loss from the first epoch on,
    weights that are float32 values, and shares that are the stored row counts over the rows. Returns (faults, how many readings)"""
    bad, plan, C, n = [], json.loads(json.dumps(MR_PLAN)), MR_COUNTS, 0
    if tuple(R) != K_MR_KEYS or R["form"] != 1 or R["kind"] != "full":
        return [f"its parts are {list(R)[:9]}, its kind {R.get('kind')!r}: not the full record"], n
    v, D_ = R["versions"]["keras"], R["data"]
    bad += [] if v == R["wanted"]["keras"] == K_MR_KERAS else [f"written by Keras {v}; wanted {R['wanted']}"]
    bad += [] if not sm or sm["keras_version"] == v else [f"the stored model's file records Keras {sm['keras_version']}, the record was written by {v}"]
    bad += [] if R["settings"] == plan else ["its settings are not the plan typed in this script"]
    extra = json.loads(json.dumps(MR_EXTRA))   # added after the fourth review (T-26): the two arms beside the plan, as this script types them and as the brief of that round describes them
    bad += [] if list(R["extra"]) == ["settings", "runs"] and R["extra"]["settings"] == extra else ["its two arms beside the plan are not those typed in this script"]
    bad += [] if ([(arm, A["loss"], A["inputs"], A["epochs"], A["low_after"]) for arm, A in extra.items()] == [tuple(x) for x in K_MR_EXTRA_ARMS]
                  and all(A["readings"] == plan["arms"]["A"]["readings"] for A in extra.values())) else ["the two arms beside the plan, as this script types them, are not those of the brief"]
    bad += [] if all(D_.get(k) == c for k, c in C.items()) else [f"its counts are {[D_.get(k) for k in C]}"]
    hexd = lambda x: isinstance(x, str) and re.fullmatch(r"[0-9a-f]{64}", x) is not None  # noqa: E731
    bad += [] if (list(D_["files"]) == [f"{s_}_CI_{k}.npy" for s_ in plan["sources"] for k in ("X", "y")] and all(hexd(x) for x in D_["files"].values())
                  and all(hexd(D_[k]) for k in ("keep_sha256", "x_scaled_sha256", "x_unscaled_sha256", "y_sha256"))) else ["its checksums are not those of the eight files in their order and of the four arrays"]
    bad += [] if (D_["labels_one_of_two"] is True and C["water_rows"] + C["empty_rows"] == C["rows"] and C["water_rows"] + C["empty_rows_kept"] == C["kept_rows"]
                  and C["empty_rows_kept"] == int(round(C["water_rows"] / plan["ratio"])) and C["steps_per_epoch"] == -(-C["kept_rows"] // plan["batch"])) else ["its counts do not add up"]
    want = [(arm, s_, A["loss"], "scaled", A["epochs"], A["low_after"], A["readings"]) for arm, A in plan["arms"].items() for s_ in plan["seeds"]]
    want_p = [("pilot", plan["pilot"]["seed"], loss, how, plan["pilot"]["epochs"], None, plan["pilot"]["readings"]) for loss, how in plan["pilot"]["runs"]]
    want_x = [(arm, s_, A["loss"], A["inputs"], A["epochs"], A["low_after"], A["readings"]) for arm, A in extra.items() for s_ in plan["seeds"]]
    f32 = lambda x: float(np.float32(x))  # noqa: E731
    is32 = lambda x: isinstance(x, float) and f32(x) == x  # noqa: E731
    for got, wanted, what in ((R["runs"], want, "runs"), (R["pilot"], want_p, "runs of the pilot"), (R["extra"]["runs"], want_x, "runs of the two arms beside the plan")):
        if any(tuple(r) != K_MR_RUN for r in got) or [(r["arm"], r["seed"], r["loss"], r["inputs"], r["epochs"], r["low_after"], [x.get("epoch") for x in r["readings"]]) for r in got] != wanted:
            bad.append(f"the {what} are not those of the plan, in its order and with its readings")
            continue
        for r in got:
            tag = f"{r['arm']} {r['seed']} {r['loss']} {r['inputs']}"
            for x in r["readings"]:
                n, e = n + 1, x["epoch"]
                rate = plan["rate"] if r["low_after"] is None or e <= r["low_after"] else plan["rate_low"]
                ok = (tuple(x) == K_MR_READING and x["steps"] == e * C["steps_per_epoch"] and x["rate"] == f32(rate) and (isinstance(x["loss"], float) and x["loss"] > 0 if e else x["loss"] is None)
                      and len(x["kernel"]) == plan["hidden"] and all(len(w) == 2 and all(is32(c) for c in w) for w in x["kernel"]) and len(x["bias"]) == 2 and all(is32(c) for c in x["bias"])
                      and len(x["active_rows"]) == plan["hidden"] and all(isinstance(c, int) and 0 <= c <= C["kept_rows"] for c in x["active_rows"])
                      and x["active_share"] == [c / C["kept_rows"] for c in x["active_rows"]])
                bad += [] if ok else [f"{tag}, epoch {e}: step count {x.get('steps')}, rate {x.get('rate')}, or its weights, loss or shares"]
            F = r["first_layer_at_the_end"]
            bad += [] if (len(F["kernel"]) == plan["inputs"] and all(len(w) == plan["hidden"] and all(is32(c) for c in w) for w in F["kernel"]) and len(F["bias"]) == plan["hidden"]
                          and all(is32(c) for c in F["bias"])) else [f"{tag}: its first layer is not {plan['inputs']} by {plan['hidden']} float32 values and {plan['hidden']} biases"]
    return bad, n


def k_mr_sums(R):
    """every sum that the record stores beside the weights, formed again from the stored float32 weights in plain floats: the four pair sums, the sum of the two biases, the largest weight,
    and each pair sum in float32 spacings of its larger weight; and, at every reading, the check's own bound beside the test of the stored model's last layer (c_model). (faults, values)"""
    bad, n = [], 0
    rest = {"layers": [{"class": "Dense", "units": 2, "activation": "softmax"}], "loss": "binary_crossentropy"}   # what c_model asks of a stored model beside its two columns
    for r in R["runs"] + R["pilot"] + R["extra"]["runs"]:
        for x in r["readings"]:
            k, b = x["kernel"], x["bias"]
            sums = [u + v for u, v in k]
            mine = {"pair_sums": sums, "bias_sum": b[0] + b[1], "largest_weight": max(max(abs(u), abs(v)) for u, v in k),
                    "pair_sums_in_spacings": [abs(t) / k_mr_spacing(max(abs(u), abs(v))) for t, (u, v) in zip(sums, k)]}
            n += sum(len(v) if isinstance(v, list) else 1 for v in mine.values())
            bad += [f"{r['arm']} {r['seed']} {r['inputs']}, epoch {x['epoch']}: {key} is {x[key]!r}, from the weights {v!r}" for key, v in mine.items() if x[key] != v]
            bad += [] if k_mr_bound(k, b) == (not c_model({**rest, "kernel": k, "bias": b})) else [f"{r['arm']} {r['seed']}, epoch {x['epoch']}: the check's bound and c_model disagree"]
    return bad, n


def k_mr_equal(R):
    """what has to be equal by construction, reading for reading and value for value: with the same seed, arm B is arm A up to the epoch at which its rate is lowered, arm C is arm A up to
    the last reading that both have before its rate is lowered, and arm M starts where arm A starts; the three runs of the pilot start from one last layer. Added after the fourth
    review (T-26): arm L starts where arm A starts (the whole first reading), and arm U from arm A's last layer (its inputs are others, so the rows on which its units are active are
    not arm A's). (faults, {arm: readings})"""
    plan, bad, n = MR_PLAN, [], {"B": 0, "C": 0, "M": 0, "L": 0, "U": 0}
    by = {(r["arm"], r["seed"]): {x["epoch"]: x for x in r["readings"]} for r in R["runs"] + R["extra"]["runs"]}
    for s_ in plan["seeds"]:
        for arm in ("B", "C"):
            for e in [e for e in plan["arms"][arm]["readings"] if e <= plan["arms"][arm]["low_after"] and e in plan["arms"]["A"]["readings"]]:
                n[arm] += 1
                bad += [] if by[(arm, s_)].get(e) is not None and by[(arm, s_)].get(e) == by[("A", s_)].get(e) else [f"arm {arm}, seed {s_}, epoch {e}: not arm A's reading"]
        n["M"] += 1
        bad += [] if by[("M", s_)][0] == by[("A", s_)][0] else [f"arm M, seed {s_}: its start is not arm A's"]
        n["L"], n["U"] = n["L"] + 1, n["U"] + 1
        bad += [] if by[("L", s_)][0] == by[("A", s_)][0] else [f"arm L, seed {s_}: its start is not arm A's"]
        bad += [] if all(by[("U", s_)][0][k] == by[("A", s_)][0][k] for k in ("kernel", "bias", "pair_sums", "bias_sum", "largest_weight", "steps", "rate")) else [f"arm U, seed {s_}: its last layer at the start is not arm A's"]
    starts = [(r["readings"][0]["kernel"], r["readings"][0]["bias"]) for r in R["pilot"]]
    bad += [] if all(x == starts[0] for x in starts) else ["the runs of the pilot do not start from one last layer"]
    return bad, n


def k_mr_made(R, passing):
    """a made-up record for an outcome: the record with the last reading of each run of arms A, B and C given a made-up last layer, an exact mirror image in as many seeds of the arm
    as `passing` says and a layer with one pair sum of 0.5 in the others"""
    Q = copy.deepcopy(R)
    good, poor = (K_MR_LAYERS[0][1], K_MR_LAYERS[0][2]), ([[1.5, -1.0]] + K_MR_LAYERS[0][1][1:], K_MR_LAYERS[0][2])
    for arm, n in zip(("A", "B", "C"), passing):
        for k, r in enumerate([r for r in Q["runs"] if r["arm"] == arm]):
            r["readings"][-1]["kernel"], r["readings"][-1]["bias"] = copy.deepcopy(good if k < n else poor)
    return Q


def k_mr_cases(fns, R, sm):
    """the made-up cases, each typed from a sentence of the committed brief, given to the functions of the rule that run uses (fns) and to the check's own: a last layer for each clause of
    the bound; the three words for a count; the two clauses of S4; each outcome that the item on the sentence names, and every combination of three verdicts for the two readings of
    that item against each other; and a made-up record for each named outcome through the function that makes the counts. Returns (faults, how many cases)"""
    bad, n = [], 0
    for what, k, b, want in K_MR_LAYERS:
        n += 1
        bad += [] if fns["passes"](k, b) is want and k_mr_bound(k, b) is want else [f"the bound on {what}: run's function says {fns['passes'](k, b)}, the check's {k_mr_bound(k, b)}, the brief {want}"]
    for c, of, want in K_MR_VERDICTS:
        n += 1
        bad += [] if fns["verdict"](c, of) == want == k_mr_word(c, of) else [f"{c} of {of} seeds: run's function says {fns['verdict'](c, of)!r}, the brief {want!r}"]
    for c, far, want in K_MR_S4:
        n += 1
        bad += [] if fns["s4"](c, far) is want else [f"S4 with {c} of 3 seeds passing and a pair sum {far} from its start: run's function says {fns['s4'](c, far)}, the brief {want}"]
    said, own_ = (lambda v: [MR_SENTENCES[k] for k in fns["sentence"](*v)]), fns["own_sentence"]  # noqa: E731  the check's own function, from the place that a broken copy can change
    for what, _, v, want in K_MR_OUTCOMES:
        n += 1
        bad += [] if said(v) == want == own_(*v) else [f"{what}: run's function allows {said(v)}, the check's {own_(*v)}, the brief {want}"]
    for v in [(x, y, z) for x in MR_WORDS for y in MR_WORDS for z in MR_WORDS]:
        n += 1
        bad += [] if said(v) == own_(*v) else [f"S1 {v[0]}, S2 {v[1]}, S3 {v[2]}: run's function allows {said(v)}, the check's {own_(*v)}"]
        bad += [] if v[2] != "yes" or not set(said(v)) & set(K_MR_SAY[:2]) else [f"S1 {v[0]}, S2 {v[1]}, S3 yes: steps are named as the reason"]
    for what, passing, v, want in K_MR_OUTCOMES:
        n += 1
        Q = k_mr_made(R, passing)
        got, mine = json.loads(json.dumps(fns["rule"](Q, sm))), json.loads(json.dumps(k_mr_rule(Q, sm, own_)))
        ok = (tuple(got["arms"][a_]["pass"] for a_ in ("A", "B", "C")) == passing and tuple(got["rule"][s_]["verdict"] for s_ in ("S1", "S2", "S3")) == v and got["sentence"] == want and got == mine)
        bad += [] if ok else [f"a made-up record in which {what}: run's function counts {[got['arms'][a_]['pass'] for a_ in ('A', 'B', 'C')]} and allows {got['sentence']}; the brief {want}"]
    # 'no pair sum is further than 0.001 from its start at any reading': a made-up record in which one pair sum of the arm of the matching loss is 0.002 from its start at a middle reading only
    n, Q = n + 1, copy.deepcopy(R)
    x = next(r for r in Q["runs"] if r["arm"] == "M")["readings"][len(K_MR_READING) // 2]
    x["kernel"][0][0] = float(np.float32(x["kernel"][0][0] + 0.002))
    got, mine = json.loads(json.dumps(fns["rule"](Q, sm))), json.loads(json.dumps(k_mr_rule(Q, sm, own_)))
    bad += [] if got["rule"]["S4"]["holds"] is False and got == mine else ["a made-up record in which one pair sum of arm M is 0.002 from its start at a middle reading only: run's function says that S4 "
                                                                         f"{MR_HOLDS[0] if got['rule']['S4']['holds'] else MR_HOLDS[1]}; the brief: it does not hold"]
    return bad, n


def k_mr_places(page_fn, K, text, own_sentence=None):
    """the places of the page that speak of why the stored last layer is so exact (K_MR_PLACES), on the page as it is and on the page laid out for a made-up record of each outcome
    (K_MR_OUTCOMES): each place holds, between quotation marks, the sentence that the committed rule allows for the outcome, or says that the rule names no reason; none of the rule's
    other sentences stands anywhere outside the quoted rule; none of the wordings from before the test is left in these places; and the places of K_MR_ENOUGH say that the test shows what
    is enough, not how the stored model was trained. Added after the fourth review (T-26): by the counts of each page (k_mrf_enough) the item below the lead, the paragraph on what the
    test shows and the limit hold the wording of their side and of no other: that it shows what is enough; that no fresh network passes and it does not show what is enough; or that it
    shows what was enough in those runs. Returns (faults, how many pages, how many places on each)"""
    MRk, sm, bad = K["mirror"], K["group"]["stored_model"], []
    sm_own = MRk.get("stored_model")   # the copy of the stored model's last layer that this part holds
    places = [(what, starts) for what, starts, needs_model in K_MR_PLACES if sm or not needs_model]
    pages = [("the page as it is", page_lines_of(text), MRk["sentence"])]
    for what, passing, _, allowed in K_MR_OUTCOMES:
        Q = k_mr_made(MRk["record"], passing)
        made = json.loads(json.dumps({**K, "mirror": {"record": Q, **k_mr_rule(Q, sm_own, own_sentence), "committed": MRk["committed"]}}))
        pages.append((f"the page laid out for a made-up record in which {what}", ["".join(show(x) for x in parts) for _, parts in page_fn(made)], allowed, made["mirror"]))
    pages[0] += (MRk,)
    for name, lines, allowed, M_ in pages:
        body = [ln for ln in lines if not ln.startswith(">")]
        for what, starts in places:
            ln = next((x for x in body if x.startswith(starts)), None)
            if ln is None:
                bad.append(f"{name}: {what} is not there")
                continue
            bad += [f"{name}: {what} does not hold '{x}'" for x in allowed if f"'{x}'" not in ln] + ([] if allowed or K_MR_NONE in ln else [f"{name}: {what} does not say that the rule names no reason"])
            bad += [f"{name}: {what} still says '{old}'" for old in K_MR_OLD if old in ln]
        bad += [f"{name}: '{x}' stands on it, which the rule does not allow for this outcome" for x in K_MR_SAY if x not in allowed and any(f"'{x}'" in ln for ln in body)]
        for start, needs_model, words in K_MR_ENOUGH:
            ln = next((x for x in body if x.startswith(start)), None) if sm or not needs_model else ""
            bad += [] if ln == "" or (ln is not None and all(w in ln for w in words)) else [f"{name}: the line that starts '{start[:40]}' does not hold all of {list(words)}"]
        side = k_mrf_enough([M_["rule"][s_]["verdict"] for s_ in ("S1", "S2", "S3")], sum(M_["arms"][a_]["pass"] for a_ in ("A", "B", "C")))
        for start, needs_model, _ in K_MR_ENOUGH[:3]:
            ln = next((x for x in body if x.startswith(start)), None) if sm or not needs_model else ""
            if ln:
                bad += [] if K_MRF_SAY["enough"][side] in ln and (K_MRF_NONE_FIRST in ln) == (side == "none") else [f"{name}: the line that starts '{start[:40]}' does not say what the test shows where {side} is the case"]
                bad += [f"{name}: the line that starts '{start[:40]}' says '{w}', which is the wording of another outcome" for k_, w in K_MRF_SAY["enough"].items()
                        if k_ != side and w in ln.replace(K_MRF_SAY["enough"]["none"], "")]
                bad += [] if (K_MRF_WORDED in ln) == (side != "enough") else [f"{name}: the line that starts '{start[:40]}': the wording of an outcome other than 'enough' has to carry "
                                                                              f"'{K_MRF_WORDED}', and that of 'enough' may not"]
    return bad, len(pages), len(places)


def k_mrf_made(R, far=False, a_at=None, **counts):
    """a made-up record for a side of what stands beside the rule (added after the fourth review, T-26). It takes the form of the record R and none of its outcome: the last reading
    of every run of arms A, B, C, L and U is given a made-up last layer, an exact mirror image in as many seeds as the typed base says (K_MRF_BASE) or the entry (counts), and a
    layer with one pair sum of 0.5 in the others; so are arm B's last reading before its rate is lowered (b_before) and every earlier reading of arm A after its start (K_MRF_BASE_A).
    far: one pair sum of arm M 0.002 from its start at its last reading. a_at: {epoch: how many seeds of arm A pass at that reading}, or "never" for an arm A that passes at no
    reading in no seed"""
    Q = copy.deepcopy(R)
    good, poor = (K_MR_LAYERS[0][1], K_MR_LAYERS[0][2]), ([[1.5, -1.0]] + K_MR_LAYERS[0][1][1:], K_MR_LAYERS[0][2])
    of = lambda arm: [r for r in Q["runs"] + Q["extra"]["runs"] if r["arm"] == arm]  # noqa: E731
    assert not set(counts) - set(K_MRF_BASE), counts
    counts = {**K_MRF_BASE, **counts}
    b_before = counts.pop("b_before")

    def put(x, ok):
        x["kernel"], x["bias"] = copy.deepcopy(good if ok else poor)

    for k, r in enumerate(of("A")):
        for x in r["readings"][1:-1]:
            put(x, x["epoch"] > K_MRF_BASE_A[0] or (x["epoch"] == K_MRF_BASE_A[0] and k < K_MRF_BASE_A[1]))
    for arm, n in counts.items():
        for k, r in enumerate(of(arm)):
            put(r["readings"][-1], k < n)
    if far:
        x = of("M")[0]["readings"][-1]
        x["kernel"][0][0] = float(np.float32(x["kernel"][0][0] + 0.002))
    for k, r in enumerate(of("B")):
        put(next(x for x in r["readings"] if x["epoch"] == Q["settings"]["arms"]["B"]["low_after"]), k < b_before)
    for k, r in enumerate(of("A") if a_at else []):
        for x in r["readings"]:
            if a_at == "never" or x["epoch"] in a_at:
                put(x, a_at != "never" and k < a_at[x["epoch"]])
    return Q


def k_mrf_cases(fns):
    """the made-up cases for the wordings that have sides (added after the fourth review, T-26), each typed from the brief of that round: given to the functions by which the page words
    them (fns) and to the check's own, which have to give what the brief says; then every combination of small counts, in which the two have to agree; and the numbers that have
    to be rounded up. Returns (faults, how many typed cases, how many combinations)"""
    bad, n, m = [], 0, 0
    three = range(4)
    sets = (("so", k_mrf_so, [(c[0], c[1]) for c in K_MRF_SO], [(a, l, u, 3) for a in three for l in three for u in three], "what the last readings of arms A, L and U allow"),
            ("enough", k_mrf_enough, [((c[0], c[1]), c[2]) for c in K_MRF_ENOUGH], [((x, y, z), c) for x in MR_WORDS for y in MR_WORDS for z in MR_WORDS for c in (0, 1, 9)], "what the test shows"),
            ("b_side", k_mrf_b, [(c[0], c[1]) for c in K_MRF_B], [(b, c, w, 3) for b in three for c in range(4 - b) for w in range(b + 1)], "what S2 shows of steps at the lowered rate"),
            ("range", k_mrf_range, [(c[0], c[1]) for c in K_MRF_RANGE], [(h, f) for h in (10, 20) for f in (None, 10, 20, 30)], "this project's step counts against arm A's first passing reading"))
    for key, own, cases, combos, what in sets:
        for args, want in cases:
            n += 1
            bad += [] if fns[key](*args) == want == own(*args) else [f"{what}, for {args}: the page's function says {fns[key](*args)!r}, the check's {own(*args)!r}, the brief {want!r}"]
        for args in combos:
            m += 1
            bad += [] if fns[key](*args) == own(*args) else [f"{what}, for {args}: the page's function says {fns[key](*args)!r}, the check's {own(*args)!r}"]
    for x, d, want in K_MRF_UP:
        n += 1
        got = fns["up"](x, d)
        bad += [] if abs(got - want) < 10.0 ** -(d + 6) and x - 1e-15 <= got < x + 10.0 ** -d else [f"{x!r} rounded up to {d} decimals: the page's function gives {got!r}, the brief {want!r}"]
    return bad, n, m


def k_mrf_sides(M_, own_steps):
    """the side of each wording for what the rule made of a record, by the check's own functions from the check's own numbers"""
    Bk, n = M_["beside"], M_["beside"]["seeds"]
    return {"so": k_mrf_so(Bk["A"]["pass_last"], Bk["L"]["pass"], Bk["U"]["pass"], n), "b": k_mrf_b(Bk["B"]["pass_before"], Bk["B"]["came"], Bk["B"]["went"], n),
            "range": k_mrf_range(own_steps["highest"], Bk["A"]["first_any"]["steps"] if Bk["A"]["first_any"] else None) if own_steps else None,
            "enough": k_mrf_enough([M_["rule"][s_]["verdict"] for s_ in ("S1", "S2", "S3")], sum(M_["arms"][a_]["pass"] for a_ in ("A", "B", "C"))), "s4": M_["rule"]["S4"]["holds"]}


def k_mrf_places(page_fn, K, text):
    """what stands beside the rule's sentence (added after the fourth review, T-26), on the page as it is and on the page laid out for a made-up record of each side (K_MRF_PAGES).
    Every line outside the quoted rule that holds the rule's sentence holds, after it, what is to be read with it: one and the same text in every place, with the rate and the inputs of the
    test, from how many steps on all seeds of arm A pass (or that there is no such step count), the counts of arms L and U, the terms in which these two arms are described, the
    wording of its side and of no other, and that the stored model's rates are not known; that S4 does not hold stands there if and only if it does not. The paragraph on what
    stands beside the rule holds the wording of its side for arm B and for the step counts of this project's networks, and of no other side. The lines that give numbers of arms L
    and U carry the mark of the round and the terms, and no other line before the limits names these arms. The count of the fresh networks says that they are three starts; the
    paragraph on the design does not read as if the stored model's training had been repeated, and gives the rows of the last step. A place that does not hold the rule's sentence
    at all is not this function's finding: k_mr_places reports it. Returns (faults, how many pages, in how many lines of the page as it is the rule's sentence stands, whether the
    check's own numbers hold the step counts of this project's networks: without them the wording on those step counts is not tested)"""
    MRk, sm, bad = K["mirror"], K["group"]["stored_model"], []
    sm_own, own_steps, m2 = MRk.get("stored_model"), (K.get("keras2") or {}).get("own_steps"), k2_parts(K)[1]
    has_rate = bool(m2 and m2["optimizer"]["steps"] is not None)
    places = [(what, starts) for what, starts, needs_model in K_MR_PLACES if sm or not needs_model]
    pages = [("the page as it is", page_lines_of(text), MRk, {})]
    for what, spec, want in K_MRF_PAGES:
        Q = k_mrf_made(MRk["record"], **spec)
        M_ = json.loads(json.dumps({"record": Q, **k_mr_rule(Q, sm_own), "committed": MRk["committed"]}))
        pages.append((f"the page laid out for a made-up record in which {what}", ["".join(show(x) for x in parts) for _, parts in page_fn({**K, "mirror": M_})], M_, want))
    qual = re.compile(re.escape("To be read with it (" + K_MRF_MARKS[0] + "): ") + r".*? is not known" + (re.escape(": its file holds only the last rate.") if has_rate else r"\."))
    marked = lambda ln: any(w in ln for w in K_MRF_MARKS)  # noqa: E731
    stands = 0
    for name, lines, M_, want in pages:
        body = [ln for ln in lines if not ln.startswith(">")]
        Bk, sides, S_ = M_["beside"], k_mrf_sides(M_, own_steps), M_["record"]["settings"]
        # the side of the step counts of this project's networks can be told only where the check's own numbers hold those step counts (the part on Keras 2)
        bad += [f"{name}: by the check's own functions its side of '{k_}' is {sides[k_]!r}, and the brief's is {v!r}" for k_, v in want.items()
                if sides[k_] != v and not (k_ == "range" and own_steps is None)]
        n, A = Bk["seeds"], Bk["A"]
        need = [f"the steps of the test were steps at a learning rate of {S_['rate']:.4f} with scaled inputs",
                f"all {n} seeds pass from {A['all_from']['steps']:,} steps on" if A["all_from"] else f"{A['pass_last']} of {n} seeds pass at the last reading, so there is no step count from which on all pass",
                f"at a rate of {S_['rate_low']:.5f} from the first step", f" for {Bk['L']['last']['steps']:,} steps: {Bk['L']['pass']} of {n} seeds pass",
                f"with the inputs unscaled: {Bk['U']['pass']} of {n} seeds pass", K_MRF_SAY["so"][sides["so"]]] + list(K_MRF_TERMS)
        found, held = [], []
        for ln in body:   # wherever the rule's sentence stands (or that the rule names no reason); a place without it is line 107's finding
            at = max(ln.find(w) for w in K_MRF_RULE_WORDS)
            if at < 0:
                continue
            what = next((w for w, starts in places if ln.startswith(starts)), f"the line that starts '{ln[:40]}'")
            m = qual.search(ln, at)
            if m is None:
                bad.append(f"{name}: {what} does not hold what is to be read with the rule's sentence")
                continue
            q = m.group(0)
            found.append(q)
            held.append(ln)
            bad += [f"{name}: {what}: what is to be read with the rule's sentence does not hold '{w}'" for w in need if w not in q]
            bad += [f"{name}: {what} holds '{w}', the wording of another outcome" for k_, w in K_MRF_SAY["so"].items() if k_ != sides["so"] and w in q]
            bad += [] if (K_MRF_S4 in ln) == (not sides["s4"]) else [f"{name}: {what} " + ("does not say" if not sides["s4"] else "says") + " that S4 does not hold"]
        bad += [] if len(set(found)) <= 1 else [f"{name}: what is to be read with the rule's sentence is not the same text in every place"]
        bad += [] if found else [f"{name}: the rule's sentence stands in no line of the page"]
        par = next((x for x in body if x.startswith("What stands beside the rule's outcome")), None)
        if par is None:
            bad.append(f"{name}: the paragraph on what stands beside the rule is not there")
        else:
            B_ = Bk["B"]
            say = [K_MRF_SAY["b"][sides["b"]]] + ([K_MRF_SAY["range"][sides["range"]]] if sides["range"] else []) + ["enters S1 to S4 or the rule's sentence", "no part in S1 to S4 or in the rule's sentence",
                   f"In arm B {B_['pass_before']} of {n} seeds had passed at {B_['low_after']['steps']:,} steps", f"{B_['came']} came to pass after the rate was lowered and {B_['went']} stopped passing"]
            bad += [f"{name}: the paragraph on what stands beside the rule does not hold '{w}'" for w in say if w not in par]
            bad += [f"{name}: the paragraph on what stands beside the rule holds '{w}', the wording of another outcome" for key in ("b", "range") for k_, w in K_MRF_SAY[key].items()
                    if sides[key] and k_ != sides[key] and w in par]
        design = next((x for x in body if x.startswith(K_MRF_LINES[0])), "")
        tables = [x for x in body if x.startswith("**Table ") and ("seeds of each arm pass the bound at the end of each epoch" in x or "the last reading of each network of arms L and U" in x)]
        bad += [] if len(tables) == 2 else [f"{name}: {len(tables)} of the two tables on the arms beside the rule are there"]
        bad += [] if K_MRF_REWORDED in design else [f"{name}: the paragraph on the design does not say which of its sentences were reworded after the fourth review"]
        for ln in [design, par or ""] + tables:
            bad += [] if marked(ln) and all(w in ln for w in K_MRF_TERMS) else [f"{name}: the line that starts '{ln[:40]}' gives numbers of arms L and U without the mark of the round or without the terms {list(K_MRF_TERMS)}"]
        upto = next((k for k, x in enumerate(body) if x.startswith("## 7.")), len(body))
        for ln in body[:upto]:
            if re.search(r"\b[Aa]rms? [LU]\b|\barms L and U\b", ln) and not (ln in [design, par] + tables + held or ln.startswith(("|", "What to take from it:"))):
                bad.append(f"{name}: a line that names arm L or arm U without the terms: '{ln[:50]}'")
        count = next((x for x in body if "fresh networks pass the bound at their last reading" in x), "")
        low_b = S_["arms"]["B"]["low_after"]
        both = max(e for e in S_["arms"]["C"]["readings"] if e <= S_["arms"]["C"]["low_after"] and e in S_["arms"]["A"]["readings"])
        bad += [] if (marked(count) and f"these {len(M_['runs'])} networks are {n} starts" in count and f"arm B is arm A up to epoch {low_b:,}" in count
                      and f"arm C is arm A at every reading that both have up to epoch {both:,}" in count and "arm M starts where arm A starts" in count) else [f"{name}: the count of the fresh networks does not say that they are {n} starts, or up to where the arms agree"]
        D_ = M_["record"]["data"]
        rows_last = D_["kept_rows"] - (D_["steps_per_epoch"] - 1) * S_["batch"]
        bad += [] if (f"One epoch is {D_['steps_per_epoch']:,} steps of {S_['batch']} rows." if rows_last == S_["batch"] else f"and a last one of {rows_last} rows.") in design else [f"{name}: the paragraph on the design does not give the rows of the last step of an epoch ({rows_last})"]
        bad += [] if "run for about that many steps" not in design and (not has_rate or "this does not repeat the stored model's training" in design) else [f"{name}: the paragraph on the design reads as if the stored model's training had been repeated"]
        bad += [] if "committed before any run of these four arms" in design and "They were run after the commit." in design else [f"{name}: the paragraph on the design does not say which runs the rule was committed before"]
        pilot = next((x for x in body if x.startswith("The pilot (added after the third review")), "")
        bad += [] if marked(pilot) else [f"{name}: the paragraph on the pilot does not carry the mark of the round for what it added"]
        stands = len(found) if name == pages[0][0] else stands
    return bad, len(pages), stands, own_steps is not None


def k_run_all():
    """the text of run_all.sh, which stands beside the folder of the scripts (None if it is not there)"""
    path = os.path.join(os.path.dirname(HERE), RUN_ALL)
    return open(path).read() if os.path.isfile(path) else None


def k_mrf_command(text):
    """the check command that run_all.sh documents for this page (added after the fourth review, T-26): the one line of the file that starts, after its comment sign, with
    'python scripts/calibration.py check', with the lines that continue it. It has to hold every option of K_MRF_COMMAND as a word of its own: with --mirror-full among them the
    documented check trains the last readings of the mirror-image test again. And one line of the file has to make the record with --mirror full. Returns (faults, the command)"""
    if not isinstance(text, str):
        return [f"{RUN_ALL} was not found beside the folder of the scripts"], ""
    lines = [ln.lstrip("#").strip() for ln in text.splitlines()]
    at = [i for i, ln in enumerate(lines) if ln.startswith("python scripts/calibration.py check")]
    if len(at) != 1:
        return [f"{len(at)} lines of {RUN_ALL} start a command 'python scripts/calibration.py check', not one"], ""
    i, cmd = at[0], lines[at[0]]
    while cmd.endswith("\\") and i + 1 < len(lines):
        i += 1
        cmd = cmd[:-1].rstrip() + " " + lines[i]
    words = cmd.split()
    bad = [f"the check command of {RUN_ALL} does not hold {w}" for w in K_MRF_COMMAND if w not in words]
    made = [ln.split() for ln in lines if ln.split()[1:4] == ["-I", "scripts/calibration_keras2.py", "--mirror"]]
    bad += [] if len(made) == 1 and made[0][4:5] == ["full"] else [f"{RUN_ALL} does not hold one line, and only one, that makes the record of the mirror-image test, with --mirror full"]
    return bad, cmd


def k_mrf_upper(text, MRk):
    """the two numbers of the page that stand after 'further than' and 'more than' as the most that a pair sum moved (added after the fourth review, T-26): read from the text of the
    page and held against the check's own values. Each has to be at or above its value and less than one unit of its last printed digit above it. (faults, [(what, as printed, the value)])"""
    spots = (("the furthest that a pair sum of arm M is from its start", "How the test came out, by the rule fixed beforehand", r"no pair sum is further than (\d+\.\d+) from its start at any reading",
              MRk["rule"]["S4"]["furthest_from_start"]),
             ("the furthest that a pair sum moved in the pilot under the matching loss", "The pilot (added after the third review", r"\(no pair sum moved by more than (\d+\.\d+)\)",
              MRk["pilot_summary"]["matching"]["furthest_from_start"]))
    bad, got, lines = [], [], page_lines_of(text)
    for what, start, pattern, v in spots:
        m = re.findall(pattern, next((x for x in lines if x.startswith(start)), ""))
        if len(m) != 1:
            bad.append(f"{what}: not found once in its paragraph")
            continue
        shown, unit = float(m[0]), 10.0 ** -len(m[0].split(".")[1])
        got.append((what, m[0], v))
        bad += [] if v <= shown < v + unit else [f"{what}: the page prints {m[0]}, and the value is {v:.10f}"]
        bad += [] if K_MRF_UP_MARK in next(x for x in lines if x.startswith(start)) else [f"{what}: its paragraph does not say that the number {K_MRF_UP_MARK}"]
    return bad, got


def differ(a, b, path="", out=None):
    """every place where two nested values differ: numbers further apart than the tolerance (1e-6; a best factor 2e-5), anything else unless equal"""
    out = [] if out is None else out
    num = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)  # noqa: E731
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b), key=str):
            differ(a[k], b[k], f"{path}/{k}", out) if k in a and k in b else out.append(f"{path}/{k}: only on one side")
    elif isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        if len(a) != len(b):
            out.append(f"{path}: {len(a)} against {len(b)} entries")
        for k, (x, y) in enumerate(zip(a, b)):
            differ(x, y, f"{path}/{k}", out)
    elif num(a) and num(b):
        if isinstance(a, int) and isinstance(b, int):
            ok = a == b
        else:
            ok = (math.isnan(a) and math.isnan(b)) or abs(a - b) <= (TOL_T if "/t/" in path + "/" or "best factor" in path else 1e-6)
        if not ok:
            out.append(f"{path}: {a!r} against {b!r}")
    elif a != b or type(a) is not type(b):
        out.append(f"{path}: {a!r} against {b!r}")
    return out


NUMBER = re.compile(r"[+−-]?(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?")


def line_fits(parts, text):
    """a line of the page against the same line laid out from the check's own numbers: the words have to be the same text, each number the check's
    number at the printed rounding. Returns (what does not fit or "", how many numbers were compared)"""
    pos = n = 0
    for x in parts:
        if isinstance(x, Num):
            m = NUMBER.match(text, pos)
            if not m:
                return f"no number where the check has {show(x)}", n
            s = m.group(0)
            dec = int(x.fmt[x.fmt.index(".") + 1:-1]) if "." in x.fmt else 0
            val = float(s.replace(",", "").replace("−", "-"))
            if (len(s.split(".")[1]) if "." in s else 0) != dec or (x.fmt.startswith("+") and s[0] not in "+−") or abs(val - x.v) > 0.5 * 10 ** -dec + x.tol + 1e-12:
                return f"{s} where the check has {show(x)}", n
            pos, n = m.end(), n + 1
        else:
            if not text.startswith(x, pos):
                return f"reads {text[pos:pos + 50]!r} where the check has {x[:50]!r}", n
            pos += len(x)
    return ("" if pos == len(text) else f"more text than the check has: {text[pos:pos + 50]!r}"), n


def table_faults(text):
    """every table of the page: a sentence that starts with **Table N.** above it and a sentence that starts with 'What to take from it:' below it,
    N = 1, 2, 3, ... in order, and every row as wide as the head. Returns (faults, tables, cells)"""
    L, faults, n, cells, k = text.split("\n"), [], 0, 0, 0
    while k < len(L):
        if not L[k].startswith("|"):
            k += 1
            continue
        a = k
        while k < len(L) and L[k].startswith("|"):
            k += 1
        n += 1
        width = L[a].count(" | ") + 1
        one = lambda ln, start: ln.startswith(start) and ln.endswith(".") and len(re.findall(r"[.!?](?=\s|$)", ln[len(start):])) == 1  # noqa: E731  one sentence after its opening words
        if not (a >= 2 and L[a - 1] == "" and one(L[a - 2], f"**Table {n}.** ")):
            faults.append(f"table {n}: not one sentence '**Table {n}.** ...' above it")
        if not (k + 1 < len(L) and L[k] == "" and one(L[k + 1], "What to take from it: ")):
            faults.append(f"table {n}: not one sentence 'What to take from it: ...' below it")
        if L[a + 1] != "|" + "---|" * width:
            faults.append(f"table {n}: no rule below its head")
        for row in L[a + 2:k]:
            cells += row.count(" | ") + 1
            if row.count(" | ") + 1 != width or not row.endswith(" |"):
                faults.append(f"table {n}: a row with {row.count(' | ') + 1} cells under a head of {width}")
    return faults, n, cells


def read_tables(text):
    """the tables of the page as (cells of the head, rows of cells), read from the text alone"""
    out, L, k = [], text.split("\n"), 0
    cells = lambda ln: [c.strip() for c in ln.strip()[1:-1].split(" | ")]  # noqa: E731
    while k < len(L):
        if not L[k].startswith("| "):
            k += 1
            continue
        a = k
        while k < len(L) and L[k].startswith("|"):
            k += 1
        out.append((cells(L[a]), [cells(r) for r in L[a + 2:k]]))
    return out


def key_cells(text, K):
    """the main result tables read from the page by the labels of their rows and columns, with a mapping written a second time, apart from the layout
    of the page: best factors of the runs, pools, the two yardstick tables, paired differences, the 9SMI result in other ways of counting (its committed row,
    the share of all new waters, the number of confirmed waters, the four other cuts), the two overlap tables, expectations.
    Returns (what does not fit, cells compared)"""
    tabs, bad, n = read_tables(text), [], [0]
    nums = lambda c: [float(x.replace(",", "").replace("\u2212", "-")) for x in NUMBER.findall(c)]  # noqa: E731

    def same(where, cell, want, dec=0, k=0):
        got = nums(cell) if not isinstance(want, str) else None
        n[0] += 1
        if (cell != want) if isinstance(want, str) else (len(got) <= k or abs(got[k] - want) > 0.5 * 10 ** -dec + TOL_T):
            bad.append(f"{where}: {cell!r} where the check has {want!r}")

    def pick(what, first, second, count):
        hit = [t for t in tabs if t[0][0] == first and t[0][1] == second]
        bad.extend([f"{len(hit)} tables '{what}' where {count} are expected"] if len(hit) != count else [])
        return hit if len(hit) == count else []

    by_name = {name: m for m, name, _ in ALL_MEASURES}
    dec = lambda m: 0 if m in COUNTS else 2  # noqa: E731
    for head, rows in pick("best factor of a run", "run", "predictions", 1):
        for r in rows:
            same(f"best factor, {r[0]}", r[head.index("best factor")], K["pooled"][r[0][-1]]["t"], 4)
    for head, rows in pick("pools", "structure, run", "as output", 1):
        for r in rows:
            who, run = r[0].split(", run ")
            for cell, key in zip(r[1:], ("as_output", "halved", "leave", "enter", "at_0.65", "leave_0.65", "enter_0.65")):
                same(f"pool, {r[0]}, {key}", cell, K["pool"][run][who][key]) if key in K["pool"][run][who] else same(f"pool, {r[0]}, {key}", cell, "\u2013")
    for head, rows in pick("yardstick", "list", "deposited internal waters found", 2):
        for r in rows:
            for cell, col in zip(r[1:], head[1:]):
                m = by_name[col.replace(" (%)", "")]
                same(f"yardstick, {r[0]}, {col}", cell, K["rule"][m]["G"] if r[0] == "gap G" else K["values"][m][r[0]], dec(m))
    for head, rows in pick("paired differences", "measure", "d, run 1", 1):
        for r in rows:
            m = by_name[r[0].replace(" (% points)", "")]
            R = K["rule"][m]
            for cell, want, d in zip(r[1:], R["d"] + [R["mean"], R["G"], "yes" if R["one_sign"] else "no", R["verdict"], R["d_0.65"]], [dec(m)] * 3 + [2, dec(m), 0, 0, dec(m)]):
                same(f"paired differences, {r[0]}", cell, want, d)
    more = K["ninesmi_more"]
    for head, rows in pick("the 9SMI result in other ways of counting", "way of counting", "d, run 1", 1):
        for r in rows:
            cut = re.match(r"as committed, the lists cut to ([\d,]+) waters$", r[0])
            want, d = ((K["rule"][M9[0]], 2) if r[0].startswith("as committed: ") else (more["rows"]["of_new"], 2) if r[0] == "confirmed, % of all new waters" else
                       (more["rows"]["confirmed"], 0) if r[0] == "number of confirmed waters" else (more["cuts"][cut.group(1).replace(",", "")], 2) if cut else (None, 0))
            if want:
                for cell, x, dd in zip(r[1:], want["d"] + [want["mean"], want["G"], want["verdict"]], [d] * 3 + [2, d, 0]):
                    same(f"9SMI in other ways, {r[0]}", cell, x, dd)
    both = {**K["overlap"], **K["order_only"]}
    for (head, rows), key in zip(pick("overlap", "first list against second list", CI_IDS[0], 2), ("identical", "within")):
        bad.extend([] if len(rows) == len(both) else [f"overlap, {key}: {len(rows)} rows where {len(both)} are expected"])
        for r in rows:
            for cell, col in zip(r[1:], head[1:]):
                o = both[r[0]][col]
                same(f"overlap, {key}, {r[0]}, {col}", cell, o[key])
                same(f"overlap, {key} in per cent, {r[0]}, {col}", cell, 100.0 * o[key] / o["placed"], 1, 1)
    tags = {"F1-F6, forecast": "forecast"}
    for head, rows in pick("expectations", "expectation", "what was expected (short form of the quoted item)", 1):
        for r in rows:
            same(f"expectation {r[0]}", r[-1], "held" if K["expectations"][tags.get(r[0], r[0])]["held"] else "did not hold")
        bad.extend([] if len(rows) == 9 else [f"{len(rows)} expectations where 9 are expected"])
    return bad, n[0]


def git_outside(status):
    """the lines of git status --porcelain that name a path that is neither the script nor its results folder. Of a line for a renamed or copied file
    (old path -> new path) both paths count (since the fix round after the review of T-24: a staged rename into this page's folder named an outside file only as the old path)"""
    out = []
    for ln in status.split("\n"):
        paths = [x.strip().strip('"') for x in ln[3:].split(" -> ")]
        if ln.strip() and not all(path == "water_ab/scripts/calibration.py" or path.startswith("water_ab/results_cionly/calibration/") for path in paths):
            out.append(ln)
    return out


def git_ask(top, *args):
    """git's answer to one question about the repository at top; None if git does not run or fails"""
    r = subprocess.run(["git", "-C", top, *args], capture_output=True, text=True) if top else None
    return r.stdout if r is not None and r.returncode == 0 else None


def git_state(top):
    """what lines 45 and 46 ask git about the repository at top (since the fix round after the review of T-24 in one place, so that a broken copy asks the same questions):
    status      the lines of git status --porcelain
    flags       the tracked files that git ls-files -v marks as skip-worktree (S) or assume-unchanged (a small letter): git status says nothing about a change of a file so marked
    tracked     how many files git ls-files -v lists
    since       the files changed between the commit of the expectations and HEAD, by git diff --name-only --no-renames: without --no-renames git names only the
                new path of a file that it takes for renamed, and the old path, which may be a watched one, is not among the names
    since_log   per exempt path, the commits after the commit of the expectations that touched it"""
    ls = git_ask(top, "ls-files", "-v")
    return {"status": git_ask(top, "status", "--porcelain"), "flags": None if ls is None else [ln for ln in ls.split("\n") if ln[:1] == "S" or ln[:1].islower()],
            "tracked": None if ls is None else sum(1 for ln in ls.split("\n") if ln.strip()), "since": git_ask(top, "diff", "--name-only", "--no-renames", COMMIT, "HEAD"), "since_log": k_since_log(top)}


def git_copy(top, *steps):
    """a real git state for a broken copy: the repository at top is cloned into a temporary folder (the committed state; the clone is given no remote), each step is run
    there (a list of arguments for git, or a function of the folder), git is asked what git_state asks, and the folder is removed. Nothing is changed in the repository itself"""
    import shutil
    import tempfile
    tmp = tempfile.mkdtemp(prefix="calibration_git_")
    try:
        git = lambda *a_: subprocess.run(["git", "-C", tmp, "-c", "user.name=check", "-c", "user.email=check@example.invalid", *a_], capture_output=True, text=True, check=True)  # noqa: E731
        subprocess.run(["git", "clone", "-q", top, tmp], capture_output=True, text=True, check=True)
        git("remote", "remove", "origin")
        for step in steps:
            step(tmp) if callable(step) else git(*step)
        return git_state(tmp)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def git_since(names, log=None, reads=("the page's reading was not tested",)):
    """of the files changed between the commit that fixed the expectations and HEAD (git diff --name-only --no-renames, so that both paths of a renamed file are
    among them): those this work must not have touched, that is
    a file of an earlier results folder (any results folder of water_ab but this page's own; the published lists are among them), a file of the stored model,
    or a script that the measures are made with (any file under water_ab/scripts/ but this page's own two, OWN_SCRIPTS).
    One named exemption (added after the second review, T-24): a path of SINCE_EXEMPT is let through if git names SINCE_EXEMPT_COMMIT, and no other commit, as
    what touched it since the expectations were committed (log: {path: [commits]}, git's answer per path) and if this page reads none of those files
    (reads: what page_reads found, empty = nothing). Without both it is listed as before"""
    out = []
    for path in (x.strip().strip('"') for x in names.split("\n")):
        if ((path.startswith("water_ab/results") and not path.startswith("water_ab/results_cionly/calibration/")) or path.startswith("water_ab/model/")
                or (path.startswith("water_ab/scripts/") and path not in OWN_SCRIPTS)):
            commits = (log or {}).get(path) or []
            if not (path in SINCE_EXEMPT and commits and all(c == SINCE_EXEMPT_COMMIT for c in commits) and not reads):
                out.append(path)
    return out


def k_since_log(top):
    """git's own answer, per exempt path: the commits after the commit of the expectations, up to HEAD, that touched it. None if git does not run"""
    out = {}
    for path in SINCE_EXEMPT:
        r = subprocess.run(["git", "-C", top, "log", "--format=%H", f"{COMMIT}..HEAD", "--", path], capture_output=True, text=True) if top else None
        if r is None or r.returncode != 0:
            return None
        out[path] = r.stdout.split()
    return out


def page_reads():
    """does this page read a file of the page that line 46 exempts? Tested in three ways, from the scripts themselves:
    modules   the project modules that this page's two scripts import, followed through their imports (every import statement at any depth, and every call of
              importlib.import_module or __import__, whose name has to be a plain string): none may be that page's script
    strings   no string of those modules may hold the name of that page's folder and script, but for the three exempt paths in SINCE_EXEMPT of this script
    opened    no file that this process opened with Python's own open, and no module it imported, belongs to that page (the note taken at the top of this script;
              files that h5py opens are not in that note, and neither are those of another process)
    Returns {"modules": the modules followed, "faults": what was found ([] = this page reads none of them), "opened": files opened by this process so far}"""
    seen, todo, faults = {}, [os.path.splitext(os.path.basename(x))[0] for x in OWN_SCRIPTS], []
    while todo:
        m = todo.pop()
        if m in seen:
            continue
        src = open(os.path.join(HERE, m + ".py")).read()
        tree, names = ast.parse(src), set()
        for n in ast.walk(tree):
            if isinstance(n, ast.Import):
                names |= {x.name.split(".")[0] for x in n.names}
            elif isinstance(n, ast.ImportFrom):
                names |= {n.module.split(".")[0]} if n.module and not n.level else {x.name for x in n.names}
            elif isinstance(n, ast.Call) and (getattr(n.func, "id", "") == "__import__" or getattr(n.func, "attr", "") == "import_module"):
                if n.args and isinstance(n.args[0], ast.Constant) and isinstance(n.args[0].value, str):
                    names.add(n.args[0].value.split(".")[0])
                else:
                    faults.append(f"{m}.py line {n.lineno}: an import whose name is not a plain string cannot be followed")
        own = [n for n in ast.walk(tree) if isinstance(n, ast.Assign) and any(getattr(t, "id", "") == "SINCE_EXEMPT" for t in n.targets)] if m + ".py" == os.path.basename(OWN_SCRIPTS[0]) else []
        allowed = {id(c) for a_ in own for c in ast.walk(a_) if isinstance(c, ast.Constant) and c.value in SINCE_EXEMPT}
        faults += [f"{m}.py line {c.lineno}: a string that names the other page" for c in ast.walk(tree)
                   if isinstance(c, ast.Constant) and isinstance(c.value, str) and OTHER_WORD in c.value.lower() and id(c) not in allowed]
        seen[m] = sorted(x for x in names if os.path.isfile(os.path.join(HERE, x + ".py")))
        faults += [f"{m}.py imports {x}" for x in seen[m] if x == OTHER_WORD]
        todo += [x for x in seen[m] if x != OTHER_WORD]
    faults += [f"{m}.py is the other page's script" for m in seen if m == OTHER_WORD]
    faults += [f"opened: {x}" for x in OPENED["other_page"]] + [f"imported: {k}" for k, v in list(sys.modules.items()) if os.path.realpath(getattr(v, "__file__", None) or "") == OTHER_PAGE["script"]]
    return {"modules": sorted(seen), "faults": faults, "opened": OPENED["files"]}


def c_scores(res):
    return [k for k, v in res.items() if not v["arrays"] or v["equal"] != v["arrays"]]


def c_identity(res):
    return [f"{pid}|{k}" for pid, v in res.items() for k in ("i", "s", "pool", "q") if v[k] is not True]


def c_soft(yard, soft):
    """the three final lists' rows against the stored rows of energy_soft.json, value for value, and the files they were scored from"""
    return [f"{lab}: {k}" for lab, name, f in zip(REF_LABELS[:3], SOFT_RUNS, REF_FILES[:3]) for k in sorted(set(yard[lab]) | set(soft["lists"][name]))
            if yard[lab].get(k) != soft["lists"][name].get(k)] + [f"{name}: scored from {soft['sources'][name]}" for name, f in zip(SOFT_RUNS, REF_FILES[:3]) if soft["sources"][name] != "stage2:" + f]


def c_smi(pub, stored):
    return [] if (pub["new"], pub["comparable"], pub["on"]) == (2366, 2204, 704) == (stored["n"], stored["comparable"], stored["on"]) else [f"{pub['on']} of {pub['comparable']} ({pub['new']} new)"]


def c_keras(T):
    """the stored Keras lines: the installed version is the stored one, a new search gives the same rows, and each stored line stands in the installed file"""
    import importlib.metadata
    root = os.path.dirname(os.path.dirname(importlib.util.find_spec("keras").origin))
    bad = [] if importlib.metadata.version("keras") == T["keras"] else [f"installed Keras is {importlib.metadata.version('keras')}, toy.json was made with {T['keras']}"]
    bad += [] if keras_lines(T["backend"]) == T["keras_lines"] else ["a new search of the installed package gives other rows"]
    for r in T["keras_lines"]:
        path = os.path.join(root, r["file"] or "")
        src = open(path).read().split("\n") if r["file"] and os.path.isfile(path) else []
        bad += [] if r["line"] and len(src) >= r["line"] and src[r["line"] - 1].strip() == r["text"] else [f"{r['file']}:{r['line']} is not {r['text']!r}"]
    return bad


def c_places(rows):
    """the quoted places that do not stand at their line number in the file"""
    return [f"{r['file']}:{r['first']}" for r in rows if not r["found_at"] or r["first"] not in r["found_at"]]


def c_reference(ref, vals, R):
    """the yardstick measures whose four reference values or gap G, as counted, are not those of the committed text (ref = k_reference of its items)"""
    return [m for m, _, _ in MEASURES if not ref or [round(vals[m][lab], 2) for lab in REF_LABELS] != ref["reference"][m] or round(R[m]["G"], 2) != ref["G"][m]]


SECTIONS = (("the test points", ("points",)), ("the 75 networks, one by one: cross-entropy, Brier score, calibration error, best factor", ("networks",)),
            ("the networks per run, all together, and the reliability table", ("per_run", "all", "pooled", "reliability")), ("the five-network averages, 45 rows and their summary", ("ensembles", "ensembles_per_run")),
            ("the share of the gain reached by halving, single networks and five-network average", ("gain",)),
            ("the other mixes of points", ("mix", "mix_points")),
            ("what a training set holds, for each held-out structure (the split of its empty points: run matches coordinates, the check adds up the notes of the files)", ("training_sets",)),
            ("the candidate grid by bins of p, and the pools", ("grid", "bins", "pool")),
            ("the changed score files and the unchanged copy's list", ("score_files", "identity")),
            ("the yardstick's rows and the 9SMI counts of every list, as run and the check get them from the same building blocks (energy_soft.measure, xstruct.carry): a tie of the two uses, not a second count",
             ("yardstick", "ninesmi", "values")),
            ("the gap G, the paired differences and the verdicts, worked out separately from those rows", ("rule",)), ("the overlaps of the lists, counted separately", ("overlap",)),
            ("the final second stage with only the halved p in the order, and its control with the unhalved p", ("order_only", "order_only_control")),
            ("the 9SMI result in other ways of counting, the waters only one list has, the waters the cut leaves out", ("ninesmi_more",)),
            ("the expectations F1 to F8, and the reference values read from the committed text", ("expectations", "fixed_reference_met", "committed_reference")),
            ("the quoted items are those of the commit, word for word", ("quotes", "commit")), ("the pilot's values beside this run's", ("pilot",)),
            ("the group's lines, the pipeline's lines, the stored model's last layer and the project's own lines", ("group",)),
            ("the settings and the made-up-data numbers (toy.json as it is on disk; this line fails only if toy.json or a setting of the script changed after run wrote calibration.json)", ("settings", "toy")),
            ("the sha256 of the nine list files (this line fails only if a list file changed after run wrote calibration.json)", ("sha256",)),
            ("after the second review: the share of the gain in both ways of averaging, the same by held-out structure, and the networks that are worse halved", ("gain_both", "gain_by_structure", "worse_halved")),
            ("after the second review: the last layers of the 75 networks (the sums of their pairs of weights, read from the files without Keras)", ("own_last_layers",)),
            ("after the second review: the standard errors for the waters only one list has (the check with exact fractions and sets)", ("ninesmi_only_se",)))
SCORE_TAGS = (HALF_TAG[1], HALF_TAG[2], HALF_TAG[3], T65_TAG, SAME_TAG)   # the changed score files, in the order of their lines
PHRASINGS = ("better list", "better water list", "list is better", "list gets better", "improves the list", "improved list", "halving improves", "halving helps", "gain for the list")   # words that would claim it
LEAD_SENTENCES, LEAD_WORDS = 6, 40   # the lead: at most this many sentences, and no part between two full stops or semicolons above this many words
FORWARD_TOL = 2e-7   # how far run's forward pass (Keras) and the check's (numpy) may differ in their largest distance from the stored predictions
# the check's numbered lines, by name and in their order; a broken copy is aimed at a line by this name
LINE_KEYS = (tuple(f"scores:{t}" for t in SCORE_TAGS) + ("identity",) + tuple(f"made:{n}" for n, _ in MADE) +
             ("soft", "smi", "reference", "pilot", "unseen", "quotes", "toy_bands", "keras", "places_group", "places_pipeline", "own_train") + tuple(f"claim:{c}" for c in CLAIMS) +
             ("git_status", "git_since", "brief_history", "control", "forward") + tuple(f"json:{keys[0]}" for _, keys in SECTIONS) +
             ("json_rest", "page_json", "page_lines", "tables", "key_cells", "lead", "calibrated", "phrasings", "copies"))
# the lines on Keras 2.10.0, added after the second review (T-24): they stand after all earlier lines, which keep their numbers
K2_LINES = ("json:keras2", "k2_form", "k2_lines", "k2_fresh", "k2_toy", "k2_model", "k2_search", "k2_script", "k2_again") + tuple(f"claim:{c}" for c in CLAIMS_K2)
LINE_KEYS += K2_LINES
# the lines on the mirror-image test, added after the third review (T-26): they stand after all earlier lines, which keep their numbers
MR_LINES = ("json:mirror", "mr_form", "mr_sums", "mr_equal", "mr_rule", "mr_cases", "mr_places", "mr_committed", "mr_data", "mr_again") + tuple(f"claim:{c}" for c in CLAIMS_MR)
LINE_KEYS += MR_LINES
# added after the fourth review (T-26): what stands beside the rule of the mirror-image test. After the earlier lines, which keep their numbers
MRF_LINES = ("mrf_beside", "mrf_cases", "mrf_places", "mrf_upper") + tuple(f"claim:{c}" for c in CLAIMS_MRF)
LINE_KEYS += MRF_LINES
MRF_FILE_LINES = ("mrf_command",)   # of the same round: the check command that run_all.sh documents. It reads that file only, and is run whatever the output folder holds
LINE_KEYS += MRF_FILE_LINES
LINE_NO = {k: n for n, k in enumerate(LINE_KEYS, 1)}
DEPENDENT = ("page_lines",)   # the lines that cannot fail unless another line fails with them; no broken copy is aimed at them
sec_line = lambda k: "json:" + next(keys[0] for _, keys in SECTIONS if k in keys)  # noqa: E731  the line of the section that holds this part of calibration.json


def leaves(x):
    return sum(leaves(v) for v in (x.values() if isinstance(x, dict) else x)) if isinstance(x, (dict, list)) else 1


class World(dict):
    """what the check's lines read: the inputs, the check's own numbers, calibration.json, the page. It notes which of them a line reads,
    so that for a broken copy every line that reads a changed place is run again, and no other"""
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.read = set()

    def __getitem__(self, k):
        self.read.add(k)
        return dict.__getitem__(self, k)


def run_lines(W, lines, only=None):
    """each line of the check on the world W: {name: (ok, what, detail, the places it read)}"""
    out = {}
    for key, fn in lines:
        if only is not None and key not in only:
            continue
        W.read = set()
        try:
            ok, what, detail = fn(W)
        except (Exception, SystemExit) as e:   # a line that cannot be worked out has failed
            ok, what, detail = False, f"{key}: this line could not be worked out", repr(e)[:300]
        out[key] = (bool(ok), what, detail, frozenset(W.read))
    return out


def edited(change):
    """the layout of the page with a fault in it: page() and then `change` on its text. Lines that the change leaves alone keep their numbers as numbers"""
    def f(D):
        L = page(D)
        old = ["".join(show(x) for x in parts) for _, parts in L]
        new = change("\n".join(old) + "\n").split("\n")[:-1]
        return [(k, p) if o == n else ("static", [n]) for (k, p), o, n in zip(L, old, new)] if len(new) == len(old) else [("static", [n]) for n in new]
    return f


def page_lines_of(text):
    got = text.split("\n")
    return got[:-1] if got and got[-1] == "" else got


def lead_parts(text):
    """the lead (the third line of the page): its number of sentences, and the words of its longest part between two full stops or semicolons"""
    got = page_lines_of(text)
    lead = got[2] if len(got) > 2 else ""
    return len(re.findall(r"[.!?](?=\s|$)", lead)), max([len(x.split()) for x in re.split(r"(?<=[.;!?])\s+", lead) if x.strip()] or [0])


def copies_text(copies):
    """the lines of section 8 that list the broken copies, laid out from the list of copies: (the sentence with the count, the sentence with the kinds, one line per group)"""
    flat = [c for _, cs in copies for c in cs]
    n = lambda kind: sum(1 for c in flat if c[1] == kind)  # noqa: E731
    first = (f"Broken copies. With `--tamper` the check makes each of these {len(flat)} broken copies, puts the changed thing in the place that the numbered lines read, runs again every line that reads that place, "
             "and has to see the line that the copy is aimed at fail (the number in brackets after each copy). No copy is run through a helper beside the lines: what fails is a numbered line.")
    kinds = (f"What is changed: in {n('input')} copies an input of the check (a score file, a list, a stored result, toy.json, the commit's text, git's answer, a network's file, {K2_FILE}, the wheel, "
             f"the stored model's file, a second run of {K2_SCRIPT}, a git state made in a temporary clone; and, added after the third review ({T26}), the brief of the commit of the rule "
             "as git shows it, git's answers on that commit, the rows of the mirror-image test made again, a second run of that test, the record as a file that cannot be read; and, "
             f"{T26F} ({T26}), the text of `{RUN_ALL}`), and the check's count from it stands "
             f"where its own number stood; in {n('own')} one of the check's own numbers after counting; in {n('json')} `calibration.json`, with the page made again from it; in {n('page')} the page alone; "
             f"in {n('layout')} the function that lays out the page, for the page and for the check's copy of it alike, which only the lines that read the page by themselves can see; "
             f"and in {n('both')} a number of `calibration.json` and the check's own number alike, as a fault in what both read would leave them, which only the line on that number can see. "
             f"Added after the third review ({T26}): in {n('rule')} a function of the rule of the mirror-image test is replaced by a wrong version of it, in the place from which line "
             f"{LINE_NO['mr_cases']} takes the functions for its made-up cases; and a copy that names `{MR_FILE}` as edited changes the file as `run` and the check read it, with every number that "
             "either makes from it formed again by its own code, unless the copy says that those numbers were left as they were. "
             f"{T26F.capitalize()} ({T26}): the functions by which the page words what stands beside the rule are replaced in that same place, from which line {LINE_NO['mrf_cases']} takes them; "
             f"and two copies change the function of `run` and the check's own function for the rule's sentence alike, which only the typed cases of line {LINE_NO['mr_cases']} can see. "
             f"{sum(1 for c in flat if c[3])} of the {len(flat)} are built so that the line they are aimed at is the only one that fails, and `--tamper` fails if another line fails with one of these.")
    groups = [f"- {g} ({len(cs)}): " + "; ".join(f"{c[0]} [{LINE_NO.get(c[2], '?')}]" for c in cs) + "." for g, cs in copies]
    return first, kinds, groups


def check_lines():
    """the numbered lines of the check, each as (name, function of the world W that gives (ok, what it says, detail if it fails))"""
    out = []
    add = lambda key, fn: out.append((key, fn))  # noqa: E731

    def scores(tag):
        def f(W):
            v = W["K"]["score_files"][tag]
            return not c_scores({tag: v}), f"score files {tag}: {v['equal']} of {v['arrays']} arrays equal the stored arrays of {v['from']} times {v['factor']}, value for value", f"largest difference {v['largest_difference']}"
        return f

    def made(name, tag):
        def f(W):
            bad = W["made"][name]
            return not bad, (f"{name}: in all {len(CI_IDS)} structures the stored pool is the points with a five-network p >= 0.5 of the scores {tag}, and placing stored q x that p greedily "
                             f"{MIN_SEP} A apart gives the stored waters in their order and their scores (within 1e-6)"), "; ".join(bad[:2])
        return f

    for t in SCORE_TAGS:
        add(f"scores:{t}", scores(t))

    def identity(W):
        bad = c_identity(W["K"]["identity"])
        return not bad, f"the list fitted on the unchanged copy of the scores ({SAME}) equals the final list ({FINAL[1]}) in every array (i, s, pool, q) of all {len(CI_IDS)} structures", ", ".join(bad)
    add("identity", identity)
    for name, tag in MADE:
        add(f"made:{name}", made(name, tag))

    def soft(W):
        bad = c_soft(W["K"]["yardstick"], W["soft"])
        return not bad, "the rows of the three final lists equal the stored rows of energy_soft.json in every value, and were scored from the same files", "; ".join(bad[:3])

    def smi(W):
        pub = W["K"]["ninesmi"]["published list"]
        bad = c_smi(pub, W["missed_row"])
        return not bad, f"the 9SMI count gives {pub['on']} of {pub['comparable']:,} for the published list of {TARGET} ({pub['new']:,} new waters), as results_cionly/missed has it", "; ".join(bad)

    def reference(W):
        K = W["K"]
        ref, bad = K["committed_reference"], [m for m, ok in K["fixed_reference_met"].items() if not ok]
        return bool(ref) and not bad, (f"the four reference values and the gap G of the six yardstick measures are those of the committed text (git show {COMMIT}:{BRIEF}, run from the repository root: "
                                       f"{leaves(ref) if ref else 0} numbers found there by the names the sentence gives the measures)"), ", ".join(bad) if ref else "the committed item does not read as six groups of four values and six gaps"

    def pilot_(W):
        p = W["K"]["pilot"]
        return p["reproduced"] is True, "the pilot's values come out again (pooled best factors, range of the 75, 19 of 75, the pool of run 1)", str(p["here"])

    def unseen(W):
        u, w = W["unseen"], W["worst"]
        return u == 75 and w <= 1e-5, f"{u} of 75 networks were trained without the structure they are judged on and carry its labels; the check's own forward pass is within {w:.1e} of the stored predictions (limit 1e-5)", ""

    def quotes(W):
        bad, c = [q for q, v in W["K"]["quotes"].items() if not v], W["committed"]
        return not bad and len(c) == len(QUOTES) and len(W["K"]["quotes"]) == len(QUOTES), f"commit {COMMIT} holds the block of expectations with {len(c)} items, and the {len(QUOTES)} quoted items are these, each found by its opening words", ", ".join(bad)

    def bands(W):
        bad = toy_bands(W["K"]["toy"])
        return not bad, "made-up data: slope of head 1 over head 3 in 1.9 to 2.1, best factor of head 1 in 0.45 to 0.55, of heads 2 and 3 in 0.9 to 1.1, Keras's loss within 1e-4 of the two-sigmoid loss (both seeds)", "; ".join(bad)

    seen = {}

    def keras_(W):
        T = W["K"]["toy"]
        key = json.dumps([T["keras"], T["backend"], T["keras_lines"]], sort_keys=True)
        if key not in seen:   # the search of the installed package, once for each content
            seen[key] = c_keras(T)
        bad = seen[key]
        return not bad, f"the Keras lines of toy.json: the installed Keras is {T['keras']}, a new search finds the same {len(T['keras_lines'])} lines, and each stands in the installed file at its number", "; ".join(bad)

    def places(W):
        G = W["K"]["group"]
        return G, G["head"] + G["dowsernn"] + [r for r in G["shown"] if r["repo"] == "dowsernn"] + G["versions"] + G["accuracy"], G["dowserpy"] + [r for r in G["shown"] if r["repo"] != "dowsernn"] + G["pipeline_acts"]["context"]

    def places_group(W):
        G, grp, _ = places(W)
        bad = c_places(grp) if G["dowsernn_read"] else ["the group's repository is not at " + W["dowsernn"]]
        return not bad, f"all {len(grp)} quoted places of the group's repository stand in its files at their line numbers", ", ".join(bad)

    def places_pipeline(W):
        G, _, pip = places(W)
        if not G["dowserpy_read"]:
            return True, f"the {len(pip)} quoted places of the pipeline: {NOT_READ}", ""
        bad = c_places(pip)
        return not bad, f"all {len(pip)} quoted places of the pipeline stand at their line numbers, " + (
            "in its files as this check reads them" if not W["pipeline_taken"] else "as run recorded them in calibration.json (--dowserpy was not given to this check: its files and the stored model are NOT read again)"), ", ".join(bad)

    def own_train(W):
        own = W["K"]["group"]["own"]
        return bool(own["softmax"] and own["loss"] and own["softmax"]["line"] < own["loss"]["line"]), "the project's own train.py pairs a softmax layer of two outputs with binary cross-entropy in build()", ""

    for k, f in (("soft", soft), ("smi", smi), ("reference", reference), ("pilot", pilot_), ("unseen", unseen), ("quotes", quotes), ("toy_bands", bands), ("keras", keras_), ("places_group", places_group),
                 ("places_pipeline", places_pipeline), ("own_train", own_train)):
        add(k, f)
    memo = []

    def claims(K):
        if not memo or memo[0][0] is not K:   # the sentences in words, once for each set of numbers
            memo[:] = [(K, {c: (what, ok) for c, what, ok in word_claims(K)})]
        return memo[0][1]

    def claim(c):
        def f(W):
            what, ok = claims(W["K"])[c]
            return bool(ok), "in words: " + what, ""
        return f

    for c in CLAIMS:
        add(f"claim:{c}", claim(c))

    def git_status(W):
        st, fl = W["status"], W["flags"]
        bad = git_outside(st) if st is not None else ["git status did not run"]
        bad += ["git ls-files -v did not run"] if fl is None else [f"git ls-files -v marks as skip-worktree or assume-unchanged: {ln}" for ln in fl]
        return not bad, ("git status shows no uncommitted change outside scripts/calibration.py and results_cionly/calibration/ (of a line for a renamed or copied file both paths count), and "
                         f"git ls-files -v marks none of the {W['tracked'] or 0:,} tracked files as skip-worktree or assume-unchanged, the marks under which git status says nothing about a changed file "
                         "(this line says nothing about what is committed: see the next two lines)"), "; ".join(bad[:4])

    def git_since_(W):
        df, log, reads = W["since"], W["since_log"], W["reads"]
        bad = git_since(df, log, reads["faults"]) if df is not None else ["git diff did not run"]
        let = [x for x in SINCE_EXEMPT if x in (df or "").split("\n") and x not in bad]
        return not bad, (f"git diff --name-only --no-renames {COMMIT} HEAD (both paths of a renamed file are among the names): of the {len([x for x in (df or '').split(chr(10)) if x.strip()])} files changed "
                         "since the expectations were committed, none is in an earlier results folder "
                         "(any water_ab/results* path outside results_cionly/calibration/; the published lists are under results_cionly/waters/), none under water_ab/model/, and none is a script "
                         f"that the measures are made with (any file under water_ab/scripts/ but this page's own two, calibration.py and {K2_SCRIPT}), with one named exemption: {len(let)} of the "
                         f"{len(SINCE_EXEMPT)} files {', '.join(x[len('water_ab/'):] for x in SINCE_EXEMPT)} are among the changed files and are let through, because git log names commit {SINCE_EXEMPT_COMMIT[:7]} "
                         "(another page's own fix round, made after this page's expectations were committed) and no other as what touched them since, and because this page reads none of them "
                         f"({len(reads['modules'])} project modules followed from this page's two scripts by their imports: none is that page's script, and none holds a string with its name but for the "
                         f"three paths in this script; of {reads['opened']:,} files opened by this process, none is one of its files)"), "; ".join(bad[:4])

    def brief_history(W):
        h, c = W["brief_history"], W["committed"]
        bad = [k for k, items in h if items and items != c] if h is not None else ["git log did not run"]
        same, gone = (sum(1 for _, items in h if items == c), sum(1 for _, items in h if not items)) if h is not None else (0, 0)
        return bool(c) and not bad, (f"the block Expectations of the brief ({BRIEF}) in the {len(h or [])} later commits that change that file: it is the committed block, item for item, in {same} of them and absent in {gone} "
                                     "(the file then holds the brief of a later task); in none is it a different block"), ", ".join(bad)

    def control(W):
        n = sum(1 for r in W["nets"] if not c_model(r))
        m = re.search(r"(\d+) of the (\d+) pass the bound that the check applies to the stored model's last layer", W["text"])
        return bool(m) and (int(m.group(1)), int(m.group(2))) == (n, len(W["nets"])), (
            f"control: the test that the stored model's last layer is held against, applied to the last layers of the project's {len(W['nets'])} networks as their files hold them: {n} pass it, "
            f"and the page says {m.group(1) + ' of the ' + m.group(2) if m else 'nothing that can be read'} (this line fails if the page's count is another, not if the count is zero)"), ""

    def forward(W):
        j, w = W["J"].get("forward_pass_largest_difference"), W["worst"]
        return isinstance(j, float) and abs(j - w) <= FORWARD_TOL and j <= 1e-5, (
            f"calibration.json's largest difference between run's forward pass and the stored predictions ({j if j is None else format(j, '.3e')}) against the check's own forward pass ({w:.3e}): "
            f"within {FORWARD_TOL:.0e} of each other, and under 1e-5"), ""

    for k, f in (("git_status", git_status), ("git_since", git_since_), ("brief_history", brief_history), ("control", control), ("forward", forward)):
        add(k, f)

    def section(what, keys):
        def f(W):
            K, J = W["K"], W["J"]
            bad = [d for k in keys for d in (differ(K[k], J[k], k) if k in J else [f"{k}: not in calibration.json"])]
            return not bad, f"calibration.json against the check's own numbers: {what} ({sum(leaves(K[k]) for k in keys):,} values)", "; ".join(bad[:3]) + (f" ... {len(bad)} in all" if len(bad) > 3 else "")
        return f

    for what, keys in SECTIONS:
        add(f"json:{keys[0]}", section(what, keys))

    def json_rest(W):
        rest = sorted(set(W["J"]) - {k for _, keys in SECTIONS for k in keys} - {"forward_pass_largest_difference", "keras2", "mirror"})
        return not rest, (f"calibration.json holds nothing that the check has not counted again (its forward pass is line {LINE_NO['forward']}, its copy of the record of Keras 2 "
                          f"line {LINE_NO['json:keras2']}, the mirror-image test line {LINE_NO['json:mirror']})"), ", ".join(rest)

    def page_json(W):
        try:
            mine = "\n".join("".join(show(x) for x in parts) for _, parts in W["page_fn"](W["J"])) + "\n"
        except (Exception, SystemExit) as e:
            mine = f"(no page: {e})"
        return mine == W["text"], "the page is the page that calibration.json gives, character for character", ""

    def page_lines(W):
        try:
            want = W["page_fn"](W["K"])
        except (Exception, SystemExit) as e:
            return False, "the page laid out from the check's own numbers", f"cannot be laid out: {e}"
        got, bad, cells, prose, fixed = page_lines_of(W["text"]), [], 0, 0, 0
        for k, (kind, parts) in enumerate(want):
            if k >= len(got):
                break
            why, n = line_fits(parts, got[k])
            cells, prose = cells + (n if kind == "row" else 0), prose + (n if kind != "row" else 0)
            fixed += len(NUMBER.findall("".join(x for x in parts if not isinstance(x, Num))))
            bad += [f"line {k + 1}: {why}"] if why else []
        bad += [f"{len(got)} lines where the check has {len(want)}"] if len(got) != len(want) else []
        return not bad, (f"every line of the page against the same line laid out from the check's own numbers: {cells:,} numbers in table cells and {prose:,} numbers in sentences are the check's "
                         f"at the printed rounding, and all other text is the same ({fixed:,} numbers stand in fixed text: see 'Not covered'); this line cannot fail unless line {LINE_NO['page_json']} "
                         "or a line of calibration.json against the check's numbers fails with it"), "; ".join(bad[:3]) + (f" ... {len(bad)} in all" if len(bad) > 3 else "")

    def tables(W):
        faults, n, ncell = table_faults(W["text"])
        return not faults and n > 0, f"all {n} tables have one sentence above ('Table N.', numbered in order), one sentence below ('What to take from it:') and rows as wide as their head ({ncell:,} cells)", "; ".join(faults[:3])

    def cells_(W):
        try:
            bad, n = key_cells(W["text"], W["K"])
        except Exception as e:   # a table that cannot be read by its labels
            bad, n = [f"cannot be read: {e!r}"], 0
        return not bad and n > 0, f"the main result tables read from the page by their row and column labels, with a mapping written a second time: {n:,} cells are the check's own numbers and words", "; ".join(bad[:3])

    def lead(W):
        ends, longest = lead_parts(W["text"])
        return 0 < ends <= LEAD_SENTENCES and 0 < longest <= LEAD_WORDS, (f"the lead has {ends} sentences (at most {LEAD_SENTENCES}), and its longest part between two full stops or semicolons has {longest} words "
                                                                          f"(at most {LEAD_WORDS})"), ""

    def calibrated(W):
        return "calibrated" not in W["text"].lower(), "the word 'calibrated' is nowhere on the page (the halved p is called halved)", ""

    def phrasings(W):
        got = page_lines_of(W["text"])
        up = [name for m, name, _ in ALL_MEASURES if m in BETTER_UP and W["K"]["rule"][m]["verdict"] == "moved up"]
        body = got[:next((k for k, ln in enumerate(got) if ln.startswith("## 8.")), len(got))]   # section 8 describes this very line
        said = sorted({ph for ln in body if not ln.startswith(">") for ph in PHRASINGS if ph in ln.lower()})
        return bool(said) == bool(up), (f"a test of phrasings, not of the claim: none of {len(PHRASINGS)} phrasings that would claim a better list ({', '.join(repr(x) for x in PHRASINGS)}) stands outside the quoted block "
                                        "(and outside section 8, which describes the check) unless a measure moved up by the rule" + (f" (moved up: {', '.join(up)})" if up else " (none moved up; none is on the page)")), ", ".join(said)

    def copies(W):
        C, makers, text = W["copies"], W["makers"], W["text"]
        flat = [c for _, cs in C for c in cs]
        names = [c[0] for c in flat]
        bad = [f"listed twice: {n}" for n in sorted({n for n in names if names.count(n) > 1})]
        bad += [f"no maker for: {n}" for n in names if n not in makers] + [f"a maker that is not listed: {n}" for n in sorted(makers) if n not in names]
        bad += [f"{c[0]}: aimed at {c[2]!r}, which is no numbered line" for c in flat if c[2] not in LINE_KEYS] + [f"{c[0]}: aimed at a line that cannot fail on its own" for c in flat if c[2] in DEPENDENT]
        bad += [f"{c[0]}: {c[1]!r} is no kind of change" for c in flat if c[1] not in KINDS]
        first, kinds, groups = copies_text(C)
        got = page_lines_of(text)
        bad += [f"not on the page: {x[:60]}" for x in [first, kinds] + groups if x not in got]
        listed = [ln for ln in got if re.match(r"- .* \(\d+\): .* \[\d+\]\.$", ln)]
        bad += [f"the page lists {len(listed)} groups of copies, the script has {len(groups)}"] if len(listed) != len(groups) else []
        m = re.search(r"makes each of these (\d+) broken copies", text)
        bad += [] if m and int(m.group(1)) == len(makers) == len(flat) else [f"the page says {m.group(1) if m else 'no number of'} copies; {len(flat)} are listed and {len(makers)} have a maker"]
        return not bad, (f"the {len(flat)} broken copies that the page names in {len(C)} groups are the {len(makers)} that --tamper makes: each has a maker and each maker is listed, each is aimed at one of the "
                         f"{len(LINE_KEYS)} numbered lines (its number stands on the page), none at a line that cannot fail on its own, and the page's count is this count"), "; ".join(bad[:3])

    for k, f in (("json_rest", json_rest), ("page_json", page_json), ("page_lines", page_lines), ("tables", tables), ("key_cells", cells_), ("lead", lead), ("calibrated", calibrated), ("phrasings", phrasings),
                 ("copies", copies)):
        add(k, f)

    # ---- the record of Keras 2.10.0 (keras2.json), added after the second review (T-24): tested as stored, and made again where the check was given the means
    rec = lambda W: (W["K"]["keras2"] or {}).get("record")  # noqa: E731
    more = lambda bad: "; ".join(bad[:3]) + (f" ... {len(bad)} in all" if len(bad) > 3 else "")  # noqa: E731
    near = lambda got, want, tol: abs(got - want) <= tol  # noqa: E731
    largest = lambda xs: max(xs) if xs else 0.0  # noqa: E731

    def json_keras2(W):
        k, j = W["K"]["keras2"], W["J"].get("keras2")
        if k is None and j is None:
            return True, f"calibration.json's copy of the record of Keras 2: {NO_K2}, and calibration.json holds none", ""
        if k is None or j is None:
            return False, "calibration.json's copy of the record of Keras 2", f"only {'calibration.json' if k is None else 'the output folder'} holds the record"
        bad = [] if k == j else (differ(k, j, "keras2") or ["a number differs by less than the other lines allow; this line asks for the same value"])
        return not bad, (f"calibration.json's copy of the record of Keras 2 is {K2_FILE} as it stands in the output folder, value for value ({leaves(k['record']):,} values); the checksums of the made-up points are "
                         f"those of the check's own generator; and the step counts of the project's {k['own_steps']['networks']} networks are the check's own ({k['own_steps']['lowest']:,} to "
                         f"{k['own_steps']['highest']:,}; in {k['own_steps']['epochs_times_batches']} the count is the epochs of the training record times the batches of an epoch)"), more(bad)

    def k2_form(W):
        R, sm = rec(W), W["K"]["group"]["stored_model"]
        if R is None:
            return True, f"the record of Keras 2, its form and its version: {NO_K2}", ""
        bad = [] if tuple(R) == K2_KEYS else [f"its parts are {list(R)}"]
        v, want = R["versions"]["keras"], R["wanted"]
        bad += [] if v == want["keras"] and want["any_version"] is False and want["stored_model_records"] in (None, v) else [f"written by Keras {v}; wanted {want}"]
        bad += [] if not sm or sm["keras_version"] == v else [f"the stored model's file records Keras {sm['keras_version']}, the record was written by {v}"]
        bad += [] if R["backend"] == W["K"]["toy"]["backend"] else [f"backend {R['backend']}"]
        TY, F = R["toy"], R["fresh"]
        bad += [] if TY["settings"] == TOY == W["K"]["toy"]["settings"] else ["the settings of its made-up data are not those of this script and of toy.json"]
        bad += [] if TY["heads"] == {h: HEADS[h] for h in K2_HEADS} == {h: W["K"]["toy"]["heads"][h] for h in K2_HEADS} else ["its pairings are not the first two of this script and of toy.json"]
        spe = re.search(r"steps_per_execution=(\d+)", open(os.path.join(HERE, "train.py")).read())
        bad += [] if spe and TY["steps_per_execution"] == int(spe.group(1)) else [f"{TY['steps_per_execution']} steps in one call; train.py has {spe and spe.group(1)}"]
        want_rows = [(s_, h, {"1": "binary_crossentropy", "2": "categorical_crossentropy"}[h]) for s_ in TOY["seeds"] for h in K2_HEADS]
        bad += [] if [(r["seed"], r["head"], r["loss"]) for r in TY["rows"]] == want_rows and all(r["last_layer"] == 'Dense(2, activation="softmax")' for r in TY["rows"]) else ["its rows are not the seeds and pairings in order"]
        S = F["settings"]
        units = [S["hidden_dim"] // 2 ** k for k in range(S["num_of_layers"] - 1)] + [2]
        bad += [] if [(x["class"], x["units"], x["activation"]) for x in F["layers"]] == [("Dense", u, "relu") for u in units[:-1]] + [("Dense", 2, "softmax")] else ["the untrained network's layers are not build_NN's"]
        bad += [] if (F["compile"]["loss"], F["compile"]["optimizer"], F["compile"]["metrics"], F["compile"]["learning_rate"], S["learning_rate"]) == ("binary_crossentropy", "Adam", ["accuracy"], 0, 0) else ["its compile call is not build_NN's"]
        bad += [] if list(F["keras"]) == list(F["control"]["keras"]) == ["graph", "eager"] else ["the modes are not graph and eager"]
        bad += [] if [w["written"] for w in F["ways"]] == [w[0] for w in K2_WAYS] and all(list(w["evaluate"]) == ["graph", "eager"] and isinstance(w["softmax_is_a_layer_of_its_own"], bool)
                                                                                 and isinstance(w["made_by_keras_softmax_function"], bool) for w in F["ways"]) else ["the ways of writing the last layer are not the six in their order"]
        SN = R["saved_names"]
        bad += [] if tuple(c["case"] for c in SN["cases"]) == tuple(k for k, _ in K2_SAVED) and all(c["with_prefix"] == sum(n.startswith(SN["prefix"]) for n in c["names"]) and type(c["steps"]) is int
                                                                                           for c in SN["cases"]) else [f"the test of saved names does not read as {len(K2_SAVED)} cases with their counts"]
        return not bad, (f"{K2_FILE} as stored, its form and its version: it holds {len(K2_KEYS)} parts in their order; it was written by Keras {v}, the version it was written for and "
                         + (f"the version the stored model's file records ({sm['keras_version']})" if sm else "(the stored model's file was not read in this run)") + ", without --any-version; its made-up data have the "
                         f"settings, seeds and first two pairings of this script and of toy.json, and {TY['steps_per_execution']} steps in one call as train.py; the untrained network has the layers and the compile "
                         f"call that build_NN gives for its recorded arguments, in graph and in eager mode; the {len(K2_WAYS)} ways of writing the last layer and the {len(K2_SAVED)} cases of the test of saved names are those "
                         "this check names, in their order"), more(bad)

    def k2_lines(W):
        R, wh = rec(W), W["wheel"]
        if R is None:
            return True, f"the quoted lines of Keras 2: {NO_K2}", ""
        rows, WR = R["lines"]["rows"], R["lines"]["wheel"]
        bad = [] if len(rows) == len(K2_LINE_WORDS) and all(r["function"] == fn and r["text"] and word in r["text"] and r["file"] and r["line"] and r["sha256"] for r, (fn, word, _) in zip(rows, K2_LINE_WORDS)) \
            else ["the rows are not the lines this check expects, each found"]
        bad += [f"line {r['line']}: the record says it does {r['what']!r}; this check's table has {what!r}" for r, (_, _, what) in zip(rows, K2_LINE_WORDS) if r["what"] != what]
        bad += [f"line {r['line']}: the record does not say that it is the first line of its function with that text" for r in rows if r.get("first_in_function") is not True]
        bad += [] if WR is None or (WR["sha256"] == WR["sha256_typed"] == K2_WHEEL_SHA256 and WR["is_typed"] is True and all(f and f["as_installed"] is True for f in WR["files"].values())
                                    and set(WR["files"]) == {r["file"] for r in rows}) else ["the record's own comparison with the wheel does not say: the typed digest, every file as installed"]
        if wh is not None:
            bad += [] if wh["sha256"] == K2_WHEEL_SHA256 else [f"the wheel given has sha256 {wh['sha256'][:12]}..., not the digest typed in this script"]
            bad += [] if WR is not None and (WR["name"], WR["bytes"], WR["sha256"]) == (wh["name"], wh["bytes"], wh["sha256"]) else ["the record does not name this wheel with its size and sha256"]
            for r in rows:
                f = wh["files"].get(r["file"])
                if not f or f["sha256"] != r["sha256"]:
                    bad.append(f"{r['file']}: the file inside the wheel has not the recorded sha256")
                    continue
                src, k = f["lines"], r["line"] or 0
                heads = [(j, m.group(1)) for j, ln in enumerate(src[:max(k - 1, 0)], 1) for m in [re.match(r"def (\w+)\(", ln)] if m]
                bad += [] if 0 < k <= len(src) and src[k - 1].strip() == r["text"] and heads and heads[-1][1] == r["function"] else [f"{r['file']}:{k} is not {r['text']!r} inside def {r['function']}"]
                twin = [j for j in range(heads[-1][0], k) if src[j - 1].strip() == r["text"]] if heads and 0 < k <= len(src) else []
                bad += [f"{r['file']}:{k} is not the first line with that text in def {r['function']}: line {twin[0]} has it too"] if twin else []
        return not bad, (f"the {len(rows)} quoted lines of Keras {R['versions']['keras']} as {K2_FILE} stores them: each is the line this check expects (its function and its words, typed a second time), with its "
                         "file, its number and the sha256 of its file, and what the record says each line does is, word for word, the text of this check's own table" + (f"; held against the wheel {wh['name']} ({wh['bytes']:,} bytes), whose sha256 is the digest typed in this script and the one the record "
                         f"names: each of the {len(wh['files'])} files inside it has the recorded sha256, each line stands at its number, the nearest def above it is its function, and no line between that def and it has "
                         "the same text" if wh is not None else
                         "; NOT tested against the wheel (--keras2-wheel was not given): what the record says of its own comparison with the wheel is only held against the typed digest")), more(bad)

    def k2_fresh(W):
        R = rec(W)
        if R is None:
            return True, f"the direct test of Keras 2, worked out again: {NO_K2}", ""
        F = R["fresh"]
        x, y = k_k2_batch(F["settings"])
        mine = k_k2_hand(k_k2_raw(F["weights"], x), y)
        bad = [] if k_k2_sha(x, y) == F["inputs_sha256"] else ["the batch made again has another checksum"]
        bad += [f"{k}: by hand {F['by_hand'].get(k)!r}, the check has {mine[k]!r}" for k in mine if not (k in F["by_hand"] and near(F["by_hand"][k], mine[k], K2_HAND))] + ([] if set(mine) == set(F["by_hand"]) else ["other losses by hand than three"])
        bad += [] if F["clipped_points"] == k_k2_clipped(k_k2_raw(F["weights"], x)) else [f"the clip changes p at {F['clipped_points']} points; the check counts {k_k2_clipped(k_k2_raw(F['weights'], x))}"]
        own = [(f"{mode} {c}", r[c]) for mode, r in F["keras"].items() for c in ("evaluate", "train_on_batch", "fit")] + \
              [(f"written {w['written']}, {mode}", v) for w in F["ways"] if w["made_by_keras_softmax_function"] is True for mode, v in w["evaluate"].items()]
        ctl = [(f"control, {mode} {c}", r[c]) for mode, r in F["control"]["keras"].items() for c in ("evaluate", "train_on_batch", "fit")] + \
              [(f"written {w['written']}, {mode}", v) for w in F["ways"] if w["made_by_keras_softmax_function"] is not True for mode, v in w["evaluate"].items()]
        t_raw, t_p = k2_tol(mine["sigmoid_each"], "raw"), k2_tol(mine["softmax_binary"], "probabilities")
        bad += [f"{n}: {v!r} is not the loss with a sigmoid on each raw output ({mine['sigmoid_each']!r})" for n, v in own if not near(v, mine["sigmoid_each"], t_raw)]
        bad += [f"{n}: {v!r} is within {K2_APART} of a loss worked out from p" for n, v in own if min(abs(v - mine["softmax_binary"]), abs(v - mine["cross_entropy_p"])) <= K2_APART]
        bad += [f"{n}: {v!r} is not the loss from the two softmax probabilities ({mine['softmax_binary']!r})" for n, v in ctl if not near(v, mine["softmax_binary"], t_p)]
        bad += [f"{n}: {v!r} is within {K2_APART} of the loss with a sigmoid on each raw output" for n, v in ctl if abs(v - mine["sigmoid_each"]) <= K2_APART]
        bad += [] if all(w["weights_of_the_first_network"] is True for w in F["ways"]) else ["a way of writing the last layer did not have the weights of the first network"]
        flags = [F["same_weights_in_both_modes"]] + [r[f] for r in F["keras"].values() for f in ("weights_unchanged",)] + [r[f] for r in F["control"]["keras"].values() for f in ("weights_unchanged", "weights_of_the_first_network")]
        bad += [] if all(f is True for f in flags) else ["a flag on the weights is not true"]
        return not bad, (f"the direct test of {K2_FILE}, worked out again from its stored weights and its batch made again ({F['settings']['points']} points; the checksum is the recorded one): the three losses by hand are the "
                         f"check's own within {K2_HAND:.0e}, and the clip changes p at the recorded number of points; Keras's own {len(own)} losses where its own softmax function made the output (the first network's "
                         f"and those of {sum(1 for w in F['ways'] if w['made_by_keras_softmax_function'] is True)} ways of writing the last layer) lie within {K2_SPACINGS['raw']} spacings of float32 "
                         f"({t_raw:.1e}) of the check's loss with a sigmoid on each raw output (largest difference {largest([k2_spacings(v, mine['sigmoid_each']) for _, v in own]):.2f} spacings) and more than "
                         f"{K2_APART} from both losses worked out from p; the {len(ctl)} losses where another softmax made it (the control's and those of the other ways) lie within {K2_SPACINGS['probabilities']} "
                         f"spacings ({t_p:.1e}) of the check's loss by Keras's formula from the two softmax probabilities (largest difference {largest([k2_spacings(v, mine['softmax_binary']) for _, v in ctl]):.2f} "
                         f"spacings; float32, the clip and Keras's constant {K2_EPS:.0e} come in) and more than {K2_APART} from the loss with a sigmoid on each raw output; "
                         f"all {len(flags) + len(F['ways'])} flags on the weights are true"), more(bad)

    def k2_toy(W):
        R = rec(W)
        if R is None:
            return True, f"the made-up data under Keras 2, worked out again: {NO_K2}", ""
        TY, bad, n, sp = R["toy"], [], 0, []
        for s_ in TOY["seeds"]:
            xtr, ytr, xte, yte = k_k2_points(s_)
            bad += [] if TY["data_sha256"].get(str(s_)) == k_k2_sha(xtr, ytr, xte, yte) else [f"seed {s_}: the record's points are not the check's"]
            y64 = yte.astype(np.float64)
            bad += differ({"n": int(yte.size), "share": float(y64.sum() / y64.size), "ce_true": k_ce(y64, xte[:, 0].astype(np.float64))}, TY["fresh"].get(str(s_)), f"fresh/{s_}")
            for r in (r for r in TY["rows"] if r["seed"] == s_):
                mine = k_k2_toy_row(r, xte, yte)
                bad += differ(mine, {k: r[k] for k in mine}, f"seed {s_} head {r['head']}")
                n += leaves(mine)
                hand_ = mine["two_sigmoid_ce"] if r["head"] == "1" else mine["ce_output"]
                sp.append(k2_spacings(r["keras_loss"], hand_))
                bad += [] if near(r["keras_loss"], hand_, k2_tol(hand_, "raw")) else [f"seed {s_} head {r['head']}: Keras's own loss {r['keras_loss']!r} is not the loss by hand {hand_!r}"]
                bad += [] if r["head"] != "1" or abs(r["keras_loss"] - mine["ce_output"]) > K2_APART else [f"seed {s_} head 1: Keras's own loss is within {K2_APART} of the cross-entropy of p"]
                bad += [] if r["max_abs_output_minus_sigmoid_of_log_odds"] <= K2_OUT else [f"seed {s_} head {r['head']}: the network's output is not the sigmoid of its log-odds"]
        return not bad, (f"the made-up data of {K2_FILE}, worked out again from the stored trained weights and the check's own points (their checksums are the recorded ones): {n} measures of the {len(TY['rows'])} rows "
                         "(slope, cross-entropies, best factor, the two raw outputs, the pair sums of the last layer at the start and at the end) are the check's own within 1e-06 (a best factor "
                         f"{TOL_T}); Keras's own loss is within {K2_SPACINGS['raw']} spacings of float32 at the value of the check's mean of the two per-output sigmoid losses under the first pairing, and more than "
                         f"{K2_APART} from the cross-entropy of p; under the matching loss it is within as many spacings of the cross-entropy of p (largest difference {largest(sp):.2f} spacings); and the "
                         f"output that the record gives for each trained network is the sigmoid of its log-odds within {K2_OUT:.0e}"), more(bad)

    def k2_model(W):
        R, sm, mf = rec(W), W["K"]["group"]["stored_model"], W["k2_model_file"]
        if R is None or not R["stored_model"]:
            return True, "the stored model under Keras 2: " + (NO_K2 if R is None else NO_K2_MODEL), ""
        M = R["stored_model"]
        dense = [{k: x[k] for k in ("class", "units", "activation")} for x in M["layers"] if x["class"] == "Dense"]
        bad = [] if not sm or (M["sha256"], M["keras_version"], M["loss"], dense) == (sm["sha256"], sm["keras_version"], sm["loss"], sm["layers"]) else ["the record's file is not the stored model this page reads (sha256, version, loss, layers)"]
        bad += [] if M["file"] == MODEL_FILE and M["loaded"] is True and M["not_plain"] == [] and M["weights_as_in_file"] is True and M["loss_after_loading"] == M["loss"] and M["evaluate_names"][:1] == ["loss"] and \
            (M["optimizer_after_loading"]["class"], M["optimizer_after_loading"]["learning_rate"]) == (M["optimizer"]["class"], M["optimizer"]["learning_rate"]) else \
            ["not: loaded, nothing but plain layers, the weights of the file, the loss and the optimizer of the file"]
        bad += [] if M["predict_minus_softmax_max_abs"] <= K2_PREDICT else [f"predict is {M['predict_minus_softmax_max_abs']:.1e} from the softmax of the raw outputs"]
        bad += [] if len(M["predictions"]) == M["settings"]["points"] and all(len(q) == 2 for q in M["predictions"]) else ["the stored predictions are not one pair for each made-up input"]
        bad += [] if M["last_layer_made_by_keras_softmax_function"] is True else ["the loaded model's last layer is not said to be made by Keras's own softmax function"]
        bad += [] if M["stand_ins"] and set(M["stand_ins"]) <= {m["class"] for m in M["metrics"]} else ["the stand-ins are not metric classes of the record"]
        hand, again = M["by_hand"], ""
        if mf is not None:
            S = M["settings"]
            x, y = k_k2_batch(S)
            mine = k_k2_hand(k_k2_raw(mf["weights"], x), y)
            bad += [] if k_k2_sha(x, y) == M["inputs_sha256"] and S["input_dim"] == len(mf["weights"][0]) else ["the inputs made again are not the recorded ones"]
            z = k_k2_raw(mf["weights"], x)
            bad += [f"{k}: by hand {hand.get(k)!r}, the check has {mine[k]!r}" for k in mine if not (k in hand and near(hand[k], mine[k], K2_HAND))]
            bad += [] if M["clipped_points"] == k_k2_clipped(z) else [f"the clip changes p at {M['clipped_points']} points; the check counts {k_k2_clipped(z)}"]
            p1 = 1.0 / (1.0 + np.exp(-(z[:, 0] - z[:, 1])))   # the check's own softmax of two raw outputs
            far = float(np.abs(np.asarray(M["predictions"], np.float64) - np.stack([p1, 1.0 - p1], 1)).max()) if len(M["predictions"]) == len(z) else float("nan")
            bad += [] if near(M["predict_minus_softmax_max_abs"], far, K2_HAND) else [f"predict against the softmax: the record says {M['predict_minus_softmax_max_abs']!r}, the stored predictions give {far!r}"]
            bad += [] if (M["optimizer"]["steps"], sorted(M["optimizer"]["names"] or [])) == (mf["steps"], mf["names"]) else [f"the file's optimizer record: {mf['steps']} steps and {len(mf['names'])} names, not as recorded"]
            bad += [] if mf["learning_rate"] is not None and M["optimizer"]["learning_rate"] == mf["learning_rate"] else [f"the file's training record has the learning rate {mf['learning_rate']!r}, the record {M['optimizer']['learning_rate']!r}"]
            bad += [] if sorted({m["class"] for m in M["metrics"]}) == mf["metric_classes"] else [f"the file's metric classes are {mf['metric_classes']}"]
            hand, again = mine, (f"; worked out again from the file (its weights, its optimizer record of {mf['steps']:,} steps and {len(mf['names'])} names, the learning rate of its training record "
                                 f"({mf['learning_rate']!r}, which the record has to give to the last digit), its metric classes, all read by walking the file with h5py): the three losses by hand are the check's "
                                 f"own within {K2_HAND:.0e}, the clip changes p at {k_k2_clipped(z)} of the {len(z)} inputs as recorded, and the largest difference of the stored predictions from the check's own "
                                 f"softmax of the raw outputs is the recorded one ({far:.2e})")
        t_raw = k2_tol(hand["sigmoid_each"], "raw")
        bad += [] if near(M["evaluate"], hand["sigmoid_each"], t_raw) else [f"Keras's own loss {M['evaluate']!r} is not the loss with a sigmoid on each raw output ({hand['sigmoid_each']!r})"]
        bad += [] if min(abs(M["evaluate"] - hand["softmax_binary"]), abs(M["evaluate"] - hand["cross_entropy_p"])) > K2_APART else ["Keras's own loss is near a loss worked out from p"]
        bad += [] if near(M["evaluate_categorical"], hand["cross_entropy_p"], k2_tol(hand["cross_entropy_p"], "raw")) else \
            [f"Keras's own categorical cross-entropy {M['evaluate_categorical']!r} is not the cross-entropy of p without a clip ({hand['cross_entropy_p']!r})"]
        return not bad, (f"the stored model in {K2_FILE}: " + ("its file is the one this page reads (sha256, version, loss, layers); " if sm else "") + "it was loaded after its record showed nothing but plain layers, with the "
                         f"weights, the loss and the optimizer of the file; Keras's own loss lies within {K2_SPACINGS['raw']} spacings of float32 ({t_raw:.1e}) of the loss with a sigmoid on each raw output "
                         f"(difference {k2_spacings(M['evaluate'], hand['sigmoid_each']):.2f} spacings) and more than {K2_APART} from both losses worked out from p; its own loss with categorical cross-entropy "
                         f"lies within as many spacings of the cross-entropy of p without a clip ({k2_spacings(M['evaluate_categorical'], hand['cross_entropy_p']):.2f}); predict is the softmax of the raw outputs "
                         f"within {K2_PREDICT:.0e}" +
                         (again or "; NOT worked out again from the file: this check was not given --dowserpy, so the losses by hand, the number of points the clip changes, the difference of the stored "
                          "predictions from the softmax and the stored learning rate are those of the record")), more(bad)

    def k2_search(W):
        R, mine = rec(W), W["k2_found"]
        if R is None or not R["search"]:
            return True, "the search for the metric names: " + (NO_K2 if R is None else NO_K2_MODEL), ""
        S, bad, said = R["search"], [], []
        bad += [] if S["names"] == R["stored_model"]["stand_ins"] else ["the names searched are not the stand-ins"]
        for k, what in (("dowsernn", "the group's repository"), ("dowserpy", "the pipeline's folder")):
            if S[k] is None:
                said.append(f"{what}: not searched by the record")
            elif mine[k] is None:
                said.append(f"{what}: {S[k]['files']} files, found in {len(S[k]['found_in'])}, NOT searched again (the folder was not given to this check)")
            else:
                bad += [] if mine[k] == S[k] else [f"{what}: the check finds {mine[k]['files']} files and the names in {[f['file'] for f in mine[k]['found_in']]}"]
                said.append(f"{what}: {mine[k]['files']} files, found in {len(mine[k]['found_in'])}")
        return not bad, f"the search for {', '.join(S['names'])} as text, made again with the check's own walk of the folders, gives what {K2_FILE} stores: " + "; ".join(said), more(bad)

    def k2_script(W):
        R, sf = rec(W), W["k2_script_file"]
        if R is None or not R["group_script"]:
            return True, "the group's present script: " + (NO_K2 if R is None else "NOT tested: the record holds no reading of it"), ""
        G, bad = R["group_script"], []
        if sf is None:
            return False, "the group's present script", "the check cannot read train_model.py in the group's repository"
        src = sf["lines"]
        bad += [] if G["sha256"] == sf["sha256"] else ["the file has another sha256 than the record"]
        bad += [] if [r["key"] for r in G["rows"]] == [k for k, _ in K2_SCRIPT_WORDS] else ["the rows are not the ones this check expects"]
        for r, (key, word) in zip(G["rows"], K2_SCRIPT_WORDS):
            at = [k for k, ln in enumerate(src, 1) if word in ln]
            bad += [] if at == r["found_at"] == [r["line"]] and src[r["line"] - 1].strip() == r["text"] and (r["value"] is None or r["value"] in r["text"]) else [f"{key}: the check finds it at {at}, the record at {r['found_at']}"]
        call, tr = next(r["line"] for r in G["rows"] if r["key"] == "load"), G["try"]
        ind = lambda ln: len(ln) - len(ln.lstrip())  # noqa: E731
        above = next((k for k in range(call - 1, 0, -1) if src[k - 1].strip() and ind(src[k - 1]) < ind(src[call - 1])), None)
        below = [k for k in range(call + 1, len(src) + 1) if src[k - 1].strip() and ind(src[k - 1]) <= ind(src[above - 1])] if above else []
        handlers = []
        for k in below:
            if not src[k - 1].strip().startswith("except"):
                break
            handlers.append({"line": k, "text": src[k - 1].strip(), "catches": src[k - 1].strip()[len("except"):].rstrip(":").strip() or None})
            below = [j for j in below if j > k and ind(src[j - 1]) <= ind(src[above - 1])]
        bad += [] if tr and above and (tr["line"], tr["text"]) == (above, src[above - 1].strip()) == (above, "try:") and tr["handlers"] == handlers[:1] == handlers else \
            [f"the try statement around line {call}: the check finds it at {above} with handlers {handlers}"]
        bad += [] if G["data"] == sf["data"] and sf["data"]["files"] > 0 else [f"the script's input files: the record has {G['data']}, the check reads {sf['data']}"]
        return not bad, (f"the group's present train_model.py as {K2_FILE} quotes it, read again by the check (the same sha256): each of the {len(G['rows'])} quoted lines stands once in the file, at its number "
                         f"({', '.join(str(r['line']) for r in G['rows'])}), found by words typed a second time; the line that loads a model (line {call}) stands under the try of line {above}, whose only "
                         f"handler is line {handlers[0]['line'] if handlers else '?'} ({handlers[0]['text'] if handlers else '?'}); the {sf['data']['files']} files of the group's data folder whose names end as the script's "
                         f"X_file line says have {' or '.join(str(c) for c in sf['data']['columns'])} columns, read from their headers. What Keras 2 does when load_model is asked of its saving is in the record and is "
                         f"made again only by line {LINE_NO['k2_again']}"), more(bad)

    def k2_again(W):
        R, A = rec(W), W["k2_again"]
        if R is None:
            return True, f"{K2_SCRIPT} run again: {NO_K2}", ""
        if A is None:
            return True, (f"{K2_SCRIPT} run again: NOT RUN (--keras2-python was not given): {K2_FILE} is tested as stored by the lines above, and nothing of Keras 2 is made again in this check"), ""
        if "failed" in A:
            return False, f"{K2_SCRIPT} run again by the interpreter of --keras2-python", f"it did not write {K2_FILE}: {A['failed']}"
        given = W["k2_given"]
        bad, st = k2_again_faults(R, A, given)
        left = [w for w, ok in (("the wheel", given["wheel"]), ("the stored model and the search", given["dowserpy"])) if not ok]
        return not bad, (f"{K2_SCRIPT} run again by the interpreter of --keras2-python into a temporary folder and held against {K2_FILE}: {st['n']:,} values compared" +
                         (f" (NOT made again: {' and '.join(left)}, which this check was not given)" if left else "") + "; every value has to be equal, words, whole numbers, flags and every number to its "
                         "last digit, with no tolerance: " + ("all are equal" if not bad else f"{st['differ']:,} of them differ, and the largest difference between two numbers is {st['largest']:.1e}; "
                         "on another machine or with other builds of the packages the last digits of the numbers that Keras makes can differ, and this line then fails with small differences")), more(bad)

    for k, f in (("json:keras2", json_keras2), ("k2_form", k2_form), ("k2_lines", k2_lines), ("k2_fresh", k2_fresh), ("k2_toy", k2_toy), ("k2_model", k2_model), ("k2_search", k2_search),
                 ("k2_script", k2_script), ("k2_again", k2_again)):
        add(k, f)
    for c in CLAIMS_K2:
        add(f"claim:{c}", claim(c))

    # ---- the mirror-image test (mirror.json), added after the third review (T-26): tested as stored, and trained again where the check was given the interpreter
    mrec = lambda W: (W["K"]["mirror"] or {}).get("record")  # noqa: E731
    mr_bad = lambda W: f"{MR_FILE} of the output folder cannot be read as the record of the test ({W['mr_bad']})"  # noqa: E731
    no_mr = lambda W: f"NOT tested: {mr_bad(W)}; line {LINE_NO['mr_form']} fails on that" if W["mr_bad"] else NO_MR  # noqa: E731

    def json_mirror(W):
        k, j = W["K"]["mirror"], W["J"].get("mirror")
        if W["mr_bad"]:
            return False, "calibration.json's part on the mirror-image test", mr_bad(W)
        if k is None and j is None:
            return True, f"calibration.json's part on the mirror-image test: {NO_MR}, and calibration.json holds none", ""
        if k is None or j is None:
            return False, "calibration.json's part on the mirror-image test", f"only {'calibration.json' if k is None else 'the output folder'} holds the record"
        bad = [] if k == j else (differ(k, j, "mirror") or ["a number differs by less than the other lines allow; this line asks for the same value"])
        made = sum(leaves(v) for key, v in k.items() if key != "record")
        return not bad, (f"calibration.json's part on the mirror-image test against the check's own: its copy of {MR_FILE} is the file as it stands in the output folder, value for value "
                         f"({leaves(k['record']):,} values), and what the rule makes of it is the check's own, formed by code of its own from the stored float32 weights ({made:,} values: for each run "
                         "the largest pair sum at every reading and the figures of its last layer, the count of each arm, S1 to S4, the sentence, the stored model's figures, the pilot in short, "
                         "the rule's items from the commit; and, added after the fourth review, the same figures for the runs of the two arms beside the plan, what stands beside the rule "
                         "(the seeds of each arm that pass at each reading and what is counted from them) and the figures of the brief's pilot from the commit); every value has to be equal, "
                         "with no tolerance"), more(bad)

    def mr_form(W):
        R = mrec(W)
        if W["mr_bad"]:
            return False, "the record of the mirror-image test, its form", mr_bad(W)
        if R is None:
            return True, f"the record of the mirror-image test, its form: {NO_MR}", ""
        try:
            bad, n = k_mr_form(R, W["K"]["group"]["stored_model"])
        except (KeyError, TypeError, IndexError, AttributeError) as e:
            bad, n = [f"it cannot be read as the plan's record: {e!r}"], 0
        C, plan = MR_COUNTS, MR_PLAN
        return not bad, (f"{MR_FILE} has the form of the plan typed in this script: written by Keras {K_MR_KERAS}, the full version; {len(plan['arms'])} arms with the seeds {', '.join(str(x) for x in plan['seeds'])} and a pilot of "
                         f"{len(plan['pilot']['runs'])} runs, in the plan's order and with its readings; {C['kept_rows']:,} rows kept of {C['rows']:,} ({C['water_rows']:,} water rows and {C['empty_rows_kept']:,} "
                         f"empty rows); and at each of its {n} readings the optimizer's step count is the epoch times {C['steps_per_epoch']}, the rate read back from the optimizer is the plan's "
                         f"({plan['rate']:.4f}, and {plan['rate_low']:.5f} from the first epoch after the switch, each as a float32), a loss stands from the first epoch on, the weights are float32 values, "
                         "and each share of rows is the stored number of rows over the rows kept; added after the fourth review: beside the plan the record holds the two arms "
                         f"{' and '.join(MR_EXTRA)} with the same seeds, as this script types them and as the brief of that round describes them (arm L: the first pairing, scaled inputs, "
                         f"{MR_EXTRA['L']['epochs']:,} epochs, the lowered rate from the first epoch on; arm U: arm A's schedule with unscaled inputs), read at arm A's epochs and tested like the "
                         "runs of the plan"), more(bad)

    def mr_sums(W):
        R = mrec(W)
        if R is None:
            return True, f"the sums of {MR_FILE}: {no_mr(W)}", ""
        bad, n = k_mr_sums(R)
        rd = sum(len(r["readings"]) for r in R["runs"] + R["pilot"] + R["extra"]["runs"])
        return not bad, (f"every sum that {MR_FILE} stores beside the weights is the sum of the stored float32 weights, formed again in plain floats: {n:,} values at {rd} readings (four pair sums, "
                         "the sum of the two biases, the largest weight, and each pair sum in float32 spacings of its larger weight), each equal to the last digit; and at every reading the check's "
                         "own bound says what the test of the stored model's last layer says (c_model, given the reading's two columns); the runs of the two arms beside the plan are among them "
                         "(added after the fourth review)"), more(bad)

    def mr_equal(W):
        R = mrec(W)
        if R is None:
            return True, f"what has to be equal in {MR_FILE} by construction: {no_mr(W)}", ""
        bad, n = k_mr_equal(R)
        return not bad, (f"what has to be equal by construction is equal, value for value: with the same seed arm B is arm A at every reading up to the epoch at which its rate is lowered "
                         f"({n['B']} readings), arm C is arm A at every reading that both have before its rate is lowered ({n['C']} readings), arm M starts from arm A's weights "
                         f"({n['M']} readings), and the runs of the pilot start from one last layer; added after the fourth review: arm L starts from arm A's first reading "
                         f"({n['L']} readings) and arm U from arm A's last layer ({n['U']} readings; its inputs are others, so the rows on which its units are active are not arm A's). "
                         "So the twelve networks of the rule, and the six beside it, are three starts"), more(bad)

    def mr_rule(W):
        MRk = W["K"]["mirror"]
        if MRk is None:
            return True, f"the counts, S1 to S4 and the sentence of the mirror-image test: {no_mr(W)}", ""
        R = MRk["record"]
        mine = json.loads(json.dumps(k_mr_rule(R, MRk.get("stored_model"), W["mr_fns"]["own_sentence"])))   # the stored model's figures from the copy of its last layer that this part holds
        bad = [f"{key}: not what the stored weights give" for key in mine if mine[key] != MRk.get(key)]
        m_runs = [r for r in R["runs"] if r["arm"] == "M"]
        far = [abs((u + v) - (u0 + v0)) for r in m_runs for x in r["readings"] for (u, v), (u0, v0) in zip(x["kernel"], r["readings"][0]["kernel"])]
        s4 = mine["rule"]["S4"]
        bad += [] if s4["holds"] == (s4["pass"] == 0 and max(far) <= 0.001) and s4["furthest_from_start"] == max(far) else ["S4 is not what the readings of arm M give"]
        count = ", ".join(f"arm {k} {v['pass']} of {v['seeds']}" for k, v in mine["arms"].items())
        return not bad, ("the counts, the verdicts and the sentence, formed again in this line from the stored weights and held against the numbers that the page is laid out from: seeds that pass "
                         f"the bound at their last reading, {count}; S1 {mine['rule']['S1']['verdict']}, S2 {mine['rule']['S2']['verdict']}, S3 {mine['rule']['S3']['verdict']}; S4 "
                         f"{MR_HOLDS[0] if s4['holds'] else MR_HOLDS[1]}: at each of the {sum(len(r['readings']) for r in m_runs)} readings of arm M no pair sum is further than 0.001 from its start "
                         f"(the furthest of {len(far)} is {max(far):.6f}); what the page may print: " + (" and ".join(f"'{x}'" for x in mine["sentence"]) or "no sentence (the counts, and no reason)") +
                         ("; and the stored model's figures in the table of the rule are those of the copy of its last layer that this part of calibration.json holds" if mine["stored_model"] else "")), more(bad)

    def mr_cases(W):
        R = mrec(W)
        if R is None:
            return True, f"the made-up cases of the rule of the mirror-image test: {no_mr(W)}", ""
        bad, n = k_mr_cases(W["mr_fns"], R, W["K"]["mirror"].get("stored_model"))
        new_ = [w for w, _, v, _ in K_MR_OUTCOMES if v[0] == "yes" and v[1:] != ("mixed", "no")]
        return not bad, (f"{n} made-up cases, each typed from a sentence of the committed brief, give what the brief says, by the functions that run uses and by the check's own: "
                         f"{len(K_MR_LAYERS)} last layers for the clauses of the bound (a pair sum above it, the sum of the two biases above it, no weight of 1.0, and three that pass); "
                         f"{len(K_MR_VERDICTS)} counts for yes, no and mixed; {len(K_MR_S4)} cases for the two clauses of S4; the {len(K_MR_OUTCOMES)} outcomes for the sentence "
                         f"({'; '.join(w for w, _, _, _ in K_MR_OUTCOMES)}), each also as a made-up record through the function that makes the counts; a made-up record in which one pair sum of arm M "
                         f"is 0.002 from its start at a middle reading only, for 'at any reading' of S4; and all {len(MR_WORDS) ** 3} combinations "
                         "of three verdicts, in which run's function and the check's own allow the same and steps are never named as the reason when S3 is yes "
                         "(where S3 is yes and no sentence on steps applies, both allow nothing: the committed item does not name that case). Added after the fourth review: "
                         f"{len(new_)} of the outcomes are typed cases that were missing, among them the outcome of this run ({'; '.join(new_)}); where S1 is yes and S3 is yes the typed "
                         "case is a reading of the committed item: its words 'is added if S3 is yes, and then steps are not named as the reason' are read as the sentence of the lowered "
                         "rate in place of the sentence on steps"), more(bad)

    def mr_places(W):
        if W["K"]["mirror"] is None:
            return True, f"what the page says of why the stored last layer is so exact: {no_mr(W)}", ""
        bad, n, m = k_mr_places(W["page_fn"], W["K"], W["text"], W["mr_fns"]["own_sentence"])
        return not bad, (f"what the page says of why a last layer can be as exact as the stored one, on the page as it is and on the page laid out for a made-up record of each of {n - 1} outcomes: "
                         f"each of the {m} places that speak of it holds, between quotation marks, the sentence that the committed rule allows for the outcome, or says that the rule names no reason; "
                         "none of the rule's other sentences stands anywhere outside the quoted rule; none of these places keeps a wording from before the test; the item below the lead, the "
                         "paragraph on what the test shows and the limit say that it shows what is enough, not how the stored model was trained; that paragraph and the limit name fresh networks, "
                         "your published arrays, scaled inputs, the version of Keras and that the stored model's data and schedule are not at hand, the paragraph also one data set and the seeds "
                         "of each arm; and the paragraph on the pilot stands on the page with its three statements; added after the fourth review: on each of these pages the item, "
                         "the paragraph and the limit hold the wording of their outcome and of no other: that the test shows what is enough where an arm passes in all of its seeds, that "
                         "no fresh network passes and it does not show what is enough where none does, and that it shows what was enough in those runs otherwise"
                         + ("" if W["K"]["group"]["stored_model"] else " (the stored model is not shown in this run, and the places that stand only with it are NOT tested)")), more(bad)

    def mr_committed_(W):
        MRk, lines_, added = W["K"]["mirror"], W["mr_commit"], W["mr_added"]
        if MRk is None:
            return True, f"the rule of the mirror-image test against commit {MR_COMMIT}: {no_mr(W)}", ""
        if lines_ is None or added is None:
            return False, f"the rule of the mirror-image test against commit {MR_COMMIT}", "git did not show the commit's brief, or did not run"
        found = [[x for x in lines_ if x.startswith(q)] for q in MR_QUOTES]
        bad = [f"{len(g)} items of the commit's brief start with {q!r}" for q, g in zip(MR_QUOTES, found) if len(g) != 1]
        if not bad:
            its, page_ = [g[0] for g in found], page_lines_of(W["text"])
            fig = k_mr_brief_pilot(lines_)   # added after the fourth review: the figures that the brief gives for its own pilot
            bad += [] if fig is not None and MRk["committed"] == {"commit": MR_COMMIT, "items": its, "pilot": fig} else ["the items and the figures of the brief's pilot that the page is laid out from are not the commit's"]
            if fig is not None:
                PS_ = MRk["pilot_summary"]
                shares = [[round(100 * v) for v in PS_[k_]["active_share"]] for k_ in ("scaled", "matching")]
                same = fig["active_percent"] in shares + [[min(x[0] for x in shares), max(x[1] for x in shares)]] and round(PS_["matching"]["furthest_from_start"], 6) == fig["moved"]
                pl = next((ln for ln in page_ if ln.startswith("The pilot (added after the third review")), "")
                bad += [] if (f"all four units active on {fig['active_percent'][0]} % to {fig['active_percent'][1]} % of rows" in pl and f"a pair sum that moved by {fig['moved']:.6f}" in pl
                              and ("these differ" in pl) == (not same) and ("the same at the brief's rounding" in pl) == same) else ["the paragraph on the pilot does not give the figures of the brief's pilot as the commit has them, or does not say whether the record's differ from them"]
            bad += [f"not on the page word for word: {x[:50]}" for x in its if "> " + x not in page_]
            bad += [f"a quoted line that the commit does not hold: {ln[:50]}" for ln in page_ if ln.startswith("> ") and ln[2:].startswith(MR_QUOTES) and ln[2:] not in its]
            bad += [f"the commit's item on the sentence does not hold '{x}'" for x in dict.fromkeys(tuple(MR_SENTENCES.values()) + K_MR_SAY) if f"'{x}'" not in its[-1]]
            bad += [] if len(re.findall(r"'[^']+'", its[-1])) == len(K_MR_SAY) == len(MR_SENTENCES) else ["the commit's item on the sentence holds another number of sentences between quotation marks"]
            bad += [f"the commit's item {n_} does not read 'yes if arm {arm} passes in 3 of 3 ... no if in 0 of 3, mixed otherwise'" for (n_, arm, what), it in zip(MR_TESTS, its)
                    if not (it.startswith(f"{n_}, {what}: yes if arm {arm} passes in 3 of 3") and it.endswith("no if in 0 of 3, mixed otherwise.") and len(MR_PLAN["seeds"]) == 3)]
            bad += [] if f"arm {MR_CARRY[1]} passes in 0 of 3 and no pair sum is further than {MR_FAR} from its start at any reading" in its[3] else ["the commit's item S4 does not hold this script's bound on arm M"]
            bad += [] if sum(f"is above {MIRROR_SUM:.5f}, beside a largest weight of at least {MIRROR_WEIGHT:.1f}" in x for x in lines_) == 1 else ["the commit's brief does not hold the bound of this script (MIRROR_SUM, MIRROR_WEIGHT)"]
            bad += [] if sum(x.startswith("Fixed before any run of the test") and MR_ONLY in x for x in lines_) == 1 else [f"the commit's brief does not say '{MR_ONLY}' in its item 'Fixed before any run of the test'"]
            bad += [] if any("The brief of that commit says that a pilot with another seed was the only run made until then." in ln for ln in page_) else ["the page does not give the commit's brief as its source for the runs made before"]
        bad += [] if added["rule_before_head"] else [f"commit {MR_COMMIT} is no ancestor of HEAD"]
        bad += [] if not added["added"] or added["rule_before_it"] else [f"commit {MR_COMMIT} is no ancestor of every commit that added {MR_FILE} ({', '.join(c[:7] for c in added['added'])})"]
        return not bad, (f"the rule on the page is the rule of commit {MR_COMMIT}: git show gives the brief ({BRIEF}), its {len(MR_QUOTES)} items S1 to S4 and 'The sentence the page may print' "
                         "are each found once by their opening words, the page quotes each word for word and quotes no other line under these openings, the item on the sentence holds the "
                         f"{len(K_MR_SAY)} sentences of this script between quotation marks and no other, S1 to S4 hold this script's arms, its three seeds and its bound of {MR_FAR}, and the brief holds "
                         f"the bound on a last layer ({MIRROR_SUM:.5f} and {MIRROR_WEIGHT:.1f}) and, in its item 'Fixed before any run of the test', the words '{MR_ONLY}', which the page gives as the brief's; "
                         "added after the fourth review: the figures that the brief gives for its own pilot (the shares of rows on which the units are active with scaled inputs, and how far "
                         "a pair sum moved under the matching loss) are read from the commit, are those that the page gives as the brief's, and the page says whether the record's differ from them; "
                         "that commit is an ancestor of HEAD" +
                         (f" and of {added['added'][-1][:7]}, the commit that first added {MR_FILE}" + (f", and of the {len(added['added']) - 1} later ones that added it" if len(added["added"]) > 1 else "")
                          if added["added"] else f"; NOT tested: that it is an ancestor of the commit that first adds {MR_FILE}, because the file of the output folder is in no commit of this repository")), more(bad)

    def mr_data(W):
        R, mine = mrec(W), W["mr_data"]
        if R is None:
            return True, f"the rows of the mirror-image test: {no_mr(W)}", ""
        if mine is None:
            return True, (f"the rows of the mirror-image test: NOT tested: the group's arrays are not in the folder of --ci-dir; the checksums and counts of {MR_FILE}, and the rows on which "
                          "the hidden units are active, are then read from the file and not made again"), ""
        D_, got = R["data"], mine["data"]
        bad = [f"{key}: the record has {D_.get(key)!r}, the check {got[key]!r}" for key in got if key != "files" and got[key] != D_.get(key)]
        bad += [f"{name}: another sha256 than the record has" for name in got["files"] if got["files"][name] != D_["files"].get(name)] + ([] if list(got["files"]) == list(D_["files"]) else ["other files"])
        active = k_mr_active(mine["x"], R)
        close = same = units = 0
        for r, q in zip(R["runs"] + R["pilot"] + R["extra"]["runs"], active):
            close, units, same = close + sum(q["too_close"]), units + len(q["rows"]), same + sum(1 for c, m in zip(r["readings"][-1]["active_rows"], q["rows"]) if c == m)
            bad += [f"{r['arm']} {r['seed']} {r['inputs']}: hidden unit {k + 1} is active on {c} rows at the last reading, and on {m} by the stored first layer (rows too close to call: {t})"
                    for k, (c, m, t) in enumerate(zip(r["readings"][-1]["active_rows"], q["rows"], q["too_close"])) if abs(c - m) > t]
        return not bad, (f"the rows of the mirror-image test made again from the group's arrays with this check's interpreter (numpy {mine['numpy']}; the record was written under numpy "
                         f"{R['versions']['numpy']}): the sha256 of the {len(got['files'])} files, the counts, the {got['kept_rows']:,} kept rows, the inputs (scaled, and as they are), the labels and "
                         f"the {len(got['columns_without_spread'])} columns without spread are the record's, by their checksums; and the rows on which each hidden unit is active at the last reading "
                         f"of each of the {len(active)} runs are those that the stored first layer gives, counted in float64: the count is the record's in {same} of {units} hidden units "
                         f"({close} rows in all lie too near zero to call, and a count may differ by the number of such rows of its unit; the rows at the earlier readings are read from the file); "
                         "the runs of the two arms beside the plan are among them (added after the fourth review)"), more(bad)

    def mr_again(W):
        R, A, given = mrec(W), W["mr_again"], W["mr_given"]
        if R is None:
            return True, f"the networks of the mirror-image test trained again: {no_mr(W)}", ""
        if A is None:
            return True, (f"the networks of the mirror-image test trained again: NOT RUN (--keras2-python was not given): {MR_FILE} is tested as stored by the lines above, "
                          "and no network is trained in this check. Said after the fourth review: the verdicts S1 to S4 and the counts of arms L and U then rest on readings that are "
                          "tested as stored; an edit of the stored weights that is carried through the page is not seen"), ""
        if "failed" in A:
            return False, f"the networks of the mirror-image test trained again by the interpreter of --keras2-python", f"it did not write {MR_FILE}: {A['failed']}"
        bad, st = k_mr_again_faults(R, A)
        bad += [] if st["kind"] == ("full" if given["full"] else "short") else [f"the run trained again is the {st['kind']} version"]
        return not bad, (f"{K2_SCRIPT} --mirror {st['kind']} run again by the interpreter of --keras2-python into a temporary folder and held against {MR_FILE}: " +
                         ("every run trained again in full" if st["kind"] == "full" else
                          f"the arm with few steps and the pilot trained whole, every other run to epoch {MR_PLAN['short']['epochs']} (NOT trained again: the later epochs of those runs, "
                          "which --mirror-full trains. Said after the fourth review: the verdicts S1, S2 and S4 and the counts of arms L and U rest on the last readings of those runs, "
                          "which only the full second run trains again; in this run they are tested as stored, and an edit of them that is carried through the page is not seen)") +
                         (" (the two arms beside the plan are among the runs)" if st["kind"] == "full" else "") +
                         f"; {st['n']:,} values at {st['readings']} readings and in the versions, the settings and the data are compared, and every one has to be equal to its last digit: " +
                         ("all are equal" if not bad else f"{st['differ']:,} differ; on another machine or with other builds of the packages the last digits can differ, and this line then fails")), more(bad)

    for k, f in (("json:mirror", json_mirror), ("mr_form", mr_form), ("mr_sums", mr_sums), ("mr_equal", mr_equal), ("mr_rule", mr_rule), ("mr_cases", mr_cases), ("mr_places", mr_places),
                 ("mr_committed", mr_committed_), ("mr_data", mr_data), ("mr_again", mr_again)):
        add(k, f)
    def mr_claim(c):
        def f(W):
            ok, what, detail = claim(c)(W)
            return ok, (f"in words: the mirror-image test: {no_mr(W)}" if W["mr_bad"] else what), detail
        return f

    for c in CLAIMS_MR:
        add(f"claim:{c}", mr_claim(c))

    # ---- what stands beside the rule of the mirror-image test (added after the fourth review, T-26)
    def mrf_beside(W):
        MRk = W["K"]["mirror"]
        if MRk is None:
            return True, f"what stands beside the rule of the mirror-image test: {no_mr(W)}", ""
        R, Bk, n = MRk["record"], MRk["beside"], len(MRk["record"]["settings"]["seeds"])
        arms_ = {}
        for r in R["runs"] + R["extra"]["runs"]:
            arms_.setdefault(r["arm"], []).append(r)
        ok_ = lambda x: (max(abs(u + v) for u, v in x["kernel"]) <= 0.00001 and abs(x["bias"][0] + x["bias"][1]) <= 0.00001 and max(abs(c) for w in x["kernel"] for c in w) >= 1.0)  # noqa: E731
        flags = {arm: [[ok_(x) for x in r["readings"]] for r in rs] for arm, rs in arms_.items()}
        per = {arm: [sum(1 for f in fs if f[k]) for k in range(len(fs[0]))] for arm, fs in flags.items()}
        since = lambda f: next((k for k in range(len(f)) if all(f[k:])), None)  # noqa: E731  the first reading from which on all hold
        rdA = arms_["A"][0]["readings"]
        bad = [f"arm {arm}: the seeds that pass at its readings are {per[arm]}" for arm in per if per[arm] != [c["pass"] for c in Bk["counts"][arm]]]
        k_all, k_any = since([c == n for c in per["A"]]), next((k for k, c in enumerate(per["A"]) if c), None)
        place = lambda k: None if k is None else {"epoch": rdA[k]["epoch"], "steps": rdA[k]["steps"]}  # noqa: E731
        short = lambda c: None if c is None else {"epoch": c["epoch"], "steps": c["steps"]}  # noqa: E731
        bad += [] if place(k_all) == short(Bk["A"]["all_from"]) and place(k_any) == short(Bk["A"]["first_any"]) else ["arm A: the reading from which all seeds pass, or the first at which one passes"]
        firsts = [place(since(f)) for f in flags["A"]]
        bad += [] if [short(x) if x["steps"] is not None else None for x in Bk["A"]["first_by_seed"]] == firsts else ["arm A: the reading from which each seed passes"]
        kb = next(k for k, x in enumerate(arms_["B"][0]["readings"]) if x["epoch"] == MR_PLAN["arms"]["B"]["low_after"])
        was, now = [f[kb] for f in flags["B"]], [f[-1] for f in flags["B"]]
        mine_b = [sum(was), sum(now), sum(1 for w, v in zip(was, now) if v and not w), sum(1 for w, v in zip(was, now) if w and not v)]
        bad += [] if mine_b == [Bk["B"][k_] for k_ in ("pass_before", "pass_last", "came", "went")] else [f"arm B: before its rate is lowered and at the end {mine_b}"]
        kc = next(k for k, x in enumerate(arms_["C"][0]["readings"]) if x["epoch"] == MR_PLAN["arms"]["C"]["low_after"])
        big = lambda x: max(abs(u + v) for u, v in x["kernel"])  # noqa: E731
        mine_c = [[big(r["readings"][kc]), big(r["readings"][-1])] for r in arms_["C"]]
        bad += [] if mine_c == [[x["at_switch"], x["at_end"]] for x in Bk["C"]["by_seed"]] and Bk["C"]["fell"] == sum(1 for u, v in mine_c if v < u) else ["arm C: its largest pair sums where its rate is lowered and at the end"]
        ends = {arm: [(big(r["readings"][-1]), abs(r["readings"][-1]["bias"][0] + r["readings"][-1]["bias"][1])) for r in arms_[arm]] for arm in ("L", "U")}
        bad += [f"arm {arm}: its count or its last readings" for arm in ("L", "U")
                if Bk[arm]["pass"] != per[arm][-1] or ends[arm] != [(r["last"]["pair_sum_max_abs"], r["last"]["bias_sum_abs"]) for r in MRk["extra"] if r["arm"] == arm]]
        eps = lambda x: "no reading" if x is None else f"epoch {x['epoch']:,} ({x['steps']:,} steps)"  # noqa: E731
        return not bad, ("what stands beside the rule of the mirror-image test, formed again in this line from the stored weights and held against the numbers that the page is laid out from "
                         "(no number of this line enters S1 to S4 or the rule's sentence): the seeds of arm A that pass at its " + f"{len(per['A'])} readings are {', '.join(str(c) for c in per['A'])} "
                         f"of {n} (epochs {', '.join(str(x['epoch']) for x in rdA)}); all pass from {eps(place(k_all))} on, the first passes at {eps(place(k_any))}, and seed by seed they pass from "
                         f"{'; '.join(eps(x) for x in firsts)}; in arm B {mine_b[0]} of {n} had passed at epoch {MR_PLAN['arms']['B']['low_after']:,}, before its rate is lowered, and {mine_b[1]} pass at the "
                         f"end ({mine_b[2]} came to pass, {mine_b[3]} stopped); in arm C the largest pair sum goes from {'; '.join(f'{u:.8f} to {v:.8f}' for u, v in mine_c)} between epoch "
                         f"{MR_PLAN['arms']['C']['low_after']} and its end; arm L (the lowered rate from the first step): {per['L'][-1]} of {n} pass, with largest pair sums of "
                         f"{', '.join(f'{u:.8f}' for u, _ in ends['L'])} and sums of the two biases of {', '.join(f'{v:.8f}' for _, v in ends['L'])} at the last reading; arm U (unscaled inputs): "
                         f"{per['U'][-1]} of {n} pass, with largest pair sums of {', '.join(f'{u:.8f}' for u, _ in ends['U'])}; the seeds that pass at each reading of arms B, C, M, L and U are "
                         "counted in the same way"), more(bad)

    def mrf_cases(W):
        if mrec(W) is None:
            return True, f"the made-up cases of the wordings beside the rule of the mirror-image test: {no_mr(W)}", ""
        bad, n, m = k_mrf_cases(W["mr_fns"])
        return not bad, (f"{n} made-up cases, each typed from the brief of the round after the fourth review, give what that brief says, by the functions by which the page words each side and "
                         f"by the check's own: {len(K_MRF_SO)} for what the last readings of arms A, L and U allow (steps at the held rate and not the step count alone; the same with unscaled "
                         f"inputs too; the step count at either rate; mixed; arm A not in all seeds), {len(K_MRF_ENOUGH)} for what the test shows (what is enough; nothing, where no network "
                         f"passes; what was enough in those runs), {len(K_MRF_B)} for what S2 shows of steps at the lowered rate, {len(K_MRF_RANGE)} for the step counts of this project's "
                         f"networks against arm A's first passing reading, and {len(K_MRF_UP)} numbers that have to be rounded up; and in {m} combinations of counts the page's functions and "
                         "the check's own say the same"), more(bad)

    def mrf_places(W):
        if W["K"]["mirror"] is None:
            return True, f"what the page says beside the rule's sentence: {no_mr(W)}", ""
        bad, n, m, with_steps = k_mrf_places(W["page_fn"], W["K"], W["text"])
        return not bad, (f"what stands beside the rule's sentence, on the page as it is and on the page laid out for a made-up record of each of {n - 1} sides "
                         f"({'; '.join(w for w, _, _ in K_MRF_PAGES)}): every line outside the quoted rule in which the rule's sentence stands ({m} lines on the page as it is) holds, after it, what is "
                         "to be read with it, the same text in every place: the rate and the inputs of the test, from how many steps on all seeds of arm A pass by the check's own count (or that there is no such step count), the counts of "
                         "arms L and U, that their outcome was known beforehand and that they are a described extra, not a test under a rule fixed in advance, the wording of the page's side and of "
                         "no other, and that the stored model's rates are not known; it says that S4 does not hold if and only if it does not; the paragraph on what stands beside the rule holds "
                         "the wording of its side for arm B and for the step counts of this project's networks; every line that gives numbers of arms L and U carries the mark of the round and "
                         "those terms, and no other line before the limits names these arms; the count of the fresh networks says that they are three starts and up to where the arms agree; and "
                         "the paragraph on the design gives the rows of the last step of an epoch, says which runs the rule was committed before, and does not read as if the stored model's "
                         "training had been repeated"
                         + ("" if with_steps else f" (the step counts of this project's networks are not among this run's numbers, since {K2_FILE} is not in the output folder: the wording "
                                                  "on them is NOT tested, on the page as it is or on the made-up ones)")), more(bad)

    def mrf_upper(W):
        MRk = W["K"]["mirror"]
        if MRk is None:
            return True, f"the numbers of the mirror-image test that stand after 'further than' and 'more than': {no_mr(W)}", ""
        bad, got = k_mrf_upper(W["text"], MRk)
        return not bad, ("the two numbers of the page that say how far a pair sum moved at most, read from the text of the page: each is at or above the check's own value and less than one unit "
                         "of its last printed digit above it, so it is rounded up and not down, and its paragraph says that it is printed rounded up since the fourth review: "
                         + "; ".join(f"{what}: {shown} for {v:.10f}" for what, shown, v in got)), more(bad)

    for k, f in (("mrf_beside", mrf_beside), ("mrf_cases", mrf_cases), ("mrf_places", mrf_places), ("mrf_upper", mrf_upper)):
        add(k, f)
    for c in CLAIMS_MRF:
        add(f"claim:{c}", mr_claim(c))

    def mrf_command(W):
        bad, cmd = k_mrf_command(W["run_all"])
        return not bad, (f"the check command that {RUN_ALL} documents for this page, read from that file (the one line that starts a command 'python scripts/calibration.py check', with the "
                         f"line that continues it): it holds {', '.join(K_MRF_COMMAND)}, each as a word of its own, so the documented check trains the last readings of the mirror-image "
                         f"test again; and one line of the file makes the record with --mirror full. The command: {cmd}"), more(bad)

    add("mrf_command", mrf_command)
    assert tuple(k for k, _ in out) == LINE_KEYS
    return out


def k_brief_history(top):
    """the block Expectations in every later commit that changes the brief: [(commit, its items; [] where the file holds no such block)]. None if git does not run"""
    log = subprocess.run(["git", "log", "--format=%h", f"{COMMIT}..HEAD", "--", BRIEF], capture_output=True, text=True, cwd=top or HERE)
    if not top or log.returncode != 0:
        return None
    return [(c, k_committed(c)) for c in log.stdout.split()]


def own_numbers(a, X_):
    """everything of calibration.json once more, from the inputs, with the check's own code"""
    P = read_points(a)   # reads the files; counts nothing
    M, MM, worst, unseen = k_networks(a, P)
    K = {"settings": {"MATCH_R": MATCH_R, "MIN_SEP": MIN_SEP, "N_REF": CO.N_REF, "placed": sum(CO.N_REF.values()), "bins": BINS, "t_near_half": [T_LO, T_HI], "t_bounds": list(T_BOUNDS),
                      "run_seeds": {str(k): v for k, v in RUN_SEEDS.items()}, "neg_excl": CO.NEG_EXCL, "factor_0.65": T65, "lists": {**k_lists(), "unchanged copy, run 1": SAME}},
         "toy": X_["T"], "points": k_points_table(P), **k_calib(P, M, MM)}
    K["training_sets"] = k_training_sets(a, P)
    X_["nets"] = k_net_records(a)
    K["own_last_layers"] = k_last_layers(X_["nets"])
    K.update(k_grid(a, P))
    names = list(REF_FILES) + list(HALVED.values()) + [LIST65, SAME]
    Z = {n: np.load(os.path.join(a.work, n + ".npz")) for n in names}
    Yd = yard_setup(a)   # sets the yardstick up; counts nothing
    X_.update(P=P, M=M, MM=MM, worst=worst, unseen=unseen, Z=Z, E=Yd["E"], Yd=Yd, S9=smi_setup(a, Yd["E"]), committed=k_committed())
    K.update({"score_files": k_score_files(a), "identity": k_identity(Z), **k_part2(a, X_), "quotes": k_quotes(X_["committed"]), "commit": COMMIT, "group": k_group(a),
              "sha256": {n: hashlib.sha256(open(os.path.join(a.work, n + ".npz"), "rb").read()).hexdigest() for n in names}})
    K["pilot"] = k_pilot(K)
    K["keras2"] = k_keras2(a)
    return json.loads(json.dumps(K, default=lambda o: o.item()))


def world(a, X_, K, J, text):
    """the places the lines read, filled from the real files"""
    P, Z = X_["P"], X_["Z"]
    top = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
    G = git_state(top)
    R2 = (K["keras2"] or {}).get("record")   # the record of Keras 2 (added after the second review, T-24), and what the check reads beside it
    names = (R2["search"] or {}).get("names") if R2 else None
    RM = (K["mirror"] or {}).get("record")   # the record of the mirror-image test (added after the third review, T-26)
    return World(K=K, J=J, text=text, page_fn=page, made={name: [f for pid in CI_IDS for f in k_made(a, P, Z[name], tag, pid)] for name, tag in MADE},
                 soft=json.load(open(a.soft)), missed_row=json.load(open(a.missed))["rows"]["model|new"], committed=X_["committed"], unseen=X_["unseen"], worst=X_["worst"], nets=X_["nets"],
                 status=G["status"], flags=G["flags"], tracked=G["tracked"], since=G["since"], brief_history=k_brief_history(top), top=top,
                 pipeline_taken=bool(X_.get("pipeline_taken")), dowsernn=a.dowsernn, copies=COPIES, makers=frozenset(),
                 since_log=G["since_log"], reads=page_reads(),
                 wheel=k_k2_wheel(a.keras2_wheel, [r["file"] for r in R2["lines"]["rows"] if r["file"]]) if R2 else None,
                 k2_found={"dowsernn": k_k2_search(a.dowsernn, names), "dowserpy": k_k2_search(a.dowserpy, names, MODEL_FILE)} if names else None,
                 k2_model_file=k_k2_model_file(a.dowserpy) if R2 else None, k2_script_file=k_k2_script_file(a.dowsernn, a.ci_dir) if R2 else None,
                 k2_again=k_k2_again(a) if R2 else None, k2_given={"wheel": bool(a.keras2_wheel), "dowserpy": bool(a.dowserpy) and os.path.isdir(a.dowserpy)},
                 # added after the third review (T-26): the functions of the rule that run uses, the commit's brief, the commit that added the record, the rows made again, the runs trained again
                 mr_fns={"passes": mr_passes, "verdict": mr_verdict, "s4": mr_s4, "sentence": mr_sentence, "rule": mirror_rule,
                         # added after the fourth review: the check's own function for the sentence, and the functions by which the page words what stands beside the rule
                         "own_sentence": k_mr_may_print, "so": mr_so, "enough": mr_enough_side, "b_side": mr_b_side, "range": mr_range_side, "up": round_up}, mr_commit=k_mr_committed(top), mr_added=k_mr_added(top, k_mr_path(a, top)),
                 mr_data=k_mr_data(a) if RM else None, mr_again=k_mr_again(a) if RM else None, mr_given={"python": bool(a.keras2_python), "full": bool(a.mirror_full)},
                 mr_bad=X_.get("mirror_unreadable"), run_all=k_run_all())


KINDS = ("input", "own", "json", "page", "layout", "both", "rule")   # what a broken copy changes: see copies_text()
_ordn = {k: order_names()[k] for k in (1, 2, 3)}
# the broken copies that --tamper makes, by what they break: (name, kind of change, the line it is aimed at, whether that line has to be the only one that fails); copy_makers() makes each
COPIES = (
    ("the changed score files", (
        ("factor 0.6 in one halved score array", "input", f"scores:{HALF_TAG[1]}", False), ("one value of a halved score array moved by one float32 step", "input", f"scores:{HALF_TAG[1]}", False),
        ("the 0.65 array made in float32 arithmetic", "input", f"scores:{T65_TAG}", False), ("the unchanged copy holding an array of run 2", "input", f"scores:{SAME_TAG}", False),
        ("an array of the halved pair file left unhalved", "input", f"scores:{HALF_TAG[1]}", False))),
    ("the unchanged copy's list and the lists made from changed scores", (
        ("two neighbouring waters of the unchanged copy's list exchanged", "input", "identity", False), ("one q of the unchanged copy's list moved by one float32 step", "input", "identity", False),
        ("a halved list whose pool comes from the unhalved scores", "input", f"made:{HALVED[1]}", True), ("a halved list ordered with the unhalved p", "input", f"made:{HALVED[1]}", True),
        ("a halved list ordered by q alone", "input", f"made:{HALVED[1]}", True), ("the halved list of run 2 held against the halved scores of run 3", "input", f"made:{HALVED[2]}", True))),
    ("ties to stored results", (
        ("the row of run 2 scored from the list of run 3", "input", "soft", False), ("one value of energy_soft.json's row of run 1 changed by one", "input", "soft", True),
        ("the 9SMI count made on the list of another structure", "input", "smi", False), ("the 9SMI count with new waters taken as more than 1.0 A from a deposited water", "input", "smi", False),
        ("one recorded sha256 changed in one digit", "json", "json:sha256", True))),
    ("the networks' numbers", (
        ("a network's y inverted", "json", "json:networks", False), ("the Brier scores of one network exchanged (as output, halved)", "json", "json:networks", False),
        ("the calibration error of run 1 counted in five bins", "json", sec_line("pooled"), False), ("the pooled best factor of run 1 fitted on the halved log-odds", "json", sec_line("pooled"), False),
        ("the reliability table made from run 2", "json", sec_line("reliability"), False), ("the second version of the five-network average computed as the third", "json", sec_line("ensembles_per_run"), False),
        ("the mix table's rows of random and near-miss empty points exchanged", "json", "json:mix", False), ("the grid table's two columns of waters exchanged", "json", sec_line("bins"), False),
        ("the halved pool of one structure counted from the mean log-odds", "json", sec_line("pool"), False), ("the pool at 0.65 given as the halved pool", "json", sec_line("pool"), False))),
    ("the rule, the overlaps and the expectations", (
        ("one paired difference with its sign flipped", "json", "json:rule", False), ("the rule's gap taken from three reference lists", "json", "json:rule", False),
        ("the paired difference of run 1 taken against the refit list", "json", "json:rule", False), ("'<' for '<=' at 1.0 A in the overlap", "json", "json:overlap", False),
        ("the halved list of run 1 held against the final list of run 2 in the overlap", "json", "json:overlap", False), ("the overlap counted on lists that were not cut", "json", "json:overlap", False),
        ("one verdict changed in calibration.json and the page made again from it", "json", "json:rule", False), ("F7 marked the other way round", "json", "json:expectations", False),
        ("the forecast tested on the map waters' mean difference", "json", "json:expectations", False), ("F8's identical points counted against the final list of run 2", "json", "json:expectations", False),
        ("an expectation reworded in calibration.json and on the page", "json", "json:quotes", False))),
    ("the group's lines", (("a line number of the group's script shifted by one", "json", "json:group", False), ("the effect of a 0.9 cut-off given as unchanged", "json", "json:group", False))),
    ("edits of the page", (
        ("one table cell edited on the page", "page", "page_json", False), ("one number in a sentence edited on the page", "page", "page_json", False), ("one verdict word changed on the page", "page", "page_json", False),
        ("a sentence below a table removed", "page", "tables", False), ("the halved list renamed on the page with the word it must not carry", "page", "calibrated", False),
        ("a quoted expectation reworded on the page", "page", "page_json", False),
        ("the paired differences of runs 1 and 2 exchanged on the page (read by row and column labels alone)", "layout", "key_cells", True),
        ("an overlap count edited on the page (read by row and column labels alone)", "layout", "key_cells", True))),
    ("made-up data and Keras lines", (("made-up data: best factor of head 1 set to 0.60", "input", "toy_bands", False), ("made-up data: Keras's loss moved by 0.001", "input", "toy_bands", False),
                                      ("a stored Keras line number shifted by one", "input", "keras", False))),
    ("git", (("a changed file outside the two paths in git status", "input", "git_status", True),)),
    ("the numbers and lines added after the review", (
        ("a training set's carried waters given as its deposited waters", "json", "json:training_sets", False), ("the 9SMI share of all new waters given as the share of the comparable ones", "json", "json:ninesmi_more", False),
        ("the lists cut to 2,000 waters counted at 2,300", "json", "json:ninesmi_more", False), ("the waters that only the halved list has taken at 2.4 A for 1.0 A", "json", "json:ninesmi_more", False),
        ("a one-water row given the committed verdict", "json", "json:ninesmi_more", False), ("one confirmed water more among the waters the cut leaves out", "json", "json:ninesmi_more", False),
        ("the share of the gain with the halved and the best-factor cross-entropies exchanged", "json", "json:gain", False),
        ("the five-network average's halved cross-entropy taken from its third version", "json", "json:gain", False), ("the order-only list of run 1 given as the final list itself", "json", "json:order_only", False),
        ("the cells outside F7's bounds left out", "json", "json:expectations", False), ("one of the eight quoted items left out", "json", "json:quotes", False),
        ("one weight of the stored model's last layer with its sign changed", "both", "claim:model", True), ("a line number of the pipeline's script shifted by one", "own", "places_pipeline", False),
        ("a published list among the files changed since the commit", "input", "git_since", True), ("a file of the stored model among the files changed since the commit", "input", "git_since", True),
        ("one reference value of the committed text changed by one", "input", "reference", False), ("made-up data: the raw outputs under the matching loss made mirror images", "input", "claim:toy_mirror", False),
        ("the verdict for the share of all new waters changed on the page (read by row and column labels alone)", "layout", "key_cells", True))),
    ("the lines and numbers added or changed after the second review", (
        ("factor 0.6 in one halved score array of run 2", "input", f"scores:{HALF_TAG[2]}", False), ("one value of a halved pair array of run 3 moved by one float32 step", "input", f"scores:{HALF_TAG[3]}", False),
        ("the halved list of run 3 held against the halved scores of run 2", "input", f"made:{HALVED[3]}", True), ("the list at factor 0.65 held against the halved scores of run 1", "input", f"made:{LIST65}", True),
        ("the unchanged copy's list held against the halved scores of run 1", "input", f"made:{SAME}", True), ("the check's pilot values marked as not reproduced", "own", "pilot", False),
        ("one network counted as trained with the structure it is judged on", "input", "unseen", True), ("the check's forward pass 0.00002 away from the stored predictions", "input", "unseen", False),
        ("a ninth item in the commit's block of expectations", "input", "quotes", False), ("a quoted line of the group's script not found at its line", "own", "places_group", False),
        ("the loss line of the project's own train.py not found", "own", "own_train", False),
        ("a script other than calibration.py among the files changed since the commit", "input", "git_since", True), ("the brief's block of expectations reworded in a later commit", "input", "brief_history", True),
        ("one of the 75 networks given a mirror-image last layer", "input", "control", False),
        ("the page's count of networks that pass the bound given as 1, in calibration.json and in the check's number alike", "both", "control", True),
        ("run's forward-pass difference three times as large in calibration.json", "json", "forward", True), ("one number of the test points changed in calibration.json", "json", "json:points", False),
        ("one count of a changed score file edited in calibration.json", "json", "json:score_files", False), ("one value of the yardstick's row of run 1 changed in calibration.json", "json", "json:yardstick", False),
        ("a setting changed in calibration.json (waters 2.5 A apart)", "json", "json:settings", False), ("a number in calibration.json that the check does not count", "json", "json_rest", True),
        ("a training set's replaced empty points counted among those found again", "json", "json:training_sets", False),
        ("the share for single networks, taken together, given as the unweighted mean's", "json", "json:gain_both", False),
        ("the network of 8OM1 left out of those that are worse halved", "json", "json:gain_both", False), ("one standard error of the waters only one list has halved in calibration.json", "json", "json:ninesmi_only_se", False),
        ("the largest pair sum of the 75 networks given as their smallest", "json", "json:own_last_layers", False), ("a line number of accuracy_values shifted by one", "json", "json:group", False), ("one of the pilot's values of this run changed in calibration.json", "json", "json:pilot", False),
        ("a seventh sentence in the lead", "layout", "lead", True), ("two parts of the lead joined into one of more than 40 words", "layout", "lead", True),
        ("the word it must not carry written into a sentence by the layout", "layout", "calibrated", True), ("a sentence that says halving improves the list", "layout", "phrasings", True),
        ("a sentence below a table left out by the layout", "layout", "tables", True), ("a listed copy that --tamper has no maker for", "input", "copies", True))),
    ("the sentences in words, each made false in calibration.json and in the check's numbers alike", (
        ("made-up data: the halved cross-entropy of the first pairing 0.002 above that of the true probability", "both", "claim:toy_doubles", True),
        ("made-up data: the raw outputs under the matching loss given as mirror images", "both", "claim:toy_mirror", True),
        ("made-up data: the cross-entropy of p under the first pairing given as Keras's loss plus 0.01", "both", "claim:toy_loss", True),
        ("made-up data: a pair sum under the matching loss given as changed by 0.3 in training", "both", "claim:toy_weights", True),
        ("half of the test points of one structure given as waters", "both", "claim:four_in_ten", True), ("one best factor counted as not below one", "both", "claim:below_one", True),
        ("the best factor of run 1, all networks together, given as 0.80", "both", "claim:pooled_half", True),
        ("the top bin of the reliability table exchanged between the output and the halved p", "both", "claim:reliability", True),
        ("the mean best factor of the halved five-network average of run 1 given as 0.9", "both", "claim:average_factor", True),
        ("every share of the gain of the five-network average given without its sign", "both", "claim:gain_part", True),
        ("the best factor on the first mix with near-misses given as that of the test points", "both", "claim:mix", True),
        ("the last bin of the grid given as many points on a water as it has points", "both", "claim:grid", True), ("the points that leave the pool of run 1 given as the whole pool", "both", "claim:pool", True),
        ("one water of a training set given as neither deposited nor carried", "both", "claim:training_set", True), ("one new empty point more in a training set", "both", "claim:training_split", True),
        ("the refit of run 1 given no grid point shared with run 1", "both", "claim:shares", True), ("the order-only list of run 1 given as identical to the final list", "both", "claim:order_between", True),
        ("the control with the unhalved p given as failed in one run", "both", "claim:order_back", True), ("definition B given as not within definition A in run 1", "both", "claim:only_subset", True),
        ("plot_water_data given a second call, from main.py", "both", "claim:acts", True), ("the smallest pair sum among the 75 networks given as twice the stored model's", "both", "claim:model_exact", True))),
    (f"Keras 2.10.0, read and run: {K2_FILE} and what is made from it (added after the second review, {T24})", (
        ("one loss of Keras 2 changed in calibration.json's copy of the record", "json", "json:keras2", False), ("the checksum of the made-up points changed in one digit in calibration.json", "json", "json:keras2", False),
        ("the highest step count of the project's networks one higher in calibration.json", "json", "json:keras2", False),
        (f"{K2_FILE} written by Keras 2.11.0", "input", "k2_form", False), (f"{K2_FILE} written with --any-version", "input", "k2_form", False), (f"{K2_FILE}: the made-up data trained for 20 epochs", "input", "k2_form", False),
        (f"{K2_FILE}: a quoted line of Keras 2 not found", "input", "k2_lines", False), (f"{K2_FILE}: a quoted line of Keras 2 one line further down than in the wheel", "input", "k2_lines", False),
        ("a file inside the wheel with another sha256 than the record has", "input", "k2_lines", True), ("another wheel than the one whose digest is typed in the script", "input", "k2_lines", True),
        (f"{K2_FILE}: one weight of the untrained network changed", "input", "k2_fresh", False),
        (f"{K2_FILE}: the loss by hand with a sigmoid on each raw output given as the loss from the two softmax probabilities", "input", "k2_fresh", False),
        (f"{K2_FILE}: the control's losses moved by 0.0001", "input", "k2_fresh", False),
        (f"{K2_FILE}: one trained weight of the made-up data changed", "input", "k2_toy", False), (f"{K2_FILE}: the slope of the first pairing given as that under the installed Keras", "input", "k2_toy", False),
        (f"{K2_FILE}: the checksums of the made-up points of the two seeds exchanged", "input", "k2_toy", False),
        ("one weight of the stored model changed in the file as the check reads it", "input", "k2_model", True), (f"{K2_FILE}: the stored model's loss by hand moved by 0.001", "input", "k2_model", False),
        (f"{K2_FILE}: the stored model with another sha256", "input", "k2_model", False), (f"{K2_FILE}: one step more in the stored model's optimizer record", "input", "k2_model", False),
        ("a file of the group's repository that holds one of the metric names", "input", "k2_search", True), (f"{K2_FILE}: a quoted line of the group's script one line further down", "input", "k2_script", False),
        (f"{K2_FILE}: the handler of the try statement given as one for AttributeError", "input", "k2_script", False),
        ("a second run with another loss of the untrained network (by 0.0001)", "input", "k2_again", True), ("a second run made by another version of Keras", "input", "k2_again", True),
        ("a second run whose slope on the made-up data differs by 0.02", "input", "k2_again", True), ("a second run in which keras.saving has a load_model", "input", "k2_again", True),
        ("a loss of Keras 2 edited in its table on the page", "page", "page_json", False), ("a quoted line of Keras 2 edited on the page", "page", "page_json", False))),
    (f"the sentences in words about Keras 2.10.0, each made false in calibration.json and in the check's copy of the record alike (added after the second review, {T24})", (
        ("Keras 2: the line that asks for the raw input placed below the line with the sigmoid", "both", "claim:k2_path", False),
        ("Keras 2: one loss of the untrained network given as the loss from the two softmax probabilities", "both", "claim:k2_same_loss", False),
        ("Keras 2: the control's losses given as those of the first network", "both", "claim:k2_control", False),
        ("Keras 2, made-up data: the first pairing given the slope of the matching loss", "both", "claim:k2_toy_doubles", False),
        ("Keras 2, made-up data: the last layer given another start than under the installed Keras", "both", "claim:k2_same_start", False),
        ("Keras 2: one of the metric names found in a file of the group's repository", "both", "claim:k2_names", False),
        ("Keras 2: keras.saving given a load_model", "both", "claim:k2_script_other", False),
        ("Keras 2: the names of the network built and saved given without their prefix", "both", "claim:k2_prefix", False))),
    (f"the files changed since the commit: the page's two scripts and the one named exemption (added after the second review, {T24})", (
        (f"a fourth file of the {OTHER_WORD} folder among the files changed since the commit", "input", "git_since", True),
        ("one of the three exempt files touched by a second commit (git's answer made up)", "input", "git_since", True),
        ("the exempt commit replaced by another hash (git's answer made up)", "input", "git_since", True),
        ("this page found to read a file of the page whose files are exempt (the test's answer made up)", "input", "git_since", True),
        ("a script whose name begins like the page's second script among the files changed since the commit", "input", "git_since", True))),
    (f"numbers of {K2_FILE} changed at the digits the page prints, each as the file edited and `run` made again would leave it; these are the edits that the review of {T24} "
     "found to pass (added in the fix round after that review)", (
        (f"{K2_FILE} edited: the stored learning rate given as 0.000019 in both of its places", "both", "k2_model", False),
        (f"{K2_FILE} edited: the untrained network's loss by evaluate in graph mode given as 0.853683", "both", "k2_fresh", False),
        (f"{K2_FILE} edited: the stored model's loss given as 19.861495", "both", "k2_model", False),
        (f"{K2_FILE} edited: the largest difference of predict from the softmax given as 0.0000001", "both", "k2_model", False),
        (f"{K2_FILE} edited: Keras's loss of the first pairing on the made-up data of the second seed given as 0.46492", "both", "k2_toy", False),
        (f"{K2_FILE} edited: the control's loss by fit in eager mode given as 1.092053", "both", "k2_fresh", False),
        (f"{K2_FILE} edited: the trained last layer of one network of the made-up data times 1.002, with every measure of its row worked out again from the changed weights", "both", "k2_again", True))),
    (f"a second run of {K2_SCRIPT} that differs from the record by less than the round before allowed (added in the fix round after the review of {T24})", (
        ("a second run whose slope on the made-up data differs by 0.009", "input", "k2_again", True), ("a second run whose best factor on the made-up data of the second seed differs by 0.009", "input", "k2_again", True),
        ("a second run that reads the stored learning rate as zero", "input", "k2_again", True), ("a second run with another loss of the untrained network by fit in eager mode (by 0.000009)", "input", "k2_again", True),
        ("a second run with another loss of the stored model (by 0.000009)", "input", "k2_again", True), ("a second run in which one loss by hand differs in its last digit", "input", "k2_again", True))),
    (f"the quoted lines of Keras 2 and the words beside them (added in the fix round after the review of {T24})", (
        (f"{K2_FILE} edited: a quoted line of Keras 2 given at the second line of its function with the same text", "both", "k2_lines", False),
        (f"{K2_FILE} edited: what two quoted lines of Keras 2 do, exchanged", "both", "k2_lines", False),
        (f"{K2_FILE}: a quoted line of Keras 2 not said to be the first line of its function with its text", "input", "k2_lines", False))),
    (f"the ways of writing the softmax, the cross-entropy of p without a clip, the stored predictions and learning rate, the test of saved names, the script's input files "
     f"(added in the fix round after the review of {T24})", (
        ("Keras 2: the loss of a softmax layer of its own that names Keras's function given as the loss from the two softmax probabilities", "both", "claim:k2_ways", False),
        ("Keras 2: a softmax by tf.nn.softmax said to be made by Keras's own softmax function", "both", "claim:k2_ways", False),
        (f"{K2_FILE} edited: one loss of another way of writing the last layer moved by 0.000009", "both", "k2_fresh", False),
        ("Keras 2: one loss of the control moved by two spacings of float32, inside its tolerance", "both", "claim:k2_spacings", False),
        (f"{K2_FILE}: two ways of writing the last layer exchanged", "input", "k2_form", False),
        ("a loss of another way of writing the last layer edited in its table on the page", "page", "page_json", False),
        (f"{K2_FILE} edited: the stored model's cross-entropy of p without a clip given as the loss by Keras's formula with its clip", "both", "k2_model", False),
        (f"{K2_FILE} edited: Keras's own categorical cross-entropy of the stored model moved by 0.000009", "both", "k2_model", False),
        (f"{K2_FILE} edited: one point more at which the clip changes p, untrained network", "both", "k2_fresh", False),
        (f"{K2_FILE} edited: one point more at which the clip changes p, stored model", "both", "k2_model", False),
        (f"{K2_FILE} edited: one stored prediction of the stored model moved by 0.0001", "both", "k2_model", False),
        ("the learning rate of the stored model's training record changed in the file as the check reads it", "input", "k2_model", True),
        ("Keras 2: the names of the model loaded without its training record given without their prefix", "both", "claim:k2_prefix", False),
        ("Keras 2: the step count of the model loaded and trained for one batch given as that of one batch", "both", "claim:k2_prefix", False),
        ("the number of network files in the runs folder one higher in calibration.json", "json", "json:keras2", False),
        (f"{K2_FILE}: the columns of the group's input files given as its hidden_dim", "input", "k2_script", False))),
    (f"renamed files and files that git status is told not to look at, each a real git state made in a temporary clone of this repository (added in the fix round after the review of {T24})", (
        ("an exempt file renamed by a commit (a real git state)", "input", "git_since", True), ("a published list renamed by a commit (a real git state)", "input", "git_since", True),
        ("a file of an earlier results folder moved into this page's folder by a commit (a real git state)", "input", "git_since", True),
        ("a staged rename of an exempt file into this page's folder (a real git state)", "input", "git_status", True),
        ("a changed exempt file marked skip-worktree (a real git state)", "input", "git_status", True), ("a tracked file marked assume-unchanged (a real git state)", "input", "git_status", True))),
    (f"the record of the mirror-image test, `{MR_FILE}`: its form, its sums and what has to be equal by construction (added after the third review, {T26})", (
        (f"{MR_FILE} edited: the step count of one reading of arm A one higher", "both", "mr_form", False),
        (f"{MR_FILE} edited: arm B's rate at its first reading after the switch given as the rate held before", "both", "mr_form", False),
        (f"{MR_FILE} edited: arm C's rate given as lowered one reading early, at the end of its last epoch at the held rate", "both", "mr_form", False),
        (f"{MR_FILE} edited: the record said to be the short version", "both", "mr_form", True),
        (f"{MR_FILE} cut off in the middle, so that it cannot be read, with calibration.json and the page left as they were", "input", "mr_form", False),
        (f"{MR_FILE} with one reading that lacks its weights, with calibration.json and the page left as they were", "input", "mr_form", False),
        (f"{MR_FILE} edited: said to be written by Keras 2.11.0", "both", "mr_form", False),
        (f"{MR_FILE} edited: one weight of a last layer given with more digits than a float32 has, with every sum of its reading worked out again", "both", "mr_form", False),
        (f"{MR_FILE} edited: one stored pair sum moved by 0.000001 while its weights stay", "both", "mr_sums", False),
        (f"{MR_FILE} edited: the stored sum of the two biases of one reading given with the other sign", "both", "mr_sums", False),
        (f"{MR_FILE} edited: one weight of arm B moved by one float32 step at a reading before its rate is lowered, with every sum of its reading worked out again", "both", "mr_equal", False),
        (f"{MR_FILE} edited: one weight of arm C moved by one float32 step at epoch 10, with every sum of its reading worked out again", "both", "mr_equal", False),
        (f"{MR_FILE} edited: arm M of one seed given the start of another seed, with every sum of its reading worked out again", "both", "mr_equal", False),
        (f"calibration.json: one weight of its copy of {MR_FILE} changed in the eighth digit", "json", "json:mirror", True))),
    (f"the counts, the verdicts and the sentence of the mirror-image test, and its sentences in words (added after the third review, {T26})", (
        ("calibration.json: arm C of the mirror-image test said to pass in 1 of 3 seeds", "json", "json:mirror", False),
        ("calibration.json: S1 of the mirror-image test given as mixed", "json", "json:mirror", False),
        ("calibration.json: the furthest that a pair sum of arm M is from its start given as 0.0005", "json", "json:mirror", False),
        ("calibration.json: the stored model's largest pair sum given as 6.0 float32 spacings", "json", "json:mirror", False),
        ("the check's own verdict of the mirror-image test: S2 given as no", "own", "mr_rule", False),
        (f"{MR_FILE} edited at the last reading of arm A (one pair sum of 0.5), in calibration.json's copy and the check's alike, with the counts and the sentence left as they were", "both", "mr_rule", False),
        (f"{MR_FILE} edited at a middle reading of arm M (one pair sum 0.002 from its start), in calibration.json's copy and the check's alike, with S4 left as it was", "both", "mr_rule", False),
        ("the sentence of the mirror-image test given as that of the lowered rate, in calibration.json and the check's numbers alike", "both", "mr_rule", True),
        ("the count of arm A with float32 sums given as 2 of 3, in calibration.json and the check's numbers alike", "both", "claim:mr_float32", False),
        (f"{MR_FILE} edited: in the pilot with unscaled inputs a second hidden unit active on 2,000 rows at epoch 10", "both", "claim:mr_pilot", False),
        (f"{MR_FILE} edited: every run of arm B ends at a learning rate of 0.00002", "both", "claim:mr_stored_steps", False),
        ("a largest pair sum edited in its table on the page (arm C, the last reading)", "page", "page_json", False),
        ("the count of arm A edited in the paragraph on how the mirror-image test came out", "page", "page_json", False))),
    (f"wrong versions of the functions of the rule of the mirror-image test, given to the made-up cases in place of the functions that `run` uses (added after the third review, {T26})", (
        ("the rule: a bound that leaves out the sum of the two biases", "rule", "mr_cases", True), ("the rule: a bound that allows a pair sum of up to 0.0001", "rule", "mr_cases", True),
        ("the rule: a bound that asks for no largest weight", "rule", "mr_cases", True),
        ("the rule: a bound that asks for a largest weight above 1.0, where the brief says at least 1.0", "rule", "mr_cases", True),
        ("the rule: yes given when two of three seeds pass", "rule", "mr_cases", True), ("the rule: no given when one of three seeds passes", "rule", "mr_cases", True),
        ("the rule: S4 without its bound on the pair sums", "rule", "mr_cases", True), ("the rule: S4 said to hold although a seed of its arm passes", "rule", "mr_cases", True),
        ("the rule: a sentence that names steps although S3 is yes", "rule", "mr_cases", True), ("the rule: 'not explained' printed when S1 is mixed and S2 is no", "rule", "mr_cases", True),
        ("the rule: the sentence of the rate lowered at the end printed when S1 is mixed and S2 is yes", "rule", "mr_cases", True),
        ("the rule: the sentence of the lowered rate added when S3 is mixed", "rule", "mr_cases", True),
        ("the rule: counts that take arm C's runs for arm B's", "rule", "mr_cases", True), ("the rule: S4 from the last reading of arm M only", "rule", "mr_cases", True))),
    (f"what the page says of why a last layer can be as exact as the stored one, place by place (added after the third review, {T26})", (
        ("the item on the stored model below the lead says again that why is not known", "page", "mr_places", False),
        ("the layout: the sentence of the rule left out of the limit on the stored model", "layout", "mr_places", True),
        ("the layout: every place given the sentence of the lowered rate, whatever the outcome", "layout", "mr_places", True),
        ("the layout: a second sentence of the rule added to the paragraph after the table of the stored model", "layout", "mr_places", True),
        ("the layout: the paragraph on what the test shows without 'what is enough, not how the stored model was trained'", "layout", "mr_places", True),
        ("the layout: the limit on the stored model keeps 'than any network trained here'", "layout", "mr_places", True),
        ("the layout: where the rule names no reason, the sentence of the steps is printed", "layout", "mr_places", True),
        ("the layout: the item on the stored model in the list of what is not covered says again that why is not known", "layout", "mr_places", True))),
    (f"the rule of the mirror-image test against its commit (added after the third review, {T26})", (
        ("one word of the quoted rule changed on the page (S3 asks for 2 of 3 seeds)", "page", "mr_committed", False),
        ("the item on the sentence given another wording in calibration.json and in the check's numbers alike ('is added if S3 is yes or mixed')", "both", "mr_committed", True),
        ("the commit's brief (git's answer made up) with S1 asking for 2 of 3 seeds", "input", "mr_committed", True),
        ("the commit's brief (git's answer made up) with a fifth sentence between quotation marks in its item on the sentence", "input", "mr_committed", True),
        ("the commit's brief (git's answer made up) with a bound of 0.0001 on a last layer", "input", "mr_committed", True),
        ("the commit's brief (git's answer made up) without its words that the pilot is the only run made so far", "input", "mr_committed", True),
        ("git's answer made up: the commit of the rule is no ancestor of HEAD", "input", "mr_committed", True),
        (f"git's answer made up: the commit of the rule is no ancestor of the commit that first added {MR_FILE}", "input", "mr_committed", True),
        (f"{MR_FILE} added a second time by a commit on a branch that starts before the commit of the rule and is merged afterwards (a real git state)", "input", "mr_committed", True))),
    (f"the rows of the mirror-image test, and the networks trained again (added after the third review, {T26})", (
        (f"{MR_FILE} edited: the sha256 of one of the group's eight files", "both", "mr_data", False), (f"{MR_FILE} edited: the checksum of the scaled inputs", "both", "mr_data", False),
        ("the rows of the mirror-image test drawn again with another seed of the draw", "input", "mr_data", True),
        (f"{MR_FILE} edited: one hidden unit said to be active on 200 more rows at the last reading of a run of arm C, with its share", "both", "mr_data", False),
        (f"{MR_FILE} edited: the first layer at the end of one run given as that of another seed", "both", "mr_data", False),
        ("a second run of the mirror-image test in which one weight of arm C differs by one float32 step at its last reading", "input", "mr_again", True),
        ("a second run of the mirror-image test in which the loss of one reading of the pilot differs in its last digit", "input", "mr_again", True),
        ("a second run of the mirror-image test under another version of TensorFlow", "input", "mr_again", True),
        ("a second run of the mirror-image test in which one hidden unit of arm A is active on one row more at epoch 30", "input", "mr_again", True),
        ("a second run of the mirror-image test that trained one run less", "input", "mr_again", True),
        (f"{MR_FILE} edited: one weight of arm C moved by one float32 step at epoch 75, with every sum of its reading and every number made from it worked out again", "both", "mr_again", True))),
    (f"the two arms beside the plan in the record of the mirror-image test, and the numbers that stand beside the rule ({T26F}, {T26})", (
        (f"{MR_FILE} edited: every run of arm L given arm A's last layer at its last reading, so that arm L passes, with every sum of that reading and every number made from it worked out again", "both", "mr_again", True),
        (f"{MR_FILE} edited: every run of arm A given one pair sum of 0.5 at its last reading, so that arm A fails, with every sum of that reading and every number made from it worked out again", "both", "mr_again", True),
        (f"{MR_FILE} edited: one weight of arm U moved by one float32 step at epoch 10, with every sum of its reading and every number made from it worked out again", "both", "mr_again", True),
        ("a second run of the mirror-image test in which one weight of arm L differs by one float32 step at epoch 30", "input", "mr_again", True),
        ("a second run of the mirror-image test without the two arms beside the plan", "input", "mr_again", True),
        (f"{MR_FILE} edited: arm L of one seed given the start of another seed, with every sum of its reading worked out again", "both", "mr_equal", False),
        (f"{MR_FILE} edited: arm U of one seed given another last layer at its start than arm A's, with every sum of its reading worked out again", "both", "mr_equal", False),
        (f"{MR_FILE} edited: arm L's rate at its first reading after the start given as the rate that arm A holds", "both", "mr_form", False),
        (f"{MR_FILE} edited: one run of arm U said to have scaled inputs", "both", "mr_form", False),
        (f"{MR_FILE} without its part on the two arms beside the plan, with calibration.json and the page left as they were", "input", "mr_form", False),
        (f"{MR_FILE} edited: one stored pair sum of arm L moved by 0.000001 while its weights stay", "both", "mr_sums", False),
        (f"{MR_FILE} edited: one hidden unit said to be active on 200 more rows at the last reading of a run of arm U, with its share", "both", "mr_data", False),
        ("calibration.json: arm L of the mirror-image test said to pass in 3 of 3 seeds at its last reading", "json", "json:mirror", False),
        ("the check's own count of arm L at its last reading given as 3 of 3 seeds", "own", "mrf_beside", False),
        ("the seeds of arm A that pass at 100,200 steps given as 3 of 3, in calibration.json and the check's numbers alike", "both", "mrf_beside", False),
        ("the reading from which on all seeds of arm A pass given as the one at 100,200 steps, in calibration.json and the check's numbers alike", "both", "mrf_beside", False),
        ("the seeds of arm B that had passed before its rate was lowered given as 2 of 3, in calibration.json and the check's numbers alike", "both", "mrf_beside", False),
        ("the largest pair sum of one run of arm L at its last reading given as 0.000001, in calibration.json and the check's numbers alike", "both", "mrf_beside", False),
        ("the count of arm L edited in the item on the stored model below the lead", "page", "page_json", False))),
    (f"what is to be read with the rule's sentence, place by place, and the wordings that have sides ({T26F}, {T26})", (
        ("the layout: what is to be read with the rule's sentence left out of the limit on the stored model", "layout", "mrf_places", True),
        ("the layout: what is to be read with the rule's sentence left out of the item on the stored model below the lead", "layout", "mrf_places", True),
        ("the layout: what is to be read with the rule's sentence left out of the paragraph on how the test came out", "layout", "mrf_places", True),
        ("the layout: 'not the step count alone' printed whatever arm L gives", "layout", "mrf_places", True),
        ("the layout: the two arms beside the rule described without the words that their outcome was known beforehand", "layout", "mrf_places", True),
        ("the layout: all seeds of arm A said to pass from the first reading at which one of them passes", "layout", "mrf_places", True),
        ("the layout: where S4 does not hold, the page does not say so beside the rule's sentence", "layout", "mrf_places", True),
        ("the layout: 'S2 then shows only that lowering the rate afterwards does not undo it' printed whatever the seeds of arm B did", "layout", "mrf_places", True),
        ("the layout: this project's step counts said to be all below arm A's first passing reading, whatever that reading is", "layout", "mrf_places", True),
        ("the layout: the count of the fresh networks without the words that they are three starts", "layout", "mrf_places", True),
        ("the layout: the paragraph on the design says again that arms A, B and M run for about that many steps", "layout", "mrf_places", True),
        ("the layout: an epoch said to be steps of 32 rows each", "layout", "mrf_places", True),
        ("the layout: where no fresh network passes, the page still says that the test shows what is enough", "layout", "mr_places", True),
        ("the layout: the wording for an outcome in which no fresh network passes without the mark of the round", "layout", "mr_places", True),
        ("the layout: the paragraph on the design without the sentence on what was reworded after the fourth review", "layout", "mrf_places", True),
        ("the layout: the paragraph on how the test came out without the words that the number of arm M is printed rounded up since the fourth review", "layout", "mrf_upper", True))),
    (f"wrong versions of the functions by which the page words what stands beside the rule, and the sentence of the rule in both scripts' functions alike ({T26F}, {T26})", (
        ("the sides: 'not the step count alone' given when arm L passes in one seed of three", "rule", "mrf_cases", True),
        ("the sides: the test said to show what is enough when a network passes and no arm in all of its seeds", "rule", "mrf_cases", True),
        ("the sides: S2 said to show only that the lowered rate does not undo it, although a seed stopped passing", "rule", "mrf_cases", True),
        ("the sides: 'all below' given when the highest step count is the step count of the first passing reading", "rule", "mrf_cases", True),
        ("the sides: a number that stands after 'no further than' rounded to the nearest", "rule", "mrf_cases", True),
        ("the sentence where S1 and S2 are yes and S3 is no given as that of the rate lowered at the end, by run's function and the check's own alike, with calibration.json, the check's numbers and the page made by them",
         "both", "mr_cases", False),
        ("the sentence on steps printed beside that of the lowered rate where S1 and S3 are yes, by run's function and the check's own alike", "rule", "mr_cases", False))),
    (f"the numbers that are rounded up, the figures of the brief's pilot, the sentences in words, and the check command that {RUN_ALL} documents ({T26F}, {T26})", (
        (f"{RUN_ALL} with a check command for this page that does not have --mirror-full", "input", "mrf_command", True),
        (f"{RUN_ALL} with --mirror-full only in the comment above its check command, and --mirror-fullest in the command", "input", "mrf_command", True),
        (f"{RUN_ALL} with a line that makes the record of the mirror-image test with --mirror short", "input", "mrf_command", True),
        ("the layout: the furthest that a pair sum of arm M is from its start printed rounded down", "layout", "mrf_upper", True),
        ("the layout: the furthest that a pair sum moved in the pilot under the matching loss printed rounded down", "layout", "mrf_upper", True),
        ("the furthest that a pair sum of arm M is from its start edited on the page to one unit of its last digit less", "page", "mrf_upper", False),
        ("the commit's brief (git's answer made up) with a pair sum of its pilot that moved by 0.000005", "input", "mr_committed", True),
        ("the lowest share of rows of the brief's pilot given as 37 % in calibration.json and in the check's numbers alike", "both", "mr_committed", True),
        ("the layout: the paragraph on the pilot says that the record's figures are the same as the brief's", "layout", "mr_committed", True),
        (f"{MR_FILE} edited: in the pilot with unscaled inputs the pair sum of the unit without an active row moved by one float32 step at its last reading, with every sum of its reading worked out again",
         "both", "claim:mrf_pilot_still", False),
        (f"{MR_FILE} edited: every run of arm L holds a learning rate of 0.00002 from its first epoch on", "both", "claim:mrf_stored_rate", False))))
BROKEN = tuple(c[0] for _, cs in COPIES for c in cs)
# why a broken copy cannot be made in a run, and the lines that then print that they are not tested or not run: such a line is not set off by any copy in that run
NOT_MADE = {"pipeline": ("the pipeline was read by neither run nor this check", None), "keras2": (f"{K2_FILE} is not in the output folder", K2_LINES),
            "k2_model": (f"the stored model is not shown: {K2_FILE} holds none, or the pipeline was read by neither run nor this check", ("k2_model", "k2_search", "claim:k2_names", "claim:k2_script_other", "claim:k2_prefix")),
            "k2_dowserpy": ("this check was not given --dowserpy", ()), "k2_wheel": ("--keras2-wheel was not given", ()), "k2_again": ("--keras2-python was not given", ("k2_again",)),
            # added after the third review (T-26)
            "mirror": (f"{MR_FILE} is not in the output folder", MR_LINES + MRF_LINES), "mr_again": ("--keras2-python was not given, so no network of the mirror-image test was trained again", ("mr_again",)),
            "mr_data": ("the group's arrays are not in the folder of --ci-dir", ("mr_data",)), "mr_commit": (f"{MR_FILE} of the output folder is in no commit of this repository", ()),
            "mr_model": ("the stored model's optimizer record is not shown in this run", ("claim:mr_stored_steps", "claim:mrf_stored_rate")),
            # added after the fourth review (T-26)
            "mr_full": ("--mirror-full was not given beside --keras2-python, so the last readings of the long runs were not trained again and an edit of them that is carried through "
                        "the page is not seen", ())}
NEEDS_PIPELINE = ("one weight of the stored model's last layer with its sign changed", "a line number of the pipeline's script shifted by one", "plot_water_data given a second call, from main.py",
                  "the smallest pair sum among the 75 networks given as twice the stored model's")   # copies that cannot be made when the pipeline was read by neither run nor the check
PIPELINE_LINES = ("places_pipeline", "claim:acts", "claim:model", "claim:model_exact")   # the lines that then print that they are not tested


def copy_makers(a, X_, W):
    """each broken copy as {name: function that gives the changed places of the world; None = cannot be made in this run}"""
    get = lambda k: dict.__getitem__(W, k)  # noqa: E731
    K, J, text, made0 = get("K"), get("J"), get("text"), get("made")
    P, Z, M, MM, cut, E = X_["P"], X_["Z"], X_["M"], X_["MM"], X_["cut"], X_["E"]
    pid0, half1 = CI_IDS[0], Z[HALVED[1]]
    step = lambda v: np.nextafter(v, np.float32(np.inf), dtype=np.float32)  # noqa: E731
    norm = lambda x: json.loads(json.dumps(x, default=lambda o: o.item()))  # noqa: E731
    with_K = lambda **parts: {"K": {**K, **norm(parts)}}  # noqa: E731
    has_pipe = bool(K["group"]["dowserpy_read"] and K["group"]["stored_model"])

    def res(change):
        """calibration.json changed, and the page made again from it"""
        def f():
            B = copy.deepcopy(J)
            change(B)
            try:
                t = render(B)
            except (Exception, SystemExit):
                t = text
            return {"J": B, "text": t}
        return f

    def pg(change):
        def f():
            t = change(text)
            assert t != text, "the page has to change"
            return {"text": t}
        return f

    def lay(change):
        def f():
            t = change(text)
            assert t != text, "the page has to change"
            return {"page_fn": edited(change), "text": t}
        return f

    def both(change):
        def f():
            Bj, Bk = copy.deepcopy(J), copy.deepcopy(K)
            change(Bj)
            change(Bk)
            return {"J": Bj, "K": Bk, "text": render(Bj)}
        return f

    def own(change):
        def f():
            Bk = copy.deepcopy(K)
            change(Bk)
            return {"K": Bk}
        return f

    def arr(dst, head, change):
        def f():
            key = k_scores(a, dst, head).files[0]
            return with_K(score_files={**K["score_files"], dst: k_score_files(a, only=dst, swap=((head, dst, key), change))[dst]})
        return f

    def bump(src, got):
        g = got.copy()
        g.flat[0] = step(g.flat[0])
        return g

    def ident(key, change):
        def f():
            z = {k: Z[SAME][k] for k in Z[SAME].files}
            z[f"{pid0}|{key}"] = change(z[f"{pid0}|{key}"].copy())
            return with_K(identity=k_identity(Z, z))
        return f

    def swap2(v):
        v[[0, 1]] = v[[1, 0]]
        return v

    def bumpq(v):
        v[0] = step(v[0])
        return v

    made_as = lambda name, faults: {"made": {**made0, name: list(faults())}}  # noqa: E731

    def remade(order):
        """the halved list of the first structure made again in a broken way and held against the halved scores"""
        def f():
            p_un, p_half = k_p5(k_scores(a, RUN_TAG[1])[pid0]), k_p5(k_scores(a, HALF_TAG[1])[pid0])
            pool = np.flatnonzero((p_un if order == "pool" else p_half) >= 0.5)
            q = np.resize(half1[f"{pid0}|q"], pool.size)   # the stored q; cut or repeated only where the broken pool has another size
            sc = q.astype(np.float64) * (1.0 if order == "q" else (p_un if order == "p" else p_half)[pool].astype(np.float64))
            acc = greedy(P[pid0]["grid"], pool[np.argsort(-sc, kind="stable")], MIN_SEP)
            return k_made(a, P, {f"{pid0}|pool": pool, f"{pid0}|q": q, f"{pid0}|i": acc, f"{pid0}|s": sc[np.searchsorted(pool, acc)]}, HALF_TAG[1], pid0)
        return lambda: made_as(HALVED[1], f)

    def y_inverted(B):
        Mx = dict(M)
        Mx[(pid0, RUN_SEEDS[1][0])] = -M[(pid0, RUN_SEEDS[1][0])]
        B.update(json.loads(json.dumps(calib(P, Mx, MM))))
        B["pilot"] = pilot(B)

    def brier_swapped(B):
        r = B["networks"][0]
        r["brier"], r["brier_half"] = r["brier_half"], r["brier"]

    y1 = np.concatenate([P[p]["y"] for p in CI_IDS for s in RUN_SEEDS[1]])
    m1 = np.concatenate([M[(p, s)] for p in CI_IDS for s in RUN_SEEDS[1]])
    y2 = np.concatenate([P[p]["y"] for p in CI_IDS for s in RUN_SEEDS[2]])
    m2 = np.concatenate([M[(p, s)] for p in CI_IDS for s in RUN_SEEDS[2]])

    def five_bins(B):
        B["pooled"]["1"]["ece"] = ece(y1, sg(m1), bins=5)

    def t_doubled(B):
        B["pooled"]["1"]["t"] = best_factor(y1, m1 / 2)
        B["pilot"] = pilot(B)

    def rel_run2(B):
        B["reliability"]["as output"] = json.loads(json.dumps(reliability(y2, sg(m2))))

    def ens_23(B):
        for k in B["ensembles_per_run"]:
            B["ensembles_per_run"][k][ENS[1]] = copy.deepcopy(B["ensembles_per_run"][k][ENS[2]])

    def mix_swapped(B):
        m = list(MIXES)
        B["mix"][m[1]], B["mix"][m[2]] = B["mix"][m[2]], B["mix"][m[1]]

    def grid_swapped(B):
        for r in B["bins"]["as output"]:
            r["on_a_water"], r["on_an_internal_water"] = r["on_an_internal_water"], r["on_a_water"]

    def pool_logodds(B):
        n = int((k_scores(a, HALF_TAG[1])[pid0].astype(np.float64).mean(0) >= 0).sum())
        B["pool"]["1"]["all"]["halved"] += n - B["pool"]["1"][pid0]["halved"]
        B["pool"]["1"][pid0]["halved"] = n

    def pool_65(B):
        for p in B["pool"]["1"]:
            B["pool"]["1"][p]["at_0.65"] = B["pool"]["1"][p]["halved"]

    def after_rule(B):
        """what follows from a changed rule: the expectations and the block's check, by run's own functions"""
        B["expectations"] = json.loads(json.dumps(expectations(B["values"], B["rule"], B["overlap"])))

    def sign_flipped(B):
        m, k = next((m, k) for m, _, _ in ALL_MEASURES for k in range(3) if B["rule"][m]["d"][k] != 0)
        B["rule"][m]["d"][k] = -B["rule"][m]["d"][k]

    def gap_of_three(B):
        for m, _, _ in ALL_MEASURES:
            ref, r = [B["values"][m][lab] for lab in REF_LABELS[:3]], B["rule"][m]
            r["G"] = max(ref) - min(ref)
            r["verdict"] = VERDICT[2] if not (r["one_sign"] and abs(r["mean"]) > r["G"]) else VERDICT[0] if r["mean"] > 0 else VERDICT[1]
        after_rule(B)

    def against_refit(B):
        for m, _, _ in ALL_MEASURES:
            v, d65 = B["values"][m], B["rule"][m]["d_0.65"]
            B["rule"][m] = rule([v[REF_LABELS[3]], v[REF_LABELS[1]], v[REF_LABELS[2]], v[REF_LABELS[0]]], [v[lab] for lab in HALF_LABELS])
            B["rule"][m]["d_0.65"] = d65
        after_rule(B)

    def overlap_as(count):
        def change(B):
            for la, fa, lb, fb in PAIRS:
                by = {p: count(E.cand[p]["xyz"], Z[fa][f"{p}|i"], Z[fb][f"{p}|i"], CO.N_REF[p]) for p in CI_IDS}
                by["all"] = {k: int(sum(by[p][k] for p in CI_IDS)) for k in ("placed", "identical", "within")}
                B["overlap"][pair_name(la, lb)] = by
            after_rule(B)
        return change

    def wrong_partner(B):
        by = {p: overlap(E.cand[p]["xyz"], cut[HALVED[1]][p], cut[FINAL[2]][p]) for p in CI_IDS}
        by["all"] = {k: int(sum(by[p][k] for p in CI_IDS)) for k in ("placed", "identical", "within")}
        B["overlap"][pair_name(HALF_LABELS[0], REF_LABELS[0])] = by
        after_rule(B)

    strict = lambda xyz, ia, ib, n: {"placed": n, "identical": int(len(np.intersect1d(ia[:n], ib[:n]))), "within": int((cKDTree(xyz[ib[:n]]).query(xyz[ia[:n]])[0] < MATCH_R).sum())}  # noqa: E731
    uncut = lambda xyz, ia, ib, n: overlap(xyz, ia, ib)  # noqa: E731

    def verdict_changed(B):
        B["rule"]["found"]["verdict"] = VERDICT[0] if B["rule"]["found"]["verdict"] != VERDICT[0] else VERDICT[2]

    def f7_turned(B):
        B["expectations"]["F7"]["held"] = not B["expectations"]["F7"]["held"]

    def forecast_map(B):
        B["expectations"]["forecast"]["mean_d_found"] = B["rule"]["map_found"]["mean"] + (1 if B["rule"]["map_found"]["mean"] == B["rule"]["found"]["mean"] else 0)

    def f8_run2(B):
        B["expectations"]["F8"]["identical_0.65"] = int(sum(len(np.intersect1d(cut[LIST65][p], cut[FINAL[2]][p])) for p in CI_IDS))

    def reworded(B):
        B["quotes"]["F7:"] = B["quotes"]["F7:"].replace("60 to 90 %", "50 to 90 %")

    def line_shifted(B):
        B["group"]["head"][0]["first"] += 1
        B["group"]["head"][0]["last"] += 1

    def effect_changed(B):
        r = next(r for r in B["group"]["dowsernn"] if r["effect"] == CUTOFF)
        r["effect"] = UNCHANGED

    def sha_changed(B):
        h = B["sha256"][FINAL[1]]
        B["sha256"][FINAL[1]] = ("0" if h[0] != "0" else "1") + h[1:]

    def cell(t):
        return re.sub(r"^(\| run 1 \| )(\d)", lambda m: m.group(1) + str((int(m.group(2)) + 1) % 10), t, count=1, flags=re.M)

    def sentence(t):
        n = f"{J['all']['n']} real networks"
        return t.replace(n, f"{J['all']['n'] - 1} real networks", 1)

    def word(t):
        w = J["rule"]["found"]["verdict"]
        return re.sub(r"^(\| deposited internal waters found \|.*\| )" + w + r"( \|)", lambda m: m.group(1) + (VERDICT[0] if w != VERDICT[0] else VERDICT[2]) + m.group(2), t, count=1, flags=re.M)

    def columns(t):
        return re.sub(r"^(\| new waters on a density peak \| )(\S+)( \| )(\S+)( \|)", lambda m: m.group(1) + m.group(4) + m.group(3) + m.group(2) + m.group(5), t, count=1, flags=re.M)

    def count_edited(t):
        return re.sub(r"^(\| " + re.escape(pair_name(HALF_LABELS[1], REF_LABELS[1])) + r" \| \d)", lambda m: m.group(1) + "9", t, count=1, flags=re.M)

    def verdict_edited(t):
        w = J["ninesmi_more"]["rows"]["of_new"]["verdict"]
        return re.sub(r"^(\| confirmed, % of all new waters \|.*\| )" + w + r"( \|)$", lambda m: m.group(1) + (VERDICT[0] if w != VERDICT[0] else VERDICT[2]) + m.group(2), t, count=1, flags=re.M)

    def no_takeaway(t):
        return re.sub(r"^What to take from it: .*\n\n", "", t, count=1, flags=re.M)

    def toy_as(change):
        def f():
            T = copy.deepcopy(K["toy"])
            change(T)
            return {"K": {**K, "toy": T}}
        return f

    row_of = lambda T, head: next(r for r in T["rows"] if r["head"] == head)  # noqa: E731

    def toy_head2(T):
        row_of(T, "2")["mirror"]["corr"], row_of(T, "2")["mirror"]["sum_sd"] = -1.0, 0.01

    def toy_t(T):
        row_of(T, "1")["t"] = 0.60

    def toy_loss(T):
        row_of(T, "1")["keras_loss"] += 1e-3

    def toy_line(T):
        T["keras_lines"][0]["line"] += 1

    soft = get("soft")

    def soft_changed():
        s = copy.deepcopy(soft)
        s["lists"][SOFT_RUNS[0]]["found"] += 1
        return {"soft": s}

    S9 = X_["S9"]
    wrong = Z[FINAL[1]][f"{CI_IDS[3]}|i"]
    published = lambda count: with_K(ninesmi={**K["ninesmi"], "published list": count})  # noqa: E731

    def smi_new_r():
        idx = Z[FINAL[1]][f"{TARGET}|i"]
        new = idx[S9["dw"][idx] > MATCH_R]
        ok, d = X.carry(S9["A"], S9["B"], S9["m"], S9["xyz"][new], S9["tree"])[:2]
        return published({"new": int(new.size), "comparable": int(ok.sum()), "on": int((ok & (d <= MATCH_R)).sum())})

    # ---- the numbers and lines added after the review
    def ts_swapped(B):
        t = B["training_sets"][TARGET]
        t["deposited"], t["carried"] = t["carried"], t["deposited"]

    def smi_of_new(B):
        B["ninesmi_more"]["rows"]["of_new"] = copy.deepcopy(B["ninesmi_more"]["rows"]["committed"])

    def smi_cut(B):
        B["ninesmi_more"]["cuts"][str(CUTS[0])] = copy.deepcopy(B["ninesmi_more"]["cuts"][str(CUTS[1])])

    def smi_only_far(B):
        n0 = CO.N_REF[TARGET]
        ih, fi = Z[HALVED[1]][f"{TARGET}|i"][:n0], Z[FINAL[1]][f"{TARGET}|i"][:n0]
        far = cKDTree(S9["xyz"][fi]).query(S9["xyz"][ih])[0] > MIN_SEP
        B["ninesmi_more"]["only"]["1"][ONLY[1]]["halved"] = json.loads(json.dumps(smi_count(S9, ih[far])))

    def smi_one_water(B):
        r = next(r for r in B["ninesmi_more"]["one_water"] if (r["list"], r["with"] - r["confirmed"]) == ONE_WATER[0])
        r["verdict"] = B["ninesmi_more"]["rows"]["committed"]["verdict"]

    def cut_off_changed(B):
        B["ninesmi_more"]["cut_off"]["on"] += 1

    def gain_exchanged(B):
        g = B["gain"]["1"]["single"]
        g["share"] = (g["ce"] - g["ce_best"]) / (g["ce"] - g["ce_half"])

    def gain_third(B):
        for k in B["gain"]:
            g, h = B["gain"][k]["average"], B["ensembles_per_run"][k][ENS[2]]["ce"][0]
            g["ce_half"], g["share"] = h, (g["ce"] - h) / (g["ce"] - g["ce_best"])

    def order_unhalved(B):
        for t in B["order_only"][_ordn[1]].values():
            t["identical"] = t["within"] = t["placed"]

    def f7_cells(B):
        B["expectations"]["F7"]["cells_outside"] = [] if B["expectations"]["F7"]["cells_outside"] else [{"list": HALF_LABELS[0], "pid": pid0, "placed": 1, "identical": 0, "within": 0, "identical_ok": False, "within_ok": False}]

    def item_left_out(B):
        del B["quotes"][QUOTES[0]]

    def model_sign(B):
        k = B["group"]["stored_model"]["kernel"]
        k[0][1] = -k[0][1]

    def pipe_line(B):
        B["group"]["dowserpy"][0]["first"] += 1

    def ref_changed():
        up = lambda m: m.group(1) + f"{int(m.group(2).replace(',', '')) + 1:,}"  # noqa: E731
        ref = k_reference([re.sub(r"(deposited internal waters found )(\d[\d,]*)", up, x, count=1) for x in X_["committed"]])
        return with_K(committed_reference=ref, fixed_reference_met={m: m not in c_reference(ref, K["values"], K["rule"]) for m, _, _ in MEASURES})

    # ---- added or changed after the second review
    since, status, committed, nets = get("since") or "", get("status") or "", get("committed"), get("nets")

    def mirror_net():
        n = dict(nets[0], kernel=[[-1.5, 1.5] for _ in nets[0]["kernel"]], bias=[-10.0, 10.0])
        assert not c_model(n), "the made-up mirror layer has to pass the bound"
        new = [n] + list(nets[1:])
        return {"nets": new, **with_K(own_last_layers=k_last_layers(new))}

    def into_line(start, change):
        """a change of the first line of the page that starts with these words"""
        def f(t):
            ls = t.split("\n")
            k = next(k for k, ln in enumerate(ls) if ln.startswith(start))
            ls[k] = change(ls[k])
            return "\n".join(ls)
        return f

    lead_start = text.split("\n")[2][:40]
    limit0 = "- " + LIMITS[0][:40]
    top = max(CI_IDS, key=lambda p: J["gain_by_structure"][p]["ce_worse_halved"])

    def leaf(D, *path, f):
        for k in path[:-1]:
            D = D[k]
        D[path[-1]] = f(D[path[-1]])

    def first_number(D):
        """the path to the first number below D"""
        for k, v in (D.items() if isinstance(D, dict) else enumerate(D)):
            if isinstance(v, (int, float)) and not isinstance(v, bool):
                return (k,)
            if isinstance(v, (dict, list)) and v:
                p = first_number(v)
                if p is not None:
                    return (k,) + p
        return None

    def points_changed(B):
        leaf(B["points"], *first_number(B["points"]), f=lambda v: v + 1)

    def split_wrong(B):
        t = B["training_sets"][TARGET]
        t["mix_empty_kept"], t["mix_empty_replaced"] = t["mix_empty_kept"] + t["mix_empty_replaced"], 0

    def worse_left_out(B):
        B["worse_halved"] = [w for w in B["worse_halved"] if w["pid"] == top]
        for p in CI_IDS:
            B["gain_by_structure"][p]["ce_worse_halved"] = B["gain_by_structure"][p]["ce_worse_halved"] if p == top else 0

    def acts_second(B):
        B["group"]["pipeline_acts"]["uses"]["plot_water_data"] = sorted(B["group"]["pipeline_acts"]["uses"]["plot_water_data"] + [f"{PIPE_CONTEXT[C_MAIN][0]}:{PIPE_CONTEXT[C_MAIN][1]}"])

    def exact_lost(B):
        B["own_last_layers"]["weight_sum_max_abs"][0] = 2 * B["group"]["stored_model"]["sum_max_abs"]

    mixes, refit = list(MIXES), pair_name(REF_LABELS[0], REF_LABELS[3])

    def rel_top(B):
        B["reliability"]["as output"][-1], B["reliability"]["halved"][-1] = B["reliability"]["halved"][-1], B["reliability"]["as output"][-1]

    def gain_abs(B):
        for k in B["gain_both"]:
            for c in B["gain_both"][k]:
                B["gain_both"][k][c]["average"]["share"] = abs(B["gain_both"][k][c]["average"]["share"])

    def grid_full(B):
        for v in B["bins"]:
            B["bins"][v][-1]["on_a_water"] = B["bins"][v][-1]["points"]

    def toy_part(head, change):
        def f(B):
            for r in B["toy"]["rows"]:
                if r["head"] == head:
                    change(r)
        return f

    need = lambda f: f if has_pipe else (lambda: None)  # noqa: E731

    # ---- Keras 2.10.0 (added after the second review, T-24): the record, what the check reads beside it, and the one named exemption of the files changed since the commit
    K2 = K["keras2"]
    R2 = K2["record"] if K2 else None
    can = {"keras2": R2 is not None, "k2_model": bool(k2_parts(K)[1]), "k2_dowserpy": get("k2_model_file") is not None,
           "k2_wheel": get("wheel") is not None, "k2_again": bool(get("k2_again")) and "failed" not in (get("k2_again") or {})}

    def k2(f, *why):
        """a copy that needs the record of Keras 2 (and what `why` names): where that is missing in this run, the copy is not made and says why"""
        miss = [w for w in ("keras2",) + why if not can[w]]
        return (lambda: miss[0]) if miss else f

    def rec_as(change):
        """keras2.json changed, as the check reads it"""
        def f():
            B = copy.deepcopy(K2)
            change(B["record"])
            return {"K": {**K, "keras2": B}}
        return f

    def rec_json(change):
        return res(lambda B: change(B["keras2"]))

    def rec_both(change):
        return both(lambda B: change(B["keras2"]["record"]))

    def place(name, change):
        def f():
            B = copy.deepcopy(get(name))
            change(B)
            return {name: B}
        return f

    k2row = lambda R, seed, head: next(r for r in R["toy"]["rows"] if (r["seed"], r["head"]) == (seed, head))  # noqa: E731
    seed0 = TOY["seeds"][0]

    def line_swapped(R):
        a_, b_ = (next(r for r in R["lines"]["rows"] if w in r["text"]) for w in ("_get_logits(", "sigmoid_cross_entropy_with_logits("))
        a_["line"], b_["line"] = b_["line"], a_["line"]

    def control_as_first(R):
        for mode, r in R["fresh"]["control"]["keras"].items():
            r.update({c: R["fresh"]["keras"][mode][c] for c in ("evaluate", "train_on_batch", "fit")})

    def slope_of_2(R):
        for s_ in TOY["seeds"]:
            k2row(R, s_, "1")["slope"] = k2row(R, s_, "2")["slope"]

    def no_prefix(R):
        c, pre = R["saved_names"]["cases"][0], R["saved_names"]["prefix"]
        c["names"], c["with_prefix"] = [n[len(pre):] if n.startswith(pre) else n for n in c["names"]], 0

    def has_load(R):
        R["group_script"]["keras_saving"].update(has_load_model=True, raises=None, caught_by_the_try=None)

    def name_found(R):
        R["search"]["dowsernn"]["found_in"].append({"file": "train_model.py", "names": R["search"]["names"][:1], "the_stored_model": False})

    def k2_cell(t):
        """the first number of the first row of the table of Keras 2's own losses, edited"""
        ls = t.split("\n")
        k = next(k for k, ln in enumerate(ls) if ln.startswith("| the statements of "))
        m = re.search(r"\d\.\d{6}", ls[k])
        ls[k] = ls[k][:m.end() - 1] + ("1" if ls[k][m.end() - 1] != "1" else "2") + ls[k][m.end():]
        return "\n".join(ls)

    def k2_way_cell(t):
        """the first number of the first row of another way of writing the last layer, in the table of Keras 2's own losses, edited"""
        ls = t.split("\n")
        k = next(k for k, ln in enumerate(ls) if ln.startswith("| the same weights: last layer "))
        m = re.search(r"\d\.\d{6}", ls[k])
        ls[k] = ls[k][:m.end() - 1] + ("1" if ls[k][m.end() - 1] != "1" else "2") + ls[k][m.end():]
        return "\n".join(ls)

    # ---- the fix round after the review of T-24
    seed1 = TOY["seeds"][1]
    away = lambda v, ref, d: v + d if v >= ref else v - d  # noqa: E731  v moved by d, away from ref

    def lr_edited(R):
        M_ = R["stored_model"]
        M_["optimizer"]["learning_rate"] = M_["optimizer_after_loading"]["learning_rate"] = 1.9e-05

    def row_scaled(R):
        """the trained last layer of the first row times 1.002, and every measure of the row worked out again from the changed weights by the check's own formulas"""
        r = k2row(R, seed0, "1")
        _, _, xte, yte = k_k2_points(seed0)
        r["weights"] = r["weights"][:-2] + [(np.asarray(w, np.float64) * 1.002).tolist() for w in r["weights"][-2:]]
        mine = norm(k_k2_toy_row(r, xte, yte))

        def put(dst, src):
            for k_, v in src.items():
                put(dst[k_], v) if isinstance(v, dict) else dst.__setitem__(k_, v)
        put(r, mine)
        r["keras_loss"] = mine["two_sigmoid_ce"]

    def twin_line(R):
        """the first quoted line that has a second line with the same text further down in its function is given at that second line"""
        wh = get("wheel")
        for r in R["lines"]["rows"]:
            src = wh["files"][r["file"]]["lines"]
            end = next((j for j in range(r["line"] + 1, len(src) + 1) if re.match(r"def \w+\(", src[j - 1])), len(src) + 1)
            twins = [j for j in range(r["line"] + 1, end) if src[j - 1].strip() == r["text"]]
            if twins:
                r["line"] = twins[0]
                return
        raise AssertionError("no quoted line of Keras 2 has a second line with its text in its function")

    def what_exchanged(R):
        a_, b_ = R["lines"]["rows"][-3], R["lines"]["rows"][-2]
        a_["what"], b_["what"] = b_["what"], a_["what"]

    way = lambda R, word, made: next(w for w in R["fresh"]["ways"] if word in w["written"] and w["made_by_keras_softmax_function"] is made)  # noqa: E731

    def no_prefix4(R):
        c, pre = R["saved_names"]["cases"][-1], R["saved_names"]["prefix"]
        c["names"], c["with_prefix"] = [n[len(pre):] if n.startswith(pre) else n for n in c["names"]], 0

    own_folder, lists_folder = "water_ab/results_cionly/calibration", "water_ab/results_cionly/waters"
    # the first tracked file under a path that is in none of the folders left out
    tracked = lambda under, *but: next(f for f in (git_ask(get("top"), "ls-files", under) or "").split("\n") if f.strip() and not f.startswith(tuple(b + "/" for b in but)))  # noqa: E731
    folder_ = lambda name: (lambda tmp: os.makedirs(os.path.join(tmp, name), exist_ok=True))  # noqa: E731
    touch_ = lambda name: (lambda tmp: open(os.path.join(tmp, name), "a").write(" \n"))  # noqa: E731
    msg = ("commit", "-q", "-m", "a broken copy of the check: never pushed, removed with its folder")

    def moved(src_of, dst_dir, commit=True):
        def f():
            src = src_of()
            dst = dst_dir + "/" + os.path.basename(src)
            return git_copy(get("top"), folder_(dst_dir), ("mv", src, dst), *([msg] if commit else []))
        return f

    def marked(flag):
        def f():
            return git_copy(get("top"), ("update-index", flag, SINCE_EXEMPT[0]), touch_(SINCE_EXEMPT[0]))
        return f

    # ---- the mirror-image test (added after the third review, T-26): the record, the functions of the rule, the places, the commit, the rows, the second run
    MRk = K["mirror"]
    RM = MRk["record"] if MRk else None
    sm_k, sm_j = K["group"]["stored_model"], J["group"]["stored_model"]
    m2_ = k2_parts(K)[1] if can["keras2"] else None
    can.update(mirror=RM is not None, mr_again=bool(get("mr_again")) and "failed" not in (get("mr_again") or {}), mr_data=get("mr_data") is not None,
               mr_commit=bool((get("mr_added") or {}).get("added")), mr_model=bool(m2_ and m2_["optimizer"]["steps"] is not None))

    def mr(f, *why):
        """a copy that needs the record of the mirror-image test (and what `why` names): where that is missing in this run, the copy is not made and says why"""
        miss = [w for w in ("mirror",) + why if not can[w]]
        return (lambda: miss[0]) if miss else f

    def mrec_both(change):
        """mirror.json edited, and `run` made again: calibration.json's part formed by run's functions and the check's own by the check's, each from the changed file; the page from the first"""
        def f():
            R = copy.deepcopy(RM)
            change(R)
            Bj = {**J, "mirror": norm({"record": R, **mirror_rule(R, sm_j), "committed": J["mirror"]["committed"]})}
            return {"J": Bj, "K": {**K, "mirror": norm({"record": R, **k_mr_rule(R, sm_k), "committed": MRk["committed"]})}, "text": render(Bj)}
        return f

    mrec_kept = lambda change: both(lambda B: change(B["mirror"]["record"]))  # noqa: E731  the file edited in both copies of it, with every number made from it left as it was
    mrun = lambda R, arm, seed: next(r for r in R["runs"] if (r["arm"], r["seed"]) == (arm, seed))  # noqa: E731
    mread = lambda r, e: next(x for x in r["readings"] if x["epoch"] == e)  # noqa: E731
    up32 = lambda v: float(np.nextafter(np.float32(v), np.float32(np.inf)))  # noqa: E731
    ms0, ms1, ms2 = MR_PLAN["seeds"]

    def resum(x):
        """the sums that the record stores beside the weights of a reading, worked out again from its weights"""
        k_, b_ = x["kernel"], x["bias"]
        x.update(pair_sums=[u + v for u, v in k_], bias_sum=b_[0] + b_[1], largest_weight=max(max(abs(u), abs(v)) for u, v in k_),
                 pair_sums_in_spacings=[abs(u + v) / k_mr_spacing(max(abs(u), abs(v))) for u, v in k_])

    def weight_as(arm, seed, epoch, to, i=0, j=0):
        def f(R):
            x = mread(mrun(R, arm, seed), epoch)
            new_ = to(x["kernel"][i][j])
            assert new_ != x["kernel"][i][j]
            x["kernel"][i][j] = new_
            resum(x)
        return f

    def start_of_other(R):
        x, y = mread(mrun(R, "M", ms2), 0), mread(mrun(R, "M", ms1), 0)
        x.update(kernel=copy.deepcopy(y["kernel"]), bias=copy.deepcopy(y["bias"]))
        resum(x)

    def pair_of_half(R):
        x = mrun(R, "A", ms0)["readings"][-1]
        x["kernel"][0] = [1.5, -1.0]
        resum(x)

    def second_unit(R):
        r = next(q for q in R["pilot"] if (q["loss"], q["inputs"]) == ("binary_crossentropy", "unscaled"))
        x = mread(r, 10)
        i = min(range(len(x["active_rows"])), key=lambda k_: (x["active_rows"][k_] >= MR_ACTIVE_FEW * MR_COUNTS["kept_rows"], k_))
        x["active_rows"][i] = 2000
        x["active_share"] = [c / MR_COUNTS["kept_rows"] for c in x["active_rows"]]

    def rate_of_b(R):
        for seed in MR_PLAN["seeds"]:
            mrun(R, "B", seed)["readings"][-1]["rate"] = float(np.float32(2e-5))

    def more_rows(R):
        x = mrun(R, "C", ms1)["readings"][-1]
        i = k_mr_layer(x["kernel"], x["bias"])["pair"]
        x["active_rows"][i] += 200
        x["active_share"] = [c / MR_COUNTS["kept_rows"] for c in x["active_rows"]]

    def bias_sign(R):
        x = mread(mrun(R, "M", ms0), 2000)
        assert x["bias_sum"] != 0
        x["bias_sum"] = -x["bias_sum"]

    fn_as = lambda **swap: (lambda: {"mr_fns": {**get("mr_fns"), **swap}})  # noqa: E731  a wrong version of a function of the rule, where the made-up cases take it
    pairs_ = lambda k_: [abs(u + v) for u, v in k_]  # noqa: E731
    biggest = lambda k_: max(max(abs(u), abs(v)) for u, v in k_)  # noqa: E731

    def arms_exchanged(R, sm_):
        Q = copy.deepcopy(R)
        for r in Q["runs"]:
            r["arm"] = {"B": "C", "C": "B"}.get(r["arm"], r["arm"])
        return mirror_rule(Q, sm_)

    def s4_last_only(R, sm_):
        out = mirror_rule(R, sm_)
        far = max(abs((u + v) - (u0 + v0)) for r in R["runs"] if r["arm"] == MR_CARRY[1] for (u, v), (u0, v0) in zip(r["readings"][-1]["kernel"], r["readings"][0]["kernel"]))
        out["rule"][MR_CARRY[0]].update(furthest_from_start=far, holds=mr_s4(out["rule"][MR_CARRY[0]]["pass"], far))
        return out

    def names_steps(s1, s2, s3):   # the rule without 'and then steps are not named as the reason'
        base = ["steps"] if s1 == "yes" else ["low"] if (s1, s2) == ("no", "yes") else ["not"] if (s1, s2) == ("no", "no") else []
        return base + (["few"] if s3 == "yes" and base and base != ["not"] else [])

    def in_line(starts, change):
        """a change of the first line of the page that starts with one of these openings; a page without such a line is left as it is"""
        def f(t):
            ls = t.split("\n")
            k_ = next((k_ for k_, ln in enumerate(ls) if ln.startswith(starts)), None)
            if k_ is not None:
                ls[k_] = change(ls[k_])
            return "\n".join(ls)
        return f

    quoted = "|".join(re.escape(f"'{x}'") for x in MR_SENTENCES.values())
    clause = r" (?:By the rule fixed before the runs,|The rule fixed before the runs names)[^.]*\."

    def all_few(t):
        return "\n".join(ln if ln.startswith(">") else re.sub(quoted, lambda m: "'" + MR_SENTENCES["few"] + "'", ln) for ln in t.split("\n"))

    def lay_any(change):
        """a fault of the layout that the page as it is need not show: the function that lays out the page with the fault in it, and the page as that function gives it"""
        return lambda: {"page_fn": edited(change), "text": change(text)}

    a_pass = MRk["arms"]["A"]["pass"] if MRk else 0
    last_row = "| " + show(N(MR_PLAN["arms"]["C"]["epochs"])) + " | "
    item_s = lambda x: x.startswith(MR_QUOTES[-1])  # noqa: E731

    def changed(f):
        def g(v):
            new_ = f(v)
            assert new_ != v, "the copy has to change something"
            return new_
        return g

    def unreadable(change):
        """mirror.json changed on disk (in a temporary folder) so that it is no record of the test, and read by the check as it reads the real file; nothing else is made again"""
        def f():
            with tempfile.TemporaryDirectory() as d:
                with open(os.path.join(a.out, MR_FILE)) as h, open(os.path.join(d, MR_FILE), "w") as g:
                    g.write(change(h.read()))
                got = k_mirror(argparse.Namespace(out=d), sm_k) or {}
            return {"K": {**K, "mirror": None}, "mr_bad": got["unreadable"]} if "unreadable" in got else {"mr_bad": None}   # read as a record all the same: nothing changes, and the copy is not caught
        return f

    def lacking(R):
        del mread(mrun(R, "A", ms0), 300)["kernel"]
        return R

    def again_as(change):
        def f():
            B = copy.deepcopy(get("mr_again"))
            change(B)
            return {"mr_again": B}
        return f

    def again_weight(A):
        x = mrun(A, "C", ms0)["readings"][-1]
        x["kernel"][0][0] = up32(x["kernel"][0][0])

    # ---- the round after the fourth review (T-26): the two arms beside the plan, what stands beside the rule, the wordings that have sides
    can.update(mr_full=can["mr_again"] and bool(get("mr_given")["full"]))
    xrun = lambda R, arm, seed: next(r for r in R["extra"]["runs"] if (r["arm"], r["seed"]) == (arm, seed))  # noqa: E731
    Bs_ = MRk["beside"] if MRk else None
    n_s = Bs_["seeds"] if MRk else 0

    def l_passes(R):
        for seed in MR_PLAN["seeds"]:
            x, y = xrun(R, "L", seed)["readings"][-1], mrun(R, "A", seed)["readings"][-1]
            assert x["kernel"] != y["kernel"]
            x.update(kernel=copy.deepcopy(y["kernel"]), bias=copy.deepcopy(y["bias"]))
            resum(x)

    def a_fails(R):
        for seed in MR_PLAN["seeds"]:
            x = mrun(R, "A", seed)["readings"][-1]
            x["kernel"][0] = [1.5, -1.0]
            resum(x)

    def xweight(arm, seed, epoch, to):
        def f(R):
            x = mread(xrun(R, arm, seed), epoch)
            new_ = to(x["kernel"][0][0])
            assert new_ != x["kernel"][0][0]
            x["kernel"][0][0] = new_
            resum(x)
        return f

    def xstart(arm):
        def f(R):
            x, y = mread(xrun(R, arm, ms2), 0), mread(xrun(R, arm, ms1), 0)
            x.update(kernel=copy.deepcopy(y["kernel"]), bias=copy.deepcopy(y["bias"]))
            resum(x)
        return f

    def u_rows(R):
        x = xrun(R, "U", ms0)["readings"][-1]
        i = min(range(len(x["active_rows"])), key=lambda k_: x["active_rows"][k_])
        x["active_rows"][i] += 200
        x["active_share"] = [c / MR_COUNTS["kept_rows"] for c in x["active_rows"]]

    def l_rate(R):
        for seed in MR_PLAN["seeds"]:
            for x in xrun(R, "L", seed)["readings"][1:]:
                x["rate"] = float(np.float32(2e-5))

    def still_moves(R):
        r = next(q for q in R["pilot"] if (q["loss"], q["inputs"]) == ("binary_crossentropy", "unscaled"))
        mid, end = r["readings"][-2:]
        i = next(k_ for k_, (u, v) in enumerate(zip(mid["active_rows"], end["active_rows"])) if u == v == 0)
        end["kernel"][i][0] = up32(end["kernel"][i][0])
        resum(end)

    def without_extra(t):
        R = json.loads(t)
        del R["extra"]
        return json.dumps(R)

    def beside_as(change):
        return both(lambda B: change(B["mirror"]["beside"]))

    def a_at_300(Bs):
        c = next(c for c in Bs["counts"]["A"] if c["epoch"] == 300)
        assert c["pass"] != Bs["seeds"]
        c["pass"] = Bs["seeds"]

    def all_from_300(Bs):
        c = next(c for c in Bs["counts"]["A"] if c["epoch"] == 300)
        assert Bs["A"]["all_from"] != c
        Bs["A"].update(all_from=copy.deepcopy(c), partial=[])

    def b_before_2(Bs):
        assert Bs["B"]["pass_before"] == Bs["seeds"]
        Bs["B"].update(pass_before=Bs["seeds"] - 1, came=1)

    said_q = r" To be read with it \(" + re.escape(T26F) + r".*? is not known(?:: its file holds only the last rate)?\."
    no_qual = lambda ln: re.sub(said_q, "", ln, count=1)  # noqa: E731
    so_any = r"So in these runs .*? (?=At which rates and for how long)"
    rate_only = lambda t: re.sub(so_any, f"So in these runs it is steps at a rate like {MR_PLAN['rate']:.4f} with scaled inputs that were enough, not the step count alone. ", t)  # noqa: E731

    def first_any_as_all(t):
        def one(m):
            first = re.search(r"(?<![\d,])[1-9]\d* of \d+ at ([\d,]+) steps", m.group(3))
            if not first:
                return m.group(0)
            kept_ = m.group(3)[:first.start()].rstrip(", ")
            return f"all {m.group(1)} seeds pass from {first.group(1)} steps on" + (f" ({kept_})" if kept_ else "")
        return re.sub(r"all (\d+) seeds pass from ([\d,]+) steps on \((.*?steps)\)", one, t)

    b_any = "|".join(re.escape(w + ". ") for w in (K_MRF_SAY["b"]["none_came"], K_MRF_SAY["b"]["some_came"]))
    b_only = lambda t: re.sub(b_any, K_MRF_SAY["b"]["only_not_undone"] + ". ", t)  # noqa: E731

    def enough_always(t):
        t = t.replace(f"No fresh network of the test passes: it does not show what is enough for such a last layer, nor how the stored model was trained ({T26F_WORDED}, {T26}).",
                      "The test shows what is enough for such a last layer, not how the stored model was trained.")
        return t.replace(f"No fresh network of the test has a last layer that exact. So the test does not show what is enough for one, and it does not show how the stored model was trained ({T26F_WORDED}, {T26}).",
                         "So the test shows what is enough for a last layer that exact; it does not show how the stored model was trained.")

    def one_less(pattern):
        def f(ln):
            def g(m):
                d = len(m.group(2).split(".")[1])
                return m.group(1) + format(float(m.group(2)) - 10.0 ** -d, f".{d}f")
            return re.sub(pattern, g, ln, count=1)
        return f

    far_m, far_p = r"(no pair sum is further than )(\d+\.\d+)", r"(\(no pair sum moved by more than )(\d+\.\d+)"
    how_, pilot_p, design_ = "How the test came out, by the rule fixed beforehand", "The pilot (added after the third review", "A test of why a last layer can be that exact"

    def alike_yes_yes_no():
        cell = (MR_WORDS[0], MR_WORDS[0], MR_WORDS[1])
        run_ = lambda s1, s2, s3: ["low"] if (s1, s2, s3) == cell else mr_sentence(s1, s2, s3)  # noqa: E731
        own_ = lambda s1, s2, s3: [MR_SENTENCES["low"]] if (s1, s2, s3) == cell else k_mr_may_print(s1, s2, s3)  # noqa: E731
        v = [MRk["rule"][n_]["verdict"] for n_, _, _ in MR_TESTS]
        Bj, Bk = copy.deepcopy(J), copy.deepcopy(K)
        Bj["mirror"]["sentence"], Bk["mirror"]["sentence"] = [MR_SENTENCES[k_] for k_ in run_(*v)], own_(*v)
        return {"mr_fns": {**get("mr_fns"), "sentence": run_, "own_sentence": own_}, "J": Bj, "K": Bk, "text": render(Bj)}

    steps_too = lambda s1, s2, s3: (["steps", "few"] if (s1, s3) == (MR_WORDS[0], MR_WORDS[0]) else mr_sentence(s1, s2, s3))  # noqa: E731
    steps_too_own = lambda s1, s2, s3: ([MR_SENTENCES["steps"], MR_SENTENCES["few"]] if (s1, s3) == (MR_WORDS[0], MR_WORDS[0]) else k_mr_may_print(s1, s2, s3))  # noqa: E731
    l_now = f"steps: {Bs_['L']['pass']} of {n_s} seeds pass" if MRk else ""

    log0 = get("since_log") or {}
    mk = {
        # ---- the round after the fourth review (T-26)
        f"{MR_FILE} edited: every run of arm L given arm A's last layer at its last reading, so that arm L passes, with every sum of that reading and every number made from it worked out again":
            mr(mrec_both(l_passes), "mr_full"),
        f"{MR_FILE} edited: every run of arm A given one pair sum of 0.5 at its last reading, so that arm A fails, with every sum of that reading and every number made from it worked out again":
            mr(mrec_both(a_fails), "mr_full"),
        f"{MR_FILE} edited: one weight of arm U moved by one float32 step at epoch 10, with every sum of its reading and every number made from it worked out again": mr(mrec_both(xweight("U", ms0, 10, up32)), "mr_again"),
        "a second run of the mirror-image test in which one weight of arm L differs by one float32 step at epoch 30":
            mr(again_as(lambda A: leaf(mread(xrun(A, "L", ms0), 30), "kernel", 0, 0, f=up32)), "mr_again"),
        "a second run of the mirror-image test without the two arms beside the plan": mr(again_as(lambda A: A.pop("extra")), "mr_again"),
        f"{MR_FILE} edited: arm L of one seed given the start of another seed, with every sum of its reading worked out again": mr(mrec_both(xstart("L"))),
        f"{MR_FILE} edited: arm U of one seed given another last layer at its start than arm A's, with every sum of its reading worked out again": mr(mrec_both(xstart("U"))),
        f"{MR_FILE} edited: arm L's rate at its first reading after the start given as the rate that arm A holds":
            mr(mrec_both(lambda R: leaf(mread(xrun(R, "L", ms0), 1), "rate", f=changed(lambda v: mread(mrun(R, "A", ms0), 1)["rate"])))),
        f"{MR_FILE} edited: one run of arm U said to have scaled inputs": mr(mrec_both(lambda R: xrun(R, "U", ms1).update(inputs="scaled"))),
        f"{MR_FILE} without its part on the two arms beside the plan, with calibration.json and the page left as they were": mr(unreadable(without_extra)),
        f"{MR_FILE} edited: one stored pair sum of arm L moved by 0.000001 while its weights stay": mr(mrec_both(lambda R: leaf(mread(xrun(R, "L", ms0), 2000), "pair_sums", 0, f=lambda v: v + 1e-6))),
        f"{MR_FILE} edited: one hidden unit said to be active on 200 more rows at the last reading of a run of arm U, with its share": mr(mrec_both(u_rows), "mr_data"),
        "calibration.json: arm L of the mirror-image test said to pass in 3 of 3 seeds at its last reading": mr(res(lambda B: leaf(B, "mirror", "beside", "L", "pass", f=changed(lambda v: n_s)))),
        "the check's own count of arm L at its last reading given as 3 of 3 seeds": mr(own(lambda B: leaf(B, "mirror", "beside", "L", "pass", f=changed(lambda v: n_s)))),
        "the seeds of arm A that pass at 100,200 steps given as 3 of 3, in calibration.json and the check's numbers alike": mr(beside_as(a_at_300)),
        "the reading from which on all seeds of arm A pass given as the one at 100,200 steps, in calibration.json and the check's numbers alike": mr(beside_as(all_from_300)),
        "the seeds of arm B that had passed before its rate was lowered given as 2 of 3, in calibration.json and the check's numbers alike": mr(beside_as(b_before_2)),
        "the largest pair sum of one run of arm L at its last reading given as 0.000001, in calibration.json and the check's numbers alike":
            mr(both(lambda B: next(r for r in B["mirror"]["extra"] if r["arm"] == "L")["last"].update(pair_sum_max_abs=1e-6))),
        "the count of arm L edited in the item on the stored model below the lead":
            mr(need(pg(into_line("- The model stored with the pipeline:", lambda ln: ln.replace(l_now, f"steps: {n_s if Bs_['L']['pass'] != n_s else 0} of {n_s} seeds pass", 1))))),
        "the layout: what is to be read with the rule's sentence left out of the limit on the stored model": mr(need(lay(in_line(("- The stored model's last layer (",), no_qual)))),
        "the layout: what is to be read with the rule's sentence left out of the item on the stored model below the lead": mr(need(lay(in_line(("- The model stored with the pipeline:",), no_qual)))),
        "the layout: what is to be read with the rule's sentence left out of the paragraph on how the test came out": mr(lay(in_line((how_,), no_qual))),
        "the layout: 'not the step count alone' printed whatever arm L gives": mr(lay_any(rate_only)),
        "the layout: the two arms beside the rule described without the words that their outcome was known beforehand": mr(lay(lambda t: t.replace(", so their outcome was known beforehand", ""))),
        "the layout: all seeds of arm A said to pass from the first reading at which one of them passes": mr(lay_any(first_any_as_all)),
        "the layout: where S4 does not hold, the page does not say so beside the rule's sentence": mr(lay_any(lambda t: t.replace(K_MRF_S4 + " ", ""))),
        "the layout: 'S2 then shows only that lowering the rate afterwards does not undo it' printed whatever the seeds of arm B did": mr(lay_any(b_only)),
        "the layout: this project's step counts said to be all below arm A's first passing reading, whatever that reading is":
            mr(lay_any(lambda t: t.replace(K_MRF_SAY["range"]["not_below"], K_MRF_SAY["range"]["below"])), "keras2"),
        "the layout: the count of the fresh networks without the words that they are three starts":
            mr(lay(lambda t: re.sub(r"; these \d+ networks are \d+ starts \(.*?arm M starts where arm A starts", "", t, count=1))),
        "the layout: the paragraph on the design says again that arms A, B and M run for about that many steps":
            mr(lay(in_line((design_,), lambda ln: ln.replace("Arms A, B and M were given about that step count, and arm B that last rate; this does not repeat the stored model's training.",
                                                           "Arms A, B and M run for about that many steps, and arm B ends at that rate."))), "mr_model"),
        "the layout: an epoch said to be steps of 32 rows each":
            mr(lay(in_line((design_,), lambda ln: re.sub(r"One epoch is ([\d,]+) steps: [\d,]+ of (\d+) rows and a last one of \d+ rows\.", r"One epoch is \1 steps of \2 rows.", ln)))),
        "the layout: where no fresh network passes, the page still says that the test shows what is enough": mr(lay_any(enough_always)),
        "the layout: the wording for an outcome in which no fresh network passes without the mark of the round": mr(lay_any(lambda t: t.replace(f" ({T26F_WORDED}, {T26})", ""))),
        "the layout: the paragraph on the design without the sentence on what was reworded after the fourth review":
            mr(lay(in_line((design_,), lambda ln: re.sub(" " + re.escape(T26F_REWORDED) + r" \(.*$", "", ln)))),
        "the layout: the paragraph on how the test came out without the words that the number of arm M is printed rounded up since the fourth review":
            mr(lay(in_line((how_,), lambda ln: re.sub(r" The furthest that a pair sum of arm \w+ is from its start " + re.escape(T26F_UP) + r" \([^)]*\)\.", "", ln)))),
        "the sides: 'not the step count alone' given when arm L passes in one seed of three": mr(fn_as(so=lambda a_, l_, u_, n_: "rate" if (a_ == n_ and 0 < l_ < n_) else mr_so(a_, l_, u_, n_))),
        "the sides: the test said to show what is enough when a network passes and no arm in all of its seeds": mr(fn_as(enough=lambda v, c: "enough" if c else "none")),
        "the sides: S2 said to show only that the lowered rate does not undo it, although a seed stopped passing":
            mr(fn_as(b_side=lambda b_, c, w, n_: "only_not_undone" if b_ == n_ else mr_b_side(b_, c, w, n_))),
        "the sides: 'all below' given when the highest step count is the step count of the first passing reading":
            mr(fn_as(range=lambda h, f_: "never" if f_ is None else "below" if h <= f_ else "not_below")),
        "the sides: a number that stands after 'no further than' rounded to the nearest": mr(fn_as(up=lambda x, d: round(x, d))),
        "the sentence where S1 and S2 are yes and S3 is no given as that of the rate lowered at the end, by run's function and the check's own alike, with calibration.json, the check's numbers and the page made by them":
            mr(alike_yes_yes_no),
        "the sentence on steps printed beside that of the lowered rate where S1 and S3 are yes, by run's function and the check's own alike": mr(fn_as(sentence=steps_too, own_sentence=steps_too_own)),
        f"{RUN_ALL} with a check command for this page that does not have --mirror-full": lambda: {"run_all": changed(lambda t: t.replace(" --mirror-full\n", "\n"))(get("run_all"))},
        f"{RUN_ALL} with --mirror-full only in the comment above its check command, and --mirror-fullest in the command":
            lambda: {"run_all": changed(lambda t: t.replace(" --mirror-full\n", " --mirror-fullest\n"))(get("run_all"))},
        f"{RUN_ALL} with a line that makes the record of the mirror-image test with --mirror short":
            lambda: {"run_all": changed(lambda t: t.replace("scripts/calibration_keras2.py --mirror full ", "scripts/calibration_keras2.py --mirror short "))(get("run_all"))},
        "the layout: the furthest that a pair sum of arm M is from its start printed rounded down": mr(lay(in_line((how_,), one_less(far_m)))),
        "the layout: the furthest that a pair sum moved in the pilot under the matching loss printed rounded down": mr(lay(in_line((pilot_p,), one_less(far_p)))),
        "the furthest that a pair sum of arm M is from its start edited on the page to one unit of its last digit less": mr(pg(into_line(how_, one_less(far_m)))),
        "the commit's brief (git's answer made up) with a pair sum of its pilot that moved by 0.000005":
            mr(lambda: {"mr_commit": [changed(lambda v: v.replace("(moved by 0.000004)", "(moved by 0.000005)"))(x) if x.startswith("Pilot (seed ") else x for x in get("mr_commit")]}),
        "the lowest share of rows of the brief's pilot given as 37 % in calibration.json and in the check's numbers alike":
            mr(both(lambda B: leaf(B, "mirror", "committed", "pilot", "active_percent", 0, f=changed(lambda v: 37)))),
        "the layout: the paragraph on the pilot says that the record's figures are the same as the brief's":
            mr(lay(in_line((pilot_p,), lambda ln: ln.replace("these differ.", "the same at the brief's rounding.")))),
        f"{MR_FILE} edited: in the pilot with unscaled inputs the pair sum of the unit without an active row moved by one float32 step at its last reading, with every sum of its reading worked out again":
            mr(mrec_both(still_moves)),
        f"{MR_FILE} edited: every run of arm L holds a learning rate of 0.00002 from its first epoch on": mr(mrec_both(l_rate), "mr_model"),
        # ---- the mirror-image test (added after the third review, T-26)
        f"{MR_FILE} edited: the step count of one reading of arm A one higher": mr(mrec_both(lambda R: leaf(mread(mrun(R, "A", ms1), 2000), "steps", f=lambda v: v + 1))),
        f"{MR_FILE} edited: arm B's rate at its first reading after the switch given as the rate held before":
            mr(mrec_both(lambda R: leaf(mread(mrun(R, "B", ms0), 1280), "rate", f=changed(lambda v: mread(mrun(R, "B", ms0), 1277)["rate"])))),
        f"{MR_FILE} edited: arm C's rate given as lowered one reading early, at the end of its last epoch at the held rate":
            mr(mrec_both(lambda R: leaf(mread(mrun(R, "C", ms0), 45), "rate", f=changed(lambda v: mread(mrun(R, "C", ms0), 48)["rate"])))),
        f"{MR_FILE} edited: the record said to be the short version": mr(mrec_both(lambda R: R.update(kind="short"))),
        f"{MR_FILE} cut off in the middle, so that it cannot be read, with calibration.json and the page left as they were": mr(unreadable(lambda t: t[: len(t) // 2])),
        f"{MR_FILE} with one reading that lacks its weights, with calibration.json and the page left as they were": mr(unreadable(lambda t: json.dumps(lacking(json.loads(t))))),
        f"{MR_FILE} edited: said to be written by Keras 2.11.0": mr(mrec_both(lambda R: R["versions"].update(keras="2.11.0"))),
        f"{MR_FILE} edited: one weight of a last layer given with more digits than a float32 has, with every sum of its reading worked out again": mr(mrec_both(weight_as("A", ms1, 2000, lambda v: v + 1e-12))),
        f"{MR_FILE} edited: one stored pair sum moved by 0.000001 while its weights stay": mr(mrec_both(lambda R: leaf(mread(mrun(R, "A", ms0), 2000), "pair_sums", 0, f=lambda v: v + 1e-6))),
        f"{MR_FILE} edited: the stored sum of the two biases of one reading given with the other sign": mr(mrec_both(bias_sign)),
        f"{MR_FILE} edited: one weight of arm B moved by one float32 step at a reading before its rate is lowered, with every sum of its reading worked out again": mr(mrec_both(weight_as("B", ms0, 300, up32, 1, 0))),
        f"{MR_FILE} edited: one weight of arm C moved by one float32 step at epoch 10, with every sum of its reading worked out again": mr(mrec_both(weight_as("C", ms0, 10, up32))),
        f"{MR_FILE} edited: arm M of one seed given the start of another seed, with every sum of its reading worked out again": mr(mrec_both(start_of_other)),
        f"calibration.json: one weight of its copy of {MR_FILE} changed in the eighth digit": mr(res(lambda B: leaf(mread(mrun(B["mirror"]["record"], "A", ms1), 2000), "kernel", 0, 0, f=lambda v: v + 1e-8))),
        "calibration.json: arm C of the mirror-image test said to pass in 1 of 3 seeds": mr(res(lambda B: B["mirror"]["arms"]["C"].update({"pass": 1}))),
        "calibration.json: S1 of the mirror-image test given as mixed": mr(res(lambda B: leaf(B, "mirror", "rule", "S1", "verdict", f=changed(lambda v: "mixed")))),
        "calibration.json: the furthest that a pair sum of arm M is from its start given as 0.0005": mr(res(lambda B: B["mirror"]["rule"]["S4"].update(furthest_from_start=0.0005))),
        "calibration.json: the stored model's largest pair sum given as 6.0 float32 spacings": mr(need(res(lambda B: B["mirror"]["stored_model"].update(pair_sum_in_spacings=6.0)))),
        "the check's own verdict of the mirror-image test: S2 given as no": mr(own(lambda B: leaf(B, "mirror", "rule", "S2", "verdict", f=changed(lambda v: "no")))),
        f"{MR_FILE} edited at the last reading of arm A (one pair sum of 0.5), in calibration.json's copy and the check's alike, with the counts and the sentence left as they were": mr(mrec_kept(pair_of_half)),
        f"{MR_FILE} edited at a middle reading of arm M (one pair sum 0.002 from its start), in calibration.json's copy and the check's alike, with S4 left as it was":
            mr(mrec_kept(weight_as("M", ms0, 300, lambda v: float(np.float32(v + 0.002))))),
        "the sentence of the mirror-image test given as that of the lowered rate, in calibration.json and the check's numbers alike":
            mr(both(lambda B: leaf(B, "mirror", "sentence", f=changed(lambda v: [MR_SENTENCES["few"]])))),
        "the count of arm A with float32 sums given as 2 of 3, in calibration.json and the check's numbers alike": mr(both(lambda B: leaf(B, "mirror", "arms", "A", "pass_in_float32", f=changed(lambda v: 2)))),
        f"{MR_FILE} edited: in the pilot with unscaled inputs a second hidden unit active on 2,000 rows at epoch 10": mr(mrec_both(second_unit)),
        f"{MR_FILE} edited: every run of arm B ends at a learning rate of 0.00002": mr(mrec_both(rate_of_b), "mr_model"),
        "a largest pair sum edited in its table on the page (arm C, the last reading)": mr(pg(into_line(last_row, lambda ln: ln.replace("0.0", "0.1", 1)))),
        "the count of arm A edited in the paragraph on how the mirror-image test came out":
            mr(pg(into_line("How the test came out, by the rule fixed beforehand", lambda ln: ln.replace(f"arm A passes in {a_pass} of", f"arm A passes in {a_pass - 1 if a_pass else 1} of", 1)))),
        "the rule: a bound that leaves out the sum of the two biases": mr(fn_as(passes=lambda k_, b_: max(pairs_(k_)) <= MIRROR_SUM and biggest(k_) >= MIRROR_WEIGHT)),
        "the rule: a bound that allows a pair sum of up to 0.0001": mr(fn_as(passes=lambda k_, b_: max(pairs_(k_) + [abs(b_[0] + b_[1])]) <= 10 * MIRROR_SUM and biggest(k_) >= MIRROR_WEIGHT)),
        "the rule: a bound that asks for no largest weight": mr(fn_as(passes=lambda k_, b_: max(pairs_(k_) + [abs(b_[0] + b_[1])]) <= MIRROR_SUM)),
        "the rule: a bound that asks for a largest weight above 1.0, where the brief says at least 1.0":
            mr(fn_as(passes=lambda k_, b_: max(pairs_(k_) + [abs(b_[0] + b_[1])]) <= MIRROR_SUM and biggest(k_) > MIRROR_WEIGHT)),
        "the rule: yes given when two of three seeds pass": mr(fn_as(verdict=lambda c, of: MR_WORDS[0] if c >= of - 1 else MR_WORDS[1] if c == 0 else MR_WORDS[2])),
        "the rule: no given when one of three seeds passes": mr(fn_as(verdict=lambda c, of: MR_WORDS[0] if c == of else MR_WORDS[1] if c <= 1 else MR_WORDS[2])),
        "the rule: S4 without its bound on the pair sums": mr(fn_as(s4=lambda c, far: c == 0)),
        "the rule: S4 said to hold although a seed of its arm passes": mr(fn_as(s4=lambda c, far: far <= MR_FAR)),
        "the rule: a sentence that names steps although S3 is yes": mr(fn_as(sentence=names_steps)),
        "the rule: 'not explained' printed when S1 is mixed and S2 is no": mr(fn_as(sentence=lambda s1, s2, s3: ["not"] if (s1, s2, s3) == ("mixed", "no", "no") else mr_sentence(s1, s2, s3))),
        "the rule: the sentence of the rate lowered at the end printed when S1 is mixed and S2 is yes":
            mr(fn_as(sentence=lambda s1, s2, s3: ["low"] if (s1, s2) == ("mixed", "yes") and s3 != "yes" else mr_sentence(s1, s2, s3))),
        "the rule: the sentence of the lowered rate added when S3 is mixed": mr(fn_as(sentence=lambda s1, s2, s3: mr_sentence(s1, s2, "yes" if s3 == "mixed" else s3))),
        "the rule: counts that take arm C's runs for arm B's": mr(fn_as(rule=arms_exchanged)),
        "the rule: S4 from the last reading of arm M only": mr(fn_as(rule=s4_last_only)),
        "the item on the stored model below the lead says again that why is not known":
            mr(need(pg(into_line("- The model stored with the pipeline:", lambda ln: ln[:ln.index("; Table")] + "), and why is not known from this page.")))),
        "the layout: the sentence of the rule left out of the limit on the stored model": mr(need(lay(in_line(("- The stored model's last layer (",), lambda ln: re.sub(clause, "", ln, count=1))))),
        "the layout: every place given the sentence of the lowered rate, whatever the outcome": mr(lay_any(all_few)),
        "the layout: a second sentence of the rule added to the paragraph after the table of the stored model":
            mr(need(lay(in_line(("What this last layer says, and what it does not",), lambda ln: ln + f" It is also '{MR_SENTENCES['not']}'.")))),
        "the layout: the paragraph on what the test shows without 'what is enough, not how the stored model was trained'":
            mr(lay(in_line(("What the test shows, and what it does not",), lambda ln: re.sub(r" So the test shows what is enough[^.]*\.", "", ln, count=1)))),
        "the layout: the limit on the stored model keeps 'than any network trained here'":
            mr(need(lay(in_line(("- The stored model's last layer (",), lambda ln: re.sub(r"any of the [\d,]+ networks of this project", "any network trained here", ln, count=1))))),
        "the layout: where the rule names no reason, the sentence of the steps is printed":
            mr(lay_any(lambda t: t.replace("The rule fixed before the runs names no reason for these counts", f"By the rule fixed before the runs, a last layer that exact is '{MR_SENTENCES['steps']}'"))),
        "the layout: the item on the stored model in the list of what is not covered says again that why is not known":
            mr(lay(in_line(("- The stored model's p on real points was not measured", "- The stored model was not run"), lambda ln: re.sub(r"Rewritten after the third review.*?are not at hand\.", NC_WHY[1], ln, count=1)))),
        "one word of the quoted rule changed on the page (S3 asks for 2 of 3 seeds)": mr(pg(lambda t: t.replace("> S3, the lowered rate at few steps: yes if arm C passes in 3 of 3", "> S3, the lowered rate at few steps: yes if arm C passes in 2 of 3", 1))),
        "the item on the sentence given another wording in calibration.json and in the check's numbers alike ('is added if S3 is yes or mixed')":
            mr(both(lambda B: leaf(B, "mirror", "committed", "items", len(MR_QUOTES) - 1, f=changed(lambda v: v.replace("is added if S3 is yes", "is added if S3 is yes or mixed"))))),
        "the commit's brief (git's answer made up) with S1 asking for 2 of 3 seeds":
            mr(lambda: {"mr_commit": [changed(lambda v: v.replace("passes in 3 of 3 seeds", "passes in 2 of 3 seeds"))(x) if x.startswith(MR_QUOTES[0]) else x for x in get("mr_commit")]}),
        "the commit's brief (git's answer made up) with a fifth sentence between quotation marks in its item on the sentence":
            mr(lambda: {"mr_commit": [x + " 'explained by the data' in no case." if item_s(x) else x for x in get("mr_commit")]}),
        "the commit's brief (git's answer made up) with a bound of 0.0001 on a last layer":
            mr(lambda: {"mr_commit": [x.replace(f"is above {MIRROR_SUM:.5f}, beside", f"is above {10 * MIRROR_SUM:.4f}, beside") for x in get("mr_commit")]}),
        "the commit's brief (git's answer made up) without its words that the pilot is the only run made so far":
            mr(lambda: {"mr_commit": [x.replace(f" ({MR_ONLY})", "") for x in get("mr_commit")]}),
        "git's answer made up: the commit of the rule is no ancestor of HEAD": mr(place("mr_added", lambda B: B.update(rule_before_head=False))),
        f"git's answer made up: the commit of the rule is no ancestor of the commit that first added {MR_FILE}": mr(place("mr_added", lambda B: B.update(rule_before_it=False)), "mr_commit"),
        f"{MR_FILE} added a second time by a commit on a branch that starts before the commit of the rule and is merged afterwards (a real git state)":
            mr(lambda: {"mr_added": k_mr_added_elsewhere(a, get("top"))}),
        f"{MR_FILE} edited: the sha256 of one of the group's eight files": mr(mrec_both(lambda R: R["data"]["files"].update({next(iter(R["data"]["files"])): "0" * 64})), "mr_data"),
        f"{MR_FILE} edited: the checksum of the scaled inputs": mr(mrec_both(lambda R: R["data"].update(x_scaled_sha256="f" * 64)), "mr_data"),
        "the rows of the mirror-image test drawn again with another seed of the draw": mr(lambda: {"mr_data": k_mr_data(a, plan={**MR_PLAN, "keep_seed": MR_PLAN["keep_seed"] + 1})}, "mr_data"),
        f"{MR_FILE} edited: one hidden unit said to be active on 200 more rows at the last reading of a run of arm C, with its share": mr(mrec_both(more_rows), "mr_data"),
        f"{MR_FILE} edited: the first layer at the end of one run given as that of another seed":
            mr(mrec_both(lambda R: mrun(R, "A", ms0).update(first_layer_at_the_end=copy.deepcopy(mrun(R, "A", ms1)["first_layer_at_the_end"]))), "mr_data"),
        "a second run of the mirror-image test in which one weight of arm C differs by one float32 step at its last reading": mr(again_as(again_weight), "mr_again"),
        "a second run of the mirror-image test in which the loss of one reading of the pilot differs in its last digit":
            mr(again_as(lambda A: leaf(A, "pilot", 1, "readings", 1, "loss", f=lambda v: float(np.nextafter(v, 2 * v)))), "mr_again"),
        "a second run of the mirror-image test under another version of TensorFlow": mr(again_as(lambda A: A["versions"].update(tensorflow="2.10.1")), "mr_again"),
        "a second run of the mirror-image test in which one hidden unit of arm A is active on one row more at epoch 30":
            mr(again_as(lambda A: leaf(mread(mrun(A, "A", ms0), 30), "active_rows", 0, f=lambda v: v + 1)), "mr_again"),
        "a second run of the mirror-image test that trained one run less": mr(again_as(lambda A: A["runs"].pop()), "mr_again"),
        f"{MR_FILE} edited: one weight of arm C moved by one float32 step at epoch 75, with every sum of its reading and every number made from it worked out again":
            mr(mrec_both(weight_as("C", ms0, 75, up32)), "mr_again"),
        "factor 0.6 in one halved score array": arr(HALF_TAG[1], "v2_B_", lambda src, got: src * np.float32(0.6)), "one value of a halved score array moved by one float32 step": arr(HALF_TAG[1], "v2_B_", bump),
        "the 0.65 array made in float32 arithmetic": arr(T65_TAG, "v2_B_", lambda src, got: src * np.float32(T65)),
        "the unchanged copy holding an array of run 2": arr(SAME_TAG, "v2_B_", lambda src, got: k_scores(a, RUN_TAG[2])[k_scores(a, SAME_TAG).files[0]]),
        "an array of the halved pair file left unhalved": arr(HALF_TAG[1], "v2pair_B_", lambda src, got: src),
        "two neighbouring waters of the unchanged copy's list exchanged": ident("i", swap2), "one q of the unchanged copy's list moved by one float32 step": ident("q", bumpq),
        "a halved list whose pool comes from the unhalved scores": remade("pool"), "a halved list ordered with the unhalved p": remade("p"), "a halved list ordered by q alone": remade("q"),
        "the halved list of run 2 held against the halved scores of run 3": lambda: made_as(HALVED[2], lambda: k_made(a, P, Z[HALVED[2]], HALF_TAG[3], pid0)),
        "the row of run 2 scored from the list of run 3": lambda: with_K(yardstick={**K["yardstick"], REF_LABELS[1]: K["yardstick"][REF_LABELS[2]]}),
        "one value of energy_soft.json's row of run 1 changed by one": soft_changed,
        "the 9SMI count made on the list of another structure": lambda: published(k_smi(S9, wrong[wrong < len(S9["dw"])])),
        "the 9SMI count with new waters taken as more than 1.0 A from a deposited water": smi_new_r, "one recorded sha256 changed in one digit": res(sha_changed),
        "a network's y inverted": res(y_inverted), "the Brier scores of one network exchanged (as output, halved)": res(brier_swapped), "the calibration error of run 1 counted in five bins": res(five_bins),
        "the pooled best factor of run 1 fitted on the halved log-odds": res(t_doubled), "the reliability table made from run 2": res(rel_run2),
        "the second version of the five-network average computed as the third": res(ens_23), "the mix table's rows of random and near-miss empty points exchanged": res(mix_swapped),
        "the grid table's two columns of waters exchanged": res(grid_swapped), "the halved pool of one structure counted from the mean log-odds": res(pool_logodds),
        "the pool at 0.65 given as the halved pool": res(pool_65), "one paired difference with its sign flipped": res(sign_flipped), "the rule's gap taken from three reference lists": res(gap_of_three),
        "the paired difference of run 1 taken against the refit list": res(against_refit), "'<' for '<=' at 1.0 A in the overlap": res(overlap_as(strict)),
        "the halved list of run 1 held against the final list of run 2 in the overlap": res(wrong_partner), "the overlap counted on lists that were not cut": res(overlap_as(uncut)),
        "one verdict changed in calibration.json and the page made again from it": res(verdict_changed), "F7 marked the other way round": res(f7_turned),
        "the forecast tested on the map waters' mean difference": res(forecast_map), "F8's identical points counted against the final list of run 2": res(f8_run2),
        "an expectation reworded in calibration.json and on the page": res(reworded), "a line number of the group's script shifted by one": res(line_shifted),
        "the effect of a 0.9 cut-off given as unchanged": res(effect_changed), "one table cell edited on the page": pg(cell), "one number in a sentence edited on the page": pg(sentence),
        "one verdict word changed on the page": pg(word), "a sentence below a table removed": pg(no_takeaway),
        "the halved list renamed on the page with the word it must not carry": pg(lambda t: t.replace("| halved, run 1 |", "| calibrated, run 1 |", 1)),
        "a quoted expectation reworded on the page": pg(lambda t: t.replace("> F7: of a halved list's waters, 60 to 90 %", "> F7: of a halved list's waters, 50 to 90 %", 1)),
        "the paired differences of runs 1 and 2 exchanged on the page (read by row and column labels alone)": lay(columns), "an overlap count edited on the page (read by row and column labels alone)": lay(count_edited),
        "made-up data: best factor of head 1 set to 0.60": toy_as(toy_t), "made-up data: Keras's loss moved by 0.001": toy_as(toy_loss), "a stored Keras line number shifted by one": toy_as(toy_line),
        "a changed file outside the two paths in git status": lambda: {"status": status + " M water_ab/README.md\n"},
        "a training set's carried waters given as its deposited waters": res(ts_swapped), "the 9SMI share of all new waters given as the share of the comparable ones": res(smi_of_new),
        "the lists cut to 2,000 waters counted at 2,300": res(smi_cut), "the waters that only the halved list has taken at 2.4 A for 1.0 A": res(smi_only_far),
        "a one-water row given the committed verdict": res(smi_one_water), "one confirmed water more among the waters the cut leaves out": res(cut_off_changed),
        "the share of the gain with the halved and the best-factor cross-entropies exchanged": res(gain_exchanged), "the five-network average's halved cross-entropy taken from its third version": res(gain_third),
        "the order-only list of run 1 given as the final list itself": res(order_unhalved), "the cells outside F7's bounds left out": res(f7_cells), "one of the eight quoted items left out": res(item_left_out),
        "one weight of the stored model's last layer with its sign changed": need(both(model_sign)), "a line number of the pipeline's script shifted by one": need(own(pipe_line)),
        "a published list among the files changed since the commit": lambda: {"since": since + "\nwater_ab/results_cionly/waters/7R44_waters.pdb\n"},
        "a file of the stored model among the files changed since the commit": lambda: {"since": since + "\nwater_ab/model/model.json\n"},
        "one reference value of the committed text changed by one": ref_changed, "made-up data: the raw outputs under the matching loss made mirror images": toy_as(toy_head2),
        "the verdict for the share of all new waters changed on the page (read by row and column labels alone)": lay(verdict_edited),
        # ---- after the second review
        "factor 0.6 in one halved score array of run 2": arr(HALF_TAG[2], "v2_B_", lambda src, got: src * np.float32(0.6)),
        "one value of a halved pair array of run 3 moved by one float32 step": arr(HALF_TAG[3], "v2pair_B_", bump),
        "the halved list of run 3 held against the halved scores of run 2": lambda: made_as(HALVED[3], lambda: k_made(a, P, Z[HALVED[3]], HALF_TAG[2], pid0)),
        "the list at factor 0.65 held against the halved scores of run 1": lambda: made_as(LIST65, lambda: k_made(a, P, Z[LIST65], HALF_TAG[1], pid0)),
        "the unchanged copy's list held against the halved scores of run 1": lambda: made_as(SAME, lambda: k_made(a, P, Z[SAME], HALF_TAG[1], pid0)),
        "the check's pilot values marked as not reproduced": own(lambda B: B["pilot"].update(reproduced=False)),
        "one network counted as trained with the structure it is judged on": lambda: {"unseen": get("unseen") - 1},
        "the check's forward pass 0.00002 away from the stored predictions": lambda: {"worst": 2e-5}, "a ninth item in the commit's block of expectations": lambda: {"committed": list(committed) + ["F9: a ninth item"]},
        "a quoted line of the group's script not found at its line": own(lambda B: B["group"]["head"][0].update(found_at=[])),
        "the loss line of the project's own train.py not found": own(lambda B: B["group"]["own"].update(loss=None)),
        "a script other than calibration.py among the files changed since the commit": lambda: {"since": since + "\nwater_ab/scripts/energy_soft.py\n"},
        "the brief's block of expectations reworded in a later commit": lambda: {"brief_history": list(get("brief_history") or []) + [("0000000", list(committed[:-1]) + [committed[-1] + " and more"])]},
        "one of the 75 networks given a mirror-image last layer": mirror_net,
        "the page's count of networks that pass the bound given as 1, in calibration.json and in the check's number alike": both(lambda B: B["own_last_layers"].update({"pass": 1})),
        "run's forward-pass difference three times as large in calibration.json": res(lambda B: B.update(forward_pass_largest_difference=3 * B["forward_pass_largest_difference"])),
        "one number of the test points changed in calibration.json": res(points_changed),
        "one count of a changed score file edited in calibration.json": res(lambda B: leaf(B, "score_files", SCORE_TAGS[0], "equal", f=lambda v: v - 1)),
        "one value of the yardstick's row of run 1 changed in calibration.json": res(lambda B: leaf(B, "yardstick", REF_LABELS[0], "found", f=lambda v: v + 1)),
        "a setting changed in calibration.json (waters 2.5 A apart)": res(lambda B: B["settings"].update(MIN_SEP=2.5)), "a number in calibration.json that the check does not count": res(lambda B: B.update(extra=1)),
        "a training set's replaced empty points counted among those found again": res(split_wrong),
        "the share for single networks, taken together, given as the unweighted mean's": res(lambda B: B["gain_both"]["1"]["together"].update(single=copy.deepcopy(B["gain_both"]["1"]["own"]["single"]))),
        "the network of 8OM1 left out of those that are worse halved": res(worse_left_out),
        "one standard error of the waters only one list has halved in calibration.json": res(lambda B: leaf(B, "ninesmi_only_se", "1", ONLY[0], "se", f=lambda v: v / 2)),
        "the largest pair sum of the 75 networks given as their smallest": res(lambda B: leaf(B, "own_last_layers", "weight_sum_max_abs", 1, f=lambda v: B["own_last_layers"]["weight_sum_max_abs"][0])),
        "a line number of accuracy_values shifted by one": res(lambda B: leaf(B, "group", "accuracy", 0, "first", f=lambda v: v + 1)),
        "one of the pilot's values of this run changed in calibration.json": res(lambda B: leaf(B["pilot"], *first_number(B["pilot"]), f=lambda v: v + 1)),
        "a seventh sentence in the lead": lay(into_line(lead_start, lambda ln: ln + " This is one sentence more.")),
        "two parts of the lead joined into one of more than 40 words": lay(into_line(lead_start, lambda ln: ln.replace("; on made-up data", ", on made-up data", 1))),
        "the word it must not carry written into a sentence by the layout": lay(into_line(limit0, lambda ln: ln + " The halved p is calibrated.")),
        "a sentence that says halving improves the list": lay(into_line(limit0, lambda ln: ln + " Halving improves the list.")), "a sentence below a table left out by the layout": lay(no_takeaway),
        "a listed copy that --tamper has no maker for": lambda: {"makers": frozenset(get("makers")) - {BROKEN[0]}},
        # ---- the sentences in words
        "made-up data: the halved cross-entropy of the first pairing 0.002 above that of the true probability": both(toy_part("1", lambda r: r.update(ce_halved=r["ce_true"] + 0.002))),
        "made-up data: the raw outputs under the matching loss given as mirror images": both(toy_part("2", lambda r: r["mirror"].update(corr=-1.0, sum_sd=0.01))),
        "made-up data: the cross-entropy of p under the first pairing given as Keras's loss plus 0.01": both(toy_part("1", lambda r: r.update(ce_output=r["keras_loss"] + 0.01))),
        "made-up data: a pair sum under the matching loss given as changed by 0.3 in training": both(toy_part("2", lambda r: r["pairs"].update(weight_sum_change_max_abs=0.3))),
        "half of the test points of one structure given as waters": both(lambda B: B["points"][pid0].update(share=0.5)), "one best factor counted as not below one": both(lambda B: B["all"].update(t_below_one=B["all"]["t_below_one"] - 1)),
        "the best factor of run 1, all networks together, given as 0.80": both(lambda B: B["pooled"]["1"].update(t=0.80)),
        "the top bin of the reliability table exchanged between the output and the halved p": both(rel_top),
        "the mean best factor of the halved five-network average of run 1 given as 0.9": both(lambda B: leaf(B, "ensembles_per_run", "1", ENS[1], "t", 0, f=lambda v: 0.9)),
        "every share of the gain of the five-network average given without its sign": both(gain_abs),
        "the best factor on the first mix with near-misses given as that of the test points": both(lambda B: B["mix"][mixes[0]]["pooled"].update(t=B["pooled"]["1"]["t"])),
        "the last bin of the grid given as many points on a water as it has points": both(grid_full),
        "the points that leave the pool of run 1 given as the whole pool": both(lambda B: B["pool"]["1"]["all"].update(leave=B["pool"]["1"]["all"]["as_output"])),
        "one water of a training set given as neither deposited nor carried": both(lambda B: B["training_sets"][TARGET].update(other_waters=1)),
        "one new empty point more in a training set": both(lambda B: B["training_sets"][TARGET].update(empty_new=B["training_sets"][TARGET]["empty_new"] + 1)),
        "the refit of run 1 given no grid point shared with run 1": both(lambda B: B["overlap"][refit]["all"].update(identical=0)),
        "the order-only list of run 1 given as identical to the final list": both(lambda B: B["order_only"][_ordn[1]]["all"].update(identical=B["settings"]["placed"])),
        "the control with the unhalved p given as failed in one run": both(lambda B: B["order_only_control"].update({next(iter(B["order_only_control"])): False})),
        "definition B given as not within definition A in run 1": both(lambda B: B["ninesmi_only_se"]["1"].update(B_in_A=False)),
        "plot_water_data given a second call, from main.py": need(both(acts_second)), "the smallest pair sum among the 75 networks given as twice the stored model's": need(both(exact_lost)),
        # ---- Keras 2.10.0 (added after the second review, T-24)
        "one loss of Keras 2 changed in calibration.json's copy of the record": k2(rec_json(lambda B: leaf(B, "record", "fresh", "keras", "graph", "evaluate", f=lambda v: v + 1e-3))),
        "the checksum of the made-up points changed in one digit in calibration.json": k2(rec_json(lambda B: leaf(B, "data_sha256", str(seed0), f=lambda v: ("0" if v[0] != "0" else "1") + v[1:]))),
        "the highest step count of the project's networks one higher in calibration.json": k2(rec_json(lambda B: leaf(B, "own_steps", "highest", f=lambda v: v + 1))),
        f"{K2_FILE} written by Keras 2.11.0": k2(rec_as(lambda R: R["versions"].update(keras="2.11.0"))), f"{K2_FILE} written with --any-version": k2(rec_as(lambda R: R["wanted"].update(any_version=True))),
        f"{K2_FILE}: the made-up data trained for 20 epochs": k2(rec_as(lambda R: R["toy"]["settings"].update(epochs=20))),
        f"{K2_FILE}: a quoted line of Keras 2 not found": k2(rec_as(lambda R: R["lines"]["rows"][2].update(line=None, text=None))),
        f"{K2_FILE}: a quoted line of Keras 2 one line further down than in the wheel": k2(rec_as(lambda R: leaf(R, "lines", "rows", 0, "line", f=lambda v: v + 1)), "k2_wheel"),
        "a file inside the wheel with another sha256 than the record has": k2(place("wheel", lambda B: next(iter(B["files"].values())).update(sha256="0" * 64)), "k2_wheel"),
        "another wheel than the one whose digest is typed in the script": k2(place("wheel", lambda B: B.update(sha256=B["sha256"][::-1])), "k2_wheel"),
        f"{K2_FILE}: one weight of the untrained network changed": k2(rec_as(lambda R: leaf(R, "fresh", "weights", 0, 0, 0, f=lambda v: v + 0.01))),
        f"{K2_FILE}: the loss by hand with a sigmoid on each raw output given as the loss from the two softmax probabilities":
            k2(rec_as(lambda R: R["fresh"]["by_hand"].update(sigmoid_each=R["fresh"]["by_hand"]["softmax_binary"]))),
        f"{K2_FILE}: the control's losses moved by 0.0001": k2(rec_as(lambda R: [r.update({c: r[c] + 1e-4 for c in ("evaluate", "train_on_batch", "fit")}) for r in R["fresh"]["control"]["keras"].values()])),
        f"{K2_FILE}: one trained weight of the made-up data changed": k2(rec_as(lambda R: leaf(k2row(R, seed0, "1"), "weights", 2, 0, 0, f=lambda v: v + 0.01))),
        f"{K2_FILE}: the slope of the first pairing given as that under the installed Keras": k2(rec_as(lambda R: k2row(R, seed0, "1").update(slope=row_of(K["toy"], "1")["slope"]))),
        f"{K2_FILE}: the checksums of the made-up points of the two seeds exchanged": k2(rec_as(lambda R: R["toy"].update(data_sha256=dict(zip(R["toy"]["data_sha256"], reversed(list(R["toy"]["data_sha256"].values()))))))),
        "one weight of the stored model changed in the file as the check reads it": k2(place("k2_model_file", lambda B: leaf(B, "weights", 0, 0, 0, f=lambda v: v + 0.01)), "k2_model", "k2_dowserpy"),
        f"{K2_FILE}: the stored model's loss by hand moved by 0.001": k2(rec_as(lambda R: leaf(R, "stored_model", "by_hand", "sigmoid_each", f=lambda v: v + 1e-3)), "k2_model"),
        f"{K2_FILE}: the stored model with another sha256": k2(rec_as(lambda R: R["stored_model"].update(sha256="0" * 64)), "k2_model"),
        f"{K2_FILE}: one step more in the stored model's optimizer record": k2(rec_as(lambda R: leaf(R, "stored_model", "optimizer", "steps", f=lambda v: v + 1)), "k2_model", "k2_dowserpy"),
        "a file of the group's repository that holds one of the metric names": k2(place("k2_found", lambda B: B["dowsernn"]["found_in"].append({"file": "train_model.py", "names": list(R2["search"]["names"][:1]), "the_stored_model": False})), "k2_model"),
        f"{K2_FILE}: a quoted line of the group's script one line further down": k2(rec_as(lambda R: R["group_script"]["rows"][2].update(line=R["group_script"]["rows"][2]["line"] + 1, found_at=[R["group_script"]["rows"][2]["line"] + 1]))),
        f"{K2_FILE}: the handler of the try statement given as one for AttributeError": k2(rec_as(lambda R: R["group_script"]["try"]["handlers"][0].update(text="except AttributeError:", catches="AttributeError"))),
        "a second run with another loss of the untrained network (by 0.0001)": k2(place("k2_again", lambda B: leaf(B, "fresh", "keras", "graph", "evaluate", f=lambda v: v + 1e-4)), "k2_again"),
        "a second run made by another version of Keras": k2(place("k2_again", lambda B: B["versions"].update(keras="2.11.0")), "k2_again"),
        "a second run whose slope on the made-up data differs by 0.02": k2(place("k2_again", lambda B: leaf(B, "toy", "rows", 0, "slope", f=lambda v: v + 0.02)), "k2_again"),
        # ---- the fix round after the review of T-24: the reviewer's edits, at the reviewer's sizes
        f"{K2_FILE} edited: the stored learning rate given as 0.000019 in both of its places": k2(rec_both(lr_edited), "k2_model", "k2_dowserpy"),
        f"{K2_FILE} edited: the untrained network's loss by evaluate in graph mode given as 0.853683": k2(rec_both(lambda R: R["fresh"]["keras"]["graph"].update(evaluate=0.853683))),
        f"{K2_FILE} edited: the stored model's loss given as 19.861495": k2(rec_both(lambda R: R["stored_model"].update(evaluate=19.861495)), "k2_model"),
        f"{K2_FILE} edited: the largest difference of predict from the softmax given as 0.0000001": k2(rec_both(lambda R: R["stored_model"].update(predict_minus_softmax_max_abs=1e-07)), "k2_model", "k2_dowserpy"),
        f"{K2_FILE} edited: Keras's loss of the first pairing on the made-up data of the second seed given as 0.46492": k2(rec_both(lambda R: k2row(R, seed1, "1").update(keras_loss=0.46492))),
        f"{K2_FILE} edited: the control's loss by fit in eager mode given as 1.092053": k2(rec_both(lambda R: R["fresh"]["control"]["keras"]["eager"].update(fit=1.092053))),
        f"{K2_FILE} edited: the trained last layer of one network of the made-up data times 1.002, with every measure of its row worked out again from the changed weights": k2(rec_both(row_scaled), "k2_again"),
        "a second run whose slope on the made-up data differs by 0.009": k2(place("k2_again", lambda B: leaf(B, "toy", "rows", 0, "slope", f=lambda v: v + 0.009)), "k2_again"),
        "a second run whose best factor on the made-up data of the second seed differs by 0.009": k2(place("k2_again", lambda B: leaf(B, "toy", "rows", 2, "t", f=lambda v: v + 0.009)), "k2_again"),
        "a second run that reads the stored learning rate as zero": k2(place("k2_again", lambda B: [B["stored_model"][k_].update(learning_rate=0.0) for k_ in ("optimizer", "optimizer_after_loading")]),
                                                                       "k2_again", "k2_model", "k2_dowserpy"),
        "a second run with another loss of the untrained network by fit in eager mode (by 0.000009)": k2(place("k2_again", lambda B: leaf(B, "fresh", "keras", "eager", "fit", f=lambda v: v + 9e-6)), "k2_again"),
        "a second run with another loss of the stored model (by 0.000009)": k2(place("k2_again", lambda B: leaf(B, "stored_model", "evaluate", f=lambda v: v - 9e-6)), "k2_again", "k2_model", "k2_dowserpy"),
        "a second run in which one loss by hand differs in its last digit": k2(place("k2_again", lambda B: leaf(B, "fresh", "by_hand", "sigmoid_each", f=lambda v: float(np.nextafter(v, 2.0)))), "k2_again"),
        f"{K2_FILE} edited: a quoted line of Keras 2 given at the second line of its function with the same text": k2(rec_both(twin_line), "k2_wheel"),
        f"{K2_FILE} edited: what two quoted lines of Keras 2 do, exchanged": k2(rec_both(what_exchanged)),
        f"{K2_FILE}: a quoted line of Keras 2 not said to be the first line of its function with its text": k2(rec_as(lambda R: R["lines"]["rows"][-2].update(first_in_function=False))),
        "Keras 2: the loss of a softmax layer of its own that names Keras's function given as the loss from the two softmax probabilities":
            k2(rec_both(lambda R: way(R, "Activation(", True)["evaluate"].update(graph=R["fresh"]["by_hand"]["softmax_binary"]))),
        "Keras 2: a softmax by tf.nn.softmax said to be made by Keras's own softmax function": k2(rec_both(lambda R: way(R, "Dense(2, activation=tf.nn.softmax)", False).update(made_by_keras_softmax_function=True))),
        f"{K2_FILE} edited: one loss of another way of writing the last layer moved by 0.000009":
            k2(rec_both(lambda R: leaf(way(R, "Activation(", False), "evaluate", "eager", f=lambda v: away(v, R["fresh"]["by_hand"]["softmax_binary"], 9e-6)))),
        "Keras 2: one loss of the control moved by two spacings of float32, inside its tolerance":
            k2(rec_both(lambda R: leaf(R, "fresh", "control", "keras", "graph", "evaluate", f=lambda v: away(v, R["fresh"]["by_hand"]["softmax_binary"], 2 * float(np.spacing(np.float32(v))))))),
        f"{K2_FILE}: two ways of writing the last layer exchanged": k2(rec_as(lambda R: R["fresh"]["ways"].insert(0, R["fresh"]["ways"].pop(1)))),
        "a loss of another way of writing the last layer edited in its table on the page": k2(pg(k2_way_cell)),
        f"{K2_FILE} edited: the stored model's cross-entropy of p without a clip given as the loss by Keras's formula with its clip":
            k2(rec_both(lambda R: R["stored_model"]["by_hand"].update(cross_entropy_p=R["stored_model"]["by_hand"]["softmax_binary"])), "k2_model"),
        f"{K2_FILE} edited: Keras's own categorical cross-entropy of the stored model moved by 0.000009":
            k2(rec_both(lambda R: leaf(R, "stored_model", "evaluate_categorical", f=lambda v: away(v, R["stored_model"]["by_hand"]["cross_entropy_p"], 9e-6))), "k2_model"),
        f"{K2_FILE} edited: one point more at which the clip changes p, untrained network": k2(rec_both(lambda R: leaf(R, "fresh", "clipped_points", f=lambda v: v + 1))),
        f"{K2_FILE} edited: one point more at which the clip changes p, stored model": k2(rec_both(lambda R: leaf(R, "stored_model", "clipped_points", f=lambda v: v + 1)), "k2_model", "k2_dowserpy"),
        f"{K2_FILE} edited: one stored prediction of the stored model moved by 0.0001": k2(rec_both(lambda R: leaf(R, "stored_model", "predictions", 0, 0, f=lambda v: v + 1e-4)), "k2_model", "k2_dowserpy"),
        "the learning rate of the stored model's training record changed in the file as the check reads it": k2(place("k2_model_file", lambda B: B.update(learning_rate=1.9e-05)), "k2_model", "k2_dowserpy"),
        "Keras 2: the names of the model loaded without its training record given without their prefix": k2(rec_both(no_prefix4), "k2_model"),
        "Keras 2: the step count of the model loaded and trained for one batch given as that of one batch": k2(rec_both(lambda R: R["saved_names"]["cases"][2].update(steps=1)), "k2_model"),
        "the number of network files in the runs folder one higher in calibration.json": k2(rec_json(lambda B: leaf(B, "own_steps", "network_files_in_the_runs_folder", f=lambda v: v + 1))),
        f"{K2_FILE}: the columns of the group's input files given as its hidden_dim":
            k2(rec_as(lambda R: R["group_script"]["data"].update(columns=[int(next(r["value"] for r in R["group_script"]["rows"] if r["key"] == "hidden_dim"))]))),
        # ---- renamed files and files that git status is told not to look at: real git states, each made in a temporary clone
        "an exempt file renamed by a commit (a real git state)": moved(lambda: SINCE_EXEMPT[2], "water_ab/tools"),
        "a published list renamed by a commit (a real git state)": moved(lambda: tracked(lists_folder), "water_ab/old"),
        "a file of an earlier results folder moved into this page's folder by a commit (a real git state)": moved(lambda: tracked("water_ab/results*", own_folder, lists_folder, os.path.dirname(SINCE_EXEMPT[0])), own_folder),
        "a staged rename of an exempt file into this page's folder (a real git state)": moved(lambda: SINCE_EXEMPT[1], own_folder, commit=False),
        "a changed exempt file marked skip-worktree (a real git state)": marked("--skip-worktree"), "a tracked file marked assume-unchanged (a real git state)": marked("--assume-unchanged"),
        "a second run in which keras.saving has a load_model": k2(place("k2_again", has_load), "k2_again"),
        "a loss of Keras 2 edited in its table on the page": k2(pg(k2_cell)),
        "a quoted line of Keras 2 edited on the page": k2(pg(lambda t: into_line("| " + code(R2["lines"]["rows"][0]["file"]) + " | ", lambda ln: ln.replace("_keras_logits = x", "_keras_logits = y", 1))(t))),
        "Keras 2: the line that asks for the raw input placed below the line with the sigmoid": k2(rec_both(line_swapped)),
        "Keras 2: one loss of the untrained network given as the loss from the two softmax probabilities": k2(rec_both(lambda R: R["fresh"]["keras"]["eager"].update(fit=R["fresh"]["by_hand"]["softmax_binary"]))),
        "Keras 2: the control's losses given as those of the first network": k2(rec_both(control_as_first)),
        "Keras 2, made-up data: the first pairing given the slope of the matching loss": k2(rec_both(slope_of_2)),
        "Keras 2, made-up data: the last layer given another start than under the installed Keras": k2(rec_both(lambda R: leaf(k2row(R, seed0, "2"), "pairs", "start", "weight_sum_max_abs", f=lambda v: v + 0.1))),
        "Keras 2: one of the metric names found in a file of the group's repository": k2(rec_both(name_found), "k2_model"),
        "Keras 2: keras.saving given a load_model": k2(rec_both(has_load), "k2_model"),
        "Keras 2: the names of the network built and saved given without their prefix": k2(rec_both(no_prefix), "k2_model"),
        # ---- the files changed since the commit: the two scripts of the page and the one named exemption
        f"a fourth file of the {OTHER_WORD} folder among the files changed since the commit": lambda: {"since": since + "\n" + os.path.dirname(SINCE_EXEMPT[0]) + "/clusters.csv\n"},
        "one of the three exempt files touched by a second commit (git's answer made up)": lambda: {"since_log": {**log0, SINCE_EXEMPT[0]: ["0" * 40] + list(log0.get(SINCE_EXEMPT[0]) or [])}},
        "the exempt commit replaced by another hash (git's answer made up)": lambda: {"since_log": {k_: ["0" * 40 for _ in v] for k_, v in log0.items()}},
        "this page found to read a file of the page whose files are exempt (the test's answer made up)": lambda: {"reads": {**get("reads"), "faults": ["opened: " + SINCE_EXEMPT[0]]}},
        "a script whose name begins like the page's second script among the files changed since the commit": lambda: {"since": since + "\n" + OWN_SCRIPTS[1][:-3] + "_other.py\n"}}
    return mk


def cmd_check(a):
    t0 = time.time()
    X_ = {"T": json.load(open(os.path.join(a.out, "toy.json")))}
    J, text = json.load(open(os.path.join(a.out, "calibration.json"))), open(os.path.join(a.out, "calibration.md")).read()
    K = own_numbers(a, X_)
    if not K["group"]["dowserpy_read"] and J["group"]["dowserpy_read"]:
        # run was given the pipeline's folder and the check is not: the pipeline's rows are taken as calibration.json has them, and the check says so
        K["group"].update(dowserpy=J["group"]["dowserpy"], dowserpy_read=True, shown=[j if j["repo"] != "dowsernn" else k for k, j in zip(K["group"]["shown"], J["group"]["shown"])],
                          stored_model=J["group"]["stored_model"], pipeline_acts=J["group"]["pipeline_acts"])
        X_["pipeline_taken"] = True
    K["mirror"] = json.loads(json.dumps(k_mirror(a, K["group"]["stored_model"])))   # added after the third review (T-26); after the lines above, because the stored model's figures are part of it
    X_["mirror_unreadable"] = (K["mirror"] or {}).get("unreadable")                  # a file that is no record of the test: the check goes on without it, and two lines fail on it
    K["mirror"] = None if X_["mirror_unreadable"] else K["mirror"]
    lines, W = check_lines(), world(a, X_, K, J, text)
    makers = copy_makers(a, X_, W)
    dict.__setitem__(W, "makers", frozenset(makers))
    real = run_lines(W, lines)
    bad = 0
    for key in LINE_KEYS:
        ok, what, detail, _ = real[key]
        bad += not ok
        print(f"{LINE_NO[key]:3d} {'ok    ' if ok else 'FAILED'} {what}" + (f"  [{detail}]" if detail and not ok else ""), flush=True)
    print(f"check: {len(LINE_KEYS)} lines, {'all ok' if not bad else f'{bad} FAILED'} [{time.time() - t0:.0f} s]", flush=True)
    missed = wrong = 0
    if a.tamper:
        if bad:
            print("tamper: not run, because the check itself fails", flush=True)
        else:
            flat, hit, skipped, whys = [c for _, cs in COPIES for c in cs], set(), [], set()
            for k, (name, kind, aim, alone) in enumerate(flat, 1):
                try:
                    O = makers[name]()
                except (Exception, SystemExit) as e:
                    missed += 1
                    print(f"  broken copy {k:3d} NOT MADE   {name}  [{e!r}]", flush=True)
                    continue
                if O is None or isinstance(O, str):   # the copy cannot be made in this run: None = the pipeline was not read; a word = what else is missing (NOT_MADE)
                    skipped.append(name)
                    whys.add(O or "pipeline")
                    print(f"  broken copy {k:3d} not run    {name}  [{NOT_MADE[O or 'pipeline'][0]}]", flush=True)
                    continue
                res = run_lines(World({**W, **O}), lines, only={key for key in LINE_KEYS if real[key][3] & set(O)})
                off = [key for key in LINE_KEYS if key in res and not res[key][0]]
                ok = aim in off and (not alone or off == [aim])
                missed, hit = missed + (not ok), hit | set(off)
                print(f"  broken copy {k:3d} {'caught    ' if ok else 'NOT CAUGHT'} {name}  [{kind}; aimed at line {LINE_NO[aim]}" + (", which has to fail alone" if alone else "") +
                      f"; {len(res)} lines run again; failed: {', '.join(str(LINE_NO[x]) for x in off) or 'none'}]", flush=True)
            exempt = set(DEPENDENT) | {x for w in whys for x in (PIPELINE_LINES if w == "pipeline" else NOT_MADE[w][1])}
            unset, unaimed = [key for key in LINE_KEYS if key not in hit], [key for key in LINE_KEYS if key not in {c[2] for c in flat}]
            wrong = int(not set(unset) <= exempt) + int(set(unaimed) != set(DEPENDENT))
            nos = lambda keys: ", ".join(str(LINE_NO[x]) for x in keys) or "none"  # noqa: E731
            print(f"tamper: {len(flat)} broken copies, {len(flat) - missed - len(skipped)} caught, {missed} not caught" + (f", {len(skipped)} not run" if skipped else "") + f" [{time.time() - t0:.0f} s]", flush=True)
            print(f"tamper: numbered lines that no broken copy set off: {nos(unset)} (allowed: none but line {nos(DEPENDENT)}" + ("; the lines on the pipeline, which was not read" if "pipeline" in whys else "") +
                  "".join(f"; line {nos(NOT_MADE[w][1])}, because {NOT_MADE[w][0]}" for w in sorted(whys - {"pipeline"}) if NOT_MADE[w][1]) + ")", flush=True)
            print(f"tamper: numbered lines that no broken copy is aimed at: {nos(unaimed)} (has to be line {nos(DEPENDENT)}, which cannot fail unless another line fails with it)", flush=True)
    print("PASS" if not bad and not missed and not wrong else "FAIL", flush=True)
    if bad or missed or wrong:
        raise SystemExit(1)


_json_lines = (LINE_NO[f"json:{SECTIONS[0][1][0]}"], LINE_NO[f"json:{SECTIONS[-1][1][0]}"])
COVERS = ("Every array of the changed score files is the stored array times its factor (one half; 0.65; one), value for value.",
          "The list fitted on the unchanged copy of the scores equals the final list in every array of every structure.",
          "Each list made with a changed p follows from its changed scores: its pool is the points with a five-network p of 0.5 or more, and placing the stored q × that p greedily, 2.4 Å apart, "
          "gives the stored waters in their order and their scores.",
          "The list files have the sha256 written in `calibration.json`; the rows of the three final lists equal the stored rows of `energy_soft.json`; the 9SMI count gives the stored result of the 9SMI page for the published list.",
          "The 75 networks are read again with other code (their weights without Keras), each was trained without the structure it is judged on, and the forward pass gives the stored predictions; "
          "the figure that `calibration.json` holds for `run`'s forward pass is held against the check's own. "
          "Cross-entropy, Brier score, calibration error, best factor and the share of the gain reached by halving are computed by other formulas (the best factor as the root of a derivative, "
          "not by a search for the lowest cross-entropy) and compared with `calibration.json`: counts have to be equal, other numbers within 0.000001, a best factor within 0.00002. "
          "The share of the gain in both ways of averaging, the same share by held-out structure and the list of the networks that are worse halved are worked out with those formulas too.",
          "What a training set holds is counted a second way: deposited and carried waters from the notes each training file carries, where `run` counts them from the array of kinds; "
          "and the split of its empty points (found again in the mix files, replaced, new) from the notes `empty`, `empty_replaced` and `empty_added`, where `run` matches the points by their coordinates.",
          "The candidate grid, its bins and the pools are counted again with other code.",
          "The overlaps of the lists are counted again from all pairwise distances (1.0 Å included). The rows with only the order changed are made again, and with the unhalved p the same code has to give the final list back.",
          "The gap G, the paired differences, the verdicts and the expectations F1 to F8 are worked out again, with the numbers of the expectations typed in a second time. "
          "The 9SMI result in other ways of counting is worked out again with the check's own count and rule; the standard errors of §smi_only§ are worked out again with exact fractions, "
          "and that the waters of its definition B are among those of definition A is tested with sets.",
          "The eight quoted items are those of the commit, word for word, and the block holds no ninth; the reference values are read from the committed text itself (`git show`), by the names of the measures, "
          "and compared with what is counted; the pilot's values come out again. In every later commit that changes the brief, its block of expectations is the committed block or is absent.",
          "The made-up-data numbers lie in their bands, the sums of the pairs of last-layer weights among them; the Keras lines are searched again in the installed package.",
          "The quoted lines of the group's repository, of the pipeline (if its folder is given) and of the project's own training script stand in the files at their line numbers. "
          "With the pipeline's folder, the stored model's last layer is read a second time by walking the file and held against a bound: a softmax layer of two outputs, binary cross-entropy in the stored "
          "training configuration, mirror-image columns. This tests that the layer fits the first pairing; it does not test how the model was trained. "
          "The same bound is applied to the last layers of the project's 75 networks, read from their files without Keras, as a control: the line prints how many pass and fails if the page gives another count. "
          "Where each quoted place of the pipeline acts is tested against the lines found in its files: where the function that makes the plot is called, where its helper is used, and between which lines each row lies.",
          "The page: it is the page that `calibration.json` gives; every number in a table cell or a sentence is the check's own number at the printed rounding; the main result tables are also read by their row and column labels with a second mapping; every table has one sentence above and one below; "
          f"the lead has at most six sentences, and no part of it between two full stops or semicolons has more than {LEAD_WORDS} words; the word that the halved p must not be called is nowhere on it; "
          f"none of {len(PHRASINGS)} phrasings that would claim a better list stands on it unless a measure moved up, which is a test of those phrasings and not of the claim; "
          "and the sentences that say something in words about the numbers (a fixed list of them in the script, `word_claims`) hold for the check's numbers, each within the bound that its line of the check prints.",
          f"`git status --porcelain` shows no uncommitted change outside the script and this folder (line {LINE_NO['git_status']}); of a line for a renamed or copied file both paths count, and the line fails "
          "if `git ls-files -v` marks a tracked file as skip-worktree or assume-unchanged, because `git status` says nothing about a change of a file so marked "
          f"(both added in the fix round after the review of {T24}; before it a staged rename into this folder, or a file so marked, passed). "
          "`git diff --name-only --no-renames` from the commit of the expectations to the present one names no file of an earlier results folder, "
          f"of the published lists or of the stored model, and no script that the measures are made with (any script of `water_ab/scripts` but this page's own two, `calibration.py` and `{K2_SCRIPT}`; "
          f"the second was added after the second review, {T24}). With `--no-renames` a file that a commit moved is among the names under its old path and under its new one "
          "(added in that fix round; before it git named only the new path, and a watched file moved elsewhere passed). "
          f"One named exemption was made in the round of {T24} (line {LINE_NO['git_since']}): the three files "
          + ", ".join(f"`{x}`" for x in SINCE_EXEMPT) + f" are let through if `git log` names commit `{SINCE_EXEMPT_COMMIT[:7]}` and no other as what touched them since the expectations were committed. "
          "That commit is another page's own fix round, made after this page's expectations were committed, and this page reads none of the three files. The line tests that reason in three ways: the project "
          "modules that this page's two scripts import, followed through their imports (import statements, and calls of `importlib.import_module` or `__import__` whose name is a plain string; another such "
          "call fails the line), do not include that page's script; no string written out in full in them holds its name, but for the three paths in this script; "
          "and no file that the checking process opened through Python's own `open`, and no module it imported, belongs to that page (`run` stops if it opened one). "
          "What these three tests do not see: a file that h5py opens; a file that another process opens; a file of that page reached through a hard link made elsewhere under another name; "
          "and a name put together at run time, which the string test cannot see and which is noted only if the file is then opened through Python's own `open` in this process. "
          "A fourth file of that folder, another commit on one of the three (a commit that renames or deletes one among them), another commit in place of the named one, "
          "or any other path under an earlier results folder or under `water_ab/scripts` fails the line as before.",
          "The broken copies listed below are the ones that `--tamper` makes: each has a maker, each is aimed at a numbered line, and their number on this page is the number made.",
          f"Keras 2.10.0 (added after the second review, {T24}; lines {LINE_NO[K2_LINES[0]]} to {LINE_NO[K2_LINES[-1]]}, which stand after the earlier lines so that those keep their numbers; "
          f"the tolerances, the test of the second run and lines {LINE_NO['claim:k2_ways']} and {LINE_NO['claim:k2_spacings']} are those of the fix round after the review of that round). "
          f"`{K2_FILE}` is tested as stored, without that version: `calibration.json`'s copy of it is the file, value for value; it was written by the version that the stored model's file records, without the option "
          "that lets another version write; its settings, seeds and pairings are those of `toy.json`; the checksums of its made-up points are those of the check's own generator; every loss by hand of the "
          f"direct test, of its control and of the {len(K2_WAYS)} ways of writing the last layer is worked out again from the stored weights by formulas of the check's own, and Keras's own losses, "
          f"which are float32 numbers, are held to them within a small whole number of spacings of float32 at the value: {K2_SPACINGS['raw']} where the raw outputs enter the loss and "
          f"{K2_SPACINGS['probabilities']} where the two softmax probabilities do (there the clip and Keras's constant inside the logarithms come in), the smallest whole numbers that are at least "
          f"{K2_MARGIN} times the largest difference in the record as stored (line {LINE_NO['claim:k2_spacings']} tests that this is so), and more than {K2_APART} from the losses of the other kind; "
          "what the record says each quoted line of Keras 2 does is held, word for word, against a table in this script, and each has to be said to be the first line of its function with its text; "
          "every measure of the made-up data is worked out again from the stored trained weights, and Keras's own loss on them is held to the loss by hand within the " + f"{K2_SPACINGS['raw']} spacings named above; "
          "the group's present script is read again, its quoted lines stand at their numbers, and the columns of its input files are read from their headers; "
          "the search for the metric names in the group's repository is made again; "
          "and the step counts of the project's networks are read a second way. With `--dowserpy` the stored model's weights, its optimizer record, the learning rate of its training record and its metric "
          "classes are read from the file by walking it with h5py; its losses by hand and the number of points that the clip changes are worked out again; the record's learning rate has to be the file's "
          "to the last digit; the largest difference of what Keras predicted, which the record stores pair by pair, from the check's own softmax of the raw outputs has to be the recorded one; "
          "and the pipeline's folder is searched again. Without `--dowserpy` these are NOT tested, the stored learning rate among them. "
          "With `--keras2-wheel` the quoted lines of Keras 2 are read in the wheel, whose sha256 has to be the "
          "digest typed in the script: each stands at its number, inside its function, and no line between the function's first line and it has the same text. "
          f"With `--keras2-python` `{K2_SCRIPT}` is run again into a temporary folder and held against the stored file: every value has to be equal, words, whole numbers, flags and every number to its "
          "last digit, with no tolerance and no option for one. On another machine, or with other builds of the packages, the last digits of the numbers that Keras makes can differ; that line then fails "
          "and prints how many values differ and the largest difference. "
          "What is not given prints NOT tested or NOT RUN in its line, and the broken copies that need it are not run.",
          f"The mirror-image test (added after the third review, {T26}; lines {LINE_NO[MR_LINES[0]]} to {LINE_NO[MR_LINES[-1]]}, which stand after the earlier lines so that those keep their numbers). "
          f"`{MR_FILE}` is tested as stored, without Keras 2.10.0: `calibration.json`'s copy of it is the file, value for value (line {LINE_NO['json:mirror']}); "
          f"it has the form of the plan typed in this script, and at every reading the step count is the epoch times the steps of an epoch and the rate is the plan's (line {LINE_NO['mr_form']}; "
          f"a file that cannot be read as such a record makes lines {LINE_NO['json:mirror']} and {LINE_NO['mr_form']} fail, and the lines after them then say NOT tested); "
          f"every sum that it stores is formed again from the stored float32 weights (line {LINE_NO['mr_sums']}); what has to be equal by construction is equal, value for value: arm B and arm A up to the epoch "
          f"at which arm B's rate is lowered, arm C and arm A up to epoch {MR_PLAN['short']['epochs']}, the start of arm M and of arm A (line {LINE_NO['mr_equal']}); "
          f"the largest pair sums, the counts of seeds that pass, S1 to S4 with S4's bound at every reading of arm M, and the sentence are formed again by code of the check's own (lines {LINE_NO['json:mirror']} "
          f"and {LINE_NO['mr_rule']}). The functions that give 'passes', the words yes, no and mixed, S4 and the sentence are each one function, used for the page; line {LINE_NO['mr_cases']} gives them "
          f"made-up cases typed from the sentences of the committed brief: {len(K_MR_LAYERS)} last layers for the clauses of the bound, {len(K_MR_OUTCOMES)} outcomes for the sentence, each also as a made-up "
          f"record, and every combination of three verdicts. Line {LINE_NO['mr_places']} reads the places of the page that speak of why a last layer can be that exact, on the page as it is and on pages laid out "
          f"for a made-up record of each outcome: each place has to hold the sentence that the rule allows and none of the others. Line {LINE_NO['mr_committed']} holds the quoted rule, item for item, against "
          f"`git show {MR_COMMIT}:{BRIEF}`, and asks git whether that commit is an ancestor of the commit that first added `{MR_FILE}`; where the file is in no commit yet the line says NOT tested for that part. "
          f"Line {LINE_NO['mr_data']} makes the rows again from your arrays with the check's own interpreter, whose numpy is newer than the one that wrote the record: the sha256 of the eight files, the kept rows, "
          "the scaled inputs and the labels have to be the record's, and the rows on which each hidden unit is active at the last reading of each run are counted again from the first layer that the record "
          f"stores. With `--keras2-python` line {LINE_NO['mr_again']} trains the short version again (the arm with few steps and the pilot whole, every other run to epoch {MR_PLAN['short']['epochs']}; "
          f"about a minute) and with `--mirror-full` beside it the full version (its {MR_RUNS_ALL} runs took {MR_FULL_TIME}, on the same four cores: the times differed from run to run, and why was not looked "
          f"into; measured after the fourth review, {T26}; the round before had said about ten minutes, for its {MR_RUNS_PLAN} runs); every value that the second run covers has to be equal to its last digit. "
          f"Without `--keras2-python` that line prints NOT RUN. Without `{MR_FILE}` in the output folder all of these lines print NOT tested.",
          f"What stands beside the rule of the mirror-image test ({T26F}, {T26}; lines {LINE_NO[MRF_LINES[0]]} to {LINE_NO[MRF_FILE_LINES[-1]]}, after the earlier lines, which keep their numbers). "
          f"The verdicts S1, S2 and S4, and the counts of the two arms beside the rule, rest on the last readings of runs of {MR_PLAN['arms']['A']['epochs']:,} epochs. Only the full second run "
          f"(`--keras2-python` with `--mirror-full`) trains these readings again. Without it they are tested as stored: line {LINE_NO['mr_again']} says so in its own words, and an edit of `{MR_FILE}` "
          "that changes them and is carried through `calibration.json` and the page then passes every line (the review made such edits: arm A made to fail, arms A and B made to fail). "
          f"The check command of `{RUN_ALL}` has `--mirror-full` since this round; line {LINE_NO['mrf_command']} reads that command in the file and fails if an option of the full check is missing "
          "(it reads the file's words; it does not run them). "
          f"The two arms beside the plan (arm L, arm U) are part of the lines on the record: its form (line {LINE_NO['mr_form']}), its sums (line {LINE_NO['mr_sums']}), their starts, which are arm A's "
          f"(line {LINE_NO['mr_equal']}), the rows of their last readings (line {LINE_NO['mr_data']}) and the second run (line {LINE_NO['mr_again']}). "
          f"Line {LINE_NO['mrf_beside']} forms the numbers that stand beside the rule again from the stored weights, in the line itself: the seeds of each arm that pass at each reading, from which reading "
          "on all seeds of arm A pass, arm B before its rate is lowered and at the end, arm C where its rate is lowered and at the end, and the last readings of arms L and U. "
          f"Each wording that has sides is worded by one function; line {LINE_NO['mrf_cases']} gives these functions and the check's own made-up cases typed from the brief of the round "
          f"({len(K_MRF_SO)} + {len(K_MRF_ENOUGH)} + {len(K_MRF_B)} + {len(K_MRF_RANGE)}, and {len(K_MRF_UP)} numbers to be rounded up). "
          f"Line {LINE_NO['mrf_places']} reads the page as it is and pages laid out for {len(K_MRF_PAGES)} made-up records, one for each side: each place that holds the rule's sentence has to hold, after it, "
          "what is to be read with it, the same text everywhere, with the wording of the side and of no other. "
          f"Line {LINE_NO['mr_places']} now also holds the item below the lead, the paragraph on what the test shows and the limit to the wording of their outcome: where no fresh network passes, the page may "
          "not say that the test shows what is enough. "
          f"Line {LINE_NO['mrf_upper']} reads the two numbers that say how far a pair sum moved at most from the text of the page and fails if one is below its value. "
          f"Line {LINE_NO['mr_cases']} got typed cases for the outcome of this run (S1 and S2 yes, S3 no), which had none, and for S1 yes with S3 yes. For that last outcome the committed item can be read in "
          "two ways: its sentence of the lowered rate 'is added', which can mean beside the sentence on steps, and 'then steps are not named as the reason', which leaves no room for that sentence. "
          "The script prints the sentence of the lowered rate alone, and the typed cases hold it to that. This is a reading of the item, not its only one; the outcome of this run is not such a case. "
          f"Line {LINE_NO['mr_committed']} reads the figures of the brief's own pilot from the commit.")
DEPENDENT_TEXT = (f"Lines that cannot fail on their own. Line {LINE_NO['page_lines']} (every line of the page against the same line laid out from the check's numbers) cannot fail unless line {LINE_NO['page_json']} "
                  f"(the page is the page that `calibration.json` gives) or one of the lines {_json_lines[0]} to {_json_lines[1]} (`calibration.json` against the check's numbers) fails with it: "
                  f"it compares what those lines already tie together, and an edit of the page sets off both it and line {LINE_NO['page_json']}. No broken copy is aimed at it. "
                  f"Two lines fail only if something changed after `run` wrote `calibration.json`: line {LINE_NO['json:settings']} (toy.json or a setting of the script) and line {LINE_NO['json:sha256']} (a list file). "
                  "Two lines of the earlier check repeated other lines and are dropped: that every changed score array is the stored one times its factor "
                  f"(lines {LINE_NO['scores:' + SCORE_TAGS[0]]} to {LINE_NO['scores:' + SCORE_TAGS[-1]]} test it) and that the first pool row is the pilot's (line {LINE_NO['pilot']} tests it). "
                  f"`--tamper` ends by printing the numbered lines that no broken copy set off and those that no copy is aimed at, and it fails unless the first list is empty or holds line {LINE_NO['page_lines']} alone "
                  f"and the second holds line {LINE_NO['page_lines']} alone. "
                  f"Added after the second review ({T24}): line {LINE_NO['json:keras2']} (`calibration.json`'s copy of `{K2_FILE}` against the file) is a further line that line {LINE_NO['page_lines']} can fail with; "
                  f"and where a run was not given the pipeline's folder, the wheel or the interpreter of Keras 2, the lines that then print NOT tested or NOT RUN "
                  f"(line {LINE_NO['k2_again']} without `--keras2-python`; without the stored model, lines {LINE_NO['k2_model']} and {LINE_NO['k2_search']} and "
                  f"lines {LINE_NO['claim:k2_names']} to {LINE_NO['claim:k2_prefix']}) are allowed in the first list, "
                  "and `--tamper` prints which and why. "
                  f"Added after the third review ({T26}): line {LINE_NO['json:mirror']} (`calibration.json`'s part on the mirror-image test against the check's own) is a further line that line "
                  f"{LINE_NO['page_lines']} can fail with. Line {LINE_NO['mr_again']} without `--keras2-python`, and lines {LINE_NO[MR_LINES[0]]} to {LINE_NO[MR_LINES[-1]]} without `{MR_FILE}`, "
                  "print NOT RUN or NOT tested and are then allowed in the first list. "
                  f"{T26F.capitalize()} ({T26}): lines {LINE_NO[MRF_LINES[0]]} to {LINE_NO[MRF_LINES[-1]]} print NOT tested without `{MR_FILE}` too. The broken copies that change a last reading of a long "
                  "run and carry the change through the page are made only with `--mirror-full`; without it `--tamper` prints that they were not run, and why.")
NOT_COVERED = ("The made-up-data numbers (§toy§ and §mirror§, and the pair sums of the last layer) are read from `toy.json`. Only `toy` can make them again (one to two minutes of training); the check holds them against bands and does not train. "
               "Training again on another machine can change their last digits.",
               "The yardstick's own counting (`energy_soft.measure`), the building blocks of the 9SMI test (`xstruct.py`) and the greedy placing (`followup.greedy`) are used by `run` and by the check alike. "
               "They are tied to stored results (the rows of `energy_soft.json`; 704 of 2,204; the stored lists), not written a second time; the check's line on the yardstick's rows and the 9SMI counts is such a tie.",
               "The second-stage fits are not repeated (about 13 minutes each). What is covered is their input (the changed scores), the unchanged copy, and that each stored list follows from its stored q; the q themselves are not made again.",
               "Which number stands at which place of the page is laid out by one function, used for the page and for the check's own copy of it, so a wrong choice of number for a place would be the same in both. "
               "Only the main result tables (best factors of the runs, pools, the two yardstick tables, paired differences, seven rows of the 9SMI result in other ways of counting, the two overlap tables, expectations) "
               "are read a second time by their row and column labels, with a mapping written apart; the other tables, the tables added after the second review among them, and the sentences are not.",
               "Numbers in fixed text are compared as text, not counted again: names such as 8OM1, 9SMI and 7R44, run numbers and seeds, table and section numbers, the numbers in column heads "
               "(0.4 to 0.6, 1.0 Å, 0.65), numbers inside quoted code and in the descriptions of effects, the numbers of the quoted block (these are compared with the commit), and the line numbers and counts of this section.",
               "Numbers written as words (one half, twice, about four in ten) and the explanations of terms are not counted; only the sentences in the script's list `word_claims` are tested.",
               "The line on phrasings tests a fixed list of phrasings. A claim of a better list made in other words would pass it.",
               "The pilot's values are typed into the script from the pilot's logs; the logs are not read.",
               "Without `--dowserpy` the pipeline's rows are printed as stored and not read again, and the stored model's last layer is not read, by `run` and by the check alike; "
               "if neither was given the folder, the lines on the pipeline print that they are not tested and their broken copies are not run.",
               "Whether the group's repository or the pipeline holds further places where the size of p matters: the tables list the places that were found by reading the scripts and by searching them for the names "
               "of the output. What each place does with p (the column of effects) and where it acts are this page's reading of the code; the pipeline was not run.",
               ("The stored model was not run and its p was not measured: its last layer, where it was read, fits the first pairing in direction, and nothing more is known from it. "
                f"Why it is a far more exact mirror image than any network trained here is not known. The record of Keras 2 (`{K2_FILE}`) was not in the output folder in this run, so how Keras 2.10 applies "
                "the stored pair of layer and loss is not shown on this page.",
                f"The stored model's p on real points was not measured, and the model was not trained further. Rewritten after the second review ({T24}): where the page shows it, the model was loaded by its own "
                "version and evaluated on made-up inputs, which says what that version computes for the file and nothing about the data it was trained on. "
                "Why its last layer is a far more exact mirror image than any network trained here is not known."),
               (f"`{K2_FILE}` was not in the output folder in this run; the lines on Keras 2 print that they are not tested.",
                f"Added after the second review ({T24}): the numbers of `{K2_FILE}` that only Keras 2.10.0 can make (its own losses, the trained weights of the made-up data, what the loaded model predicts, "
                f"the names in the files it saves, whether its `keras.saving` has a `load_model`) are read from that file. Only `{K2_SCRIPT}`, run with an interpreter that has that version, can make them again "
                "(about half a minute); the check does so only with `--keras2-python`, and otherwise holds them against the numbers it can work out without that version. "
                "The made-up batch of the direct test, the made-up inputs of the stored model and the made-up points are drawn by the same generator of numpy in that script and in the check; "
                "what is written a second time is the arithmetic on them."),
               ("",
                f"Added after the second review ({T24}): the wheel's sha256 is held against a digest typed into `{K2_SCRIPT}` and into this script from PyPI's record of the release; PyPI is not asked by either. "
                "The quoted lines of Keras 2 show the path that the loss takes; that no other line of that version changes the result is shown by running it, in the cases that were run, not by reading. "
                "The control and the other ways of writing the last layer were run with Keras 2.10.0 only, with the weights of one untrained network; the installed Keras was not given them. "
                f"Added in the fix round after the review of {T24}: the words of `{K2_FILE}` that only that environment can give (the versions of Python, TensorFlow, numpy and h5py, and the class path "
                "of the optimizer) are read from the file and are tested only with `--keras2-python`, by the second run. An edit of the stored trained weights of the made-up data that carries "
                "every measure of its row with it is seen only by that second run too: without it the check can work out the measures from the weights, not the weights. "
                "The stored learning rate and what Keras predicted for the stored model are held against the file only with `--dowserpy`. "
                "The group's present script was read as text and not run under either version; that its line would stop under Keras 2.10.0 is inferred from an attribute test. "
                "The tables on Keras 2 (§keras2§, §k2loss§, §k2toy§) are not among those read a second time by their row and column labels."),
               "The standard errors of §smi_only§ are binomial and take the two sides as independent samples. They are a description; no test is built on them.",
               "The other ways of counting the 9SMI result were chosen after the lists had been seen. The check counts them again; it cannot make them a test.",
               "The limits of section 7 are statements, not tests.")
NC_WHY = ("Why it is a far more exact mirror image than any network trained here is not known.", "Why its last layer is a far more exact mirror image than any network trained here is not known.")
# the sentence of the item on the stored model above that the mirror-image test replaces (one for each of its two forms): see page()
assert sum(w in s_ for x in NOT_COVERED if not isinstance(x, str) for s_ in x for w in NC_WHY) == 2
NOT_COVERED_T26 = (
    f"Added after the third review ({T26}): the weights of `{MR_FILE}` are read from that file. Only `{K2_SCRIPT} --mirror`, run with an interpreter that has Keras 2.10.0, can make them again. "
    f"The check does so only with `--keras2-python`: the short version, which trains the arm with few steps and the pilot whole and every other run to epoch {MR_PLAN['short']['epochs']}; with `--mirror-full` "
    "all of it. Without these the check holds the record against what it can form without training: the sums, the counts, the rule, and what has to be equal by construction. "
    "An edit of stored weights after that epoch which keeps these in step is then seen only with `--mirror-full`.",
    f"Added after the third review ({T26}): the rows on which the hidden units are active are counted again only at the last reading of each run, from the first layer that the record stores for it; "
    "at the earlier readings they are read from the file, and the losses of the readings are read from the file at every reading. Without your arrays in the folder of `--ci-dir` neither the rows nor "
    "the checksums of the data are made again.",
    f"Added after the third review ({T26}): the pilot in `{MR_FILE}` was run again by the script that wrote the record, after the rule was committed. The pilot run that was made before the commit is not read; "
    "the committed brief quotes its numbers.",
    f"Added after the third review ({T26}): the test has one data set, three seeds for each arm and one schedule for each arm, all fixed in the commit of the rule; other data, seeds or schedules were not run. "
    "The tables of the test (§mr_steps§, §mr_rule§) are not among those read a second time by their row and column labels.",
    f"Added after the third review ({T26}): the committed item on the sentence does not say what to print when S3 is yes and neither of its sentences on steps applies (S1 and S2 both no, or a mixed "
    "verdict). The script then prints the counts and names no reason. The outcome of this run is not such a case. "
    "The committed brief asks for the sums 'as float32 values'; the page forms them in plain floats from the float32 weights, as it does for the stored model, and gives the counts both ways.")
NOT_COVERED_T26F = (
    f"{T26F.capitalize()} ({T26}): the last readings of the runs of {MR_PLAN['arms']['A']['epochs']:,} epochs, on which S1, S2, S4 and the counts of arms L and U rest, are trained again only by "
    "`--keras2-python` with `--mirror-full`. In every other run of the check they are tested as stored.",
    f"{T26F.capitalize()} ({T26}): arms L and U are no part of the committed rule, and their outcome was known before they were run for the record. No rate between "
    f"{MR_PLAN['rate_low']:.5f} and {MR_PLAN['rate']:.4f}, no other schedule and no other seed was run: the page says what these runs give, not from which rate on steps are enough.",
    f"{T26F.capitalize()} ({T26}): the reason that the page gives for the difference between the figures of the brief's pilot and the record's (inputs scaled after or before the cast to float32) is "
    "what the fourth review reported. The script of the pilot that was run before the commit is not in the repository, and the check does not test that reason.",
    f"{T26F.capitalize()} ({T26}): 'committed before any run of these four arms' rests on the order of the commits (line {LINE_NO['mr_committed']}) and on the words of the committed brief. "
    "Nothing else in the repository shows when a run was made.",
    f"{T26F.capitalize()} ({T26}): for S1 yes with S3 yes the sentence printed is a reading of the committed item (see the item on what stands beside the rule above). "
    "The two tables added in this round (§mr_pass§, §mr_extra§) are not among those read a second time by their row and column labels.")
NO_MIRROR = (f"Added after the third review ({T26}): the record of the mirror-image test (`{MR_FILE}`, which `{K2_SCRIPT} --mirror` writes with an interpreter that has Keras 2.10.0) was not in the output "
             "folder in this run. The page then shows nothing of that test, and the lines of the check on it print that they are not tested.")
REVIEW = ("Review. A first independent review was made of the first version of this page and its script; its findings were confirmed and fixed in one round. "
          "A second independent review then covered what that round had added (what a training set holds, the share of the gain reached by halving, the two tables of the 9SMI result counted in other ways, "
          "the rows with only the order changed, the versions and the stored model's last layer, the further places in the scripts) and the self-check with its broken copies. "
          "It counted the added numbers again and found no wrong number. It found sentences that said more than the numbers show (on the stored model's last layer, on what a training set holds, "
          "on the networks that are worse halved, and in the take-aways of §gain§, §smi_more§ and §smi_only§), lines of the check that could not fail or tested less than they said, "
          "and a step of the reproduction that did not give this page. These were fixed in a second round: the sentences were reworded, the numbers marked as counted after the second review were added, "
          "and the check's lines and broken copies were rewritten. The work of that second round has not been reviewed.")


REVIEW_T24 = (f"After the second review one further round was made ({T24}); what it added is marked with that date where it stands. It added Keras 2.10.0, read and run by a second script, `{K2_SCRIPT}`, "
              f"whose record `{K2_FILE}` is read by `run`: the lines of that version (§keras2§), its own loss beside the losses by hand, with a control (§k2loss§), the made-up data trained under it (§k2toy§), "
              "the stored model loaded and evaluated by its own version, the stored file's optimizer record beside the step counts of the project's networks, the names in the files that version saves, "
              "and the group's present script read as text. The second sentence of the lead, the paragraph 'Which versions are which', the heading of §model§ and the paragraph after it were rewritten "
              "to say this, and the last item of the list below the lead was added; the limits and the list of what is not covered got their entries; "
              f"and the check got its lines {LINE_NO[K2_LINES[0]]} to {LINE_NO['claim:k2_prefix']} and the groups of broken copies that carry that date. "
              f"In the same round the line on the files changed since the commit of the expectations (line {LINE_NO['git_since']}) was changed: the page's own script became two named files, "
              f"and the line got the one named exemption described above. Since commit `{SINCE_EXEMPT_COMMIT[:7]}` that line had failed, so from then until this round the check did not pass at the head "
              "of the branch; the exemption is the change made for it.")


_fix_groups = [cs for g, cs in COPIES if "fix round" in g]
# what the fix round after the review of the T-24 round changed: listed below the paragraph on the reviews
REVIEW_FIX = (
    f"Tolerances. Keras 2's own losses are held to the losses by hand within {K2_SPACINGS['raw']} and {K2_SPACINGS['probabilities']} spacings of float32 at the value "
    f"(lines {LINE_NO['k2_fresh']} to {LINE_NO['k2_model']}; line {LINE_NO['claim:k2_spacings']} holds the two numbers to the record), in place of fixed bounds under which a number changed at the digits "
    f"this page prints had passed. The second run has to be equal to the record in every value (line {LINE_NO['k2_again']}), where numbers had been allowed to differ. With `--dowserpy` the stored learning rate "
    f"is read from the file's training record, and what Keras predicted for the stored model is stored in `{K2_FILE}` and held against the check's own softmax (line {LINE_NO['k2_model']}).",
    f"Renamed files. Line {LINE_NO['git_since']} asks git with `--no-renames`; line {LINE_NO['git_status']} counts both paths of a renamed or copied file and fails on a file marked skip-worktree or "
    "assume-unchanged. What the three tests of this page's reading do not see is listed in the item on git above.",
    f"Quoted lines of Keras 2. With the wheel, a quoted line has to be the first line of its function with its text; without any option, what the record says each line does is held, word for word, against a table "
    f"of this script (line {LINE_NO['k2_lines']}). `{K2_SCRIPT}` finds each line as the first of its function with the searched words and records that it did.",
    f"Which ways of writing the softmax keep the raw outputs. {len(K2_WAYS)} ways of writing the last layer were run with the weights of the first network (§k2loss§; lines {LINE_NO['k2_fresh']} and "
    f"{LINE_NO['claim:k2_ways']}): what decides is whether Keras's own softmax activation function made the output, not whether the softmax is a layer of its own. The last item of the list below the lead, "
    "the paragraph 'Which versions are which', §k2loss§ with its heading and its take-away, and the limit on that version in section 7 were rewritten to say this; the round before had said it of the layer's activation.",
    "The cross-entropy of p. The third column by hand of §k2loss§ is worked out without a clip, from the logarithm of the softmax; the round before had worked it out with Keras's clip, which changes the stored "
    "model's number and not the untrained network's. The paragraph after §k2loss§ says what the clip changes, Keras's own categorical cross-entropy of the stored model stands beside it, and the sentence on the "
    "stored model gives both numbers. The conclusion is the same.",
    f"The step of `run_all.sh` that makes `{K2_FILE}` names the patch version of Python and the version of h5py beside the versions of the other packages; an environment made with its lines as they stand gave the same file.",
    f"Wordings. The heading of §k2loss§ says that the statements of the test network are those of `build_NN` and that its sizes are the test's own; the test of saved names has a fourth case and gives the step "
    "count of each; the sentence on the step counts says which 75 networks are meant.",
    f"The check got lines {LINE_NO['claim:k2_ways']} and {LINE_NO['claim:k2_spacings']} and {sum(len(cs) for cs in _fix_groups)} broken copies in the {len(_fix_groups)} groups that name the fix round; "
    f"with them it had {LINE_NO[K2_LINES[-1]]} lines and {sum(len(cs) for g, cs in COPIES if T26 not in g)} broken copies.")
_t26_groups = [cs for g, cs in COPIES if T26 in g and T26F not in g]
_t26f_groups = [cs for g, cs in COPIES if T26F in g]
# the round of T-26: its entry in the list of what changed after the reviews. What was reviewed independently is said by one constant, T26_REVIEWED
REVIEW_T26 = (f"After the third review one further round was made ({T26}); what it added is marked with that date where it stands. It added a test of why a last layer can be as exact a mirror image as the "
              f"stored one: fresh networks trained under Keras 2.10.0 by `{K2_SCRIPT} --mirror`, whose record `{MR_FILE}` is read by `run`, judged by a rule that was committed before the runs "
              f"(commit `{MR_COMMIT}`). On the page it added the paragraphs on the test after §model§ with §mr_steps§ and §mr_rule§, the quoted rule, and the paragraph on the pilot. "
              "Four places that had said that the reason is not known now say what the rule allows: the item on the stored model below the lead, the paragraph after §model§, the limit on the stored "
              "model in section 7 and the item on the stored model in the list of what is not covered. "
              f"The check got its lines {LINE_NO[MR_LINES[0]]} to {LINE_NO[MR_LINES[-1]]} and {sum(len(cs) for cs in _t26_groups)} broken copies in the {len(_t26_groups)} groups that carry that date; "
              f"with them it had {LINE_NO[MR_LINES[-1]]} lines and {sum(len(cs) for g, cs in COPIES if T26F not in g)} broken copies. "
              f"The last item of the list above gave these two totals as they were at its round; it now gives that round's own. The new tables stand before the last two tables of the page, "
              "whose numbers moved up by two.")
# the round after the fourth review: its entry in the list of what changed after the reviews, item by item what the review found and what was done
REVIEW_T26F = (
    "What the test separates. The review found that the steps of the test were steps at the held rate, that every seed of arm B had passed before its rate was lowered, and that the same number of steps "
    "at the stored rate from the first step does not pass. Done: two arms beside the rule were trained for the record (arm L, the lowered rate from the first step; arm U, unscaled inputs) and are "
    f"shown in §mr_pass§ and §mr_extra§. They are no part of the rule, and their outcome was known beforehand. `{MR_FILE}` holds them under a key of their own; every value that it held before is unchanged. "
    "Wherever the rule's sentence stands, the same words now stand after it, made by one function from the record: at which rate and with which inputs the steps were made, from how many steps on all "
    "seeds pass, what the two arms give, and that the stored model's rates are not known. A paragraph says what the readings show of arms A, B and C. The rule, its counts and its sentence are as "
    "they were.",
    "Sentences that covered one side only. Where no fresh network passes, the page no longer says that the test shows what is enough; where S4 does not hold, it says so beside the rule's sentence; "
    "the sentence on arms A, B and M no longer reads as if the stored model's training had been repeated; and the count of the fresh networks says that they are three starts.",
    "Numbers. The two numbers that say how far a pair sum moved at most were rounded down and are now rounded up. The page gives the figures of the brief's own pilot beside the record's and says that "
    "they differ. An epoch is said to end with a step of fewer rows. The paragraph on the pilot gives the pair sums of the units that are hardly ever active.",
    f"The check. The outcome of this run had no typed case in line {LINE_NO['mr_cases']}; it has one now, and so has S1 yes with S3 yes. The check command of `run_all.sh` did not train the last "
    f"readings again; it has `--mirror-full` now, line {LINE_NO['mrf_command']} reads it there, and line {LINE_NO['mr_again']} and the item above say what rests on that. "
    f"The check got its lines {LINE_NO[MRF_LINES[0]]} to {LINE_NO[MRF_FILE_LINES[-1]]} and {sum(len(cs) for cs in _t26f_groups)} broken copies in the {len(_t26f_groups)} groups that are marked "
    f"'{T26F}'; it has {len(LINE_KEYS)} lines and {len(BROKEN)} broken copies. The entry above gave these two totals as they were at its round; it now gives that round's own. "
    "The two new tables stand before the last two tables of the page, whose numbers moved up by two again.")


def cmd_scores(a):
    """write the changed score files that the side lists are fitted on: every stored array of log-odds times one factor, under a model tag
    of its own (times 0.5 in float32, which is exact; times 0.65 in float64, stored as float32; the copy unchanged). A file that exists is
    left alone; `run` and `check` compare every array with the stored one times its factor"""
    S = os.path.join(a.work, "scores")
    jobs = [("h4", HALF_TAG[1], 0.5), ("h4.s2", HALF_TAG[2], 0.5), ("h4.s3", HALF_TAG[3], 0.5), ("h4", T65_TAG, T65), ("h4", SAME_TAG, 1.0)]
    for src, dst, t in jobs:
        for head in ("v2_B_", "v2pair_B_"):
            path = os.path.join(S, head + dst + ".npz")
            if os.path.exists(path):
                print("kept ", path)
                continue
            z = np.load(os.path.join(S, head + src + ".npz"))
            np.savez(path, **{k: z[k] if t == 1.0 else z[k] * np.float32(0.5) if t == 0.5 else (z[k].astype(np.float64) * t).astype(np.float32) for k in z.files})
            print("wrote", path, flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["toy", "scores", "run", "check"])
    ap.add_argument("--work", default="data/cionly", help="score files (scores/) and second-stage lists")
    ap.add_argument("--features", default="data/features", help="candidate grids and test points of the five structures")
    ap.add_argument("--mix", default="data/features_shellhn", help="the held-out structures' points in the training-like mix")
    ap.add_argument("--runs", default="data/runs_cionly_v2/ci_only", help="the stored networks and their held-out predictions")
    ap.add_argument("--ci-dir", default=os.environ.get("CI_DIR", "/home/user/wang-py/dowsernn/test_data"))
    ap.add_argument("--ref-dir", default="data/outside", help="folder that holds 9SMI.pdb")
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--soft", default="results_cionly/energy_soft/energy_soft.json", help="the stored reference rows of the yardstick")
    ap.add_argument("--missed", default="results_cionly/missed/missed.json", help="the stored 9SMI result of the published list")
    ap.add_argument("--out", default="results_cionly/calibration")
    ap.add_argument("--dowsernn", default="", help="the group's training repository (read only); empty: the parent folder of --ci-dir")
    ap.add_argument("--dowserpy", default="", help="the pipeline's folder (read only); empty: its rows are printed as stored and marked as not read again")
    ap.add_argument("--tamper", action="store_true")
    ap.add_argument("--keras2-python", default="", help=f"check: an interpreter that has Keras 2.10.0; {K2_SCRIPT} is run again with it into a temporary folder and held against the stored {K2_FILE}")
    ap.add_argument("--keras2-wheel", default="", help=f"check: the wheel of Keras 2.10.0 as a file; the quoted lines of {K2_FILE} are read in it")
    ap.add_argument("--mirror-full", action="store_true", help=f"check, with --keras2-python: train the full version of {MR_FILE} again (16 to 34 minutes were measured on four cores), where the check otherwise trains the short version")
    a = ap.parse_args()
    a.dowsernn = a.dowsernn or os.path.dirname(os.path.abspath(a.ci_dir))
    {"toy": cmd_toy, "scores": cmd_scores, "run": cmd_run, "check": cmd_check}[a.cmd](a)


if __name__ == "__main__":
    main()
