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
          -> <out>/calibration.json, calibration.md
  check   the numbers again from the inputs with other code, every number of the page traced to one of them, in
          numbered lines; with --tamper each broken copy is put in the place the lines read, every line that reads
          that place is run again, and the line the copy is aimed at has to fail. It ends with the lines that no copy
          set off. The group's repository is taken as the parent folder of --ci-dir unless --dowsernn names it.

What it does not do
  It trains no network of the project and fits no second stage: the changed score files and the second-stage lists
  made from them are read from <work> (they were written by ci_only.py stage2 on score files that hold the stored
  log-odds times one factor). It changes no file of the final pipeline: the final list, the networks and the stored
  model stay as they are. It does not call the halved p calibrated, and it does not turn p, in any version, into the
  chance that a cavity grid point or a listed water is a real water.

  python scripts/calibration.py toy
  python scripts/calibration.py scores
  python scripts/calibration.py run   --ci-dir "$CI_DIR" [--dowserpy <folder of the pipeline>]
  python scripts/calibration.py check [--tamper] --ci-dir "$CI_DIR" [--dowserpy <folder of the pipeline>]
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
import time
import zipfile
from fractions import Fraction
from types import SimpleNamespace

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.spatial import cKDTree
from scipy.special import expit

HERE = os.path.dirname(os.path.abspath(__file__))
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
    # the lead: at most six sentences, no part between two full stops or semicolons above 40 words (the check counts both); the numbers that do not fit stand in the list below it
    lead = P("Each first-stage network gives a point a number p: its estimate of the probability that a point of its training set is labelled a water, not the chance that a grid point or a listed water is real. "
             "This p is too sure of itself: the output layer and the loss are paired so that its log-odds, the logarithm of p over one minus p, come out about twice what training fitted; "
             "on made-up data with a known answer, halving them gives the true probability back. "
             "On the {} real networks, each judged on the structure it never saw, the factor that fits the log-odds best is not one half but {} to {}; "
             "halving reaches only part of the possible gain in cross-entropy, and for the five-network average the pipeline uses it can be worse than the output as it is. ",
             N(A["n"]), NT(A["t"][1], ".2f"), NT(A["t"][2], ".2f"))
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
                       "(the largest sum of a pair of weights). That fits the first pairing; it is far more exact than in the {} networks trained here under that pairing ({} to {}), "
                       "and why is not known from this page (§model§).", N(sm0["sum_max_abs"], ".8f"), N(LLs["networks"]), N(LLs["weight_sum_max_abs"][0], ".6f"), N(LLs["weight_sum_max_abs"][1], ".2f")))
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
    para("Which versions are which. This page tested Keras {}, the version installed here: the lines below are its lines, and the made-up data were trained with it. "
         "Your repository asks for {} ({}, line {}{}), {} The source of Keras 2 was not read here, so how that version applies this pair of output layer and loss is not known from this page" +
         ("; what the stored model's file records of the pair, and its last layer, which fits the first pairing, are given below (§model§)." if sm else "."),
         code(T["keras"]), code(vr["text"]), code(vr["file"]), N(vr["first"], "d"), "" if not GR["dowsernn_read"] or (vr["found_at"] and vr["first"] in vr["found_at"]) else ", NOT at this line in this run",
         P("and the model stored with the pipeline was saved by Keras {} (read from the file's attributes).", code(sm["keras_version"])) if sm else
         ["and the model stored with the pipeline was not read in this run, because the pipeline's folder was not given."])
    kl = T["keras_lines"]
    table(P("The lines of the installed Keras (version {}, backend {}) that do this, found by searching the installed package.", code(T["keras"]), code(T["backend"])),
          ["file", "line", "function", "code", "what it does"], [[code(r["file"]), N(r["line"], "d"), code(r["function"]), code(r["text"]), r["what"]] for r in kl],
          ["the softmax keeps its raw input, and binary cross-entropy uses that raw input, one sigmoid per output, in place of p."], "keras")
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
        table(P("The model stored with the pipeline ({}), read with h5py as data and not run; the file records for itself that it was saved by Keras {}, with the layers {} and with the loss {} "
                "in its stored training configuration, which is the same pair of output layer and loss by the file's own record: the weights of its last layer from each hidden unit to the two raw outputs, "
                "the two biases, and the sum of each pair.",
                code(sm["file"]), code(sm["keras_version"]), ", ".join(f"{x['class']} {x['units']} {x['activation']}" for x in sm["layers"]), code(str(sm["loss"]))),
              ["into the last layer from", "to the first raw output (water)", "to the second raw output", "sum of the two"], rows_m,
              P("the two columns are mirror images to within {} (the largest sum of a pair of weights) beside weights of up to {}, and the biases are {} and {}: "
                "this fits the first pairing in direction, and it is not a measurement of the model's p.",
                N(sm["sum_max_abs"], ".8f"), N(sm["weight_max_abs"], ".2f"), N(sm["bias"][0], "+.4f"), N(sm["bias"][1], "+.4f")), "model")
        para("What this last layer says, and what it does not (written after the second review). It cannot come from the matching loss with a random start, which keeps every pair sum where it started. "
             "It fits the first pairing in direction: that loss asks the two raw outputs to mirror each other on the training points. "
             "But it is far more exact than in any network trained here under that pairing: its largest pair sum is {}, against {} to {} in the {} networks of this project, of which {} pass the bound. "
             "Why it is that exact is not known from this page. How Keras {} applies the pair was not read, and the model was not run.",
             N(sm["sum_max_abs"], ".8f"), N(LLs["weight_sum_max_abs"][0], ".6f"), N(LLs["weight_sum_max_abs"][1], ".2f"), N(LLs["networks"]), N(LLs["pass"]), code(sm["keras_version"]))
    else:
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
    for s in LIMITS[:-1] + ((LIMITS[-1],) if sm else (NO_MODEL,)):
        add("static", ["- " + s])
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
        add("static", ["- " + s])
    add("blank", [""])
    add("static", [REVIEW])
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
    assert tuple(c for c, _, _ in out) == CLAIMS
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
    """the lines of git status --porcelain that are neither the script nor its results folder"""
    out = []
    for ln in status.split("\n"):
        path = ln[3:].strip().strip('"').split(" -> ")[-1]
        if ln.strip() and not (path == "water_ab/scripts/calibration.py" or path.startswith("water_ab/results_cionly/calibration/")):
            out.append(ln)
    return out


def git_since(names):
    """of the files changed between the commit that fixed the expectations and HEAD (git diff --name-only): those this work must not have touched, that is
    a file of an earlier results folder (any results folder of water_ab but this page's own; the published lists are among them), a file of the stored model,
    or a script that the measures are made with (any file under water_ab/scripts/ but calibration.py itself)"""
    out = []
    for path in (x.strip().strip('"') for x in names.split("\n")):
        if ((path.startswith("water_ab/results") and not path.startswith("water_ab/results_cionly/calibration/")) or path.startswith("water_ab/model/")
                or (path.startswith("water_ab/scripts/") and path != "water_ab/scripts/calibration.py")):
            out.append(path)
    return out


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
    kinds = (f"What is changed: in {n('input')} copies an input of the check (a score file, a list, a stored result, toy.json, the commit's text, git's answer, a network's file), and the check's count from it stands "
             f"where its own number stood; in {n('own')} one of the check's own numbers after counting; in {n('json')} `calibration.json`, with the page made again from it; in {n('page')} the page alone; "
             f"in {n('layout')} the function that lays out the page, for the page and for the check's copy of it alike, which only the lines that read the page by themselves can see; "
             f"and in {n('both')} a number of `calibration.json` and the check's own number alike, as a fault in what both read would leave them, which only the line on that number can see. "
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
        st = W["status"]
        bad = git_outside(st) if st is not None else ["git status did not run"]
        return not bad, "git status shows no uncommitted change outside scripts/calibration.py and results_cionly/calibration/ (it says nothing about what is committed: see the next two lines)", "; ".join(bad[:4])

    def git_since_(W):
        df = W["since"]
        bad = git_since(df) if df is not None else ["git diff did not run"]
        return not bad, (f"git diff --name-only {COMMIT} HEAD: of the {len([x for x in (df or '').split(chr(10)) if x.strip()])} files changed since the expectations were committed, none is in an earlier results folder "
                         "(any water_ab/results* path outside results_cionly/calibration/; the published lists are under results_cionly/waters/), none under water_ab/model/, and none is a script "
                         "that the measures are made with (any file under water_ab/scripts/ but calibration.py)"), "; ".join(bad[:4])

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
        rest = sorted(set(W["J"]) - {k for _, keys in SECTIONS for k in keys} - {"forward_pass_largest_difference"})
        return not rest, f"calibration.json holds nothing that the check has not counted again (its forward pass is line {LINE_NO['forward']})", ", ".join(rest)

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
    return json.loads(json.dumps(K, default=lambda o: o.item()))


def world(a, X_, K, J, text):
    """the places the lines read, filled from the real files"""
    P, Z = X_["P"], X_["Z"]
    top = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
    st = subprocess.run(["git", "-C", top, "status", "--porcelain"], capture_output=True, text=True) if top else None
    df = subprocess.run(["git", "-C", top, "diff", "--name-only", COMMIT, "HEAD"], capture_output=True, text=True) if top else None
    return World(K=K, J=J, text=text, page_fn=page, made={name: [f for pid in CI_IDS for f in k_made(a, P, Z[name], tag, pid)] for name, tag in MADE},
                 soft=json.load(open(a.soft)), missed_row=json.load(open(a.missed))["rows"]["model|new"], committed=X_["committed"], unseen=X_["unseen"], worst=X_["worst"], nets=X_["nets"],
                 status=st.stdout if st is not None and st.returncode == 0 else None, since=df.stdout if df is not None and df.returncode == 0 else None, brief_history=k_brief_history(top),
                 pipeline_taken=bool(X_.get("pipeline_taken")), dowsernn=a.dowsernn, copies=COPIES, makers=frozenset())


KINDS = ("input", "own", "json", "page", "layout", "both")   # what a broken copy changes: see copies_text()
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
        ("plot_water_data given a second call, from main.py", "both", "claim:acts", True), ("the smallest pair sum among the 75 networks given as twice the stored model's", "both", "claim:model_exact", True))))
BROKEN = tuple(c[0] for _, cs in COPIES for c in cs)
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
    mk = {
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
        "plot_water_data given a second call, from main.py": need(both(acts_second)), "the smallest pair sum among the 75 networks given as twice the stored model's": need(both(exact_lost))}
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
            flat, hit, skipped = [c for _, cs in COPIES for c in cs], set(), []
            for k, (name, kind, aim, alone) in enumerate(flat, 1):
                try:
                    O = makers[name]()
                except (Exception, SystemExit) as e:
                    missed += 1
                    print(f"  broken copy {k:3d} NOT MADE   {name}  [{e!r}]", flush=True)
                    continue
                if O is None:
                    skipped.append(name)
                    print(f"  broken copy {k:3d} not run    {name}  [the pipeline was read by neither run nor this check]", flush=True)
                    continue
                res = run_lines(World({**W, **O}), lines, only={key for key in LINE_KEYS if real[key][3] & set(O)})
                off = [key for key in LINE_KEYS if key in res and not res[key][0]]
                ok = aim in off and (not alone or off == [aim])
                missed, hit = missed + (not ok), hit | set(off)
                print(f"  broken copy {k:3d} {'caught    ' if ok else 'NOT CAUGHT'} {name}  [{kind}; aimed at line {LINE_NO[aim]}" + (", which has to fail alone" if alone else "") +
                      f"; {len(res)} lines run again; failed: {', '.join(str(LINE_NO[x]) for x in off) or 'none'}]", flush=True)
            exempt = set(DEPENDENT) | (set(PIPELINE_LINES) if skipped else set())
            unset, unaimed = [key for key in LINE_KEYS if key not in hit], [key for key in LINE_KEYS if key not in {c[2] for c in flat}]
            wrong = int(not set(unset) <= exempt) + int(set(unaimed) != set(DEPENDENT))
            nos = lambda keys: ", ".join(str(LINE_NO[x]) for x in keys) or "none"  # noqa: E731
            print(f"tamper: {len(flat)} broken copies, {len(flat) - missed - len(skipped)} caught, {missed} not caught" + (f", {len(skipped)} not run" if skipped else "") + f" [{time.time() - t0:.0f} s]", flush=True)
            print(f"tamper: numbered lines that no broken copy set off: {nos(unset)} (allowed: none but line {nos(DEPENDENT)}" + (" and the lines on the pipeline, which was not read" if skipped else "") + ")", flush=True)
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
          "`git status` shows no uncommitted change outside the script and this folder, and `git diff --name-only` from the commit of the expectations to the present one names no file of an earlier results folder, "
          "of the published lists or of the stored model, and no script that the measures are made with (any script of `water_ab/scripts` but `calibration.py`).",
          "The broken copies listed below are the ones that `--tamper` makes: each has a maker, each is aimed at a numbered line, and their number on this page is the number made.")
DEPENDENT_TEXT = (f"Lines that cannot fail on their own. Line {LINE_NO['page_lines']} (every line of the page against the same line laid out from the check's numbers) cannot fail unless line {LINE_NO['page_json']} "
                  f"(the page is the page that `calibration.json` gives) or one of the lines {_json_lines[0]} to {_json_lines[1]} (`calibration.json` against the check's numbers) fails with it: "
                  f"it compares what those lines already tie together, and an edit of the page sets off both it and line {LINE_NO['page_json']}. No broken copy is aimed at it. "
                  f"Two lines fail only if something changed after `run` wrote `calibration.json`: line {LINE_NO['json:settings']} (toy.json or a setting of the script) and line {LINE_NO['json:sha256']} (a list file). "
                  "Two lines of the earlier check repeated other lines and are dropped: that every changed score array is the stored one times its factor "
                  f"(lines {LINE_NO['scores:' + SCORE_TAGS[0]]} to {LINE_NO['scores:' + SCORE_TAGS[-1]]} test it) and that the first pool row is the pilot's (line {LINE_NO['pilot']} tests it). "
                  f"`--tamper` ends by printing the numbered lines that no broken copy set off and those that no copy is aimed at, and it fails unless the first list is empty or holds line {LINE_NO['page_lines']} alone "
                  f"and the second holds line {LINE_NO['page_lines']} alone.")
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
               "The stored model was not run and its p was not measured: its last layer, where it was read, fits the first pairing in direction, and nothing more is known from it. "
               "Why it is a far more exact mirror image than any network trained here is not known. The source of Keras 2 was not read, so how Keras 2.10 applies the stored pair of layer and loss is not known from this page.",
               "The standard errors of §smi_only§ are binomial and take the two sides as independent samples. They are a description; no test is built on them.",
               "The other ways of counting the 9SMI result were chosen after the lists had been seen. The check counts them again; it cannot make them a test.",
               "The limits of section 7 are statements, not tests.")
REVIEW = ("Review. A first independent review was made of the first version of this page and its script; its findings were confirmed and fixed in one round. "
          "A second independent review then covered what that round had added (what a training set holds, the share of the gain reached by halving, the two tables of the 9SMI result counted in other ways, "
          "the rows with only the order changed, the versions and the stored model's last layer, the further places in the scripts) and the self-check with its broken copies. "
          "It counted the added numbers again and found no wrong number. It found sentences that said more than the numbers show (on the stored model's last layer, on what a training set holds, "
          "on the networks that are worse halved, and in the take-aways of §gain§, §smi_more§ and §smi_only§), lines of the check that could not fail or tested less than they said, "
          "and a step of the reproduction that did not give this page. These were fixed in a second round: the sentences were reworded, the numbers marked as counted after the second review were added, "
          "and the check's lines and broken copies were rewritten. The work of that second round has not been reviewed.")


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
    a = ap.parse_args()
    a.dowsernn = a.dowsernn or os.path.dirname(os.path.abspath(a.ci_dir))
    {"toy": cmd_toy, "scores": cmd_scores, "run": cmd_run, "check": cmd_check}[a.cmd](a)


if __name__ == "__main__":
    main()
