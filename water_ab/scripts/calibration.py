#!/usr/bin/env python3
"""How far the networks' p is from a probability, and whether the water list would change with a halved p.

The networks end in Dense(2, activation="softmax") and are trained with loss="binary_crossentropy" (train.py, build).
Keras gives binary cross-entropy the two raw outputs of the softmax layer, each through a sigmoid of its own. The
training therefore fits each raw output to the log-odds of a water; the softmax output p has the difference of the two
as its log-odds, about twice what was fitted. p is over-confident. "Halved" below always means: the log-odds of p
divided by two, p_halved = sigmoid(log-odds / 2).

What this script does
  toy     made-up data with a known answer, three output layers, the installed Keras: is the output's log-odds
          doubled, and does halving mend it?  -> <out>/toy.json  (trains six one-input networks, about 2 minutes)
  run     (1) the 75 stored networks on the test points of the structure each never saw: cross-entropy, Brier score and
              calibration error of p as output and halved, the best single factor; the five-network averages; the
              dependence on the mix of points; the candidate grid; the points with five-network p >= 0.5.
          (2) the second-stage lists that were fitted on changed score files (log-odds times 0.5 for the three runs,
              times 0.65 for run 1, an unchanged copy), scored with the yardstick of energy_soft.py and the 9SMI test of
              missed.py beside four reference lists; paired differences, the rule and the expectations F1-F8 that were
              fixed before these lists existed; how many waters the lists share.
          (3) a note for the group: the lines of the installed Keras and of their scripts, and where the size of p matters.
          -> <out>/calibration.json, calibration.md
  check   the numbers again from the inputs with other code, every number of the page traced to one of them;
          with --tamper the same on broken copies, each of which has to fail.

What it does not do
  It trains no network of the project and fits no second stage: the changed score files and the second-stage lists
  made from them are read from <work> (they were written by ci_only.py stage2 on score files that hold the stored
  log-odds times one factor). It changes no file of the final pipeline: the final list, the networks and the stored
  model stay as they are. It does not call the halved p calibrated, and it does not turn p, in any version, into the
  chance that a cavity grid point or a listed water is a real water.

  python scripts/calibration.py toy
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
M9 = ("share_9smi", "9SMI share of 7R44's new waters", "points")
ALL_MEASURES = MEASURES + (M9,)
VERDICT = ("moved up", "moved down", "not moved")
HELD = ("held", "did not hold")
# what the block "Expectations" of current.md fixed before any changed list existed (2026-12-24, D-59); copied, not computed
FIXED = {"reference": {"found": [2883, 2877, 2903, 2885], "map_found": [1605, 1634, 1629, 1623], "new_density": [1970, 1982, 1991, 1986],
                       "deposited_poor_found": [31, 30, 33, 32], "map_poor_found": [56, 58, 59, 55], "near_energy": [63.11, 63.47, 62.98, 63.15]},
         "G": {"found": 26, "map_found": 29, "new_density": 21, "deposited_poor_found": 3, "map_poor_found": 4, "near_energy": 0.49},
         "forecast_found": 15, "F7_same": (60, 90), "F7_within": 90, "F7_guess": (75, 94), "F8_measures": 4,
         "scale": {"two final runs, identical": (53, 58), "two final runs, within": (88.6, 90.1), "refit, identical": 73.2, "refit, within": 93.8, "copy": 100}}
# what the pilot found and this script has to give again
PILOT = {"pooled best factor": {"1": 0.6493, "2": 0.6519, "3": 0.6653}, "lowest best factor of the 75": 0.5506, "highest best factor of the 75": 0.8243,
         "networks of 75 with a best factor of 0.4 to 0.6": 19, "pool of run 1, as output": 460391, "pool of run 1, halved": 460837,
         "pool of run 1, leave": 493, "pool of run 1, enter": 939}
UNCHANGED = "unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change)"
CUTOFF = "changes (a cut-off other than 0.5: 0.9 as output is 0.75 halved, 0.8 is 0.667)"
SUMMED = "changes (a sum or a mean of p)"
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
PIPE_ROWS = [("python_scripts/nn_evaluate.py", 234, 234, "accuracy_threshold = 0.5", UNCHANGED),
             ("python_scripts/nn_evaluate.py", 248, 248, "percent_above_threshold_acc = np.sum(accuracy_values > accuracy_threshold) / num_of_water", UNCHANGED),
             ("python_scripts/nn_evaluate.py", 310, 310, "print(f'mean accuracy: {accuracy_values.mean():.2%}, ' +", SUMMED),
             ("python_scripts/nn_evaluate.py", 311, 311, "f'waters above 0.5: {np.sum(accuracy_values > 0.5)}/{len(accuracy_values)}')", UNCHANGED),
             ("python_scripts/nn_prune_clashes.py", 30, 30, "MIN_SCORE = 0.5         # retained waters scoring below this are removed too", UNCHANGED),
             ("python_scripts/nn_prune_clashes.py", 95, 95, "key = (round(float(np.sum(score(keep, removed))), 6),", SUMMED),
             ("python_scripts/nn_prune_clashes.py", 119, 121, "if not kept or scores.min() >= threshold: ⏎ return kept, scores ⏎ removed.add(kept[int(np.argmin(scores))])", UNCHANGED),
             ("python_scripts/nn_prune_clashes.py", 173, 174, "total = float(np.sum(score(kept, removed))) ⏎ print(f'pass {n_pass}: removed {len(removed)} waters, total score {total:.2f}')", SUMMED)]
# found while the pilot's places were verified; none of the three kinds: p is stored or drawn as it is
SHOWN_ROWS = [("dowsernn", "dock_water.py", 19, 20, "d.write(format_water_oxygen_xyz(i, cavities_xyz[i], ⏎ docking_result[i][0]))"),
              ("dowsernn", "train_model.py", 78, 78, "ax.bar(np.arange(num_of_water), accuracy_values)"),
              ("dowsernn", "train_model.py", 137, 137, 'entry.append(f"{water_index[i]} {accuracy_values[water_index[i]]}")'),
              ("dowserpy", "python_scripts/nn_evaluate.py", 313, 313, "write_occupancies(water_file_records, accuracy_values, output_pdb)"),
              ("dowserpy", "python_scripts/nn_prune_clashes.py", 185, 185, "write_occupancies([water_records[i] for i in kept], scores, output_pdb)")]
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
            model.fit(xtr, Ytr, epochs=TOY["epochs"], batch_size=TOY["batch"], shuffle=True, verbose=0)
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
            rows.append(r)
            print(f"seed {seed} head {head} ({time.time() - t1:.0f} s): slope {r['slope']:.4f}  cross-entropy output {r['ce_output']:.4f} halved {r['ce_halved']:.4f} true {ce_true:.4f}  "
                  f"best factor {r['t']:.4f}  Keras's loss {r['keras_loss']:.4f}" + (f"  two-sigmoid loss {r['two_sigmoid_ce']:.4f}  corr of the raw outputs {r['mirror']['corr']:+.4f}" if "mirror" in r else ""), flush=True)
    J = {"keras": keras.__version__, "tensorflow": tf.__version__, "backend": keras.config.backend(), "settings": TOY, "heads": HEADS, "fresh": fresh, "rows": rows,
         "keras_lines": keras_lines(keras.config.backend()), "seconds": round(time.time() - t0)}
    for k in J["keras_lines"]:
        print(f"{k['file']}:{k['line']} in {k['function']}: {k['text']}   ({k['what']})")
    bad = toy_bands(J)
    print("bands: " + ("all met" if not bad else "; ".join(bad)))
    os.makedirs(a.out, exist_ok=True)
    json.dump(J, open(os.path.join(a.out, "toy.json"), "w"), indent=1)
    print("wrote", os.path.join(a.out, "toy.json"), f"({J['seconds']} s)")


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
    M, MM, worst = {}, {}, 0.0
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
                if run == 1:
                    MM[(pid, seed)] = margin(P[pid]["mixZ"], d["mu"], d["sd"], W).astype(np.float64)
    return M, MM, worst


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


def pooled(ys, ms):
    y, m = np.concatenate(ys), np.concatenate(ms)
    return {"n": int(len(y)), "share": float(y.mean()), "ce": ce(y, m), "ce_half": ce(y, m / 2), "t": best_factor(y, m), "ece": ece(y, sg(m)), "ece_half": ece(y, sg(m / 2))}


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
    ens_run = {str(run): {v: {k: spread([r[k] for r in ens if r["run"] == run and r["version"] == v]) for k in ("ce", "brier", "ece", "t")} for v in ENS} for run in RUN_SEEDS}
    pool = {str(run): pooled([Y[pid] for pid in CI_IDS for s in seeds], [M[(pid, s)] for pid in CI_IDS for s in seeds]) for run, seeds in RUN_SEEDS.items()}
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
    t = np.array([r["t"] for r in nets])
    return {"networks": nets, "per_run": per_run, "all": {"n": len(nets), "t": spread(t), "t_near_half": int(((t >= T_LO) & (t <= T_HI)).sum()),
                                                           "t_below_one": int((t < 1).sum()), "ce_better_halved": int(sum(r["ce_half"] < r["ce"] for r in nets))},
            "ensembles": ens, "ensembles_per_run": ens_run, "pooled": pool, "reliability": {"as output": reliability(y1, sg(m1)), "halved": reliability(y1, sg(m1 / 2))},
            "mix": mix, "mix_points": mix_points}


ENS = ("mean of the five p", "mean of the five halved p", "sigmoid of half the mean log-odds")
MIXES = {"waters and all empty points (the mix the networks were trained on)": lambda y, hard: np.ones(len(y), bool),
         "waters and random empty points only": lambda y, hard: (y == 1) | (hard != 2),
         "waters and near-miss empty points only": lambda y, hard: (y == 1) | (hard == 2)}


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
    out["F7"] = {"lists": rows, "held": all(r["identical_ok"] and r["within_ok"] for r in rows)}
    s65, s50 = OV[pair_name(L65, REF_LABELS[0])]["all"]["identical"], OV[pair_name(HALF_LABELS[0], REF_LABELS[0])]["all"]["identical"]
    d65 = {m: vals[m][L65] - vals[m][REF_LABELS[0]] for m, _, _ in MEASURES}
    smaller = [key[m] for m, _, _ in MEASURES if abs(d65[m]) <= abs(R[m]["d"][0])]
    out["F8"] = {"identical_0.65": s65, "identical_halved": s50, "more_identical": bool(s65 > s50), "d_0.65": d65, "d_halved": {m: R[m]["d"][0] for m, _, _ in MEASURES},
                 "smaller_or_equal": smaller, "needed": FIXED["F8_measures"], "held": bool(s65 > s50 and len(smaller) >= FIXED["F8_measures"])}
    return out


COMMIT, BRIEF = "57351e2", ".claude/goatedbackendloop/current.md"   # the commit that fixed the expectations, and the file that holds them
QUOTES = ("Rule:", "F1-F6:", "F7:", "F8:", "What the page may claim:")


def committed_block():
    """the block "Expectations" as it was committed before any changed list existed (git show), or None"""
    top = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
    r = subprocess.run(["git", "-C", top or HERE, "show", f"{COMMIT}:{BRIEF}"], capture_output=True, text=True)
    if r.returncode:
        return None
    m = re.search(r"^- Expectations.*?(?=^## )", r.stdout, re.S | re.M)
    return m.group(0) if m else None


def quotes(block):
    """the sentences of the block that the page quotes word for word, by the words they start with"""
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


def group_note(a, T):
    g = {"head": read_places(a.dowsernn, GROUP_HEAD), "dowsernn": read_places(a.dowsernn, GROUP_ROWS), "dowserpy": read_places(a.dowserpy, PIPE_ROWS),
         "shown": [dict(r, repo=row[0]) for row in SHOWN_ROWS for r in read_places(a.dowsernn if row[0] == "dowsernn" else a.dowserpy, [row[1:]])],
         "dowsernn_read": bool(os.path.isdir(a.dowsernn)), "dowserpy_read": bool(a.dowserpy and os.path.isdir(a.dowserpy))}
    g["own"] = own_build()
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
    M, MM, worst = read_networks(a, P)
    say(f"75 networks read; forward pass within {worst:.1e} of the stored predictions")
    J = {"settings": {"MATCH_R": MATCH_R, "MIN_SEP": MIN_SEP, "N_REF": CO.N_REF, "placed": sum(CO.N_REF.values()), "bins": BINS, "t_near_half": [T_LO, T_HI], "t_bounds": list(T_BOUNDS),
                      "run_seeds": {str(k): v for k, v in RUN_SEEDS.items()}, "neg_excl": CO.NEG_EXCL, "factor_0.65": T65,
                      "lists": {**dict(zip(REF_LABELS, REF_FILES)), **{HALF_LABELS[k - 1]: HALVED[k] for k in (1, 2, 3)}, L65: LIST65, "unchanged copy, run 1": SAME}},
         "toy": T, "points": points_table(P), "forward_pass_largest_difference": worst, **calib(P, M, MM)}
    say("calibration of the networks and of the five-network averages")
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
    block = committed_block()
    if block is None:
        raise SystemExit(f"STOP: git show {COMMIT}:{BRIEF} gives no block of expectations to quote")
    J.update({"score_files": files, "identity": ident, "yardstick": yard, "ninesmi": {"published list": pub, **smi}, "values": vals, "rule": R, "overlap": OV,
              "expectations": expectations(vals, R, OV), "quotes": quotes(block), "commit": COMMIT,
              "fixed_reference_met": {m: bool([round(vals[m][lab], 2) for lab in REF_LABELS] == FIXED["reference"][m] and round(R[m]["G"], 2) == FIXED["G"][m]) for m, _, _ in MEASURES},
              "group": group_note(a, T),
              "sha256": {n: sha(os.path.join(a.work, n + ".npz")) for n in names}})
    J["pilot"] = pilot(J)
    say("rule, overlaps, expectations, the group's lines")
    J = json.loads(json.dumps(J))
    wrong = [what for what, ok in word_claims(J) if not ok]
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
    L, n_tab = [], [0]
    S, T, V, R, OV = D["settings"], D["toy"], D["values"], D["rule"], D["overlap"]
    r1, half = N(S["MATCH_R"], ".1f"), N(0.5, ".1f")

    def add(kind, parts):
        L.append((kind, parts if isinstance(parts, list) else [parts]))

    def para(*a):
        add("p", P(*a))
        add("blank", [""])

    def h2(text):
        add("h", ["## " + text])
        add("blank", [""])

    def table(above, head, rows, below):
        n_tab[0] += 1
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
    lead = P("Each first-stage network gives a point a number p: its estimate of the probability that a point of its training mix (deposited waters mixed with sampled empty points) is labelled a water, "
             "not the chance that a cavity grid point, or a water of the list, is a real water. "
             "This p is too sure of itself: because of how the output layer and the loss are paired in Keras, its log-odds (the logarithm of p divided by one minus p) are about twice what the training fitted. "
             "On made-up data with a known answer, the log-odds of p are twice the true ones, and halving them gives the true probability back. "
             "On the {} real networks, each tested on the structure it never saw, the factor that fits the log-odds best is not one half but {} to {} (one would mean p is right as it is): "
             "halving removes most of the over-confidence and goes a little too far. ", N(A["n"]), NT(A["t"][1], ".2f"), NT(A["t"][2], ".2f"))
    scale = lambda nm: 100.0 * OV[nm]["all"]["identical"] / OV[nm]["all"]["placed"]  # noqa: E731
    runs = [scale(pair_name(REF_LABELS[i], REF_LABELS[j])) for i, j in ((0, 1), (0, 2), (1, 2))]
    tail = P("{} to {} % of its waters are the identical grid points of the final list ({} to {} % have a water of the final list within {} Å); "
             "for scale, a second stage fitted again with other seeds keeps {} % of the grid points, and a full new run {} to {} %. ",
             N(min(same_pct), ".1f"), N(max(same_pct), ".1f"), N(min(near_pct), ".1f"), N(max(near_pct), ".1f"), r1, N(scale(pair_name(REF_LABELS[0], REF_LABELS[3])), ".1f"), N(min(runs), ".1f"), N(max(runs), ".1f"))
    if not moved:
        lead += ["A water list made with the halved p is the same as the final list within the noise: none of the seven measures moved by the rule fixed beforehand, and "] + tail
    else:
        lead += ["A water list made with the halved p differs from the final list by the rule fixed beforehand ("] + said + ["); the other measures are the same within the noise, and "] + tail
    lead += ["Nothing of the final pipeline changes: this is a side comparison."]
    add("p", lead)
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
                     "and the two other pairings are right as they are."])

    toy_table()
    table(["What Keras itself reports as the loss of the first pairing on the fresh points, beside two losses computed by hand from the same network, and how closely its two raw outputs mirror each other."],
          ["seed", "Keras's own loss", "by hand: mean of the two raw outputs' own sigmoid cross-entropies", "by hand: cross-entropy of the output p", "correlation of the two raw outputs",
           "largest size of their sum", "spread of their difference"],
          [[N(s, "d"), N(toy[(s, "1")]["keras_loss"], ".4f", 5e-6), N(toy[(s, "1")]["two_sigmoid_ce"], ".4f"), N(toy[(s, "1")]["ce_output"], ".4f"), N(toy[(s, "1")]["mirror"]["corr"], "+.4f"),
            N(toy[(s, "1")]["mirror"]["sum_max_abs"], ".4f"), N(toy[(s, "1")]["mirror"]["diff_sd"], ".4f")] for s in seeds],
          ["Keras's loss is the mean of the two per-output sigmoid losses, not the cross-entropy of the output p, and the two raw outputs are mirror images: their sum stays near zero while their difference is wide."])

    # ------------------------------------------------------------------ 2 the real networks
    h2("2. How far off the real networks are")
    para("Each of the {} networks is judged on the test points of the structure it never saw: five structures held out in turn, three runs of five networks each. "
         "The {} rows, network by network, are in {}; the tables below sum them up.", N(A["n"]), N(A["n"]), code("calibration.json"))
    pts = D["points"]
    table(P("The test points of each held-out structure: its deposited internal waters (label water) and random empty cavity grid points at least {} Å from every deposited water (label empty).", N(S["neg_excl"], ".1f")),
          ["held-out structure", "test points", "deposited internal waters", "random empty points", "share of waters", "nearest deposited water to an empty point (Å)"],
          [[p, N(pts[p]["points"]), N(pts[p]["waters"]), N(pts[p]["empty"]), N(pts[p]["share"], ".4f"), N(pts[p]["empty_to_water_min"], ".2f")] for p in CI_IDS] +
          [["all five", N(pts["all"]["points"]), N(pts["all"]["waters"]), N(pts["all"]["empty"]), N(pts["all"]["share"], ".4f"), "–"]],
          P("about four test points in ten are waters (share {}) and every empty point is far from every water: this mix is much richer in waters, and easier, than the cavity grid.", N(pts["all"]["share"], ".2f")))
    para("Two more measures are used beside the cross-entropy. The Brier score is the mean squared distance between p and the label (one for water, zero for empty); lower is better. "
         "The calibration error sorts the points into ten equal bins of p, compares in each bin the mean p with the share of waters found there, and averages the gaps, weighted by the size of the bin; zero is perfect.")
    table(P("The {} networks of each run on their held-out test points: mean (lowest to highest) of each measure, with p as output and with its log-odds halved.", N(PR["1"]["n"])),
          ["run", "cross-entropy, as output", "cross-entropy, halved", "best factor", f"networks with a best factor of {T_LO} to {T_HI}", "Brier score, as output", "Brier score, halved",
           "calibration error, as output", "calibration error, halved", "networks better when halved: cross-entropy", "Brier score", "calibration error"],
          [[f"run {k}", mlh(PR[k]["ce"]), mlh(PR[k]["ce_half"]), mlh(PR[k]["t"], ".4f", NT), P("{} of {}", N(PR[k]["t_near_half"]), N(PR[k]["n"])), mlh(PR[k]["brier"]), mlh(PR[k]["brier_half"]),
            mlh(PR[k]["ece"]), mlh(PR[k]["ece_half"]), P("{} of {}", N(PR[k]["ce_better_halved"]), N(PR[k]["n"])), P("{} of {}", N(PR[k]["brier_better_halved"]), N(PR[k]["n"])),
            P("{} of {}", N(PR[k]["ece_better_halved"]), N(PR[k]["n"]))] for k in ("1", "2", "3")],
          P("{} of the {} networks have a best factor below one ({} to {}), so p is over-confident in all of them; halving lowers the cross-entropy of {} networks, "
            "but only {} have a best factor of {} to {}, near the theory's one half.", N(A["t_below_one"]), N(A["n"]), NT(A["t"][1]), NT(A["t"][2]), N(A["ce_better_halved"]), N(A["t_near_half"]), N(T_LO, ".1f"), N(T_HI, ".1f")))
    table(P("The {} networks of a run taken together ({} predictions per run): one cross-entropy, one best factor and one calibration error for all of them.", N(PR["1"]["n"]), N(PO["1"]["n"])),
          ["run", "predictions", "share of waters", "cross-entropy, as output", "cross-entropy, halved", "best factor", "calibration error, as output", "calibration error, halved"],
          [[f"run {k}", N(PO[k]["n"]), N(PO[k]["share"], ".4f"), N(PO[k]["ce"], ".4f"), N(PO[k]["ce_half"], ".4f"), NT(PO[k]["t"]), N(PO[k]["ece"], ".4f"), N(PO[k]["ece_half"], ".4f")] for k in ("1", "2", "3")],
          P("one factor for all networks would be {} to {}: between one half (the theory) and one (the output as it is), and nearer one half.", NT(min(PO[k]["t"] for k in PO), ".2f"), NT(max(PO[k]["t"] for k in PO), ".2f")))
    ro, rh = D["reliability"]["as output"], D["reliability"]["halved"]
    table(P("Run 1, its {} networks taken together: the predictions sorted into ten bins of p, with the mean p and the share of waters in each bin, as output and halved.", N(PR["1"]["n"])),
          ["bin of p", "as output: predictions", "mean p", "share of waters", "halved: predictions", "mean p", "share of waters"],
          [[f"{k / BINS:.1f} to {(k + 1) / BINS:.1f}", N(ro[k]["n"]), N(ro[k]["mean_p"], ".4f"), N(ro[k]["share"], ".4f"), N(rh[k]["n"]), N(rh[k]["mean_p"], ".4f"), N(rh[k]["share"], ".4f")] for k in range(BINS)],
          P("as output, the top bin says {} and {} of its points are waters; halved, the top bin says {} and {} are waters, but the lowest bin says {} where {} are waters: "
            "halving mends the confident end and goes too far at the other.", N(ro[-1]["mean_p"], ".3f"), N(ro[-1]["share"], ".3f"), N(rh[-1]["mean_p"], ".3f"), N(rh[-1]["share"], ".3f"),
            N(rh[0]["mean_p"], ".3f"), N(rh[0]["share"], ".3f")))
    ER = D["ensembles_per_run"]
    table(["The pipeline does not use one network but the average of five; here that average is judged on the same test points, per held-out structure, in three versions: mean (lowest to highest) over the five structures."],
          ["run", "version of the five-network average", "cross-entropy", "Brier score", "calibration error", "best factor"],
          [[f"run {k}", v + (" (what the pipeline uses)" if v == ENS[0] else ""), mlh(ER[k][v]["ce"]), mlh(ER[k][v]["brier"]), mlh(ER[k][v]["ece"]), mlh(ER[k][v]["t"], ".4f", NT)] for k in ("1", "2", "3") for v in ENS],
          P("averaging five networks already removes part of the over-confidence (mean best factor {} to {} over the three runs, against {} to {} for single networks), "
            "and the two halved versions have a mean best factor of {} to {}: halving the average goes too far.",
            NT(min(ER[k][ENS[0]]["t"][0] for k in ER), ".2f"), NT(max(ER[k][ENS[0]]["t"][0] for k in ER), ".2f"), NT(min(PR[k]["t"][0] for k in PR), ".2f"), NT(max(PR[k]["t"][0] for k in PR), ".2f"),
            NT(min(ER[k][v]["t"][0] for k in ER for v in ENS[1:]), ".2f"), NT(max(ER[k][v]["t"][0] for k in ER for v in ENS[1:]), ".2f")))
    MX, MP = D["mix"], D["mix_points"]
    sh = CO.SHELL
    table(P("The {} networks of run 1 on other mixes of points of the same held-out structures: the mix the networks were trained on, in which {} of the {} empty points are near-misses ({} to {} Å from a water), and its two halves; "
            "the first row is the test points of Table 3 again.", N(PR["1"]["n"]), N(sum(MP[p]["near_miss"] for p in CI_IDS)), N(sum(MP[p]["near_miss"] + MP[p]["random"] for p in CI_IDS)), N(sh[0], ".1f"), N(sh[1], ".1f")),
          ["points judged", "predictions, all networks", "share of waters", "cross-entropy, as output", "cross-entropy, halved", "best factor", f"networks with a best factor of {T_LO} to {T_HI}", "best factor, all networks together"],
          [["test points: waters and random empty points", N(PO["1"]["n"]), N(PO["1"]["share"], ".4f"), mlh(PR["1"]["ce"]), mlh(PR["1"]["ce_half"]), mlh(PR["1"]["t"], ".4f", NT),
            P("{} of {}", N(PR["1"]["t_near_half"]), N(PR["1"]["n"])), NT(PO["1"]["t"])]] +
          [[name, N(MX[name]["pooled"]["n"]), N(MX[name]["pooled"]["share"], ".4f"), mlh(MX[name]["ce"]), mlh(MX[name]["ce_half"]), mlh(MX[name]["t"], ".4f", NT),
            P("{} of {}", N(MX[name]["t_near_half"]), N(MX[name]["networks"])), NT(MX[name]["pooled"]["t"])] for name in MIXES],
          P("the best factor depends on the mix of points: taken together it is {} where the mix holds near-misses as in training, and {} to {} where every empty point is random.",
            NT(MX[list(MIXES)[0]]["pooled"]["t"], ".2f"), NT(min(PO["1"]["t"], MX[list(MIXES)[1]]["pooled"]["t"]), ".2f"), NT(max(PO["1"]["t"], MX[list(MIXES)[1]]["pooled"]["t"]), ".2f")))

    # ------------------------------------------------------------------ 3 what p is not
    h2("3. What p is not")
    G, B, PL = D["grid"], D["bins"], D["pool"]
    para("A p of these networks, as output or halved, is about the mix of points a network was trained on, where about four points in ten are waters. The cavity grid is another mix: "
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
            "both versions order the grid points, and neither is the share of grid points that are waters.", N((BINS - 1) / BINS, ".1f"), cell(bo[-1], "on_a_water"), r1, cell(bh[-1], "on_a_water")))
    p1 = PL["1"]
    table(P("The grid points with a five-network p of {} or more, the only points the second stage sees: how many there are with p as output, halved and with the factor {}, "
            "and how many leave and enter against the output.", half, N(S["factor_0.65"], ".2f")),
          ["structure, run", "as output", "halved", "leave", "enter", "factor 0.65", "leave", "enter"],
          [[f"{p}, run 1", N(p1[p]["as_output"]), N(p1[p]["halved"]), N(p1[p]["leave"]), N(p1[p]["enter"]), N(p1[p]["at_0.65"]), N(p1[p]["leave_0.65"]), N(p1[p]["enter_0.65"])] for p in CI_IDS + ["all"]] +
          [[f"all, run {k}", N(PL[k]["all"]["as_output"]), N(PL[k]["all"]["halved"]), N(PL[k]["all"]["leave"]), N(PL[k]["all"]["enter"]), "–", "–", "–"] for k in ("2", "3")],
          P("halving cannot move one network's p across {}, and the average of five moves little: of {} points in run 1, {} leave and {} enter, "
            "so the second stage sees nearly the same points and a change of the list would have to come from the order.", half, N(p1["all"]["as_output"]), N(p1["all"]["leave"]), N(p1["all"]["enter"])))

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
          ["the lists below differ from the final pipeline's by the factor on the log-odds and by nothing else."])
    ok_id = all(v for T_ in ID.values() for k, v in T_.items() if k != "placed")
    para("The unchanged copy gives the final list back: its four stored arrays (the placed points in order, their scores, the points with p of {} or more, q) are {} in all five structures ({} placed waters before the cut).",
         half, "equal to the final list's" if ok_id else "NOT equal to the final list's", N(sum(ID[p]["placed"] for p in CI_IDS)))

    def mfmt(m, x, signed=False):
        return N(x, ("+" if signed else "") + (",d" if m in COUNTS else ".2f"))

    def yard_row(lab):
        return [lab] + [mfmt(m, V[m][lab]) for m, _, _ in ALL_MEASURES]

    mhead = [name + (" (%)" if unit == "points" else "") for _, name, unit in ALL_MEASURES]
    table(P("The four reference lists on the yardstick of the softened-energy page, and the 9SMI test: the final list's three runs, and run 1 with the second stage fitted with other seeds; "
            "the gap G of a measure is its highest minus its lowest value among the four, and every list holds {} waters.", N(S["placed"])),
          ["list"] + mhead, [yard_row(lab) for lab in REF_LABELS] + [["gap G"] + [mfmt(m, R[m]["G"]) for m, _, _ in ALL_MEASURES]],
          ["G is how much a measure changes when the same pipeline is fitted again; a difference that is not above G says nothing."])
    side = list(HALF_LABELS) + [L65]
    out_of = sum(not (min(V[m][lab] for lab in REF_LABELS) <= V[m][s] <= max(V[m][lab] for lab in REF_LABELS)) for m, _, _ in ALL_MEASURES for s in side)
    table(P("The lists made with a changed p on the same yardstick: log-odds halved (three runs), and multiplied by {} (run 1).", N(S["factor_0.65"], ".2f")),
          ["list"] + mhead, [yard_row(lab) for lab in side],
          P("{} of these {} values lie outside the range of the four reference lists of the table above; whether a measure moved is read from the paired differences below, not from this table.",
            N(out_of), N(len(side) * len(ALL_MEASURES))))
    table(P("Paired differences d: the halved list of a run minus the final list of the same run (same networks, same refit seeds), their mean, the gap G, and the verdict by the rule fixed beforehand: "
            "a measure has moved only if the three d have one sign and the size of their mean is above G; the last column is the same difference for the list with the factor {}.", N(S["factor_0.65"], ".2f")),
          ["measure", "d, run 1", "d, run 2", "d, run 3", "mean d", "gap G", "one sign", "verdict", "factor 0.65 minus final list, run 1"],
          [[name + (" (% points)" if unit == "points" else "")] + [mfmt(m, x, True) for x in R[m]["d"]] + [N(R[m]["mean"], "+.2f"), mfmt(m, R[m]["G"]), "yes" if R[m]["one_sign"] else "no", R[m]["verdict"], mfmt(m, R[m]["d_0.65"], True)]
           for m, name, unit in ALL_MEASURES],
          ["no measure moved: with the halved p the list is the same as the final list within the noise"] +
          ((["; the three differences share a sign for "] + glue([P("{} (mean {}, G {})", name, N(R[m]["mean"], "+.2f"), mfmt(m, R[m]["G"])) for m, name in signed], " and for ") +
            [", and there the size of the mean is not above G."]) if signed else ["."]) if not moved else
          ["by the rule, "] + said + ["; every other measure is the same within the noise"] +
          (["; for " + ", ".join(name for m, name, v in moved if v == VERDICT[0] and m in BETTER_UP) + ", and for nothing else, the halved p gives a better list."] if any(v == VERDICT[0] and m in BETTER_UP for m, _, v in moved) else ["."]))
    NS = D["ninesmi"]
    table(P("The 9SMI test of 7R44's new waters, list by list: the new waters (more than {} Å from every deposited water of 7R44), how many of them can be compared in 9SMI, and how many have a water of 9SMI within {} Å; "
            "the first row is the published list of 7R44, as a tie to the 9SMI page, and the other lists are cut to {} waters.", N(S["MIN_SEP"], ".1f"), r1, N(S["N_REF"][TARGET])),
          ["list", "placed in 7R44", "new waters", "comparable in 9SMI", "confirmed", "confirmed, % of comparable"],
          [[lab, N(NS[lab]["placed"]), N(NS[lab]["new"]), N(NS[lab]["comparable"]), N(NS[lab]["on"]), N(NS[lab]["share"], ".2f")] for lab in ["published list"] + list(REF_LABELS) + side],
          P("the first row is the stored result of the 9SMI page ({} of {}), so the rows below are counted the same way.", N(NS["published list"]["on"]), N(NS["published list"]["comparable"])))
    names = [pair_name(la, lb) for la, _, lb, _ in PAIRS]
    refs = names[5:]
    ident = lambda nm, p: P("{} ({} %)", N(OV[nm][p]["identical"]), pc(OV[nm][p]["identical"], OV[nm][p]["placed"]))  # noqa: E731
    near = lambda nm, p: P("{} ({} %)", N(OV[nm][p]["within"]), pc(OV[nm][p]["within"], OV[nm][p]["placed"]))  # noqa: E731
    rng = lambda key, nms: (N(min(100.0 * OV[x]["all"][key] / OV[x]["all"]["placed"] for x in nms), ".1f"), N(max(100.0 * OV[x]["all"][key] / OV[x]["all"]["placed"] for x in nms), ".1f"))  # noqa: E731
    table(["How much of a list is the same waters, counted as identical grid points: the waters of the first list that are the identical grid point of the second list, per structure and in all; "
           "the upper rows hold the lists made with a changed p against the final list of their run, the lower rows pairs of reference lists."],
          ["first list against second list"] + CI_IDS + ["all"], [[nm] + [ident(nm, p) for p in CI_IDS + ["all"]] for nm in names],
          P("a halved list shares {} to {} % of its grid points with the final list of its run; fitting the second stage again with other seeds leaves {} %, and training everything again leaves {} to {} %.",
            *rng("identical", names[:3]), pc(OV[refs[0]]["all"]["identical"], OV[refs[0]]["all"]["placed"]), *rng("identical", refs[1:])))
    table(P("How much of a list is the same waters, counted as waters close by: the waters of the first list that have a water of the second list within {} Å (that distance included), for the same pairs.", r1),
          ["first list against second list"] + CI_IDS + ["all"], [[nm] + [near(nm, p) for p in CI_IDS + ["all"]] for nm in names],
          P("{} to {} % of a halved list's waters have a water of the final list of its run within {} Å; with other refit seeds it is {} %, and between two full runs {} to {} %.",
            *rng("within", names[:3]), r1, pc(OV[refs[0]]["all"]["within"], OV[refs[0]]["all"]["placed"]), *rng("within", refs[1:])))

    # ------------------------------------------------------------------ 5 expectations
    h2("5. The expectations, and how they came out")
    Q, EX = D["quotes"], D["expectations"]
    F = f_items(Q)
    para("The rule and the expectations were written down and committed (commit {}) before any second stage had been fitted on changed scores. They are quoted here word for word.", code(D["commit"]))
    for q in QUOTES:
        add("q", ["> " + Q[q]])
        add("blank", [">"] if q != QUOTES[-1] else [""])

    def came(m):
        return P("d {}, {}, {}; mean {}; G {}: {}", *[mfmt(m, x, True) for x in R[m]["d"]], N(R[m]["mean"], "+.2f"), mfmt(m, R[m]["G"]), R[m]["verdict"])

    word = lambda ok: HELD[0] if ok else HELD[1]  # noqa: E731
    f7 = glue([P("{}: {} % identical, {} % within {} Å", r["list"], pc(r["identical"], r["placed"]), pc(r["within"], r["placed"]), r1) for r in EX["F7"]["lists"]], "; ")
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
    table(["Each expectation beside what came out; the quoted sentence names F1 to F6 together for seven measures, so they are read here in the order of its list, the two blind-spot counts together as F4, "
           "and the forecast of a size as a row of its own."],
          ["expectation", "what was expected (quoted)", "what came out", "held or did not hold"], rows,
          P("{} of the {} rows held", N(n_held), N(len(rows))) + (["; did not hold: " + ", ".join(r[0] for r in rows if r[3] == HELD[1]) + "."] if n_held < len(rows) else ["."]))
    PI = D["pilot"]
    known = [[k if not isinstance(v, dict) else f"{k}, run {kk}", (NT(vv) if isinstance(vv, float) else N(vv)), (NT(hh) if isinstance(hh, float) else N(hh)), "yes" if vv == hh else "NO"]
             for k, v in PI["pilot"].items() for kk, vv, hh in ([(kk, v[kk], PI["here"][k][kk]) for kk in v] if isinstance(v, dict) else [("", v, PI["here"][k])])]
    fm = D["fixed_reference_met"]
    four = lambda m, v, g: P("{} / {} / {} / {}; G {}", *[mfmt(m, x) for x in v], mfmt(m, g))  # noqa: E731
    table(["Values that were known before the lists existed, counted again by this script: the pilot's values, and the four reference values and the gap G of each yardstick measure as the quoted block has them "
           "(runs 1, 2 and 3, then run 1 with other refit seeds)."],
          ["value", "known before", "this script", "the same"],
          known + [[name + (" (%)" if unit == "points" else ""), four(m, FIXED["reference"][m], FIXED["G"][m]), four(m, [V[m][lab] for lab in REF_LABELS], R[m]["G"]), "yes" if fm[m] else "NO"] for m, name, unit in MEASURES],
          ["every value known beforehand comes out again."] if PI["reproduced"] and all(fm.values()) else ["NOT every value known beforehand comes out again: see the rows marked NO."])

    # ------------------------------------------------------------------ 6 note for the group
    h2("6. A note for the group")
    GR = D["group"]
    para("What happens, in plain words. Your networks end in a softmax layer with two outputs and are trained with the loss named binary cross-entropy. "
         "Keras then does not give the loss the softmax output p: it gives it the two raw numbers behind p, each through a sigmoid of its own. "
         "So training fits each raw number as the log-odds of its own label, and the two end up as mirror images. "
         "The reported p is the softmax of the two, and its log-odds are their difference: twice what was fitted. "
         "The network's ranking of points is not affected, and neither is a cut-off of {}; what is affected is the size of p: {} as output is {} after halving the log-odds, {} is {}.",
         half, N(0.9, ".1f"), N(sg(logit(0.9) / 2), ".2f"), N(0.8, ".1f"), N(sg(logit(0.8) / 2), ".3f"))
    toy_table()
    kl = T["keras_lines"]
    table(P("The lines of the installed Keras (version {}, backend {}) that do this, found by searching the installed package.", code(T["keras"]), code(T["backend"])),
          ["file", "line", "function", "code", "what it does"], [[code(r["file"]), N(r["line"], "d"), code(r["function"]), code(r["text"]), r["what"]] for r in kl],
          ["the softmax keeps its raw input, and binary cross-entropy uses that raw input, one sigmoid per output, in place of p."])
    lines_of = lambda r: [N(r["first"], "d")] + (["-", N(r["last"], "d")] if r["last"] != r["first"] else [])  # noqa: E731
    seen = lambda r, was_read: ("not read again in this run" if not was_read else "yes" if r["found_at"] and r["first"] in r["found_at"] else "NOT at this line")  # noqa: E731
    own = GR["own"]
    table(["The output layer and the loss in your scripts, and the same pair in this project's own training script."],
          ["script", "line", "code", "what it is", "found at this line in this run"],
          [[code(r["file"]), lines_of(r), code(r["text"]), r["effect"], seen(r, GR["dowsernn_read"])] for r in GR["head"]] +
          [[code("scripts/train.py") + " (this project)", N(own["softmax"]["line"], "d"), code(own["softmax"]["text"]), "the output layer", "yes"],
           [code("scripts/train.py") + " (this project)", N(own["loss"]["line"], "d"), code(own["loss"]["text"]), "the loss", "yes"]],
          ["the pairing is the same in both scripts, so the doubled log-odds shown on made-up data are to be expected of networks trained by either; "
           "the factors measured on this page are those of this project's networks."])
    place = lambda repo, r, was_read: [repo, code(r["file"]), lines_of(r), code(r["text"]), r["effect"], seen(r, was_read)]  # noqa: E731
    table(["Every place found in your training repository (dowsernn) and in the pipeline's scripts (DowserPy) where the size of p matters, and what halving the log-odds does there."],
          ["repository", "file", "line", "code", "effect of halving the log-odds", "found at this line in this run"],
          [place("dowsernn", r, GR["dowsernn_read"]) for r in GR["dowsernn"]] + [place("DowserPy", r, GR["dowserpy_read"]) for r in GR["dowserpy"]],
          P("counts made with a cut-off of {} on one network stay as they are; the cut-offs of {} and {}, and every sum or mean of p, depend on the doubled log-odds", half, N(0.9, ".1f"), N(0.8, ".1f")) +
          (["."] if GR["dowserpy_read"] else ["; the pipeline's rows are printed as stored, because its folder was not given to this run."]))
    table(["Places where p is stored or drawn as it is, with no cut-off and no sum; they were found while the table above was verified and are none of its three kinds."],
          ["repository", "file", "line", "code", "found at this line in this run"],
          [["dowsernn" if r["repo"] == "dowsernn" else "DowserPy", code(r["file"]), lines_of(r), code(r["text"]), seen(r, GR["dowsernn_read"] if r["repo"] == "dowsernn" else GR["dowserpy_read"])] for r in GR["shown"]],
          ["a reader of these files and plots sees a p whose log-odds are doubled."])
    para("Two one-line ways to get an output that is not doubled in new training: keep the softmax layer of two outputs and use {}; or use one output, {}, with {}. "
         "On the made-up data above both give a slope of one and a best factor of one.", code('loss="categorical_crossentropy"'), code('Dense(1, activation="sigmoid")'), code('loss="binary_crossentropy"'))
    para("For networks that are already trained, halving the log-odds is the theory's answer. It is the answer on made-up data. It is not exactly the answer on the real networks: "
         "on the held-out test points their best factor is {} to {}, and it depends on the mix of points. "
         "This page does not say that the group's results are wrong: a cut-off of {} on one network gives the same waters before and after, because halving the log-odds does not change their sign.",
         NT(A["t"][1], ".2f"), NT(A["t"][2], ".2f"), half)

    # ------------------------------------------------------------------ 7 limits, 8 the check
    h2("7. Limits")
    for s in LIMITS:
        add("static", ["- " + s])
    add("blank", [""])
    h2("8. What the check covers")
    add("static", [CHECK_INTRO])
    add("blank", [""])
    for k, s in enumerate(COVERS):
        add("static", [f"{k + 1}. {s}"])
    add("blank", [""])
    add("static", ["Broken copies. With `--tamper` the check makes each of these and has to fail on each:"])
    add("blank", [""])
    for s in BROKEN:
        add("static", ["- " + s])
    add("blank", [""])
    add("static", ["Not covered:"])
    add("blank", [""])
    for s in NOT_COVERED:
        add("static", ["- " + s])
    return L


COUNTS = ("found", "map_found", "new_density", "deposited_poor_found", "map_poor_found")   # measures that are numbers of waters; the two others are per cent
LIMITS = ("One factor for a whole network is a simple correction: it cannot mend a p that is wrong in one way where p is small and in another where p is large (Table 6 shows such a case).",
          "The best factor depends on the mix of points (Table 8). No mix of labelled points stands for the cavity grid, so no factor found here is the right one for the grid.",
          "The factor 0.65 was fitted on the held-out test points' own labels. Its list is a sensitivity row, not a forecast: it shows whether the result depends on the factor.",
          "Deposited models are incomplete, so points labelled empty can be real waters. Every cross-entropy here is against the deposited labels, and the shares of Table 9 count deposited waters only.",
          "The second stage was fitted again on the changed scores with the same refit seeds. Nothing was trained again: no network was trained with a loss that matches its output layer, "
          "so this page does not say what such networks would give.",
          "Three runs. Three differences of pure noise share a sign one time in four, which is why the rule also asks for a mean above the gap G; G itself comes from four lists only.",
          "The 9SMI test covers one structure, 7R44, and its share is counted on lists cut to the yardstick's number of waters, not on the published list.")
CHECK_INTRO = ("`python scripts/calibration.py check` counts the page again from the inputs with code of its own and compares three things: its own numbers with `calibration.json`; "
               "every line of this page with the same line laid out from its own numbers (each number has to be the check's number at the printed rounding; words, labels and quoted code have to be the same text); "
               "and the page with the page that `calibration.json` gives, character for character. Its numbered lines:")


def render(J):
    return "\n".join("".join(show(x) for x in parts) for _, parts in page(J)) + "\n"


def word_claims(D):
    """the sentences of the page that say something in words about the numbers, each with whether it holds for the numbers D.
    run stops if one does not hold; the check tests them on its own numbers"""
    T, A, PR, PO, ER, MX = D["toy"], D["all"], D["per_run"], D["pooled"], D["ensembles_per_run"], D["mix"]
    toy = {(r["seed"], r["head"]): r for r in T["rows"]}
    ro, rh, B, p1, pts = D["reliability"]["as output"], D["reliability"]["halved"], D["bins"], D["pool"]["1"]["all"], D["points"]
    rising = lambda rows: all(a["on_a_water"] * b["points"] < b["on_a_water"] * a["points"] for a, b in zip(rows, rows[1:]))  # noqa: E731
    mixes = list(MIXES)
    return [("made-up data: only the first pairing doubles the log-odds, and halved it has the cross-entropy of the true probability (within 0.001)",
             not toy_bands(T) and all(abs(toy[(s, "1")]["ce_halved"] - toy[(s, "1")]["ce_true"]) < 1e-3 for s in T["settings"]["seeds"])),
            ("made-up data: the two raw outputs are mirror images (correlation below -0.999; their sum at most a fiftieth of the spread of their difference)",
             all(toy[(s, "1")]["mirror"]["corr"] < -0.999 and toy[(s, "1")]["mirror"]["sum_max_abs"] < toy[(s, "1")]["mirror"]["diff_sd"] / 50 for s in T["settings"]["seeds"])),
            ("made-up data: Keras's loss is the two-sigmoid loss and not the cross-entropy of p (which is more than 0.05 higher)",
             all(toy[(s, "1")]["ce_output"] - toy[(s, "1")]["keras_loss"] > 0.05 for s in T["settings"]["seeds"])),
            ("about four test points in ten are waters, and every empty test point is at least 3.0 A from every deposited water",
             all(0.35 <= pts[p]["share"] <= 0.45 and pts[p]["empty_to_water_min"] >= CO.NEG_EXCL for p in CI_IDS)),
            ("every network's best factor is below one and above one half (over-confident; halving goes too far), and halving lowers the cross-entropy of more than half of the networks",
             A["t_below_one"] == A["n"] and A["t"][1] > 0.5 and 2 * A["ce_better_halved"] > A["n"]),
            ("the best factor of a run's networks taken together is nearer one half than one", all(PO[k]["t"] < 0.75 for k in PO)),
            ("run 1 taken together: halving brings the top bin's mean p nearer its share of waters and takes the lowest bin's further away",
             abs(rh[-1]["mean_p"] - rh[-1]["share"]) < abs(ro[-1]["mean_p"] - ro[-1]["share"]) and abs(rh[0]["mean_p"] - rh[0]["share"]) > abs(ro[0]["mean_p"] - ro[0]["share"])),
            ("the mean best factor of the five-network average is above that of single networks in every run, and above one for both halved versions",
             all(ER[k][ENS[0]]["t"][0] > PR[k]["t"][0] and ER[k][ENS[1]]["t"][0] > 1 and ER[k][ENS[2]]["t"][0] > 1 for k in PR)),
            ("the best factor, all networks together, is lower on the two mixes with near-misses than on the two with random empty points only",
             max(MX[mixes[0]]["pooled"]["t"], MX[mixes[2]]["pooled"]["t"]) < min(MX[mixes[1]]["pooled"]["t"], PO["1"]["t"])),
            ("candidate grid: the share of points on a deposited water rises from every bin of p to the next, as output and halved, and stays below one half",
             all(rising(B[v]) and 2 * B[v][-1]["on_a_water"] < B[v][-1]["points"] for v in B)),
            ("the points that leave or enter the pool when p is halved are under one per cent of the pool, in every run",
             all(100 * (D["pool"][k]["all"]["leave"] + D["pool"][k]["all"]["enter"]) < D["pool"][k]["all"]["as_output"] for k in D["pool"])),
            ("0.9 as output is 0.75 after halving the log-odds, and 0.8 is 0.667", round(sg(logit(0.9) / 2), 2) == 0.75 and round(sg(logit(0.8) / 2), 3) == 0.667),
            ("every changed score array equals the stored array times its factor", all(v["equal"] == v["arrays"] for v in D["score_files"].values())),
            ("the first pool row is the pilot's", p1["as_output"] == PILOT["pool of run 1, as output"])]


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
            lo = lambda p: (lambda c: np.log(c / (1 - c)))(np.minimum(np.maximum(p, 1e-15), 1 - 1e-15))  # noqa: E731
            for v, x in zip(ENS, (lo(expit(mm).sum(0) / len(seeds)), lo(expit(mm / 2).sum(0) / len(seeds)), mm.sum(0) / len(seeds) / 2)):
                ens.append({"run": run, "pid": pid, "version": v, "n": int(y.size), "ce": k_ce(y, x), "brier": float(np.square(expit(x) - y).sum() / y.size), "ece": k_ece(y, expit(x)), "t": k_t(y, x)})
    ens_run = {str(run): {v: {k: k_mlh([r[k] for r in ens if r["run"] == run and r["version"] == v]) for k in ("ce", "brier", "ece", "t")} for v in ENS} for run in RUN_SEEDS}
    pool = {str(run): slim(k_row(*cat([(Y[pid], M[(pid, s)]) for pid in CI_IDS for s in seeds]))) for run, seeds in RUN_SEEDS.items()}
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
        mix[name] = {"networks": len(one), **{k: k_mlh([r[k] for r in one]) for k in ("ce", "ce_half", "t")}, "t_near_half": near(r["t"] for r in one), "pooled": slim(k_row(*cat(rows)))}
    ts = [r["t"] for r in nets]
    return {"networks": nets, "per_run": per_run, "all": {"n": len(nets), "t": k_mlh(ts), "t_near_half": near(ts), "t_below_one": sum(1 for x in ts if x < 1), "ce_better_halved": sum(1 for r in nets if r["ce_half"] < r["ce"])},
            "ensembles": ens, "ensembles_per_run": ens_run, "pooled": pool, "reliability": {"as output": k_rel(y1, expit(m1)), "halved": k_rel(y1, expit(m1 / 2))}, "mix": mix, "mix_points": mix_points}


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
    out["F7"] = {"lists": rows, "held": all(r["identical_ok"] and r["within_ok"] for r in rows)}
    a65, a50 = OV["factor 0.65, run 1 against final list, run 1"]["all"]["identical"], OV["halved, run 1 against final list, run 1"]["all"]["identical"]
    six = [m for m, _, _ in MEASURES]
    d65 = {m: vals[m]["factor 0.65, run 1"] - vals[m]["final list, run 1"] for m in six}
    sm = [name[m] for m in six if abs(d65[m]) <= abs(R[m]["d"][0])]
    out["F8"] = {"identical_0.65": a65, "identical_halved": a50, "more_identical": a65 > a50, "d_0.65": d65, "d_halved": {m: R[m]["d"][0] for m in six}, "smaller_or_equal": sm, "needed": 4, "held": a65 > a50 and len(sm) >= 4}
    return out


def k_quotes():
    """the quoted sentences straight from the commit: the lines of the block Expectations that start with the quoted words"""
    top = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
    txt = subprocess.run(["git", "-C", top or HERE, "show", f"{COMMIT}:{BRIEF}"], capture_output=True, text=True).stdout.split("\n")
    start = next((k for k, ln in enumerate(txt) if ln.startswith("- Expectations")), None)
    if start is None:
        return {q: None for q in QUOTES}
    end = next((k for k in range(start + 1, len(txt)) if txt[k].startswith("## ")), len(txt))
    out = {}
    for q in QUOTES:
        hits = [ln.strip()[2:] for ln in txt[start:end] if ln.strip().startswith("- " + q)]
        out[q] = hits[0] if hits else None
    return out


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


def k_group(a):
    src = open(os.path.join(HERE, "train.py")).read().split("\n")
    d = next(k for k, s in enumerate(src, 1) if s.startswith("def build("))
    end = next((k for k in range(d + 1, len(src) + 1) if src[k - 1].startswith("def ")), len(src) + 1)
    pick = lambda word: next(({"line": k, "text": src[k - 1].strip()} for k in range(d, end) if word in src[k - 1]), None)  # noqa: E731
    return {"head": k_places(a.dowsernn, GROUP_HEAD), "dowsernn": k_places(a.dowsernn, GROUP_ROWS), "dowserpy": k_places(a.dowserpy, PIPE_ROWS),
            "shown": [dict(r, repo=row[0]) for row in SHOWN_ROWS for r in k_places(a.dowsernn if row[0] == "dowsernn" else a.dowserpy, [row[1:]])],
            "dowsernn_read": os.path.isdir(a.dowsernn), "dowserpy_read": bool(a.dowserpy) and os.path.isdir(a.dowserpy),
            "own": {"def": d, "softmax": pick('Dense(2, activation="softmax")'), "loss": pick('loss="binary_crossentropy"')}}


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
    return {"yardstick": yard, "ninesmi": smi, "values": vals, "rule": R, "overlap": OV, "expectations": k_expect(vals, R, OV),
            "fixed_reference_met": {m: [round(vals[m][lab], 2) for lab in REF_LABELS] == FIXED["reference"][m] and round(R[m]["G"], 2) == FIXED["G"][m] for m, _, _ in MEASURES}}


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
    of the page: best factors of the runs, pools, the two yardstick tables, paired differences, the two overlap tables, expectations.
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
    for (head, rows), key in zip(pick("overlap", "first list against second list", CI_IDS[0], 2), ("identical", "within")):
        for r in rows:
            for cell, col in zip(r[1:], head[1:]):
                o = K["overlap"][r[0]][col]
                same(f"overlap, {key}, {r[0]}, {col}", cell, o[key])
                same(f"overlap, {key} in per cent, {r[0]}, {col}", cell, 100.0 * o[key] / o["placed"], 1, 1)
    tags = {"F1-F6, forecast": "forecast"}
    for head, rows in pick("expectations", "expectation", "what was expected (quoted)", 1):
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


def c_places(G, pipeline):
    """the rows of the group's lines that do not stand at their line number in the file as it is now"""
    rows = G["head"] + G["dowsernn"] + [r for r in G["shown"] if r["repo"] == "dowsernn"] + ((G["dowserpy"] + [r for r in G["shown"] if r["repo"] != "dowsernn"]) if pipeline else [])
    return [f"{r['file']}:{r['first']}" for r in rows if not r["found_at"] or r["first"] not in r["found_at"]]


SECTIONS = (("the test points", ("points",)), ("the 75 networks, one by one: cross-entropy, Brier score, calibration error, best factor", ("networks",)),
            ("the networks per run, all together, and the reliability table", ("per_run", "all", "pooled", "reliability")), ("the five-network averages, 45 rows and their summary", ("ensembles", "ensembles_per_run")),
            ("the other mixes of points", ("mix", "mix_points")), ("the candidate grid by bins of p, and the pools", ("grid", "bins", "pool")),
            ("the changed score files and the unchanged copy's list", ("score_files", "identity")), ("the yardstick's rows and the 9SMI counts of every list", ("yardstick", "ninesmi", "values")),
            ("the gap G, the paired differences and the verdicts", ("rule",)), ("the overlaps of the lists", ("overlap",)), ("the expectations F1 to F8 and the block's reference values", ("expectations", "fixed_reference_met")),
            ("the quoted sentences are those of the commit, word for word", ("quotes", "commit")), ("the pilot's values beside this run's", ("pilot",)),
            ("the group's lines, the pipeline's lines and the project's own", ("group",)), ("the settings and the made-up-data numbers (toy.json as it is on disk)", ("settings", "toy")),
            ("the sha256 of the nine list files", ("sha256",)))


def leaves(x):
    return sum(leaves(v) for v in (x.values() if isinstance(x, dict) else x)) if isinstance(x, (dict, list)) else 1


def verify(K, J, text):
    """calibration.json (J) and the page (text) against the check's own numbers K. Returns lines of (ok, what, detail)"""
    out = []
    for what, keys in SECTIONS:
        bad = [d for k in keys for d in (differ(K[k], J[k], k) if k in J else [f"{k}: not in calibration.json"])]
        out.append((not bad, f"calibration.json against the check's own numbers: {what} ({sum(leaves(K[k]) for k in keys):,} values)", "; ".join(bad[:3]) + (f" ... {len(bad)} in all" if len(bad) > 3 else "")))
    rest = sorted(set(J) - {k for _, keys in SECTIONS for k in keys} - {"forward_pass_largest_difference"})
    out.append((not rest, "calibration.json holds nothing that the check has not counted again", ", ".join(rest)))
    try:
        mine = render(J)
    except (Exception, SystemExit) as e:
        mine = f"(no page: {e})"
    out.append((mine == text, "the page is the page that calibration.json gives, character for character", ""))
    try:
        want = page(K)
    except (Exception, SystemExit) as e:
        return out + [(False, "the page laid out from the check's own numbers", f"cannot be laid out: {e}")]
    got = text.split("\n")
    got = got[:-1] if got and got[-1] == "" else got
    bad, cells, prose, fixed = [], 0, 0, 0
    for k, (kind, parts) in enumerate(want):
        if k >= len(got):
            break
        why, n = line_fits(parts, got[k])
        cells, prose = cells + (n if kind == "row" else 0), prose + (n if kind != "row" else 0)
        fixed += len(NUMBER.findall("".join(x for x in parts if not isinstance(x, Num))))
        bad += [f"line {k + 1}: {why}"] if why else []
    bad += [f"{len(got)} lines where the check has {len(want)}"] if len(got) != len(want) else []
    out.append((not bad, f"every line of the page against the same line laid out from the check's own numbers: {cells:,} numbers in table cells and {prose:,} numbers in sentences are the check's "
                         f"at the printed rounding, and all other text is the same ({fixed:,} numbers stand in fixed text: see 'Not covered')", "; ".join(bad[:3]) + (f" ... {len(bad)} in all" if len(bad) > 3 else "")))
    faults, n, ncell = table_faults(text)
    out.append((not faults and n > 0, f"all {n} tables have one sentence above ('Table N.', numbered in order), one sentence below ('What to take from it:') and rows as wide as their head ({ncell:,} cells)", "; ".join(faults[:3])))
    try:
        bad, n = key_cells(text, K)
    except Exception as e:   # a table that cannot be read by its labels
        bad, n = [f"cannot be read: {e!r}"], 0
    out.append((not bad and n > 0, f"the main result tables read from the page by their row and column labels, with a mapping written a second time: {n:,} cells are the check's own numbers and words", "; ".join(bad[:3])))
    lead = got[2] if len(got) > 2 else ""
    ends = len(re.findall(r"[.!?](?=\s|$)", lead))
    out.append((0 < ends <= 6, f"the lead has {ends} sentences (at most six)", ""))
    out.append(("calibrated" not in text.lower(), "the word 'calibrated' is nowhere on the page (the halved p is called halved)", ""))
    up = [name for m, name, _ in ALL_MEASURES if m in BETTER_UP and K["rule"][m]["verdict"] == "moved up"]
    body = got[:next((k for k, ln in enumerate(got) if ln.startswith("## 8.")), len(got))]   # section 8 describes this very line
    said = any("better list" in ln for ln in body if not ln.startswith(">"))
    out.append((said == bool(up), "'better list' is said outside the quoted block (and outside section 8, which describes the check) only if a measure moved up by the rule" + (f" (moved up: {', '.join(up)})" if up else " (none moved up; it is not said)"), ""))
    return out


def lines_inputs(a, X_, K):
    """the lines of the check that hold the inputs and the check's own numbers against what is stored elsewhere"""
    out, Z, P = [], X_["Z"], X_["P"]
    for dst, v in K["score_files"].items():
        out.append((not c_scores({dst: v}), f"score files {dst}: {v['equal']} of {v['arrays']} arrays equal the stored arrays of {v['from']} times {v['factor']}, value for value", f"largest difference {v['largest_difference']}"))
    bad = c_identity(K["identity"])
    out.append((not bad, f"the list fitted on the unchanged copy of the scores ({SAME}) equals the final list ({FINAL[1]}) in every array (i, s, pool, q) of all {len(CI_IDS)} structures", ", ".join(bad)))
    for name, tag in MADE:
        bad = [f for pid in CI_IDS for f in k_made(a, P, Z[name], tag, pid)]
        out.append((not bad, f"{name}: in all {len(CI_IDS)} structures the stored pool is the points with a five-network p >= 0.5 of the scores {tag}, and placing stored q x that p greedily "
                             f"{MIN_SEP} A apart gives the stored waters in their order and their scores (within 1e-6)", "; ".join(bad[:2])))
    bad = c_soft(K["yardstick"], json.load(open(a.soft)))
    out.append((not bad, "the rows of the three final lists equal the stored rows of energy_soft.json in every value, and were scored from the same files", "; ".join(bad[:3])))
    pub = K["ninesmi"]["published list"]
    bad = c_smi(pub, json.load(open(a.missed))["rows"]["model|new"])
    out.append((not bad, f"the 9SMI count gives {pub['on']} of {pub['comparable']:,} for the published list of {TARGET} ({pub['new']:,} new waters), as results_cionly/missed has it", "; ".join(bad)))
    bad = [m for m, ok in K["fixed_reference_met"].items() if not ok]
    out.append((not bad, "the four reference values and the gap G of the six yardstick measures are those written in the committed block", ", ".join(bad)))
    out.append((K["pilot"]["reproduced"], "the pilot's values come out again (pooled best factors, range of the 75, 19 of 75, the pool of run 1)", str(K["pilot"]["here"])))
    out.append((X_["unseen"] == 75 and X_["worst"] <= 1e-5, f"{X_['unseen']} of 75 networks were trained without the structure they are judged on and carry its labels; the check's own forward pass is within "
                                                           f"{X_['worst']:.1e} of the stored predictions (limit 1e-5)", ""))
    bad = [q for q, v in K["quotes"].items() if not v]
    out.append((not bad, f"commit {COMMIT} holds the block of expectations with a line for each of the {len(QUOTES)} quoted sentences", ", ".join(bad)))
    bad = toy_bands(X_["T"])
    out.append((not bad, "made-up data: slope of head 1 over head 3 in 1.9 to 2.1, best factor of head 1 in 0.45 to 0.55, of heads 2 and 3 in 0.9 to 1.1, Keras's loss within 1e-4 of the two-sigmoid loss (both seeds)", "; ".join(bad)))
    bad = c_keras(X_["T"])
    out.append((not bad, f"the Keras lines of toy.json: the installed Keras is {X_['T']['keras']}, a new search finds the same {len(X_['T']['keras_lines'])} lines, and each stands in the installed file at its number", "; ".join(bad)))
    G, pipe = K["group"], K["group"]["dowserpy_read"] and not X_.get("pipeline_taken")
    bad = c_places(G, pipe) if G["dowsernn_read"] else ["the group's repository is not at " + a.dowsernn]
    n = len(G["head"] + G["dowsernn"]) + sum(r["repo"] == "dowsernn" for r in G["shown"])
    out.append((not bad, f"all {n} quoted places of the group's repository stand in its files at their line numbers", ", ".join(bad)))
    n = len(G["dowserpy"]) + sum(r["repo"] != "dowsernn" for r in G["shown"])
    out.append((True, f"all {n} quoted places of the pipeline stand in its files at their line numbers" if pipe else f"the pipeline's folder was not given (--dowserpy): its {n} places are NOT read again"
                      + ("; they are taken as calibration.json has them, so the comparison of the group's lines further down does not test them" if X_.get("pipeline_taken") else ""), ""))
    own = G["own"]
    out.append((bool(own["softmax"] and own["loss"] and own["softmax"]["line"] < own["loss"]["line"]), "the project's own train.py pairs a softmax layer of two outputs with binary cross-entropy in build()", ""))
    for what, ok in word_claims(K):
        out.append((bool(ok), "in words: " + what, ""))
    top = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
    st = subprocess.run(["git", "-C", top, "status", "--porcelain"], capture_output=True, text=True)
    bad = git_outside(st.stdout) if top and st.returncode == 0 else ["git status did not run"]
    out.append((not bad, "git status shows no change outside scripts/calibration.py and results_cionly/calibration/", "; ".join(bad[:4])))
    return out, st.stdout


def own_numbers(a, X_):
    """everything of calibration.json once more, from the inputs, with the check's own code"""
    P = read_points(a)   # reads the files; counts nothing
    M, MM, worst, unseen = k_networks(a, P)
    K = {"settings": {"MATCH_R": MATCH_R, "MIN_SEP": MIN_SEP, "N_REF": CO.N_REF, "placed": sum(CO.N_REF.values()), "bins": BINS, "t_near_half": [T_LO, T_HI], "t_bounds": list(T_BOUNDS),
                      "run_seeds": {str(k): v for k, v in RUN_SEEDS.items()}, "neg_excl": CO.NEG_EXCL, "factor_0.65": T65, "lists": {**k_lists(), "unchanged copy, run 1": SAME}},
         "toy": X_["T"], "points": k_points_table(P), **k_calib(P, M, MM)}
    K.update(k_grid(a, P))
    names = list(REF_FILES) + list(HALVED.values()) + [LIST65, SAME]
    Z = {n: np.load(os.path.join(a.work, n + ".npz")) for n in names}
    Yd = yard_setup(a)   # sets the yardstick up; counts nothing
    X_.update(P=P, M=M, MM=MM, worst=worst, unseen=unseen, Z=Z, E=Yd["E"], Yd=Yd, S9=smi_setup(a, Yd["E"]))
    K.update({"score_files": k_score_files(a), "identity": k_identity(Z), **k_part2(a, X_), "quotes": k_quotes(), "commit": COMMIT, "group": k_group(a),
              "sha256": {n: hashlib.sha256(open(os.path.join(a.work, n + ".npz"), "rb").read()).hexdigest() for n in names}})
    K["pilot"] = k_pilot(K)
    return json.loads(json.dumps(K, default=lambda o: o.item()))


BROKEN = ("factor 0.6 in one halved score array", "one value of a halved score array moved by one float32 step", "the 0.65 array made in float32 arithmetic", "the unchanged copy holding an array of run 2",
          "an array of the halved pair file left unhalved", "two neighbouring waters of the unchanged copy's list exchanged", "one q of the unchanged copy's list moved by one float32 step",
          "a halved list whose pool comes from the unhalved scores", "a halved list ordered with the unhalved p", "a halved list ordered by q alone", "the halved list of run 2 held against the halved scores of run 3",
          "the row of run 2 scored from the list of run 3", "one value of energy_soft.json's row of run 1 changed by one", "the 9SMI count made on the list of another structure",
          "the 9SMI count with new waters taken as more than 1.0 A from a deposited water", "one recorded sha256 changed in one digit", "a network's y inverted", "the Brier scores of one network exchanged (as output, halved)",
          "the calibration error of run 1 counted in five bins", "the pooled best factor of run 1 fitted on the halved log-odds", "the reliability table made from run 2", "the second version of the five-network average computed as the third",
          "the mix table's rows of random and near-miss empty points exchanged", "the grid table's two columns of waters exchanged", "the halved pool of one structure counted from the mean log-odds",
          "the pool at 0.65 given as the halved pool", "one paired difference with its sign flipped", "the rule's gap taken from three reference lists", "the paired difference of run 1 taken against the refit list",
          "'<' for '<=' at 1.0 A in the overlap", "the halved list of run 1 held against the final list of run 2 in the overlap", "the overlap counted on lists that were not cut", "one verdict changed in calibration.json and the page made again from it",
          "F7 marked the other way round", "the forecast tested on the map waters' mean difference", "F8's identical points counted against the final list of run 2", "an expectation reworded in calibration.json and on the page",
          "a line number of the group's script shifted by one", "the effect of a 0.9 cut-off given as unchanged", "one table cell edited on the page", "one number in a sentence edited on the page",
          "one verdict word changed on the page", "a sentence below a table removed", "the halved list renamed on the page with the word it must not carry", "a quoted expectation reworded on the page",
          "the paired differences of runs 1 and 2 exchanged on the page (read by row and column labels alone)", "an overlap count edited on the page (read by row and column labels alone)",
          "made-up data: best factor of head 1 set to 0.60", "made-up data: Keras's loss moved by 0.001", "a stored Keras line number shifted by one", "a changed file outside the two paths in git status")


def broken_copies(a, X_, K, J, text, status):
    """each broken copy as (name, function that returns what the check finds wrong with it; nothing found = not caught)"""
    P, Z, M, MM, cut, E = X_["P"], X_["Z"], X_["M"], X_["MM"], X_["cut"], X_["E"]
    pid0, half1 = CI_IDS[0], Z[HALVED[1]]
    fails = lambda rows: [what for ok, what, _ in rows if not ok]  # noqa: E731
    step = lambda v: np.nextafter(v, np.float32(np.inf), dtype=np.float32)  # noqa: E731

    def arr(dst, head, change):
        key = k_scores(a, dst, head).files[0]
        return lambda: c_scores(k_score_files(a, only=dst, swap=((head, dst, key), change)))

    def bump(src, got):
        g = got.copy()
        g.flat[0] = step(g.flat[0])
        return g

    def ident(key, change):
        def f():
            z = {k: Z[SAME][k] for k in Z[SAME].files}
            z[f"{pid0}|{key}"] = change(z[f"{pid0}|{key}"].copy())
            return c_identity(k_identity(Z, z))
        return f

    def swap2(v):
        v[[0, 1]] = v[[1, 0]]
        return v

    def bumpq(v):
        v[0] = step(v[0])
        return v

    def remade(order):
        """the halved list of the first structure made again in a broken way and held against the halved scores"""
        def f():
            p_un, p_half = k_p5(k_scores(a, RUN_TAG[1])[pid0]), k_p5(k_scores(a, HALF_TAG[1])[pid0])
            pool = np.flatnonzero((p_un if order == "pool" else p_half) >= 0.5)
            q = np.resize(half1[f"{pid0}|q"], pool.size)   # the stored q; cut or repeated only where the broken pool has another size
            sc = q.astype(np.float64) * (1.0 if order == "q" else (p_un if order == "p" else p_half)[pool].astype(np.float64))
            acc = greedy(P[pid0]["grid"], pool[np.argsort(-sc, kind="stable")], MIN_SEP)
            return k_made(a, P, {f"{pid0}|pool": pool, f"{pid0}|q": q, f"{pid0}|i": acc, f"{pid0}|s": sc[np.searchsorted(pool, acc)]}, HALF_TAG[1], pid0)
        return f

    def results(change, again=True):
        """a broken calibration.json, the page made again from it, and what the check says to both"""
        def f():
            B = copy.deepcopy(J)
            change(B)
            try:
                t = render(B) if again else text
            except (Exception, SystemExit) as e:
                return [f"no page can be made from it: {e}"]
            return fails(verify(K, B, t))
        return f

    def on_page(change):
        def f():
            t = change(text)
            return fails(verify(K, J, t)) if t != text else []
        return f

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

    def labels_alone(change):
        def f():
            t = change(text)
            return key_cells(t, K)[0] if t != text else []
        return f

    def no_takeaway(t):
        return re.sub(r"^What to take from it: .*\n\n", "", t, count=1, flags=re.M)

    def toy_with(change):
        def f():
            T = copy.deepcopy(X_["T"])
            change(T)
            return toy_bands(T) + c_keras(T)
        return f

    def toy_t(T):
        next(r for r in T["rows"] if r["head"] == "1")["t"] = 0.60

    def toy_loss(T):
        next(r for r in T["rows"] if r["head"] == "1")["keras_loss"] += 1e-3

    def toy_line(T):
        T["keras_lines"][0]["line"] += 1

    soft = json.load(open(a.soft))

    def soft_changed():
        s = copy.deepcopy(soft)
        s["lists"][SOFT_RUNS[0]]["found"] += 1
        return c_soft(K["yardstick"], s)

    S9, missed_row = X_["S9"], json.load(open(a.missed))["rows"]["model|new"]
    wrong = Z[FINAL[1]][f"{CI_IDS[3]}|i"]

    def smi_new_r():
        idx = Z[FINAL[1]][f"{TARGET}|i"]
        new = idx[S9["dw"][idx] > MATCH_R]
        ok, d = X.carry(S9["A"], S9["B"], S9["m"], S9["xyz"][new], S9["tree"])[:2]
        return c_smi({"new": int(new.size), "comparable": int(ok.sum()), "on": int((ok & (d <= MATCH_R)).sum())}, missed_row)

    cases = [arr(HALF_TAG[1], "v2_B_", lambda src, got: src * np.float32(0.6)), arr(HALF_TAG[1], "v2_B_", bump), arr(T65_TAG, "v2_B_", lambda src, got: src * np.float32(T65)),
             arr(SAME_TAG, "v2_B_", lambda src, got: k_scores(a, RUN_TAG[2])[k_scores(a, SAME_TAG).files[0]]), arr(HALF_TAG[1], "v2pair_B_", lambda src, got: src),
             ident("i", swap2), ident("q", bumpq), remade("pool"), remade("p"), remade("q"), lambda: k_made(a, P, Z[HALVED[2]], HALF_TAG[3], pid0),
             lambda: c_soft({**K["yardstick"], REF_LABELS[1]: K["yardstick"][REF_LABELS[2]]}, soft), soft_changed,
             lambda: c_smi(k_smi(S9, wrong[wrong < len(S9["dw"])]), missed_row), smi_new_r, results(sha_changed),
             results(y_inverted), results(brier_swapped), results(five_bins), results(t_doubled), results(rel_run2), results(ens_23), results(mix_swapped), results(grid_swapped), results(pool_logodds), results(pool_65),
             results(sign_flipped), results(gap_of_three), results(against_refit), results(overlap_as(strict)), results(wrong_partner), results(overlap_as(uncut)), results(verdict_changed),
             results(f7_turned), results(forecast_map), results(f8_run2), results(reworded), results(line_shifted), results(effect_changed),
             on_page(cell), on_page(sentence), on_page(word), on_page(no_takeaway), on_page(lambda t: t.replace("| halved, run 1 |", "| calibrated, run 1 |", 1)),
             on_page(lambda t: t.replace("> F7: of a halved list's waters, 60 to 90 %", "> F7: of a halved list's waters, 50 to 90 %", 1)), labels_alone(columns), labels_alone(count_edited),
             toy_with(toy_t), toy_with(toy_loss), toy_with(toy_line), lambda: git_outside(status + " M water_ab/README.md\n")]
    assert len(cases) == len(BROKEN), (len(cases), len(BROKEN))
    return list(zip(BROKEN, cases))


def cmd_check(a):
    t0 = time.time()
    X_ = {"T": json.load(open(os.path.join(a.out, "toy.json")))}
    J, text = json.load(open(os.path.join(a.out, "calibration.json"))), open(os.path.join(a.out, "calibration.md")).read()
    K = own_numbers(a, X_)
    if not K["group"]["dowserpy_read"] and J["group"]["dowserpy_read"]:
        # run was given the pipeline's folder and the check is not: the pipeline's rows are taken as calibration.json has them, and the check says so
        K["group"].update(dowserpy=J["group"]["dowserpy"], dowserpy_read=True, shown=[j if j["repo"] != "dowsernn" else k for k, j in zip(K["group"]["shown"], J["group"]["shown"])])
        X_["pipeline_taken"] = True
    rows, status = lines_inputs(a, X_, K)
    rows += verify(K, J, text)
    rows.append((all(("- " + b) in text for b in BROKEN), f"the page lists the {len(BROKEN)} broken copies that --tamper makes", ""))
    bad = 0
    for k, (ok, what, detail) in enumerate(rows, 1):
        bad += not ok
        print(f"{k:3d} {'ok    ' if ok else 'FAILED'} {what}" + (f"  [{detail}]" if detail and not ok else ""), flush=True)
    print(f"check: {len(rows)} lines, {'all ok' if not bad else f'{bad} FAILED'} [{time.time() - t0:.0f} s]", flush=True)
    missed = 0
    if a.tamper:
        if bad:
            print("tamper: not run, because the check itself fails", flush=True)
        else:
            for k, (name, f) in enumerate(broken_copies(a, X_, K, J, text, status), 1):
                found = f()
                missed += not found
                print(f"  broken copy {k:2d} {'caught    ' if found else 'NOT CAUGHT'} {name}" + (f"  [{len(found)} found: {found[0][:120]}]" if found else ""), flush=True)
            print(f"tamper: {len(BROKEN)} broken copies, {len(BROKEN) - missed} caught, {missed} not caught [{time.time() - t0:.0f} s]", flush=True)
    print("PASS" if not bad and not missed else "FAIL", flush=True)
    if bad or missed:
        raise SystemExit(1)


COVERS = ("Every array of the changed score files is the stored array times its factor (one half; 0.65; one), value for value.",
          "The list fitted on the unchanged copy of the scores equals the final list in every array of every structure.",
          "Each list made with a changed p follows from its changed scores: its pool is the points with a five-network p of 0.5 or more, and placing the stored q × that p greedily, 2.4 Å apart, "
          "gives the stored waters in their order and their scores.",
          "The list files have the sha256 written in `calibration.json`; the rows of the three final lists equal the stored rows of `energy_soft.json`; the 9SMI count gives the stored result of the 9SMI page for the published list.",
          "The 75 networks are read again with other code (their weights without Keras), each was trained without the structure it is judged on, and the forward pass gives the stored predictions. "
          "Cross-entropy, Brier score, calibration error and best factor are computed by other formulas (the best factor as the root of a derivative, not by a search for the lowest cross-entropy) "
          "and compared with `calibration.json`: counts have to be equal, other numbers within 0.000001, a best factor within 0.00002.",
          "The candidate grid, its bins and the pools are counted again with other code.",
          "The overlaps of the lists are counted again from all pairwise distances (1.0 Å included).",
          "The gap G, the paired differences, the verdicts and the expectations F1 to F8 are worked out again, with the numbers of the committed block typed in a second time.",
          "The quoted sentences are those of the commit, word for word; the block's reference values and the pilot's values come out again.",
          "The made-up-data numbers lie in their bands; the Keras lines are searched again in the installed package.",
          "The quoted lines of the group's repository, of the pipeline (if its folder is given) and of the project's own training script stand in the files at their line numbers.",
          "The page: it is the page that `calibration.json` gives; every number in a table cell or a sentence is the check's own number at the printed rounding; the main result tables are also read by their row and column labels with a second mapping; every table has one sentence above and one below; "
          "the lead has at most six sentences; the word that the halved p must not be called is nowhere on it; a better list is claimed only for a measure that moved up; "
          "and the sentences that say something in words about the numbers (a fixed list of them in the script, `word_claims`) hold for the check's numbers.",
          "`git status` shows no change outside the script and this folder.")
NOT_COVERED = ("The made-up-data numbers (Tables 1, 2 and 20) are read from `toy.json`. Only `toy` can make them again (two minutes of training); the check holds them against bands and does not train. "
               "Training again on another machine can change their last digits.",
               "The yardstick's own counting (`energy_soft.measure`) and the building blocks of the 9SMI test (`xstruct.py`) are used by `run` and by the check alike. "
               "They are tied to stored results (the rows of `energy_soft.json`; 704 of 2,204), not written a second time.",
               "The second-stage fits are not repeated (about 13 minutes each). What is covered is their input (the changed scores), the unchanged copy, and that each stored list follows from its stored q; the q themselves are not made again.",
               "Which number stands at which place of the page is laid out by one function, used for the page and for the check's own copy of it, so a wrong choice of number for a place would be the same in both. "
               "Only the main result tables (best factors of the runs, pools, the two yardstick tables, paired differences, the two overlap tables, expectations) are read a second time by their row and column labels, "
               "with a mapping written apart; the other tables and the sentences are not.",
               "Numbers in fixed text are compared as text, not counted again: names such as 8OM1, 9SMI and 7R44, run numbers and seeds, table and section numbers, the numbers in column heads "
               "(0.4 to 0.6, 1.0 Å, 0.65), numbers inside quoted code, and the numbers of the quoted block (these are compared with the commit).",
               "Numbers written as words (one half, twice, about four in ten) and the explanations of terms are not counted; only the sentences in the script's list `word_claims` are tested.",
               "The pilot's values are typed into the script from the pilot's logs; the logs are not read.",
               "Without `--dowserpy` the pipeline's rows are printed as stored and not read again, by `run` and by the check alike.",
               "Whether the group's repository or the pipeline holds further places where the size of p matters: the tables list the places that were found by reading the scripts.",
               "The limits of section 7 are statements, not tests.")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["toy", "run", "check"])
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
    ap.add_argument("--dowsernn", default="/home/user/wang-py/dowsernn", help="the group's training repository (read only)")
    ap.add_argument("--dowserpy", default="", help="the pipeline's folder (read only); empty: its rows are printed as stored and marked as not read again")
    ap.add_argument("--tamper", action="store_true")
    a = ap.parse_args()
    {"toy": cmd_toy, "run": cmd_run, "check": cmd_check}[a.cmd](a)


if __name__ == "__main__":
    main()
