#!/usr/bin/env python3
"""What Keras 2.10.0 does with loss="binary_crossentropy" on a Dense(2, activation="softmax") layer: read in its source, and run.

The page of the networks' p (calibration.py, results_cionly/calibration/calibration.md) tests the installed Keras 3. The model
stored with the group's pipeline was saved by Keras 2.10.0. This script is run with an interpreter that has that version
(run_all.sh, step 13c, says how such an environment is made) and writes what it finds to <out>/keras2.json, which
`calibration.py run` reads and puts on the page, and which `calibration.py check` tests as stored and, with --keras2-python, makes again.

What it records
  lines   the lines of the installed Keras that decide what the loss computes, found by searching the installed package (no line
          number is written in this script), each with the sha256 of its file; with --wheel, the wheel's sha256 and whether
          each of these files inside the wheel has the sha256 of the installed file
  fresh   a network built and compiled as build_NN of the group's train_model.py does (lines 201-225), not trained: Keras's own
          loss from evaluate, train_on_batch (learning rate 0, weights unchanged) and fit (one batch), in graph and in eager
          mode, beside three losses worked out by hand from the same weights; the weights are stored, so that the losses by
          hand can be worked out again without this version. A control that comes out the other way: the same weights
          in a network whose last layer is Dense(2) followed by Softmax(). And six ways of writing the last layer, each with
          the same weights, Keras's own loss from evaluate in both modes: what decides is whether Keras's own softmax
          activation function made the output, which is asked of each built network
  toy     the made-up data of calibration.py's `toy` (the same points: a checksum of them is stored) trained under this version
          with the first pairing (softmax of two outputs, binary cross-entropy) and with the matching loss (categorical
          cross-entropy), same settings and seeds, the same measures as the rows of toy.json; the trained weights are stored
  stored  (with --dowserpy) the model stored with the pipeline: what its file records, read with h5py; then, only if that
          record shows nothing but plain layers, the model loaded by Keras, its own loss on seeded made-up inputs beside the
          three losses by hand, and its predict beside the softmax of its raw outputs; the names of its optimizer record
  search  (with --dowserpy) the names of the metric classes that the stored model's training record gives and Keras does not
          have, searched as text in every file of the group's repository and of the pipeline's folder
  script  the group's present train_model.py, read as text and not run: the lines that set its hidden layer, its learning rate,
          its epochs and its metrics, the line that loads a model with `saving.load_model` and the try statement around it,
          each found by a search; and whether this version's `keras.saving` has a `load_model` (an attribute test)
  names   the names and the step count this version gives the optimizer's record in a saved file: for a network built, trained
          for one batch and saved; for that file loaded and saved again; for it loaded, trained for one batch and saved; and
          for it loaded without its training record, compiled afresh, trained for one batch and saved (in a temporary folder)

What it does not do
  It does not train the group's model and has none of the group's training data. It says what the code of this version does
  with the pair of layer and loss; it does not say on which data or for how long the group trained. It imports no module of
  this project (the environment of the old version lacks their packages): the made-up data and the measures are written
  here a second time, and calibration.py holds the checksum of the data and the numbers by hand against its own.

  <python with Keras 2.10.0> scripts/calibration_keras2.py --ci-dir "$CI_DIR" --dowserpy <folder of the pipeline> [--wheel <the wheel>]

A mode of its own, --mirror (added for T-26, 2026-12-25; the run above and keras2.json are as they were)
  mirror  fresh 70-4-2 networks trained under this version on the group's four published arrays (a fixed draw of the rows, the
          inputs scaled), each run in a process of its own with one thread: three arms under the first pairing (the rate held;
          the rate lowered half way; the rate lowered after few steps) and one arm under the matching loss, three seeds each,
          and a pilot of three short runs with another seed. At fixed epochs a reading is taken: the optimizer's step count,
          its rate, the last layer's weights (float32, stored, so every sum can be worked out again), the sums of the pairs
          of weights that leave one hidden unit, the loss Keras reported, and on how many rows each hidden unit is active.
          The first layer is stored as each run ends, so that those rows can be counted again without this version.
          Written to <out>/mirror.json (or --mirror-out). Nothing is judged here: calibration.py holds the bound and the rule.
          `--mirror short` trains the arm with few steps and the pilot whole and every other run to epoch 30 (for the check);
          `--mirror full` trains all of it (three runs at a time; run_all.sh has the time measured). Under any other Keras version
          this mode writes nothing, and --any-version does not change that.
          Added after a fourth review (T-26, 2026-12-25): two arms beside that plan, three seeds each, stored under the
          record's key "extra": arm L, the first pairing with the lowered rate from the first step, and arm U, the first
          arm's schedule with the inputs as the arrays hold them. They are no part of the rule: their outcome was known
          before they were run for the record. The fifteen runs of the plan are trained as before and stored as before.

  <python with Keras 2.10.0> scripts/calibration_keras2.py --mirror full --ci-dir "$CI_DIR"
"""
import argparse
import ast
import builtins
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import zipfile

import numpy as np

WANTED = "2.10.0"   # the Keras version the stored model's file records; with --dowserpy the file is asked and has to say the same
MODEL_FILE = "python_scripts/train_data_CAVs-beyond3.5L/Training_CAVs-beyond3.5L_b0.7_Adam_32_1000_adapt_restart_acc94.h5"
# the digest of keras-2.10.0-py2.py3-none-any.whl in PyPI's record of the release, typed here; PyPI is not asked by this script
WHEEL_SHA256 = "26a6e2c2522e7468ddea22710a99b3290493768fc08a39e75d1173a0e3452fdf"
# calibration.py's TOY and the first two of its HEADS, written a second time (calibration.py's check holds them against its own)
TOY = {"n": 20000, "sd_x": 2.0, "hidden": 8, "epochs": 40, "lr": 1e-3, "batch": 32, "seeds": [1029, 1030]}
HEADS = {"1": "softmax of two outputs, binary cross-entropy (the project's train.build; the group's train_model.py)",
         "2": "softmax of two outputs, categorical cross-entropy"}
STEPS_PER_EXECUTION = 16   # as train.build and calibration.py's toy compile
T_BOUNDS = (0.01, 5.0)     # the bounds of a best factor, as in calibration.py
# the direct test: the arguments given to the transcription of build_NN, and the made-up batch (inputs of spread sd_x, labels drawn evenly)
FRESH = {"seed": 7, "data_seed": 20261224, "points": 256, "num_of_layers": 3, "input_dim": 6, "hidden_dim": 8, "learning_rate": 0.0, "sd_x": 3.0}
STORED = {"data_seed": 20261225, "points": 512, "sd_x": 1.0}   # the made-up inputs given to the stored model
EPS = 1e-7                 # Keras's constant (backend.epsilon()) in its formulas for a loss worked out from probabilities
# the group's present script, read as text: (name, what the line has to hold, what it is); a group in the pattern is the value the line sets
SCRIPT = "train_model.py"
SCRIPT_ROWS = [("saving", r"^from keras import saving\b", "the script takes saving from Keras"),
               ("load", r"\bsaving\.load_model\(", "and loads a model with it before it builds one"),
               ("hidden_dim", r"^\s*hidden_dim\s*=\s*([\d.]+)\s*$", "the size of the first hidden layer"),
               ("learning_rate", r"\blearning_rate\s*=\s*([\d.]+)", "the learning rate given to build_NN"),
               ("epochs", r"^\s*epochs\s*=\s*(\d+)\s*$", "the number of epochs"),
               ("metrics", r"\bmetrics\s*=\s*\[(.*?)\]", "the metrics given to compile"),
               ("x_file", r"^\s*X_file\s*=\s*training_pdb\s*\+\s*\"([^\"]+)\"", "the file its inputs are read from"),
               ("input_dim", r"^\s*input_dim\s*=\s*X_data\.shape\[1\]", "the number of inputs is the number of columns of that file")]
PLAIN_LAYERS = ("InputLayer", "Dense")
PLAIN_ACTIVATIONS = ("relu", "softmax", "sigmoid", "tanh", "linear")
# where the lines are searched: (file below the package, function, what the line has to hold, what it does)
LINES = [("activations.py", "softmax", r"_keras_logits\s*=", "the softmax activation stores its raw input on its output"),
         ("losses.py", "binary_crossentropy", r"backend\.binary_crossentropy\(", "the loss named binary_crossentropy hands the output to the backend's function"),
         ("backend.py", "binary_crossentropy", r"_get_logits\(", "which asks for the raw input"),
         ("backend.py", "_get_logits", r"hasattr\(output,\s*\"_keras_logits\"\)", "the raw input is looked for on the output"),
         ("backend.py", "_get_logits", r"=\s*output\._keras_logits", "and taken where it is found"),
         ("backend.py", "_get_logits", r"from_logits_\s*=\s*True", "and the loss is told that it holds raw outputs"),
         ("backend.py", "binary_crossentropy", r"sigmoid_cross_entropy_with_logits\(", "so each raw output is put through a sigmoid of its own")]
# the mode --mirror (T-26, 2026-12-25): the plan as it was committed before any run. calibration.py's check holds a record against its own copy of this plan
MIRROR_FILE = "mirror.json"
MIRROR = {"sources": ["6YJ4", "7O71", "7R44", "7ZMB"],   # the group's published arrays <name>_CI_X.npy and <name>_CI_y.npy, concatenated in this order
          "keep_seed": 20261225, "ratio": 0.7,           # all water rows, and round(water rows / ratio) empty rows drawn with this seed
          "no_spread_below": 1e-8,                       # a column whose spread over the kept rows is below this is divided by 1
          "inputs": 70, "hidden": 4, "batch": 32, "rate": 0.0005, "rate_low": 0.00001, "seeds": [1029, 1030, 1031],
          "steps_per_execution": 334, "threads": {"intra_op": 1, "inter_op": 1}, "op_determinism": True,
          "arms": {"A": {"loss": "binary_crossentropy", "epochs": 2554, "low_after": None,
                         "readings": [0, 1, 3, 10, 30, 100, 300, 1000, 1277, 1280, 1287, 1307, 1377, 1577, 2000, 2554]},
                   "B": {"loss": "binary_crossentropy", "epochs": 2554, "low_after": 1277,
                         "readings": [0, 1, 3, 10, 30, 100, 300, 1000, 1277, 1280, 1287, 1307, 1377, 1577, 2000, 2554]},
                   "C": {"loss": "binary_crossentropy", "epochs": 90, "low_after": 45, "readings": [0, 1, 3, 10, 30, 45, 48, 55, 75, 90]},
                   "M": {"loss": "categorical_crossentropy", "epochs": 2554, "low_after": None,
                         "readings": [0, 1, 3, 10, 30, 100, 300, 1000, 1277, 1280, 1287, 1307, 1377, 1577, 2000, 2554]}},
          "pilot": {"seed": 999, "epochs": 30, "readings": [0, 1, 3, 10, 30],
                    "runs": [["binary_crossentropy", "unscaled"], ["binary_crossentropy", "scaled"], ["categorical_crossentropy", "scaled"]]},
          "short": {"whole": ["C"], "epochs": 30}}       # --mirror short: these arms and the pilot whole, every other run to this epoch
# added after the fourth review (T-26, 2026-12-25): two arms beside the plan above, with the plan's seeds and arm A's epochs and readings. They are no part of the rule that
# was committed before the runs: the reviewer had run both and reported their outcome before they were run for the record. The plan above and its fifteen runs are as they were.
MIRROR_EXTRA = {"L": {"loss": "binary_crossentropy", "inputs": "scaled", "epochs": 2554, "low_after": 0,       # the lowered rate from the first step: set as epoch 0 begins,
                      "readings": [0, 1, 3, 10, 30, 100, 300, 1000, 1277, 1280, 1287, 1307, 1377, 1577, 2000, 2554]},   # by the call that lowers it in arms B and C
                "U": {"loss": "binary_crossentropy", "inputs": "unscaled", "epochs": 2554, "low_after": None,   # arm A's schedule on the inputs as the arrays hold them (float32)
                      "readings": [0, 1, 3, 10, 30, 100, 300, 1000, 1277, 1280, 1287, 1307, 1377, 1577, 2000, 2554]}}


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


def sha_arrays(*arrays):
    """one sha256 over the bytes of the arrays, in their order (float32, C order)"""
    h = hashlib.sha256()
    for v in arrays:
        h.update(np.ascontiguousarray(v, dtype=np.float32).tobytes())
    return h.hexdigest()


# ----------------------------------------------------------------------------- the measures (as calibration.py has them; no scipy here)
def sg(m):
    return 1.0 / (1.0 + np.exp(-m))


def ce(y, m):
    """cross-entropy of sigmoid(m) against the labels y, from the log-odds m"""
    return float(np.mean(np.logaddexp(0, m) - y * m))


def best_factor(y, m):
    """the factor t that makes the cross-entropy of sigmoid(t x log-odds) smallest: the root of its derivative, by halving the bounds
    (calibration.py searches for the lowest cross-entropy with scipy, which this environment does not have)"""
    slope = lambda t: float(np.mean(m * (sg(t * m) - y)))  # noqa: E731  the derivative of ce(y, t m); it rises with t
    lo, hi = T_BOUNDS
    if slope(lo) >= 0 or slope(hi) <= 0:
        return lo if slope(lo) >= 0 else hi
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if slope(mid) < 0 else (lo, mid)
    return 0.5 * (lo + hi)


def raw_outputs(pairs, x):
    """the raw outputs of the last layer from the weights, float64: relu after every layer but the last"""
    h = np.asarray(x, dtype=np.float64)
    for k, (w, b) in enumerate(pairs):
        h = h @ np.asarray(w, dtype=np.float64) + np.asarray(b, dtype=np.float64)
        if k < len(pairs) - 1:
            h = np.maximum(h, 0)
    return h


def softmax(z):
    e = np.exp(z - z.max(1, keepdims=True))
    return e / e.sum(1, keepdims=True)


def by_hand(z, y):
    """three losses from the raw outputs z of a two-output layer and the one-hot labels y (float64): a sigmoid on each raw output;
    Keras's formula for binary cross-entropy from probabilities, given the two softmax outputs (the formula clips each p to [EPS, 1 - EPS] and adds
    EPS inside the logarithms); and the cross-entropy of the softmax output p, without a clip (from the log-softmax)"""
    z, y = np.asarray(z, dtype=np.float64), np.asarray(y, dtype=np.float64)
    p = np.clip(softmax(z), EPS, 1 - EPS)
    top = z.max(1, keepdims=True)
    logp = z - top - np.log(np.exp(z - top).sum(1, keepdims=True))
    return {"sigmoid_each": float(np.mean(np.maximum(z, 0) - z * y + np.log1p(np.exp(-np.abs(z))))),
            "softmax_binary": float(-np.mean(y * np.log(p + EPS) + (1 - y) * np.log(1 - p + EPS))),
            "cross_entropy_p": float(-np.mean(np.sum(y * logp, 1)))}


def clipped_points(z):
    """at how many points Keras's clip changes a softmax output: a p below EPS or above 1 - EPS"""
    p = softmax(np.asarray(z, dtype=np.float64))
    return int(((p < EPS) | (p > 1 - EPS)).any(1).sum())


def pairs_of(weights):
    return [(weights[k], weights[k + 1]) for k in range(0, len(weights), 2)]


def as_lists(weights):
    """float32 arrays as nested lists of Python floats (each the exact value of its float32)"""
    return [np.asarray(w, dtype=np.float32).astype(np.float64).tolist() for w in weights]


# ----------------------------------------------------------------------------- lines: the source of the installed package
def source_lines(root):
    """the rows of LINES in the installed package: file below the package, sha256 of the file, function, line number, the line. Each is the first line
    of its function that holds the searched words; that no line above it in the function has the same text is recorded (first_in_function)"""
    parsed, rows = {}, []
    for sub, fn, pat, what in LINES:
        hit, top = None, os.path.join(root, sub)
        files = [top] if os.path.isfile(top) else sorted(os.path.join(d, f) for d, _, fs in os.walk(top) for f in fs if f.endswith(".py"))
        for path in files:
            if path not in parsed:
                src = open(path).read()
                parsed[path] = (src.split("\n"), [n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef)], sha(path))
            lines, defs, digest = parsed[path]
            for node in defs:
                k = next((k for k in range(node.lineno, node.end_lineno + 1) if re.search(pat, lines[k - 1])), None) if node.name == fn else None
                if k and hit is None:
                    hit = {"what": what, "file": "keras/" + os.path.relpath(path, root), "sha256": digest, "function": fn, "line": k, "text": lines[k - 1].strip(),
                           "first_in_function": not any(lines[j - 1].strip() == lines[k - 1].strip() for j in range(node.lineno, k))}
        rows.append(hit or {"what": what, "file": None, "sha256": None, "function": fn, "line": None, "text": None, "first_in_function": None})
    return rows


def wheel_record(path, rows):
    """the wheel as a file: its name, size and sha256, whether that is the digest typed above, and for each file of the rows the sha256 of
    the file inside the wheel and whether it is that of the installed file"""
    files = {}
    with zipfile.ZipFile(path) as z:
        names = set(z.namelist())
        for r in rows:
            if r["file"] and r["file"] not in files:
                inside = hashlib.sha256(z.read(r["file"])).hexdigest() if r["file"] in names else None
                files[r["file"]] = {"sha256": inside, "as_installed": bool(inside and inside == r["sha256"])}
    digest = sha(path)
    return {"name": os.path.basename(path), "bytes": os.path.getsize(path), "sha256": digest, "sha256_typed": WHEEL_SHA256, "is_typed": digest == WHEEL_SHA256, "files": files}


# ----------------------------------------------------------------------------- fresh: a network compiled as the group's script compiles it
def build_NN(num_of_layers, N, input_dim, hidden_dim, learning_rate):
    """the statements of build_NN in the group's train_model.py (lines 201-225), in their order; its model.summary() is left out"""
    from keras.layers import Dense
    from keras.models import Sequential
    from keras.optimizers import Adam
    model = Sequential()
    model.add(Dense(hidden_dim, activation="relu", kernel_initializer="he_normal", bias_initializer='zeros'))
    i = 1
    while (i < num_of_layers - 1):
        model.add(Dense(int(hidden_dim / (2 ** i)), activation="relu", kernel_initializer="he_normal", bias_initializer='zeros'))
        i += 1
    model.add(Dense(2, activation="softmax"))
    model.compile(optimizer=Adam(learning_rate=learning_rate),
                  loss="binary_crossentropy", metrics=['accuracy'])
    model.build((N, input_dim))
    return model


def build_control(num_of_layers, N, input_dim, hidden_dim, learning_rate):
    """build_NN with one statement changed: the softmax is a layer of its own after Dense(2), not the activation of that layer.
    The control: the same weights, the same compile call, the other way of writing the last layer"""
    from keras.layers import Dense, Softmax
    from keras.models import Sequential
    from keras.optimizers import Adam
    model = Sequential()
    model.add(Dense(hidden_dim, activation="relu", kernel_initializer="he_normal", bias_initializer='zeros'))
    i = 1
    while (i < num_of_layers - 1):
        model.add(Dense(int(hidden_dim / (2 ** i)), activation="relu", kernel_initializer="he_normal", bias_initializer='zeros'))
        i += 1
    model.add(Dense(2))
    model.add(Softmax())
    model.compile(optimizer=Adam(learning_rate=learning_rate),
                  loss="binary_crossentropy", metrics=['accuracy'])
    model.build((N, input_dim))
    return model


# the six ways of writing the last layer that were run: (name, as it is written)
WAYS = [("activation_string", 'Dense(2, activation="softmax")'), ("activation_function", "Dense(2, activation=keras.activations.softmax)"),
        ("layer_activation_string", 'Dense(2), Activation("softmax")'), ("layer_softmax", "Dense(2), Softmax()"),
        ("activation_tf", "Dense(2, activation=tf.nn.softmax)"), ("layer_activation_tf", "Dense(2), Activation(tf.nn.softmax)")]


def build_way(way, num_of_layers, N, input_dim, hidden_dim, learning_rate):
    """build_NN with its last layer written in one of the six ways of WAYS; every other statement as in build_NN"""
    import keras
    import tensorflow as tf
    from keras.layers import Activation, Dense, Softmax
    from keras.models import Sequential
    from keras.optimizers import Adam
    model = Sequential()
    model.add(Dense(hidden_dim, activation="relu", kernel_initializer="he_normal", bias_initializer='zeros'))
    i = 1
    while (i < num_of_layers - 1):
        model.add(Dense(int(hidden_dim / (2 ** i)), activation="relu", kernel_initializer="he_normal", bias_initializer='zeros'))
        i += 1
    if way == "activation_string":
        model.add(Dense(2, activation="softmax"))
    elif way == "activation_function":
        model.add(Dense(2, activation=keras.activations.softmax))
    elif way == "layer_activation_string":
        model.add(Dense(2))
        model.add(Activation("softmax"))
    elif way == "layer_softmax":
        model.add(Dense(2))
        model.add(Softmax())
    elif way == "activation_tf":
        model.add(Dense(2, activation=tf.nn.softmax))
    elif way == "layer_activation_tf":
        model.add(Dense(2))
        model.add(Activation(tf.nn.softmax))
    else:
        raise ValueError(way)
    model.compile(optimizer=Adam(learning_rate=learning_rate),
                  loss="binary_crossentropy", metrics=['accuracy'])
    model.build((N, input_dim))
    return model


def fresh_batch(S):
    rng = np.random.default_rng(S["data_seed"])
    x = (S["sd_x"] * rng.normal(size=(S["points"], S["input_dim"]))).astype(np.float32)
    y = np.eye(2, dtype=np.float32)[rng.integers(0, 2, S["points"])]
    return x, y


def fresh_test():
    import keras
    S = FRESH
    x, y = fresh_batch(S)
    modes, kept = {}, None
    for name, eager in (("graph", False), ("eager", True)):
        keras.utils.set_random_seed(S["seed"])
        m = build_NN(S["num_of_layers"], S["points"], S["input_dim"], S["hidden_dim"], S["learning_rate"])
        m.run_eagerly = eager   # after compile, so that the compile call stays the group's; fit, evaluate and train_on_batch read it when they first run
        w = m.get_weights()
        ev = float(m.evaluate(x, y, batch_size=len(x), verbose=0)[0])
        tb = float(m.train_on_batch(x, y)[0])   # learning rate 0: the loss of this batch, and the weights stay
        unchanged = all(np.array_equal(u, v) for u, v in zip(w, m.get_weights()))
        ft = float(m.fit(x, y, epochs=1, batch_size=len(x), verbose=0).history["loss"][0])
        modes[name] = {"run_eagerly": bool(m.run_eagerly), "evaluate": ev, "train_on_batch": tb, "fit": ft,
                       "weights_unchanged": bool(unchanged and all(np.array_equal(u, v) for u, v in zip(w, m.get_weights())))}
        if kept is None:
            kept = (w, [{"class": type(l).__name__, "units": l.get_config()["units"], "activation": l.get_config()["activation"],
                         "kernel_initializer": l.get_config()["kernel_initializer"]["class_name"], "bias_initializer": l.get_config()["bias_initializer"]["class_name"]} for l in m.layers],
                    {"loss": m.loss, "optimizer": type(m.optimizer).__name__, "optimizer_module": type(m.optimizer).__module__,
                     "learning_rate": float(keras.backend.get_value(m.optimizer.learning_rate)), "metrics": ["accuracy"]})
        same = all(np.array_equal(u, v) for u, v in zip(kept[0], w))
        print(f"fresh network, {name}: evaluate {ev:.6f}  train_on_batch {tb:.6f}  fit {ft:.6f}  weights unchanged {modes[name]['weights_unchanged']}", flush=True)
    hand = by_hand(raw_outputs(pairs_of(kept[0]), x), y)
    print("fresh network, by hand: " + "  ".join(f"{k} {v:.6f}" for k, v in hand.items()), flush=True)
    # the control: the weights of the first network in a network whose softmax is a layer of its own
    control, shape = {}, None
    for name, eager in (("graph", False), ("eager", True)):
        c = build_control(S["num_of_layers"], S["points"], S["input_dim"], S["hidden_dim"], S["learning_rate"])
        c.set_weights(kept[0])
        c.run_eagerly = eager
        w = c.get_weights()
        ev = float(c.evaluate(x, y, batch_size=len(x), verbose=0)[0])
        tb = float(c.train_on_batch(x, y)[0])
        ft = float(c.fit(x, y, epochs=1, batch_size=len(x), verbose=0).history["loss"][0])
        control[name] = {"run_eagerly": bool(c.run_eagerly), "evaluate": ev, "train_on_batch": tb, "fit": ft,
                         "weights_unchanged": bool(all(np.array_equal(u, v) for u, v in zip(w, c.get_weights()))),
                         "weights_of_the_first_network": bool(len(w) == len(kept[0]) and all(np.array_equal(u, v) for u, v in zip(kept[0], w)))}
        shape = shape or [{"class": type(l).__name__, "units": l.get_config().get("units"), "activation": l.get_config().get("activation")} for l in c.layers]
        print(f"control (softmax as a layer of its own), {name}: evaluate {ev:.6f}  train_on_batch {tb:.6f}  fit {ft:.6f}  weights unchanged {control[name]['weights_unchanged']}", flush=True)
    # six ways of writing the last layer, each with the weights of the first network: Keras's own loss from evaluate, in graph and in eager mode.
    # Whether Keras's own softmax activation function made the output is asked of the built network, not written here
    ways = []
    for way, written in WAYS:
        ev, same_w = {}, True
        for name, eager in (("graph", False), ("eager", True)):
            c = build_way(way, S["num_of_layers"], S["points"], S["input_dim"], S["hidden_dim"], S["learning_rate"])
            c.set_weights(kept[0])
            c.run_eagerly = eager
            ev[name] = float(c.evaluate(x, y, batch_size=len(x), verbose=0)[0])
            w = c.get_weights()
            same_w = same_w and len(w) == len(kept[0]) and all(np.array_equal(u, v) for u, v in zip(kept[0], w))
        last = c.layers[-1]
        ways.append({"way": way, "written": written, "last_layer": type(last).__name__, "softmax_is_a_layer_of_its_own": type(last).__name__ != "Dense",
                     "made_by_keras_softmax_function": bool(getattr(last, "activation", None) is keras.activations.softmax),
                     "evaluate": ev, "weights_of_the_first_network": bool(same_w)})
        print(f"way {written}: evaluate {ev['graph']:.6f} (graph) {ev['eager']:.6f} (eager); Keras's own softmax function made the output: {ways[-1]['made_by_keras_softmax_function']}", flush=True)
    z = raw_outputs(pairs_of(kept[0]), x)
    return {"settings": S, "inputs_sha256": sha_arrays(x, y), "layers": kept[1], "compile": kept[2], "weights": as_lists(kept[0]), "same_weights_in_both_modes": bool(same),
            "by_hand": hand, "clipped_points": clipped_points(z), "keras": modes, "control": {"layers": shape, "keras": control}, "ways": ways}


# ----------------------------------------------------------------------------- toy: calibration.py's made-up data under this version
def toy_data(seed):
    """calibration.py's toy_data, written a second time: the checksum of what it gives is stored, and calibration.py holds it against its own"""
    n = TOY["n"]
    rng = np.random.default_rng([seed, 1])
    x = rng.normal(0.0, TOY["sd_x"], 2 * n)
    y = (rng.random(2 * n) < sg(x)).astype(np.float32)
    return x[:n, None].astype(np.float32), y[:n], x[n:, None].astype(np.float32), y[n:]


def toy():
    import keras
    from keras import layers
    H, LR = TOY["hidden"], TOY["lr"]

    def build(loss):
        """train.build of this project for one input and one hidden layer (head 1), and calibration.py's `other` with two softmax outputs (head 2): the same layers, the loss apart"""
        m = keras.Sequential([keras.Input((1,)), layers.Dense(H, activation="relu", kernel_initializer="he_normal", bias_initializer="zeros"), layers.Dense(2, activation="softmax")])
        m.compile(optimizer=keras.optimizers.Adam(learning_rate=LR), loss=loss, steps_per_execution=STEPS_PER_EXECUTION)
        return m

    two = lambda y: np.stack([y == 1, y == 0], 1).astype(np.float32)  # noqa: E731  column 0 = y, as train.py ([1, 0] = water)
    losses = {"1": "binary_crossentropy", "2": "categorical_crossentropy"}
    rows, fresh, digests, opt = [], {}, {}, None
    for seed in TOY["seeds"]:
        xtr, ytr, xte, yte = toy_data(seed)
        digests[str(seed)] = sha_arrays(xtr, ytr, xte, yte)
        x64, y64 = xte[:, 0].astype(np.float64), yte.astype(np.float64)
        ce_true = ce(y64, x64)
        fresh[str(seed)] = {"n": int(len(yte)), "share": float(yte.mean()), "ce_true": ce_true}
        for head in HEADS:
            keras.utils.set_random_seed(seed)
            model = build(losses[head])
            opt = opt or type(model.optimizer).__module__ + "." + type(model.optimizer).__name__
            cfg = model.layers[-1].get_config()
            start = model.get_weights()
            model.fit(xtr, two(ytr), epochs=TOY["epochs"], batch_size=TOY["batch"], shuffle=True, verbose=0)
            end = model.get_weights()
            z = raw_outputs(pairs_of(end), xte)
            out = model.predict(xte, batch_size=4096, verbose=0).astype(np.float64)
            m = z[:, 0] - z[:, 1]   # the log-odds of the output p (column 0 of the softmax)
            slope, icpt = np.polyfit(x64, m, 1)
            s, d = z[:, 0] + z[:, 1], z[:, 0] - z[:, 1]
            w0, w1 = [v.astype(np.float64) for v in start[-2:]], [v.astype(np.float64) for v in end[-2:]]
            side = lambda w: {"weight_sum_max_abs": float(np.abs(w[0].sum(1)).max()), "bias_sum_abs": float(abs(w[1].sum())), "weight_max_abs": float(np.abs(w[0]).max())}  # noqa: E731
            r = {"seed": seed, "head": head, "last_layer": f"Dense({cfg['units']}, activation=\"{cfg['activation']}\")", "loss": str(model.loss),
                 "slope": float(slope), "intercept": float(icpt), "ce_output": ce(y64, m), "ce_halved": ce(y64, m / 2), "ce_true": ce_true, "t": best_factor(y64, m),
                 "keras_loss": float(model.evaluate(xte, two(yte), batch_size=4096, verbose=0)), "max_abs_output_minus_sigmoid_of_log_odds": float(np.abs(sg(m) - out[:, 0]).max()),
                 "two_sigmoid_ce": 0.5 * (ce(y64, z[:, 0]) + ce(1 - y64, z[:, 1])),
                 "mirror": {"corr": float(np.corrcoef(z[:, 0], z[:, 1])[0, 1]), "sum_mean": float(s.mean()), "sum_sd": float(s.std()), "sum_max_abs": float(np.abs(s).max()),
                            "diff_sd": float(d.std()), "slope_z0": float(np.polyfit(x64, z[:, 0], 1)[0]), "slope_z1": float(np.polyfit(x64, z[:, 1], 1)[0])},
                 "pairs": {"start": side(w0), "end": side(w1), "weight_sum_change_max_abs": float(np.abs(w1[0].sum(1) - w0[0].sum(1)).max()), "bias_sum_change_abs": float(abs(w1[1].sum() - w0[1].sum()))},
                 "weights": as_lists(end), "last_layer_start": as_lists(start[-2:])}
            rows.append(r)
            print(f"made-up data, seed {seed} head {head}: slope {r['slope']:.4f}  cross-entropy output {r['ce_output']:.4f} halved {r['ce_halved']:.4f} true {ce_true:.4f}  best factor {r['t']:.4f}  "
                  f"Keras's loss {r['keras_loss']:.4f}  two-sigmoid loss {r['two_sigmoid_ce']:.4f}  corr of the raw outputs {r['mirror']['corr']:+.4f}  largest sum of a pair of last-layer weights "
                  f"{r['pairs']['start']['weight_sum_max_abs']:.4f} at the start, {r['pairs']['end']['weight_sum_max_abs']:.4f} at the end", flush=True)
    return {"settings": TOY, "steps_per_execution": STEPS_PER_EXECUTION, "heads": HEADS, "optimizer": opt, "data_sha256": digests, "fresh": fresh, "rows": rows}


# ----------------------------------------------------------------------------- stored: the model stored with the pipeline
def text_of(v):
    return v.decode() if isinstance(v, bytes) else str(v)


def file_record(path):
    """what the file records of itself, read with h5py as data; nothing of it is run"""
    import h5py
    with h5py.File(path, "r") as h:
        cfg, tc = json.loads(text_of(h.attrs["model_config"])), json.loads(text_of(h.attrs["training_config"]))
        names = [text_of(n) for n in h["model_weights"].attrs["layer_names"]]
        weights = [h["model_weights"][n][n][part][()] for n in names for part in ("kernel:0", "bias:0")]
        it = h["optimizer_weights"]["iter:0"][()] if "optimizer_weights" in h and "iter:0" in h["optimizer_weights"] else None
        opt_names = [text_of(n) for n in h["optimizer_weights"].attrs["weight_names"]] if "optimizer_weights" in h and "weight_names" in h["optimizer_weights"].attrs else None
        rec = {"file": MODEL_FILE, "sha256": sha(path), "keras_version": text_of(h.attrs["keras_version"]), "backend": text_of(h.attrs["backend"]), "model_class": cfg["class_name"]}
    flat = lambda o: [x for y in o for x in (flat(y) if isinstance(y, list) else [y])]  # noqa: E731
    metrics = [d for d in flat(tc.get("metrics") or []) if isinstance(d, dict)]
    rec.update({"layers": [{"class": l["class_name"], "units": l["config"].get("units"), "activation": l["config"].get("activation"),
                            "kernel_initializer": (l["config"].get("kernel_initializer") or {}).get("class_name"), "bias_initializer": (l["config"].get("bias_initializer") or {}).get("class_name"),
                            "other": sorted(k for k in ("kernel_regularizer", "bias_regularizer", "activity_regularizer", "kernel_constraint", "bias_constraint") if l["config"].get(k) is not None)}
                           for l in cfg["config"]["layers"]],
                "inputs": next((l["config"]["batch_input_shape"][-1] for l in cfg["config"]["layers"] if l["class_name"] == "InputLayer"), int(weights[0].shape[0])),
                "loss": tc["loss"], "optimizer": {"class": tc["optimizer_config"]["class_name"], "learning_rate": tc["optimizer_config"]["config"].get("learning_rate"),
                                                  "steps": None if it is None else int(it), "names": opt_names},
                "metrics": [{"class": d["class_name"], "name": d["config"].get("name"), "fn": d["config"].get("fn")} for d in metrics]})
    return rec, weights


def not_plain(rec):
    """what in the file's record is not a plain layer, a named loss or a named optimizer of Keras ([] = nothing): only then is the model loaded"""
    import keras
    bad = [] if rec["model_class"] == "Sequential" else [f"the model is a {rec['model_class']}"]
    for l in rec["layers"]:
        bad += [] if l["class"] in PLAIN_LAYERS else [f"a layer of class {l['class']}"]
        if l["class"] == "Dense":
            bad += [] if l["activation"] in PLAIN_ACTIVATIONS else [f"the activation {l['activation']!r}"]
            bad += [f"the initializer {l[k]!r}" for k in ("kernel_initializer", "bias_initializer") if not (isinstance(l[k], str) and hasattr(keras.initializers, l[k]))]
            bad += [f"a layer with {k}" for k in l["other"]]
    bad += [] if isinstance(rec["loss"], str) and hasattr(keras.losses, rec["loss"]) else [f"the loss {rec['loss']!r}"]
    bad += [] if isinstance(rec["optimizer"]["class"], str) and hasattr(keras.optimizers, rec["optimizer"]["class"]) else [f"the optimizer {rec['optimizer']['class']!r}"]
    return bad


def stored_model(folder):
    """the stored model loaded by this version, with the loss and the optimizer its file stores; None without the folder"""
    path = os.path.join(folder, MODEL_FILE) if folder else ""
    if not path or not os.path.isfile(path):
        return None
    import keras
    import tensorflow as tf
    rec, file_weights = file_record(path)
    bad = not_plain(rec)
    rec["not_plain"] = bad
    if bad:
        print(f"stored model: NOT loaded, its record holds more than plain layers: {bad}", flush=True)
        return dict(rec, loaded=False)
    stand_ins = sorted({m["class"] for m in rec["metrics"] if not hasattr(keras.metrics, m["class"])})

    class StandIn(keras.metrics.Metric):
        """for a metric class that the file names and Keras does not have: it returns 0. The loss and the optimizer are compiled as the file stores them"""
        def __init__(self, name="stand_in", dtype=None, **kw):
            super().__init__(name=name, dtype=dtype)

        def update_state(self, y_true, y_pred, sample_weight=None):
            pass

        def result(self):
            return tf.zeros(())

    g = keras.models.load_model(path, custom_objects={n: StandIn for n in stand_ins})
    w = g.get_weights()
    S = dict(STORED, input_dim=int(rec["inputs"]))
    x, y = fresh_batch(S)
    z = raw_outputs(pairs_of(w), x)
    acts = [l["activation"] for l in rec["layers"] if l["class"] == "Dense"]
    assert acts[:-1] == ["relu"] * (len(acts) - 1) and acts[-1] == "softmax", acts   # what raw_outputs and by_hand take for granted
    ev = g.evaluate(x, y, batch_size=len(x), verbose=0)
    pred = g.predict(x, batch_size=len(x), verbose=0)
    c = keras.models.load_model(path, compile=False)   # the same file without its training record, compiled with the matching loss: Keras's own cross-entropy of p
    c.compile(loss="categorical_crossentropy")
    evc = float(np.ravel(c.evaluate(x, y, batch_size=len(x), verbose=0))[0])
    out = dict(rec, loaded=True, stand_ins=stand_ins, loss_after_loading=g.loss if isinstance(g.loss, str) else getattr(g.loss, "__name__", str(g.loss)),
               optimizer_after_loading={"class": type(g.optimizer).__name__, "learning_rate": float(keras.backend.get_value(g.optimizer.learning_rate))},
               weights_as_in_file=bool(len(w) == len(file_weights) and all(np.array_equal(u, v) for u, v in zip(w, file_weights))),
               settings=S, inputs_sha256=sha_arrays(x, y), evaluate=float(ev[0]), evaluate_names=list(g.metrics_names), by_hand=by_hand(z, y), clipped_points=clipped_points(z),
               evaluate_categorical=evc, predictions=pred.astype(np.float64).tolist(),
               last_layer_made_by_keras_softmax_function=bool(getattr(g.layers[-1], "activation", None) is keras.activations.softmax),
               predict_minus_softmax_max_abs=float(np.abs(pred.astype(np.float64) - softmax(z)).max()))
    print(f"stored model (Keras {rec['keras_version']}, loss {rec['loss']}, stand-ins for {stand_ins}): evaluate {out['evaluate']:.6f}  by hand: "
          + "  ".join(f"{k} {v:.6f}" for k, v in out["by_hand"].items()) + f"  predict against softmax of the raw outputs: {out['predict_minus_softmax_max_abs']:.1e}"
          + f"  Keras's own categorical cross-entropy: {evc:.6f}  points at which the clip changes p: {out['clipped_points']} of {len(x)}", flush=True)
    return out


def search(folder, names, model_path):
    """the names as text in every file below the folder (read as bytes; nothing under a folder named .git): how many files, and in which the names stand"""
    if not (folder and os.path.isdir(folder)):
        return None
    files, found = 0, {}
    for root, dirs, fs in os.walk(folder):
        dirs[:] = sorted(d for d in dirs if d != ".git")
        for f in sorted(fs):
            path = os.path.join(root, f)
            if not os.path.isfile(path) or os.path.islink(path):
                continue
            files += 1
            data = open(path, "rb").read()
            hit = [n for n in names if n.encode() in data]
            if hit:
                found[os.path.relpath(path, folder)] = hit
    return {"files": files, "found_in": [{"file": k, "names": v, "the_stored_model": bool(model_path and os.path.abspath(os.path.join(folder, k)) == os.path.abspath(model_path))} for k, v in sorted(found.items())]}


# ----------------------------------------------------------------------------- script: the group's present train_model.py, read as text
def group_script(folder, data_folder):
    """the rows of SCRIPT_ROWS in the group's script (every line where each is found, the first one quoted), the try statement around the call
    that loads a model, what this Keras does when `load_model` is asked of its `saving`, and how many columns the input files of the script have
    in the group's data folder (the files whose names end as the script's X_file does; only their shape is read). The script is read; it is not run.
    None without the file"""
    path = os.path.join(folder, SCRIPT) if folder else ""
    if not path or not os.path.isfile(path):
        return None
    src = open(path).read()
    lines, rows = src.split("\n"), []
    for key, pat, what in SCRIPT_ROWS:
        at = [k for k, ln in enumerate(lines, 1) if re.search(pat, ln)]
        m = re.search(pat, lines[at[0] - 1]) if at else None
        rows.append({"key": key, "what": what, "found_at": at, "line": at[0] if at else None, "text": lines[at[0] - 1].strip() if at else None,
                     "value": m.group(1) if m and m.groups() else None})
    call = next(r["line"] for r in rows if r["key"] == "load")
    t = next((n for n in ast.walk(ast.parse(src)) if isinstance(n, ast.Try) and call and n.body[0].lineno <= call <= n.body[-1].end_lineno), None)
    tried = None if t is None else {"line": t.lineno, "text": lines[t.lineno - 1].strip(),
                                    "handlers": [{"line": h.lineno, "text": lines[h.lineno - 1].strip(), "catches": None if h.type is None else ast.unparse(h.type)} for h in t.handlers]}
    try:
        from keras import saving
    except ImportError:
        saving = None
    raised = None
    if saving is not None:
        try:
            saving.load_model
        except Exception as e:   # noqa: BLE001  which error it is, is what is recorded
            raised = type(e).__name__
    kind = lambda name: getattr(builtins, name, None) if isinstance(name, str) else None  # noqa: E731
    caught = None if raised is None or tried is None else any(h["catches"] is None or (isinstance(kind(h["catches"]), type) and issubclass(kind(raised), kind(h["catches"])))
                                                              for h in tried["handlers"])
    print(f"{SCRIPT}: " + "; ".join(f"line {r['line']}: {r['text']}" for r in rows), flush=True)
    print(f"{SCRIPT}: the call that loads a model stands in a try statement (line {tried and tried['line']}) that catches {tried and [h['catches'] for h in tried['handlers']]}; "
          f"this Keras: saving can be imported {saving is not None}, has load_model {bool(saving is not None and hasattr(saving, 'load_model'))}, asking for it raises {raised} (caught by that try: {caught})", flush=True)
    end = next((r["value"] for r in rows if r["key"] == "x_file"), None)
    found = sorted(f for f in os.listdir(data_folder) if end and f.endswith(end)) if data_folder and os.path.isdir(data_folder) else []
    data = {"folder": os.path.basename(os.path.normpath(data_folder)) if data_folder else None, "ends_with": end, "files": len(found),
            "columns": sorted({int(np.load(os.path.join(data_folder, f), mmap_mode="r").shape[1]) for f in found})}
    print(f"{SCRIPT}: its input files ({data['files']} files that end with {end} in {data['folder']}) have {data['columns']} columns", flush=True)
    return {"file": SCRIPT, "sha256": sha(path), "rows": rows, "try": tried, "data": data,
            "keras_saving": {"imported": saving is not None, "has_load_model": bool(saving is not None and hasattr(saving, "load_model")), "raises": raised, "caught_by_the_try": caught}}


# ----------------------------------------------------------------------------- names: what this version calls the optimizer's record in a saved file
def saved_names():
    """the names and the step count of the optimizer's record in files that this version saves (read back with h5py), for the untrained network of the
    direct test (one call of train_on_batch stands for a batch of training; the learning rate is 0, so the weights stay and the record is made):
    built, trained for one batch and saved; that file loaded and saved again; loaded, trained for one batch and saved; and loaded without its training
    record (compile=False), compiled afresh as build_NN compiles, trained for one batch and saved. The files are written to a temporary folder and removed"""
    import h5py
    import keras
    S = FRESH
    x, y = fresh_batch(S)

    def record(path):
        with h5py.File(path, "r") as h:
            if "optimizer_weights" not in h:
                return None, None
            names = [text_of(n) for n in h["optimizer_weights"].attrs["weight_names"]]
            it = [n for n in names if n.split("/")[-1].startswith("iter")]
            return names, int(h["optimizer_weights"][it[0]][()]) if len(it) == 1 else None

    with tempfile.TemporaryDirectory() as d:
        keras.utils.set_random_seed(S["seed"])
        m = build_NN(S["num_of_layers"], S["points"], S["input_dim"], S["hidden_dim"], S["learning_rate"])
        prefix = type(m.optimizer).__name__ + "/"
        m.train_on_batch(x, y)
        m.save(os.path.join(d, "a.h5"))
        g = keras.models.load_model(os.path.join(d, "a.h5"))
        g.save(os.path.join(d, "b.h5"))
        g.train_on_batch(x, y)
        g.save(os.path.join(d, "c.h5"))
        f = keras.models.load_model(os.path.join(d, "a.h5"), compile=False)
        f.compile(optimizer=keras.optimizers.Adam(learning_rate=S["learning_rate"]), loss="binary_crossentropy", metrics=['accuracy'])
        f.train_on_batch(x, y)
        f.save(os.path.join(d, "d.h5"))
        got = {"built, trained for one batch and saved": record(os.path.join(d, "a.h5")), "that file loaded and saved again": record(os.path.join(d, "b.h5")),
               "loaded, trained for one batch and saved": record(os.path.join(d, "c.h5")),
               "loaded without its training record, compiled afresh, trained for one batch and saved": record(os.path.join(d, "d.h5"))}
    out = {"prefix": prefix, "cases": [{"case": k, "names": v, "with_prefix": None if v is None else sum(n.startswith(prefix) for n in v), "steps": st} for k, (v, st) in got.items()]}
    for c in out["cases"]:
        print(f"names of the optimizer's record, {c['case']}: {c['with_prefix']} of {len(c['names'] or [])} start with {prefix}; step count {c['steps']}", flush=True)
    return out


# ----------------------------------------------------------------------------- mirror: fresh networks, the sums of the pairs of last-layer weights against steps
def mirror_data(ci_dir):
    """the rows the networks of --mirror are trained on: the group's published arrays in the order of MIRROR["sources"], every water row (first label 1) and a fixed
    draw of the empty rows; the inputs scaled in float64 over the kept rows and then cast to float32; the labels as they are (float32). Returns the arrays and what
    is recorded of them: the sha256 of each file, of the kept row numbers, of the inputs (scaled, and as they are) and of the labels, and the counts"""
    files, Xs, Ys = {}, [], []
    for name in MIRROR["sources"]:
        for kind, into in (("X", Xs), ("y", Ys)):
            path = os.path.join(ci_dir, f"{name}_CI_{kind}.npy")
            files[os.path.basename(path)] = sha(path)
            into.append(np.load(path))   # numpy's default: no pickled object is read
    X, Y = np.concatenate(Xs), np.concatenate(Ys)
    pos, neg = np.flatnonzero(Y[:, 0] == 1), np.flatnonzero(Y[:, 0] == 0)
    keep = np.sort(np.concatenate([pos, np.random.default_rng(MIRROR["keep_seed"]).choice(neg, int(round(len(pos) / MIRROR["ratio"])), replace=False)]))
    Xk = np.asarray(X[keep], dtype=np.float64)
    mu, sd = Xk.mean(0), Xk.std(0)
    flat = sd < MIRROR["no_spread_below"]
    sd[flat] = 1.0
    arrays = {"scaled": ((Xk - mu) / sd).astype(np.float32), "unscaled": Xk.astype(np.float32), "y": np.asarray(Y[keep], dtype=np.float32)}
    rec = {"files": files, "rows": int(len(X)), "inputs": int(X.shape[1]), "water_rows": int(len(pos)), "empty_rows": int(len(neg)),
           "empty_rows_kept": int(len(keep) - len(pos)), "kept_rows": int(len(keep)), "steps_per_epoch": int(-(-len(keep) // MIRROR["batch"])),
           "labels_one_of_two": bool((((Y == 0) | (Y == 1)).all()) and (Y.sum(1) == 1).all()),
           "columns_without_spread": [int(j) for j in np.flatnonzero(flat)],
           "keep_sha256": hashlib.sha256(np.ascontiguousarray(keep, dtype="<i8").tobytes()).hexdigest(),
           "x_scaled_sha256": sha_arrays(arrays["scaled"]), "x_unscaled_sha256": sha_arrays(arrays["unscaled"]), "y_sha256": sha_arrays(arrays["y"])}
    return arrays, rec


def mirror_versions():
    import keras
    import tensorflow as tf
    return {"python": sys.version.split()[0], "tensorflow": tf.__version__, "keras": keras.__version__, "numpy": np.__version__}


def mirror_refuse():
    """this mode writes nothing under another Keras version (the main run can be told to write all the same; this one cannot)"""
    import keras
    if keras.__version__ != WANTED:
        raise SystemExit(f"STOP: this is Keras {keras.__version__}; the networks of --mirror are to be trained under {WANTED}. Nothing is written.")


def mirror_plan(kind):
    """the runs of the plan, in the order they are stored: each arm with each seed, then the pilot, then the arms beside the plan (MIRROR_EXTRA) with each seed.
    kind "short": the arms of MIRROR["short"]["whole"] and the pilot whole, every other run to epoch MIRROR["short"]["epochs"] with the readings up to there"""
    runs = []
    for arm, A in MIRROR["arms"].items():
        to = A["epochs"] if kind == "full" or arm in MIRROR["short"]["whole"] else min(A["epochs"], MIRROR["short"]["epochs"])
        runs += [{"arm": arm, "seed": seed, "loss": A["loss"], "inputs": "scaled", "epochs": to, "low_after": A["low_after"], "marks": [e for e in A["readings"] if e <= to]}
                 for seed in MIRROR["seeds"]]
    P = MIRROR["pilot"]
    runs += [{"arm": "pilot", "seed": P["seed"], "loss": loss, "inputs": inputs, "epochs": P["epochs"], "low_after": None, "marks": list(P["readings"])} for loss, inputs in P["runs"]]
    for arm, A in MIRROR_EXTRA.items():
        to = A["epochs"] if kind == "full" else min(A["epochs"], MIRROR["short"]["epochs"])
        runs += [{"arm": arm, "seed": seed, "loss": A["loss"], "inputs": A["inputs"], "epochs": to, "low_after": A["low_after"], "marks": [e for e in A["readings"] if e <= to]}
                 for seed in MIRROR["seeds"]]
    return runs


def mirror_run(spec, ci_dir, part):
    """one run of the plan, in this process alone: the network built after the seed is set, trained with fit, a reading at each epoch of spec["marks"].
    A reading holds the last layer's weights as float32 values and what follows from them in plain floats; nothing in it is rounded. Written to the file `part`"""
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    import keras
    import tensorflow as tf
    mirror_refuse()
    tf.config.threading.set_intra_op_parallelism_threads(MIRROR["threads"]["intra_op"])
    tf.config.threading.set_inter_op_parallelism_threads(MIRROR["threads"]["inter_op"])
    arrays, data = mirror_data(ci_dir)
    x, y = arrays[spec["inputs"]], arrays["y"]
    keras.utils.set_random_seed(spec["seed"])
    tf.config.experimental.enable_op_determinism()
    model = keras.Sequential([keras.Input((MIRROR["inputs"],)),
                              keras.layers.Dense(MIRROR["hidden"], activation="relu", kernel_initializer="he_normal", bias_initializer="zeros"),
                              keras.layers.Dense(2, activation="softmax")])
    model.compile(optimizer=keras.optimizers.Adam(learning_rate=MIRROR["rate"]), loss=spec["loss"], steps_per_execution=MIRROR["steps_per_execution"])
    tag, marks, readings = f"[{spec['arm']} {spec['seed']} {spec['loss']} {spec['inputs']}]", set(spec["marks"]), []

    def reading(epoch, loss):
        W1, b1, W2, b2 = (np.asarray(w, dtype=np.float32) for w in model.get_weights())
        kernel, bias = W2.astype(np.float64).tolist(), b2.astype(np.float64).tolist()   # each the exact value of its float32
        sums = [k[0] + k[1] for k in kernel]
        active = ((np.einsum("ij,jk->ik", x, W1) + b1) > 0).sum(0)   # float32; a hidden unit's output is above 0 where this is
        r = {"epoch": int(epoch), "steps": int(model.optimizer.iterations.numpy()), "rate": float(keras.backend.get_value(model.optimizer.learning_rate)),
             "kernel": kernel, "bias": bias, "pair_sums": sums, "bias_sum": bias[0] + bias[1], "largest_weight": max(abs(v) for k in kernel for v in k),
             "pair_sums_in_spacings": [abs(s_) / float(np.spacing(np.float32(max(abs(k[0]), abs(k[1]))))) for s_, k in zip(sums, kernel)],
             "loss": None if loss is None else float(loss), "active_rows": [int(v) for v in active], "active_share": [int(v) / len(x) for v in active]}
        readings.append(r)
        print(f"{tag} epoch {r['epoch']}, step {r['steps']}, rate {r['rate']:.3g}: largest pair sum {max(abs(v) for v in sums):.3g}, bias sum {abs(r['bias_sum']):.3g}, "
              f"largest weight {r['largest_weight']:.3g}, loss {'-' if loss is None else format(loss, '.5f')}, active on {[round(v, 3) for v in r['active_share']]}", flush=True)

    class Follow(keras.callbacks.Callback):
        def on_epoch_begin(self, epoch, logs=None):
            if spec["low_after"] is not None and epoch == spec["low_after"]:   # the first epoch after the switch (epochs count from 0 here)
                keras.backend.set_value(model.optimizer.learning_rate, MIRROR["rate_low"])

        def on_epoch_end(self, epoch, logs=None):
            if epoch + 1 in marks:
                reading(epoch + 1, logs["loss"])

    reading(0, None)
    model.fit(x, y, batch_size=MIRROR["batch"], epochs=spec["epochs"], shuffle=True, verbose=0, callbacks=[Follow()])
    if [r["epoch"] for r in readings] != sorted(marks):
        raise SystemExit(f"STOP: {tag} has readings at {[r['epoch'] for r in readings]}, not at {sorted(marks)}")
    W1, b1 = as_lists(model.get_weights()[:2])   # the first layer as the run ends, so that the share of rows a hidden unit is active on can be counted again without Keras
    out = {"versions": mirror_versions(), "data": data,
           "run": {**{k: spec[k] for k in ("arm", "seed", "loss", "inputs", "epochs", "low_after")}, "readings": readings, "first_layer_at_the_end": {"kernel": W1, "bias": b1}}}
    json.dump(out, open(part, "w"))


def mirror_main(a):
    """the mode --mirror: every run of the plan in a process of its own, at most a.mirror_jobs at a time; the record is written when all have ended"""
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    mirror_refuse()
    if not 1 <= a.mirror_jobs <= 3:
        raise SystemExit("STOP: --mirror-jobs is 1, 2 or 3 (at most three runs at a time)")
    _, data = mirror_data(a.ci_dir)
    plan, versions, t0 = mirror_plan(a.mirror), mirror_versions(), time.time()
    print(f"mirror ({a.mirror}): {len(plan)} runs, {a.mirror_jobs} at a time; {data['kept_rows']} rows ({data['water_rows']} water, {data['empty_rows_kept']} empty), "
          f"{data['steps_per_epoch']} steps an epoch, {len(data['columns_without_spread'])} columns without spread", flush=True)
    with tempfile.TemporaryDirectory() as d:
        waiting, going, parts = list(enumerate(plan)), [], {}
        while waiting or going:
            while waiting and len(going) < a.mirror_jobs:
                k, spec = waiting.pop(0)
                part = os.path.join(d, f"{k}.json")
                going.append((k, part, subprocess.Popen([sys.executable, "-I", os.path.abspath(__file__), "--ci-dir", a.ci_dir, "--mirror-run", json.dumps(spec), "--mirror-part", part])))
            time.sleep(0.5)
            for g in list(going):
                code = g[2].poll()
                if code is None:
                    continue
                going.remove(g)
                if code != 0:
                    for o in going:
                        o[2].terminate()
                    raise SystemExit(f"STOP: run {plan[g[0]]} ended with exit code {code}. Nothing is written.")
                parts[g[0]] = json.load(open(g[1]))
                print(f"mirror: {len(parts)} of {len(plan)} runs done [{time.time() - t0:.0f} s]", flush=True)
    for k, p in parts.items():
        if p["versions"] != versions or p["data"] != data:
            raise SystemExit(f"STOP: run {plan[k]} had other versions or other data than this process: {p['versions']}, {p['data']}. Nothing is written.")
    runs = [parts[k]["run"] for k in range(len(plan))]
    J = {"form": 1, "kind": a.mirror, "versions": versions, "wanted": {"keras": WANTED}, "settings": MIRROR, "data": data,
         "pilot": [r for r in runs if r["arm"] == "pilot"], "runs": [r for r in runs if r["arm"] in MIRROR["arms"]],
         "extra": {"settings": MIRROR_EXTRA, "runs": [r for r in runs if r["arm"] in MIRROR_EXTRA]}}   # added after the fourth review: beside the plan, after its parts
    # no wall-clock time is stored: the file is to be the same from one run to the next
    path = a.mirror_out or os.path.join(a.out, MIRROR_FILE)
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    json.dump(J, open(path, "w"), indent=1)
    print(f"wrote {path} [{time.time() - t0:.0f} s]")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="results_cionly/calibration", help="the folder keras2.json is written to")
    ap.add_argument("--ci-dir", default=os.environ.get("CI_DIR", "/home/user/wang-py/dowsernn/test_data"))
    ap.add_argument("--dowsernn", default="", help="the group's training repository (read only); empty: the parent folder of --ci-dir")
    ap.add_argument("--dowserpy", default="", help="the pipeline's folder (read only); empty: the stored model is not read and nothing is searched")
    ap.add_argument("--wheel", default="", help="the wheel of this Keras version as a file; empty: the installed files are not held against a wheel")
    ap.add_argument("--any-version", action="store_true", help=f"write even if the running Keras is not {WANTED}, the version the stored model records")
    ap.add_argument("--mirror", choices=("full", "short"), default="", help=f"the mode of its own: train the fresh networks and write {MIRROR_FILE}; nothing else is run")
    ap.add_argument("--mirror-out", default="", help=f"the file --mirror writes; empty: {MIRROR_FILE} in the folder of --out")
    ap.add_argument("--mirror-jobs", type=int, default=3, help="how many runs of --mirror are trained at a time (1 to 3; each has one thread)")
    ap.add_argument("--mirror-run", default="", help=argparse.SUPPRESS)    # one run of the plan in this process (--mirror starts these)
    ap.add_argument("--mirror-part", default="", help=argparse.SUPPRESS)   # the file that run writes
    a = ap.parse_args()
    if a.mirror_run:
        return mirror_run(json.loads(a.mirror_run), a.ci_dir, a.mirror_part)
    if a.mirror:
        return mirror_main(a)
    a.dowsernn = a.dowsernn or os.path.dirname(os.path.abspath(a.ci_dir))
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    import h5py
    import keras
    import tensorflow as tf
    model_path = os.path.join(a.dowserpy, MODEL_FILE) if a.dowserpy else ""
    recorded = None
    if model_path and os.path.isfile(model_path):
        with h5py.File(model_path, "r") as h:
            recorded = text_of(h.attrs["keras_version"])
    wrong = [v for v in (WANTED, recorded) if v is not None and v != keras.__version__]
    if wrong and not a.any_version:
        raise SystemExit(f"STOP: this is Keras {keras.__version__}; the stored model records {recorded or WANTED}" + (f" and this script is written for {WANTED}" if recorded else "") +
                         ". Nothing is written (--any-version writes all the same, and records the version).")
    tf.config.threading.set_intra_op_parallelism_threads(2)   # as calibration.py's toy
    tf.config.threading.set_inter_op_parallelism_threads(1)
    J = {"versions": {"python": sys.version.split()[0], "tensorflow": tf.__version__, "keras": keras.__version__, "numpy": np.__version__, "h5py": h5py.__version__},
         "backend": keras.backend.backend(), "wanted": {"keras": WANTED, "stored_model_records": recorded, "any_version": bool(a.any_version)}}
    rows = source_lines(os.path.dirname(os.path.abspath(keras.__file__)))
    for r in rows:
        print(f"{r['file']}:{r['line']} in {r['function']}: {r['text']}   ({r['what']})", flush=True)
    J["lines"] = {"rows": rows, "wheel": wheel_record(a.wheel, rows) if a.wheel else None}
    if J["lines"]["wheel"]:
        w = J["lines"]["wheel"]
        print(f"wheel {w['name']}: sha256 {w['sha256']} ({'the digest typed in this script' if w['is_typed'] else 'NOT the digest typed in this script'}); "
              f"{sum(f['as_installed'] for f in w['files'].values())} of {len(w['files'])} files have the sha256 of the installed file", flush=True)
    J["fresh"] = fresh_test()
    J["toy"] = toy()
    J["stored_model"] = stored_model(a.dowserpy)
    sm = J["stored_model"]
    names = sm.get("stand_ins") if sm else None
    J["search"] = None if not names else {"names": names, "dowsernn": search(a.dowsernn, names, None), "dowserpy": search(a.dowserpy, names, model_path)}
    if J["search"]:
        for k in ("dowsernn", "dowserpy"):
            s = J["search"][k]
            print(f"search for {names} in {k}: " + ("the folder was not read" if s is None else f"{s['files']} files, found in {len(s['found_in'])}: {[x['file'] for x in s['found_in']]}"), flush=True)
    J["group_script"] = group_script(a.dowsernn, a.ci_dir)
    J["saved_names"] = saved_names()
    # no wall-clock time is stored: the file is to be the same from one run to the next
    os.makedirs(a.out, exist_ok=True)
    json.dump(J, open(os.path.join(a.out, "keras2.json"), "w"), indent=1)
    print("wrote", os.path.join(a.out, "keras2.json"))


if __name__ == "__main__":
    main()
