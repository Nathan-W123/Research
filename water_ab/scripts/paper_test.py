#!/usr/bin/env python3
"""The manuscript's own test, rebuilt: yes/no accuracy on points made the manuscript's way.

The DNN manuscript reports about 93 % accuracy on a test set of points (SI, "Training DNN"). Its points are not
the points of this repository, so the two numbers cannot be set side by side. This script makes the points the
manuscript's way for the five Complex I structures and trains and tests both networks on them.

  "protein" below = every atom of the model that is not a water (protein, lipids, cofactors, ions).
  Yes     every deposited water at least 2.3 A from the protein (all waters, not only buried ones)
  No-A    for each Yes water: the point 2.1 A from its closest protein atom, on the line to the water
  No-B    cavity grid points of the group's own CavitOmix files (DowserNN test_data/) that have no water among
          their 10 nearest atoms (the rule of DowserNN pdb_input_processing.py), by distance to the closest
          protein atom: <= 3.5 A 100 % of the number of Yes points, 3.5 - 4.5 A 10 %, > 4.5 A 5 %
  so No : Yes = 2.15, and Yes points weigh 2.15 in the loss, as in the manuscript.

Splits:
  same     random 20 % of the points of a structure are the test set, the network is trained on the other 80 %
           (the default of DowserNN train_model.py)
  held     one whole structure is the test set, the network is trained on the other four

Inputs: A = the 70 descriptor inputs (the manuscript's network), B = A + the 5 physics inputs, Ae / Apdab = A + Dowser
energy only / the four others, A8 = A with 8 hidden nodes (the manuscript: 4 to 8), W = the 70 inputs with the other deposited waters among the neighbours of
Yes and No-A points, Wy = the same for Yes points only. The manuscript says environment water is "used only for computing descriptors of Yes-case water", and
DowserNN's code builds its Yes points with water neighbours and drops cavity points that have one, so Wy is the closest reading of the manuscript. With Wy a
water among the neighbours gives the answer away: no No point has one.

  build      the points and their inputs -> <work>/<ID>_points.npz
  run        train and test -> <work>/runs.json
  stored     the stored Complex-I-only networks of this repository (trained on its own points), tested on the
             held-out structure's points without any retraining -> <work>/stored.json
  boost      a stronger classifier (gradient boosting, the settings of the second stage, not tuned) on the same
             points and splits: does a result depend on the 4-node network? -> <work>/boost.json
  report     -> <out>/paper_test.json, paper_test.md
  selfcheck  the point rules, the splits, and broken copies that must fail
"""
import argparse
import json
import os
import sys
import zlib
from multiprocessing import get_context

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
from train import ARCHS, CI_IDS, PHYS, SEEDS, build, inputs  # noqa: E402

CAV = {"8OM1": "8OM1_cavs.pdb", "7O71": "7O71_cavities.pdb", "7R44": "7R44_cavities.pdb", "7ZMB": "7ZMB_cavities_sparse.pdb", "6YJ4": "6YJ4_cavities.pdb"}
CLASH = 2.3   # a Yes water is at least this far from the protein
D_A = 2.1     # No-A: distance from the closest protein atom
BANDS = [(0.0, 3.5, 1.00), (3.5, 4.5, 0.10), (4.5, np.inf, 0.05)]  # No-B: distance to the closest protein atom, share of the number of Yes points
W_YES = 2.15  # weight of a Yes point in the loss
KINDS = ["Yes", "No-A", "No-B <= 3.5 A", "No-B 3.5 - 4.5 A", "No-B > 4.5 A"]
INPUTS = {"A": "70 inputs (the manuscript's network)", "A8": "70 inputs, 8 hidden nodes instead of 4", "Apdab": "70 + the four physics inputs that are not Dowser energy", "Ae": "70 + Dowser energy",
          "B": "75 inputs (70 + 5 physics inputs)", "W": "70 inputs, other deposited waters among the neighbours", "Wy": "70 inputs, other deposited waters among the neighbours of Yes points only"}
TEST_SHARE = 0.2
BOOST = {"A": "70 inputs", "B": "75 inputs (70 + 5 physics inputs)", "Wy": "70 inputs, other deposited waters among the neighbours of Yes points only",
         "P": "the 5 physics inputs alone", "E": "Dowser energy alone (one number)"}


def make_points(s, cav, rng):
    """Yes, No-A and No-B points of one structure. Returns xyz, kind, and for Yes / No-A points the index of their water among all waters (-1 for No-B)"""
    env = ~s["is_water"]
    env_xyz, wat = s["xyz"][env], s["xyz"][s["water_O"]]
    tree = cKDTree(env_xyz)
    d, i = tree.query(wat)
    ok = np.flatnonzero(d >= CLASH)
    yes = wat[ok]
    a = env_xyz[i[ok]]
    no_a = a + D_A * (yes - a) / d[ok, None]
    both = cKDTree(np.vstack([env_xyz, wat]))
    free = ~(both.query(cav, k=C.N_NEIGHBOURS)[1] >= len(env_xyz)).any(1)  # no water among the 10 nearest atoms
    dc = tree.query(cav)[0]
    pts, kind, own = [yes, no_a], [np.zeros(len(yes), int), np.ones(len(yes), int)], [ok, ok]
    for k, (lo, hi, share) in enumerate(BANDS):
        pool = np.flatnonzero(free & (dc > lo) & (dc <= hi))
        n = int(round(share * len(yes)))
        if len(pool) < n:
            raise ValueError(f"only {len(pool)} cavity points at {lo}-{hi} A, {n} are needed")
        pick = np.sort(rng.choice(pool, n, replace=False))
        pts.append(cav[pick])
        kind.append(np.full(n, 2 + k))
        own.append(np.full(n, -1))
    return np.vstack(pts), np.concatenate(kind), np.concatenate(own)


def z_with_waters(points, own, env_xyz, env_enc, wat, wat_enc):
    """the 70-number descriptor with the deposited waters among the neighbours; a point's own water (Yes: itself, No-A: the water it was made from) is left out"""
    n = C.N_NEIGHBOURS
    xyz, enc = np.vstack([env_xyz, wat]), np.vstack([env_enc, np.repeat(wat_enc[None], len(wat), 0)])
    idx = cKDTree(xyz).query(points, k=n + 1)[1]
    mine = np.where(own >= 0, own + len(env_xyz), -1)
    keep = np.argsort(idx == mine[:, None], axis=1, kind="stable")[:, :n]  # the own water, if among the 11, goes last and is dropped
    idx = np.take_along_axis(idx, np.sort(keep, axis=1), axis=1)
    rel = (xyz[idx] - points[:, None, :]) / np.sqrt(10.0)
    z = np.zeros((len(points), n, 3))
    z[:, :, 0] = np.einsum("wij,wij->wi", rel, rel)
    z[:, 1:, 1] = np.einsum("wij,wij->wi", rel[:, 1:], rel[:, :-1])
    z[:, 2:, 2] = np.einsum("wij,wij->wi", rel[:, 2:], rel[:, :-2])
    return np.concatenate([enc[idx], z], axis=2).reshape(len(points), 7 * n).astype(np.float32)


def read_cav(path):
    return np.array([[float(ln[30:38]), float(ln[38:46]), float(ln[46:54])] for ln in open(path) if ln.startswith("HETATM")])


def cmd_build(a):
    import build_features as BF
    atom_types, res_types = C.load_vocab(os.path.join(os.path.dirname(os.path.abspath(__file__)), "vocab.json"))
    os.makedirs(a.work, exist_ok=True)
    for pid in CI_IDS:
        s = C.read_structure(os.path.join(a.ci_dir, f"{pid}.pdb"))
        env = ~s["is_water"]
        env_xyz, wat = s["xyz"][env], s["xyz"][s["water_O"]]
        tree = cKDTree(env_xyz)
        xyz, kind, own = make_points(s, read_cav(os.path.join(a.ci_dir, CAV[pid])), np.random.default_rng(zlib.crc32((pid + "paper").encode())))
        clean, pqr = os.path.join(a.features, "tmp", f"{pid}_clean.pdb"), os.path.join(a.features, "tmp", f"{pid}.pqr")
        if not os.path.exists(clean):
            os.makedirs(os.path.dirname(clean), exist_ok=True)
            C.write_clean_pdb(s, clean)
        X, phys = BF.features(xyz, s, tree, env_xyz, atom_types, res_types, clean, pqr, a, n_jobs=4)
        enc, _ = C.encode_env(s, atom_types, res_types)
        aw, rw = float(atom_types["O"]), float(res_types["HOH"])
        Xw = z_with_waters(xyz, own, env_xyz, enc, wat, np.array([np.cos(aw), np.sin(aw), np.sin(rw), np.cos(rw)]))
        np.savez_compressed(os.path.join(a.work, f"{pid}_points.npz"), xyz=xyz.astype(np.float32), kind=kind.astype(np.int8), own=own.astype(np.int32), X=X, phys=phys, Xw=Xw)
        print(pid, {KINDS[k]: int((kind == k).sum()) for k in range(len(KINDS))}, "no : yes", round(float((kind > 0).sum() / (kind == 0).sum()), 3), flush=True)


def load(work):
    D = {p: np.load(os.path.join(work, f"{p}_points.npz")) for p in CI_IDS}
    return {"pid": np.concatenate([[p] * len(D[p]["kind"]) for p in CI_IDS]), "kind": np.concatenate([D[p]["kind"] for p in CI_IDS]),
            "X": np.concatenate([D[p]["X"] for p in CI_IDS]), "phys": np.concatenate([D[p]["phys"] for p in CI_IDS]), "Xw": np.concatenate([D[p]["Xw"] for p in CI_IDS])}


def z_inputs(D, which):
    if which == "Wy":  # waters among the neighbours of Yes points only (the manuscript: environment water is "used only for computing descriptors of Yes-case water")
        return np.where((D["kind"] == 0)[:, None], D["Xw"], D["X"])
    if which in ("P", "E"):  # no descriptor at all: the five physics inputs, or the Dowser energy alone
        return D["phys"] if which == "P" else D["phys"][:, [PHYS.index("e")]]
    return D["Xw"] if which == "W" else inputs(D["X"], D["phys"], "A" if which == "A8" else which)


def split(D, mode, fold, seed):
    """boolean masks train, validation (10 % of the training points, for early stopping), test"""
    rng = np.random.default_rng([seed, zlib.crc32(f"{mode}{fold}".encode())])
    n = len(D["pid"])
    if mode == "same":
        here = np.flatnonzero(D["pid"] == fold)
        te = np.zeros(n, bool)
        te[rng.choice(here, int(round(TEST_SHARE * len(here))), replace=False)] = True
        rest = np.flatnonzero((D["pid"] == fold) & ~te)
    else:
        te = D["pid"] == fold
        rest = np.flatnonzero(~te)
    va = np.zeros(n, bool)
    va[rng.choice(rest, int(round(0.1 * len(rest))), replace=False)] = True
    tr = np.zeros(n, bool)
    tr[rest] = True
    tr &= ~va
    return tr, va, te


def check_split(D, mode, fold, tr, va, te):
    """problems of a split (empty list: none)"""
    bad = []
    if (tr & te).any() or (va & te).any() or (tr & va).any():
        bad.append("a point is in two of training, validation and test")
    if mode == "held" and (set(D["pid"][tr | va]) & set(D["pid"][te]) or set(D["pid"][te]) != {fold}):
        bad.append("the held-out structure is in training or validation")
    if mode == "same" and set(D["pid"][tr | va | te]) != {fold}:
        bad.append("points of another structure")
    return bad


def run_job(job):
    mode, fold, which, seed, a = job
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    import keras
    import tensorflow as tf
    tf.config.threading.set_intra_op_parallelism_threads(1)
    tf.config.threading.set_inter_op_parallelism_threads(1)
    keras.utils.set_random_seed(seed)
    D = load(a.work)
    Z, y = z_inputs(D, which), (D["kind"] == 0)
    tr, va, te = split(D, mode, fold, seed)
    assert not check_split(D, mode, fold, tr, va, te)
    mu, sd = Z[tr].mean(0), Z[tr].std(0)
    sd[sd < 1e-8] = 1.0
    f = lambda m: ((Z[m] - mu) / sd).astype(np.float32)  # noqa: E731
    onehot = lambda m: np.stack([y[m], ~y[m]], 1).astype(np.float32)  # noqa: E731
    w = lambda m: np.where(y[m], W_YES, 1.0).astype(np.float32)  # noqa: E731
    model = build(Z.shape[1], [8] if which == "A8" else ARCHS["h4"])  # the manuscript: 4 to 8 hidden nodes
    es = keras.callbacks.EarlyStopping(monitor="val_loss", patience=15, restore_best_weights=True)
    h = model.fit(f(tr), onehot(tr), sample_weight=w(tr), validation_data=(f(va), onehot(va), w(va)), epochs=150, batch_size=32, shuffle=True, callbacks=[es], verbose=0)
    out = {"mode": mode, "fold": fold, "inputs": which, "seed": seed, "epochs": len(h.history["loss"]), "n_train": int(tr.sum()), "n_test": int(te.sum())}
    for name, m in (("test", te), ("train", tr)):
        pred = model.predict(f(m), batch_size=4096, verbose=0)[:, 0] >= 0.5
        out[name] = {"right": [int((pred[D["kind"][m] == k] == (k == 0)).sum()) for k in range(len(KINDS))], "n": [int((D["kind"][m] == k).sum()) for k in range(len(KINDS))]}
    return out


def cmd_run(a):
    path = os.path.join(a.work, "runs.json")
    done = json.load(open(path)) if os.path.exists(path) else []
    have = {(r["mode"], r["fold"], r["inputs"], r["seed"]) for r in done}
    jobs = [(m, f, w, s, a) for m in a.modes for f in CI_IDS for w in a.inputs for s in SEEDS if (m, f, w, s) not in have]
    print(len(jobs), "runs to do,", len(done), "stored", flush=True)
    with get_context("spawn").Pool(a.procs) as pool:
        for k, r in enumerate(pool.imap_unordered(run_job, jobs)):
            done.append(r)
            if k % 20 == 19 or k == len(jobs) - 1:
                json.dump(done, open(path, "w"))
                print(k + 1, "of", len(jobs), flush=True)


def near_atom(a):
    """for every point (in the order of load()): is it closer than 2.3 A to an atom of the model that is not a water?
    True for no Yes point by construction; cavity points can be, where the cavity file was made without lipids and cofactors"""
    near, het = [], []
    for p in CI_IDS:
        s = C.read_structure(os.path.join(a.ci_dir, f"{p}.pdb"))
        xyz = np.load(os.path.join(a.work, f"{p}_points.npz"))["xyz"].astype(np.float64)
        d, i = cKDTree(s["xyz"][~s["is_water"]]).query(xyz)
        near.append(d < CLASH - 2e-3)
        het.append(np.array([ln.startswith("HETATM") for ln in s["lines"]])[~s["is_water"]][i])  # the nearest atom is a lipid, cofactor or ion
    return np.concatenate(near), np.concatenate(het)


def boost_fit(Z, y, tr, te, seed):
    """gradient boosting with the settings of the second stage (position.HGB), Yes points weighing 2.15. Returns the Yes / No call of the test points"""
    from sklearn.ensemble import HistGradientBoostingClassifier
    from position import HGB
    m = HistGradientBoostingClassifier(random_state=seed, **HGB).fit(Z[tr], y[tr], sample_weight=np.where(y[tr], W_YES, 1.0))
    return m.predict(Z[te]).astype(bool)


def cmd_boost(a):
    D = load(a.work)
    y, near = D["kind"] == 0, near_atom(a)[0]
    count = lambda pred, kind: {"right": [int((pred[kind == k] == (k == 0)).sum()) for k in range(len(KINDS))], "n": [int((kind == k).sum()) for k in range(len(KINDS))]}  # noqa: E731
    res = []
    for which in BOOST:
        Z = z_inputs(D, which)
        for mode in ("same", "held"):
            for fold in CI_IDS:
                for seed in SEEDS:
                    tr, va, te = split(D, mode, fold, seed)
                    assert not check_split(D, mode, fold, tr, va, te)
                    pred = boost_fit(Z, y, tr | va, te, seed)  # boosting needs no validation set of ours: it trains on the network's training and validation points
                    clear = ~(near[te] & (D["kind"][te] >= 2))  # only No-B points are left out: No-A points are 2.1 A from an atom by their rule
                    res.append({"mode": mode, "fold": fold, "inputs": which, "seed": seed, "n_test": int(te.sum()), "test": count(pred, D["kind"][te]), "test_clear": count(pred[clear], D["kind"][te][clear])})
            print(which, mode, f"{100 * sum(sum(r['test']['right']) for r in res[-25:]) / sum(r['n_test'] for r in res[-25:]):.1f}%", flush=True)
        json.dump({"runs": res}, open(os.path.join(a.work, "boost.json"), "w"))


def cmd_stored(a):
    """the stored Complex-I-only networks (trained on this repository's points) on the held-out structure's paper-style points, no retraining"""
    import ci_only as CO
    from followup import margin, sig
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    res = []
    for runs, which in a.stored:
        for pid in CI_IDS:
            d = np.load(os.path.join(a.work, f"{pid}_points.npz"))
            Z = inputs(d["X"], d["phys"], which)
            for seed in SEEDS:
                m, W = CO.model(runs, "ci_only", pid, which, "h4", seed)
                assert pid not in set(m["train_pids"])
                pred = sig(margin(Z, m["mu"], m["sd"], W)) >= 0.5
                res.append({"runs": runs, "inputs": which, "fold": pid, "seed": seed, "right": [int((pred[d["kind"] == k] == (k == 0)).sum()) for k in range(len(KINDS))],
                            "n": [int((d["kind"] == k).sum()) for k in range(len(KINDS))]})
        print(runs, which, "done", flush=True)
    json.dump(res, open(os.path.join(a.work, "stored.json"), "w"))


def acc(rows, key="test"):
    """per seed, pooled over the folds: accuracy on all points, on Yes points, on No points, by kind, and on Yes and No-B points only (without the No-A points).
    Returns mean and standard deviation over the seeds"""
    out = []
    for seed in sorted({r["seed"] for r in rows}):
        R = [r[key] if key in r else r for r in rows if r["seed"] == seed]
        right, n = np.sum([r["right"] for r in R], 0), np.sum([r["n"] for r in R], 0)
        with np.errstate(invalid="ignore"):  # a kind can have no point in a small test set; its own column is then not a number, the pooled columns are
            out.append([right.sum() / n.sum(), right[0] / n[0], right[1:].sum() / n[1:].sum()] + list(right / n) + [(right[0] + right[2:].sum()) / (n[0] + n[2:].sum())])
    out = 100 * np.array(out)
    return out.mean(0), out.std(0, ddof=1) if len(out) > 1 else np.zeros(out.shape[1])


def cmd_report(a):
    runs = json.load(open(os.path.join(a.work, "runs.json")))
    D = load(a.work)
    n = [int((D["kind"] == k).sum()) for k in range(len(KINDS))]
    res = {"kinds": KINDS, "points": {p: [int(((D["pid"] == p) & (D["kind"] == k)).sum()) for k in range(len(KINDS))] for p in CI_IDS}, "always_no": 100 * sum(n[1:]) / sum(n),
           "manuscript": {"test": 93.0, "train": 94.0, "yes": 92.0, "no": 95.0}, "tables": {},
           "no_a_share": 100 * n[1] / sum(n), "always_no_yes_nob": 100 * sum(n[2:]) / (n[0] + sum(n[2:]))}
    names = ["all", "yes", "no"] + KINDS + ["yes_nob"]
    by = lambda rows: dict({p: float(acc([r for r in rows if r["fold"] == p])[0][0]) for p in CI_IDS},  # noqa: E731
                           mean=float(np.mean([acc([r for r in rows if r["fold"] == p])[0][0] for p in CI_IDS])))
    for mode in ("same", "held"):
        T = {}
        for which, label in INPUTS.items():
            rows = [r for r in runs if r["mode"] == mode and r["inputs"] == which]
            if rows:
                assert len(rows) == len(CI_IDS) * len(SEEDS), (mode, which, len(rows))
                m, s = acc(rows)
                mt, _ = acc(rows, "train")
                T[label] = {"mean": dict(zip(names, m.tolist())), "sd": dict(zip(names, s.tolist())), "train_all": float(mt[0]), "by_structure": by(rows)}
        res["tables"][mode] = T
    sp = os.path.join(a.work, "stored.json")
    if os.path.exists(sp):
        S, T = json.load(open(sp)), {}
        for runs_dir, which in sorted({(r["runs"], r["inputs"]) for r in S}):
            rows = [r for r in S if r["runs"] == runs_dir and r["inputs"] == which]
            m, s = acc(rows)
            T[f"{INPUTS[which]}, {a.stored_names.get(os.path.basename(runs_dir), os.path.basename(runs_dir))}"] = {
                "mean": dict(zip(names, m.tolist())), "sd": dict(zip(names, s.tolist())), "by_structure": by(rows)}
        res["tables"]["stored"] = T
    bp = os.path.join(a.work, "boost.json")
    if os.path.exists(bp):
        B = json.load(open(bp))
        near, het = near_atom(a)
        nb = D["kind"] >= 2
        res["near_atom"] = {"no_b": int(nb.sum()), "near": int((near & nb).sum()), "near_nearest_is_het": int((near & nb & het).sum())}
        res["boost"] = {}
        for mode in ("same", "held"):
            T = {}
            for which, label in BOOST.items():
                rows = [r for r in B["runs"] if r["mode"] == mode and r["inputs"] == which]
                assert len(rows) == len(CI_IDS) * len(SEEDS), (mode, which, len(rows))
                m, s = acc(rows)
                T[label] = {"mean": dict(zip(names, m.tolist())), "sd": dict(zip(names, s.tolist())), "clear_all": float(acc(rows, "test_clear")[0][0]), "by_structure": by(rows)}
            res["boost"][mode] = T
    os.makedirs(a.out, exist_ok=True)
    json.dump(res, open(os.path.join(a.out, "paper_test.json"), "w"), indent=1)
    for name in ("runs.json", "stored.json", "boost.json"):  # the counts of every single run, so the tables can be recomputed without training
        if os.path.exists(os.path.join(a.work, name)):
            json.dump(json.load(open(os.path.join(a.work, name))), open(os.path.join(a.out, name), "w"))
    head = "| network | all points | without the No-A points | Yes points | No points | No-A | No-B ≤ 3.5 Å | No-B 3.5–4.5 Å | No-B > 4.5 Å |\n|---|---|---|---|---|---|---|---|---|"
    line = lambda lab, r: (f"| {lab} | {r['mean']['all']:.1f}% ± {r['sd']['all']:.1f} | {r['mean']['yes_nob']:.1f}% ± {r['sd']['yes_nob']:.1f} | {r['mean']['yes']:.1f}% | {r['mean']['no']:.1f}% | "  # noqa: E731
                           + " | ".join(f"{r['mean'][k]:.1f}%" for k in KINDS[1:]) + " |")
    title = {"same": "Test set: a random 20 % of the points of a structure; trained on the other 80 % (the manuscript's kind of test)",
             "held": "Test set: one whole structure; trained on the other four", "stored": "This repository's stored networks, trained on its own points, tested on the held-out structure's points without retraining"}
    L = ["# The manuscript's test, rebuilt", "",
         f"Yes / no accuracy on points made the manuscript's way (SI, Training DNN): {n[0]:,} Yes points (deposited waters at least {CLASH} Å from the protein), {n[1]:,} No-A points "
         f"({D_A} Å from the water's closest protein atom) and {sum(n[2:]):,} No-B points (the group's CavitOmix cavity points without a water among their 10 nearest atoms), five structures together. "
         f"\"Protein\" here means every atom of the model that is not a water (protein, lipids, cofactors). "
         f"Yes points weigh {W_YES} in the loss. Calling every point No gives {res['always_no']:.1f}%. The manuscript reports about 93% on its test set (94% on its training set; Yes 92%, No 95%). "
         "Each number is the mean over five seeds, pooled over the five structures; ± is the standard deviation over the seeds.", "",
         f"The No-A points are {res['no_a_share']:.1f}% of all points and nearly always right (they sit 2.1 Å from an atom), so they lift every accuracy. "
         f"The column \"without the No-A points\" is the accuracy on Yes and No-B points only; calling every point No gives {res['always_no_yes_nob']:.1f}% there.", ""]
    for mode, T in res["tables"].items():
        L += [f"## {title[mode]}", "", head] + [line(lab, r) for lab, r in T.items()] + [""]
    if "boost" in res:
        na = res["near_atom"]
        L += ["## A stronger classifier on the same points: gradient boosting", "",
              "Does a result depend on the 4-node network? The same points, splits, seeds and Yes weight, with gradient boosting (the settings of the second stage, not tuned) in place of the network. "
              f"The last column leaves out the {na['near']:,} of {na['no_b']:,} No-B points ({100 * na['near'] / na['no_b']:.1f}%) that are closer than {CLASH} Å to an atom of the model: "
              f"cavity points that no water could occupy. For {100 * na['near_nearest_is_het'] / na['near']:.0f}% of them the nearest atom is a lipid, cofactor or ion.", ""]
        for mode, T in res["boost"].items():
            L += [f"**{'Same structure, random 20 %' if mode == 'same' else 'Held-out structure'}**", "", "| inputs | all points | without the No-A points | Yes points | No points | all points, without the No-B points closer than 2.3 Å to an atom |", "|---|---|---|---|---|---|"]
            L += [f"| {lab} | {r['mean']['all']:.1f}% ± {r['sd']['all']:.1f} | {r['mean']['yes_nob']:.1f}% | {r['mean']['yes']:.1f}% | {r['mean']['no']:.1f}% | {r['clear_all']:.1f}% |" for lab, r in T.items()] + [""]
    L += ["## By structure (all points)", "", "| test | network | " + " | ".join(CI_IDS) + " | mean of the five |", "|---|---|" + "---|" * (len(CI_IDS) + 1)]
    name = {"same": "same structure", "held": "held-out structure", "stored": "held-out, stored networks"}
    for mode, T in res["tables"].items():
        L += [f"| {name[mode]} | {lab} | " + " | ".join(f"{r['by_structure'][p]:.1f}%" for p in CI_IDS) + f" | {r['by_structure']['mean']:.1f}% |" for lab, r in T.items()]
    for mode, T in res.get("boost", {}).items():
        L += [f"| {name[mode]}, gradient boosting | {lab} | " + " | ".join(f"{r['by_structure'][p]:.1f}%" for p in CI_IDS) + f" | {r['by_structure']['mean']:.1f}% |" for lab, r in T.items()]
    open(os.path.join(a.out, "paper_test.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def cmd_selfcheck(a):
    ok = True

    def say(name, good, detail=""):
        nonlocal ok
        ok &= bool(good)
        print(("PASS  " if good else "FAIL  ") + name + (f": {detail}" if detail else ""), flush=True)

    def point_problems(pid, d):
        s = C.read_structure(os.path.join(a.ci_dir, f"{pid}.pdb"))
        env_xyz, wat = s["xyz"][~s["is_water"]], s["xyz"][s["water_O"]]
        tree, xyz, kind, own = cKDTree(env_xyz), d["xyz"].astype(np.float64), d["kind"], d["own"]
        dp = tree.query(xyz)[0]
        bad, y = [], kind == 0
        if not (np.abs(xyz[y] - wat[own[y]]).max() < 2e-3 and (dp[y] >= CLASH - 2e-3).all() and len(np.unique(own[y])) == y.sum() and y.sum() == (tree.query(wat)[0] >= CLASH).sum()):
            bad.append("Yes points are not exactly the waters at least 2.3 A from the protein")
        na = kind == 1
        w, i = wat[own[na]], tree.query(wat[own[na]])[1]
        u = (w - env_xyz[i]) / np.linalg.norm(w - env_xyz[i], axis=1)[:, None]
        if not (na.sum() == y.sum() and np.abs(xyz[na] - (env_xyz[i] + D_A * u)).max() < 2e-3):
            bad.append("No-A points are not 2.1 A from the closest protein atom of their water, on the line to it")
        both = cKDTree(np.vstack([env_xyz, wat]))
        nb = kind >= 2
        if (both.query(xyz[nb], k=C.N_NEIGHBOURS)[1] >= len(env_xyz)).any():
            bad.append("a No-B point has a water among its 10 nearest atoms")
        for k, (lo, hi, share) in enumerate(BANDS):
            m = kind == 2 + k
            if m.sum() != int(round(share * y.sum())) or (dp[m] <= lo - 2e-3).any() or (dp[m] > hi + 2e-3).any():
                bad.append(f"No-B band {lo}-{hi} A: wrong number or distance")
        cav = read_cav(os.path.join(a.ci_dir, CAV[pid]))
        if (cKDTree(cav).query(xyz[nb])[0] > 2e-3).any():
            bad.append("a No-B point is not a cavity point of the group's file")
        return bad

    D = {p: dict(np.load(os.path.join(a.work, f"{p}_points.npz"))) for p in CI_IDS}
    for p in CI_IDS:
        bad = point_problems(p, D[p])
        say(f"{p}: Yes, No-A and No-B points follow the manuscript's rules ({len(D[p]['kind']):,} points)", not bad, "; ".join(bad))
    # broken copies
    p = "7R44"
    d = {k: v.copy() for k, v in D[p].items()}
    i = np.flatnonzero(d["kind"] == 1)[:25]
    d["xyz"][i] += 0.3
    say("broken copy caught: 25 No-A points moved by 0.5 A", bool(point_problems(p, d)))
    d = {k: v.copy() for k, v in D[p].items()}
    j = np.flatnonzero(d["kind"] == 2)[:10]
    d["xyz"][j] = d["xyz"][np.flatnonzero(d["kind"] == 0)[:10]] + 0.9
    say("broken copy caught: ten No-B points put beside waters", bool(point_problems(p, d)))
    # inputs: the stored descriptor and physics inputs belong to the stored coordinates
    atom_types, res_types = C.load_vocab(os.path.join(os.path.dirname(os.path.abspath(__file__)), "vocab.json"))
    s = C.read_structure(os.path.join(a.ci_dir, f"{p}.pdb"))
    enc, env_xyz = C.encode_env(s, atom_types, res_types)
    X = C.z_descriptors(D[p]["xyz"].astype(np.float64), env_xyz, enc)
    off = lambda X_: float((np.abs(X - X_).max(1) > 1e-2).mean())  # noqa: E731  coordinates are stored in single precision: two near-equidistant neighbours can swap places
    say(f"{p}: the stored 70 inputs are the descriptor of the stored coordinates", off(D[p]["X"]) < 0.005, f"{100 * off(D[p]['X']):.2f}% of the points differ (neighbour order after rounding)")
    say("broken copy caught: inputs shuffled against the coordinates", off(D[p]["X"][np.random.default_rng(0).permutation(len(X))]) > 0.9)
    y = D[p]["kind"] == 0
    same = (np.abs(D[p]["Xw"] - D[p]["X"]).max(1) < 1e-6)
    say(f"{p}: with waters among the neighbours, No-B points keep their inputs and some Yes points change", same[D[p]["kind"] >= 2].all() and (~same[y]).mean() > 0.2,
        f"{100 * (~same[y]).mean():.0f}% of Yes and {100 * (~same[D[p]['kind'] == 1]).mean():.0f}% of No-A points have a water among their 10 nearest atoms")
    # splits
    L = load(a.work)
    bad = [b for mode in ("same", "held") for f in CI_IDS for seed in SEEDS for b in check_split(L, mode, f, *split(L, mode, f, seed))]
    say("splits: training, validation and test never share a point; a held-out structure is in neither training nor validation", not bad, "; ".join(bad[:2]))
    tr, va, te = split(L, "held", "8OM1", SEEDS[0])
    tr2 = tr.copy()
    tr2[np.flatnonzero(te)[:5]] = True
    say("broken copy caught: five test points put into training", bool(check_split(L, "held", "8OM1", tr2, va, te)))
    tr, va, te = split(L, "same", "6YJ4", SEEDS[0])
    share = te.sum() / (L["pid"] == "6YJ4").sum()
    say("same-structure split: 20 % of the structure's points are the test set", abs(share - TEST_SHARE) < 0.01, f"{100 * share:.1f}%")
    rp = os.path.join(a.work, "runs.json")
    if os.path.exists(rp):
        R = json.load(open(rp))
        good = all(r["n_test"] == int(split(L, r["mode"], r["fold"], r["seed"])[2].sum()) and sum(r["test"]["n"]) == r["n_test"] for r in R)
        say(f"{len(R)} stored runs: test-set sizes are those of the splits", good)
        res = json.load(open(os.path.join(a.out, "paper_test.json")))
        for mode in ("same", "held"):
            for which, label in INPUTS.items():
                rows = [r for r in R if r["mode"] == mode and r["inputs"] == which]
                if rows and label in res["tables"][mode]:
                    mine = np.mean([sum(sum(r["test"]["right"]) for r in rows if r["seed"] == s) / sum(sum(r["test"]["n"]) for r in rows if r["seed"] == s) for s in SEEDS])
                    if abs(100 * mine - res["tables"][mode][label]["mean"]["all"]) > 1e-6:
                        say(f"report: {mode} / {which}", False, f"{100 * mine:.3f} against {res['tables'][mode][label]['mean']['all']:.3f}")
        say("report: every accuracy of the tables recomputed from the stored runs", ok)
        bp = os.path.join(a.work, "boost.json")
        if os.path.exists(bp) and "boost" in res:
            B = json.load(open(bp))["runs"]
            off = []
            for mode in ("same", "held"):
                for which, label in BOOST.items():
                    rows = [r for r in B if r["mode"] == mode and r["inputs"] == which]
                    mine = np.mean([sum(sum(r["test"]["right"]) for r in rows if r["seed"] == s) / sum(sum(r["test"]["n"]) for r in rows if r["seed"] == s) for s in SEEDS])
                    clear = np.mean([sum(sum(r["test_clear"]["right"]) for r in rows if r["seed"] == s) / sum(sum(r["test_clear"]["n"]) for r in rows if r["seed"] == s) for s in SEEDS])
                    if abs(100 * mine - res["boost"][mode][label]["mean"]["all"]) > 1e-6 or abs(100 * clear - res["boost"][mode][label]["clear_all"]) > 1e-6 or len(rows) != len(CI_IDS) * len(SEEDS):
                        off.append(f"{mode} / {which}")
            say(f"report: every gradient-boosting accuracy recomputed from the {len(B)} stored fits", not off, "; ".join(off))
            good = all(r["n_test"] == int(split(L, r["mode"], r["fold"], r["seed"])[2].sum()) and sum(r["test"]["n"]) == r["n_test"] and r["test_clear"]["n"][:2] == r["test"]["n"][:2]
                       and sum(r["test_clear"]["n"]) <= r["n_test"] for r in B)
            say("gradient boosting: test-set sizes are those of the splits; leaving out No-B points near an atom removes no Yes or No-A point", good)
            fold, seed, y = "7ZMB", SEEDS[0], L["kind"] == 0
            tr, va, te = split(L, "held", fold, seed)
            Z = z_inputs(L, "B")
            real = 100 * float((boost_fit(Z, y, tr | va, te, seed) == y[te]).mean())
            stored = next(r for r in B if r["mode"] == "held" and r["fold"] == fold and r["inputs"] == "B" and r["seed"] == seed)
            say(f"gradient boosting fitted again ({fold} held out, 75 inputs): the stored counts", abs(real - 100 * sum(stored["test"]["right"]) / stored["n_test"]) < 1e-9, f"{real:.2f}%")
            ysh = y.copy()
            ysh[tr | va] = np.random.default_rng(0).permutation(y[tr | va])
            shuf = 100 * float((boost_fit(Z, ysh, tr | va, te, seed) == y[te]).mean())
            say("control: gradient boosting trained on shuffled labels is no better than calling every point No", shuf < res["always_no"] + 2, f"{shuf:.1f}% against {real:.1f}% with the real labels (every point No: {res['always_no']:.1f}%)")
    print("SELF-CHECK", "PASSED" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["build", "run", "stored", "boost", "report", "selfcheck"])
    ap.add_argument("--work", default="data/paper_test")
    ap.add_argument("--out", default="results_cionly/paper_test")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--ci-dir", default="/home/user/wang-py/dowsernn/test_data")
    ap.add_argument("--dowser-dir", default=os.environ.get("DOWSER_DIR"))
    ap.add_argument("--modes", nargs="*", default=["same", "held"])
    ap.add_argument("--inputs", nargs="*", default=list(INPUTS))
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--stored", nargs="*", default=["data/runs_cionly_v0:A", "data/runs_cionly_v0:B", "data/runs_cionly_v2:A", "data/runs_cionly_v2:B"])
    a = ap.parse_args()
    a.stored = [tuple(x.split(":")) for x in a.stored]
    a.stored_names = {"runs_cionly_v0": "labels as deposited", "runs_cionly_v2": "final labels"}
    {"build": cmd_build, "run": cmd_run, "stored": cmd_stored, "boost": cmd_boost, "report": cmd_report, "selfcheck": cmd_selfcheck}[a.cmd](a)
