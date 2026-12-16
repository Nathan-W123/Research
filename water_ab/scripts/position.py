#!/usr/bin/env python3
"""Second stage for water placement: which candidate point is on the water site?

The reference pipeline (Model B trained on the shellhn set, 4-2 network, 5-seed ensemble, 2.4 A spacing) places a
water at its highest-scoring point, then at the next one at least 2.4 A from those placed. One placed water in five
sits 1-2.4 A from a crystal water and blocks that water's site (mine.py oracle). Training Model B on those points
does not help (mine.py); a separate classifier that only has to tell a site from the points beside it does carry
some signal (mine.py probe).

Here that classifier is built as a second stage. It is gradient boosting, trained on the points a held-out model
scores p >= 0.5, labelled on-site (within 1 A of a crystal water) or not. Model B, its training set and the spacing
are unchanged; only the order in which the p >= 0.5 points are walked changes, from p to q^a x p (q = second stage).

Leak rule (as in mine.py): the scores that select and describe a training point come from a model that was trained
on neither that point's protein nor the test proteins. The second stage for a test fold is trained on that fold's
training proteins only. Complex I structures are left out of its training set unless --ci-train is given.

Choices are made on X-ray folds f0-f1 only, from a fixed grid (`tune`): inputs, negatives, exponent. `run` then
applies the frozen choice once to every partition.

  tune       the grid on X-ray folds f0-f1 -> <out>/chosen.json
  run        the chosen configuration on X-ray folds, Complex I held out and leave-one-out -> <out>/position.json
             (--shuffle: the same with shuffled training labels -> <out>/control.json)
  fuller     Complex I tallied against the waters of all five structures (xstruct.py) -> <out>/fuller.json
  importance fall in held-out AUC when a group of inputs is shuffled (X-ray folds f0-f1) -> <out>/importance.json
  selfcheck  the code path with q = 1 against the reference; field inputs against a brute-force version; leak rule;
             stored second-stage scores re-placed and re-tallied
  report     <out>/position.md and <out>/position_curves.png
"""
import argparse
import itertools
import json
import os
import sys
import time
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mine as M  # noqa: E402
import wctx as W  # noqa: E402
from evaluate import MATCH_R  # noqa: E402
from followup import MIN_SEP, ens_p, greedy, load_part, place, tally  # noqa: E402
from train import CI_IDS, inputs  # noqa: E402

REF, SHELL = M.REF, M.SHELL
RADII = (1.0, 1.5, 2.4)  # neighbourhoods of the field inputs
N_X, N_OWN, N_FIELD = 75, 3, 5 * len(RADII) + 4
FSETS = {"x": ("the 75 inputs of Model B", N_X), "xs": ("+ Model B's own score", N_X + N_OWN),
         "xf": ("+ the score and energy field around the point", N_X + N_OWN + N_FIELD)}
TARGETS = {"beside": "site against the points beside one", "rest": "site against every other point"}
EXPONENTS = (1.0, 2.0)
GRID = [(fs, tg, e) for fs in FSETS for tg in TARGETS for e in EXPONENTS]
TUNE = ("f0", "f1")
HGB = dict(max_iter=300, learning_rate=0.08, random_state=0)  # as the probe in mine.py; not tuned
PARTS = [("xray_cv", TUNE, "X-ray folds f0-f1 (used to choose)"), ("xray_cv", ("f2", "f3", "f4"), "X-ray folds f2-f4"),
         ("xray_cv", None, "X-ray, all five folds"), ("ci_out", None, "Complex I, held out"),
         ("ci_loso", None, "Complex I, leave-one-out")]
FIELD_NAMES = ["p", "margin", "margin_sd"] + [f"{k}_{r}" for r in RADII for k in ("n", "p_mean", "p_max", "n_high", "share_higher")] + \
              ["to_centre_1.5", "E_above_min_1.0", "E_above_min_1.5", "share_lower_E_1.5"]


def ns(a):
    return SimpleNamespace(runs=a.base_runs, cache=a.cache, features=a.features)


# ----------------------------------------------------------------------------- inputs
_P, _F = {}, {}


def protein(a, pid):
    if pid not in _P:
        d = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
        xyz = d["xyz"].astype(np.float64)
        _P[pid] = {"xyz": xyz, "Z": inputs(d["X"], d["phys"], "B").astype(np.float32), "E": d["phys"][:, 0].astype(np.float64),
                   "dw": cKDTree(d["water_xyz"]).query(xyz)[0], "tree": cKDTree(xyz)}
    return _P[pid]


def field(P, m, pool, chunk=15000):
    """Model B's score at the point (probability, mean and spread of the pre-softmax score over seeds), then what
    its scores and the Dowser energy look like around it: all candidate points of the protein within 1.0 / 1.5 /
    2.4 A, the point itself included."""
    p = ens_p(m).astype(np.float64)
    own = np.column_stack([p[pool], m.mean(0, dtype=np.float64)[pool], m.std(0, dtype=np.float64)[pool]])
    xyz, E, out = P["xyz"], P["E"], []
    for s in range(0, len(pool), chunk):
        idx = pool[s:s + chunk]
        nb = P["tree"].query_ball_point(xyz[idx], RADII[-1], workers=-1)
        n = np.fromiter((len(x) for x in nb), np.int64, len(nb))
        j = np.fromiter(itertools.chain.from_iterable(nb), np.int64, int(n.sum()))
        i = np.repeat(np.arange(len(idx)), n)
        off = np.concatenate([[0], np.cumsum(n)[:-1]])
        d = np.linalg.norm(xyz[j] - xyz[idx][i], axis=1)
        pj, pi, Ej, Ei = p[j], p[idx][i], E[j], E[idx][i]
        k, cols = len(idx), []
        for r in RADII:
            w = d <= r
            cnt = np.bincount(i, w, k)
            cols += [cnt, np.bincount(i, w * pj, k) / cnt, np.maximum.reduceat(np.where(w, pj, -1.0), off),
                     np.bincount(i, w & (pj >= 0.5), k), np.bincount(i, w & (pj > pi), k) / cnt]
        w = d <= 1.5
        sw = np.maximum(np.bincount(i, w * pj, k), 1e-12)
        cen = np.column_stack([np.bincount(i, w * pj * xyz[j, c], k) for c in range(3)]) / sw[:, None]
        cols.append(np.linalg.norm(cen - xyz[idx], axis=1))
        for r in (1.0, 1.5):
            cols.append(E[idx] - np.minimum.reduceat(np.where(d <= r, Ej, np.inf), off))
        cols.append(np.bincount(i, w & (Ej < Ei), k) / np.bincount(i, w, k))
        out.append(np.column_stack(cols))
    return np.column_stack([own, np.vstack(out) if out else np.zeros((0, N_FIELD))])


def pool_rows(a, pid, key, m=None):
    """the p >= 0.5 points of a protein under the model `key` = (score tag, split, fold): their inputs and labels
    (1 on a site, 0 beside one, 2 further than 2.4 A from any crystal water, -1 in the 1.0-1.2 A gap)"""
    if (pid, key) not in _F:
        P = protein(a, pid)
        m = M.scores(a, key)[pid] if m is None else m
        assert m.shape[1] == len(P["xyz"])
        pool = np.flatnonzero(ens_p(m) >= 0.5)
        dw = P["dw"][pool]
        lab = np.where(dw <= MATCH_R, 1, np.where(dw < SHELL[0], -1, np.where(dw <= SHELL[1], 0, 2)))
        _F[(pid, key)] = {"pool": pool, "X": np.column_stack([P["Z"][pool], field(P, m, pool)]).astype(np.float32), "lab": lab}
    return _F[(pid, key)]


# ----------------------------------------------------------------------------- the second stage
def train_rows(a, f, fo, ci_train=False):
    """pool points of fold f's training proteins, each under a model that saw neither that protein nor f's test proteins"""
    rows = []
    for pid in f["train"]:
        if pid in CI_IDS and not ci_train:
            continue
        key = M.miner_for(f["split"], f["fold"], pid, fo)
        M.check_leak(f, pid, key)
        assert pid not in f["test"]
        rows.append((pid, key))
    return rows


_MODELS = {}


def fit(a, rows, fset, target, shuffle=False):
    """gradient boosting: on-site points against beside points (target beside) or against every other pool point
    (target rest). With Complex I rows present, the two groups of proteins get the same total weight."""
    from sklearn.ensemble import HistGradientBoostingClassifier
    sig = (tuple(rows), fset, target, shuffle)
    if sig not in _MODELS:
        R = [pool_rows(a, pid, key) for pid, key in rows]
        X = np.vstack([r["X"] for r in R])[:, :FSETS[fset][1]]
        lab = np.concatenate([r["lab"] for r in R])
        ci = np.concatenate([np.full(len(r["lab"]), pid in CI_IDS) for (pid, _), r in zip(rows, R)])
        use = (lab == 1) | (lab == 0) | ((lab == 2) & (target == "rest"))
        y = (lab[use] == 1).astype(int)
        if shuffle:
            y = np.random.default_rng(0).permutation(y)
        w = None
        if ci[use].any() and not ci[use].all():
            w = np.where(ci[use], 0.5 / ci[use].sum(), 0.5 / (~ci[use]).sum()) * use.sum()
        _MODELS[sig] = (HistGradientBoostingClassifier(**HGB).fit(X[use], y, sample_weight=w), [int(y.sum()), int((1 - y).sum())])
    return _MODELS[sig]


def apply(a, c, split, model, fset):
    """q for the test protein's own p >= 0.5 points (scores of the reference model for this split and fold)"""
    r = pool_rows(a, c["pid"], (REF, split, c["fold"]), m=c["m"])
    q = model.predict_proba(r["X"][:, :FSETS[fset][1]])[:, 1] if len(r["pool"]) else np.zeros(0)
    return r["pool"], q, r["lab"]


def placed(c, p, pool, q, expo):
    """the reference's placement rule with the points walked in the order q^a x p"""
    s = np.zeros(len(p))
    s[pool] = q ** expo * p[pool]
    acc = greedy(c["xyz"], pool[np.argsort(-s[pool], kind="stable")], MIN_SEP) if len(pool) else pool
    return (c, acc, s[acc])


def reference(c, p):
    acc = place(c, p, nms=MIN_SEP)
    return (c, acc, p[acc])


def summary(A, R, fs=None, curves=False):
    """the second stage against the reference: every placed water, and with the threshold on q^a x p moved until
    the false count equals the reference's at p >= 0.5"""
    r0, r = W.at(R, 0.5, fs), W.at(A, 0.0, fs)
    cv = W.curve(A, fs)
    t = W.t_at_false(cv, r0["false_per_100"])
    rm = W.at(A, t, fs)
    out = {"n_internal": r0["n_pos"],
           "reference": {"recovered_pct": r0["recovered_pct"], "false_per_100": r0["false_per_100"], "placed": r0["placed"],
                         "beside_pct": beside(R, 0.5, fs), "by_neighbours": W.by_neighbours(R, 0.5, fs)},
           "second": {"recovered_pct": r["recovered_pct"], "false_per_100": r["false_per_100"], "placed": r["placed"],
                      "unmatched": W.paired(A, 0.0, R, fs),
                      "matched": {"t": t, "recovered_pct": rm["recovered_pct"], "false_per_100": rm["false_per_100"], "placed": rm["placed"],
                                  "beside_pct": beside(A, t, fs), "by_neighbours": W.by_neighbours(A, t, fs), **W.paired(A, t, R, fs)}}}
    c0 = W.curve(R, fs)
    half = r0["false_per_100"] / 2  # the same comparison further up the curve, and the false count at equal recovery
    rec_at = lambda v, f: float(v["recovered_pct"][max(np.searchsorted(v["false_per_100"], f, side="right") - 1, 0)])  # noqa: E731
    k = int(np.searchsorted(cv["recovered_pct"], r0["recovered_pct"], side="left"))
    out["at_half_false"] = {"false_per_100": half, "reference": rec_at(c0, half), "second": rec_at(cv, half)}
    out["false_at_reference_recovery"] = float(cv["false_per_100"][k]) if k < len(cv["t"]) else None
    if curves:
        out["curves"] = {k: {"recovered_pct": thin(v["recovered_pct"]), "false_per_100": thin(v["false_per_100"])}
                         for k, v in (("reference", c0), ("second", cv))}
    return out


def thin(x, n=400):
    return [float(v) for v in x[np.unique(np.linspace(0, len(x) - 1, n).astype(int))]]


def beside(A, t, fs=None):
    """% of placed waters 1-2.4 A from a crystal water"""
    n = k = 0
    for c, acc, s in A:
        if fs is not None and c["fold"] not in fs:
            continue
        d = cKDTree(c["water"]).query(c["xyz"][acc[s >= t]])[0]
        n += len(d)
        k += int(((d > MATCH_R) & (d <= MIN_SEP)).sum())
    return 100.0 * k / max(n, 1)


def auc(labs, qs):
    from sklearn.metrics import roc_auc_score
    lab, q = np.concatenate(labs), np.concatenate(qs)
    use = (lab == 0) | (lab == 1)  # site against beside points only
    return float(roc_auc_score(lab[use], q[use]))


def xfolds(a):
    folds = M.outer_folds(a)
    return folds, M.fold_index(folds)


# ----------------------------------------------------------------------------- tune
def cmd_tune(a):
    os.makedirs(a.out, exist_ok=True)
    folds, fo = xfolds(a)
    F = {f["fold"]: f for f in folds if f["split"] == "xray_cv"}
    C = [c for c in load_part(ns(a), REF, a.arch, "xray_cv", TUNE)]
    P = {c["pid"]: ens_p(c["m"]) for c in C}
    R = [reference(c, P[c["pid"]]) for c in C]
    rows, t0 = [], time.time()
    for fset in FSETS:
        for target in TARGETS:
            Q, labs, qs = {}, [], []
            for name in TUNE:
                model, n = fit(a, train_rows(a, F[name], fo), fset, target)
                for c in C:
                    if c["fold"] == name:
                        Q[c["pid"]] = apply(a, c, "xray_cv", model, fset)
                        labs.append(Q[c["pid"]][2])
                        qs.append(Q[c["pid"]][1])
            for expo in EXPONENTS:
                A = [placed(c, P[c["pid"]], Q[c["pid"]][0], Q[c["pid"]][1], expo) for c in C]
                s = summary(A, R)
                rows.append({"inputs": fset, "negatives": target, "exponent": expo, "auc_site_vs_beside": auc(labs, qs),
                             "recovered_pct": s["second"]["recovered_pct"], "false_per_100": s["second"]["false_per_100"],
                             "matched_recovered_pct": s["second"]["matched"]["recovered_pct"], "delta": s["second"]["matched"]["delta"],
                             "delta_ci95": s["second"]["matched"]["delta_ci95"], "beside_pct": s["second"]["matched"]["beside_pct"]})
                print(f"{fset:3s} {target:7s} a={expo:g}  AUC {rows[-1]['auc_site_vs_beside']:.3f}  {rows[-1]['recovered_pct']:.1f}; {rows[-1]['false_per_100']:.0f}"
                      f"  matched {rows[-1]['delta']:+.2f} ({rows[-1]['delta_ci95'][0]:+.1f}, {rows[-1]['delta_ci95'][1]:+.1f})  [{time.time() - t0:.0f} s]", flush=True)
    best = max(rows, key=lambda r: r["delta"])
    ref = summary(R, R)["reference"]
    res = {"rule": "largest gain in recovery at the reference's false count on X-ray folds f0-f1", "folds": list(TUNE), "reference": ref,
           "grid": rows, "chosen": {k: best[k] for k in ("inputs", "negatives", "exponent")}, "written": time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime())}
    json.dump(res, open(os.path.join(a.out, "chosen.json"), "w"), indent=1)
    print("chosen:", res["chosen"])


# ----------------------------------------------------------------------------- run
def run_split(a, split, cfg, folds, fo, ci_train=False, shuffle=False, store=None):
    A, R, labs, qs, n_train, saved = [], [], {}, {}, {}, {}
    F = {f["fold"]: f for f in folds if f["split"] == split}
    for c in load_part(ns(a), REF, a.arch, split):
        f = F[c["fold"]]
        assert c["pid"] in f["test"]
        model, n = fit(a, train_rows(a, f, fo, ci_train), cfg["inputs"], cfg["negatives"], shuffle)
        n_train[c["fold"]] = n
        p = ens_p(c["m"])
        pool, q, lab = apply(a, c, split, model, cfg["inputs"])
        A.append(placed(c, p, pool, q, cfg["exponent"]))
        R.append(reference(c, p))
        labs.setdefault(c["fold"], []).append(lab)
        qs.setdefault(c["fold"], []).append(q)
        saved[c["pid"]] = (pool, q)
    if store:
        os.makedirs(os.path.dirname(store), exist_ok=True)
        pids = sorted(saved)
        np.savez_compressed(store, pid=np.array(pids), n=np.array([len(saved[p][0]) for p in pids]),
                            pool=np.concatenate([saved[p][0] for p in pids]), q=np.concatenate([saved[p][1] for p in pids]).astype(np.float32))
    return A, R, {k: auc(labs[k], qs[k]) for k in labs}, n_train


def cmd_run(a):
    os.makedirs(a.out, exist_ok=True)
    cfg = json.load(open(os.path.join(a.out, "chosen.json")))["chosen"]
    folds, fo = xfolds(a)
    res = {"chosen": cfg, "shuffled_labels": bool(a.shuffle), "parts": {}, "auc_site_vs_beside": {}, "train_points": {}}
    name = "control" if a.shuffle else "position"
    for split in ("xray_cv", "ci_out", "ci_loso"):
        A, R, au, n = run_split(a, split, cfg, folds, fo, shuffle=a.shuffle, store=os.path.join(a.store, f"{name}_{split}.npz"))
        res["auc_site_vs_beside"][split], res["train_points"][split] = au, n
        for sp, fs, label in PARTS:
            if sp == split:
                res["parts"][label] = summary(A, R, fs, curves=not a.shuffle)
                s = res["parts"][label]
                print(f"{label}: reference {s['reference']['recovered_pct']:.1f}; {s['reference']['false_per_100']:.0f} · second stage "
                      f"{s['second']['recovered_pct']:.1f}; {s['second']['false_per_100']:.0f} · matched {s['second']['matched']['delta']:+.2f} "
                      f"({s['second']['matched']['delta_ci95'][0]:+.1f}, {s['second']['matched']['delta_ci95'][1]:+.1f})", flush=True)
    if not a.shuffle:  # secondary: the other four Complex I structures join the second stage's training set
        A, R, au, n = run_split(a, "ci_loso", cfg, folds, fo, ci_train=True, store=os.path.join(a.store, "position_ci_loso_citrain.npz"))
        res["auc_site_vs_beside"]["ci_loso_citrain"], res["train_points"]["ci_loso_citrain"] = au, n
        res["parts"]["Complex I, leave-one-out, second stage also trained on the other four structures"] = summary(A, R, None, curves=True)
    json.dump(res, open(os.path.join(a.out, f"{name}.json"), "w"), indent=1)
    print("wrote", os.path.join(a.out, f"{name}.json"))


def stored(a, name):
    """second-stage scores written by `run`: protein -> (indices of its p >= 0.5 points, q)"""
    d = np.load(os.path.join(a.store, f"{name}.npz"))
    off, pl, qq = np.concatenate([[0], np.cumsum(d["n"])]), d["pool"], d["q"].astype(np.float64)
    return {str(pid): (pl[off[i]:off[i + 1]], qq[off[i]:off[i + 1]]) for i, pid in enumerate(d["pid"])}


# ----------------------------------------------------------------------------- Complex I against the fuller reference
def cmd_fuller(a):
    """Complex I only. The reference placement (p >= 0.5) and the second stage (at the threshold that matches the
    reference's false count on the deposited waters) tallied against the waters of all five structures
    (xstruct.py: waters of the other four carried over where the structure has none within 2.4 A)."""
    import xstruct as XS
    res = json.load(open(os.path.join(a.out, "position.json")))
    cfg = res["chosen"]
    X = XS.Complexes(a.ci_dir)
    extra, out = {}, {}
    for split, label in (("ci_out", "Complex I, held out"), ("ci_loso", "Complex I, leave-one-out")):
        t, S = res["parts"][label]["second"]["matched"]["t"], stored(a, f"position_{split}")
        rows = {"reference": {}, "second": {}}
        for c in load_part(ns(a), REF, a.arch, split):
            pid = c["pid"]
            if pid not in extra:
                extra[pid] = XS.added_waters(X, pid, {"xyz": c["xyz"], "water": c["water"], "pos": c["pos"]}, XS.SOURCES[pid])
            add, internal = extra[pid]
            ref_all, ref_int = np.vstack([c["water"], add]), np.vstack([c["pos"], add[internal]])
            p = ens_p(c["m"])
            _, acc, sc = placed(c, p, *S[pid], cfg["exponent"])
            for k, xa in (("reference", c["xyz"][reference(c, p)[1]]), ("second", c["xyz"][acc[sc >= t]])):
                rows[k][pid] = XS.tally_ref(xa, ref_all, ref_int)
                rows[k][pid]["missing_internal"] = int(internal.sum())  # waters this model lacks and another structure has
                rows[k][pid]["missing_recovered"] = int((cKDTree(xa).query(add[internal])[0] <= MATCH_R).sum()) if internal.any() else 0
        out[label] = {}
        for k, v in rows.items():
            tot = {x: sum(r[x] for r in v.values()) for x in ("placed", "false", "rec", "n_int", "missing_internal", "missing_recovered")}
            out[label][k] = {**tot, "recovered_pct": 100 * tot["rec"] / tot["n_int"], "false_per_100": 100 * tot["false"] / tot["n_int"],
                             "missing_recovered_pct": 100 * tot["missing_recovered"] / max(tot["missing_internal"], 1),
                             "by_structure": {pid: {"recovered_pct": 100 * r["rec"] / r["n_int"], "false_per_100": 100 * r["false"] / r["n_int"]} for pid, r in v.items()}}
        r0, r1 = out[label]["reference"], out[label]["second"]
        print(f"{label}, waters of all five structures as the reference ({r0['n_int']:,} internal): reference {r0['recovered_pct']:.1f}; {r0['false_per_100']:.0f} · "
              f"second stage {r1['recovered_pct']:.1f}; {r1['false_per_100']:.0f} · waters missing from the model that are found: "
              f"{r0['missing_recovered_pct']:.1f}% -> {r1['missing_recovered_pct']:.1f}% of {r0['missing_internal']:,}", flush=True)
    json.dump(out, open(os.path.join(a.out, "fuller.json"), "w"), indent=1)


# ----------------------------------------------------------------------------- which inputs matter
GROUPS = [("the 70 atom descriptors", range(0, 70)), ("the 5 physics inputs", range(70, 75)), ("Model B's own score", range(75, 78)),
          ("scores within 1.0 A", range(78, 83)), ("scores within 1.5 A", range(83, 88)), ("scores within 2.4 A", range(88, 93)),
          ("distance to the score-weighted centre", range(93, 94)), ("Dowser energy around the point", range(94, 97))]


def cmd_importance(a):
    """What the second stage uses: fall in held-out AUC (site against beside points, X-ray folds f0-f1, the folds
    already used to choose) when one group of inputs is shuffled among the test points."""
    from sklearn.metrics import roc_auc_score
    cfg = json.load(open(os.path.join(a.out, "chosen.json")))["chosen"]
    folds, fo = xfolds(a)
    F = {f["fold"]: f for f in folds if f["split"] == "xray_cv"}
    rng = np.random.default_rng(0)
    y, Q = [], {g: [] for g, _ in [("none", None)] + GROUPS}
    for name in TUNE:
        model, _ = fit(a, train_rows(a, F[name], fo), cfg["inputs"], cfg["negatives"])
        R = [pool_rows(a, c["pid"], (REF, "xray_cv", name), m=c["m"]) for c in load_part(ns(a), REF, a.arch, "xray_cv", (name,))]
        X, lab = np.vstack([r["X"] for r in R])[:, :FSETS[cfg["inputs"]][1]], np.concatenate([r["lab"] for r in R])
        X, lab = X[(lab == 0) | (lab == 1)], lab[(lab == 0) | (lab == 1)]
        y.append(lab)
        Q["none"].append(model.predict_proba(X)[:, 1])
        for g, cols in GROUPS:
            cols = [c for c in cols if c < X.shape[1]]
            if not cols:
                continue
            reps = []
            for _ in range(5):
                Xp = X.copy()
                Xp[:, cols] = X[rng.permutation(len(X))][:, cols]
                reps.append(model.predict_proba(Xp)[:, 1])
            Q[g].append(reps)
    y = np.concatenate(y)
    base = float(roc_auc_score(y, np.concatenate(Q["none"])))
    out = {"auc": base, "n_points": int(len(y)), "fall_in_auc": {}}
    for g, _ in GROUPS:
        if Q[g]:
            out["fall_in_auc"][g] = float(np.mean([base - roc_auc_score(y, np.concatenate([q[k] for q in Q[g]])) for k in range(5)]))
    json.dump(out, open(os.path.join(a.out, "importance.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


# ----------------------------------------------------------------------------- self-check
def cmd_selfcheck(a):
    folds, fo = xfolds(a)
    cfg = json.load(open(os.path.join(a.out, "chosen.json")))["chosen"]
    res = json.load(open(os.path.join(a.out, "position.json")))
    rng = np.random.default_rng(0)
    # 1. the new code path with q = 1 against the reference pipeline's own routine
    same = n = 0
    tl = {}
    for split in ("xray_cv", "ci_out", "ci_loso"):
        A, R = [], []
        for c in load_part(ns(a), REF, a.arch, split):
            p = ens_p(c["m"])
            pool = np.flatnonzero(p >= 0.5)
            A.append(placed(c, p, pool, np.ones(len(pool)), 1.0))
            R.append(reference(c, p))
            same += int(set(A[-1][1]) == set(R[-1][1]))
            n += 1
        x, y = W.at(A, 0.0), W.at(R, 0.5)
        tl[split] = (x["recovered_pct"], x["false_per_100"], y["recovered_pct"], y["false_per_100"])
        assert abs(x["rec"] - y["rec"]) <= 2 and abs(x["false"] - y["false"]) <= 2, (split, x, y)
    print(f"q = 1 through the new code: identical placed sets in {same} of {n} proteins; recovered %; false per 100 (new code · reference routine):",
          " | ".join(f"{k} {v[0]:.2f}; {v[1]:.2f} · {v[2]:.2f}; {v[3]:.2f}" for k, v in tl.items()))
    # 2. field inputs against a brute-force version, on a sample
    worst = 0.0
    xr = [f for f in folds if f["split"] == "xray_cv"]
    sample = [(pid, (REF, "xray_cv", f["fold"])) for f in xr for pid in f["test"][:1]] + [(CI_IDS[0], (REF, "ci_out", "all"))]
    for pid, key in sample:
        P = protein(a, pid)
        m = M.scores(a, key)[pid]
        p = ens_p(m).astype(np.float64)
        pool = np.flatnonzero(p >= 0.5)
        pick = rng.choice(pool, min(40, len(pool)), replace=False)
        F = field(P, m, pick)
        for row, i in zip(F, pick):
            d = np.linalg.norm(P["xyz"] - P["xyz"][i], axis=1)
            b = [p[i], m[:, i].mean(dtype=np.float64), m[:, i].std(dtype=np.float64)]
            for r in RADII:
                w = d <= r
                b += [w.sum(), p[w].mean(), p[w].max(), (p[w] >= 0.5).sum(), (p[w] > p[i]).mean()]
            w = d <= 1.5
            b.append(np.linalg.norm((p[w, None] * P["xyz"][w]).sum(0) / p[w].sum() - P["xyz"][i]))
            b += [P["E"][i] - P["E"][d <= 1.0].min(), P["E"][i] - P["E"][w].min(), (P["E"][w] < P["E"][i]).mean()]
            worst = max(worst, float(np.abs(np.array(b) - row).max()))
    assert worst < 1e-6, worst
    print(f"field inputs: {len(sample)} proteins x 40 points recomputed by brute force, largest difference {worst:.1e}")
    # 3. leak rule for every second-stage model
    n_pair = 0
    for f in folds:
        for ci in (False, True) if f["split"] == "ci_loso" else (False,):
            for pid, key in train_rows(a, f, fo, ci):
                tr = set(M.miner_train(*key))
                assert pid not in f["test"] and pid not in tr and not tr & set(f["test"])
                n_pair += 1
    print(f"leak rule: {n_pair} (test fold, training protein) pairs; no scoring model was trained on the protein it scores or on the fold's test proteins,"
          " and no training protein is a test protein")
    # 4. stored second-stage scores, placed and tallied again without the functions used by `run`
    for split, labels in (("xray_cv", [("X-ray, all five folds", None)]), ("ci_out", [("Complex I, held out", None)]), ("ci_loso", [("Complex I, leave-one-out", None)])):
        S = stored(a, f"position_{split}")
        rec = fal = pos = 0
        t = res["parts"][labels[0][0]]["second"]["matched"]["t"]
        for c in load_part(ns(a), REF, a.arch, split):
            p = ens_p(c["m"])
            pool, q = S[c["pid"]]
            s = q ** cfg["exponent"] * p[pool]
            keep = []
            for k in np.argsort(-s, kind="stable"):  # plain greedy, one point at a time
                if s[k] < t:
                    break
                x = c["xyz"][pool[k]]
                if not keep or np.linalg.norm(c["xyz"][keep] - x, axis=1).min() > MIN_SEP:
                    keep.append(pool[k])
            x = tally(c, np.array(keep, int))
            rec, fal, pos = rec + x["rec"], fal + x["false"], pos + x["n_pos"]
        m = res["parts"][labels[0][0]]["second"]["matched"]
        print(f"{labels[0][0]}: re-placed from stored scores {100 * rec / pos:.2f}; {100 * fal / pos:.2f} · position.json {m['recovered_pct']:.2f}; {m['false_per_100']:.2f}")
        assert abs(100 * rec / pos - m["recovered_pct"]) < 0.15 and abs(100 * fal / pos - m["false_per_100"]) < 0.5
    print("selfcheck PASS")


# ----------------------------------------------------------------------------- report
def outranks(a, split, cfg, fs=None):
    """Internal crystal waters that have a p >= 0.5 point on the site (within 1 A) and one beside it (1.2-2.4 A
    from it, and not on another water's site): how often the best on-site point outranks the best beside point,
    under p and under q^a x p. Read from the stored second-stage scores."""
    S = stored(a, f"position_{split}")
    n = k0 = k1 = kr = 0
    rng = np.random.default_rng(0)
    for c in load_part(ns(a), REF, a.arch, split):
        pool, q = S[c["pid"]]
        if (fs is not None and c["fold"] not in fs) or not len(pool) or not len(c["pos"]):
            continue
        p = ens_p(c["m"]).astype(np.float64)[pool]
        s, u = q ** cfg["exponent"] * p, rng.random(len(pool))  # u: a random order, as the chance level
        x = c["xyz"][pool]
        dw = cKDTree(c["water"]).query(x)[0]
        for w, near in zip(c["pos"], cKDTree(x).query_ball_point(c["pos"], SHELL[1])):
            near = np.array(near, int)
            d = np.linalg.norm(x[near] - w, axis=1) if len(near) else np.zeros(0)
            on, be = near[d <= MATCH_R], near[(d >= SHELL[0]) & (dw[near] >= SHELL[0])]
            if len(on) and len(be):
                n, k0, k1, kr = n + 1, k0 + int(p[on].max() > p[be].max()), k1 + int(s[on].max() > s[be].max()), kr + int(u[on].max() > u[be].max())
    return {"waters": n, "site_first_pct_p": 100.0 * k0 / max(n, 1), "site_first_pct_second": 100.0 * k1 / max(n, 1),
            "site_first_pct_random": 100.0 * kr / max(n, 1)}


def f1(x):
    return f"{x:+.1f}".replace("-", "−")


def cmd_report(a):
    ch = json.load(open(os.path.join(a.out, "chosen.json")))
    res = json.load(open(os.path.join(a.out, "position.json")))
    ctl = json.load(open(os.path.join(a.out, "control.json"))) if os.path.exists(os.path.join(a.out, "control.json")) else None
    cfg = res["chosen"]
    L = ["### Second stage: which point is on the site?", "",
         f"Chosen on X-ray folds f0–f1: inputs = {FSETS[cfg['inputs']][0]}; negatives = {TARGETS[cfg['negatives']]}; order = q^{cfg['exponent']:g} × p.", "",
         "Recovered %; false per 100 at p ≥ 0.5, then recovery with the threshold moved to the reference's false count and the difference (paired by protein, 95% interval from resampling proteins).", "",
         "| Test set | Internal waters | Reference | Second stage, all placed | At the reference's false count | Difference | Shuffled labels |", "|---|---|---|---|---|---|---|"]
    for label, s in res["parts"].items():
        m = s["second"]["matched"]
        c = ctl["parts"].get(label) if ctl else None
        cs = f"{f1(c['second']['matched']['delta'])} ({f1(c['second']['matched']['delta_ci95'][0])} to {f1(c['second']['matched']['delta_ci95'][1])})" if c else "–"
        L.append(f"| {label} | {s['n_internal']:,} | {s['reference']['recovered_pct']:.1f}; {s['reference']['false_per_100']:.0f} | "
                 f"{s['second']['recovered_pct']:.1f}; {s['second']['false_per_100']:.0f} | {m['recovered_pct']:.1f}; {m['false_per_100']:.0f} | "
                 f"{f1(m['delta'])} ({f1(m['delta_ci95'][0])} to {f1(m['delta_ci95'][1])}) | {cs} |")
    L += ["", "Where the change is (at the reference's false count):", "",
          "| Test set | Placed waters beside a crystal water, % (reference → second stage) | Recovery by water neighbours 0 / 1 / 2+, reference | … second stage | Proteins up / down |", "|---|---|---|---|---|"]
    for label, s in res["parts"].items():
        m = s["second"]["matched"]
        L.append(f"| {label} | {s['reference']['beside_pct']:.1f} → {m['beside_pct']:.1f} | " + " / ".join(f"{x:.1f}" for x in s["reference"]["by_neighbours"]) +
                 " | " + " / ".join(f"{x:.1f}" for x in m["by_neighbours"]) + f" | {m['proteins_up_down'][0]} / {m['proteins_up_down'][1]} |")
    L += ["", "Further up the curve:", "", "| Test set | Recovery at half the reference's false count, reference → second stage | False per 100 at which the second stage reaches the reference's recovery (reference) |", "|---|---|---|"]
    for label, s in res["parts"].items():
        h, fr = s["at_half_false"], s["false_at_reference_recovery"]
        L.append(f"| {label} | {h['reference']:.1f} → {h['second']:.1f} (at {h['false_per_100']:.0f}) | " + (f"{fr:.0f}" if fr is not None else "not reached") + f" ({s['reference']['false_per_100']:.0f}) |")
    mech = {label: outranks(a, sp, cfg, fs) for sp, fs, label in PARTS}
    json.dump(mech, open(os.path.join(a.out, "mechanism.json"), "w"), indent=1)
    L += ["", "Does the site now come first? Internal crystal waters with a p ≥ 0.5 point on the site and another beside it: how often the best on-site point is ranked above the best beside point.", "",
          "| Test set | Waters with both | Site first, random order (chance) | Site first, order p | Site first, order q × p |", "|---|---|---|---|---|"]
    for label, m in mech.items():
        L.append(f"| {label} | {m['waters']:,} | {m['site_first_pct_random']:.1f}% | {m['site_first_pct_p']:.1f}% | {m['site_first_pct_second']:.1f}% |")
    L += ["", "Complex I by structure (difference in recovery at the reference's false count, points):", "", "| Test set | " + " | ".join(CI_IDS) + " |", "|---|" + "---|" * len(CI_IDS)]
    for label, s in res["parts"].items():
        d = s["second"]["matched"].get("delta_by_protein")
        if d:
            L.append(f"| {label} | " + " | ".join(f1(d[p]) for p in CI_IDS) + " |")
    L += ["", "Held-out AUC of the second stage, site against beside points (chance 0.5): " +
          "; ".join(f"{k} {min(v.values()):.2f}–{max(v.values()):.2f}" for k, v in res["auc_site_vs_beside"].items()) + ".", "",
          "The grid on X-ray folds f0–f1 (every row is one configuration; the choice is the largest difference):", "",
          "| Inputs | Negatives | Exponent | AUC, site vs beside | All placed | Difference at the reference's false count |", "|---|---|---|---|---|---|"]
    for r in ch["grid"]:
        star = " **(chosen)**" if all(r[k] == cfg[k] for k in cfg) else ""
        L.append(f"| {FSETS[r['inputs']][0]} | {TARGETS[r['negatives']]} | {r['exponent']:g} | {r['auc_site_vs_beside']:.3f} | {r['recovered_pct']:.1f}; {r['false_per_100']:.0f} | "
                 f"{f1(r['delta'])} ({f1(r['delta_ci95'][0])} to {f1(r['delta_ci95'][1])}){star} |")
    if os.path.exists(os.path.join(a.out, "fuller.json")):
        fu = json.load(open(os.path.join(a.out, "fuller.json")))
        L += ["", "Complex I against the waters of all five structures (xstruct.py); second stage at the threshold matched on the deposited waters:", "",
              "| Test set | Internal reference waters | Reference | Second stage | Waters missing from the model that are found, reference → second stage |", "|---|---|---|---|---|"]
        for label, v in fu.items():
            r0, r1 = v["reference"], v["second"]
            L.append(f"| {label} | {r0['n_int']:,} | {r0['recovered_pct']:.1f}; {r0['false_per_100']:.0f} | {r1['recovered_pct']:.1f}; {r1['false_per_100']:.0f} | "
                     f"{r0['missing_recovered_pct']:.1f}% → {r1['missing_recovered_pct']:.1f}% of {r0['missing_internal']:,} |")
    if os.path.exists(os.path.join(a.out, "importance.json")):
        im = json.load(open(os.path.join(a.out, "importance.json")))
        L += ["", f"What the second stage uses: fall in held-out AUC (site against beside, X-ray folds f0–f1, AUC {im['auc']:.3f}) when one group of inputs is shuffled:", "",
              "| Inputs shuffled | Fall in AUC |", "|---|---|"] + [f"| {g} | {v:.3f} |" for g, v in sorted(im["fall_in_auc"].items(), key=lambda kv: -kv[1])]
    open(os.path.join(a.out, "position.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    show = [("X-ray folds f2-f4", "X-ray folds f2–f4"), ("Complex I, held out", "Complex I, held out"), ("Complex I, leave-one-out", "Complex I, leave-one-out")]
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.8))
    for ax, (key, title) in zip(axs, show):
        s = res["parts"][key]
        for k, col, lab in (("reference", "#191919", "reference (order p)"), ("second", "#2a78d6", "second stage (order q × p)")):
            ax.plot(s["curves"][k]["false_per_100"], s["curves"][k]["recovered_pct"], color=col, lw=1.8, label=lab)
        ax.plot([s["reference"]["false_per_100"]], [s["reference"]["recovered_pct"]], "o", color="#191919", ms=5)
        ax.axvline(s["reference"]["false_per_100"], color="#bbbbbb", lw=0.8, zorder=0)
        ax.set_xlim(0, 1.15 * s["reference"]["false_per_100"])
        lo = min(s["reference"]["recovered_pct"], s["second"]["matched"]["recovered_pct"])
        ax.set_ylim(lo - 35, min(100, lo + 15))
        ax.set_title(title, fontsize=10, loc="left")
        ax.set_xlabel("false waters per 100 internal crystal waters")
        ax.spines[["top", "right"]].set_visible(False)
    axs[0].set_ylabel("internal crystal waters recovered, %")
    axs[0].legend(frameon=False, fontsize=9, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "position_curves.png"), dpi=160)
    print("wrote", os.path.join(a.out, "position.md"), "and position_curves.png")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["tune", "run", "fuller", "importance", "selfcheck", "report"])
    ap.add_argument("--ci-dir", default="../../wang-py/dowsernn/test_data", help="fuller: folder with the 5 Complex I PDB files")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--ref-runs", default="data/runs_shellhn")
    ap.add_argument("--base-runs", default="data/runs")
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--arch", default="h4")
    ap.add_argument("--store", default="data/position", help="second-stage scores of every test protein (for re-checking)")
    ap.add_argument("--shuffle", action="store_true", help="run: control with shuffled training labels")
    ap.add_argument("--out", default="results_position")
    a = ap.parse_args()
    {"tune": cmd_tune, "run": cmd_run, "fuller": cmd_fuller, "importance": cmd_importance, "selfcheck": cmd_selfcheck, "report": cmd_report}[a.cmd](a)
