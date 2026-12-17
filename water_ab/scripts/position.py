#!/usr/bin/env python3
"""Second stage for water placement: which candidate point is on the water site?

This script is the X-ray-trained second stage of the earlier pipeline (EARLIER.md). The Complex-I-only second stage
is ci_only.py stage2, which uses this script's inputs (protein, field) and its settings (HGB). "mine.py" below is the
mined-negatives experiment, no longer in the branch; the functions this script took from it now live here.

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
  extra      ablations, refits with other seeds, position against ranking, waters gained and lost, other match
             radii, permuted-q control -> <out>/extra.json
  ensemble   q averaged over five refits of the second stage, stored for the water list (waterlist2.py); the
             averaged order beside the single fits -> <out>/ensemble.json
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
from evaluate import MATCH_R  # noqa: E402
from followup import MIN_SEP, ens_p, greedy, load_part, place, tally, total  # noqa: E402
from train import CI_IDS, inputs  # noqa: E402

REF = "shellhn"  # the reference pipeline's training set and score tag
SHELL = (1.2, 2.4)  # near-miss range, as in build_hardneg.py
MINER_RUNS = {"s1x": "data/runs_s1x", "s1xci": "data/runs_s1x", "s2x": "data/runs_s2x", REF: "data/runs_shellhn"}  # models behind each score tag
OUTER = ("xray_cv", "ci_out", "ci_loso")


# ----------------------------------------------------------------------------- held-out scores and the leak rule
# (these functions and the curve helpers below came with the mined-negatives and neighbour-water scripts, which are
# no longer in the branch; the X-ray-only fold models s1x / s2x they read were trained by those scripts)
def outer_folds(a):
    return [f for f in json.load(open(os.path.join(a.ref_runs, "folds.json"))) if f["split"] in OUTER]


def fold_index(folds):
    return {p: int(f["fold"][1:]) for f in folds if f["split"] == "xray_cv" for p in f["test"]}


def miner_for(split, fold, pid, fo):
    """(score tag, split, fold) of the model whose held-out scores are mined for `pid` in the training set of (split, fold)"""
    if split == "xray_cv":
        if pid in CI_IDS:
            return ("s1xci", "xray_only", fold)
        j, k = sorted((fo[pid], int(fold[1:])))
        return ("s2x", "xray_pair", f"f{j}{k}")
    return (REF, "ci_out", "all") if pid in CI_IDS else ("s1x", "xray_only", f"f{fo[pid]}")


_FOLDS, _SCORES = {}, {}


def miner_train(tag, split, fold):
    """the proteins the miner was trained on (from the folds file written beside its models)"""
    if tag not in _FOLDS:
        _FOLDS[tag] = {(f["split"], f["fold"]): f["train"] for f in json.load(open(os.path.join(MINER_RUNS[tag], "folds.json")))}
    return _FOLDS[tag][(split, fold)]


def check_leak(f, pid, key):
    tr = set(miner_train(*key))
    assert pid not in tr, f"{key} was trained on {pid}"
    assert not tr & set(f["test"]), f"{key} was trained on test proteins of {f['split']}/{f['fold']}"


def scores(a, key):
    """held-out scores of one miner: protein -> (5 seeds, candidate points)"""
    if key not in _SCORES:
        tag, split, fold = key
        d = np.load(os.path.join(a.cache, f"{tag}_{a.arch}_{split}_{fold}.npz"))
        off, m = np.concatenate([[0], np.cumsum(d["n"])]), d["m"]  # read once: every d["m"] decompresses the whole array again
        _SCORES[key] = {str(p): m[:, off[i]:off[i + 1]] for i, p in enumerate(d["pid"])}
    return _SCORES[key]


# ----------------------------------------------------------------------------- curves of a placed list (c, accepted points, scores)
def at(A, t, folds=None):
    return total([tally(c, acc[s >= t]) for c, acc, s in A if folds is None or c["fold"] in folds])


def curve(A, folds=None):
    """recovery and false waters per 100 crystal waters at every threshold"""
    sc, fl, rs, n_pos = [], [], [], 0
    for c, acc, s in A:
        if folds is not None and c["fold"] not in folds:
            continue
        n_pos += len(c["pos"])
        if len(acc) == 0:
            continue
        xa = c["xyz"][acc]
        sc.append(s)
        fl.append(cKDTree(c["water"]).query(xa)[0] > MATCH_R)
        if len(c["pos"]):
            d, i = cKDTree(xa).query(c["pos"])
            rs.append(s[i[d <= MATCH_R]])
    sc, fl, rs = np.concatenate(sc), np.concatenate(fl), np.sort(np.concatenate(rs))
    o = np.argsort(-sc, kind="stable")
    t = sc[o]
    return {"t": t, "recovered_pct": 100 * (len(rs) - np.searchsorted(rs, t, side="left")) / n_pos,
            "false_per_100": 100 * np.cumsum(fl[o]) / n_pos}


def t_at_false(cv, false_per_100):
    """threshold at which the pipeline has placed this many false waters (lowest threshold if it never does)"""
    k = np.searchsorted(cv["false_per_100"], false_per_100, side="right") - 1
    return float(cv["t"][max(k, 0)])


def by_neighbours(A, t, folds=None):
    """% of internal crystal waters recovered within 1 A, by number of other crystal waters within 3.5 A (0, 1, 2+)"""
    hit, grp = [], []
    for c, acc, s in A:
        if len(c["pos"]) == 0 or (folds is not None and c["fold"] not in folds):
            continue
        acc = acc[s >= t]
        d = cKDTree(c["xyz"][acc]).query(c["pos"])[0] if len(acc) else np.full(len(c["pos"]), np.inf)
        nb = np.array([len(x) - 1 for x in cKDTree(c["water"]).query_ball_point(c["pos"], 3.5)])
        hit.append(d <= MATCH_R)
        grp.append(np.minimum(nb, 2))
    hit, grp = np.concatenate(hit), np.concatenate(grp)
    return [100 * float(hit[grp == k].mean()) for k in range(3)]


def paired(A, t, R, folds=None, n_boot=2000):
    """recovery minus the reference's (R, at p >= 0.5), protein by protein: the difference in points, a 95% interval
    from resampling proteins, and how many proteins gain / lose a water"""
    rows = [(c["pid"], tally(c, acc[s >= t]), tally(cr, ar[sr >= 0.5]))
            for (c, acc, s), (cr, ar, sr) in zip(A, R) if folds is None or c["fold"] in folds]
    assert all(c["pid"] == cr["pid"] for (c, _, _), (cr, _, _) in zip(A, R))
    d = np.array([x["rec"] - y["rec"] for _, x, y in rows], float)
    n = np.array([x["n_pos"] for _, x, _ in rows], float)
    rng = np.random.default_rng(0)
    k = rng.integers(0, len(d), (n_boot, len(d)))
    b = 100 * d[k].sum(1) / np.maximum(n[k].sum(1), 1)
    out = {"delta": 100 * d.sum() / n.sum(), "delta_ci95": [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))],
           "proteins_up_down": [int((d > 0).sum()), int((d < 0).sum())]}
    if len(rows) <= 6:
        out["delta_by_protein"] = {pid: 100 * (x["rec"] - y["rec"]) / max(x["n_pos"], 1) for pid, x, y in rows}
    return out


RADII = (1.0, 1.5, 2.4)  # neighbourhoods of the field inputs
N_X, N_OWN, N_FIELD = 75, 3, 5 * len(RADII) + 4
FSETS = {"x": ("the 75 inputs of Model B", list(range(N_X))), "xs": ("+ Model B's own score", list(range(N_X + N_OWN))),
         "xf": ("+ the score and energy field around the point", list(range(N_X + N_OWN + N_FIELD))),
         # ablations only (not in the grid)
         "f": ("Model B's score and the grid inputs only (22)", list(range(N_X, N_X + N_OWN + N_FIELD))),
         "pf": ("without the 70 atom descriptors (27)", list(range(70, N_X + N_OWN + N_FIELD)))}
GRID_FSETS = ("x", "xs", "xf")
TARGETS = {"beside": "site against the points beside one", "rest": "site against every other point"}
EXPONENTS = (1.0, 2.0)
GRID = [(fs, tg, e) for fs in GRID_FSETS for tg in TARGETS for e in EXPONENTS]
TUNE = ("f0", "f1")
HGB = dict(max_iter=300, learning_rate=0.08)  # as in the earlier probe; not tuned. random_state 0 unless a seed is given:
# with more than 10,000 rows sklearn holds 10% out for early stopping, and the seed picks that 10%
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
        m = scores(a, key)[pid] if m is None else m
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
        key = miner_for(f["split"], f["fold"], pid, fo)
        check_leak(f, pid, key)
        assert pid not in f["test"]
        rows.append((pid, key))
    return rows


_MODELS = {}


def fit(a, rows, fset, target, shuffle=False, seed=0):
    """gradient boosting: on-site points against beside points (target beside) or against every other pool point
    (target rest). With Complex I rows present, the two groups of proteins get the same total weight."""
    from sklearn.ensemble import HistGradientBoostingClassifier
    sig = (tuple(rows), fset, target, shuffle, seed)
    if sig not in _MODELS:
        R = [pool_rows(a, pid, key) for pid, key in rows]
        X = np.vstack([r["X"] for r in R])[:, FSETS[fset][1]]
        lab = np.concatenate([r["lab"] for r in R])
        ci = np.concatenate([np.full(len(r["lab"]), pid in CI_IDS) for (pid, _), r in zip(rows, R)])
        use = (lab == 1) | (lab == 0) | ((lab == 2) & (target == "rest"))
        y = (lab[use] == 1).astype(int)
        if shuffle:
            y = np.random.default_rng(0).permutation(y)
        w = None
        if ci[use].any() and not ci[use].all():
            w = np.where(ci[use], 0.5 / ci[use].sum(), 0.5 / (~ci[use]).sum()) * use.sum()
        _MODELS[sig] = (HistGradientBoostingClassifier(random_state=seed, **HGB).fit(X[use], y, sample_weight=w), [int(y.sum()), int((1 - y).sum())])
    return _MODELS[sig]


def apply(a, c, split, model, fset):
    """q for the test protein's own p >= 0.5 points (scores of the reference model for this split and fold)"""
    r = pool_rows(a, c["pid"], (REF, split, c["fold"]), m=c["m"])
    q = model.predict_proba(r["X"][:, FSETS[fset][1]])[:, 1] if len(r["pool"]) else np.zeros(0)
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
    r0, r = at(R, 0.5, fs), at(A, 0.0, fs)
    cv = curve(A, fs)
    t = t_at_false(cv, r0["false_per_100"])
    rm = at(A, t, fs)
    out = {"n_internal": r0["n_pos"],
           "reference": {"recovered_pct": r0["recovered_pct"], "false_per_100": r0["false_per_100"], "placed": r0["placed"],
                         "beside_pct": beside(R, 0.5, fs), "by_neighbours": by_neighbours(R, 0.5, fs)},
           "second": {"recovered_pct": r["recovered_pct"], "false_per_100": r["false_per_100"], "placed": r["placed"],
                      "unmatched": paired(A, 0.0, R, fs),
                      "matched": {"t": t, "recovered_pct": rm["recovered_pct"], "false_per_100": rm["false_per_100"], "placed": rm["placed"],
                                  "beside_pct": beside(A, t, fs), "by_neighbours": by_neighbours(A, t, fs), **paired(A, t, R, fs)}}}
    c0 = curve(R, fs)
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
    folds = outer_folds(a)
    return folds, fold_index(folds)


# ----------------------------------------------------------------------------- tune
def cmd_tune(a):
    os.makedirs(a.out, exist_ok=True)
    folds, fo = xfolds(a)
    F = {f["fold"]: f for f in folds if f["split"] == "xray_cv"}
    C = [c for c in load_part(ns(a), REF, a.arch, "xray_cv", TUNE)]
    P = {c["pid"]: ens_p(c["m"]) for c in C}
    R = [reference(c, P[c["pid"]]) for c in C]
    rows, t0 = [], time.time()
    for fset in GRID_FSETS:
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
def run_split(a, split, cfg, folds, fo, ci_train=False, shuffle=False, store=None, seed=0):
    A, R, labs, qs, n_train, saved = [], [], {}, {}, {}, {}
    F = {f["fold"]: f for f in folds if f["split"] == split}
    for c in load_part(ns(a), REF, a.arch, split):
        f = F[c["fold"]]
        assert c["pid"] in f["test"]
        model, n = fit(a, train_rows(a, f, fo, ci_train), cfg["inputs"], cfg["negatives"], shuffle, seed)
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
        ens = os.path.exists(os.path.join(a.out, "ensemble.json")) and os.path.exists(os.path.join(a.store, f"ens_{split}.npz"))
        if ens:  # the order averaged over five refits (`ensemble`), at its own matched threshold; and each of those refits alone
            en = json.load(open(os.path.join(a.out, "ensemble.json")))["parts"][label]
            t_m, S_m, S_k, t_k = en["mean_q"]["matched"]["t"], stored(a, f"ens_{split}"), stored_seeds(a, f"ens_{split}"), en["single_fits"].get("t", [])
            rows["mean_q"] = {}
            for j in range(len(t_k)):
                rows[f"single_{j}"] = {}
        for c in load_part(ns(a), REF, a.arch, split):
            pid = c["pid"]
            if pid not in extra:
                extra[pid] = XS.added_waters(X, pid, {"xyz": c["xyz"], "water": c["water"], "pos": c["pos"]}, XS.SOURCES[pid])
            add, internal = extra[pid]
            ref_all, ref_int = np.vstack([c["water"], add]), np.vstack([c["pos"], add[internal]])
            p = ens_p(c["m"])
            _, acc, sc = placed(c, p, *S[pid], cfg["exponent"])
            sets = [("reference", c["xyz"][reference(c, p)[1]]), ("second", c["xyz"][acc[sc >= t]])]
            if ens:
                _, acc_m, sc_m = placed(c, p, *S_m[pid], cfg["exponent"])
                sets.append(("mean_q", c["xyz"][acc_m[sc_m >= t_m]]))
                for j, tj in enumerate(t_k):
                    _, acc_j, sc_j = placed(c, p, S_k[pid][0], S_k[pid][1][j], cfg["exponent"])
                    sets.append((f"single_{j}", c["xyz"][acc_j[sc_j >= tj]]))
            for k, xa in sets:
                rows[k][pid] = XS.tally_ref(xa, ref_all, ref_int)
                rows[k][pid]["missing_internal"] = int(internal.sum())  # waters this model lacks and another structure has
                rows[k][pid]["missing_recovered"] = int((cKDTree(xa).query(add[internal])[0] <= MATCH_R).sum()) if internal.any() else 0
        out[label] = {}
        for k, v in rows.items():
            tot = {x: sum(r[x] for r in v.values()) for x in ("placed", "false", "rec", "n_int", "missing_internal", "missing_recovered")}
            out[label][k] = {**tot, "recovered_pct": 100 * tot["rec"] / tot["n_int"], "false_per_100": 100 * tot["false"] / tot["n_int"],
                             "missing_recovered_pct": 100 * tot["missing_recovered"] / max(tot["missing_internal"], 1),
                             "by_structure": {pid: {"recovered_pct": 100 * r["rec"] / r["n_int"], "false_per_100": 100 * r["false"] / r["n_int"]} for pid, r in v.items()}}
        singles = [out[label].pop(k) for k in sorted(k for k in list(out[label]) if k.startswith("single_"))]
        if singles:
            out[label]["single_refits"] = {x: [v[x] for v in singles] for x in ("recovered_pct", "false_per_100", "missing_recovered_pct", "placed")}
        r0, r1 = out[label]["reference"], out[label]["second"]
        print(f"{label}, waters of all five structures as the reference ({r0['n_int']:,} internal): reference {r0['recovered_pct']:.1f}; {r0['false_per_100']:.0f} · "
              f"second stage {r1['recovered_pct']:.1f}; {r1['false_per_100']:.0f} · waters missing from the model that are found: "
              f"{r0['missing_recovered_pct']:.1f}% -> {r1['missing_recovered_pct']:.1f}% of {r0['missing_internal']:,}" +
              (f" · mean of five refits {out[label]['mean_q']['recovered_pct']:.1f}; {out[label]['mean_q']['false_per_100']:.0f}, missing found "
               f"{out[label]['mean_q']['missing_recovered_pct']:.1f}%" if ens else ""), flush=True)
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
        assert cfg["inputs"] in GRID_FSETS  # leading columns, so GROUPS index the matrix directly
        X, lab = np.vstack([r["X"] for r in R])[:, FSETS[cfg["inputs"]][1]], np.concatenate([r["lab"] for r in R])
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


# ----------------------------------------------------------------------------- further checks (added after the independent review)
ALT = {"probe": ("the earlier probe: 75 inputs, beside points as negatives", {"inputs": "x", "negatives": "beside", "exponent": 1.0}),
       "nofield": ("75 inputs only (no score or grid inputs)", {"inputs": "x", "negatives": "rest", "exponent": 1.0}),
       "fieldonly": ("Model B's score and the grid inputs only", {"inputs": "f", "negatives": "rest", "exponent": 1.0}),
       "noatoms": ("without the 70 atom descriptors", {"inputs": "pf", "negatives": "rest", "exponent": 1.0})}
SEEDS2 = (0, 1, 2, 3, 4)
RADII_M = (0.75, 1.0, 1.5, 2.0)


def rec_at(cv, f):
    """recovery at the threshold where the false count reaches f"""
    return float(cv["recovered_pct"][max(np.searchsorted(cv["false_per_100"], f, side="right") - 1, 0)])


def matched_t(A, R, fs):
    return t_at_false(curve(A, fs), at(R, 0.5, fs)["false_per_100"])


def paired2(A, ta, B, tb, fs=None, n_boot=2000):
    """recovery of A (threshold ta) minus recovery of B (threshold tb), protein by protein, with a 95% interval"""
    rows = [(tally(c, acc[sc >= ta]), tally(c2, acc2[sc2 >= tb])) for (c, acc, sc), (c2, acc2, sc2) in zip(A, B) if fs is None or c["fold"] in fs]
    d, n = np.array([x["rec"] - y["rec"] for x, y in rows], float), np.array([x["n_pos"] for x, _ in rows], float)
    k = np.random.default_rng(0).integers(0, len(d), (n_boot, len(d)))
    b = 100 * d[k].sum(1) / np.maximum(n[k].sum(1), 1)
    return {"delta": float(100 * d.sum() / n.sum()), "delta_ci95": [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]}


def by_radius(A, R, fs, r):
    """the comparison with recovery and 'false' both judged at radius r instead of 1 A: reference at p >= 0.5, second
    stage at the threshold where its false count reaches the reference's"""
    def rows(P):
        out = []
        for c, acc, sc in P:
            if fs is not None and c["fold"] not in fs:
                continue
            xa = c["xyz"][acc]
            fl = cKDTree(c["water"]).query(xa)[0] > r if len(acc) else np.zeros(0, bool)
            d, i = cKDTree(xa).query(c["pos"]) if len(acc) and len(c["pos"]) else (np.zeros(0), np.zeros(0, int))
            out.append((sc, fl, sc[i[d <= r]] if len(d) else np.zeros(0), len(c["pos"])))
        return out
    ra, rr = rows(A), rows(R)
    n_pos = sum(x[3] for x in rr)
    f0 = sum(int(x[1].sum()) for x in rr)
    sc, fl = np.concatenate([x[0] for x in ra]), np.concatenate([x[1] for x in ra])
    o = np.argsort(-sc, kind="stable")
    k = np.searchsorted(np.cumsum(fl[o]), f0, side="right") - 1
    t = float(sc[o][max(k, 0)])
    return {"reference": 100.0 * sum(len(x[2]) for x in rr) / n_pos, "second": 100.0 * sum(int((x[2] >= t).sum()) for x in ra) / n_pos}


def cmd_extra(a):
    """Checks asked for by the independent review, all on the frozen configuration:
    ablation   the same second stage with input groups left out, and the earlier probe, on every partition
    seeds      the gradient boosting refitted with 5 seeds (the seed picks the 10% held out for early stopping)
    decompose  position against ranking: reference positions ranked by q x p, second-stage positions ranked by p
    waters     crystal waters gained and lost; placed waters far from every crystal water
    radius     the comparison at other match radii
    permuted   control: the real q permuted among a protein's p >= 0.5 points"""
    from sklearn.metrics import roc_auc_score
    cfg = json.load(open(os.path.join(a.out, "chosen.json")))["chosen"]
    folds, fo = xfolds(a)
    out = {k: {} for k in ("ablation", "seeds", "decompose", "waters", "radius", "permuted")}
    for split in ("xray_cv", "ci_out", "ci_loso"):
        A0, R, _, _ = run_split(a, split, cfg, folds, fo)
        alt = {k: run_split(a, split, c, folds, fo)[0] for k, (_, c) in ALT.items()}
        sd = {k: (A0 if k == 0 else run_split(a, split, cfg, folds, fo, seed=k)[0]) for k in SEEDS2}
        S = stored(a, f"position_{split}")
        Rq, Ap, perm = [], [], {k: [] for k in range(3)}
        rng = np.random.default_rng(0)
        for (c, acc, sc), (_, acc0, p0) in zip(A0, R):
            p = ens_p(c["m"])
            pool, q = S[c["pid"]]
            full = np.zeros(len(p))
            full[pool] = q ** cfg["exponent"] * p[pool]
            Rq.append((c, acc0, full[acc0]))  # the reference's waters, ranked by q x p
            Ap.append((c, acc, p[acc].astype(np.float64)))  # the second stage's waters, ranked by p
            for k in perm:
                perm[k].append(placed(c, p, pool, rng.permutation(q), cfg["exponent"]))
        for sp, fs, label in PARTS:
            if sp != split:
                continue
            r0, t0 = at(R, 0.5, fs), matched_t(A0, R, fs)
            out["ablation"][label] = {}
            for k, A in alt.items():
                t = matched_t(A, R, fs)
                out["ablation"][label][k] = {**{x: paired(A, t, R, fs)[x] for x in ("delta", "delta_ci95")}, "chosen_minus_this": paired2(A0, t0, A, t, fs)}
            ds = {k: paired(A, matched_t(A, R, fs), R, fs) for k, A in sd.items()}
            out["seeds"][label] = {"delta": [ds[k]["delta"] for k in SEEDS2]}
            if "delta_by_protein" in ds[0]:
                out["seeds"][label]["by_structure"] = {pid: [ds[k]["delta_by_protein"][pid] for k in SEEDS2] for pid in ds[0]["delta_by_protein"]}
            half = r0["false_per_100"] / 2
            cvs = {"reference": curve(R, fs), "reference positions, ranked by q x p": curve(Rq, fs),
                   "second-stage positions, ranked by p": curve(Ap, fs), "second stage": curve(A0, fs)}
            lab, sp_, sq_ = [], [], []
            for (c, acc0, p0), (_, _, sq) in zip(R, Rq):
                if (fs is None or c["fold"] in fs) and len(acc0):
                    lab.append(cKDTree(c["water"]).query(c["xyz"][acc0])[0] <= MATCH_R)
                    sp_.append(p0)
                    sq_.append(sq)
            lab = np.concatenate(lab)
            out["decompose"][label] = {"at_false_per_100": half, "recovered_pct": {k: rec_at(v, half) for k, v in cvs.items()},
                                       "auc_on_a_water": {"p": float(roc_auc_score(lab, np.concatenate(sp_))), "q x p": float(roc_auc_score(lab, np.concatenate(sq_)))}}
            g = l = both = far0 = far1 = n0 = n1 = unchanged = n_prot = 0
            for (c, acc, sc), (_, acc0, _) in zip(A0, R):
                if fs is not None and c["fold"] not in fs:
                    continue
                acc = acc[sc >= t0]
                h0 = cKDTree(c["xyz"][acc0]).query(c["pos"])[0] <= MATCH_R if len(acc0) and len(c["pos"]) else np.zeros(len(c["pos"]), bool)
                h1 = cKDTree(c["xyz"][acc]).query(c["pos"])[0] <= MATCH_R if len(acc) and len(c["pos"]) else np.zeros(len(c["pos"]), bool)
                g, l, both = g + int((h1 & ~h0).sum()), l + int((h0 & ~h1).sum()), both + int((h0 & h1).sum())
                far0, n0 = far0 + int((cKDTree(c["water"]).query(c["xyz"][acc0])[0] > MIN_SEP).sum()), n0 + len(acc0)
                far1, n1 = far1 + int((cKDTree(c["water"]).query(c["xyz"][acc])[0] > MIN_SEP).sum()), n1 + len(acc)
                unchanged, n_prot = unchanged + int(h0.sum() == h1.sum()), n_prot + 1
            out["waters"][label] = {"gained": g, "lost": l, "kept": both, "lost_pct_of_reference": 100.0 * l / max(l + both, 1), "proteins": n_prot, "proteins_unchanged": unchanged,
                                    "far_placed": [far0, far1], "far_pct_of_placed": [100.0 * far0 / max(n0, 1), 100.0 * far1 / max(n1, 1)]}
            out["radius"][label] = {str(r): by_radius(A0, R, fs, r) for r in RADII_M}
            out["permuted"][label] = [paired(A, matched_t(A, R, fs), R, fs)["delta"] for A in perm.values()]
            x = out["ablation"][label]
            print(f"{label}: seeds {' '.join(f'{v:+.2f}' for v in out['seeds'][label]['delta'])} | " + " | ".join(f"{k} {v['delta']:+.2f} (chosen minus it {v['chosen_minus_this']['delta']:+.2f}, "
                  f"{v['chosen_minus_this']['delta_ci95'][0]:+.2f} to {v['chosen_minus_this']['delta_ci95'][1]:+.2f})" for k, v in x.items()), flush=True)
            print(f"   gained {g}, lost {l}; far {out['waters'][label]['far_pct_of_placed']}; half-false {out['decompose'][label]['recovered_pct']}; AUC {out['decompose'][label]['auc_on_a_water']}; "
                  f"radius {out['radius'][label]}; permuted q {out['permuted'][label]}", flush=True)
    json.dump(out, open(os.path.join(a.out, "extra.json"), "w"), indent=1)
    print("wrote", os.path.join(a.out, "extra.json"))


# ----------------------------------------------------------------------------- self-check
# ----------------------------------------------------------------------------- average of several refits
ENS_SPLITS = ("xray_cv", "ci_out", "ci_loso")
SEEDS3 = (5, 6, 7, 8, 9)  # a second, disjoint set of refits: single fits independent of the average, and a second average


def ensemble_split(a, split, cfg, folds, fo, seeds=SEEDS2):
    """every test protein of a split with q from each refit: [(c, p, pool, q[seed, point])]"""
    F = {f["fold"]: f for f in folds if f["split"] == split}
    out = []
    for c in load_part(ns(a), REF, a.arch, split):
        rows = train_rows(a, F[c["fold"]], fo)
        qs, pool = [], None
        for seed in seeds:
            model, _ = fit(a, rows, cfg["inputs"], cfg["negatives"], False, seed)
            pool, q, _ = apply(a, c, split, model, cfg["inputs"])
            qs.append(q)
        out.append((c, ens_p(c["m"]), pool, np.array(qs)))
    return out


def stored_seeds(a, name):
    """per-refit scores written by `ensemble`: protein -> (indices of its p >= 0.5 points, q[seed, point])"""
    d = np.load(os.path.join(a.store, f"{name}.npz"))
    off, pl, qq = np.concatenate([[0], np.cumsum(d["n"])]), d["pool"], d["qs"].astype(np.float64)
    return {str(pid): (pl[off[i]:off[i + 1]], qq[:, off[i]:off[i + 1]]) for i, pid in enumerate(d["pid"])}


def gain(A, R, fs):
    """recovery at the reference's false count minus the reference's recovery, in points"""
    r0 = at(R, 0.5, fs)
    return at(A, t_at_false(curve(A, fs), r0["false_per_100"]), fs)["recovered_pct"] - r0["recovered_pct"]


def r32(q):
    """scores as they are stored (float32), so a tally made later from the stored file equals the one made here"""
    return q.astype(np.float32).astype(np.float64)


def shared(A, B, fs):
    """% of A's placed points that B also places, and % that have a point of B within 1 A"""
    n = same = near = 0
    for (c, acc, _), (_, acc2, _) in zip(A, B):
        if (fs is None or c["fold"] in fs) and len(acc):
            n += len(acc)
            same += len(np.intersect1d(acc, acc2))
            near += int((cKDTree(c["xyz"][acc2]).query(c["xyz"][acc])[0] <= MATCH_R).sum()) if len(acc2) else 0
    return 100.0 * same / max(n, 1), 100.0 * near / max(n, 1)


def save_ens(a, name, E):
    os.makedirs(a.store, exist_ok=True)
    np.savez_compressed(os.path.join(a.store, f"{name}.npz"), pid=np.array([c["pid"] for c, _, _, _ in E]), n=np.array([len(pool) for _, _, pool, _ in E]),
                        pool=np.concatenate([pool for _, _, pool, _ in E]), q=np.concatenate([qs.mean(0) for _, _, _, qs in E]).astype(np.float32),
                        qs=np.concatenate([qs for _, _, _, qs in E], axis=1).astype(np.float32))


def cmd_ensemble(a):
    """The second stage refitted with the seeds of `extra` and averaged: q = plain mean over the refits. The number of
    refits and the mean were fixed before this was run. Stores the mean and the single q of every test protein.
    Added after review: a second, disjoint set of five refits for every split (independent single fits and a second
    average), and the mean over every subset of the first five (how the gain grows with the number averaged)."""
    from itertools import combinations
    cfg = json.load(open(os.path.join(a.out, "chosen.json")))["chosen"]
    folds, fo = xfolds(a)
    ex, n1 = cfg["exponent"], len(SEEDS2)
    res = {"seeds": list(SEEDS2), "second_seeds": list(SEEDS3), "parts": {}}
    for split in ENS_SPLITS:
        E, E2 = ensemble_split(a, split, cfg, folds, fo), ensemble_split(a, split, cfg, folds, fo, SEEDS3)
        save_ens(a, f"ens_{split}", E)
        save_ens(a, f"ens2_{split}", E2)
        R = [reference(c, p) for c, p, _, _ in E]
        mean_of = lambda X, ix: [placed(c, p, pool, r32(qs[list(ix)].mean(0)), ex) for c, p, pool, qs in X]  # noqa: E731
        A, A2 = mean_of(E, range(n1)), mean_of(E2, range(len(SEEDS3)))
        S, S2 = [mean_of(E, [k]) for k in range(n1)], [mean_of(E2, [k]) for k in range(len(SEEDS3))]
        sub = {k: [mean_of(E, ix) for ix in combinations(range(n1), k)] for k in range(2, n1)}
        for sp, fs, label in PARTS:
            if sp != split:
                continue
            m, m2 = summary(A, R, fs), summary(A2, R, fs)["second"]
            single = [summary(Sk, R, fs)["second"] for Sk in S]
            d1, d2 = [x["matched"]["delta"] for x in single], [gain(Sk, R, fs) for Sk in S2]
            assert abs(gain(A, R, fs) - m["second"]["matched"]["delta"]) < 1e-9
            av = {1: d1, **{k: [gain(X, R, fs) for X in sub[k]] for k in sub}, n1: [m["second"]["matched"]["delta"]]}
            pair1 = [shared(S[i], S[j], fs)[0] for i in range(n1) for j in range(i + 1, n1)]
            res["parts"][label] = {
                "n_internal": m["n_internal"], "reference": m["reference"], "mean_q": m["second"],
                "at_half_false": m["at_half_false"], "false_at_reference_recovery": m["false_at_reference_recovery"],
                # the five refits that make up the average: not independent of it
                "single_fits": {"delta": d1, "t": [x["matched"]["t"] for x in single], "recovered_pct": [x["recovered_pct"] for x in single],
                                "false_per_100": [x["false_per_100"] for x in single], "same_points_pct": [shared(A, Sk, fs)[0] for Sk in S]},
                # five other refits: single fits that are independent of the average, and a second average
                "second_set": {"mean_q": m2, "single_delta": d2, "same_points_pct": shared(A, A2, fs)[0], "within_1A_pct": shared(A, A2, fs)[1],
                               "single_same_points_pct": [shared(A, Sk, fs)[0] for Sk in S2], "single_within_1A_pct": [shared(A, Sk, fs)[1] for Sk in S2]},
                "averaging": {str(k): {"mean": float(np.mean(v)), "min": float(min(v)), "max": float(max(v)), "n": len(v)} for k, v in av.items()},
                "two_single_fits_same_points_pct": [float(min(pair1)), float(max(pair1))]}
            print(f"{label}: reference {m['reference']['recovered_pct']:.1f}; {m['reference']['false_per_100']:.0f} · mean of {n1} refits "
                  f"{m['second']['recovered_pct']:.1f}; {m['second']['false_per_100']:.0f} · matched {m['second']['matched']['delta']:+.2f} "
                  f"({m['second']['matched']['delta_ci95'][0]:+.1f}, {m['second']['matched']['delta_ci95'][1]:+.1f}) · ten single fits "
                  f"{min(d1 + d2):+.2f} to {max(d1 + d2):+.2f} · mean of five other refits {m2['matched']['delta']:+.2f} · by number averaged "
                  + ", ".join(f"{k}: {np.mean(v):+.2f}" for k, v in av.items()) +
                  f" · points shared: two single fits {min(pair1):.0f}-{max(pair1):.0f}%, two averages {shared(A, A2, fs)[0]:.0f}%", flush=True)
    json.dump(res, open(os.path.join(a.out, "ensemble.json"), "w"), indent=1)
    print("wrote", os.path.join(a.out, "ensemble.json"))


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
        x, y = at(A, 0.0), at(R, 0.5)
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
        m = scores(a, key)[pid]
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
                tr = set(miner_train(*key))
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
        s, u = q ** cfg["exponent"] * p, rng.random((20, len(pool)))  # u: 20 random orders, as the chance level
        x = c["xyz"][pool]
        dw = cKDTree(c["water"]).query(x)[0]
        for w, near in zip(c["pos"], cKDTree(x).query_ball_point(c["pos"], SHELL[1])):
            near = np.array(near, int)
            d = np.linalg.norm(x[near] - w, axis=1) if len(near) else np.zeros(0)
            on, be = near[d <= MATCH_R], near[(d >= SHELL[0]) & (dw[near] >= SHELL[0])]
            if len(on) and len(be):
                n, k0, k1, kr = n + 1, k0 + int(p[on].max() > p[be].max()), k1 + int(s[on].max() > s[be].max()), kr + float((u[:, on].max(1) > u[:, be].max(1)).mean())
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
          "| Test set | Waters with both | Site first, random order (chance, mean of 20) | Site first, order p | Site first, order q × p |", "|---|---|---|---|---|"]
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
    if os.path.exists(os.path.join(a.out, "extra.json")):
        ex = json.load(open(os.path.join(a.out, "extra.json")))
        main = [label for _, _, label in PARTS]
        rng_ = lambda v: f"{f1(min(v))} to {f1(max(v))}"  # noqa: E731
        L += ["", "#### Further checks (`position.py extra`; added after the independent review, with the test results known)", "",
              f"Refits with {len(SEEDS2)} seeds of the gradient boosting (the seed picks the 10% of rows held out for early stopping; seed 0 is the reported run). Difference at the reference's false count:", "",
              "| Test set | Seed 0 | Range over the seeds | " + " | ".join(CI_IDS) + " |", "|---|---|---|" + "---|" * len(CI_IDS)]
        for label in main:
            v = ex["seeds"][label]
            L.append(f"| {label} | {f1(v['delta'][0])} | {rng_(v['delta'])} | " + " | ".join(rng_(v["by_structure"][p]) if "by_structure" in v else "" for p in CI_IDS) + " |")
        L += ["", "Inputs left out (same negatives, exponent 1), and the earlier probe. Difference at the reference's false count; in brackets the chosen configuration minus this one, paired, 95% interval:", "",
              "| Test set | " + " | ".join(ALT[k][0] for k in ALT) + " |", "|---|" + "---|" * len(ALT)]
        for label in main:
            L.append(f"| {label} | " + " | ".join(f"{f1(v['delta'])} [{f1(v['chosen_minus_this']['delta'])}, {f1(v['chosen_minus_this']['delta_ci95'][0])} to {f1(v['chosen_minus_this']['delta_ci95'][1])}]"
                                                  for v in (ex["ablation"][label][k] for k in ALT)) + " |")
        L += ["", "Position against ranking. Recovery at half the reference's false count, and the AUC of each score for 'this placed water of the reference is on a crystal water':", "",
              "| Test set | Reference | Reference positions, ranked by q × p | Second-stage positions, ranked by p | Second stage | AUC of p | AUC of q × p |", "|---|---|---|---|---|---|---|"]
        for label in main:
            d = ex["decompose"][label]
            L.append(f"| {label} | " + " | ".join(f"{x:.1f}" for x in d["recovered_pct"].values()) + f" | {d['auc_on_a_water']['p']:.2f} | {d['auc_on_a_water']['q x p']:.2f} |")
        L += ["", "Crystal waters gained and lost against the reference (second stage at the reference's false count), and placed waters more than 2.4 Å from every crystal water:", "",
              "| Test set | Gained | Lost | Lost, % of the waters the reference recovers | Proteins unchanged | Far placed waters, % of placed, reference → second stage |", "|---|---|---|---|---|---|"]
        for label in main:
            w = ex["waters"][label]
            L.append(f"| {label} | {w['gained']} | {w['lost']} | {w['lost_pct_of_reference']:.1f} | {w['proteins_unchanged']} of {w['proteins']} | {w['far_pct_of_placed'][0]:.1f} → {w['far_pct_of_placed'][1]:.1f} |")
        L += ["", "Other match radii (recovery and 'false' both judged at the radius; recovered %, reference → second stage at the reference's false count):", "",
              "| Test set | " + " | ".join(f"{r:g} Å" for r in RADII_M) + " |", "|---|" + "---|" * len(RADII_M)]
        for label in main:
            L.append(f"| {label} | " + " | ".join(f"{v['reference']:.1f} → {v['second']:.1f} ({f1(v['second'] - v['reference'])})" for v in (ex["radius"][label][str(r)] for r in RADII_M)) + " |")
        L += ["", "Control: the real q permuted among a protein's p ≥ 0.5 points (3 draws), difference at the reference's false count: " +
              "; ".join(f"{label} {rng_(ex['permuted'][label])}" for label in main) + "."]
    if os.path.exists(os.path.join(a.out, "ensemble.json")):
        en = json.load(open(os.path.join(a.out, "ensemble.json")))
        fu = json.load(open(os.path.join(a.out, "fuller.json"))) if os.path.exists(os.path.join(a.out, "fuller.json")) else {}
        n1 = len(en["seeds"])
        L += ["", f"#### q averaged over {n1} refits (`position.py ensemble`; the order used for the water list in results_waters_stage2)", "",
              "The number of refits and the plain mean were fixed before the run. Recovered %; false per 100 with every p ≥ 0.5 water placed; difference at the reference's false count. "
              "The interval comes from resampling the test proteins (five structures on Complex I); the spread between fits is in the next columns. "
              f"Added after review: five other refits (seeds {en['second_seeds'][0]}–{en['second_seeds'][-1]}), as single fits and as a second average.", "",
              "| Test set | Reference | Mean of the refits | Difference (95% interval, proteins resampled) | Ten single refits | Mean of five other refits | Points shared by two single refits, % | ... by the two averages, % |",
              "|---|---|---|---|---|---|---|---|"]
        for label, v in en["parts"].items():
            m, s2 = v["mean_q"], v["second_set"]
            d = v["single_fits"]["delta"] + s2["single_delta"]
            L.append(f"| {label} | {v['reference']['recovered_pct']:.1f}; {v['reference']['false_per_100']:.0f} | {m['recovered_pct']:.1f}; {m['false_per_100']:.0f} | "
                     f"{f1(m['matched']['delta'])} ({f1(m['matched']['delta_ci95'][0])} to {f1(m['matched']['delta_ci95'][1])}) | {f1(min(d))} to {f1(max(d))} | "
                     f"{s2['mean_q']['recovered_pct']:.1f}; {s2['mean_q']['false_per_100']:.0f}, {f1(s2['mean_q']['matched']['delta'])} | "
                     f"{v['two_single_fits_same_points_pct'][0]:.0f}–{v['two_single_fits_same_points_pct'][1]:.0f} | {s2['same_points_pct']:.0f} |")
        by = {label: v["mean_q"]["matched"].get("delta_by_protein") for label, v in en["parts"].items()}
        L += ["", "By structure: " + "; ".join(f"{label}: " + ", ".join(f"{p} {f1(d)}" for p, d in b.items()) for label, b in by.items() if b) + ".", "",
              f"Difference at the reference's false count by the number of refits averaged (mean over every subset of the first {n1}; in brackets the lowest and highest subset), in points with two decimals:", "",
              "| Test set | " + " | ".join(str(k) for k in range(1, n1 + 1)) + " |", "|---|" + "---|" * n1]
        for label, v in en["parts"].items():
            L.append(f"| {label} | " + " | ".join(f"{x['mean']:+.2f}" + (f" ({x['min']:+.2f} to {x['max']:+.2f})" if x["n"] > 1 else "") for x in (v["averaging"][str(k)] for k in range(1, n1 + 1))) + " |")
        if fu and all("mean_q" in fu[k] for k in fu):
            L += ["", "Against the waters of all five structures: " + "; ".join(
                f"{k}: reference {v['reference']['recovered_pct']:.1f}; {v['reference']['false_per_100']:.0f} → mean of the refits {v['mean_q']['recovered_pct']:.1f}; {v['mean_q']['false_per_100']:.0f}"
                + (f" (single refits {min(v['single_refits']['recovered_pct']):.1f} to {max(v['single_refits']['recovered_pct']):.1f})" if "single_refits" in v else "") +
                f", waters missing from the model found {v['reference']['missing_recovered_pct']:.1f}% → {v['mean_q']['missing_recovered_pct']:.1f}%"
                + (f" (single refits {min(v['single_refits']['missing_recovered_pct']):.1f} to {max(v['single_refits']['missing_recovered_pct']):.1f}%)" if "single_refits" in v else "")
                for k, v in fu.items()) + "."]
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
    ap.add_argument("cmd", choices=["tune", "run", "fuller", "importance", "extra", "ensemble", "selfcheck", "report"])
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
    {"tune": cmd_tune, "run": cmd_run, "fuller": cmd_fuller, "importance": cmd_importance, "extra": cmd_extra, "ensemble": cmd_ensemble, "selfcheck": cmd_selfcheck, "report": cmd_report}[a.cmd](a)
