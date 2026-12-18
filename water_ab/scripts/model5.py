#!/usr/bin/env python3
"""The Complex I water model for a structure outside the five: the final pipeline trained on all five structures, stored as plain arrays.

The pipeline is the published one (ci_only.py: 75 inputs, labels v2, five networks, second stage "rest", order q x p,
waters 2.4 A apart). Nothing is held out here, so this model has no test of its own among the five; the numbers of
README.md describe the same pipeline with each structure held out in turn.

  labels   training points with no structure held out: each structure's deposited waters plus those carried from the
           other four -> <work>/<labels>/all/
           (then: train.py --splits ci_all trains the five networks on them -> data/runs_model5)
  build    the second stage on all five structures (five refits of gradient boosting on the p >= 0.5 points; each
           structure's points are scored by the leave-one-out networks, which never saw it), and the model files:
             model/first_stage.npz   scaling and weights of the five networks
             model/second_stage.npz  the trees of the five refits as arrays
             model/selftest.npz      inputs with the outputs they must give (predict.py tests the files with it at every start)
             model/model.json        settings, provenance, tier cut-offs
           No TensorFlow or scikit-learn model is needed to read them: predict.py walks the arrays with numpy.
  outside  a structure outside the five that has deposited waters, run by predict.py: deposited internal waters found
           again, beside the same points in a random order, the first-stage order and random cavity points
           -> <out>/outside_<name>.json, outside.md
  check    the stored model against the libraries that made it and against the published list; broken copies (--tamper)

run_all.sh has the order of the commands.
"""
import argparse
import hashlib
import json
import os
import sys
import time

from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ci_only as CO  # noqa: E402
import position as PO  # noqa: E402
import predict as PR  # noqa: E402
from evaluate import MATCH_R, nms_accept  # noqa: E402
from followup import MIN_SEP, ens_p, greedy, margin  # noqa: E402
from train import ARCHS, CI_IDS, SEEDS, inputs  # noqa: E402

ALL = "all"          # name of the fold with nothing held out (train.py, split ci_all)
WHICH, ARCH, TARGET = "B", "h4", "rest"  # the published pipeline: 75 inputs, 70-4-2 networks, a water against every other point
N_SELF = 256         # rows of the self-test
TIER_SOURCE = "results_cionly/sites_list/list.json"  # score cut-offs of the published list's tiers


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# ----------------------------------------------------------------------------- labels
def cmd_labels(a):
    E = CO.Evidence(a.work, a.features)
    dst = os.path.join(a.work, a.labels, ALL)
    os.makedirs(dst, exist_ok=True)
    tot = {}
    for s in CI_IDS:
        src = [b for b in CI_IDS if b != s]
        base = dict(np.load(os.path.join(a.base_features, f"{s}_points.npz")))
        cand = np.load(os.path.join(a.features, f"{s}_candidates.npz"))
        out, stat = CO.build_one(E, base, {"X": cand["X"], "phys": cand["phys"], "xyz": cand["xyz"]}, s, src, a.labels, CO.set_seed(a.labels, (ALL,), s))
        meta = {**json.loads(str(base["meta"])), "variant": a.labels, "held_out": [], "sources": src, **stat}
        np.savez_compressed(os.path.join(dst, f"{s}_points.npz"), meta=json.dumps(meta), **out)
        tot = {k: tot.get(k, 0) + v for k, v in stat.items()}
        print(s, stat, flush=True)
    print(a.labels, "nothing held out, five structures:", tot)


# ----------------------------------------------------------------------------- first stage: the trained networks as arrays
def networks(runs, split, fold, which=WHICH, arch=ARCH, seeds=SEEDS):
    """[(record of the training run, layers)] of one fold, one per seed"""
    return [CO.model(runs, split, fold, which, arch, seed) for seed in seeds]


def first_arrays(mods):
    out = {"n_seeds": np.array(len(mods))}
    for k, (d, W) in enumerate(mods):
        out[f"mu{k}"], out[f"sd{k}"] = d["mu"], d["sd"]  # as the training run stored them: the forward pass is float32 arithmetic
        layers = [w for w in W if len(w)]
        out[f"n_layers{k}"] = np.array(len(layers))
        for j, (w, b) in enumerate(layers):
            out[f"w{k}_{j}"], out[f"b{k}_{j}"] = w.astype(np.float32), b.astype(np.float32)
    return out


# ----------------------------------------------------------------------------- second stage
def rows_all(a, outer):
    """second-stage rows of all five structures: each structure's p >= 0.5 points under the networks that never saw it,
    labelled with its waters as the all-five labels have them (deposited, and carried from the other four)"""
    rows = [CO.stage2_rows(a, PO, s, outer[s], CO.fold_waters(a, (ALL,), s), WHICH) for s in CI_IDS]
    X, lab = np.vstack([r[1] for r in rows]), np.concatenate([r[2] for r in rows])
    use = (lab == 1) | (lab == 0) | (lab == 2)  # target "rest" (ci_only.stage2_fit)
    return X[use], (lab[use] == 1).astype(int), {s: int(len(r[0])) for s, r in zip(CI_IDS, rows)}


def fit_refits(X, y, seeds):
    from sklearn.ensemble import HistGradientBoostingClassifier
    return [HistGradientBoostingClassifier(random_state=k, **PO.HGB).fit(X, y) for k in seeds]


def tree_arrays(clfs, n_features):
    """the trees of fitted HistGradientBoostingClassifier refits as flat arrays (predict.trees_raw walks them)"""
    val, feat, thr, left, right, leaf, miss, start, refit, base = [], [], [], [], [], [], [], [0], [0], []
    for clf in clfs:
        assert clf.n_features_in_ == n_features
        base.append(float(np.ravel(clf._baseline_prediction)[0]))
        for it in clf._predictors:
            assert len(it) == 1  # two classes: one tree per iteration
            nd = it[0].nodes
            assert not nd["is_categorical"].any()
            val.append(nd["value"]), feat.append(nd["feature_idx"]), thr.append(nd["num_threshold"]), left.append(nd["left"]), right.append(nd["right"])
            leaf.append(nd["is_leaf"]), miss.append(nd["missing_go_to_left"])
            start.append(start[-1] + len(nd))
        refit.append(len(start) - 1)
    cat = lambda x, t: np.concatenate(x).astype(t)  # noqa: E731
    return {"value": cat(val, np.float64), "feature": cat(feat, np.int32), "threshold": cat(thr, np.float64), "left": cat(left, np.int32), "right": cat(right, np.int32),
            "leaf": cat(leaf, bool), "missing_left": cat(miss, bool), "tree_start": np.array(start, np.int64), "refit_tree": np.array(refit, np.int64),
            "baseline": np.array(base, np.float64), "n_features": np.array(n_features)}


def sk_q(clfs, X):
    """q as ci_only.stage2_fit forms it: the mean of the refits' probabilities"""
    return np.mean([c.predict_proba(X)[:, 1] for c in clfs], 0)


def training_names(ci_dir):
    """atom and residue names of the atoms the networks were trained on: the environment atoms of the five structures"""
    ta, tr = set(), set()
    for s in CI_IDS:
        st = PR.C.read_structure(os.path.join(ci_dir, f"{s}.pdb"))
        env = ~st["is_water"]
        ta |= set(st["atom"][env].tolist())
        tr |= set(st["res"][env].tolist())
    return {"atom": sorted(ta), "residue": sorted(tr)}


def selftest_arrays(a, first, trees, clfs, outer):
    """rows with the outputs the stored arrays must give: first-stage inputs of random candidate points of the five structures with each network's
    score, and second-stage rows with each refit's raw score and their q"""
    rng = np.random.default_rng(5)
    Z, X2 = [], []
    for s in CI_IDS:
        P = PO.protein(a, s)
        i = np.sort(rng.choice(len(P["xyz"]), N_SELF // len(CI_IDS) + 1, replace=False))
        Z.append(P["Z"][i])
        pool = np.flatnonzero(ens_p(outer[s]) >= 0.5)
        j = np.sort(rng.choice(pool, N_SELF // len(CI_IDS) + 1, replace=False))
        X2.append(CO.stage2_inputs(PO, P, outer[s], j, WHICH))
    Z, X2 = np.vstack(Z)[:N_SELF].astype(np.float32), np.vstack(X2)[:N_SELF].astype(np.float32)
    return {"Z": Z, "margin": PR.margins(PR.first_list(first), Z), "X2": X2, "raw": np.stack([PR.trees_raw(trees, r, X2) for r in range(len(clfs))]), "q": sk_q(clfs, X2)}


def cmd_build(a):
    import sklearn
    t0 = time.time()
    os.makedirs(a.model, exist_ok=True)
    mods = networks(a.runs_all, "ci_all", ALL)
    for d, _ in mods:
        assert sorted(d["train_pids"]) == sorted(CI_IDS), d["train_pids"]
    first = first_arrays(mods)
    outer = np.load(os.path.join(a.work, "scores", f"{a.labels}_{WHICH}_{ARCH}.npz"))
    X, y, n_pool = rows_all(a, outer)
    print(f"second stage: {len(y):,} rows, {int(y.sum()):,} on a water, {X.shape[1]} inputs; p >= 0.5 points per structure {n_pool}", flush=True)
    clfs = fit_refits(X, y, range(a.refits))
    trees = tree_arrays(clfs, X.shape[1])
    worst = float(np.abs(PR.trees_q(trees, X) - sk_q(clfs, X)).max())
    print(f"trees as arrays: {len(trees['value']):,} nodes in {len(trees['tree_start']) - 1:,} trees of {a.refits} refits; largest difference to scikit-learn's q on the {len(y):,} training rows {worst:.1e}", flush=True)
    assert worst < 1e-12, worst
    np.savez_compressed(os.path.join(a.model, "first_stage.npz"), **first)
    np.savez_compressed(os.path.join(a.model, "second_stage.npz"), **trees)
    cut = json.load(open(TIER_SOURCE))["settings"]["score_cutoffs"]
    vocab = os.path.join(HERE, "vocab.json")
    meta = {"what": "Complex I water model: the pipeline of ci_only.py trained on all five structures (nothing held out)",
            "trained_on": CI_IDS, "labels": a.labels, "inputs": WHICH, "networks": {"arch": ARCH, "hidden": ARCHS[ARCH], "seeds": SEEDS, "split": "ci_all",
                                                                                      "points": {"train": [int(d["n_train"]) for d, _ in mods], "validation": [int(d["n_val"]) for d, _ in mods]}},
            "second_stage": {"target": TARGET, "refits": a.refits, "hgb": PO.HGB, "rows": int(len(y)), "rows_on_a_water": int(y.sum()), "pool_points": n_pool,
                             "first_stage_scores_of_its_rows": f"{a.labels}_{WHICH}_{ARCH} (each structure scored by the networks that never saw it)",
                             "trees": int(len(trees["tree_start"]) - 1), "nodes": int(len(trees["value"]))},
            "grid": dict(PR.GRID), "min_sep": MIN_SEP, "p_min": 0.5,
            "tier_cutoffs": cut, "tier_source": TIER_SOURCE + " (the published list's score cut-offs)",
            "training_names": training_names(a.ci_dir),  # predict.py marks every atom whose atom or residue name is not among them
            "vocab_sha256": sha(vocab), "made_with": {"scikit-learn": sklearn.__version__, "numpy": np.__version__}}
    np.savez_compressed(os.path.join(a.model, "selftest.npz"), settings_sha256=np.array(PR.settings_sha(meta)), **selftest_arrays(a, first, trees, clfs, outer))
    meta["files_sha256"] = {f: sha(os.path.join(a.model, f)) for f in ("first_stage.npz", "second_stage.npz", "selftest.npz")}
    json.dump(meta, open(os.path.join(a.model, "model.json"), "w"), indent=1)
    M = PR.load_model(a.model)  # reads the files back and runs the self-test
    print(f"wrote {a.model}/ ({sum(os.path.getsize(os.path.join(a.model, f)) for f in os.listdir(a.model)) / 1e6:.1f} MB); self-test of the files passed; {time.time() - t0:.0f} s")
    return M


# ----------------------------------------------------------------------------- a structure outside the five, with waters of its own
N_DRAWS = 3  # random orders and random point sets each list is held against
SMALLER_LEAD = ("7Z7V", "9SMI")  # written down before the runs: "by a smaller margin" on the first (no structure of its lineage in training) than on the second


def found(wat, pts, r=MATCH_R):
    """how many of the waters `wat` have one of the points within r"""
    return int((cKDTree(pts).query(wat)[0] <= r).sum()) if len(wat) and len(pts) else 0


def classes(wat, pts):
    """[points within 1 A of a water, 1 - 2.4 A from one, further]"""
    if not len(pts):
        return [0, 0, 0]
    d = cKDTree(wat).query(pts)[0] if len(wat) else np.full(len(pts), np.inf)
    return [int((d <= MATCH_R).sum()), int(((d > MATCH_R) & (d <= MIN_SEP)).sum()), int((d > MIN_SEP).sum())]


def outside_lists(L, seed):
    """the model's list and the lists it is held against, as indices into the cavity grid, best first:
    first stage     the same points in the order of p alone (the published first-stage placement)
    random order    the same p >= 0.5 points walked in a random order, 2.4 A apart: what the choice of points gives before any ordering
    random points   as many cavity points as the model placed, drawn at random, 2.4 A apart: no model at all"""
    xyz, pool, n = L["xyz"], L["pool"], len(L["idx"])
    out = {"model": L["idx"], "first stage": CO.cut(CO.placed_list(xyz, L["p_all"]), t=0.5)}
    for j in range(N_DRAWS):
        rng = np.random.default_rng([seed, j])
        out[f"random order {j + 1}"] = greedy(xyz, rng.permutation(pool), MIN_SEP)
        pts = greedy(xyz, rng.permutation(len(xyz))[:40 * n], MIN_SEP)[:n]
        assert len(pts) == n
        out[f"random points {j + 1}"] = pts
    return out


def outside_numbers(L, wat, pos, cut, seed):
    """counts of every list against the structure's own waters: `pos` = its waters in a cavity (the ones a cavity grid can find), `wat` = all of them"""
    xyz, K = L["xyz"], len(pos)
    lists = outside_lists(L, seed)
    R = {k: {"placed": int(len(i)), "found": found(pos, xyz[i]), "found_first_K": found(pos, xyz[i[:K]]), "found_of_all_waters": found(wat, xyz[i]), "classes": classes(wat, xyz[i]),
             "classes_first_K": classes(wat, xyz[i[:K]])} for k, i in lists.items()}
    tiers, lo = {}, 0
    tier = np.array([PR.tier_of(x, cut) for x in L["score"]])
    assert (np.diff(L["score"]) <= 1e-12).all()  # best first, so a tier is a run of ranks
    for t in PR.TIERS:
        hi = lo + int((tier == t).sum())
        tiers[t] = {"n": hi - lo, "ranks": [lo + 1, hi], "on_a_water": {k: classes(wat, xyz[i[lo:hi]])[0] for k, i in lists.items()},
                    "n_at_these_ranks": {k: int(len(i[lo:hi])) for k, i in lists.items()}}
        lo = hi
    return {"K": K, "waters": int(len(wat)), "lists": R, "tiers": tiers}


def seed_of(name):
    import zlib
    return zlib.crc32(name.encode())


def outside_again(a, M, folder):
    """what differs when the numbers and the page of `folder` are made again from the folders predict.py wrote: [] = nothing, None = a run folder is not there"""
    bad = []
    for f in sorted(x for x in os.listdir(folder) if x.startswith("outside_") and x.endswith(".json")):
        J = json.load(open(os.path.join(folder, f)))
        run = os.path.join(a.outside_dir, f"{J['name']}_out")
        cf = os.path.join(run, "work", f"{J['name']}_candidates.npz")
        if not os.path.exists(cf):
            return None
        d = np.load(cf)
        L = PR.place(M, os.path.join(run, "work"), J["name"])
        PO._P.pop(J["name"], None)
        new = json.loads(json.dumps(outside_numbers(L, d["water_xyz"].astype(np.float64), d["pos_xyz"].astype(np.float64), M["meta"]["tier_cutoffs"], seed_of(J["name"]))))
        bad += [f"{J['name']}: {k}" for k in new if new[k] != J.get(k)]
        bad += [f"{J['name']}: the summary of the run"] if J["summary"] != json.load(open(os.path.join(run, f"{J['name']}_summary.json"))) else []
        bad += [f"{J['name']}: made with other model files"] if J["model_files"] != M["meta"]["files_sha256"] else []
    bad += ["outside.md is not the page these numbers give"] if open(os.path.join(folder, "outside.md")).read() != render_outside(folder) else []
    return bad


def cmd_outside(a):
    M = PR.load_model(a.model)
    work = os.path.join(a.run_dir, "work")
    cf = os.path.join(work, f"{a.name}_candidates.npz")
    d = np.load(cf)
    L = PR.place(M, work, a.name)
    S = json.load(open(os.path.join(a.run_dir, f"{a.name}_summary.json")))
    rows = list(__import__("csv").DictReader(open(os.path.join(a.run_dir, f"{a.name}_waters.csv"))))
    xa = L["xyz"][L["idx"]]
    assert len(rows) == len(xa) and all(abs(float(r[c]) - xa[i, k]) < 6e-4 for i, r in enumerate(rows) for k, c in enumerate("xyz")), "the list on file is not this model's list"
    out = outside_numbers(L, d["water_xyz"].astype(np.float64), d["pos_xyz"].astype(np.float64), M["meta"]["tier_cutoffs"], seed_of(a.name))
    out.update({"name": a.name, "note": a.note or "", "summary": S, "model_files": M["meta"]["files_sha256"]})
    os.makedirs(a.out, exist_ok=True)
    json.dump(out, open(os.path.join(a.out, f"outside_{a.name}.json"), "w"), indent=1)
    page = render_outside(a.out)  # before the file is opened: a page that cannot be made must not leave an empty one behind
    open(os.path.join(a.out, "outside.md"), "w").write(page)
    print(page)


def span(vals, pct_of=None):
    v = [100 * x / pct_of for x in vals] if pct_of else list(vals)
    f = (lambda x: f"{x:.1f}") if pct_of else (lambda x: f"{x:,}")  # noqa: E731
    return f(v[0]) if min(v) == max(v) else f"{f(min(v))}-{f(max(v))}"


def verdict(x, others, at_least=False):
    """the word for an expectation `x above each of others`: one function, so the page cannot say one thing and the numbers another"""
    return "holds" if all((x >= o) if at_least else (x > o) for o in others) else "does not hold"


def tiers_below(tiers):
    """the tiers whose share on a deposited water is below that of the same ranks of every random-order list"""
    rate = lambda b, k: b["on_a_water"][k] / max(b["n_at_these_ranks"][k], 1)  # noqa: E731
    return [t for t, b in tiers.items() if b["n"] and all(rate(b, "model") < rate(b, f"random order {j + 1}") for j in range(N_DRAWS))]


def lead(J, key):
    """points (of the deposited cavity waters) by which the model lies above the best of the random orders"""
    return 100 * (J["lists"]["model"][key] - max(J["lists"][f"random order {j + 1}"][key] for j in range(N_DRAWS))) / J["K"]


def ratio(J, key):
    """the model's count over the best of the random orders"""
    return J["lists"]["model"][key] / max(J["lists"][f"random order {j + 1}"][key] for j in range(N_DRAWS))


def smaller_margin(Jx, Jy, key):
    """is the model's margin over the random order smaller on x than on y? Before the runs only "a smaller margin" was written down, not how to
    measure it, so two readings are taken (the difference in points of K, and the ratio) and a word is given only where they agree"""
    words = {verdict(lead(Jy, key), [lead(Jx, key)]), verdict(ratio(Jy, key), [ratio(Jx, key)])}
    return words.pop() if len(words) == 1 else "not decided (the two readings disagree)"


def render_outside(folder):
    """outside.md from every outside_<name>.json of the folder"""
    files = sorted(f for f in os.listdir(folder) if f.startswith("outside_") and f.endswith(".json"))
    L = ["# The stored model on structures outside the five", "",
         "The model of `model/` (networks and second stage trained on all five Complex I structures) run by `scripts/predict.py` on structures it was not trained on. "
         "Their own waters are used for counting only. Written by `scripts/model5.py outside`.", ""]
    for f in files:
        J = json.load(open(os.path.join(folder, f)))
        K, R, S = J["K"], J["lists"], J["summary"]
        ro, rp = [R[f"random order {j + 1}"] for j in range(N_DRAWS)], [R[f"random points {j + 1}"] for j in range(N_DRAWS)]
        L += [f"## {J['name']}" + (f": {J['note']}" if J["note"] else ""), "",
              f"{S['atoms']:,} atoms, {S['cavity_points']:,} cavity points, {S['points_p_0.5_or_more']:,} of them with p >= 0.5; {S['placed']:,} waters placed. "
              f"The deposited model has {J['waters']:,} waters, {K:,} of them in a cavity (K): more than 3.5 A below the surface and 2.4 A from every atom, the places the cavity grid covers. "
              "\"Found\" counts those K; the last three columns count a placed water against every deposited water.", "",
              f"| List | Waters placed | Deposited cavity waters found within 1 A, whole list (% of {K:,}) | In the first {K:,} placed (%) | Of the first {K:,}: on a deposited water | beside one (1-2.4 A) | further away |",
              "|---|---|---|---|---|---|---|"]
        one = lambda r: (f"{r['placed']:,} | {r['found']:,} ({100 * r['found'] / K:.1f}) | {r['found_first_K']:,} ({100 * r['found_first_K'] / K:.1f}) | "  # noqa: E731
                         + " | ".join(f"{c:,}" for c in r["classes_first_K"]))
        many = lambda rr: (f"{span([r['placed'] for r in rr])} | {span([r['found'] for r in rr])} ({span([r['found'] for r in rr], K)}) | "  # noqa: E731
                           f"{span([r['found_first_K'] for r in rr])} ({span([r['found_first_K'] for r in rr], K)}) | "
                           + " | ".join(span([r["classes_first_K"][c] for r in rr]) for c in range(3)))
        L += [f"| the model (order q x p) | {one(R['model'])} |", f"| first stage alone (order p) | {one(R['first stage'])} |",
              f"| the same points in a random order ({N_DRAWS} draws) | {many(ro)} |", f"| random cavity points ({N_DRAWS} draws) | {many(rp)} |", "",
              f"Of all {J['waters']:,} deposited waters, those outside the cavities included (the grid does not cover them), {R['model']['found_of_all_waters']:,} "
              f"({100 * R['model']['found_of_all_waters'] / max(J['waters'], 1):.1f}%) have a placed water within 1 A. "
              f"{R['model']['classes'][1]:,} of the {R['model']['placed']:,} placed waters lie 1-2.4 A from a deposited water: such a water cannot be there together with the deposited one. "
              "It is that water placed off its position, or a wrong one; it is not a new water.", "",
              "| Tier | Ranks | Waters | On a deposited water, % | The same ranks of the random-order lists, % |", "|---|---|---|---|---|"]
        for t, b in J["tiers"].items():
            if b["n"]:
                rnd = [100 * b["on_a_water"][f"random order {j + 1}"] / max(b["n_at_these_ranks"][f"random order {j + 1}"], 1) for j in range(N_DRAWS)]
                L.append(f"| {t} | {b['ranks'][0]:,}-{b['ranks'][1]:,} | {b['n']:,} | {100 * b['on_a_water']['model'] / b['n']:.1f} | {min(rnd):.1f}-{max(rnd):.1f} |")
        m, fs = R["model"], R["first stage"]
        unk = PR.names_text(S["names_the_model_never_saw"])
        below = tiers_below(J["tiers"])
        L += ["", ("- " + (f"Tier {below[0]} lies" if len(below) == 1 else "Tiers " + " and ".join(below) + " lie") + " below the same ranks of every random order: an order that takes the "
                   "likeliest points first leaves the least likely for last. A tier is a part of the order, and here its last part is worse than no order."
                   if below else "- No tier lies below the same ranks of every random order.")]
        L += [f"- Written down before the run: the model finds more deposited cavity waters than each random order, in the whole list and in the first {K:,}. "
              f"Whole list: {m['found']:,} against {span([r['found'] for r in ro])}: {verdict(m['found'], [r['found'] for r in ro])}. "
              f"First {K:,}: {m['found_first_K']:,} against {span([r['found_first_K'] for r in ro])}: {verdict(m['found_first_K'], [r['found_first_K'] for r in ro])}. "
              f"With {N_DRAWS} draws a list no better than a random order would also lie above all of them 1 time in {N_DRAWS + 1}.",
              f"- The second stage's order against the first stage's in the first {K:,}: {m['found_first_K']:,} against {fs['found_first_K']:,} "
              f"(at least as many: {verdict(m['found_first_K'], [fs['found_first_K']], at_least=True)}).",
              f"- Atom or residue names that none of the training structures has: {unk}. "
              f"{S['placed_waters_with_such_an_atom_among_the_10_nearest']:,} of the {S['placed']:,} placed waters have such an atom among their 10 nearest (column `unknown_names`).", ""]
    JS = {J["name"]: J for J in (json.load(open(os.path.join(folder, f))) for f in files)}
    if all(n in JS for n in SMALLER_LEAD):
        x, y = SMALLER_LEAD
        keys = (("whole list", "found"), ("first K", "found_first_K"))
        rox = [JS[x]["lists"][f"random order {j + 1}"]["found"] for j in range(N_DRAWS)]
        L += [f"## {x} against {y}", "",
              f"Written down before the runs: on {x}, which has no structure of its lineage among the training structures, the model lies above the random orders \"by a smaller margin\" than on {y}. "
              "How to measure the margin was not written down, so two readings are given, each against the best of the random orders. "
              "Difference, in points of the deposited cavity waters: " + "; ".join(f"{label} {lead(JS[x], k):+.1f} on {x} against {lead(JS[y], k):+.1f} on {y}" for label, k in keys) + ". "
              "Ratio: " + "; ".join(f"{label} {ratio(JS[x], k):.2f} against {ratio(JS[y], k):.2f}" for label, k in keys) + ". "
              f"Smaller on {x}: " + "; ".join(f"{label} {smaller_margin(JS[x], JS[y], k)}" for label, k in keys) + ". "
              f"The three random orders of {x} alone span {100 * (max(rox) - min(rox)) / JS[x]['K']:.1f} points in the whole list, so a difference of "
              f"{abs(lead(JS[x], 'found') - lead(JS[y], 'found')):.1f} points between the structures says little.", ""]
    L += ["A deposited water counts as found when a placed water lies within 1 A of it. A placed water more than 2.4 A from every deposited water is not thereby wrong: "
          "the deposited models are incomplete, and nothing here tests those waters. The whole lists differ in length, so the first-K columns are the like-for-like comparison.", ""]
    return "\n".join(L)


# ----------------------------------------------------------------------------- check
PUBLISHED = "results_cionly/waters/complex1_waters.csv"


def fold_model(a, E, T, cut, mods=None, leak=False):
    """a model as predict.py reads one, made of the leave-one-out networks of T and T's second stage fitted again:
    the model behind T's published list (ci_only.py score, stage2). leak=True: T's own points among the second stage's rows (a broken copy)"""
    mods = mods or networks(a.runs, "ci_only", T)
    outer = np.load(os.path.join(a.work, "scores", f"{a.labels}_{WHICH}_{ARCH}.npz"))
    nested = np.load(os.path.join(a.work, "scores", f"{a.labels}pair_{WHICH}_{ARCH}.npz"))
    X, lab, _, _, _ = CO.stage2_data(a, PO, E, outer, nested, T, which=WHICH, leak=leak)
    use = (lab == 1) | (lab == 0) | (lab == 2)
    clfs = fit_refits(X[use], (lab[use] == 1).astype(int), range(a.refits))
    return {"dir": None, "meta": {"p_min": 0.5, "inputs": WHICH, "min_sep": MIN_SEP, "tier_cutoffs": cut, "trained_on": [c for c in CI_IDS if c != T]},
            "first": PR.first_list(first_arrays(mods)), "trees": tree_arrays(clfs, X.shape[1])}


def against_published(a, T, L, published=PUBLISHED):
    """what differs between a placed list of T and the published one: the stored second-stage file and the water list on file. [] = the same list"""
    import csv
    Z = np.load(os.path.join(a.work, CO.stage2_file(a.labels, TARGET)))
    bad = []
    if not np.array_equal(L["pool"], Z[f"{T}|pool"]):
        bad.append("the points with p >= 0.5")
    elif float(np.abs(L["q_pool"] - Z[f"{T}|q"]).max()) > 1e-6:
        bad.append(f"q (largest difference {np.abs(L['q_pool'] - Z[f'{T}|q']).max():.1e})")
    if not np.array_equal(L["idx"], Z[f"{T}|i"]):
        bad.append("the placed points of the stored second stage")
    elif float(np.abs(L["score"] - Z[f"{T}|s"]).max()) > 1e-9:
        bad.append("the scores of the stored second stage")
    rows = [r for r in csv.DictReader(open(published)) if r["structure"] == T]
    xa = L["xyz"][L["idx"]]
    if len(rows) != len(xa):
        bad.append(f"{len(xa):,} waters, the list on file has {len(rows):,}")
    else:
        n_xyz = sum(any(abs(float(r[c]) - xa[i, k]) > 6e-4 for k, c in enumerate("xyz")) for i, r in enumerate(rows))
        n_p = sum(r["p"] != f"{L['p'][i]:.4f}" or r["order_score"] != f"{L['score'][i]:.4f}" or int(r["rank"]) != i + 1 for i, r in enumerate(rows))
        bad += [f"{n_xyz:,} positions of the list on file"] if n_xyz else []
        bad += [f"{n_p:,} rows of the list on file in p, score or rank"] if n_p else []
    return bad


def copy_cand(src, dst, name, **change):
    d = dict(np.load(os.path.join(src, f"{name}_candidates.npz")))
    d.update(change)
    np.savez(os.path.join(dst, f"{name}_candidates.npz"), **d)


def broken_model(src, dst, what, rehash=True):
    """a copy of the model folder with one thing changed; rehash: model.json lists the changed file, so only the numbers can show it"""
    import shutil
    shutil.rmtree(dst, ignore_errors=True)
    shutil.copytree(src, dst)
    f1, f2 = dict(np.load(os.path.join(dst, "first_stage.npz"))), dict(np.load(os.path.join(dst, "second_stage.npz")))
    meta = json.load(open(os.path.join(dst, "model.json")))
    t0 = int(f2["tree_start"][int(f2["refit_tree"][0])])
    if what == "weight":
        f1["w3_0"] = f1["w3_0"].copy()
        f1["w3_0"][0, 0] += 0.05
    elif what == "scaling":
        f1["mu1"] = f1["mu1"].copy()
        f1["mu1"][70] += 0.5
    elif what == "baseline":
        f2["baseline"] = f2["baseline"].copy()
        f2["baseline"][min(2, len(f2["baseline"]) - 1)] += 0.01
    elif what == "threshold":
        f2["threshold"] = f2["threshold"].copy()
        f2["threshold"][t0] = 1e9
    elif what == "children":
        f2["left"], f2["right"] = f2["left"].copy(), f2["right"].copy()
        f2["left"][t0], f2["right"][t0] = f2["right"][t0], f2["left"][t0]
    elif what == "leaves":
        lo, hi = int(f2["tree_start"][int(f2["refit_tree"][4])]), int(f2["tree_start"][int(f2["refit_tree"][4]) + 1])
        f2["value"] = f2["value"].copy()
        f2["value"][lo:hi] *= -1
    elif what == "unreached leaf":
        f2["value"] = f2["value"].copy()
        f2["value"][unreached(src)[0]] += 0.5
    elif what == "vocabulary":
        meta["vocab_sha256"] = "0" * 64
    elif what == "p_min":
        meta["p_min"] = 0.9
    elif what == "tier cut-off":
        meta["tier_cutoffs"] = {**meta["tier_cutoffs"], "A": 0.5}
    elif what == "spacing":
        meta["min_sep"] = 1.0
    elif what == "training names":
        meta["training_names"] = {**meta["training_names"], "residue": meta["training_names"]["residue"] + ["NAI"]}
    else:
        raise ValueError(what)
    np.savez_compressed(os.path.join(dst, "first_stage.npz"), **f1)
    np.savez_compressed(os.path.join(dst, "second_stage.npz"), **f2)
    if rehash:
        meta["files_sha256"] = {f: sha(os.path.join(dst, f)) for f in meta["files_sha256"]}
    json.dump(meta, open(os.path.join(dst, "model.json"), "w"), indent=1)
    return dst


def visited(T, X):
    """which nodes of the stored trees the rows X pass through"""
    X, seen = np.asarray(X, np.float64), np.zeros(len(T["value"]), bool)
    for t in range(len(T["tree_start"]) - 1):
        lo = int(T["tree_start"][t])
        node = np.zeros(len(X), np.int64)
        seen[lo] = True
        live = np.flatnonzero(~T["leaf"][lo + node])
        while len(live):
            n = lo + node[live]
            x = X[live, T["feature"][n]]
            node[live] = np.where(np.where(np.isnan(x), T["missing_left"][n], x <= T["threshold"][n]), T["left"][n], T["right"][n])
            seen[lo + node[live]] = True
            live = live[~T["leaf"][lo + node[live]]]
    return seen


def unreached(folder):
    """leaves of the stored trees that no self-test row reaches"""
    T, t = dict(np.load(os.path.join(folder, "second_stage.npz"))), np.load(os.path.join(folder, "selftest.npz"))
    return np.flatnonzero(T["leaf"] & ~visited(T, t["X2"]))


def cmd_check(a):
    import tempfile
    ok, n = True, 0

    def say(name, bad, detail=""):
        nonlocal ok, n
        n += 1
        ok &= not bad
        print(f"{n:2d} [{'ok' if not bad else 'FAIL'}] {name}" + (f" - {bad}" if bad else f" - {detail}" if detail else ""), flush=True)

    def skip(name, how):
        print(f"   [NOT RUN] {name} ({how})", flush=True)

    M = PR.load_model(a.model, test=False)
    cut = M["meta"]["tier_cutoffs"]
    tmp = tempfile.mkdtemp(prefix="model5_")

    # 1 the files: their own self-test, and how much of the trees its rows touch
    bad, st = PR.selftest(M)
    T, t = M["trees"], np.load(os.path.join(a.model, "selftest.npz"))
    seen = visited(T, t["X2"])
    say("model files: the self-test stored with them (the files model.json lists; networks' and trees' outputs on stored rows)", "; ".join(bad),
        f"{st['rows']} rows; networks within {st['networks']:.1e}, trees within {st['second stage']:.1e}; the rows pass through {100 * seen.mean():.0f}% of the {len(seen):,} tree nodes "
        f"({100 * seen[T['leaf']].mean():.0f}% of the leaves); every byte is covered by the file hashes")

    # 2 the stored networks against the Keras files they were taken from, and what they were trained on
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    import keras
    from followup import sig
    worst, bad = 0.0, []
    for k, seed in enumerate(M["meta"]["networks"]["seeds"]):
        base = os.path.join(a.runs_all, "ci_all", ALL, f"{WHICH}_{ARCH}_s{seed}")
        d = np.load(base + ".npz")
        bad += [f"seed {seed}: trained on {list(d['train_pids'])}"] if sorted(d["train_pids"]) != sorted(CI_IDS) else []
        pk = keras.models.load_model(base + ".keras").predict(((t["Z"] - d["mu"]) / d["sd"]).astype(np.float32), verbose=0)[:, 0]
        worst = max(worst, float(np.abs(pk - sig(PR.margins(M["first"][k:k + 1], t["Z"])[0])).max()))
    bad += [f"probabilities differ from Keras by {worst:.1e}"] if worst > 1e-5 else []
    for s in CI_IDS:
        m = json.loads(str(np.load(os.path.join(a.work, a.labels, ALL, f"{s}_points.npz"))["meta"]))
        bad += [f"labels of {s}: held out {m['held_out']}, sources {m['sources']}"] if m["held_out"] or sorted(m["sources"]) != sorted(c for c in CI_IDS if c != s) else []
    say("networks: the stored arrays give the Keras models' probabilities; each was trained on all five structures; the labels hold nothing out", "; ".join(bad),
        f"{len(M['first'])} networks, largest difference {worst:.1e}")

    tn, again = M["meta"]["training_names"], training_names(a.ci_dir)
    atom_types, res_types = PR.C.load_vocab(PR.VOCAB)
    bad = ["the stored names are not those of the five structure files"] if tn != again else []
    bad += ["a training name is outside the vocabulary"] if not (set(tn["atom"]) <= set(atom_types) and set(tn["residue"]) <= set(res_types)) else []
    say("training names: the atom and residue names stored with the model are those read again from the five structure files; the vocabulary holds them all", "; ".join(bad),
        f"{len(tn['atom'])} atom names and {len(tn['residue'])} residue names; the vocabulary holds {len(atom_types)} and {len(res_types)}")

    # 3 the second stage fitted again from the data: the stored trees, node for node
    outer = np.load(os.path.join(a.work, "scores", f"{a.labels}_{WHICH}_{ARCH}.npz"))
    X, y, _ = rows_all(a, outer)
    clfs = fit_refits(X, y, range(a.refits))
    again = tree_arrays(clfs, X.shape[1])
    bad = [k for k in again if not np.array_equal(again[k], T[k])]
    dq = float(np.abs(PR.trees_q(T, X) - sk_q(clfs, X)).max())
    say("second stage: fitted again from the five structures' rows it gives the stored trees; the tree walker gives scikit-learn's q on every row",
        ("arrays differ: " + ", ".join(bad)) if bad else (f"q differs by {dq:.1e}" if dq > 1e-12 else ""),
        f"{len(y):,} rows, {len(T['value']):,} nodes, largest difference in q {dq:.1e}")

    # 4 the path of predict.py is the published pipeline: with the leave-one-out model of a structure it gives that structure's published list
    E = CO.Evidence(a.work, a.features)
    FM = {}
    for s in (CI_IDS if a.equiv == ["all"] else a.equiv):
        FM[s] = fold_model(a, E, s, cut)
        L = PR.place(FM[s], a.features, s)
        say(f"{s}: predict.py's steps with the networks and second stage that never saw it give its published list (stored second stage and {PUBLISHED})",
            "; ".join(against_published(a, s, L)), f"{len(L['idx']):,} waters, {len(L['pool']):,} points with p >= 0.5")
    T0 = next(iter(FM))

    # 5 the inputs built again from the structure file
    if a.rebuild:
        work = os.path.join(tmp, "rebuild")
        os.makedirs(work)
        cf = PR.candidates(os.path.join(a.ci_dir, f"{a.rebuild}.pdb"), a.rebuild, work, a.dowser_dir, say=lambda *x: None)
        new, old = np.load(cf), np.load(os.path.join(a.features, f"{a.rebuild}_candidates.npz"))
        diff = {k: (float(np.abs(new[k].astype(np.float64) - old[k].astype(np.float64)).max()) if new[k].shape == old[k].shape else np.inf) for k in ("xyz", "X", "phys", "water_xyz", "pos_xyz")}
        bad = [f"{k} differs by {v:.1e}" for k, v in diff.items() if v > 0]
        bad += ["a name outside the vocabulary"] if new["unknown"].any() else []
        if a.rebuild not in FM:
            FM[a.rebuild] = fold_model(a, E, a.rebuild, cut)
        bad += against_published(a, a.rebuild, PR.place(FM[a.rebuild], work, a.rebuild))
        PO._P.pop(a.rebuild, None)
        say(f"{a.rebuild}: cavity grid and 75 inputs built again from the PDB file by predict.py equal the training features, and its list from them is the published one",
            "; ".join(bad), f"{len(new['xyz']):,} points, every array identical")
        # the same file with its water records taken out: everything the inputs are made from must be the same
        src, dry = os.path.join(a.ci_dir, f"{a.rebuild}.pdb"), os.path.join(work, f"{a.rebuild}_dry.pdb")
        lines = open(src).read().split("\n")
        keep = [ln for ln in lines if not (ln.startswith(("ATOM  ", "HETATM")) and ln[17:20].strip() in PR.C.WATER_RES)]
        open(dry, "w").write("\n".join(keep))
        ns = SimpleNamespace(grid=PR.GRID["step"], probe=PR.GRID["probe"], depth=PR.GRID["depth"], clear=PR.GRID["clear"])
        full, none = PR.BF.prepare(a.rebuild, src, ns), PR.BF.prepare(a.rebuild, dry, ns)
        clean = []
        for st, tag in ((full[0], "full"), (none[0], "dry")):
            clean.append(os.path.join(work, f"clean_{tag}.pdb"))
            PR.C.write_clean_pdb(st, clean[-1])
        pts = full[3]
        bad = ["the cavity grid"] if not np.array_equal(full[3], none[3]) else []
        bad += ["the environment atoms"] if not np.array_equal(full[2], none[2]) else []
        bad += ["the file Dowser and pdb2pqr read"] if open(clean[0], "rb").read() != open(clean[1], "rb").read() else []
        bad += ["the name codes"] if not np.array_equal(PR.encode(full[0], atom_types, res_types)[0], PR.encode(none[0], atom_types, res_types)[0]) else []
        bad += ["the hydrogen-bond counts"] if not all(np.array_equal(x, y) for x, y in zip(PR.C.hb_counts(pts, full[0]), PR.C.hb_counts(pts, none[0]))) else []
        bad += ["no water was taken out"] if len(keep) == len(lines) or len(none[4]) else []
        say(f"{a.rebuild} with the {len(lines) - len(keep):,} water records taken out of its PDB file: the same cavity grid, environment atoms, name codes, hydrogen-bond counts and "
            "the same file for Dowser and pdb2pqr, which is all the 75 inputs are made from", "; ".join(bad), f"{len(pts):,} points")
    else:
        skip("cavity grid and inputs of one of the five built again from its PDB file", "--rebuild <ID>, 15 to 30 minutes")

    # 6 the water arrays of the inputs file are not read for placing: with them emptied the same list comes out, with no class column
    d0, d1 = os.path.join(tmp, "nowater"), os.path.join(tmp, "withwater")
    n_env = int(json.loads(str(np.load(os.path.join(a.features, f"{T0}_candidates.npz"))["meta"]))["n_atoms_env"])
    for dd, change in ((d0, {"water_xyz": np.zeros((0, 3), np.float32), "pos_xyz": np.zeros((0, 3), np.float32)}), (d1, {})):
        os.makedirs(dd)
        copy_cand(a.features, dd, T0, unknown=np.zeros(n_env, bool), **change)  # the training features carry no `unknown` array: every name is in the vocabulary
    L0, L1 = PR.place(FM[T0], d0, T0), PR.place(FM[T0], d1, T0)
    r0 = PR.rows_of(FM[T0], L0, os.path.join(a.ci_dir, f"{T0}.pdb"), os.path.join(d0, f"{T0}_candidates.npz"))[0]
    r1 = PR.rows_of(FM[T0], L1, os.path.join(a.ci_dir, f"{T0}.pdb"), os.path.join(d1, f"{T0}_candidates.npz"))[0]
    same = np.array_equal(L0["idx"], L1["idx"]) and all({k: v for k, v in x.items() if k not in ("class", "dist_deposited_water")} == y for x, y in zip(r1, r0))
    say(f"{T0} with the water arrays of its inputs file emptied (placing reads the grid and its inputs only): the same waters are placed; the list then has no class column",
        "" if same and "class" not in r0[0] and "class" in r1[0] else "the lists differ, or the class column is wrong", f"{len(r0):,} rows")
    PO._P.pop(T0, None)

    # 7 names outside the vocabulary, and names of the vocabulary that no training structure has
    s = {"is_water": np.array([False, False, False, True]), "atom": np.array(["CA", "QQ9", "O", "O"]), "res": np.array(["ALA", "ALA", "ZZ9", "HOH"])}
    enc, unk, names = PR.encode(s, atom_types, res_types)
    ref = PR.C.encode_env({"is_water": np.array([False, True]), "atom": np.array(["CA", "O"]), "res": np.array(["ALA", "HOH"]), "xyz": np.zeros((2, 3))}, atom_types, res_types)[0]
    ua, ur = max(atom_types.values()) + 1, max(res_types.values()) + 1
    good = (list(unk) == [False, True, True] and names == {"atom": {"QQ9": 1}, "residue": {"ZZ9": 1}} and np.allclose(enc[0], ref[0], atol=0)
            and np.allclose(enc[1, :2], [np.cos(ua), np.sin(ua)]) and np.allclose(enc[2, 2:], [np.sin(ur), np.cos(ur)]) and np.allclose(enc[1, 2:], ref[0, 2:]))
    s2 = {"is_water": np.array([False, False, False, False, True]), "atom": np.array(["CA", "O25", "QQ9", "CA", "O"]), "res": np.array(["ALA", "ALA", "ALA", "NAI", "HOH"])}
    mask, names = PR.never_seen(s2, {"atom": ["CA", "N"], "residue": ["ALA"]})
    good &= list(mask) == [False, True, True, True] and names == {"atom": {"O25": 1, "QQ9": 1}, "residue": {"NAI": 1}}
    lig = [n for n in ("NAI", "ACE") if n in res_types and n not in tn["residue"]]
    good &= bool(lig)  # the case the flag was first blind to: a residue name the vocabulary holds and no training structure has
    say("a name outside the vocabulary gets the number after the last one and is counted; known names keep common.encode_env's codes; an atom is marked when its atom or "
        "residue name is in no training structure, whether the vocabulary holds the name or not [made-up atoms]", "" if good else "wrong", f"in the vocabulary and in no training structure: {', '.join(lig)}")

    # 7b files the reader would misread are stopped or put right [made-up files]
    import gemmi
    g = os.path.join(tmp, "guards")
    os.makedirs(g)
    l1 = "ATOM      1  N   ALA A   1      11.104  13.207   2.100  1.00 20.00           N  "
    l2 = "ATOM      2 HD11 LEU A   1      12.104  13.207   2.100  1.00 20.00              "   # a hydrogen with no element column: read_structure would take it for a heavy atom
    l3 = "ATOM  A0000  CA  ALA A   1      12.560  13.207   2.100  1.00 20.00           C  "   # atom number past 99,999, as gemmi and others write it

    def stopped(f, *x):
        try:
            f(*x)
            return False
        except SystemExit:
            return True

    def made_cif(path, names, n_h=0):
        st, m = gemmi.Structure(), gemmi.Model("1")
        st.cell, st.spacegroup_hm = gemmi.UnitCell(100, 100, 100, 90, 90, 90), "P 1"
        for c, name in enumerate(names):
            ch, r = gemmi.Chain(name), gemmi.Residue()
            r.name, r.seqid = "ALA", gemmi.SeqId(1, " ")
            for k, (nm, el) in enumerate((("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O")) + (("H", "H"),) * n_h):
                at = gemmi.Atom()
                at.name, at.element, at.pos, at.occ, at.b_iso = nm, gemmi.Element(el), gemmi.Position(c * 5.0, k * 1.5, 0), 1, 20
                r.add_atom(at)
            ch.add_residue(r)
            m.add_chain(ch)
        st.add_model(m)
        st.setup_entities()
        st.make_mmcif_document().write_file(path)
        return path

    files = {k: os.path.join(g, k + ".pdb") for k in ("noel", "h36", "plain")}
    for k, lines in (("noel", [l1, l2]), ("h36", [l1, l3]), ("plain", [l1])):
        open(files[k], "w").write("\n".join(lines + ["END"]))
    plain = open(files["plain"], "rb").read()
    good = stopped(PR.checked, files["noel"]) and not stopped(PR.checked, files["plain"])
    good &= PR.numbered(files["h36"]) and [ln[6:11] for ln in open(files["h36"]).read().split("\n")[:2]] == ["    1", "    2"]
    good &= PR.numbered(files["plain"]) is False and open(files["plain"], "rb").read() == plain
    good &= stopped(PR.as_pdb, made_cif(os.path.join(g, "many.cif"), [f"C{c:02d}" for c in range(80)]), g, "many")
    pdb2, chains = PR.as_pdb(made_cif(os.path.join(g, "two.cif"), ["A", "V2", "AL", "B", "C"], n_h=1), g, "two")
    s3 = PR.C.read_structure(pdb2)
    good &= (sorted(chains.values()) == ["AL", "V2"] and all(len(k) == 1 and k not in "ABC" for k in chains) and len(s3["xyz"]) == 20
             and sorted({chains.get(ln[21], ln[21]) for ln in s3["lines"]}) == ["A", "AL", "B", "C", "V2"])
    say("a file the reader would misread is stopped or put right: no element column (stopped), atom numbers past 99,999 (numbered again; a plain file is left as it is), "
        "an mmCIF file with more chains than PDB names (stopped), chain names of two characters (renamed in the working copy, translated back, no atom lost, hydrogens left out) [made-up files]",
        "" if good else "wrong")

    # 8 the counts of the outside page on made-up points
    mk = lambda m, ro, n=10: {"n": n, "on_a_water": {"model": m, **{f"random order {j + 1}": v for j, v in enumerate(ro)}},  # noqa: E731
                              "n_at_these_ranks": {"model": n, **{f"random order {j + 1}": n for j in range(len(ro))}}}
    wat = np.array([[0.0, 0, 0], [10.0, 0, 0], [20.0, 0, 0], [30.0, 0, 0]])
    pts = np.array([[0.9, 0, 0], [11.1, 0, 0], [22.4, 0, 0], [26.0, 0, 0], [50.0, 0, 0]])
    good = (found(wat, pts) == 1 and found(wat[:2], pts[:1]) == 1 and found(wat, pts[1:]) == 0 and classes(wat, pts) == [1, 2, 2] and classes(wat[:0], pts) == [0, 0, 5]
            and found(wat, np.array([[1.0, 0, 0]])) == 1 and classes(wat, np.array([[2.4, 0, 0], [2.41, 0, 0]])) == [0, 1, 1]
            and [PR.tier_of(x, cut) for x in (cut["A"], cut["A"] - 1e-9, cut["B"], cut["C"], cut["C"] - 1e-9)] == list("ABBCD")
            and verdict(5, [4, 3]) == "holds" and verdict(4, [4, 3]) == "does not hold" and verdict(4, [4], at_least=True) == "holds" and verdict(3, [4], at_least=True) == "does not hold"
            and span([3, 3]) == "3" and span([1200, 3]) == "3-1,200" and span([1, 2], 4) == "25.0-50.0"
            and abs(lead({"K": 50, "lists": {"model": {"found": 30}, "random order 1": {"found": 10}, "random order 2": {"found": 20}, "random order 3": {"found": 15}}}, "found") - 20.0) < 1e-12
            and tiers_below({"A": mk(9, [3, 4, 5]), "B": mk(4, [5, 4, 6]), "C": mk(3, [4, 5, 6]), "D": mk(0, [0, 0, 0], n=0)}) == ["C"]
            and PR.names_text({"atom": {}, "residue": {"ZZ9": 2, "AA1": 1}}) == "residue names AA1 (1 atom), ZZ9 (2 atoms)" and PR.names_text({"atom": {}, "residue": {}}) == "none")
    say("counts and words of the outside page: found, the three classes at their limits, tiers at their cut-offs, both verdict words, a tier below every random order (a tie is not below), "
        "the lead over the best random order, the line of unknown names [made-up points]", "" if good else "wrong")

    # 9 the whole count of an outside structure on made-up points, and the page from it
    Lm = {"xyz": np.array([[0.0, 0, 0], [3.0, 0, 0], [6.0, 0, 0], [9.0, 0, 0], [12.0, 0, 0], [15.0, 0, 0]]), "pool": np.array([0, 1, 2, 3]), "idx": np.array([1, 0, 2]),
          "p_all": np.array([0.9, 0.8, 0.7, 0.6, 0.1, 0.1], np.float32), "score": np.array([0.9, 0.5, 0.05])}
    wm = np.array([[3.2, 0, 0], [0.5, 0, 0], [20.0, 0, 0]])
    N = json.loads(json.dumps(outside_numbers(Lm, wm, wm[:2], cut, 1)))
    Rm, Tm = N["lists"], N["tiers"]
    good = (N["K"] == 2 and N["waters"] == 3 and Rm["model"] == {"placed": 3, "found": 2, "found_first_K": 2, "found_of_all_waters": 2, "classes": [2, 0, 1], "classes_first_K": [2, 0, 0]}
            and Rm["first stage"]["placed"] == 4 and Rm["first stage"]["found_first_K"] == 2 and Rm["first stage"]["classes"] == [2, 0, 2]
            and all(Rm[f"random order {j + 1}"]["placed"] == 4 and Rm[f"random order {j + 1}"]["found"] == 2 and Rm[f"random points {j + 1}"]["placed"] == 3 for j in range(N_DRAWS))
            and [Tm[t]["n"] for t in "ABCD"] == [1, 1, 0, 1] and [Tm[t]["on_a_water"]["model"] for t in "ABCD"] == [1, 1, 0, 0] and Tm["D"]["ranks"] == [3, 3])
    dm = os.path.join(tmp, "madeup")
    os.makedirs(dm)
    N.update({"name": "MADE", "note": "", "model_files": {}, "summary": {"atoms": 6, "cavity_points": 6, "points_p_0.5_or_more": 4, "placed": 3, "names_the_model_never_saw": {"atom": {}, "residue": {}},
                                                                    "atoms_with_such_a_name": 0, "placed_waters_with_such_an_atom_among_the_10_nearest": 0}})
    json.dump(N, open(os.path.join(dm, "outside_MADE.json"), "w"))
    page = render_outside(dm)
    good &= ("| the model (order q x p) | 3 | 2 (100.0) | 2 (100.0) | 2 | 0 | 0 |" in page and "| first stage alone (order p) | 4 | 2 (100.0) | 2 (100.0) | 2 | 0 | 0 |" in page
             and "| A | 1-1 | 1 | 100.0 |" in page and "| D | 3-3 | 1 | 0.0 |" in page and "Of all 3 deposited waters" in page and "2 (66.7%) have a placed water within 1 A" in page
             and "0 of the 3 placed waters lie 1-2.4 A" in page and "none of the training structures has: none" in page)
    say("an outside structure counted from start to end and its page [made-up points, counts by hand]: placed, found, first K, all waters, classes, tiers, every list", "" if good else f"wrong: {N['lists']['model']}")
    mkj = lambda k, m, ro: {"K": k, "lists": {"model": {"found": m}, **{f"random order {j + 1}": {"found": v} for j, v in enumerate(ro)}}}  # noqa: E731
    good = (smaller_margin(mkj(100, 60, [30, 30, 30]), mkj(100, 80, [40, 40, 40]), "found").startswith("not decided")  # +30 against +40, but 2.0 against 2.0: a tie is not smaller
            and smaller_margin(mkj(100, 50, [30, 30, 30]), mkj(100, 80, [40, 40, 40]), "found") == "holds"         # +20 against +40, 1.67 against 2.0
            and smaller_margin(mkj(100, 80, [50, 50, 50]), mkj(100, 40, [15, 15, 15]), "found").startswith("not decided")  # +30 against +25, but 1.6 against 2.67
            and smaller_margin(mkj(100, 90, [40, 40, 40]), mkj(100, 60, [30, 30, 30]), "found") == "does not hold")  # +50 against +30, 2.25 against 2.0
    say("\"by a smaller margin\": a word only where the difference and the ratio agree, else not decided [made-up counts]", "" if good else "wrong")

    # 10 the outside pages on file, made again from the folders predict.py wrote
    Mfull = PR.load_model(a.model)
    again = outside_again(a, Mfull, a.out) if os.path.isdir(a.out) else None
    if again is None:
        skip("the numbers and the page of the outside structures made again", f"no run folders under {a.outside_dir}: predict.py on the structures first (run_all.sh)")
    else:
        say(f"{a.out}: every number of the outside structures and the page come out again from the folders predict.py wrote, with the model files of {a.model}", "; ".join(again),
            ", ".join(sorted(f[8:-5] for f in os.listdir(a.out) if f.startswith("outside_") and f.endswith(".json"))))

    if a.tamper:
        print("\nbroken copies (each has to fail):")
        miss = []

        def caught(name, is_caught, by=""):
            print(f"[{'caught' if is_caught else 'NOT CAUGHT'}] {name}" + (f" - {by}" if by and is_caught else ""), flush=True)
            if not is_caught:
                miss.append(name)

        def loads(folder):
            try:
                PR.load_model(folder)
                return ""
            except SystemExit as e:
                return str(e).split("self-test: ", 1)[-1]

        for what, label in (("weight", "one weight of a network changed by 0.05"), ("scaling", "the mean of the Dowser energy in one network's scaling moved by 0.5"),
                            ("baseline", "the baseline of one refit moved by 0.01"), ("threshold", "the first split of a tree moved so that every row goes left"),
                            ("children", "the two branches of a tree's first split swapped"), ("leaves", "the leaf values of one refit's first tree negated"),
                            ("vocabulary", "another vocabulary than the model's")):
            msg = loads(broken_model(a.model, os.path.join(tmp, "broken"), what))
            caught(f"model files: {label} (model.json lists the changed file, so only the numbers can show it)", bool(msg), msg)
        for what, label in (("p_min", "p_min set to 0.9"), ("tier cut-off", "the cut-off of tier A set to 0.5"), ("spacing", "the spacing of placed waters set to 1.0 A"),
                            ("training names", "NAI added to the training names")):
            msg = loads(broken_model(a.model, os.path.join(tmp, "broken"), what))
            caught(f"model.json: {label} (the array files are untouched)", "settings" in msg, msg)
        if again is not None:
            import shutil
            for label, edit in (("one count of an outside structure changed by 1", "json"), ("one digit of outside.md changed", "md")):
                d3 = os.path.join(tmp, "outside_broken")
                shutil.rmtree(d3, ignore_errors=True)
                shutil.copytree(a.out, d3)
                if edit == "json":
                    f = sorted(x for x in os.listdir(d3) if x.startswith("outside_") and x.endswith(".json"))[0]
                    J = json.load(open(os.path.join(d3, f)))
                    J["lists"]["model"]["found"] += 1
                    json.dump(J, open(os.path.join(d3, f), "w"), indent=1)
                    open(os.path.join(d3, "outside.md"), "w").write(render_outside(d3))  # the page follows the changed number: only the recount can show it
                else:
                    t = open(os.path.join(d3, "outside.md")).read()
                    k = next(i for i, c in enumerate(t) if c.isdigit() and i > len(t) // 2)
                    open(os.path.join(d3, "outside.md"), "w").write(t[:k] + str((int(t[k]) + 1) % 10) + t[k + 1:])
                msg = outside_again(a, Mfull, d3)
                caught(f"outside pages: {label}", bool(msg), "; ".join(msg or []))
        if len(unreached(a.model)):
            msg = loads(broken_model(a.model, os.path.join(tmp, "broken"), "unreached leaf", rehash=False))
            caught("model files: a leaf that no self-test row reaches changed by 0.5", "not the file model.json lists" in msg, "by the file hash; the stored rows do not pass through it")
            msg = loads(broken_model(a.model, os.path.join(tmp, "broken"), "unreached leaf"))
            print(f"   [limit] the same leaf with model.json listing the changed file: {'not seen by the stored rows, as expected' if not msg else 'seen: ' + msg}", flush=True)
        else:
            print("   [no case] every leaf is reached by a self-test row", flush=True)

        other = next(c for c in CI_IDS if c != T0)
        L = PR.place({**FM[T0], "first": PR.first_list(first_arrays(networks(a.runs, "ci_only", other)))}, a.features, T0)
        caught(f"{T0} scored by the networks that never saw {other} (they were trained on {T0})", bool(against_published(a, T0, L)), "; ".join(against_published(a, T0, L)[:2]))
        d2 = os.path.join(tmp, "shuffled")
        os.makedirs(d2)
        ph = np.load(os.path.join(a.features, f"{T0}_candidates.npz"))["phys"].copy()
        ph[:, 0] = np.random.default_rng(0).permutation(ph[:, 0])
        copy_cand(a.features, d2, T0, phys=ph)
        L = PR.place(FM[T0], d2, T0)
        PO._P.pop(T0, None)
        caught(f"{T0} with its Dowser energies shuffled among its points", bool(against_published(a, T0, L)), "; ".join(against_published(a, T0, L)[:2]))
        L = PR.place(fold_model(a, E, T0, cut, leak=True), a.features, T0)
        caught(f"{T0}'s second stage fitted with {T0}'s own points among its rows", bool(against_published(a, T0, L)), "; ".join(against_published(a, T0, L)[:2]))
        L = PR.place(FM[T0], a.features, T0)
        import csv
        rows = list(csv.DictReader(open(PUBLISHED)))
        for label, edit in (("one water of the list on file moved by 0.5 A", lambda r: r.update(x=f"{float(r['x']) + 0.5:.3f}")),
                            ("one p of the list on file changed by 0.001", lambda r: r.update(p=f"{float(r['p']) - 0.001:.4f}"))):
            cp = [dict(r) for r in rows]
            edit(next(r for r in cp if r["structure"] == T0 and int(r["rank"]) == 7))
            f = os.path.join(tmp, "published.csv")
            with open(f, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0]))
                w.writeheader()
                w.writerows(cp)
            caught(f"{T0}: {label}", bool(against_published(a, T0, L, f)), "; ".join(against_published(a, T0, L, f)))
        ok &= not miss
        print("broken copies not caught:", "; ".join(miss) if miss else "none")
    import shutil
    shutil.rmtree(tmp, ignore_errors=True)
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["labels", "build", "outside", "check"])
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--base-features", default="data/features_shellhn", help="training points with labels as deposited")
    ap.add_argument("--labels", default="v2")
    ap.add_argument("--runs-all", default="data/runs_model5", help="train.py --splits ci_all (not named runs_cionly_*: ci_only.py selfcheck reads every folder of that name as a held-out run)")
    ap.add_argument("--outside-dir", default="data/outside", help="check: the folders predict.py wrote for the outside structures (<name>_out)")
    ap.add_argument("--runs", default="data/runs_cionly_v2", help="the leave-one-out networks (check)")
    ap.add_argument("--model", default="model")
    ap.add_argument("--refits", type=int, default=5)
    ap.add_argument("--out", default="results_cionly/model5")
    ap.add_argument("--ci-dir", default="/home/user/wang-py/dowsernn/test_data")
    ap.add_argument("--run-dir", default=None, help="outside: the folder predict.py wrote")
    ap.add_argument("--name", default=None, help="outside: name of the structure")
    ap.add_argument("--note", default=None, help="outside: a line on the structure for the page")
    ap.add_argument("--tamper", action="store_true")
    ap.add_argument("--equiv", nargs="*", default=["7R44"], help="check: structures whose published list is made again with their leave-one-out model (all: the five)")
    ap.add_argument("--dowser-dir", default=os.environ.get("DOWSER_DIR"))
    ap.add_argument("--rebuild", default=None, help="check: build the inputs of this structure again from its PDB file (slow)")
    a = ap.parse_args()
    {"labels": cmd_labels, "build": cmd_build, "outside": cmd_outside, "check": cmd_check}[a.cmd](a)
