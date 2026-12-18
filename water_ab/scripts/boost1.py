#!/usr/bin/env python3
"""Gradient boosting in place of the 4-node network of the first stage: how much does the small network leave unused?

One change, the model. For every fold and seed the boosting model gets what the network gets in train.py: the
training points of the fold (final labels, <work>/v2/<fold>), the same validation blocks for early stopping (10% of
the 20 A blocks of each training structure, same generator and seed), the same seeds, the same input codes. Settings
are those of the second stage (position.HGB: at most 300 iterations, learning rate 0.08, other sklearn defaults), not
tuned. Scores are stored as the networks' scores are (seeds x candidate points, log-odds), so placement, the second
stage (ci_only.py stage2 --arch hgb) and the tally run unchanged.

Noise level: each pipeline is trained twice from scratch. Run 1: first-stage seeds 1029-1033, second-stage refits 0-4
(for the network this is the stored final list). Run 2: seeds 1034-1038, refits 5-9. A difference between two
pipelines is called clear only if both runs of one beat both runs of the other, pooled over the five structures, and
the mean difference has that sign in at least four of the five ("both beat both").

Written down before any boosted score existed (commit 2324fde), all at the same number of placed waters:
  P1  first stage alone, 75 inputs: boosting finds more deposited internal waters than the 4-node network.
  P2  whole pipeline: boosting + second stage finds more deposited waters than the final list.
  P3  not at the expense of evidence: the boosted list's map waters found and its share of new waters on a density
      peak are not clearly lower than the final list's (not "both below both").
  P4  70 against 75 inputs: the gap at the first stage is smaller under boosting than under the network (run 1).
  Rule: P2 and P3 hold -> the boosted list is proposed as the new final list (the owner decides; nothing downstream
  is switched here). Otherwise the final list stays.
Without a prediction: the no-energy inputs (70 + 4) with boosting, and the wider 64-32 network beside both.

  fit        boosted first stage -> <work>/scores/<name>_<inputs>_hgb[.s2].npz, <name>pair_..., and what each model
             was trained on -> <work>/boost1/<name>[pair]_<inputs>_hgb[.s2].json
  run        -> <out>/boost.md, boost.json
  selfcheck  the boosted models' training points against the networks' own records, the held-out rule, scores and
             second-stage lists fitted again from the stored files, the tables' rule on made-up numbers; broken copies
"""
import argparse
import json
import os
import sys
import zlib

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ci_only as CO  # noqa: E402
import energy_input as EI  # noqa: E402
import independent as IN  # noqa: E402
from followup import ens_p  # noqa: E402
from train import CI_IDS, block_validation, load_points, load_xyz  # noqa: E402
from train import inputs as train_inputs  # noqa: E402

MODEL = "hgb"
PER_ATOM, N_NAME = 7, 4  # the 70 inputs: for each of the 10 nearest atoms, 4 numbers that encode its atom and residue name, then 3 of distances and angles (common.z_descriptors)
NETWORK_INPUTS = ("A", "B", "Apdab")  # input codes that a stored 4-node network exists for
NET1, BOOST1 = "first stage: 4-node network, 75 inputs", "first stage: gradient boosting, 75 inputs"
FINAL, BOOST = "final list: 4-node network + second stage", "boosted list: gradient boosting + second stage"
REFIT = "final list, only its second stage fitted again (same first stage as run 1)"
CHANCE = "no model: candidate points in random order, 2.4 Å apart"
N_DRAWS = 3
GEO = "first stage: gradient boosting, only the 30 distance and angle numbers of the 70 inputs"
NAMES = "first stage: gradient boosting, only the 40 atom- and residue-name numbers of the 70 inputs"
FIRST = [  # label, run 1, run 2 (None: trained once)
    (NET1, "scores:v2_B_h4", "scores:v2_B_h4.s2"),
    (BOOST1, "scores:v2_B_hgb", "scores:v2_B_hgb.s2"),
    ("first stage: 64-32 network, 75 inputs", "scores:v2_B_h64-32", None),
    ("first stage: 4-node network, 70 inputs", "scores:v2_A_h4", None),
    ("first stage: gradient boosting, 70 inputs", "scores:v2_A_hgb", None),
    ("first stage: 64-32 network, 70 inputs", "scores:v2_A_h64-32", None),
    ("first stage: 4-node network, 70 + 4 inputs (no Dowser energy)", "scores:v2_Apdab_h4", None),
    ("first stage: gradient boosting, 70 + 4 inputs (no Dowser energy)", "scores:v2_Apdab_hgb", None),
    (GEO, "scores:v2_Ag_hgb", None), (NAMES, "scores:v2_An_hgb", None)]
WHOLE = [
    (FINAL, "stage2:stage2_v2_rest", "stage2:stage2_v2.h4.s2_rest_s5"),
    (BOOST, "stage2:stage2_v2.hgb_rest", "stage2:stage2_v2.hgb.s2_rest_s5"),
    (REFIT, "stage2:stage2_v2_rest_s5", None),
    ("control: the boosted list's second stage trained on shuffled labels", "stage2:stage2_v2.hgb_rest_shuffled", None),
    ("no-energy list: 4-node network + second stage", "stage2:stage2_v2-Apdab_rest", None),
    ("no-energy list, boosted: gradient boosting + second stage", "stage2:stage2_v2-Apdab.hgb_rest", None)]
A70 = ("first stage: 4-node network, 70 inputs", "first stage: gradient boosting, 70 inputs")
METRICS = [("found", "n_int", "deposited internal waters found"), ("map_found", "n_map", "map waters found"), ("new_density", "new", "new waters on a density peak")]
SPLIT = ["both lists", "only the final list", "only the boosted list", "neither"]


# ----------------------------------------------------------------------------- the boosted first stage
def inputs(X, phys, which):
    """train.py's input codes, and two more that split the 70 inputs: Ag = distances and angles only, An = atom and residue names only"""
    if which in ("Ag", "An"):
        name = (np.arange(X.shape[1]) % PER_ATOM) < N_NAME
        return X[:, name if which == "An" else ~name]
    return train_inputs(X, phys, which)


def settings():
    from position import HGB
    return dict(HGB, early_stopping=True)  # stops on the validation points handed to fit(): the network's validation blocks


def fold_points(folder):
    pid, X, phys, y = load_points(folder)
    return pid, X, phys, y, load_xyz(folder)


def masks(pid, xyz, split, fold, train_ids, seed):
    """training and validation points of a fold and seed, picked exactly as train.py picks them for the network"""
    va = block_validation(pid, xyz, train_ids, np.random.default_rng([seed, zlib.crc32(f"{split}{fold}".encode())]))
    return np.isin(pid, train_ids) & ~va, va


def fit(Z, y, tr, va, seed):
    from sklearn.ensemble import HistGradientBoostingClassifier
    return HistGradientBoostingClassifier(random_state=seed, **settings()).fit(Z[tr], y[tr], X_val=Z[va], y_val=y[va])


_C = {}


def cand_inputs(features, pid, which):
    if pid not in _C:
        c = np.load(os.path.join(features, f"{pid}_candidates.npz"))
        _C[pid] = (c["X"], c["phys"])
    return inputs(*_C[pid], which)


def fold_scores(a, split, held, which, seeds, extra=None):
    """log-odds of the candidate points of the held-out structures, one row per seed, and what each model was trained on.
    extra: a folder whose points are added to the training points (the self-check's broken copy)"""
    fold, train_ids = CO.fold_name(held), [c for c in CI_IDS if c not in held]
    folder = os.path.join(a.work, a.labels, fold)
    pid, X, phys, y, xyz = fold_points(folder)
    assert not set(pid) & set(held) and set(pid) == set(train_ids), (fold, sorted(set(pid)))  # the fold's folder holds no point of a held-out structure
    if extra is not None:
        pe, Xe, phe, ye, xe = extra
        pid, X, phys, y, xyz = np.concatenate([pid, pe]), np.vstack([X, Xe]), np.vstack([phys, phe]), np.concatenate([y, ye]), np.vstack([xyz, xe])
        train_ids = train_ids + sorted(set(pe))
    Z, M, prov = inputs(X, phys, which), {T: [] for T in held}, []
    for seed in seeds:
        tr, va = masks(pid, xyz, split, fold, train_ids, seed)
        m = fit(Z, y, tr, va, seed)
        for T in held:
            M[T].append(m.decision_function(cand_inputs(a.features, T, which)))
        prov.append({"split": split, "fold": fold, "seed": int(seed), "inputs": which, "train_pids": sorted(set(pid[tr]) | set(pid[va])), "n_train": int(tr.sum()), "n_val": int(va.sum()),
                     "n_water": int(y[tr].sum()), "iterations": int(m.n_iter_), "train_accuracy": float(m.score(Z[tr], y[tr])), "val_accuracy": float(m.score(Z[va], y[va]))})
    return {T: np.stack(M[T]).astype(np.float32) for T in held}, prov


def cmd_fit(a):
    os.makedirs(os.path.join(a.work, "scores"), exist_ok=True)
    os.makedirs(os.path.join(a.work, "boost1"), exist_ok=True)
    tag = MODEL + (".s2" if a.seed_set == 2 else "")
    seeds = CO.arch_seeds(tag)[1]
    for which in a.inputs:
        for split, name, folds in (("ci_only", a.name, [h for h in CO.HELD if len(h) == 1]), ("ci_pair", a.name + "pair", [h for h in CO.HELD if len(h) == 2])):
            if split not in a.splits:
                continue
            out, prov = {}, []
            for held in folds:
                M, pv = fold_scores(a, split, held, which, seeds)
                out.update({(T if len(held) == 1 else f"{T}@{CO.fold_name(held)}"): m for T, m in M.items()})
                prov += pv
            np.savez(os.path.join(a.work, "scores", f"{name}_{which}_{tag}.npz"), **out)
            json.dump({"settings": settings(), "labels": a.labels, "models": prov}, open(os.path.join(a.work, "boost1", f"{name}_{which}_{tag}.json"), "w"), indent=1)
            print(f"{name} {which} {tag}: {len(prov)} models, {len(out)} structure x fold sets scored; iterations {np.mean([p['iterations'] for p in prov]):.0f} on average, "
                  f"accuracy on the training points {100 * np.mean([p['train_accuracy'] for p in prov]):.1f}%, on the validation blocks {100 * np.mean([p['val_accuracy'] for p in prov]):.1f}%", flush=True)


# ----------------------------------------------------------------------------- tables
def verdict(a, b):
    """values of pipeline b against pipeline a, one value per training run: +1 every run of b above every run of a, -1 every run below, 0 otherwise"""
    return 1 if min(b) > max(a) else -1 if max(b) < min(a) else 0


def pct(r, num, den):
    return 100.0 * r[num] / r[den] if r[den] else float("nan")


def compare(R, la, lb, num, den):
    """pipeline lb against la on one measure: the runs' values, the verdict (both runs beat both), the structures where lb's mean is above or below la's,
    and `clear`: the verdict only if the mean difference has its sign in at least four of the five structures (the rule of the module text), else 0"""
    va, vb = [pct(r["total"], num, den) for r in R[la]], [pct(r["total"], num, den) for r in R[lb]]
    mean = lambda lab, p: float(np.mean([pct(r["by_structure"][p], num, den) for r in R[lab]]))  # noqa: E731
    v, above, below = verdict(va, vb), [p for p in CI_IDS if mean(lb, p) > mean(la, p)], [p for p in CI_IDS if mean(lb, p) < mean(la, p)]
    cnt = lambda lab, key: [int(r["total"][key]) for r in R[lab]]  # noqa: E731
    return {"a": va, "b": vb, "difference_of_means": float(np.mean(vb) - np.mean(va)), "verdict": v, "structures_b_above_a": above, "structures_b_below_a": below,
            "clear": int(v if len(above if v == 1 else below) >= 4 else 0), "nearest_runs": float(min(vb) - max(va) if v >= 0 else max(vb) - min(va)),
            "by_structure": {p: [mean(la, p), mean(lb, p)] for p in CI_IDS},
            "counts": {"a": cnt(la, num), "b": cnt(lb, num), "of_a": cnt(la, den), "of_b": cnt(lb, den),
                       "by_structure": {p: {"a": [int(r["by_structure"][p][num]) for r in R[la]], "b": [int(r["by_structure"][p][num]) for r in R[lb]], "of": int(R[la][0]["by_structure"][p][den])} for p in CI_IDS}}}


def random_list(xyz, n, rng):
    """n candidate points in random order, 2.4 Å apart: the list of a model that knows nothing"""
    acc = []
    for i in rng.permutation(len(xyz)):
        if not acc or ((xyz[acc] - xyz[i]) ** 2).sum(1).min() > CO.MIN_SEP ** 2:
            acc.append(int(i))
            if len(acc) == n:
                break
    return np.array(acc)


def chance_rows(E, N):
    return [(lambda by: {"total": CO.total(by), "by_structure": {p: {k: by[p][k] for k in CO.SUMS} for p in CI_IDS}})(
        {p: CO.tally(E, p, random_list(E.cand[p]["xyz"].astype(np.float64), N[p], np.random.default_rng([d, zlib.crc32(p.encode())]))) for p in CI_IDS}) for d in range(N_DRAWS)]


def network_loss(a, folds=None, seeds=None):
    """What the 4-node networks (75 inputs, run 1) were trained on, measured on each network's own validation blocks. Keras keeps the two raw outputs of a softmax
    layer and hands them to binary_crossentropy as two separate yes/no outputs, so the loss that training and early stopping see is not the cross-entropy of the
    output probability p. Returns, per network: the best validation loss its training run recorded, that loss recomputed from the two raw outputs, the
    cross-entropy of p, and the cross-entropy of p with its log-odds halved."""
    runs, out = os.path.join(os.path.dirname(a.runs), f"runs_cionly_{a.name}"), []
    ce = lambda t, q: float(-(t * np.log(np.clip(q, 1e-7, 1)) + (1 - t) * np.log(np.clip(1 - q, 1e-7, 1))).mean())  # noqa: E731
    sce = lambda t, x: np.maximum(x, 0) - x * t + np.log1p(np.exp(-np.abs(x)))  # noqa: E731  cross-entropy of a yes/no output from its raw value
    for held in folds or [h for h in CO.HELD if len(h) == 1]:
        fold, train_ids = CO.fold_name(held), [c for c in CI_IDS if c not in held]
        if not os.path.exists(os.path.join(runs, "ci_only", fold, f"B_h4_s{CO.SEEDS[0]}.keras")):
            continue
        pid, X, phys, y, xyz = fold_points(os.path.join(a.work, a.labels, fold))
        Z = inputs(X, phys, "B")
        for seed in seeds or CO.SEEDS:
            d, W = CO.model(runs, "ci_only", fold, "B", "h4", seed)
            va = masks(pid, xyz, "ci_only", fold, train_ids, seed)[1]
            z = (np.maximum(((Z[va] - d["mu"]) / d["sd"]).astype(np.float32) @ W[0][0] + W[0][1], 0) @ W[1][0] + W[1][1]).astype(np.float64)  # the two raw outputs, before the softmax
            t, lo = (y[va] == 1).astype(np.float64), z[:, 0] - z[:, 1]  # p = softmax(z)[0] = sigmoid(lo)
            out.append({"fold": fold, "seed": int(seed), "n_val": int(va.sum()), "recorded": float(d["val_loss"].min()), "two_raw_outputs": float(0.5 * (sce(t, z[:, 0]) + sce(1 - t, z[:, 1])).mean()),
                        "of_p": ce(t, CO.sig(lo)), "of_p_log_odds_halved": ce(t, CO.sig(0.5 * lo)), "mean_abs_sum_of_raw_outputs": float(np.abs(z.sum(1)).mean()), "mean_abs_log_odds": float(np.abs(lo).mean())})
    return out


def found_log_odds_mean(E, a, src, N):
    """deposited internal waters found when the five models are averaged in log-odds instead of in p (does the overconfident p change the first-stage list?)"""
    z = np.load(os.path.join(a.work, "scores", src.split(":", 1)[1] + ".npz"))
    return int(sum(CO.tally(E, p, CO.cut(CO.placed_list(E.cand[p]["xyz"], CO.sig(z[p].astype(np.float64).mean(0)).astype(np.float32)), n=N[p]))["found"] for p in CI_IDS))


def single_found(E, a, src, N, k):
    """deposited internal waters found by the list of one model alone (seed number k of a score file), cut to the common number"""
    z = np.load(os.path.join(a.work, "scores", src.split(":", 1)[1] + ".npz"))
    return int(sum(CO.tally(E, p, CO.cut(CO.placed_list(E.cand[p]["xyz"], CO.sig(z[p][k].astype(np.float32)).astype(np.float32)), n=N[p]))["found"] for p in CI_IDS))


def found_split(E, pid, a, b, pts):
    xyz = E.cand[pid]["xyz"]
    fa, fb = EI.found(xyz[a], pts), EI.found(xyz[b], pts)
    return dict(zip(SPLIT, (int((fa & fb).sum()), int((fa & ~fb).sum()), int((~fa & fb).sum()), int((~fa & ~fb).sum()))))


def cmd_run(a):
    E = CO.Evidence(a.work, a.features)
    rows = [(lab, [s for s in (s1, s2) if s and CO.there(a, s)]) for lab, s1, s2 in FIRST + WHOLE]
    rows = [(lab, srcs) for lab, srcs in rows if srcs]
    L = {(lab, k): CO.load_list(E, a, s) for lab, srcs in rows for k, s in enumerate(srcs)}
    N = {p: min([CO.N_REF[p]] + [len(ll[p][0]) for ll in L.values()]) for p in CI_IDS}  # a list shorter than the common number: every list is cut to its length there
    C = {key: {p: CO.cut(ll[p], n=N[p]) for p in CI_IDS} for key, ll in L.items()}
    res = {"placed": sum(N.values()), "placed_by_structure": N, "reference_placed": dict(CO.N_REF), "sources": {lab: srcs for lab, srcs in rows},
           "list_lengths": {lab: [{p: int(len(L[(lab, k)][p][0])) for p in CI_IDS} for k in range(len(srcs))] for lab, srcs in rows}}
    R = {}
    for lab, srcs in rows:
        R[lab] = []
        for k in range(len(srcs)):
            by = {p: CO.tally(E, p, C[(lab, k)][p]) for p in CI_IDS}
            R[lab].append({"total": CO.total(by), "by_structure": {p: {k_: by[p][k_] for k_ in CO.SUMS} for p in CI_IDS}})
    res["rows"] = R
    res["chance"] = chance_rows(E, N)
    two = lambda lab: lab in R and len(R[lab]) == 2  # noqa: E731
    res["single_models"] = {lab: [single_found(E, a, src, N, k) for k in range(len(CO.SEEDS))] for lab, src in ((NET1, FIRST[0][1]), (BOOST1, FIRST[1][1])) if lab in R}
    if NET1 in R:
        os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
        nl = network_loss(a)
        if nl:
            res["network_loss"] = {"networks": nl, "found_p_mean": int(R[NET1][0]["total"]["found"]), "found_log_odds_mean": found_log_odds_mean(E, a, FIRST[0][1], N)}
    res["run_to_run"] = {lab: {name: {"points": abs(pct(R[lab][0]["total"], num, den) - pct(R[lab][1]["total"], num, den)), "waters": abs(R[lab][0]["total"][num] - R[lab][1]["total"][num])}
                               for num, den, name in METRICS} for lab in R if two(lab)}
    res["run_to_run_by_structure"] = {lab: {p: abs(R[lab][0]["by_structure"][p]["found"] - R[lab][1]["by_structure"][p]["found"]) for p in CI_IDS} for lab in R if two(lab)}
    # the predictions
    if two(NET1) and two(BOOST1):
        c = compare(R, NET1, BOOST1, "found", "n_int")
        res["P1"] = dict(c, holds=bool(c["clear"] == 1))
        res["first_stage_evidence"] = {name: compare(R, NET1, BOOST1, num, den) for num, den, name in METRICS[1:]}  # not part of a prediction: said beside P1
    if two(FINAL) and two(BOOST):
        c = compare(R, FINAL, BOOST, "found", "n_int")
        res["P2"] = dict(c, holds=bool(c["clear"] == 1))
        c3 = {name: compare(R, FINAL, BOOST, num, den) for num, den, name in METRICS[1:]}
        res["P3"] = {"measures": c3, "holds": bool(all(c["verdict"] != -1 for c in c3.values()))}
        res["rule_met"] = bool(res["P2"]["holds"] and res["P3"]["holds"])
    if all(lab in R for lab in A70 + (NET1, BOOST1)):
        g = lambda l75, l70: pct(R[l75][0]["total"], "found", "n_int") - pct(R[l70][0]["total"], "found", "n_int")  # noqa: E731
        res["P4"] = {"gap_network": g(NET1, A70[0]), "gap_boosting": g(BOOST1, A70[1])}
        res["P4"]["holds"] = bool(res["P4"]["gap_boosting"] < res["P4"]["gap_network"])
    # where the two lists differ (run 1 of each), with the same pipeline trained twice as the yardstick
    if FINAL in R and BOOST in R:
        xyz = {p: E.cand[p]["xyz"] for p in CI_IDS}
        ap = lambda ka, kb: np.sum([IN.apart(xyz[p], C[ka][p], C[kb][p], L[kb][p][0]) for p in CI_IDS], 0).tolist()  # noqa: E731
        res["apart"] = {"the final list's waters, against the boosted list": ap((FINAL, 0), (BOOST, 0)), "the boosted list's waters, against the final list": ap((BOOST, 0), (FINAL, 0))}
        if two(FINAL):
            res["apart"]["yardstick: the final list, against the same pipeline trained again (run 2)"] = ap((FINAL, 0), (FINAL, 1))
        if two(BOOST):
            res["apart"]["yardstick: the boosted list, against the same pipeline trained again (run 2)"] = ap((BOOST, 0), (BOOST, 1))
        res["found_split"] = {name: {k: sum(found_split(E, p, C[(FINAL, 0)][p], C[(BOOST, 0)][p], pts(p))[k] for p in CI_IDS) for k in SPLIT}
                              for name, pts in (("deposited internal waters", lambda p: E.cand[p]["pos"]), ("map waters", lambda p: E.S[p]["map_waters"]))}
        # waters by the Dowser energy of their site, found by each list (does a stronger first stage lean on the energy more or less?)
        en = {p: np.load(os.path.join(a.features, f"{p}_candidates.npz"))["phys"][:, 0].astype(np.float64) for p in CI_IDS}
        res["bins"], res["by_site_energy"] = EI.BIN_NAMES, {}
        labs = [lab for lab in (FINAL, BOOST, "no-energy list: 4-node network + second stage", "no-energy list, boosted: gradient boosting + second stage") if lab in R]
        for name, pts_of in (("deposited internal waters", lambda p: E.cand[p]["pos"]), ("map waters", lambda p: E.S[p]["map_waters"])):
            se = {p: EI.site_energy(xyz[p], en[p], pts_of(p)) for p in CI_IDS}
            fd = {lab: {p: EI.found(xyz[p][C[(lab, 0)][p]], pts_of(p)) for p in CI_IDS} for lab in labs}
            res["by_site_energy"][name] = [{"n": sum(int(((se[p] > lo) & (se[p] <= hi)).sum()) for p in CI_IDS),
                                            "found": {lab: sum(int(fd[lab][p][(se[p] > lo) & (se[p] <= hi)].sum()) for p in CI_IDS) for lab in labs}} for lo, hi in EI.BINS]
    for f in sorted(os.listdir(os.path.join(a.work, "boost1"))) if os.path.isdir(os.path.join(a.work, "boost1")) else []:
        pv = json.load(open(os.path.join(a.work, "boost1", f)))["models"]
        res.setdefault("models", {})[f[:-5]] = {"n": len(pv), "iterations": float(np.mean([p["iterations"] for p in pv])), "train_accuracy": float(100 * np.mean([p["train_accuracy"] for p in pv])),
                                                "val_accuracy": float(100 * np.mean([p["val_accuracy"] for p in pv])), "n_train": [int(min(p["n_train"] for p in pv)), int(max(p["n_train"] for p in pv))]}
    os.makedirs(a.out, exist_ok=True)
    json.dump(res, open(os.path.join(a.out, "boost.json"), "w"), indent=1)
    write_md(a, res)


def cell(r, num, den, chance=False):
    return f"{pct(r, num, den):.1f}%" + (f" ({100 * r['chance_density']:.0f}%)" if chance else "")


def chance_pct(res, num, den, p=None):
    return float(np.mean([pct(r["total"] if p is None else r["by_structure"][p], num, den) for r in res["chance"]]))


def table(res, labels):
    out = ["| | deposited internal waters found | map waters found | new waters on a density peak (chance) | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |", "|---|---|---|---|---|---|---|---|---|"]
    if "chance" in res:
        ch = res["chance"]
        rng = lambda num, den: f"{chance_pct(res, num, den):.1f}% ({min(pct(r['total'], num, den) for r in ch):.1f} to {max(pct(r['total'], num, den) for r in ch):.1f})"  # noqa: E731
        out.append(f"| {CHANCE} (mean and range of {len(ch)} draws) | {rng('found', 'n_int')} | {rng('map_found', 'n_map')} | {chance_pct(res, 'new_density', 'new'):.1f}% ({100 * np.mean([r['total']['chance_density'] for r in ch]):.0f}%) | "
                   + " | ".join(f"{chance_pct(res, 'found', 'n_int', p):.1f}%" for p in CI_IDS) + " |")
    for lab in labels:
        if lab not in res["rows"]:
            continue
        for k, r in enumerate(res["rows"][lab]):
            name = lab + (f", run {k + 1}" if len(res["rows"][lab]) == 2 else "")
            out.append(f"| {name} | {cell(r['total'], 'found', 'n_int')} | {cell(r['total'], 'map_found', 'n_map')} | {cell(r['total'], 'new_density', 'new', True)} | "
                       + " | ".join(cell(r["by_structure"][p], "found", "n_int") for p in CI_IDS) + " |")
    return out


def waters_table(res, pairs):
    """deposited internal waters found, in waters, by structure: run 1 / run 2 of each pipeline"""
    R = res["rows"]
    n = {p: R[pairs[0][0]][0]["by_structure"][p]["n_int"] for p in CI_IDS}
    out = ["| deposited internal waters found, run 1 / run 2 | " + " | ".join(f"{p} (of {n[p]:,})" for p in CI_IDS) + f" | all (of {sum(n.values()):,}) |", "|---|" + "---|" * 6]
    for la, lb in pairs:
        for lab in (la, lb):
            out.append(f"| {lab} | " + " | ".join(" / ".join(f"{r['by_structure'][p]['found']:,}" for r in R[lab]) for p in CI_IDS) + " | " + " / ".join(f"{r['total']['found']:,}" for r in R[lab]) + " |")
        c = compare(R, la, lb, "found", "n_int")["counts"]
        out.append("| difference of the means | " + " | ".join(f"{np.mean(c['by_structure'][p]['b']) - np.mean(c['by_structure'][p]['a']):+.1f}" for p in CI_IDS) + f" | {np.mean(c['b']) - np.mean(c['a']):+.1f} |")
    return out


def mean_diff(c, p=None):
    """difference of the two pipelines' mean counts (b - a), in waters: pooled, or in structure p"""
    k = c["counts"] if p is None else c["counts"]["by_structure"][p]
    return float(np.mean(k["b"]) - np.mean(k["a"]))


def says(c):
    """the page's rule in words: clear needs both runs beating both AND that sign in at least four of the five structures"""
    k = len(c["structures_b_above_a"] if c["verdict"] == 1 else c["structures_b_below_a"])
    if c["verdict"] == 0:
        return "not clear: the runs overlap"
    way, word = ("above", "higher") if c["verdict"] == 1 else ("below", "lower")
    return f"clear: both runs {way} both, {word} in {k} of 5 structures" if c["clear"] else f"not clear: both runs {way} both, but {word} in only {k} of 5 structures"


def write_md(a, res):
    R = res["rows"]
    n_int, n_map = R[NET1][0]["total"]["n_int"], R[NET1][0]["total"]["n_map"]
    cut_note = "" if res["placed_by_structure"] == res["reference_placed"] else (
        " A list is shorter than the usual number in " + ", ".join(f"{p} ({res['placed_by_structure'][p]:,} against {res['reference_placed'][p]:,})" for p in CI_IDS if res["placed_by_structure"][p] != res["reference_placed"][p])
        + "; every list is cut to that length there, so the numbers of this page differ slightly from the other pages'.")
    L = ["# A stronger first stage: gradient boosting in place of the 4-node network", "",
         "One change, the model of the first stage. The boosting model gets the network's training points, validation blocks and seeds, with settings taken from the second stage and not tuned. "
         f"Every list is cut to the same number of placed waters, structure by structure ({res['placed']:,} over the five structures).{cut_note} "
         f"Deposited internal waters: {n_int:,}. Map waters (peaks of the own map with no deposited water within 2.4 Å): {n_map:,}. \"New\" waters lie more than 2.4 Å from every deposited water; "
         "chance in the peak column is the same test on random cavity points at the same distance from the protein. The first row of each table is a list made with no model at all.", "",
         "Each pipeline was trained twice from scratch (run 1 and run 2: other seeds for the first stage, other refits of the second). A difference is called clear only if both runs of one pipeline "
         "beat both runs of the other and the mean difference has that sign in at least four of the five structures. A boosting model's seed changes only which blocks of points are held back "
         "for validation (10%); a network's seed also changes its starting weights and the order of its batches.", ""]
    L += ["## What it says", ""] + summary(res) + [""]
    L += ["## 1. First stage alone", "", "The five columns on the right are deposited internal waters found, by structure.", ""] + table(res, [lab for lab, _, _ in FIRST]) + [""]
    if "models" in res:
        m = res["models"].get("v2_B_hgb")
        if m:
            L += [f"The boosting models stop after {m['iterations']:.0f} iterations on average, at {m['train_accuracy']:.1f}% of the training points right and {m['val_accuracy']:.1f}% of the validation blocks "
                  f"({m['n_train'][0]:,} to {m['n_train'][1]:,} training points per model).", ""]
    if "single_models" in res and len(res["single_models"]) == 2:
        sm = res["single_models"]
        L += ["Each first-stage list above is the average of five models. One model alone, run 1, finds " + "; ".join(f"{', '.join(f'{x:,}' for x in sm[lab])} ({lab.split(': ')[1].split(',')[0]})" for lab in (NET1, BOOST1))
              + f" of the {n_int:,} deposited waters; the averages find {R[NET1][0]['total']['found']:,} and {R[BOOST1][0]['total']['found']:,}.", ""]
    L += ["## 2. Whole pipeline: first and second stage", ""] + table(res, [lab for lab, _, _ in WHOLE]) + [""]
    if "list_lengths" in res and FINAL in R and BOOST in R:
        ln = lambda lab: sum(res["list_lengths"][lab][0].values())  # noqa: E731
        L += [f"Whole lists before the cut (every water with a first-stage p of 0.5 or more, 2.4 Å apart): {ln(FINAL):,} waters in the final list, {ln(BOOST):,} in the boosted list (run 1).", ""]
    L += ["## 3. The predictions", "", "Written down before any boosted score existed (commit 2324fde).", "", "| | what was predicted | result | holds |", "|---|---|---|---|"]
    fm = lambda v: " and ".join(f"{x:.1f}%" for x in v)  # noqa: E731
    if "P1" in res:
        c = res["P1"]
        L.append(f"| P1 | first stage alone, 75 inputs: boosting finds more deposited waters than the 4-node network | {fm(c['b'])} against {fm(c['a'])} ({says(c)}) | {'yes' if c['holds'] else 'no'} |")
    if "P2" in res:
        c = res["P2"]
        L.append(f"| P2 | whole pipeline: the boosted list finds more deposited waters than the final list | {fm(c['b'])} against {fm(c['a'])} ({says(c)}) | {'yes' if c['holds'] else 'no'} |")
        c3 = res["P3"]["measures"]
        L.append("| P3 | the boosted list is not lower in both runs (\"both below both\") on map waters found or on new waters on a density peak | " + "; ".join(f"{name}: {fm(c['b'])} against {fm(c['a'])} ({says(c)})" for name, c in c3.items())
                 + f" | {'yes' if res['P3']['holds'] else 'no'} |")
    if "P4" in res:
        L.append(f"| P4 | 70 against 75 inputs: the gap at the first stage is smaller under boosting | {res['P4']['gap_boosting']:.1f} points under boosting, {res['P4']['gap_network']:.1f} under the network (run 1) | {'yes' if res['P4']['holds'] else 'no'} |")
    if "rule_met" in res:
        L += ["", "Rule: the boosted list is proposed as the new final list only if P2 and P3 hold. " + ("Both hold as written: it is proposed; the switch is the owner's decision and nothing downstream was changed."
                                                                                                      if res["rule_met"] else "They do not both hold: the final list stays.")]
    if "P1" in res and "P2" in res:
        L += ["", "The same results in waters, which is what the by-structure clause turns on:", ""] + waters_table(res, [(NET1, BOOST1), (FINAL, BOOST)])
    if "run_to_run" in res:
        rr = res["run_to_run"]
        L += ["", "Difference between run 1 and run 2 of the same pipeline (one pair of runs each, so a rough size, not a spread):", "",
              "| | " + " | ".join(name for _, _, name in METRICS) + " | deposited waters found, by structure (waters) |", "|---|---|---|---|---|"]
        L += [f"| {lab} | " + " | ".join(f"{rr[lab][name]['points']:.1f} points ({rr[lab][name]['waters']:,} waters)" for _, _, name in METRICS) + " | "
              + ", ".join(f"{p} {res['run_to_run_by_structure'][lab][p]}" for p in CI_IDS) + " |" for lab in rr]
    if "network_loss" in res:
        nl = res["network_loss"]["networks"]
        m = lambda k: float(np.mean([x[k] for x in nl]))  # noqa: E731
        L += ["", "## 3b. What the network's loss is", "",
              "A side finding of the review of this page, about the network and not about boosting. The network ends in a softmax over two outputs and is trained with binary cross-entropy, as in the group's training script. "
              "Keras keeps the two raw outputs of the softmax layer and gives them to that loss as two separate yes/no outputs. Training and early stopping therefore never see the output probability p, "
              "and the log-odds of p come out twice as large as they should be.", "",
              f"| on each network's own validation blocks, mean of {len(nl)} networks (75 inputs, run 1) | cross-entropy |", "|---|---|",
              f"| best validation loss recorded by the training run | {m('recorded'):.4f} |", f"| the same loss recomputed from the two raw outputs | {m('two_raw_outputs'):.4f} |",
              f"| cross-entropy of the output probability p | {m('of_p'):.4f} |", f"| cross-entropy of p with its log-odds halved | {m('of_p_log_odds_halved'):.4f} |", "",
              f"The two raw outputs are mirror images (their sum is {m('mean_abs_sum_of_raw_outputs'):.2f} on average, against log-odds of {m('mean_abs_log_odds'):.1f}), which is why halving works. "
              "It also means the training itself is sound: with mirrored outputs, the loss it sees is the proper cross-entropy of a probability with half the log-odds. Only the reported p is too extreme. "
              f"The order of the points under one network and the p ≥ 0.5 line do not change. Averaging the five networks in log-odds instead of in p moves the first-stage tally from "
              f"{res['network_loss']['found_p_mean']:,} to {res['network_loss']['found_log_odds_mean']:,} deposited waters found. So this is not the reason for the gap to boosting. "
              "Not tested: what a corrected p does to the second stage, which orders waters by q × p. "
              "Every probability these networks report is overconfident by this factor. Whether the group's own Keras version behaves the same was not checked."]
    if "apart" in res:
        tot = res["placed"]
        L += ["", "## 4. Where the two lists differ", "", "Run 1 of each pipeline. The same pipeline trained again is the yardstick: as a rule of thumb, two pipelines are not expected to agree better than one pipeline agrees with its own retraining.", "",
              "| | " + " | ".join(IN.APART) + " |", "|---|" + "---|" * len(IN.APART)]
        for name, v in res["apart"].items():
            L.append(f"| {name} | " + " | ".join(f"{x:,} ({100 * x / tot:.1f}%)" for x in v) + " |")
        L += ["", "| | " + " | ".join(SPLIT) + " |", "|---|---|---|---|---|"]
        for name, v in res["found_split"].items():
            L.append(f"| {name}, found by | " + " | ".join(f"{v[k]:,}" for k in SPLIT) + " |")
        labs = list(res["by_site_energy"]["map waters"][0]["found"])
        for name, rows in res["by_site_energy"].items():
            L += ["", f"{name[0].upper() + name[1:]} found, by the best Dowser energy within 1 Å of the water (kcal/mol):", "", "| site energy | waters | " + " | ".join(labs) + " |", "|---|---|" + "---|" * len(labs)]
            L += [f"| {b} | {r['n']:,} | " + " | ".join(f"{r['found'][lab]:,} ({100 * r['found'][lab] / r['n']:.1f}%)" if r["n"] else "–" for lab in labs) + " |" for b, r in zip(res["bins"], rows)]
    open(os.path.join(a.out, "boost.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def summary(res):
    """the opening bullets, each built from the numbers of the tables"""
    R, out = res["rows"], []
    f = lambda lab, k=0: pct(R[lab][k]["total"], "found", "n_int")  # noqa: E731
    two = lambda v: f"{v[0]:.1f}% and {v[1]:.1f}%"  # noqa: E731
    floor = chance_pct(res, "found", "n_int") if "chance" in res else None
    other = lambda cs: " ".join(f"{name[0].upper() + name[1:]}: {two(c_['b'])} against {two(c_['a'])} ({says(c_)})." for name, c_ in cs.items())  # noqa: E731
    if "P1" in res:
        c = res["P1"]
        low, rr1 = [p for p in CI_IDS if p not in c["structures_b_above_a"]], res["run_to_run_by_structure"]
        out.append(f"- **First stage alone (P1):** boosting finds {two(c['b'])} of the deposited internal waters in its two runs, the 4-node network {two(c['a'])} ({says(c)}). "
                   + ("P1 holds." if c["holds"] else "P1 as written asked for four structures, so it does not hold.")
                   + (" Boosting is not higher in " + " and ".join(f"{p} ({mean_diff(c, p):+.1f} waters on average; two runs of the same model differ by up to {max(rr1[NET1][p], rr1[BOOST1][p])} there)" for p in low) + "." if low else "")
                   + f" Pooled, the gain is {mean_diff(c):+.0f} waters ({c['difference_of_means']:+.1f} points); the nearest runs are {c['nearest_runs'] * c['counts']['of_a'][0] / 100:.0f} waters apart. "
                   + other(res.get("first_stage_evidence", {})))
        if "single_models" in res and len(res["single_models"]) == 2:
            sm = res["single_models"]
            out.append(f"- **Part of that gain comes with the five-model average:** one model alone finds {min(sm[NET1]):,} to {max(sm[NET1]):,} (network) and {min(sm[BOOST1]):,} to {max(sm[BOOST1]):,} (boosting) of the deposited waters, "
                       f"{np.mean(sm[BOOST1]) - np.mean(sm[NET1]):+.0f} on average; the five-model lists find {R[NET1][0]['total']['found']:,} and {R[BOOST1][0]['total']['found']:,}, {R[BOOST1][0]['total']['found'] - R[NET1][0]['total']['found']:+,}. Both are averaged the same way (run 1).")
    if "P2" in res:
        c, c3 = res["P2"], res["P3"]["measures"]
        up = min(c["structures_b_above_a"], key=lambda p: mean_diff(c, p)) if c["structures_b_above_a"] else None
        rr = res.get("run_to_run_by_structure", {})
        run_wins = [sum(R[BOOST][k]["by_structure"][p]["found"] > R[FINAL][k]["by_structure"][p]["found"] for p in CI_IDS) for k in range(2)]
        txt = (f"- **Whole pipeline (P2, P3):** the boosted list finds {two(c['b'])}, the final list {two(c['a'])} ({says(c)}; {c['difference_of_means']:+.1f} points, {mean_diff(c):+.0f} waters on average"
               + "".join(f"; lower in {p}: {c['by_structure'][p][1]:.1f}% against {c['by_structure'][p][0]:.1f}%" for p in CI_IDS if p not in c["structures_b_above_a"]) + "). ")
        if up is not None:
            txt += (f"The smallest of the {len(c['structures_b_above_a'])} gains is {up}'s: {mean_diff(c, up):+.1f} waters on average, less than the two runs of either pipeline differ there "
                    f"({rr[FINAL][up]} and {rr[BOOST][up]} waters)" + (f"; fitting only the final list's second stage again moves {up} by {abs(R[REFIT][0]['by_structure'][up]['found'] - R[FINAL][0]['by_structure'][up]['found'])} waters" if REFIT in R else "")
                    + f". Run by run, the boosted list is higher in {run_wins[0]} of 5 structures in run 1 and {run_wins[1]} of 5 in run 2. ")
        out.append(txt + other(c3))
        ln = lambda lab: sum(res["list_lengths"][lab][0].values())  # noqa: E731
        p1 = res.get("P1")
        out.append("- **Rule:** " + ("P2 and P3 hold as written, so by the rule set beforehand the boosted list qualifies as the new final list. It has not been switched: that is the owner's decision, and nothing downstream was changed. "
                                     "Its files are in `results_cionly/waters/` (`*_boost*`). The evidence is thin, for three reasons. With two runs per pipeline, \"both above both\" alone turns up one time in six when there is no difference. "
                                     + (f"P2's by-structure clause rests on {up} ({mean_diff(c, up):+.1f} waters). " if up is not None else "")
                                     + (f"And pooled, the gain is larger at the first stage ({mean_diff(p1):+.0f} waters), where P1 fails on the by-structure clause, than after the second stage ({mean_diff(c):+.0f} waters), where P2 holds. " if p1 and not p1["holds"] else "")
                                     + f"Before the cut the boosted list is also shorter: {ln(BOOST):,} waters with a first-stage p of 0.5 or more against {ln(FINAL):,}."
                                     if res["rule_met"] else "P2 and P3 do not both hold, so the final list stays."))
    if "P4" in res:
        w70 = "first stage: 64-32 network, 70 inputs"
        share = f" Above that floor the network gets {100 * (f(A70[0]) - floor) / (f(A70[1]) - floor):.0f}% of what boosting gets." if floor is not None else ""
        out.append(f"- **The network reads less from the 70 inputs than boosting does (P4 holds by a wide margin).** From the 70 inputs alone boosting finds {f(A70[1]):.1f}% of the deposited waters and the 4-node network {f(A70[0]):.1f}%"
                   + (f" (a 64-32 network: {f(w70):.1f}%)" if w70 in R else "") + (f"; a list made with no model finds {floor:.1f}%." if floor is not None else ".") + share
                   + f" The five physics inputs add {res['P4']['gap_network']:.1f} points to the network's first stage and {res['P4']['gap_boosting']:.1f} to the boosted one. These rows were trained once; the gap is far larger than any run-to-run difference on this page.")
    if GEO in R and NAMES in R:
        w70, w75 = "first stage: 64-32 network, 70 inputs", "first stage: 64-32 network, 75 inputs"
        out.append(f"- **Where that information sits (no prediction was made):** neither half of the 70 inputs is enough alone. Boosting finds {f(GEO):.1f}% from the 30 distance and angle numbers, "
                   f"{f(NAMES):.1f}% from the 40 numbers that encode the neighbours' atom and residue names, and {f(A70[1]):.1f}% from both. Why the network reads less was open when this page was written: no network had been trained on either half. "
                   "One guess, not tested on this page: each name enters as the cosine and sine of an index number, which a tree can single out and a small network may not "
                   "(tested afterwards, with networks on each half and the names as one input each: `results_cionly/names/names.md`)."
                   + (f" Against it: the 64-32 network, which should read such a code more easily, finds only {R[w70][0]['total']['found'] - R[A70[0]][0]['total']['found']} waters more than the 4-node network ({f(w70):.1f}% against {f(A70[0]):.1f}%)." if w70 in R else ""))
    ne = ("first stage: 4-node network, 70 + 4 inputs (no Dowser energy)", "first stage: gradient boosting, 70 + 4 inputs (no Dowser energy)", "no-energy list: 4-node network + second stage", "no-energy list, boosted: gradient boosting + second stage")
    if all(lab in R for lab in ne):
        g = lambda lab, num, den, k=0: pct(R[lab][k]["total"], num, den)  # noqa: E731
        out.append(f"- **Without Dowser's energy (no prediction was made, one run each):** first stage {f(ne[1]):.1f}% with boosting against {f(ne[0]):.1f}% with the network; with the second stage {f(ne[3]):.1f}% against {f(ne[2]):.1f}%. "
                   f"On deposited waters the boosted no-energy list is level with the final list ({f(FINAL):.1f}% and {f(FINAL, 1):.1f}%) except in 6YJ4 "
                   f"({pct(R[ne[3]][0]['by_structure']['6YJ4'], 'found', 'n_int'):.1f}% against {pct(R[FINAL][0]['by_structure']['6YJ4'], 'found', 'n_int'):.1f}%); "
                   f"on map waters ({g(ne[3], 'map_found', 'n_map'):.1f}% against {g(FINAL, 'map_found', 'n_map'):.1f}% and {g(FINAL, 'map_found', 'n_map', 1):.1f}%) and on new waters on a density peak "
                   f"({g(ne[3], 'new_density', 'new'):.1f}% against {g(FINAL, 'new_density', 'new'):.1f}% and {g(FINAL, 'new_density', 'new', 1):.1f}%) it is "
                   + ("below both runs of the final list." if g(ne[3], 'map_found', 'n_map') < min(g(FINAL, 'map_found', 'n_map', k) for k in (0, 1)) and g(ne[3], 'new_density', 'new') < min(g(FINAL, 'new_density', 'new', k) for k in (0, 1)) else "not below both runs of the final list on both."))
    w, sh = "first stage: 64-32 network, 75 inputs", "control: the boosted list's second stage trained on shuffled labels"
    if w in R:
        out.append(f"- **A wider network does not do it:** the 64-32 network finds {f(w):.1f}% at the first stage with 75 inputs (4-node: {f(NET1):.1f}%).")
    if sh in R and BOOST1 in R and BOOST in R:
        out.append(f"- **Control:** the boosted list's second stage trained on shuffled labels finds {f(sh):.1f}% (boosted first stage alone {f(BOOST1):.1f}%, boosted list {f(BOOST):.1f}%).")
    if "apart" in res:
        ap, tot = res["apart"], res["placed"]
        v = ap["the final list's waters, against the boosted list"]
        y = [(k, x) for k, x in ap.items() if k.startswith("yardstick")]
        out.append(f"- **Mostly the same sites:** {100 * v[0] / tot:.1f}% of the final list's waters have a boosted-list water within 1 Å and {100 * (v[0] + v[1]) / tot:.1f}% within 2.4 Å"
                   + ("; " + "; ".join(f"{k.split(': ')[1].split(',')[0]} against its own retraining: {100 * x[0] / tot:.1f}% and {100 * (x[0] + x[1]) / tot:.1f}%" for k, x in y) if y else "") + ".")
    if "network_loss" in res:
        nl = res["network_loss"]["networks"]
        m = lambda k: float(np.mean([x[k] for x in nl]))  # noqa: E731
        out.append(f"- **Side finding, about the network: its p is overconfident.** Keras trains a two-output softmax with binary cross-entropy on the two raw outputs, not on p, so the log-odds of p are twice what they should be: "
                   f"on the networks' own validation blocks the cross-entropy of p is {m('of_p'):.3f}, and {m('of_p_log_odds_halved'):.3f} with the log-odds halved (the loss training saw: {m('recorded'):.3f}; mean of {len(nl)} networks). "
                   f"The training itself is sound (the two raw outputs mirror each other, so the loss it sees is a proper one for half the log-odds); only the reported p is too extreme. "
                   f"The order of points under one network and the p ≥ 0.5 line are not affected, and averaging the five networks in log-odds instead of p moves the tally by {abs(res['network_loss']['found_log_odds_mean'] - res['network_loss']['found_p_mean'])} waters, "
                   "so this is not the reason for the gap to boosting. Not tested: what a corrected p does to the second stage, which orders waters by q × p (section 3b).")
    if "run_to_run" in res and FINAL in res["run_to_run"] and BOOST in res["run_to_run"]:
        rr = res["run_to_run"]
        out.append("- **Run-to-run differences (one pair of runs per pipeline):** " + "; ".join(f"{name}: {rr[FINAL][name]['waters']:,} waters between the final pipeline's runs, {rr[BOOST][name]['waters']:,} between the boosted pipeline's"
                                                                                              for _, _, name in METRICS[:2])
                   + ". Neither pipeline is the steadier one on every measure (table in section 3).")
    out.append("- **Limits:** the boosting settings were not tuned; a tuned model may find more. Two runs per pipeline give a rough noise level, not a distribution. "
               "A boosted first stage is not a neural network; the manuscript describes a network.")
    return out


# ----------------------------------------------------------------------------- self-check
def cmd_selfcheck(a):
    ok = True

    def say(what, good, detail=""):
        nonlocal ok
        ok &= bool(good)
        print(("PASS  " if good else "FAIL  ") + what + (": " + detail if detail else ""), flush=True)

    # 1. the rule on made-up numbers
    say("verdict: both runs above both / both below / overlapping", verdict([1, 2], [3, 4]) == 1 and verdict([3, 4], [1, 2]) == -1 and verdict([1, 3], [2, 4]) == 0 and verdict([1, 2], [2, 3]) == 0)
    mk = lambda v: {"total": {"found": v, "n_int": 100}, "by_structure": {p: {"found": v / 5 + (i == 0), "n_int": 20} for i, p in enumerate(CI_IDS)}}  # noqa: E731
    c = compare({"a": [mk(50), mk(52)], "b": [mk(53), mk(55)]}, "a", "b", "found", "n_int")
    say("compare on made-up rows: values, verdict, structures", c["a"] == [50.0, 52.0] and c["b"] == [53.0, 55.0] and c["verdict"] == 1 and len(c["structures_b_above_a"]) == 5 and abs(c["difference_of_means"] - 3.0) < 1e-9)
    c = compare({"a": [mk(50), mk(54)], "b": [mk(53), mk(55)]}, "a", "b", "found", "n_int")
    say("broken copy caught: overlapping runs are not called clear", c["verdict"] == 0 and c["clear"] == 0 and says(c).startswith("not clear"))
    mk3 = lambda v, up: {"total": {"found": v, "n_int": 100}, "by_structure": {p: {"found": 10 + (1 if i < up else -1), "n_int": 20} for i, p in enumerate(CI_IDS)}}  # noqa: E731
    base = [{"total": {"found": 50, "n_int": 100}, "by_structure": {p: {"found": 10, "n_int": 20} for p in CI_IDS}}] * 2
    c4, c3 = (compare({"a": base, "b": [mk3(53, up), mk3(55, up)]}, "a", "b", "found", "n_int") for up in (4, 3))
    say("compare on made-up rows: both runs above both and higher in 4 of 5 structures is clear", c4["verdict"] == 1 and c4["clear"] == 1 and says(c4).startswith("clear"))
    say("broken copy caught: both runs above both but higher in only 3 of 5 structures is not called clear", c3["verdict"] == 1 and c3["clear"] == 0 and says(c3).startswith("not clear"))
    cm = compare({"b": base, "a": [mk3(53, 4), mk3(55, 4)]}, "a", "b", "found", "n_int")
    say("compare on made-up rows: the other way round (both below both, lower in 4 of 5) is clear the other way", cm["verdict"] == -1 and cm["clear"] == -1 and "below" in says(cm) and says(cm).startswith("clear"))
    rl = random_list(np.random.default_rng(0).random((4000, 3)) * 40, 300, np.random.default_rng(1))
    pts = (np.random.default_rng(0).random((4000, 3)) * 40)[rl]
    say("a list with no model: the asked number of points, none repeated, all more than 2.4 Å apart", len(rl) == 300 == len(set(rl.tolist())) and cKDTree(pts).query(pts, k=2)[0][:, 1].min() > CO.MIN_SEP)
    # 2. every boosted model: trained on the fold's training structures only, on the points the network of the same fold and seed was trained on
    import glob
    files = sorted(glob.glob(os.path.join(a.work, "boost1", "*.json")))
    say("provenance files of the boosted models are there", bool(files))
    cache = {}
    for f in files:
        name, which, tag = os.path.basename(f)[:-5].split("_")
        split, seeds = "ci_pair" if name.endswith("pair") else "ci_only", CO.arch_seeds(tag)[1]
        pv, bad, n_net, worst_mu, wrong_seed = json.load(open(f))["models"], [], 0, 0.0, None
        S = np.load(os.path.join(a.work, "scores", os.path.basename(f)[:-5] + ".npz"))
        folds = [h for h in CO.HELD if len(h) == (2 if split == "ci_pair" else 1)]
        if len(pv) != len(folds) * len(seeds) or {(p["fold"], p["seed"]) for p in pv} != {(CO.fold_name(h), s) for h in folds for s in seeds}:
            bad.append("folds or seeds")
        if set(S.files) != {(T if len(h) == 1 else f"{T}@{CO.fold_name(h)}") for h in folds for T in h}:
            bad.append("structure x fold sets of the score file")
        for p in pv:
            held = p["fold"].split("_")
            if set(p["train_pids"]) & set(held) or set(p["train_pids"]) != set(CI_IDS) - set(held) or p["inputs"] != which:
                bad.append(f"{p['fold']} s{p['seed']}: training structures")
            folder = os.path.join(a.work, a.labels, p["fold"])
            if folder not in cache:
                cache[folder] = fold_points(folder)
            pid, Xf, phf, _, xyz = cache[folder]
            tr, va = masks(pid, xyz, split, p["fold"], sorted(set(CI_IDS) - set(held)), p["seed"])
            if (int(tr.sum()), int(va.sum())) != (p["n_train"], p["n_val"]):
                bad.append(f"{p['fold']} s{p['seed']}: number of training or validation points")
            net = os.path.join(os.path.dirname(a.runs), f"runs_cionly_{name}", split, p["fold"], f"{which}_h4_s{p['seed']}.npz")
            if os.path.exists(net):  # the network of the same fold, seed and inputs: what its training run recorded
                d = np.load(net)
                n_net += 1
                if (int(d["n_train"]), int(d["n_val"])) != (p["n_train"], p["n_val"]) or set(d["train_pids"]) != set(p["train_pids"]):
                    bad.append(f"{p['fold']} s{p['seed']}: not the network's training and validation points")
                # the very same points, not only as many: the mean of every input over the training points, which the network's run stored
                Zf = inputs(Xf, phf, which)
                gap = float(np.abs(Zf[tr].mean(0) - d["mu"]).max())
                worst_mu = max(worst_mu, gap)
                if gap > 1e-4:
                    bad.append(f"{p['fold']} s{p['seed']}: the training points' input means differ from the network's by {gap:.2g}")
                if wrong_seed is None:  # broken copy, once per file: the split of another seed must not pass for this network's
                    tr2, va2 = masks(pid, xyz, split, p["fold"], sorted(set(CI_IDS) - set(held)), p["seed"] + 1)
                    wrong_seed = (float(np.abs(Zf[tr2].mean(0) - d["mu"]).max()), int(tr2.sum()), int(d["n_train"]))
        say(f"{os.path.basename(f)[:-5]}: {len(pv)} boosted models, none trained or validated on a held-out structure; training and validation points recomputed from the fold's stored set; "
            f"{n_net} of them held against the record of the network with the same fold, seed and inputs (number of points, and the input means over the training points: largest difference {worst_mu:.1e})",
            not bad and (n_net > 0 or which not in NETWORK_INPUTS), "; ".join(bad[:3]))
        if wrong_seed is not None:
            say(f"broken copy caught: {os.path.basename(f)[:-5]}, the split of the next seed does not pass for the network's training points", wrong_seed[0] > 1e-3,
                f"input means differ by up to {wrong_seed[0]:.2g}; {wrong_seed[1]:,} training points against {wrong_seed[2]:,}")
    # 3. stored scores fitted again from the stored training sets: one seed of every fold of every file (the seed moves on from fold to fold, so every seed is used);
    #    all candidate points of every structure x fold set
    E = CO.Evidence(a.work, a.features)
    for f in files:
        name, which, tag = os.path.basename(f)[:-5].split("_")
        split, seeds = "ci_pair" if name.endswith("pair") else "ci_only", CO.arch_seeds(tag)[1]
        S = np.load(os.path.join(a.work, "scores", os.path.basename(f)[:-5] + ".npz"))
        folds = [h for h in CO.HELD if len(h) == (2 if split == "ci_pair" else 1)]
        worst, n_sets = 0.0, 0
        for i, h in enumerate(folds):
            M, _ = fold_scores(a, split, h, which, [seeds[i % len(seeds)]])
            worst = max([worst] + [float(np.abs(M[T][0] - S[T if len(h) == 1 else f"{T}@{CO.fold_name(h)}"][i % len(seeds)]).max()) for T in h])
            n_sets += len(h)
        say(f"scores {os.path.basename(f)[:-5]}: one seed of each of the {len(folds)} folds fitted again from the stored training set ({n_sets} structure x fold sets, seeds {seeds[0]}-{seeds[-1]} in turn)",
            worst < 1e-4, f"largest difference in log-odds {worst:.1e}")
        held = ("7R44",) if split == "ci_only" else ("7O71", "6YJ4")
        k = 2
        if (name, which, tag) == ("v2", "B", MODEL):
            # the model's own seed: with the same training and validation points another seed gives the same model, so "another seed" means another draw of the validation blocks
            fold_, train_ids_ = CO.fold_name(held), [c for c in CI_IDS if c not in held]
            pid_, X_, ph_, y_, xyz_ = fold_points(os.path.join(a.work, a.labels, fold_))
            tr_, va_ = masks(pid_, xyz_, split, fold_, train_ids_, seeds[k])
            m_ = fit(inputs(X_, ph_, which), y_, tr_, va_, 4242).decision_function(cand_inputs(a.features, held[0], which))
            say("a boosting model's own seed changes nothing once the training and validation points are fixed (so its two runs differ by the draw of the validation blocks)",
                float(np.abs(m_ - S[held[0]][k]).max()) < 1e-4, f"largest difference in log-odds with seed 4242 in place of {seeds[k]}: {np.abs(m_ - S[held[0]][k]).max():.1e}")
            # broken copies: (a) the held-out structure's own labelled points among the training points; (b) the scores held against another fold's model
            T = held[0]
            other = next(c for c in CI_IDS if c != T)
            pe, Xe, phe, ye, xe = fold_points(os.path.join(a.work, a.labels, other))
            own = pe == T
            Mb, _ = fold_scores(a, split, held, which, [seeds[k]], extra=(pe[own], Xe[own], phe[own], ye[own], xe[own]))
            diff = float(np.abs(Mb[T][0] - S[T][k]).max())
            wat = cKDTree(E.cand[T]["xyz"]).query(E.cand[T]["pos"])[1]
            say(f"broken copy caught: {T}'s own labelled points among the training points of its fold", diff > 1.0,
                f"log-odds differ by up to {diff:.1f}; mean p at {T}'s deposited waters {CO.sig(Mb[T][0][wat]).mean():.3f} against {CO.sig(S[T][k][wat]).mean():.3f} stored")
            m_wrong = fit_other(a, split, (other,), which, seeds[k], T)
            say("broken copy caught: scores held against the model of another fold", float(np.abs(m_wrong - S[T][k]).max()) > 1.0, f"log-odds differ by up to {np.abs(m_wrong - S[T][k]).max():.1f}")
    # 4. second stage on the boosted scores: fitted again with made-up waters in place of the structure's own; a leak must show
    import position as PO
    same = lambda z, T, pool, q, acc: bool(np.array_equal(pool, z[f"{T}|pool"]) and np.abs(q - z[f"{T}|q"]).max() < 1e-5 and np.array_equal(acc, z[f"{T}|i"]))  # noqa: E731
    for f, s0, shuffle in (("stage2_v2.hgb_rest.npz", 0, False), ("stage2_v2.hgb.s2_rest_s5.npz", 5, False), ("stage2_v2.h4.s2_rest_s5.npz", 5, False), ("stage2_v2-Apdab.hgb_rest.npz", 0, False)):
        if not os.path.exists(os.path.join(a.work, f)):
            continue
        z = np.load(os.path.join(a.work, f))
        nm, which, tag = CO.stage2_first(f[len("stage2_"):-4])
        outer, nested = np.load(os.path.join(a.work, "scores", f"{nm}_{which}_{tag}.npz")), np.load(os.path.join(a.work, "scores", f"{nm}pair_{which}_{tag}.npz"))
        for T in (("8OM1", "6YJ4") if f == "stage2_v2.hgb_rest.npz" else ("7ZMB",)):
            xyz = E.cand[T]["xyz"]
            made_up = xyz[np.random.default_rng(0).choice(len(xyz), len(E.cand[T]["water"]), replace=False)]
            X, lab, pool, XT, p = CO.stage2_data(a, PO, E, outer, nested, T, wat_T=made_up, which=which)
            q, acc = CO.stage2_fit(xyz, X, lab, pool, XT, p, "rest", range(s0, s0 + a.refits), shuffle)[:2]
            say(f"{f} fitted again for {T} with made-up waters in place of its own: the stored q and the stored list", same(z, T, pool, q, acc), f"largest difference in q {np.abs(q - z[f'{T}|q']).max():.1e}")
            if f == "stage2_v2.hgb_rest.npz" and T == "6YJ4":
                X, lab, pool, XT, p = CO.stage2_data(a, PO, E, outer, nested, T, leak=True, which=which)
                q, acc = CO.stage2_fit(xyz, X, lab, pool, XT, p, "rest", range(a.refits))[:2]
                n = min(CO.N_REF[T], len(acc), len(z[f"{T}|i"]))
                say(f"broken copy caught: a second stage trained with {T}'s own points and waters among its rows", not same(z, T, pool, q, acc),
                    f"q differs by up to {np.abs(q - z[f'{T}|q']).max():.2f}; deposited waters found at the cut {CO.tally(E, T, acc[:n])['found']} against {CO.tally(E, T, z[f'{T}|i'][:n])['found']} stored")
    # 5. the tables against the stored files and against the other pages
    jf = os.path.join(a.out, "boost.json")
    if os.path.exists(jf):
        res = json.load(open(jf))
        R, N = res["rows"], res["placed_by_structure"]
        cj = json.load(open(os.path.join(os.path.dirname(a.out.rstrip("/")), "cionly.json")))
        ref = {lab: cj["groups"][g]["models"][m][CO.MODE]["total"] for lab, (g, m) in ((NET1, CO.FINAL1), (FINAL, CO.FINAL2))}
        if N == res["reference_placed"]:
            for lab in (NET1, FINAL):
                say(f"{lab}, run 1: the row of cionly.json", all(R[lab][0]["total"][k] == ref[lab][k] for k in CO.SUMS), f"deposited found {R[lab][0]['total']['found']} of {R[lab][0]['total']['n_int']}")
        else:
            say("the lists are cut shorter than the usual number, so the rows are not held against cionly.json", True, str({p: N[p] for p in CI_IDS if N[p] != res["reference_placed"][p]}))
        bad = []
        for lab, runs in R.items():
            for k, r in enumerate(runs):
                ll = CO.load_list(E, a, res["sources"][lab][k])
                by = {p: CO.tally(E, p, CO.cut(ll[p], n=N[p])) for p in CI_IDS}
                t = CO.total(by)
                if any(t[k_] != r["total"][k_] for k_ in CO.SUMS) or t["placed"] != sum(N.values()) or any(by[p][k_] != r["by_structure"][p][k_] for p in CI_IDS for k_ in CO.SUMS):
                    bad.append(f"{lab} run {k + 1}")
        say(f"every row of the tables tallied again from its stored list ({sum(len(v) for v in R.values())} rows), each with {sum(N.values()):,} waters", not bad, "; ".join(bad))
        # the same two columns counted with no function of the pipeline: every pair of distances written out, a water found if a listed point lies within 1 Å
        def own(src, key):
            lo = hi = 0
            ll = CO.load_list(E, a, src)
            for p in CI_IDS:
                pts = (E.cand[p]["pos"] if key == "found" else E.S[p]["map_waters"]).astype(np.float64)
                x = E.cand[p]["xyz"][ll[p][0][:N[p]]].astype(np.float64)
                d2 = np.concatenate([((pts[i:i + 500, None, :] - x[None, :, :]) ** 2).sum(-1).min(1) for i in range(0, len(pts), 500)]) if len(pts) else np.zeros(0)
                lo, hi = lo + int((d2 <= (CO.MATCH_R - 1e-6) ** 2).sum()), hi + int((d2 <= (CO.MATCH_R + 1e-6) ** 2).sum())
            return lo, hi
        bad, n_own = [], 0
        for lab, runs in R.items():
            for k, r in enumerate(runs):
                for key in ("found", "map_found"):
                    lo, hi = own(res["sources"][lab][k], key)
                    n_own += 1
                    if not lo <= r["total"][key] <= hi:
                        bad.append(f"{lab} run {k + 1} {key}: {r['total'][key]} against {lo}")
        say(f"deposited and map waters found, counted again with plain distances and no function of the pipeline ({n_own} numbers)", not bad, "; ".join(bad[:3]))
        if FINAL in R and BOOST in R:
            lo, hi = own(res["sources"][BOOST][0], "found")
            say("broken copy caught: the boosted list's own count does not pass for the final list's row", not lo <= R[FINAL][0]["total"]["found"] <= hi, f"{lo} against {R[FINAL][0]['total']['found']}")
        if "chance" in res:
            ch = chance_rows(E, N)
            say(f"the list with no model: {N_DRAWS} draws made again give the stored rows", all(c["total"][k_] == r["total"][k_] for c, r in zip(ch, res["chance"]) for k_ in CO.SUMS),
                "deposited found " + ", ".join(str(r["total"]["found"]) for r in res["chance"]))
        if "single_models" in res:
            sm = res["single_models"]
            say("one model alone: seed number 3 of each first stage counted again", all(single_found(E, a, src, N, 3) == sm[lab][3] for lab, src in ((NET1, FIRST[0][1]), (BOOST1, FIRST[1][1])) if lab in sm),
                "; ".join(f"{sm[lab][3]:,}" for lab in sm))
        if "network_loss" in res:
            nl = res["network_loss"]["networks"]
            again = network_loss(a, folds=[("7ZMB",)], seeds=[CO.SEEDS[1]])[0]
            stored = next(x for x in nl if (x["fold"], x["seed"]) == (again["fold"], again["seed"]))
            say("the network's loss: one network measured again gives the stored numbers", all(abs(again[k] - stored[k]) < 1e-6 for k in ("recorded", "two_raw_outputs", "of_p", "of_p_log_odds_halved")),
                f"fold {again['fold']}, seed {again['seed']}: recorded {again['recorded']:.4f}, from the two raw outputs {again['two_raw_outputs']:.4f}, of p {again['of_p']:.4f}, log-odds halved {again['of_p_log_odds_halved']:.4f}")
            say(f"the network's loss: for each of the {len(nl)} networks the recorded validation loss is the loss recomputed from the two raw outputs, on the validation blocks this script draws",
                max(abs(x["recorded"] - x["two_raw_outputs"]) for x in nl) < 2e-3, f"largest difference {max(abs(x['recorded'] - x['two_raw_outputs']) for x in nl):.1e}")
            say("broken copy caught: the cross-entropy of the output probability does not pass for the recorded validation loss", min(x["of_p"] - x["recorded"] for x in nl) > 0.02,
                f"smallest difference {min(x['of_p'] - x['recorded'] for x in nl):.3f}")
            say("the first-stage tally with the five networks averaged in log-odds, counted again", found_log_odds_mean(E, a, FIRST[0][1], N) == res["network_loss"]["found_log_odds_mean"], str(res["network_loss"]["found_log_odds_mean"]))
        bad = []
        for lab in res.get("run_to_run", {}):
            if any(res["run_to_run"][lab][name]["waters"] != abs(R[lab][0]["total"][num] - R[lab][1]["total"][num]) for num, den, name in METRICS):
                bad.append(lab)
        say("run-to-run differences follow from the rows", not bad, "; ".join(bad[:3]))
        for key, la, lb in (("P1", NET1, BOOST1), ("P2", FINAL, BOOST)):
            if key in res:
                c = compare(R, la, lb, "found", "n_int")
                say(f"{key}: verdict, structures and counts follow from the rows", c["verdict"] == res[key]["verdict"] and c["structures_b_above_a"] == res[key]["structures_b_above_a"] and c["clear"] == res[key]["clear"]
                    and c["counts"] == res[key]["counts"] and res[key]["holds"] == (c["verdict"] == 1 and len(c["structures_b_above_a"]) >= 4))
        for key, la, lb in (("P3", FINAL, BOOST), ("first_stage_evidence", NET1, BOOST1)):
            if key in res:
                M = res[key]["measures"] if key == "P3" else res[key]
                say(f"{key}: verdicts follow from the rows", all(compare(R, la, lb, num, den)["verdict"] == M[name]["verdict"] and compare(R, la, lb, num, den)["clear"] == M[name]["clear"] for num, den, name in METRICS[1:])
                    and (key != "P3" or res["P3"]["holds"] == all(M[name]["verdict"] != -1 for _, _, name in METRICS[1:])))
        if "rule_met" in res:
            say("rule: met only if P2 and P3 hold", res["rule_met"] == (res["P2"]["holds"] and res["P3"]["holds"]))
        if "apart" in res:
            say("distance classes: every row sums to the number of placed waters", all(sum(v) == res["placed"] for v in res["apart"].values()))
            fs = res["found_split"]
            say("found split: sums to the deposited internal waters and to the map waters; 'both' + 'only' = the rows of the table",
                sum(fs["deposited internal waters"].values()) == R[FINAL][0]["total"]["n_int"] and sum(fs["map waters"].values()) == R[FINAL][0]["total"]["n_map"]
                and fs["deposited internal waters"]["both lists"] + fs["deposited internal waters"]["only the final list"] == R[FINAL][0]["total"]["found"]
                and fs["deposited internal waters"]["both lists"] + fs["deposited internal waters"]["only the boosted list"] == R[BOOST][0]["total"]["found"])
            be = res["by_site_energy"]
            say("waters by site energy: the bins sum to the rows of the table", all(sum(r["found"][lab] for r in be[name]) == R[lab][0]["total"][k] for name, k in (("deposited internal waters", "found"), ("map waters", "map_found")) for lab in (FINAL, BOOST)))
    else:
        say("boost.json is there", False)
    print("SELF-CHECK", "PASSED" if ok else "FAILED")
    sys.exit(0 if ok else 1)


def fit_other(a, split, held, which, seed, T):
    """log-odds of T's candidate points under the model of another fold (T is among that fold's training structures): the wrong model for T's stored scores"""
    fold, train_ids = CO.fold_name(held), [c for c in CI_IDS if c not in held]
    pid, X, phys, y, xyz = fold_points(os.path.join(a.work, a.labels, fold))
    tr, va = masks(pid, xyz, split, fold, train_ids, seed)
    return fit(inputs(X, phys, which), y, tr, va, seed).decision_function(cand_inputs(a.features, T, which)).astype(np.float32)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["fit", "run", "selfcheck"])
    ap.add_argument("--out", default="results_cionly/boost")
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--runs", default="data/runs_cionly_v0")
    ap.add_argument("--name", default="v2", help="label variant of the training sets, and the name of the score files")
    ap.add_argument("--labels", default="v2")
    ap.add_argument("--inputs", nargs="*", default=["B"])
    ap.add_argument("--splits", nargs="*", default=["ci_only", "ci_pair"], help="fit: ci_only (one structure held out) and ci_pair (two held out: for the second stage)")
    ap.add_argument("--seed-set", type=int, default=1, choices=[1, 2], help="1: seeds 1029-1033; 2: seeds 1034-1038 (the pipeline trained again)")
    ap.add_argument("--refits", type=int, default=5)
    a = ap.parse_args()
    {"fit": cmd_fit, "run": cmd_run, "selfcheck": cmd_selfcheck}[a.cmd](a)
