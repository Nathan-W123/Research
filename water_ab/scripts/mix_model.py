#!/usr/bin/env python3
"""The mix of five pipelines (mix.py) for a structure outside the training: each member trained with nothing held out, stored as plain arrays.

mix.py counts the mix with each of the five structures held out in turn. Here nothing is held out, so these files have no test of their own among
the five; mix.md's numbers describe the same members with each structure held out.

  sets      the training points of the members that use more structures: the five (labels v2, nothing held out) and the 29 extras -> <more>/sets_mix/all
  networks  the five networks of "networks, more structures" on them (train.py's job, as more_structures.py runs it) -> <more>/runs_mix
  trees     the tree member at a size that can be stored (--trees-n trees a seed, --trees-leaf points a leaf; mix.py's 200 and 3 would take about
            100 MB): its leave-one-out scores and second stages, and the count of the mix with it beside mix.py's -> <work>/mix_model/treesF_<tag>_*
  first     the first stages of the boosted and the tree members, nothing held out -> <work>/mix_model/<member>_first.pkl (scikit-learn models, not kept in the repository)
  build     each member's second stage on all five structures (its rows scored by that member's leave-one-out first stage, as model5.py does for the
            networks), and the files: model_mix/<member>/first_stage.npz, second_stage.npz, selftest.npz; model_mix/mix.json
            ("networks" is the stored model of model5.py, read from model/)
  check     the stored arrays against the libraries that made them, the mixing step against mix.py's list, broken copies (--tamper)
  outside   the stored mix beside the stored single model on a structure predict.py was run on (9SMI): the file's cavity waters found at equal
            numbers of placed waters -> results_cionly/mix_model/outside_<name>.json

predict_mix.py runs the stored mix on a structure file.
"""
import argparse
import hashlib
import json
import os
import pickle
import shutil
import sys
import time
from multiprocessing import get_context
from types import SimpleNamespace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import boost1 as B1  # noqa: E402
import ci_only as CO  # noqa: E402
import mix as MX  # noqa: E402
import model5 as M5  # noqa: E402
import more_structures as MS  # noqa: E402
import position as PO  # noqa: E402
import predict as PR  # noqa: E402
import predict_mix as PM  # noqa: E402
from ci_only import ens_p  # noqa: E402
from train import SEEDS  # noqa: E402

FIVE, ALL, SPLIT = CO.CI_IDS, M5.ALL, "ci_all"
EXTRAS = MS.extras_for(MX.ARM, ())  # nothing is held out, so no extra is left out: all 29
KIND = {"networks": "networks", "boosting": "boosting", "networks, more structures": "networks", "boosting, more structures": "boosting", "trees, more structures": "trees"}
FOLDER = {"networks": "networks", "boosting": "boosting", "networks, more structures": "networks_more", "boosting, more structures": "boosting_more", "trees, more structures": "trees_more"}
WITH_EXTRAS = [m for m in MX.MEMBERS if m.endswith("more structures")]
assert list(KIND) == MX.MEMBERS and len(EXTRAS) == 29


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# ----------------------------------------------------------------------------- training sets and the networks with more structures
def cmd_sets(a):
    dst = os.path.join(a.more, "sets_mix", ALL)
    os.makedirs(dst, exist_ok=True)
    for s in FIVE:
        shutil.copy(os.path.join(a.work, a.labels, ALL, f"{s}_points.npz"), dst)
    for e in EXTRAS:
        shutil.copy(os.path.join(a.more, "points", f"{e}_points.npz"), dst)
    print(dst, len(os.listdir(dst)), "structures", flush=True)


def cmd_networks(a):
    runs = os.path.join(a.more, "runs_mix")
    os.makedirs(runs, exist_ok=True)
    ns = SimpleNamespace(features=a.features, runs=runs, train_features=os.path.join(a.more, "sets_mix", "{fold}"), epochs=150, patience=15, dump_fit=None)
    jobs = [(SPLIT, ALL, FIVE + EXTRAS, [], "B", "h4", seed, ns, EXTRAS) for seed in SEEDS]
    t0 = time.time()
    with get_context("spawn").Pool(a.workers) as pool:
        for i, (out, msg) in enumerate(pool.imap_unordered(MS._job, jobs)):
            print(f"[{i + 1}/{len(jobs)}] {out}: {msg} ({time.time() - t0:.0f} s)", flush=True)


# ----------------------------------------------------------------------------- the tree member small enough to store
TREE_MEMBER = "trees, more structures"


def small_tag(a):
    return f"n{a.trees_n}l{a.trees_leaf}"


def small_path(a):
    return os.path.join(a.work, "mix_model", f"treesF_{small_tag(a)}")


def set_trees(a):
    """mix.py's tree member with fewer trees and larger leaves (mix.py's own: 200 trees a seed, 3 points a leaf: about 100 MB as arrays)"""
    MX.TREES.update(n_estimators=a.trees_n, min_samples_leaf=a.trees_leaf)
    MX.Trees.n_iter_ = a.trees_n


def small_member(a):
    """the small tree member's score q x p at every candidate point, as mix.member gives it for the others"""
    s2, z = np.load(small_path(a) + "_stage2.npz"), np.load(small_path(a) + "_scores.npz")
    V = {}
    for T in FIVE:
        p, pool = ens_p(z[f"outer|{T}"]), s2[f"{T}|pool"]
        assert np.array_equal(np.flatnonzero(p >= 0.5), pool)
        V[T] = np.zeros(len(p))
        V[T][pool] = s2[f"{T}|q"].astype(np.float64) * p[pool].astype(np.float64)
    return V


def loo_members(a):
    """every member's leave-one-out scores (reported run), the tree member in its small form: the mix that is stored"""
    return {m: small_member(a) if m == TREE_MEMBER else MX.member(a, m, 0)[0] for m in MX.MEMBERS}


def cmd_trees(a):
    """the small tree member with each structure held out in turn (reported run's seeds), and the mix of five with it against mix.py's"""
    import recentre as RC
    set_trees(a)
    E, f, t0 = CO.Evidence(a.work, a.features), small_path(a), time.time()
    os.makedirs(os.path.dirname(f), exist_ok=True)
    if not os.path.exists(f + "_stage2.npz"):
        outer, nested = {}, {}
        for held in CO.HELD:
            m = MX.fold_fit(a, TREE_MEMBER, 0, held)
            for T in held:
                if len(held) == 1:
                    outer[T] = m[T]
                else:
                    nested[f"{T}@{CO.fold_name(held)}"] = m[T]
        np.savez_compressed(f + "_scores.npz", **{f"outer|{T}": v for T, v in outer.items()}, **{f"nested|{n}": v for n, v in nested.items()})
        print(small_tag(a), "first stage, 15 folds", f"{time.time() - t0:.0f} s", flush=True)
        S2 = {}
        for T in FIVE:
            q, acc, pool = MX.second_stage(a, E, outer, nested, T, 0)
            S2.update({f"{T}|i": acc, f"{T}|pool": pool, f"{T}|q": q})
            print(small_tag(a), "second stage", T, f"{time.time() - t0:.0f} s", flush=True)
        np.savez_compressed(f + "_stage2.npz", **S2)
    V0, small = {m: MX.member(a, m, 0)[0] for m in MX.MEMBERS}, small_member(a)
    P0 = MX.positions(RC.load_lists(a, E, *RC.RUNS[0][1:]))
    base = {w: RC.tallied(E, P0[w]) for w in MX.WAYS}
    out = {"trees": dict(MX.TREES), "final list": {w: [RC.total(base[w])["found"], RC.total(base[w])["map_found"]] for w in MX.WAYS}}
    for name, VS in (("mix.py's mix of five", [V0[m] for m in MX.MEMBERS]), ("the small tree member alone", [small]), ("mix.py's tree member alone", [V0[TREE_MEMBER]]),
                     ("the mix of five with the small tree member", [small if m == TREE_MEMBER else V0[m] for m in MX.MEMBERS])):
        out[name] = {}
        for w, pos in MX.positions(MX.mixed(E, VS, short_ok=True)).items():
            by = RC.tallied(E, pos)
            t, v = RC.total(by), RC.verdict(by, base[w])
            out[name][w] = {"deposited": t["found"], "map": t["map_found"], "gain": v["gain"], "kept": v["kept"], "failed": v["failed"],
                            "structures up": sum(by[T]["found"] + by[T]["map_found"] > base[w][T]["found"] + base[w][T]["map_found"] for T in FIVE)}
            print(f"{small_tag(a)} {name:44s} {w:15s} deposited {t['found']} map {t['map_found']} both {v['gain']:+d} kept {v['kept']}", flush=True)
    json.dump(out, open(f + "_tally.json", "w"), indent=1)


# ----------------------------------------------------------------------------- first stages with nothing held out
def train_points(a, extras):
    """training points with nothing held out: the five (labels as the all-five model has them), with or without the 29 extras"""
    pid, X, phys, y, xyz = B1.fold_points(os.path.join(a.work, a.labels, ALL))
    assert sorted(set(pid)) == sorted(FIVE)
    ids = list(FIVE)
    if extras:
        pe, Xe, phe, ye, xe = MX.extra_points(a, EXTRAS)
        pid, X, phys, y, xyz = np.concatenate([pid, pe]), np.vstack([X, Xe]), np.vstack([phys, phe]), np.concatenate([y, ye]), np.vstack([xyz, xe])
        ids = ids + sorted(set(pe))
    return pid, B1.inputs(X, phys, "B"), y, xyz, ids


def first_file(a, name):
    return os.path.join(a.work, "mix_model", f"{FOLDER[name]}_first" + (f"_{small_tag(a)}" if KIND[name] == "trees" else "") + ".pkl")


def cmd_first(a):
    """one model a seed, fitted as mix.fold_fit fits a fold's (boost1.fold_scores): validation blocks of every training structure left out of training"""
    set_trees(a)
    os.makedirs(os.path.join(a.work, "mix_model"), exist_ok=True)
    for name in MX.MEMBERS:
        if KIND[name] == "networks" or os.path.exists(first_file(a, name)):
            continue
        t0 = time.time()
        pid, Z, y, xyz, ids = train_points(a, name in WITH_EXTRAS)
        mods, prov = [], []
        for seed in SEEDS:
            tr, va = B1.masks(pid, xyz, SPLIT, ALL, ids, seed)
            m = MX.Trees(Z[tr], y[tr], seed) if KIND[name] == "trees" else B1.fit(Z, y, tr, va, seed)
            mods.append(m)
            prov.append({"seed": int(seed), "train_pids": sorted(set(pid[tr]) | set(pid[va])), "n_train": int(tr.sum()), "n_val": int(va.sum()), "n_water": int(y[tr].sum()),
                         "iterations": int(m.n_iter_), "val_accuracy": float(m.score(Z[va], y[va]))})
        pickle.dump((mods, prov), open(first_file(a, name), "wb"))
        print(name, f"{len(ids)} structures, {prov[0]['n_train']:,} training points, validation accuracy {np.mean([p['val_accuracy'] for p in prov]):.3f}, {time.time() - t0:.0f} s", flush=True)


def floor32(t):
    """the largest float32 not above each float64 threshold: for a float32 input x, x <= that is the same test as x <= t"""
    f = t.astype(np.float32)
    up = f.astype(np.float64) > t
    f[up] = np.nextafter(f[up], np.float32(-np.inf))
    assert (f.astype(np.float64) <= t).all()
    return f


def forest_arrays(forests):
    """fitted ExtraTreesClassifier models (one a seed) as flat arrays (predict_mix.forest_share walks them). scikit-learn numbers a node's left child
    right after the node, so only the right child is stored; a leaf has feature 255 and its share of waters in `value`"""
    feat, thr, right, val, start, seed = [], [], [], [], [0], [0]
    for f in forests:
        assert list(f.classes_) == [0, 1]
        for e in f.estimators_:
            t = e.tree_
            leaf = t.children_left < 0
            inner = np.flatnonzero(~leaf)
            assert np.array_equal(t.children_left[inner], inner + 1) and t.node_count < 65536 and t.n_features < PM.LEAF
            v = t.value[:, 0, :]
            feat.append(np.where(leaf, PM.LEAF, t.feature).astype(np.uint8))
            thr.append(np.where(leaf, 0.0, floor32(np.where(leaf, 0.0, t.threshold))).astype(np.float32))
            right.append(np.where(leaf, 0, t.children_right).astype(np.uint16))
            val.append(np.where(leaf, v[:, 1] / v.sum(1), 0.0))
            start.append(start[-1] + t.node_count)
        seed.append(len(start) - 1)
    return {"feature": np.concatenate(feat), "threshold": np.concatenate(thr), "right": np.concatenate(right), "value": np.concatenate(val).astype(np.float64),
            "tree_start": np.array(start, np.int64), "seed_tree": np.array(seed, np.int64)}


def library_margins(name, mods, Z):
    """the first-stage scores of rows Z as the scikit-learn models that were fitted give them (float32, as the training scripts store them)"""
    return np.stack([m.decision_function(Z) for m in mods]).astype(np.float32)


def keras_p(mods, Z):
    """the networks' probability of water for rows Z, by Keras itself"""
    import keras
    return np.stack([keras.models.load_model(d["path"] + ".keras").predict(((Z - d["mu"]) / d["sd"]).astype(np.float32), batch_size=4096, verbose=0)[:, 0] for d, _ in mods])


def loo_outer(a, name):
    """a member's leave-one-out first-stage scores of the five structures (reported run): what its second stage's rows are scored with"""
    if name in MX.STORED:
        z = np.load(os.path.join(a.work, "scores", MX.STORED[name][0][1]))
        return {T: z[T] for T in FIVE}
    z = np.load((small_path(a) if name == TREE_MEMBER else MX.built_path(a, name, 0)) + "_scores.npz")
    return {T: z[f"outer|{T}"] for T in FIVE}


def member_models(a, name):
    """the fitted first stage of a member with nothing held out, and what it was trained on"""
    if KIND[name] == "networks":
        base = os.path.join(a.more, "runs_mix")
        mods = [({**dict(np.load(os.path.join(base, SPLIT, ALL, f"B_h4_s{s}.npz"))), "path": os.path.join(base, SPLIT, ALL, f"B_h4_s{s}")}, W) for s, (_, W) in zip(SEEDS, M5.networks(base, SPLIT, ALL))]
        return mods, [{"seed": int(s), "train_pids": sorted(d["train_pids"].tolist()), "n_train": int(d["n_train"]), "n_val": int(d["n_val"])} for s, (d, _) in zip(SEEDS, mods)]
    return pickle.load(open(first_file(a, name), "rb"))


def selftest_rows(a, outer):
    rng, Z, X2 = np.random.default_rng(5), [], []
    for s in FIVE:
        P = PO.protein(a, s)
        Z.append(P["Z"][np.sort(rng.choice(len(P["xyz"]), M5.N_SELF // len(FIVE) + 1, replace=False))])
        j = np.sort(rng.choice(np.flatnonzero(ens_p(outer[s]) >= 0.5), M5.N_SELF // len(FIVE) + 1, replace=False))
        X2.append(CO.stage2_inputs(PO, P, outer[s], j, "B"))
    return np.vstack(Z)[:M5.N_SELF].astype(np.float32), np.vstack(X2)[:M5.N_SELF].astype(np.float32)


def tier_cutoffs(a, E):
    """score cut-offs that give the published list's tier sizes on the leave-one-out mix of the five structures"""
    import waterlist2 as W2
    V = loo_members(a)
    D = MX.mixed(E, [V[m] for m in MX.MEMBERS])
    sizes = json.load(open(M5.TIER_SOURCE))["settings"]["tier_sizes_reference_list"]
    return dict(zip("ABC", W2.cutoffs(np.concatenate([D[T]["v"][D[T]["lst"]] for T in FIVE]), [sizes[t] for t in "ABC"]))), sizes


def cmd_build(a):
    import sklearn
    set_trees(a)
    t0, E = time.time(), CO.Evidence(a.work, a.features)
    base = json.load(open(os.path.join(a.model, "model.json")))
    cut, sizes = tier_cutoffs(a, E)
    members, built, files = [], {}, {}
    for name in MX.MEMBERS:
        folder = os.path.relpath(a.model, a.out) if name == "networks" else FOLDER[name]
        mem = {"name": name, "folder": folder, "kind": KIND[name], "seeds": [int(s) for s in SEEDS]}
        if name == "networks":
            mem.update(trained_on=base["trained_on"], first_stage=base["networks"], second_stage=base["second_stage"])
        else:
            mods, prov = member_models(a, name)
            want = sorted(FIVE + (EXTRAS if name in WITH_EXTRAS else []))
            assert all(p["train_pids"] == want for p in prov), (name, prov[0]["train_pids"])
            first = M5.first_arrays([(d, W) for d, W in mods]) if KIND[name] == "networks" else M5.tree_arrays(mods, PO.protein(a, FIVE[0])["Z"].shape[1]) if KIND[name] == "boosting" else forest_arrays([m.m for m in mods])
            outer = loo_outer(a, name)
            X, y, n_pool = M5.rows_all(a, outer)
            clfs = M5.fit_refits(X, y, range(a.refits))
            trees = M5.tree_arrays(clfs, X.shape[1])
            worst = float(np.abs(PR.trees_q(trees, X) - M5.sk_q(clfs, X)).max())
            assert worst < 1e-12, (name, worst)
            Z, X2 = selftest_rows(a, outer)
            st = {"Z": Z, "margin": PR.margins(PR.first_list(first), Z) if KIND[name] == "networks" else library_margins(name, mods, Z), "X2": X2, "raw": np.stack([c.decision_function(X2) for c in clfs]), "q": M5.sk_q(clfs, X2)}
            mem.update(trained_on=want, first_stage={"fits": prov, **({"trees": dict(MX.TREES), "nodes": int(len(first["value"]))} if KIND[name] == "trees" else {}),
                                                    **({"hgb": B1.settings(), "nodes": int(len(first["value"]))} if KIND[name] == "boosting" else {})},
                       second_stage={"target": "rest", "refits": a.refits, "hgb": PO.HGB, "rows": int(len(y)), "rows_on_a_water": int(y.sum()), "pool_points": n_pool,
                                     "first_stage_scores_of_its_rows": "the member's own leave-one-out first stage (each structure scored by models that never saw it)",
                                     "trees": int(len(trees["tree_start"]) - 1), "nodes": int(len(trees["value"]))})
            built[name] = (first, trees, st)
            print(f"{name}: second stage {len(y):,} rows, {int(y.sum()):,} on a water; arrays against scikit-learn's q {worst:.1e}; {time.time() - t0:.0f} s", flush=True)
        members.append(mem)
    meta = {"what": f"Complex I water model, the mix of {len(members)} pipelines of mix.py, each trained with nothing held out (a candidate list, not the published one)",
            "members": members, "mix": "the mean over the members of q x p at every cavity point (0 for a member whose p is below p_min there); waters placed best first, min_sep apart",
            "labels": a.labels, "inputs": "B", "grid": dict(PR.GRID), "min_sep": PR.MIN_SEP, "p_min": 0.5, "tier_cutoffs": cut,
            "tier_source": f"cut-offs that give the published list's tier sizes ({sizes}) on the leave-one-out mix of the five structures",
            "training_names": base["training_names"], "vocab_sha256": base["vocab_sha256"], "extras": EXTRAS,
            "leave_one_out": json.load(open(small_path(a) + "_tally.json")), "made_with": {"scikit-learn": sklearn.__version__, "numpy": np.__version__}}
    for name, (first, trees, st) in built.items():
        d = os.path.join(a.out, FOLDER[name])
        os.makedirs(d, exist_ok=True)
        np.savez_compressed(os.path.join(d, "first_stage.npz"), **first)
        np.savez_compressed(os.path.join(d, "second_stage.npz"), **trees)
        np.savez_compressed(os.path.join(d, "selftest.npz"), settings_sha256=np.array(PM.settings_sha(meta)), **st)
    for mem in members:
        files.update({os.path.join(mem["folder"], f): sha(os.path.join(a.out, mem["folder"], f)) for f in PM.FILES})
    meta["files_sha256"] = files
    json.dump(meta, open(os.path.join(a.out, "mix.json"), "w"), indent=1)
    M = PM.load_model(a.out)  # reads the files back and runs the self-test
    size = sum(os.path.getsize(os.path.join(dp, f)) for dp, _, fs in os.walk(a.out) for f in fs)
    print(f"wrote {a.out}/ ({size / 1e6:.1f} MB); self-test of the files passed: {M['selftest']}; {time.time() - t0:.0f} s")


# ----------------------------------------------------------------------------- a structure outside the training, with waters of its own
def cmd_outside(a):
    """the stored mix and the stored single model on the cavity grid predict.py made for a structure: the file's cavity waters found by each, at the same number of waters"""
    name = a.name
    work = os.path.join(a.outside_dir, f"{name}_out", "work")
    cand, pdb = os.path.join(work, f"{name}_candidates.npz"), next(os.path.join(work, f) for f in (f"{name}_from_cif.pdb", f"{name}.pdb") if os.path.exists(os.path.join(work, f)))
    wat = np.load(cand)["pos_xyz"].astype(np.float64)
    M, M1 = PM.load_model(a.out), PR.load_model(a.model)
    L, L1 = PM.place(M, work, name), PR.place(M1, work, name)
    PM.rows_of(M, L, pdb, cand, None, True), PR.rows_of(M1, L1, pdb, cand, None, True)  # adds the positions after the step
    n_all = min(len(L["idx"]), len(L1["idx"]))
    out = {"structure": name, "waters of the file in a cavity": int(len(wat)), "placed": {"mix": int(len(L["idx"])), "single model": int(len(L1["idx"]))}, "at": {}}
    for n in sorted({len(wat), n_all}):
        out["at"][str(n)] = {w: {k: int(M5.found(wat, (x["xyz"][x["idx"]] if w == "as placed" else x["moved"])[:n])) for k, x in (("mix", L), ("single model", L1))} for w in MX.WAYS}
        print(name, n, out["at"][str(n)], flush=True)
    os.makedirs(a.results, exist_ok=True)
    json.dump(out, open(os.path.join(a.results, f"outside_{name}.json"), "w"), indent=1)


# ----------------------------------------------------------------------------- check
def broken(a, dst, what):
    """a copy of the stored mix with one thing changed, and the file hashes of mix.json written again where the change is in a member's file"""
    shutil.copytree(a.out, os.path.join(dst, "model_mix"))
    shutil.copytree(a.model, os.path.join(dst, "model"))
    d = os.path.join(dst, "model_mix")
    meta = json.load(open(os.path.join(d, "mix.json")))
    if what == "a threshold of the tree member changed":
        f = os.path.join(d, FOLDER[TREE_MEMBER], "first_stage.npz")
        z = dict(np.load(f))
        inner = np.flatnonzero(z["feature"][:int(z["tree_start"][1])] != PM.LEAF)
        z["threshold"][inner[:40]] += 5.0
        np.savez_compressed(f, **z)
    elif what == "two members' second stages swapped":
        f1, f2 = (os.path.join(d, FOLDER[m], "second_stage.npz") for m in ("boosting", "boosting, more structures"))
        os.rename(f1, f1 + ".x"), os.rename(f2, f1), os.rename(f1 + ".x", f2)
    elif what == "a member's first stage replaced by another's":
        shutil.copy(os.path.join(d, FOLDER["boosting"], "first_stage.npz"), os.path.join(d, FOLDER["boosting, more structures"], "first_stage.npz"))
    elif what == "a tier cut-off changed in mix.json":
        meta["tier_cutoffs"]["A"] *= 0.9
    elif what == "the members listed in another order":
        meta["members"] = meta["members"][::-1]
    elif what == "a member's file changed, hashes left as they were":
        f = os.path.join(d, FOLDER["boosting"], "second_stage.npz")
        z = dict(np.load(f))
        z["value"][:50] += 0.5
        np.savez_compressed(f, **z)
        json.dump(meta, open(os.path.join(d, "mix.json"), "w"), indent=1)
        return d
    meta["files_sha256"] = {f: sha(os.path.join(d, f)) for f in meta["files_sha256"]}
    json.dump(meta, open(os.path.join(d, "mix.json"), "w"), indent=1)
    return d


def cmd_check(a):
    import tempfile
    import recentre as RC
    from followup import sig
    set_trees(a)
    ok = []

    def line(good, text):
        ok.append(bool(good))
        print(("ok   " if good else "FAIL ") + text, flush=True)

    M = PM.load_model(a.out)  # stops here when a file is not the one listed or a member's arrays do not give its stored outputs
    line(True, "the files are the ones mix.json lists; every member's arrays give the outputs stored with them (largest differences: "
         + "; ".join(f"{k} {v['first stage']:.1e} and {v['second stage']:.1e}" for k, v in M["selftest"].items()) + ")")
    line([m["name"] for m in M["members"]] == MX.MEMBERS and [m["kind"] for m in M["members"]] == [KIND[m] for m in MX.MEMBERS], "the members are mix.py's five, in its order")
    line(next(m for m in M["members"] if m["kind"] == "trees")["first_stage"]["trees"] == dict(MX.TREES), f"the tree member has the settings of this run ({MX.TREES})")
    E = CO.Evidence(a.work, a.features)
    rng = np.random.default_rng(11)
    P = PO.protein(a, a.target)
    Z = P["Z"][np.sort(rng.choice(len(P["xyz"]), 20000, replace=False))]
    for mem in M["members"][1:]:
        mods, prov = member_models(a, mem["name"])
        want = sorted(FIVE + (EXTRAS if mem["name"] in WITH_EXTRAS else []))
        if mem["kind"] == "networks":
            d = float(np.abs(sig(PR.margins(mem["first"], Z)) - keras_p(mods, Z)).max())
            line(d < 1e-5, f"{mem['name']}: the stored networks give Keras's own probabilities on 20,000 cavity points of {a.target} (largest difference {d:.1e})")
        else:
            arr = np.stack([PR.trees_raw(mem["first"], r, Z) for r in range(len(mods))]) if mem["kind"] == "boosting" else np.stack([PM.forest_margin(mem["first"], s, Z) for s in range(len(mods))])
            d = float(np.abs(arr - np.stack([m.decision_function(Z) for m in mods])).max())
            line(d < 1e-9, f"{mem['name']}: the stored trees give scikit-learn's own scores on 20,000 cavity points of {a.target} (largest difference {d:.1e})")
        line(all(p["train_pids"] == want for p in prov) and mem["trained_on"] == want and len(prov) == len(SEEDS),
             f"{mem['name']}: every one of its {len(prov)} first-stage fits saw the five{' and the 29 extras' if mem['name'] in WITH_EXTRAS else ''}, nothing else, nothing held out")
    V = loo_members(a)
    D = MX.mixed(E, [V[m] for m in MX.MEMBERS])
    same = [np.array_equal(PM.mixed_list(E.cand[T]["xyz"], [V[m][T] for m in MX.MEMBERS])[0], D[T]["lst"]) for T in FIVE]
    line(all(same), f"the runner's mixing step gives mix.py's list for each of the five from the same leave-one-out scores, point for point ({sum(len(D[T]['lst']) for T in FIVE):,} waters)")
    cut, _ = tier_cutoffs(a, E)
    line(all(abs(cut[t] - M["meta"]["tier_cutoffs"][t]) < 1e-12 for t in "ABC"), f"the tier cut-offs made again are the stored ones ({', '.join(f'{t} {cut[t]:.4f}' for t in 'ABC')})")
    P0 = MX.positions(RC.load_lists(a, E, *RC.RUNS[0][1:]))
    base = {w: RC.tallied(E, P0[w]) for w in MX.WAYS}
    got = {w: [RC.total(RC.tallied(E, pos))[k] for k in ("found", "map_found")] + [RC.verdict(RC.tallied(E, pos), base[w])["gain"]] for w, pos in MX.positions(D).items()}
    st = M["meta"]["leave_one_out"]["the mix of five with the small tree member"]
    line(all(got[w] == [st[w]["deposited"], st[w]["map"], st[w]["gain"]] for w in MX.WAYS), "the leave-one-out count of this mix made again is the one mix.json holds: "
         + "; ".join(f"{w} {got[w][0]:,} deposited, {got[w][1]:,} map, {got[w][2]:+d}" for w in MX.WAYS))
    # the networks member through the runner's code = predict.py's own list, on a structure outside the five
    work = os.path.join(a.outside_dir, f"{a.name}_out", "work")
    if os.path.exists(os.path.join(work, f"{a.name}_candidates.npz")):
        PO._P.pop(a.name, None)
        Po = PO.protein(SimpleNamespace(features=work), a.name)
        v, _ = PM.member_scores(M["members"][0], Po, 0.5)
        mine = PM.mixed_list(Po["xyz"], [v])[0]
        L1 = PR.place(PR.load_model(a.model), work, a.name)
        line(np.array_equal(mine, L1["idx"]) and float(np.abs(v[mine] - L1["score"]).max()) < 1e-12, f"the member \"networks\" alone, through the runner's code, gives predict.py's own list for {a.name}, point for point ({len(mine):,} waters)")
    else:
        line(False, f"no cavity grid of {a.name} in {work}: the runner's member step was not held against predict.py")
    if a.tamper:
        for what in ("a threshold of the tree member changed", "two members' second stages swapped", "a member's first stage replaced by another's", "a tier cut-off changed in mix.json",
                     "the members listed in another order", "a member's file changed, hashes left as they were"):
            with tempfile.TemporaryDirectory() as tmp:
                d = broken(a, tmp, what)
                try:
                    PM.load_model(d)
                    line(False, f"broken copy ({what}): loaded without complaint")
                except SystemExit as e:
                    line(True, f"broken copy ({what}): refused ({str(e).split(': ', 1)[-1][:110]})")
    print(f"{sum(ok)} of {len(ok)} ok", "ALL OK" if all(ok) else "FAILED", flush=True)
    sys.exit(0 if all(ok) else 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["sets", "networks", "trees", "first", "build", "outside", "check"])
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--more", default="data/more")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--labels", default="v2")
    ap.add_argument("--model", default="model", help="the stored model of model5.py (the member \"networks\")")
    ap.add_argument("--out", default="model_mix")
    ap.add_argument("--refits", type=int, default=5)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--trees-n", type=int, default=40, help="trees a seed of the stored tree member")
    ap.add_argument("--trees-leaf", type=int, default=10, help="smallest leaf of the stored tree member")
    ap.add_argument("--ci-dir", default="/home/user/wang-py/dowsernn/test_data")
    ap.add_argument("--tamper", action="store_true")
    ap.add_argument("--target", default="7R44", help="check: the structure whose cavity points the stored first stages are held against the libraries on")
    ap.add_argument("--name", default="9SMI", help="outside, check: a structure outside the training that predict.py was run on")
    ap.add_argument("--outside-dir", default="data/outside", help="the folders predict.py wrote (<name>_out)")
    ap.add_argument("--results", default="results_cionly/mix_model")
    a = ap.parse_args()
    {"sets": cmd_sets, "networks": cmd_networks, "trees": cmd_trees, "first": cmd_first, "build": cmd_build, "check": cmd_check, "outside": cmd_outside}[a.cmd](a)


if __name__ == "__main__":
    main()
