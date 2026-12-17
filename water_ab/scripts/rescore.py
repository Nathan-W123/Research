#!/usr/bin/env python3
"""Re-score the earlier Complex I comparisons against the fuller water reference.

Every earlier comparison counted a placed water as false when no water deposited with that structure lay within
1 A. xstruct.py showed that the deposited lists are incomplete: waters modelled in the other Complex I structures
sit at sites where this structure has none. This script rebuilds each earlier placement, requires that it gives the
published numbers again (the gate), and tallies it against three references:

  deposited   the structure's own deposited waters (what every earlier table used)
  related     + the waters of the related structure, carried over where this one has no water within 2.4 A
  all         + the waters of all four other structures

It then repeats each comparison (pipeline against its baseline) under every reference, and re-estimates the share
of isolated false waters that behave like real waters with a yardstick of waters known to be missing from a model.

  python scripts/rescore.py run --pswap       # about 25 min, 4 CPUs
  python scripts/rescore.py check [--tamper]  # second route for placements, tallies and gains; broken copies
  python scripts/rescore.py figure
"""
import argparse
import copy
import itertools
import json
import os
import re
import sys
import zlib
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xstruct as XS  # noqa: E402
from evaluate import MATCH_R, nms_accept  # noqa: E402
from followup import CENTRE, MIN_SEP, NMS_R, SEEDS, ens_p, greedy, load_part, margin, place, sig  # noqa: E402
from train import inputs  # noqa: E402

CI = list(XS.CI_IDS)
SPLITS = {"ci_out": "Complex I, trained on X-ray proteins only", "ci_loso": "Complex I, leave-one-structure-out"}
REFS = {"deposited": "deposited", "related": "+ related", "all": "all five"}
KEYS = ("placed", "false", "rec", "n_int", "missing_int", "missing_found", "rec15", "missing_found15")
R15 = 1.5  # carried waters are placed with some error: the same recovery within 1.5 A is given beside the 1 A one
ARCH = {"h4": "4-2", "h64-32": "64-32-2"}
COMBOS = [("A", "h4"), ("B", "h4"), ("A", "h64-32"), ("B", "h64-32")]
TRAIN = {"base": "original training set", "hn": "+ hard negatives", "shell": "+ near-miss negatives", "shellhn": "+ near-miss and hard negatives"}
POS_LABEL = {"ci_out": "Complex I, held out", "ci_loso": "Complex I, leave-one-out"}
CITRAIN = "Complex I, leave-one-out, second stage also trained on the other four structures"
GROUPS = {"ab": "Physics inputs: Model A (70 inputs) against Model B (75 inputs)",
          "k30": "Thirty nearest atoms instead of ten",
          "train": "Training set and placement rule of Model B (4-2)",
          "train64": "Training set of Model B, 64-32-2 network",
          "ctx": "Neighbouring waters as an input (Model C) and the swap step",
          "mine": "Negatives mined from the pipeline's own mistakes",
          "stage2": "Second stage that re-orders the placed waters",
          "ties": "Tied scores: the same pipelines with the ensemble averaged in double precision"}
CALIB = {"published": "train/base/pub", "reference": "ctx/ref", "second stage": "stage2/mean"}  # pipelines of the calibration
YARDS = {"t02": ("own", "all4", "own waters; all four other structures (as published)"),
         "own3": ("own", "rest", "own waters; the other structures without the related one"),
         "missing": ("missing", "rest", "waters known to be missing; the same structures"),
         "missing2": ("missing2", "rest", "the same waters, carried through this structure's frame"),
         "found": ("missing", "rest", "the known-missing waters the pipeline itself recovers; the same structures")}
YSEL = {"found"}  # yardsticks kept to the known-missing waters with a placed water of the pipeline within 1 A
N_DRAWS = 10
RELABEL = {"ctx/ref": "reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart)",  # one name per pipeline in the write-up
           "train/shellhn/s24": "Model B, + near-miss and hard negatives, 2.4 Å apart (the reference pipeline)",
           "train/base/pub": "Model B, original training set, 2.8 Å apart (the published pipeline)",
           "ab/B_h4@2.8": "Model B, 4-2, 2.8 Å apart (the published pipeline)"}
N_BOOT = 20000  # redraws behind the range of a share
BIG = 100       # known-missing waters a structure needs for the column that leaves the small yardsticks out
N_TIE = 10      # random tie orders of the published energy baseline
MIN_GAIN = 1.0  # points: a smaller pooled difference is not read as a gain or a loss (tie order alone moves a pipeline by tenths)
TIES = {"B64@2.8": ("base", NMS_R, "train/base/pub", "Model B, original training set, 2.8 Å apart, ensemble in double precision"),  # name: cache, spacing, twin, label
        "ref64": ("shellhn", MIN_SEP, "ctx/ref", "reference pipeline, ensemble in double precision")}
TWINS = {v[2] for v in TIES.values()}


def jd(o):
    return o.item() if hasattr(o, "item") else float(o)


# ----------------------------------------------------------------------------- references
def load_cands(a):
    out = {}
    for pid in CI:
        c = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
        out[pid] = {"pid": pid, "xyz": c["xyz"].astype(np.float64), "water": c["water_xyz"], "pos": c["pos_xyz"], "E": c["phys"][:, 0]}
    return out


def build_refs(X, cand):
    """waters of the other structures carried into each structure (xstruct.added_waters), and whether each is internal"""
    R = {}
    for pid in CI:
        for name, src in (("related", [XS.RELATED[pid]] if pid in XS.RELATED else []), ("all", XS.SOURCES[pid])):
            R[f"{pid}_{name}_add"], R[f"{pid}_{name}_int"] = XS.added_waters(X, pid, cand[pid], src)
    return R


def ref_sets(cand, R):
    """structure -> reference -> (every water, internal waters, internal waters the model lacks)"""
    out = {}
    for pid, c in cand.items():
        out[pid] = {"deposited": (np.asarray(c["water"], float), np.asarray(c["pos"], float), np.zeros((0, 3)))}
        for name in ("related", "all"):
            add, internal = R[f"{pid}_{name}_add"], R[f"{pid}_{name}_int"]
            out[pid][name] = (np.vstack([c["water"], add]), np.vstack([c["pos"], add[internal]]), add[internal])
    return out


def tally(xa, ref):
    """recovered = internal reference water with a placed water within 1 A; false = placed water with no reference
    water of any kind within 1 A; missing_found = the same recovery for the waters the model lacks"""
    wa, wi, mi = ref
    out = {"placed": int(len(xa)), "false": 0, "rec": 0, "n_int": int(len(wi)), "missing_int": int(len(mi)), "missing_found": 0, "rec15": 0, "missing_found15": 0}
    if len(xa):
        t = cKDTree(xa)
        di, dm = t.query(wi)[0], (t.query(mi)[0] if len(mi) else np.zeros(0))
        out["false"] = int((cKDTree(wa).query(xa)[0] > MATCH_R).sum())
        out["rec"], out["rec15"] = int((di <= MATCH_R).sum()), int((di <= R15).sum())
        out["missing_found"], out["missing_found15"] = int((dm <= MATCH_R).sum()), int((dm <= R15).sum())
    return out


def total(by):
    return {k: int(sum(v[k] for v in by.values())) for k in KEYS}


def tallies(L, t, cand, refs, by_structure=True):
    out = {}
    for ref in REFS:
        by = {pid: tally(cand[pid]["xyz"][idx[s >= t]], refs[pid][ref]) for pid, (idx, s) in L.items()}
        out[ref] = {**total(by), **({"by_structure": by} if by_structure else {})}
    return out


def curve(L, cand, refs, ref, pid=None):
    """a pipeline whose waters are an ordered list: recovered and false waters at every cut of the list"""
    sc, fl, rs, n = [], [], [], 0
    for q, (idx, s) in L.items():
        if pid is not None and q != pid:
            continue
        wa, wi, _ = refs[q][ref]
        n += len(wi)
        if len(idx) == 0:
            continue
        xa = cand[q]["xyz"][idx]
        sc.append(s)
        fl.append(cKDTree(wa).query(xa)[0] > MATCH_R)
        d, i = cKDTree(xa).query(wi)
        rs.append(s[i[d <= MATCH_R]])
    sc, fl, rs = np.concatenate(sc), np.concatenate(fl), np.sort(np.concatenate(rs))
    o = np.argsort(-sc, kind="stable")
    return {"rec": len(rs) - np.searchsorted(rs, sc[o], side="left"), "false": np.cumsum(fl[o]), "n_int": n}


def gain_vs(tl, cv):
    """recovery minus the baseline's recovery at the same number of false waters (the baseline's list is cut there);
    None when the baseline never places that many false waters"""
    f, bf = 100.0 * tl["false"] / tl["n_int"], 100.0 * cv["false"] / cv["n_int"]
    if f > bf[-1]:
        return None
    return 100.0 * tl["rec"] / tl["n_int"] - float(np.interp(f, bf, 100.0 * cv["rec"] / cv["n_int"]))


# ----------------------------------------------------------------------------- rows: one earlier pipeline each
def weights(runs, split, fold, which, arch, seed):
    import keras
    base = os.path.join(runs, split, fold, f"{which}_{arch}_s{seed}")
    d = np.load(base + ".npz")
    return d["mu"], d["sd"], [l.get_weights() for l in keras.models.load_model(base + ".keras").layers]


def stored_model_scores(a, split, feat, runs, cand):
    """scores of the stored A and B models at every candidate point: (inputs, network) -> structure -> [seed, point]"""
    out = {cb: {} for cb in COMBOS}
    for f in json.load(open(os.path.join(a.runs, "folds.json"))):
        if f["split"] != split:
            continue
        W = {(cb, sd): weights(runs, split, f["fold"], cb[0], cb[1], sd) for cb in COMBOS for sd in SEEDS}
        for pid in f["test"]:
            d = np.load(os.path.join(feat, f"{pid}_candidates.npz"))
            assert np.array_equal(d["xyz"].astype(np.float64), cand[pid]["xyz"])
            Z = {"A": d["X"], "B": inputs(d["X"], d["phys"], "B")}
            for cb in COMBOS:
                out[cb][pid] = np.array([margin(Z[cb[0]], *W[(cb, sd)]) for sd in SEEDS], np.float32)
        print(f"  {os.path.basename(feat)} {split} {f['fold']}: scored", flush=True)
    return out


def seed_p(mk):
    return sig(mk.astype(np.float32)).astype(np.float32)


def ens64(m):
    """the 5-seed ensemble with probabilities in double precision: far fewer points share a score"""
    return sig(m.astype(np.float64)).mean(0)


def n_tied(ps):
    """points with p >= 0.5, and how many of them share their score with another such point"""
    n = t = 0
    for p in ps:
        _, cnt = np.unique(p[p >= 0.5], return_counts=True)
        n, t = n + int(cnt.sum()), t + int(cnt[cnt > 1].sum())
    return {"points": n, "tied": t}


def p_energy32(E):
    """the published energy score: single precision, so every energy below about -17 gives p = 1 exactly"""
    return 1.0 / (1.0 + np.exp(np.clip(E.astype(np.float32), -30, 30)))


def tie_key(d, pid, n):
    """draw d's random number per candidate point: ties are placed in the order of these"""
    return np.random.default_rng(zlib.crc32(f"tie|{d}|{pid}".encode())).random(n)


def nms_ordered(xyz, order, r):
    """the placement rule for a given order of the points"""
    tree, sup, acc = cKDTree(xyz[order]), np.zeros(len(order), bool), []
    for i in range(len(order)):
        if not sup[i]:
            acc.append(i)
            sup[tree.query_ball_point(xyz[order[i]], r)] = True
    return order[np.array(acc, int)]


def nms_list(xyz, p, r):
    """the published placement: highest score first, no water within r of one already placed. The whole list is kept
    (the published curves stop at 0.05; a cut at t gives the same waters either way)"""
    idx = nms_accept(xyz, p, t_min=0.0, r=r)
    return idx.astype(np.int32), np.asarray(p[idx], np.float64)


def as_list(A):
    return {c["pid"]: (np.asarray(acc, np.int32), np.asarray(s, np.float64)) for c, acc, s in A}


def n2c(pct, n=4050):
    c = pct * n / 100.0
    assert abs(c - round(c)) < 1e-6, pct
    return int(round(c))


def add_row(rows, name, group, label, L, t=0.5, seeds=None, gate=None):
    """seeds: the same pipeline from each single-seed network. For the second stage: its five refits, each at its own
    matched threshold (gate["seed_t"]) and each on the ensemble's waters, so their baseline is the ensemble baseline."""
    rows[name] = {"name": name, "group": group, "label": label, "L": L, "t": float(t), "list": is_list(name), "base": bases_of(name),
                  "seeds": seeds, "gate": gate or {}, "seed_t": (gate or {}).get("seed_t")}


_J = {}


def jload(file):
    if file not in _J:
        _J[file] = json.load(open(file))
    return _J[file]


def gate_metrics(file, split, key):
    pl = jload(file)[split][key]["placement"]
    if key == "dowser_E_only":
        g = pl["t0.5"]
        return {"file": file, "placed": int(g["placed"]), "false": int(g["false"]), "rec": n2c(g["recovered_pct"])}
    ec = pl["ensemble_curve"]
    k = int(np.flatnonzero(np.round(ec["t"], 2) == 0.5)[0])
    ms = pl["t0.5_mean_std"]
    return {"file": file, "placed": int(ec["placed"][k]), "false": int(ec["false"][k]), "rec": n2c(ec["recovered_pct"][k]),
            "seed": {"rec_pct": ms["recovered_pct"], "false": ms["false"], "placed": ms["placed"]}}


def published(split):
    """the earlier result files: row name -> the numbers that row has to give again (and, for the second stage, its threshold)"""
    G = {}
    for sp, file in ((NMS_R, "results/metrics.json"), (MIN_SEP, "results_nms24/metrics.json")):
        G[f"ab/E@{sp}"] = gate_metrics(file, split, "dowser_E_only")
        for which, arch in COMBOS:
            G[f"ab/{which}_{arch}@{sp}"] = gate_metrics(file, split, f"{which}_{arch}")
    for which, arch in COMBOS:
        G[f"k30/{which}_{arch}@{NMS_R}"] = gate_metrics("results_k30/metrics.json", split, f"{which}_{arch}")
    f = "results_followup/nearmiss.json"
    nm = jload(f)[split]
    for tag in TRAIN:
        for grp, arch in (("train", "h4"), ("train64", "h64-32")):
            ps = nm[tag]["placement_per_seed"][arch]
            g = {"file": f, "seed": {"rec_pct": ps["recovered_pct"], "false_per_100": ps["false_per_100"], "placed": ps["placed"]}}
            if arch == "h4":
                q = nm[tag]["published"]
                g.update(placed=q["placed"], false=q["false"], rec=q["rec"], gain=q["gain"])
            G[f"{grp}/{tag}/pub"] = g
        for v, k in (("s24", "nms24"), ("centre", "centre")):
            q = nm[tag][k]
            G[f"train/{tag}/{v}"] = {"file": f, "placed": q["placed"], "false": q["false"], "rec": q["rec"], "gain": q["gain"]}
    f = "results_wctx/wctx.json"
    for name, q in jload(f)[split].items():
        if name == "label":
            continue
        g = {"file": f, "placed": q["placed"], "false": n2c(q["false_per_100"]), "rec": n2c(q["recovered_pct"]), "gain": q["gain"]}
        if "per_seed" in q:
            g["seed"] = {"rec_pct": q["per_seed"]["recovered_pct"], "false_per_100": q["per_seed"]["false_per_100"]}
        if name == "ref":
            x = jload("results_xstruct/xstruct.json")["splits"][split]["refs"]
            g["fuller"] = {"file": "results_xstruct/xstruct.json", **{r: {"placed": x[r]["placed"], "false": x[r]["false"], "rec": x[r]["rec"], "n_int": x[r]["n_int"],
                                                                     "missing_found": x[r]["added_recovered"]} for r in ("related", "all")}}
        G[f"ctx/{name}"] = g
    f = "results_mine/mine.json"
    part = [p for p in jload(f)["parts"] if p["split"] == split and p["folds"] is None][0]
    for arm, q in part["arms"].items():
        G[f"mine/{arm}"] = {"file": f, "placed": q["placed"], "false": n2c(q["false_per_100"]), "rec": n2c(q["recovered_pct"])}
    pj, ej, cj, fj = (jload(f"results_position/{f}.json") for f in ("position", "ensemble", "control", "fuller"))
    lab = POS_LABEL[split]

    def g2(file, q, t, full=None):  # stored second-stage scores are single precision: a water exactly on the threshold can fall either side
        g = {"file": file, "placed": q["placed"], "false": n2c(q["false_per_100"]), "rec": n2c(q["recovered_pct"]), "tol": 1, "t": t}
        if full:
            g["fuller"] = {"file": "results_position/fuller.json", "all": {"placed": full["placed"], "false": full["false"], "rec": full["rec"],
                                                                           "n_int": full["n_int"], "missing_found": full["missing_recovered"]}}
        return g
    q, sf = pj["parts"][lab]["second"], ej["parts"][lab]["single_fits"]
    G["stage2/single"] = g2("results_position/position.json", q["matched"], q["matched"]["t"], fj[lab]["second"])
    G["stage2/single"].update(seed_t=sf["t"], seed_each={"rec": [n2c(v) for v in sf["recovered_pct"]], "false": [n2c(v) for v in sf["false_per_100"]]})
    G["stage2/single_all"] = g2("results_position/position.json", q, 0.0)
    q = ej["parts"][lab]["mean_q"]["matched"]
    G["stage2/mean"] = g2("results_position/ensemble.json", q, q["t"], fj[lab]["mean_q"])
    q = cj["parts"][lab]["second"]["matched"]
    G["stage2/control"] = g2("results_position/control.json", q, q["t"])
    if split == "ci_loso":
        q = pj["parts"][CITRAIN]["second"]["matched"]
        G["stage2/citrain"] = g2("results_position/position.json", q, q["t"])
    return G


def build_rows(a, split, cand, groups):
    rows, skipped, G = {}, [], published(split)
    spc = lambda r: f"{r:.1f} Å apart"  # noqa: E731
    # ---- stored A and B models (10 and 30 nearest atoms), and Dowser's energy alone
    if "ab" in groups:
        for sp in (NMS_R, MIN_SEP):
            # as published: the energy in single precision. Every point below about -17 kcal/mol then has p = 1 exactly and
            # the order among them is the sort's; "Efull" orders by the energy itself (no earlier number to give again)
            for nm, lab, dt in (("E", "Dowser energy alone (E ≤ 0)", np.float32), ("Efull", "Dowser energy alone, ties ordered by the energy", np.float64)):
                pe = {pid: 1.0 / (1.0 + np.exp(np.clip(cand[pid]["E"].astype(dt), -30, 30))) for pid in cand}
                add_row(rows, f"ab/{nm}@{sp}", "ab", f"{lab}, {spc(sp)}", {pid: nms_list(cand[pid]["xyz"], pe[pid], sp) for pid in cand}, gate=G.get(f"ab/{nm}@{sp}"))
    for grp, feat, runs, sfx, spacings in (("ab", a.features, a.runs, "", ((NMS_R, "results/metrics.json"), (MIN_SEP, "results_nms24/metrics.json"))),
                                           ("k30", a.features_k30, a.runs_k30, "_k30", ((NMS_R, "results_k30/metrics.json"),))):
        if grp not in groups:
            continue
        M = stored_model_scores(a, split, feat, runs, cand)
        for (which, arch), m in M.items():
            for sp, file in spacings:
                L = {pid: nms_list(cand[pid]["xyz"], ens_p(m[pid]), sp) for pid in m}
                S = [{pid: nms_list(cand[pid]["xyz"], seed_p(m[pid][k]), sp) for pid in m} for k in range(len(SEEDS))]
                add_row(rows, f"{grp}/{which}_{arch}@{sp}", grp, f"Model {which}, {ARCH[arch]}{', 30 atoms' if sfx else ''}, {spc(sp)}", L, seeds=S, gate=G[f"{grp}/{which}_{arch}@{sp}"])
        del M
        print(f"  {split} {grp}: rows built", flush=True)
    # ---- training sets of Model B and the placement rule (cached scores)
    ns = SimpleNamespace(runs=a.runs, cache=a.cache, features=a.features)
    for grp, arch in (("train", "h4"), ("train64", "h64-32")):
        if grp not in groups:
            continue
        for tag, tl in TRAIN.items():
            prots = load_part(ns, tag, arch, split)
            pe = {c["pid"]: ens_p(c["m"]) for c in prots}
            for v, sp in (("pub", NMS_R), ("s24", MIN_SEP)) if arch == "h4" else (("pub", NMS_R),):
                L = {c["pid"]: nms_list(c["xyz"], pe[c["pid"]], sp) for c in prots}
                S = [{c["pid"]: nms_list(c["xyz"], seed_p(c["m"][k]), sp) for c in prots} for k in range(len(SEEDS))]
                add_row(rows, f"{grp}/{tag}/{v}", grp, f"Model B, {tl}{', 64-32-2' if grp == 'train64' else ''}, {spc(sp)}", L, seeds=S, gate=G[f"{grp}/{tag}/{v}"])
            if arch == "h4":
                L = {}
                for c in prots:
                    idx = place(c, pe[c["pid"]], **CENTRE)
                    L[c["pid"]] = (idx.astype(np.int32), np.asarray(pe[c["pid"]][idx], np.float64))
                add_row(rows, f"train/{tag}/centre", "train", f"Model B, {tl}, moved to the centre of its region", L, gate=G[f"train/{tag}/centre"])
        print(f"  {split} {grp}: rows built", flush=True)
    # ---- Model C, the swap step, mined negatives, second stage: all against the reference pipeline
    import wctx as W
    nw = SimpleNamespace(base_runs=a.runs, features=a.features, cache=a.cache, work=a.wctx, ref="shellhn", arch="h4", t_swap=0.98, t_pswap=0.98,
                         swap_on=["shellhn", "gap", "wP", "wP2"], workers=a.workers)
    if groups & {"ctx", "mine", "stage2"}:
        for name, kind, tag, label in W.PIPES:
            if "ctx" not in groups and name != "ref":
                continue
            tag = tag or "shellhn"
            if not W.have(nw, kind, tag, split) or f"ctx/{name}" not in G:
                skipped.append(f"{label} (no stored scores for this split)")
                continue
            if kind == "pswap" and not a.pswap:
                skipped.append(f"{label} (not rebuilt: --pswap off)")
                continue
            if kind == "nms":  # the same placement as wctx.accepted, with the whole list kept
                prots = W.part(nw, tag, split)
                L = {c["pid"]: nms_list(c["xyz"], ens_p(c["m"]), MIN_SEP) for c in prots}
                S = [{c["pid"]: nms_list(c["xyz"], seed_p(c["m"][k]), MIN_SEP) for c in prots} for k in range(len(SEEDS))]
            else:
                L, S = as_list(W.pipe(nw, kind, tag, split)(0.5)), None
            add_row(rows, f"ctx/{name}", "ctx", label, L, seeds=S, gate=G[f"ctx/{name}"])
            print(f"  {split} ctx/{name}: built", flush=True)
    if "mine" in groups:
        import mine as MI
        for arm in MI.ARMS:
            prots = W.part(nw, MI.TAG[arm], split)
            L = {c["pid"]: nms_list(c["xyz"], ens_p(c["m"]), MIN_SEP) for c in prots}
            S = [{c["pid"]: nms_list(c["xyz"], seed_p(c["m"][k]), MIN_SEP) for c in prots} for k in range(len(SEEDS))]
            add_row(rows, f"mine/{arm}", "mine", f"Model B retrained with {MI.ARM_LABEL[arm]}", L, seeds=S, gate=G[f"mine/{arm}"])
        print(f"  {split} mine: rows built", flush=True)
    if "stage2" in groups:
        import position as PO
        pa = SimpleNamespace(store=a.position)
        expo = jload("results_position/position.json")["chosen"]["exponent"]
        prots = W.part(nw, "shellhn", split)
        pe = {c["pid"]: ens_p(c["m"]) for c in prots}
        st = lambda S: as_list([PO.placed(c, pe[c["pid"]], *S[c["pid"]], expo) for c in prots])  # noqa: E731
        L = st(PO.stored(pa, f"position_{split}"))
        for name, label, LL in (("single", "second stage, one fit", L), ("single_all", "second stage, one fit, every placed water", L),
                                ("mean", "second stage, mean of five fits", st(PO.stored(pa, f"ens_{split}"))),
                                ("control", "second stage trained on shuffled labels (control)", st(PO.stored(pa, f"control_{split}")))) + \
                (("citrain", "second stage also trained on the other four structures", st(PO.stored(pa, "position_ci_loso_citrain"))),) * (split == "ci_loso"):
            S = None
            if name == "single":  # the five refits behind the mean; the first is this fit again
                Sk = PO.stored_seeds(pa, f"ens_{split}")
                S = [as_list([PO.placed(c, pe[c["pid"]], Sk[c["pid"]][0], Sk[c["pid"]][1][j], expo) for c in prots]) for j in range(len(G["stage2/single"]["seed_t"]))]
            add_row(rows, f"stage2/{name}", "stage2", label, LL, t=G[f"stage2/{name}"]["t"], seeds=S, gate=G[f"stage2/{name}"])
        print(f"  {split} stage2: rows built", flush=True)
    if "ties" in groups:
        for nm, (tag, sp, twin, label) in TIES.items():
            prots = load_part(ns, tag, "h4", split)
            p64 = {c["pid"]: ens64(c["m"]) for c in prots}
            add_row(rows, f"ties/{nm}", "ties", label, {c["pid"]: nms_list(c["xyz"], p64[c["pid"]], sp) for c in prots})
            rows[f"ties/{nm}"]["tied"] = n_tied(p64.values())
            if twin in rows:
                rows[twin]["tied"] = n_tied(ens_p(c["m"]) for c in prots)
        print(f"  {split} ties: rows built", flush=True)
    W._PARTS.clear()
    W._PIPES.clear()
    return rows, skipped


# ----------------------------------------------------------------------------- comparisons
def compare(rows, T, cand, refs):
    """every row against its baselines, under every reference"""
    cache = {}

    def cv(name, k, ref, pid=None):
        key = (name, k, ref, pid)
        if key not in cache:
            L = rows[name]["L"] if k is None else rows[name]["seeds"][k]
            cache[key] = curve(L, cand, refs, ref, pid)
        return cache[key]
    out = {}
    for name, row in rows.items():
        for b in row["base"]:
            if b not in rows or b == name:
                continue
            base, o = rows[b], {}
            refit = bool(row["seed_t"])  # refits of a stage that sits on the ensemble: every refit against the ensemble baseline
            both = bool(row["seeds"]) and (refit or bool(base["seeds"]))
            for ref in REFS:
                x, y = T[name]["refs"][ref], T[b]["refs"][ref]
                r = {"d_rec": 100.0 * (x["rec"] - y["rec"]) / x["n_int"], "d_false": x["false"] - y["false"], "gain": None}
                if both:
                    xs = [s[ref] for s in T[name]["seeds"]]
                    ys = [y] * len(xs) if refit else [s[ref] for s in T[b]["seeds"]]
                    r["seed_d_rec"] = [100.0 * (p["rec"] - q["rec"]) / p["n_int"] for p, q in zip(xs, ys)]
                    r["seed_d_false"] = [p["false"] - q["false"] for p, q in zip(xs, ys)]
                if base["list"]:
                    r["gain"] = gain_vs(x, cv(b, None, ref))
                    r["gain_by_structure"] = {pid: gain_vs(x["by_structure"][pid], cv(b, None, ref, pid)) for pid in row["L"]}
                    if both:
                        r["seed_gain"] = [gain_vs(p, cv(b, None if refit else k, ref)) for k, p in enumerate(xs)]
                o[ref] = r
            out[f"{name}|{b}"] = o
    return out


def verdict(c):
    """one word per reference for a comparison: gain, loss or unclear (see RULE)"""
    out = {}
    for ref, r in c.items():
        g = r.get("gain")
        if g is None:
            out[ref] = "n/a"
            continue
        agree = sum(v is not None and v * g > 0 for v in r["gain_by_structure"].values())
        clear = abs(g) >= MIN_GAIN and agree >= 4
        sgn = r.get("seed_gain")
        if clear and sgn and None not in sgn:
            clear = sum(v * g > 0 for v in sgn) >= 4 and abs(g) > 2 * float(np.std(sgn, ddof=1))
        out[ref] = ("gain" if g > 0 else "loss") if clear else "unclear"
    return out


RULE = (f"A difference is called a gain or a loss when the pooled difference is at least {MIN_GAIN:.0f} point, at least four of the "
        "five structures move that way and, where single-seed models or refits exist, at least four of the five move that "
        "way and the pooled difference is larger than twice their standard deviation (n − 1); otherwise it is called unclear.")


# ----------------------------------------------------------------------------- random controls
def spaced(xyz, pool, n, rng, taken=None):
    """n points of pool in random order, more than 2.4 A apart and from the points already taken"""
    if n == 0 or len(pool) == 0:
        return np.zeros(0, int)
    perm, k = rng.permutation(pool), 6 * n
    while True:
        cut = perm[:k]
        if taken is not None and len(taken):
            cut = cut[cKDTree(xyz[taken]).query(xyz[cut])[0] > MIN_SEP]
        got = greedy(xyz, cut, MIN_SEP)
        if len(got) >= n or k >= len(perm):
            return got[:n]
        k *= 4


def controls(split, rows, cand, refs, klass):
    """random points tallied like a pipeline: the same number per structure as the reference pipeline places
    (plain), and the same number on a deposited water / beside one / isolated (same surroundings)"""
    ref_row, out, store = rows["ctx/ref"], {}, {}
    for cname in ("random", "random_like"):
        draws = []
        for d in range(N_DRAWS):
            L = {}
            for pid, (idx, s) in ref_row["L"].items():
                rng = np.random.default_rng(zlib.crc32(f"{cname}|{split}|{pid}|{d}".encode()))
                acc, xyz, k = idx[s >= ref_row["t"]], cand[pid]["xyz"], klass[pid]
                if cname == "random":
                    pick = spaced(xyz, np.arange(len(xyz)), len(acc), rng)
                else:
                    pick = np.zeros(0, int)
                    for kk in range(3):
                        pick = np.concatenate([pick, spaced(xyz, np.flatnonzero(k == kk), int((k[acc] == kk).sum()), rng, pick)])
                L[pid] = (pick.astype(np.int32), np.ones(len(pick)))
                store[f"ctl|{cname}|{d}|{pid}"] = L[pid][0]
            draws.append(tallies(L, 0.5, cand, refs, by_structure=False))
        out[cname] = {ref: {k: [float(np.mean(v)), int(min(v)), int(max(v))] for k in KEYS for v in [[dr[ref][k] for dr in draws]]} for ref in REFS}
        out[cname]["classes"] = {str(kk): int(sum((klass[pid][idx[s >= ref_row["t"]]] == kk).sum() for pid, (idx, s) in ref_row["L"].items())) for kk in range(3)}
    return out, store


def tie_orders(cand, refs):
    """the published energy baseline (single precision, 2.8 A) placed with its tied points in random order, N_TIE times"""
    store, draws = {}, []
    for d in range(N_TIE):
        by = {ref: [] for ref in REFS}
        for pid, c in cand.items():
            p = p_energy32(c["E"])
            on = np.flatnonzero(p >= 0.5)
            acc = nms_ordered(c["xyz"], on[np.lexsort((tie_key(d, pid, len(p))[on], -p[on]))], NMS_R)
            store[f"tie|{d}|{pid}"] = acc.astype(np.int32)
            for ref in REFS:
                by[ref].append(tally(c["xyz"][acc], refs[pid][ref]))
        draws.append({ref: {k: sum(v[k] for v in by[ref]) for k in KEYS} for ref in REFS})
    return {ref: {k: [float(np.mean(v)), int(min(v)), int(max(v))] for k in KEYS for v in [[dr[ref][k] for dr in draws]]} for ref in REFS}, store


# ----------------------------------------------------------------------------- known-missing calibration
def missing_from(X, pid, b, c):
    """waters of structure b at sites where pid has none: their index in b, their place in pid's frame, internal or
    not. The selection of xstruct.added_waters for a single source, keeping the indices."""
    ok, _, _, out, _ = XS.carry(X.S[b], X.S[pid], X.map[(b, pid)], X.S[b]["water"], X.tree[b])
    i = np.flatnonzero(ok)
    x = out[i]
    keep = cKDTree(np.asarray(c["water"], float)).query(x)[0] > MIN_SEP
    i, x = i[keep], x[keep]
    g = greedy(x, np.arange(len(x)), MIN_SEP)
    i, x = i[g], x[g]
    return i, x, cKDTree(c["xyz"]).query(x)[0] <= XS.G_INT


def calib_found(a, X, cand, R, picks, klass):
    """per structure and point set: in each other structure, is the point comparable there and how far is that
    structure's nearest water. picks: (split, pipeline) -> structure -> placed points"""
    F = {}
    for pid in CI:
        c, k = cand[pid], klass[pid]
        rng = np.random.default_rng(zlib.crc32(pid.encode()))
        for kk in (1, 2):  # the draws of xstruct.py: beside first, then isolated
            idx = XS.spaced_sample(c["xyz"], np.flatnonzero(k == kk), a.n_random, rng)
        sets = {"own": (pid, np.asarray(c["pos"], float)), "random": (pid, c["xyz"][idx])}
        iso = {key: acc[pid][k[acc[pid]] == 2] for key, acc in picks.items()}
        union = np.unique(np.concatenate(list(iso.values())))
        sets["placed"] = (pid, c["xyz"][union])
        if pid in XS.RELATED:
            b = XS.RELATED[pid]
            i, x, internal = missing_from(X, pid, b, c)
            assert np.allclose(x, R[f"{pid}_related_add"]) and np.array_equal(internal, R[f"{pid}_related_int"])
            sets["missing"] = (b, X.S[b]["water"][i[internal]])   # in the related structure's own frame: one carry
            sets["missing2"] = (pid, x[internal])                 # carried into this structure first: two carries
            for (split, lab), acc in picks.items():               # the known-missing waters this pipeline recovers
                F[f"{pid}|msel|{split}|{lab}"] = np.flatnonzero(cKDTree(c["xyz"][acc[pid]]).query(x[internal])[0] <= MATCH_R)
        for name, (frame, pts) in sets.items():
            for b, (ok, dw) in X.found(frame, pts).items():
                F[f"{pid}|{name}|{b}|ok"], F[f"{pid}|{name}|{b}|dw"] = ok, dw
        for (split, lab), v in iso.items():
            F[f"{pid}|sel|{split}|{lab}"] = np.searchsorted(union, v)
        print(f"  calibration: {pid} carried ({len(union):,} isolated placed waters)", flush=True)
    return F


def rate(F, pid, name, targets, r, sel=None):
    """found within r in at least one target structure, among points comparable in at least one"""
    ok = np.array([F[f"{pid}|{name}|{b}|ok"] for b in targets])
    hit = ok & (np.array([F[f"{pid}|{name}|{b}|dw"] for b in targets]) <= r)
    if sel is not None:
        ok, hit = ok[:, sel], hit[:, sel]
    comp = ok.any(0)
    return {"n": int(ok.shape[1]), "comparable": int(comp.sum()), "found": int(hit.any(0)[comp].sum())}


def targets_of(pid, name, which):
    rel = XS.RELATED.get(pid)
    if which == "all4":
        return [b for b in CI if b != pid]
    return [b for b in CI if b not in (pid, rel)]  # without the related structure (the same three for every point set)


def share_draws(rows, rng, n):
    """the weighted share with each structure's three rates drawn again from a binomial of its own counts.
    rows: per structure (weight, yardstick, placed, random), each a dict with found and comparable. Where a drawn
    yardstick rate is not above the drawn chance rate, the structure's share is 1 if its placed waters beat chance
    and 0 if not."""
    num, den = np.zeros(n), 0.0
    for w, t, f, c in rows:
        d = [rng.binomial(x["comparable"], x["found"] / x["comparable"], n) / x["comparable"] for x in (t, f, c)]
        gap = d[0] - d[2]
        sh = np.where(gap > 0, (d[1] - d[2]) / np.where(gap > 0, gap, 1.0), (d[1] > d[2]).astype(float))
        num += w * np.clip(sh, 0.0, 1.0)
        den += w
    return num / den


def calib_keys(F):
    """(split, pipeline) pairs stored with the carry results"""
    return sorted({tuple(k.split("|")[2:4]) for k in F if k.split("|")[1] == "sel"}, key=lambda t: (list(SPLITS).index(t[0]), list(CALIB).index(t[1])))


def calib_summary(F, picks):
    pc = lambda d: 100.0 * d["found"] / d["comparable"] if d["comparable"] else float("nan")  # noqa: E731
    out = {}
    for (split, lab) in picks:
        res = out.setdefault(split, {})[lab] = {}
        for r in XS.NEAR:
            rr = res[str(r)] = {"by_structure": {}, "share": {}, "interval": {}, "big": {}}
            for pid in CI:
                sel = F[f"{pid}|sel|{split}|{lab}"]
                row = {"false_isolated": int(len(sel))}
                for y, (name, which, _) in YARDS.items():
                    if which == "rest" and pid not in XS.RELATED:
                        continue
                    tg, tp = targets_of(pid, name, which), targets_of(pid, "placed", which)
                    t = rate(F, pid, name, tg, r, F[f"{pid}|msel|{split}|{lab}"] if y in YSEL else None)
                    f, n = rate(F, pid, "placed", tp, r, sel), rate(F, pid, "random", tp, r)
                    row[y] = {"yardstick": t, "placed": f, "random": n, "share": XS.real_share(pc(f), pc(t), pc(n))}
                if pid in XS.RELATED:  # direct count: a water of the related structure within r, and of the others, how many elsewhere
                    rel, rest, ev = XS.RELATED[pid], targets_of(pid, "placed", "rest"), {}
                    for nm, pick in (("placed", sel), ("random", np.arange(len(F[f"{pid}|random|{rel}|ok"])))):
                        ok = F[f"{pid}|{nm}|{rel}|ok"][pick]
                        hit = ok & (F[f"{pid}|{nm}|{rel}|dw"][pick] <= r)
                        ev[nm] = {"n": int(len(ok)), "comparable": int(ok.sum()), "found": int(hit.sum()), "elsewhere": rate(F, pid, nm, rest, r, pick[~hit])}
                    row["related"] = ev
                rr["by_structure"][pid] = row
            by, four = rr["by_structure"], [p for p in CI if p in XS.RELATED]
            big = [p for p in four if by[p]["missing"]["yardstick"]["comparable"] >= BIG]  # the structures with a usable known-missing yardstick
            for y, (name, which, _) in YARDS.items():
                scopes = [] if y in YSEL else [("five", CI), ("four", four)]
                if which == "rest":
                    rr["big"][y] = big
                    scopes.append(("big", big))
                for scope, pids in scopes:
                    if not pids or not all(y in by[p] for p in pids):
                        continue
                    w = np.array([by[p]["false_isolated"] for p in pids], float)
                    sh = np.array([min(max(by[p][y]["share"], 0.0), 1.0) for p in pids])
                    rr["share"][f"{y}|{scope}"] = float((w * sh).sum() / w.sum())
                    rng = np.random.default_rng(zlib.crc32(f"{split}|{lab}|{r}|{y}|{scope}".encode()))
                    draws = share_draws([(by[p]["false_isolated"], by[p][y]["yardstick"], by[p][y]["placed"], by[p][y]["random"]) for p in pids], rng, N_BOOT)
                    rr["interval"][f"{y}|{scope}"] = [float(v) for v in np.percentile(draws, [2.5, 97.5])]
    return out


# ----------------------------------------------------------------------------- run
def strip(row, T):
    """what the result file keeps of a row"""
    return {"group": row["group"], "label": row["label"], "t": row["t"], "list": row["list"], "base": row["base"], "gate": row["gate"],
            "refs": T["refs"], **({"seeds": T["seeds"]} if T.get("seeds") else {}), **({"seed_t": row["seed_t"]} if row.get("seed_t") else {}),
            **({"tied": row["tied"]} if "tied" in row else {})}


def gate_report(name, row, T, C):
    """compare a row's deposited tally (and the fuller ones where an earlier file has them) with the published numbers"""
    g, x, bad = row["gate"], T["refs"]["deposited"], []
    pb = [b for b in row["base"] if "/Efull@" not in b]  # the published baseline
    key = f"{name}|{pb[0]}" if pb else None
    if g.get("gain") is not None and key in C and abs(C[key]["deposited"]["gain"] - g["gain"]) > 1e-6:
        bad.append(f"gain {C[key]['deposited']['gain']:.4f} against {g['gain']:.4f}")
    tol = g.get("tol", 0)
    for k in ("placed", "false", "rec"):
        if k in g and abs(x[k] - g[k]) > tol:
            bad.append(f"{k} {x[k]} against {g[k]}")
    if "seed" in g and T.get("seeds"):
        s = [q["deposited"] for q in T["seeds"]]
        mine = {"rec_pct": [100.0 * q["rec"] / q["n_int"] for q in s], "false": [q["false"] for q in s], "placed": [q["placed"] for q in s],
                "false_per_100": [100.0 * q["false"] / q["n_int"] for q in s]}
        for k, (m, sd) in g["seed"].items():
            if abs(np.mean(mine[k]) - m) > 1e-6 or abs(np.std(mine[k]) - sd) > 1e-6:
                bad.append(f"seed {k} {np.mean(mine[k]):.4f} ± {np.std(mine[k]):.4f} against {m:.4f} ± {sd:.4f}")
    for k, v in g.get("seed_each", {}).items():
        mine = [q["deposited"][k] for q in T.get("seeds", [])]
        if len(mine) != len(v) or any(abs(x_ - y_) > tol for x_, y_ in zip(mine, v)):
            bad.append(f"refits {k} {mine} against {v}")
    for ref, q in g.get("fuller", {}).items():
        if ref == "file":
            continue
        for k, v in q.items():
            if T["refs"][ref][k] != v:
                bad.append(f"{ref} {k} {T['refs'][ref][k]} against {v}")
    return bad


def run_split(job):
    """one split: every row placed, tallied, compared; placements stored for `check`"""
    a, split = job
    groups, cand = set(a.groups), load_cands(a)
    refs = ref_sets(cand, dict(np.load(os.path.join(a.work, "refs.npz"))))
    klass = {pid: XS.klass(cKDTree(np.asarray(c["water"], float)).query(c["xyz"])[0]) for pid, c in cand.items()}
    rows, skipped = build_rows(a, split, cand, groups)
    T, store, picks = {}, {}, {}
    bases = {b for r in rows.values() for b in r["base"]}  # their whole lists are kept for `check`; of the others, the placed waters
    for name, row in rows.items():
        T[name] = {"refs": tallies(row["L"], row["t"], cand, refs)}
        ts = row["seed_t"] or [row["t"]] * len(row["seeds"] or [])
        if row["seeds"]:
            T[name]["seeds"] = [tallies(L, ts[k], cand, refs, by_structure=False) for k, L in enumerate(row["seeds"])]
        for tag, L, t in [("ens", row["L"], row["t"])] + [(f"s{k}", L, ts[k]) for k, L in enumerate(row["seeds"] or [])]:
            for pid, (idx, s) in L.items():
                on = slice(None) if name in bases else s >= t
                store[f"{name}|{tag}|{pid}|i"], store[f"{name}|{tag}|{pid}|s"] = idx[on], s[on]
    out = {"label": SPLITS[split], "rows": {n: strip(rows[n], T[n]) for n in rows}, "comparisons": compare(rows, T, cand, refs), "not_rebuilt": skipped}
    for key, c in out["comparisons"].items():
        c["verdict"] = verdict({r: c[r] for r in REFS})
    out["gates"] = {n: gate_report(n, rows[n], T[n], out["comparisons"]) for n in rows}
    for n, bad in out["gates"].items():
        if bad:
            print(f"  GATE {split} {n}: " + "; ".join(bad), flush=True)
    gated = [n for n in rows if rows[n]["gate"]]
    print(f"  {split}: {sum(not out['gates'][n] for n in gated)} of {len(gated)} pipelines give their published numbers again", flush=True)
    if "ctx/ref" in rows:
        out["controls"], cs = controls(split, rows, cand, refs, klass)
        store.update(cs)
    if f"ab/E@{NMS_R}" in rows:
        out["tie_orders"], ts = tie_orders(cand, refs)
        store.update(ts)
        print(f"  {split}: energy baseline placed with {N_TIE} random tie orders", flush=True)
    for lab, n in CALIB.items():
        if n in rows:
            picks[(split, lab)] = {pid: idx[s >= rows[n]["t"]] for pid, (idx, s) in rows[n]["L"].items()}
    np.savez_compressed(os.path.join(a.work, f"place_{split}.npz"), **store)
    return split, out, picks


def cmd_run(a):
    from concurrent.futures import ProcessPoolExecutor
    os.makedirs(a.work, exist_ok=True)
    os.makedirs(a.out, exist_ok=True)
    cand = load_cands(a)
    X = XS.Complexes(a.ci_dir)
    R = build_refs(X, cand)
    np.savez(os.path.join(a.work, "refs.npz"), **R)
    refs = ref_sets(cand, R)
    klass = {pid: XS.klass(cKDTree(np.asarray(c["water"], float)).query(c["xyz"])[0]) for pid, c in cand.items()}
    res = {"settings": {"match_radius": MATCH_R, "spacing": [NMS_R, MIN_SEP], "seeds": list(SEEDS), "n_draws": N_DRAWS, "n_random": a.n_random, "groups": sorted(a.groups)},
           "references": {pid: {ref: {"waters": int(len(refs[pid][ref][0])), "internal": int(len(refs[pid][ref][1])), "added_internal": int(len(refs[pid][ref][2]))}
                                for ref in REFS} for pid in CI}, "splits": {}}
    picks = {}
    with ProcessPoolExecutor(min(a.jobs, len(a.splits))) as ex:  # the splits side by side (about 2 GB each)
        for split, out, pk in ex.map(run_split, [(a, s) for s in a.splits]):
            res["splits"][split] = out
            picks.update(pk)
    if picks and not a.no_calibration:
        F = calib_found(a, X, cand, R, picks, klass)
        np.savez(os.path.join(a.work, "calib.npz"), **F)
        calib_into(res, F)
    json.dump(res, open(os.path.join(a.out, "rescore.json"), "w"), indent=1, default=jd)
    text = render_md(res)  # rendered before the file is opened: a failure leaves the old write-up in place
    open(os.path.join(a.out, "rescore.md"), "w").write(text)
    print("wrote", os.path.join(a.out, "rescore.json"), "and rescore.md")


def calib_into(res, F):
    keys = calib_keys(F)
    res["calibration"] = calib_summary(F, keys)
    x = json.load(open("results_xstruct/xstruct.json"))["splits"]
    res["calibration_gate"] = {split: {r: {"published": x[split]["estimate"][r]["share"], "here": res["calibration"][split]["reference"][r]["share"]["t02|five"]}
                                       for r in map(str, XS.NEAR)} for split in res["calibration"] if "reference" in res["calibration"][split]}


def cmd_calib(a):
    """the calibration tables again from the stored carry results (no placing, no carrying)"""
    res = json.load(open(os.path.join(a.out, "rescore.json")))
    calib_into(res, dict(np.load(os.path.join(a.work, "calib.npz"))))
    json.dump(res, open(os.path.join(a.out, "rescore.json"), "w"), indent=1, default=jd)
    text = render_md(res)  # rendered before the file is opened: a failure leaves the old write-up in place
    open(os.path.join(a.out, "rescore.md"), "w").write(text)
    print("wrote", os.path.join(a.out, "rescore.json"), "and rescore.md")


# ----------------------------------------------------------------------------- write-up
def nf(x):
    return f"{int(round(x)):,}"


def sg(x, nd=1):
    return "n/a" if x is None else f"{x:+.{nd}f}".replace("-", "−")


def cell_rec(t):
    return f"{100.0 * t['rec'] / t['n_int']:.1f}% ({nf(t['rec'])})"


def cell_false(t):
    return f"{nf(t['false'])} ({100.0 * t['false'] / max(t['placed'], 1):.0f}%)"


SETS = {"deposited": "deposited", "related": "+ related", "all": "all five"}


def name_of(rows, n):
    return RELABEL.get(n, rows[n]["label"])


def tie_text(S):
    """what tied scores do to the energy baseline and to two network pipelines (one split)"""
    ro, C = S["rows"], S["comparisons"]
    e, ef, to = ro[f"ab/E@{NMS_R}"]["refs"]["deposited"], ro[f"ab/Efull@{NMS_R}"]["refs"]["deposited"], S["tie_orders"]["deposited"]
    pc = lambda t: 100.0 * t["rec"] / t["n_int"]  # noqa: E731
    out = (f"The energy baseline's scores were stored in single precision, where every point with an energy below about −17 has p = 1 exactly, and "
           f"tied points were placed in the order of the grid. Ordered by the energy, energy alone recovers {pc(ef):.1f}% instead of {pc(e):.1f}% at "
           f"2.8 Å ({nf(ef['false'])} against {nf(e['false'])} false); with the ties in random order, {100.0 * to['rec'][1] / e['n_int']:.1f}–"
           f"{100.0 * to['rec'][2] / e['n_int']:.1f}% ({N_TIE} draws).")
    parts = []
    for nm, (_, _, twin, _) in TIES.items():
        k = f"ties/{nm}|{twin}"
        if k in C and "tied" in ro[twin]:
            a, b = ro[twin], ro[f"ties/{nm}"]
            parts.append(f"{name_of(ro, twin)}: {nf(a['tied']['tied'])} of {nf(a['tied']['points'])} points with p ≥ 0.5 share their score with another point "
                         f"({nf(b['tied']['tied'])} in double precision); with the ensemble in double precision, recovered {nf(a['refs']['deposited']['rec'])} → "
                         f"{nf(b['refs']['deposited']['rec'])} and false {nf(a['refs']['deposited']['false'])} → {nf(b['refs']['deposited']['false'])} "
                         f"({sg(C[k]['deposited']['gain'], 2)} points at the same false count)")
    if parts:
        out += (" Network ensembles tie as well, because the mean of five single-precision probabilities takes few distinct values near 1. " + "; ".join(parts) +
                f". Differences below {MIN_GAIN:.0f} point are not read as gains or losses.")
    return out


def render_md(res):
    L = ["### Complex I comparisons re-scored against fuller water sets\n",
         "Every earlier table counted a placed water as false when no water deposited with that structure lay within 1 Å. "
         "The other Complex I structures have waters at sites where a structure has none, so part of those false waters are "
         "real. Here each earlier pipeline is placed again, has to give its published numbers again, and is then tallied "
         "against three water sets: **deposited** (the structure's own waters, as published), **+ related** (those plus the "
         "waters of the related structure, carried over where this structure has no water within 2.4 Å) and **all five** "
         "(those plus the waters of all four other structures).\n",
         "Recovered = internal water of the set with a placed water within 1 Å. False = placed water with no water of the set "
         "within 1 Å; the percentage beside it is its share of the placed waters. Missing waters found = recovered among the "
         "internal waters that all five adds. Counts are given because the sets differ in size: a rate per 100 waters of the "
         "set falls with the larger set even when no false water is explained. \"Reference pipeline\" is the best earlier "
         "single-stage pipeline (Model B trained with near-miss and hard negatives, waters 2.4 Å apart); \"published "
         "pipeline\" is Model B on its original training set, waters 2.8 Å apart.\n",
         "| Structure | internal waters, deposited | + related | all five |", "|---|---|---|---|"]
    R = res["references"]
    for pid in CI:
        L.append(f"| {pid} ({XS.SPECIES[pid]}) | " + " | ".join(nf(R[pid][r]["internal"]) for r in REFS) + " |")
    L.append("| all five structures | " + " | ".join(nf(sum(R[p][r]["internal"] for p in CI)) for r in REFS) + " |\n")
    for split, S in res["splits"].items():
        rows, C = S["rows"], S["comparisons"]
        gated = [n for n in rows if rows[n]["gate"]]
        ok = sum(not S["gates"][n] for n in gated)
        L.append(f"#### {S['label']}\n")
        L.append(f"{ok} of {len(gated)} pipelines give their published numbers again (placed, recovered and false against the deposited waters; where published, "
                 "the mean and spread over seeds and the same-false gain). Second-stage rows may differ by one water: their stored scores are single precision "
                 "and one water sits on the threshold." +
                 ("" if ok == len(gated) else " The others: " + "; ".join(f"{name_of(rows, n)} ({', '.join(S['gates'][n])})" for n in gated if S["gates"][n]) + ".") +
                 (" No earlier number exists for: " + "; ".join(name_of(rows, n) for n in rows if not rows[n]["gate"]) + "." if len(gated) < len(rows) else "") +
                 (" Not rebuilt: " + "; ".join(S["not_rebuilt"]) + "." if S["not_rebuilt"] else "") + "\n")
        for grp, title in GROUPS.items():
            names = [n for n in rows if rows[n]["group"] == grp]
            if not names:
                continue
            L += [f"**{title}**\n", "| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |",
                  "|---|---|---|---|---|---|---|---|---|"]
            for n in names:
                t = rows[n]["refs"]
                L.append(f"| {name_of(rows, n)} | {nf(t['deposited']['placed'])} | " + " | ".join(f"{cell_rec(t[r])} | {cell_false(t[r])}" for r in REFS) +
                         f" | {nf(t['all']['missing_found'])} of {nf(t['all']['missing_int'])} ({100.0 * t['all']['missing_found'] / t['all']['missing_int']:.1f}%) |")
            L.append("")
            cmp = [k for k in C if k.split("|")[0] in names]
            if cmp:
                L += ["| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | "
                      "over seeds or refits (deposited; all five) | reading: deposited → all five |", "|---|---|---|---|---|---|---|"]
                for k in cmp:
                    n, b = k.split("|")
                    c = C[k]
                    up = lambda r: "n/a" if c[r]["gain"] is None else (f"{sum(v is not None and v > 0 for v in c[r]['gain_by_structure'].values())} of "  # noqa: E731
                                                                      f"{sum(v is not None for v in c[r]['gain_by_structure'].values())}")
                    sd = lambda r: "–" if not c[r].get("seed_gain") or None in c[r]["seed_gain"] else f"{sg(float(np.mean(c[r]['seed_gain'])))} ± {np.std(c[r]['seed_gain'], ddof=1):.1f}"  # noqa: E731
                    L.append(f"| {name_of(rows, n)}, against {name_of(rows, b)} | " + " | ".join(sg(c[r]["gain"]) for r in REFS) +
                             f" | {up('deposited')}; {up('all')} | {sd('deposited')}; {sd('all')} | {c['verdict']['deposited']} → {c['verdict']['all']} |")
                L.append("")
            if grp == "stage2" and "ctx/ref" in rows:
                L.append("The second stage's thresholds were set to match the reference pipeline's false count; by this tally its lists end at or below it (false waters, deposited: " +
                         "; ".join(f"{rows[n]['label']} {nf(rows[n]['refs']['deposited']['false'])}" for n in ("stage2/single", "stage2/mean") if n in rows) +
                         f"; reference pipeline {nf(rows['ctx/ref']['refs']['deposited']['false'])}).\n")
            if grp == "ties" and "tie_orders" in S:
                L.append(tie_text(S) + "\n")
        if "controls" in S and "ctx/ref" in rows:
            ct, t = S["controls"], rows["ctx/ref"]["refs"]
            L += ["**Random points, tallied the same way** (mean of " + str(res["settings"]["n_draws"]) + " draws, lowest–highest draw in brackets; points more than 2.4 Å apart)\n",
                  "| Points | placed | recovered, deposited | false, deposited | false, all five | false waters that all five explains | missing waters found |", "|---|---|---|---|---|---|---|"]
            ex = lambda d, f: f"{nf(d - f)} ({100.0 * (d - f) / max(d, 1):.1f}% of the false)"  # noqa: E731
            L.append(f"| the reference pipeline | {nf(t['deposited']['placed'])} | {cell_rec(t['deposited'])} | {cell_false(t['deposited'])} | {cell_false(t['all'])} | "
                     f"{ex(t['deposited']['false'], t['all']['false'])} | {nf(t['all']['missing_found'])} of {nf(t['all']['missing_int'])} ({100.0 * t['all']['missing_found'] / t['all']['missing_int']:.1f}%) |")
            for cname, lab in (("random", "random candidate points, as many per structure as the reference pipeline places"),
                               ("random_like", "random points with the reference pipeline's surroundings: as many on a deposited water, beside one and isolated")):
                q = ct[cname]
                m = lambda r, k: q[r][k][0]  # noqa: E731
                L.append(f"| {lab} | {nf(m('deposited', 'placed'))} | {100.0 * m('deposited', 'rec') / m('deposited', 'n_int'):.1f}% ({nf(m('deposited', 'rec'))}) | "
                         f"{nf(m('deposited', 'false'))} ({100.0 * m('deposited', 'false') / m('deposited', 'placed'):.0f}%) | "
                         f"{nf(m('all', 'false'))} ({100.0 * m('all', 'false') / m('all', 'placed'):.0f}%) | {ex(m('deposited', 'false'), m('all', 'false'))} | "
                         f"{nf(m('all', 'missing_found'))} of {nf(m('all', 'missing_int'))} ({100.0 * m('all', 'missing_found') / m('all', 'missing_int'):.1f}%; "
                         f"{q['all']['missing_found'][1]}–{q['all']['missing_found'][2]}) |")
            cl = ct["random_like"]["classes"]
            L.append(f"\nThe reference pipeline's placed waters: {nf(cl['0'])} within 1 Å of a deposited water, {nf(cl['1'])} beside one (1–2.4 Å), {nf(cl['2'])} isolated.\n")
            L += ["**Carried waters are placed with some error: the same recovery within 1.5 Å**\n",
                  "| Pipeline | deposited internal waters, within 1 Å | within 1.5 Å | missing waters, within 1 Å | within 1.5 Å |", "|---|---|---|---|---|"]
            pc = lambda x, n: f"{100.0 * x / n:.1f}% ({nf(x)})"  # noqa: E731
            for n in [v for v in CALIB.values() if v in rows]:
                d, al = rows[n]["refs"]["deposited"], rows[n]["refs"]["all"]
                L.append(f"| {name_of(rows, n)} | {pc(d['rec'], d['n_int'])} | {pc(d['rec15'], d['n_int'])} | {pc(al['missing_found'], al['missing_int'])} | {pc(al['missing_found15'], al['missing_int'])} |")
            for cname, lab in (("random", "random candidate points"), ("random_like", "random points with the reference pipeline's surroundings")):
                d, al = {k: v[0] for k, v in ct[cname]["deposited"].items()}, {k: v[0] for k, v in ct[cname]["all"].items()}
                L.append(f"| {lab} | {pc(d['rec'], d['n_int'])} | {pc(d['rec15'], d['n_int'])} | {pc(al['missing_found'], al['missing_int'])} | {pc(al['missing_found15'], al['missing_int'])} |")
            L += ["", "**The reference pipeline, structure by structure**\n",
                  "| Structure | placed | recovered, deposited | false, deposited | recovered, all five | false, all five | false waters that all five explains | missing waters found |",
                  "|---|---|---|---|---|---|---|---|"]
            for pid in t["deposited"]["by_structure"]:
                d, al = t["deposited"]["by_structure"][pid], t["all"]["by_structure"][pid]
                L.append(f"| {pid} | {nf(d['placed'])} | {cell_rec(d)} | {cell_false(d)} | {cell_rec(al)} | {cell_false(al)} | {ex(d['false'], al['false'])} | "
                         f"{nf(al['missing_found'])} of {nf(al['missing_int'])} ({100.0 * al['missing_found'] / max(al['missing_int'], 1):.1f}%) |")
            L.append("")
        both = [k for k, c in C.items() if "n/a" not in (c["verdict"]["deposited"], c["verdict"]["all"])]
        changed = [k for k in both if C[k]["verdict"]["deposited"] != C[k]["verdict"]["all"]]
        flips = [k for k in changed if {C[k]["verdict"]["deposited"], C[k]["verdict"]["all"]} == {"gain", "loss"}]
        clear = [k for k in both if C[k]["verdict"]["deposited"] != "unclear"]
        L.append(f"**Readings: {len(both) - len(changed)} of {len(both)} comparisons read the same against the deposited waters and against all five "
                 f"({sum(k not in changed for k in clear)} of the {len(clear)} read as a gain or a loss keep that reading); "
                 f"{len(flips)} turn from a gain into a loss or back.** " +
                 ("The ones that change: " + "; ".join(f"{name_of(rows, k.split('|')[0])} against {name_of(rows, k.split('|')[1])}: {C[k]['verdict']['deposited']} → {C[k]['verdict']['all']} "
                                                       f"({sg(C[k]['deposited']['gain'])} → {sg(C[k]['all']['gain'])} points)" for k in changed) + "." if changed else "") + "\n")
    L.append(RULE + " Same-false gain = recovery minus the baseline's recovery when the baseline's list is cut at the same number of false waters, in "
             "percentage points of the set's internal waters. Seeds: the pipeline from each single-seed network against the baseline from the same seed; "
             "for the second stage, its five refits against the baseline's ensemble. \"Dowser energy alone, ties ordered by the energy\" is the energy "
             "baseline every network pipeline is also compared with; it has no seeds.\n")
    if "calibration" in res:
        L += render_calibration(res)
    L += ["#### Limits\n",
          "- All five is still incomplete: a water that none of the five models has cannot count, which leaves the false count too high.",
          "- Carried waters come from other species and are placed with the error of the local fit; a real water of another structure need not exist in this one, "
          "which pushes the false count the other way. The false count under all five is an estimate, not a limit.",
          "- The 30-atom, Model A and Dowser-energy rows are placed from stored network weights by a second implementation of the forward pass; the gate (published numbers reproduced) is their check.",
          "- Seeds measure the spread of training, not of the five structures; with five structures the per-structure count is the more cautious guide."]
    return "\n".join(L) + "\n"


def render_calibration(res):
    L = ["#### How many isolated false waters behave like real waters\n",
         "xstruct.py placed the isolated false waters between two rates of being found in another structure: random isolated "
         "points (none are real) and the structure's own waters (all are real). Three yardsticks are added here. "
         "**Known-missing waters**: the related structure's waters at sites where this structure has none, and how often the "
         "remaining three structures have them. **Known-missing waters the pipeline recovers** (like for like): the same waters, "
         "kept only where the pipeline itself places a water within 1 Å. The pipeline places waters at well-conserved sites, so "
         "the known-missing waters it recovers are found elsewhere more often than the ones it misses; a false water was placed "
         "by the pipeline, so it is compared with real waters the pipeline places. **Own waters, same targets**: the earlier "
         "yardstick with the related structure left out of the structures searched, because shares with different target "
         "structures cannot be compared. 7ZMB has no related structure and is left out of those columns.\n",
         f"The range in brackets is the middle 95% of the share when every rate is drawn again from a binomial of its own "
         f"counts ({N_BOOT:,} draws). It treats waters as independent of each other, so it is too narrow where neighbouring "
         f"waters are found together. \"Two structures\" keeps the structures with at least {BIG} known-missing waters to "
         f"compare; the others carry too few to give a share alone. Every share describes the isolated false waters that can "
         f"be compared in at least one target structure.\n"]
    pct = lambda s, k: f"{100.0 * s[k]:.0f}%" if k in s else "–"  # noqa: E731
    fc = lambda d: f"{nf(d['found'])} of {nf(d['comparable'])} ({100.0 * d['found'] / max(d['comparable'], 1):.1f}%)"  # noqa: E731
    for split, P in res["calibration"].items():
        L += [f"**{SPLITS[split]}** (share of isolated false waters that behave like real waters, weighted by each structure's isolated false waters)\n",
              "| Pipeline | radius | five structures: own waters, four targets (as published) | four structures: the same | four structures: own waters, same targets | "
              "four structures: known-missing | four structures: known-missing, carried twice | two structures: own waters, same targets | "
              "two structures: known-missing | two structures: known-missing the pipeline recovers (like for like) |", "|---|---|---|---|---|---|---|---|---|---|"]
        for lab, Q in P.items():
            for r, q in Q.items():
                s, iv = q["share"], q["interval"]
                cell = lambda k: f"{100.0 * s[k]:.0f}% ({100.0 * iv[k][0]:.0f}–{100.0 * iv[k][1]:.0f}%)" if k in s else "–"  # noqa: E731
                L.append(f"| {lab} | {r} Å | {cell('t02|five')} | {pct(s, 't02|four')} | {pct(s, 'own3|four')} | {cell('missing|four')} | {pct(s, 'missing2|four')} | "
                         f"{cell('own3|big')} | {cell('missing|big')} | {cell('found|big')} |")
        L.append("")
        q = P["reference"]["1.0"]["by_structure"]
        big = P["reference"]["1.0"]["big"]["missing"]
        small = [p for p in CI if "missing" in q[p] and p not in big]
        L.append(f"The two structures: {', '.join(big) if big else 'none'}." + (" Too few known-missing waters to carry a share alone: " + ", ".join(
            f"{p} ({q[p]['missing']['yardstick']['comparable']})" for p in small) + "." if small else "") +
            " What the yardstick is made of differs by structure (known-missing waters to compare; own waters of the related structure to compare): " +
            "; ".join(f"{p}: {nf(q[p]['missing']['yardstick']['comparable'])}; {XS.RELATED[p]} {nf(q[XS.RELATED[p]]['own3']['yardstick']['comparable'])}" for p in CI if "missing" in q[p]) +
            ". Where the two numbers are close, the structure lacks most of its relative's waters and the yardstick is nearly the relative's own-water rate.\n")
        L += ["Reference pipeline, 1.0 Å, found in at least one of the three unrelated structures (found of comparable):\n",
              "| Structure | isolated false waters | of them comparable | own waters | known-missing waters | known-missing the pipeline recovers | known-missing it does not recover | "
              "isolated false waters found | random isolated points | share: own waters; known-missing; like for like |", "|---|---|---|---|---|---|---|---|---|---|"]
        for pid in CI:
            if "missing" in q[pid]:
                m, f = q[pid]["missing"], q[pid]["found"]
                rest = {k: m["yardstick"][k] - f["yardstick"][k] for k in ("found", "comparable")}
                L.append(f"| {pid} | {nf(q[pid]['false_isolated'])} | {nf(m['placed']['comparable'])} | {fc(q[pid]['own3']['yardstick'])} | {fc(m['yardstick'])} | {fc(f['yardstick'])} | {fc(rest)} | "
                         f"{fc(m['placed'])} | {fc(m['random'])} | {100.0 * q[pid]['own3']['share']:.0f}%; {100.0 * m['share']:.0f}%; {100.0 * f['share']:.0f}% |")
        L += ["", "Direct count, reference pipeline, 1.0 Å: isolated false waters with a water of the related structure within 1 Å (of all, comparable or not), and of the "
              "others, how many are found in the three unrelated structures (found of comparable):\n",
              "| Structure | isolated false waters: water of the related structure within 1 Å | random isolated points: the same | the others: found in the unrelated structures | random points, the others |",
              "|---|---|---|---|---|"]
        fn = lambda d: f"{nf(d['found'])} of {nf(d['n'])} ({100.0 * d['found'] / max(d['n'], 1):.1f}%)"  # noqa: E731
        for pid in CI:
            if "related" in q[pid]:
                e = q[pid]["related"]
                L.append(f"| {pid} | {fn(e['placed'])} | {fn(e['random'])} | {fc(e['placed']['elsewhere'])} | {fc(e['random']['elsewhere'])} |")
        L.append("")
    g = res.get("calibration_gate", {})
    if g:
        L.append("The published estimate is reproduced: " + "; ".join(f"{SPLITS[sp]}, {r} Å: {100.0 * v['here']:.1f}% here, {100.0 * v['published']:.1f}% published"
                                                                      for sp, d in g.items() for r, v in d.items()) + ".\n")
    L += ["What pushes the shares, and which way:\n",
          "- Selection: the pipeline recovers the better-conserved known-missing waters, so the yardstick of all known-missing waters is too low and its share too high. "
          "The like-for-like column removes the part of this that can be measured.",
          "- The yardstick waters are modelled in one other structure, so they are better ordered than a typical unmodelled water: too high a yardstick, share too low.",
          "- Some of them are missing here because the site differs between the two structures; such waters are found less often elsewhere: too low a yardstick, share too high.",
          "- Placed waters sit on grid points, up to about 1 Å from a site, and yardstick waters on refined positions: share too low at 1.0 Å, less so at 1.5 Å.",
          "- Random points are less water-like than points a model picks; a wrong placement may still land on another structure's water more often than a random point: share too high.",
          "- The related structure is left out of the structures searched, so every rate is lower than in the published estimate and the shares are not comparable with it; "
          "the own-water share on the same targets is the one to compare with.",
          "- Two structures carry the estimate; the other two with a related structure have too few known-missing waters, and 7ZMB has none.",
          "\nThe inputs push both ways, so every column is an estimate, not a bound.\n"]
    return L


# ----------------------------------------------------------------------------- check: a second route for every quoted number
def within(A, B, r, score=None):
    """per point of A: is a point of B within r (with score: the highest score among those points, -inf if none).
    Points are sorted into cells of side r and looked up in a sorted key list; no tree."""
    out = np.full(len(A), -np.inf) if score is not None else np.zeros(len(A), bool)
    if len(A) == 0 or len(B) == 0:
        return out
    lo = np.floor(min(A.min(), B.min()) / r) - 1
    ia, ib = (np.floor(A / r) - lo).astype(np.int64), (np.floor(B / r) - lo).astype(np.int64)
    M = int(max(ia.max(), ib.max())) + 3
    key = lambda q: (q[:, 0] * M + q[:, 1]) * M + q[:, 2]  # noqa: E731
    kb = key(ib)
    o = np.argsort(kb, kind="stable")
    kb, Bs, ss = kb[o], B[o], (score[o] if score is not None else None)
    for d in itertools.product((-1, 0, 1), repeat=3):
        k = key(ia + np.array(d))
        a0, a1 = np.searchsorted(kb, k, "left"), np.searchsorted(kb, k, "right")
        for j in range(int((a1 - a0).max())):
            on = np.flatnonzero(a0 + j < a1)
            on = on[((A[on] - Bs[a0[on] + j]) ** 2).sum(1) <= r * r]
            if score is None:
                out[on] = True
            else:
                out[on] = np.maximum(out[on], ss[a0[on] + j])
    return out


def tally2(xa, ref):
    wa, wi, mi = ref
    return {"placed": int(len(xa)), "false": int((~within(xa, wa, MATCH_R)).sum()), "rec": int(within(wi, xa, MATCH_R).sum()), "n_int": int(len(wi)),
            "missing_int": int(len(mi)), "missing_found": int(within(mi, xa, MATCH_R).sum()), "rec15": int(within(wi, xa, R15).sum()),
            "missing_found15": int(within(mi, xa, R15).sum())}


def place2(xyz, p, r, t, key=None):
    """highest score first (with key: equal scores in the order of key); a point is dropped when an accepted one lies
    within r. The points are sorted into cells of side r, so only the 27 cells around an accepted point are looked
    at (plain distances, no tree)"""
    order = np.argsort(-p) if key is None else np.lexsort((key, -p))
    order = order[p[order] >= t]
    X = xyz[order]
    cell = np.floor(X / r).astype(np.int64)
    cell -= cell.min(0) - 1
    M = int(cell.max()) + 3
    key = (cell[:, 0] * M + cell[:, 1]) * M + cell[:, 2]
    o = np.argsort(key, kind="stable")
    ks = key[o]
    off = np.array([(dx * M + dy) * M + dz for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1)])
    dead, keep = np.zeros(len(X), bool), []
    for i in range(len(X)):
        if dead[i]:
            continue
        keep.append(i)
        lo, hi = np.searchsorted(ks, key[i] + off, "left"), np.searchsorted(ks, key[i] + off, "right")
        nb = o[np.concatenate([np.arange(a, b) for a, b in zip(lo, hi) if b > a])]
        dead[nb[((X[nb] - X[i]) ** 2).sum(1) <= r * r]] = True
    return order[np.array(keep, int)]


def bases_of(name):
    grp, rest = name.split("/", 1)
    if grp == "ab":
        sp = rest.split("@")[1]
        if rest.startswith("E@"):
            return []
        return ([f"ab/A_{rest[2:]}"] if rest[0] == "B" else []) + [f"ab/E@{sp}"] + ([f"ab/Efull@{sp}"] if rest[0] in "AB" else [])
    if grp == "k30":
        return [f"ab/{rest}"]
    if grp in ("train", "train64"):
        return [] if rest == "base/pub" else [f"{grp}/base/pub"]
    if grp == "ctx":
        return [f"ab/Efull@{MIN_SEP}"] if rest == "ref" else ["ctx/ref"] + (["ctx/ctl"] if "w" in rest and rest != "wXo" else [])
    if grp == "ties":
        return [TIES[rest][2], f"ab/Efull@{TIES[rest][1]}"]
    return ["ctx/ref"] + ([f"ab/Efull@{MIN_SEP}"] if name in ("stage2/single", "stage2/mean") else [])


def spacing_of(name):
    return NMS_R if (name.endswith("/pub") or name.endswith(f"@{NMS_R}")) else MIN_SEP


def is_list(name):
    return not (name.endswith("/centre") or name.split("/")[1][0] in "jk" and name.startswith("ctx/"))


def cached_scores(a, name, split):
    """the score cache behind a row placed by the published rule: (tag, network, spacing), or None"""
    import mine as MI
    import wctx as W
    grp, rest = name.split("/", 1)
    if grp in ("train", "train64") and not rest.endswith("centre"):
        return rest.split("/")[0], "h4" if grp == "train" else "h64-32", NMS_R if rest.endswith("pub") else MIN_SEP, False
    if grp == "ctx":
        kind, tag = {n: (k, t or "shellhn") for n, k, t, _ in W.PIPES}[rest]
        return (tag, "h4", MIN_SEP, False) if kind == "nms" else None
    if grp == "mine":
        return MI.TAG[rest], "h4", MIN_SEP, False
    if grp == "ab" and rest.startswith("B_"):
        return "base", rest[2:].split("@")[0], float(rest.split("@")[1]), False
    if grp == "ties":
        return TIES[rest][0], "h4", TIES[rest][1], True
    return None


def gain2(x, lists, cand, refs, ref, pids, memo, key):
    """the baseline's list is walked in order of score until just before it would place one false water more than
    the row has; its recovery there is taken from the row's"""
    if key not in memo:
        sc, fl, best = [], [], []
        for pid in pids:
            idx, s = lists[pid]
            xa, (wa, wi, _) = cand[pid]["xyz"][idx], refs[pid][ref]
            sc.append(s)
            fl.append(~within(xa, wa, MATCH_R))
            best.append(within(wi, xa, MATCH_R, score=s))
        sc, fl, best = np.concatenate(sc), np.concatenate(fl), np.sort(np.concatenate(best))
        o = np.argsort(-sc, kind="stable")
        memo[key] = (sc[o], np.cumsum(fl[o]), best)
    sc, cf, best = memo[key]
    if x["false"] > cf[-1]:
        return None
    j = max(int(np.searchsorted(cf, x["false"], side="right")) - 1, 0)
    return 100.0 * x["rec"] / x["n_int"] - 100.0 * (len(best) - int(np.searchsorted(best, sc[j], side="left"))) / len(best)


def verdict2(c):
    out = {}
    for ref in REFS:
        g = c[ref]["gain"]
        if g is None:
            out[ref] = "n/a"
            continue
        same = [v for v in c[ref]["gain_by_structure"].values() if v is not None and v * g > 0]
        ok = abs(g) >= MIN_GAIN and len(same) >= 4
        sgn = c[ref].get("seed_gain")
        if ok and sgn and all(v is not None for v in sgn):
            m = sum(sgn) / len(sgn)
            sd = (sum((v - m) ** 2 for v in sgn) / (len(sgn) - 1)) ** 0.5
            ok = len([v for v in sgn if v * g > 0]) >= 4 and abs(g) > 2 * sd
        out[ref] = ("gain" if g > 0 else "loss") if ok else "unclear"
    return out


def tied2(ps):
    """points with p >= 0.5 that have the same score as a neighbour in the sorted scores"""
    n = t = 0
    for p in ps:
        v = np.sort(p[p >= 0.5])
        eq, dup = v[1:] == v[:-1], np.zeros(len(v), bool)
        dup[1:] |= eq
        dup[:-1] |= eq
        n, t = n + len(v), t + int(dup.sum())
    return {"points": n, "tied": t}


def route2_split(a, split, cand, refs, klass):
    """everything quoted for one split, from the stored placements by the second route"""
    P, G, prob = dict(np.load(os.path.join(a.work, f"place_{split}.npz"))), published(split), {3: [], 6: [], 10: [], 11: []}
    names = list(dict.fromkeys(k.split("|")[0] for k in P if not k.startswith(("ctl|", "tie|"))))
    pids = list(dict.fromkeys(k.split("|")[2] for k in P if k.startswith(names[0] + "|ens|")))
    lists = lambda n, tag: {pid: (P[f"{n}|{tag}|{pid}|i"], P[f"{n}|{tag}|{pid}|s"]) for pid in pids}  # noqa: E731
    has_seeds = lambda n: f"{n}|s0|{pids[0]}|i" in P  # noqa: E731
    t_of = lambda n: float(G.get(n, {}).get("t", 0.5))  # noqa: E731
    T = {"rows": {}, "comparisons": {}}
    for n in names:
        g = G.get(n, {})
        row = {"t": t_of(n), "list": is_list(n), "base": bases_of(n), **({"seed_t": g["seed_t"]} if "seed_t" in g else {})}
        for tag in ["ens"] + ([f"s{k}" for k in range(len(SEEDS))] if has_seeds(n) else []):
            L, t = lists(n, tag), (t_of(n) if tag == "ens" or "seed_t" not in g else float(g["seed_t"][int(tag[1:])]))
            by = {ref: {pid: tally2(cand[pid]["xyz"][idx[s >= t]], refs[pid][ref]) for pid, (idx, s) in L.items()} for ref in REFS}
            tot = {ref: {k: int(sum(v[k] for v in by[ref].values())) for k in KEYS} for ref in REFS}
            if tag == "ens":
                row["refs"] = {ref: {**tot[ref], "by_structure": by[ref]} for ref in REFS}
                for pid, (idx, s) in L.items():  # line 10: placed waters are further apart than the rule allows, lists are in order
                    xa, r, close = cand[pid]["xyz"][idx[s >= t]], spacing_of(n), np.inf
                    for i in range(0, len(xa), 400):
                        d2 = ((xa[i:i + 400, None, :] - xa[None, :, :]) ** 2).sum(2)
                        d2[np.arange(len(d2)), i + np.arange(len(d2))] = np.inf
                        close = min(close, float(d2.min()))
                    if close <= r * r - 1e-9:
                        prob[10].append(f"{split} {n} {pid}: two placed waters {np.sqrt(close):.2f} Å apart, the rule is more than {r}")
                    if row["list"] and np.any(np.diff(s) > 1e-12):
                        prob[10].append(f"{split} {n} {pid}: list not in order of score")
            else:
                row.setdefault("seeds", []).append(tot)
        T["rows"][n] = row
    # line 3: the published rule again, from the score caches, by plain distances
    ns = SimpleNamespace(runs=a.runs, cache=a.cache, features=a.features)
    done = 0
    for n in names:
        cs = cached_scores(a, n, split)
        if cs is None:
            continue
        L, ps = lists(n, "ens"), []
        for c in load_part(ns, cs[0], cs[1], split):
            idx, s = L[c["pid"]]
            ps.append(ens64(c["m"]) if cs[3] else ens_p(c["m"]))
            mine = place2(c["xyz"], ps[-1], cs[2], 0.5)
            if not np.array_equal(mine, idx[s >= 0.5]):
                prob[3].append(f"{split} {n} {c['pid']}: the second placement has {len(mine)} waters, the stored one {int((s >= 0.5).sum())}, "
                               f"{len(np.intersect1d(mine, idx[s >= 0.5]))} shared")
        if n.startswith("ties/") or (n in TWINS and any(x.startswith("ties/") for x in names)):
            T["rows"][n]["tied"] = tied2(ps)
        done += 1
    T["placement_rows_checked"] = done
    # line 11: the energy baseline with each stored random tie order, placed again by plain distances
    if f"tie|0|{pids[0]}" in P:
        draws = []
        for d in range(N_TIE):
            by = {ref: [] for ref in REFS}
            for pid in pids:
                c, acc = cand[pid], P[f"tie|{d}|{pid}"]
                p = p_energy32(c["E"])
                mine = place2(c["xyz"], p, NMS_R, 0.5, key=tie_key(d, pid, len(p)))
                if not np.array_equal(mine, acc):
                    prob[11].append(f"{split} tie order {d} {pid}: the second placement has {len(mine)} waters, the stored one {len(acc)}, {len(np.intersect1d(mine, acc))} shared")
                for ref in REFS:
                    by[ref].append(tally2(c["xyz"][acc], refs[pid][ref]))
            draws.append({ref: {k: sum(v[k] for v in by[ref]) for k in KEYS} for ref in REFS})
        T["tie_orders"] = {ref: {k: [float(np.mean(v)), int(min(v)), int(max(v))] for k in KEYS for v in [[dr[ref][k] for dr in draws]]} for ref in REFS}
    # comparisons
    memo = {}
    for n in names:
        for b in bases_of(n):
            if b not in T["rows"] or b == n:
                continue
            o = {}
            refit = "seed_t" in G.get(n, {})
            both = has_seeds(n) and (refit or has_seeds(b))
            for ref in REFS:
                x, y = T["rows"][n]["refs"][ref], T["rows"][b]["refs"][ref]
                r = {"d_rec": 100.0 * (x["rec"] - y["rec"]) / x["n_int"], "d_false": x["false"] - y["false"], "gain": None}
                if both:
                    xs = [q[ref] for q in T["rows"][n]["seeds"]]
                    ys = [y] * len(xs) if refit else [q[ref] for q in T["rows"][b]["seeds"]]
                    r["seed_d_rec"] = [100.0 * (p["rec"] - q["rec"]) / p["n_int"] for p, q in zip(xs, ys)]
                    r["seed_d_false"] = [p["false"] - q["false"] for p, q in zip(xs, ys)]
                if is_list(b):
                    r["gain"] = gain2(x, lists(b, "ens"), cand, refs, ref, pids, memo, (b, "ens", ref, None))
                    r["gain_by_structure"] = {pid: gain2(x["by_structure"][pid], lists(b, "ens"), cand, refs, ref, [pid], memo, (b, "ens", ref, pid)) for pid in pids}
                    if both:
                        r["seed_gain"] = [gain2(p, lists(b, "ens" if refit else f"s{k}"), cand, refs, ref, pids, memo, (b, "ens" if refit else k, ref, None))
                                          for k, p in enumerate(xs)]
                o[ref] = r
            o["verdict"] = verdict2(o)
            T["comparisons"][f"{n}|{b}"] = o
    # controls
    if "ctx/ref" in T["rows"]:
        L, t = lists("ctx/ref", "ens"), t_of("ctx/ref")
        T["controls"] = {}
        for cname in ("random", "random_like"):
            draws = []
            for d in range(N_DRAWS):
                by = {ref: [tally2(cand[pid]["xyz"][P[f"ctl|{cname}|{d}|{pid}"]], refs[pid][ref]) for pid in pids] for ref in REFS}
                draws.append({ref: {k: sum(v[k] for v in by[ref]) for k in KEYS} for ref in REFS})
                for pid in pids:
                    pick, acc = P[f"ctl|{cname}|{d}|{pid}"], L[pid][0][L[pid][1] >= t]
                    want = [len(acc)] if cname == "random" else [int((klass[pid][acc] == kk).sum()) for kk in range(3)]
                    got = [len(pick)] if cname == "random" else [int((klass[pid][pick] == kk).sum()) for kk in range(3)]
                    if want != got:
                        prob[6].append(f"{split} {cname} draw {d} {pid}: {got} points, the reference pipeline has {want}")
            T["controls"][cname] = {ref: {k: [float(np.mean(v)), int(min(v)), int(max(v))] for k in KEYS for v in [[dr[ref][k] for dr in draws]]} for ref in REFS}
            T["controls"][cname]["classes"] = {str(kk): int(sum((klass[pid][L[pid][0][L[pid][1] >= t]] == kk).sum() for pid in pids)) for kk in range(3)}
    T["_problems"] = prob
    return T


def calib2(a, picks_n):
    """rates and shares again from the stored carry results, written out separately from calib_summary"""
    F = np.load(os.path.join(a.work, "calib.npz"))
    out = {}
    for split, labs in picks_n.items():
        for lab in labs:
            res = out.setdefault(split, {})[lab] = {}
            for r in XS.NEAR:
                by, share = {}, {}
                for pid in CI:
                    sel, rel = F[f"{pid}|sel|{split}|{lab}"], XS.RELATED.get(pid)
                    row = {"false_isolated": int(len(sel))}
                    for y, (name, which, _) in YARDS.items():
                        if which == "rest" and rel is None:
                            continue
                        others = [b for b in CI if b != pid and (which == "all4" or b != rel)]
                        cnt = {}
                        for what, nm, pick in (("yardstick", name, F[f"{pid}|msel|{split}|{lab}"] if y in YSEL else None), ("placed", "placed", sel), ("random", "random", None)):
                            ok = np.stack([F[f"{pid}|{nm}|{b}|ok"] for b in others])
                            dw = np.stack([F[f"{pid}|{nm}|{b}|dw"] for b in others])
                            if pick is not None:
                                ok, dw = ok[:, pick], dw[:, pick]
                            n_comp, n_found = 0, 0
                            for j in range(ok.shape[1]):
                                if ok[:, j].any():
                                    n_comp += 1
                                    n_found += bool((ok[:, j] & (dw[:, j] <= r)).any())
                            cnt[what] = {"n": int(ok.shape[1]), "comparable": n_comp, "found": n_found}
                        pc = {k: 100.0 * v["found"] / v["comparable"] if v["comparable"] else float("nan") for k, v in cnt.items()}
                        row[y] = {**cnt, "share": (pc["placed"] - pc["random"]) / (pc["yardstick"] - pc["random"]) if pc["yardstick"] > pc["random"] else float("nan")}
                    if rel is not None:
                        far, ev = [b for b in CI if b not in (pid, rel)], {}
                        for nm in ("placed", "random"):
                            cols = sel if nm == "placed" else range(len(F[f"{pid}|random|{rel}|ok"]))
                            okr, dwr = F[f"{pid}|{nm}|{rel}|ok"], F[f"{pid}|{nm}|{rel}|dw"]
                            oks, dws = [F[f"{pid}|{nm}|{b}|ok"] for b in far], [F[f"{pid}|{nm}|{b}|dw"] for b in far]
                            e = {"n": 0, "comparable": 0, "found": 0, "elsewhere": {"n": 0, "comparable": 0, "found": 0}}
                            for j in cols:
                                e["n"] += 1
                                e["comparable"] += bool(okr[j])
                                if okr[j] and dwr[j] <= r:
                                    e["found"] += 1
                                    continue
                                e["elsewhere"]["n"] += 1
                                if any(o[j] for o in oks):
                                    e["elsewhere"]["comparable"] += 1
                                    e["elsewhere"]["found"] += any(o[j] and w[j] <= r for o, w in zip(oks, dws))
                            ev[nm] = e
                        row["related"] = ev
                    by[pid] = row
                big, rng_ = {}, {}
                for y in YARDS:
                    four = [p for p in CI if p in XS.RELATED]
                    scopes = [("five", CI), ("four", four)] if y not in YSEL else []
                    if YARDS[y][1] == "rest":
                        big[y] = [p for p in four if by[p]["missing"]["yardstick"]["comparable"] >= BIG]
                        scopes.append(("big", big[y]))
                    for scope, pp in scopes:
                        if pp and all(y in by[p] for p in pp):
                            num = sum(by[p]["false_isolated"] * min(max(by[p][y]["share"], 0.0), 1.0) for p in pp)
                            share[f"{y}|{scope}"] = num / sum(by[p]["false_isolated"] for p in pp)
                            rng_[f"{y}|{scope}"] = interval2(by, y, pp, 1000 + len(out) + 7 * len(rng_))
                res[str(r)] = {"by_structure": by, "share": share, "interval": rng_, "big": big}
    return out


def interval2(by, y, pp, seed, n=50000):
    """the range of a share again: other draws, more of them, ends read off the sorted draws"""
    rng = np.random.default_rng(seed)
    tot = np.zeros(n)
    for p in pp:
        q = by[p][y]
        rt = {k: rng.binomial(q[k]["comparable"], q[k]["found"] / q[k]["comparable"], n) / q[k]["comparable"] for k in ("random", "placed", "yardstick")}
        up = rt["yardstick"] > rt["random"]
        sh = np.empty(n)
        sh[up] = (rt["placed"][up] - rt["random"][up]) / (rt["yardstick"][up] - rt["random"][up])
        sh[~up] = rt["placed"][~up] > rt["random"][~up]
        tot += by[p]["false_isolated"] * np.minimum(np.maximum(sh, 0.0), 1.0)
    srt = np.sort(tot / sum(by[p]["false_isolated"] for p in pp))
    return [float(srt[int(0.025 * n)]), float(srt[int(0.975 * n) - 1])]


def route2(a, reuse=None, changed=("refs", "calib") + tuple(f"place_{s}" for s in SPLITS)):
    """the second route for everything in rescore.json. `reuse` + `changed`: recompute only what reads a changed file"""
    T = dict(reuse or {})
    cand = load_cands(a)
    R = dict(np.load(os.path.join(a.work, "refs.npz")))
    refs = ref_sets(cand, R)
    klass = {pid: XS.klass(cKDTree(np.asarray(c["water"], float)).query(c["xyz"])[0]) for pid, c in cand.items()}
    if "refs" in changed:
        X = XS.Complexes(a.ci_dir)
        R2 = build_refs(X, cand)
        T["_refs_problems"] = [f"{k}: the stored reference differs from one built again" for k in R2 if k not in R or not np.array_equal(R2[k], R[k])]
        T["references"] = {pid: {ref: {"waters": int(len(refs[pid][ref][0])), "internal": int(len(refs[pid][ref][1])), "added_internal": int(len(refs[pid][ref][2]))}
                                 for ref in REFS} for pid in CI}
    T.setdefault("splits", {})
    T["splits"] = dict(T["splits"])
    for split in a.splits:
        if f"place_{split}" in changed or "refs" in changed:
            T["splits"][split] = route2_split(a, split, cand, refs, klass)
            print(f"  second route, {split}: {len(T['splits'][split]['rows'])} rows, {len(T['splits'][split]['comparisons'])} comparisons", flush=True)
    if "calib" in changed and os.path.exists(os.path.join(a.work, "calib.npz")):
        T["calibration"] = calib2(a, {s: list(CALIB) for s in a.splits})
    if os.path.exists(os.path.join(a.work, "calib.npz")) and ("calib" in changed or "refs" in changed or any(c.startswith("place_") for c in changed)):
        # the known-missing waters each pipeline recovers, from its stored placed waters and the stored references
        F, bad = np.load(os.path.join(a.work, "calib.npz")), []
        for split in a.splits:
            P, G = np.load(os.path.join(a.work, f"place_{split}.npz")), published(split)
            for lab, n in CALIB.items():
                for pid in XS.RELATED:
                    if f"{n}|ens|{pid}|i" not in P.files:
                        continue
                    idx, sc = P[f"{n}|ens|{pid}|i"], P[f"{n}|ens|{pid}|s"]
                    xm = R[f"{pid}_related_add"][R[f"{pid}_related_int"]]
                    mine = np.flatnonzero(within(xm, cand[pid]["xyz"][idx[sc >= float(G.get(n, {}).get("t", 0.5))]], MATCH_R))
                    if not np.array_equal(mine, F[f"{pid}|msel|{split}|{lab}"]):
                        bad.append(f"{split} {lab} {pid}: {len(mine)} known-missing waters recovered by the second route, {len(F[f'{pid}|msel|{split}|{lab}'])} stored")
        T["_calib_problems"] = bad
    return T


def same(x, y, path, out, tol=1e-9):
    """every difference between two nested results (numbers within tol)"""
    if isinstance(x, dict) and isinstance(y, dict):
        for k in sorted(set(x) | set(y), key=str):
            if k not in x or k not in y:
                out.append(f"{path}/{k}: only in {'the file' if k in y else 'the second route'}")
            else:
                same(x[k], y[k], f"{path}/{k}", out, tol)
    elif isinstance(x, (list, tuple)) and isinstance(y, (list, tuple)):
        if len(x) != len(y):
            out.append(f"{path}: {len(x)} against {len(y)} entries")
        else:
            for i, (p, q) in enumerate(zip(x, y)):
                same(p, q, f"{path}[{i}]", out, tol)
    elif isinstance(x, (int, float)) and isinstance(y, (int, float)) and not isinstance(x, bool) and not isinstance(y, bool):
        if not (abs(x - y) <= tol * max(1.0, abs(x), abs(y)) or (x != x and y != y)):
            out.append(f"{path}: {x} by the second route, {y} in the file")
    elif x != y:
        out.append(f"{path}: {x!r} by the second route, {y!r} in the file")


RANGE_TOL = 0.01  # two sets of draws: the ends of a range agree within one point

LINES = {1: "references: built again, same waters; counts as in the result file and in xstruct.json",
         2: "gates: every pipeline gives its published numbers (second-route tallies against the earlier result files)",
         3: "placements: the published rule from the score caches by plain distances gives the stored waters",
         4: "tallies: every pipeline, reference, structure and seed by the second route",
         5: "comparisons: differences, same-false gains, per structure and per seed, and the reading",
         6: "random controls: tallies of the stored draws; draws have the reference pipeline's counts",
         7: "calibration: rates and shares from the stored carry results; the published share is reproduced",
         8: "identities: recovered under a fuller reference = recovered + missing waters found; false never rises",
         9: "write-up: rescore.md and the README section are the result file rendered; same pipelines in the file and in the stored placements",
         10: "stored placements: waters further apart than 2.4 Å, lists in order of score",
         11: "tie orders: the energy baseline placed again with each stored random order by plain distances; tallies of the draws"}


def readme_section(path="README.md"):
    """the section of the README that `readme` writes, or None"""
    if not os.path.exists(path):
        return None
    t = open(path).read()
    i, j = t.find(README_HEAD), t.find(README_END)
    return t[i:j + len(README_END)] + "\n" if 0 <= i < j else None


def judge(a, T, js, md, rd=None):
    """line number -> problems, for a result file, write-up and README section against the second route"""
    pr = {k: [] for k in LINES}
    pr[1] += T.get("_refs_problems", [])
    same(T["references"], js.get("references"), "references", pr[1])
    x = jload("results_xstruct/xstruct.json")["splits"]["ci_out"]["by_structure"]
    for pid in CI:
        for ref in ("related", "all"):
            if T["references"][pid][ref]["added_internal"] != x[pid]["refs"][ref]["added_internal"]:
                pr[1].append(f"{pid} {ref}: {T['references'][pid][ref]['added_internal']} added internal waters, xstruct.json has {x[pid]['refs'][ref]['added_internal']}")
    for split in a.splits:
        S, J = T["splits"][split], js.get("splits", {}).get(split, {})
        G, rows = published(split), J.get("rows", {})
        for k in (3, 6, 10, 11):
            pr[k] += S["_problems"][k]
        same(S.get("tie_orders"), J.get("tie_orders"), f"{split}/tie orders", pr[11])
        for n, row in S["rows"].items():
            g, C = G.get(n, {}), S["comparisons"]
            bad = gate_report(n, {"gate": g, "base": row["base"]}, row, C)  # the second route's tallies against the published numbers
            pr[2] += [f"{split} {n}: {b}" for b in bad]
            if n in rows:
                same(g, rows[n].get("gate"), f"{split}/{n}/gate", pr[2])
                same(bad, J.get("gates", {}).get(n), f"{split}/{n}/gate report", pr[2])
                ks = ("refs", "t", "list") + tuple(k for k in ("seeds", "seed_t", "tied") if k in row or k in rows[n])
                same({k: row.get(k) for k in ks}, {k: rows[n].get(k) for k in ks}, f"{split}/{n}", pr[4])
                same(row["base"], rows[n].get("base"), f"{split}/{n}/base", pr[5])
        same(S["comparisons"], J.get("comparisons"), f"{split}/comparisons", pr[5])
        same(S.get("controls"), J.get("controls"), f"{split}/controls", pr[6])
        same(sorted(S["rows"]), sorted(rows), f"{split}/pipelines", pr[9])
        import wctx as W
        want = [f"{lab} (not rebuilt: --pswap off)" if kind == "pswap" and f"ctx/{nme}" in G else f"{lab} (no stored scores for this split)"
                for nme, kind, _, lab in W.PIPES if f"ctx/{nme}" not in S["rows"]]
        same(sorted(want), sorted(J.get("not_rebuilt", [])), f"{split}/not rebuilt", pr[9])
        for n, row in rows.items():  # identities, on the file itself
            for where, t in [("", row["refs"])] + [(f" seed {k}", q) for k, q in enumerate(row.get("seeds", []))]:
                for ref in ("related", "all"):
                    if t[ref]["rec"] != t["deposited"]["rec"] + t[ref]["missing_found"] or t[ref]["placed"] != t["deposited"]["placed"] or \
                            t[ref]["rec15"] != t["deposited"]["rec15"] + t[ref]["missing_found15"]:
                        pr[8].append(f"{split} {n}{where}: recovered under {ref} is not recovered + missing found")
                if not (t["all"]["false"] <= t["related"]["false"] <= t["deposited"]["false"]):
                    pr[8].append(f"{split} {n}{where}: false waters rise with a fuller reference")
            for ref in REFS:
                by = row["refs"][ref].get("by_structure", {})
                if any(row["refs"][ref][k] != sum(v[k] for v in by.values()) for k in KEYS):
                    pr[8].append(f"{split} {n} {ref}: structures do not add up to the total")
                if row["refs"][ref]["n_int"] != sum(js["references"][p][ref]["internal"] for p in by):
                    pr[8].append(f"{split} {n} {ref}: internal waters differ from the reference table")
    pr[7] += T.get("_calib_problems", [])
    if "calibration" in T:
        cut = lambda C, keep: {sp: {lab: {r: {k: v for k, v in q.items() if (k == "interval") == keep} for r, q in Q.items()}  # noqa: E731
                                          for lab, Q in P.items()} for sp, P in (C or {}).items()}
        same(cut(T["calibration"], False), cut(js.get("calibration"), False), "calibration", pr[7], tol=1e-9)
        same(cut(T["calibration"], True), cut(js.get("calibration"), True), "calibration ranges", pr[7], tol=RANGE_TOL)
        x = jload("results_xstruct/xstruct.json")["splits"]
        for split in a.splits:
            for r in map(str, XS.NEAR):
                mine, pub = T["calibration"][split]["reference"][r]["share"]["t02|five"], x[split]["estimate"][r]["share"]
                if abs(mine - pub) > 1e-9:
                    pr[7].append(f"{split} {r} Å: published share {pub:.4f}, {mine:.4f} here")
                same({"published": pub, "here": mine}, js.get("calibration_gate", {}).get(split, {}).get(r), f"calibration gate/{split}/{r}", pr[7])
    elif "calibration" in js:
        pr[7].append("the result file has a calibration, the stored carry results are missing")
    def rendered(fn):
        try:
            return fn(js)
        except (KeyError, IndexError, TypeError, ValueError, ZeroDivisionError) as e:  # a result file that cannot be rendered is a failure
            pr[9].append(f"the result file cannot be rendered ({type(e).__name__}: {e})")
            return None
    if md != rendered(render_md):
        pr[9].append("rescore.md is not the result file rendered")
    if rd is None:
        pr[9].append("README.md has no section written by `rescore.py readme`")
    elif "calibration" in js and all(s in js.get("splits", {}) for s in SPLITS) and rd != rendered(render_readme):
        pr[9].append("the README section is not the result file rendered")
    return pr


def report(pr, quiet=False):
    bad = [k for k in LINES if pr[k]]
    if not quiet:
        for k, text in LINES.items():
            print(f"{k:2d}  {'ok  ' if not pr[k] else 'FAIL'}  {text}")
            for p in pr[k][:6]:
                print(f"          {p}")
            if len(pr[k]) > 6:
                print(f"          ... and {len(pr[k]) - 6} more")
    return bad


def broken_results(js, md, rd, rng):
    """(what was broken, result file, write-up, README section): copies with one thing changed"""
    out = []

    def mut(label, fn):
        j = copy.deepcopy(js)
        fn(j)
        out.append((label, j, md, rd))
    splits = list(js["splits"])
    for split in splits:
        rows, C = js["splits"][split]["rows"], js["splits"][split]["comparisons"]
        names, keys = list(rows), list(C)
        pick = lambda xs: xs[int(rng.integers(len(xs)))]  # noqa: E731
        for ref in REFS:
            n = pick(names)
            mut(f"{split} {n}: false +1 under {ref}", lambda j, n=n, ref=ref: j["splits"][split]["rows"][n]["refs"][ref].__setitem__("false", j["splits"][split]["rows"][n]["refs"][ref]["false"] + 1))
            n, p = pick(names), pick(CI)
            mut(f"{split} {n} {p}: recovered -1 under {ref}", lambda j, n=n, ref=ref, p=p: j["splits"][split]["rows"][n]["refs"][ref]["by_structure"][p].__setitem__(
                "rec", j["splits"][split]["rows"][n]["refs"][ref]["by_structure"][p]["rec"] - 1))
            k = pick([k for k in keys if C[k][ref]["gain"] is not None])
            mut(f"{split} {k}: gain +0.2 under {ref}", lambda j, k=k, ref=ref: j["splits"][split]["comparisons"][k][ref].__setitem__("gain", j["splits"][split]["comparisons"][k][ref]["gain"] + 0.2))
            mut(f"{split} {k}: one structure's gain +0.2 under {ref}", lambda j, k=k, ref=ref: j["splits"][split]["comparisons"][k][ref]["gain_by_structure"].__setitem__(
                CI[0], j["splits"][split]["comparisons"][k][ref]["gain_by_structure"][CI[0]] + 0.2))
            k = pick([k for k in keys if C[k][ref].get("seed_gain") and None not in C[k][ref]["seed_gain"]])
            mut(f"{split} {k}: one seed's gain +0.2 under {ref}", lambda j, k=k, ref=ref: j["splits"][split]["comparisons"][k][ref]["seed_gain"].__setitem__(
                2, j["splits"][split]["comparisons"][k][ref]["seed_gain"][2] + 0.2))
            mut(f"{split} {k}: false difference +1 under {ref}", lambda j, k=k, ref=ref: j["splits"][split]["comparisons"][k][ref].__setitem__(
                "d_false", j["splits"][split]["comparisons"][k][ref]["d_false"] + 1))
        n = pick([n for n in names if "seeds" in rows[n]])
        mut(f"{split} {n}: a seed's placed count +1", lambda j, n=n: j["splits"][split]["rows"][n]["seeds"][3]["all"].__setitem__("placed", j["splits"][split]["rows"][n]["seeds"][3]["all"]["placed"] + 1))
        n = pick([n for n in names if "placed" in rows[n]["gate"]])
        mut(f"{split} {n}: published placed count +1 in the gate copy", lambda j, n=n: j["splits"][split]["rows"][n]["gate"].__setitem__("placed", j["splits"][split]["rows"][n]["gate"]["placed"] + 1))
        mut(f"{split} stage2/mean: threshold changed", lambda j: j["splits"][split]["rows"]["stage2/mean"].__setitem__("t", 0.01))
        n = pick([n for n in names if rows[n]["base"]])
        mut(f"{split} {n}: baseline list emptied", lambda j, n=n: j["splits"][split]["rows"][n].__setitem__("base", []))
        k = pick([k for k in keys if C[k]["verdict"]["all"] != "n/a"])
        mut(f"{split} {k}: reading under all five changed", lambda j, k=k: j["splits"][split]["comparisons"][k]["verdict"].__setitem__(
            "all", "loss" if j["splits"][split]["comparisons"][k]["verdict"]["all"] != "loss" else "gain"))
        mut(f"{split}: random control, mean false +1", lambda j: j["splits"][split]["controls"]["random_like"]["all"]["false"].__setitem__(
            0, j["splits"][split]["controls"]["random_like"]["all"]["false"][0] + 1))
        mut(f"{split}: random control, isolated count +1", lambda j: j["splits"][split]["controls"]["random_like"]["classes"].__setitem__(
            "2", j["splits"][split]["controls"]["random_like"]["classes"]["2"] + 1))
        n = pick(names)
        mut(f"{split} {n}: pipeline removed", lambda j, n=n: j["splits"][split]["rows"].pop(n))
        mut(f"{split} {n}: gate report says it failed", lambda j, n=n: j["splits"][split]["gates"].__setitem__(n, ["placed 1 against 2"]))
        mut(f"{split}: list of pipelines not rebuilt changed", lambda j: j["splits"][split]["not_rebuilt"].append("x"))
        if "tie_orders" in js["splits"][split]:
            mut(f"{split}: tie orders, mean recovered +1 under all five", lambda j: j["splits"][split]["tie_orders"]["all"]["rec"].__setitem__(
                0, j["splits"][split]["tie_orders"]["all"]["rec"][0] + 1))
            mut(f"{split}: tie orders, highest false +1", lambda j: j["splits"][split]["tie_orders"]["deposited"]["false"].__setitem__(
                2, j["splits"][split]["tie_orders"]["deposited"]["false"][2] + 1))
        for n in [n for n in names if "tied" in rows[n]][:2]:
            mut(f"{split} {n}: count of tied points +1", lambda j, n=n: j["splits"][split]["rows"][n]["tied"].__setitem__("tied", j["splits"][split]["rows"][n]["tied"]["tied"] + 1))
        if "calibration" in js:
            lab, r, y = pick(list(CALIB)), pick(["1.0", "1.5"]), pick(["t02|five", "own3|four", "missing|four", "missing2|four", "own3|big", "found|big"])
            mut(f"{split} calibration {lab} {r} {y}: share +0.01", lambda j, lab=lab, r=r, y=y: j["calibration"][split][lab][r]["share"].__setitem__(
                y, j["calibration"][split][lab][r]["share"][y] + 0.01))
            p = pick([p for p in CI if p in XS.RELATED])
            mut(f"{split} calibration {lab} {r} {p}: known-missing waters found +1", lambda j, lab=lab, r=r, p=p: j["calibration"][split][lab][r]["by_structure"][p]["missing"]["yardstick"].__setitem__(
                "found", j["calibration"][split][lab][r]["by_structure"][p]["missing"]["yardstick"]["found"] + 1))
            mut(f"{split} calibration {lab} {r} {p}: recovered known-missing waters found +1", lambda j, lab=lab, r=r, p=p: j["calibration"][split][lab][r]["by_structure"][p]["found"]["yardstick"].__setitem__(
                "found", j["calibration"][split][lab][r]["by_structure"][p]["found"]["yardstick"]["found"] + 1))
            mut(f"{split} calibration {lab} {r} {p}: direct count +1", lambda j, lab=lab, r=r, p=p: j["calibration"][split][lab][r]["by_structure"][p]["related"]["placed"].__setitem__(
                "found", j["calibration"][split][lab][r]["by_structure"][p]["related"]["placed"]["found"] + 1))
            mut(f"{split} calibration {lab} {r} {p}: direct count, random points found elsewhere +1", lambda j, lab=lab, r=r, p=p: j["calibration"][split][lab][r]["by_structure"][p]["related"]["random"]["elsewhere"].__setitem__(
                "found", j["calibration"][split][lab][r]["by_structure"][p]["related"]["random"]["elsewhere"]["found"] + 1))
            y2 = pick(["t02|five", "missing|four", "missing|big", "found|big", "own3|big"])
            mut(f"{split} calibration {lab} {r} {y2}: upper end of the range +0.03", lambda j, lab=lab, r=r, y2=y2: j["calibration"][split][lab][r]["interval"][y2].__setitem__(
                1, j["calibration"][split][lab][r]["interval"][y2][1] + 0.03))
            mut(f"{split} calibration {lab} {r}: a small yardstick counted as large", lambda j, lab=lab, r=r: j["calibration"][split][lab][r]["big"]["missing"].append("8OM1"))
            mut(f"{split} calibration gate: share here +0.01", lambda j: j["calibration_gate"][split]["1.0"].__setitem__("here", j["calibration_gate"][split]["1.0"]["here"] + 0.01))
    p = CI[int(rng.integers(len(CI)))]
    mut(f"references {p}: internal waters +1 under all five", lambda j: j["references"][p]["all"].__setitem__("internal", j["references"][p]["all"]["internal"] + 1))
    lines = md.split("\n")
    cells = [i for i, ln in enumerate(lines) if ln.startswith("| ") and re.search(r"\d", ln)]
    for i in rng.choice(cells, 12, replace=False):
        ds = [m.start() for m in re.finditer(r"\d", lines[i])]
        k = ds[int(rng.integers(len(ds)))]
        new = lines[:i] + [lines[i][:k] + str((int(lines[i][k]) + 1) % 10) + lines[i][k + 1:]] + lines[i + 1:]
        out.append((f"write-up line {i + 1}: one digit changed", js, "\n".join(new), rd))
    ds = [m.start() for m in re.finditer(r"\d", rd or "")]
    for k in rng.choice(ds, min(8, len(ds)), replace=False):
        out.append((f"README section, character {k}: one digit changed", js, md, rd[:k] + str((int(rd[k]) + 1) % 10) + rd[k + 1:]))
    return out


def check(a):
    js = json.load(open(os.path.join(a.out, "rescore.json")))
    md = open(os.path.join(a.out, "rescore.md")).read()
    rd = readme_section()
    T = route2(a)
    bad = report(judge(a, T, js, md, rd))
    n_place = sum(T["splits"][s]["placement_rows_checked"] for s in a.splits)
    print(f"placements checked by the second route: {n_place} pipelines; tallies: {sum(len(T['splits'][s]['rows']) for s in a.splits)} pipelines")
    if not a.tamper:
        print("PASS" if not bad else f"FAIL: lines {bad}")
        sys.exit(1 if bad else 0)
    rng, hits, missed = np.random.default_rng(11), {k: 0 for k in LINES}, []
    cases = broken_results(js, md, rd, rng)
    for label, j, m, r_ in cases:
        b = report(judge(a, T, j, m, r_), quiet=True)
        for k in b:
            hits[k] += 1
        if not b:
            missed.append(label)
    n_file = len(cases)
    # broken copies of the stored data: the second route is run again on the copy
    tmp = os.path.join(a.work, "broken")
    os.makedirs(tmp, exist_ok=True)

    n_data = 0

    def data_case(label, name, fn, changed):
        nonlocal missed, n_data
        n_data += 1
        d = dict(np.load(os.path.join(a.work, name)))
        fn(d)
        for f in os.listdir(a.work):
            if f.endswith(".npz") and f != name and not os.path.exists(os.path.join(tmp, f)):
                os.symlink(os.path.abspath(os.path.join(a.work, f)), os.path.join(tmp, f))
        if os.path.lexists(os.path.join(tmp, name)):
            os.remove(os.path.join(tmp, name))
        np.savez(os.path.join(tmp, name), **d)
        a2 = copy.copy(a)
        a2.work = tmp
        b = report(judge(a2, route2(a2, reuse=T, changed=changed), js, md, rd), quiet=True)
        os.remove(os.path.join(tmp, name))
        os.symlink(os.path.abspath(os.path.join(a.work, name)), os.path.join(tmp, name))
        for k in b:
            hits[k] += 1
        if not b:
            missed.append(label)
        print(f"  broken data: {label}: lines {b}", flush=True)
    s0 = a.splits[0]

    def drop(d, key):
        on = np.flatnonzero(d[key + "|s"] >= 0.5)[len(d[key + "|s"]) // 20]
        d[key + "|i"], d[key + "|s"] = np.delete(d[key + "|i"], on), np.delete(d[key + "|s"], on)

    def shift(d, key):
        x = d[key + "|i"].copy()
        x[7] = x[7] + 3
        d[key + "|i"] = x
    data_case("a placed water removed from the reference pipeline", f"place_{s0}.npz", lambda d: drop(d, f"ctx/ref|ens|{CI[0]}"), (f"place_{s0}",))
    data_case("a placed water of Model A moved to another grid point", f"place_{s0}.npz", lambda d: shift(d, f"ab/A_h4@{NMS_R}|ens|{CI[1]}"), (f"place_{s0}",))
    data_case("a seed's placed water removed", f"place_{s0}.npz", lambda d: drop(d, f"train/shell/pub|s2|{CI[2]}"), (f"place_{s0}",))
    data_case("a random draw replaced by another draw's points", f"place_{s0}.npz",
              lambda d: d.__setitem__(f"ctl|random_like|0|{CI[0]}", d[f"ctl|random|0|{CI[0]}"]), (f"place_{s0}",))
    data_case("a random tie order replaced by another draw's waters", f"place_{s0}.npz",
              lambda d: d.__setitem__(f"tie|0|{CI[0]}", d[f"tie|1|{CI[0]}"]), (f"place_{s0}",))
    data_case("a tie-free pipeline's placed water removed", f"place_{s0}.npz", lambda d: drop(d, f"ties/ref64|ens|{CI[3]}"), (f"place_{s0}",))
    data_case("an added water removed from a reference", "refs.npz",
              lambda d: (d.__setitem__(f"{CI[2]}_all_add", d[f"{CI[2]}_all_add"][1:]), d.__setitem__(f"{CI[2]}_all_int", d[f"{CI[2]}_all_int"][1:])), ("refs",) + tuple(f"place_{s}" for s in a.splits))
    if "calibration" in js:
        def flip(d):
            k = f"{CI[0]}|missing|{[b for b in CI if b not in (CI[0], XS.RELATED[CI[0]])][0]}|"
            x = d[k + "dw"].copy()
            x[np.flatnonzero(d[k + "ok"] & (x > 2.0))[:5]] = 0.5
            d[k + "dw"] = x
        data_case("five known-missing waters marked as found", "calib.npz", flip, ("calib",))
        km = f"{[p for p in CI if p in XS.RELATED][-1]}|msel|{s0}|reference"
        data_case("a recovered known-missing water dropped from the like-for-like yardstick", "calib.npz", lambda d: d.__setitem__(km, d[km][1:]), ("calib",))
    n_all = n_file + n_data
    print(f"broken copies caught: {n_all - len(missed)} of {n_all} ({n_file} of the result file and write-up, {n_all - n_file} of the stored data)")
    for m in missed:
        print(f"  NOT caught: {m}")
    quiet = [k for k in LINES if hits[k] == 0]
    print("lines set off by broken copies: " + ", ".join(f"{k} ({hits[k]})" for k in LINES if hits[k]))
    print("lines that no broken copy sets off: " + (", ".join(map(str, quiet)) if quiet else "none"))
    ok = not bad and not missed
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


# ----------------------------------------------------------------------------- README section
README_HEAD = "### Earlier Complex I comparisons, tallied against the waters of all five structures"
README_END = "<!-- end of the section written by scripts/rescore.py readme -->"


def render_readme(res):
    """the README section, every number from the result file (`check` compares the README with it)"""
    S = res["splits"]
    o = S["ci_out"]
    ro, co, cl = o["rows"], o["comparisons"], S["ci_loso"]["comparisons"]
    n_both = n_same = n_flip = n_clear = n_keep = 0
    sign, ratio = [], []
    for Sp in S.values():
        for k, c in Sp["comparisons"].items():
            v0, v1 = c["verdict"]["deposited"], c["verdict"]["all"]
            if "n/a" in (v0, v1):
                continue
            n_both += 1
            n_same += v0 == v1
            n_flip += {v0, v1} == {"gain", "loss"}
            n_clear += v0 != "unclear"
            n_keep += v0 != "unclear" and v0 == v1
            g0, g1 = c["deposited"]["gain"], c["all"]["gain"]
            if g0 * g1 < 0:
                sign.append(max(abs(g0), abs(g1)))
            if v0 == v1 and v0 != "unclear":
                ratio.append(g1 / g0)
    ref = ro["ctx/ref"]["refs"]
    d, al = ref["deposited"], ref["all"]
    per100 = lambda t: 100.0 * t["false"] / t["n_int"]  # noqa: E731
    cal = res["calibration"]["ci_out"]["reference"]
    c10, c15 = cal["1.0"], cal["1.5"]
    rng = lambda q, k: f"{100.0 * q['share'][k]:.0f}% ({100.0 * q['interval'][k][0]:.0f}–{100.0 * q['interval'][k][1]:.0f}%)"  # noqa: E731
    up = lambda c, r="all": f"{sum(v is not None and v > 0 for v in c[r]['gain_by_structure'].values())} of {sum(v is not None for v in c[r]['gain_by_structure'].values())}"  # noqa: E731
    kb, kb64 = f"ab/B_h4@{NMS_R}|ab/Efull@{NMS_R}", f"ab/B_h64-32@{NMS_R}|ab/Efull@{NMS_R}"
    kr, k2, kp = f"ctx/ref|ab/Efull@{MIN_SEP}", f"stage2/mean|ab/Efull@{MIN_SEP}", f"ab/B_h4@{NMS_R}|ab/E@{NMS_R}"
    big = c10["big"]["missing"]
    two = " and ".join(big)
    L = [README_HEAD, "",
         f"**Tallied against the waters of all five structures instead of each structure's own, {n_keep} of the {n_clear} earlier Complex I comparisons read as a gain "
         f"or a loss keep that reading and {n_flip} turn into the opposite ({n_same} of {n_both} read the same, counting those unclear under both). One earlier "
         f"conclusion changes for another reason: with the tied scores of the energy baseline ordered, Model B trained on X-ray proteins only is "
         f"{sg(co[kb]['deposited']['gain'])} points against Dowser's energy alone on Complex I at the same false count ({up(co[kb], 'deposited')} structures with a gain); "
         f"it was published as level ({sg(co[kp]['deposited']['gain'])}). The reference pipeline's false count falls by "
         f"{100.0 * (d['false'] - al['false']) / d['false']:.0f}% ({nf(d['false'])} → {nf(al['false'])}), not by half. About {100.0 * c10['share']['found|big']:.0f}% of its "
         f"isolated false waters behave like real waters by a like-for-like yardstick on {two} (range {100.0 * c10['interval']['found|big'][0]:.0f}–"
         f"{100.0 * c10['interval']['found|big'][1]:.0f}%), against {100.0 * c10['share']['own3|big']:.0f}% ({100.0 * c10['interval']['own3|big'][0]:.0f}–"
         f"{100.0 * c10['interval']['own3|big'][1]:.0f}%) with the earlier yardstick on the same structures" +
         ("; the two ranges overlap" if c10['interval']['found|big'][0] <= c10['interval']['own3|big'][1] else "") + ".** "
         f"Files: `results_rescore/` (`rescore.md` has every table).", "",
         "How it is measured. Every earlier pipeline is placed again from its stored scores and has to give its published numbers again "
         f"({sum(not Sp['gates'][n] for Sp in S.values() for n in Sp['rows'] if Sp['rows'][n]['gate'])} of "
         f"{sum(bool(Sp['rows'][n]['gate']) for Sp in S.values() for n in Sp['rows'])} do). It is then tallied against three water sets: the structure's own "
         "deposited waters, those plus the related structure's waters, and those plus the waters of all four other structures (carried over where this "
         "structure has no water within 2.4 Å). Gain = recovery minus the baseline's recovery at the same number of false waters, in points of the set's "
         "internal waters. Reference pipeline = Model B with near-miss and hard negatives, waters 2.4 Å apart. " + RULE, "",
         "| Comparison (same-false gain, points) | held out: deposited | all five | structures with a gain (all five) | reading (all five) | "
         "leave-one-out: deposited | all five | structures with a gain (all five) | reading (all five) |",
         "|---|---|---|---|---|---|---|---|---|"]
    for title, items in FIG:
        L.append(f"| *{title}* | | | | | | | | |")
        for key, label in items:
            cells = []
            for sp in ("ci_out", "ci_loso"):
                c = S[sp]["comparisons"].get(key)
                if c is None or c["all"]["gain"] is None:
                    cells += ["–", "–", "–", "–"]
                else:
                    cells += [sg(c["deposited"]["gain"]), f"**{sg(c['all']['gain'])}**", up(c), c["verdict"]["all"]]
            L.append(f"| {label} | " + " | ".join(cells) + " |")
    sd = []
    for title, items in FIG:
        for key, label in items:
            g = co.get(key, {}).get("all", {}).get("seed_gain")
            if g and None not in g:
                sd.append(f"{label} {sg(float(np.mean(g)))} ± {np.std(g, ddof=1):.1f}")
    L += ["", "Spread over the five seeds or refits (held out, all five; mean ± sd (n − 1) of the single-seed gains): " + "; ".join(sd) + "."]
    L += ["", f"Gains that are called a gain or a loss under both sets keep a median {100.0 * float(np.median(ratio)):.0f}% of their size in points "
          f"(the set they are a percentage of is larger). The pooled gain changes sign in {len(sign)} of {n_both} comparisons, none of them above "
          f"{max(sign):.1f} points on either side." if sign else "", "",
          "![Same-false gain of the earlier comparisons under both water sets](results_rescore/rescore_gains.png)", "",
          f"**What the fuller set explains** (Complex I held out). Counts, because the sets differ in size: the reference pipeline's false rate per 100 "
          f"waters drops from {per100(d):.0f} to {per100(al):.0f}, mostly because the water set grows from {nf(d['n_int'])} to {nf(al['n_int'])}.", "",
          "| | placed | false, deposited | false, all five | explained by all five | missing waters found within 1 Å |", "|---|---|---|---|---|---|"]
    mf = lambda t: f"{nf(t['missing_found'])} of {nf(t['missing_int'])} ({100.0 * t['missing_found'] / t['missing_int']:.1f}%)"  # noqa: E731
    for n, lab in (("train/base/pub", "published pipeline (Model B, 2.8 Å apart)"), ("ctx/ref", "reference pipeline"), ("stage2/mean", "second stage, mean of five fits")):
        t = ro[n]["refs"]
        L.append(f"| {lab} | {nf(t['deposited']['placed'])} | {nf(t['deposited']['false'])} | {nf(t['all']['false'])} | "
                 f"{nf(t['deposited']['false'] - t['all']['false'])} ({100.0 * (t['deposited']['false'] - t['all']['false']) / t['deposited']['false']:.1f}%) | {mf(t['all'])} |")
    for cname, lab in (("random", "random candidate points, the reference pipeline's count per structure"),
                       ("random_like", "random points with the reference pipeline's surroundings")):
        q = o["controls"][cname]
        m = lambda r, k: q[r][k][0]  # noqa: E731
        L.append(f"| {lab} | {nf(m('deposited', 'placed'))} | {nf(m('deposited', 'false'))} | {nf(m('all', 'false'))} | "
                 f"{nf(m('deposited', 'false') - m('all', 'false'))} ({100.0 * (m('deposited', 'false') - m('all', 'false')) / m('deposited', 'false'):.1f}%) | "
                 f"{nf(m('all', 'missing_found'))} of {nf(m('all', 'missing_int'))} ({100.0 * m('all', 'missing_found') / m('all', 'missing_int'):.1f}%) |")
    cls = o["controls"]["random_like"]["classes"]
    bs_d, bs_a = d["by_structure"], al["by_structure"]
    L += ["", f"Random rows: mean of {res['settings']['n_draws']} draws. \"Same surroundings\" = as many points on a deposited water ({nf(cls['0'])}), beside one "
          f"({nf(cls['1'])}) and isolated ({nf(cls['2'])}) as the reference pipeline places. The reference pipeline finds "
          f"{al['missing_found'] / o['controls']['random_like']['all']['missing_found'][0]:.1f} times as many missing waters as those points. "
          "The explained share of the reference pipeline's false waters differs by structure: " +
          "; ".join(f"{p} {nf(bs_d[p]['false'] - bs_a[p]['false'])} of {nf(bs_d[p]['false'])} ({100.0 * (bs_d[p]['false'] - bs_a[p]['false']) / bs_d[p]['false']:.1f}%)" for p in bs_d) + ".", ""]
    e, ef = ro[f"ab/E@{NMS_R}"]["refs"]["deposited"], ro[f"ab/Efull@{NMS_R}"]["refs"]["deposited"]
    L += [f"**The published Dowser-energy baseline was {100.0 * (ef['rec'] - e['rec']) / e['n_int']:.1f} points too low.** " + tie_text(o), "",
          f"Against energy alone with its ties ordered, at the same false count: Model B (4-2) trained on X-ray proteins only is {sg(co[kb]['deposited']['gain'])} points "
          f"({up(co[kb], 'deposited')} structures with a gain; {sg(co[kb]['all']['gain'])} against all five) and the 64-32-2 network {sg(co[kb64]['deposited']['gain'])}; "
          f"leave-one-out Model B is {sg(cl[kb]['deposited']['gain'])} ({up(cl[kb], 'deposited')}). The reference pipeline is {sg(co[kr]['deposited']['gain'])} "
          f"({up(co[kr], 'deposited')}; {sg(co[kr]['all']['gain'])} against all five) and the second stage, mean of five fits, {sg(co[k2]['deposited']['gain'])} "
          f"({up(co[k2], 'deposited')}; {sg(co[k2]['all']['gain'])} against all five); leave-one-out {sg(cl[kr]['deposited']['gain'])} and {sg(cl[k2]['deposited']['gain'])}. "
          "The X-ray energy row was not re-run here.", ""]
    q = c10["by_structure"]
    lo = res["calibration"]["ci_loso"]["reference"]["1.0"]
    small = [p for p in CI if "missing" in q[p] and p not in big]
    fc = lambda x: f"{nf(x['found'])} of {nf(x['comparable'])}"  # noqa: E731
    notrec = lambda p: {k: q[p]["missing"]["yardstick"][k] - q[p]["found"]["yardstick"][k] for k in ("found", "comparable")}  # noqa: E731
    n_comp, n_iso = sum(q[p]["found"]["placed"]["comparable"] for p in big), sum(q[p]["false_isolated"] for p in big)
    L += ["**How many isolated false waters are real.** The earlier estimate placed their rate of being found in another structure between random points and "
          "the structure's own waters, on five structures. Three yardsticks are added. *Known-missing waters*: the related structure's waters at sites where this "
          "structure has none, searched for in the remaining three structures. *Known-missing waters the pipeline recovers* (like for like): the pipeline places "
          "waters at well-conserved sites, and the known-missing waters it recovers are found in the other structures more often than the ones it misses (" +
          "; ".join(f"{p}: {fc(q[p]['found']['yardstick'])} against {fc(notrec(p))}" for p in big) + "), so a false water it placed is compared with real waters it "
          "places. *Own waters, same targets*: the earlier yardstick with the same three target structures, because shares with different targets cannot be "
          f"compared. Only {two} have enough known-missing waters (at least {BIG}) to carry a share.", "",
          f"| Reference pipeline, held out | five structures: own waters, four targets (as published) | {two}, three targets: own waters | known-missing waters | "
          "known-missing waters the pipeline recovers (like for like) |", "|---|---|---|---|---|",
          f"| within 1.0 Å | {rng(c10, 't02|five')} | {rng(c10, 'own3|big')} | {rng(c10, 'missing|big')} | **{rng(c10, 'found|big')}** |",
          f"| within 1.5 Å | {rng(c15, 't02|five')} | {rng(c15, 'own3|big')} | {rng(c15, 'missing|big')} | **{rng(c15, 'found|big')}** |", "",
          f"Brackets: middle 95% when every rate is drawn again from its own counts ({N_BOOT:,} draws; waters treated as independent, so too narrow where "
          f"neighbouring waters are found together). Leave-one-out, the last three columns at 1.0 Å: {rng(lo, 'own3|big')}, {rng(lo, 'missing|big')}, "
          f"{rng(lo, 'found|big')}. With all four structures that have a related one the known-missing share is {rng(c10, 'missing|four')}" +
          (", but " + " and ".join(f"{p} ({q[p]['missing']['yardstick']['found']} of {q[p]['missing']['yardstick']['comparable']} found)" for p in small) +
           " carry too few known-missing waters" if small else "") +
          f". The shares describe the isolated false waters that can be compared in at least one target structure ({nf(n_comp)} of {nf(n_iso)} in {two}). "
          "Direct count: " + "; ".join(f"{nf(q[p]['related']['placed']['found'])} of {nf(q[p]['related']['placed']['n'])} isolated false waters of {p} "
                                       f"({100.0 * q[p]['related']['placed']['found'] / q[p]['related']['placed']['n']:.0f}%) have a water of the related structure within 1 Å "
                                       f"(random isolated points: {100.0 * q[p]['related']['random']['found'] / q[p]['related']['random']['n']:.0f}%)" for p in big) + ".", "",
          "Every column is an estimate, not a bound: yardstick waters are modelled in one other structure, so better ordered than a typical unmodelled water (share "
          "too low); some are missing here because the site differs (share too high); random points are less water-like than wrong placements (share too high); "
          "the like-for-like column removes only the selection that can be measured.", "",
          "**Limits.**",
          "- All five is still incomplete (false count too high), and carried waters come from other species and need not exist here (false count too low): the "
          "false count under all five is an estimate.",
          "- Seeds measure the spread of training, not of the five structures; the count of structures that agree is the more cautious guide.",
          f"- The share of isolated false waters that are real rests on two structures ({two}); 7ZMB has no related structure.",
          "- Scores stored in single precision tie, and the order in which tied points are placed changes the result (paragraph on the energy baseline above); "
          "the published numbers keep the published order.", "",
          "**Checked** (`rescore.py check --tamper`, " + str(len(LINES)) + " lines): every placement, tally, gain, reading, random control, tie order and calibration "
          "number by a second route (cell lookup instead of a tree, plain-distance placement, other draws for the ranges); every pipeline against its earlier result "
          "file; this section and `rescore.md` against the result file; broken copies of the result file, the write-up and the stored data have to fail.",
          "", README_END]
    return "\n".join(L) + "\n"


# ----------------------------------------------------------------------------- figure
FIG = [("against the published pipeline or its counterpart", [
            ("ab/B_h4@2.8|ab/A_h4@2.8", "physics inputs (B against A), 4-2"),
            ("ab/B_h64-32@2.8|ab/A_h64-32@2.8", "physics inputs (B against A), 64-32-2"),
            ("k30/B_h4@2.8|ab/B_h4@2.8", "30 nearest atoms against 10 (B, 4-2)"),
            ("train/base/s24|train/base/pub", "waters 2.4 Å apart instead of 2.8"),
            ("train/hn/pub|train/base/pub", "hard negatives"),
            ("train/shell/pub|train/base/pub", "near-miss negatives"),
            ("train/shellhn/s24|train/base/pub", "near-miss + hard negatives, 2.4 Å (the reference pipeline)")]),
       ("against the reference pipeline", [
            ("ctx/wP|ctx/ref", "Model C (neighbouring waters), two-pass"),
            ("ctx/wXo|ctx/ref", "Model C, crystal waters as context (oracle)"),
            ("ctx/jref|ctx/ref", "swap step"),
            ("mine/blk|ctx/ref", "mined negatives (placed blockers)"),
            ("stage2/single|ctx/ref", "second stage, one fit"),
            ("stage2/mean|ctx/ref", "second stage, mean of five fits"),
            ("stage2/control|ctx/ref", "second stage, shuffled labels (control)")]),
       ("against Dowser's energy alone, ties ordered by the energy", [
            (f"ab/B_h4@{NMS_R}|ab/Efull@{NMS_R}", "Model B, original training set, 2.8 Å (the published pipeline)"),
            (f"ctx/ref|ab/Efull@{MIN_SEP}", "the reference pipeline, 2.4 Å"),
            (f"stage2/mean|ab/Efull@{MIN_SEP}", "second stage, mean of five fits")])]
INK, INK2, GRID, SHADE = "#191919", "#666666", "#e6e6e6", {"deposited": "#84b9f3", "all": "#1b64be"}  # one hue, two steps (validated as an ordinal pair)


def figure(a):
    """same-false gain of the main earlier comparisons under the deposited and the all-five reference"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    js = json.load(open(os.path.join(a.out, "rescore.json")))
    splits = [s for s in SPLITS if s in js["splits"]]
    n = sum(len(g[1]) for g in FIG) + len(FIG)
    fig, axs = plt.subplots(1, len(splits), figsize=(6.3 * len(splits) + 3.4, 0.36 * n + 1.5), sharey=True, squeeze=False)
    for ax, split in zip(axs[0], splits):
        C, y, ticks = js["splits"][split]["comparisons"], 0, []
        for title, items in FIG:
            ax.text(0.0, y, title, transform=ax.get_yaxis_transform(), fontsize=9, color=INK2, va="center", ha="left", style="italic", zorder=4,
                    bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
            y += 1
            for key, label in items:
                if key in C and C[key]["deposited"]["gain"] is not None and C[key]["all"]["gain"] is not None:
                    g0, g1 = C[key]["deposited"]["gain"], C[key]["all"]["gain"]
                    ax.plot([g0, g1], [y, y], color="#b3b3b3", lw=2, zorder=2, solid_capstyle="round")
                    for ref, g in (("deposited", g0), ("all", g1)):
                        ax.plot(g, y, "o", ms=9, color=SHADE[ref], mec="white", mew=2, zorder=3)
                    right = g1 >= g0
                    ax.annotate(f"{g1:+.1f}".replace("-", "−"), (g1, y), xytext=(9 if right else -9, 0), textcoords="offset points", fontsize=9,
                                color=INK, va="center", ha="left" if right else "right", zorder=5, bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
                ticks.append((y, label))
                y += 1
        ax.axvline(0, color=INK2, lw=1, zorder=1)
        ax.set_yticks([t for t, _ in ticks])
        ax.set_yticklabels([l for _, l in ticks], fontsize=9.5, color=INK)
        ax.set_ylim(y - 0.4, -0.7)
        ax.set_title(SPLITS[split], fontsize=10.5, loc="left", color=INK)
        ax.set_xlabel("recovery gained at the same number of false waters (percentage points)", fontsize=9.5, color=INK2)
        ax.grid(axis="x", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(axis="both", length=0, labelcolor=INK2)
        ax.tick_params(axis="y", labelcolor=INK)
        lo, hi = ax.get_xlim()
        ax.set_xlim(lo - 0.12 * (hi - lo), hi + 0.12 * (hi - lo))
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
    h = [plt.Line2D([], [], marker="o", ls="", ms=9, color=SHADE[r], mec="white", mew=2) for r in ("deposited", "all")]
    fig.legend(h, ["tallied against the deposited waters (as published)", "tallied against the waters of all five structures (value shown)"], loc="lower center",
               ncol=2, frameon=False, fontsize=9.5, labelcolor=INK)
    fig.suptitle("No earlier Complex I gain or loss is reversed when tallied against the waters of all five structures", x=0.01, ha="left", fontsize=12, color=INK)
    fig.tight_layout(rect=(0, 0.05, 1, 0.97))
    fig.savefig(os.path.join(a.out, "rescore_gains.png"), dpi=200, facecolor="white")
    print("wrote", os.path.join(a.out, "rescore_gains.png"))


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run", "calib", "check", "figure", "md", "readme"])
    ap.add_argument("--ci-dir", default="../../wang-py/dowsernn/test_data", help="folder with the 5 Complex I PDB files")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--features-k30", default="data/features_k30")
    ap.add_argument("--runs", default="data/runs")
    ap.add_argument("--runs-k30", default="data/runs_k30")
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--wctx", default="data/wctx")
    ap.add_argument("--position", default="data/position")
    ap.add_argument("--work", default="data/rescore", help="placements and references, kept for `check`")
    ap.add_argument("--out", default="results_rescore")
    ap.add_argument("--splits", nargs="*", default=list(SPLITS))
    ap.add_argument("--groups", nargs="*", default=list(GROUPS))
    ap.add_argument("--n-random", type=int, default=2000, help="random isolated points per structure (as xstruct.py)")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--jobs", type=int, default=2, help="splits run side by side")
    ap.add_argument("--pswap", action="store_true", help="also rebuild the swap step scored by Model C (slow)")
    ap.add_argument("--no-calibration", action="store_true")
    ap.add_argument("--tamper", action="store_true", help="check: also confirm that broken copies of the results fail")
    a = ap.parse_args()
    if a.cmd == "run":
        cmd_run(a)
    elif a.cmd == "calib":
        cmd_calib(a)
    elif a.cmd == "readme":
        print(render_readme(json.load(open(os.path.join(a.out, "rescore.json")))), end="")
    elif a.cmd == "md":
        res = json.load(open(os.path.join(a.out, "rescore.json")))
        text = render_md(res)  # rendered before the file is opened: a failure leaves the old write-up in place
        open(os.path.join(a.out, "rescore.md"), "w").write(text)
    elif a.cmd == "check":
        check(a)
    else:
        figure(a)


if __name__ == "__main__":
    main()
