#!/usr/bin/env python3
"""A position step after placement: each placed water is moved to the centre of the scored points around it.

Where the final list loses deposited waters (counted before anything was built): of the 1,167 deposited internal waters
it misses, 1,036 have a p >= 0.5 point within 1 A and a placed water 1 to 2.4 A away. The site is found and the water
is put beside it. So the sites and their order are left as they are, and each placed water is moved inside its site.

The step, per placed water, best first:
  target   the centre of the p >= 0.5 points within R of the water, weighted by w (the points' p, q x p or (q x p)^4)
  limits   the new position must be at least 2.4 A from every heavy atom, from the final positions of the waters ranked
           above it and from the first positions of the waters ranked below it; else 3/4, 1/2, 1/4 of the move is tried;
           else the water stays
It reads the candidate points, their scores and the structure's atoms: no water, no map, nothing trained.

Rule (loop records, commit 3720ea0, before any result chosen without the tested structure): the setting (R, w) of a
structure is the one with the most deposited + map waters found on the other four. A variant is kept only if, at the
same number of placed waters, deposited + map waters found rise by at least 1 point of both sets together, at least
four of five structures rise, deposited waters found do not fall by more than 1 point, map waters found do not fall,
and the share of new waters on a density peak does not fall by more than 1 point. Among kept variants the highest;
within 1 point the one with less machinery. Variants named after the first results are marked as later.

  run    -> <out>/recentre.md, recentre.json, recentre_waters.csv
  check  the page's numbers again (the step, the match radii, the settings used alone), the limits, the tally against
         ci_only's, predict.py --recentre on a stored outside run, three broken copies that must be caught
"""
import argparse
import csv
import json
import os
import sys

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ci_only as CO  # noqa: E402
import xstruct as XS  # noqa: E402
from evaluate import MATCH_R  # noqa: E402
from followup import MIN_SEP, ens_p  # noqa: E402
from train import CI_IDS  # noqa: E402

EPS = 1e-6
N_REF = CO.N_REF
RUNS = [("reported run", "stage2_v2_rest.npz", "v2_B_h4.npz"), ("second run", "stage2_v2.h4.s2_rest_s5.npz", "v2_B_h4.s2.npz"), ("third run", "stage2_v2.h4.s3_rest_s10.npz", "v2_B_h4.s3.npz")]
RADII, WEIGHTS = (1.0, 1.5, 2.0), ("p", "qp", "qp4")
SETTINGS = [(R, w) for R in RADII for w in WEIGHTS]  # the nine settings of the brief
FRACTIONS = (1.0, 0.75, 0.5, 0.25)
NEW = (1.5, "qp")  # the setting for a structure outside the five (predict.py --recentre): the best on all five; compute() stops if the results say otherwise
CONDITIONS = ("both sets together rise by at least 1 point", "at least four of five structures rise", "deposited waters found do not fall by more than 1 point",
              "map waters found do not fall", "the share of new waters on a density peak does not fall by more than 1 point")
KEYS = ("placed", "n_int", "found", "n_map", "map_found", "deposited", "beside", "new", "new_density")


# ----------------------------------------------------------------------------- the step
def centre(px, tree, w, pos, R):
    """for each position: the centre of the points px within R, weighted by w; the position itself where there are none"""
    out = pos.copy()
    for k, nb in enumerate(tree.query_ball_point(pos, R)):
        if len(nb):
            nb = np.asarray(nb, int)
            if w[nb].sum() > 0:
                out[k] = (px[nb] * w[nb][:, None]).sum(0) / w[nb].sum()
    return out


def limits(orig, prop, heavy, on=True):
    """the moves that the 2.4 A limits allow, waters best first. Returns the final positions and how many moves were made in full,
    shortened, not at all (stays: the limits hold the water) or were not asked for (none: the target is the water's own position). on=False: every move is made in full (a broken copy for the self-check)"""
    n, final, st = len(orig), orig.copy(), {"full": 0, "shortened": 0, "stays": 0, "none": 0}
    lim2 = (MIN_SEP - EPS) ** 2
    for k in range(n):
        if np.allclose(prop[k], orig[k]):  # the target is the water's own position: no move to make
            st["none"] += 1
            continue
        for f in FRACTIONS:
            x = orig[k] + f * (prop[k] - orig[k])
            if on and (heavy.query(x)[0] < MIN_SEP - EPS or (k and (((final[:k] - x) ** 2).sum(1) < lim2).any()) or (k < n - 1 and (((orig[k + 1:] - x) ** 2).sum(1) < lim2).any())):
                continue
            final[k] = x
            st["full" if f == 1.0 else "shortened"] += 1
            break
        else:
            st["stays"] += 1
    return final, st


ROUND = 2e-3  # positions are kept to three decimals, as a coordinate file holds them: two rounded positions can come this much closer


def limits_hold(x, heavy):
    return bool(cKDTree(x).query(x, k=2)[0][:, 1].min() >= MIN_SEP - ROUND and heavy.query(x)[0].min() >= MIN_SEP - ROUND)


def weight(d, w):
    return d["p"] if w == "p" else d["val"] if w == "qp" else d["val"] ** 4


def step(d, R, w, rounds=1, on=True):
    """the placed waters of one structure after the step: positions (best first, to three decimals) and the count of moves of the last round"""
    x, st = d["orig"].copy(), None
    for _ in range(rounds):
        x, st = limits(x, centre(d["px"], d["pt"], weight(d, w) if isinstance(w, str) else w, x, R), d["heavy"], on)
    return np.round(x, 3), st


def site_inputs(xyz, lst, pool, q, p, heavy):
    """all that the step reads of one structure: candidate points, the placed list, the p >= 0.5 points with q and p, the heavy atoms"""
    return {"orig": xyz[lst], "px": xyz[pool], "pt": cKDTree(xyz[pool]), "p": p[pool].astype(np.float64), "val": q.astype(np.float64) * p[pool].astype(np.float64), "heavy": heavy}


def load_lists(a, E, stage2, scores):
    S2, SC, D = np.load(os.path.join(a.work, stage2)), np.load(os.path.join(a.work, "scores", scores)), {}
    for T in CI_IDS:
        p = ens_p(SC[T])
        assert np.array_equal(np.flatnonzero(p >= 0.5), S2[f"{T}|pool"]), "the stored second stage and the stored scores do not belong together"
        D[T] = site_inputs(E.cand[T]["xyz"], S2[f"{T}|i"], S2[f"{T}|pool"], S2[f"{T}|q"], p, E.S[T]["heavy_tree"])
        D[T].update(lst=S2[f"{T}|i"], pool=S2[f"{T}|pool"])
    return D


# ----------------------------------------------------------------------------- tally by position
def tally_xyz(E, pid, xa):
    """ci_only.tally's counts for positions that need not be grid points"""
    cd, s = E.cand[pid], E.S[pid]
    k = XS.klass(cKDTree(cd["water"]).query(xa)[0])
    pk, new, t = E.peak(pid, xa) >= E.h_min, k == 2, cKDTree(xa)
    near = lambda x: int((t.query(x)[0] <= MATCH_R).sum())  # noqa: E731
    return {"placed": int(len(xa)), "n_int": int(len(cd["pos"])), "found": near(cd["pos"]), "n_map": int(len(s["map_waters"])), "map_found": near(s["map_waters"]),
            "deposited": int((k == 0).sum()), "beside": int((k == 1).sum()), "new": int(new.sum()), "new_density": int((new & pk).sum())}


def total(by):
    return {k: sum(by[p][k] for p in CI_IDS) for k in KEYS}


def both(by, ids=CI_IDS):
    return sum(by[p]["found"] + by[p]["map_found"] for p in ids)


def verdict(by, base):
    t, b = total(by), total(base)
    c = [both(by) - both(base) >= (b["n_int"] + b["n_map"]) / 100, sum(both(by, [p]) > both(base, [p]) for p in CI_IDS) >= 4, t["found"] - b["found"] >= -b["n_int"] / 100,
         t["map_found"] >= b["map_found"], 100 * t["new_density"] / t["new"] >= 100 * b["new_density"] / b["new"] - 1]
    return {"kept": bool(all(c)), "failed": [n for n, ok in zip(CONDITIONS, c) if not ok], "gain": int(both(by) - both(base)),
            "flips_at": int(both(by) - both(base) - int(np.ceil((b["n_int"] + b["n_map"]) / 100)))}


def nested(res, names):
    """for each structure the setting with the most deposited + map waters found on the other four (ties to the earlier one)"""
    by, pick = {}, {}
    for T in CI_IDS:
        oth = [p for p in CI_IDS if p != T]
        best = max(names, key=lambda s: (both(res[s], oth), -names.index(s)))
        by[T], pick[T] = res[best][T], best
    return by, pick


def tallied(E, pos_by):
    return {T: tally_xyz(E, T, pos_by[T][:N_REF[T]]) for T in CI_IDS}


def name_of(s):
    return " | ".join(str(v) for v in s)


# ----------------------------------------------------------------------------- variants
def variants_a(E, D, rounds=(1,)):
    return {(R, w, n): tallied(E, {T: step(D[T], R, w, n)[0] for T in CI_IDS}) for n in rounds for R, w in SETTINGS if n == 1 or (R < 2.0 and w == "qp")}


def smoothed(d, R, kind):
    s = np.zeros(len(d["px"]))
    for i, j in enumerate(d["pt"].query_ball_point(d["px"], R)):
        j = np.asarray(j, int)
        s[i] = d["val"][j].sum() if kind == "sum" else (d["val"][j] * np.exp(-((d["px"][j] - d["px"][i]) ** 2).sum(1) / (2 * (R / 2) ** 2))).sum()
    return s


def greedy_order(xyz, order):
    t, dead, acc = cKDTree(xyz), np.zeros(len(xyz), bool), []
    for i in order:
        if not dead[i]:
            acc.append(i)
            dead[t.query_ball_point(xyz[i], MIN_SEP - EPS)] = True
    return np.array(acc, int)


def variants_c(E, D):
    """later variant: the placement itself on a smoothed score (sum, or Gaussian-weighted sum, of q x p within R), then the step or not"""
    out = {}
    for R in (1.0, 1.5):
        for kind in ("sum", "gauss"):
            lists = {}
            for T in CI_IDS:
                acc = greedy_order(D[T]["px"], np.argsort(-smoothed(D[T], R, kind), kind="stable"))
                assert len(acc) >= N_REF[T]
                lists[T] = dict(D[T], orig=D[T]["px"][acc])
            out[("smoothed placement", R, kind)] = tallied(E, {T: lists[T]["orig"] for T in CI_IDS})
            out[("smoothed placement + step", R, kind)] = tallied(E, {T: step(lists[T], 1.5, "qp")[0] for T in CI_IDS})
    return out


def variants_b(a, E, D):
    """learned variant: gradient boosting predicts a point's distance to the nearest water from the second stage's inputs, trained on the other four
    structures' p >= 0.5 points under networks that saw neither them nor the held-out structure (as the second stage); the water goes to the point
    of least predicted distance within R, or to the centre weighted by q x p x exp(-(distance / s)^2). Control: the same with shuffled distances"""
    from sklearn.ensemble import HistGradientBoostingRegressor
    import position as PO
    ns = argparse.Namespace(work=a.work, features=a.features, labels="v2")
    outer, nest = np.load(os.path.join(a.work, "scores", RUNS[0][2])), np.load(os.path.join(a.work, "scores", "v2pair_B_h4.npz"))
    dh, fit = {}, {}
    for T in CI_IDS:
        X, dw = [], []
        for s in CI_IDS:
            if s != T:
                m = nest[f"{s}@{CO.fold_name(tuple(c for c in CI_IDS if c in (T, s)))}"]
                P, pool = PO.protein(ns, s), np.flatnonzero(ens_p(m) >= 0.5)
                X.append(CO.stage2_inputs(PO, P, m, pool, "B"))
                dw.append(cKDTree(CO.fold_waters(ns, (T,), s)).query(P["xyz"][pool])[0])
        X, dw = np.vstack(X), np.concatenate(dw)
        use = dw <= MIN_SEP
        XT = CO.stage2_inputs(PO, PO.protein(ns, T), outer[T], D[T]["pool"], "B")
        for key, y in (("real", dw[use]), ("shuffled", np.random.default_rng(0).permutation(dw[use]))):
            dh[(T, key)] = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.08, random_state=0).fit(X[use], y).predict(XT)
        true = cKDTree(E.cand[T]["water"]).query(D[T]["px"])[0]  # the held-out structure's waters: read for the two printed numbers only
        nr = true <= MIN_SEP
        fit[T] = {"mean abs error": float(np.abs(dh[(T, "real")][nr] - true[nr]).mean()), "always the mean": float(np.abs(true[nr] - true[nr].mean()).mean()),
                  "correlation": float(np.corrcoef(dh[(T, "real")][nr], true[nr])[0, 1]), "rows": int(use.sum())}
        print(T, "distance model:", fit[T], flush=True)
    out = {}
    for key in ("real", "shuffled"):
        for R in (1.0, 1.5, 2.0):
            pos = {}
            for T in CI_IDS:
                d, prop = D[T], D[T]["orig"].copy()
                for k, nb in enumerate(d["pt"].query_ball_point(d["orig"], R)):
                    if len(nb):
                        nb = np.asarray(nb, int)
                        prop[k] = d["px"][nb[np.argmin(dh[(T, key)][nb])]]
                pos[T] = np.round(limits(d["orig"], prop, d["heavy"])[0], 3)
            out[("least predicted distance", key, R, "")] = tallied(E, pos)
        for R in (1.5, 2.0, 2.4):
            for s in (0.5, 0.75, 1.0):
                out[("centre weighted by predicted distance", key, R, s)] = tallied(E, {T: step(D[T], R, D[T]["val"] * np.exp(-(dh[(T, key)] / s) ** 2))[0] for T in CI_IDS})
    return out, fit


# ----------------------------------------------------------------------------- where the list loses deposited waters
LOSS = ("found: a placed water within 1 Å", "no p ≥ 0.5 point within 1 Å (the first stage misses the site)", "a p ≥ 0.5 point within 1 Å and a placed water 1 to 2.4 Å away (position)",
        "a p ≥ 0.5 point within 1 Å, no placed water within 2.4 Å (order or spacing)")
W_NAME = {"p": "p", "qp": "q × p", "qp4": "(q × p)⁴"}


def loss(E, D, pos_by):
    n = [0, 0, 0, 0]
    for T in CI_IDS:
        pos = E.cand[T]["pos"]
        d = cKDTree(pos_by[T][:N_REF[T]]).query(pos)[0]
        has = D[T]["pt"].query(pos)[0] <= MATCH_R
        for k, m in enumerate((d <= MATCH_R, (d > MATCH_R) & ~has, (d > MATCH_R) & has & (d <= MIN_SEP), (d > MIN_SEP) & has)):
            n[k] += int(m.sum())
    return n


RADIUS_TABLE = (0.5, 0.75, 1.0, 1.25, 1.5)
SPECIES = {"8OM1": "mouse", "7O71": "Yarrowia", "7R44": "bovine", "7ZMB": "Chaetomium", "6YJ4": "Yarrowia"}  # the files' SOURCE records


def size(E, D, pos_by):
    """how large the change is without the 1 A cut: the counts at other match radii, the waters gained and lost at 1 A, the distance from a deposited
    internal water to the nearest placed water, and the like-for-like count of the yardstick (of the waters with a placed water within 2.4 A, those within 1 A)"""
    radii = {r: {"found": [0, 0], "map_found": [0, 0], "structures up": {"found": 0, "map_found": 0}} for r in RADIUS_TABLE}
    gl = {k: {"gained": 0, "lost": 0, "gained from 1.0-1.2 A": 0} for k in ("found", "map_found")}
    d0s, d1s, far, like = [], [], [0, 0], {}
    for T in CI_IDS:
        t0, t1 = cKDTree(D[T]["orig"][:N_REF[T]]), cKDTree(pos_by[T][:N_REF[T]])
        dd = {k: (t0.query(w)[0], t1.query(w)[0]) for k, w in (("found", E.cand[T]["pos"]), ("map_found", E.S[T]["map_waters"]))}
        for k, (a0, a1) in dd.items():
            for r in RADIUS_TABLE:
                n0, n1 = int((a0 <= r).sum()), int((a1 <= r).sum())
                radii[r][k][0] += n0
                radii[r][k][1] += n1
                radii[r]["structures up"][k] += int(n1 > n0)
            gl[k]["gained"] += int(((a0 > MATCH_R) & (a1 <= MATCH_R)).sum())
            gl[k]["lost"] += int(((a0 <= MATCH_R) & (a1 > MATCH_R)).sum())
            gl[k]["gained from 1.0-1.2 A"] += int(((a0 > MATCH_R) & (a0 <= 1.2) & (a1 <= MATCH_R)).sum())
        a0, a1 = dd["found"]
        sel = (a0 <= MIN_SEP) & (a1 <= MIN_SEP)
        d0s.append(a0[sel])
        d1s.append(a1[sel])
        far[0] += int((a0 > MIN_SEP).sum())
        far[1] += int((a1 > MIN_SEP).sum())
        like[T] = {"unmoved": [int((a0 <= MATCH_R).sum()), int((a0 <= MIN_SEP).sum())], "re-centred": [int((a1 <= MATCH_R).sum()), int((a1 <= MIN_SEP).sum())]}
    d0, d1 = np.concatenate(d0s), np.concatenate(d1s)
    return {"radii": {str(r): v for r, v in radii.items()}, "gained and lost": gl, "no placed water within 2.4 A": far, "like for like": like,
            "distance": {"n": int(len(d0)), "median": [float(np.median(d0)), float(np.median(d1))], "mean": [float(d0.mean()), float(d1.mean())],
                         "closer": int((d1 < d0 - 0.05).sum()), "farther": int((d1 > d0 + 0.05).sum()), "same": int((np.abs(d1 - d0) <= 0.05).sum())}}


def agreement(E):
    """two experimental models against each other: the waters of b carried into a (as the pipeline carries them) against a's deposited internal waters.
    Of a's internal waters with a carried water within 2.4 A, the share with one within 1 A: what `found` would be for a list made from b's model"""
    rows = []
    for a in CI_IDS:
        pos = E.cand[a]["pos"]
        for b in CI_IDS:
            if a != b:
                d = cKDTree(E.S[a]["carried"][b]).query(pos)[0]
                rows.append({"into": a, "from": b, "within 2.4 A": int((d <= MIN_SEP).sum()), "within 1 A": int((d <= MATCH_R).sum())})
    return rows


def outside(a, E, d, x):
    """7R44's list against 9SMI, counted as scripts/missed.py counts it (a point is carried by fitting the C-alpha atoms around it)"""
    path = os.path.join(a.ref_dir, f"{a.ref_name}.pdb")
    if not os.path.exists(path):
        return None
    A, B = XS.load_structure(a.target, a.ci_dir), XS.load_structure(a.ref_name, a.ref_dir)
    m_ab, tree_a, wt = XS.match_chains(A, B)[0], None, cKDTree(E.cand[a.target]["water"])

    def carried(pts):
        ok, dd = XS.carry(A, B, m_ab, pts, tree_a)[:2]
        return ok, dd, wt.query(pts)[0] > MIN_SEP

    def row(ok, dd, sel):
        return {"n": int(sel.sum()), "comparable": int((sel & ok).sum()), "on": int((sel & ok & (dd <= MATCH_R)).sum()), "beside": int((sel & ok & (dd > MATCH_R) & (dd <= MIN_SEP)).sum())}
    def same_waters(same, r=MATCH_R):
        return {"n": int(same.sum()), "before": int((same & (d0 <= r)).sum()), "after": int((same & (d1 <= r)).sum()),
                "gained": int((same & (d0 > r) & (d1 <= r)).sum()), "lost": int((same & (d0 <= r) & (d1 > r)).sum())}
    ok0, d0, new0 = carried(d["orig"])
    ok1, d1, new1 = carried(x)
    same, every, first = new0 & new1 & ok0 & ok1, np.ones(len(x), bool), np.arange(len(x)) < N_REF[a.target]
    okw, dw = XS.carry(A, B, m_ab, E.cand[a.target]["pos"], tree_a)[:2]  # the target's own internal waters against the reference's waters: two experimental models of one enzyme
    return {"target": a.target, "reference": a.ref_name, "list": int(len(x)), "first": int(first.sum()),
            "unmoved, new waters": row(ok0, d0, new0), "re-centred, new waters": row(ok1, d1, new1),
            "unmoved, new waters, first": row(ok0, d0, new0 & first), "re-centred, new waters, first": row(ok1, d1, new1 & first),
            "unmoved, every water": row(ok0, d0, every), "re-centred, every water": row(ok1, d1, every),
            "same waters": same_waters(same), "same waters, first": same_waters(same & first), "same waters by radius": {str(r): same_waters(same, r) for r in RADIUS_TABLE},
            "experiment": {"comparable": int(okw.sum()), "within 2.4 A": int((okw & (dw <= MIN_SEP)).sum()), "within 1 A": int((okw & (dw <= MATCH_R)).sum())}}


UNIFORM, RANDOM, DRAWS = "the step with every p ≥ 0.5 point weighted alike", "each water's own move, in a random direction", 5
OUTSIDE = ("7Z7V", "9SMI")  # structures outside the five that predict.py has been run on (model5.py outside): <ref-dir>/<name>_out


def outside_structures(a, keep=False):
    """the stored model's lists of structures outside the five, before and after the step with the setting NEW. Neither structure had a part in that setting.
    Reads the folders predict.py wrote (the cavity grid with its inputs) and places the list again with the stored model"""
    import common as C
    import predict as PR
    out, M = {}, None
    for name in OUTSIDE:
        work = os.path.join(a.ref_dir, f"{name}_out", "work")
        cand = os.path.join(work, f"{name}_candidates.npz")
        if not os.path.exists(cand):
            continue
        M = M or PR.load_model(a.model)
        L = PR.place(M, work, name)
        pdb = os.path.join(work, f"{name}_from_cif.pdb")
        st = C.read_structure(pdb if os.path.exists(pdb) else os.path.join(a.ref_dir, f"{name}.pdb"))
        d = np.load(cand)
        x0 = L["xyz"][L["idx"]]
        x1, moves = step(site_inputs(L["xyz"], L["idx"], L["pool"], L["q_pool"], L["p_all"], cKDTree(st["xyz"][~st["is_water"]])), *NEW)
        pos, wat = d["pos_xyz"].astype(np.float64), d["water_xyz"].astype(np.float64)
        f = lambda w, x: int((cKDTree(x).query(w)[0] <= MATCH_R).sum())  # noqa: E731
        out[name] = {"placed": int(len(x0)), "internal": int(len(pos)), "internal found": [f(pos, x0), f(pos, x1)], "waters": int(len(wat)), "waters found": [f(wat, x0), f(wat, x1)], "moves": moves}
        if keep:
            out[name]["pos"] = x1
    return out


# ----------------------------------------------------------------------------- run
CAVITY, SHUFFLED = "the centre of all cavity points within R (no model)", "the step with the scores shuffled among the p ≥ 0.5 points"


def controls(E, D, pick, rng_seed=0, draws_only=False):
    """four lists the kept step is held against, same limits: (1) no model: the centre of all cavity points within R; (2) the step with every p >= 0.5 point
    weighted alike and (3) with the scores shuffled among those points: the shape of the scored region without the values in it; (4) each water's own move,
    turned to a random direction. draws_only: the two with a random part alone (another draw)"""
    cav, rnd, shuf, uni = {}, {}, {}, {}
    for T in CI_IDS:
        d, (R, w, n) = D[T], pick[T]
        xyz = E.cand[T]["xyz"]
        if not draws_only:
            cav[T] = np.round(limits(d["orig"], centre(xyz, cKDTree(xyz), np.ones(len(xyz)), d["orig"], R), d["heavy"])[0], 3)
            uni[T] = step(dict(d, val=np.ones(len(d["px"])), p=np.ones(len(d["px"]))), R, w, n)[0]
        perm = np.random.default_rng([rng_seed, CI_IDS.index(T), 1]).permutation(len(d["px"]))
        shuf[T] = step(dict(d, val=d["val"][perm], p=d["p"][perm]), R, w, n)[0]
        asked = centre(d["px"], d["pt"], weight(d, w), d["orig"], R) - d["orig"]
        u = np.random.default_rng([rng_seed, CI_IDS.index(T)]).normal(size=asked.shape)
        rnd[T] = np.round(limits(d["orig"], d["orig"] + u / np.linalg.norm(u, axis=1)[:, None] * np.linalg.norm(asked, axis=1)[:, None], d["heavy"])[0], 3)
    if draws_only:
        return {SHUFFLED: tallied(E, shuf), RANDOM: tallied(E, rnd)}
    return {CAVITY: tallied(E, cav), UNIFORM: tallied(E, uni), SHUFFLED: tallied(E, shuf), RANDOM: tallied(E, rnd)}


def one_run(E, D):
    """a run's unmoved tally, the nine settings, the nested choice and the moved positions under it"""
    base, res = tallied(E, {T: D[T]["orig"] for T in CI_IDS}), variants_a(E, D)
    names = list(res)
    by, pick = nested(res, names)
    pos, moves = {}, {}
    for T in CI_IDS:
        pos[T], moves[T] = step(D[T], *pick[T])
        assert limits_hold(pos[T], D[T]["heavy"])
    return {"base": base, "settings": res, "nested": by, "pick": pick, "verdict": verdict(by, base), "pos": pos, "moves": moves}


def compute(a, learned=True):
    E = CO.Evidence(a.work, a.features)
    J, runs = {"h_min": E.h_min, "n_ref": N_REF, "runs": {}}, {}
    for name, stage2, scores in RUNS:
        D = load_lists(a, E, stage2, scores)
        r = runs[name] = one_run(E, D)
        r["D"] = D
        J["runs"][name] = {"unmoved": r["base"], "re-centred": r["nested"], "pick": {T: list(s) for T, s in r["pick"].items()}, "verdict": r["verdict"],
                           "one setting for all": {name_of(s[:2]): {"gain": verdict(v, r["base"])["gain"], "kept": verdict(v, r["base"])["kept"],
                                                                    "structures up": sum(both(v, [p]) > both(r["base"], [p]) for p in CI_IDS)} for s, v in r["settings"].items()},
                           "moves": r["moves"], "mean move": {T: float(np.linalg.norm(r["pos"][T][:N_REF[T]] - D[T]["orig"][:N_REF[T]], axis=1).mean()) for T in CI_IDS}}
        print(name, "unmoved", total(r["base"])["found"], total(r["base"])["map_found"], "re-centred", total(r["nested"])["found"], total(r["nested"])["map_found"], r["verdict"], flush=True)
    r0, D = runs[RUNS[0][0]], runs[RUNS[0][0]]["D"]
    base = r0["base"]
    J["settings"] = {name_of(s): {"total": total(v), "verdict": verdict(v, base)} for s, v in r0["settings"].items()}
    all_five = max(SETTINGS, key=lambda s: (both(r0["settings"][s + (1,)]), -SETTINGS.index(s)))
    assert all_five == NEW, f"the best setting on all five structures is {all_five}, not NEW = {NEW}"
    J["setting for a new structure"] = list(all_five)
    J["loss"] = {"classes": LOSS, "unmoved": loss(E, D, {T: D[T]["orig"] for T in CI_IDS}), "re-centred": loss(E, D, r0["pos"])}
    J["controls"] = {k: {"total": total(v), "verdict": verdict(v, base)} for k, v in controls(E, D, r0["pick"]).items()}
    J["control draws"] = {k: [] for k in (SHUFFLED, RANDOM)}  # the two controls with a random part, drawn DRAWS times; the first draw is the one of the table
    for seed in range(DRAWS):
        for k, v in controls(E, D, r0["pick"], seed, draws_only=True).items():
            J["control draws"][k].append(verdict(v, base)["gain"])
    assert all(J["control draws"][k][0] == J["controls"][k]["verdict"]["gain"] for k in J["control draws"])
    J["size"] = size(E, D, r0["pos"])
    J["size, other runs"] = {name: size(E, runs[name]["D"], runs[name]["pos"])["distance"] for name in list(runs)[1:]}
    J["radius nudged"] = {str(R): verdict(tallied(E, {T: step(D[T], R, NEW[1])[0] for T in CI_IDS}), base)["gain"] for R in (NEW[0] - 0.01, NEW[0] + 0.01)}
    J["no limits"] = total(tallied(E, {T: step(D[T], *r0["pick"][T], on=False)[0] for T in CI_IDS}))
    # later variants (named in the loop records, commit 076ecd0, after the first results and before their own): chosen under the same rule
    later = {"the step repeated two or three times": {s: v for s, v in variants_a(E, D, (2, 3)).items()}}
    c = variants_c(E, D)
    later["the placement on a smoothed score"] = {s: v for s, v in c.items() if s[0] == "smoothed placement"}
    later["the placement on a smoothed score, then the step"] = {s: v for s, v in c.items() if s[0] != "smoothed placement"}
    if learned:
        b, J["distance model"] = variants_b(a, E, D)
        for fam in ("least predicted distance", "centre weighted by predicted distance"):
            for key in ("real", "shuffled"):
                later[f"learned: {fam}" + (" (control: shuffled distances)" if key == "shuffled" else "")] = {s: v for s, v in b.items() if s[0] == fam and s[1] == key}
    J["later"] = {}
    for fam, res in later.items():
        by, pick = nested(res, list(res))
        J["later"][fam] = {"total": total(by), "verdict": verdict(by, base), "pick": {T: name_of(s[1:]) for T, s in pick.items()}, "settings": {name_of(s): total(v) for s, v in res.items()}}
        print(fam, total(by)["found"], total(by)["map_found"], J["later"][fam]["verdict"], flush=True)
    J["agreement"] = agreement(E)
    J["outside"] = outside(a, E, D[a.target], r0["pos"][a.target])
    J["outside structures"] = outside_structures(a)
    return J, runs, E


def write_csv(path, runs, E):
    r, D = runs[RUNS[0][0]], runs[RUNS[0][0]]["D"]
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["structure", "rank", "x", "y", "z", "x_grid", "y_grid", "z_grid", "moved", "within_cut", "dist_deposited_water", "dist_deposited_water_grid"])
        for T in CI_IDS:
            wt = cKDTree(E.cand[T]["water"])
            d1, d0 = wt.query(r["pos"][T])[0], wt.query(D[T]["orig"])[0]
            for k, (x, o) in enumerate(zip(r["pos"][T], D[T]["orig"])):
                w.writerow([T, k + 1] + [f"{v:.3f}" for v in x] + [f"{v:.3f}" for v in o] + [f"{np.linalg.norm(x - o):.3f}", int(k < N_REF[T]), f"{d1[k]:.2f}", f"{d0[k]:.2f}"])


def pct(a, b):
    return f"{100 * a / b:.1f}%"


def row(lab, t, v=None):
    out = f"| {lab} | {pct(t['found'], t['n_int'])} ({t['found']:,}) | {pct(t['map_found'], t['n_map'])} ({t['map_found']:,}) | {pct(t['new_density'], t['new'])} | {t['beside']:,} |"
    return out + (f" {v['gain']:+d} | {'kept' if v['kept'] else 'not kept'} |" if v is not None else "")


def render(J):
    R0 = J["runs"][RUNS[0][0]]
    b, t, v = total(R0["unmoved"]), total(R0["re-centred"]), R0["verdict"]
    n_both = b["n_int"] + b["n_map"]
    def picked(r):
        ps = [tuple(s) for s in r["pick"].values()]
        return "; ".join(f"R {s[0]} Å with weight {W_NAME[s[1]]} for {ps.count(s)} of five structures" for s in sorted(set(ps), key=ps.index))
    ct, cs, cu = J["controls"][CAVITY], J["controls"][SHUFFLED], J["controls"][UNIFORM]
    others = [r for name, r in J["runs"].items() if name != RUNS[0][0]]

    def pts(r, k, n):
        return 100 * (total(r["re-centred"])[k] - total(r["unmoved"])[k]) / total(r["unmoved"])[n]
    other_dep = " and ".join(f"{pts(r, 'found', 'n_int'):.1f}" for r in others)
    other_map = " and ".join(f"{pts(r, 'map_found', 'n_map'):.1f}" for r in others)
    one = {name: r["one setting for all"] for name, r in J["runs"].items()}
    new_name = name_of(NEW)
    ahead = [max(x["gain"] for x in o.values()) - o[new_name]["gain"] for o in one.values()]
    L = ["# A position step after placement", "",
         f"**Moving each placed water to the centre of the scored points around it raises deposited waters found from {pct(b['found'], b['n_int'])} to {pct(t['found'], t['n_int'])} "
         f"and map waters found from {pct(b['map_found'], b['n_map'])} to {pct(t['map_found'], t['n_map'])}, at the same {b['placed']:,} placed waters.** "
         f"That is the reported run, the largest of three: the other two gain {other_dep} points of deposited and {other_map} of map waters. "
         "The step fits nothing and reads no water or map of the structure it moves; its one setting was chosen among nine on the other structures' waters and maps. "
         "It finds no new site: it moves waters that sat just over 1 Å from one. The final list, the stored model and the pages built on them are unchanged; this is a side list.", "",
         "## Where the final list loses deposited waters", "",
         f"Counted before anything was built. Of {b['n_int']:,} deposited internal waters:", "", "| | final list | after the step |", "|---|---|---|"]
    L += [f"| {c} | {x:,} | {y:,} |" for c, x, y in zip(J["loss"]["classes"], J["loss"]["unmoved"], J["loss"]["re-centred"])]
    lo = J["loss"]["unmoved"]
    L += ["", f"{lo[2]:,} of the {b['n_int'] - lo[0]:,} misses are position misses: the site has a p ≥ 0.5 point within 1 Å, and the water was put 1 to 2.4 Å away. "
          f"The first stage misses {lo[1]} sites. So a better first stage can add {pct(lo[1], b['n_int'])} at most, and a better position {pct(lo[2], b['n_int'])}.", "",
          "## The step", "",
          "Waters are taken best first. A water's target is the centre of the p ≥ 0.5 points within R of it, weighted by w. "
          "The new position must stay at least 2.4 Å from every heavy atom, from the final positions of the waters ranked above it and from the first positions of those ranked below. "
          "If it does not, 3/4, 1/2 and 1/4 of the move are tried; if none fits, the water stays. The sites and their order do not change.", "",
          f"R is 1.0, 1.5 or 2.0 Å; w is p, q × p or (q × p)⁴. A structure's setting is the one that finds the most deposited + map waters on the other four structures. "
          f"Settings picked: {'. '.join(f'{name}: {picked(r)}' for name, r in J['runs'].items())}. "
          f"A new structure gets R {J['setting for a new structure'][0]} Å and weight {W_NAME[J['setting for a new structure'][1]]}: used alone on all five it is the best of the nine in the reported run"
          + (f"; in the other two runs another setting is ahead of it by {' and '.join(str(x) for x in ahead[1:])} waters." if any(ahead[1:]) else " and in the other two.") + " That choice reads the waters and maps of all five.", "",
          "## Result", "", "Each structure's list comes from networks that never saw it. Every row holds the same number of placed waters.", "",
          "| | deposited internal waters found | map waters found | new waters on a density peak | placed 1–2.4 Å from a deposited water | deposited + map waters, change | rule |", "|---|---|---|---|---|---|---|"]
    for name, r in J["runs"].items():
        L += [row(f"final list, {name}", total(r["unmoved"])) + " | |", row(f"**after the step**, {name}", total(r["re-centred"]), r["verdict"])]
    L += ["", f"One point of both sets together is {int(np.ceil(n_both / 100))} waters. The reported run gains {v['gain']}; the verdict would turn at {v['flips_at']} fewer. "
          f"Three runs of the final list differ by up to {max(total(r['unmoved'])['found'] for r in J['runs'].values()) - min(total(r['unmoved'])['found'] for r in J['runs'].values())} deposited "
          f"and {max(total(r['unmoved'])['map_found'] for r in J['runs'].values()) - min(total(r['unmoved'])['map_found'] for r in J['runs'].values())} map waters.", "",
          "| structure (reported run) | deposited found | after | map waters found | after | mean move, Å |", "|---|---|---|---|---|---|"]
    L += [f"| {T} | {R0['unmoved'][T]['found']:,} of {R0['unmoved'][T]['n_int']:,} | {R0['re-centred'][T]['found']:,} | {R0['unmoved'][T]['map_found']:,} of {R0['unmoved'][T]['n_map']:,} | {R0['re-centred'][T]['map_found']:,} | {R0['mean move'][T]:.2f} |" for T in CI_IDS]
    mv = {k: sum(R0["moves"][T][k] for T in CI_IDS) for k in ("full", "shortened", "stays", "none")}
    sz = J["size"]
    gl, ds, far = sz["gained and lost"], sz["distance"], sz["no placed water within 2.4 A"]
    all_up = all(v["structures up"][k] == len(CI_IDS) for v in sz["radii"].values() for k in ("found", "map_found"))
    gains = [x["gain"] for o in one.values() for x in o.values()]
    every = all(x["kept"] and x["structures up"] == len(CI_IDS) for o in one.values() for x in o.values())
    new_gains = ", ".join(f"{o[new_name]['gain']:+d}" for o in one.values())
    nested_gains = ", ".join(f"{r['verdict']['gain']:+d}" for r in J["runs"].values())
    L += ["", f"Of {sum(mv.values()):,} waters of the whole lists, {mv['full']:,} make their move in full and {mv['shortened']:,} a shortened one; {mv['stays']:,} are held in place by the limits "
          f"and {mv['none']:,} have no move to make (their target is their own position). "
          f"Without the 2.4 Å limits the same step would find {J['no limits']['found']:,} deposited waters, but that list breaks the spacing a water list must keep.", "",
          "### How large the change is", "", "The same two lists (reported run) at other match radii:", "",
          "| match radius, Å | deposited internal waters found | change | map waters found | change |", "|---|---|---|---|---|"]
    L += [f"| {r}{' (the tables above)' if float(r) == MATCH_R else ''} | {v['found'][0]:,} → {v['found'][1]:,} | {v['found'][1] - v['found'][0]:+d} | {v['map_found'][0]:,} → {v['map_found'][1]:,} | {v['map_found'][1] - v['map_found'][0]:+d} |"
          for r, v in sz["radii"].items()]
    L += ["", ("Both counts rise in every structure at every radius. " if all_up else "")
          + f"At 1 Å, {gl['found']['gained']} deposited waters are gained and {gl['found']['lost']} lost; {pct(gl['found']['gained from 1.0-1.2 A'], gl['found']['gained'])} of the gained had a placed water 1.0 to 1.2 Å away before. "
          f"Map waters: {gl['map_found']['gained']} gained, {gl['map_found']['lost']} lost.", "",
          f"For the {ds['n']:,} deposited internal waters with a placed water within 2.4 Å both before and after, the median distance to it falls from {ds['median'][0]:.3f} to {ds['median'][1]:.3f} Å "
          f"(mean {ds['mean'][0]:.3f} to {ds['mean'][1]:.3f}); {ds['closer']:,} come closer by more than 0.05 Å, {ds['farther']:,} move away and {ds['same']:,} keep their distance. "
          f"No new site is found: {far[0]} deposited waters have no placed water within 2.4 Å before and {far[1]} after.", "",
          "### One setting for all", "",
          f"Each of the nine settings, used alone on every structure, gains {min(gains):+d} to {max(gains):+d} waters over the three runs"
          + (", passes the rule and raises all five structures every time. " if every else ". ")
          + f"R {NEW[0]} Å with {W_NAME[NEW[1]]} alone gives {new_gains}; the nested choice gives {nested_gains}. "
          "So the choice of setting moves the size of the gain, not its direction.", "",
          "## Controls", "", "Same limits, same waters, reported run.", "",
          "| | deposited internal waters found | map waters found | new waters on a density peak | placed 1–2.4 Å from a deposited water | deposited + map waters, change | rule |", "|---|---|---|---|---|---|---|"]
    L += [row(k, c["total"], c["verdict"]) for k, c in J["controls"].items()]
    dr = J["control draws"]
    L += ["", f"Cavity points alone, with no model, give {ct['verdict']['gain']} of the {v['gain']} waters gained ({ct['total']['found'] - b['found']} of {t['found'] - b['found']} deposited, "
          f"{ct['total']['map_found'] - b['map_found']} of {t['map_found'] - b['map_found']} map): a water sits near the middle of the free space, and the placement tends to pick a point at its edge. "
          f"With every p ≥ 0.5 point weighted alike the step gains {cu['verdict']['gain']}; with the scores shuffled among those points, {min(dr[SHUFFLED])} to {max(dr[SHUFFLED])} over {len(dr[SHUFFLED])} draws "
          f"(the table shows the first). So the shape of the region the model marks does most of the work, and the score values add about {v['gain'] - cu['verdict']['gain']} to {v['gain'] - min(dr[SHUFFLED])} waters. "
          f"A move of the same length in a random direction loses waters in every draw ({min(dr[RANDOM])} to {max(dr[RANDOM])}). "
          "Every control starts from the model's sites and their order, and the controls were run on the reported run only.", "",
          "## Also tried", "", "The learned rows were named in the brief, before any result; the other rows after the first results and before their own. All are chosen under the same rule. "
          "In this table `kept` means only that the five conditions hold against the final list. None replaces the plain step: none is more than 1 point above it.", "",
          "| | deposited internal waters found | map waters found | new waters on a density peak | placed 1–2.4 Å from a deposited water | deposited + map waters, change | rule |", "|---|---|---|---|---|---|---|"]
    L += [row(k, c["total"], c["verdict"]) for k, c in J["later"].items()]
    if "distance model" in J:
        f = J["distance model"]
        la = {k: J["later"][k]["verdict"]["gain"] for k in J["later"] if k.startswith("learned")}
        lp, lps, lw, lws = (la[k] for k in ("learned: least predicted distance", "learned: least predicted distance (control: shuffled distances)",
                                             "learned: centre weighted by predicted distance", "learned: centre weighted by predicted distance (control: shuffled distances)"))
        L += ["", f"The learned distance carries some signal on held-out structures: its correlation with the true distance is {min(x['correlation'] for x in f.values()):.2f} to {max(x['correlation'] for x in f.values()):.2f} "
              f"(mean error {min(x['mean abs error'] for x in f.values()):.2f} to {max(x['mean abs error'] for x in f.values()):.2f} Å, "
              f"against {min(x['always the mean'] for x in f.values()):.2f} to {max(x['always the mean'] for x in f.values()):.2f} Å for always saying the mean), "
              f"and the point of least predicted distance does far better than the same pick with shuffled distances ({lp:+d} against {lps:+d}). "
              f"But it adds nothing to the centre: weighted by it the step gains {lw:+d}, against {lws:+d} with shuffled distances and {v['gain']:+d} for the plain step. "
              "A third learned variant of the brief, the position the predicted distances point to (least squares over the points around a water), was run once before this script was written "
              "and lost waters (2,798 deposited, 1,528 map); it is not in this script or in `recentre.json`."]
    if J["outside"]:
        o = J["outside"]
        u, m, s = o["unmoved, new waters"], o["re-centred, new waters"], o["same waters"]
        uf, mf = o["unmoved, new waters, first"], o["re-centred, new waters, first"]
        by_r = "; ".join(f"{r} Å {x['gained']} and {x['lost']}" for r, x in o["same waters by radius"].items() if float(r) != MATCH_R)
        L += ["", f"## Against {o['reference']}", "",
              f"{o['reference']} is the same enzyme as {o['target']} at better resolution; no training, label or evidence step read it. "
              f"Counted as on the page of the new waters: on the whole list of {o['target']} ({o['list']:,} waters), not only its first {o['first']:,}.", "",
              f"| new waters of {o['target']}'s list | n | comparable | a {o['reference']} water within 1 Å | one 1–2.4 Å away |", "|---|---|---|---|---|",
              f"| final list | {u['n']:,} | {u['comparable']:,} | {pct(u['on'], u['comparable'])} ({u['on']}) | {pct(u['beside'], u['comparable'])} |",
              f"| after the step | {m['n']:,} | {m['comparable']:,} | {pct(m['on'], m['comparable'])} ({m['on']}) | {pct(m['beside'], m['comparable'])} |", "",
              f"| final list, first {o['first']:,} | {uf['n']:,} | {uf['comparable']:,} | {pct(uf['on'], uf['comparable'])} ({uf['on']}) | {pct(uf['beside'], uf['comparable'])} |",
              f"| after the step, first {o['first']:,} | {mf['n']:,} | {mf['comparable']:,} | {pct(mf['on'], mf['comparable'])} ({mf['on']}) | {pct(mf['beside'], mf['comparable'])} |", "",
              f"On the {s['n']:,} waters that are new and comparable both before and after: {s['before']} confirmed before, {s['after']} after ({s['gained']} gained, {s['lost']} lost). "
              f"At other match radii, gained and lost on the same waters: {by_r}. "
              "The gain is small, and at 0.5 Å it is weak."]
    if J.get("outside structures"):
        L += ["", "## Two structures outside the five", "",
              f"The stored model (trained on all five) run on two Complex I structures it never saw, then the step with the setting fixed on the five (R {NEW[0]} Å, weight {W_NAME[NEW[1]]}). "
              "Neither structure had a part in the rule, the settings or the choice. The count was added after the result on the five was known, so no threshold was set for it beforehand; "
              "these structures have no density-map evidence here, only their deposited waters.", "",
              "| structure | placed waters | deposited internal waters found | after the step | all deposited waters found | after the step |", "|---|---|---|---|---|---|"]
        L += [f"| {n} | {o['placed']:,} | {o['internal found'][0]:,} of {o['internal']:,} ({pct(o['internal found'][0], o['internal'])}) | {o['internal found'][1]:,} ({pct(o['internal found'][1], o['internal'])}) | "
              f"{o['waters found'][0]:,} of {o['waters']:,} | {o['waters found'][1]:,} |" for n, o in J["outside structures"].items()]
        L += ["", "`predict.py --recentre` runs the step on a new structure and writes both positions."]
    ag = J["agreement"]
    w24, w10 = sum(r["within 2.4 A"] for r in ag), sum(r["within 1 A"] for r in ag)
    best = max(ag, key=lambda r: r["within 1 A"] / r["within 2.4 A"])
    worst = min(ag, key=lambda r: r["within 1 A"] / r["within 2.4 A"])
    lk = sz["like for like"]
    lk0, lk1 = ([sum(lk[T][k][i] for T in CI_IDS) for i in (0, 1)] for k in ("unmoved", "re-centred"))

    def pair(x, y):
        return " and ".join(pct(r["within 1 A"], r["within 2.4 A"]) for r in ag if (r["from"], r["into"]) in ((x, y), (y, x)))
    same_species = [(x, y) for i, x in enumerate(CI_IDS) for y in CI_IDS[i + 1:] if SPECIES[x] == SPECIES[y]]
    L += ["", "## Two experimental models against each other", "",
          "The waters of one structure are carried into another, as the pipeline carries them. Of a structure's internal waters with a carried water within 2.4 Å, how many have it within 1 Å? "
          "The lists are counted the same way: of a structure's internal waters with a placed water within 2.4 Å, those with one within 1 Å.", "",
          "| | share within 1 Å |", "|---|---|",
          f"| the five structures, all 20 pairs (four species) | {pct(w10, w24)} ({w10:,} of {w24:,}) |",
          f"| worst pair: {worst['from']} ({SPECIES[worst['from']]}) into {worst['into']} ({SPECIES[worst['into']]}) | {pct(worst['within 1 A'], worst['within 2.4 A'])} |"]
    L += [f"| same species: {x} and {y} ({SPECIES[x]}), the two directions | {pair(x, y)} |" for x, y in same_species]
    L += [f"| best pair: {best['from']} ({SPECIES[best['from']]}) and {best['into']} ({SPECIES[best['into']]}), the two directions | {pair(best['from'], best['into'])} |"]
    if J["outside"]:
        ex, T = J["outside"]["experiment"], J["outside"]["target"]
        L += [f"| same enzyme: {T}'s waters against {J['outside']['reference']}'s | {pct(ex['within 1 A'], ex['within 2.4 A'])} ({ex['within 1 A']:,} of {ex['within 2.4 A']:,}) |",
              f"| {T}'s list against {T}'s waters, before and after the step | {pct(*lk[T]['unmoved'])} and {pct(*lk[T]['re-centred'])} |"]
    L += [f"| the final list against its own structures' waters | {pct(*lk0)} ({lk0[0]:,} of {lk0[1]:,}) |",
          f"| after the step | {pct(*lk1)} ({lk1[0]:,} of {lk1[1]:,}) |", "",
          "The pooled number is no ceiling for the list and says nothing about the step: the final list is already above it. The pairs are mostly different species, carrying a water adds its own error, "
          "and the count depends on how many waters each model holds (a list has a placed water near almost every internal water; a carried model near far fewer)."]
    if J["outside"]:
        L += [f"Where the same enzyme was solved twice, the two experimental models agree on {pct(ex['within 1 A'], ex['within 2.4 A'])} of the waters they share, "
              f"against {pct(*lk[T]['re-centred'])} for the list after the step. Position has room left."]
    nudge = J["radius nudged"]
    L += ["", "## Limits", "",
          "- The rule was committed (3720ea0) before any result chosen without the tested structure. The nine settings had been tried before that, on all five structures, on deposited waters alone and without the limits; "
          f"the best of them there (R {NEW[0]} Å, {W_NAME[NEW[1]]}: the {J['no limits']['found']:,} of the Result section) is the setting the nested choice picks. The commit names them only as \"nine settings\". "
          "So the rule was written knowing that the step raises deposited waters; map waters, density peaks, the limits and the other two runs came after.",
          "- The reported run has the largest gain of the three runs.",
          f"- The change is small in distance: the median distance from a deposited water to its placed water falls by {ds['median'][0] - ds['median'][1]:.2f} Å, and the gain comes from waters that sat just over 1 Å from the site. No new site is found.",
          "- The second stage, the labels and the number of placed waters were themselves chosen on all five structures (README, Limits). The setting for a new structure is chosen on all five too.",
          f"- Most of the gain needs no score values: {ct['verdict']['gain']} of {v['gain']} waters from cavity points alone, {cu['verdict']['gain']} with every p ≥ 0.5 point weighted alike (Controls). "
          "The shape that does the work in the second number is the region the model marks, not the protein alone.",
          f"- The count against 9SMI is on the whole list of 7R44, is small, and is weak at a 0.5 Å match radius.",
          f"- A point exactly R from a water is in or out of its neighbourhood by float round-off (on a 0.5 Å grid many points lie exactly 1.5 Å away). With R {' and '.join(nudge)} Å the gain is {' and '.join(f'{x:+d}' for x in nudge.values())}.",
          "- A moved water is off the 0.5 Å grid, so its p and q are those of the grid point it came from.",
          "- The two outside structures were counted after the result on the five was known.",
          "- One independent review read the page at commit ed34597. Its findings are worked in: the match radii, the gained and lost waters, the settings used alone, the like-for-like count of the last section, "
          "the first sentence of these limits. The corrected text, the outside structures and `predict.py --recentre` were not reviewed again.",
          "- The final list is not replaced. Whether it should be is the owner's decision.", "",
          "Files: `recentre.json` (every number above), `recentre_waters.csv` (the reported run's list after the step: new and grid coordinates, the move, the distance to the nearest deposited water)."]
    return "\n".join(L) + "\n"


def cmd_run(a):
    J, runs, E = compute(a)
    os.makedirs(a.out, exist_ok=True)
    json.dump(J, open(os.path.join(a.out, "recentre.json"), "w"), indent=1)
    write_csv(os.path.join(a.out, "recentre_waters.csv"), runs, E)
    open(os.path.join(a.out, "recentre.md"), "w").write(render(J))
    print("wrote", a.out)


# ----------------------------------------------------------------------------- self-check
def cmd_check(a):
    J = json.load(open(os.path.join(a.out, "recentre.json")))
    E, bad, n = CO.Evidence(a.work, a.features), [], 0

    def line(ok, text):
        nonlocal n
        n += 1
        print(f"{n:2d} {'ok  ' if ok else 'FAIL'} {text}", flush=True)
        if not ok:
            bad.append(n)
    runs = {}
    for name, stage2, scores in RUNS:
        D = load_lists(a, E, stage2, scores)
        by_idx = {T: CO.tally(E, T, D[T]["lst"][:N_REF[T]]) for T in CI_IDS}
        by_pos = tallied(E, {T: D[T]["orig"] for T in CI_IDS})
        line(all(by_idx[T][k] == by_pos[T][k] for T in CI_IDS for k in KEYS), f"{name}: the tally by position gives ci_only's tally of the unmoved list ({total(by_pos)['found']} deposited, {total(by_pos)['map_found']} map waters)")
        runs[name] = one_run(E, D)
        runs[name]["D"] = D
        line(runs[name]["nested"] == J["runs"][name]["re-centred"] and runs[name]["verdict"] == J["runs"][name]["verdict"], f"{name}: the step again gives the stored counts and verdict ({'kept' if runs[name]['verdict']['kept'] else 'not kept'})")
    r0, D = runs[RUNS[0][0]], runs[RUNS[0][0]]["D"]
    ref = json.load(open(os.path.join(os.path.dirname(a.out.rstrip("/")), "cionly.json")))["final"]
    stored = json.load(open(os.path.join(os.path.dirname(a.out.rstrip("/")), "cionly.json")))["groups"][ref[0]]["models"][ref[1]]["same number placed"]["by_structure"]
    line(all(stored[T][k] == r0["base"][T][k] for T in CI_IDS for k in KEYS), "the reported run's unmoved list is the final list of cionly.json")
    rows = list(csv.DictReader(open(os.path.join(a.out, "recentre_waters.csv"))))
    ok = len(rows) == sum(len(D[T]["orig"]) for T in CI_IDS)
    for T in CI_IDS:
        rr = [r for r in rows if r["structure"] == T]
        x, o = np.array([[float(r[c]) for c in "xyz"] for r in rr]), np.array([[float(r[c + "_grid"]) for c in "xyz"] for r in rr])
        ok &= [int(r["rank"]) for r in rr] == list(range(1, len(rr) + 1)) and np.abs(x - r0["pos"][T]).max() < 1e-9 and np.abs(o - D[T]["orig"]).max() < 6e-4
        ok &= np.abs(np.linalg.norm(x - o, axis=1) - np.array([float(r["moved"]) for r in rr])).max() < ROUND and tally_xyz(E, T, x[:N_REF[T]]) == r0["nested"][T]
    line(bool(ok), f"the water file holds the reported run's list after the step ({len(rows)} rows; counted from the file: the page's numbers)")
    line(all(limits_hold(r["pos"][T], r["D"][T]["heavy"]) for r in runs.values() for T in CI_IDS), "every moved list keeps 2.4 A from the heavy atoms and between waters")
    # the step reads no water and no map: the same positions from the six arrays alone
    T = a.target
    S2, SC = np.load(os.path.join(a.work, RUNS[0][1])), np.load(os.path.join(a.work, "scores", RUNS[0][2]))
    alone = site_inputs(np.load(os.path.join(a.features, f"{T}_candidates.npz"))["xyz"].astype(np.float64), S2[f"{T}|i"], S2[f"{T}|pool"], S2[f"{T}|q"], ens_p(SC[T]), cKDTree(np.load(os.path.join(a.work, "evidence.npz"))[f"{T}|heavy"]))
    line(np.array_equal(step(alone, *r0["pick"][T])[0], r0["pos"][T]), f"{T}: the step from the candidate points, the list, the scores and the atoms alone gives the same positions")
    line(sum(J["loss"]["unmoved"]) == total(r0["base"])["n_int"] and J["loss"]["unmoved"][0] == total(r0["base"])["found"] and J["loss"]["re-centred"][0] == total(r0["nested"])["found"], "the table of misses adds up to the deposited internal waters and its first row is `found`")
    base = r0["base"]
    # the size of the change: counted again, and held against the tally and the table of misses
    sz, tb, tn = size(E, D, r0["pos"]), total(base), total(r0["nested"])
    at1, gl = sz["radii"][str(MATCH_R)], sz["gained and lost"]
    ok = sz == J["size"] and all(at1[k] == [tb[k], tn[k]] and gl[k]["gained"] - gl[k]["lost"] == tn[k] - tb[k] for k in ("found", "map_found"))
    ok &= [sum(sz["like for like"][T][c][0] for T in CI_IDS) for c in ("unmoved", "re-centred")] == [tb["found"], tn["found"]]
    line(bool(ok), f"the match radii, the gained and lost waters and the like-for-like count again; at 1 A they are the tally's numbers ({gl['found']['gained']} gained, {gl['found']['lost']} lost)")
    one = {name: {name_of(s[:2]): verdict(v, r["base"])["gain"] for s, v in r["settings"].items()} for name, r in runs.items()}
    line(all(one[name] == {k: x["gain"] for k, x in J["runs"][name]["one setting for all"].items()} for name in runs), "each of the nine settings used alone, three runs: the stored gains again")
    # the option of predict.py: run on a copy of a stored outside run; the old columns must not change and the new ones must be the step's positions
    import shutil
    import tempfile
    import predict as PR
    name = OUTSIDE[0]
    src = os.path.join(a.ref_dir, f"{name}_out")
    if os.path.exists(os.path.join(src, f"{name}_waters.csv")) and os.path.exists(os.path.join(a.ref_dir, f"{name}.pdb")):
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copytree(src, os.path.join(tmp, "out"))
            _, rows_p, _ = PR.run(PR.load_model(a.model), os.path.join(a.ref_dir, f"{name}.pdb"), os.path.join(tmp, "out"), name, say=lambda *x: None, recentre=True)
            old = list(csv.DictReader(open(os.path.join(src, f"{name}_waters.csv"))))
            again = list(csv.DictReader(open(os.path.join(tmp, "out", f"{name}_waters.csv"))))
        o = outside_structures(a, keep=True)[name]
        xm = np.array([[float(r[c + "_moved"]) for c in "xyz"] for r in again])
        ok = len(old) == len(again) and all(ro[k] == rn[k] for ro, rn in zip(old, again) for k in ro) and np.abs(xm - o["pos"]).max() < 1e-9
        ok &= {k: v for k, v in o.items() if k != "pos"} == J["outside structures"][name]
        line(bool(ok), f"predict.py --recentre on {name}: the list's own columns are those of the stored run, the moved positions are the step's, the page's counts again ({o['internal found'][0]} -> {o['internal found'][1]} of {o['internal']})")
    else:
        line(False, f"predict.py --recentre: NOT RUN ({src} or {name}.pdb is not there)")
    # broken copies: each must be caught
    off = {T: step(D[T], *r0["pick"][T], on=False)[0] for T in CI_IDS}
    line(not all(limits_hold(off[T], D[T]["heavy"]) for T in CI_IDS), "broken copy, the limits switched off: caught by the 2.4 A check")
    wide = {T: int((cKDTree(D[T]["orig"][:N_REF[T]]).query(E.cand[T]["pos"])[0] <= 1.2).sum()) for T in CI_IDS}  # a tally with a 1.2 A match
    line(any(wide[T] != CO.tally(E, T, D[T]["lst"][:N_REF[T]])["found"] for T in CI_IDS), f"broken copy, a tally that matches at 1.2 A: differs from ci_only's tally ({sum(wide.values())} found)")
    line(J["controls"][SHUFFLED] == {"total": total(c := controls(E, D, r0["pick"])[SHUFFLED]), "verdict": verdict(c, base)}, "the control with shuffled scores again gives the stored counts")
    moved = {T: r0["pos"][T] + np.array([1.0, 0.0, 0.0]) for T in CI_IDS}
    vm = verdict(tallied(E, moved), base)
    line(not vm["kept"] and tallied(E, moved) != r0["nested"], f"broken copy, every water 1 A off along x: the counts change and the rule does not keep it (change {vm['gain']:+d})")
    print("check: %d lines, %s" % (n, "all ok" if not bad else "FAILED: " + ", ".join(map(str, bad))))
    sys.exit(1 if bad else 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["run", "check"])
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--ci-dir", default=os.environ.get("CI_DIR", "/home/user/wang-py/dowsernn/test_data"))
    ap.add_argument("--target", default="7R44")
    ap.add_argument("--ref-name", default="9SMI")
    ap.add_argument("--ref-dir", default="data/outside", help="folder that holds <ref-name>.pdb")
    ap.add_argument("--model", default="model", help="the stored model, for the structures outside the five")
    ap.add_argument("--out", default="results_cionly/recentre")
    a = ap.parse_args()
    {"run": cmd_run, "check": cmd_check}[a.cmd](a)


if __name__ == "__main__":
    main()
