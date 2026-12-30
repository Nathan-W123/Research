#!/usr/bin/env python3
"""One list from five pipelines: a candidate for the final list. It replaces nothing: the final list, the stored model and predict.py stay as they are.

Each pipeline (member) is a first stage, held out by structure, with its own second stage; its score at a candidate point is q x p, and 0 where its
first stage gives p < 0.5. The mix places waters greedily, 2.4 A apart, in the order of the mean of the members' scores. The members:

  networks                    the final list's pipeline (ci_only.py)
  boosting                    gradient boosting as the first stage (boost1.py)
  networks, more structures   the networks trained with the 29 extra Complex I structures (more_structures.py, arm F)
  boosting, more structures   gradient boosting trained with them                                  (made here: members)
  trees, more structures      randomised trees (ExtraTrees) trained with them                      (made here: members)

Two runs: every member trained again on other seeds and refitted with other second-stage seeds (ci_only's reported and second run).

  members  the two first stages that are stored nowhere else, with their nested fits and second stages -> <work>/mix/<name>.r<run>_scores.npz, _stage2.npz
  run      -> <out>/mix.md, mix.json, mix_waters.csv, waters/<ID>_waters_mix.pdb
  check    the page's numbers again, the list files, the members alone, the tally with no search tree, the leak rule, one fold of each new first stage
           fitted again, one second stage made again, broken copies that must be caught
"""
import argparse
import csv
import json
import os
import sys
import textwrap
import time

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import boost1 as B1  # noqa: E402
import ci_only as CO  # noqa: E402
import misses as MI  # noqa: E402
import more_structures as MS  # noqa: E402
import position as PO  # noqa: E402
import recentre as RC  # noqa: E402
from followup import MIN_SEP, ens_p, greedy  # noqa: E402
from train import SEEDS  # noqa: E402

FIVE, N = CO.CI_IDS, CO.N_REF
RUNS = ("reported run", "second run")
WAYS = ("as placed", "after the step")
ARM = "F"  # more_structures.py's arm: all 29 extras, less those of a held-out structure's family
STORED = {"networks": [RC.RUNS[0][1:], RC.RUNS[1][1:]],
          "boosting": [("stage2_v2.hgb_rest.npz", "v2_B_hgb.npz"), ("stage2_v2.hgb.s2_rest_s5.npz", "v2_B_hgb.s2.npz")],
          "networks, more structures": [("stage2_moreF_rest.npz", "moreF_B_h4.npz"), ("stage2_moreF.h4.s2_rest_s5.npz", "moreF_B_h4.s2.npz")]}
BUILT = {"boosting, more structures": "boostF", "trees, more structures": "treesF"}
MEMBERS = list(STORED) + list(BUILT)
FIVE_ONLY = ["networks", "boosting"]  # the members whose training saw no structure outside the five
TREES = dict(n_estimators=200, min_samples_leaf=3, max_features=0.33)


# ----------------------------------------------------------------------------- the two members made here
class Trees:
    """randomised trees behind boost1.fit's interface: log-odds of the mean leaf share, clipped"""
    n_iter_ = TREES["n_estimators"]

    def __init__(self, Z, y, seed):
        from sklearn.ensemble import ExtraTreesClassifier
        self.m = ExtraTreesClassifier(n_jobs=4, random_state=int(seed), **TREES).fit(Z, y)

    def decision_function(self, X):
        p = np.clip(self.m.predict_proba(X)[:, 1], 1e-4, 1 - 1e-4)
        return np.log(p / (1 - p))

    def score(self, X, y):
        return self.m.score(X, y)


def extra_points(a, ids):
    d = [np.load(os.path.join(a.more, "points", f"{e}_points.npz")) for e in ids]
    return (np.concatenate([np.repeat(e, len(x["y"])) for e, x in zip(ids, d)]), np.vstack([x["X"] for x in d]), np.vstack([x["phys"] for x in d]),
            np.concatenate([x["y"] for x in d]), np.vstack([x["xyz"] for x in d]))


def train_ids(held):
    """the structures in the training of a fold of the two members made here"""
    return [s for s in FIVE if s not in held] + MS.extras_for(ARM, held)


def fold_fit(a, name, k, held, seeds=None):
    """log-odds of the held-out structures' candidate points under a member made here: fold `held`, run k"""
    ids = MS.extras_for(ARM, held)
    assert not MS.leaks(train_ids(held), held), (held, MS.leaks(train_ids(held), held))
    fit0 = B1.fit
    if name == "trees, more structures":  # the validation blocks are left out of training, as for the other first stages
        B1.fit = lambda Z, y, tr, va, seed: Trees(Z[tr], y[tr], seed)
    try:
        return B1.fold_scores(a, "ci_only" if len(held) == 1 else "ci_pair", held, "B", [s + 5 * k for s in SEEDS] if seeds is None else seeds, extra=extra_points(a, ids) if ids else None)[0]
    finally:
        B1.fit = fit0


def built_path(a, name, k):
    return os.path.join(a.work, "mix", f"{BUILT[name]}.r{k + 1}")


def second_stage(a, E, outer, nested, T, k):
    X, lab, pool, XT, p = CO.stage2_data(a, PO, E, outer, nested, T)
    q, acc = CO.stage2_fit(E.cand[T]["xyz"], X, lab, pool, XT, p, "rest", range(5 * k, 5 * k + 5))[:2]
    return q.astype(np.float32), acc, pool


def cmd_members(a):
    E = CO.Evidence(a.work, a.features)
    os.makedirs(os.path.join(a.work, "mix"), exist_ok=True)
    for k in a.runs:
        for name in BUILT:
            f, t0 = built_path(a, name, k), time.time()
            if os.path.exists(f + "_stage2.npz"):
                print(f, "is there", flush=True)
                continue
            outer, nested = {}, {}
            for held in CO.HELD:
                m = fold_fit(a, name, k, held)
                for T in held:
                    if len(held) == 1:
                        outer[T] = m[T]
                    else:
                        nested[f"{T}@{CO.fold_name(held)}"] = m[T]
                print(name, RUNS[k], CO.fold_name(held), f"{time.time() - t0:.0f} s", flush=True)
            np.savez_compressed(f + "_scores.npz", **{f"outer|{T}": v for T, v in outer.items()}, **{f"nested|{n}": v for n, v in nested.items()})
            S2 = {}
            for T in FIVE:
                q, acc, pool = second_stage(a, E, outer, nested, T, k)
                S2.update({f"{T}|i": acc, f"{T}|pool": pool, f"{T}|q": q})
            np.savez_compressed(f + "_stage2.npz", **S2)
            print("wrote", f, f"{time.time() - t0:.0f} s", flush=True)


# ----------------------------------------------------------------------------- the mix
def member(a, name, k):
    """a member's score q x p at every candidate point of each structure (0 where its p < 0.5), and its own placed list"""
    if name in STORED:
        s2, sc = np.load(os.path.join(a.work, STORED[name][k][0])), np.load(os.path.join(a.work, "scores", STORED[name][k][1]))
        P = {T: sc[T] for T in FIVE}
    else:
        s2, z = np.load(built_path(a, name, k) + "_stage2.npz"), np.load(built_path(a, name, k) + "_scores.npz")
        P = {T: z[f"outer|{T}"] for T in FIVE}
    V, own = {}, {}
    for T in FIVE:
        p, pool = ens_p(P[T]), s2[f"{T}|pool"]
        assert np.array_equal(np.flatnonzero(p >= 0.5), pool), (name, T, "the stored second stage and the stored scores do not belong together")
        v = np.zeros(len(p))
        v[pool] = s2[f"{T}|q"].astype(np.float64) * p[pool].astype(np.float64)
        V[T], own[T] = v, s2[f"{T}|i"]
    return V, own


def mixed(E, VS, short_ok=False):
    """the list placed on the mean of the members' scores, structure by structure, with what the position step reads (the mean score as its weight).
    short_ok: a list shorter than the compared length is counted with the waters it places (a member alone can be)"""
    D = {}
    for T in FIVE:
        xyz, v = E.cand[T]["xyz"], np.mean([V[T] for V in VS], 0)
        pool = np.flatnonzero(v > 0)
        lst = greedy(xyz, pool[np.argsort(-v[pool], kind="stable")], MIN_SEP)
        assert short_ok or len(lst) >= N[T], (T, len(lst))
        D[T] = {"orig": xyz[lst], "px": xyz[pool], "pt": cKDTree(xyz[pool]), "p": v[pool], "val": v[pool], "heavy": E.S[T]["heavy_tree"], "lst": lst, "pool": pool, "v": v}
    return D


def positions(D):
    return {"as placed": {T: D[T]["orig"] for T in FIVE}, "after the step": {T: RC.step(D[T], *RC.NEW)[0] for T in FIVE}}


def facts(E, by, base):
    t, v = RC.total(by), RC.verdict(by, base)
    return {"placed": t["placed"], "deposited": t["found"], "map": t["map_found"], "new": t["new"], "new on density": t["new_density"], "gain": v["gain"], "kept": v["kept"], "failed": v["failed"],
            "structures up": int(sum(RC.both(by, [T]) > RC.both(base, [T]) for T in FIVE)),
            "per structure": {T: [by[T]["found"], by[T]["map_found"], by[T]["found"] - base[T]["found"], by[T]["map_found"] - base[T]["map_found"]] for T in FIVE}}


def same_site(pa, pb):
    """the share of list a's waters with a water of list b within 1 A (both at the compared length)"""
    return float(sum(int((cKDTree(pb[T][:N[T]]).query(pa[T][:N[T]])[0] <= CO.MATCH_R).sum()) for T in FIVE) / sum(N.values()))


def one_run(a, E, k, full=True):
    V = {m: member(a, m, k)[0] for m in MEMBERS}
    P0 = positions(RC.load_lists(a, E, *RC.RUNS[k][1:]))
    base = {w: RC.tallied(E, P0[w]) for w in WAYS}
    count = lambda names: {w: facts(E, RC.tallied(E, p), base[w]) for w, p in positions(mixed(E, [V[m] for m in names], short_ok=True)).items()}  # noqa: E731
    D = mixed(E, [V[m] for m in MEMBERS])
    P = positions(D)
    t0 = {w: RC.total(base[w]) for w in WAYS}
    r = {"final list": {w: {"deposited": t0[w]["found"], "map": t0[w]["map_found"], "new": t0[w]["new"], "new on density": t0[w]["new_density"],
                            "per structure": {T: [base[w][T]["found"], base[w][T]["map_found"]] for T in FIVE}} for w in WAYS},
         "mix": {w: facts(E, RC.tallied(E, P[w]), base[w]) for w in WAYS}}
    for w in WAYS:
        r["mix"][w]["by radius"] = {x: MI.radii(E, P[w])["found"][x] for x in map(str, MI.RADII)}
        r["final list"][w]["by radius"] = {x: MI.radii(E, P0[w])["found"][x] for x in map(str, MI.RADII)}
        r["mix"][w]["waters of the final list within 1 A"] = same_site(P[w], P0[w])
        r["mix"][w][a.ref_name], r["final list"][w][a.ref_name] = MI.new_on_reference(a, E, P[w][a.target]), MI.new_on_reference(a, E, P0[w][a.target])
    if full:
        r["members alone"] = {m: count([m]) for m in MEMBERS}
        r["without"] = {m: count([x for x in MEMBERS if x != m]) for m in MEMBERS}
        r["five only"] = count(FIVE_ONLY)
    return r, D, P


def compute(a):
    E = CO.Evidence(a.work, a.features)
    J = {"members": MEMBERS, "five only": FIVE_ONLY, "n": {"deposited": int(sum(len(E.cand[T]["pos"]) for T in FIVE)), "map": int(sum(len(E.S[T]["map_waters"]) for T in FIVE)),
                                                              "placed": int(sum(N.values()))},
         "gate": int(np.ceil((sum(len(E.cand[T]["pos"]) for T in FIVE) + sum(len(E.S[T]["map_waters"]) for T in FIVE)) / 100)), "target": a.target, "reference": a.ref_name,
         "extras": {T: len(MS.extras_for(ARM, (T,))) for T in FIVE}, "trees": TREES, "runs": {}}
    keep = None
    for k, name in enumerate(RUNS):
        J["runs"][name], D, P = one_run(a, E, k)
        keep = keep or (D, P)
    # the same pipeline trained three times and averaged: what more runs of one model give (ci_only's three runs of the networks)
    V3 = [np.load(os.path.join(a.work, s2)) for _, s2, _ in RC.RUNS], [np.load(os.path.join(a.work, "scores", sc)) for _, _, sc in RC.RUNS]
    VS = []
    for s2, sc in zip(*V3):
        V = {}
        for T in FIVE:
            p, pool = ens_p(sc[T]), s2[f"{T}|pool"]
            V[T] = np.zeros(len(p))
            V[T][pool] = s2[f"{T}|q"].astype(np.float64) * p[pool].astype(np.float64)
        VS.append(V)
    P0 = positions(RC.load_lists(a, E, *RC.RUNS[0][1:]))
    J["same pipeline, three runs"] = {w: facts(E, RC.tallied(E, p), RC.tallied(E, P0[w])) for w, p in positions(mixed(E, VS)).items()}
    return J, E, keep


# ----------------------------------------------------------------------------- files
CSV_FIELDS = ["structure", "rank", "x", "y", "z", "x_step", "y_step", "z_step", "moved", "score", "members", "class", "density_peak", "dist_deposited_water", "dist_deposited_water_step"]


def rows_of(a, E, D, P):
    """the reported run's mix, cut to the compared length: grid position, position after the step, the mean score, how many members score the point, the class"""
    V = [member(a, m, 0)[0] for m in MEMBERS]
    rows = []
    for T in FIVE:
        lst = D[T]["lst"][:N[T]]
        cls, pk, _ = CO.classify(E, T, lst)
        wt = cKDTree(E.cand[T]["water"])
        d1 = wt.query(P["after the step"][T][:N[T]])[0]
        n = np.sum([v[T][lst] > 0 for v in V], 0)
        for i, j in enumerate(lst):
            x, s = E.cand[T]["xyz"][j], P["after the step"][T][i]
            rows.append({"structure": T, "rank": i + 1, "x": f"{x[0]:.3f}", "y": f"{x[1]:.3f}", "z": f"{x[2]:.3f}", "x_step": f"{s[0]:.3f}", "y_step": f"{s[1]:.3f}", "z_step": f"{s[2]:.3f}",
                         "moved": f"{np.linalg.norm(s - x):.3f}", "score": f"{D[T]['v'][j]:.4f}", "members": int(n[i]), "class": CO.CLASSES[cls[i]], "density_peak": int(pk[i]),
                         "dist_deposited_water": f"{E.cand[T]['dw'][j]:.2f}", "dist_deposited_water_step": f"{d1[i]:.2f}"})
    return rows


def write_files(a, rows):
    with open(os.path.join(a.out, "mix_waters.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.makedirs(os.path.join(a.out, "waters"), exist_ok=True)
    code = dict(zip(CO.CLASSES, CO.B_CODE))
    for T in FIVE:
        rr = [r for r in rows if r["structure"] == T]
        notes = [f"Waters placed in {T} on the mean score of five pipelines (mix.py), each held out from {T}. A candidate list: the final list is {T}_waters.pdb of results_cionly/waters. "
                 "Same coordinate frame as the deposited model.",
                 "Positions are points of the 0.5 A search grid (mix_waters.csv has the positions after the position step).",
                 "Residue number = rank within the structure (order of placement). Occupancy = the mean score.",
                 "B-factor = class: " + "; ".join(f"{b:.0f} {c}" for b, c in zip(CO.B_CODE, CO.CLASSES)) + "."]
        out = ["REMARK   " + t for note in notes for t in textwrap.wrap(note, 70)]
        out += ["HETATM%5d  O   HOH %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f           O" % (int(r["rank"]) % 100000, CO.W_CHAIN, int(r["rank"]), float(r["x"]), float(r["y"]), float(r["z"]),
                                                                                    min(float(r["score"]), 1.0), code[r["class"]]) for r in rr]
        open(os.path.join(a.out, "waters", f"{T}_waters_mix.pdb"), "w").write("\n".join(out + ["END"]) + "\n")


# ----------------------------------------------------------------------------- page
def pct(x, n):
    return f"{100 * x / n:.1f}%"


def render(J):
    n, R = J["n"], J["runs"]
    mx = {k: R[k]["mix"] for k in RUNS}
    assert all(mx[k][w]["kept"] for k in RUNS for w in WAYS), "the page says the rule is passed in both runs, both ways"
    g = {w: [mx[k][w]["gain"] for k in RUNS] for w in WAYS}
    alone = {m: [R[k]["members alone"][m]["as placed"]["gain"] for k in RUNS] for m in J["members"]}
    assert all(max(alone[m]) < min(g["as placed"]) for m in J["members"]), "the page says no member alone reaches the mix"
    wo = {m: [R[k]["without"][m]["as placed"]["gain"] for k in RUNS] for m in J["members"]}
    fo = {w: [R[k]["five only"][w] for k in RUNS] for w in WAYS}
    sp = J["same pipeline, three runs"]
    assert not sp["as placed"]["kept"] and sp["as placed"]["gain"] < J["gate"] / 2, "the page says more runs of the same networks add next to nothing"
    L = ["# One list from five pipelines (a candidate, not the final list)", "",
         "`mix.py` places one list of waters on the mean score of five separately trained pipelines. Nothing here replaces the final list, the stored model or `predict.py`: "
         "whether this list is used is the owner's decision, and three of its five members were trained with Complex I structures outside the five.", "",
         "## What it is", "",
         "Each member is a first stage held out by structure with its own second stage; its score at a candidate point is q × p (0 where its first stage gives p < 0.5). "
         "The mix takes the mean of the five scores at every point and places waters greedily, 2.4 Å apart, best first. The position step is the one of `recentre.py` with its fixed setting, "
         "weighted by the mean score.", "",
         "| Member | First stage | Trained on |", "|---|---|---|",
         "| networks | the final list's 4-2 networks | the other four structures |",
         "| boosting | gradient boosting (`boost1.py`) | the other four structures |",
         "| networks, more structures | the same networks | the four and the extra Complex I structures (`more_structures.py`) |",
         "| boosting, more structures | gradient boosting | the four and the extras |",
         f"| trees, more structures | randomised trees ({J['trees']['n_estimators']} per seed) | the four and the extras |", "",
         "An extra of the held-out structure's family is never in its training: " + ", ".join(f"{T} {J['extras'][T]}" for T in FIVE) + " extras. "
         "Every member's second stage is fitted on the five only, with first-stage scores that never saw the structure they score.", "",
         "## Result", "",
         f"Counted like every list here: deposited internal waters ({n['deposited']:,}) and map waters ({n['map']:,}) with a placed water within 1 Å, at the final list's number of waters "
         f"per structure ({n['placed']:,}). The rule is the one of the earlier tests: both sets together up by at least {J['gate']}, four of five structures up, neither set clearly down, "
         "the share of new waters on a density peak not down. The second run trains every member again on other seeds.", "",
         "| Run | List | Deposited found | Map found | Both sets, change | Structures up | New waters on a density peak | Rule |", "|---|---|---|---|---|---|---|---|"]
    for w in WAYS:
        for k in RUNS:
            b, m = R[k]["final list"][w], mx[k][w]
            lab = "" if w == "as placed" else ", position step"
            L.append(f"| {k} | final list{lab} | {b['deposited']:,} ({pct(b['deposited'], n['deposited'])}) | {b['map']:,} ({pct(b['map'], n['map'])}) | | | {pct(b['new on density'], b['new'])} | |")
            L.append(f"| {k} | mix of five{lab} | {m['deposited']:,} ({pct(m['deposited'], n['deposited'])}) | {m['map']:,} ({pct(m['map'], n['map'])}) | {m['gain']:+d} | {m['structures up']} of 5 | "
                     f"{pct(m['new on density'], m['new'])} | passed |")
    L += ["", "By structure, reported run, as placed (deposited, map; change against the final list):", "",
          "| Structure | Deposited | Map |", "|---|---|---|"]
    for T in FIVE:
        d, m_, dd, dm = mx[RUNS[0]]["as placed"]["per structure"][T]
        L.append(f"| {T} | {d:,} ({dd:+d}) | {m_:,} ({dm:+d}) |")
    r0, f0 = mx[RUNS[0]], R[RUNS[0]]["final list"]
    rad = sorted(r0["as placed"]["by radius"], key=float)
    up4 = sum(mx[k][w]["structures up"] == 4 for k in RUNS for w in WAYS)
    low = min(g["as placed"] + g["after the step"]) - J["gate"]
    big = max(FIVE, key=lambda T: sum(mx[RUNS[0]]["as placed"]["per structure"][T][2:]))
    share = [sum(mx[k]["as placed"]["per structure"][big][2:]) for k in RUNS]
    assert big == "8OM1" and J["extras"][big] == max(J["extras"].values()), "the page names 8OM1 as the structure that gains most"
    L += ["", "## Where the gain comes from", "",
          "| Change in both sets, as placed | Reported run | Second run |", "|---|---|---|",
          f"| mix of five | {g['as placed'][0]:+d} | {g['as placed'][1]:+d} |"]
    short = {m: [n["placed"] - R[k]["members alone"][m]["as placed"]["placed"] for k in RUNS] for m in J["members"]}
    assert all(mx[k][w]["placed"] == n["placed"] for k in RUNS for w in WAYS) and all(R[k]["without"][m][w]["placed"] == n["placed"] for k in RUNS for m in J["members"] for w in WAYS)
    L += [f"| {m} alone" + (f" (places {short[m][0]:,} and {short[m][1]:,} waters fewer)" if max(short[m]) else "") + f" | {alone[m][0]:+d} | {alone[m][1]:+d} |" for m in J["members"]]
    L += [f"| mix without {m} | {wo[m][0]:+d} | {wo[m][1]:+d} |" for m in J["members"]]
    L += [f"| networks + boosting only (no structure outside the five) | {fo['as placed'][0]['gain']:+d} | {fo['as placed'][1]['gain']:+d} |",
          f"| the networks trained three times and averaged | {sp['as placed']['gain']:+d} | |", "",
          f"No member alone reaches the mix. Averaging three runs of the same networks adds {sp['as placed']['gain']:+d}: the gain comes from mixing differently built models, not from more runs. "
          f"Without the members trained on extra structures the mix gives {fo['as placed'][0]['gain']:+d} and {fo['as placed'][1]['gain']:+d} as placed and "
          f"{fo['after the step'][0]['gain']:+d} and {fo['after the step'][1]['gain']:+d} after the step; it passes the rule in "
          f"{sum(fo[w][i]['kept'] for w in WAYS for i in range(2))} of these 4 counts.", "",
          "## Also counted (reported run)", "",
          "| | Final list | Mix of five |", "|---|---|---|"]
    for w in WAYS:
        lab = "" if w == "as placed" else ", position step"
        a_, b_ = f0[w][J["reference"]], r0[w][J["reference"]]
        if a_ and b_:
            L.append(f"| {J['target']}'s new waters with a {J['reference']} water within 1 Å{lab} | {a_[0]:,} of {a_[1]:,} ({pct(a_[0], a_[1])}) | {b_[0]:,} of {b_[1]:,} ({pct(b_[0], b_[1])}) |")
    L += ["", f"{100 * r0['as placed']['waters of the final list within 1 A']:.1f}% of the mix's waters have a water of the final list within 1 Å (as placed).", "",
          "## By match radius", "",
          "The rule counts a water as found within 1 Å. The change in both sets at other radii:", "",
          "| Run | List | " + " | ".join(f"{x} Å" for x in rad) + " |", "|---|---|" + "---|" * len(rad)]
    for k in RUNS:
        for w in WAYS:
            L.append(f"| {k} | {w} | " + " | ".join(f"{sum(mx[k][w]['by radius'][x]) - sum(R[k]['final list'][w]['by radius'][x]):+d}" for x in rad) + " |")
    far = [sum(mx[k][w]["by radius"][rad[-1]]) - sum(R[k]["final list"][w]["by radius"][rad[-1]]) for k in RUNS for w in WAYS]
    assert max(far) < J["gate"] <= min(g["as placed"] + g["after the step"]), "the page says the gain at the widest radius is below the gate in every count"
    L += ["", f"At {rad[-1]} Å the mix adds {min(far):+d} to {max(far):+d}, below the gate of {J['gate']} in every count: most of the gain is waters placed closer to sites the final list already "
          "reaches loosely, and the smaller part is sites it did not reach.", "",
          "## Limits", "",
          "- A candidate. The final list, the stored model and `predict.py` are unchanged; the mix cannot yet be run on a new structure (that needs the five members trained on all five and stored).",
          "- Three members were trained with Complex I structures outside the five (other entries of the same enzyme; see `more_structures.md` for the leak rule and its limits). "
          "Whether such structures may enter training is the owner's decision.",
          "- The members were not fixed in advance: four were tried first, the trees were added after the mix of four had passed, and mixes of other stored pipelines were counted too "
          "(`pilots/LOG.md`; a mix of 15 gave less than the five). The second run repeats the five as they stand.",
          f"- The margins are thin in places. Exactly four of five structures rise in {up4} of the 4 counts, and the structure that falls is not the same one; the smallest gain is {low} above the gate, "
          f"where other refit seeds alone move a list's count by about 40; boosting alone gives {alone['boosting'][0]:+d} in one run and {alone['boosting'][1]:+d} in the other.",
          f"- {big}, the mouse enzyme, gains most ({share[0]:+d} of {g['as placed'][0]:+d} and {share[1]:+d} of {g['as placed'][1]:+d}, as placed), and three members score it after training on the bovine and ovine "
          "structures, its nearest relatives among the extras. The family rule allows this; it is not a test on an unrelated enzyme. 7R44, whose members saw no bovine or ovine extra, gains "
          f"{sum(mx[RUNS[0]]['as placed']['per structure']['7R44'][2:]):+d} and {sum(mx[RUNS[1]]['as placed']['per structure']['7R44'][2:]):+d}.",
          "- 7Z7V is among the extras, so it is no longer an outside structure for this list; 9SMI is, and it is held against 7R44 only.",
          "- Two runs, not three: the boosted pipelines have no third run.",
          "- The second run's members share the training points, the labels and the five structures with the first; only seeds differ.",
          "- The rule's counts are against deposited and map waters. A water the mix adds elsewhere is not counted as right or wrong.", "",
          "Files: `mix.json` (every number above), `mix_waters.csv` (the reported run's list at the compared length: grid position, position after the step, mean score, "
          "how many members score the point, class), `waters/<ID>_waters_mix.pdb` (the same list for a viewer, grid positions)."]
    return "\n".join(L) + "\n"


def cmd_run(a):
    J, E, (D, P) = compute(a)
    os.makedirs(a.out, exist_ok=True)
    json.dump(J, open(os.path.join(a.out, "mix.json"), "w"), indent=1)
    write_files(a, rows_of(a, E, D, P))
    open(os.path.join(a.out, "mix.md"), "w").write(render(J))
    for k in RUNS:
        for w in WAYS:
            m = J["runs"][k]["mix"][w]
            print(k, w, m["deposited"], m["map"], f"{m['gain']:+d}", "kept" if m["kept"] else m["failed"], flush=True)
    print("wrote", a.out)


# ----------------------------------------------------------------------------- self-check
def brute_tally(E, T, xa):
    """deposited internal and map waters with a placed water within 1 A, with no search tree"""
    near = lambda pts: int(sum((np.linalg.norm(xa[None, :, :] - np.asarray(pts, np.float64)[s:s + 200, None, :], axis=2).min(1) <= CO.MATCH_R).sum() for s in range(0, len(pts), 200)))  # noqa: E731
    return near(E.cand[T]["pos"]), near(E.S[T]["map_waters"])


def cmd_check(a):
    res = []

    def line(ok, text):
        res.append(bool(ok))
        print(("ok   " if ok else "FAIL ") + text, flush=True)

    J0 = json.load(open(os.path.join(a.out, "mix.json")))
    J, E, (D, P) = compute(a)
    J = json.loads(json.dumps(J))
    line(J == J0, "the numbers computed again are the stored ones")
    line(render(J0) == open(os.path.join(a.out, "mix.md")).read(), "the page is the stored numbers' page")
    # the list files
    rows = list(csv.DictReader(open(os.path.join(a.out, "mix_waters.csv"))))
    again = rows_of(a, E, D, P)
    line(len(rows) == sum(N.values()) and all({k: str(v) for k, v in r.items()} == s for r, s in zip(again, rows)), f"mix_waters.csv is the reported run's list made again ({len(rows):,} waters)")
    pos = {"as placed": {T: np.array([[float(r[c]) for c in "xyz"] for r in rows if r["structure"] == T]) for T in FIVE},
           "after the step": {T: np.array([[float(r[c + "_step"]) for c in "xyz"] for r in rows if r["structure"] == T]) for T in FIVE}}
    ok = True
    for w in WAYS:
        t = RC.total(RC.tallied(E, pos[w]))
        ok &= [t["found"], t["map_found"]] == [J0["runs"][RUNS[0]]["mix"][w][x] for x in ("deposited", "map")]
    line(ok, "the positions in mix_waters.csv, counted, give the page's reported-run numbers, as placed and after the step")
    ok, n_at = True, 0
    for T in FIVE:
        at = np.array([[float(ln[30:38]), float(ln[38:46]), float(ln[46:54])] for ln in open(os.path.join(a.out, "waters", f"{T}_waters_mix.pdb")) if ln.startswith("HETATM")])
        ok &= at.shape == pos["as placed"][T].shape and np.allclose(at, pos["as placed"][T], atol=1e-3)
        n_at += len(at)
    line(ok, f"the five PDB files hold the same positions ({n_at:,} waters)")
    dmin = min(float(np.sort(cKDTree(pos[w][T]).query(pos[w][T], k=2)[0][:, 1])[0]) for w in WAYS for T in FIVE)
    line(dmin >= MIN_SEP - 2 * RC.ROUND, f"no two waters of a list are closer than 2.4 Å (closest pair {dmin:.3f} Å)")
    hv = min(float(E.S[T]["heavy_tree"].query(pos["after the step"][T])[0].min()) for T in FIVE)
    line(hv >= 2.4 - RC.ROUND, f"after the step no water is closer than 2.4 Å to a heavy atom (closest {hv:.3f} Å)")
    # the mix itself
    V = {m: member(a, m, 0) for m in MEMBERS}
    ok, n_own = True, 0
    for m in MEMBERS:
        own = mixed(E, [V[m][0]], short_ok=True)
        ok &= all(np.array_equal(own[T]["lst"][:N[T]], V[m][1][T][:N[T]]) for T in FIVE)
        n_own += sum(min(N[T], len(own[T]["lst"])) for T in FIVE)
    line(ok, f"each member alone, through the mix's code, gives its own stored list: the same points in the same order ({n_own:,} waters of {len(MEMBERS)} members)")
    T = a.target
    v = sum(V[m][0][T] for m in MEMBERS) / len(MEMBERS)
    lst, xyz = D[T]["lst"], E.cand[T]["xyz"]
    ok = np.allclose(v, D[T]["v"]) and bool((np.diff(v[lst]) <= 1e-12).all())
    out = np.setdiff1d(np.flatnonzero(v > 0), lst)
    nb = cKDTree(xyz[lst]).query_ball_point(xyz[out], MIN_SEP - 1e-9)
    ok &= all(len(j) and v[lst[min(j)]] >= v[i] - 1e-12 for i, j in zip(out, nb))
    line(ok, f"{T}: the list is in the order of the mean score, and every point left out lies within 2.4 Å of a placed water that scores at least as high ({len(out):,} points)")
    bt = brute_tally(E, T, P["as placed"][T][:N[T]])
    line(list(bt) == J0["runs"][RUNS[0]]["mix"]["as placed"]["per structure"][T][:2], f"{T}: deposited and map waters found, counted with no search tree, are the page's ({bt[0]}, {bt[1]})")
    # the leak rule of the two members made here
    bad = [h for h in CO.HELD if MS.leaks(train_ids(h), h)]
    fam = [e for e in MS.EXTRAS if MS.EXTRAS[e][1] == MS.FAMILY[T][1]]
    line(not bad and all(len(train_ids(h)) == len(set(train_ids(h))) for h in CO.HELD), f"no fold of the two new members trains on a held-out structure, {MS.OUTSIDE[0]} or an extra of a held-out structure's family "
         f"({len(CO.HELD)} folds)")
    line(bool(fam) and MS.leaks(train_ids((T,)) + fam[:1], (T,)) == fam[:1] and MS.leaks(train_ids((T,)) + [T], (T,)) == [T] and MS.leaks(train_ids((T,)) + list(MS.OUTSIDE), (T,)) == list(MS.OUTSIDE),
         f"broken copies: an extra of {T}'s family, {T} itself and {MS.OUTSIDE[0]} put into {T}'s training are each found")
    # one fold of each new first stage fitted again, one second stage made again
    for name in BUILT:
        z = np.load(built_path(a, name, 0) + "_scores.npz")
        m = fold_fit(a, name, 0, (T,), seeds=[SEEDS[0]])[T][0]
        d = float(np.abs(m - z[f"outer|{T}"][0]).max())
        line(d < 1e-3, f"{name}: {T}'s first seed fitted again gives the stored scores (largest difference {d:.1e} in log-odds)")
    name = "boosting, more structures"
    z, s2 = np.load(built_path(a, name, 0) + "_scores.npz"), np.load(built_path(a, name, 0) + "_stage2.npz")
    q, acc, pool = second_stage(a, E, {t: z[f"outer|{t}"] for t in FIVE}, {k[7:]: z[k] for k in z.files if k.startswith("nested|")}, T, 0)
    line(np.array_equal(pool, s2[f"{T}|pool"]) and np.allclose(q, s2[f"{T}|q"], atol=1e-6) and np.array_equal(acc, s2[f"{T}|i"]), f"{name}: {T}'s second stage made again is the stored one")
    # broken copies of the mix
    base = RC.tallied(E, positions(RC.load_lists(a, E, *RC.RUNS[0][1:]))["as placed"])
    gain = lambda VS: RC.verdict(RC.tallied(E, positions(mixed(E, VS, short_ok=True))["as placed"]), base)["gain"]  # noqa: E731
    rng, VB = np.random.default_rng(0), []
    for m in MEMBERS:  # every member's scores moved to other points of its own p >= 0.5 set
        W = {}
        for t in FIVE:
            w = V[m][0][t].copy()
            nz = np.flatnonzero(w > 0)
            w[nz] = w[rng.permutation(nz)]
            W[t] = w
        VB.append(W)
    g0, g1 = J0["runs"][RUNS[0]]["mix"]["as placed"]["gain"], gain(VB)
    line(g1 < 0 and g1 < g0 - J0["gate"], f"broken copy: with every member's scores shuffled among its own points the mix loses ({g1:+d} against {g0:+d})")
    g2 = gain([V["networks"][0]] * len(MEMBERS))
    line(g2 == 0, f"broken copy: the final list's pipeline five times is the final list ({g2:+d})")
    sp = J0["same pipeline, three runs"]["as placed"]["gain"]
    line(sp < J0["gate"] / 2 and all(J0["runs"][k]["mix"][w]["gain"] >= J0["gate"] for k in RUNS for w in WAYS), f"the networks trained three times and averaged add {sp:+d}; the mix adds "
         + ", ".join(f"{J0['runs'][k]['mix'][w]['gain']:+d}" for k in RUNS for w in WAYS) + f" (gate {J0['gate']})")
    print(f"{sum(res)} of {len(res)} ok", "ALL OK" if all(res) else "FAILED", flush=True)
    sys.exit(0 if all(res) else 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["members", "run", "check"])
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--more", default="data/more")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--ci-dir", default="/home/user/wang-py/dowsernn/test_data")
    ap.add_argument("--labels", default="v2")
    ap.add_argument("--runs", nargs="*", type=int, default=[0, 1], help="members: 0 = the reported run's seeds, 1 = the second run's")
    ap.add_argument("--target", default="7R44", help="the structure whose new waters are held against the reference structure")
    ap.add_argument("--ref-name", default="9SMI")
    ap.add_argument("--ref-dir", default="data/outside")
    ap.add_argument("--out", default="results_cionly/mix")
    a = ap.parse_args()
    {"members": cmd_members, "run": cmd_run, "check": cmd_check}[a.cmd](a)


if __name__ == "__main__":
    main()
