#!/usr/bin/env python3
"""Dowser energy as an input of the water network: what it adds, what it costs.

Three questions, answered from the stored scores of the Complex-I-only networks (labels as deposited, 4-2 network,
each structure scored by networks that never saw it) and from the candidate points' Dowser energies:

  1. accuracy       does the energy input find more waters, judged by evidence the networks never saw (density peaks)?
                    A list made from Dowser energy alone, with no network, is the baseline.
  2. independence   how close is each network's list to the energy-alone list? A network that follows Dowser's energy
                    cannot serve as an independent check on Dowser.
  3. bias           does the energy input lose the waters at sites Dowser's energy dislikes? Waters are binned by
                    the lowest Dowser energy within 1 A of them ("site energy"); a site is taken as likely real when
                    another Complex I structure models a water there.

  run        -> <out>/energy.json, energy.md, energy_bins.png
  selfcheck  the energy-alone list, the site energy and the agreement counts, on made-up and broken inputs

Every list is cut to the same number of placed waters, structure by structure (ci_only.N_REF).
"""
import argparse
import json
import os
import sys

import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ci_only as CO  # noqa: E402
import mapcheck as MC  # noqa: E402
from evaluate import MATCH_R  # noqa: E402
from followup import MIN_SEP, ens_p  # noqa: E402
from train import CI_IDS  # noqa: E402

ENERGY = "no network: lowest Dowser energy first"
LISTS = [(ENERGY, "energy:"), ("network, 70 inputs", "scores:v0_A_h4"), ("network, 70 + the four physics inputs that are not Dowser energy", "scores:v0_Apdab_h4"),
         ("network, 70 + Dowser energy", "scores:v0_Ae_h4"), ("network, 75 inputs (all five physics inputs)", "scores:v0_B_h4"),
         ("final first stage (75 inputs, final labels)", "scores:v2_B_h4"), ("final list (first and second stage)", "stage2:stage2_v2_rest")]
SHORT = {ENERGY: "Dowser energy alone", "network, 70 inputs": "70 inputs", "network, 70 + the four physics inputs that are not Dowser energy": "70 + 4, no energy",
         "network, 70 + Dowser energy": "70 + energy", "network, 75 inputs (all five physics inputs)": "75 inputs",
         "final first stage (75 inputs, final labels)": "final first stage", "final list (first and second stage)": "final list"}
BINS = [(-np.inf, -15.0), (-15.0, -12.0), (-12.0, -9.0), (-9.0, -6.0), (-6.0, np.inf)]  # site energy, kcal/mol
BIN_NAMES = ["≤ −15", "−15 to −12", "−12 to −9", "−9 to −6", "> −6"]
FAV = -6.0    # "favourable": Dowser energy at or below this (kcal/mol)
CLIP = 30.0   # the energies are clipped here; about a quarter of the candidate points are tied at it
PAIRS = [("network, 70 + the four physics inputs that are not Dowser energy", ENERGY), ("network, 75 inputs (all five physics inputs)", ENERGY)]


def site_energy(xyz, en, pts, r=MATCH_R):
    """lowest Dowser energy among the candidate points within r of each point (NaN if there is none)"""
    return np.array([en[j].min() if len(j) else np.nan for j in cKDTree(xyz).query_ball_point(pts, r)]) if len(pts) else np.zeros(0)


def found(xa, pts):
    """is a placed water within 1 A of each point?"""
    return cKDTree(xa).query(pts)[0] <= MATCH_R if len(pts) and len(xa) else np.zeros(len(pts), bool)


def agreement(E, pid, a, b):
    """new waters (more than 2.4 A from every deposited water) of two placed lists: those of a with a water of b within 1 A, the rest of a, the rest of b.
    For each group: number, number on a free density peak, and the distances to the protein (for the matched chance level)"""
    cd, s = E.cand[pid], E.S[pid]
    a, b = a[cd["dw"][a] > MIN_SEP], b[cd["dw"][b] > MIN_SEP]
    xa, xb = cd["xyz"][a], cd["xyz"][b]
    in_b, in_a = found(xb, xa), found(xa, xb)
    out = {}
    for name, x in (("both", xa[in_b]), ("only the first", xa[~in_b]), ("only the second", xb[~in_a])):
        pk = E.peak(pid, x) >= E.h_min
        out[name] = {"n": int(len(x)), "peak": int(pk.sum()), "d": s["heavy_tree"].query(x)[0] if len(x) else np.zeros(0), "hit": pk}
    return out


def matched_chance(E, pid, d, hit):
    s, cd = E.S[pid], E.cand[pid]
    px = cd["xyz"][s["pool"]]
    return MC.matched_rate(MC.cells(d, hit), MC.cells(s["heavy_tree"].query(px)[0], E.peak(pid, px) >= E.h_min)) if len(d) else float("nan")


def cmd_run(a):
    E = CO.Evidence(a.work, a.features)
    N = CO.N_REF
    en = {p: np.load(os.path.join(a.features, f"{p}_candidates.npz"))["phys"][:, 0].astype(np.float64) for p in CI_IDS}
    L = {lab: CO.load_list(E, a, src) for lab, src in LISTS}
    C = {lab: {p: CO.cut(L[lab][p], n=N[p]) for p in CI_IDS} for lab in L}
    res = {"placed": sum(N.values()), "lists": {lab: src for lab, src in LISTS}, "bins": BIN_NAMES}
    # 1. accuracy
    spread = json.load(open(os.path.join(a.work, "seed_spread.json"))) if os.path.exists(os.path.join(a.work, "seed_spread.json")) else {}
    res["accuracy"] = {}
    for lab, src in LISTS:
        t = CO.total({p: CO.tally(E, p, C[lab][p]) for p in CI_IDS})
        if src.startswith("scores:") and src not in spread:
            spread[src] = CO.seed_spread(E, a, src, N).tolist()
            json.dump(spread, open(os.path.join(a.work, "seed_spread.json"), "w"))
        res["accuracy"][lab] = {**t, "seed_sd_found": float(np.std(np.array(spread[src])[:, 0], ddof=1)) if src in spread else None}
        print("accuracy", lab, flush=True)
    # 2. independence
    rng = np.random.default_rng(0)
    res["independence"] = {}
    xe = {p: E.cand[p]["xyz"][C[ENERGY][p]] for p in CI_IDS}
    rnd = sum(int(found(xe[p], E.cand[p]["xyz"][rng.choice(len(en[p]), N[p], replace=False)]).sum()) for p in CI_IDS)
    res["independence"]["random buried grid points"] = {"near_energy_list": 100.0 * rnd / sum(N.values())}
    for lab, src in LISTS[1:]:
        r = {"near_energy_list": 100.0 * sum(int(found(xe[p], E.cand[p]["xyz"][C[lab][p]]).sum()) for p in CI_IDS) / sum(N.values())}
        if src.startswith("scores:"):
            z = np.load(os.path.join(a.work, "scores", src.split(":")[1] + ".npz"))
            P = {p: ens_p(z[p]) for p in CI_IDS}
            r["rank_corr_all"] = float(np.mean([spearmanr(P[p][::7], -en[p][::7]).correlation for p in CI_IDS]))
            r["rank_corr_placeable"] = float(np.mean([spearmanr(P[p][P[p] >= 0.5], -en[p][P[p] >= 0.5]).correlation for p in CI_IDS]))
            r["rank_corr_favourable"] = float(np.mean([spearmanr(P[p][en[p] <= FAV], -en[p][en[p] <= FAV]).correlation for p in CI_IDS]))  # where a water could sit at all
            r["rank_corr_unclipped"] = float(np.mean([spearmanr(P[p][en[p] < CLIP][::5], -en[p][en[p] < CLIP][::5]).correlation for p in CI_IDS]))  # without the points tied at the clip
        res["independence"][lab] = r
    res["clipped_share"] = float(np.mean([(en[p] >= CLIP).mean() for p in CI_IDS]))
    res["energy_list_last"] = {p: float(en[p][C[ENERGY][p][-1]]) for p in CI_IDS}  # the energy of the last water the energy-alone list places
    res["energy_waters_below_half"] = 100.0 * sum(int((ens_p(np.load(os.path.join(a.work, "scores", "v0_B_h4.npz"))[p])[C[ENERGY][p]] < 0.5).sum()) for p in CI_IDS) / sum(N.values())
    # 3. bias: waters by site energy
    res["bias"], res["bias_own_point"] = {}, {}
    pool = {p: E.cand[p]["xyz"][E.S[p]["pool"]] for p in CI_IDS}
    se_pool, ot_pool = {p: site_energy(E.cand[p]["xyz"], en[p], pool[p]) for p in CI_IDS}, {p: E.other(p, pool[p]) for p in CI_IDS}
    for name, pts_of in (("deposited internal waters", lambda p: E.cand[p]["pos"]), ("map waters", lambda p: E.S[p]["map_waters"])):
        se = {p: site_energy(E.cand[p]["xyz"], en[p], pts_of(p)) for p in CI_IDS}
        own = {p: en[p][cKDTree(E.cand[p]["xyz"]).query(pts_of(p))[1]] for p in CI_IDS}  # second definition: the energy at the candidate point nearest to the water
        ot = {p: E.other(p, pts_of(p)) for p in CI_IDS}
        fd = {lab: {p: found(E.cand[p]["xyz"][C[lab][p]], pts_of(p)) for p in CI_IDS} for lab in L}
        rows = []
        for lo, hi in BINS:
            m = {p: (se[p] > lo) & (se[p] <= hi) for p in CI_IDS}
            n = sum(int(m[p].sum()) for p in CI_IDS)
            rows.append({"n": n, "other_structure": sum(int(ot[p][m[p]].sum()) for p in CI_IDS), "found": {lab: sum(int(fd[lab][p][m[p]].sum()) for p in CI_IDS) for lab in L}})
        res["bias"][name] = {"n": sum(len(se[p]) for p in CI_IDS), "no_point_within_1A": sum(int(np.isnan(se[p]).sum()) for p in CI_IDS), "rows": rows}
        rows = []
        for lo, hi in BINS:
            m = {p: (own[p] > lo) & (own[p] <= hi) for p in CI_IDS}
            rows.append({"n": sum(int(m[p].sum()) for p in CI_IDS), "other_structure": sum(int(ot[p][m[p]].sum()) for p in CI_IDS),
                         "found": {lab: sum(int(fd[lab][p][m[p]].sum()) for p in CI_IDS) for lab in L}})
        res["bias_own_point"][name] = {"n": sum(len(own[p]) for p in CI_IDS), "rows": rows}
    rows = []  # the chance level of "another structure has a water there", for random cavity points of the same site energy
    for lo, hi in BINS:
        m = {p: (se_pool[p] > lo) & (se_pool[p] <= hi) for p in CI_IDS}
        rows.append({"n": sum(int(m[p].sum()) for p in CI_IDS), "other_structure": sum(int(ot_pool[p][m[p]].sum()) for p in CI_IDS)})
    res["bias"]["random isolated cavity points"] = {"other_structure": 100.0 * sum(int(ot_pool[p].sum()) for p in CI_IDS) / sum(len(pool[p]) for p in CI_IDS), "rows": rows}
    res["bias"]["map waters by structure"] = {p: {"n": int(len(E.S[p]["map_waters"])), "poor": int((site_energy(E.cand[p]["xyz"], en[p], E.S[p]["map_waters"]) > BINS[-1][0]).sum())} for p in CI_IDS}
    # 4. agreement of two lists as evidence
    res["agreement"] = {}
    for first, second in PAIRS:
        G = {p: agreement(E, p, C[first][p], C[second][p]) for p in CI_IDS}
        out = {}
        for g in ("both", "only the first", "only the second"):
            n, pk = sum(G[p][g]["n"] for p in CI_IDS), sum(G[p][g]["peak"] for p in CI_IDS)
            ch = [(matched_chance(E, p, G[p][g]["d"], G[p][g]["hit"]), G[p][g]["n"]) for p in CI_IDS if G[p][g]["n"]]
            out[g] = {"n": n, "peak": pk, "chance": float(sum(c * w for c, w in ch) / sum(w for _, w in ch))}
        res["agreement"][f"{first} | {second}"] = out
    os.makedirs(a.out, exist_ok=True)
    json.dump(res, open(os.path.join(a.out, "energy.json"), "w"), indent=1)
    write_md(a, res)
    plot(a, res)


def write_md(a, res):
    pc = lambda x, n: f"{100 * x / n:.1f}%" if n else "–"  # noqa: E731
    A = res["accuracy"]
    L = ["# Dowser energy as an input: what it adds, what it costs", "",
         f"Complex I only; every structure is scored by networks that never saw it; every list holds the same number of placed waters ({res['placed']:,} over the five structures). "
         "The four middle rows are networks trained on the labels as deposited; they differ only in their inputs.", "",
         "## 1. Accuracy: does the energy input find more waters?", "",
         "| list | deposited internal waters found | map waters found | new waters on a density peak (chance) | new waters with no evidence |", "|---|---|---|---|---|"]
    for lab, t in A.items():
        sd = f" ± {t['seed_sd_found']:.1f}" if t["seed_sd_found"] is not None else ""
        L.append(f"| {lab} | {pc(t['found'], t['n_int'])}{sd} | {pc(t['map_found'], t['n_map'])} | {pc(t['new_density'], t['new'])} ({100 * t['chance_density']:.0f}%) | {pc(t['new_none'], t['new'])} |")
    L += ["", "Density peaks are peaks of the held-out structure's own cryo-EM map that no deposited water explains; no network and no energy calculation has seen them. ± is the spread over five seeds, each placed on its own.", "",
          "## 2. Independence: how close is each list to Dowser energy alone?", "",
          "| list | placed waters within 1 Å of an energy-alone water | rank correlation of p with Dowser energy, all points | without the points tied at the clip | points with energy ≤ −6 | points with p ≥ 0.5 |", "|---|---|---|---|---|---|"]
    for lab, r in res["independence"].items():
        f = lambda k: f"{r[k]:.2f}" if k in r else "–"  # noqa: E731
        L.append(f"| {lab} | {r['near_energy_list']:.1f}% | {f('rank_corr_all')} | {f('rank_corr_unclipped')} | {f('rank_corr_favourable')} | {f('rank_corr_placeable')} |")
    L += ["", f"A rank correlation of 1 would mean the network orders the points exactly as Dowser's energy does. {100 * res['clipped_share']:.0f}% of the candidate points are tied at the clip (+30 kcal/mol), "
          "which raises the correlation over all points. The two columns on the right are the order among the points where a water could sit: there the networks and the energy agree much less. "
          f"{res['energy_waters_below_half']:.0f}% of the energy-alone waters sit at points the 75-input network scores below 0.5.", "",
          "## 3. Bias: waters at sites Dowser's energy dislikes", "",
          "Site energy = the lowest Dowser energy among the candidate points within 1 Å of the water (kcal/mol). \"Another structure\" = one of the other four Complex I structures models a water within 1 Å of the place; "
          "the last column is the same share for random isolated cavity points with that site energy "
          f"(all of them together: {res['bias']['random isolated cavity points']['other_structure']:.1f}%). "
          "The energy-alone list ends at " + ", ".join(f"{v:.1f}" for v in res["energy_list_last"].values()) + " kcal/mol (the five structures), so it finds nothing in the last bin by construction.", ""]
    RC = res["bias"]["random isolated cavity points"]["rows"]
    for name in ("deposited internal waters", "map waters"):
        B = res["bias"][name]
        L += [f"**{name[0].upper() + name[1:]}** ({B['n']:,}): share found, by site energy", "", "| site energy | waters | another structure has a water there | " + " | ".join(SHORT[lab] for lab in A) + " | random cavity points: another structure has a water there |",
              "|---|---|---|" + "---|" * (len(A) + 1)]
        L += [f"| {bn} | {r['n']:,} | {pc(r['other_structure'], r['n'])} | " + " | ".join(pc(r["found"][lab], r["n"]) for lab in A) + f" | {pc(c['other_structure'], c['n'])} |" for bn, r, c in zip(res["bins"], B["rows"], RC)] + [""]
    M = res["bias"]["map waters by structure"]
    L += ["Map waters at poor-energy sites (> −6) by structure: " + ", ".join(f"{p} {v['poor']:,} of {v['n']:,}" for p, v in M.items()) + ".", "",
          "**The same with a stricter definition**: the Dowser energy at the candidate point nearest to the water, not the best one within 1 Å.", "",
          "| waters | energy at the water's own point | waters | another structure has a water there | " + " | ".join(SHORT[lab] for lab in A) + " |", "|---|---|---|---|" + "---|" * len(A)]
    for name in ("deposited internal waters", "map waters"):
        L += [f"| {name} | {bn} | {r['n']:,} | {pc(r['other_structure'], r['n'])} | " + " | ".join(pc(r["found"][lab], r["n"]) for lab in A) + " |" for bn, r in zip(res["bins"], res["bias_own_point"][name]["rows"])]
    L += [""]
    L += ["## 4. Two predictors that agree: is their agreement evidence?", "",
          "New waters (more than 2.4 Å from every deposited water) of two lists, by who places them, and the share on a density peak.", "",
          "| lists | placed by | new waters | on a density peak (chance) |", "|---|---|---|---|"]
    for pair, G in res["agreement"].items():
        first, second = pair.split(" | ")
        for g, who in (("both", "both"), ("only the first", f"only: {SHORT[first]}"), ("only the second", f"only: {SHORT[second]}")):
            L.append(f"| {SHORT[first]} and {SHORT[second]} | {who} | {G[g]['n']:,} | {pc(G[g]['peak'], G[g]['n'])} ({100 * G[g]['chance']:.0f}%) |")
    open(os.path.join(a.out, "energy.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def plot(a, res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    show = [ENERGY, "network, 70 inputs", "network, 70 + the four physics inputs that are not Dowser energy", "network, 75 inputs (all five physics inputs)", "final list (first and second stage)"]
    col = dict(zip(show, ["#8a8a8a", "#f2a600", "#00b894", "#257de0", "#6a4ce2"]))
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=True)
    for ax, name in zip(axes, ("deposited internal waters", "map waters")):
        rows = res["bias"][name]["rows"]
        for lab in show:
            ax.plot(range(len(rows)), [100 * r["found"][lab] / r["n"] for r in rows], color=col[lab], lw=2, marker="o", ms=5, label=SHORT[lab])
        ax.set_xticks(range(len(rows)))
        ax.set_xticklabels([f"{b}\n{r['n']:,} waters" for b, r in zip(res["bins"], rows)], fontsize=8.5)
        ax.set_title(f"{name[0].upper() + name[1:]} found (%), by site energy", fontsize=11, loc="left")
        ax.set_xlabel("lowest Dowser energy within 1 Å (kcal/mol): favourable on the left")
        ax.grid(color="#e6e6e6", lw=0.8)
        ax.set_axisbelow(True)
        ax.set_ylim(0, None)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axes[1].legend(frameon=False, fontsize=9, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "energy_bins.png"), dpi=200)
    print("wrote", os.path.join(a.out, "energy_bins.png"))


def walk_problems(xyz, en, acc):
    """is `acc` the walk "lowest energy first, 2.4 A apart" over the points? Returns the problems (empty list: none)"""
    bad, e = [], en[acc]
    if (np.diff(e) < -1e-9).any():
        bad.append("not in the order of the energy")
    if len(cKDTree(xyz[acc]).query_pairs(MIN_SEP)):
        bad.append("two placed waters closer than 2.4 A")
    left = np.setdiff1d(np.flatnonzero(en < e[-1]), acc)  # every better point left out must be blocked by a placed one that is at least as good
    near = cKDTree(xyz[acc]).query_ball_point(xyz[left], MIN_SEP)
    if not all(len(j) and e[j].min() <= en[i] + 1e-9 for i, j in zip(left, near)):
        bad.append("a point with a lower energy than the last placed one is left out without a better placed water within 2.4 A")
    return bad


def cmd_selfcheck(a):
    ok = True

    def say(name, good, detail=""):
        nonlocal ok
        ok &= bool(good)
        print(("PASS  " if good else "FAIL  ") + name + (f": {detail}" if detail else ""), flush=True)

    # made-up points: the site energy and the agreement groups
    xyz = np.array([[0.0, 0, 0], [0.6, 0, 0], [3.0, 0, 0], [10.0, 0, 0]])
    en = np.array([-5.0, -12.0, -3.0, -20.0])
    se = site_energy(xyz, en, np.array([[0.2, 0, 0], [3.5, 0, 0], [6.0, 0, 0]]))
    say("site energy on made-up points: the lowest energy within 1 A, none if no point is that near", se[0] == -12.0 and se[1] == -3.0 and np.isnan(se[2]), str(se))
    say("found on made-up points", list(found(xyz[[0, 3]], np.array([[0.9, 0, 0], [1.1, 0, 0], [10.5, 0, 0]]))) == [True, False, True])
    E = CO.Evidence(a.work, a.features)
    p = "6YJ4"
    cd = E.cand[p]
    e = np.load(os.path.join(a.features, f"{p}_candidates.npz"))["phys"][:, 0].astype(np.float64)
    acc = CO.load_list(E, a, "energy:")[p][0]
    bad = walk_problems(cd["xyz"], e, acc)
    say(f"{p}: the energy-alone list is the walk 'lowest energy first, 2.4 A apart' ({len(acc):,} waters)", not bad, "; ".join(bad))
    say("broken copy caught: the list with two waters swapped", bool(walk_problems(cd["xyz"], e, np.r_[acc[1], acc[0], acc[2:]])) or e[acc[0]] == e[acc[1]])
    worse = acc.copy()
    worse[5] = np.setdiff1d(np.flatnonzero(e > e[acc[20]]), acc)[0]
    say("broken copy caught: a placed water replaced by a worse point", bool(walk_problems(cd["xyz"], e, worse)))
    gone = walk_problems(cd["xyz"], e, np.delete(acc, 5))
    say("broken copy caught: a placed water left out of the list", len(gone) == 1 and gone[0].startswith("a point with a lower energy"), "; ".join(gone))
    # brute force: site energy of 200 deposited waters
    pts = cd["pos"][:200]
    brute = np.array([e[np.linalg.norm(cd["xyz"] - x, axis=1) <= MATCH_R].min() for x in pts])
    say(f"{p}: site energy of 200 deposited waters against a brute-force search", np.allclose(site_energy(cd["xyz"], e, pts), brute))
    # agreement groups add up, and a list against itself is all "both"
    n = CO.N_REF[p]
    b = CO.cut(CO.load_list(E, a, "scores:v0_B_h4")[p], n=n)
    G = agreement(E, p, b, acc[:n])
    new_b, new_e = int((cd["dw"][b] > MIN_SEP).sum()), int((cd["dw"][acc[:n]] > MIN_SEP).sum())
    say(f"{p}: the agreement groups add up to the new waters of each list", G["both"]["n"] + G["only the first"]["n"] == new_b and G["only the second"]["n"] <= new_e, f"{new_b} and {new_e} new waters")
    S = agreement(E, p, b, b)
    say("a list against itself: every new water is placed by both", S["only the first"]["n"] == 0 and S["only the second"]["n"] == 0 and S["both"]["n"] == new_b)
    rp = os.path.join(a.out, "energy.json")
    if os.path.exists(rp):
        res = json.load(open(rp))
        for lab, src in LISTS:  # the accuracy rows against a fresh tally
            t = CO.total({q: CO.tally(E, q, CO.cut(CO.load_list(E, a, src)[q], n=CO.N_REF[q])) for q in CI_IDS})
            if any(res["accuracy"][lab][k] != t[k] for k in CO.SUMS):
                say(f"stored accuracy row: {lab}", False)
        for name in ("deposited internal waters", "map waters"):
            B = res["bias"][name]
            say(f"stored table, {name}: the bins hold every water once", sum(r["n"] for r in B["rows"]) + B["no_point_within_1A"] == B["n"], f"{B['n']:,} waters")
            tot = {lab: sum(r["found"][lab] for r in B["rows"]) for lab in res["accuracy"]}
            key = "found" if name.startswith("deposited") else "map_found"
            say(f"stored table, {name}: the found counts of the bins add up to the accuracy rows", all(tot[lab] == res["accuracy"][lab][key] for lab in tot))
        cj = os.path.join(os.path.dirname(os.path.abspath(a.out)), "cionly.json")
        if os.path.exists(cj):
            G = json.load(open(cj))["groups"]["inputs"]["models"]
            same = all(G[k]["same number placed"]["total"]["found"] == res["accuracy"][lab]["found"] for k, lab in (("no network: lowest Dowser energy first", ENERGY), ("70 inputs (Model A)", "network, 70 inputs"), ("+ all five (Model B)", "network, 75 inputs (all five physics inputs)")) if k in G)
            say("the same rows in results_cionly/cionly.json", same)
    print("SELF-CHECK", "PASSED" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run", "selfcheck"])
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--out", default="results_cionly/energy")
    a = ap.parse_args()
    {"run": cmd_run, "selfcheck": cmd_selfcheck}[a.cmd](a)
