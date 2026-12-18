#!/usr/bin/env python3
"""Two Complex I water lists read against each other.

The final list comes from networks that have Dowser's energy among their inputs. The no-energy list comes from
networks and a second stage that never see it: the 70 descriptor inputs + electrostatic potential (pdb2pqr charges),
hydrogen-bond donors, acceptors and buriedness (train.py --inputs Apdab, ci_only.py stage2 --first Apdab). Candidate
points, labels, settings and the held-out rule are those of the final list.

Written down before the no-energy second stage existed (commit f07f533), all at the same number of placed waters,
"new" = more than 2.4 A from every deposited water:
  P1  new waters that both lists place sit on a density peak more often than new waters only the final list places
      and than new waters only the no-energy list places, pooled and in at least four of five structures.
  C1  control for P1 (against "agreement only picks the final list's best-scored waters"): the final list's own
      first M new waters, M = the number of new waters both lists place, structure by structure. P1 counts as
      information added by the second list only if "both" is at least 1 point above C1, pooled.
  P2  the no-energy list finds more of the map waters at sites Dowser's energy dislikes (best Dowser energy
      within 1 A above -6 kcal/mol) than the final list.
Nothing is adopted or dropped on these; the final list stays the final list.

  run        -> <out>/independent.md, independent.json
  selfcheck  made-up lists, sums, ties to the other result files and to the two water lists; a broken copy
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
import energy_input as EI  # noqa: E402
from evaluate import MATCH_R  # noqa: E402
from followup import MIN_SEP, ens_p  # noqa: E402
from train import CI_IDS  # noqa: E402

FINAL, NOEN = "final list (75 inputs, first and second stage)", "no-energy list (70 + 4 inputs, first and second stage)"
FINAL_SRC, NOEN_SRC = "stage2:stage2_v2_rest", "stage2:stage2_v2-Apdab_rest"
LISTS = [(EI.ENERGY, "energy:"), ("70 inputs alone, first stage", "scores:v2_A_h4"), ("no-energy first stage (70 + 4 inputs)", "scores:v2_Apdab_h4"), (NOEN, NOEN_SRC),
         ("control: no-energy second stage trained on shuffled labels", "stage2:stage2_v2-Apdab_rest_shuffled"), ("final first stage (75 inputs)", "scores:v2_B_h4"), (FINAL, FINAL_SRC)]
GROUPS = ["both lists", "only the final list", "only the no-energy list"]
C1 = "control: the final list's own first M new waters"
C1N = "the no-energy list's own first M new waters"
QUARTERS = ["first quarter (best scored)", "second quarter", "third quarter", "last quarter"]
APART = ["within 1 Å of one of the other list's first N waters (the same water)", "1–2.4 Å from one of them (the same site, another grid point)",
         "within 1 Å of a water further down the other list (below the cut)", "1–2.4 Å from a water further down the other list", "no water of the whole other list within 2.4 Å"]
REFITS = "the final list against a second set of five refits of its own second stage"
REFITS_SRC = "stage2:stage2_v2_rest_s5"


def partner(xa, xb):
    """for each water of list a: does list b place a water within 1 A (CO.PARTNER_R)?"""
    return cKDTree(xb).query(xa)[0] <= CO.PARTNER_R if len(xa) and len(xb) else np.zeros(len(xa), bool)


def split_xyz(xa, xb):
    """which waters of list a have a water of list b within 1 A, and which of b have one of a.
    Waters of one list are 2.4 A apart, so a water has at most one partner and the two counts are equal"""
    return partner(xa, xb), partner(xb, xa)


def apart(xyz, a, b_cut, b_all):
    """how far each water of list a (cut to N) is from list b: one class of APART per water, counted"""
    d_cut, d_all = cKDTree(xyz[b_cut]).query(xyz[a])[0], cKDTree(xyz[b_all]).query(xyz[a])[0]
    k = np.where(d_cut <= CO.PARTNER_R, 0, np.where(d_cut <= MIN_SEP, 1, np.where(d_all <= CO.PARTNER_R, 2, np.where(d_all <= MIN_SEP, 3, 4))))
    return np.bincount(k, minlength=len(APART))


def split_lists(E, pid, a, b):
    """indices of list a with a water of list b within 1 A, the rest of a, the rest of b"""
    xyz = E.cand[pid]["xyz"]
    in_b, in_a = split_xyz(xyz[a], xyz[b])
    return dict(zip(GROUPS, (a[in_b], a[~in_b], b[~in_a])))


def new_stats(E, pid, idx):
    """the new waters among the placed waters idx: number, on a free density peak, where another structure models a water, neither; and what the matched chance level needs"""
    cd, s = E.cand[pid], E.S[pid]
    idx = idx[cd["dw"][idx] > MIN_SEP]
    x = cd["xyz"][idx]
    pk = E.peak(pid, x) >= E.h_min if len(x) else np.zeros(0, bool)
    ot = E.other(pid, x) if len(x) else np.zeros(0, bool)
    return {"n": int(len(idx)), "peak": int(pk.sum()), "other": int(ot.sum()), "neither": int((~pk & ~ot).sum()), "d": s["heavy_tree"].query(x)[0] if len(x) else np.zeros(0), "hit": pk}


def pooled(E, by):
    """per-structure new_stats -> pooled counts and the chance level of the density column, matched on the distance to the protein"""
    out = {k: sum(by[p][k] for p in CI_IDS) for k in ("n", "peak", "other", "neither")}
    ch = [(EI.matched_chance(E, p, by[p]["d"], by[p]["hit"]), by[p]["n"]) for p in CI_IDS if by[p]["n"]]
    out["chance"] = float(sum(c * w for c, w in ch) / sum(w for _, w in ch)) if ch else float("nan")
    out["by_structure"] = {p: {k: by[p][k] for k in ("n", "peak")} for p in CI_IDS}
    return out


def found_split(E, pid, a, b, pts):
    xyz = E.cand[pid]["xyz"]
    fa, fb = EI.found(xyz[a], pts), EI.found(xyz[b], pts)
    return {"both lists": int((fa & fb).sum()), "only the final list": int((fa & ~fb).sum()), "only the no-energy list": int((~fa & fb).sum()), "neither": int((~fa & ~fb).sum())}


def by_rank(E, pid, new, partner):
    """the new waters of a list in its own order, cut into four quarters; in each: how many have a partner in the other list and how many of those sit
    on a density peak, and the same for those without a partner"""
    pk = E.peak(pid, E.cand[pid]["xyz"][new]) >= E.h_min if len(new) else np.zeros(0, bool)
    out = []
    for q in np.array_split(np.arange(len(new)), len(QUARTERS)):
        out.append({"both_n": int(partner[q].sum()), "both_peak": int(pk[q][partner[q]].sum()), "only_n": int((~partner[q]).sum()), "only_peak": int(pk[q][~partner[q]].sum())})
    return out


def cmd_run(a):
    E = CO.Evidence(a.work, a.features)
    N = dict(CO.N_REF)
    en = {p: np.load(os.path.join(a.features, f"{p}_candidates.npz"))["phys"][:, 0].astype(np.float64) for p in CI_IDS}
    L = {lab: CO.load_list(E, a, src) for lab, src in LISTS if CO.there(a, src)}
    short = {lab: {p: len(L[lab][p][0]) for p in CI_IDS if len(L[lab][p][0]) < N[p]} for lab in L}
    assert not any(short.values()), f"a list is shorter than the common number of placed waters: {short}"
    C = {lab: {p: CO.cut(L[lab][p], n=N[p]) for p in CI_IDS} for lab in L}
    res = {"placed": sum(N.values()), "placed_by_structure": N, "lists": {lab: src for lab, src in LISTS if lab in L}, "bins": EI.BIN_NAMES,
           "list_lengths": {lab: {p: int(len(L[lab][p][0])) for p in CI_IDS} for lab in (FINAL, NOEN)}}
    # 1. accuracy at the same number of placed waters
    res["accuracy"] = {lab: CO.total({p: CO.tally(E, p, C[lab][p]) for p in CI_IDS}) for lab in C}
    res["accuracy_by_structure"] = {lab: {p: {k: v for k, v in CO.tally(E, p, C[lab][p]).items() if k in ("found", "n_int", "map_found", "n_map")} for p in CI_IDS} for lab in (FINAL, NOEN)}
    # 2. how close each list is to Dowser energy alone
    xe = {p: E.cand[p]["xyz"][C[EI.ENERGY][p]] for p in CI_IDS}
    res["near_energy_list"] = {lab: 100.0 * sum(int(EI.found(xe[p], E.cand[p]["xyz"][C[lab][p]]).sum()) for p in CI_IDS) / sum(N.values()) for lab in C if lab != EI.ENERGY}
    res["rank_corr_favourable"] = {}
    from scipy.stats import spearmanr
    for lab, src in LISTS:
        if src.startswith("scores:") and lab in L:
            z = np.load(os.path.join(a.work, "scores", src.split(":")[1] + ".npz"))
            res["rank_corr_favourable"][lab] = float(np.mean([spearmanr(ens_p(z[p])[en[p] <= EI.FAV], -en[p][en[p] <= EI.FAV]).correlation for p in CI_IDS]))
    # 3. agreement of the two lists
    G = {p: split_lists(E, p, C[FINAL][p], C[NOEN][p]) for p in CI_IDS}
    res["placed_split"] = {g: sum(int(len(G[p][g])) for p in CI_IDS) for g in GROUPS}
    res["placed_split_by_structure"] = {p: {g: int(len(G[p][g])) for g in GROUPS} for p in CI_IDS}
    res["found_split"] = {name: {k: sum(found_split(E, p, C[FINAL][p], C[NOEN][p], pts(p))[k] for p in CI_IDS) for k in GROUPS + ["neither"]}
                          for name, pts in (("deposited internal waters", lambda p: E.cand[p]["pos"]), ("map waters", lambda p: E.S[p]["map_waters"]))}
    pairs = [("the final list's waters, against the no-energy list", FINAL, L[NOEN]), ("the no-energy list's waters, against the final list", NOEN, L[FINAL])]
    pairs += [(REFITS, FINAL, CO.load_list(E, a, REFITS_SRC))] if CO.there(a, REFITS_SRC) else []
    res["apart"] = {name: np.sum([apart(E.cand[p]["xyz"], C[lab][p], CO.cut(other[p], n=N[p]), other[p][0]) for p in CI_IDS], 0).tolist() for name, lab, other in pairs}
    # the cross column of the water lists covers the whole lists (every water placed at p >= 0.5), not the first N
    whole = {lab: {p: CO.cut(L[lab][p], t=0.5) for p in CI_IDS} for lab in (FINAL, NOEN)}
    res["whole_lists"] = {lab: {"placed": sum(len(whole[lab][p]) for p in CI_IDS),
                                "with_partner": sum(int(partner(E.cand[p]["xyz"][whole[lab][p]], E.cand[p]["xyz"][whole[other][p]]).sum()) for p in CI_IDS)} for lab, other in ((FINAL, NOEN), (NOEN, FINAL))}
    S = {g: {p: new_stats(E, p, G[p][g]) for p in CI_IDS} for g in GROUPS}
    m_both = {p: S["both lists"][p]["n"] for p in CI_IDS}
    new_of = lambda lab, p: C[lab][p][E.cand[p]["dw"][C[lab][p]] > MIN_SEP]  # noqa: E731  in the list's own order
    S[C1] = {p: new_stats(E, p, new_of(FINAL, p)[:m_both[p]]) for p in CI_IDS}
    S[C1N] = {p: new_stats(E, p, new_of(NOEN, p)[:m_both[p]]) for p in CI_IDS}
    S["all new waters of the final list"] = {p: new_stats(E, p, C[FINAL][p]) for p in CI_IDS}
    S["all new waters of the no-energy list"] = {p: new_stats(E, p, C[NOEN][p]) for p in CI_IDS}
    res["new_waters"] = {g: pooled(E, S[g]) for g in S}
    sh = lambda g, p=None: (lambda r: 100.0 * r["peak"] / r["n"] if r["n"] else float("nan"))(res["new_waters"][g] if p is None else res["new_waters"][g]["by_structure"][p])  # noqa: E731
    res["P1"] = {"both": sh("both lists"), "only_final": sh("only the final list"), "only_no_energy": sh("only the no-energy list"),
                 "structures_both_above_only_final": [p for p in CI_IDS if sh("both lists", p) > sh("only the final list", p)],
                 "structures_both_above_only_no_energy": [p for p in CI_IDS if sh("both lists", p) > sh("only the no-energy list", p)]}
    res["P1"]["holds"] = bool(res["P1"]["both"] > res["P1"]["only_final"] and res["P1"]["both"] > res["P1"]["only_no_energy"]
                              and len(res["P1"]["structures_both_above_only_final"]) >= 4 and len(res["P1"]["structures_both_above_only_no_energy"]) >= 4)
    res["C1"] = {"both": sh("both lists"), "control": sh(C1), "difference": sh("both lists") - sh(C1), "by_structure": {p: sh("both lists", p) - sh(C1, p) for p in CI_IDS}}
    res["C1"]["adds_information"] = bool(res["C1"]["difference"] >= 1.0)
    # not written down beforehand: at the same place in the list's own order, does a partner in the other list still tell something?
    res["by_rank"] = {}
    for lab, other in ((FINAL, NOEN), (NOEN, FINAL)):
        Q = {}
        for p in CI_IDS:
            new = new_of(lab, p)
            Q[p] = by_rank(E, p, new, partner(E.cand[p]["xyz"][new], E.cand[p]["xyz"][C[other][p]]))
        res["by_rank"][lab] = {"rows": [{k: sum(Q[p][i][k] for p in CI_IDS) for k in Q[CI_IDS[0]][i]} for i in range(len(QUARTERS))],
                               "structures_both_above_only": [sum(1 for p in CI_IDS if Q[p][i]["both_n"] and Q[p][i]["only_n"] and Q[p][i]["both_peak"] / Q[p][i]["both_n"] > Q[p][i]["only_peak"] / Q[p][i]["only_n"])
                                                              for i in range(len(QUARTERS))]}
    # 4. bias: waters by site energy, found by each list
    res["bias"] = {}
    for name, pts_of in (("deposited internal waters", lambda p: E.cand[p]["pos"]), ("map waters", lambda p: E.S[p]["map_waters"])):
        se = {p: EI.site_energy(E.cand[p]["xyz"], en[p], pts_of(p)) for p in CI_IDS}
        fd = {lab: {p: EI.found(E.cand[p]["xyz"][C[lab][p]], pts_of(p)) for p in CI_IDS} for lab in (FINAL, NOEN)}
        rows = []
        for lo, hi in EI.BINS:
            m = {p: (se[p] > lo) & (se[p] <= hi) for p in CI_IDS}
            rows.append({"n": sum(int(m[p].sum()) for p in CI_IDS), "found": {lab: sum(int(fd[lab][p][m[p]].sum()) for p in CI_IDS) for lab in fd},
                         "by_structure": {p: {"n": int(m[p].sum()), FINAL: int(fd[FINAL][p][m[p]].sum()), NOEN: int(fd[NOEN][p][m[p]].sum())} for p in CI_IDS}})
        res["bias"][name] = {"n": sum(len(se[p]) for p in CI_IDS), "rows": rows}
    poor = res["bias"]["map waters"]["rows"][-1]
    res["P2"] = {"n": poor["n"], "final": poor["found"][FINAL], "no_energy": poor["found"][NOEN], "holds": bool(poor["found"][NOEN] > poor["found"][FINAL]),
                 "structures_no_energy_above_final": [p for p in CI_IDS if poor["by_structure"][p][NOEN] > poor["by_structure"][p][FINAL]]}
    os.makedirs(a.out, exist_ok=True)
    json.dump(res, open(os.path.join(a.out, "independent.json"), "w"), indent=1)
    write_md(a, res)


def write_md(a, res):
    pc = lambda x, n: f"{100 * x / n:.1f}%" if n else "–"  # noqa: E731
    A, NW = res["accuracy"], res["new_waters"]
    L = ["# Two water lists: with and without Dowser's energy", "",
         f"The final list comes from networks that have Dowser's energy among their inputs. The no-energy list comes from networks and a second stage that never see it "
         f"(the 70 descriptor inputs, electrostatic potential, hydrogen-bond donors, acceptors, buriedness). Same candidate points, labels, settings and held-out rule. "
         f"Every list is cut to the same number of placed waters, structure by structure ({res['placed']:,} over the five structures). "
         "\"New\" waters lie more than 2.4 Å from every deposited water. Chance: the same test on random cavity points at the same distance from the protein.", "",
         "## What it says", "", "@SAYS@", "",
         "## 1. Accuracy at the same number of placed waters", "",
         "| list | deposited internal waters found | map waters found | both sets together | new waters on a density peak (chance) | new waters where another structure has one (chance) | new waters with neither | placed waters within 1 Å of an energy-alone water |",
         "|---|---|---|---|---|---|---|---|"]
    for lab, t in A.items():
        L.append(f"| {lab} | {pc(t['found'], t['n_int'])} | {pc(t['map_found'], t['n_map'])} | {pc(t['found'] + t['map_found'], t['n_int'] + t['n_map'])} | {pc(t['new_density'], t['new'])} ({100 * t['chance_density']:.0f}%) | "
                 f"{pc(t['new_other_any'], t['new'])} ({100 * t['chance_other']:.0f}%) | {pc(t['new_none'], t['new'])} | " + (f"{res['near_energy_list'][lab]:.1f}%" if lab in res["near_energy_list"] else "–") + " |")
    L += ["", "Rank correlation of the first stage's probability with Dowser's energy among points where a water could sit (energy ≤ −6 kcal/mol): "
          + "; ".join(f"{lab} {v:.2f}" for lab, v in res["rank_corr_favourable"].items()) + ".", "",
          "By structure (deposited internal waters found, map waters found):", "", "| list | " + " | ".join(CI_IDS) + " |", "|---|" + "---|" * len(CI_IDS)]
    for lab, by in res["accuracy_by_structure"].items():
        L.append(f"| {lab} | " + " | ".join(f"{pc(by[p]['found'], by[p]['n_int'])}, {pc(by[p]['map_found'], by[p]['n_map'])}" for p in CI_IDS) + " |")
    ps, fs = res["placed_split"], res["found_split"]
    L += ["", "## 2. Where the two lists agree", "",
          f"Of the {res['placed']:,} waters of the final list, {ps['both lists']:,} ({pc(ps['both lists'], res['placed'])}) have a water of the no-energy list within 1 Å. "
          f"{ps['only the final list']:,} are placed by the final list only, {ps['only the no-energy list']:,} by the no-energy list only.", "",
          "| waters to find | found by both lists | by the final list only | by the no-energy list only | by neither |", "|---|---|---|---|---|"]
    for name, f in fs.items():
        n = sum(f.values())
        L.append(f"| {name} ({n:,}) | {f['both lists']:,} ({pc(f['both lists'], n)}) | {f['only the final list']:,} ({pc(f['only the final list'], n)}) | {f['only the no-energy list']:,} ({pc(f['only the no-energy list'], n)}) | {f['neither']:,} ({pc(f['neither'], n)}) |")
    AP, WL = res["apart"], res["whole_lists"]
    L += ["", "How far apart the lists are, water by water (each column: the first N waters of one list). The last column is a yardstick: two runs of the same method.", "",
          "| the other list's nearest water | " + " | ".join(AP) + " |", "|---|" + "---|" * len(AP)]
    L += [f"| {name} | " + " | ".join(f"{v[i]:,} ({pc(v[i], sum(v))})" for v in AP.values()) + " |" for i, name in enumerate(APART)]
    L += ["", f"The tables of this file use the first N waters of both lists. The partner columns of the water lists (`no_energy_rank`, `final_rank`) cover the whole lists: "
          f"{WL[FINAL]['with_partner']:,} of the {WL[FINAL]['placed']:,} waters of the final list and of the {WL[NOEN]['placed']:,} of the no-energy list have a partner.",
          "", "## 3. Is agreement evidence? New waters by who places them", "",
          "| new waters placed by | number | on a density peak | chance | where another structure has a water | with neither |", "|---|---|---|---|---|---|"]
    for g, r in NW.items():
        L.append(f"| {g} | {r['n']:,} | {pc(r['peak'], r['n'])} | {100 * r['chance']:.1f}% | {pc(r['other'], r['n'])} | {pc(r['neither'], r['n'])} |")
    P1, K1, P2 = res["P1"], res["C1"], res["P2"]
    L += ["", "On a density peak, by structure:", "", "| new waters placed by | " + " | ".join(CI_IDS) + " |", "|---|" + "---|" * len(CI_IDS)]
    for g in GROUPS + [C1]:
        L.append(f"| {g} | " + " | ".join(pc(NW[g]["by_structure"][p]["peak"], NW[g]["by_structure"][p]["n"]) for p in CI_IDS) + " |")
    L += ["", f"**P1** (written down beforehand: \"both\" above each \"only\" group, pooled and in at least four of five structures): {'holds' if P1['holds'] else 'does not hold'}. "
          f"Both lists {P1['both']:.1f}%, only the final list {P1['only_final']:.1f}%, only the no-energy list {P1['only_no_energy']:.1f}%; "
          f"above \"only the final list\" in {len(P1['structures_both_above_only_final'])} of 5 structures, above \"only the no-energy list\" in {len(P1['structures_both_above_only_no_energy'])} of 5.", "",
          f"**C1** (the control: is \"both\" at least 1 point above the final list's own first M new waters?): {'yes' if K1['adds_information'] else 'no'}. "
          f"Both lists {K1['both']:.1f}%, the final list's own first M {K1['control']:.1f}%, difference {K1['difference']:+.1f} points "
          f"(by structure: {', '.join(f'{p} {v:+.1f}' for p, v in K1['by_structure'].items())}).", "",
          "Not written down beforehand: the same question at the same place in the list's own order. Each list's new waters are cut into four quarters by its own order, structure by structure; "
          "in each quarter, those the other list also places are set against those it does not.", "",
          "| list | quarter of its new waters | also in the other list: number | on a density peak | not in the other list: number | on a density peak | structures (of 5) where the first share is higher |", "|---|---|---|---|---|---|---|"]
    for lab, B in res["by_rank"].items():
        L += [f"| {lab} | {qn} | {r['both_n']:,} | {pc(r['both_peak'], r['both_n'])} | {r['only_n']:,} | {pc(r['only_peak'], r['only_n'])} | {k} |" for qn, r, k in zip(QUARTERS, B["rows"], B["structures_both_above_only"])]
    L += ["", "## 4. Waters by the Dowser energy of their site", "",
          "Site energy = the lowest Dowser energy among the candidate points within 1 Å of the water (kcal/mol).", ""]
    for name, B in res["bias"].items():
        L += [f"**{name[0].upper() + name[1:]}** ({B['n']:,})", "", "| site energy | waters | found by the final list | by the no-energy list |", "|---|---|---|---|"]
        L += [f"| {bn} | {r['n']:,} | {r['found'][FINAL]:,} ({pc(r['found'][FINAL], r['n'])}) | {r['found'][NOEN]:,} ({pc(r['found'][NOEN], r['n'])}) |" for bn, r in zip(res["bins"], B["rows"])] + [""]
    L += [f"**P2** (written down beforehand: the no-energy list finds more of the map waters at sites above −6 kcal/mol than the final list): {'holds' if P2['holds'] else 'does not hold'}. "
          f"Of {P2['n']:,} such map waters the no-energy list finds {P2['no_energy']:,} ({pc(P2['no_energy'], P2['n'])}), the final list {P2['final']:,} ({pc(P2['final'], P2['n'])}); "
          f"more in {len(P2['structures_no_energy_above_final'])} of 5 structures.", ""]
    f, n, sh = A[FINAL], A[NOEN], A.get(LISTS[4][0])
    BD, BM = res["bias"]["deposited internal waters"]["rows"], res["bias"]["map waters"]["rows"]
    dep = BD[-1]
    fav = lambda B, lab: sum(r["found"][lab] for r in B[:2])  # noqa: E731  sites at or below -12 kcal/mol
    gain = {lab: [100 * r["both_peak"] / r["both_n"] - 100 * r["only_peak"] / r["only_n"] for r in res["by_rank"][lab]["rows"]] for lab in (FINAL, NOEN)}
    span = lambda v: f"{round(min(v), 1) + 0.0:.1f} to {round(max(v), 1) + 0.0:.1f}"  # noqa: E731
    stc = lambda lab: f"{min(res['by_rank'][lab]['structures_both_above_only'])} to {max(res['by_rank'][lab]['structures_both_above_only'])} of 5 structures"  # noqa: E731
    by = res["accuracy_by_structure"]
    dd = {p: 100 * by[NOEN][p]["found"] / by[NOEN][p]["n_int"] - 100 * by[FINAL][p]["found"] / by[FINAL][p]["n_int"] for p in CI_IDS}
    w = min(dd, key=dd.get)
    fsd, fsm = fs["deposited internal waters"], fs["map waters"]
    a_f, a_n = AP["the final list's waters, against the no-energy list"], AP["the no-energy list's waters, against the final list"]
    yard = (f" Two sets of refits of the final list's own second stage, on the same first stage, agree for {pc(AP[REFITS][0], sum(AP[REFITS]))} and {pc(AP[REFITS][0] + AP[REFITS][1], sum(AP[REFITS]))}: "
            "the two lists differ by more than refitting the second stage does. A retrained first stage was not tried as a yardstick." if REFITS in AP else "")
    says = [f"- **Without Dowser's energy the list is a little less accurate on deposited waters and the same on map waters.** Deposited internal waters found: {pc(n['found'], n['n_int'])} against {pc(f['found'], f['n_int'])} for the final list; "
            f"lower in {sum(v < 0 for v in dd.values())} of 5 structures, most in {w} ({pc(by[NOEN][w]['found'], by[NOEN][w]['n_int'])} against {pc(by[FINAL][w]['found'], by[FINAL][w]['n_int'])} of its {by[FINAL][w]['n_int']} waters). "
            f"{fsd['only the final list']} deposited waters are found by the final list only, {fsd['only the no-energy list']} by the no-energy list only. "
            f"Map waters found: {pc(n['map_found'], n['n_map'])} against {pc(f['map_found'], f['n_map'])} ({fsm['only the final list']} and {fsm['only the no-energy list']} found by one list only). "
            f"New waters on a density peak: {pc(n['new_density'], n['new'])} against {pc(f['new_density'], f['new'])}. The no-energy list has one set of seeds and refits, so how much of the difference is training noise is not measured."
            + (f" Its second stage trained on shuffled labels reaches {pc(sh['found'], sh['n_int'])} of deposited waters, no better than its first stage alone ({pc(A[LISTS[2][0]]['found'], n['n_int'])})." if sh else ""),
            f"- **The two lists place nearly the same sites, and often on a different grid point.** {pc(a_f[0], sum(a_f))} of the final list's waters have a water of the no-energy list within 1 Å, {pc(a_f[0] + a_f[1], sum(a_f))} within 2.4 Å.{yard} "
            f"Only {a_f[4]} of the final list's waters ({pc(a_f[4], sum(a_f))}) have no water of the whole no-energy list within 2.4 Å. So \"placed by one list only\" mostly means the same site on a neighbouring grid point, or a water below the other list's cut. "
            "An empty partner cell in the water lists does not say that the water depends on the energy input.",
            f"- **Most of the overlap with Dowser's own list is there without the energy input.** The no-energy list never saw Dowser's energy, and {res['near_energy_list'][NOEN]:.0f}% of its waters lie within 1 Å of a water "
            f"that Dowser energy alone places (final list: {res['near_energy_list'][FINAL]:.0f}%).",
            f"- **New waters both lists put on the same point are more often on a density peak (P1 holds).** Both lists {P1['both']:.1f}%, only the final list {P1['only_final']:.1f}%, only the no-energy list {P1['only_no_energy']:.1f}%, "
            "in all five structures. Since most \"only\" waters are the same site on another grid point, this is largely a contrast between sites the two lists pin to the same point and sites they pin differently.",
            f"- **For the final list, a partner says no more than its own order (C1: {'met' if K1['adds_information'] else 'not met'}).** The final list's own first M new waters do "
            f"{'worse' if K1['difference'] > 0 else 'better'} ({K1['control']:.1f}% on a peak against {K1['both']:.1f}%). At the same place in the final list's order, a partner in the no-energy list adds "
            f"{span(gain[FINAL])} points by quarter of the list, in {stc(FINAL)}: nothing clear. The other way round it does tell something: at the same place in the no-energy list's order, a partner in the final list adds "
            f"{span(gain[NOEN])} points, in {stc(NOEN)}. The quarter table was not written down beforehand.",
            f"- **The no-energy list finds more waters at sites Dowser's energy dislikes (P2 holds) and fewer at sites it likes.** Map waters at sites above −6 kcal/mol: {P2['no_energy']} against {P2['final']} of {P2['n']:,}, "
            f"more in {len(P2['structures_no_energy_above_final'])} of 5 structures. Deposited internal waters at such sites: {dep['found'][NOEN]} against {dep['found'][FINAL]} of {dep['n']}. "
            f"At sites at or below −12 kcal/mol it finds fewer: {fav(BM, NOEN):,} against {fav(BM, FINAL):,} map waters and {fav(BD, NOEN):,} against {fav(BD, FINAL):,} deposited waters.",
            "- **What the two lists share.** The candidate points, the labels (experimental waters, cleaned with other structures' waters and map peaks), the four other physics inputs and all settings. "
            "Three choices were made earlier on these five structures with models that had the energy input: which cleaned labels to use, what the second stage is trained to tell apart, and the number of placed waters. "
            "The lists differ in the energy input only, so they are not two independent methods."]
    L[L.index("@SAYS@")] = "\n".join(says)
    open(os.path.join(a.out, "independent.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def cmd_selfcheck(a):
    ok = True

    def say(name, good, detail=""):
        nonlocal ok
        ok &= bool(good)
        print(("PASS  " if good else "FAIL  ") + name + (f": {detail}" if detail else ""), flush=True)

    # made-up lists
    rng = np.random.default_rng(0)
    xa = rng.uniform(0, 60, (300, 3))
    ia, ib = split_xyz(xa, xa)
    say("a list against itself: every water is placed by both", ia.all() and ib.all())
    ia, ib = split_xyz(xa, xa + np.array([0.6, 0.0, 0.0]))
    say("a list against a copy moved by 0.6 A: every water is placed by both", ia.all() and ib.all())
    xb = np.vstack([xa[:100] + 0.3, rng.uniform(100, 160, (50, 3))])
    ia, ib = split_xyz(xa, xb)
    say("made-up lists: 100 shared waters, 200 only in the first, 50 only in the second", (int(ia.sum()), int((~ia).sum()), int((~ib).sum())) == (100, 200, 50))
    grid = np.array([[0.0, 0, 0], [10, 0, 0], [20, 0, 0], [30, 0, 0], [40, 0, 0], [0.5, 0, 0], [12, 0, 0], [20, 1, 0], [32, 0, 0], [90, 0, 0]])
    got = apart(grid, np.arange(5), np.array([5, 6]), np.array([5, 6, 7, 8, 9])).tolist()
    say("made-up lists, distance classes: one water 0.5 A from the other list's cut, one 2 A from it, one exactly 1.0 A and one 2 A from waters below the cut, one far from all", got == [1, 1, 1, 1, 1], str(got))
    # stored results
    res = json.load(open(os.path.join(a.out, "independent.json")))
    E = CO.Evidence(a.work, a.features)
    N = res["placed_by_structure"]
    Lf, Ln = CO.load_list(E, a, FINAL_SRC), CO.load_list(E, a, NOEN_SRC)
    Cf, Cn = {p: CO.cut(Lf[p], n=N[p]) for p in CI_IDS}, {p: CO.cut(Ln[p], n=N[p]) for p in CI_IDS}
    ps = res["placed_split"]
    say("both + only the final list = the final list; the no-energy list's waters with a partner are as many as the final list's", ps["both lists"] + ps["only the final list"] == res["placed"]
        and res["placed"] - ps["only the no-energy list"] == ps["both lists"], f"{ps}")
    for name, f in res["found_split"].items():
        t = res["accuracy"][FINAL]
        n, got = (t["n_int"], t["found"]) if name.startswith("deposited") else (t["n_map"], t["map_found"])
        t2 = res["accuracy"][NOEN]
        got2 = t2["found"] if name.startswith("deposited") else t2["map_found"]
        say(f"{name}: the four groups hold every water once and add up to what each list finds", sum(f.values()) == n and f["both lists"] + f["only the final list"] == got
            and f["both lists"] + f["only the no-energy list"] == got2)
    AP, WL = res["apart"], res["whole_lists"]
    a_f, a_n = AP["the final list's waters, against the no-energy list"], AP["the no-energy list's waters, against the final list"]
    say("distance classes: every water of each list is in one class, and the first class is the waters both lists place", all(sum(v) == res["placed"] for v in AP.values()) and a_f[0] == a_n[0] == ps["both lists"],
        f"{a_f} and {a_n}")
    say("whole lists: as many waters with a partner from either side", WL[FINAL]["with_partner"] == WL[NOEN]["with_partner"], f"{WL[FINAL]['with_partner']:,} of {WL[FINAL]['placed']:,} and of {WL[NOEN]['placed']:,}")
    NW = res["new_waters"]
    say("new waters: both + only the final list = all new waters of the final list", NW["both lists"]["n"] + NW["only the final list"]["n"] == NW["all new waters of the final list"]["n"]
        and NW["both lists"]["peak"] + NW["only the final list"]["peak"] == NW["all new waters of the final list"]["peak"])
    say("the control has as many new waters as both lists place", NW[C1]["n"] == NW["both lists"]["n"] and NW[C1N]["n"] == NW["both lists"]["n"])
    for name, B in res["bias"].items():
        t = res["accuracy"][FINAL]
        n, got = (t["n_int"], t["found"]) if name.startswith("deposited") else (t["n_map"], t["map_found"])
        t2 = res["accuracy"][NOEN]
        got2 = t2["found"] if name.startswith("deposited") else t2["map_found"]
        say(f"site-energy bins, {name}: a found water has a candidate point within 1 A, so the bins hold every found water of each list", sum(r["n"] for r in B["rows"]) <= n
            and sum(r["found"][FINAL] for r in B["rows"]) == got and sum(r["found"][NOEN] for r in B["rows"]) == got2,
            f"{sum(r['n'] for r in B['rows']):,} of {n:,} waters in a bin; found {sum(r['found'][FINAL] for r in B['rows']):,} and {sum(r['found'][NOEN] for r in B['rows']):,}")
    # the quarters are a second count of the groups: a list's new waters without a partner are its "only" group
    # (new waters with a partner are counted from the final list's side in the table; a partner of a new water can itself lie beside a deposited water)
    for lab, tot, only in ((FINAL, "all new waters of the final list", "only the final list"), (NOEN, "all new waters of the no-energy list", "only the no-energy list")):
        rows = res["by_rank"][lab]["rows"]
        say(f"quarters of the new waters, {lab.split(' (')[0]}: they add up to all its new waters, to those on a peak and to its \"only\" group",
            sum(r["both_n"] + r["only_n"] for r in rows) == NW[tot]["n"] and sum(r["both_peak"] + r["only_peak"] for r in rows) == NW[tot]["peak"]
            and (sum(r["only_n"] for r in rows), sum(r["only_peak"] for r in rows)) == (NW[only]["n"], NW[only]["peak"]),
            f"{sum(r['only_n'] for r in rows):,} without a partner, {sum(r['both_n'] for r in rows):,} with")
    # ties to the other result files
    cj = json.load(open(os.path.join(os.path.dirname(a.out), "cionly.json")))
    fin = cj["groups"][cj["final"][0]]["models"][cj["final"][1]]["same number placed"]["total"]
    say("the final list's row equals the one in results_cionly/cionly.json", all(res["accuracy"][FINAL][k] == fin[k] for k in ("found", "map_found", "new", "new_density")),
        str({k: (res["accuracy"][FINAL][k], fin[k]) for k in ("found", "map_found", "new", "new_density")}))
    ej = json.load(open(os.path.join(os.path.dirname(a.out), "energy", "energy.json")))
    efin = next(lab for lab in ej["accuracy"] if lab.startswith("final list"))
    say("map waters by site energy found by the final list equal those in results_cionly/energy/energy.json",
        [r["found"][FINAL] for r in res["bias"]["map waters"]["rows"]] == [r["found"][efin] for r in ej["bias"]["map waters"]["rows"]])
    # ties to the two water lists (written by ci_only.py waters, another code path)
    wd = os.path.join(os.path.dirname(a.out), "waters")
    for fn, col, key, other, lab, ap in (("complex1_waters.csv", "no_energy_rank", "both lists", "only the final list", FINAL, a_f), ("complex1_waters_no_energy.csv", "final_rank", None, "only the no-energy list", NOEN, a_n)):
        every = list(csv.DictReader(open(os.path.join(wd, fn))))
        dcol = col.replace("_rank", "_dist")
        say(f"{fn}: the whole list, its waters with a partner, and a partner exactly where the other list's nearest water is within 1 A",
            (len(every), sum(1 for r in every if r[col])) == (WL[lab]["placed"], WL[lab]["with_partner"]) and all(bool(r[col]) == (float(r[dcol]) <= 1.0) for r in every),
            f"{len(every):,} rows, {sum(1 for r in every if r[col]):,} with a partner")
        rows = [r for r in every if int(r["rank"]) <= N[r["structure"]]]
        far = sum(1 for r in rows if float(r[dcol]) > MIN_SEP)
        say(f"{fn}: waters of the first N with no water of the whole other list within 2.4 A, as in the distance table", far == ap[4], f"{far:,}")
        both = sum(1 for r in rows if r[col] and int(r[col]) <= N[r["structure"]])
        say(f"{fn}: rows of the first N waters with a partner among the other list's first N", both == ps["both lists"] and len(rows) - both == ps[other], f"{both:,} with, {len(rows) - both:,} without")
        if key:
            new = [r for r in rows if r["class"].startswith("new")]
            nb = [r for r in new if r[col] and int(r[col]) <= N[r["structure"]]]
            say(f"{fn}: new waters both lists place, and how many are on a density peak, as in the table", (len(nb), sum(int(r["density_peak"]) for r in nb)) == (NW["both lists"]["n"], NW["both lists"]["peak"]),
                f"{len(nb):,} new waters, {sum(int(r['density_peak']) for r in nb):,} on a peak")
            ctl = sum(int(r["density_peak"]) for p in CI_IDS for r in [r for r in new if r["structure"] == p][:NW["both lists"]["by_structure"][p]["n"]])
            say(f"{fn}: the control (the list's own first M new waters) recounted from the file", ctl == NW[C1]["peak"], f"{ctl:,} on a peak")
    # the no-energy list's numbers that no other result file holds, recounted from its water list (coordinates as written to the file)
    rows = [r for r in csv.DictReader(open(os.path.join(wd, "complex1_waters_no_energy.csv"))) if int(r["rank"]) <= N[r["structure"]]]
    only = [r for r in rows if r["class"].startswith("new") and not (r["final_rank"] and int(r["final_rank"]) <= N[r["structure"]])]
    say("complex1_waters_no_energy.csv: new waters only the no-energy list places, and how many are on a density peak, as in the table",
        (len(only), sum(int(r["density_peak"]) for r in only)) == (NW["only the no-energy list"]["n"], NW["only the no-energy list"]["peak"]), f"{len(only):,} new waters, {sum(int(r['density_peak']) for r in only):,} on a peak")
    poor = 0
    for p in CI_IDS:
        en = np.load(os.path.join(a.features, f"{p}_candidates.npz"))["phys"][:, 0].astype(np.float64)
        mw = E.S[p]["map_waters"]
        xw = np.array([[float(r[c]) for c in "xyz"] for r in rows if r["structure"] == p])
        poor += int((EI.found(xw, mw) & (EI.site_energy(E.cand[p]["xyz"], en, mw) > EI.BINS[-1][0])).sum())
    say("complex1_waters_no_energy.csv: map waters at sites above -6 kcal/mol found by the no-energy list (P2), recounted from the file", poor == res["P2"]["no_energy"], f"{poor:,}")
    # broken copy: the no-energy list moved by 1.5 A agrees with nothing
    p = "6YJ4"
    xyz = E.cand[p]["xyz"]
    ia, _ = split_xyz(xyz[Cf[p]], xyz[Cn[p]])
    ja, _ = split_xyz(xyz[Cf[p]], xyz[Cn[p]] + np.array([0.0, 1.5, 0.0]))
    say(f"{p}: the split recomputed from the stored lists", int(ia.sum()) == res["placed_split_by_structure"][p]["both lists"], f"{int(ia.sum()):,} placed by both")
    say("broken copy caught: against the no-energy list moved by 1.5 A far fewer waters are placed by both", ja.sum() < 0.2 * ia.sum(), f"{int(ja.sum()):,} against {int(ia.sum()):,}")
    moved = np.vstack([xyz, xyz[Cn[p]] + np.array([0.0, 1.5, 0.0])])
    k = apart(moved, Cf[p], np.arange(len(xyz), len(moved)), np.arange(len(xyz), len(moved)))
    say("broken copy caught: the distance classes of the moved list differ from the stored ones", k[0] < 0.2 * ia.sum() and k[1] > k[0], str(k.tolist()))
    print("SELF-CHECK", "PASSED" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run", "selfcheck"])
    ap.add_argument("--out", default="results_cionly/independent")
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--cache", default="data/followup")
    a = ap.parse_args()
    {"run": cmd_run, "selfcheck": cmd_selfcheck}[a.cmd](a)
