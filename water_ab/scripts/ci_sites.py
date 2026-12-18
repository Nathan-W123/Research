#!/usr/bin/env python3
"""The final Complex-I-only water list in the layout that sites.py, candidates.py and wires.py read.

Those three scripts were written for the list of waterlist2.py (networks trained on X-ray proteins, EARLIER.md). They
read a folder with complex1_waters.csv, waters.json and <ID>_waters.pdb, and need columns the Complex-I-only list
(results_cionly/waters, `ci_only.py waters`) does not carry: tier, q, own_water, peak_height, n_polar_3.5.

  compat   writes that folder (default data/cionly/sites_list) for the final list: the same waters in the same order,
           each row made by the older list's own row builder (waterlist2.Site.rows) from the Complex-I-only scores
           (first stage: data/cionly/scores/v2_B_h4.npz; second stage: data/cionly/stage2_v2_rest.npz).
           Tiers follow the older rule unchanged: the sizes of tiers A to D are the numbers of waters the first-stage
           list (order p, 2.4 A apart) places in the p bands 0.999-1, 0.99-0.999, 0.9-0.99, 0.5-0.9, and the pooled
           order q x p is cut at those sizes. p is overconfident (README), so a tier is a part of the order, not a
           probability band.
  check    the folder holds the published list's waters, one for one: structure, rank, coordinates, p, score and the
           distance to the deposited water agree in every row. The evidence columns are the older list's and follow
           two rules that are not the published list's (the three scripts and their chance levels were built on them):
             density_peak      for a deposited water the older rule counts the water's own peak, the published list
                               only peaks no deposited water owns. For every other water the two columns agree.
             other_structures  the older rule carries the point into the other structure and looks for a water there
                               (fit and room tested for the point); the published list carries the other structure's
                               waters here (fit and room tested for the water). The two answers differ for some
                               waters, so some new waters with no density peak are "new: other structure" in one
                               list and "new: no evidence" in the other. check counts those rows, allows no other
                               disagreement, and `compat` measures the cause of each and lists them in
                               class_differences.csv.
           --tamper: broken copies (a row moved, a score changed, a class changed, a tier moved) must be rejected.
           --rebuild: the rows are built again from the stored scores and must agree in every column. Without it the
                     columns q, own_water, peak_height and n_polar_3.5 are not checked, and check says so.

  note     prints the paragraph about the list that sites.py, candidates.py and wires.py put under their first
           paragraph (--list-note).

compat also writes a short page with the tiers and the tie to the published list to results_cionly/sites_list
(list.md, list.json, class_differences.csv); the list itself (17,387 rows, five PDB files) stays in data/.

`parts()` gives the candidate points with the Complex-I-only first stage in the layout of followup.load_part; sites.py
uses it (argument --ci-scores) for its room test and its random-order lists.
"""
import argparse
import csv
import json
import os
import sys
import tempfile
import textwrap

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from train import CI_IDS  # noqa: E402

# the older list's evidence classes -> the classes of the Complex-I-only list (ci_only.CLASSES)
CLASS_OF = {"own model": "deposited", "beside a modelled water": "beside a deposited water", "new: other structure + density peak": "new: density peak",
            "new: density peak": "new: density peak", "new: other structure": "new: other structure", "new: no support": "new: no evidence"}
LABEL = "trained on Complex I only: each structure by networks and a second stage that never saw it"
SAME = ["structure", "rank", "x", "y", "z", "p", "score", "dist", "nearest_residue", "dist_nearest_atom"]  # must agree with the published list in every row
SWAP = {"new: other structure", "new: no evidence"}  # the only two classes a water may change between (the two carry-over rules)
TOL = 6e-5   # p and score: the published list has four decimals, this one six, so 5e-5 is the largest honest difference
NEAR = 0.25  # A beyond the 1 A limit that still counts as "near the limit" when the two carry-over rules are compared
CAUSES = {"near": f"the other rule's distance is 1.0 to {1 + NEAR:g} A (near the limit)",
          "no_fit": "older rule no: no local fit from the place into the other structure",
          "no_room": "older rule no: the place fits but has no room in the other structure",
          "not_carried": "older rule yes: no carried water of that structure within 2.4 A here (its water was not kept by the fit-and-room test in this direction, or landed further away)",
          "other": "other (the other rule's distance is further from the limit)"}


def parts(features, scores):
    """per structure: the candidate points with the probabilities of the five Complex-I-only networks, in the layout of followup.load_part"""
    z = np.load(scores)
    out = []
    for pid in CI_IDS:
        c = np.load(os.path.join(features, f"{pid}_candidates.npz"))
        assert z[pid].shape[1] == len(c["xyz"]), f"{pid}: {scores} was not made for these candidate points"
        out.append({"pid": pid, "fold": pid, "xyz": c["xyz"].astype(np.float64), "E": c["phys"][:, 0].astype(np.float64), "water": c["water_xyz"], "pos": c["pos_xyz"],
                    "m": z[pid]})
    return out


def build(a):
    """rows of the first-stage list (order p) and of the final list (order q x p) in the older layout, tiers filled in"""
    import waterlist as WL
    import waterlist2 as W2
    import xstruct as XS
    import sites as SI
    from followup import MIN_SEP, place, tally
    h_min = json.load(open(os.path.join(a.map_results, "mapcheck.json")))["settings"]["H_MIN"]
    hj = json.load(open(os.path.join(a.ci_results, "cionly.json")))["h_min"]
    assert abs(h_min - hj) < 1e-9, f"peak-height cut {h_min} of the map check is not the Complex-I-only list's ({hj})"
    X = XS.Complexes(a.ci_dir)
    S2 = np.load(a.stage2)
    sites = {c["pid"]: W2.Site(a, X, c) for c in parts(a.features, a.scores)}
    ref, rows, tl_ref, tl, tl_rnd = [], [], {}, {}, [{} for _ in range(SI.N_RANDOM)]
    for pid, S in sites.items():
        S.h_min = h_min
        p = S.p
        acc = place(S.c, p, nms=MIN_SEP)
        ref += S.rows(acc, p[acc].astype(np.float64), p, np.ones(len(acc)), h_min)
        tl_ref[pid] = tally(S.c, acc)
        pool, q = S2[f"{pid}|pool"], S2[f"{pid}|q"].astype(np.float64)
        assert np.array_equal(pool, np.flatnonzero(p >= 0.5)), f"{pid}: the second stage was not made for these first-stage scores"
        acc, score, qq = W2.second_order(S.c, p, pool, q)
        assert np.array_equal(acc, S2[f"{pid}|i"]) and np.allclose(score, S2[f"{pid}|s"], atol=1e-9), f"{pid}: the stored list is not q x p of the stored scores"
        rows += S.rows(acc, score, p, qq, h_min)
        tl[pid] = tally(S.c, acc)
        for j in range(SI.N_RANDOM):  # the same p >= 0.5 points placed in a random order: what the order adds
            tl_rnd[j][pid] = tally(S.c, SI.random_acc(S.c, pid, j))
        print(pid, "first-stage list", tl_ref[pid]["placed"], "final list", tl[pid]["placed"], flush=True)
    for r in ref:
        r["tier"] = WL.tier_of(float(r["_score"]))
    sizes = [sum(r["tier"] == t for r in ref) for t in "ABCD"]
    cut = W2.cutoffs([r["_score"] for r in rows], sizes)
    for r in rows:
        r["tier"] = W2.tier_of(r["_score"], cut)
    return sites, ref, rows, {"first-stage list": found(tl_ref), "final list": found(tl), "random order": [found(t) for t in tl_rnd]}, tl_ref, tl, h_min, sizes, cut


def found(tl):
    """deposited internal waters with a placed water within 1 A, over the structures"""
    n, k = sum(t["n_pos"] for t in tl.values()), sum(t["rec"] for t in tl.values())
    return {"placed": sum(t["placed"] for t in tl.values()), "found": k, "n_internal": n, "found_pct": 100.0 * k / n}


def causes(ci_dir, evidence, rows, pub):
    """why the two carry-over rules give another yes/no for a water -> {row index: key of CAUSES}.
    Older rule (this list): the place is carried into the other structure; yes if it fits, has room and a water lies within 1 A there.
    Published rule: the other structure's waters are carried here (kept where they fit and have room); yes if one lies within 1 A.
    Where several structures are on the yes side the first cause that applies counts, in the order near, no_room, no_fit, other."""
    from scipy.spatial import cKDTree
    import xstruct as XS
    from evaluate import MATCH_R
    from followup import MIN_SEP
    X, E, out = XS.Complexes(ci_dir), np.load(evidence), {}
    for a_ in CI_IDS:
        idx = [i for i, (r, s) in enumerate(zip(rows, pub)) if r["structure"] == a_ and bool(r["other_structures"].split()) != bool(s["other_structures"].split())]
        if not idx:
            continue
        pts = np.array([[float(rows[i][k]) for k in "xyz"] for i in idx])
        info = {}
        for b in CI_IDS:
            if b != a_:
                ok, dw, _, _, fitted = XS.carry(X.S[a_], X.S[b], X.map[(a_, b)], pts, X.tree[a_])
                car = E[f"{a_}|from_{b}"]
                info[b] = (ok, fitted, dw, cKDTree(car).query(pts)[0] if len(car) else np.full(len(pts), np.inf))
        for k, i in enumerate(idx):
            here, there = rows[i]["other_structures"].split(), pub[i]["other_structures"].split()
            if here:  # the older rule says yes: how far is the nearest carried water of the structures it names?
                d = min(info[b][3][k] for b in here)
                out[i] = "near" if d <= MATCH_R + NEAR else "other" if d <= MIN_SEP else "not_carried"
            else:     # the published rule says yes: why does the older rule say no for the structures it names?
                why = ["no_fit" if not info[b][1][k] else "no_room" if not info[b][0][k] else "near" if info[b][2][k] <= MATCH_R + NEAR else "other" for b in there]
                out[i] = next(c for c in ("near", "no_room", "no_fit", "other") if c in why)
    return out


def cause_counts(cz, bad):
    """the causes counted over the rows whose yes/no differs and over those whose class differs"""
    cls = {(d["structure"], d["rank"]) for d in bad["diff"]}
    return ({c: sum(v == c for v in cz.values()) for c in CAUSES},
            {c: sum(v == c and key in cls for key, v in ((bad["keys"][i], v) for i, v in cz.items())) for c in CAUSES})


def measure(a, src):
    """tie of the list at `src` to the published list, with the cause of every yes/no difference -> bad, causes by row, counts (yes/no rows, class rows)"""
    bad = tie(src, a.published)
    cz = causes(a.ci_dir, a.evidence, list(csv.DictReader(open(src))), list(csv.DictReader(open(os.path.join(a.published, "complex1_waters.csv")))))
    for d in bad["diff"]:
        d["cause"] = cz.get(bad["index"][(d["structure"], d["rank"])], "")
    return bad, cz, cause_counts(cz, bad)


def write_pdb(path, pid, rows, cut):
    import waterlist as WL
    bands = [f"{WL.CHAIN['A']} = tier A (score {cut[0]:.4f} or more)", f"{WL.CHAIN['B']} = tier B ({cut[1]:.4f}-{cut[0]:.4f})",
             f"{WL.CHAIN['C']} = tier C ({cut[2]:.4f}-{cut[1]:.4f})", f"{WL.CHAIN['D']} = tier D (below {cut[2]:.4f})"]
    notes = [f"Waters placed in {pid} ({LABEL}), in the order of the second-stage score q x p. The same waters, positions and ranks as "
             f"results_cionly/waters/{pid}_waters.pdb; this copy has the layout sites.py, candidates.py and wires.py read.",
             "Chain = tier, a part of the order: " + ", ".join(bands) + ".", "Residue number = rank. Occupancy = score to two decimals (not a probability).",
             "B-factor = evidence: " + "; ".join(f"{v:.0f} {k}" for k, v in WL.B_CODE.items()) + "."]
    L = ["REMARK   " + ln for note in notes for ln in textwrap.wrap(note, 70)]
    for n, r in enumerate(rows, 1):
        L.append("HETATM%5d  O   HOH %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f           O" % (
            n, WL.CHAIN[r["tier"]], r["rank"], float(r["x"]), float(r["y"]), float(r["z"]), min(float(r["score"]), 1.0), WL.B_CODE[r["evidence"]]))
    L.append("END")
    open(path, "w").write("\n".join(L) + "\n")


def cmd_compat(a):
    import waterlist2 as W2
    sites, ref, rows, fnd, tl_ref, tl, h_min, sizes, cut = build(a)
    os.makedirs(a.out, exist_ok=True)
    for pid in sites:
        write_pdb(os.path.join(a.out, f"{pid}_waters.pdb"), pid, [r for r in rows if r["structure"] == pid], cut)
    with open(os.path.join(a.out, "complex1_waters.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=W2.FIELDS, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    mc = json.load(open(os.path.join(a.map_results, "mapcheck.json")))
    ch = {p: 100.0 * (e["elsewhere_only"] + e["both"]) / e["n"] for p, e in ((p, mc["fixed"][p]["evidence, random isolated"]) for p in sites)}
    out = {"settings": {"label": LABEL, "scores": a.scores, "stage2": a.stage2, "published_list": a.published, "H_MIN": h_min, "score_cutoffs": dict(zip("ABC", cut)),
                        "tier_sizes_reference_list": dict(zip("ABCD", sizes))},
           "chance_other_structure_by_structure_pct": ch,
           "structures": {pid: {"placed": sum(r["structure"] == pid for r in rows), "placed_reference": sum(r["structure"] == pid for r in ref),
                                "modelled_internal": S.n_internal, "modelled_all": S.n_water} for pid, S in sites.items()},
           "tally_deposited": {"reference order": W2.total(tl_ref), "second-stage order": W2.total(tl)}, "found_again": fnd,
           "by_tier": {"reference order": W2.by_tier(sites, ref, ch), "second-stage order": W2.by_tier(sites, rows, ch)},
           "by_structure": {pid: {t: sum(r["structure"] == pid and r["tier"] == t for r in rows) for t in "ABCD"} for pid in sites}}
    json.dump(out, open(os.path.join(a.out, "waters.json"), "w"), indent=1)
    T = out["by_tier"]["second-stage order"]
    print("tier sizes of the first-stage list:", dict(zip("ABCD", sizes)), "| score cut-offs:", [round(c, 4) for c in cut])
    for t in "ABCD":
        print(f"tier {t}: {T[t]['n']:,} waters, {T[t]['new']:,} new, on a density peak {100 * T[t]['new_peak'] / max(T[t]['new'], 1):.1f}% (chance {T[t]['chance_matched']:.1f}%), "
              f"another structure models a water there {100 * T[t]['new_other'] / max(T[t]['new'], 1):.1f}% (chance {T[t]['chance_other_weighted']:.1f}%)")
    bad, cz, (c_flag, c_class) = measure(a, os.path.join(a.out, "complex1_waters.csv"))
    with open(os.path.join(a.out, "class_differences.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=DIFF_FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(bad["diff"])
    out["tie_to_published_list"] = {"waters": len(rows), **{k: v for k, v in bad.items() if k not in SKIP},
                                    "class_here_other_structure": sum(d["class_here"] == "new: other structure" for d in bad["diff"]),
                                    "class_here_no_evidence": sum(d["class_here"] == "new: no evidence" for d in bad["diff"]),
                                    "causes_yes_no": c_flag, "causes_class": c_class}
    json.dump(out, open(os.path.join(a.out, "waters.json"), "w"), indent=1)
    print("tied to the published list:", {k: v for k, v in bad.items() if k not in SKIP})
    print("why the yes/no differs:", c_flag, "| rows whose class differs:", c_class)
    print("deposited internal waters found again:", {k: (v if k != "random order" else [w["found"] for w in v]) for k, v in fnd.items()})
    assert not any(bad[k] for k in HARD), "the list is not the published list"
    write_report(a, out)
    print("wrote", os.path.join(a.report, "list.md"))


def own_class(r):
    """the class a row's own flags give by the older rule (waterlist.evidence), in the published list's words"""
    if r["evidence"] in ("own model", "beside a modelled water"):
        return CLASS_OF[r["evidence"]]
    return "new: density peak" if int(r["density_peak"]) else "new: other structure" if r["other_structures"].split() else "new: no evidence"


def note(J, report):
    """the paragraph the three scripts print about the list"""
    T, c = J["tie_to_published_list"], J["tie_to_published_list"]["causes_class"]
    cut = [J["settings"]["score_cutoffs"][t] for t in "ABC"]
    return (f"The list is the final list trained on Complex I only (`{J['settings']['published_list']}`): the same {T['waters']:,} waters with the same ranks, p and scores, "
            f"put into this script's layout by `scripts/ci_sites.py`. Two of its columns follow the older rules this script was built on, not the published list's. "
            f"A deposited water's own density peak counts as a peak here ({T['density_own_peak']:,} waters; the published list counts only peaks that no deposited water owns). "
            f"And whether another structure models a water at a place is asked by carrying the place into that structure and looking for a water within 1 A there "
            f"(the place must fit and have room there); the published list carries that structure's waters here (each must fit and have room here) and looks within 1 A "
            f"of the place. The two answers differ for {T['other_flag']} waters, and {T['class_other_structure']} new waters without a density peak have another class than in "
            f"the published list ({T['class_here_other_structure']} are `new: other structure` here and `new: no evidence` there, {T['class_here_no_evidence']} the other way "
            f"round). Measured cause for those {T['class_other_structure']}: {c['near']} lie within {NEAR:g} A of the 1 A limit, for {c['no_fit'] + c['no_room']} the place has "
            f"no fit or no room in the other structure, for {c['not_carried']} no water of the other structure was carried to within 2.4 A of the place, {c['other']} other "
            f"(`{report}/class_differences.csv`). Tiers A, B and C are parts of the list's order (score q x p) with the sizes that the p bands 0.999-1, 0.99-0.999 and "
            f"0.9-0.99 have in the first-stage list, and tier D is the rest ({J['by_tier']['second-stage order']['D']['n']:,} waters). p is overconfident, so a tier is a "
            f"rank band, not a probability; a score of 0.5 lies inside tier {'ABCD'[sum(0.5 < t for t in cut)]} (`{report}/list.md`).")


def render(J, report):
    T, S, B = J["tie_to_published_list"], J["settings"], J["by_tier"]["second-stage order"]
    cut = [S["score_cutoffs"][t] for t in "ABC"]
    band = {"A": f"{cut[0]:.4f} or more", "B": f"{cut[1]:.4f} to {cut[0]:.4f}", "C": f"{cut[2]:.4f} to {cut[1]:.4f}", "D": f"below {cut[2]:.4f}", "All": ""}

    def pct(a_, b_):
        return f"{100 * a_ / b_:.1f}" if b_ else "-"

    L = ["# The final Complex-I-only water list in the layout of the site, viewer and wire scripts", "",
         f"Made by `scripts/ci_sites.py compat` and checked by `scripts/ci_sites.py check --tamper --rebuild`. `scripts/sites.py`, `scripts/candidates.py` and `scripts/wires.py` were "
         f"written for an older list and read its layout; this is the final list (`{S['published_list']}`: {S['label']}) written in that layout with the older list's "
         f"own row builder. The list itself ({T['waters']:,} rows and five PDB files) is rebuilt by the command and not stored here.", "",
         "## How it ties to the published list", "",
         "| | rows |", "|---|---|",
         f"| waters | {T['waters']:,} |",
         f"| structure, rank, position, p, score, distance to the nearest deposited water, nearest residue or its distance differs | {sum(T[k] for k in SAME) + T['rows']} |",
         f"| density-peak flag differs: a deposited water whose own peak counts here | {T['density_own_peak']:,} |",
         f"| density-peak flag differs: any other row | {T['density_unexplained']} |",
         f"| class differs: `new: other structure` here, `new: no evidence` in the published list | {T['class_here_other_structure']} |",
         f"| class differs: `new: no evidence` here, `new: other structure` in the published list | {T['class_here_no_evidence']} |",
         f"| class differs: any other pair of classes | {T['class_unexplained']} |",
         f"| the other structures named differ | {T['other_set']} |",
         f"| ... of which yes/no differs | {T['other_flag']} |", "",
         "- **Density peak.** The published list counts a peak only when no deposited water owns it, so its flag is 0 for a deposited water unless a second, free peak "
         f"lies within 1 A of the placed water ({T['published_deposited_with_peak']} of its {T['published_deposited']:,} deposited waters have the flag). The older rule gives a "
         "deposited water its own peak. For every water that is not a deposited one the two flags agree.",
         "- **Other structures.** Both rules carry positions from one structure into another by a local fit, and both keep a carried position only where the fit holds and the "
         "position has room. The published list carries the other structure's waters into this structure and asks whether one lies within 1 A of the placed water. The older "
         "rule carries the placed water into the other structure and asks whether a water lies within 1 A there. These are not one test read in two directions: the fit and "
         f"the room are tested for different positions. The yes/no differs for {T['other_flag']} waters. The class changes only for new waters without a density peak: "
         f"{T['class_other_structure']} of {T['waters']:,} ({100 * T['class_other_structure'] / T['waters']:.1f}%), listed with their cause in `class_differences.csv`. "
         "Neither rule is checked against the other here; the three scripts and their chance levels use the older one throughout.", "",
         "| Why the two rules differ (measured for every row) | rows whose class differs | rows where yes/no differs |", "|---|---|---|"]
    L += [f"| {CAUSES[c]} | {T['causes_class'][c]} | {T['causes_yes_no'][c]} |" for c in CAUSES]
    F = J["found_again"]
    rnd = F["random order"]

    def span(key, fmt):
        v = [w[key] for w in rnd]
        return fmt.format(min(v)) + " to " + fmt.format(max(v))

    L += [f"| all | {sum(T['causes_class'].values())} | {sum(T['causes_yes_no'].values())} |", "",
          "Where several structures are on the yes side, the first cause that applies counts, in the order: near the limit, no room, no fit, other.", "",
          "## Deposited waters found again", "",
          "| List | waters placed | deposited waters inside a cavity with a placed water within 1 A | % |", "|---|---|---|---|",
          f"| final list (order q x p) | {F['final list']['placed']:,} | {F['final list']['found']:,} of {F['final list']['n_internal']:,} | {F['final list']['found_pct']:.1f} |",
          f"| first-stage list (order p) | {F['first-stage list']['placed']:,} | {F['first-stage list']['found']:,} | {F['first-stage list']['found_pct']:.1f} |",
          f"| the same points in a random order ({len(rnd)} draws) | {span('placed', '{:,}')} | {span('found', '{:,}')} | {span('found_pct', '{:.1f}')} |", "",
          "All three rows place the first stage's p >= 0.5 points, 2.4 A apart; only the order differs. The random order is the level the first stage's choice of points "
          "reaches without any ordering.", "",
          "## Tiers", "",
          f"The tiers are parts of the list's order, not probability bands. Rule (unchanged from the older list): the first-stage list (order p, waters 2.4 A apart) places "
          + ", ".join(f"{S['tier_sizes_reference_list'][t]:,}" for t in "ABCD") + " waters in the p bands 0.999 to 1, 0.99 to 0.999, 0.9 to 0.99 and 0.5 to 0.9; the final list, "
          "pooled over the five structures and sorted by its score q x p, is cut at the first three of those sizes, and tier D is the rest. p is overconfident (README), so no "
          "tier is a probability.", "",
          "| Tier | score q x p | waters | deposited | beside a deposited water | new | new on a density peak, % | random cavity points, % | new where another structure models a water, % | "
         "random cavity points, % |", "|---|---|---|---|---|---|---|---|---|---|"]
    for t in list("ABCD") + ["All"]:
        b = B[t]
        L.append(f"| {t} | {band[t]} | {b['n']:,} | {b['own model']:,} | {b['beside a modelled water']:,} | {b['new']:,} | {pct(b['new_peak'], b['new'])} | {b['chance_matched']:.1f} | "
                 f"{pct(b['new_other'], b['new'])} | {b['chance_other_weighted']:.1f} |")
    L += ["", "- Both rates are of the new waters of the tier, by the older rules above. *Random cavity points* is what points drawn at random from the cavity grid, away from "
          "deposited waters, reach: for the density peak re-weighted to the new waters' distance from the protein, for the other structures weighted to the structures the new "
          f"waters are in (per structure: {', '.join(f'{p} {v:.1f}%' for p, v in J['chance_other_structure_by_structure_pct'].items())}).",
          "- A density peak or another structure's water at a new water is support, not proof; a new water without either is not shown to be wrong.", "",
          "## Files", "",
          "- `list.json`: the numbers of this page, with the settings (scores, second stage, cut-offs).",
          "- `class_differences.csv`: the rows whose class differs from the published list, with both classes, both lists of other structures and the measured cause.",
          f"- `{report}` holds these three files only. The list in the older layout is written to the `--out` folder of `ci_sites.py compat` (default `data/cionly/sites_list`).", ""]
    return "\n".join(L)


def write_report(a, J):
    os.makedirs(a.report, exist_ok=True)
    json.dump(J, open(os.path.join(a.report, "list.json"), "w"), indent=1)
    open(os.path.join(a.report, "class_differences.csv"), "wb").write(open(os.path.join(a.out, "class_differences.csv"), "rb").read())
    open(os.path.join(a.report, "list.md"), "w").write(render(J, a.report.rstrip("/")))


def cmd_note(a):
    print(note(json.load(open(os.path.join(a.out, "waters.json"))), a.report.rstrip("/")))


def tie(compat_csv, published_dir):
    """rows of the compat list held against the published list -> counts.
    'rows' and the SAME columns: rows that differ (must be 0). 'density_unexplained', 'class_unexplained': differences the two rules do not
    account for (must be 0). 'density_own_peak', 'class_other_structure', 'other_set', 'other_flag': differences the two rules do account for.
    'diff': the rows whose class differs."""
    A = list(csv.DictReader(open(compat_csv)))
    B = list(csv.DictReader(open(os.path.join(published_dir, "complex1_waters.csv"))))
    bad = {k: 0 for k in SAME + ["density_unexplained", "class_unexplained", "evidence_not_from_flags", "density_own_peak", "class_other_structure", "other_set", "other_flag"]}
    bad["rows"], bad["diff"] = abs(len(A) - len(B)), []
    bad["published_deposited"] = sum(s["class"] == "deposited" for s in B)
    bad["published_deposited_with_peak"] = sum(s["class"] == "deposited" and int(s["density_peak"]) for s in B)
    bad["keys"] = [(r["structure"], r["rank"]) for r in A]
    bad["index"] = {k: i for i, k in enumerate(bad["keys"])}
    for r, s in zip(A, B):
        same = {"structure": r["structure"] == s["structure"], "rank": int(r["rank"]) == int(s["rank"]),
                "x": abs(float(r["x"]) - float(s["x"])) < 1e-3, "y": abs(float(r["y"]) - float(s["y"])) < 1e-3, "z": abs(float(r["z"]) - float(s["z"])) < 1e-3,
                "p": abs(float(r["p"]) - float(s["p"])) < TOL, "score": abs(float(r["score"]) - float(s["order_score"])) < TOL,
                "dist": abs(float(r["dist_own_water"]) - float(s["dist_deposited_water"])) < 0.0051, "nearest_residue": r["nearest_residue"] == s["nearest_residue"],
                "dist_nearest_atom": abs(float(r["dist_nearest_atom"]) - float(s["dist_nearest_atom"])) < 0.0051}
        for k, ok in same.items():
            bad[k] += not ok
        ra, sa = set(r["other_structures"].split()), set(s["other_structures"].split())
        bad["other_set"] += ra != sa
        bad["other_flag"] += bool(ra) != bool(sa)
        if int(r["density_peak"]) != int(s["density_peak"]):
            own = s["class"] == "deposited" and int(r["density_peak"]) == 1  # the water's own peak, which the published list does not count
            bad["density_own_peak" if own else "density_unexplained"] += 1
        c = CLASS_OF[r["evidence"]]
        bad["evidence_not_from_flags"] += own_class(r) != c or (r["evidence"] == "new: other structure + density peak") != (c == "new: density peak" and bool(ra))
        if c != s["class"]:
            ok = {c, s["class"]} == SWAP and bool(ra) != bool(sa) and int(r["density_peak"]) == 0 and int(s["density_peak"]) == 0
            bad["class_other_structure" if ok else "class_unexplained"] += 1
            bad["diff"].append({"structure": r["structure"], "rank": r["rank"], "x": r["x"], "y": r["y"], "z": r["z"], "class_published_list": s["class"], "class_here": c,
                                "other_structures_published_list": s["other_structures"], "other_structures_here": r["other_structures"]})
    return bad


HARD = SAME + ["rows", "density_unexplained", "class_unexplained", "evidence_not_from_flags"]
SKIP = ("diff", "keys", "index")  # parts of tie()'s result that are rows, not counts
DIFF_FIELDS = ["structure", "rank", "x", "y", "z", "class_published_list", "class_here", "other_structures_published_list", "other_structures_here", "cause"]


def pdb_bad(lines, rr, pub):
    """HETATM lines of one structure held against its rows and the published PDB file -> number of lines that do not agree"""
    import waterlist as WL
    if not len(lines) == len(rr) == len(pub):
        return max(len(lines), len(rr), len(pub))
    n = 0
    for ln, r, v in zip(lines, rr, pub):
        ok = int(ln[22:26]) == int(r["rank"]) and all(abs(float(ln[30 + 8 * k:38 + 8 * k]) - float(r[c])) < 1e-3 for k, c in enumerate("xyz"))
        ok = ok and ln[21] == WL.CHAIN[r["tier"]] and abs(float(ln[54:60]) - min(float(r["score"]), 1.0)) < 0.0051 and abs(float(ln[60:66]) - WL.B_CODE[r["evidence"]]) < 1e-6
        n += not (ok and int(ln[22:26]) == int(v[22:26]) and ln[30:54] == v[30:54])
    return n


def rebuild_diff(new, rows):
    """rows built again from the stored scores against the stored rows -> number of rows with any column different"""
    return sum(any(str(n[k]) != r[k] for k in rows[0]) for n, r in zip(new, rows)) + abs(len(new) - len(rows))


def cmd_check(a):
    ok = True

    def say(name, good, note=""):
        nonlocal ok
        ok &= bool(good)
        print(("PASS  " if good else "FAIL  ") + name + (f": {note}" if note else ""), flush=True)

    src = os.path.join(a.out, "complex1_waters.csv")
    rows = list(csv.DictReader(open(src)))
    J = json.load(open(os.path.join(a.out, "waters.json")))
    bad, cz, (c_flag, c_class) = measure(a, src)
    say(f"the waters are the published list's, one for one ({len(rows):,} rows; " + ", ".join(SAME) + ")", not any(bad[k] for k in SAME + ["rows"]),
        str({k: bad[k] for k in SAME + ["rows"] if bad[k]}))
    say("density peak: the flag differs from the published list only for deposited waters, where the older rule counts the water's own peak",
        bad["density_unexplained"] == 0, f"{bad['density_own_peak']:,} deposited waters; {bad['density_unexplained']} other rows")
    say("class: every row's class follows from its own flags, and it differs from the published list only between 'new: other structure' and "
        "'new: no evidence', in rows without a density peak where the two carry-over rules disagree",
        bad["class_unexplained"] == 0 and bad["evidence_not_from_flags"] == 0,
        f"{bad['class_other_structure']} of {len(rows):,} rows ({100 * bad['class_other_structure'] / len(rows):.1f}%); other structures listed differently in {bad['other_set']} rows, "
        f"yes/no differs in {bad['other_flag']}")
    T = J["tie_to_published_list"]
    listed = list(csv.DictReader(open(os.path.join(a.out, "class_differences.csv"))))
    say("the stored counts and class_differences.csv are these rows", all(T[k] == bad[k] for k in bad if k not in SKIP) and listed == [{k: str(v) for k, v in d.items()} for d in bad["diff"]],
        f"{len(listed)} rows listed; {bad['published_deposited_with_peak']} of the published list's {bad['published_deposited']:,} deposited waters carry a density flag")
    say("why the two carry-over rules differ: the causes on the page are measured again from the structures, one per row",
        T["causes_yes_no"] == c_flag and T["causes_class"] == c_class and sum(c_flag.values()) == bad["other_flag"] and sum(c_class.values()) == len(bad["diff"]),
        f"yes/no differs: {c_flag}; class differs: {c_class}")
    # ranks run 1..n in every structure and scores do not rise with the rank
    good = all([int(r["rank"]) for r in rows if r["structure"] == p] == list(range(1, sum(r["structure"] == p for r in rows) + 1)) for p in CI_IDS)
    good &= all(float(a_["score"]) >= float(b_["score"]) - 1e-6 for a_, b_ in zip(rows, rows[1:]) if a_["structure"] == b_["structure"])
    say("ranks run from 1 in every structure and the score never rises with the rank", good)
    # tiers: the stored cut-offs applied to every score, sizes as stored
    import waterlist2 as W2
    cut = [J["settings"]["score_cutoffs"][t] for t in "ABC"]
    sz = J["settings"]["tier_sizes_reference_list"]
    n_t = {t: sum(r["tier"] == t for r in rows) for t in "ABCD"}
    say("tiers: the stored cut-offs applied to the scores give the tier column; A, B and C hold as many waters as the first-stage list places in the p bands",
        all(W2.tier_of(float(r["score"]), cut) == r["tier"] for r in rows if min(abs(float(r["score"]) - c) for c in cut) > 1e-6) and all(abs(n_t[t] - sz[t]) <= 2 for t in "ABC"),
        "; ".join(f"{t} {n_t[t]:,} (first-stage list {sz[t]:,})" for t in "ABCD"))
    wj = J["tally_deposited"]["second-stage order"]
    cj = json.load(open(os.path.join(a.ci_results, "waters", "waters.json")))
    placed = sum(v["placed"] for v in cj["structures"].values())
    say("the tally's number of placed waters is the published list's", wj["placed"] == len(rows) == placed, f"{len(rows):,}")
    # the PDB files hold the rows
    pdb = {}
    for p in CI_IDS:
        pdb[p] = ([ln for ln in open(os.path.join(a.out, f"{p}_waters.pdb")) if ln.startswith("HETATM")], [r for r in rows if r["structure"] == p],
                  [ln for ln in open(os.path.join(a.ci_results, "waters", f"{p}_waters.pdb")) if ln.startswith(("HETATM", "ATOM"))])
    n_bad = sum(pdb_bad(*v) for v in pdb.values())
    say("the PDB files hold the rows (rank, position, chain = tier, occupancy = score, B-factor = evidence), and rank and position are those of the published PDB files",
        n_bad == 0, f"{n_bad} lines differ")
    F = J["found_again"]
    say("deposited waters found again: the final list's count is the published list's tally, and every list places the first stage's p >= 0.5 points",
        F["final list"]["placed"] == len(rows) and abs(F["final list"]["found_pct"] - J["tally_deposited"]["second-stage order"]["recovered_pct"]) < 1e-9
        and abs(F["first-stage list"]["found_pct"] - J["tally_deposited"]["reference order"]["recovered_pct"]) < 1e-9 and len(F["random order"]) >= 3,
        f"final {F['final list']['found']:,} of {F['final list']['n_internal']:,}; first stage {F['first-stage list']['found']:,}; random order {[w['found'] for w in F['random order']]}")
    rp = a.report.rstrip("/")
    say("the page, list.json and class_differences.csv of the report folder are made from this list",
        open(os.path.join(rp, "list.md")).read() == render(J, rp) and json.load(open(os.path.join(rp, "list.json"))) == J
        and open(os.path.join(rp, "class_differences.csv")).read() == open(os.path.join(a.out, "class_differences.csv")).read())
    B = J["by_tier"]["second-stage order"]
    cnt = {t: {e: sum(r["evidence"] == e and (t == "All" or r["tier"] == t) for r in rows) for e in CLASS_OF} for t in list("ABCD") + ["All"]}
    new = {t: [r for r in rows if r["evidence"].startswith("new") and (t == "All" or r["tier"] == t)] for t in cnt}
    say("the tier table is a recount of the rows: waters, classes, new waters on a density peak, new waters another structure models",
        all(B[t]["n"] == sum(cnt[t].values()) and all(B[t][e] == cnt[t][e] for e in CLASS_OF) and B[t]["new"] == len(new[t])
            and B[t]["new_peak"] == sum(int(r["density_peak"]) for r in new[t]) and B[t]["new_other"] == sum(bool(r["other_structures"]) for r in new[t]) for t in cnt),
        "; ".join(f"{t} {B[t]['n']:,}" for t in cnt))
    if a.tamper:
        j2 = json.loads(json.dumps(J))
        j2["by_tier"]["second-stage order"]["A"]["new_peak"] += 25
        say("broken copy caught: a page with more density peaks in tier A than the list has", render(j2, rp) != open(os.path.join(rp, "list.md")).read())
        with tempfile.TemporaryDirectory() as d:
            def broken(edit, name, key):
                rr = [dict(r) for r in rows]
                edit(rr)
                f = os.path.join(d, "c.csv")
                with open(f, "w", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=list(rr[0]))
                    w.writeheader()
                    w.writerows(rr)
                b = tie(f, a.published)
                say(f"broken copy caught: {name}", b[key] != bad[key] and (key not in HARD or b[key] > 0), f"{key}: {b[key]} (the list: {bad[key]})")

            def swap(rr):
                rr[10], rr[11] = rr[11], rr[10]

            def shift(rr):
                rr[5]["x"] = f"{float(rr[5]['x']) + 0.5:.3f}"

            def rescore(rr):
                rr[7]["score"] = f"{float(rr[7]['score']) * 0.9:.6f}"

            def reclass(rr):
                i = next(k for k, r in enumerate(rr) if r["evidence"] == "new: no support")
                rr[i]["evidence"] = "new: other structure"

            def reclass2(rr):  # class and flag changed together: consistent in itself, so only the count can show it
                i = next(k for k, r in enumerate(rr) if r["evidence"] == "new: no support")
                rr[i]["evidence"], rr[i]["other_structures"] = "new: other structure", "7O71" if rr[i]["structure"] != "7O71" else "8OM1"

            def repeak(rr):
                i = next(k for k, r in enumerate(rr) if r["evidence"] == "new: no support")
                rr[i]["density_peak"] = "1"

            def dep(rr):
                i = next(k for k, r in enumerate(rr) if r["evidence"] == "new: no support")
                rr[i]["evidence"] = "own model"

            def drop(rr):
                del rr[100]

            def rep_p(rr):
                rr[9]["p"] = f"{float(rr[9]['p']) - 0.0002:.6f}"

            def redist(rr):
                rr[12]["dist_own_water"] = f"{float(rr[12]['dist_own_water']) + 0.02:.2f}"

            def reres(rr):
                rr[14]["nearest_residue"] = rr[15]["nearest_residue"] if rr[15]["nearest_residue"] != rr[14]["nearest_residue"] else "X:GLY1:N"

            def reatom(rr):
                rr[16]["dist_nearest_atom"] = f"{float(rr[16]['dist_nearest_atom']) + 0.02:.2f}"

            broken(rep_p, "a p lowered by 0.0002", "p")
            broken(redist, "the distance to the deposited water raised by 0.02 A", "dist")
            broken(reres, "another nearest residue", "nearest_residue")
            broken(reatom, "the distance to the nearest atom raised by 0.02 A", "dist_nearest_atom")
            broken(swap, "two rows exchanged", "rank")
            broken(shift, "a water moved by one grid step", "x")
            broken(rescore, "a score lowered by a tenth", "score")
            broken(reclass, "a water with no support called supported, its flags unchanged", "evidence_not_from_flags")
            broken(reclass2, "a water with no support called supported, its flag changed with it", "class_other_structure")
            broken(repeak, "a density peak given to a water without one", "density_unexplained")
            broken(dep, "a new water called deposited", "class_unexplained")
            broken(drop, "a row removed", "rows")
        rr = [dict(r) for r in rows]
        i = next(k for k, r in enumerate(rr) if r["tier"] == "A" and min(abs(float(r["score"]) - c) for c in cut) > 1e-3)
        rr[i]["tier"] = "B"
        say("broken copy caught: a tier that is not the cut-offs' tier", W2.tier_of(float(rr[i]["score"]), cut) != rr[i]["tier"])
        at, rr, pub = pdb[CI_IDS[0]]
        for name, edit in (("a PDB line on another chain than its tier", lambda ln: ln[:21] + ("y" if ln[21] != "y" else "x") + ln[22:]),
                           ("a PDB line with another B-factor than its evidence", lambda ln: ln[:60] + "%6.2f" % (float(ln[60:66]) + 10) + ln[66:]),
                           ("a PDB line with another occupancy than its score", lambda ln: ln[:54] + "%6.2f" % (1.0 - float(ln[54:60]) if abs(float(ln[54:60]) - 0.5) > 0.02 else 0.9) + ln[60:]),
                           ("a PDB line moved along y", lambda ln: ln[:38] + "%8.3f" % (float(ln[38:46]) + 0.5) + ln[46:])):
            say(f"broken copy caught: {name}", pdb_bad(at[:3] + [edit(at[3])] + at[4:], rr, pub) == 1)
        c2 = dict(c_class, near=c_class["near"] + 5, not_carried=c_class["not_carried"] - 5)
        say("broken copy caught: a page that moves five rows to the cause 'near the limit'", c2 != T["causes_class"] and render(dict(J, tie_to_published_list=dict(T, causes_class=c2)), rp)
            != open(os.path.join(rp, "list.md")).read())
        f2 = json.loads(json.dumps(J))
        f2["found_again"]["random order"][0]["found"] += 300
        say("broken copy caught: a page with a higher random-order level of deposited waters found", render(f2, rp) != open(os.path.join(rp, "list.md")).read())
    if a.rebuild:
        sites, ref, new, fnd, tl_ref, tl, h_min, sizes, cut2 = build(a)
        diff = rebuild_diff(new, rows)
        say("built again from the stored scores: every row and every column the same", diff == 0 and np.allclose(cut, cut2), f"{diff} rows differ")
        say("built again from the stored scores: the deposited waters found again by the final, first-stage and random-order lists", fnd == J["found_again"],
            f"random order {[w['found'] for w in fnd['random order']]}")
        if a.tamper:
            def edited(col, value, pick=lambda r: True):
                rr = [dict(r) for r in rows]
                i = next(k for k, r in enumerate(rr) if pick(r))
                rr[i][col] = value(rr[i]) if callable(value) else value
                return rr

            def swapped():  # a class changed together with its flag: consistent in itself, and the counts could be made again to match
                rr = [dict(r) for r in rows]
                i = next(k for k, r in enumerate(rr) if r["evidence"] == "new: no support")
                rr[i]["evidence"], rr[i]["other_structures"] = "new: other structure", "7O71" if rr[i]["structure"] != "7O71" else "8OM1"
                return rr

            def all_peaks():  # every deposited water given its own peak
                rr = [dict(r) for r in rows]
                for r in rr:
                    if r["evidence"] == "own model":
                        r["density_peak"] = "1"
                return rr

            for name, rr in (("another q", edited("q", lambda r: f"{float(r['q']) * 0.5:.6f}")), ("another deposited water named", edited("own_water", "A:HOH9999:O")),
                             ("another peak height", edited("peak_height", lambda r: f"{float(r['peak_height']) + 0.5:.2f}", lambda r: r["peak_height"] != "")),
                             ("another number of polar atoms", edited("n_polar_3.5", lambda r: str(int(r["n_polar_3.5"]) + 1))),
                             ("a class changed together with its flag", swapped()), ("every deposited water given a density peak", all_peaks())):
                say(f"broken copy caught by the rebuild: {name}", rebuild_diff(new, rr) > 0)
    else:
        print("NOT RUN  built again from the stored scores (--rebuild): without it the columns q, own_water, peak_height and n_polar_3.5 are not checked, and a class "
              "changed together with its flag and its counts would pass", flush=True)
    print("SELF-CHECK", "PASSED" if ok else "FAILED")
    sys.exit(0 if ok else 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["compat", "check", "note"])
    ap.add_argument("--ci-dir", default="../../wang-py/dowsernn/test_data", help="folder with the 5 Complex I PDB files")
    ap.add_argument("--maps", default="data/maps")
    ap.add_argument("--map-results", default="results_map", help="folder with mapcheck.json (peak-height cut, chance levels of random cavity points)")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--scores", default="data/cionly/scores/v2_B_h4.npz", help="first-stage scores of the final list")
    ap.add_argument("--stage2", default="data/cionly/stage2_v2_rest.npz", help="second stage of the final list")
    ap.add_argument("--evidence", default="data/cionly/evidence.npz", help="the published list's evidence (its carried waters), written by `ci_only.py evidence`")
    ap.add_argument("--ci-results", default="results_cionly")
    ap.add_argument("--published", default="results_cionly/waters", help="the published final list")
    ap.add_argument("--out", default="data/cionly/sites_list")
    ap.add_argument("--report", default="results_cionly/sites_list", help="folder for the page, its numbers and the rows whose class differs")
    ap.add_argument("--tamper", action="store_true", help="check: broken copies must be rejected")
    ap.add_argument("--rebuild", action="store_true", help="check: build the rows again from the stored scores (a few minutes)")
    a = ap.parse_args()
    {"compat": cmd_compat, "check": cmd_check, "note": cmd_note}[a.cmd](a)


if __name__ == "__main__":
    main()
