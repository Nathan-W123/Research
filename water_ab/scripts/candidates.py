#!/usr/bin/env python3
"""Candidate new water sites of Complex I as files for a molecular viewer.

Candidates are the sites of the site table (sites.py) with class "new" (no deposited water in the site, every placed
water more than 2.4 A from the deposited waters of its structure) that two or more structures place. Per structure:

  placed    the structure's list places the site. Position = mean of its own grid point and the site's placed waters
            of the other structures carried into this structure (the pilot in `run` shows this is closer to the
            deposited water where one is known); the grid point is kept if the mean would touch the protein.
  carried   the structure does not place the site; the site table says it has room there and no water of its own
            within 2.4 A; and the mean of the carried waters is 2 A or more from the protein and more than 2.4 A from
            every water of the structure. Position = that mean. A transfer from the other structures, not a placement.
  other     in the table, not in the PDB file. The site table's cell where it rules the structure out (no room, not
            comparable, room but a deposited or placed water within 2.4 A), else the reason the mean failed.

Inside one file no two candidates are closer than 2.4 A: of two carried positions that close the better site stays
(group, then number of structures, then site number), and a placed water whose mean comes that close to another
candidate keeps its grid point.

Groups: 1 = the site has a tier A or B water and a density peak, 2 = a tier A or B water, 3 = tiers C and D only.

  python3 scripts/candidates.py run     # -> <out>/candidate_sites.csv, candidate_waters.csv, <id>_candidates.pdb,
                                        #    <id>_candidates.pml, candidates.json, candidates.md
  python3 scripts/candidates.py check   # files against the site table, the list, a fresh carry, two PDB readers
                                        # and PyMOL; --tamper: broken copies have to fail
  python3 scripts/candidates.py figure  # one site drawn with PyMOL (--site S00341 --structure 8OM1)
"""
import argparse
import copy
import csv
import json
import os
import shutil
import sys
import tempfile
import textwrap
from collections import Counter

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sites as ST  # noqa: E402
import xstruct as XS  # noqa: E402
from followup import MIN_SEP  # noqa: E402

IDS = ST.IDS
GROUPS = {1: "tier A or B water and a density peak", 2: "tier A or B water, no density peak", 3: "tiers C and D only"}
CHAIN = {1: "t", 2: "u", 3: "v"}  # chain of a placed candidate, by group; letters none of the deposited models or the water lists use
CARRIED = "0"                     # chain of a carried position
COLOR = {"t": "red", "u": "orange", "v": "yellow", CARRIED: "grey70"}
CROWDED = "another candidate within 2.4 A"
# states of a site in a structure. "no room", "not comparable" and the two "room, ..." states are the site table's cell, word for word;
# the "mean ..." states and CROWDED are this script's own tests of the averaged position
NEAR_PROTEIN, NEAR_WATER = "mean within 2 A of the protein", "mean within 2.4 A of a water"
OCCUPIED = ("room, " + ST.ROOM[0], "room, " + ST.ROOM[1])
STATES = ("placed", "carried") + OCCUPIED + ("no room", "not comparable", NEAR_PROTEIN, NEAR_WATER, CROWDED)
WATER = ("site", "group", "structure", "state", "chain", "resnum", "x", "y", "z", "position", "n_averaged", "grid_shift", "rank", "tier", "score",
         "density_peak", "peak_height", "nearest_atom", "dist_protein", "dist_own_water", "n_placed", "far_from_any_deposited", "nearest_deposited")
SITE = ("site", "group", "group_name", "n_placed", "n_carried", "far_from_any_deposited", "nearest_deposited", "best_tier", "best_score", "n_density_peak", "spread")
CELL = ("state", "rank", "tier", "nearest_atom")


def load(a):
    X = XS.Complexes(a.ci_dir)
    N, _ = ST.load_nodes(a, X)
    S, W = ST.read_out(a.sites)
    return {"X": X, "N": N, "Cy": ST.load_carry(a), "S": S, "W": W, "rank": {p: {r["rank"]: i for i, r in enumerate(N[p]["rows"])} for p in IDS},
            "water": {p: cKDTree(N[p]["xyz"]) for p in IDS}}


def group_of(s):
    if s["best_tier"] not in ("A", "B"):
        return 3
    return 1 if int(s["n_density_peak"]) > 0 else 2


def candidate_sites(S):
    return [s for s in S if s["class"] == "new" and int(s["n_placed"]) >= 2]


def members(G, s):
    """the site's placed waters: structure -> index in that structure's list"""
    return {p: G["rank"][p][s[f"{p}_rank"]] for p in IDS if s[f"{p}_rank"]}


def carried_into(Cy, pl, t):
    return [Cy[f"{p}>{t}:xyz"][i] for p, i in pl.items() if p != t and Cy[f"{p}>{t}:fitted"][i]]


def cell(G, s, pl, t, Cy=None):
    """state and position of site s (its row of the site table) in structure t"""
    N, Cy = G["N"], G["Cy"] if Cy is None else Cy
    nn = N[t]
    pts = carried_into(Cy, pl, t)
    out = {"state": "not comparable", "pos": None, "position": "", "n_averaged": 0, "grid_shift": None}
    if t in pl:
        grid = nn["xyz"][pl[t]]
        pos, kind = grid, "grid point: nothing to average with"
        if pts:
            pos, kind = np.mean([grid] + pts, axis=0), "mean"
            if nn["heavy_tree"].query(pos)[0] < XS.CLASH:
                pos, kind = grid, "grid point: the mean is within 2 A of the protein"
            elif other_water(G, t, pos, pl[t]) < MIN_SEP:
                pos, kind = grid, "grid point: the mean is within 2.4 A of another water"
        out.update(state="placed", pos=pos, position=kind, n_averaged=1 + len(pts) if kind == "mean" else 1, grid_shift=float(np.linalg.norm(pos - grid)))
    else:
        st, why = s[f"{t}_state"], s[f"{t}_room"]
        out["state"] = st if st != "room" else "room, " + why
        if pts:
            pos = np.mean(pts, axis=0)
            out.update(pos=pos, position="mean of carried", n_averaged=len(pts))
            if st == "room" and why in ST.ROOM[2:]:  # room, and the structure has no water of its own there: off its grid, scored low, or open
                out["state"] = NEAR_PROTEIN if nn["heavy_tree"].query(pos)[0] < XS.CLASH else NEAR_WATER if G["water"][t].query(pos)[0] <= MIN_SEP else "carried"
    out["grid"] = nn["xyz"][pl[t]] if t in pl else None
    return out


def site_key(s):
    """better site first"""
    return (group_of(s), -int(s["n_placed"]), s["site"])


def all_cells(G, cand, Cy=None):
    """(site, structure) -> cell, after the spacing rule inside each file"""
    pls = {s["site"]: members(G, s) for s in cand}
    Cs = {(s["site"], t): cell(G, s, pls[s["site"]], t, Cy) for s in cand for t in IDS}
    order = [s["site"] for s in sorted(cand, key=site_key)]
    for t in IDS:
        kept = []  # carried positions, best site first: one within 2.4 A of a kept one goes
        for k in order:
            c = Cs[(k, t)]
            if c["state"] == "carried":
                if any(np.linalg.norm(c["pos"] - x) < MIN_SEP for x in kept):
                    c["state"] = CROWDED
                else:
                    kept.append(c["pos"])
        cs = [Cs[(k, t)] for k in order if Cs[(k, t)]["state"] in ("placed", "carried")]
        for i, j in sorted(cKDTree(np.array([c["pos"] for c in cs])).query_pairs(MIN_SEP - 1e-9)):
            for c in (cs[i], cs[j]):
                if c["position"] == "mean":
                    c.update(pos=c["grid"], position="grid point: the mean is within 2.4 A of another candidate", n_averaged=1, grid_shift=0.0)
        for k in order:
            c = Cs[(k, t)]
            if c["pos"] is not None:
                d, j = G["N"][t]["heavy_tree"].query(c["pos"])
                c.update(dist_protein=float(d), nearest_atom=G["N"][t]["heavy_label"][j], dist_own_water=other_water(G, t, c["pos"], pls[k].get(t)))
    return Cs


def other_water(G, t, pos, own):
    """distance from a position to the nearest placed or deposited water of structure t, leaving out the site's own water"""
    d, j = G["water"][t].query(pos, k=2)
    return float(d[1] if own is not None and j[0] == own else d[0])


def build(G):
    """rows of the two tables"""
    N, Wsite = G["N"], {}
    for w in G["W"]:
        Wsite[(w["site"], w["structure"])] = w
    sites, waters = [], []
    cand = candidate_sites(G["S"])
    Cs = all_cells(G, cand)
    for s in cand:
        pl = members(G, s)
        g = group_of(s)
        far = int(float(s["nearest_deposited"]) > MIN_SEP)
        row = {"site": s["site"], "group": str(g), "group_name": GROUPS[g], "n_placed": s["n_placed"], "far_from_any_deposited": str(far),
               "nearest_deposited": s["nearest_deposited"], "best_tier": s["best_tier"], "best_score": s["best_score"], "n_density_peak": s["n_density_peak"], "spread": s["spread"]}
        n_car = 0
        for t in IDS:
            c = Cs[(s["site"], t)]
            w = Wsite.get((s["site"], t)) if t in pl else None
            n_car += c["state"] == "carried"
            r = {k: "" for k in WATER}
            r.update(site=s["site"], group=str(g), structure=t, state=c["state"], n_placed=s["n_placed"], far_from_any_deposited=str(far), nearest_deposited=s["nearest_deposited"],
                     position=c["position"], n_averaged=str(c["n_averaged"]))
            if c["state"] in ("placed", "carried"):
                r.update(chain=CHAIN[g] if c["state"] == "placed" else CARRIED, resnum=str(int(s["site"][1:])))
            if c["pos"] is not None:
                r.update(x=f"{c['pos'][0]:.3f}", y=f"{c['pos'][1]:.3f}", z=f"{c['pos'][2]:.3f}", nearest_atom=c["nearest_atom"], dist_protein=f"{c['dist_protein']:.3f}",
                         dist_own_water=f"{c['dist_own_water']:.3f}")
            if w is not None:
                r.update(rank=w["rank"], tier=w["tier"], score=w["score"], density_peak=w["density_peak"], peak_height=w["peak_height"], grid_shift=f"{c['grid_shift']:.3f}")
            waters.append(r)
            row.update({f"{t}_state": c["state"], f"{t}_rank": r["rank"], f"{t}_tier": r["tier"], f"{t}_nearest_atom": r["nearest_atom"]})
        row["n_carried"] = str(n_car)
        sites.append({k: row[k] for k in list(SITE) + [f"{p}_{c}" for p in IDS for c in CELL]})
    return sites, waters


def accuracy(G):
    """The pilot. Sites that two or more structures place and where a structure has a deposited water in the site:
    distance from the deposited water to the structure's own grid point, to the mean of the grid point and the
    carried placed waters, and (where the structure does not place the site) to one or the mean of the carried waters."""
    N, Cy = G["N"], G["Cy"]
    lab = {p: {x: j for j, x in enumerate(N[p]["water_label"])} for p in IDS}
    A, B = {p: [] for p in IDS}, []
    for s in G["S"]:
        pl = members(G, s)
        if len(pl) < 2:
            continue
        for t in IDS:
            if not s[f"{t}_deposited"]:
                continue
            truth = N[t]["xyz"][N[t]["n_placed"] + lab[t][s[f"{t}_deposited"]]]
            pts = carried_into(Cy, pl, t)
            if not pts:
                continue
            d = lambda x: float(np.linalg.norm(x - truth))  # noqa: E731
            if t in pl:
                grid = N[t]["xyz"][pl[t]]
                A[t].append((d(grid), d(np.mean([grid] + pts, axis=0))))
            else:
                B.append((d(pts[0]), d(np.mean(pts, axis=0))))

    # wider: every placed water of those sites and the nearest deposited water of its structure, if within 2.4 A of the grid point
    dep = {p: cKDTree(N[p]["xyz"][N[p]["n_placed"]:]) for p in IDS}
    Wd = []
    for s in G["S"]:
        pl = members(G, s)
        if len(pl) < 2:
            continue
        for t in pl:
            pts = carried_into(Cy, pl, t)
            grid = N[t]["xyz"][pl[t]]
            d, j = dep[t].query(grid)
            if pts and d <= MIN_SEP:
                Wd.append((d, float(np.linalg.norm(np.mean([grid] + pts, axis=0) - N[t]["xyz"][N[t]["n_placed"] + j]))))

    def stat(x):
        x = np.asarray(x)
        return {"n": int(len(x)), "median": float(np.median(x)), "within_0.5": float(100 * np.mean(x <= 0.5)), "within_1": float(100 * np.mean(x <= 1.0))}

    allA = np.array([v for p in IDS for v in A[p]])
    B, Wd = np.array(B), np.array(Wd)
    return {"placed": {"grid point": stat(allA[:, 0]), "mean": stat(allA[:, 1]), "mean_closer_pct": float(100 * np.mean(allA[:, 1] < allA[:, 0])),
                       "by_structure": {p: {"n": len(A[p]), "grid point": float(np.median([v[0] for v in A[p]])), "mean": float(np.median([v[1] for v in A[p]]))} for p in IDS}},
            "nearest deposited within 2.4 A": {"grid point": stat(Wd[:, 0]), "mean": stat(Wd[:, 1]), "mean_closer_pct": float(100 * np.mean(Wd[:, 1] < Wd[:, 0]))},
            "not placed": {"one carried water": stat(B[:, 0]), "mean of carried": stat(B[:, 1])}}


def chance(a):
    """the site table's control for these counts: the same grouping with every list replaced by a random-order list"""
    t = json.load(open(os.path.join(a.sites, "sites.json")))["tables"]["new_sites"]
    return {"sites": sorted(r[1] for r in t[ST.NEW_KINDS[1]]["random_order"]), "far_from_any_deposited": sorted(r[1] for r in t[ST.NEW_KINDS[2]]["random_order"])}


def closest_pair(rows):
    """shortest distance between two written positions of one structure"""
    best = np.inf
    for p in IDS:
        x = np.array([[float(w["x"]), float(w["y"]), float(w["z"])] for w in rows if w["structure"] == p])
        if len(x) > 1:
            best = min(best, float(cKDTree(x).query(x, k=2)[0][:, 1].min()))
    return best


def summary(sites, waters):
    T = {"sites": len(sites), "groups": {str(g): sum(s["group"] == str(g) for s in sites) for g in GROUPS},
         "tier_AB": sum(s["group"] in ("1", "2") for s in sites), "far_from_any_deposited": sum(s["far_from_any_deposited"] == "1" for s in sites),
         "group_1_far_from_any_deposited": sum(s["group"] == "1" and s["far_from_any_deposited"] == "1" for s in sites),
         "by_n_placed": {str(k): sum(s["n_placed"] == str(k) for s in sites) for k in range(2, 6)}}
    T["by_structure"] = {p: {st: sum(w["structure"] == p and w["state"] == st for w in waters) for st in STATES} for p in IDS}
    T["placed_by_group"] = {p: {str(g): sum(w["structure"] == p and w["state"] == "placed" and w["group"] == str(g) for w in waters) for g in GROUPS} for p in IDS}
    sh = np.array([float(w["grid_shift"]) for w in waters if w["state"] == "placed"])
    T["position"] = dict(sorted(Counter(w["position"] for w in waters if w["state"] == "placed").items()))
    T["shift"] = {"placed": int(len(sh)), "median": float(np.median(sh)), "p90": float(np.percentile(sh, 90)), "max": float(sh.max()),
                  "grid point kept": int(sum(v for k, v in T["position"].items() if k != "mean"))}
    wr = [w for w in waters if w["state"] in ("placed", "carried")]
    T["written"] = {"n": len(wr), "closest_protein": min(float(w["dist_protein"]) for w in wr), "closest_water": min(float(w["dist_own_water"]) for w in wr),
                    "protein_within_3.5": sum(float(w["dist_protein"]) <= 3.5 for w in wr), "protein_within_2.4": sum(float(w["dist_protein"]) < 2.4 for w in wr),
                    "carried_protein_within_2.4": sum(float(w["dist_protein"]) < 2.4 and w["state"] == "carried" for w in wr), "closest_candidate": closest_pair(wr)}
    T["in_pdb"] = {p: sum(w["structure"] == p and w["state"] in ("placed", "carried") for w in waters) for p in IDS}
    return T


def pdb_text(pid, rows):
    notes = [f"Candidate new water sites of {pid}: sites that the DowserPy water-site network places in two or more of the five Complex I structures and that no "
             "structure models (water_ab/scripts/candidates.py). Same coordinate frame as the deposited model.",
             "Chain t, u, v = this structure's list places the site: t = the site has a tier A or B water and a density peak, u = a tier A or B water, v = tiers C and D only. "
             f"Chain {CARRIED} = this structure does not place the site; the position is carried over from the structures that do.",
             "Residue number = site number of results_sites/complex1_sites.csv (S00341 -> 341). Occupancy = this structure's score (0.00 for a carried position). "
             "B-factor = number of structures that place the site.",
             "Positions: mean of the structure's grid point and the waters of the other structures carried into it; not refined against a map."]
    L = ["REMARK   " + ln for note in notes for ln in textwrap.wrap(note, 70)]
    for n, r in enumerate(rows, 1):
        L.append("HETATM%5d  O   HOH %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f           O" % (
            n, r["chain"], int(r["resnum"]), float(r["x"]), float(r["y"]), float(r["z"]), min(float(r["score"]), 1.0) if r["state"] == "placed" else 0.0, float(r["n_placed"])))
    return "\n".join(L + ["END"]) + "\n"


def pml_text(pid):
    L = [f"# PyMOL: candidate new water sites of {pid} next to the deposited model. Run in this folder: pymol {pid}_candidates.pml",
         f"fetch {pid}, deposited, async=0", f"# or: load /your/path/{pid}.pdb, deposited",
         f"load {pid}_candidates.pdb, cand", "hide everything, cand", "show spheres, cand", "set sphere_scale, 0.35, cand"]
    L += [f"color {c}, cand and chain {k}" for k, c in COLOR.items()]
    L += ["# t (red) = tier A or B water and a density peak, u (orange) = tier A or B water, v (yellow) = tiers C and D, 0 (grey) = carried from other structures",
          "# one site, e.g. S00341:  zoom cand and resi 341, 12;  show sticks, byres (deposited within 5 of (cand and resi 341))", "zoom cand"]
    return "\n".join(L) + "\n"


def render_md(sites, waters, J):
    T, P, Ch = J["tables"], J["pilot"], J["chance"]
    L = ["# Candidate new water sites of Complex I, as files for a molecular viewer", "",
         f"**{T['sites']} sites** that two or more of the five structures place and that no structure models (class `new` of the site table, `results_sites/`). "
         f"{T['tier_AB']} have a tier A or B water, {T['groups']['1']} of those also a density peak; {T['far_from_any_deposited']} have no deposited water of any structure within 2.4 A "
         f"({T['group_1_far_from_any_deposited']} of group 1).", "",
         f"Chance level: the same grouping with random-order lists gives {Ch['sites'][0]}-{Ch['sites'][-1]} such sites against {T['sites']}, and "
         f"{Ch['far_from_any_deposited'][0]}-{Ch['far_from_any_deposited'][-1]} against {T['far_from_any_deposited']} for the stricter set. Most of the agreement between structures comes "
         "from cavities having the same shape; the groups below order the sites by the other evidence. These are candidates to look at, not confirmed waters.", "",
         "| Group | chain | sites |", "|---|---|---|"]
    L += [f"| {g}: {GROUPS[g]} | {CHAIN[g]} | {T['groups'][str(g)]} |" for g in GROUPS]
    L += ["", "Placed in " + ", ".join(f"{k} structures: {v}" for k, v in T["by_n_placed"].items()) + ".", "",
          "## Per structure", "",
          "| Structure | placed (group 1 / 2 / 3) | carried from other structures | site table: a water of the structure within 2.4 A | site table: no room | site table: not comparable "
          "| mean position: protein within 2 A / a water within 2.4 A / another candidate within 2.4 A | waters in the PDB file |", "|---|---|---|---|---|---|---|---|"]
    for p in IDS:
        b, g = T["by_structure"][p], T["placed_by_group"][p]
        L.append(f"| {p} | {b['placed']} ({g['1']} / {g['2']} / {g['3']}) | {b['carried']} | {b[OCCUPIED[0]] + b[OCCUPIED[1]]} | {b['no room']} | {b['not comparable']} | "
                 f"{b[NEAR_PROTEIN]} / {b[NEAR_WATER]} / {b[CROWDED]} | {T['in_pdb'][p]} |")
    sh, wr = T["shift"], T["written"]
    L += ["", "Placed = the structure's list places the site. Carried = it does not: the site table says the structure has room there and no water of its own within 2.4 A (the place is "
          "outside its search grid, scored below 0.5, or open), and the mean of the waters carried over from the structures that do place it is 2 A or more from the protein, more than "
          "2.4 A from every water of the structure, and not within 2.4 A of the carried position of a better site. A carried position is a transfer, not a second placement. "
          "The three `site table` columns are the site table's own cells (not comparable = the surrounding chain is missing or does not fit); the next column is where the "
          "site table has room but the mean position fails. All of those are in the table only.", "",
          "## Positions", "",
          f"A placed position is the mean of the structure's own grid point and the site's placed waters of the other structures carried into it. It moves the water by a median of "
          f"{sh['median']:.2f} A (90% below {sh['p90']:.2f} A, largest {sh['max']:.2f} A). {sh['grid point kept']} of {sh['placed']} keep the grid point: "
          + "; ".join(f"{v} {k.split(': ')[-1]}" for k, v in T["position"].items() if k != "mean") + ". "
          f"Of the {wr['n']} written positions the closest protein atom is {wr['closest_protein']:.2f} A away and the closest other water of the structure {wr['closest_water']:.2f} A; "
          f"{wr['protein_within_3.5']} have a protein atom within 3.5 A, {wr['protein_within_2.4']} within 2.4 A ({wr['carried_protein_within_2.4']} of them carried), which is short for a water. "
          f"No two candidates of one file are closer than {wr['closest_candidate']:.2f} A.", "",
          "Tested on sites that two or more structures place and where a deposited water is known (distance to that water):", "",
          "| | waters | median distance, A | within 0.5 A, % | within 1 A, % |", "|---|---|---|---|---|"]
    for name, k in (("deposited water in the site, structure places the site: own grid point", ("placed", "grid point")), ("... mean of grid point and carried waters", ("placed", "mean")),
                    ("nearest deposited water within 2.4 A of the grid point: own grid point", ("nearest deposited within 2.4 A", "grid point")),
                    ("... mean of grid point and carried waters", ("nearest deposited within 2.4 A", "mean")),
                    ("deposited water in the site, structure does not place the site: one carried water", ("not placed", "one carried water")),
                    ("... mean of the carried waters", ("not placed", "mean of carried"))):
        v = P[k[0]][k[1]]
        L.append(f"| {name} | {v['n']} | {v['median']:.2f} | {v['within_0.5']:.0f} | {v['within_1']:.0f} |")
    L += ["", f"The mean is closer than the grid point for {P['placed']['mean_closer_pct']:.0f}% of the waters of the first pair of rows and {P['nearest deposited within 2.4 A']['mean_closer_pct']:.0f}% "
          "of the second; medians by structure (grid point -> mean): " + ", ".join(f"{p} {v['grid point']:.2f} -> {v['mean']:.2f}" for p, v in P["placed"]["by_structure"].items())
          + ". Rows 1-2 and 5-6 use sites grouped by 1 A links, which shortens every distance in them; rows 3-4 pick the deposited water by its distance to the grid point, which favours "
          "the grid point. The choice of the mean over the grid point was made on rows 1-2, so they are not an independent test of it. The test is on modelled waters; the "
          "candidates have none, so their accuracy is taken to be similar, not measured.", "",
          "## Group 1 sites placed in the most structures (first 20)", "", "| Site | placed in | nearest deposited water, A | " + " | ".join(IDS) + " |", "|---|---|---|" + "---|" * len(IDS)]
    for s in sorted((s for s in sites if s["group"] == "1"), key=lambda s: (-int(s["n_placed"]), s["site"]))[:20]:
        L.append(f"| {s['site']} | {s['n_placed']} | {float(s['nearest_deposited']):.1f} | " + " | ".join(
            (f"rank {s[p + '_rank']} {s[p + '_tier']}, {s[p + '_nearest_atom']}" if s[f"{p}_rank"] else s[f"{p}_state"]) for p in IDS) + " |")
    L += ["", "Files: `candidate_sites.csv` (one row per site), `candidate_waters.csv` (one row per site and structure: state, chain and residue number in the PDB file, position, "
          "shift from the grid point, rank, tier, score, density peak, nearest protein atom and its distance, nearest other water of the structure), `<id>_candidates.pdb` "
          "(chain = group or carried, residue number = site number, occupancy = score, B-factor = number of structures that place the site), `<id>_candidates.pml` (PyMOL), `candidates.json`."]
    return "\n".join(L) + "\n"


def write_out(d, sites, waters, J, pdb=None, md=None):
    os.makedirs(d, exist_ok=True)
    for name, rows in (("candidate_sites.csv", sites), ("candidate_waters.csv", waters)):
        with open(os.path.join(d, name), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    json.dump(J, open(os.path.join(d, "candidates.json"), "w"), indent=1)
    for p in IDS:
        rows = sorted((w for w in waters if w["structure"] == p and w["state"] in ("placed", "carried")), key=lambda r: int(r["resnum"]))
        open(os.path.join(d, f"{p}_candidates.pdb"), "w").write(pdb_text(p, rows) if pdb is None or p not in pdb else pdb[p])
        open(os.path.join(d, f"{p}_candidates.pml"), "w").write(pml_text(p))
    open(os.path.join(d, "candidates.md"), "w").write(render_md(sites, waters, J) if md is None else md)


def read_out(d):
    return (list(csv.DictReader(open(os.path.join(d, "candidate_sites.csv")))), list(csv.DictReader(open(os.path.join(d, "candidate_waters.csv")))),
            json.load(open(os.path.join(d, "candidates.json"))))


def cmd_run(a):
    G = load(a)
    sites, waters = build(G)
    J = {"settings": {"sites": a.sites, "list": a.list, "clash": XS.CLASH, "min_sep": MIN_SEP}, "chance": chance(a), "pilot": accuracy(G), "tables": summary(sites, waters)}
    write_out(a.out, sites, waters, json.loads(json.dumps(J)))
    print(open(os.path.join(a.out, "candidates.md")).read())


# ----------------------------------------------------------------------------- check
def num(x):
    """a table value as a number; not a number if it is empty or not one, so that a comparison with it fails instead of stopping the check"""
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def parse_pdb(path):
    """HETATM records by fixed columns: (chain, resnum) -> (x, y, z, occupancy, B)"""
    out = {}
    for ln in open(path):
        if ln.startswith("HETATM"):
            out[(ln[21], int(ln[22:26]))] = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]), float(ln[54:60]), float(ln[60:66]))
    return out


def run_checks(a, d, G, F):
    """The files in folder d. Every line names the defect it is there to catch. Returns [(line, passed, detail)]."""
    import gemmi
    from Bio.PDB import PDBParser
    sites, waters, J = read_out(d)
    out = []

    def say(name, ok, detail=""):
        out.append((name, bool(ok), detail))

    S = {s["site"]: s for s in G["S"]}
    # 1. which sites
    want = [s["site"] for s in candidate_sites(G["S"])]
    have = [s["site"] for s in sites]
    sj = json.load(open(os.path.join(a.sites, "sites.json")))["tables"]["new_sites"]["and no placed water within 2.4 A of a deposited water of its structure"]
    sk = json.load(open(os.path.join(a.sites, "sites.json")))["tables"]["new_sites"]["and no deposited water of any structure within 2.4 A"]
    n_ab, n_g1, n_far = sum(s["group"] in ("1", "2") for s in sites), sum(s["group"] == "1" for s in sites), sum(s["far_from_any_deposited"] == "1" for s in sites)
    say("the sites are exactly the site table's new sites placed in two or more structures, and their counts equal the site table's own summary "
        "[a site dropped or added; a count that drifted from the reviewed table]",
        have == want and (len(have), n_ab, n_g1, n_far) == (sj["placed_in"][1], sj["2+ tier_AB"], sj["2+ tier_AB_peak"], sk["placed_in"][1]),
        f"{len(have)} sites, {n_ab} with a tier A or B water, {n_g1} also with a density peak, {n_far} far from any deposited water")
    if have != want:
        return out
    # 2. site rows
    bad = Counter()
    for s in sites:
        t = S[s["site"]]
        g = group_of(t)
        for k, v in (("group", str(g)), ("group_name", GROUPS[g]), ("n_placed", t["n_placed"]), ("best_tier", t["best_tier"]), ("best_score", t["best_score"]),
                     ("n_density_peak", t["n_density_peak"]), ("nearest_deposited", t["nearest_deposited"]), ("spread", t["spread"]),
                     ("far_from_any_deposited", str(int(float(t["nearest_deposited"]) > MIN_SEP)))):
            bad[k] += s[k] != v
        for p in IDS:
            bad["rank"] += s[f"{p}_rank"] != t[f"{p}_rank"]
            bad["tier"] += s[f"{p}_tier"] != t[f"{p}_tier"]
            bad["placed state"] += (s[f"{p}_state"] == "placed") != t[f"{p}_state"].startswith("placed")
    say("every site row carries its own site's group, counts, tiers and ranks [rows swapped; a group or tier edited]", sum(bad.values()) == 0,
        "; ".join(f"{k}: {v}" for k, v in bad.items() if v) or f"{len(sites)} rows")
    # 3. water rows: one per site and structure, in step with the site rows and the list
    L = {(r["structure"], r["rank"]): r for p in IDS for r in G["N"][p]["rows"]}
    keys = [(w["site"], w["structure"]) for w in waters]
    bad = Counter()
    srow = {s["site"]: s for s in sites}
    for w in waters:
        s = srow.get(w["site"])
        if s is None:
            bad["unknown site"] += 1
            continue
        p = w["structure"]
        bad["state"] += w["state"] != s[f"{p}_state"]
        bad["site columns"] += (w["group"], w["n_placed"], w["far_from_any_deposited"], w["nearest_deposited"]) != (s["group"], s["n_placed"], s["far_from_any_deposited"], s["nearest_deposited"])
        if w["state"] == "placed":
            r = L.get((p, s[f"{p}_rank"]))
            bad["list columns"] += r is None or any(w[k] != r[k] for k in ("rank", "tier", "score", "density_peak", "peak_height"))
        else:
            bad["list columns"] += any(w[k] for k in ("rank", "tier", "score", "density_peak", "peak_height", "grid_shift"))
        chain = CHAIN[int(s["group"])] if w["state"] == "placed" else CARRIED if w["state"] == "carried" else ""
        bad["chain or number"] += (w["chain"], w["resnum"]) != (chain, str(int(w["site"][1:])) if chain else "")
    ncar = Counter(w["site"] for w in waters if w["state"] == "carried")
    bad["n_carried"] = sum(int(s["n_carried"]) != ncar[s["site"]] for s in sites)
    say("the water table has one row per site and structure, with the list's rank, tier, score and density flag of that water, and the chain and number the PDB file uses "
        "[a row lost; scores swapped between waters; a carried position passed off as placed]",
        keys == [(s, p) for s in have for p in IDS] and sum(bad.values()) == 0, "; ".join(f"{k}: {v}" for k, v in bad.items() if v) or f"{len(waters)} rows")
    if keys != [(s, p) for s in have for p in IDS]:
        return out
    # 4. positions and states from a fresh carry of the candidate waters
    worst, wrong = 0.0, Counter()
    Cs = all_cells(G, [S[k] for k in have], F)
    for w in waters:
        c = Cs[(w["site"], w["structure"])]
        wrong["state"] += c["state"] != w["state"]
        wrong["position kind"] += c["position"] != w["position"] or str(c["n_averaged"]) != w["n_averaged"]
        if c["pos"] is None:
            wrong["empty"] += any(w[k] for k in ("x", "y", "z", "nearest_atom", "dist_protein", "dist_own_water"))
            continue
        worst = max(worst, float(np.abs(np.array([float(w["x"]), float(w["y"]), float(w["z"])]) - c["pos"]).max()))
        wrong["nearest atom"] += w["nearest_atom"] != c["nearest_atom"]
        wrong["shift"] += w["state"] == "placed" and not (c["grid_shift"] is not None and abs(num(w["grid_shift"]) - c["grid_shift"]) <= 6e-4)
    say("every position and state follows from a fresh carry of the site's placed waters and the spacing rule [a position moved; a state edited; a stored carry from another fit]",
        worst < 6e-4 and sum(wrong.values()) == 0, f"largest difference {worst:.1e} A; " + ("; ".join(f"{k}: {v}" for k, v in wrong.items() if v) or "states agree"))
    # 5. distances by another route: the deposited model read by gemmi
    off, n_close, n_near = 0, 0, 0
    for p in IDS:
        if p not in G.setdefault("_gemmi", {}):
            st = gemmi.read_structure(os.path.join(a.ci_dir, f"{p}.pdb"))
            G["_gemmi"][p] = (cKDTree(np.array([at.pos.tolist() for ch in st[0] for res in ch for at in res if res.name != "HOH"])),
                              cKDTree(np.array([at.pos.tolist() for ch in st[0] for res in ch for at in res if res.name == "HOH" and at.name == "O"])))
        tree, wat = G["_gemmi"][p]
        rows = [w for w in waters if w["structure"] == p and w["x"]]
        xyz = np.array([[float(w["x"]), float(w["y"]), float(w["z"])] for w in rows])
        for w, dq, dd in zip(rows, tree.query(xyz)[0], wat.query(xyz)[0]):
            off += abs(dq - float(w["dist_protein"])) > 2e-3 or dd < float(w["dist_own_water"]) - 2e-3
            if w["state"] in ("placed", "carried"):
                n_close += dq < XS.CLASH - 2e-3 and w["position"] in ("mean", "mean of carried")
                n_near += min(dd, float(w["dist_own_water"])) < MIN_SEP - 2e-3 and not w["position"].startswith("grid point")
    say("distances read again with another PDB reader: to the protein as in the table, to the deposited waters not shorter than the table's nearest water; no averaged position "
        "within 2 A of a protein atom or within 2.4 A of another water of the structure [a water inside the protein; a transfer onto a modelled water]",
        off == 0 and n_close == 0 and n_near == 0, f"{off} distances differ, {n_close} too close to the protein, {n_near} beside a water of the structure")
    # 6. the PDB files
    bad, used_ok, n_atoms = Counter(), True, 0
    for p in IDS:
        path = os.path.join(d, f"{p}_candidates.pdb")
        rows = {(w["chain"], int(w["resnum"])): w for w in waters if w["structure"] == p and w["state"] in ("placed", "carried")}
        atoms = parse_pdb(path)
        n_atoms += len(atoms)
        bad["atoms"] += set(atoms) != set(rows)
        for k in set(atoms) & set(rows):
            w, v = rows[k], atoms[k]
            bad["coordinates"] += max(abs(v[0] - float(w["x"])), abs(v[1] - float(w["y"])), abs(v[2] - float(w["z"]))) > 1e-6
            bad["occupancy"] += not abs(v[3] - (round(min(num(w["score"]), 1.0), 2) if w["state"] == "placed" else 0.0)) <= 1e-6
            bad["B-factor"] += not abs(v[4] - num(w["n_placed"])) <= 1e-6
        lines = open(path).read().split("\n")
        bad["format"] += any(len(ln) > 80 for ln in lines) or len([ln for ln in lines if ln.startswith("HETATM")]) != len(atoms)
        used = {ln[21] for ln in open(os.path.join(a.ci_dir, f"{p}.pdb")) if ln.startswith(("ATOM  ", "HETATM"))} | set("wxyz")
        used_ok &= not ({k[0] for k in atoms} & used)
        g = gemmi.read_structure(path)
        ga = {(ch.name, res.seqid.num): at.pos.tolist() for ch in g[0] for res in ch for at in res}
        b = PDBParser(QUIET=True).get_structure(p, path)
        ba = {(ch.id, res.id[1]): at.coord.tolist() for ch in b[0] for res in ch for at in res}
        bad["two readers"] += set(ga) != set(atoms) or set(ba) != set(atoms) or any(
            max(abs(x - y) for x, y in zip(ga[k], atoms[k][:3])) > 1e-3 or max(abs(x - y) for x, y in zip(ba[k], atoms[k][:3])) > 1e-3 for k in atoms if k in ga and k in ba)
        bad["script"] += open(os.path.join(d, f"{p}_candidates.pml")).read() != pml_text(p)
    say("the PDB files hold exactly the placed and carried rows of the table, at the table's coordinates, with chain, number, occupancy and B-factor as stated; two other "
        "readers see the same atoms; chain letters are unused by the deposited model and the water lists [a file out of step with the table; a chain that collides]",
        sum(bad.values()) == 0 and used_ok, "; ".join(f"{k}: {v}" for k, v in bad.items() if v) or f"{n_atoms} atoms in {len(IDS)} files")
    # 7. spacing inside each file, from the PDB files
    near = 0
    for p in IDS:
        x = np.array([v[:3] for v in parse_pdb(os.path.join(d, f"{p}_candidates.pdb")).values()])
        near += len(cKDTree(x).query_pairs(MIN_SEP - 2e-3)) if len(x) > 1 else 0
    say("no two candidates of one file are closer than 2.4 A [two sites carried into the same place; averaged positions that ran into each other]", near == 0, f"{near} pairs")
    # 8. the numbers
    fresh = json.loads(json.dumps({"chance": chance(a), "pilot": accuracy(dict(G, Cy=F)), "tables": summary(sites, waters)}))
    stale = [k for k in fresh if json.dumps(fresh[k], sort_keys=True) != json.dumps(J.get(k), sort_keys=True)]
    say("the tables in candidates.json equal a recount from the two files, and the position test equals a fresh run on a fresh carry [an edited or stale number]",
        not stale, "differ: " + ", ".join(stale) if stale else "tables and position test")
    md = open(os.path.join(d, "candidates.md")).read()
    say("candidates.md is the rendering of the files [a report older than the tables; an edited number]", md == render_md(sites, waters, J), f"{len(md.splitlines())} lines")
    v = viewer(a, d, waters)
    say("PyMOL, run with the delivered scripts, shows each model with exactly the table's candidates, at the table's coordinates, on chains of their own, one colour per chain, "
        "none inside the model [a file a viewer reads differently from the table]" + ("" if v else " (SKIPPED: PyMOL is not installed)"), v is None or v[0], "" if v is None else v[1])
    return out


def fresh_carry(G):
    """the placed waters of all sites carried again (only sites that two or more structures place are used)"""
    X, N = G["X"], G["N"]
    F = {}
    for s in IDS:
        k = N[s]["n_placed"]
        for t in IDS:
            if s != t:
                _, _, _, xyz, fitted = XS.carry(X.S[s], X.S[t], X.map[(s, t)], N[s]["xyz"][:k], X.tree[s])
                F[f"{s}>{t}:xyz"], F[f"{s}>{t}:fitted"] = xyz, fitted
    return F


def tampered(sites, waters, J, d0):
    """broken copies: name -> (sites, waters, J, pdb texts or None, md or None)"""
    out = {}

    def fresh():
        return copy.deepcopy(sites), copy.deepcopy(waters), copy.deepcopy(J)

    def recount(j, s, w):
        j["tables"] = summary(s, w)
        return j

    p = IDS[0]
    s, w, j = fresh()
    gone = s[5]["site"]
    out["a site dropped from both tables, numbers recounted"] = ([r for r in s if r["site"] != gone], [r for r in w if r["site"] != gone], recount(j, [r for r in s if r["site"] != gone], [r for r in w if r["site"] != gone]))
    s, w, j = fresh()
    k = next(i for i, r in enumerate(s) if r["group"] == "2")
    s[k].update(group="1", group_name=GROUPS[1])
    for r in w:
        if r["site"] == s[k]["site"]:
            r["group"] = "1"
            if r["state"] == "placed":
                r["chain"] = CHAIN[1]
    out["a site moved from group 2 to group 1 in both tables and the PDB files, numbers recounted"] = (s, w, recount(j, s, w))
    s, w, j = fresh()
    a_, b_ = [i for i, r in enumerate(w) if r["structure"] == p and r["state"] == "placed"][:2]
    for c in ("score", "tier", "rank"):
        w[a_][c], w[b_][c] = w[b_][c], w[a_][c]
    out["rank, tier and score swapped between two placed waters"] = (s, w, j)
    s, w, j = fresh()
    k = next(i for i, r in enumerate(w) if r["state"] == "placed" and float(r["grid_shift"]) > 0.2)
    w[k]["x"] = f"{float(w[k]['x']) + 0.4:.3f}"
    out["a placed position moved by 0.4 A in the table and the PDB file"] = (s, w, j)
    s, w, j = fresh()
    k = next(i for i, r in enumerate(w) if r["state"] == "carried")
    w[k].update(state="placed", chain=CHAIN[int(w[k]["group"])], grid_shift="0.000", score="0.500000")
    for r in s:
        if r["site"] == w[k]["site"]:
            r[f"{w[k]['structure']}_state"] = "placed"
            r["n_carried"] = str(int(r["n_carried"]) - 1)
    out["a carried position relabelled placed in both tables and the PDB file, numbers recounted"] = (s, w, recount(j, s, w))
    s, w, j = fresh()
    k = next(i for i, r in enumerate(w) if r["state"] == OCCUPIED[1])
    w[k].update(state="carried", chain=CARRIED, resnum=str(int(w[k]["site"][1:])))
    for r in s:
        if r["site"] == w[k]["site"]:
            r[f"{w[k]['structure']}_state"] = "carried"
            r["n_carried"] = str(int(r["n_carried"]) + 1)
    out["a position beside a water of the structure written as carried, numbers recounted"] = (s, w, recount(j, s, w))
    s, w, j = fresh()
    k = next(i for i, r in enumerate(w) if r["state"] == CROWDED)
    w[k].update(state="carried", chain=CARRIED, resnum=str(int(w[k]["site"][1:])))
    for r in s:
        if r["site"] == w[k]["site"]:
            r[f"{w[k]['structure']}_state"] = "carried"
            r["n_carried"] = str(int(r["n_carried"]) + 1)
    out["a carried position within 2.4 A of a better site's written as carried, numbers recounted"] = (s, w, recount(j, s, w))
    s, w, j = fresh()
    k = next(i for i, r in enumerate(w) if r["state"] == "placed")
    w[k]["dist_protein"] = f"{float(w[k]['dist_protein']) + 0.5:.3f}"
    out["a distance to the protein edited"] = (s, w, j)
    pdb0 = {q: open(os.path.join(d0, f"{q}_candidates.pdb")).read() for q in IDS}
    lines = pdb0[p].split("\n")
    i = next(i for i, ln in enumerate(lines) if ln.startswith("HETATM"))
    moved = lines[:i] + [lines[i][:30] + "%8.3f" % (float(lines[i][30:38]) + 0.5) + lines[i][38:]] + lines[i + 1:]
    out["PDB file: one atom moved by 0.5 A"] = (*fresh(), {p: "\n".join(moved)})
    out["PDB file: one atom deleted"] = (*fresh(), {p: "\n".join(lines[:i] + lines[i + 1:])})
    out["PDB file: a chain letter the deposited model uses"] = (*fresh(), {p: "\n".join(ln[:21] + "A" + ln[22:] if ln.startswith("HETATM") and ln[21] == CHAIN[1] else ln for ln in lines)})
    out["PDB file: occupancies set to 1.00"] = (*fresh(), {p: "\n".join(ln[:54] + "  1.00" + ln[60:] if ln.startswith("HETATM") else ln for ln in lines)})
    s, w, j = fresh()
    j["tables"]["groups"]["1"] += 10
    out["candidates.json: the number of group 1 sites edited"] = (s, w, j)
    s, w, j = fresh()
    j["pilot"]["placed"]["mean"]["median"] -= 0.1
    out["candidates.json: the position test edited in favour of the mean"] = (s, w, j)
    s, w, j = fresh()
    md = render_md(s, w, j)
    out["candidates.md: a number edited"] = (s, w, j, None, md.replace(f"**{j['tables']['sites']} sites**", f"**{j['tables']['sites'] + 1} sites**"))
    return out


def pymol_load(a, d, p):
    """the delivered PyMOL script for structure p, with the deposited model read from disk instead of fetched"""
    from pymol import cmd
    cmd.reinitialize()
    cmd.feedback("disable", "all", "everything")
    model, cwd = os.path.abspath(os.path.join(a.ci_dir, p + ".pdb")), os.getcwd()
    os.chdir(d)
    try:
        for ln in open(f"{p}_candidates.pml"):
            ln = ln.strip()
            if ln and not ln.startswith("#"):
                cmd.do(ln.replace(f"fetch {p}, deposited, async=0", f"load {model}, deposited"))
    finally:
        os.chdir(cwd)
    return cmd


def viewer(a, d, waters):
    """load test in PyMOL, if it is installed: the deposited model and the candidate file together, with the delivered script"""
    try:
        import pymol  # noqa: F401
    except ImportError:
        return None
    bad, n = Counter(), 0
    for p in IDS:
        cmd = pymol_load(a, d, p)
        rows = {(w["chain"], w["resnum"]): w for w in waters if w["structure"] == p and w["state"] in ("placed", "carried")}
        atoms = {(at.chain, at.resi): at.coord for at in cmd.get_model("cand").atom}
        n += len(atoms)
        bad["atoms"] += set(atoms) != set(rows)
        bad["coordinates"] += sum(max(abs(float(rows[k][c]) - atoms[k][i]) for i, c in enumerate("xyz")) > 2e-3 for k in set(atoms) & set(rows))
        bad["model"] += cmd.count_atoms("deposited") < 10000
        bad["shared chains"] += len(set(cmd.get_chains("cand")) & set(cmd.get_chains("deposited")))
        bad["inside the model"] += cmd.count_atoms("cand within 1.9 of (deposited and not resn HOH)")
        cols = set()
        cmd.iterate("cand", "cols.add((chain, color))", space={"cols": cols})
        bad["colours"] += not (len(cols) == len({c for c, _ in cols}) == len({k for _, k in cols}) == len({w["chain"] for w in rows.values()}))
    return sum(bad.values()) == 0, "; ".join(f"{k}: {v}" for k, v in bad.items() if v) or f"{n} candidates beside {len(IDS)} models"


def cmd_figure(a):
    """one site in one structure, rendered with PyMOL: the candidate, its neighbours and the residues around it"""
    sites, waters, _ = read_out(a.out)
    w = next(w for w in waters if w["site"] == a.site and w["structure"] == a.structure and w["state"] in ("placed", "carried"))
    cmd = pymol_load(a, a.out, a.structure)
    me = f"cand and chain {w['chain']} and resi {w['resnum']}"
    cmd.do("hide everything")
    cmd.do(f"select near, byres (deposited within 7 of ({me}))")
    cmd.do("show sticks, near and not resn HOH")
    cmd.do("show spheres, cand within 12 of (%s)" % me)
    cmd.do("show nb_spheres, deposited and resn HOH within 12 of (%s)" % me)
    cmd.do("color grey80, deposited and elem C")
    cmd.do("color marine, deposited and resn HOH")
    cmd.do("set sphere_scale, 0.3")
    cmd.do(f"set sphere_scale, 0.45, {me}")
    cmd.do(f"distance hb, {me}, (near and (elem N or elem O) and not resn HOH), 3.5")
    cmd.do("hide labels, hb")
    cmd.do("set dash_color, grey40")
    cmd.do("bg_color white")
    cmd.do("set ray_opaque_background, 1")
    cmd.do(f"orient near within 9 of ({me})")
    cmd.do(f"zoom {me}, 9")
    out = os.path.join(a.out, f"example_{a.site}_{a.structure}.png")
    cmd.png(out, width=1400, height=1000, dpi=200, ray=1)
    print("wrote", out, "-", w["state"], "position", w["x"], w["y"], w["z"], "nearest atom", w["nearest_atom"], w["dist_protein"])


def cmd_check(a):
    G = load(a)
    F = fresh_carry(G)
    res = run_checks(a, a.out, G, F)
    for k, (name, ok, detail) in enumerate(res):
        print(f"{k + 1:2d} [{'ok' if ok else 'FAIL'}] {name}" + (f" - {detail}" if detail else ""), flush=True)
    good = all(ok for _, ok, _ in res)
    sites, waters, J = read_out(a.out)
    if a.tamper:
        print("\nbroken copies (each has to fail):")
        lines, fired = [name for name, _, _ in res], set()
        for what, t in tampered(sites, waters, J, a.out).items():
            t = tuple(t) + (None,) * (5 - len(t))
            with tempfile.TemporaryDirectory() as d:
                write_out(d, t[0], t[1], t[2], t[3], t[4])
                failed = [lines.index(name) + 1 for name, ok, _ in run_checks(a, d, G, F) if not ok]
            fired.update(failed)
            print(f"[{'caught' if failed else 'NOT CAUGHT'}] {what} - by line {', '.join(map(str, failed)) or '-'}", flush=True)
            good &= bool(failed)
        quiet = [k + 1 for k in range(len(lines)) if k + 1 not in fired]
        print("lines that no broken copy sets off: " + (", ".join(map(str, quiet)) if quiet else "none"))
    print("PASS" if good else "FAIL")
    raise SystemExit(0 if good else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run", "check", "figure"])
    ap.add_argument("--ci-dir", default="../../wang-py/dowsernn/test_data", help="folder with the 5 Complex I PDB files")
    ap.add_argument("--list", default="results_waters_stage2", help="the water list the site table was built from")
    ap.add_argument("--sites", default="results_sites", help="the site table (sites.py)")
    ap.add_argument("--store", default="data/sites")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--out", default="results_candidates")
    ap.add_argument("--tamper", action="store_true", help="check: also build broken copies of the files and require the check to fail on each")
    ap.add_argument("--site", default="S00341", help="figure: the site to draw")
    ap.add_argument("--structure", default="8OM1", help="figure: the structure to draw it in")
    a = ap.parse_args()
    {"run": cmd_run, "check": cmd_check, "figure": cmd_figure}[a.cmd](a)
