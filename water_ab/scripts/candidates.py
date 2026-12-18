#!/usr/bin/env python3
"""Candidate new water sites of Complex I as files for a molecular viewer.

Candidates are the sites of the site table (sites.py) with class "new" (no deposited water in the site, every placed
water more than 2.4 A from the deposited waters of its structure) that two or more structures place.

A PDB file holds the waters that its own structure's list places in those sites, at the list's coordinates (the same
atoms as in <list>/<ID>_waters.pdb; results_waters_stage2 by default). Nothing is transferred from other structures and no position is
averaged: both were tried and dropped (candidates.md says why). Where a structure does not place a site, the table
repeats the site table's cell for it (room, no room, not comparable) and nothing is written to the PDB file.

Coding of a PDB file
  chain          t, u, v = no deposited water of any structure within 2.4 A of the site, by group of the site:
                 t = the site has a tier A or B water and a density peak (not always in this structure),
                 u = a tier A or B water, v = tiers C and D only.
                 0 = a deposited water of another structure lies within 2.4 A (any group).
  residue number site number of the site table's complex1_sites.csv (S00341 -> 341)
  occupancy      this water's own score in this structure
  B-factor       number of structures that place the site

  python3 scripts/candidates.py run     # -> <out>/candidate_sites.csv, candidate_waters.csv, <id>_candidates.pdb,
                                        #    <id>_candidates.pml, candidates.json, candidates.md
  python3 scripts/candidates.py check   # files against the site table, the list, the structures (two more PDB
                                        # readers and PyMOL), a fresh carry; --tamper: broken copies have to fail
  python3 scripts/candidates.py figure  # one site drawn with PyMOL (--site S00341 --structure 7O71)
"""
import argparse
import copy
import csv
import json
import os
import sys
import tempfile
import textwrap
from collections import Counter

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import mapcheck as MC  # noqa: E402
import sites as ST  # noqa: E402
import xstruct as XS  # noqa: E402
from followup import MIN_SEP  # noqa: E402

IDS = ST.IDS
GROUPS = {1: "tier A or B water and a density peak", 2: "tier A or B water, no density peak", 3: "tiers C and D only"}
CHAIN = {1: "t", 2: "u", 3: "v"}  # by group, for a site with no deposited water of any structure within 2.4 A
NEAR = "0"                        # a deposited water of another structure within 2.4 A of the site
CHAINS = ("t", "u", "v", NEAR)    # letters that neither the deposited models nor the water-list files (w, x, y, z) use
COLOR = {"t": "magenta", "u": "orange", "v": "yellow", NEAR: "cyan"}  # not red: PyMOL draws deposited water oxygens red
LINEAGE = {"MUS MUSCULUS": "mammal", "BOS TAURUS": "mammal", "YARROWIA LIPOLYTICA": "Y. lipolytica", "CHAETOMIUM THERMOPHILUM": "C. thermophilum"}
R_POLAR, R_CARBON = 3.5, 3.0
SITE = ("site", "group", "group_name", "chain", "n_placed", "placed_in", "n_lineages", "far_from_any_deposited", "nearest_deposited", "best_tier", "best_score",
        "n_density_peak", "n_AB_with_own_peak", "spread", "near_candidate")
NAMES = {"list": "results_waters_stage2", "sites": "results_sites", "note": ""}  # names in the pages and file headers; main() sets them from the arguments
CELL = ("state", "rank", "tier", "score", "density_peak", "nearest_atom")
WATER = ("site", "group", "structure", "state", "room", "chain", "resnum", "x", "y", "z", "rank", "tier", "score", "density_peak", "peak_height", "nearest_atom",
         "nearest_is_hetero", "dist_protein", "dist_carbon", "n_polar", "to_placed", "to_deposited", "n_placed", "far_from_any_deposited")
LIST = ("rank", "tier", "score", "density_peak", "peak_height")


def organism(path):
    for ln in open(path):
        if ln.startswith("SOURCE") and "ORGANISM_SCIENTIFIC:" in ln:
            return ln.split("ORGANISM_SCIENTIFIC:")[1].strip().rstrip(";").strip()
    raise ValueError(f"{path}: no ORGANISM_SCIENTIFIC record")


def lineage(name):
    return next(v for k, v in LINEAGE.items() if name.startswith(k))


def load(a):
    X = XS.Complexes(a.ci_dir)
    N, _ = ST.load_nodes(a, X)
    S, W = ST.read_out(a.sites)
    G = {"X": X, "N": N, "Cy": ST.load_carry(a), "S": S, "W": W, "rank": {p: {r["rank"]: i for i, r in enumerate(N[p]["rows"])} for p in IDS}, "atoms": {}, "lineage": {}}
    for p in IDS:
        path = os.path.join(a.ci_dir, f"{p}.pdb")
        s = C.read_structure(path)
        heavy, el, kp = s["xyz"][~s["is_water"]], s["el"][~s["is_water"]], N[p]["n_placed"]
        assert len(heavy) == N[p]["heavy_tree"].n
        G["atoms"][p] = {"all": cKDTree(heavy), "carbon": cKDTree(heavy[el == "C"]), "polar": cKDTree(heavy[np.isin(el, ["N", "O"])]),
                         "hetero": np.array([ln.startswith("HETATM") for ln, w in zip(s["lines"], s["is_water"]) if not w]),
                         "placed": cKDTree(N[p]["xyz"][:kp]), "dep": cKDTree(N[p]["xyz"][kp:])}
        G["lineage"][p] = lineage(organism(path))
    return G


def group_of(s):
    if s["best_tier"] not in ("A", "B"):
        return 3
    return 1 if int(s["n_density_peak"]) > 0 else 2


def is_far(s):
    return float(s["nearest_deposited"]) > MIN_SEP


def chain_of(s):
    return CHAIN[group_of(s)] if is_far(s) else NEAR


def candidate_sites(S):
    return [s for s in S if s["class"] == "new" and int(s["n_placed"]) >= 2]


def members(G, s):
    """the site's placed waters: structure -> index in that structure's list"""
    return {p: G["rank"][p][s[f"{p}_rank"]] for p in IDS if s[f"{p}_rank"]}


def carried_into(Cy, pl, t):
    return [Cy[f"{p}>{t}:xyz"][i] for p, i in pl.items() if p != t and Cy[f"{p}>{t}:fitted"][i]]


def geom(G, p, xyz):
    """per point: distance to the nearest non-water atom, its index, distance to the nearest carbon, N and O atoms within 3.5 A"""
    A = G["atoms"][p]
    d, j = A["all"].query(xyz)
    return d, j, A["carbon"].query(xyz)[0], np.array([len(k) for k in A["polar"].query_ball_point(xyz, R_POLAR)])


def cell_xyz(s, t):
    return np.array([float(s[f"{t}_{c}"]) for c in "xyz"]) if s[f"{t}_x"] else None


def near_pairs(cand):
    """candidate sites that lie within 2.4 A of each other in some structure's frame (the site table's coordinates:
    the placed water, or the carried position where the structure does not place the site): (site, site) -> shortest distance"""
    out = {}
    for t in IDS:
        rows = [s for s in cand if s[f"{t}_x"]]
        xyz = np.array([cell_xyz(s, t) for s in rows])
        for i, j in cKDTree(xyz).query_pairs(MIN_SEP):
            k = tuple(sorted((rows[i]["site"], rows[j]["site"])))
            out[k] = min(out.get(k, np.inf), float(np.linalg.norm(xyz[i] - xyz[j])))
    return out


def build(G):
    """rows of the two tables"""
    N = G["N"]
    Wsite = {(w["site"], w["structure"]): w for w in G["W"]}
    cand = candidate_sites(G["S"])
    near = {}
    for (i, j) in near_pairs(cand):
        near.setdefault(i, []).append(j)
        near.setdefault(j, []).append(i)
    sites, waters = [], []
    for s in cand:
        g, ch = group_of(s), chain_of(s)
        placed = [p for p in IDS if s[f"{p}_rank"]]
        row = {"site": s["site"], "group": str(g), "group_name": GROUPS[g], "chain": ch, "n_placed": s["n_placed"], "placed_in": "+".join(placed),
               "n_lineages": str(len({G["lineage"][p] for p in placed})), "far_from_any_deposited": str(int(is_far(s))), "nearest_deposited": s["nearest_deposited"],
               "best_tier": s["best_tier"], "best_score": s["best_score"], "n_density_peak": s["n_density_peak"], "spread": s["spread"],
               "near_candidate": "+".join(sorted(near.get(s["site"], [])))}
        both = 0
        for t in IDS:
            r = {k: "" for k in WATER}
            r.update(site=s["site"], group=str(g), structure=t, n_placed=s["n_placed"], far_from_any_deposited=row["far_from_any_deposited"])
            xyz = None
            if t in placed:
                w = Wsite[(s["site"], t)]
                xyz = N[t]["xyz"][G["rank"][t][w["rank"]]]
                r.update(state="placed", chain=ch, resnum=str(int(s["site"][1:])), x=w["x"], y=w["y"], z=w["z"], **{k: w[k] for k in LIST},
                         to_placed=ST.dtext(G["atoms"][t]["placed"].query(xyz, k=2)[0][1]), to_deposited=ST.dtext(G["atoms"][t]["dep"].query(xyz)[0]))
                both += w["tier"] in ("A", "B") and w["density_peak"] == "1"
            else:
                r.update(state=s[f"{t}_state"], room=s[f"{t}_room"], x=s[f"{t}_x"], y=s[f"{t}_y"], z=s[f"{t}_z"], to_placed=s[f"{t}_to_placed"], to_deposited=s[f"{t}_to_deposited"])
                xyz = cell_xyz(s, t)
            if xyz is not None:
                d, j, dc, npol = geom(G, t, xyz[None])
                r.update(nearest_atom=N[t]["heavy_label"][j[0]], nearest_is_hetero=str(int(G["atoms"][t]["hetero"][j[0]])), dist_protein=ST.dtext(d[0]), dist_carbon=f"{dc[0]:.3f}",
                         n_polar=str(npol[0]))
            waters.append(r)
            row.update({f"{t}_{c}": r[c] for c in CELL})
        row["n_AB_with_own_peak"] = str(both)
        sites.append({k: row[k] for k in list(SITE) + [f"{p}_{c}" for p in IDS for c in CELL]})
    return sites, waters


# ----------------------------------------------------------------------------- numbers that do not come from the two tables
def chance(a):
    """the site table's control for the counts: the same grouping with every list replaced by a random-order list"""
    t = json.load(open(os.path.join(a.sites, "sites.json")))["tables"]["new_sites"]
    out = {}
    for name, kind in (("sites", ST.NEW_KINDS[1]), ("far_from_any_deposited", ST.NEW_KINDS[2])):
        out[name] = {"2+": sorted(r[1] for r in t[kind]["random_order"]), "3+": sorted(r[2] for r in t[kind]["random_order"]), "seen_3+": t[kind]["placed_in"][2]}
    return out


def peak_chance(a):
    """the water list's chance level for a density peak, by tier: random cavity points with no modelled water within 2.4 A,
    weighted to the tier's distances from the protein, %"""
    t = json.load(open(os.path.join(a.list, "waters.json")))["by_tier"]["second-stage order"]
    return {k: t[k]["chance_matched"] for k in "ABCD"}


def reference(G):
    """the same contact counts for the deposited waters of the five models: those inside a cavity, and all"""
    out = {}
    for name in ("internal", "all"):
        n = c = nop = 0
        for p in IDS:
            xw = G["N"][p]["xyz"][G["N"][p]["n_placed"]:]
            if name == "internal":
                xw = xw[G["N"][p]["internal"]]
            _, _, dc, npol = geom(G, p, xw)
            n, c, nop = n + len(xw), c + int((dc <= R_CARBON).sum()), nop + int((npol == 0).sum())
        out[name] = {"n": n, "carbon_within_3": c, "no_polar_within_3.5": nop}
    return out


def accuracy(G, a, Cy=None):
    """Grid point or the mean over structures? Sites that two or more structures place. Where a structure places the
    site and has a deposited water in it: distance from that water to the structure's grid point and to the mean of
    the grid point and the site's placed waters of the other structures carried in. Then the same on the maps."""
    N, Cy = G["N"], G["Cy"] if Cy is None else Cy
    lab = {p: {x: j for j, x in enumerate(N[p]["water_label"])} for p in IDS}
    dep = {p: cKDTree(N[p]["xyz"][N[p]["n_placed"]:]) for p in IDS}
    T, Wd, Cn = [], [], []  # in-site test, wider test, candidates
    for s in G["S"]:
        pl = members(G, s)
        if len(pl) < 2:
            continue
        cand = s["class"] == "new"
        for t in pl:
            pts = carried_into(Cy, pl, t)
            if not pts:
                continue
            grid = N[t]["xyz"][pl[t]]
            mean = np.mean([grid] + pts, axis=0)
            rec = {"t": t, "grid": grid, "mean": mean, "k": len(pts), "d_prot": float(N[t]["heavy_tree"].query(mean)[0])}
            if cand:
                Cn.append(rec)
            if s[f"{t}_deposited"]:
                truth = N[t]["xyz"][N[t]["n_placed"] + lab[t][s[f"{t}_deposited"]]]
                T.append(dict(rec, a=float(np.linalg.norm(grid - truth)), b=float(np.linalg.norm(mean - truth))))
            d, j = dep[t].query(grid)
            if d <= MIN_SEP:  # wider: the nearest deposited water of the structure, whatever its site
                Wd.append(dict(rec, a=float(d), b=float(np.linalg.norm(mean - N[t]["xyz"][N[t]["n_placed"] + j]))))

    def stat(rows):
        x, y = np.array([r["a"] for r in rows]), np.array([r["b"] for r in rows])
        return {"n": len(rows), "grid point": float(np.median(x)), "mean": float(np.median(y)), "grid_within_1": float(100 * np.mean(x <= 1)),
                "mean_within_1": float(100 * np.mean(y <= 1)), "mean_closer_pct": float(100 * np.mean(y < x))}

    out = {"deposited water in the site": stat(T), "... one other structure averaged in": stat([r for r in T if r["k"] == 1]),
           "... the mean lies closer than 2.4 A to the protein": stat([r for r in T if r["d_prot"] < 2.4]),
           "nearest deposited water within 2.4 A of the grid point": stat(Wd), "... one other structure averaged in ": stat([r for r in Wd if r["k"] == 1]),
           "by_structure": {p: stat([r for r in T if r["t"] == p]) for p in IDS},
           "one_other_pct": {"test": float(100 * np.mean([r["k"] == 1 for r in T])), "candidates": float(100 * np.mean([r["k"] == 1 for r in Cn]))},
           "candidates_mean_within_2.4_of_protein": int(sum(r["d_prot"] < 2.4 for r in Cn)), "candidates": len(Cn), "maps": None}
    paths = {p: os.path.join(a.maps, f"emd_{MC.EMDB[p]}.map") for p in IDS}
    if all(os.path.exists(v) for v in paths.values()):  # the map's own value at the two positions: which is higher?
        M = {p: MC.read_mrc(v) for p, v in paths.items()}
        out["maps"] = {}
        for name, rows in (("test", T), ("candidates", Cn)):
            hi = n = 0
            for p in IDS:
                rr = [r for r in rows if r["t"] == p]
                va, vb = MC.sample(M[p], np.array([r["grid"] for r in rr])), MC.sample(M[p], np.array([r["mean"] for r in rr]))
                ok = ~np.isnan(va) & ~np.isnan(vb)
                hi, n = hi + int((vb[ok] > va[ok]).sum()), n + int(ok.sum())
            f = hi / n
            out["maps"][name] = {"n": n, "mean_higher_pct": 100 * f, "lo": 100 * (f - 1.96 * np.sqrt(f * (1 - f) / n)), "hi": 100 * (f + 1.96 * np.sqrt(f * (1 - f) / n))}
    return out


def summary(sites, waters):
    """every count of the report that follows from the two tables"""
    pw = [w for w in waters if w["state"] == "placed"]
    T = {"sites": len(sites), "groups": {str(g): sum(s["group"] == str(g) for s in sites) for g in GROUPS}, "chains": {c: sum(s["chain"] == c for s in sites) for c in CHAINS},
         "near_by_group": {str(g): sum(s["group"] == str(g) and s["chain"] == NEAR for s in sites) for g in GROUPS},
         "tier_AB": sum(s["group"] in ("1", "2") for s in sites), "far_from_any_deposited": sum(s["far_from_any_deposited"] == "1" for s in sites),
         "three_plus": sum(num(s["n_placed"]) >= 3 for s in sites), "far_three_plus": sum(num(s["n_placed"]) >= 3 and s["far_from_any_deposited"] == "1" for s in sites),
         "by_n_placed": {str(k): sum(s["n_placed"] == str(k) for s in sites) for k in range(2, 6)},
         "by_n_lineages": {str(k): sum(s["n_lineages"] == str(k) for s in sites) for k in range(1, 4)},
         "group_1_by_n_lineages": {str(k): sum(s["n_lineages"] == str(k) and s["group"] == "1" for s in sites) for k in range(1, 4)},
         "one_lineage": dict(Counter(s["placed_in"] for s in sites if s["n_lineages"] == "1").most_common()),
         "group_1_peak_in_another_structure": sum(s["group"] == "1" and s["n_AB_with_own_peak"] == "0" for s in sites),
         "spread_over_1.5": sum(num(s["spread"]) > 1.5 for s in sites)}
    pairs = {tuple(sorted((s["site"], o))) for s in sites for o in s["near_candidate"].split("+") if o}
    T["near_pairs"] = {"pairs": len(pairs), "sites": sum(bool(s["near_candidate"]) for s in sites)}
    T["by_structure"] = {}
    for p in IDS:
        rr = [w for w in waters if w["structure"] == p]
        pl = [w for w in rr if w["state"] == "placed"]
        T["by_structure"][p] = {"placed": len(pl), **{c: sum(w["chain"] == c for w in pl) for c in CHAINS}, "tier_AB": sum(w["tier"] in ("A", "B") for w in pl),
                                "density_peak": sum(w["density_peak"] == "1" for w in pl), "tier_AB_and_peak": sum(w["tier"] in ("A", "B") and w["density_peak"] == "1" for w in pl),
                                "score_0.5": sum(num(w["score"]) >= 0.5 for w in pl), **{st: sum(w["state"] == st for w in rr) for st in ("room", "no room", "not comparable")}}
    T["placed"] = {"n": len(pw), "by_chain": {c: sum(w["chain"] == c for w in pw) for c in CHAINS},
                   "score_below_0.5_by_chain": {c: sum(w["chain"] == c and num(w["score"]) < 0.5 for w in pw) for c in CHAINS},
                   "chain_t_own_tier_AB_and_peak": sum(w["chain"] == "t" and w["tier"] in ("A", "B") and w["density_peak"] == "1" for w in pw),
                   "chain_t_own_tier_AB": sum(w["chain"] == "t" and w["tier"] in ("A", "B") for w in pw),
                   "closest_protein": min(num(w["dist_protein"]) for w in pw), "closest_water": min(min(num(w["to_placed"]), num(w["to_deposited"])) for w in pw),
                   "carbon_within_3": sum(num(w["dist_carbon"]) <= R_CARBON for w in pw), "no_polar_within_3.5": sum(w["n_polar"] == "0" for w in pw),
                   "nearest_is_hetero": sum(w["nearest_is_hetero"] == "1" for w in pw),
                   "by_tier": {t: {"n": sum(w["tier"] == t for w in pw), "density_peak": sum(w["tier"] == t and w["density_peak"] == "1" for w in pw)} for t in "ABCD"}}
    rm = [w for w in waters if w["state"] == "room"]
    T["room"] = {"n": len(rm), "by_reason": dict(Counter(w["room"] for w in rm).most_common()), "carbon_within_3": sum(num(w["dist_carbon"]) <= R_CARBON for w in rm),
                 "carbon_within_2.6": sum(num(w["dist_carbon"]) <= 2.6 for w in rm), "no_polar_within_3.5": sum(w["n_polar"] == "0" for w in rm)}
    return T


# ----------------------------------------------------------------------------- files
def example_site(rows):
    """the site number used as the example in the viewer files: the first water of the PDB file. Pages of the older list (no --list-note) keep 341."""
    rows = sorted(rows, key=lambda r: (CHAINS.index(r["chain"]) if r["chain"] in CHAINS else 9, int(r["resnum"])))
    return int(rows[0]["resnum"]) if NAMES["note"] and rows else 341


def pdb_text(pid, rows):
    ex = example_site(rows)
    notes = [f"Candidate new water sites of {pid}: waters that this structure's list (DowserPy water-site network, {NAMES['list']}) places in sites that two or more "
             "of the five Complex I structures place and where no structure has a deposited water in the site. water_ab/scripts/candidates.py. Same coordinate frame "
             "and same positions as the list; not refined against a map.",
             "Chain t, u, v: no deposited water of any structure within 2.4 A of the site. The letter is the group of the SITE, not of this water: t = the site has a "
             "tier A or B water and a density peak (possibly in another structure), u = a tier A or B water, v = tiers C and D only. "
             f"Chain {NEAR}: a deposited water of another structure lies within 2.4 A of the site.",
             f"Residue number = site number of {NAMES['sites']}/complex1_sites.csv (S{ex:05d} -> {ex}); not the rank used in the list's own PDB file. "
             "Occupancy = this water's own score in this structure. B-factor = number of structures that place the site.",
             "This water's own tier and density peak are in candidate_waters.csv."]
    L = ["REMARK 999 " + ln for note in notes for ln in textwrap.wrap(note, 68)]
    for n, r in enumerate(sorted(rows, key=lambda r: (CHAINS.index(r["chain"]) if r["chain"] in CHAINS else 9, int(r["resnum"]))), 1):
        L.append("HETATM%5d  O   HOH %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f           O" % (
            n, r["chain"], int(r["resnum"]), float(r["x"]), float(r["y"]), float(r["z"]), min(float(r["score"]), 1.0), float(r["n_placed"])))
    return "\n".join(L + ["END"]) + "\n"


def pml_text(pid, ex=341):
    L = [f"# PyMOL: candidate new water sites of {pid} next to the deposited model. Run in this folder: pymol {pid}_candidates.pml",
         f"fetch {pid}, deposited, async=0", f"# or: load /your/path/{pid}.pdb, deposited",
         f"load {pid}_candidates.pdb, cand", "hide everything, cand", "show spheres, cand", "set sphere_scale, 0.35, cand"]
    L += [f"color {c}, cand and chain {k}" for k, c in COLOR.items()]
    L += ["# no deposited water of any structure within 2.4 A: t (magenta) = the site has a tier A or B water and a density peak, u (orange) = a tier A or B water,",
          "# v (yellow) = tiers C and D only. 0 (cyan) = a deposited water of another structure within 2.4 A. The letter describes the site, not this water.",
          "# always select with 'cand and ...': chains T, U, V of the deposited model differ only by case",
          "# this water's own score is the occupancy:  select own_strong, cand and q > 0.5",
          f"# one site, e.g. S{ex:05d}:  zoom cand and resi {ex}, 12;  show sticks, byres (deposited within 5 of (cand and resi {ex}))", "zoom cand"]
    return "\n".join(L) + "\n"


def rng_(v):
    return f"{v[0]}-{v[-1]}"


def render_md(sites, waters, J):
    T, P, Ch, Ref, Pk = J["tables"], J["position_test"], J["chance"], J["reference"], J["peak_chance"]
    # a page for a list given with --list-note: sentences that were worded for the older list's numbers give the numbers instead,
    # and the example figure (a site number of the older table) is left out. Without the note the page is the older one, word for word.
    v2 = bool(NAMES["note"])
    pl, rm, ri = T["placed"], T["room"], Ref["internal"]
    exp_peaks = sum(pl["by_tier"][t]["n"] * Pk[t] / 100 for t in "ABCD")
    n_peaks = sum(pl["by_tier"][t]["density_peak"] for t in "ABCD")
    L = ["# Candidate new water sites of Complex I, as files for a molecular viewer", "",
         f"**{T['sites']} sites that two or more of the five structures place and where no structure has a deposited water in the site** (class `new` of the site table, "
         f"`{NAMES['sites']}/`). Each `<ID>_candidates.pdb` holds the waters that the structure's own list places in these sites, at the list's positions: {pl['n']} over the five files. "
         "These are candidates to look at next to a map, not confirmed waters.", "",
         *([NAMES["note"], ""] if NAMES["note"] else []),
         "## How much of this is chance", "",
         "| | seen | same grouping with random-order lists |", "|---|---|---|",
         f"| sites placed in 2 or more structures | {T['sites']} | {rng_(Ch['sites']['2+'])} |",
         f"| ... in 3 or more | {T['three_plus']} | {rng_(Ch['sites']['3+'])} |",
         f"| no deposited water of any structure within 2.4 A, placed in 2 or more | {T['far_from_any_deposited']} | {rng_(Ch['far_from_any_deposited']['2+'])} |",
         f"| ... in 3 or more | {T['far_three_plus']} | {rng_(Ch['far_from_any_deposited']['3+'])} |", "",
         ("Most of the agreement between structures comes from cavities having the same shape: a list that places waters in the same cavities in a random order agrees almost as often. "
          if not v2 else
          "The random-order lists place the same points as the list (the first stage's p >= 0.5 points, 2.4 A apart) in a random order, so they show what the first stage's choice "
          f"of points gives before any ordering: {rng_(Ch['sites']['2+'])} sites placed in 2 or more structures against {T['sites']} with the list's order, which is "
          f"{100 * Ch['sites']['2+'][0] / T['sites']:.0f} to {100 * Ch['sites']['2+'][-1] / T['sites']:.0f}% of the list's number. This is a level for the order, not for the "
          "shape of the cavities: no list of points chosen without the networks was grouped. ") +
         "The groups below order the sites by the other evidence (tier, density). No chance level exists for the groups: random-order lists have no tiers.", "",
         f"Density: {n_peaks} of the {pl['n']} waters ({100 * n_peaks / pl['n']:.1f}%) sit on a peak of their own structure's map; about {exp_peaks:.0f} "
         f"({100 * exp_peaks / pl['n']:.1f}%) would by chance (the list's chance level for random cavity points at the same distance from the protein, by tier).", "",
         "## Which structures agree", "",
         "The five models are three lineages: mammal (8OM1 mouse, 7R44 bovine), Y. lipolytica (7O71, 6YJ4) and C. thermophilum (7ZMB). Two models of one lineage have "
         "nearly the same cavities, so their agreement says the least.", "",
         "| Placed in | sites | of them group 1 |", "|---|---|---|"]
    for k, name in (("1", "one lineage only"), ("2", "two lineages"), ("3", "all three lineages")):
        extra = " (" + ", ".join(f"{c}: {v}" for c, v in T["one_lineage"].items()) + ")" if k == "1" else ""
        L.append(f"| {name}{extra} | {T['by_n_lineages'][k]} | {T['group_1_by_n_lineages'][k]} |")
    L += ["", "Placed in " + ", ".join(f"{k} structures: {v}" for k, v in T["by_n_placed"].items()) + ". No chance level by lineage was run.", "",
          "## Groups and chains", "",
          "| Chain | sites | waters in the five files | what it means |", "|---|---|---|---|"]
    for g in GROUPS:
        L.append(f"| {CHAIN[g]} | {T['chains'][CHAIN[g]]} | {pl['by_chain'][CHAIN[g]]} | no deposited water of any structure within 2.4 A; group {g}: {GROUPS[g]} |")
    L += [f"| {NEAR} | {T['chains'][NEAR]} | {pl['by_chain'][NEAR]} | a deposited water of another structure within 2.4 A (groups 1 / 2 / 3: "
          + " / ".join(str(T["near_by_group"][str(g)]) for g in GROUPS) + "); no structure has it in the site (1 A), but one models a water close by |", "",
          f"Groups over all {T['sites']} sites: " + ", ".join(f"{g}: {T['groups'][str(g)]}" for g in GROUPS) + f"; {T['tier_AB']} have a tier A or B water.", "",
          f"**The chain is a label of the site, not of the water.** Of the {pl['by_chain']['t']} chain t waters, {pl['chain_t_own_tier_AB_and_peak']} are themselves tier A or B "
          f"with a peak in their own map and {pl['chain_t_own_tier_AB']} are themselves tier A or B; in {T['group_1_peak_in_another_structure']} of the {T['groups']['1']} group 1 "
          "sites the tier A or B water and the peak are in different structures. The water's own score is the occupancy (below 0.5 for "
          + ", ".join(f"{pl['score_below_0.5_by_chain'][c]} of {pl['by_chain'][c]} in chain {c}" for c in CHAINS) + "); its own tier and density flag are in `candidate_waters.csv`.", "",
          "## Per structure", "",
          "| Structure | waters in the PDB file (t / u / v / 0) | itself tier A or B | itself on a density peak | both | score 0.5 or more | not placed: room | no room | not comparable |",
          "|---|---|---|---|---|---|---|---|---|"]
    for p in IDS:
        b = T["by_structure"][p]
        L.append(f"| {p} | {b['placed']} ({' / '.join(str(b[c]) for c in CHAINS)}) | {b['tier_AB']} | {b['density_peak']} | {b['tier_AB_and_peak']} | {b['score_0.5']} | "
                 f"{b['room']} | {b['no room']} | {b['not comparable']} |")
    L += ["", "Room, no room and not comparable are the site table's cells for a structure that does not place the site (not comparable = the surrounding chain is missing "
          "or does not fit). For those the table gives the site table's carried position; nothing is written to the PDB file.", "",
          "## How the candidates compare with deposited waters", "",
          f"| | waters | carbon within {R_CARBON:.0f} A | no protein N or O within {R_POLAR} A |", "|---|---|---|---|",
          f"| deposited waters inside a cavity (all deposited) | {ri['n']} ({Ref['all']['n']}) | {100 * ri['carbon_within_3'] / ri['n']:.1f}% ({100 * Ref['all']['carbon_within_3'] / Ref['all']['n']:.1f}%) | "
          f"{100 * ri['no_polar_within_3.5'] / ri['n']:.1f}% ({100 * Ref['all']['no_polar_within_3.5'] / Ref['all']['n']:.1f}%) |",
          f"| candidates in the PDB files | {pl['n']} | {100 * pl['carbon_within_3'] / pl['n']:.1f}% | {100 * pl['no_polar_within_3.5'] / pl['n']:.1f}% |",
          f"| carried positions where a structure has room but no water (table only) | {rm['n']} | {100 * rm['carbon_within_3'] / rm['n']:.1f}% | {100 * rm['no_polar_within_3.5'] / rm['n']:.1f}% |", "",
          ("A candidate is more often next to a carbon and more often without a polar partner than a deposited water. " if not v2 else
           f"Next to a carbon: {100 * pl['carbon_within_3'] / pl['n']:.1f}% of the candidates against {100 * ri['carbon_within_3'] / ri['n']:.1f}% of the deposited waters inside a "
           f"cavity. Without a protein N or O within {R_POLAR} A: {100 * pl['no_polar_within_3.5'] / pl['n']:.1f}% against {100 * ri['no_polar_within_3.5'] / ri['n']:.1f}%. ")
          + "The closest protein atom to any candidate is "
          f"{pl['closest_protein']:.2f} A away and the closest other water of its structure {pl['closest_water']:.2f} A (the list's own rules). For {pl['nearest_is_hetero']} "
          "the nearest atom belongs to a lipid, detergent, cofactor or modified residue (`nearest_is_hetero`).", "",
          "**Why positions from other structures are not in the PDB files.** " + (
              "A first version wrote, for a structure that does not place a site, the position carried over from the structures that do. " if not v2 else
              "For a structure that does not place a site, the position carried over from the structures that do is left out of its PDB file. ") +
          f"Of the {rm['n']} room cells, {rm['carbon_within_2.6']} have a carbon within 2.6 A and {rm['carbon_within_3']} within {R_CARBON:.0f} A; a deposited water almost "
          "never does. Why the structure has no water there: " + ", ".join(f"{k} {v}" for k, v in rm["by_reason"].items())
          + ". Outside the search grid means the structure has no cavity point there. " + (
              "An independent review also found the map level at such positions to be that of random points (its own measurement, not repeated here). " if not v2 else
              "The map level at such positions was not measured. ") + "They are places to compare, not waters.", "",
          "## Positions", "",
          "The positions are the list's grid points (0.5 A grid). Averaging a site over structures was tested and not used:", "",
          "| Test waters (sites placed in 2 or more structures) | waters | grid point, median A | mean over structures, median A | within 1 A: grid / mean, % | mean closer, % |",
          "|---|---|---|---|---|---|"]
    def gain(row):
        v = P[list(P)[row]]
        return round(v["grid point"], 2) - round(v["mean"], 2)

    for k in list(P)[:5]:
        v = P[k]
        L.append(f"| {k.strip()} | {v['n']} | {v['grid point']:.2f} | {v['mean']:.2f} | {v['grid_within_1']:.0f} / {v['mean_within_1']:.0f} | {v['mean_closer_pct']:.0f} |")
    L += ["", "Distance to the deposited water; mean = the structure's grid point averaged with the site's placed waters of the other structures carried into it. Rows 1-3 take the "
          "deposited water of the site, rows 4-5 the nearest one to the grid point (which favours the grid point). By structure (row 1): "
          + ", ".join(f"{p} {v['grid point']:.2f} -> {v['mean']:.2f}" for p, v in P["by_structure"].items()) + ".", "",
          (f"- The gain on modelled waters is real but small: {P['deposited water in the site']['grid point'] - P['deposited water in the site']['mean']:.2f} A in the median, "
           f"{P['deposited water in the site']['mean_within_1'] - P['deposited water in the site']['grid_within_1']:.0f} points more within 1 A. It is the same where only one other "
           f"structure is averaged in (rows 2 and 5), which is the case for" if not v2 else
           f"- The gain on modelled waters (row 1, from the rounded numbers of the table): {gain(0):.2f} A in the median, "
           f"{round(P['deposited water in the site']['mean_within_1']) - round(P['deposited water in the site']['grid_within_1'])} points more within 1 A. Where only one other "
           f"structure is averaged in (rows 2 and 5) the median gain is {gain(1):.2f} and {gain(4):.2f} A; that is the case for") + f" {P['one_other_pct']['candidates']:.0f}% of the candidate waters and {P['one_other_pct']['test']:.0f}% of the test waters.",
          f"- Where the mean comes closer than 2.4 A to the protein it is no better than the grid point (row 3). The list keeps every water 2.4 A from every atom; the mean would "
          f"break that for {P['candidates_mean_within_2.4_of_protein']} of {P['candidates']} candidate waters."]
    if P["maps"]:
        m = P["maps"]
        L.append(f"- On the maps: the map value is higher at the mean than at the grid point for {m['test']['mean_higher_pct']:.1f}% of the test waters "
                 f"({m['test']['lo']:.1f}-{m['test']['hi']:.1f}, n = {m['test']['n']}) but for {m['candidates']['mean_higher_pct']:.1f}% of the candidate waters "
                 f"({m['candidates']['lo']:.1f}-{m['candidates']['hi']:.1f}, n = {m['candidates']['n']}): little or no gain where it would be used.")
    else:
        L.append("- The comparison on the maps was not run (maps not downloaded; `mapcheck.py fetch`).")
    L += [f"- Grid points are the same atoms as in `{NAMES['list']}/<ID>_waters.pdb`, so the two files can be loaded together.", "",
          "## The same place twice", "",
          f"A site is a group at the 1 A scale. {T['near_pairs']['pairs']} pairs of candidate sites ({T['near_pairs']['sites']} sites) lie within 2.4 A of each other in some "
          f"structure's frame, so they are probably one place seen as two sites; column `near_candidate` names the other site. {T['spread_over_1.5']} sites have a spread above 1.5 A.", "",
          "## Chain t sites with the widest support (first 20)", "",
          "| Site | lineages | placed in | nearest deposited water, A | " + " | ".join(IDS) + " |", "|---|---|---|---|" + "---|" * len(IDS)]
    for s in sorted((s for s in sites if s["chain"] == "t"), key=lambda s: (-int(s["n_lineages"]), -int(s["n_placed"]), s["site"]))[:20]:
        L.append(f"| {s['site']} | {s['n_lineages']} | {s['n_placed']} | {float(s['nearest_deposited']):.1f} | " + " | ".join(
            (f"rank {s[p + '_rank']} {s[p + '_tier']}{' peak' if s[p + '_density_peak'] == '1' else ''}, {s[p + '_nearest_atom']}" if s[f"{p}_rank"] else s[f"{p}_state"]) for p in IDS) + " |")
    L += ["", "## Files", "",
          "- `candidate_sites.csv`: one row per site: group, chain, structures and lineages that place it, flag and distance for the nearest deposited water of any structure, "
          "best tier and score, density peaks, waters that are themselves tier A or B on a peak, spread, other candidate sites within 2.4 A; per structure its state, rank, tier, "
          "score, density flag and nearest atom.",
          "- `candidate_waters.csv`: one row per site and structure. Placed: chain and residue number in the PDB file, the list's position, rank, tier, score, density peak and height. "
          "Not placed: the site table's state, reason and carried position. For both: nearest atom, whether it is a hetero atom, distance to the nearest atom and carbon, "
          "N and O atoms within 3.5 A, distance to the nearest other placed and deposited water of the structure.",
          "- `<ID>_candidates.pdb`: chain = t, u, v or 0 (above), residue number = site number (in `<ID>_waters.pdb` it is the rank), occupancy = the water's own score, "
          "B-factor = number of structures that place the site. `<ID>_candidates.pml`: PyMOL script that fetches the entry and colours the chains.",
          *([] if v2 else [
              "- `example_S00341_7O71.png` (`candidates.py figure`): site S00341 in 7O71, large sphere; smaller spheres are other candidates in chain colours, blue spheres deposited "
              "waters, dashes N and O atoms within 3.5 A. This water is tier A and on a peak of the 7O71 map; the site is placed in all five structures."]),
          "- `candidates.json`: every number above."]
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
        rows = [w for w in waters if w["structure"] == p and w["state"] == "placed"]
        open(os.path.join(d, f"{p}_candidates.pdb"), "w").write(pdb_text(p, rows) if pdb is None or p not in pdb else pdb[p])
        open(os.path.join(d, f"{p}_candidates.pml"), "w").write(pml_text(p, example_site(rows)))
    open(os.path.join(d, "candidates.md"), "w").write(render_md(sites, waters, J) if md is None else md)


def read_out(d):
    return (list(csv.DictReader(open(os.path.join(d, "candidate_sites.csv")))), list(csv.DictReader(open(os.path.join(d, "candidate_waters.csv")))),
            json.load(open(os.path.join(d, "candidates.json"))))


def outside(G, a, Cy=None):
    """the numbers that do not follow from the two tables"""
    return json.loads(json.dumps({"chance": chance(a), "peak_chance": peak_chance(a), "reference": reference(G), "position_test": accuracy(G, a, Cy)}))


def cmd_run(a):
    G = load(a)
    sites, waters = build(G)
    J = {"settings": {"sites": a.sites, "list": a.list, "min_sep": MIN_SEP, "r_polar": R_POLAR, "r_carbon": R_CARBON}, **outside(G, a), "tables": summary(sites, waters)}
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
    """HETATM records by fixed columns: (chain, resnum) -> (x, y, z, occupancy, B), in file order"""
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
    sj = json.load(open(os.path.join(a.sites, "sites.json")))["tables"]["new_sites"]
    # 1. which sites
    want, have = [s["site"] for s in candidate_sites(G["S"])], [s["site"] for s in sites]
    n_ab, n_g1 = sum(s["group"] in ("1", "2") for s in sites), sum(s["group"] == "1" for s in sites)
    n_far, n3 = sum(s["far_from_any_deposited"] == "1" for s in sites), sum(num(s["n_placed"]) >= 3 for s in sites)
    k1, k2 = sj[ST.NEW_KINDS[1]], sj[ST.NEW_KINDS[2]]
    say("the sites are exactly the site table's new sites placed in two or more structures, and their counts equal the site table's own summary "
        "[a site dropped or added; a count that drifted from the reviewed table]",
        have == want and (len(have), n3, n_ab, n_g1, n_far) == (k1["placed_in"][1], k1["placed_in"][2], k1["2+ tier_AB"], k1["2+ tier_AB_peak"], k2["placed_in"][1]),
        f"{len(have)} sites, {n3} in three or more structures, {n_ab} with a tier A or B water, {n_g1} also with a density peak, {n_far} far from any deposited water")
    if have != want:
        return out
    # 2. site rows
    L = {(r["structure"], r["rank"]): r for p in IDS for r in G["N"][p]["rows"]}
    bad = Counter()
    for s in sites:
        t = S[s["site"]]
        g = group_of(t)
        placed = [p for p in IDS if t[f"{p}_rank"]]
        both = sum(L[(p, t[f"{p}_rank"])]["tier"] in ("A", "B") and L[(p, t[f"{p}_rank"])]["density_peak"] == "1" for p in placed)
        for k, v in (("group", str(g)), ("group_name", GROUPS[g]), ("chain", chain_of(t)), ("n_placed", t["n_placed"]), ("placed_in", "+".join(placed)),
                     ("n_lineages", str(len({G["lineage"][p] for p in placed}))), ("best_tier", t["best_tier"]), ("best_score", t["best_score"]),
                     ("n_density_peak", t["n_density_peak"]), ("nearest_deposited", t["nearest_deposited"]), ("spread", t["spread"]),
                     ("far_from_any_deposited", str(int(is_far(t)))), ("n_AB_with_own_peak", str(both))):
            bad[k] += s[k] != v
    say("every site row carries its own site's group, chain, counts, structures, lineages and tiers [rows swapped; a group, chain or lineage count edited]",
        sum(bad.values()) == 0, "; ".join(f"{k}: {v}" for k, v in bad.items() if v) or f"{len(sites)} rows")
    # 3. water rows against the list and the site table
    keys = [(w["site"], w["structure"]) for w in waters]
    bad = Counter()
    srow = {s["site"]: s for s in sites}
    for w in waters:
        t, s, p = S.get(w["site"]), srow.get(w["site"]), w["structure"]
        if t is None:
            bad["unknown site"] += 1
            continue
        bad["site columns"] += (w["group"], w["n_placed"], w["far_from_any_deposited"]) != (s["group"], s["n_placed"], s["far_from_any_deposited"])
        bad["cells of the site row"] += any(s[f"{p}_{c}"] != w[c] for c in CELL)
        if t[f"{p}_rank"]:
            r = L[(p, t[f"{p}_rank"])]
            bad["state"] += w["state"] != "placed" or w["room"] != ""
            bad["list columns"] += any(w[k] != r[k] for k in LIST + ("x", "y", "z"))
            bad["chain or number"] += (w["chain"], w["resnum"]) != (chain_of(t), str(int(w["site"][1:])))
        else:
            bad["state"] += (w["state"], w["room"]) != (t[f"{p}_state"], t[f"{p}_room"])
            bad["site table's position"] += any(w[c] != t[f"{p}_{c}"] for c in ("x", "y", "z", "to_placed", "to_deposited"))
            bad["list columns"] += any(w[k] for k in LIST + ("chain", "resnum"))
    say("the water table has one row per site and structure: a placed water with the list's position, rank, tier, score and density flag and the chain and number the PDB file uses; "
        "any other cell exactly as the site table has it [a row lost; scores swapped between waters; a carried position passed off as placed; a state edited]",
        keys == [(s, p) for s in have for p in IDS] and sum(bad.values()) == 0, "; ".join(f"{k}: {v}" for k, v in bad.items() if v) or f"{len(waters)} rows")
    if keys != [(s, p) for s in have for p in IDS]:
        return out
    # 4. the same atoms as the list's own PDB files
    worst, lost = 0.0, 0
    for p in IDS:
        own = {k[1]: v for k, v in parse_pdb(os.path.join(a.list, f"{p}_waters.pdb")).items()}
        for w in waters:
            if w["structure"] == p and w["state"] == "placed":
                v = own.get(int(num(w["rank"]))) if w["rank"] else None
                lost += v is None
                worst = max(worst, max(abs(v[i] - num(w[c])) for i, c in enumerate("xyz")) if v else 0.0)
    say("every placed candidate is the atom of that rank in the water list's own PDB file [a position moved off the list; a water that the list does not place]",
        lost == 0 and worst < 1e-6, f"{lost} not in the list's file, largest difference {worst:.1e} A")
    # 5. distances and contacts by another route: the deposited model read by gemmi
    off, n_close, n_near = Counter(), 0, 0
    for p in IDS:
        if p not in G.setdefault("_gemmi", {}):
            st = gemmi.read_structure(os.path.join(a.ci_dir, f"{p}.pdb"))
            at = [(x.pos.tolist(), x.element.name, f"{ch.name or '_'}:{res.name}{res.seqid.num}{res.seqid.icode.strip()}:{x.name}", res.het_flag == "H")
                  for ch in st[0] for res in ch for x in res if res.name != "HOH"]
            xyz, el = np.array([v[0] for v in at]), np.array([v[1] for v in at])
            G["_gemmi"][p] = (cKDTree(xyz), cKDTree(xyz[el == "C"]), cKDTree(xyz[np.isin(el, ["N", "O"])]), [v[2] for v in at], [v[3] for v in at],
                              cKDTree(np.array([x.pos.tolist() for ch in st[0] for res in ch for x in res if res.name == "HOH" and x.name == "O"])))
        tree, carbon, polar, label, het, wat = G["_gemmi"][p]
        rows = [w for w in waters if w["structure"] == p and w["x"]]
        xyz = np.array([[num(w["x"]), num(w["y"]), num(w["z"])] for w in rows])
        (dq, jq), dc, dd = tree.query(xyz), carbon.query(xyz)[0], wat.query(xyz)[0]
        npol = [len(k) for k in polar.query_ball_point(xyz, R_POLAR)]
        kp = G["N"][p]["n_placed"]
        dp = cKDTree(G["N"][p]["xyz"][:kp]).query(xyz, k=2)[0]
        for i, w in enumerate(rows):
            off["protein"] += not abs(dq[i] - num(w["dist_protein"])) <= 2e-3
            off["carbon"] += not abs(dc[i] - num(w["dist_carbon"])) <= 2e-3
            off["polar"] += str(npol[i]) != w["n_polar"]
            off["nearest atom"] += label[jq[i]] != w["nearest_atom"] or str(int(het[jq[i]])) != w["nearest_is_hetero"]
            off["deposited"] += not abs(dd[i] - num(w["to_deposited"])) <= 2e-3
            off["placed"] += not abs(dp[i][1 if w["state"] == "placed" else 0] - num(w["to_placed"])) <= 2e-3
            if w["state"] == "placed":
                n_close += dq[i] < MIN_SEP - 2e-3
                n_near += min(dd[i], dp[i][1]) < MIN_SEP - 2e-3
    say("distances and contacts read again with another PDB reader equal the table; no candidate in a PDB file is within 2.4 A of an atom of the model or of another water of its "
        "structure [a water inside the protein or on a modelled water; an edited contact count]",
        sum(off.values()) == 0 and n_close == 0 and n_near == 0,
        ("; ".join(f"{k}: {v}" for k, v in off.items() if v) or "all equal") + f"; {n_close} too close to the model, {n_near} too close to a water")
    # 6. the PDB files
    bad, used_ok, n_atoms = Counter(), True, 0
    for p in IDS:
        path = os.path.join(d, f"{p}_candidates.pdb")
        rows = {(w["chain"], int(w["resnum"])): w for w in waters if w["structure"] == p and w["state"] == "placed" and w["resnum"]}
        atoms = parse_pdb(path)
        n_atoms += len(atoms)
        bad["atoms"] += set(atoms) != set(rows)
        for k in set(atoms) & set(rows):
            w, v = rows[k], atoms[k]
            bad["coordinates"] += not max(abs(v[0] - num(w["x"])), abs(v[1] - num(w["y"])), abs(v[2] - num(w["z"]))) <= 1e-6
            bad["occupancy"] += not abs(v[3] - round(min(num(w["score"]), 1.0), 2)) <= 1e-6
            bad["B-factor"] += not abs(v[4] - num(w["n_placed"])) <= 1e-6
        lines = open(path).read().split("\n")
        order = [(CHAINS.index(k[0]) if k[0] in CHAINS else 9, k[1]) for k in atoms]
        bad["format"] += any(len(ln) > 80 for ln in lines) or len([ln for ln in lines if ln.startswith("HETATM")]) != len(atoms) or order != sorted(order)
        used = {ln[21] for ln in open(os.path.join(a.ci_dir, f"{p}.pdb")) if ln.startswith(("ATOM  ", "HETATM"))}
        used |= {k[0] for k in parse_pdb(os.path.join(a.list, f"{p}_waters.pdb"))}
        used_ok &= not ({k[0] for k in atoms} & used)
        g = gemmi.read_structure(path)
        ga = {(ch.name, res.seqid.num): at.pos.tolist() for ch in g[0] for res in ch for at in res}
        b = PDBParser(QUIET=True).get_structure(p, path)
        ba = {(ch.id, res.id[1]): at.coord.tolist() for ch in b[0] for res in ch for at in res}
        bad["two readers"] += set(ga) != set(atoms) or set(ba) != set(atoms) or any(
            max(abs(x - y) for x, y in zip(ga[k], atoms[k][:3])) > 1e-3 or max(abs(x - y) for x, y in zip(ba[k], atoms[k][:3])) > 1e-3 for k in atoms if k in ga and k in ba)
        bad["script"] += open(os.path.join(d, f"{p}_candidates.pml")).read() != pml_text(p, example_site(rows.values()))
    say("the PDB files hold exactly the placed rows of the table, at the table's coordinates, with chain, number, occupancy and B-factor as stated, sorted by chain; two other "
        "readers see the same atoms; chain letters are unused by the deposited model and by the water list's file [a file out of step with the table; a chain that collides]",
        sum(bad.values()) == 0 and used_ok, "; ".join(f"{k}: {v}" for k, v in bad.items() if v) or f"{n_atoms} atoms in {len(IDS)} files")
    # 7. the same place twice, counted by another route (all pairs, no search tree)
    pairs = set()
    cand = [S[k] for k in have]
    for t in IDS:
        rows = [s for s in cand if s[f"{t}_x"]]
        xyz = np.array([cell_xyz(s, t) for s in rows])
        dm = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2)
        pairs |= {tuple(sorted((rows[i]["site"], rows[j]["site"]))) for i, j in zip(*np.nonzero(np.triu(dm <= MIN_SEP, 1)))}
    want = {}
    for i, j in pairs:
        want.setdefault(i, []).append(j)
        want.setdefault(j, []).append(i)
    wrong = sum(s["near_candidate"] != "+".join(sorted(want.get(s["site"], []))) for s in sites)
    say("`near_candidate` names, on both sites of a pair, exactly the candidate sites within 2.4 A of each other in some structure's frame [a double-counted place left unmarked]",
        wrong == 0, f"{len(pairs)} pairs" if wrong == 0 else f"{wrong} rows differ")
    # 8. the numbers
    fresh = dict(outside(G, a, F), tables=json.loads(json.dumps(summary(sites, waters))))
    stale = [k for k in fresh if json.dumps(fresh[k], sort_keys=True) != json.dumps(J.get(k), sort_keys=True)]
    say("the tables in candidates.json equal a recount from the two files; the chance levels, the deposited-water reference and the position test equal a fresh run "
        "(carried positions from a fresh carry, maps read again) [an edited or stale number]", not stale, "differ: " + ", ".join(stale) if stale else
        "tables, chance levels, reference and position test" + ("" if J["position_test"]["maps"] else " (MAPS NOT PRESENT: the map comparison was not run)"))
    md = open(os.path.join(d, "candidates.md")).read()
    say("candidates.md is the rendering of the files [a report older than the tables; an edited number]", md == render_md(sites, waters, J), f"{len(md.splitlines())} lines")
    v = viewer(a, d, waters)
    say("PyMOL, run with the delivered scripts, shows each model with exactly the table's candidates, at the table's coordinates, on chains of their own, one colour per chain, "
        "none inside the model [a file a viewer reads differently from the table]" + ("" if v else " (SKIPPED: PyMOL is not installed)"), v is None or v[0], "" if v is None else v[1])
    return out


def fresh_carry(G):
    """the placed waters carried again"""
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

    def cells(s, w):
        for r in s:
            if r["site"] == w["site"]:
                r.update({f"{w['structure']}_{c}": w[c] for c in CELL})

    p = IDS[0]
    s, w, j = fresh()
    gone = s[5]["site"]
    s2, w2 = [r for r in s if r["site"] != gone], [r for r in w if r["site"] != gone]
    out["a site dropped from both tables, numbers recounted"] = (s2, w2, recount(j, s2, w2))
    s, w, j = fresh()
    k = next(i for i, r in enumerate(s) if r["group"] == "2" and r["chain"] == "u")
    s[k].update(group="1", group_name=GROUPS[1], chain="t")
    for r in w:
        if r["site"] == s[k]["site"]:
            r["group"] = "1"
            if r["state"] == "placed":
                r["chain"] = "t"
    out["a site moved from group 2 to group 1 in both tables and the PDB files, numbers recounted"] = (s, w, recount(j, s, w))
    s, w, j = fresh()
    k = next(i for i, r in enumerate(s) if r["chain"] == NEAR and r["group"] == "1")
    s[k].update(chain="t", far_from_any_deposited="1")
    for r in w:
        if r["site"] == s[k]["site"]:
            r["far_from_any_deposited"] = "1"
            if r["state"] == "placed":
                r["chain"] = "t"
    out["a site beside a deposited water of another structure moved to chain t in both tables and the PDB files, numbers recounted"] = (s, w, recount(j, s, w))
    s, w, j = fresh()
    k = next(i for i, r in enumerate(s) if r["n_lineages"] == "1")
    s[k]["n_lineages"] = "2"
    out["a site of one lineage counted as two, numbers recounted"] = (s, w, recount(j, s, w))
    s, w, j = fresh()
    a_, b_ = [i for i, r in enumerate(w) if r["structure"] == p and r["state"] == "placed"][:2]
    for c in ("score", "tier", "rank"):
        w[a_][c], w[b_][c] = w[b_][c], w[a_][c]
    cells(s, w[a_])
    cells(s, w[b_])
    out["rank, tier and score swapped between two placed waters in both tables"] = (s, w, j)
    s, w, j = fresh()
    k = next(i for i, r in enumerate(w) if r["state"] == "placed")
    w[k]["x"] = f"{float(w[k]['x']) + 0.4:.3f}"
    out["a placed position moved by 0.4 A in the table and the PDB file"] = (s, w, j)
    s, w, j = fresh()
    k = next(i for i, r in enumerate(w) if r["state"] == "room")
    w[k].update(state="placed", room="", chain=next(r["chain"] for r in s if r["site"] == w[k]["site"]), resnum=str(int(w[k]["site"][1:])), score="0.500000", tier="B", rank="99999",
                density_peak="0", peak_height="0.10")
    cells(s, w[k])
    out["a carried position written as a placed water in both tables and the PDB file, numbers recounted"] = (s, w, recount(j, s, w))
    s, w, j = fresh()
    k = next(i for i, r in enumerate(w) if r["state"] == "no room")
    w[k].update(state="room", room=ST.ROOM[4])
    cells(s, w[k])
    out["a no-room cell called room in both tables, numbers recounted"] = (s, w, recount(j, s, w))
    s, w, j = fresh()
    k = next(i for i, r in enumerate(s) if r["near_candidate"])
    s[k]["near_candidate"] = ""
    out["a site within 2.4 A of another candidate left unmarked, numbers recounted"] = (s, w, recount(j, s, w))
    s, w, j = fresh()
    k = next(i for i, r in enumerate(w) if r["state"] == "placed")
    w[k]["dist_carbon"] = f"{float(w[k]['dist_carbon']) + 0.5:.3f}"
    out["a distance to the nearest carbon edited, numbers recounted"] = (s, w, recount(j, s, w))
    s, w, j = fresh()
    k = next(i for i, r in enumerate(w) if r["state"] == "placed" and r["n_polar"] == "0")
    w[k]["n_polar"] = "2"
    out["a candidate without a polar partner given two, numbers recounted"] = (s, w, recount(j, s, w))
    pdb0 = {q: open(os.path.join(d0, f"{q}_candidates.pdb")).read() for q in IDS}
    lines = pdb0[p].split("\n")
    i = next(i for i, ln in enumerate(lines) if ln.startswith("HETATM"))
    out["PDB file: one atom moved by 0.5 A"] = (*fresh(), {p: "\n".join(lines[:i] + [lines[i][:30] + "%8.3f" % (float(lines[i][30:38]) + 0.5) + lines[i][38:]] + lines[i + 1:])})
    out["PDB file: one atom deleted"] = (*fresh(), {p: "\n".join(lines[:i] + lines[i + 1:])})
    out["PDB file: a chain letter the deposited model uses"] = (*fresh(), {p: "\n".join(ln[:21] + "A" + ln[22:] if ln.startswith("HETATM") and ln[21] == "t" else ln for ln in lines)})
    out["PDB file: a chain letter the water list's file uses"] = (*fresh(), {p: "\n".join(ln[:21] + "w" + ln[22:] if ln.startswith("HETATM") and ln[21] == "t" else ln for ln in lines)})
    out["PDB file: occupancies set to 1.00"] = (*fresh(), {p: "\n".join(ln[:54] + "  1.00" + ln[60:] if ln.startswith("HETATM") else ln for ln in lines)})
    s, w, j = fresh()
    j["tables"]["groups"]["1"] += 10
    out["candidates.json: the number of group 1 sites edited"] = (s, w, j)
    s, w, j = fresh()
    j["chance"]["sites"]["2+"] = [v - 100 for v in j["chance"]["sites"]["2+"]]
    out["candidates.json: the chance level lowered by 100 sites"] = (s, w, j)
    s, w, j = fresh()
    j["reference"]["internal"]["carbon_within_3"] *= 5
    out["candidates.json: deposited waters given five times the carbon contacts"] = (s, w, j)
    s, w, j = fresh()
    j["position_test"]["deposited water in the site"]["mean"] -= 0.1
    out["candidates.json: the position test edited in favour of the mean"] = (s, w, j)
    if J["position_test"]["maps"]:
        s, w, j = fresh()
        j["position_test"]["maps"]["candidates"]["mean_higher_pct"] += 8
        out["candidates.json: the map comparison edited in favour of the mean"] = (s, w, j)
    s, w, j = fresh()
    md = render_md(s, w, j)
    out["candidates.md: a number edited"] = (s, w, j, None, md.replace(f"**{j['tables']['sites']} sites", f"**{j['tables']['sites'] + 1} sites"))
    return out


def pymol_load(a, d, p):
    """the delivered PyMOL script for structure p, with the deposited model read from disk instead of fetched"""
    from pymol import cmd
    cmd.reinitialize()
    cmd.feedback("disable", "all", "everything")
    cmd.set("fetch_path", tempfile.gettempdir())  # PyMOL may download component definitions; keep them out of the folder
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
        rows = {(w["chain"], w["resnum"]): w for w in waters if w["structure"] == p and w["state"] == "placed"}
        atoms = {(at.chain, at.resi): at.coord for at in cmd.get_model("cand").atom}
        n += len(atoms)
        bad["atoms"] += set(atoms) != set(rows)
        bad["coordinates"] += sum(not max(abs(num(rows[k][c]) - atoms[k][i]) for i, c in enumerate("xyz")) <= 2e-3 for k in set(atoms) & set(rows))
        bad["model"] += cmd.count_atoms("deposited") < 10000
        bad["shared chains"] += len(set(cmd.get_chains("cand")) & set(cmd.get_chains("deposited")))
        bad["inside the model"] += cmd.count_atoms("cand within 2.3 of (deposited and not resn HOH)")
        cols = set()
        cmd.iterate("cand", "cols.add((chain, color))", space={"cols": cols})
        bad["colours"] += not (len(cols) == len({c for c, _ in cols}) == len({k for _, k in cols}) == len({w["chain"] for w in rows.values()}))
    return sum(bad.values()) == 0, "; ".join(f"{k}: {v}" for k, v in bad.items() if v) or f"{n} candidates beside {len(IDS)} models"


def cmd_figure(a):
    """one site in one structure, rendered with PyMOL: the candidate, its neighbours and the residues around it"""
    sites, waters, _ = read_out(a.out)
    w = next(w for w in waters if w["site"] == a.site and w["structure"] == a.structure and w["state"] == "placed")
    cmd = pymol_load(a, a.out, a.structure)
    me = f"cand and chain {w['chain']} and resi {w['resnum']}"
    for ln in ("hide everything", f"select near, byres (deposited within 7 of ({me}))", "show sticks, near and not resn HOH", f"show spheres, cand within 12 of ({me})",
               f"show nb_spheres, deposited and resn HOH within 12 of ({me})", "color grey80, deposited and elem C", "color marine, deposited and resn HOH",
               "set sphere_scale, 0.3", f"set sphere_scale, 0.45, {me}", f"distance hb, {me}, (near and (elem N or elem O) and not resn HOH), {R_POLAR}", "hide labels, hb",
               "set dash_color, grey40", "bg_color white", "set ray_opaque_background, 1", f"orient near within 9 of ({me})", f"zoom {me}, 9"):
        cmd.do(ln)
    out = os.path.join(a.out, f"example_{a.site}_{a.structure}.png")
    cmd.png(out, width=1400, height=1000, dpi=200, ray=1)
    print("wrote", out, "-", "chain", w["chain"], "rank", w["rank"], "tier", w["tier"], "density peak", w["density_peak"], "nearest atom", w["nearest_atom"], w["dist_protein"])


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
        good &= not quiet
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
    ap.add_argument("--maps", default="data/maps", help="the five maps (mapcheck.py fetch); without them the map comparison is left out")
    ap.add_argument("--out", default="results_candidates")
    ap.add_argument("--tamper", action="store_true", help="check: also build broken copies of the files and require the check to fail on each")
    ap.add_argument("--site", default="S00341", help="figure: the site to draw")
    ap.add_argument("--structure", default="7O71", help="figure: the structure to draw it in")
    ap.add_argument("--list-name", default="", help="the list's name in the pages and file headers (default: --list)")
    ap.add_argument("--list-note", default="", help="a paragraph about the list, printed under the page's first paragraph")
    a = ap.parse_args()
    NAMES.update(list=a.list_name or a.list, sites=a.sites.rstrip("/"), note=a.list_note)
    {"run": cmd_run, "check": cmd_check, "figure": cmd_figure}[a.cmd](a)
