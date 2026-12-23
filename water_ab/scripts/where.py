#!/usr/bin/env python3
"""Where the waters of the 9SMI test sit in bovine 7R44.

The 9SMI test (scripts/missed.py) counted how many new waters of 7R44's list the better-resolved structure 9SMI shows.
This script says where those waters are. Nothing is defined here: the sets and the random floors are the 9SMI test's,
the subunit names, the membrane-arm core and the network test are the wire script's (scripts/wires.py).

  new waters      waters of 7R44's list more than 2.4 A from every water of 7R44's deposited model
  confirmed       a new water with a 9SMI water within 1 A (9SMI carried into 7R44's frame by the local fit of xstruct.py)
  9SMI-only       a 9SMI water that lies in a cavity of 7R44 more than 2.4 A from every deposited water of 7R44;
                  found = a water of the list within 1 A
  subunit         the chain of the nearest protein atom (ATOM record) of 7R44, named from the PDB header
  membrane-arm core   that chain is ND1-ND6 or ND4L
  network         titratable side chains (Asp Glu His Lys Arg Tyr) and deposited waters of 7R44, linked within 3.5 A.
                  A point tested alone is apart (no link), in one group, or joins 2+ groups.

  python scripts/where.py run     -> results_cionly/where/ (where.json, where.md, two CSV files, a viewer file)
                                     (reads the 9SMI page's missed.json for its floors of the waters with no evidence)
  python scripts/where.py check [--tamper]
"""
import argparse
import csv
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zlib

import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C  # noqa: E402
import missed as MZ  # noqa: E402
import model5 as M5  # noqa: E402
import predict as PR  # noqa: E402
import waterlist as WL  # noqa: E402
import wires as W  # noqa: E402
import xstruct as X  # noqa: E402
from evaluate import MATCH_R  # noqa: E402
# the random points and the list's waters lie on one 0.5 A grid, so a distance of exactly 1 A is common. It counts as within 1 A;
# the margin keeps the count the same from the stored and from the printed positions
ON_GRID = MATCH_R + 1e-3
from followup import MIN_SEP  # noqa: E402

N_DRAWS = MZ.N_DRAWS
N_SAME = 20  # draws of the random points that share the confirmed waters' surroundings
SAME = "same-surroundings points"
N_LIKE = 10  # draws of the random points that share the surroundings of all new waters (the like-for-like floor of the share confirmed)
LIKE = "points with the new waters' surroundings"
NOWAT = "same-surroundings points, nearby waters not matched"
TAG_SAME, TAG_LIKE, TAG_NOWAT = 13, 17, 19  # one stream of random numbers for each kind of draw
ARM, REST, ALL = W.ARM, "rest of the complex", "whole complex"
REGIONS = (ALL, ARM, REST)
STATE = ("on", "beside", "none", "not comparable")  # a point of 7R44 by the nearest 9SMI water: within 1 A, 1-2.4 A, further, or no fit / no room
KLASS = W.KLASS  # apart, one group, joins 2+ groups
NET = ("n", "apart", "one group", "joins 2+ groups", "joins titratable residues")
SURR = ("carbon within 3 A", "no polar atom within 3.5 A", "no deposited water within 3.5 A")
NEITHER = MZ.EV4[3]
CHAIN = {"1": "confirmed new water that had evidence before (a density peak or a water in another structure)",
         "2": "confirmed new water that had no evidence before",
         "3": "water 9SMI has and 7R44's model lacks, found by the list (9SMI's position, carried into 7R44)",
         "4": "water 9SMI has and 7R44's model lacks, not found by the list (9SMI's position, carried into 7R44)"}
COLOR = {"1": "magenta", "2": "orange", "3": "cyan", "4": "yellow"}  # not red: PyMOL draws deposited water oxygens red
OBJ = "conf"
NEW_COLS = ("rank", "tier", "p", "order_score", "x", "y", "z", "in_9SMI", "dist_9SMI_water", "evidence_before", "protein_chain", "subunit", "molecule", "arm_core",
            "nearest_atom_is_protein", "nearest_atom_residue", "nearest_residues", "n_links", "links", "n_groups", "n_titr_groups", "network_class", "joins_titratable",
            "water_9SMI_only", "subunit_at_9SMI", "arm_core_at_9SMI", "network_class_at_9SMI", "joins_titratable_at_9SMI", "viewer_chain", "viewer_resnum")
AT_REF = ("another subunit", "another region", "another network class", "joins titratable residues at both positions", "at the list's position only", "at 9SMI's position only")
FINDER = ("confirmed new water", "new water beside a 9SMI water", "new water with no 9SMI water", "new water, not comparable", "not a new water")
REF_COLS = ("water_9SMI", "x_9SMI", "y_9SMI", "z_9SMI", "x", "y", "z", "found_by_list", "list_rank", "list_tier", "dist_list_water", "protein_chain", "subunit", "molecule",
            "arm_core", "nearest_residues", "n_links", "links", "n_groups", "n_titr_groups", "network_class", "joins_titratable", "viewer_chain", "viewer_resnum")
FILES = ("where.json", "where.md", "new_waters_7R44.csv", "waters_9SMI_only.csv", "7R44_where.pdb", "7R44_where.pml")
SHORT = ((r"IRON-SULFUR PROTEIN (\d+)", "NDUFS{}"), (r"FLAVOPROTEIN (\d+)", "NDUFV{}"), (r"75 KDA SUBUNIT", "NDUFS1"), (r"ALPHA SUBCOMPLEX SUBUNIT\s+(\d+)", "NDUFA{}"),
         (r"BETA SUBCOMPLEX SUBUNIT\s+(\d+)", "NDUFB{}"), (r"1 SUBUNIT C(\d)", "NDUFC{}"), (r"ACYL CARRIER PROTEIN", "NDUFAB1"))
TOP = 25  # rows of the page's list of linking waters; every water is in the CSV files


# ----------------------------------------------------------------------------- inputs
def short_name(mol, nd=None):
    """ND1 ... for the seven core membrane subunits; else a gene-style name made from the header's molecule name by rule"""
    if nd:
        return nd
    for pat, name in SHORT:
        m = re.search(pat, mol.upper())
        if m:
            return name.format(*m.groups())
    return mol


def view(path):
    """one deposited model the way the wire script reads it"""
    s = C.read_structure(path)
    xyz, water = s["xyz"].astype(np.float64), s["is_water"]
    isatom = np.array([ln.startswith("ATOM") for ln in s["lines"]])
    chain = np.array([ln[21] for ln in s["lines"]])
    mol, nd = W.header(path)
    prot = isatom & ~water
    res = np.array([f"{ln[21].strip() or '_'}:{ln[17:20].strip()}{ln[22:27].strip()}" for ln in s["lines"]])
    return {"s": s, "xyz": xyz, "isatom": isatom, "chain": chain, "wx": xyz[s["water_O"]], "wlabel": [WL.label(ln) for ln, w in zip(s["lines"], s["water_O"]) if w],
            "mol": mol, "nd": nd, "heavy": cKDTree(xyz[~water]), "prot": cKDTree(xyz[prot]), "prot_chain": chain[prot], "prot_res": res[prot], "prot_xyz": xyz[prot],
            "carbon": cKDTree(xyz[~water & (s["el"] == "C")]), "polar": cKDTree(xyz[~water & np.isin(s["el"], ["N", "O"])]), "wt": cKDTree(xyz[s["water_O"]]),
            "polar_idx": np.flatnonzero(~water & np.isin(s["el"], ["N", "O"]))}


def title(path):
    """the TITLE records of a PDB file as one line"""
    return " ".join(" ".join(ln[10:80].split()) for ln in open(path) if ln.startswith("TITLE"))


def moved_ca(A, B, m, cut=X.FIT_CUT):
    """per chain of A: its C-alpha atoms, those with no partner in B, and those further than `cut` from their partner after
    the chain's own rigid fit (the fit of xstruct.py: pairs further than `cut` are dropped and the fit repeated)"""
    out = {}
    for ch, ia in A["chains"].items():
        has = ia[m[ia] >= 0]
        fit = X.robust_fit(A["ca"][has], B["ca"][m[has]], np.ones(len(has)), cut) if len(has) >= 3 else None
        far = len(has) if fit is None else int((np.linalg.norm(A["ca"][has] @ fit[0].T + fit[1] - B["ca"][m[has]], axis=1) > cut).sum())
        out[ch] = {"ca": int(len(ia)), "unpaired": int(len(ia) - len(has)), "far": far}
    return out


def load(a):
    D = MZ.load(a)
    D["titles"] = {a.target: title(os.path.join(a.ci_dir, f"{a.target}.pdb")), a.ref_name: title(os.path.join(a.ref_dir, f"{a.ref_name}.pdb"))}
    D["P"] = view(os.path.join(a.ci_dir, f"{a.target}.pdb"))
    D["P"]["grid"] = D["L"]["xyz"]
    r = C.read_structure(os.path.join(a.ref_dir, f"{a.ref_name}.pdb"))
    D["ref_label"] = [WL.label(ln) for ln, w in zip(r["lines"], r["water_O"]) if w]
    D["ref_xyz"] = r["xyz"][r["water_O"]].astype(np.float64)
    return D


# ----------------------------------------------------------------------------- the sets of the 9SMI test
def state_of(ok, d):
    """index into STATE"""
    return np.where(~ok, 3, np.where(d <= MATCH_R, 0, np.where(d <= MIN_SEP, 1, 2)))


def sets(a, D, ref_shift=None, floor_pool=None):
    """the points the 9SMI test counted, each with its state. ref_shift: 9SMI's waters moved by this vector (a broken copy);
    floor_pool: the grid points the room-matched random points are drawn from, in place of every new cavity point (a broken copy)"""
    bad = MZ.rows_differ(D) + MZ.evidence_differs(D)
    if bad:
        raise ValueError("the list is not the published list: " + "; ".join(bad))
    A, B, L, E, T = D["A"], dict(D["B"]), D["L"], D["E"], D["T"]
    if ref_shift is not None:
        B["water"] = B["water"] + np.asarray(ref_shift, float)
    m_ab, _ = X.match_chains(A, B)
    m_ba, _ = X.match_chains(B, A)
    xyz, wat = L["xyz"], D["water"]
    seed = zlib.crc32(f"{a.target}|{a.ref_name}".encode())
    i = M5.outside_lists(L, seed)["model"]
    tree_a, wt, grid = cKDTree(A["ca"]), cKDTree(wat), cKDTree(xyz)
    dw_grid = wt.query(xyz)[0]
    d_atom = cKDTree(A["heavy"]).query(xyz)[0]
    new_grid = np.flatnonzero(dw_grid > MIN_SEP)
    own = MZ.own_class(dw_grid[i])
    new = own == 2

    def carried(pts):
        ok, d, _, _, _ = X.carry(A, B, m_ab, pts, tree_a)
        return state_of(ok, d), d

    st, d = carried(xyz[i])
    tier = np.array([PR.tier_of(s, D["cut"]) for s in L["score"]])
    ev = MZ.ev4_of(*MZ.evid_of(E, T, xyz[i]))
    pop = new_grid if floor_pool is None else floor_pool
    matched = [MZ.matched_points(xyz, pop, d_atom, d_atom[i[new]], np.random.default_rng([seed, j, 7])) for j in range(N_DRAWS)]
    # the other way round: 9SMI's waters in 7R44
    ok, d_own, _, out, fitted = X.carry(B, A, m_ba, B["water"])
    internal = np.zeros(len(out), bool)
    internal[fitted] = grid.query(out[fitted])[0] <= X.G_INT
    only = np.flatnonzero(ok & (d_own > MIN_SEP) & internal)
    dl, kl = cKDTree(xyz[i]).query(out[only])
    # random new cavity points with the region and the surroundings of all new waters, carried like the waters
    P = D["P"]
    El = W.eligible(P)
    quota = W.quotas(El, W.in_arm(P, xyz[i[new]]), W.surroundings(P, xyz[i[new]]), W.FEAT)
    lt = cKDTree(xyz[i])
    like = []
    for j in range(N_LIKE):
        k, _, empty = W.draw(El, quota, np.random.default_rng([seed, j, TAG_LIKE]))
        like.append({"xyz": El["xyz"][k], "state": carried(El["xyz"][k])[0], "arm": El["arm"][k], "surr": {f: El[f][k] for f in W.FEAT}, "empty": int(empty),
                     "near_list": lt.query(El["xyz"][k])[0] <= ON_GRID})
        like[-1]["tie"] = np.abs(lt.query(El["xyz"][k])[0] - MATCH_R) <= ON_GRID - MATCH_R
    return {"El": El, "like": like, "carry": carried, "moved": moved_ca(A, B, m_ab), "seed": int(seed), "idx": i, "xyz": xyz[i], "new": new, "state": st, "d_ref": d, "tier": tier, "ev": ev, "score": L["score"], "p": L["p_all"][i],
            "matched": [{"idx": m, "xyz": xyz[m], "state": carried(xyz[m])[0], "new": bool((dw_grid[m] > MIN_SEP).all()),
                         "near_wall": float((d_atom[m] < MZ.NEAR_WALL).mean())} for m in matched],
            "near_wall": float((d_atom[i[new]] < MZ.NEAR_WALL).mean()), "new_grid": new_grid, "d_atom": d_atom,
            "only": only, "only_xyz": out[only], "only_found": dl <= MATCH_R, "only_d": dl, "only_k": kl}


# ----------------------------------------------------------------------------- places
def nearest_residues(P, q, k=48, n=3):
    """the n nearest residues of the protein, each with the distance of its closest atom"""
    out = []
    for dd, kk in zip(*P["prot"].query(np.atleast_2d(q), k=k)):
        seen = {}
        for d_, k_ in zip(dd, kk):
            seen.setdefault(P["prot_res"][k_], d_)
            if len(seen) == n:
                break
        out.append("; ".join(f"{r} {d_:.1f}" for r, d_ in seen.items()))
    return out


def link_text(P, net, L):
    return "; ".join(f"{net.T['label'][n] if n < net.nR else P['wlabel'][n - net.nR]} {d:.2f}" for n, d, _ in L)


def place(P, net, q, arm_all=False):
    """subunit and network class of points of the target. arm_all: every chain counted as membrane-arm core (a broken copy)"""
    q = np.atleast_2d(q)
    ch = W.chain_of(P, q)
    L = net.links(q)
    K = np.array([net.klass(l_) for l_ in L]).reshape(-1, 4)
    return {"chain": ch, "arm": np.ones(len(q), bool) if arm_all else np.array([c in P["nd"] for c in ch], bool), "links": L, "K": K,
            "near": nearest_residues(P, q), "surr": W.surroundings(P, q)}


def net_counts(K, m=None):
    K = np.asarray(K).reshape(-1, 4)
    K = K if m is None else K[m]
    return dict(zip(NET, [len(K), int((K[:, 0] == 0).sum()), int((K[:, 0] == 1).sum()), int((K[:, 0] >= 2).sum()), int((K[:, 1] >= 2).sum())]))


def surr_counts(f, m=None):
    f = f if m is None else {k: v[m] for k, v in f.items()}
    return dict(zip(SURR, [int(f["carbon"].sum()), int((f["npol"] == 0).sum()), int((f["nwat"] == 0).sum())]))


def by_region(arm, fn):
    return {ALL: fn(np.ones(len(arm), bool)), ARM: fn(arm), REST: fn(~arm)}


def state_counts(st, m):
    return {"n": int(m.sum()), "comparable": int((m & (st < 3)).sum()), **{STATE[k]: int((m & (st == k)).sum()) for k in range(3)}}


def same_surroundings(P, net, arm_t, El, quota, seed, j, tag=TAG_SAME):
    """one draw of random new cavity points, one per confirmed water, 2.4 A apart, each in the region and with the surroundings
    (wires.FEAT: polar atoms within 3.5 A, a carbon within 3 A, a polar atom within 3 A, deposited waters within 3.5 A) of the water whose place it takes"""
    idx, _, empty = W.draw(El, quota, np.random.default_rng([seed, j, tag]))
    pts = El["xyz"][idx]
    K = np.array([net.klass(l_) for l_ in net.links(pts)]).reshape(-1, 4)
    return {"xyz": pts, "K": K, "arm": El["arm"][idx], "surr": {k: El[k][idx] for k in W.FEAT}, "empty": int(empty), "merged": [len(idx)] + net.merged(pts, arm_t)}


def strata(arm, f):
    """how many points each region and each combination of surroundings holds"""
    code = np.stack([np.asarray(arm, int)] + [np.asarray(f[k], int) for k in W.FEAT], axis=1)
    u, c = np.unique(code, axis=0, return_counts=True)
    return {tuple(int(v) for v in r): int(n) for r, n in zip(u, c)}


def describe(a, D, S, r_link=W.R_LINK, nd_swap=False, arm_all=False, merged_all_new=False, same_keys=W.FEAT):
    """every count of the page and the rows of the two tables. r_link, nd_swap (the names of two ND subunits exchanged),
    arm_all, merged_all_new (all new waters added together in place of the confirmed ones), same_keys (what the
    same-surroundings points are matched on): broken copies"""
    P = dict(D["P"])
    if nd_swap:
        a_, b_ = [c for c, n in P["nd"].items() if n in ("ND1", "ND2")]
        P["nd"] = {**P["nd"], a_: P["nd"][b_], b_: P["nd"][a_]}
    T_ = W.titratable(P, W.TITR)
    net = W.Net(T_, P["wx"], r_link)
    new, st, ev = S["new"], S["state"], S["ev"]
    conf = new & (st == 0)
    pl = place(P, net, S["xyz"][new], arm_all)   # every new water
    st_n, ev_n = st[new], ev[new]
    po = place(P, net, S["only_xyz"], arm_all)   # every 9SMI-only water
    found = S["only_found"]
    pm = [place(P, net, m["xyz"], arm_all) for m in S["matched"]]
    sub = lambda ch: short_name(P["mol"][ch], P["nd"].get(ch))  # noqa: E731

    # regions
    regions = {r: {} for r in REGIONS}
    for r, t in by_region(pl["arm"], lambda m: state_counts(st_n, m)).items():
        regions[r]["new waters"] = t
    for r, t in by_region(pl["arm"], lambda m: int((m & (st_n == 0) & (ev_n == 3)).sum())).items():
        regions[r]["confirmed, no evidence before"] = t
    for j, (m, p_) in enumerate(zip(S["matched"], pm)):
        for r, t in by_region(p_["arm"], lambda mm: state_counts(m["state"], mm)).items():
            regions[r][f"matched points {j + 1}"] = t
    for r, t in by_region(po["arm"], lambda m: {"n": int(m.sum()), "found": int((m & found).sum())}).items():
        regions[r]["9SMI-only waters"] = t
    for j, d_ in enumerate(S["like"]):
        for r, t in by_region(d_["arm"], lambda mm, d_=d_: {**state_counts(d_["state"], mm), "near_list": int((mm & d_["near_list"]).sum()), "near_tie": int((mm & d_["tie"]).sum()),
                                                            "away": state_counts(d_["state"], mm & ~d_["near_list"])}).items():
            regions[r][f"{LIKE} {j + 1}"] = t
    # added on the third review: the comparable new waters of each region by the evidence they had and by tier, and the 9SMI page's floors of the waters with no evidence
    tier_n = np.asarray(S["tier"])[new]
    tally = lambda m: {"comparable": int((m & (st_n < 3)).sum()), "on": int((m & (st_n == 0)).sum())}  # noqa: E731
    by_evidence = by_region(pl["arm"], lambda m: {"no evidence": tally(m & (ev_n == 3)), "evidence": tally(m & (ev_n < 3))})
    by_tier = by_region(pl["arm"], lambda m: {t_: tally(m & (tier_n == t_)) for t_ in PR.TIERS})
    m9 = json.load(open(os.path.join(a.missed, "missed.json")))["by_evidence"]
    floors_ne = {k: [{f: int(m9[f"{k} {j + 1}"][NEITHER][f]) for f in ("comparable", "on")} for j in range(N_DRAWS)] for k in MZ.FLOORS}
    dep_ch = W.chain_of(P, P["wx"])
    internal = cKDTree(D["internal"]).query(P["wx"])[0] < 1e-3
    for r, t in by_region(np.array([c in P["nd"] for c in dep_ch], bool), lambda m: {"n": int(m.sum()), "internal": int((m & internal).sum())}).items():
        regions[r]["deposited waters"] = t

    # subunits
    subunits = []
    for ch in sorted(P["mol"], key=lambda c: (c not in P["nd"], sub(c), c)):
        m, mo = pl["chain"] == ch, po["chain"] == ch
        mv = S["moved"].get(ch, {"ca": 0, "unpaired": 0, "far": 0})
        subunits.append({"chain": ch, "subunit": sub(ch), "molecule": P["mol"][ch], "arm_core": int(ch in P["nd"]), "deposited": int((dep_ch == ch).sum()),
                         "ca": mv["ca"], "ca_moved": mv["unpaired"] + mv["far"],
                         **{k: v for k, v in state_counts(st_n, m).items() if k in ("n", "comparable", "on")}, "on_no_evidence": int((m & (st_n == 0) & (ev_n == 3)).sum()),
                         "only": int(mo.sum()), "only_found": int((mo & found).sum())})

    # network: each point tested alone
    rows = {"confirmed new waters": (pl, st_n == 0), "confirmed, no evidence before": (pl, (st_n == 0) & (ev_n == 3)), "new waters beside a 9SMI water": (pl, st_n == 1),
            "new waters with no 9SMI water": (pl, st_n == 2), "new waters, not comparable": (pl, st_n == 3),
            "9SMI-only waters found by the list": (po, found), "9SMI-only waters not found": (po, ~found)}
    rows.update({f"matched points {j + 1}": (p_, np.ones(len(p_["arm"]), bool)) for j, p_ in enumerate(pm)})
    network = {k: by_region(p_["arm"], lambda m, p_=p_, s_=s_: {**net_counts(p_["K"], m & s_), **surr_counts(p_["surr"], m & s_)}) for k, (p_, s_) in rows.items()}
    cm = st_n == 0
    El = S["El"]
    f_conf = {k: v[cm] for k, v in pl["surr"].items()}
    same = [same_surroundings(P, net, T_["arm"], El, W.quotas(El, pl["arm"][cm], f_conf, same_keys), S["seed"], j) for j in range(N_SAME)]
    keys_nw = tuple(k for k in W.FEAT if k != "nwat")
    nowat = [same_surroundings(P, net, T_["arm"], El, W.quotas(El, pl["arm"][cm], f_conf, keys_nw), S["seed"], j, TAG_NOWAT) for j in range(N_SAME)]
    for name, dd in ((SAME, same), (NOWAT, nowat)):
        for j, d_ in enumerate(dd):
            network[f"{name} {j + 1}"] = by_region(d_["arm"], lambda m, d_=d_: {**net_counts(d_["K"], m), **surr_counts(d_["surr"], m)})
    # how far the same-surroundings points share sites with the waters they are held against
    ct, lt = cKDTree(S["xyz"][new][cm]), cKDTree(S["xyz"])
    overlap = []
    for d_ in same:
        s_ = S["carry"](d_["xyz"])[0]
        overlap.append({"n": int(len(s_)), "within 1 A of a confirmed new water": int((ct.query(d_["xyz"])[0] <= ON_GRID).sum()),
                        "within 1 A of a water of the list": int((lt.query(d_["xyz"])[0] <= ON_GRID).sum()), "comparable": int((s_ < 3).sum()), "on": int((s_ == 0).sum()),
                        "exactly 1 A from a water of the list": int((np.abs(lt.query(d_["xyz"])[0] - MATCH_R) <= ON_GRID - MATCH_R).sum())})
    wi = np.flatnonzero(internal)
    Ki = np.array([net.left_out(int(w)) for w in wi]).reshape(-1, 4)
    si = W.surroundings(P, P["wx"][wi], own=wi)
    network["deposited internal waters, each left out"] = by_region(np.array([c in P["nd"] for c in dep_ch[wi]], bool), lambda m: {**net_counts(Ki, m), **surr_counts(si, m)})

    # sets added together
    n_conf = int((st_n == 0).sum())
    pts_conf = S["xyz"][new] if merged_all_new else S["xyz"][new][st_n == 0]
    kf = np.unique(S["only_k"][found])
    merged = {"confirmed new waters": [len(pts_conf)] + net.merged(pts_conf, T_["arm"])}
    for j, m in enumerate(S["matched"]):
        pick = np.sort(np.random.default_rng([S["seed"], j, 11]).choice(len(m["xyz"]), min(n_conf, len(m["xyz"])), replace=False))
        merged[f"matched points {j + 1}, same number"] = [len(pick)] + net.merged(m["xyz"][pick], T_["arm"])
    for name, dd in ((SAME, same), (NOWAT, nowat)):
        for j, d_ in enumerate(dd):
            merged[f"{name} {j + 1}, same number"] = d_["merged"]
    merged["9SMI-only waters found by the list, at 9SMI's positions"] = [int(found.sum())] + net.merged(S["only_xyz"][found], T_["arm"])
    merged["the list's waters that find them, at the list's positions"] = [len(kf)] + net.merged(S["xyz"][kf], T_["arm"])
    merged["9SMI-only waters not found, at 9SMI's positions"] = [int((~found).sum())] + net.merged(S["only_xyz"][~found], T_["arm"])
    lab0 = net.lab
    groups = {"groups": int(len(np.unique(lab0))), "groups that hold a titratable residue": int(len(np.unique(lab0[:net.nR]))),
              "groups that hold a titratable residue of the membrane-arm core": int(len(np.unique(lab0[:net.nR][T_["arm"]]))),
              "titratable residues": int(net.nR), "deposited waters": int(net.nW), "residues named but without a side chain": int(T_["no_side_chain"])}

    # the same waters seen from both sides: a found 9SMI-only water and the water of the list that finds it
    k_new = np.flatnonzero(new)
    row_of = {int(k): c for c, k in enumerate(k_new)}
    fc = np.flatnonzero(found)
    fk = np.array([FINDER[st[k]] if new[k] else FINDER[4] for k in S["only_k"][fc]])
    partner = {}  # row of the new-water table -> row of the 9SMI-only table (the nearest, if a water of the list finds two)
    for c_o in fc[np.argsort(-S["only_d"][fc], kind="stable")]:
        if int(S["only_k"][c_o]) in row_of:
            partner[row_of[int(S["only_k"][c_o])]] = int(c_o)
    cp = [(c, o_) for c, o_ in partner.items() if st_n[c] == 0]
    ka, kb = np.array([min(int(pl["K"][c][0]), 2) for c, _ in cp]), np.array([min(int(po["K"][o_][0]), 2) for _, o_ in cp])
    ja, jb = np.array([pl["K"][c][1] >= 2 for c, _ in cp]), np.array([po["K"][o_][1] >= 2 for _, o_ in cp])
    pairs = {"found 9SMI-only waters": int(len(fc)), "waters of the list that find them": int(len(np.unique(S["only_k"][fc]))),
             "finders": {k: int((fk == k).sum()) for k in FINDER}, "confirmed new waters": n_conf, "confirmed new waters that find a 9SMI-only water": len(cp),
             "at 9SMI's position": dict(zip(AT_REF, [int(sum(pl["chain"][c] != po["chain"][o_] for c, o_ in cp)), int(sum(pl["arm"][c] != po["arm"][o_] for c, o_ in cp)),
                                                     int((ka != kb).sum()), int((ja & jb).sum()), int((ja & ~jb).sum()), int((~ja & jb).sum())]))}
    not_prot = ~P["isatom"][~P["s"]["is_water"]][P["heavy"].query(S["xyz"][new])[1]]
    near_res = np.array([ln[17:20].strip() for ln in P["s"]["lines"]])[~P["s"]["is_water"]][P["heavy"].query(S["xyz"][new])[1]]
    by_res = sorted(((n_, int((near_res[not_prot] == n_).sum())) for n_ in set(near_res[not_prot].tolist())), key=lambda t_: (-t_[1], t_[0]))
    # the ND subunits by how far the two models differ
    whole = pct(sum(s_["ca_moved"] for s_ in subunits), sum(s_["ca"] for s_ in subunits))
    nd_rows = [s_ for s_ in subunits if s_["arm_core"]]
    more = [s_ for s_ in nd_rows if pct(s_["ca_moved"], s_["ca"]) > whole]
    less = [s_ for s_ in nd_rows if s_ not in more]
    moved = {"cut": X.FIT_CUT, "whole_pct": round(whole, 2), "more": [s_["subunit"] for s_ in more], "less": [s_["subunit"] for s_ in less],
             **{k: {f: int(sum(s_[f] for s_ in v)) for f in ("ca", "ca_moved", "n", "comparable", "on")} for k, v in (("more_counts", more), ("less_counts", less))}}
    # added on the third review: found 9SMI-only waters whose finder is a new water that the carry into 9SMI does not confirm (the two directions of the carry disagree)
    odd = [int(c_o) for c_o in fc if new[S["only_k"][c_o]] and st[S["only_k"][c_o]] != 0]
    odd_d = [float(f"{S['only_d'][c_o]:.2f}") for c_o in odd]
    disagree = {"n": len(odd), "ranks": sorted({int(S["only_k"][c_o]) + 1 for c_o in odd}), "dist_list_water": [min(odd_d), max(odd_d)] if odd else [],
                "in_the_subunits_that_moved_more": int(sum(sub(pl["chain"][row_of[int(S["only_k"][c_o])]]) in moved["more"] for c_o in odd))}

    # the two tables of waters
    A_rows = []
    for c, k in enumerate(k_new):
        K = pl["K"][c]
        o_ = partner.get(c)
        Ko = po["K"][o_] if o_ is not None else None
        A_rows.append(dict(zip(NEW_COLS, [int(k) + 1, S["tier"][k], f"{S['p'][k]:.4f}", f"{S['score'][k]:.4f}", *(f"{v:.3f}" for v in S["xyz"][k]), STATE[st[k]],
                                          f"{S['d_ref'][k]:.2f}" if st[k] < 3 and np.isfinite(S["d_ref"][k]) else "", MZ.EV4[ev[k]], pl["chain"][c], sub(pl["chain"][c]),
                                          P["mol"][pl["chain"][c]], int(pl["arm"][c]), int(not not_prot[c]), near_res[c], pl["near"][c], len(pl["links"][c]), link_text(P, net, pl["links"][c]),
                                          int(K[0]), int(K[1]), KLASS[min(int(K[0]), 2)], int(K[1] >= 2),
                                          *((D["ref_label"][S["only"][o_]], sub(po["chain"][o_]), int(po["arm"][o_]), KLASS[min(int(Ko[0]), 2)], int(Ko[1] >= 2)) if o_ is not None else ("",) * 5),
                                          ("2" if ev[k] == 3 else "1") if st[k] == 0 else "", int(k) + 1 if st[k] == 0 else ""])))
    B_rows = []
    order = np.concatenate([np.flatnonzero(found), np.flatnonzero(~found)])
    num = {int(c): n + 1 for n, c in enumerate(order)}
    for c in range(len(S["only"])):
        K, w, k = po["K"][c], S["only"][c], S["only_k"][c]
        B_rows.append(dict(zip(REF_COLS, [D["ref_label"][w], *(f"{v:.3f}" for v in D["ref_xyz"][w]), *(f"{v:.3f}" for v in S["only_xyz"][c]), int(found[c]),
                                          int(k) + 1 if found[c] else "", S["tier"][k] if found[c] else "", f"{S['only_d'][c]:.2f}", po["chain"][c], sub(po["chain"][c]),
                                          P["mol"][po["chain"][c]], int(po["arm"][c]), po["near"][c], len(po["links"][c]), link_text(P, net, po["links"][c]), int(K[0]), int(K[1]),
                                          KLASS[min(int(K[0]), 2)], int(K[1] >= 2), "3" if found[c] else "4", num[c]])))
    J = {"target": a.target, "ref": a.ref_name, "seed": S["seed"], "titles": D["titles"], "pairs": pairs, "moved": moved,
         "nearest_atom_not_protein": {"new waters": int(not_prot.sum()), "confirmed new waters": int((not_prot & cm).sum()), "by_residue": [list(t_) for t_ in by_res]},
         "example_rank": int(min(int(k) + 1 for c, k in enumerate(k_new) if st_n[c] == 0)) if n_conf else 0,
         "tier_by_printed_score": [int(k) + 1 for k in k_new if PR.tier_of(float(f"{S['score'][k]:.4f}"), D["cut"]) != S["tier"][k]],
         "sets": {"new": int(new.sum()), "comparable": int((new & (st < 3)).sum()), "on": int(conf.sum()), "on_no_evidence": int((conf & (ev == 3)).sum()),
                  "only": int(len(S["only"])), "only_found": int(found.sum())},
         "regions": regions, "subunits": subunits, "network": network, "merged": merged, "groups": groups,
         "nd_chains": {n: c for c, n in sorted(P["nd"].items(), key=lambda t: t[1])},
         "near_wall_pct": {"new waters": round(100 * S["near_wall"], 1), **{f"matched points {j + 1}": round(100 * m["near_wall"], 1) for j, m in enumerate(S["matched"])}},
         "like": {"draws": N_LIKE, "matched_on": ["region"] + list(W.FEAT), "places_left_empty": [d_["empty"] for d_ in S["like"]],
                  "strata_equal": [strata(d_["arm"], d_["surr"]) == strata(pl["arm"], pl["surr"]) for d_ in S["like"]] if not arm_all else []},
         "nowat": {"draws": N_SAME, "matched_on": ["region"] + list(keys_nw), "places_left_empty": [d_["empty"] for d_ in nowat]},
         "same_surroundings": {"draws": N_SAME, "matched_on": ["region"] + list(same_keys), "places_left_empty": [d_["empty"] for d_ in same], "eligible_points": int(len(El["xyz"])),
                               "overlap": overlap,
                               "strata_of_the_confirmed": len(strata(pl["arm"][cm], {k: v[cm] for k, v in pl["surr"].items()})),
                               "strata_equal": [strata(d_["arm"], d_["surr"]) == strata(pl["arm"][cm], {k: v[cm] for k, v in pl["surr"].items()}) for d_ in same]},
         "settings": {"tier_cutoffs": {k_: float(v_) for k_, v_ in D["cut"].items()}, "link": r_link, "on": MATCH_R, "beside": MIN_SEP, "draws": N_DRAWS, "residues": W.MAIN_SET, "G_INT": X.G_INT, "near_wall": MZ.NEAR_WALL},
         "by_evidence": by_evidence, "by_tier": by_tier, "floors_no_evidence": floors_ne, "carry_disagrees": disagree}
    J["expectations"] = expectations(J)
    return J, A_rows, B_rows


# ----------------------------------------------------------------------------- reading the counts
def pct(a, b):
    return 100.0 * a / b if b else float("nan")


def on_share(t):
    return pct(t["on"], t["comparable"])


def rate(J, row, key, region=ALL):
    t = J["network"][row][region]
    return pct(t[key], t["n"])


def draws(J, key, region=ALL, what="network"):
    return [rate(J, f"matched points {j + 1}", key, region) if what == "network" else on_share(J["regions"][region][f"matched points {j + 1}"]) for j in range(J["settings"]["draws"])]


def same_draws(J, key, region=ALL):
    return [rate(J, f"{SAME} {j + 1}", key, region) for j in range(J["same_surroundings"]["draws"])]


def same_merged(J, col):
    return [J["merged"][f"{SAME} {j + 1}, same number"][col] for j in range(J["same_surroundings"]["draws"])]


def mean_rng(v, f="{:.1f}"):
    """mean of the draws with their lowest and highest"""
    return f"{f.format(float(np.mean(v)))} ({f.format(min(v))}-{f.format(max(v))})"


def side(x, v):
    """where a value lies against the draws"""
    return "above every draw" if x > max(v) else "below every draw" if x < min(v) else "inside the draws' range"


def verdict(ok):
    return "holds" if ok else "does not hold"


def expectations(J):
    """E1-E5 as written in the brief before any run"""
    R, M = J["regions"], J["merged"]
    e1 = [on_share(R[ARM]["new waters"]), on_share(R[REST]["new waters"])]
    e2 = [rate(J, "confirmed new waters", "joins 2+ groups"), rate(J, "new waters with no 9SMI water", "joins 2+ groups")]
    e3 = [rate(J, "confirmed new waters", "apart")] + draws(J, "apart")
    e4 = [rate(J, "9SMI-only waters found by the list", "apart"), rate(J, "9SMI-only waters not found", "apart")]
    e5 = [M["confirmed new waters"][2]] + [M[f"matched points {j + 1}, same number"][2] for j in range(J["settings"]["draws"])]
    return {"E1": {"says": "among comparable new waters, the share with a 9SMI water within 1 A is lower in the membrane-arm core than outside it", "values": e1,
                   "verdict": verdict(e1[0] < e1[1]), "chance": "1 in 2"},
            "E2": {"says": "confirmed new waters join 2+ groups more often than new waters with no 9SMI water within 2.4 A", "values": e2, "verdict": verdict(e2[0] > e2[1]), "chance": "1 in 2"},
            "E3": {"says": "confirmed new waters are apart less often than room-matched random new cavity points, in every draw", "values": e3,
                   "verdict": verdict(all(e3[0] < v for v in e3[1:])), "chance": "1 in 4"},
            "E4": {"says": "of the cavity waters 9SMI has and 7R44's model lacks, those the list finds are apart less often than those it does not find", "values": e4,
                   "verdict": verdict(e4[0] < e4[1]), "chance": "1 in 2"},
            "E5": {"says": "added together, the confirmed new waters remove more groups that hold a titratable residue than the same number of room-matched random new cavity points, in every draw",
                   "values": e5, "verdict": verdict(all(e5[0] > v for v in e5[1:])), "chance": "1 in 4"}}


def stricter(J):
    """E3 and E5 read against the same-surroundings points (added after the first run): value, draws, where the value lies, would it hold"""
    ap, sa = rate(J, "confirmed new waters", "apart"), same_draws(J, "apart")
    m, sm = J["merged"]["confirmed new waters"][2], same_merged(J, 2)
    return {"E3": {"value": ap, "draws": sa, "side": side(ap, sa), "holds": bool(ap < min(sa))}, "E5": {"value": m, "draws": sm, "side": side(m, sm), "holds": bool(m > max(sm))}}


def stricter_text(J):
    t, ns = stricter(J), J["same_surroundings"]["draws"]
    end = {2: "Both hold against them as well.", 1: "Only one of the two holds against them.", 0: "Neither holds against them."}[sum(v["holds"] for v in t.values())]
    return ("E3 and E5 were written against matched points, a floor that shares only the distance to the nearest atom. The wire page had already held the list's waters against "
            "same-surroundings points and found that they join groups less often than such points, so these two lines were easy to meet: that they hold as written says little. "
            f"The last column reads them against the same-surroundings points ({ns} draws, added after the first run). {end}")


def strict_cell(J, k):
    """the last column of the expectations table: an expectation read against the like-for-like floor, where there is one (added after the review)"""
    t, q = stricter(J), J["pairs"]
    if k in t:
        f, u = ("{:.1f}", "%") if k == "E3" else ("{:.0f}", "")
        return f"{f.format(t[k]['value'])}{u} against {mean_rng(t[k]['draws'], f)}{u}: {verdict(t[k]['holds'])} ({t[k]['side']})"
    if k == "E1":
        return f"as a multiple of the points with the new waters' surroundings: {per_floor(J, ARM, 'like'):.1f} core, {per_floor(J, REST, 'like'):.1f} rest"
    if k == "E4":
        return f"not a separate test: {q['finders'][FINDER[0]]:,} of the {q['found 9SMI-only waters']:,} found waters are the confirmed new waters themselves"
    return "no like-for-like floor: the two rows differ in their surroundings"


# ----------------------------------------------------------------------------- the page and the files
def rng(v, f="{:.1f}"):
    lo, hi = f.format(min(v)), f.format(max(v))
    return lo if lo == hi else f"{lo}-{hi}"


# ---- added on the third review (2026-12-23): counts with their base
AHEAD = {"above every draw": "ahead of them in every draw", "below every draw": "behind them in every draw", "inside the draws' range": "not ahead of them (inside the draws' range)"}


def ahead_text(J):
    """the list's share confirmed against the random points that lie in the list's own sites, in each region"""
    w = {r_: AHEAD[side(on_share(J["regions"][r_]["new waters"]), like_draws(J, r_, "near_on"))] for r_ in (ARM, REST)}
    return f"in both regions the list is {w[ARM]}" if w[ARM] == w[REST] else f"in the core the list is {w[ARM]}, in the rest {w[REST]}"


def at_mix(mix, rates):
    """the share confirmed (per cent) that the classes of `rates` (class -> comparable, on) give when each class holds as many comparable waters as in `mix`"""
    n = sum(t["comparable"] for t in mix.values())
    if not n or any(mix[k]["comparable"] and not rates[k]["comparable"] for k in mix):
        return float("nan")
    return 100.0 * sum(mix[k]["comparable"] * rates[k]["on"] / rates[k]["comparable"] for k in mix if mix[k]["comparable"]) / n


def none_at_mix(mix, rates):
    """of the confirmed waters, the per cent with no evidence, if the comparable waters of `mix` were confirmed at the shares of `rates` (both: class -> comparable, on)"""
    if any(mix[k]["comparable"] and not rates[k]["comparable"] for k in mix):
        return float("nan")
    on = {k: mix[k]["comparable"] * rates[k]["on"] / rates[k]["comparable"] if mix[k]["comparable"] else 0.0 for k in mix}
    return pct(on["no evidence"], sum(on.values()))


def part_of(x, a_, b_):
    """how far x lies from a_ on the way to b_, in per cent of the way"""
    return pct(x - a_, b_ - a_) if b_ != a_ else float("nan")


def no_evidence_text(J):
    """the confirmed waters with no evidence against how many such waters each region holds; the whole complex beside the 9SMI page's floors"""
    B_, F_ = J["by_evidence"], J["floors_no_evidence"]
    ne, ev = {r_: B_[r_]["no evidence"] for r_ in REGIONS}, {r_: B_[r_]["evidence"] for r_ in REGIONS}
    tot = {r_: ne[r_]["comparable"] + ev[r_]["comparable"] for r_ in REGIONS}
    held = {r_: pct(ne[r_]["comparable"], tot[r_]) for r_ in REGIONS}
    p = {r_: pct(ne[r_]["on"], ne[r_]["on"] + ev[r_]["on"]) for r_ in REGIONS}
    of = lambda t: f"{on_share(t):.1f}% ({t['on']:,} of {t['comparable']:,})"  # noqa: E731
    at = none_at_mix(B_[ARM], B_[REST])
    fl = {k: rng([on_share(t) for t in v]) for k, v in F_.items()}
    return (f"The core holds {'more' if held[ARM] > held[REST] else 'no more'} waters with no evidence: {ne[ARM]['comparable']:,} of its {tot[ARM]:,} comparable new waters ({held[ARM]:.0f}%), "
            f"against {ne[REST]['comparable']:,} of {tot[REST]:,} ({held[REST]:.0f}%) in the rest. Of the waters with no evidence {of(ne[ARM])} are confirmed in the core and {of(ne[REST])} in the rest; "
            f"of the waters with evidence {of(ev[ARM])} and {of(ev[REST])}. With the rest's two shares confirmed and the core's own numbers of waters, the {p[ARM]:.0f}% would be {at:.0f}%: "
            f"the number of waters with no evidence, not a higher share of them confirmed, accounts for {part_of(at, p[REST], p[ARM]):.0f}% of the difference between the {p[REST]:.0f}% and the {p[ARM]:.0f}%. "
            f"In the whole complex {of(ne[ALL])} of the waters with no evidence are confirmed. The {J['ref']} page's two floors for such waters, whole complex, {len(F_['random points'])} draws each: "
            f"random cavity points with no evidence {fl['random points']}%, waters with no evidence placed in a random order {fl['random order']}%. "
            "No floor by region was drawn, and the page does not test whether the two regions' shares differ.")


TIER_TITLE = "**E1 by tier of the list and region** (made after the results were seen, on the third review; no random floor)"


def tier_lines(J):
    """the share confirmed by tier in the core and in the rest, tier D's share of each region, and each region's shares by tier at the core's mix of tiers"""
    T = J["by_tier"]
    tiers = list(T[ARM])
    tot = {r_: {f: sum(T[r_][t_][f] for t_ in tiers) for f in ("comparable", "on")} for r_ in (ARM, REST)}
    cell = lambda t: f"{t['on']:,} of {t['comparable']:,} ({on_share(t):.1f}%)"  # noqa: E731
    last = tiers[-1]
    std = at_mix(T[ARM], T[REST])
    lower = sum(on_share(T[ARM][t_]) < on_share(T[REST][t_]) for t_ in tiers)
    return [TIER_TITLE, "", "| tier | membrane-arm core: confirmed of the comparable new waters | rest of the complex: confirmed of the comparable new waters |", "|---|---|---|",
            *[f"| {t_} | {cell(T[ARM][t_])} | {cell(T[REST][t_])} |" for t_ in tiers], f"| all tiers | {cell(tot[ARM])} | {cell(tot[REST])} |",
            f"| tier {last} among the region's comparable new waters | {T[ARM][last]['comparable']:,} of {tot[ARM]['comparable']:,} ({pct(T[ARM][last]['comparable'], tot[ARM]['comparable']):.1f}%) | "
            f"{T[REST][last]['comparable']:,} of {tot[REST]['comparable']:,} ({pct(T[REST][last]['comparable'], tot[REST]['comparable']):.1f}%) |",
            f"| all tiers, at the core's mix of tiers | {at_mix(T[ARM], T[ARM]):.1f}% | {std:.1f}% |", "",
            f"E1 compares the two regions over all tiers. The last row applies each region's shares by tier to the numbers of comparable new waters that the core has in each tier: "
            f"the rest would then be confirmed at {std:.1f}%, not {on_share(tot[REST]):.1f}%, so the mix of tiers accounts for "
            f"{part_of(std, on_share(tot[REST]), on_share(tot[ARM])):.0f}% of the difference to the core's {on_share(tot[ARM]):.1f}%. The core's share is the lower one in {lower} of the {len(tiers)} tiers. "
            f"E1 {J['expectations']['E1']['verdict']} as written; this table does not change its verdict.", ""]


def any_of(names):
    """A, B or C"""
    return " or ".join([", ".join(names[:-1]), names[-1]]) if len(names) > 1 else "".join(names) or "no subunit"


def disagree_text(J):
    """the found 9SMI-only waters whose finder is a new water that the carry into 9SMI does not confirm"""
    Q_, d, MV = J["pairs"], J["carry_disagrees"], J["moved"]
    f = Q_["finders"]
    if not d["n"]:
        return f"Every new water of the list that finds a {J['ref']}-only water is itself confirmed: the two directions of the carry agree."
    return (f"For {d['n']:,} of the {Q_['found 9SMI-only waters']:,} found {J['ref']}-only waters the two directions of the carry disagree: the {J['ref']} water, carried into {J['target']}, lies within "
            f"{MATCH_R:g} A of a new water of the list ({rng(d['dist_list_water'], '{:.2f}')} A), but that new water, carried into {J['ref']}, is beside a {J['ref']} water ({f[FINDER[1]]:,}), "
            f"has none within {MIN_SEP} A ({f[FINDER[2]]:,}) or cannot be compared ({f[FINDER[3]]:,}). For {d['in_the_subunits_that_moved_more']:,} of the {d['n']:,} the new water lies in "
            f"{any_of(MV['more'])}, the ND subunits that the two-states line of the short answer names. Ranks of these new waters: {', '.join(f'{k_:,}' for k_ in d['ranks'])}.")


def n_pct(a, b):
    return f"{a:,} ({pct(a, b):.1f}%)" if b else f"{a:,}"


def linking(A_rows):
    """confirmed new waters of the membrane-arm core that join titratable residues, best score first"""
    r = [x for x in A_rows if x["in_9SMI"] == "on" and int(x["arm_core"]) and int(x["joins_titratable"])]
    return sorted(r, key=lambda x: -float(x["order_score"]))


def linking_ref(B_rows):
    """9SMI-only waters of the membrane-arm core that join titratable residues: the found ones first"""
    r = [x for x in B_rows if int(x["arm_core"]) and int(x["joins_titratable"])]
    return sorted(r, key=lambda x: (-int(x["found_by_list"]), x["subunit"], x["water_9SMI"]))


def links_of(links, names=None):
    """a water's links without the distances: residues as chain:name+number, a deposited water as `water chain:number`.
    names: chain letter -> subunit name, printed in place of the letter"""
    out = []
    for t in links.split("; "):
        if t:
            lab = t.rsplit(" ", 1)[0]
            ch, rest = lab.split(":")[0], lab.split(":")[1]
            ch = names.get(ch, ch) if names else ch
            out.append(f"water {ch}:{rest[3:]}" if ":HOH" in lab else f"{ch}:{rest}")
    return ", ".join(out)


def like_draws(J, region=ALL, key="share"):
    """the points with the new waters' surroundings, per draw: the share confirmed, the share within 1 A of a water of the list (near), the share at exactly 1 A (tie), the share confirmed of those within 1 A of a list water (near_on) or away from the list's waters (away)"""
    t = [J["regions"][region][f"{LIKE} {j + 1}"] for j in range(J["like"]["draws"])]
    near_on = lambda x: pct(x["on"] - x["away"]["on"], x["comparable"] - x["away"]["comparable"])  # noqa: E731
    return [on_share(x) if key == "share" else pct(x["near_list"], x["n"]) if key == "near" else pct(x["near_tie"], x["n"]) if key == "tie" else near_on(x) if key == "near_on"
            else on_share(x["away"]) for x in t]


def per_floor(J, region, floor="matched"):
    """the list's confirmed share as a multiple of a floor's mean share: matched points, the points with the new waters' surroundings (like), or those of them away from the list's waters (away)"""
    v = draws(J, None, region, "regions") if floor == "matched" else like_draws(J, region, "share" if floor == "like" else "away")
    return on_share(J["regions"][region]["new waters"]) / float(np.mean(v))


def side_n(x, v):
    """side(), with the number of draws below the value when it lies inside their range"""
    t = side(x, v)
    return t if not t.startswith("inside") else f"{t}, above {sum(x > d for d in v)} of {len(v)}"


APART = {"above every draw": "more often than such points in every draw", "below every draw": "less often than such points in every draw",
         "inside the draws' range": "as often as such points (inside the draws' range)"}
JOINS = {"above every draw": "more often in every draw", "below every draw": "less often in every draw", "inside the draws' range": "at a rate inside the draws' range"}


def so_text(J):
    """the short answer's last line, from where the confirmed waters lie against the same-surroundings draws"""
    w = lambda key, r: side(rate(J, "confirmed new waters", key, r), same_draws(J, key, r))  # noqa: E731
    ap, jn, ap_c, jn_c = w("apart", ALL), w("joins 2+ groups", ALL), w("apart", ARM), w("joins 2+ groups", ARM)
    core = "the same holds in the membrane-arm core" if (ap_c, jn_c) == (ap, jn) else f"in the membrane-arm core they are apart {APART[ap_c]} and join two or more groups {JOINS[jn_c]}"
    end = "The list picks out positions that link the network." if jn == "above every draw" else "The page says where these waters are; it does not show that the list picks out linking positions."
    return (f"the confirmed waters are places where {J['ref']} shows a water. Tested alone against free cavity points with the same surroundings, they are apart from {J['target']}'s network {APART[ap]} "
            f"and join two or more groups {JOINS[jn]}; {core}. {end}")


def names_of(J):
    return {s_["chain"]: s_["subunit"] for s_ in J["subunits"]}


def by_subunit(J):
    """the share confirmed in each ND subunit with more moved C-alpha atoms than the whole complex, against the range of the other ND subunits"""
    MV = J["moved"]
    nd = [s for s in J["subunits"] if s["arm_core"]]
    more, less = [s for s in nd if s["subunit"] in MV["more"]], [s for s in nd if s["subunit"] in MV["less"]]
    sh = lambda s: pct(s["on"], s["comparable"])  # noqa: E731
    lo, hi = min(sh(s) for s in less), max(sh(s) for s in less)
    below = [s["subunit"] for s in more if sh(s) < lo]
    return (f"By subunit: {', '.join(f'{s["subunit"]} {sh(s):.1f}% ({s["on"]:,} of {s["comparable"]:,})' for s in more)}, against {lo:.1f}-{hi:.1f}% in the other {len(less)}: "
            f"{len(below)} of the {len(more)} lie below that range" + (f" ({', '.join(below)})" if below else "") + ". This split was made after the results were seen and has no random floor."
            )


def lead(J):
    S, R, N, M, Q_, MV = J["sets"], J["regions"], J["network"], J["merged"], J["pairs"], J["moved"]
    a, r = R[ARM]["new waters"], R[REST]["new waters"]
    c, nd, ns = N["confirmed new waters"], J["settings"]["draws"], J["same_surroundings"]["draws"]
    core = sorted([s for s in J["subunits"] if s["arm_core"]], key=lambda s: -s["on"])
    other = sorted([s for s in J["subunits"] if not s["arm_core"]], key=lambda s: (-s["on"], s["subunit"]))[:3]
    ne_a, ne_r = R[ARM]["confirmed, no evidence before"], R[REST]["confirmed, no evidence before"]
    val = lambda key, reg: rate(J, "confirmed new waters", key, reg)  # noqa: E731
    cmp_ = lambda key, reg: f"{val(key, reg):.1f}% against {mean_rng(same_draws(J, key, reg))}% ({side_n(val(key, reg), same_draws(J, key, reg))})"  # noqa: E731
    m, sm = M["confirmed new waters"], same_merged(J, 2)
    mc, lc, at, npair = MV["more_counts"], MV["less_counts"], Q_["at 9SMI's position"], Q_["confirmed new waters that find a 9SMI-only water"]
    states = (f"- **Two states of the enzyme:** {J['target']} is \"{J['titles'][J['target']]}\", {J['ref']} is \"{J['titles'][J['ref']]}\". A water of one state need not exist in the other. "
              + (f"In the ND subunits with a larger share of moved C-alpha atoms than the whole complex ({MV['whole_pct']:.1f}%), which are {', '.join(MV['more'])} "
                 f"({pct(mc['ca_moved'], mc['ca']):.0f}% of theirs moved or missing), {pct(mc['on'], mc['comparable']):.1f}% of the comparable new waters are confirmed and "
                 f"{pct(mc['n'] - mc['comparable'], mc['n']):.0f}% of the new waters cannot be compared; in the other ND subunits ({', '.join(MV['less'])}) {pct(lc['on'], lc['comparable']):.1f}% and "
                 f"{pct(lc['n'] - lc['comparable'], lc['n']):.0f}%. " + by_subunit(J)
                 if MV["more"] and MV["less"] else "No ND subunit stands out by the share of its C-alpha atoms that moved."))
    return [f"- **Where:** {a['on']:,} of the {S['on']:,} confirmed new waters ({pct(a['on'], S['on']):.0f}%) lie in the membrane-arm core (the seven ND subunits): "
            + ", ".join(f"{s['subunit']} {s['on']:,}" for s in core) + f". The other {r['on']:,} lie in the rest of the complex; the largest counts are in "
            + ", ".join(f"{s['subunit']} ({s['on']:,})" for s in other) + f", together {pct(sum(s['on'] for s in other), r['on']):.0f}% of them. "
            f"For comparison, the core holds {a['comparable']:,} of the {S['comparable']:,} comparable new waters ({pct(a['comparable'], S['comparable']):.0f}%), "
            f"and these three subunits hold {sum(s['comparable'] for s in other):,} of the rest's {r['comparable']:,} ({pct(sum(s['comparable'] for s in other), r['comparable']):.0f}%).",
            f"- **Share confirmed:** {on_share(a):.1f}% of the comparable new waters in the membrane-arm core, {on_share(r):.1f}% in the rest. Random cavity points with the new waters' surroundings "
            f"are confirmed at {mean_rng(like_draws(J, ARM))}% and {mean_rng(like_draws(J, REST))}%: the list's share is {per_floor(J, ARM, 'like'):.1f} times theirs in the core and "
            f"{per_floor(J, REST, 'like'):.1f} times in the rest. {mean_rng(like_draws(J, ALL, 'near'))}% of those random points lie within {MATCH_R:g} A of a water of the list "
            f"(any of its waters, new or not), in the same sites. Those are confirmed at {mean_rng(like_draws(J, ARM, 'near_on'))}% in the core and {mean_rng(like_draws(J, REST, 'near_on'))}% in the rest, "
            f"against the list's {on_share(a):.1f}% and {on_share(r):.1f}%: {ahead_text(J)}. "
            f"The ones away from the list's waters are confirmed at {mean_rng(like_draws(J, ARM, 'away'))}% and {mean_rng(like_draws(J, REST, 'away'))}% "
            f"({per_floor(J, ARM, 'away'):.1f} and {per_floor(J, REST, 'away'):.1f} times). Against matched points, which share only the distance to the nearest atom, "
            f"the multiples are {per_floor(J, ARM):.1f} and {per_floor(J, REST):.1f}.",
            states,
            f"- **Waters with no evidence before:** {ne_a:,} of the core's {a['on']:,} confirmed waters ({pct(ne_a, a['on']):.0f}%) had neither a density peak nor a water in another structure, "
            f"against {ne_r:,} of {r['on']:,} ({pct(ne_r, r['on']):.0f}%) in the rest. " + no_evidence_text(J),
            f"- **What they would link:** each confirmed water tested alone, held against random points with the same surroundings ({ns} draws: mean, lowest and highest). "
            f"Apart, no link to the network: {cmp_('apart', ALL)}. Joins two or more groups: {c[ALL]['joins 2+ groups']:,} of {S['on']:,}, {cmp_('joins 2+ groups', ALL)}. "
            f"In the membrane-arm core: apart {cmp_('apart', ARM)}; joins {c[ARM]['joins 2+ groups']:,} of {c[ARM]['n']:,}, {cmp_('joins 2+ groups', ARM)}. "
            f"{c[ARM]['joins titratable residues']:,} waters of the core would join groups that each hold a titratable residue; they are listed below.",
            f"- **Added together,** the {m[0]:,} confirmed new waters leave {m[2]:,} fewer groups that hold a titratable residue ({m[3]:,} of the membrane-arm core); "
            f"the same number of same-surroundings points {mean_rng(sm, '{:.0f}')} ({side_n(m[2], sm)}) and {mean_rng(same_merged(J, 3), '{:.0f}')} ({side_n(m[3], same_merged(J, 3))}); of matched points "
            f"{rng([M[f'matched points {j + 1}, same number'][2] for j in range(nd)], '{:,}')}.",
            f"- **The same waters from both sides:** {npair:,} of the {S['on']:,} confirmed new waters are also the {J['ref']}-only waters found by the list ({S['only_found']:,}), seen at {J['ref']}'s position. "
            f"Those two rows of Tables 3 and 4 are mostly the same waters, not two tests. The two positions lie within {MATCH_R:g} A of each other and the labels move with them: "
            f"{at[AT_REF[0]]:,} of the {npair:,} have another subunit at {J['ref']}'s position, {at[AT_REF[1]]:,} another region, {at[AT_REF[2]]:,} another network class.",
            "- **So:** " + so_text(J)]


def shown_subunits(J, n=8):
    """the seven ND subunits, then the other subunits with the most confirmed waters: n of them and every one tied with the last; the rest"""
    core = [s for s in J["subunits"] if s["arm_core"]]
    other = sorted([s for s in J["subunits"] if not s["arm_core"]], key=lambda s: (-s["on"], s["subunit"]))
    k = n
    while k < len(other) and other[k]["on"] == other[n - 1]["on"]:
        k += 1
    return core, other[:k], other[k:]


def check_covers():
    """what `check` does with each part of the page, in the page's words"""
    code = sorted({n + 1 for n, (_, fn) in enumerate(LINES) if fn.__name__ in {c[3] for c in CODE}})
    rest = [n + 1 for n in range(len(LINES)) if n + 1 not in code]
    nums = lambda v: ", ".join(str(x) for x in v)  # noqa: E731
    return ["- **Counted again with other code** (the structure files read by a second parser; plain distances for the waters, search trees over the second parser's atoms for the random points; "
            "a union-find): the subunit and region of every water, of every deposited water and of every random point; the nearest residues and the residue name of the nearest atom; "
            "every water's links by name and distance, its groups and class; the class of every deposited water left out; every row of Tables 3 and 4, each random draw included; "
            "the surroundings columns of every row in every region; the labels at 9SMI's position, from the two CSV files; "
            "the moved C-alpha atoms (residues paired by number, the check's own fit: equal within two atoms a chain); the titles (as the gemmi library reads them).",
            "- **Drawn again with the script's draw and the same seed, then tested with other code:** every random set (its points are free cavity points, new, 2.4 A apart, with the region and surroundings "
            "the page names).",
            "- **The page's sentences:** every sentence and table row that carries a count of waters, points, pairs, groups, atoms or draws is built again from `where.json` and the two CSV files by the "
            "check's own arithmetic and its own table of words (more often, less often, inside the range, ahead, more): the short answer, the counts under *Words*, Tables 1 to 4 with their notes, the "
            "tables of the same waters from both sides, the two lists of linking waters, the expectations table in both readings with the closing sentence on E3 and E5 and the table of E1 by tier, "
            "the counts under *Files* and in the list of changes, and the titles, read again from the two files. Each must stand on the page letter for letter. "
            "The numbers added on the third review are counted for this from the rows of the two CSV files, not taken from `where.json`: the largest counts of the rest and the two bases of the *Where* "
            "line, the waters with and without evidence in each region, the table by tier, the finders for which the carry disagrees. The two floors of the waters with no evidence are read from the "
            "9SMI page's `missed.json`. Not built again: the sentences without a count, and the settings the page repeats (distances such as 1 A, 2.4 A and 3.5 A, the resolutions).",
            "- **The viewer script and the names:** each legend line of the viewer script is held against the colour command of the same chain, both read by the check, against the colour PyMOL gives "
            "that chain and against the words the check holds for it; the chain colours under *Files* likewise. Every rule that makes a short subunit name is tested on a molecule name with a typed-out "
            "answer; the check itself still names the subunits of the rows with the script's rules.",
            "- **Carried a second way:** the states are the script's (xstruct.py's carry; the 9SMI page's check tests it on made-up pairs) and the counts use them. The check carries every counted point "
            f"with a fit of its own: the rigid fit of the C-alpha atoms within {LOCAL_R2:g} A of the point, residues paired by chain letter and number, pairs more than {FIT_CUT2:g} A apart after the fit "
            "dropped once. For the new waters, each draw of matched points, each draw of points with the new waters' surroundings and the same-surroundings points of the network test (their draws together), "
            f"the two carries must give the same state for at least {100 * AGREE_SAME:.1f}% of the points both can compare, each must confirm at least {100 * AGREE_ON:.0f}% of the points the other confirms, "
            f"and each must be able to compare at least {100 * AGREE_COMP:.0f}% of the points the other can. For the new waters the two distances to the 9SMI water may differ by more than {AGREE_D} A for "
            f"at most {100 * AGREE_D_SHARE:.0f}% of them. At least {100 * BACK_SHARE:.0f}% of the 9SMI-only waters must lie within {BACK_R} A of their 9SMI position carried back by the check's fit. "
            "The values measured, and what a carry 0.25 A off gives, stand beside these limits in the script; three of the broken copies start the script's carry 0.5 A beside the point. "
            "The coarser test by the rigid fit of the nearest chain is kept.",
            "- **Taken from the script, not redone:** the list itself (compared row by row with the published list) and the evidence a water had (the 9SMI page's rule). Since the third review the kind "
            "of evidence of every row is held against the published list's own columns `density_peak` and `other_structures`, by a mapping written out in the check; the peaks and the other structures' "
            "waters themselves are not looked up again.",
            "- **Tested on broken copies:** every line of the check but the last must fail on a copy of the results with one thing wrong; `check --tamper` lists the copies (the last line's rule is tested on "
            f"a made-up git status). Lines {nums(code)} must also fail on the output of this script with one piece of its code changed ({len(CODE)} changes). Lines {nums(rest)} have no such copy: "
            "a changed script still writes files that agree with their own counts and with its own inputs, and the rest test the views of the inputs or the state of the repository."]


def render(J, A_rows, B_rows):
    S, R, N, M, E, G, Q_, MV = J["sets"], J["regions"], J["network"], J["merged"], J["expectations"], J["groups"], J["pairs"], J["moved"]
    nd, ns, nl = J["settings"]["draws"], J["same_surroundings"]["draws"], J["like"]["draws"]
    names, at, npair = names_of(J), Q_["at 9SMI's position"], Q_["confirmed new waters that find a 9SMI-only water"]
    nap = J["nearest_atom_not_protein"]
    o = [f"# Where the waters of the 9SMI test sit in {J['target']}", "",
         f"Made by `scripts/where.py run`. The sets are those of `results_cionly/missed` "
         f"(bovine {J['target']}, 2.40 A, against {J['ref']}, the same enzyme at 2.01 A, which no training, label or evidence step read). "
         "Subunit names, the membrane-arm core and the network test are those of `results_cionly/wires`. Nothing was tuned on this page. "
         "`scripts/where.py check` tests the page; what it counts again with its own code, and what it takes from this script, is listed at the end.", "",
         "## Short answer", "", *lead(J), "",
         "## Words", "",
         f"- **The list:** the published water list of {J['target']} (`{MZ.PUBLISHED}`), made by networks and a second stage that were not trained on {J['target']}. **Rank:** a water's place in it, "
         f"by score. **Tier** A to D: bands of that score ({', '.join(f'{k_} from {v_:.2f}' for k_, v_ in J['settings']['tier_cutoffs'].items())}, D below; the cut-offs of `model/model.json`). "
         f"The {J['ref']} page gives the share confirmed by tier. **A water of the list** is any of its waters, new or not, unless the page says *new*.",
         f"- **Cavity point:** a point of the 0.5 A grid in a cavity of {J['target']}, at least {MIN_SEP} A from every non-water atom; *new*, or *free*, when it is also more than {MIN_SEP} A from every "
         "deposited water. **Floor:** the share that random points reach in the same test.",
         f"- **New water:** a water of the list more than {MIN_SEP} A from every water of {J['target']}'s deposited model ({S['new']:,}). **Comparable** ({S['comparable']:,}): the point can be carried into "
         f"{J['ref']} (the C-alpha atoms around it fit) and has room there, {X.CLASH:.1f} A from every non-water atom.",
         f"- **Confirmed:** a new water with a {J['ref']} water within {MATCH_R:g} A ({S['on']:,}; {S['on_no_evidence']:,} of them had no evidence before: no density peak, no water in another structure). "
         f"Confirmed means seen in {J['ref']}.",
         f"- **{J['ref']}-only water:** a {J['ref']} water in a cavity of {J['target']} (within {J['settings']['G_INT']} A of a cavity grid point), more than {MIN_SEP} A from every deposited water of "
         f"{J['target']} ({S['only']:,}); *found* = a water of the list within {MATCH_R:g} A ({S['only_found']:,}).",
         f"- **Subunit:** the chain of the nearest protein atom of {J['target']}, named from the PDB header. **Membrane-arm core:** that chain is one of the seven ND subunits "
         f"({', '.join(f'{n} = chain {c}' for n, c in J['nd_chains'].items())}). **Rest of the complex:** the other {len(J['subunits']) - len(J['nd_chains'])} chains: the hydrophilic arm and the "
         f"accessory subunits, those in the membrane included. For {nap['new waters']:,} new waters ({nap['confirmed new waters']:,} confirmed) the nearest atom is not a protein atom "
         f"but one of a HETATM record (a lipid, a detergent, a cofactor, an ion or a modified residue; by the model's residue names: {', '.join(f'{n_} {c_}' for n_, c_ in nap['by_residue'])}); "
         "they too are named by the nearest protein atom.",
         f"- **Network:** the titratable side chains ({J['settings']['residues']}; {G['titratable residues']:,}) and the deposited waters ({G['deposited waters']:,}) of {J['target']}, "
         f"linked when two of their N or O atoms lie within {J['settings']['link']} A. A **group** is a connected part ({G['groups']:,} groups; a lone residue or water is a group of one). "
         "A point tested alone is *apart* (no link), in *one group*, or *joins 2+ groups*. The models have no hydrogens: a link is a distance, not a proven hydrogen bond.",
         f"- **Matched points:** random new cavity points, {MIN_SEP} A apart, as far from the nearest atom as the list's new waters ({nd} draws; the floor of the 9SMI page). "
         "E3 and E5, written before the run, call them *room-matched random new cavity points*: room is the distance to the nearest atom.",
         f"- **Same-surroundings points:** random new cavity points, {MIN_SEP} A apart, each in the region and with the surroundings of the water whose place it takes: the number of N and O atoms "
         f"within 3.5 A, a carbon within 3 A or not, an N or O atom within 3 A or not, the number of deposited waters within 3.5 A (the wire page's rule). Two kinds: one point for each confirmed new water, "
         f"for the network test ({ns} draws); one for each new water, carried into {J['ref']} like the waters, for the share confirmed ({nl} draws). "
         "They are free cavity points, not points without a water: many lie in the sites the list's waters occupy (the notes under Tables 1 and 3 say how many). "
         f"**Like points** (the note under Table 1) are the second kind. *The like points the list did not choose* are those of them more than {MATCH_R:g} A from every water of the list.",
         f"- **Deposited internal water:** a deposited water of {J['target']} inside a cavity (the positives of the training data; {R[ALL]['deposited waters']['internal']:,} of the "
         f"{R[ALL]['deposited waters']['n']:,} deposited waters). **Left out** (Table 3): the water is taken out of the network and its own position is tested like any other point.",
         f"- **Moved C-alpha atom:** a C-alpha atom of {J['target']} with no partner in {J['ref']}'s model, or more than {MV['cut']:g} A from it after the chain's own rigid fit.", "",
         "## Table 1. By region", "",
         "| | new waters | comparable | confirmed | points with the new waters' surroundings confirmed | matched points confirmed | confirmed with no evidence before | "
         + f"{J['ref']}-only waters | found by the list | deposited waters of {J['target']} |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for r in REGIONS:
        t, q = R[r]["new waters"], R[r]["9SMI-only waters"]
        o.append(f"| {r} | {t['n']:,} | {t['comparable']:,} | {t['on']:,} ({on_share(t):.1f}%) | {mean_rng(like_draws(J, r))}% | {rng(draws(J, None, r, 'regions'))}% | "
                 f"{R[r]['confirmed, no evidence before']:,} | {q['n']:,} | {n_pct(q['found'], q['n'])} | {R[r]['deposited waters']['n']:,} |")
    emp_l = J["like"]["places_left_empty"]
    o += ["", f"Confirmed: per cent of the comparable. Points with the new waters' surroundings: mean of {nl} draws with the lowest and highest (places a draw could not fill: {rng(emp_l, '{:,}')} of {S['new']:,}); "
          f"matched points: the {nd} draws. The list's share as a multiple of each floor's mean:", "",
          "| | points with the new waters' surroundings | those of them away from the list's waters | matched points |", "|---|---|---|---|"]
    for r in REGIONS:
        o.append(f"| {r} | {per_floor(J, r, 'like'):.1f} | {per_floor(J, r, 'away'):.1f} | {per_floor(J, r):.1f} |")
    own = lambda r_: f"{on_share(R[r_]['new waters']):.1f}% ({side(on_share(R[r_]['new waters']), like_draws(J, r_, 'near_on'))})"  # noqa: E731
    o += ["", f"{mean_rng(like_draws(J, ALL, 'near'))}% of the points with the new waters' surroundings lie within {MATCH_R:g} A of a water of the list "
          f"(any of its waters, new or not; {mean_rng(like_draws(J, ALL, 'tie'))}% of the points at exactly {MATCH_R:g} A, which counts). Those points are confirmed at {mean_rng(like_draws(J, ALL, 'near_on'))}% "
          f"(core {mean_rng(like_draws(J, ARM, 'near_on'))}%, rest {mean_rng(like_draws(J, REST, 'near_on'))}%); the list's own new waters at {own(ARM)} in the core and {own(REST)} in the rest. "
          f"Away from the list's waters such points are confirmed at {mean_rng(like_draws(J, ALL, 'away'))}%. The first column asks whether the list does better than its surroundings alone; "
          "the second, whether it does better than the like points the list did not choose; matched points only share the distance to the nearest atom. "
          "The surroundings are matched for a whole draw: the part of a draw away from the list's waters need not have the new waters' surroundings. "
          "The positions of the random points are not stored; `where.py run` makes them again from the seeds.", "",
          "## Table 2. By subunit", "",
          f"| subunit | chain | C-alpha atoms moved | deposited waters | new waters | comparable | confirmed | no evidence before | {J['ref']}-only waters | found by the list |", "|---|---|---|---|---|---|---|---|---|---|"]
    core, top, rest = shown_subunits(J)
    for s in core + top:
        o.append(f"| {s['subunit']} | {s['chain']} | {pct(s['ca_moved'], s['ca']):.0f}% | {s['deposited']:,} | {s['n']:,} | {s['comparable']:,} | {n_pct(s['on'], s['comparable'])} | {s['on_no_evidence']:,} | "
                 f"{s['only']:,} | {n_pct(s['only_found'], s['only'])} |")
    o += [f"| the other {len(rest)} subunits | | {pct(sum(s['ca_moved'] for s in rest), sum(s['ca'] for s in rest)):.0f}% | {sum(s['deposited'] for s in rest):,} | {sum(s['n'] for s in rest):,} | "
          f"{sum(s['comparable'] for s in rest):,} | {n_pct(sum(s['on'] for s in rest), sum(s['comparable'] for s in rest))} | {sum(s['on_no_evidence'] for s in rest):,} | {sum(s['only'] for s in rest):,} | "
          f"{n_pct(sum(s['only_found'] for s in rest), sum(s['only'] for s in rest))} |", "",
          f"The seven ND subunits first, then the other subunits with the most confirmed waters ({len(top)}: eight and those tied with the eighth). C-alpha atoms moved: {MV['whole_pct']:.1f}% in the whole complex. "
          "Short names other than ND are made from the header's molecule names by rule "
          "(iron-sulfur protein 2 -> NDUFS2, 1 alpha subcomplex subunit 9 -> NDUFA9); the header's names are in the CSV files.", "",
          "## Table 3. What a water would link, tested alone", ""]
    for r in (ALL, ARM):
        o += [f"**{r}**", "", "| | n | apart | one group | joins 2+ groups | joins titratable residues | carbon within 3 A | no polar atom within 3.5 A | no deposited water within 3.5 A |",
              "|---|---|---|---|---|---|---|---|---|"]
        for row in ("confirmed new waters", "confirmed, no evidence before", "new waters beside a 9SMI water", "new waters with no 9SMI water",
                    "9SMI-only waters found by the list", "9SMI-only waters not found", "deposited internal waters, each left out"):
            t = N[row][r]
            o.append(f"| {row} | {t['n']:,} | " + " | ".join(f"{pct(t[k], t['n']):.1f}%" for k in NET[1:] + SURR) + " |")
        for label, name in ((f"points with the surroundings of the confirmed new waters ({ns} draws)", SAME), (f"the same, nearby deposited waters not matched ({ns} draws)", NOWAT)):
            o.append(f"| {label} | {rng([N[f'{name} {j + 1}'][r]['n'] for j in range(ns)], '{:,}')} | "
                     + " | ".join(mean_rng([rate(J, f"{name} {j + 1}", k, r) for j in range(ns)]) + "%" for k in NET[1:] + SURR) + " |")
        o.append(f"| matched points ({nd} draws) | {rng([N[f'matched points {j + 1}'][r]['n'] for j in range(nd)], '{:,}')} | "
                 + " | ".join(rng(draws(J, k, r)) + "%" for k in NET[1:] + SURR) + " |")
        o.append("")
    nw, emp, ov = J["near_wall_pct"], J["same_surroundings"]["places_left_empty"], J["same_surroundings"]["overlap"]
    ovp = lambda k, b="n": mean_rng([pct(x[k], x[b]) for x in ov])  # noqa: E731
    o += [f"The {J['ref']}-only waters are tested at {J['ref']}'s positions carried into {J['target']}; the new waters at the list's grid points. "
          "The last three columns describe the place, not the test: they show how far the rows differ in their surroundings. "
          f"Matched points share the list's distance to the nearest atom and nothing else (less than {J['settings']['near_wall']} A from the nearest atom: "
          f"{nw['new waters']:.1f}% of the new waters, {rng([nw[f'matched points {j + 1}'] for j in range(nd)])}% of the matched points). "
          f"Same-surroundings points: mean of {ns} draws with the lowest and highest draw; places a draw could not fill {MIN_SEP} A apart: {rng(emp, '{:,}')} of {S['on']:,}.", "",
          f"The same-surroundings points are not points without a water: {ovp('within 1 A of a water of the list')}% of them lie within {MATCH_R:g} A of a water of the list "
          f"({ovp('exactly 1 A from a water of the list')}% at exactly {MATCH_R:g} A; {ovp('within 1 A of a confirmed new water')}% within {MATCH_R:g} A of a confirmed new water), and {ovp('on', 'comparable')}% of the comparable ones have a {J['ref']} water within {MATCH_R:g} A. "
          "The row asks whether the confirmed waters differ from free points of the same kind of place, many of them water sites as well.", "",
          f"**The same waters from both sides.** {npair:,} of the {S['on']:,} confirmed new waters find a {J['ref']}-only water, so the rows *confirmed new waters* and *{J['ref']}-only waters found by the list* "
          f"are mostly the same waters at two positions within {MATCH_R:g} A of each other. For these {npair:,} pairs:", "",
          f"| at {J['ref']}'s position the water has | pairs |", "|---|---|"]
    o += [f"| {k} | {at[k]:,} |" for k in AT_REF[:3]]
    o += [f"| joins titratable residues at both positions / at the list's position only / at {J['ref']}'s position only | {at[AT_REF[3]]:,} / {at[AT_REF[4]]:,} / {at[AT_REF[5]]:,} |", "",
          f"| the water of the list that finds a found {J['ref']}-only water is a | waters |", "|---|---|", *[f"| {k} | {v:,} |" for k, v in Q_["finders"].items()],
          f"| all | {Q_['found 9SMI-only waters']:,} |", "", f"Not a new water: a water of the list within {MIN_SEP} A of a deposited water. " + disagree_text(J), "",
          "## Table 4. Sets of waters added together", "",
          "| waters added to the network | n | groups fewer | groups that hold a titratable residue fewer | of the membrane-arm core fewer |", "|---|---|---|---|---|"]
    mm = [M[f"matched points {j + 1}, same number"] for j in range(nd)]
    for k, v in M.items():
        if k.startswith(("matched points", SAME)):
            continue
        o.append(f"| {k} | {v[0]:,} | {v[1]:,} | {v[2]:,} | {v[3]:,} |")
        if k == "confirmed new waters":
            for label, name in ((f"points with their surroundings, same number ({ns} draws)", SAME), (f"the same, nearby deposited waters not matched ({ns} draws)", NOWAT)):
                mg = [M[f"{name} {j + 1}, same number"] for j in range(ns)]
                o.append(f"| {label} | {rng([v_[0] for v_ in mg], '{:,}')} | " + " | ".join(mean_rng([v_[c] for v_ in mg], "{:.0f}") for c in (1, 2, 3)) + " |")
            o.append(f"| matched points, same number ({nd} draws) | " + " | ".join(rng([v_[c] for v_ in mm], "{:,}") for c in range(4)) + " |")
    o += ["", f"Before any water is added the network has {G['groups']:,} groups; {G['groups that hold a titratable residue']:,} hold a titratable residue, "
          f"{G['groups that hold a titratable residue of the membrane-arm core']:,} one of the membrane-arm core. A set that removes a group has linked it to another. "
          f"The rows of the found {J['ref']}-only waters and of the list's waters that find them are mostly the confirmed new waters again (see above).", "",
          "## Confirmed new waters of the membrane-arm core that would join titratable residues", ""]
    lk, lr = linking(A_rows), linking_ref(B_rows)
    yn = lambda v: {"1": "yes", "0": "no", "": "-"}[str(v)]  # noqa: E731
    o += [f"{len(lk):,} waters; " + (f"the {TOP} with the best score:" if len(lk) > TOP else "all of them:"), "",
          f"| rank | tier | subunit | evidence before | linked to | nearest {J['ref']} water | subunit at {J['ref']}'s position | joins titratable residues there |", "|---|---|---|---|---|---|---|---|"]
    for x in lk[:TOP]:
        o.append(f"| {x['rank']} | {x['tier']} | {x['subunit']} | {'none' if x['evidence_before'] == NEITHER else 'yes'} | {links_of(x['links'], names)} | {x['dist_9SMI_water']} A | "
                 f"{x['subunit_at_9SMI'] or '-'} | {yn(x['joins_titratable_at_9SMI'])} |")
    both = sum(str(x["joins_titratable_at_9SMI"]) == "1" and str(x["arm_core_at_9SMI"]) == "1" for x in lk)
    o += ["", "Residues as subunit:name+number of the deposited model (chain letters are in the CSV file); `water` = a deposited water of it. A water joins titratable residues when two of the groups it links "
          "hold one: a group can be reached through a deposited water. The subunit of a water is that of its nearest protein atom: the residues it links can belong to another subunit. "
          f"The last two columns give the same water at {J['ref']}'s position (`-`: it finds no {J['ref']}-only water): {both:,} of the {len(lk):,} are in the membrane-arm core and join titratable residues "
          "at both positions. All waters with their links are in `new_waters_7R44.csv`.", "",
          f"## {J['ref']}-only waters of the membrane-arm core that would join titratable residues", "",
          f"{len(lr):,} waters, at {J['ref']}'s positions; {sum(int(x['found_by_list']) for x in lr):,} of them found by the list:", "",
          f"| {J['ref']} water | subunit | found by the list | rank, tier | linked to |", "|---|---|---|---|---|"]
    for x in lr[:TOP]:
        o.append(f"| {x['water_9SMI'].rsplit(':', 1)[0]} | {x['subunit']} | {'yes' if int(x['found_by_list']) else 'no'} | "
                 f"{(str(x['list_rank']) + ', ' + x['list_tier']) if int(x['found_by_list']) else ''} | {links_of(x['links'], names)} |")
    o += ["", f"Links counted from {J['ref']}'s position: a found water can link other groups here than the list's grid point does in the table above.", "",
          "## Written down before the run", "",
          "| | expectation | values | chance if there were no effect | as written | read against the like-for-like floor (added after the review) |", "|---|---|---|---|---|---|"]
    fm = {"E1": lambda v: f"{v[0]:.1f}% core, {v[1]:.1f}% rest", "E2": lambda v: f"{v[0]:.1f}% against {v[1]:.1f}%", "E3": lambda v: f"{v[0]:.1f}% against {rng(v[1:])}%",
          "E4": lambda v: f"{v[0]:.1f}% found, {v[1]:.1f}% not found", "E5": lambda v: f"{v[0]:,} against {rng(v[1:], '{:,}')}"}
    for k, e in E.items():
        o.append(f"| {k} | {e['says']} | {fm[k](e['values'])} | {e['chance']} | {e['verdict']} | {strict_cell(J, k)} |")
    held = [k for k, e in E.items() if e["verdict"] == "holds"]
    o += ["", f"{len(held)} of {len(E)} hold as written ({', '.join(held) if held else 'none'}). The brief with these lines was committed before the script existed.", "",
          stricter_text(J), "",
          *tier_lines(J),
          "## How to read it", "",
          f"- **Confirmed means seen in {J['ref']}, not proven.** {J['ref']} models waters where its map is good. A region where few new waters are confirmed can be a region where {J['ref']} shows few waters "
          "(Table 2 gives the deposited and the 9SMI-only waters beside the new ones).",
          f"- **Two states, one laboratory.** {J['target']}: {J['titles'][J['target']]}. {J['ref']}: {J['titles'][J['ref']]}. Where the two models differ, a water of one may have no place in the other. "
          "Table 2 gives the C-alpha atoms moved by subunit; the short answer gives the share confirmed in the ND subunits on either side of the whole complex's share.",
          "- **A water that joins groups is a place where a water could link them.** It does not show that protons move there, and the page does not say which residues form a proton path: "
          "it lists the residues each water links, read from the model.",
          f"- **Labels move with the position.** The list's waters sit on a 0.5 A grid, up to {MATCH_R:g} A from the {J['ref']} water that confirms them, and a link is counted within "
          f"{J['settings']['link']} A of the grid point. Subunit, region and network class of one water differ between the two positions for the numbers of pairs given under Table 3: "
          "read a single water's row as approximate, and look at it in the viewer before naming its residues.",
          f"- **Exactly {MATCH_R:g} A.** The random points and the list's waters lie on the same 0.5 A grid, so a random point is often exactly {MATCH_R:g} A from a water of the list. "
          f"That counts as within {MATCH_R:g} A (with a margin of 0.001 A, so that the count is the same from the printed positions).",
          "- **The rows of Table 3 differ in their surroundings**, and the class of a point follows its surroundings (the wire page measured this). A difference between two rows is a description, "
          "not an effect of being confirmed; only the same-surroundings rows are a like-for-like comparison, and only for the confirmed new waters.", "",
          "## Changed after the first run", "",
          f"- Added before the independent review: the same-surroundings points of the network test (Tables 3 and 4, {ns} draws). The first run held the network classes against matched points only. "
          f"Also the list of {J['ref']}-only waters that would join titratable residues, deposited waters among a water's links, and the list's share as a multiple of its matched points'.",
          f"- Added after the independent review, which recounted the page and found no wrong number but too little said: the points with the new waters' surroundings as a second floor of the share confirmed "
          f"(Table 1, {nl} draws) and how far each random set shares sites with the list; the same-surroundings row without the nearby waters (Tables 3 and 4); that the confirmed new waters and the found "
          f"{J['ref']}-only waters are mostly the same waters, with the labels at {J['ref']}'s position; the two states and the C-alpha atoms moved (Table 2); the last column of the expectations table.",
          "- Reworded after the review: the short answer said the confirmed waters link the network *no more than* same-surroundings points; they are apart more often. *Real places for a water* is now "
          f"*seen in {J['ref']}*. *Most in* three subunits is now their share. The check no longer claims to recount every number: see below.",
          "- Changed in the files: the list's score is printed with four decimals, as in the published list (six in the first run; one occupancy of the viewer file moved by 0.01). "
          "The membrane-arm tables print subunit names in place of chain letters. Table 2 shows every subunit tied with the eighth.",
          "- Added after a second independent review, which again found no wrong number: the share confirmed of the random points that lie in the list's own sites and the share at exactly "
          f"{MATCH_R:g} A (under Table 1), the shares of the single ND subunits behind the two-states sentence and that this split was made after the results, the residue names of the nearest "
          "non-protein atoms, the words *the list*, *tier*, *cavity point* and *floor*. Taken back: that points near the list's waters *are confirmed because they sit in the list's own sites* "
          "(most of them are not confirmed). The check now counts the short answer's sentences and Table 1 again from the stored counts, carries every tested point with a fit of its own, "
          "and counts the surroundings columns for every row.",
          "- Changed in the viewer script: its comment lines no longer hold a semicolon. PyMOL runs what follows a semicolon even in a comment line, so the first script showed the "
          "surroundings of its example water as sticks without saying so.",
          "- Added on 2026-12-23 after a third independent review, which found no wrong number but counts given without their base, and five changes of this script's code that the check let pass: "
          "the bases in the *Where* line of the short answer; the waters with no evidence against how many such waters each region holds, with the whole complex beside the "
          f"{J['ref']} page's floors; the random points in the list's own sites in the *Share confirmed* line; the table of E1 by tier and region; the sentence on the found {J['ref']}-only waters "
          "for which the two directions of the carry disagree; the words *a water of the list*, *room-matched*, *like points*, *deposited internal water* and *left out*. "
          "The check now builds these sentences, the largest-counts clause of the *Where* line and the closing sentence on E3 and E5 again, counts the new numbers from the rows of the two CSV files, "
          "holds every row's kind of evidence against the published list's own columns, and tests the legend lines of the viewer script and every naming rule. "
          "Every count stored by the earlier runs is unchanged, and so are the two CSV files and the viewer files.",
          "- No count of the first run changed.", "",
          "## What the check covers", "", *check_covers(), "",
          "## Files", "",
          f"- `new_waters_7R44.csv`: the {S['new']:,} new waters with rank, tier, scores, position, state in {J['ref']} (`in_9SMI`), evidence before, subunit, nearest residues, links and network class; "
          f"for a water that finds a {J['ref']}-only water, that water's label and its subunit, region and class at {J['ref']}'s position (`..._at_9SMI`).",
          f"- `waters_9SMI_only.csv`: the {S['only']:,} {J['ref']}-only waters with their {J['ref']} label, both positions, found or not, subunit, links and network class.",
          "- Positions are printed with three decimals; a link at the 3.5 A limit can fall on the other side when it is counted again from the printed position.",
          *([f"- The tier is that of the unrounded score. For {len(J['tier_by_printed_score']):,} of the new waters (rank {', '.join(f'{k_:,}' for k_ in J['tier_by_printed_score'])}) "
             "the printed four-decimal score lies on the other side of a cut-off."] if J["tier_by_printed_score"] else []),
          f"- `7R44_where.pdb`, `7R44_where.pml`: for PyMOL, in {J['target']}'s frame (`pymol 7R44_where.pml`; the script fetches the deposited model, which needs a network connection, or loads your own copy). "
          + " ".join(f"Chain {c} ({COLOR[c]}): {t}." for c, t in CHAIN.items())
          + f" Chain 3 shows mostly the waters of chains 1 and 2 again, at {J['ref']}'s position: hide it to see each water once.",
          ""]
    return "\n".join(o)


def csv_text(cols, rows):
    f = io.StringIO()
    w = csv.DictWriter(f, fieldnames=list(cols), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return f.getvalue()


def viewer_rows(A_rows, B_rows):
    """(chain, residue number, x, y, z, occupancy, B) of the viewer file: confirmed new waters at the list's position, 9SMI-only waters at 9SMI's"""
    v = [(r["viewer_chain"], int(r["viewer_resnum"]), float(r["x"]), float(r["y"]), float(r["z"]), float(r["order_score"]), float(r["dist_9SMI_water"])) for r in A_rows if r["viewer_chain"]]
    v += [(r["viewer_chain"], int(r["viewer_resnum"]), float(r["x"]), float(r["y"]), float(r["z"]), 1.0, float(r["dist_list_water"])) for r in B_rows]
    return sorted(v)


def pdb_text(J, A_rows, B_rows):
    o = [f"REMARK 999 Where the waters of the 9SMI test sit in {J['target']} (water_ab/scripts/where.py).",
         f"REMARK 999 Same coordinate frame as the deposited model {J['target']}."]
    o += [f"REMARK 999 Chain {c}: {t}." for c, t in CHAIN.items()]
    o += ["REMARK 999 Chains 1, 2: residue number = rank in the list, occupancy = the list's score, B = distance to the 9SMI water (A).",
          "REMARK 999 Chains 3, 4: residue number = viewer_resnum of waters_9SMI_only.csv, B = distance to the nearest water of the list (A, capped at 99.99)."]
    for n, (c, num, x, y, z, occ, b) in enumerate(viewer_rows(A_rows, B_rows)):
        o.append(f"HETATM{n + 1:5d}  O   HOH {c}{num:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{min(b, 99.99):6.2f}           O")
    return "\n".join(o + ["END", ""])


def pml_text(J):
    t, core, k = J["target"], "+".join(J["nd_chains"].values()), J["example_rank"]
    o = [f"# PyMOL: where the waters of the 9SMI test sit in {t}, next to the deposited model. Run in this folder: pymol {t}_where.pml",
         "# the next line needs a network connection. Without one, comment it out and use the load line below it",
         f"fetch {t}, deposited, async=0", f"# or: load /your/path/{t}.pdb, deposited", f"load {t}_where.pdb, {OBJ}", f"hide everything, {OBJ}", f"show spheres, {OBJ}",
         f"set sphere_scale, 0.35, {OBJ}"]
    o += [f"color {COLOR[c]}, {OBJ} and chain {c}" for c in CHAIN]
    o += [f"# {c} ({COLOR[c]}) = {txt}" for c, txt in CHAIN.items()]
    o += [f"# chain 3 shows mostly the waters of chains 1 and 2 again, at {J['ref']}'s position. To see each water once:  hide spheres, {OBJ} and chain 3",
          f"# always select with '{OBJ} and ...'. The list's score is the occupancy of chains 1 and 2:  select strong, {OBJ} and chain 1+2 and q > 0.35",
          f"select arm_core, deposited and chain {core}", "deselect",
          f"# one water, e.g. rank {k}:  zoom {OBJ} and chain 1+2 and resi {k}, 12",
          f"# and what surrounds it:  show sticks, byres (deposited within 5 of ({OBJ} and chain 1+2 and resi {k}))",
          f"zoom {OBJ}", ""]
    return "\n".join(o)


def files(J, A_rows, B_rows):
    return {"where.json": json.dumps(J, indent=1) + "\n", "where.md": render(J, A_rows, B_rows), "new_waters_7R44.csv": csv_text(NEW_COLS, A_rows),
            "waters_9SMI_only.csv": csv_text(REF_COLS, B_rows), "7R44_where.pdb": pdb_text(J, A_rows, B_rows), "7R44_where.pml": pml_text(J)}


def cmd_run(a):
    D = load(a)
    J, A_rows, B_rows = describe(a, D, sets(a, D))
    F = files(J, A_rows, B_rows)   # every text is made before a file is opened
    os.makedirs(a.out, exist_ok=True)
    for name, text in F.items():
        open(os.path.join(a.out, name), "w").write(text)
    print(F["where.md"])


# ----------------------------------------------------------------------------- self-check
# The check reads the structure files again with its own parser and builds the network again with plain distances and a
# union-find: nothing of wires.py or common.py is used for the numbers it compares with. Random sets are drawn again with
# wires.py's draw and the page's seeds, then tested and counted with the check's own code.
TITR2 = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2"), "HIS": ("ND1", "NE2"), "LYS": ("NZ",), "ARG": ("NE", "NH1", "NH2"), "TYR": ("OH",)}
ND_7R44 = {"H": "ND1", "N": "ND2", "A": "ND3", "M": "ND4", "K": "ND4L", "L": "ND5", "J": "ND6"}  # typed from the COMPND records of 7R44
R_LINK2, R_POLAR2, R_CARBON2, NPOL_CAP2, NWAT_CAP2 = 3.5, 3.5, 3.0, 5, 2
FIT_CUT2 = 2.0
GRID2 = 1.0 + 1e-3  # a point exactly 1 A from a water of the list (both on the 0.5 A grid) counts as within 1 A, from the printed positions too
CA_TOL = 2  # C-alpha atoms per chain by which the moved atoms may differ: the script pairs residues by sequence, the check by number (measured: at most 1, in 6 of 45 chains)
# the script's local fit against the check's rigid fit of the nearest chain, a coarse test that the carried points are the points:
# of the points called confirmed at least 95% within 1.5 A of a 9SMI water by the coarse fit (measured over the 17 sets tested: 98.4 to 100%; the 9SMI-only waters 99.4%);
# of those called none at most 2% within 1 A (measured: none)
SANE_R, SANE_ON, SANE_NONE = 1.5, 0.95, 0.02
LOCAL_R2, LOCAL_MIN2, CLASH2 = 12.0, 4, 2.0  # the check's own carry: C-alpha pairs within 12 A of the point, at least 4; room = 2.0 A from every non-water atom


def raw_atoms(path):
    """first model, first altloc, no hydrogens: the file read again without common.py"""
    seen, rec, name, res, chain, resid, xyz, el = set(), [], [], [], [], [], [], []
    for ln in open(path):
        if ln.startswith("ENDMDL"):
            break
        if not ln.startswith(("ATOM  ", "HETATM")):
            continue
        e = ln[76:78].strip().upper() or ln[12:14].strip().lstrip("0123456789")[:1].upper()
        if e in ("H", "D"):
            continue
        key = (ln[21], ln[22:27], ln[17:20], ln[12:16])
        if key in seen:
            continue
        seen.add(key)
        rec.append(ln[:6].strip()), name.append(ln[12:16].strip()), res.append(ln[17:20].strip()), chain.append(ln[21]), resid.append(ln[22:27].strip())
        xyz.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))), el.append(e)
    R = {"rec": np.array(rec), "name": np.array(name), "res": np.array(res), "chain": np.array(chain), "resid": np.array(resid), "xyz": np.array(xyz, float), "el": np.array(el)}
    R["water"] = np.isin(R["res"], ["HOH", "WAT", "DOD", "H2O"])
    R["water_O"] = R["water"] & (R["name"] == "O")
    return R


def header2(path):
    """chain -> molecule name and chain -> ND name of the PDB header, read again without wires.py"""
    text = " ".join(ln[10:80].strip() for ln in open(path) if ln.startswith("COMPND"))
    mol, name = {}, None
    for f in text.split(";"):
        f = f.strip()
        if f.startswith("MOLECULE:"):
            name = " ".join(f[9:].split())
        elif f.startswith("CHAIN:"):
            for c in f[6:].split(","):
                mol[c.strip()] = name
    return mol, {c: "ND" + m.split()[-1] for c, m in mol.items() if m.upper().startswith("NADH-UBIQUINONE OXIDOREDUCTASE CHAIN ")}


def title2(path):
    """the title as the gemmi library reads it"""
    import gemmi
    return " ".join(gemmi.read_structure(path).info["_struct.title"].split())


def near2(X, Y, r, chunk=128):
    """index pairs (i of X, j of Y) within r, by plain distances"""
    out = [np.zeros((0, 2), int)]
    for i in range(0, len(X), chunk):
        d = np.sqrt(((X[i:i + chunk, None, :] - Y[None]) ** 2).sum(2))
        a_, b_ = np.nonzero(d <= r)
        out.append(np.stack([a_ + i, b_], 1))
    return np.concatenate(out)


def find(p, x):
    while p[x] != x:
        p[x] = p[p[x]]
        x = p[x]
    return x


class Net2:
    """the network again: titratable residues (nodes 0 .. nR-1) and deposited waters, linked within r"""

    def __init__(self, R, r, arm_chains):
        t = np.flatnonzero((R["rec"] == "ATOM") & np.array([n in TITR2.get(rs, ()) for n, rs in zip(R["name"], R["res"])], bool))
        key = [(R["chain"][i], R["resid"][i]) for i in t]
        ids = {k: n for n, k in enumerate(dict.fromkeys(key))}
        resname = {}
        for i, k in zip(t, key):
            resname.setdefault(k, R["res"][i])
        self.ax, self.an, self.nR, self.r = R["xyz"][t], np.array([ids[k] for k in key], int), len(ids), r
        self.arm = np.array([k[0] in arm_chains for k in ids], bool)
        self.rlabel = [f"{k[0].strip() or '_'}:{resname[k]}{k[1]}" for k in ids]
        wo = np.flatnonzero(R["water_O"])
        self.wlabel = [f"{R['chain'][i].strip() or '_'}:{R['res'][i]}{R['resid'][i]}:{R['name'][i]}" for i in wo]
        self.wx = R["xyz"][wo]
        self.E = [(int(self.an[i]), int(self.an[j])) for i, j in near2(self.ax, self.ax, r) if self.an[i] != self.an[j]]
        self.E += [(self.nR + int(i), self.nR + int(j)) for i, j in near2(self.wx, self.wx, r) if i != j]
        self.E += [(self.nR + int(i), int(self.an[j])) for i, j in near2(self.wx, self.ax, r)]
        self.p = self.union()

    @staticmethod
    def join(p, x, y):
        x, y = find(p, int(x)), find(p, int(y))
        if x != y:
            p[x] = y

    def union(self, without=None):
        p = list(range(self.nR + len(self.wx)))
        for x, y in self.E:
            if x != without and y != without:
                self.join(p, x, y)
        return p

    def sizes(self):
        """groups, groups that hold a titratable residue, groups that hold one of the membrane-arm core, residues, waters"""
        p = list(self.p)
        return [len({find(p, n) for n in range(len(p))}), len({find(p, n) for n in range(self.nR)}), len({find(p, int(n)) for n in np.flatnonzero(self.arm)}), self.nR, len(self.wx)]

    def links(self, q):
        """per point: {node: distance of its closest atom} for the residues and deposited waters within r"""
        out = [dict() for _ in q]
        for i, j in near2(q, self.ax, self.r):
            d, n = float(np.sqrt(((q[i] - self.ax[j]) ** 2).sum())), int(self.an[j])
            out[i][n] = min(d, out[i].get(n, 9e9))
        for i, j in near2(q, self.wx, self.r):
            out[i][self.nR + int(j)] = float(np.sqrt(((q[i] - self.wx[j]) ** 2).sum()))
        return out

    def label(self, n):
        return self.rlabel[n] if n < self.nR else self.wlabel[n - self.nR]

    def klass(self, q, p=None, skip=None):
        """per point: links, groups among the linked nodes, groups among them that hold a titratable residue"""
        p = list(self.p if p is None else p)
        has = {find(p, n) for n in range(self.nR)}
        out = []
        for nd_ in self.links(np.atleast_2d(q)):
            nd_ = set(nd_) - {skip}
            g = {find(p, n) for n in nd_}
            out.append((len(nd_), len(g), len(g & has)))
        return np.array(out, int).reshape(-1, 3)

    def left_out(self, w):
        """deposited water w taken out of the network and tested at its own position"""
        return self.klass(self.wx[w:w + 1], self.union(without=self.nR + w), skip=self.nR + w)[0]

    def merged(self, pts):
        """a set of points added together: groups fewer among the nodes; among the residues; among the residues of the membrane-arm core"""
        n0, p = len(self.p), list(self.p) + list(range(len(self.p), len(self.p) + len(pts)))
        count = lambda pp: [len({find(pp, n) for n in range(n0)}), len({find(pp, n) for n in range(self.nR)}), len({find(pp, n) for n in np.flatnonzero(self.arm)})]  # noqa: E731
        before = count(list(self.p))
        for c, nd_ in enumerate(self.links(pts)):
            for n in nd_:
                self.join(p, n0 + c, n)
        for i, j in near2(pts, pts, self.r):
            if i != j:
                self.join(p, n0 + i, n0 + j)
        return [b_ - a_ for b_, a_ in zip(before, count(p))]


def surr2(R, q, chunk=32):
    """per point, by plain distances: [a carbon within 3 A, no N or O atom within 3.5 A, no deposited water within 3.5 A, (N and O atoms within 3.5 A, carbon, N or O within 3 A, deposited waters)]"""
    nw = ~R["water"]
    pol, car, wat = R["xyz"][nw & np.isin(R["el"], ["N", "O"])], R["xyz"][nw & (R["el"] == "C")], R["xyz"][R["water_O"]]
    out = []
    for i in range(0, len(q), chunk):
        x = q[i:i + chunk]
        dp, dc, dw = (np.sqrt(((x[:, None, :] - Y[None]) ** 2).sum(2)) for Y in (pol, car, wat))
        npol, carbon, close, nwat = np.minimum((dp <= R_POLAR2).sum(1), NPOL_CAP2), dc.min(1) <= R_CARBON2, dp.min(1) <= R_CARBON2, np.minimum((dw <= R_POLAR2).sum(1), NWAT_CAP2)
        out += [(int(c), int(n == 0), int(w == 0), (int(n), int(c), int(cl), int(w))) for n, c, cl, w in zip(npol, carbon, close, nwat)]
    return out


def surr_fast(X_, q):
    """surr2 with search trees over the second parser's atoms, for the many random points (the check compares the two on the first draw of each kind)"""
    t = X_["trees"]
    npol = np.minimum(t["pol"].query_ball_point(q, R_POLAR2, return_length=True), NPOL_CAP2)
    nwat = np.minimum(t["wat"].query_ball_point(q, R_POLAR2, return_length=True), NWAT_CAP2)
    carbon, close = t["car"].query(q)[0] <= R_CARBON2, t["pol"].query(q)[0] <= R_CARBON2
    return [(int(c), int(n == 0), int(w == 0), (int(n), int(c), int(cl), int(w))) for n, c, cl, w in zip(npol, carbon, close, nwat)]


def arm2(X_, q):
    """per point: is the chain of the nearest protein atom (second parser) one of the seven ND chains"""
    return np.array([c in ND_7R44 for c in X_["pc"][X_["trees"]["prot"].query(q)[1]]], bool)


def regions2(arm):
    return ((ALL, np.ones(len(arm), bool)), (ARM, arm), (REST, ~arm))


def states2(st, m):
    return {"n": int(m.sum()), "comparable": int((m & (st != 3)).sum()), "on": int((m & (st == 0)).sum()), "beside": int((m & (st == 1)).sum()), "none": int((m & (st == 2)).sum())}


def rows2(X_, q):
    """by region: the network classes and the surroundings of a set of points, by the second implementation"""
    K, F = X_["net2"].klass(q), np.array([s_[:3] for s_ in surr_fast(X_, q)], int).reshape(-1, 3)
    return {r: {**dict(zip(NET, [int(m.sum()), int((K[m, 1] == 0).sum()), int((K[m, 1] == 1).sum()), int((K[m, 1] >= 2).sum()), int((K[m, 2] >= 2).sum())])),
                **dict(zip(SURR, (int(v) for v in F[m].sum(0))))} for r, m in regions2(arm2(X_, q))}


def kabsch2(P, Q):
    """rotation and shift that put P on Q by least squares (the check's own)"""
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    R = Vt.T @ np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))]) @ U.T
    return R, qc - R @ pc


def chain_fits(Ra, Rb, cut=FIT_CUT2, rounds=3):
    """per chain of a: its C-alpha atoms, those with no partner in b (same chain letter and residue number), those further than cut from the
    partner after the chain's own rigid fit (pairs beyond cut dropped and the fit repeated), and the fit"""
    def ca(R_):
        k = (R_["name"] == "CA") & (R_["el"] == "C") & ~R_["water"]
        return R_["chain"][k], R_["resid"][k], R_["xyz"][k]
    ca_c, ca_i, ca_x = ca(Ra)
    b = {(c, i): x for c, i, x in zip(*ca(Rb))}
    out = {}
    for ch in dict.fromkeys(ca_c.tolist()):
        m = ca_c == ch
        pair = [(x, b[(ch, i)]) for i, x in zip(ca_i[m], ca_x[m]) if (ch, i) in b]
        n, fit, far = int(m.sum()), None, len(pair)
        if len(pair) >= 3:
            P, Q = np.array([p for p, _ in pair]), np.array([q for _, q in pair])
            keep = np.ones(len(P), bool)
            for _ in range(rounds):
                R_, t = kabsch2(P[keep], Q[keep])
                new = np.linalg.norm(P @ R_.T + t - Q, axis=1) <= cut
                done = bool((new == keep).all()) or new.sum() < 3
                keep = new
                if done:
                    break
            if keep.sum() >= 3:
                fit = kabsch2(P[keep], Q[keep])
                far = int((np.linalg.norm(P @ fit[0].T + fit[1] - Q, axis=1) > cut).sum())
        out[ch] = {"ca": n, "unpaired": n - len(pair), "far": far, "fit": fit}
    return out


def carry2(X_, q, back=False):
    """points carried into the other model by the rigid fit of the nearest chain; nan where that chain has no fit. back: from 9SMI into 7R44"""
    ch = (X_["pc_ref"][X_["trees"]["prot_ref"].query(q)[1]] if back else X_["pc"][X_["trees"]["prot"].query(q)[1]])
    out = np.full((len(q), 3), np.nan)
    for c in set(ch.tolist()):
        f = X_["fits2"].get(c, {}).get("fit")
        if f is not None:
            m = ch == c
            out[m] = (q[m] - f[1]) @ f[0] if back else q[m] @ f[0].T + f[1]
    return out


def sane(X_, pts, st, what):
    """the script's states against the coarse fit: confirmed points have a 9SMI water near them, points without one do not"""
    c = carry2(X_, np.asarray(pts, float))
    ok = ~np.isnan(c[:, 0])
    d = np.full(len(pts), np.inf)
    d[ok] = X_["trees"]["wat_ref"].query(c[ok])[0]
    on, none, bad = ok & (st == 0), ok & (st == 2), []
    if on.sum() >= 20 and (d[on] <= SANE_R).mean() < SANE_ON:
        bad.append(f"{what}: only {100 * (d[on] <= SANE_R).mean():.0f}% of the points called confirmed have a 9SMI water within {SANE_R} A by the chain's rigid fit")
    if none.sum() >= 20 and (d[none] <= MATCH_R).mean() > SANE_NONE:
        bad.append(f"{what}: {100 * (d[none] <= MATCH_R).mean():.0f}% of the points called without a 9SMI water have one within {MATCH_R:g} A by the chain's rigid fit")
    return bad


def local_setup(Ra, Rb):
    """for the check's own carry from a into b: the C-alpha atoms of a that have a partner in b (same chain letter and residue number), and b's non-water atoms"""
    ka, kb = [(R_["name"] == "CA") & (R_["el"] == "C") & ~R_["water"] for R_ in (Ra, Rb)]
    b = {(c, i): x for c, i, x in zip(Rb["chain"][kb], Rb["resid"][kb], Rb["xyz"][kb])}
    has = np.array([(c, i) in b for c, i in zip(Ra["chain"][ka], Ra["resid"][ka])], bool)
    A = Ra["xyz"][ka][has]
    B = np.array([b[(c, i)] for c, i in zip(Ra["chain"][ka][has], Ra["resid"][ka][has])], float)
    return {"tree": cKDTree(A), "A": A, "B": B, "room": cKDTree(Rb["xyz"][~Rb["water"]])}


def carry3(L, q):
    """the check's own carry: each point by the rigid fit of the C-alpha pairs within LOCAL_R2 of it (pairs beyond FIT_CUT2 after the fit dropped once, then fitted again);
    nan where fewer than LOCAL_MIN2 pairs are left"""
    q = np.asarray(q, float)
    out = np.full((len(q), 3), np.nan)
    for n, idx in enumerate(L["tree"].query_ball_point(q, LOCAL_R2)):
        if len(idx) < LOCAL_MIN2:
            continue
        P, Q = L["A"][idx], L["B"][idx]
        R_, t = kabsch2(P, Q)
        keep = np.linalg.norm(P @ R_.T + t - Q, axis=1) <= FIT_CUT2
        if keep.sum() < LOCAL_MIN2:
            continue
        if not keep.all():
            R_, t = kabsch2(P[keep], Q[keep])
        out[n] = q[n] @ R_.T + t
    return out


def states3(X_, q):
    """state of each point of 7R44 by the check's own carry: 0 a 9SMI water within 1 A, 1 within 2.4 A, 2 none, 3 no fit or no room; and the distance"""
    c = carry3(X_["local"], q)
    ok = ~np.isnan(c[:, 0])
    ok[ok] = X_["local"]["room"].query(c[ok])[0] >= CLASH2
    d = np.full(len(c), np.inf)
    d[ok] = X_["trees"]["wat_ref"].query(c[ok])[0]
    return np.where(~ok, 3, np.where(d <= 1.0, 0, np.where(d <= 2.4, 1, 2))), d


# the script's states against the check's own carry. Lowest values measured over the sets tested (new waters, 3 draws of matched points, 10 of like points, the 20 same-surroundings
# draws together): same state 99.2%, confirmed by the other carry 98.0%, comparable by the other carry 99.2%. With the script's carry 0.25 A off (like points, draw 1): 94.7%, 91.3%, 98.7%;
# 0.5 A off: 88.1%, 72.4%, 96.3%. Distances of the new waters: more than 0.1 A apart for 1.1% (0.25 A off: 60%). 9SMI-only waters within 0.25 A of the check's carry back: 99.5% (0.25 A off: 48%)
AGREE_SAME, AGREE_ON, AGREE_COMP = 0.975, 0.96, 0.98
AGREE_D, AGREE_D_SHARE = 0.1, 0.05
BACK_R, BACK_SHARE = 0.25, 0.97


def agree(X_, pts, st, what, d=None):
    """what is wrong between the script's states (and, where given, its distances to the 9SMI water) and the check's own carry"""
    pts, st = np.asarray(pts, float).reshape(-1, 3), np.asarray(st)
    s3, d3 = states3(X_, pts)
    both = (st != 3) & (s3 != 3)
    if both.sum() < 100:
        return [f"{what}: only {int(both.sum())} points that both carries can compare"]
    bad = []
    v = float((st[both] == s3[both]).mean())
    bad += [f"{what}: the script's state is that of the check's own carry for only {100 * v:.1f}% of the points both can compare"] if v < AGREE_SAME else []
    for name, x, y in (("the script calls confirmed", st, s3), ("the check's own carry calls confirmed", s3, st)):
        if (x == 0).sum() >= 100:
            v = float((y[x == 0] == 0).mean())
            bad += [f"{what}: of the points {name}, the other carry confirms only {100 * v:.1f}%"] if v < AGREE_ON else []
    for name, x, y in (("the script", st, s3), ("the check's own carry", s3, st)):
        v = float((y[x != 3] != 3).mean())
        bad += [f"{what}: of the points {name} can compare, the other carry can compare only {100 * v:.1f}%"] if v < AGREE_COMP else []
    if d is not None:
        d = np.asarray(d, float)
        m = both & np.isfinite(d) & np.isfinite(d3)
        v = float((np.abs(d[m] - d3[m]) > AGREE_D).mean()) if m.any() else 1.0
        bad += [f"{what}: the distance to the 9SMI water differs by more than {AGREE_D} A between the two carries for {100 * v:.1f}% of the points"] if v > AGREE_D_SHARE else []
    return bad


# ---- the page's sentences, built again from the stored counts: the check's own arithmetic and its own table of words
SIDE_W = ("above every draw", "below every draw", "inside the draws' range")
APART_W = {SIDE_W[0]: "more often than such points in every draw", SIDE_W[1]: "less often than such points in every draw", SIDE_W[2]: "as often as such points (inside the draws' range)"}
JOINS_W = {SIDE_W[0]: "more often in every draw", SIDE_W[1]: "less often in every draw", SIDE_W[2]: "at a rate inside the draws' range"}
# added on the third review
AHEAD_W = {SIDE_W[0]: "ahead of them in every draw", SIDE_W[1]: "behind them in every draw", SIDE_W[2]: "not ahead of them (inside the draws' range)"}
END_W = {2: "Both hold against them as well.", 1: "Only one of the two holds against them.", 0: "Neither holds against them."}
MORE_W = {True: "more", False: "no more"}
TIER_TITLE2 = "**E1 by tier of the list and region** (made after the results were seen, on the third review; no random floor)"
# the kind of evidence a new water had, from the published list's own columns: (density_peak, other_structures not empty) -> the words of the table
EV_PUB = {("1", True): "a peak in the own map and a water in another structure", ("1", False): "a peak in the own map only", ("0", True): "a water in another structure only", ("0", False): "neither"}
# the viewer script's legend: words that the line of each chain must hold
LEGEND2 = {"1": ("confirmed new water", "had evidence before"), "2": ("confirmed new water", "had no evidence before"), "3": ("lacks, found by the list",), "4": ("lacks, not found by the list",)}


def w_or(names):
    return (", ".join(names[:-1]) + " or " + names[-1]) if len(names) > 1 else (names[0] if names else "no subunit")


def w_mix(n_by, rows_by):
    """the share confirmed (per cent) when class k holds n_by[k] comparable waters and is confirmed at the share of the rows rows_by[k]"""
    tot, on = sum(n_by.values()), 0.0
    for k, n in n_by.items():
        if n and not rows_by[k]:
            return float("nan")
        on += n * sum(1 for r in rows_by[k] if r["in_9SMI"] == "on") / len(rows_by[k]) if n else 0.0
    return 100.0 * on / tot if tot else float("nan")


def floors9(folder):
    """the 9SMI page's floors of the waters with no evidence, read from its missed.json: name -> [(confirmed, comparable) of each draw]; and its own count for the list"""
    m = json.load(open(os.path.join(folder, "missed.json")))
    ev = m["by_evidence"]
    fl = {k: [(ev[f"{k} {j + 1}"]["neither"]["on"], ev[f"{k} {j + 1}"]["neither"]["comparable"]) for j in range(m["settings"]["draws"])] for k in ("random points", "random order")}
    return fl, (ev["model"]["neither"]["on"], ev["model"]["neither"]["comparable"])


def w_pct(a, b):
    return 100.0 * a / b if b else float("nan")


def w_mean(v):
    return math.fsum(v) / len(v)


def w_mr(v, nd=1):
    """mean (lowest-highest)"""
    return f"{w_mean(v):.{nd}f} ({min(v):.{nd}f}-{max(v):.{nd}f})"


def w_rng(v, f="{:.1f}"):
    lo, hi = f.format(min(v)), f.format(max(v))
    return lo if lo == hi else lo + "-" + hi


def w_npct(a, b):
    return f"{a:,} ({w_pct(a, b):.1f}%)" if b else f"{a:,}"


def w_side(x, v, count=False):
    if x > max(v):
        return SIDE_W[0]
    if x < min(v):
        return SIDE_W[1]
    return SIDE_W[2] + (f", above {sum(1 for d in v if x > d)} of {len(v)}" if count else "")


def w_links(links, names):
    """a water's links without the distances, the chain letter replaced by the subunit's name"""
    out = []
    for tk in links.split("; "):
        if tk:
            ch, res = tk[:tk.rindex(" ")].split(":")[:2]
            out.append(f"water {names.get(ch, ch)}:{res[3:]}" if res.startswith("HOH") else f"{names.get(ch, ch)}:{res}")
    return ", ".join(out)


def words_of(J, titles, A_rows, B_rows, floors=None):
    """(what, text, loose, table) for every sentence and table row with a count, built again from where.json and the two tables. loose: compared without regard to case and
    spacing (the titles); table: the row must stand in the table that follows this heading"""
    R, N, M, S_, Q = J["regions"], J["network"], J["merged"], J["sets"], J["pairs"]
    nl, ns, nd, t, rf = J["like"]["draws"], J["same_surroundings"]["draws"], J["settings"]["draws"], J["target"], J["ref"]
    new = {r: R[r]["new waters"] for r in REGIONS}
    share = {r: w_pct(new[r]["on"], new[r]["comparable"]) for r in REGIONS}
    lk = {r: [R[r][f"{LIKE} {j + 1}"] for j in range(nl)] for r in REGIONS}
    like = {r: [w_pct(x["on"], x["comparable"]) for x in lk[r]] for r in REGIONS}
    away = {r: [w_pct(x["away"]["on"], x["away"]["comparable"]) for x in lk[r]] for r in REGIONS}
    inown = {r: [w_pct(x["on"] - x["away"]["on"], x["comparable"] - x["away"]["comparable"]) for x in lk[r]] for r in REGIONS}
    near, tie = [w_pct(x["near_list"], x["n"]) for x in lk[ALL]], [w_pct(x["near_tie"], x["n"]) for x in lk[ALL]]
    mt = {r: [w_pct(R[r][f"matched points {j + 1}"]["on"], R[r][f"matched points {j + 1}"]["comparable"]) for j in range(nd)] for r in REGIONS}
    mult = lambda r, v: share[r] / w_mean(v[r])  # noqa: E731
    out = []
    add = lambda what, text, loose=False, table=None: out.append((what, text, loose, table))  # noqa: E731
    # the short answer
    sub = J["subunits"]
    name = lambda s: ND_7R44[s["chain"]]  # noqa: E731
    nd_s = [s for s in sub if s["chain"] in ND_7R44]
    add("where", f"{new[ARM]['on']:,} of the {S_['on']:,} confirmed new waters ({w_pct(new[ARM]['on'], S_['on']):.0f}%) lie in the membrane-arm core (the seven ND subunits): "
        + ", ".join(f"{name(s)} {s['on']:,}" for s in sorted(nd_s, key=lambda s: -s["on"])) + f". The other {new[REST]['on']:,} lie in the rest of the complex")
    aw = {r: AHEAD_W[w_side(share[r], inown[r])] for r in (ARM, REST)}
    ahead = f"in both regions the list is {aw[ARM]}" if aw[ARM] == aw[REST] else f"in the core the list is {aw[ARM]}, in the rest {aw[REST]}"
    add("share confirmed", f"{share[ARM]:.1f}% of the comparable new waters in the membrane-arm core, {share[REST]:.1f}% in the rest. Random cavity points with the new waters' surroundings "
        f"are confirmed at {w_mr(like[ARM])}% and {w_mr(like[REST])}%: the list's share is {mult(ARM, like):.1f} times theirs in the core and {mult(REST, like):.1f} times in the rest. "
        f"{w_mr(near)}% of those random points lie within 1 A of a water of the list (any of its waters, new or not), in the same sites. Those are confirmed at {w_mr(inown[ARM])}% in the core and "
        f"{w_mr(inown[REST])}% in the rest, against the list's {share[ARM]:.1f}% and {share[REST]:.1f}%: {ahead}. The ones away from the list's waters are confirmed at {w_mr(away[ARM])}% and "
        f"{w_mr(away[REST])}% ({mult(ARM, away):.1f} and {mult(REST, away):.1f} times). Against matched points, which share only the distance to the nearest atom, the multiples are "
        f"{mult(ARM, mt):.1f} and {mult(REST, mt):.1f}.")
    add("the two titles", f'{t} is "{titles[0]}", {rf} is "{titles[1]}"', True)
    whole = w_pct(sum(s["ca_moved"] for s in sub), sum(s["ca"] for s in sub))
    more = [s for s in nd_s if s["ca"] and w_pct(s["ca_moved"], s["ca"]) > whole]
    less = [s for s in nd_s if s not in more]
    tot = lambda v, f: sum(s[f] for s in v)  # noqa: E731
    if more and less:
        add("the ND subunits on either side of the whole complex", f"In the ND subunits with a larger share of moved C-alpha atoms than the whole complex ({round(whole, 2):.1f}%), which are "
            f"{', '.join(name(s) for s in more)} ({w_pct(tot(more, 'ca_moved'), tot(more, 'ca')):.0f}% of theirs moved or missing), {w_pct(tot(more, 'on'), tot(more, 'comparable')):.1f}% of the comparable "
            f"new waters are confirmed and {w_pct(tot(more, 'n') - tot(more, 'comparable'), tot(more, 'n')):.0f}% of the new waters cannot be compared; in the other ND subunits "
            f"({', '.join(name(s) for s in less)}) {w_pct(tot(less, 'on'), tot(less, 'comparable')):.1f}% and {w_pct(tot(less, 'n') - tot(less, 'comparable'), tot(less, 'n')):.0f}%.")
        sh = lambda s: w_pct(s["on"], s["comparable"])  # noqa: E731
        lo, hi = min(sh(s) for s in less), max(sh(s) for s in less)
        below = [name(s) for s in more if sh(s) < lo]
        add("the share confirmed by single ND subunit", "By subunit: " + ", ".join(f"{name(s)} {sh(s):.1f}% ({s['on']:,} of {s['comparable']:,})" for s in more)
            + f", against {lo:.1f}-{hi:.1f}% in the other {len(less)}: {len(below)} of the {len(more)} lie below that range" + (f" ({', '.join(below)})" if below else "")
            + ". This split was made after the results were seen and has no random floor.")
    ne_a, ne_r = R[ARM]["confirmed, no evidence before"], R[REST]["confirmed, no evidence before"]
    add("no evidence before", f"{ne_a:,} of the core's {new[ARM]['on']:,} confirmed waters ({w_pct(ne_a, new[ARM]['on']):.0f}%) had neither a density peak nor a water in another structure, "
        f"against {ne_r:,} of {new[REST]['on']:,} ({w_pct(ne_r, new[REST]['on']):.0f}%) in the rest.")
    conf = N["confirmed new waters"]
    val = lambda key, r: w_pct(conf[r][key], conf[r]["n"])  # noqa: E731
    sd = lambda key, r: [w_pct(N[f"{SAME} {j + 1}"][r][key], N[f"{SAME} {j + 1}"][r]["n"]) for j in range(ns)]  # noqa: E731
    cmp_ = lambda key, r: f"{val(key, r):.1f}% against {w_mr(sd(key, r))}% ({w_side(val(key, r), sd(key, r), True)})"  # noqa: E731
    add("what they would link", f"Apart, no link to the network: {cmp_('apart', ALL)}. Joins two or more groups: {conf[ALL]['joins 2+ groups']:,} of {S_['on']:,}, {cmp_('joins 2+ groups', ALL)}. "
        f"In the membrane-arm core: apart {cmp_('apart', ARM)}; joins {conf[ARM]['joins 2+ groups']:,} of {conf[ARM]['n']:,}, {cmp_('joins 2+ groups', ARM)}. "
        f"{conf[ARM]['joins titratable residues']:,} waters of the core would join groups that each hold a titratable residue")
    m = M["confirmed new waters"]
    sm = lambda c: [M[f"{SAME} {j + 1}, same number"][c] for j in range(ns)]  # noqa: E731
    add("added together", f"the {m[0]:,} confirmed new waters leave {m[2]:,} fewer groups that hold a titratable residue ({m[3]:,} of the membrane-arm core); the same number of same-surroundings points "
        f"{w_mr(sm(2), 0)} ({w_side(m[2], sm(2), True)}) and {w_mr(sm(3), 0)} ({w_side(m[3], sm(3), True)}); of matched points "
        f"{w_rng([M[f'matched points {j + 1}, same number'][2] for j in range(nd)], '{:,}')}.")
    at, npair = Q["at 9SMI's position"], Q["confirmed new waters that find a 9SMI-only water"]
    add("the same waters from both sides", f"{npair:,} of the {S_['on']:,} confirmed new waters are also the {rf}-only waters found by the list ({S_['only_found']:,})")
    add("the labels at the other position", f"{at[AT_REF[0]]:,} of the {npair:,} have another subunit at {rf}'s position, {at[AT_REF[1]]:,} another region, {at[AT_REF[2]]:,} another network class.")
    w = lambda key, r: w_side(val(key, r), sd(key, r))  # noqa: E731
    ap, jn, apc, jnc = w("apart", ALL), w("joins 2+ groups", ALL), w("apart", ARM), w("joins 2+ groups", ARM)
    core_w = "the same holds in the membrane-arm core" if (apc, jnc) == (ap, jn) else f"in the membrane-arm core they are apart {APART_W[apc]} and join two or more groups {JOINS_W[jnc]}"
    end = "The list picks out positions that link the network." if jn == SIDE_W[0] else "The page says where these waters are; it does not show that the list picks out linking positions."
    add("the last line of the short answer", f"- **So:** the confirmed waters are places where {rf} shows a water. Tested alone against free cavity points with the same surroundings, they are apart from "
        f"{t}'s network {APART_W[ap]} and join two or more groups {JOINS_W[jn]}; {core_w}. {end}")
    # Table 1, its multiples and the note under it
    for r in REGIONS:
        q = R[r]["9SMI-only waters"]
        add(f"Table 1, {r}", f"| {r} | {new[r]['n']:,} | {new[r]['comparable']:,} | {new[r]['on']:,} ({share[r]:.1f}%) | {w_mr(like[r])}% | {w_rng(mt[r])}% | {R[r]['confirmed, no evidence before']:,} | "
            f"{q['n']:,} | {w_npct(q['found'], q['n'])} | {R[r]['deposited waters']['n']:,} |")
        add(f"Table 1, the multiples, {r}", f"| {r} | {mult(r, like):.1f} | {mult(r, away):.1f} | {mult(r, mt):.1f} |")
    own = lambda r: f"{share[r]:.1f}% ({w_side(share[r], inown[r])})"  # noqa: E731
    add("the note under Table 1", f"{w_mr(near)}% of the points with the new waters' surroundings lie within 1 A of a water of the list (any of its waters, new or not; {w_mr(tie)}% of the points at exactly 1 A, which counts). "
        f"Those points are confirmed at {w_mr(inown[ALL])}% (core {w_mr(inown[ARM])}%, rest {w_mr(inown[REST])}%); the list's own new waters at {own(ARM)} in the core and {own(REST)} in the rest. "
        f"Away from the list's waters such points are confirmed at {w_mr(away[ALL])}%.")
    # Table 2: the seven ND subunits
    for s in nd_s:
        add(f"Table 2, {name(s)}", f"| {name(s)} | {s['chain']} | {w_pct(s['ca_moved'], s['ca']):.0f}% | {s['deposited']:,} | {s['n']:,} | {s['comparable']:,} | {w_npct(s['on'], s['comparable'])} | "
            f"{s['on_no_evidence']:,} | {s['only']:,} | {w_npct(s['only_found'], s['only'])} |")
    # Table 3: every row, in the table of its region; the note on shared sites
    cols = NET[1:] + SURR
    for r in (ALL, ARM):
        for row in ("confirmed new waters", "confirmed, no evidence before", "new waters beside a 9SMI water", "new waters with no 9SMI water", "9SMI-only waters found by the list",
                    "9SMI-only waters not found", "deposited internal waters, each left out"):
            x = N[row][r]
            add(f"Table 3, {r}, {row}", f"| {row} | {x['n']:,} | " + " | ".join(f"{w_pct(x[k], x['n']):.1f}%" for k in cols) + " |", False, f"**{r}**\n\n")
        for label, nm in ((f"points with the surroundings of the confirmed new waters ({ns} draws)", SAME), (f"the same, nearby deposited waters not matched ({ns} draws)", NOWAT)):
            dr = [N[f"{nm} {j + 1}"][r] for j in range(ns)]
            add(f"Table 3, {r}, {nm}", f"| {label} | {w_rng([x['n'] for x in dr], '{:,}')} | " + " | ".join(w_mr([w_pct(x[k], x["n"]) for x in dr]) + "%" for k in cols) + " |", False, f"**{r}**\n\n")
        dr = [N[f"matched points {j + 1}"][r] for j in range(nd)]
        add(f"Table 3, {r}, matched points", f"| matched points ({nd} draws) | {w_rng([x['n'] for x in dr], '{:,}')} | " + " | ".join(w_rng([w_pct(x[k], x["n"]) for x in dr]) + "%" for k in cols) + " |", False, f"**{r}**\n\n")
    ov = J["same_surroundings"]["overlap"]
    ovp = lambda k, b="n": w_mr([w_pct(x[k], x[b]) for x in ov])  # noqa: E731
    add("the note under Table 3", f"{ovp('within 1 A of a water of the list')}% of them lie within 1 A of a water of the list ({ovp('exactly 1 A from a water of the list')}% at exactly 1 A; "
        f"{ovp('within 1 A of a confirmed new water')}% within 1 A of a confirmed new water), and {ovp('on', 'comparable')}% of the comparable ones have a {rf} water within 1 A.")
    # the last column of the expectations table
    v3, d3 = val("apart", ALL), sd("apart", ALL)
    add("E1 against the like-for-like floor", f"as a multiple of the points with the new waters' surroundings: {mult(ARM, like):.1f} core, {mult(REST, like):.1f} rest |")
    add("E3 against the like-for-like floor", f"{v3:.1f}% against {w_mr(d3)}%: {'holds' if v3 < min(d3) else 'does not hold'} ({w_side(v3, d3)}) |")
    add("E4 against the like-for-like floor", f"not a separate test: {Q['finders'][FINDER[0]]:,} of the {Q['found 9SMI-only waters']:,} found waters are the confirmed new waters themselves |")
    add("E5 against the like-for-like floor", f"{m[2]:.0f} against {w_mr(sm(2), 0)}: {'holds' if m[2] > max(sm(2)) else 'does not hold'} ({w_side(m[2], sm(2))}) |")
    add("E3 and E5 against the same-surroundings points: the closing sentence",
        f"The last column reads them against the same-surroundings points ({ns} draws, added after the first run). {END_W[int(v3 < min(d3)) + int(m[2] > max(sm(2)))]}")
    # Table 2: the other subunits shown (eight and those tied with the eighth), the row of the rest, the note
    other = sorted([s for s in sub if s["chain"] not in ND_7R44], key=lambda s: (-s["on"], s["subunit"]))
    k = 8
    while k < len(other) and other[k]["on"] == other[7]["on"]:
        k += 1
    cells = lambda v: (f"{w_pct(tot(v, 'ca_moved'), tot(v, 'ca')):.0f}% | {tot(v, 'deposited'):,} | {tot(v, 'n'):,} | {tot(v, 'comparable'):,} | {w_npct(tot(v, 'on'), tot(v, 'comparable'))} | "  # noqa: E731
                       f"{tot(v, 'on_no_evidence'):,} | {tot(v, 'only'):,} | {w_npct(tot(v, 'only_found'), tot(v, 'only'))} |")
    for s in other[:k]:
        add(f"Table 2, {s['subunit']}", f"| {s['subunit']} | {s['chain']} | " + cells([s]))
    add("Table 2, the other subunits", f"| the other {len(other[k:])} subunits | | " + cells(other[k:]))
    add("the note under Table 2", f"({len(other[:k])}: eight and those tied with the eighth). C-alpha atoms moved: {round(whole, 2):.1f}% in the whole complex.")
    # the same waters from both sides
    for k_ in AT_REF[:3]:
        add(f"pairs, {k_}", f"| {k_} | {at[k_]:,} |")
    add("pairs, joins titratable residues", f"| joins titratable residues at both positions / at the list's position only / at {rf}'s position only | {at[AT_REF[3]]:,} / {at[AT_REF[4]]:,} / {at[AT_REF[5]]:,} |")
    for k_, v in Q["finders"].items():
        add(f"finders, {k_}", f"| {k_} | {v:,} |")
    add("finders, all", f"| all | {Q['found 9SMI-only waters']:,} |")
    # Table 4
    T4, G = "## Table 4. Sets of waters added together\n\n", J["groups"]
    for k_, v in M.items():
        if not k_.startswith(("matched points", SAME)):
            add(f"Table 4, {k_}", f"| {k_} | {v[0]:,} | {v[1]:,} | {v[2]:,} | {v[3]:,} |", False, T4)
    for label, nm in ((f"points with their surroundings, same number ({ns} draws)", SAME), (f"the same, nearby deposited waters not matched ({ns} draws)", NOWAT)):
        mg = [M[f"{nm} {j + 1}, same number"] for j in range(ns)]
        add(f"Table 4, {nm}", f"| {label} | {w_rng([x[0] for x in mg], '{:,}')} | " + " | ".join(w_mr([x[c] for x in mg], 0) for c in (1, 2, 3)) + " |", False, T4)
    mg = [M[f"matched points {j + 1}, same number"] for j in range(nd)]
    add("Table 4, matched points", f"| matched points, same number ({nd} draws) | " + " | ".join(w_rng([x[c] for x in mg], "{:,}") for c in range(4)) + " |", False, T4)
    add("the network before any water is added", f"Before any water is added the network has {G['groups']:,} groups; {G['groups that hold a titratable residue']:,} hold a titratable residue, "
        f"{G['groups that hold a titratable residue of the membrane-arm core']:,} one of the membrane-arm core.")
    # the two lists of linking waters, from the two tables
    names = {s["chain"]: s["subunit"] for s in sub}
    yn = {"1": "yes", "0": "no", "": "-"}
    lk_ = sorted([x for x in A_rows if x["in_9SMI"] == "on" and int(x["arm_core"]) and int(x["joins_titratable"])], key=lambda x: -float(x["order_score"]))
    add("the confirmed core waters that would join titratable residues", f"{len(lk_):,} waters; " + ("the 25 with the best score:" if len(lk_) > 25 else "all of them:"))
    for x in lk_[:25]:
        add(f"linking water of rank {x['rank']}", f"| {x['rank']} | {x['tier']} | {x['subunit']} | {'none' if x['evidence_before'] == NEITHER else 'yes'} | {w_links(x['links'], names)} | {x['dist_9SMI_water']} A | "
            f"{x['subunit_at_9SMI'] or '-'} | {yn[str(x['joins_titratable_at_9SMI'])]} |")
    both = sum(str(x["joins_titratable_at_9SMI"]) == "1" and str(x["arm_core_at_9SMI"]) == "1" for x in lk_)
    add("linking waters at both positions", f"{both:,} of the {len(lk_):,} are in the membrane-arm core and join titratable residues at both positions.")
    lr_ = sorted([x for x in B_rows if int(x["arm_core"]) and int(x["joins_titratable"])], key=lambda x: (-int(x["found_by_list"]), x["subunit"], x["water_9SMI"]))
    add("the 9SMI-only core waters that would join titratable residues", f"{len(lr_):,} waters, at {rf}'s positions; {sum(int(x['found_by_list']) for x in lr_):,} of them found by the list:")
    for x in lr_[:25]:
        add(f"linking 9SMI-only water {x['water_9SMI']}", f"| {x['water_9SMI'].rsplit(':', 1)[0]} | {x['subunit']} | {'yes' if int(x['found_by_list']) else 'no'} | "
            f"{(str(x['list_rank']) + ', ' + x['list_tier']) if int(x['found_by_list']) else ''} | {w_links(x['links'], names)} |")
    # the counts in Words, in the notes and under Files
    nap = J["nearest_atom_not_protein"]
    add("words: new, comparable", f"more than 2.4 A from every water of {t}'s deposited model ({S_['new']:,}). **Comparable** ({S_['comparable']:,})")
    add("words: confirmed", f"within 1 A ({S_['on']:,}; {S_['on_no_evidence']:,} of them had no evidence before")
    add("words: 9SMI-only", f"({S_['only']:,}); *found* = a water of the list within 1 A ({S_['only_found']:,})")
    add("words: nearest atom not protein", f"For {nap['new waters']:,} new waters ({nap['confirmed new waters']:,} confirmed) the nearest atom is not a protein atom")
    add("words: residue names", "by the model's residue names: " + ", ".join(f"{n_} {c_}" for n_, c_ in nap["by_residue"]) + ")")
    add("words: the network", f"{G['titratable residues']:,}) and the deposited waters ({G['deposited waters']:,}) of {t}")
    add("words: groups", f"A **group** is a connected part ({G['groups']:,} groups;")
    add("words: tiers", "bands of that score (" + ", ".join(f"{k_} from {v_:.2f}" for k_, v_ in J["settings"]["tier_cutoffs"].items()) + ", D below;")
    nw, emp, emp_l = J["near_wall_pct"], J["same_surroundings"]["places_left_empty"], J["like"]["places_left_empty"]
    add("the note on the cavity wall", f"{nw['new waters']:.1f}% of the new waters, {w_rng([nw[f'matched points {j + 1}'] for j in range(nd)])}% of the matched points")
    add("places a draw could not fill", f"places a draw could not fill 2.4 A apart: {w_rng(emp, '{:,}')} of {S_['on']:,}.")
    add("places a draw of like points could not fill", f"(places a draw could not fill: {w_rng(emp_l, '{:,}')} of {S_['new']:,})")
    add("the two titles under How to read it", f"{t}: {titles[0]}. {rf}: {titles[1]}.", True)
    add("files: the new waters", f"`new_waters_7R44.csv`: the {S_['new']:,} new waters")
    add("files: the 9SMI-only waters", f"`waters_9SMI_only.csv`: the {S_['only']:,} {rf}-only waters")
    cut = J["settings"]["tier_cutoffs"]
    odd = [int(r["rank"]) for r in A_rows if "ABCD"[sum(float(r["order_score"]) < cut[k_] for k_ in "ABC")] != r["tier"]]
    if odd:
        add("files: tiers and the printed score", f"For {len(odd):,} of the new waters (rank {', '.join(f'{k_:,}' for k_ in odd)}) the printed four-decimal score lies on the other side of a cut-off.")
    # ---- added on the third review: counted here from the rows of the two CSV files (the floors from the 9SMI page's missed.json), not read from where.json
    comp = [r for r in A_rows if r["in_9SMI"] != "not comparable"]
    rr = {ALL: comp, ARM: [r for r in comp if r["arm_core"] == "1"], REST: [r for r in comp if r["arm_core"] != "1"]}
    k_on = lambda rows: sum(1 for r in rows if r["in_9SMI"] == "on")  # noqa: E731
    by_ch = {}
    for r in rr[REST]:
        t_ = by_ch.setdefault(r["protein_chain"], [r["subunit"], 0, 0])
        t_[1] += r["in_9SMI"] == "on"
        t_[2] += 1
    top = sorted(by_ch.values(), key=lambda t_: (-t_[1], t_[0]))[:3]
    add("where: the largest counts of the rest and the two bases", "the largest counts are in " + ", ".join(f"{t_[0]} ({t_[1]:,})" for t_ in top)
        + f", together {w_pct(sum(t_[1] for t_ in top), k_on(rr[REST])):.0f}% of them. For comparison, the core holds {len(rr[ARM]):,} of the {len(comp):,} comparable new waters "
        f"({w_pct(len(rr[ARM]), len(comp)):.0f}%), and these three subunits hold {sum(t_[2] for t_ in top):,} of the rest's {len(rr[REST]):,} ({w_pct(sum(t_[2] for t_ in top), len(rr[REST])):.0f}%).")
    cls = {r: {"none": [x for x in rr[r] if x["evidence_before"] == "neither"], "some": [x for x in rr[r] if x["evidence_before"] != "neither"]} for r in REGIONS}
    of = lambda rows: f"{w_pct(k_on(rows), len(rows)):.1f}% ({k_on(rows):,} of {len(rows):,})"  # noqa: E731
    held = {r: w_pct(len(cls[r]["none"]), len(rr[r])) for r in REGIONS}
    p_ne = {r: w_pct(k_on(cls[r]["none"]), k_on(rr[r])) for r in REGIONS}
    exp_ = {k: w_mix({k: len(cls[ARM][k])}, cls[REST]) * len(cls[ARM][k]) / 100.0 if cls[ARM][k] else 0.0 for k in ("none", "some")}   # confirmed waters the core's numbers would give at the rest's shares
    at = w_pct(exp_["none"], exp_["none"] + exp_["some"])
    add("no evidence: how many such waters each region holds", f"The core holds {MORE_W[held[ARM] > held[REST]]} waters with no evidence: {len(cls[ARM]['none']):,} of its {len(rr[ARM]):,} comparable new waters "
        f"({held[ARM]:.0f}%), against {len(cls[REST]['none']):,} of {len(rr[REST]):,} ({held[REST]:.0f}%) in the rest.")
    add("no evidence: the shares confirmed with and without evidence", f"Of the waters with no evidence {of(cls[ARM]['none'])} are confirmed in the core and {of(cls[REST]['none'])} in the rest; "
        f"of the waters with evidence {of(cls[ARM]['some'])} and {of(cls[REST]['some'])}.")
    add("no evidence: the core's numbers at the rest's shares", f"With the rest's two shares confirmed and the core's own numbers of waters, the {p_ne[ARM]:.0f}% would be {at:.0f}%: the number of waters with no evidence, "
        f"not a higher share of them confirmed, accounts for {w_pct(at - p_ne[REST], p_ne[ARM] - p_ne[REST]):.0f}% of the difference between the {p_ne[REST]:.0f}% and the {p_ne[ARM]:.0f}%.")
    if floors is not None:
        fl = {k: w_rng([w_pct(a_, b_) for a_, b_ in v]) for k, v in floors.items()}
        add("no evidence: the whole complex and the 9SMI page's floors", f"In the whole complex {of(cls[ALL]['none'])} of the waters with no evidence are confirmed. The {rf} page's two floors for such waters, "
            f"whole complex, {len(floors['random points'])} draws each: random cavity points with no evidence {fl['random points']}%, waters with no evidence placed in a random order {fl['random order']}%. "
            "No floor by region was drawn")
    tr = {r: {t_: [x for x in rr[r] if x["tier"] == t_] for t_ in "ABCD"} for r in (ARM, REST)}
    cell = lambda rows: f"{k_on(rows):,} of {len(rows):,} ({w_pct(k_on(rows), len(rows)):.1f}%)"  # noqa: E731
    TT = TIER_TITLE2 + "\n\n"
    for t_ in "ABCD":
        add(f"E1 by tier, tier {t_}", f"| {t_} | {cell(tr[ARM][t_])} | {cell(tr[REST][t_])} |", False, TT)
    add("E1 by tier, all tiers", f"| all tiers | {cell(rr[ARM])} | {cell(rr[REST])} |", False, TT)
    add("E1 by tier, tier D among the comparable", f"| tier D among the region's comparable new waters | {len(tr[ARM]['D']):,} of {len(rr[ARM]):,} ({w_pct(len(tr[ARM]['D']), len(rr[ARM])):.1f}%) | "
        f"{len(tr[REST]['D']):,} of {len(rr[REST]):,} ({w_pct(len(tr[REST]['D']), len(rr[REST])):.1f}%) |", False, TT)
    mix = {t_: len(tr[ARM][t_]) for t_ in "ABCD"}
    sh_c, sh_r, std = w_pct(k_on(rr[ARM]), len(rr[ARM])), w_pct(k_on(rr[REST]), len(rr[REST])), w_mix(mix, tr[REST])
    add("E1 by tier, at the core's mix of tiers", f"| all tiers, at the core's mix of tiers | {w_mix(mix, tr[ARM]):.1f}% | {std:.1f}% |", False, TT)
    lower = sum(1 for t_ in "ABCD" if w_pct(k_on(tr[ARM][t_]), len(tr[ARM][t_])) < w_pct(k_on(tr[REST][t_]), len(tr[REST][t_])))
    add("E1 by tier, the note", f"the rest would then be confirmed at {std:.1f}%, not {sh_r:.1f}%, so the mix of tiers accounts for {w_pct(std - sh_r, sh_c - sh_r):.0f}% of the difference to the core's {sh_c:.1f}%. "
        f"The core's share is the lower one in {lower} of the 4 tiers. E1 {'holds' if sh_c < sh_r else 'does not hold'} as written;")
    by_rank = {int(r["rank"]): r for r in A_rows}
    n_found = sum(1 for r in B_rows if r["found_by_list"] == "1")
    odd_ = [(r, by_rank[int(r["list_rank"])]) for r in B_rows if r["found_by_list"] == "1" and int(r["list_rank"]) in by_rank and by_rank[int(r["list_rank"])]["in_9SMI"] != "on"]
    if odd_:
        kind = lambda k_: sum(1 for _, x in odd_ if x["in_9SMI"] == k_)  # noqa: E731
        more_n = [name(s) for s in more]
        add("the finders for which the two directions of the carry disagree", f"For {len(odd_):,} of the {n_found:,} found {rf}-only waters the two directions of the carry disagree: the {rf} water, carried into {t}, "
            f"lies within 1 A of a new water of the list ({w_rng([float(r['dist_list_water']) for r, _ in odd_], '{:.2f}')} A), but that new water, carried into {rf}, is beside a {rf} water ({kind('beside'):,}), "
            f"has none within 2.4 A ({kind('none'):,}) or cannot be compared ({kind('not comparable'):,}). For {sum(1 for _, x in odd_ if ND_7R44.get(x['protein_chain']) in more_n):,} of the {len(odd_):,} "
            f"the new water lies in {w_or(more_n)}, the ND subunits that the two-states line of the short answer names. Ranks of these new waters: "
            + ", ".join(f"{k_:,}" for k_ in sorted({int(x["rank"]) for _, x in odd_})) + ".")
    else:
        add("the finders for which the two directions of the carry disagree", f"Every new water of the list that finds a {rf}-only water is itself confirmed: the two directions of the carry agree.")
    # counts the page repeats: the numbers of draws, the chains, the pairs under Table 3, the deposited internal waters
    dep = R[ALL]["deposited waters"]
    add("words: deposited internal waters", f"(the positives of the training data; {dep['internal']:,} of the {dep['n']:,} deposited waters)")
    add("words: the rest of the complex", f"**Rest of the complex:** the other {len(sub) - len(nd_s)} chains:")
    add("words: the seven ND chains", "(" + ", ".join(f"{n_} = chain {c_}" for n_, c_ in sorted((v_, k_) for k_, v_ in ND_7R44.items())) + ")")
    add("words: draws of the matched points", f"as far from the nearest atom as the list's new waters ({nd} draws;")
    add("words: draws of the same-surroundings points", f"for the network test ({ns} draws); one for each new water, carried into {rf} like the waters, for the share confirmed ({nl} draws)")
    add("the short answer: draws of the same-surroundings points", f"held against random points with the same surroundings ({ns} draws: mean, lowest and highest)")
    add("the note under Table 1: the draws", f"Points with the new waters' surroundings: mean of {nl} draws with the lowest and highest")
    add("the note under Table 1: the matched points' draws", f"matched points: the {nd} draws.")
    add("the note under Table 3: the draws", f"Same-surroundings points: mean of {ns} draws with the lowest and highest draw")
    add("the pairs under Table 3", f"{npair:,} of the {S_['on']:,} confirmed new waters find a {rf}-only water")
    add("the pairs under Table 3, their number", f"For these {npair:,} pairs:")
    add("changes: draws of the same-surroundings points", f"(Tables 3 and 4, {ns} draws)")
    add("changes: draws of the points with the new waters' surroundings", f"(Table 1, {nl} draws)")
    # the expectations as written
    E = J["expectations"]
    no9, fa, nf = N["new waters with no 9SMI water"][ALL], N["9SMI-only waters found by the list"][ALL], N["9SMI-only waters not found"][ALL]
    ma = [w_pct(N[f"matched points {j + 1}"][ALL]["apart"], N[f"matched points {j + 1}"][ALL]["n"]) for j in range(nd)]
    m5 = [M[f"matched points {j + 1}, same number"][2] for j in range(nd)]
    e2, e4 = (val("joins 2+ groups", ALL), w_pct(no9["joins 2+ groups"], no9["n"])), (w_pct(fa["apart"], fa["n"]), w_pct(nf["apart"], nf["n"]))
    written = {"E1": (f"{share[ARM]:.1f}% core, {share[REST]:.1f}% rest", share[ARM] < share[REST]), "E2": (f"{e2[0]:.1f}% against {e2[1]:.1f}%", e2[0] > e2[1]),
               "E3": (f"{v3:.1f}% against {w_rng(ma)}%", all(v3 < x for x in ma)), "E4": (f"{e4[0]:.1f}% found, {e4[1]:.1f}% not found", e4[0] < e4[1]),
               "E5": (f"{m[2]:,} against {w_rng(m5, '{:,}')}", all(m[2] > x for x in m5))}
    for k_, (vals, ok) in written.items():
        add(f"{k_} as written", f"| {k_} | {E[k_]['says']} | {vals} | {E[k_]['chance']} | {'holds' if ok else 'does not hold'} | ")
    held = [k_ for k_, (_, ok) in written.items() if ok]
    add("how many expectations hold", f"{len(held)} of {len(written)} hold as written ({', '.join(held) if held else 'none'}).")
    return out


def c_words(X_, O):
    """every sentence and table row of the page that carries a count, built again from where.json and the two tables by the check's own arithmetic and its own table of words:
    each must stand on the page"""
    page = O["where.md"]
    flat = " ".join(page.split()).upper()
    bad = []
    for what, text, loose, table in words_of(O["J"], [title2(p) for p in X_["paths"]], O["A"], O["B"], floors9(X_["a"].missed)[0]):
        if table is not None:
            i = page.find(table)
            part = page[i:page.find("\n\n", i + len(table))] if i >= 0 else ""
            ok = ("\n" + text + "\n") in (part + "\n")
        else:
            ok = " ".join(text.split()).upper() in flat if loose else text in page
        bad += [f"{what}: not on the page as the stored counts give it: {text[:150]}"] if not ok else []
    return bad


def read_out(folder):
    r = lambda f: open(os.path.join(folder, f)).read()  # noqa: E731
    return {"J": json.loads(r("where.json")), "A": list(csv.DictReader(io.StringIO(r("new_waters_7R44.csv")))), "B": list(csv.DictReader(io.StringIO(r("waters_9SMI_only.csv")))),
            **{f: r(f) for f in FILES}}


def xyz_of(rows, cols="xyz"):
    return np.array([[float(r[c]) for c in cols] for r in rows], float).reshape(-1, 3)


def others_changed(status_text):
    """paths of results_cionly outside this page's folder that `git status --porcelain` reports"""
    paths = [ln[3:].split(" -> ")[-1].strip().strip('"') for ln in status_text.splitlines() if ln.strip()]
    return [p for p in paths if "results_cionly/" in p and "results_cionly/where" not in p]


def diff_counts(want, got, path=""):
    """places where two nested counts differ"""
    if isinstance(want, dict):
        return [x for k in want for x in (diff_counts(want[k], got[k], f"{path}/{k}") if isinstance(got, dict) and k in got else [f"{path}/{k}: missing"])]
    return [] if want == got else [f"{path}: {got} in the file, {want} counted"]


# ---- the lines of the check. Each returns the list of what is wrong ([] = ok). X_: the inputs read again, O: the output folder read from disk
def c_sets(X_, O):
    m = json.load(open(os.path.join(X_["a"].missed, "missed.json")))
    want = {"new": m["rows"]["model|new"]["n"], "comparable": m["rows"]["model|new"]["comparable"], "on": m["rows"]["model|new"]["on"],
            "on_no_evidence": m["by_evidence"]["model"][NEITHER]["on"], "only": m["reverse"]["missed_in_a_cavity"], "only_found": m["reverse"]["lists"]["model"]["found"]}
    bad = diff_counts(want, O["J"]["sets"], "sets")
    # added on the third review: the floors of the waters with no evidence and the list's own count of them, read here from the 9SMI page's file
    fl, own = floors9(X_["a"].missed)
    bad += diff_counts({k: [{"comparable": c_, "on": o_} for o_, c_ in v] for k, v in fl.items()}, O["J"].get("floors_no_evidence", {}), "floors_no_evidence")
    return bad + diff_counts({"comparable": own[1], "on": own[0]}, O["J"].get("by_evidence", {}).get(ALL, {}).get("no evidence", {}), "by_evidence/whole complex/no evidence")


def c_rows(X_, O):
    """the rows are the published list's rows and the points this script computed; the 9SMI waters are 9SMI's; states and distances follow from the carry"""
    bad, S, a = [], X_["S"], X_["a"]
    pub = {int(r["rank"]): r for r in csv.DictReader(open(a.published)) if r["structure"] == a.target}
    cut = json.load(open(os.path.join(a.model, "model.json")))["tier_cutoffs"]
    bad += ["the tier cut-offs stored with the page are not those of the model"] if O["J"]["settings"].get("tier_cutoffs") != {k: float(cut[k]) for k in cut} else []
    # the published list prints p and the score to four decimals and has no tier column: the cut-offs are applied again to the stored score of that rank
    tier = lambda rank: "ABCD"[sum(float(S["score"][rank - 1]) < cut[t] for t in "ABC")] if 0 < rank <= len(S["score"]) else "?"  # noqa: E731
    n = sum(1 for r in O["A"] if int(r["rank"]) not in pub or any(abs(float(r[c]) - float(pub[int(r["rank"])][c])) > 5e-4 for c in "xyz")
            or r["order_score"] != pub[int(r["rank"])]["order_score"] or r["p"] != pub[int(r["rank"])]["p"]
            or r["tier"] != tier(int(r["rank"])) or not pub[int(r["rank"])]["class"].startswith("new"))
    bad += [f"{n:,} new waters differ from the published row of their rank"] if n else []
    # added on the third review: the kind of evidence of every row is the one the published list's own two columns give (the mapping is the check's)
    n = sum(1 for r in O["A"] if int(r["rank"]) in pub
            and r["evidence_before"] != EV_PUB.get((pub[int(r["rank"])]["density_peak"].strip(), bool(pub[int(r["rank"])]["other_structures"].strip()))))
    bad += [f"{n:,} new waters whose kind of evidence is not the one the published list's columns density_peak and other_structures give"] if n else []
    k_new = np.flatnonzero(S["new"])
    if len(O["A"]) != len(k_new) or np.abs(xyz_of(O["A"]) - S["xyz"][S["new"]]).max() > 6e-4:
        bad.append("the new waters' positions are not the list's")
    else:
        # the state is the carry's and follows from the distance printed beside it
        n = 0
        for r, k in zip(O["A"], k_new):
            d, st = float(S["d_ref"][k]), STATE[int(S["state"][k])]
            want = "" if st == STATE[3] else f"{d:.2f}"
            by_d = st if st == STATE[3] else STATE[0] if d <= MATCH_R else STATE[1] if d <= MIN_SEP else STATE[2]
            n += r["in_9SMI"] != st or r["in_9SMI"] != by_d or r["dist_9SMI_water"] != want
        bad += [f"{n:,} new waters whose state or distance to the 9SMI water is not the carry's"] if n else []
        st_a = np.array([STATE.index(r["in_9SMI"]) if r["in_9SMI"] in STATE else 3 for r in O["A"]])
        bad += sane(X_, xyz_of(O["A"]), st_a, "new waters")
        bad += agree(X_, xyz_of(O["A"]), st_a, "new waters", np.array([float(r["dist_9SMI_water"]) if r["dist_9SMI_water"] else np.nan for r in O["A"]]))
    odd = [int(r["rank"]) for r in O["A"] if "ABCD"[sum(float(r["order_score"]) < cut[t] for t in "ABC")] != r["tier"]]
    bad += [f"tiers that the printed score would put elsewhere: ranks {O['J'].get('tier_by_printed_score')} in the page, {odd} from the table"] if O["J"].get("tier_by_printed_score") != odd else []
    if len(O["B"]) != len(S["only"]) or np.abs(xyz_of(O["B"]) - S["only_xyz"]).max() > 6e-4:
        bad.append("the 9SMI-only waters' positions are not the carried positions")
    ref = X_["Rref"]
    lab = {f"{c.strip() or '_'}:{rs}{i}:{n_}": x for c, rs, i, n_, x in zip(ref["chain"][ref["water_O"]], ref["res"][ref["water_O"]], ref["resid"][ref["water_O"]], ref["name"][ref["water_O"]], ref["xyz"][ref["water_O"]])}
    n = sum(1 for r in O["B"] if r["water_9SMI"] not in lab or np.abs(lab[r["water_9SMI"]] - np.array([float(r[c]) for c in ("x_9SMI", "y_9SMI", "z_9SMI")])).max() > 6e-4)
    bad += [f"{n:,} 9SMI-only waters are not the 9SMI water of their label"] if n else []
    # the carried position against the coarse fit; found, rank, tier and distance from the published list's positions by plain distances
    q, back = xyz_of(O["B"]), carry2(X_, xyz_of(O["B"], ("x_9SMI", "y_9SMI", "z_9SMI")), back=True)
    ok = ~np.isnan(back[:, 0])
    share = float((np.linalg.norm(back[ok] - q[ok], axis=1) <= SANE_R).mean()) if ok.any() else 0.0
    bad += [f"only {100 * share:.0f}% of the 9SMI-only waters lie within {SANE_R} A of their 9SMI position carried by the chain's rigid fit"] if share < SANE_ON else []
    back3 = carry3(X_["local_back"], xyz_of(O["B"], ("x_9SMI", "y_9SMI", "z_9SMI")))
    ok3 = ~np.isnan(back3[:, 0])
    share3 = float((np.linalg.norm(back3[ok3] - q[ok3], axis=1) <= BACK_R).mean()) if ok3.any() else 0.0
    bad += [f"only {100 * share3:.1f}% of the 9SMI-only waters lie within {BACK_R} A of their 9SMI position carried back by the check's own fit ({int(ok3.sum()):,} of {len(q):,} fitted)"] \
        if share3 < BACK_SHARE or ok3.mean() < AGREE_COMP else []
    n = 0
    for i in range(0, len(q), 64):
        dd = np.sqrt(((q[i:i + 64, None, :] - X_["pub"][None]) ** 2).sum(2))
        for r, d in zip(O["B"][i:i + 64], dd):
            k = int(d.argmin())
            if abs(d[k] - MATCH_R) < 2e-3:  # printed positions have three decimals
                continue
            found = d[k] <= MATCH_R
            n += (int(r["found_by_list"]) != int(found) or abs(float(r["dist_list_water"]) - d[k]) > 0.008 or r["list_rank"] != (str(k + 1) if found else "")
                  or r["list_tier"] != (tier(k + 1) if found else ""))
    bad += [f"{n:,} 9SMI-only waters whose found flag, rank, tier or distance is not what the published list's positions give"] if n else []
    return bad


def c_subunit(X_, O):
    bad, R, (mol, nd), S, J = [], X_["R"], X_["head"], X_["S"], O["J"]
    if nd != ND_7R44:
        return [f"the header's ND chains read again are {nd}"]
    px, pc = X_["px"], X_["pc"]
    prot = (R["rec"] == "ATOM") & ~R["water"]
    key = np.array([f"{c.strip() or '_'}:{rs}{i}" for c, rs, i in zip(R["chain"][prot], R["res"][prot], R["resid"][prot])])
    start = np.flatnonzero(np.r_[True, key[1:] != key[:-1]])
    hx, hrec, hres = R["xyz"][~R["water"]], R["rec"][~R["water"]], R["res"][~R["water"]]
    for name, rows, q in (("new waters", O["A"], S["xyz"][S["new"]]), ("9SMI-only waters", O["B"], S["only_xyz"])):
        if len(rows) != len(q):
            bad.append(f"{name}: {len(rows):,} rows for {len(q):,} points")
            continue
        ch, near, isprot, nres = [], [], [], []
        for i in range(0, len(q), 48):
            d = np.sqrt(((q[i:i + 48, None, :] - px[None]) ** 2).sum(2))
            ch.append(pc[d.argmin(1)])
            dr = np.minimum.reduceat(d, start, axis=1)
            near += ["; ".join(f"{key[start[k]]} {row[k]:.1f}" for k in np.argsort(row, kind="stable")[:3]) for row in dr]
            kn = np.sqrt(((q[i:i + 48, None, :] - hx[None]) ** 2).sum(2)).argmin(1)
            isprot.append(hrec[kn] == "ATOM")
            nres.append(hres[kn])
        ch, isprot, nres = np.concatenate(ch), np.concatenate(isprot), np.concatenate(nres)
        n = sum(r["protein_chain"] != c for r, c in zip(rows, ch))
        bad += [f"{name}: {n:,} with another chain than the nearest protein atom's"] if n else []
        n = sum(r["molecule"] != mol[c] or r["subunit"] != short_name(mol[c], ND_7R44.get(c)) or int(r["arm_core"]) != int(c in ND_7R44) for r, c in zip(rows, ch))
        bad += [f"{name}: {n:,} with another molecule, subunit name or region than the header gives"] if n else []
        n = sum(r["nearest_residues"] != t for r, t in zip(rows, near))
        bad += [f"{name}: {n:,} with other nearest residues than plain distances give"] if n else []
        if "nearest_atom_is_protein" in rows[0]:
            n = sum(int(r["nearest_atom_is_protein"]) != int(v) for r, v in zip(rows, isprot))
            bad += [f"{name}: {n:,} whose nearest atom is of another kind than the file says"] if n else []
        if "nearest_atom_residue" in rows[0]:
            n = sum(r["nearest_atom_residue"] != str(v) for r, v in zip(rows, nres))
            bad += [f"{name}: {n:,} whose nearest atom has another residue name in the file"] if n else []
    want = {ND_7R44[c]: c for c in ND_7R44}
    bad += [f"nd_chains: {J['nd_chains']}"] if J["nd_chains"] != dict(sorted(want.items())) else []
    # the deposited waters by subunit and by region
    wch, internal = X_["wch"], X_["internal2"]
    sub = {s["chain"]: s["deposited"] for s in J["subunits"]}
    bad += [f"deposited waters of chain {c}: {sub.get(c)} in the page, {int((wch == c).sum())} by the nearest protein atom" for c in sorted(set(wch.tolist()) | set(sub))
            if sub.get(c, 0) != int((wch == c).sum())][:3]
    for r, m in regions2(np.array([c in ND_7R44 for c in wch], bool)):
        bad += diff_counts({"n": int(m.sum()), "internal": int((m & internal).sum())}, J["regions"][r]["deposited waters"], f"regions/{r}/deposited waters")
    return bad


def c_network(X_, O):
    """links, groups and class of every water by the second implementation, at the positions this script computed; the network's size; each deposited water left out"""
    bad, S, net, J = [], X_["S"], X_["net2"], O["J"]
    for name, rows, q in (("new waters", O["A"], S["xyz"][S["new"]]), ("9SMI-only waters", O["B"], S["only_xyz"])):
        if len(rows) != len(q):
            bad.append(f"{name}: {len(rows):,} rows for {len(q):,} points")
            continue
        K = net.klass(q)
        n = sum((int(r["n_links"]), int(r["n_groups"]), int(r["n_titr_groups"])) != tuple(int(v) for v in k) or r["network_class"] != KLASS[min(int(k[1]), 2)]
                or int(r["joins_titratable"]) != int(k[2] >= 2) or len([t for t in r["links"].split("; ") if t]) != int(k[0]) for r, k in zip(rows, K))
        bad += [f"{name}: {n:,} with other links, groups or class than the second implementation finds"] if n else []
        n = 0
        for r, l_ in zip(rows, net.links(q)):
            got = {t.rsplit(" ", 1)[0]: float(t.rsplit(" ", 1)[1]) for t in r["links"].split("; ") if t}
            want = {net.label(k): d for k, d in l_.items()}
            n += set(got) != set(want) or any(abs(got[k] - want[k]) > 0.0051 for k in got)
        bad += [f"{name}: {n:,} whose linked residues and waters, by name and distance, are not those the second implementation finds"] if n else []
    sz = net.sizes()
    bad += diff_counts(dict(zip(("groups", "groups that hold a titratable residue", "groups that hold a titratable residue of the membrane-arm core", "titratable residues", "deposited waters"), sz)),
                       J["groups"], "groups")
    wi = np.flatnonzero(X_["internal2"])
    K = np.array([net.left_out(int(w)) for w in wi], int).reshape(-1, 3)
    F = surr2(X_["R"], net.wx[wi])
    alone = np.bincount(near2(net.wx[wi], net.wx, R_POLAR2)[:, 0], minlength=len(wi)) == 1  # itself only
    for r, m in regions2(np.array([c in ND_7R44 for c in X_["wch"][wi]], bool)):
        want = {**dict(zip(NET, [int(m.sum()), int((K[m, 1] == 0).sum()), int((K[m, 1] == 1).sum()), int((K[m, 1] >= 2).sum()), int((K[m, 2] >= 2).sum())])),
                **dict(zip(SURR, [sum(f[0] for f, x in zip(F, m) if x), sum(f[1] for f, x in zip(F, m) if x), int((alone & m).sum())]))}
        bad += diff_counts(want, J["network"]["deposited internal waters, each left out"][r], f"deposited internal waters, each left out/{r}")
    return bad


def tables_of(A_rows, B_rows):
    """the counts of Tables 1-3 that the two CSV files hold"""
    reg = lambda rows, fn: {ALL: fn(rows), ARM: fn([r for r in rows if int(r["arm_core"])]), REST: fn([r for r in rows if not int(r["arm_core"])])}  # noqa: E731
    st = lambda rows: {"n": len(rows), "comparable": sum(r["in_9SMI"] != STATE[3] for r in rows), **{k: sum(r["in_9SMI"] == k for r in rows) for k in STATE[:3]}}  # noqa: E731
    net = lambda rows: dict(zip(NET, [len(rows)] + [sum(r["network_class"] == k for r in rows) for k in KLASS] + [sum(int(r["joins_titratable"]) for r in rows)]))  # noqa: E731
    conf = [r for r in A_rows if r["in_9SMI"] == "on"]
    regions = {r: {"new waters": v} for r, v in reg(A_rows, st).items()}
    for r, v in reg(conf, lambda rows: sum(x["evidence_before"] == NEITHER for x in rows)).items():
        regions[r]["confirmed, no evidence before"] = v
    for r, v in reg(B_rows, lambda rows: {"n": len(rows), "found": sum(int(x["found_by_list"]) for x in rows)}).items():
        regions[r]["9SMI-only waters"] = v
    sets_ = {"new": len(A_rows), "comparable": regions[ALL]["new waters"]["comparable"], "on": len(conf), "on_no_evidence": regions[ALL]["confirmed, no evidence before"],
             "only": len(B_rows), "only_found": regions[ALL]["9SMI-only waters"]["found"]}
    sub = {}
    for r in A_rows:
        t = sub.setdefault(r["protein_chain"], {"n": 0, "comparable": 0, "on": 0, "on_no_evidence": 0, "only": 0, "only_found": 0})
        t["n"] += 1
        t["comparable"] += r["in_9SMI"] != STATE[3]
        t["on"] += r["in_9SMI"] == "on"
        t["on_no_evidence"] += r["in_9SMI"] == "on" and r["evidence_before"] == NEITHER
    for r in B_rows:
        t = sub.setdefault(r["protein_chain"], {"n": 0, "comparable": 0, "on": 0, "on_no_evidence": 0, "only": 0, "only_found": 0})
        t["only"] += 1
        t["only_found"] += int(r["found_by_list"])
    rows = {"confirmed new waters": conf, "confirmed, no evidence before": [r for r in conf if r["evidence_before"] == NEITHER],
            "new waters beside a 9SMI water": [r for r in A_rows if r["in_9SMI"] == "beside"], "new waters with no 9SMI water": [r for r in A_rows if r["in_9SMI"] == "none"],
            "new waters, not comparable": [r for r in A_rows if r["in_9SMI"] == STATE[3]],
            "9SMI-only waters found by the list": [r for r in B_rows if int(r["found_by_list"])], "9SMI-only waters not found": [r for r in B_rows if not int(r["found_by_list"])]}
    names = [r["nearest_atom_residue"] for r in A_rows if not int(r["nearest_atom_is_protein"])]
    # added on the third review: the comparable new waters by evidence and by tier
    tally = lambda v: {"comparable": sum(r["in_9SMI"] != "not comparable" for r in v), "on": sum(r["in_9SMI"] == "on" for r in v)}  # noqa: E731
    by_ev = reg(A_rows, lambda v: {"no evidence": tally([r for r in v if r["evidence_before"] == "neither"]), "evidence": tally([r for r in v if r["evidence_before"] != "neither"])})
    by_tier = reg(A_rows, lambda v: {t_: tally([r for r in v if r["tier"] == t_]) for t_ in "ABCD"})
    return {"by_evidence": by_ev, "by_tier": by_tier, "sets": sets_, "regions": regions, "subunits": {c: {k: int(v) for k, v in t.items()} for c, t in sub.items()}, "network": {k: reg(v, net) for k, v in rows.items()},
            "nearest_atom_not_protein": {"new waters": sum(not int(r["nearest_atom_is_protein"]) for r in A_rows), "confirmed new waters": sum(not int(r["nearest_atom_is_protein"]) for r in conf),
                                         "by_residue": [[n_, names.count(n_)] for n_ in sorted(set(names), key=lambda n_: (-names.count(n_), n_))]},
            "example_rank": min((int(r["rank"]) for r in conf), default=0)}


def pairs_of(A_rows, B_rows):
    """the same waters from both sides, counted from the two tables"""
    by_rank, by_label = {int(r["rank"]): r for r in A_rows}, {r["water_9SMI"]: r for r in B_rows}
    found = [r for r in B_rows if int(r["found_by_list"])]
    fk = [FINDER[STATE.index(by_rank[int(r["list_rank"])]["in_9SMI"])] if int(r["list_rank"]) in by_rank else FINDER[4] for r in found]
    cp = [(r, by_label[r["water_9SMI_only"]]) for r in A_rows if r["in_9SMI"] == "on" and r["water_9SMI_only"] in by_label]
    j = lambda r: int(r["joins_titratable"])  # noqa: E731
    return {"found 9SMI-only waters": len(found), "waters of the list that find them": len({int(r["list_rank"]) for r in found}), "finders": {k: fk.count(k) for k in FINDER},
            "confirmed new waters": sum(r["in_9SMI"] == "on" for r in A_rows), "confirmed new waters that find a 9SMI-only water": len(cp),
            "at 9SMI's position": dict(zip(AT_REF, [sum(x["protein_chain"] != y["protein_chain"] for x, y in cp), sum(x["arm_core"] != y["arm_core"] for x, y in cp),
                                                    sum(x["network_class"] != y["network_class"] for x, y in cp), sum(j(x) and j(y) for x, y in cp), sum(j(x) and not j(y) for x, y in cp),
                                                    sum(j(y) and not j(x) for x, y in cp)]))}


def disagree_of(J, A_rows, B_rows):
    """the found 9SMI-only waters whose finder is a new water that is not confirmed, counted from the two tables; the ND subunits with more moved C-alpha atoms than the whole complex from the subunit rows"""
    by_rank = {int(r["rank"]): r for r in A_rows}
    odd = [(r, by_rank[int(r["list_rank"])]) for r in B_rows if int(r["found_by_list"]) and int(r["list_rank"]) in by_rank and by_rank[int(r["list_rank"])]["in_9SMI"] != "on"]
    whole = 100.0 * sum(s["ca_moved"] for s in J["subunits"]) / max(sum(s["ca"] for s in J["subunits"]), 1)
    more = {s["chain"] for s in J["subunits"] if s["chain"] in ND_7R44 and s["ca"] and 100.0 * s["ca_moved"] / s["ca"] > whole}
    d = [float(r["dist_list_water"]) for r, _ in odd]
    return {"n": len(odd), "ranks": sorted({int(x["rank"]) for _, x in odd}), "dist_list_water": [min(d), max(d)] if d else [], "in_the_subunits_that_moved_more": sum(x["protein_chain"] in more for _, x in odd)}


def pair_columns(A_rows, B_rows):
    """what is wrong with the columns that give a new water's 9SMI-only water: it must be the nearest found water of that rank, with that water's own labels"""
    best = {}
    for r in B_rows:
        if int(r["found_by_list"]) and (int(r["list_rank"]) not in best or float(r["dist_list_water"]) < float(best[int(r["list_rank"])]["dist_list_water"])):
            best[int(r["list_rank"])] = r
    cols = ("water_9SMI_only", "subunit_at_9SMI", "arm_core_at_9SMI", "network_class_at_9SMI", "joins_titratable_at_9SMI")
    n = 0
    for r in A_rows:
        b = best.get(int(r["rank"]))
        want = ("",) * 5 if b is None else (b["water_9SMI"], b["subunit"], b["arm_core"], b["network_class"], b["joins_titratable"])
        n += tuple(str(r[c]) for c in cols) != tuple(str(v) for v in want)
    return [f"{n:,} new waters whose columns at 9SMI's position are not those of the 9SMI-only water they find"] if n else []


def c_tables(X_, O):
    J, T = O["J"], tables_of(O["A"], O["B"])
    got = {"sets": J["sets"], "regions": J["regions"], "network": J["network"], "nearest_atom_not_protein": J["nearest_atom_not_protein"], "example_rank": J["example_rank"],
           "subunits": {s["chain"]: s for s in J["subunits"]}, "by_evidence": J.get("by_evidence", {}), "by_tier": J.get("by_tier", {})}
    bad = diff_counts({k: v for k, v in T.items() if k != "subunits"}, got)
    bad += diff_counts(T["subunits"], got["subunits"], "subunits")
    bad += [f"subunits/{s['chain']}: counts in the page, no water in the tables" for s in J["subunits"] if s["chain"] not in T["subunits"] and (s["n"] or s["only"])]
    bad += diff_counts(pairs_of(O["A"], O["B"]), J["pairs"], "pairs") + pair_columns(O["A"], O["B"])
    bad += diff_counts(disagree_of(J, O["A"], O["B"]), J.get("carry_disagrees", {}), "carry_disagrees")
    if expectations(J) != J["expectations"]:
        bad.append("the verdicts stored are not those the stored counts give")
    return bad


def c_states(X_, O):
    """the titles as the gemmi library reads them; the moved C-alpha atoms by the check's own pairing and fit; the split of the ND subunits from the subunit rows"""
    bad, J, a = [], O["J"], X_["a"]
    for pid, path in zip((a.target, a.ref_name), X_["paths"]):
        t = title2(path)
        bad += [f"title of {pid}: {J['titles'].get(pid)!r} in the page, {t!r} in the file"] if " ".join(J["titles"].get(pid, "").split()).upper() != t.upper() else []
    F, sub = X_["fits2"], {s["chain"]: s for s in J["subunits"]}
    off = [f"chain {c}: {sub[c]['ca_moved'] if c in sub else None} of {sub[c]['ca'] if c in sub else None} C-alpha atoms moved in the page, {f['unpaired'] + f['far']} of {f['ca']} by the check's own fit"
           for c, f in F.items() if c not in sub or sub[c]["ca"] != f["ca"] or abs(sub[c]["ca_moved"] - f["unpaired"] - f["far"]) > CA_TOL]
    off += [f"chain {s['chain']}: C-alpha atoms in the page, none in the file" for s in J["subunits"] if s["ca"] and s["chain"] not in F]
    bad += off[:3] + ([f"and {len(off) - 3} more chains"] if len(off) > 3 else [])
    whole = 100.0 * sum(s["ca_moved"] for s in J["subunits"]) / max(sum(s["ca"] for s in J["subunits"]), 1)
    nd = [s for s in J["subunits"] if s["chain"] in ND_7R44]
    more = [s for s in nd if s["ca"] and 100.0 * s["ca_moved"] / s["ca"] > whole]
    less = [s for s in nd if s not in more]
    want = {"cut": FIT_CUT2, "whole_pct": round(whole, 2), "more": [ND_7R44[s["chain"]] for s in more], "less": [ND_7R44[s["chain"]] for s in less],
            **{k: {f: sum(s[f] for s in v) for f in ("ca", "ca_moved", "n", "comparable", "on")} for k, v in (("more_counts", more), ("less_counts", less))}}
    return bad + diff_counts(want, J["moved"], "moved")


def c_merged(X_, O):
    """Table 4 by the second implementation: the sets the CSV files mark, and every random set with the number and the seed the page gives"""
    S, net, M = X_["S"], X_["net2"], O["J"]["merged"]
    qa, qb = S["xyz"][S["new"]], S["only_xyz"]
    if len(O["A"]) != len(qa) or len(O["B"]) != len(qb):
        return ["the tables do not have the points' number of rows"]
    conf = np.array([r["in_9SMI"] == "on" for r in O["A"]], bool)
    found = np.array([int(r["found_by_list"]) == 1 for r in O["B"]], bool)
    ranks = np.array(sorted({int(r["list_rank"]) for r in O["B"] if int(r["found_by_list"])}), int)
    want = {"confirmed new waters": [int(conf.sum())] + net.merged(qa[conf]), "9SMI-only waters found by the list, at 9SMI's positions": [int(found.sum())] + net.merged(qb[found]),
            "the list's waters that find them, at the list's positions": [len(ranks)] + net.merged(S["xyz"][ranks - 1]),
            "9SMI-only waters not found, at 9SMI's positions": [int((~found).sum())] + net.merged(qb[~found])}
    n_conf = int(conf.sum())
    for j, m in enumerate(S["matched"]):
        pick = np.sort(np.random.default_rng([S["seed"], j, 11]).choice(len(m["xyz"]), min(n_conf, len(m["xyz"])), replace=False))
        want[f"matched points {j + 1}, same number"] = [len(pick)] + net.merged(m["xyz"][pick])
    for name, key in ((SAME, "same"), (NOWAT, "nowat")):
        for j, pts in enumerate(X_["draws"][key]):
            want[f"{name} {j + 1}, same number"] = [len(pts)] + net.merged(pts)
    bad = [f"{k}: {M.get(k)} in the page, {v} by the second implementation" for k, v in want.items() if M.get(k) != v]
    return bad + [f"{k}: a row of the page the check does not count" for k in M if k not in want]


def spaced(pts, r):
    """no two points closer than r"""
    return len(cKDTree(pts).query_pairs(r - 1e-9)) == 0


def c_floors(X_, O):
    """the random sets are what the page says they are, and their rows are counted again by the second implementation"""
    bad, S, R, D, J = [], X_["S"], X_["R"], X_["D"], O["J"]
    T, N, Rg = X_["trees"], J["network"], J["regions"]
    xyz = D["L"]["xyz"]
    dw = T["wat"].query(xyz)[0]
    new_grid = np.flatnonzero(dw > MIN_SEP)
    # the stored waters are single precision: a grid point exactly 2.4 A from a water can fall on either side. Everywhere else the script's pool must be every new point
    odd = np.setxor1d(new_grid, S["new_grid"])
    if len(odd) and np.abs(dw[odd] - MIN_SEP).max() > 1e-3:
        bad.append(f"the pool of new cavity points differs from the file's in {len(odd):,} points away from the {MIN_SEP} A limit")
    d_atom = T["heavy"].query(xyz)[0]
    target = d_atom[S["idx"][S["new"]]]
    nwp = {"new waters": round(100 * float((target < MZ.NEAR_WALL).mean()), 1)}
    for j, m in enumerate(S["matched"]):
        again = MZ.matched_points(xyz, S["new_grid"], d_atom, target, np.random.default_rng([S["seed"], j, 7]))
        if len(again) != len(m["idx"]) or (again != m["idx"]).any():
            bad.append(f"matched points {j + 1} are not a draw from every new cavity point")
        if (dw[m["idx"]] <= MIN_SEP - 1e-3).any() or not spaced(m["xyz"], MIN_SEP):
            bad.append(f"matched points {j + 1} hold points that are not new or not {MIN_SEP} A apart")
        nwp[f"matched points {j + 1}"] = round(100 * float((d_atom[m["idx"]] < MZ.NEAR_WALL).mean()), 1)
        if abs(nwp[f"matched points {j + 1}"] - nwp["new waters"]) > 1.0:
            bad.append(f"matched points {j + 1} are not as far from the nearest atom as the new waters")
        bad += [x for r, mm in regions2(arm2(X_, m["xyz"])) for x in diff_counts(states2(m["state"], mm), Rg[r][f"matched points {j + 1}"], f"regions/{r}/matched points {j + 1}")]
        bad += diff_counts(rows2(X_, m["xyz"]), N[f"matched points {j + 1}"], f"matched points {j + 1}")
        bad += sane(X_, m["xyz"], m["state"], f"matched points {j + 1}") + agree(X_, m["xyz"], m["state"], f"matched points {j + 1}")
    bad += diff_counts(nwp, J["near_wall_pct"], "near_wall_pct")
    # the same-surroundings draws: free new cavity points, 2.4 A apart, the region and surroundings of the waters whose places they take; their rows by the second implementation
    q_new = S["xyz"][S["new"]]
    cm = S["state"][S["new"]] == 0
    feat = lambda q, fast=True: [(int(a_),) + s_[3] for a_, s_ in zip(arm2(X_, q), surr_fast(X_, q) if fast else surr2(R, q))]  # noqa: E731
    cut_ = lambda rows, keep: sorted(tuple(v for v, k in zip(r, keep) if k) for r in rows)  # noqa: E731
    conf_f, new_f = feat(q_new[cm]), feat(q_new)
    if feat(q_new[cm][:200], fast=False) != conf_f[:200]:
        bad.append("the check's two ways of counting surroundings disagree")
    lt, ct = cKDTree(X_["pub"]), cKDTree(X_["pub"][S["new"]][cm])   # the published list's printed positions
    pool = []
    for name, key, block, keep, tgt in ((SAME, "same", "same_surroundings", (1, 1, 1, 1, 1), conf_f), (NOWAT, "nowat", "nowat", (1, 1, 1, 1, 0), conf_f), (LIKE, "like", "like", (1, 1, 1, 1, 1), new_f)):
        want_on = ["region"] + [k for k, v in zip(W.FEAT, keep[1:]) if v]
        if J[block]["matched_on"] != want_on or J[block]["draws"] != len(X_["draws"][key]):
            bad.append(f"{name}: matched on {J[block]['matched_on']} in {J[block]['draws']} draws, the page's words say {want_on}")
        for j, pts in enumerate(X_["draws"][key]):
            tag = f"{name} {j + 1}"
            if T["wat"].query(pts)[0].min() <= MIN_SEP or T["heavy"].query(pts)[0].min() < MIN_SEP - 1e-6 or not spaced(pts, MIN_SEP):
                bad.append(f"{tag} hold points that are not free new cavity points {MIN_SEP} A apart")
            empty = len(tgt) - len(pts)
            if J[block]["places_left_empty"][j] != empty or (not empty and cut_(feat(pts), keep) != cut_(tgt, keep)):
                bad.append(f"{tag} do not have the region and surroundings of the waters whose places they take ({empty} places empty)")
            if j == 0 and feat(pts, fast=False) != feat(pts):
                bad.append(f"{tag}: the check's two ways of counting surroundings disagree")
            if key == "like":
                d_ = S["like"][j]
                if len(d_["xyz"]) != len(pts) or np.abs(d_["xyz"] - pts).max() > 1e-9:
                    bad.append(f"{tag} are not the draw the page describes")
                    continue
                near, tie = lt.query(pts)[0] <= GRID2, np.abs(lt.query(pts)[0] - 1.0) <= GRID2 - 1.0
                for r, mm in regions2(arm2(X_, pts)):
                    bad += diff_counts({**states2(d_["state"], mm), "near_list": int((mm & near).sum()), "near_tie": int((mm & tie).sum()), "away": states2(d_["state"], mm & ~near)},
                                       Rg[r][tag], f"regions/{r}/{tag}")
                bad += sane(X_, pts, d_["state"], tag) + agree(X_, pts, d_["state"], tag)
            else:
                bad += diff_counts(rows2(X_, pts), N[tag], tag)
                if key == "same":
                    st = S["carry"](pts)[0]
                    bad += diff_counts({"n": len(pts), "within 1 A of a confirmed new water": int((ct.query(pts)[0] <= GRID2).sum()),
                                        "within 1 A of a water of the list": int((lt.query(pts)[0] <= GRID2).sum()), "comparable": int((st != 3).sum()), "on": int((st == 0).sum()),
                                        "exactly 1 A from a water of the list": int((np.abs(lt.query(pts)[0] - 1.0) <= GRID2 - 1.0).sum())},
                                       J[block]["overlap"][j], f"{tag}/overlap")
                    bad += sane(X_, pts, st, tag) if j < 3 else []
                    pool.append((pts, st))
    if pool:
        bad += agree(X_, np.concatenate([p_ for p_, _ in pool]), np.concatenate([s_ for _, s_ in pool]), f"{SAME}, all draws together")
    return bad


def c_surr(X_, O):
    """the surroundings columns of Table 3 for every row of waters and every region, counted by plain distances (the deposited waters' row: line 4; the random rows: line 8)"""
    S, R, N = X_["S"], X_["R"], O["J"]["network"]
    qa, qb = S["xyz"][S["new"]], S["only_xyz"]
    if len(O["A"]) != len(qa) or len(O["B"]) != len(qb):
        return ["the tables do not have the points' number of rows"]
    sa, sb = (np.array([s_[:3] for s_ in surr2(R, q)], int).reshape(-1, 3) for q in (qa, qb))
    ra, rb = dict(regions2(arm2(X_, qa))), dict(regions2(arm2(X_, qb)))
    st, ne = np.array([r["in_9SMI"] for r in O["A"]]), np.array([r["evidence_before"] == NEITHER for r in O["A"]], bool)
    found = np.array([int(r["found_by_list"]) == 1 for r in O["B"]], bool)
    rows = {"confirmed new waters": (sa, ra, st == "on"), "confirmed, no evidence before": (sa, ra, (st == "on") & ne), "new waters beside a 9SMI water": (sa, ra, st == "beside"),
            "new waters with no 9SMI water": (sa, ra, st == "none"), "new waters, not comparable": (sa, ra, st == STATE[3]),
            "9SMI-only waters found by the list": (sb, rb, found), "9SMI-only waters not found": (sb, rb, ~found)}
    bad = []
    for k, (s_, reg, m) in rows.items():
        for r, mr in reg.items():
            got, cnt = [N[k][r][c] for c in SURR], [int(v) for v in s_[m & mr].sum(0)]
            bad += [f"{k} / {r}: {got} in the page, {cnt} by plain distances"] if got != cnt else []
    return bad


def pymol_load(a, folder, J):
    """the viewer script run line by line in this process, the deposited model read from disk"""
    from pymol import cmd
    t = J["target"]
    text = O_pml = open(os.path.join(folder, f"{t}_where.pml")).read()
    text = text.replace(f"fetch {t}, deposited, async=0", f"load {os.path.abspath(os.path.join(a.ci_dir, t + '.pdb'))}, deposited").replace(f"load {t}_where.pdb", f"load {os.path.abspath(folder)}{os.sep}{t}_where.pdb")
    if text == O_pml:
        return None, text
    cmd.reinitialize()
    cmd.feedback("disable", "all", "everything")
    for ln in text.splitlines():
        if ln.strip() and not ln.strip().startswith("#"):
            cmd.do(ln.strip())
    return cmd, text


def c_viewer(X_, O):
    bad, J, a = [], O["J"], X_["a"]
    v = [(ln[21], int(ln[22:26]), float(ln[30:38]), float(ln[38:46]), float(ln[46:54]), ln[54:60], ln[60:66]) for ln in O[f"{J['target']}_where.pdb"].splitlines() if ln.startswith("HETATM")]
    # straight from the two tables: a confirmed new water at the list's position under its rank, a 9SMI-only water at its position carried into 7R44
    w = sorted([("2" if r["evidence_before"] == NEITHER else "1", int(r["rank"]), float(r["x"]), float(r["y"]), float(r["z"]), f"{float(r['order_score']):6.2f}", f"{float(r['dist_9SMI_water']):6.2f}")
                for r in O["A"] if r["in_9SMI"] == "on"]
               + [("3" if int(r["found_by_list"]) else "4", int(r["viewer_resnum"]), float(r["x"]), float(r["y"]), float(r["z"]), f"{1.0:6.2f}", f"{min(float(r['dist_list_water']), 99.99):6.2f}") for r in O["B"]])
    if len(v) != len(w) or [t[:2] for t in v] != [t[:2] for t in w] or np.abs(np.array([t[2:5] for t in v]) - np.array([t[2:5] for t in w])).max() > 6e-4:
        bad.append("the viewer file's waters are not the tables' waters at the tables' positions")
    elif [t[5:] for t in v] != [t[5:] for t in w]:
        bad.append("the viewer file's occupancy or B column is not the tables' score or distance")
    if v and X_["trees"]["heavy"].query(np.array([t[2:5] for t in v]))[0].min() < X.CLASH - 0.01:
        bad.append(f"the viewer file holds waters closer than {X.CLASH:g} A to an atom of {J['target']}: not in its frame")
    n1 = sum(str(r["viewer_chain"]) != ("" if r["in_9SMI"] != "on" else "2" if r["evidence_before"] == NEITHER else "1") or str(r["viewer_resnum"]) != (r["rank"] if r["in_9SMI"] == "on" else "") for r in O["A"])
    n2 = sum(str(r["viewer_chain"]) != ("3" if int(r["found_by_list"]) else "4") for r in O["B"]) + (sorted(int(r["viewer_resnum"]) for r in O["B"]) != list(range(1, len(O["B"]) + 1)))
    bad += [f"{n1 + n2:,} rows of the tables with another viewer chain or number than their state gives"] if n1 + n2 else []
    S_ = J["sets"]
    want = {"1": S_["on"] - S_["on_no_evidence"], "2": S_["on_no_evidence"], "3": S_["only_found"], "4": S_["only"] - S_["only_found"]}
    cmd, text = pymol_load(a, X_["folder"], J)
    if cmd is None:
        return bad + ["the viewer script does not fetch the model and load the viewer file under the names expected"]
    if OBJ not in cmd.get_object_list() or "deposited" not in cmd.get_object_list():
        return bad + [f"PyMOL: the script leaves the objects {cmd.get_object_list()}, not deposited and {OBJ}"]
    got = {c: cmd.count_atoms(f"{OBJ} and chain {c}") for c in CHAIN}
    bad += [f"PyMOL: atoms by chain {got}, the page's sets {want}"] if got != want else []
    seen = {}
    for c in CHAIN:
        col = set()
        cmd.iterate(f"{OBJ} and chain {c}", "col.add(color)", space={"col": col})
        seen[c] = col
        if col != {cmd.get_color_index(COLOR[c])}:
            bad.append(f"PyMOL: chain {c} is not {COLOR[c]}")
    # added on the third review: each legend line `# chain (colour) = what it shows` against the colour command of that chain, both read here from the script's text,
    # against the colour PyMOL gave the chain and against the words the check holds for it; the chain colours on the page likewise
    col_cmd = {m_.group(2): m_.group(1) for m_ in re.finditer(r"^color (\w+), (?:\w+) and chain (\w+)[ \t]*$", text, re.M)}
    legend = {m_.group(1): (m_.group(2), m_.group(3)) for m_ in re.finditer(r"^# (\w+) \((\w+)\) = (.*)$", text, re.M)}
    for c in ("1", "2", "3", "4"):
        if c not in legend or c not in col_cmd:
            bad.append(f"PyMOL: the script has no legend line or no colour command for chain {c}")
            continue
        if legend[c][0] != col_cmd[c] or seen.get(c) != {cmd.get_color_index(legend[c][0])}:
            bad.append(f"PyMOL: the legend calls chain {c} {legend[c][0]}; its colour command says {col_cmd[c]}")
        if any(w_ not in legend[c][1] for w_ in LEGEND2[c]):
            bad.append(f"PyMOL: the legend of chain {c} does not say {' ... '.join(LEGEND2[c])}: {legend[c][1][:80]}")
        k_ = O["where.md"].find(f"Chain {c} ({col_cmd[c]}): ")
        if k_ < 0 or any(w_ not in O["where.md"][k_:].split(". ")[0] for w_ in LEGEND2[c]):
            bad.append(f"the page's line on the viewer file does not give chain {c} the colour of its colour command ({col_cmd[c]}) with the words {' ... '.join(LEGEND2[c])}")
    core = cmd.count_atoms("arm_core and name CA")
    # every residue with a C-alpha atom, the formyl-methionine at the start of each ND chain (a HETATM record) included
    n_ca = int(((X_["R"]["name"] == "CA") & (X_["R"]["el"] == "C") & np.isin(X_["R"]["chain"], list(ND_7R44))).sum())
    bad += [f"PyMOL: selection arm_core holds {core:,} C-alpha atoms, the seven ND chains {n_ca:,}"] if core != n_ca else []
    if any(";" in ln for ln in text.splitlines() if ln.lstrip().startswith("#")):
        bad.append("PyMOL: a comment line of the script holds a semicolon, and PyMOL runs what follows one")
    k = J["example_rank"]
    if f"resi {k}," not in text or cmd.count_atoms(f"{OBJ} and chain 1+2 and resi {k}") != 1:
        bad.append(f"PyMOL: the example water of the script (rank {k}) is not one water of chains 1 and 2")
    with tempfile.TemporaryDirectory() as d:  # and as a file, the way a user runs it
        f = os.path.join(d, "where.pml")
        open(f, "w").write(text)
        r = subprocess.run([sys.executable, "-m", "pymol", "-cq", f], capture_output=True, text=True, timeout=900)
    head = {ln.strip() for ln in open(os.path.join(a.ci_dir, J["target"] + ".pdb")) if ln[:6] in ("HEADER", "TITLE ", "COMPND")}
    msg = [ln.strip() for ln in (r.stdout + "\n" + r.stderr).splitlines() if ln.strip() not in head and re.search(r"error|traceback|malformed|invalid|unknown|unrecognized", ln, re.I)]
    return bad + [f"PyMOL message: {m}" for m in msg[:3]] + ([f"PyMOL exit code {r.returncode}"] if r.returncode else [])


def c_page(X_, O):
    """every file is what its own numbers and rows give: nothing typed over"""
    F = files(O["J"], O["A"], O["B"])
    return [f"{f} is not what the stored counts and rows give" for f in FILES if f != "where.json" and F[f] != O[f]]


def c_fresh(X_, O):
    return [f"{f} differs from the file made again from the inputs" for f in FILES if X_["fresh"][f] != O[f]]


def c_same_waters(X_, O):
    D, R, Rr, bad = X_["D"], X_["R"], X_["Rref"], []
    for name, x in (("the wire script's view", D["P"]["wx"]), ("the carry's view", D["A"]["water"])):
        if len(x) != int(R["water_O"].sum()) or np.abs(x - R["xyz"][R["water_O"]]).max() > 1e-6:
            bad.append(f"{name} does not hold the deposited waters of the file")
    for name, x in (("the labels", D["ref_xyz"]), ("the carry's view", D["B"]["water"])):
        if len(x) != int(Rr["water_O"].sum()) or np.abs(x - Rr["xyz"][Rr["water_O"]]).max() > 1e-6:
            bad.append(f"9SMI: {name} do not hold the waters of the file")
    return bad


def atom_line(n, name, res, ch, num, x, y, z, rec="ATOM", el=None):
    return f"{rec:<6s}{n:5d} {name:^4s} {res:>3s} {ch}{num:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {(el or name[0]):>2s}"


def made_up_counts(apart, joins, merged, same_apart, same_joins, same_merged_, matched_apart=(5, 4), matched_merged=((10, 5, 6, 0), (10, 5, 3, 0)), on=(1, 2), like=((2, 1), (4, 3)), matched_on=(1, 3)):
    """a page's counts with known answers: ten points in every row"""
    net = lambda ap, jn=0: {r: {"n": 10, "apart": ap, "one group": 10 - ap - jn, "joins 2+ groups": jn, "joins titratable residues": 0} for r in (ALL, ARM)}  # noqa: E731
    st = lambda k: {"n": 20, "comparable": 10, "on": k, "beside": 0, "none": 10 - k}  # noqa: E731
    J = {"target": "AAAA", "ref": "BBBB", "settings": {"draws": 2}, "same_surroundings": {"draws": 2}, "like": {"draws": 2},
         "regions": {r: {"new waters": st(k), "matched points 1": st(matched_on[0]), "matched points 2": st(matched_on[1]),
                         **{f"{LIKE} {j + 1}": {**st(v[0]), "near_list": 5, "near_tie": 1, "away": {**st(v[1]), "n": 15}} for j, v in enumerate(like)}} for r, k in ((ARM, on[0]), (REST, on[1]), (ALL, on[0] + on[1]))},
         "network": {"confirmed new waters": net(apart, joins), "new waters with no 9SMI water": net(9, 1), "matched points 1": net(matched_apart[0]), "matched points 2": net(matched_apart[1]),
                     "9SMI-only waters found by the list": net(5), "9SMI-only waters not found": net(5),
                     **{f"{SAME} {j + 1}": net(a_, j_) for j, (a_, j_) in enumerate(zip(same_apart, same_joins))}},
         "merged": {"confirmed new waters": list(merged), "matched points 1, same number": list(matched_merged[0]), "matched points 2, same number": list(matched_merged[1]),
                    **{f"{SAME} {j + 1}, same number": list(v) for j, v in enumerate(same_merged_)}},
         "pairs": {"finders": {FINDER[0]: 7}, "found 9SMI-only waters": 9}}
    J["regions"][ALL]["new waters"]["comparable"] = 20
    return J


def c_made_up(X_=None, O=None):
    """cases with a known answer, for both implementations and for the words"""
    bad = []
    lines = [atom_line(1, "CG", "ASP", "A", 1, -1.2, 0, 0, el="C"), atom_line(2, "OD1", "ASP", "A", 1, 0, 0, 0), atom_line(3, "OE1", "GLU", "A", 5, 6, 0, 0),
             atom_line(4, "NZ", "LYS", "B", 9, 20, 0, 0), atom_line(5, "O", "HOH", "W", 1, 9, 0, 0, rec="HETATM")]
    q = np.array([[3.0, 0, 0], [12.0, 0, 0], [30.0, 0, 0], [17.0, 0, 0]])
    chain = np.array([[12.0, 0, 0], [14.6, 0, 0], [17.2, 0, 0]])
    want_k = [(2, 2, 2), (1, 1, 1), (0, 0, 0), (1, 1, 1)]   # links, groups, groups with a titratable residue
    want_m = {"one water between Asp and Glu": (q[:1], [1, 1, 1]), "one water beside the deposited water": (q[1:2], [0, 0, 0]), "three waters from the deposited water to Lys": (chain, [1, 1, 0])}
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "made_up.pdb")
        open(f, "w").write("TITLE     A MADE-UP ENZYME,\nTITLE    2 SECOND LINE\n" + "\n".join(lines) + "\nEND\n")
        s, R = C.read_structure(f), raw_atoms(f)
        t1 = title(f)
    bad += [f"title: {t1!r}"] if t1 != "A MADE-UP ENZYME, SECOND LINE" else []
    P = {"s": s, "xyz": s["xyz"].astype(float), "isatom": np.array([ln.startswith("ATOM") for ln in s["lines"]]), "nd": {"A": "ND1"}, "wlabel": ["W:HOH1:O"]}
    T_ = W.titratable(P, W.TITR)
    n1, n2 = W.Net(T_, P["xyz"][s["water_O"]], W.R_LINK), Net2(R, R_LINK2, {"A"})
    k1 = [(len(l_),) + tuple(int(v) for v in n1.klass(l_)[:2]) for l_ in n1.links(q)]
    k2 = [tuple(int(v) for v in k) for k in n2.klass(q)]
    bad += [f"made-up points: wires.py finds {k1}, expected {want_k}"] if k1 != want_k else []
    bad += [f"made-up points: the second implementation finds {k2}, expected {want_k}"] if k2 != want_k else []
    for name, (pts, w) in want_m.items():
        g1, g2 = [int(v) for v in n1.merged(pts, T_["arm"])], n2.merged(pts)
        bad += [f"{name}: wires.py {g1}, expected {w}"] if g1 != w else []
        bad += [f"{name}: the second implementation {g2}, expected {w}"] if g2 != w else []
    # names and distances of the links; the deposited water left out (it then links nothing: apart)
    lt1, lt2 = link_text(P, n1, n1.links(q)[0]), "; ".join(f"{n2.label(k)} {d_:.2f}" for k, d_ in sorted(n2.links(q[:1])[0].items(), key=lambda t: t[1]))
    bad += [f"link names: {lt1!r} and {lt2!r}"] if not lt1 == lt2 == "A:ASP1 3.00; A:GLU5 3.00" else []
    # a deposited water left out: Asp - water 1 - water 2 - Glu in a row. Without water 1 its place joins the Asp and the group of water 2 and Glu; with it, all is one group
    row = [atom_line(1, "OD1", "ASP", "A", 1, 0, 0, 0), atom_line(2, "O", "HOH", "W", 1, 3, 0, 0, rec="HETATM"), atom_line(3, "O", "HOH", "W", 2, 6, 0, 0, rec="HETATM"), atom_line(4, "OE1", "GLU", "A", 5, 9, 0, 0)]
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "row.pdb")
        open(f, "w").write("\n".join(row) + "\nEND\n")
        s3, R3 = C.read_structure(f), raw_atoms(f)
    P3 = {"s": s3, "xyz": s3["xyz"].astype(float), "isatom": np.array([ln.startswith("ATOM") for ln in s3["lines"]]), "nd": {"A": "ND1"}}
    m1, m2 = W.Net(W.titratable(P3, W.TITR), P3["xyz"][s3["water_O"]], W.R_LINK), Net2(R3, R_LINK2, {"A"})
    lo = [[int(v) for v in m1.left_out(0)[:2]], [int(v) for v in m2.left_out(0)], [int(v) for v in m1.klass(m1.links(m1.wx[0])[0])[:2]]]
    bad += [f"a deposited water left out, and not left out: {lo}"] if lo != [[2, 2], [2, 2, 2], [1, 1]] else []
    lk = links_of("M:ARG91 3.10; W:HOH701:O 2.80", {"M": "ND4", "W": "ND4"})
    bad += [f"links_of: {lk!r}"] if lk != "ND4:ARG91, water ND4:701" or links_of("M:ARG91 3.10") != "M:ARG91" else []
    st = [int(v) for v in state_of(np.array([True, True, True, False, True]), np.array([0.4, 1.0, 2.4, 0.2, 2.41]))]
    bad += [f"state_of: {st}"] if st != [0, 0, 1, 3, 2] else []
    words = [verdict(True), verdict(False), side(5, [1, 2]), side(0, [1, 2]), side(1.5, [1, 2]), side(2, [1, 2]), side_n(1.5, [1, 2, 3]), side_n(5, [1, 2])]
    bad += [f"words: {words}"] if words != ["holds", "does not hold", "above every draw", "below every draw", "inside the draws' range", "inside the draws' range",
                                            "inside the draws' range, above 1 of 3", "above every draw"] else []
    names = [short_name("NADH DEHYDROGENASE [UBIQUINONE] IRON-SULFUR PROTEIN 2, MITOCHONDRIAL"), short_name("NADH DEHYDROGENASE [UBIQUINONE] 1 BETA SUBCOMPLEX SUBUNIT 10"),
             short_name("NADH-UBIQUINONE OXIDOREDUCTASE 75 KDA SUBUNIT, MITOCHONDRIAL"), short_name("x", "ND4L"), short_name("SOMETHING ELSE")]
    bad += [f"short names: {names}"] if names != ["NDUFS2", "NDUFB10", "NDUFS1", "ND4L", "SOMETHING ELSE"] else []
    # added on the third review: every rule of the short names, with the molecule names of the header and a typed-out answer each
    rules = {"NADH DEHYDROGENASE [UBIQUINONE] IRON-SULFUR PROTEIN 7, MITOCHONDRIAL": "NDUFS7", "NADH DEHYDROGENASE [UBIQUINONE] FLAVOPROTEIN 3, MITOCHONDRIAL": "NDUFV3",
             "NADH-UBIQUINONE OXIDOREDUCTASE 75 KDA SUBUNIT, MITOCHONDRIAL": "NDUFS1", "NADH DEHYDROGENASE [UBIQUINONE] 1 ALPHA SUBCOMPLEX SUBUNIT 9, MITOCHONDRIAL": "NDUFA9",
             "NADH DEHYDROGENASE [UBIQUINONE] 1 ALPHA SUBCOMPLEX SUBUNIT 13": "NDUFA13", "NADH DEHYDROGENASE [UBIQUINONE] 1 BETA SUBCOMPLEX SUBUNIT 11, MITOCHONDRIAL": "NDUFB11",
             "NADH DEHYDROGENASE [UBIQUINONE] 1 SUBUNIT C2": "NDUFC2", "ACYL CARRIER PROTEIN, MITOCHONDRIAL": "NDUFAB1", "Nadh dehydrogenase [ubiquinone] flavoprotein 1, mitochondrial": "NDUFV1"}
    got = {m_: short_name(m_) for m_ in rules}
    bad += [f"short names by rule: {[(m_, got[m_]) for m_ in rules if got[m_] != rules[m_]][:3]}"] if got != rules else []
    bad += [f"short names: {len(SHORT)} rules, the made-up cases cover 7"] if len(SHORT) != 7 else []
    # the sentences added on the third review, on made-up counts with typed-out answers
    cnt = lambda c_, o_: {"comparable": c_, "on": o_}  # noqa: E731
    Jm = {"ref": "BBBB", "target": "AAAA", "expectations": {"E1": {"verdict": "holds"}},
          "by_evidence": {ARM: {"no evidence": cnt(30, 3), "evidence": cnt(10, 6)}, REST: {"no evidence": cnt(10, 1), "evidence": cnt(10, 9)}, ALL: {"no evidence": cnt(40, 4), "evidence": cnt(20, 15)}},
          "floors_no_evidence": {"random points": [cnt(100, 3), cnt(100, 5)], "random order": [cnt(50, 5), cnt(50, 6)]},
          "by_tier": {ARM: {"A": cnt(10, 5), "B": cnt(30, 3)}, REST: {"A": cnt(20, 20), "B": cnt(10, 0)}},
          "pairs": {"finders": {FINDER[1]: 1, FINDER[2]: 0, FINDER[3]: 1}, "found 9SMI-only waters": 9}, "moved": {"more": ["ND1", "ND6"]},
          "carry_disagrees": {"n": 2, "ranks": [7, 1200], "dist_list_water": [0.5, 0.9], "in_the_subunits_that_moved_more": 1}}
    ne_t, tl, dt = no_evidence_text(Jm), tier_lines(Jm), disagree_text(Jm)
    want_ne = ("The core holds more waters with no evidence: 30 of its 40 comparable new waters (75%), against 10 of 20 (50%) in the rest. Of the waters with no evidence 10.0% (3 of 30) are confirmed in the core "
               "and 10.0% (1 of 10) in the rest; of the waters with evidence 60.0% (6 of 10) and 90.0% (9 of 10). With the rest's two shares confirmed and the core's own numbers of waters, the 33% would be 25%: "
               "the number of waters with no evidence, not a higher share of them confirmed, accounts for 64% of the difference between the 10% and the 33%. In the whole complex 10.0% (4 of 40) of the "
               "waters with no evidence are confirmed. The BBBB page's two floors for such waters, whole complex, 2 draws each: random cavity points with no evidence 3.0-5.0%, "
               "waters with no evidence placed in a random order 10.0-12.0%. No floor by region was drawn")
    bad += [f"the waters with no evidence on made-up counts: {ne_t!r}"] if not ne_t.startswith(want_ne) else []
    Jn = {**Jm, "by_evidence": {**Jm["by_evidence"], ARM: Jm["by_evidence"][REST], REST: Jm["by_evidence"][ARM]}}
    bad += [f"the waters with no evidence, regions exchanged: {no_evidence_text(Jn)[:60]!r}"] if not no_evidence_text(Jn).startswith("The core holds no more waters with no evidence: 10 of its 20") else []
    want_tl = ["| A | 5 of 10 (50.0%) | 20 of 20 (100.0%) |", "| B | 3 of 30 (10.0%) | 0 of 10 (0.0%) |", "| all tiers | 8 of 40 (20.0%) | 20 of 30 (66.7%) |",
               "| tier B among the region's comparable new waters | 30 of 40 (75.0%) | 10 of 30 (33.3%) |", "| all tiers, at the core's mix of tiers | 20.0% | 25.0% |"]
    want_note = ("the rest would then be confirmed at 25.0%, not 66.7%, so the mix of tiers accounts for 89% of the difference to the core's 20.0%. The core's share is the lower one in 1 of the 2 tiers. "
                 "E1 holds as written; this table does not change its verdict.")
    bad += [f"E1 by tier on made-up counts: {tl}"] if tl[0] != TIER_TITLE2 or tl[4:9] != want_tl or want_note not in tl[10] else []
    want_dt = ("For 2 of the 9 found BBBB-only waters the two directions of the carry disagree: the BBBB water, carried into AAAA, lies within 1 A of a new water of the list (0.50-0.90 A), but that new water, "
               "carried into BBBB, is beside a BBBB water (1), has none within 2.4 A (0) or cannot be compared (1). For 1 of the 2 the new water lies in ND1 or ND6, the ND subunits that the two-states line "
               "of the short answer names. Ranks of these new waters: 7, 1,200.")
    none_dt = disagree_text({**Jm, "carry_disagrees": {"n": 0, "ranks": [], "dist_list_water": [], "in_the_subunits_that_moved_more": 0}})
    bad += [f"the carry sentence on made-up counts: {dt!r}, {none_dt!r}"] if dt != want_dt or none_dt != "Every new water of the list that finds a BBBB-only water is itself confirmed: the two directions of the carry agree." else []
    nums = [round(at_mix({"A": cnt(10, 5), "B": cnt(30, 3)}, {"A": cnt(20, 20), "B": cnt(10, 0)}), 3), round(none_at_mix(Jm["by_evidence"][ARM], Jm["by_evidence"][REST]), 3), round(part_of(43.0, 29.0, 49.0), 3),
            round(w_mix({"A": 10, "B": 30}, {"A": [{"in_9SMI": "on"}] * 4, "B": [{"in_9SMI": "none"}] * 3}), 3), any_of(["ND1"]), any_of(["ND1", "ND3", "ND6"]), w_or(["ND1", "ND3", "ND6"]), w_or(["ND2"])]
    bad += [f"the mix of classes on made-up counts: {nums}"] if nums != [25.0, 25.0, 70.0, 25.0, "ND1", "ND1, ND3 or ND6", "ND1, ND3 or ND6", "ND2"] or not math.isnan(part_of(1.0, 2.0, 2.0)) else []
    oc = others_changed(" M water_ab/results_cionly/missed/missed.md\n?? water_ab/results_cionly/where/where.md\n M water_ab/scripts/where.py\nR  a -> water_ab/results_cionly/wires/x.csv\n")
    bad += [f"others_changed: {oc}"] if oc != ["water_ab/results_cionly/missed/missed.md", "water_ab/results_cionly/wires/x.csv"] else []
    # the expectations as written: two sets of counts with opposite answers for E3, E4 and E5 (E5 by the column of the titratable groups, in every draw)
    J1 = made_up_counts(apart=4, joins=3, merged=(10, 9, 7, 1), same_apart=(5, 3), same_joins=(2, 4), same_merged_=((10, 9, 6, 0), (10, 9, 9, 0)))
    J2 = made_up_counts(apart=3, joins=1, merged=(10, 9, 5, 1), same_apart=(5, 4), same_joins=(0, 0), same_merged_=((10, 9, 3, 0), (10, 9, 4, 0)), on=(3, 2))
    J2["network"]["9SMI-only waters found by the list"][ALL]["apart"] = 4
    got = [[e["verdict"] for e in expectations(J_).values()] for J_ in (J1, J2)]
    bad += [f"expectations on made-up counts: {got}"] if got != [["holds", "holds", "does not hold", "does not hold", "holds"], ["does not hold", "does not hold", "holds", "holds", "does not hold"]] else []
    # the same lines against the same-surroundings draws: inside the draws' range is not enough
    got = [[(v["holds"], v["side"]) for v in stricter(J_).values()] for J_ in (J1, J2)]
    bad += [f"stricter on made-up counts: {got}"] if got != [[(False, "inside the draws' range"), (False, "inside the draws' range")], [(True, "below every draw"), (True, "above every draw")]] else []
    # the list's share as a multiple of each floor's mean: 15% of the comparable against draws of 10% and 30% (matched), 20% and 40% (like), 10% and 30% (away)
    pf = [round(per_floor(J1, ALL, f), 3) for f in ("matched", "like", "away")] + [round(per_floor(J2, ARM, "matched"), 3)]
    bad += [f"per_floor on made-up counts: {pf}"] if pf != [0.75, 0.5, 0.75, 1.5] else []
    so = [so_text(J1), so_text(J2), strict_cell(J1, "E3"), strict_cell(J2, "E5"), strict_cell(J1, "E4")]
    ok = ("as often as such points" in so[0] and "inside the draws' range" in so[0] and "does not show" in so[0] and "less often than such points in every draw" in so[1] and "more often in every draw" in so[1]
          and "picks out positions that link" in so[1] and so[2] == "40.0% against 40.0 (30.0-50.0)%: does not hold (inside the draws' range)" and so[3] == "5 against 4 (3-4): holds (above every draw)"
          and so[4].startswith("not a separate test: 7 of the 9"))
    bad += [f"the words on made-up counts: {so}"] if not ok else []
    # above every draw; a core that differs from the whole complex; a region with draws of its own (the like points of the core confirmed at 50%)
    J3 = made_up_counts(apart=6, joins=1, merged=(10, 9, 7, 1), same_apart=(5, 3), same_joins=(2, 4), same_merged_=((10, 9, 6, 0), (10, 9, 9, 0)))
    J3["network"]["confirmed new waters"][ARM] = {"n": 10, "apart": 2, "one group": 5, "joins 2+ groups": 3, "joins titratable residues": 0}
    for j in (1, 2):
        J3["regions"][ARM][f"{LIKE} {j}"] = {"n": 20, "comparable": 10, "on": 5, "beside": 0, "none": 5, "near_list": 5, "near_tie": 1, "away": {"n": 15, "comparable": 6, "on": 1, "beside": 0, "none": 5}}
    got = [strict_cell(J3, "E1"), [round(like_draws(J3, ARM, k)[0], 2) for k in ("share", "near", "tie", "near_on", "away")], [round(v, 2) for v in like_draws(J3, REST)]]
    ok = ("network more often than such points in every draw and join two or more groups less often in every draw; in the membrane-arm core they are apart less often than such points in every draw "
          "and join two or more groups at a rate inside the draws' range" in so_text(J3)
          and got == ["as a multiple of the points with the new waters' surroundings: 0.2 core, 0.7 rest", [50.0, 25.0, 5.0, 100.0, 16.67], [20.0, 40.0]])
    bad += [f"the words on made-up counts with a core of its own: {so_text(J3)!r}, {got}"] if not ok else []
    # added on the third review: the closing sentence on E3 and E5 (neither, both, one of the two) and the list against the random points in its own sites
    J4 = made_up_counts(apart=2, joins=3, merged=(10, 9, 7, 1), same_apart=(5, 3), same_joins=(2, 4), same_merged_=((10, 9, 6, 0), (10, 9, 9, 0)))
    ends = [stricter_text(J_).rsplit("). ", 1)[-1] for J_ in (J1, J2, J4)]
    bad += [f"the closing sentence on E3 and E5 on made-up counts: {ends}"] if ends != ["Neither holds against them.", "Both hold against them as well.", "Only one of the two holds against them."] else []
    ah = []
    for k_rest in (3, 6, 2):   # the rest's share 30%, 60%, 20% against draws of 25% and 50%; the core's 10% against 25% and 25%
        Ja = made_up_counts(apart=4, joins=3, merged=(10, 9, 7, 1), same_apart=(5, 3), same_joins=(2, 4), same_merged_=((10, 9, 6, 0), (10, 9, 9, 0)), on=(1, k_rest))
        for j, (c_on, r_on) in enumerate(((2, 4), (2, 5))):
            Ja["regions"][ARM][f"{LIKE} {j + 1}"] = {"n": 20, "comparable": 10, "on": c_on, "beside": 0, "none": 10 - c_on, "near_list": 5, "near_tie": 1, "away": {"n": 15, "comparable": 6, "on": 1, "beside": 0, "none": 5}}
            Ja["regions"][REST][f"{LIKE} {j + 1}"] = {"n": 20, "comparable": 10, "on": r_on, "beside": 0, "none": 10 - r_on, "near_list": 5, "near_tie": 1, "away": {"n": 15, "comparable": 6, "on": 3, "beside": 0, "none": 3}}
        ah.append(ahead_text(Ja))
    bad += [f"the list against the random points in its own sites, on made-up counts: {ah}"] if ah != [
        "in the core the list is behind them in every draw, in the rest not ahead of them (inside the draws' range)", "in the core the list is behind them in every draw, in the rest ahead of them in every draw",
        "in both regions the list is behind them in every draw"] else []
    fm = [mean_rng([1, 2, 6]), mean_rng([2, 4], "{:.0f}"), rng([2, 2]), rng([1.04, 2]), n_pct(1, 4), n_pct(3, 0), w_mr([1, 2, 6]), w_rng([1.04, 2]), w_npct(1, 4), w_side(5, [1, 2]), w_side(1.5, [1, 2, 3], True)]
    bad += [f"number formats: {fm}"] if fm != ["3.0 (1.0-6.0)", "3 (2-4)", "2.0", "1.0-2.0", "1 (25.0%)", "3", "3.0 (1.0-6.0)", "1.0-2.0", "1 (25.0%)", "above every draw", "inside the draws' range, above 1 of 3"] else []
    rows_ = [{"rank": "1", "in_9SMI": "on", "arm_core": "1", "joins_titratable": "1", "order_score": "0.2"}, {"rank": "2", "in_9SMI": "on", "arm_core": "1", "joins_titratable": "1", "order_score": "0.9"},
             {"rank": "3", "in_9SMI": "on", "arm_core": "0", "joins_titratable": "1", "order_score": "0.95"}, {"rank": "4", "in_9SMI": "none", "arm_core": "1", "joins_titratable": "1", "order_score": "0.99"},
             {"rank": "5", "in_9SMI": "on", "arm_core": "1", "joins_titratable": "0", "order_score": "0.99"}]
    refs = [{"water_9SMI": "b", "arm_core": "1", "joins_titratable": "1", "found_by_list": "0", "subunit": "ND1"}, {"water_9SMI": "a", "arm_core": "1", "joins_titratable": "1", "found_by_list": "1", "subunit": "ND4"},
            {"water_9SMI": "c", "arm_core": "0", "joins_titratable": "1", "found_by_list": "1", "subunit": "ND1"}]
    lk_ = [[r["rank"] for r in linking(rows_)], [r["water_9SMI"] for r in linking_ref(refs)]]
    bad += [f"the lists of linking waters on made-up rows: {lk_}"] if lk_ != [["2", "1"], ["a", "b"]] else []
    sub = [{"subunit": f"S{k}", "arm_core": 0, "on": v} for k, v in enumerate((9, 8, 5, 5, 5, 1))] + [{"subunit": "ND1", "arm_core": 1, "on": 0}]
    core, top, rest = shown_subunits({"subunits": sub}, n=3)
    bad += [f"shown_subunits: {[s_['subunit'] for s_ in top]}"] if [s_["subunit"] for s_ in core + top + rest] != ["ND1", "S0", "S1", "S2", "S3", "S4", "S5"] or len(top) != 5 else []
    # moved C-alpha atoms: twelve atoms turned and shifted, two of them displaced by 5 A, one without a partner
    g = np.random.default_rng(3)
    ca = g.normal(0, 8, (12, 3))
    th = 0.7
    rot = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1.0]])
    cb = ca @ rot.T + np.array([30.0, -4.0, 11.0])
    cb[[2, 7]] += np.array([5.0, 0, 0])
    m = np.arange(12)
    m[11] = -1
    mv = moved_ca({"chains": {"A": np.arange(12)}, "ca": ca}, {"ca": cb}, m)
    Ra = {"name": np.array(["CA"] * 12), "el": np.array(["C"] * 12), "water": np.zeros(12, bool), "chain": np.array(["A"] * 12), "resid": np.array([str(k) for k in range(12)]), "xyz": ca}
    Rb = {**Ra, "xyz": cb[:11], "name": Ra["name"][:11], "el": Ra["el"][:11], "water": Ra["water"][:11], "chain": Ra["chain"][:11], "resid": Ra["resid"][:11]}
    f2 = chain_fits(Ra, Rb)["A"]
    # the check's own carry on a made-up pair: thirty atoms turned and shifted, three of them displaced by 5 A. A point among them goes where the turn and the shift put it; a far point is not carried
    pa = np.random.default_rng(5).normal(0, 5, (30, 3))
    pb = pa @ rot.T + np.array([30.0, -4.0, 11.0])
    pb[[4, 9, 20]] += np.array([0.0, 5.0, 0.0])
    Pa = {"name": np.array(["CA"] * 30), "el": np.array(["C"] * 30), "water": np.zeros(30, bool), "chain": np.array(["A"] * 30), "resid": np.array([str(k) for k in range(30)]), "xyz": pa}
    c3 = carry3(local_setup(Pa, {**Pa, "xyz": pb}), np.array([[0.5, 0.2, -0.3], [300.0, 0.0, 0.0]]))
    want3 = np.array([0.5, 0.2, -0.3]) @ rot.T + np.array([30.0, -4.0, 11.0])
    bad += [f"the check's own carry on a made-up pair: {c3.tolist()}, expected {want3.tolist()} and no fit"] if not (np.abs(c3[0] - want3).max() < 1e-6 and np.isnan(c3[1]).all()) else []
    bad += [f"moved C-alpha atoms on a made-up pair: the script {mv}, the check {[f2[k] for k in ('ca', 'unpaired', 'far')]}"] if mv != {"A": {"ca": 12, "unpaired": 1, "far": 2}} or [f2[k] for k in ("ca", "unpaired", "far")] != [12, 1, 2] else []
    return bad


def c_others(X_, O):
    r = subprocess.run(["git", "status", "--porcelain", "--", "results_cionly"], capture_output=True, text=True, cwd=os.path.dirname(HERE))
    return [f"git: {r.stderr.strip()[:100]}"] if r.returncode else [f"changed since the last commit: {p}" for p in others_changed(r.stdout)]


LINES = (("the sets are the 9SMI page's (counts equal results_cionly/missed), its floors of the waters with no evidence included", c_sets),
         ("rows = the published list's rows, the points computed, 9SMI's own waters; states, distances and found flags follow from them; the check's own carry agrees; "
          "the kind of evidence is the published list's own columns'", c_rows),
         ("subunit, nearest residues, kind and residue name of the nearest atom of every water by plain distances; deposited waters by subunit; names read again from the header", c_subunit),
         ("links by name and distance, groups and class of every water by a second implementation; the network's size; every deposited water left out", c_network),
         ("Tables 1-3, the same-waters counts, the counts by evidence and by tier and the verdicts counted again from the two CSV files", c_tables),
         ("the two states: titles as gemmi reads them, moved C-alpha atoms by the check's own fit", c_states),
         ("Table 4 by the second implementation, every random row included", c_merged),
         ("the random sets: drawn again, free new points, matched as the page says, every row counted by the second implementation, states by the check's own carry", c_floors),
         ("surroundings columns of every row of waters, in every region, by plain distances", c_surr),
         ("every sentence and table row with a count built again from where.json and the two tables by the check's own arithmetic and words; the third review's numbers counted from the rows", c_words),
         ("viewer file = the tables, in 7R44's frame; PyMOL loads the script, chains, colours, legend lines, selection and example as described", c_viewer),
         ("every file is what its own counts and rows give", c_page), ("the results folder is what the inputs give now (not stale, not edited)", c_fresh),
         ("both views of each structure hold the file's waters", c_same_waters), ("made-up cases with known answers: both implementations, the words, the verdicts, the fits, every naming rule", c_made_up),
         ("no other results folder changed since the last commit", c_others))


def redraw(El, arm, feat, keys, seed, tag, n):
    """a random set drawn again: wires.py's draw with the page's seed"""
    quota = W.quotas(El, arm, feat, keys)
    return [El["xyz"][W.draw(El, quota, np.random.default_rng([seed, j, tag]))[0]] for j in range(n)]


def independent(a, D):
    """what the check reads and builds without this script's analysis: both files by the second parser, the second network, the check's own fits, the published list"""
    t, rf = os.path.join(a.ci_dir, f"{a.target}.pdb"), os.path.join(a.ref_dir, f"{a.ref_name}.pdb")
    R, Rr = raw_atoms(t), raw_atoms(rf)
    prot, protr, nw = (R["rec"] == "ATOM") & ~R["water"], (Rr["rec"] == "ATOM") & ~Rr["water"], ~R["water"]
    trees = {"prot": cKDTree(R["xyz"][prot]), "prot_ref": cKDTree(Rr["xyz"][protr]), "wat_ref": cKDTree(Rr["xyz"][Rr["water_O"]]), "heavy": cKDTree(R["xyz"][nw]), "wat": cKDTree(R["xyz"][R["water_O"]]),
             "pol": cKDTree(R["xyz"][nw & np.isin(R["el"], ["N", "O"])]), "car": cKDTree(R["xyz"][nw & (R["el"] == "C")])}
    pub = np.array([[float(r[c]) for c in "xyz"] for r in sorted((r for r in csv.DictReader(open(a.published)) if r["structure"] == a.target), key=lambda r: int(r["rank"]))], float)
    wq, px, pc = R["xyz"][R["water_O"]], R["xyz"][prot], R["chain"][prot]
    wch = np.concatenate([pc[((wq[i:i + 48, None, :] - px[None]) ** 2).sum(2).argmin(1)] for i in range(0, len(wq), 48)])
    internal = np.concatenate([np.sqrt(((wq[i:i + 64, None, :] - D["internal"][None]) ** 2).sum(2)).min(1) < 1e-3 for i in range(0, len(wq), 64)])
    return {"R": R, "Rref": Rr, "head": header2(t), "net2": Net2(R, R_LINK2, set(ND_7R44)), "px": px, "pc": pc, "pc_ref": Rr["chain"][protr], "trees": trees, "fits2": chain_fits(R, Rr), "local": local_setup(R, Rr), "local_back": local_setup(Rr, R),
            "pub": pub, "paths": (t, rf), "wch": wch, "internal2": internal}


def inputs(a, D=None, S=None, base=None):
    """everything read and computed again from the inputs, once. base: the independent part of an earlier call"""
    D = load(a) if D is None else D
    S = sets(a, D) if S is None else S
    J, A_rows, B_rows = describe(a, D, S)
    base = independent(a, D) if base is None else base
    # the random sets drawn again by the check from the waters' own surroundings
    P, q_new = D["P"], S["xyz"][S["new"]]
    cm = S["state"][S["new"]] == 0
    El, arm, feat = W.eligible(P), W.in_arm(P, q_new), W.surroundings(P, q_new)
    f_c = {k: v[cm] for k, v in feat.items()}
    draws_ = {"same": redraw(El, arm[cm], f_c, W.FEAT, S["seed"], TAG_SAME, N_SAME), "nowat": redraw(El, arm[cm], f_c, tuple(k for k in W.FEAT if k != "nwat"), S["seed"], TAG_NOWAT, N_SAME),
              "like": redraw(El, arm, feat, W.FEAT, S["seed"], TAG_LIKE, N_LIKE)}
    return {**base, "a": a, "D": D, "S": S, "draws": draws_, "fresh": files(J, A_rows, B_rows), "folder": a.out}


def run_line(fn, X_, O):
    """(state, detail): ok, FAIL with what is wrong, or NOT RUN with the error"""
    try:
        bad = fn(X_, O)
    except Exception as e:  # a line that cannot run has not passed
        return "NOT RUN", f"{type(e).__name__}: {e}"
    return ("ok", "") if not bad else ("FAIL", "; ".join(str(b) for b in bad[:4]) + (f"; and {len(bad) - 4} more" if len(bad) > 4 else ""))


def edit_csv(text, row, col, value):
    rows = list(csv.DictReader(io.StringIO(text)))
    r = row(rows) if callable(row) else row
    rows[r][col] = value(rows[r][col]) if callable(value) else value
    return csv_text(list(rows[0].keys()), rows)


def changed_script(old, new):
    """this script with one piece of its analysis code changed, as a module of its own. The check's code below the analysis is the same text,
    but every function of the analysis it calls is the changed one: the changed script checks its own output"""
    import types
    src = open(os.path.abspath(__file__)).read()
    k = re.search(r"^# -+ self-check$", src, re.M).start()
    if src[:k].count(old) != 1:
        raise ValueError(f"the text to change is found {src[:k].count(old)} times in the analysis code")
    mod = types.ModuleType("where_changed")
    mod.__file__ = os.path.abspath(__file__)
    exec(compile(src[:k].replace(old, new) + src[k:], mod.__file__, "exec"), mod.__dict__)
    return mod.__dict__


# (what is changed in the script's own code, the text, its replacement, the line that must fail, what is computed again: describe, sets, load, or nothing for a function without inputs)
CODE = (
    ("a water's links named after the neighbouring residue or water", r'''return "; ".join(f"{net.T['label'][n] if n < net.nR else P['wlabel'][n - net.nR]} {d:.2f}" for n, d, _ in L)''',
     r'''return "; ".join(f"{net.T['label'][(n + 1) % net.nR] if n < net.nR else P['wlabel'][(n - net.nR + 1) % net.nW]} {d:.2f}" for n, d, _ in L)''', "c_network", "describe"),
    ("nearest residues named after another atom's residue", r'''seen.setdefault(P["prot_res"][k_], d_)''', r'''seen.setdefault(P["prot_res"][min(k_ + 40, len(P["prot_res"]) - 1)], d_)''', "c_subunit", "describe"),
    ("deposited waters counted by their own chain letter", r'''dep_ch = W.chain_of(P, P["wx"])''', r'''dep_ch = P["chain"][P["s"]["water_O"]]''', "c_subunit", "describe"),
    ("deposited waters of a region: internal or in it, in place of internal and in it", r'''lambda m: {"n": int(m.sum()), "internal": int((m & internal).sum())}''',
     r'''lambda m: {"n": int(m.sum()), "internal": int((m | internal).sum())}''', "c_subunit", "describe"),
    ("the kind of the nearest atom turned over", r'''not_prot = ~P["isatom"]''', r'''not_prot = P["isatom"]''', "c_subunit", "describe"),
    ("matched points: the regions paired with the states in reverse order", r'''for r, t in by_region(p_["arm"], lambda mm: state_counts(m["state"], mm)).items():''',
     r'''for r, t in by_region(p_["arm"][::-1], lambda mm: state_counts(m["state"], mm)).items():''', "c_floors", "describe"),
    ("same-surroundings points classed 1 A away from where they are", r'''K = np.array([net.klass(l_) for l_ in net.links(pts)]).reshape(-1, 4)''',
     r'''K = np.array([net.klass(l_) for l_ in net.links(pts + 1.0)]).reshape(-1, 4)''', "c_floors", "describe"),
    ("same-surroundings points matched to the confirmed and the beside waters", '''    cm = st_n == 0\n    El = S["El"]''', '''    cm = st_n <= 1\n    El = S["El"]''', "c_floors", "describe"),
    ("the row without nearby waters matched on them after all", r'''keys_nw = tuple(k for k in W.FEAT if k != "nwat")''', r'''keys_nw = tuple(W.FEAT)''', "c_floors", "describe"),
    ("the same-surroundings points' overlap counted against all new waters", r'''ct, lt = cKDTree(S["xyz"][new][cm]), cKDTree(S["xyz"])''', r'''ct, lt = cKDTree(S["xyz"][new]), cKDTree(S["xyz"])''',
     "c_floors", "describe"),
    ("points with the new waters' surroundings: within 2.4 A of a water of the list counted as within 1 A", r'''"near_list": lt.query(El["xyz"][k])[0] <= ON_GRID})''',
     r'''"near_list": lt.query(El["xyz"][k])[0] <= MIN_SEP})''', "c_floors", "sets"),
    ("a random point exactly 1 A from a water of the list not counted as within 1 A", "ON_GRID = MATCH_R + 1e-3\n", "ON_GRID = MATCH_R - 1e-3\n", "c_floors", "sets"),
    ("points with the new waters' surroundings carried from 1.5 A beside them", r'''"state": carried(El["xyz"][k])[0], "arm": El["arm"][k]''',
     r'''"state": carried(El["xyz"][k] + 1.5)[0], "arm": El["arm"][k]''', "c_floors", "sets"),
    ("deposited internal waters tested without being left out", r'''Ki = np.array([net.left_out(int(w)) for w in wi]).reshape(-1, 4)''',
     r'''Ki = np.array([net.klass(net.links(P["wx"][int(w)])[0]) for w in wi]).reshape(-1, 4)''', "c_network", "describe"),
    ("Table 4: the matched points' row from the first points, not a random pick", r'''pick = np.sort(np.random.default_rng([S["seed"], j, 11]).choice(len(m["xyz"]), min(n_conf, len(m["xyz"])), replace=False))''',
     r'''pick = np.arange(n_conf) // 8''', "c_merged", "describe"),
    ("Table 4: the finders' row from the neighbouring ranks", r'''[len(kf)] + net.merged(S["xyz"][kf], T_["arm"])''', r'''[len(kf)] + net.merged(S["xyz"][kf - 1], T_["arm"])''', "c_merged", "describe"),
    ("the distance to the 9SMI water halved in the table", r'''f"{S['d_ref'][k]:.2f}" if st[k] < 3''', r'''f"{S['d_ref'][k] * 0.5:.2f}" if st[k] < 3''', "c_rows", "describe"),
    ("Table 2: found flags paired with the subunits in reverse order", r'''"only": int(mo.sum()), "only_found": int((mo & found).sum())})''',
     r'''"only": int(mo.sum()), "only_found": int((mo & found[::-1]).sum())})''', "c_tables", "describe"),
    ("every new water given the same 9SMI-only water", r'''partner[row_of[int(S["only_k"][c_o])]] = int(c_o)''', r'''partner[row_of[int(S["only_k"][c_o])]] = int(fc[0])''', "c_tables", "describe"),
    ("joins at the list's position only and at 9SMI's position only exchanged", r'''int((ja & ~jb).sum()), int((~ja & jb).sum())''', r'''int((~ja & jb).sum()), int((ja & ~jb).sum())''', "c_tables", "describe"),
    ("finders that are not new waters given a new water's state", r'''FINDER[st[k]] if new[k] else FINDER[4]''', r'''FINDER[st[k]] if st[k] < 4 else FINDER[4]''', "c_tables", "describe"),
    ("moved C-alpha atoms counted beyond 1 A in place of 2 A", r'''- B["ca"][m[has]], axis=1) > cut).sum())''', r'''- B["ca"][m[has]], axis=1) > cut / 2).sum())''', "c_states", "sets"),
    ("the title cut after its first thirty letters", r'''" ".join(ln[10:80].split()) for ln in open(path) if ln.startswith("TITLE")''', r'''" ".join(ln[10:40].split()) for ln in open(path) if ln.startswith("TITLE")''',
     "c_states", "load"),
    ("viewer: the 9SMI-only waters written at 9SMI's own coordinates", r'''v += [(r["viewer_chain"], int(r["viewer_resnum"]), float(r["x"]), float(r["y"]), float(r["z"]), 1.0, float(r["dist_list_water"])) for r in B_rows]''',
     r'''v += [(r["viewer_chain"], int(r["viewer_resnum"]), float(r["x_9SMI"]), float(r["y_9SMI"]), float(r["z_9SMI"]), 1.0, float(r["dist_list_water"])) for r in B_rows]''', "c_viewer", "describe"),
    ("E5 judged on all groups, not on those that hold a titratable residue", r'''e5 = [M["confirmed new waters"][2]] + [M[f"matched points {j + 1}, same number"][2] for''',
     r'''e5 = [M["confirmed new waters"][1]] + [M[f"matched points {j + 1}, same number"][1] for''', "c_made_up", ""),
    ("E5 judged by any draw in place of every draw", r'''verdict(all(e5[0] > v for v in e5[1:]))''', r'''verdict(any(e5[0] > v for v in e5[1:]))''', "c_made_up", ""),
    ("E3 judged by any draw in place of every draw", r'''verdict(all(e3[0] < v for v in e3[1:]))''', r'''verdict(any(e3[0] < v for v in e3[1:]))''', "c_made_up", ""),
    ("the stricter reading of E5: above the lowest draw is enough", r'''"holds": bool(m > max(sm))}''', r'''"holds": bool(m > min(sm))}''', "c_made_up", ""),
    ("the multiple of a floor taken from its lowest draw, not its mean", r'''/ float(np.mean(v))''', r'''/ float(np.min(v))''', "c_made_up", ""),
    ("above every draw never said", r'''return "above every draw" if x > max(v) else''', r'''return "above every draw" if x > max(v) + 99 else''', "c_made_up", ""),
    ("the last line of the short answer: more often said for less often", r'''"below every draw": "less often than such points in every draw"''', r'''"below every draw": "more often than such points in every draw"''',
     "c_made_up", ""),
    ("Table 2: subunits tied with the eighth left out", r'''while k < len(other) and other[k]["on"] == other[n - 1]["on"]:''', r'''while k < len(other) and other[k]["on"] > other[n - 1]["on"]:''', "c_made_up", ""),
    ("the last line of the short answer: less often said where the confirmed waters are apart more often", r'''APART = {"above every draw": "more often than such points in every draw"''',
     r'''APART = {"above every draw": "less often than such points in every draw"''', "c_words", "describe"),
    ("the like points of every region taken from the whole complex", r'''t = [J["regions"][region][f"{LIKE} {j + 1}"] for j in range(J["like"]["draws"])]''',
     r'''t = [J["regions"][ALL][f"{LIKE} {j + 1}"] for j in range(J["like"]["draws"])]''', "c_words", "describe"),
    ("points with the new waters' surroundings carried from 0.5 A beside them", r'''"state": carried(El["xyz"][k])[0], "arm": El["arm"][k]''',
     r'''"state": carried(El["xyz"][k] + np.array([0.5, 0.0, 0.0]))[0], "arm": El["arm"][k]''', "c_floors", "sets"),
    ("the new waters carried from 0.5 A beside them", "    st, d = carried(xyz[i])\n", "    st, d = carried(xyz[i] + np.array([0.5, 0.0, 0.0]))\n", "c_rows", "sets"),
    ("9SMI's waters carried back from 0.5 A beside them", r'''ok, d_own, _, out, fitted = X.carry(B, A, m_ba, B["water"])''',
     r'''ok, d_own, _, out, fitted = X.carry(B, A, m_ba, B["water"] + np.array([0.5, 0.0, 0.0]))''', "c_rows", "sets"),
    ("the two titles exchanged in the short answer", r'''is \"{J['titles'][J['target']]}\", {J['ref']} is \"{J['titles'][J['ref']]}\". A water''',
     r'''is \"{J['titles'][J['ref']]}\", {J['ref']} is \"{J['titles'][J['target']]}\". A water''', "c_words", "describe"),
    ("the share confirmed in the list's own sites taken of all comparable points", r'''near_on = lambda x: pct(x["on"] - x["away"]["on"], x["comparable"] - x["away"]["comparable"])''',
     r'''near_on = lambda x: pct(x["on"] - x["away"]["on"], x["comparable"])''', "c_words", "describe"),
    ("exactly 1 A taken as 0.8 to 1.2 A", r'''like[-1]["tie"] = np.abs(lt.query(El["xyz"][k])[0] - MATCH_R) <= ON_GRID - MATCH_R''',
     r'''like[-1]["tie"] = np.abs(lt.query(El["xyz"][k])[0] - MATCH_R) <= 0.2''', "c_floors", "sets"),
    ("the nearest atom's residue name read 3 A beside the water", r'''for ln in P["s"]["lines"]])[~P["s"]["is_water"]][P["heavy"].query(S["xyz"][new])[1]]''',
     r'''for ln in P["s"]["lines"]])[~P["s"]["is_water"]][P["heavy"].query(S["xyz"][new] + 3.0)[1]]''', "c_subunit", "describe"),
    ("the single ND subunits counted below the highest of the others", r'''below = [s["subunit"] for s in more if sh(s) < lo]''', r'''below = [s["subunit"] for s in more if sh(s) < hi]''', "c_words", "describe"),
    ("Table 1: the like points of every region taken from the whole complex", r'''{mean_rng(like_draws(J, r))}% | {rng(draws(J, None, r, 'regions'))}%''',
     r'''{mean_rng(like_draws(J, ALL))}% | {rng(draws(J, None, r, 'regions'))}%''', "c_words", "describe"),
    ("the multiples of core and rest exchanged in the expectations table", r'''{per_floor(J, ARM, 'like'):.1f} core, {per_floor(J, REST, 'like'):.1f} rest''',
     r'''{per_floor(J, REST, 'like'):.1f} core, {per_floor(J, ARM, 'like'):.1f} rest''', "c_words", "describe"),
    ("the same-surroundings points' confirmed share taken of all points", r'''{ovp('on', 'comparable')}%''', r'''{ovp('on')}%''', "c_words", "describe"),
    ("the row of the waters beside a 9SMI water holds the confirmed ones too", r'''"new waters beside a 9SMI water": (pl, st_n == 1)''', r'''"new waters beside a 9SMI water": (pl, st_n <= 1)''', "c_surr", "describe"),
    ("9SMI-only waters: more than 1 A from a deposited water is enough", r'''only = np.flatnonzero(ok & (d_own > MIN_SEP) & internal)''', r'''only = np.flatnonzero(ok & (d_own > MATCH_R) & internal)''', "c_sets", "sets"),
    ("Table 4: the two columns of groups exchanged", r'''o.append(f"| {k} | {v[0]:,} | {v[1]:,} | {v[2]:,} | {v[3]:,} |")''', r'''o.append(f"| {k} | {v[0]:,} | {v[2]:,} | {v[1]:,} | {v[3]:,} |")''', "c_words", "describe"),
    ("the linked residues printed without their numbers", '''out.append(f"water {ch}:{rest[3:]}" if ":HOH" in lab else f"{ch}:{rest}")''', '''out.append(f"water {ch}:{rest[3:]}" if ":HOH" in lab else f"{ch}:{rest[:3]}")''',
     "c_words", "describe"),
    ("Table 2: confirmed as a share of all new waters, not of the comparable", r'''{n_pct(s['on'], s['comparable'])}''', r'''{n_pct(s['on'], s['n'])}''', "c_words", "describe"),
    ("Words: the numbers of new and of comparable waters exchanged", r'''({S['new']:,}). **Comparable** ({S['comparable']:,})''', r'''({S['comparable']:,}). **Comparable** ({S['new']:,})''', "c_words", "describe"),
    # the third review's five changes that the check let pass, as the reviewer wrote them
    ("lead: 'together X% of them' taken of all confirmed waters, not of those in the rest", r'''{pct(sum(s['on'] for s in other), r['on']):.0f}% of them''', r'''{pct(sum(s['on'] for s in other), S['on']):.0f}% of them''',
     "c_words", "describe"),
    ("stricter_text: counts the expectations that do NOT hold", r'''[sum(v["holds"] for v in t.values())]''', r'''[sum(not v["holds"] for v in t.values())]''', "c_words", "describe"),
    ("sets: the two kinds of evidence exchanged", r'''ev = MZ.ev4_of(*MZ.evid_of(E, T, xyz[i]))''', r'''ev = MZ.ev4_of(*MZ.evid_of(E, T, xyz[i])[::-1])''', "c_rows", "sets"),
    ("pml_text: the colour legend of the viewer script reversed", r'''o += [f"# {c} ({COLOR[c]}) = {txt}" for c, txt in CHAIN.items()]''',
     r'''o += [f"# {c} ({COLOR[str(5 - int(c))]}) = {txt}" for c, txt in CHAIN.items()]''', "c_viewer", "describe"),
    ("SHORT: the alpha-subcomplex subunits named NDUFB", r'''(r"ALPHA SUBCOMPLEX SUBUNIT\s+(\d+)", "NDUFA{}")''', r'''(r"ALPHA SUBCOMPLEX SUBUNIT\s+(\d+)", "NDUFB{}")''', "c_made_up", ""),
    # one-line changes of the code added on the third review
    ("the Where line: the core's comparable new waters as a share of all new waters, not of the comparable", r'''({pct(a['comparable'], S['comparable']):.0f}%), "''',
     r'''({pct(a['comparable'], S['new']):.0f}%), "''', "c_words", "describe"),
    ("waters with a water in another structure only counted among the waters with no evidence", r'''{"no evidence": tally(m & (ev_n == 3)), "evidence": tally(m & (ev_n < 3))}''',
     r'''{"no evidence": tally(m & (ev_n >= 2)), "evidence": tally(m & (ev_n < 2))}''', "c_tables", "describe"),
    ("the waters with no evidence: the rest's numbers at the core's shares, in place of the core's numbers at the rest's", r'''at = none_at_mix(B_[ARM], B_[REST])''', r'''at = none_at_mix(B_[REST], B_[ARM])''',
     "c_words", "describe"),
    ("the floors of the waters with no evidence read from the points that had a water in another structure", r'''m9[f"{k} {j + 1}"][NEITHER][f]''', r'''m9[f"{k} {j + 1}"][MZ.EV4[2]][f]''', "c_sets", "describe"),
    ("the share with no evidence at another region's shares: the waters with evidence counted", r'''return pct(on["no evidence"], sum(on.values()))''', r'''return pct(on["evidence"], sum(on.values()))''',
     "c_made_up", ""),
    ("the list held against the random points away from its waters, where the page speaks of those in its own sites", r'''like_draws(J, r_, "near_on"))] for r_ in (ARM, REST)}''',
     r'''like_draws(J, r_, "away"))] for r_ in (ARM, REST)}''', "c_words", "describe"),
    ("the random points in the list's own sites: core and rest exchanged", r'''{mean_rng(like_draws(J, ARM, 'near_on'))}% in the core and {mean_rng(like_draws(J, REST, 'near_on'))}% in the rest''',
     r'''{mean_rng(like_draws(J, REST, 'near_on'))}% in the core and {mean_rng(like_draws(J, ARM, 'near_on'))}% in the rest''', "c_words", "describe"),
    ("the table by tier: the tiers counted in reverse order (tier A's waters under D)", r'''{t_: tally(m & (tier_n == t_)) for t_ in PR.TIERS})''',
     r'''{t_: tally(m & (tier_n == u_)) for t_, u_ in zip(PR.TIERS, PR.TIERS[::-1])})''', "c_tables", "describe"),
    ("the table by tier: the rest's shares at its own mix of tiers, in place of the core's", r'''std = at_mix(T[ARM], T[REST])''', r'''std = at_mix(T[REST], T[REST])''', "c_words", "describe"),
    ("the carry sentence: finders beside a 9SMI water left out of the count", r'''if new[S["only_k"][c_o]] and st[S["only_k"][c_o]] != 0]''', r'''if new[S["only_k"][c_o]] and st[S["only_k"][c_o]] == 3]''',
     "c_tables", "describe"),
    ("the carry sentence: the finders with no 9SMI water and those not comparable exchanged", r'''({f[FINDER[2]]:,}) or cannot be compared ({f[FINDER[3]]:,})''',
     r'''({f[FINDER[3]]:,}) or cannot be compared ({f[FINDER[2]]:,})''', "c_words", "describe"),
)
INDEP = ("R", "Rref", "head", "net2", "px", "pc", "pc_ref", "trees", "fits2", "local", "local_back", "pub", "paths", "wch", "internal2")


def broken_copies(a, X_):
    """(what is broken, the line that must fail, the copy). File edits start from the fresh files; counts changed in where.json have every other file made again from them,
    so that only a recount can notice; rule changes run the script's own code with the rule broken; code changes run a changed copy of the script, which then checks itself"""
    F, D, S = X_["fresh"], X_["D"], X_["S"]
    out = []
    ed = lambda f, text: {**F, f: text}  # noqa: E731
    first_on = lambda rows: next(i for i, r in enumerate(rows) if r["in_9SMI"] == "on")  # noqa: E731
    A, B, t = "new_waters_7R44.csv", "waters_9SMI_only.csv", a.target
    A0, B0 = list(csv.DictReader(io.StringIO(F[A]))), list(csv.DictReader(io.StringIO(F[B])))

    def js(change, rows_a=None, rows_b=None):
        J = json.loads(F["where.json"])
        change(J)
        return {**files(J, rows_a or A0, rows_b or B0), "where.json": json.dumps(J, indent=1) + "\n"}

    def bump(*path, by=1):
        def change(J):
            x = J
            for k in path[:-1]:
                x = x[k]
            x[path[-1]] += by
        return change

    out.append(("a water's chain changed in the table", c_subunit, ed(A, edit_csv(F[A], 5, "protein_chain", lambda v: "B" if v != "B" else "C"))))
    out.append(("a water's nearest residues changed in the table", c_subunit, ed(A, edit_csv(F[A], 6, "nearest_residues", lambda v: v.replace(v.split("; ")[0], v.split("; ")[0][:-1] + ("7" if v.split("; ")[0][-1] != "7" else "8"))))))
    out.append(("a water's nearest atom called a lipid in the table", c_subunit, ed(A, edit_csv(F[A], 8, "nearest_atom_is_protein", lambda v: str(1 - int(v))))))
    out.append(("three more deposited waters in the first subunit", c_subunit, js(lambda J: J["subunits"][0].__setitem__("deposited", J["subunits"][0]["deposited"] + 3))))
    out.append(("a water's network class changed in the table", c_network, ed(A, edit_csv(F[A], first_on, "network_class", lambda v: KLASS[2] if v != KLASS[2] else KLASS[0]))))
    linked = lambda rows: next(i for i, r in enumerate(rows) if r["links"] and ":HOH" not in r["links"].split("; ")[0])  # noqa: E731
    out.append(("a linked residue renamed in the table", c_network, ed(A, edit_csv(F[A], linked, "links", lambda v: v.replace(v.split(" ")[0], v.split(" ")[0] + "9", 1)))))
    out.append(("a link's distance changed in the table", c_network, ed(B, edit_csv(F[B], linked, "links", lambda v: v.split(" ")[0] + f" {float(v.split(' ')[1].rstrip(';')) - 0.2:.2f}" + v[len(v.split(' ')[0]) + 5:]))))
    out.append(("one more group in the network", c_network, js(bump("groups", "groups"))))
    out.append(("the left-out waters' row of the membrane-arm core changed", c_network, js(bump("network", "deposited internal waters, each left out", ARM, "apart", by=2))))
    out.append(("a confirmed water marked as not seen in 9SMI", c_tables, ed(A, edit_csv(F[A], first_on, "in_9SMI", "none"))))
    out.append(("a 9SMI-only water's found flag turned over", c_tables, ed(B, edit_csv(F[B], 0, "found_by_list", lambda v: str(1 - int(v))))))
    out.append(("one more confirmed water in the membrane-arm core of Table 1", c_tables, js(bump("regions", ARM, "new waters", "on"))))
    out.append(("the verdict of E1 turned over", c_tables, js(lambda J: J["expectations"]["E1"].__setitem__("verdict", verdict(J["expectations"]["E1"]["verdict"] != "holds")))))
    paired = lambda rows: next(i for i, r in enumerate(rows) if r["water_9SMI_only"])  # noqa: E731
    out.append(("a water's subunit at 9SMI's position changed in the table", c_tables, ed(A, edit_csv(F[A], paired, "subunit_at_9SMI", lambda v: "NDUFS1" if v != "NDUFS1" else "NDUFS2"))))
    out.append(("ten more pairs with another subunit at 9SMI's position", c_tables, js(bump("pairs", "at 9SMI's position", AT_REF[0], by=10))))
    out.append(("a finder moved from the confirmed to the not-new waters", c_tables, js(lambda J: (bump("pairs", "finders", FINDER[0], by=-1)(J), bump("pairs", "finders", FINDER[4])(J)))))
    out.append(("the title of the target changed", c_states, js(lambda J: J["titles"].__setitem__(t, "BOVINE COMPLEX I, ANOTHER STATE"))))
    nd3 = next(i for i, s_ in enumerate(json.loads(F["where.json"])["subunits"]) if s_["subunit"] == "ND3")
    out.append(("twenty fewer moved C-alpha atoms in ND3", c_states, js(lambda J: J["subunits"][nd3].__setitem__("ca_moved", J["subunits"][nd3]["ca_moved"] - 20))))
    out.append(("ND6 taken out of the subunits that differ most", c_states, js(lambda J: (J["moved"]["more"].remove("ND6"), J["moved"]["less"].append("ND6")))))
    out.append(("five more groups removed in Table 4", c_merged, js(bump("merged", "confirmed new waters", 2, by=5))))
    out.append(("Table 4: a same-surroundings draw changed", c_merged, js(bump("merged", f"{SAME} 3, same number", 2, by=6))))
    out.append(("Table 4: the finders' row changed", c_merged, js(bump("merged", "the list's waters that find them, at the list's positions", 1, by=2))))
    out.append(("a same-surroundings draw's count changed", c_floors, js(bump("network", f"{SAME} 7", ALL, "apart", by=3))))
    out.append(("a draw of the row without nearby waters changed", c_floors, js(bump("network", f"{NOWAT} 2", ARM, "joins 2+ groups"))))
    out.append(("matched points: four confirmed moved from the rest into the core", c_floors, js(lambda J: (bump("regions", ARM, "matched points 2", "on", by=4)(J), bump("regions", REST, "matched points 2", "on", by=-4)(J)))))
    out.append(("five more confirmed among the points with the new waters' surroundings", c_floors, js(bump("regions", ARM, f"{LIKE} 2", "on", by=5))))
    out.append(("the overlap of a same-surroundings draw with the list changed", c_floors, js(lambda J: J["same_surroundings"]["overlap"][4].__setitem__("on", J["same_surroundings"]["overlap"][4]["on"] + 9))))
    out.append(("the share of new waters near the cavity wall changed", c_floors, js(bump("near_wall_pct", "new waters", by=0.5))))
    out.append(("two more confirmed waters with a carbon within 3 A", c_surr, js(bump("network", "confirmed new waters", ALL, SURR[0], by=2))))
    n_on = json.loads(F["where.json"])["sets"]["on"]
    out.append(("a number typed over on the page", c_page, ed("where.md", F["where.md"].replace(f"{n_on:,} confirmed new waters", f"{n_on + 40:,} confirmed new waters", 1))))
    out.append(("a count changed and every file made again from it: the folder is not what the inputs give", c_fresh, js(bump("regions", REST, "new waters", "on"))))
    pdb = F[f"{t}_where.pdb"].split("\n")
    k = next(i for i, ln in enumerate(pdb) if ln.startswith("HETATM"))
    pdb[k] = pdb[k][:30] + f"{float(pdb[k][30:38]) + 1.0:8.3f}" + pdb[k][38:]
    out.append(("a water of the viewer file moved 1 A", c_viewer, ed(f"{t}_where.pdb", "\n".join(pdb))))
    B_ref = [{**r, "x": r["x_9SMI"], "y": r["y_9SMI"], "z": r["z_9SMI"]} for r in B0]
    out.append(("the 9SMI-only waters left in 9SMI's frame, in the table and in the viewer file", c_viewer, {**F, B: csv_text(REF_COLS, B_ref), f"{t}_where.pdb": pdb_text(json.loads(F["where.json"]), A0, B_ref)}))
    out.append(("the colour line of chain 2 taken out of the viewer script", c_viewer, ed(f"{t}_where.pml", F[f"{t}_where.pml"].replace(f"color {COLOR['2']}, {OBJ} and chain 2\n", ""))))
    out.append(("the viewer script loads the file under another name", c_viewer, ed(f"{t}_where.pml", F[f"{t}_where.pml"].replace(f"load {t}_where.pdb, {OBJ}", f"load {t}_where.pdb, cnf"))))
    ex = json.loads(F["where.json"])["example_rank"]
    out.append(("a command put behind a semicolon in a comment line of the viewer script", c_viewer,
                ed(f"{t}_where.pml", F[f"{t}_where.pml"].replace(f"# 1 ({COLOR['1']}) = ", f"# 1 ({COLOR['1']}); hide spheres, {OBJ} and chain 2\n# = ", 1))))
    out.append(("the viewer script's example names a rank that is not in the file", c_viewer, ed(f"{t}_where.pml", F[f"{t}_where.pml"].replace(f"resi {ex}", "resi 12"))))
    out.append(("a water's score changed in the table", c_rows, ed(A, edit_csv(F[A], 7, "order_score", lambda v: f"{float(v) + 0.01:.4f}"))))
    out.append(("a water moved 0.5 A in the table", c_rows, ed(A, edit_csv(F[A], 9, "x", lambda v: f"{float(v) + 0.5:.3f}"))))
    out.append(("a new water's distance to the 9SMI water changed in the table", c_rows, ed(A, edit_csv(F[A], first_on, "dist_9SMI_water", lambda v: f"{float(v) + 0.2:.2f}"))))
    out.append(("a 9SMI-only water given another 9SMI label", c_rows, ed(B, edit_csv(F[B], 3, "water_9SMI", lambda v: B0[4]["water_9SMI"]))))
    first_found = lambda rows: next(i for i, r in enumerate(rows) if int(r["found_by_list"]))  # noqa: E731
    out.append(("a found water given the next rank of the list", c_rows, ed(B, edit_csv(F[B], first_found, "list_rank", lambda v: str(int(v) + 1)))))
    wx = D["P"]["wx"].copy()
    wx[0] += 0.5
    out.append(("one deposited water moved in the wire script's view", c_same_waters, {"files": F, "X": {"D": {**D, "P": {**D["P"], "wx": wx}}}}))
    out.append(("the surroundings of the waters beside a 9SMI water changed in the membrane-arm core", c_surr, js(bump("network", "new waters beside a 9SMI water", ARM, SURR[0], by=5))))
    out.append(("the short answer's last line says less often for more often", c_words, ed("where.md", F["where.md"].replace("network more often than such points", "network less often than such points", 1))))
    out.append(("a count of Table 1 typed over on the page", c_words, ed("where.md", F["where.md"].replace(f"| {ARM} | ", f"| {ARM} | 9", 1))))
    out.append(("two more points at exactly 1 A in a draw of the points with the new waters' surroundings", c_floors, js(bump("regions", ARM, f"{LIKE} 3", "near_tie", by=2))))
    out.append(("three more same-surroundings points at exactly 1 A from a water of the list", c_floors, js(bump("same_surroundings", "overlap", 2, "exactly 1 A from a water of the list", by=3))))
    out.append(("two more waters beside the first residue name of the nearest non-protein atoms", c_tables, js(bump("nearest_atom_not_protein", "by_residue", 0, 1, by=2))))
    lipid = lambda rows: next(i for i, r in enumerate(rows) if not int(r["nearest_atom_is_protein"]))  # noqa: E731
    out.append(("a water's nearest non-protein residue renamed in the table", c_subunit, ed(A, edit_csv(F[A], lipid, "nearest_atom_residue", "XXX"))))
    out.append(("a rank added to the tiers that the printed score would put elsewhere", c_rows, js(lambda J: J["tier_by_printed_score"].append(5))))
    # added on the third review: the new counts, the kind of evidence, the legend
    out.append(("three more confirmed waters of tier D in the core, in the table of E1 by tier", c_words, js(bump("by_tier", ARM, "D", "on", by=3))))
    out.append(("two more comparable waters of tier A in the rest, in the stored counts by tier", c_tables, js(bump("by_tier", REST, "A", "comparable", by=2))))
    out.append(("twenty more waters with no evidence in the core, in the sentence on the waters with no evidence", c_words, js(bump("by_evidence", ARM, "no evidence", "comparable", by=20))))
    out.append(("the page says the core holds fewer waters with no evidence", c_words,
                ed("where.md", F["where.md"].replace("The core holds more waters with no evidence", "The core holds fewer waters with no evidence", 1))))
    out.append(("a floor of the waters with no evidence changed", c_sets, js(bump("floors_no_evidence", "random points", 0, "on", by=10))))
    out.append(("one more found water for which the two directions of the carry disagree", c_tables, js(bump("carry_disagrees", "n"))))
    out.append(("a water's kind of evidence changed in the table", c_rows, ed(A, edit_csv(F[A], 11, "evidence_before", lambda v: MZ.EV4[1] if v != MZ.EV4[1] else MZ.EV4[2]))))
    out.append(("the legend of chain 3 given the colour of chain 4 in the viewer script", c_viewer, ed(f"{t}_where.pml", F[f"{t}_where.pml"].replace(f"# 3 ({COLOR['3']}) = ", f"# 3 ({COLOR['4']}) = ", 1))))
    # the script's own rules broken
    rule = lambda S_=S, **kw: files(*describe(a, D, S_, **kw))  # noqa: E731
    out.append(("rule: links counted within 3.2 A", c_network, rule(r_link=3.2)))
    out.append(("rule: the names of ND1 and ND2 exchanged", c_subunit, rule(nd_swap=True)))
    out.append(("rule: every chain counted as membrane-arm core", c_subunit, rule(arm_all=True)))
    out.append(("rule: all new waters added together in place of the confirmed ones", c_merged, rule(merged_all_new=True)))
    out.append(("rule: same-surroundings points matched on the region only", c_floors, rule(same_keys=())))
    out.append(("rule: 9SMI's waters moved 3 A", c_sets, rule(S_=sets(a, D, ref_shift=(3.0, 0.0, 0.0)))))
    pool = np.intersect1d(D["L"]["pool"], S["new_grid"])
    S_pool = sets(a, D, floor_pool=pool)
    out.append(("rule: matched points drawn from the p >= 0.5 points", c_floors, {"files": files(*describe(a, D, S_pool)), "X": {"S": S_pool}}))
    out = [(what, fn.__name__, f_ if "files" in f_ else {"files": f_}) for what, fn, f_ in out]
    return out + [("code: " + what, line, {"code": (old, new, level)}) for what, old, new, line, level in CODE]


def run_copy(a, X_, line, c):
    """one broken copy through the line that must fail: (state, detail)"""
    if "code" in c:
        old, new, level = c["code"]
        G = changed_script(old, new)
        if not level:
            return G["run_line"](G[line], None, None)
        D = G["load"](a) if level == "load" else X_["D"]
        S = G["sets"](a, D) if level == "sets" else X_["S"]
        Xm = G["inputs"](a, D, S, {k: X_[k] for k in INDEP})
        F = Xm["fresh"]
    else:
        G, Xm, F = globals(), {**X_, **c.get("X", {})}, c["files"]
    with tempfile.TemporaryDirectory() as d:
        for k, text in F.items():
            open(os.path.join(d, k), "w").write(text)
        return G["run_line"](G[line], {**Xm, "folder": d}, G["read_out"](d))


CRITERIA = {"(1) the sets are the 9SMI page's": ("rule: 9SMI's waters moved 3 A",),
            "(2) subunit = chain of the nearest protein atom, named from the header": ("a water's chain changed in the table", "rule: the names of ND1 and ND2 exchanged", "rule: every chain counted as membrane-arm core",
                                                                                        "code: deposited waters counted by their own chain letter"),
            "(3) network classes agree with a second implementation": ("a water's network class changed in the table", "rule: links counted within 3.2 A", "rule: all new waters added together in place of the confirmed ones",
                                                                       "code: a water's links named after the neighbouring residue or water", "code: deposited internal waters tested without being left out"),
            "(4) comparison sets are what the page says": ("rule: matched points drawn from the p >= 0.5 points", "rule: same-surroundings points matched on the region only",
                                                           "code: same-surroundings points classed 1 A away from where they are", "code: points with the new waters' surroundings carried from 1.5 A beside them"),
            "(5) the files recount to the page": ("a confirmed water marked as not seen in 9SMI", "a number typed over on the page", "a water of the viewer file moved 1 A", "the viewer script loads the file under another name",
                                                  "a count changed and every file made again from it: the folder is not what the inputs give"),
            "(7) verdicts as written": ("the verdict of E1 turned over", "code: E5 judged by any draw in place of every draw", "code: the stricter reading of E5: above the lowest draw is enough"),
            "(review) the same waters from both sides, the two states": ("code: every new water given the same 9SMI-only water", "the title of the target changed", "code: moved C-alpha atoms counted beyond 1 A in place of 2 A"),
            "(second review) the page's sentences, the carry by the check's own fit, every surroundings cell": (
                "code: the last line of the short answer: less often said where the confirmed waters are apart more often", "code: the like points of every region taken from the whole complex",
                "code: the two titles exchanged in the short answer", "code: points with the new waters' surroundings carried from 0.5 A beside them", "code: the new waters carried from 0.5 A beside them",
                "code: 9SMI's waters carried back from 0.5 A beside them", "the surroundings of the waters beside a 9SMI water changed in the membrane-arm core"),
            "(third review) counts with their base, the sentences built again, the kind of evidence, the legend lines, every naming rule": (
                "code: lead: 'together X% of them' taken of all confirmed waters, not of those in the rest", "code: stricter_text: counts the expectations that do NOT hold",
                "code: sets: the two kinds of evidence exchanged", "code: pml_text: the colour legend of the viewer script reversed", "code: SHORT: the alpha-subcomplex subunits named NDUFB",
                "code: the Where line: the core's comparable new waters as a share of all new waters, not of the comparable",
                "code: waters with a water in another structure only counted among the waters with no evidence",
                "code: the list held against the random points away from its waters, where the page speaks of those in its own sites",
                "code: the table by tier: the tiers counted in reverse order (tier A's waters under D)", "code: the carry sentence: finders beside a 9SMI water left out of the count",
                "three more confirmed waters of tier D in the core, in the table of E1 by tier", "twenty more waters with no evidence in the core, in the sentence on the waters with no evidence",
                "a water's kind of evidence changed in the table", "the legend of chain 3 given the colour of chain 4 in the viewer script")}
NO_COPY = {"c_others": "its rule is tested on a made-up git status in the made-up cases"}


def cmd_check(a):
    X_ = inputs(a)
    O = read_out(a.out)
    fails = 0
    print(f"self-check of {a.out}")
    for n, (label, fn) in enumerate(LINES):
        state, detail = run_line(fn, X_, O)
        fails += state != "ok"
        print(f"  {n + 1:2d} {state:8s}{label}" + (f"\n       {detail}" if detail else ""), flush=True)
    if a.tamper:
        print("broken copies: each must fail the line named")
        label = {fn.__name__: n for n, fn in LINES}
        copies = broken_copies(a, X_)
        caught = 0
        for what, line, c in copies:
            try:
                state, detail = run_copy(a, X_, line, c)
            except Exception as e:  # a copy that cannot be made has not been caught
                state, detail = "NOT RUN", f"{type(e).__name__}: {e}"
            ok = state == "FAIL"
            caught += ok
            print(f"  {'caught' if ok else 'NOT CAUGHT' if state == 'ok' else 'NOT RUN':10s} {what}  ->  {label[line]}\n       {detail[:230]}", flush=True)
        print(f"{caught} of {len(copies)} broken copies caught ({sum('code' in c for _, _, c in copies)} of them changes of the script's own code)")
        fails += caught != len(copies)
        have = {w for w, _, _ in copies}
        miss = [k for k, v in CRITERIA.items() if not set(v) <= have]
        print("criteria of the brief with a broken copy each: " + ("all" if not miss else "MISSING for " + "; ".join(miss)))
        bare = [n for n, fn in LINES if fn.__name__ not in {ln for _, ln, _ in copies} and fn.__name__ not in NO_COPY]
        print("lines of the check with a broken copy each: " + ("all but " + "; ".join(f"{label[k]} ({v})" for k, v in NO_COPY.items()) if not bare else "MISSING for " + "; ".join(bare)))
        fails += bool(miss) + bool(bare)
    print("PASS" if not fails else f"FAIL ({fails})")
    sys.exit(1 if fails else 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run", "check"])
    ap.add_argument("--target", default="7R44")
    ap.add_argument("--ref-name", default="9SMI")
    ap.add_argument("--ref-dir", default="data/outside", help="folder that holds <ref-name>.pdb")
    ap.add_argument("--ci-dir", default=os.environ.get("CI_DIR", "/home/user/wang-py/dowsernn/test_data"))
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--labels", default="v2")
    ap.add_argument("--published", default=MZ.PUBLISHED)
    ap.add_argument("--model", default="model")
    ap.add_argument("--missed", default="results_cionly/missed", help="the 9SMI test's results folder")
    ap.add_argument("--out", default="results_cionly/where")
    ap.add_argument("--tamper", action="store_true")
    a = ap.parse_args()
    if a.cmd == "run":
        cmd_run(a)
    else:
        cmd_check(a)


if __name__ == "__main__":
    main()
