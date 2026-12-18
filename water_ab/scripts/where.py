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
  python scripts/where.py check [--tamper]
"""
import argparse
import csv
import io
import json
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
from followup import MIN_SEP  # noqa: E402

N_DRAWS = MZ.N_DRAWS
N_SAME = 20  # draws of the random points that share the confirmed waters' surroundings
SAME = "same-surroundings points"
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
            "nearest_residues", "n_links", "links", "n_groups", "n_titr_groups", "network_class", "joins_titratable", "viewer_chain", "viewer_resnum")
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


def load(a):
    D = MZ.load(a)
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
    return {"seed": int(seed), "idx": i, "xyz": xyz[i], "new": new, "state": st, "d_ref": d, "tier": tier, "ev": ev, "score": L["score"], "p": L["p_all"][i],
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


def same_surroundings(P, net, arm_t, El, quota, seed, j):
    """one draw of random new cavity points, one per confirmed water, 2.4 A apart, each in the region and with the surroundings
    (wires.FEAT: polar atoms within 3.5 A, a carbon within 3 A, a polar atom within 3 A, deposited waters within 3.5 A) of the water whose place it takes"""
    idx, _, empty = W.draw(El, quota, np.random.default_rng([seed, j, 13]))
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
    dep_ch = W.chain_of(P, P["wx"])
    internal = cKDTree(D["internal"]).query(P["wx"])[0] < 1e-3
    for r, t in by_region(np.array([c in P["nd"] for c in dep_ch], bool), lambda m: {"n": int(m.sum()), "internal": int((m & internal).sum())}).items():
        regions[r]["deposited waters"] = t

    # subunits
    subunits = []
    for ch in sorted(P["mol"], key=lambda c: (c not in P["nd"], sub(c), c)):
        m, mo = pl["chain"] == ch, po["chain"] == ch
        subunits.append({"chain": ch, "subunit": sub(ch), "molecule": P["mol"][ch], "arm_core": int(ch in P["nd"]), "deposited": int((dep_ch == ch).sum()),
                         **{k: v for k, v in state_counts(st_n, m).items() if k in ("n", "comparable", "on")}, "on_no_evidence": int((m & (st_n == 0) & (ev_n == 3)).sum()),
                         "only": int(mo.sum()), "only_found": int((mo & found).sum())})

    # network: each point tested alone
    rows = {"confirmed new waters": (pl, st_n == 0), "confirmed, no evidence before": (pl, (st_n == 0) & (ev_n == 3)), "new waters beside a 9SMI water": (pl, st_n == 1),
            "new waters with no 9SMI water": (pl, st_n == 2), "new waters, not comparable": (pl, st_n == 3),
            "9SMI-only waters found by the list": (po, found), "9SMI-only waters not found": (po, ~found)}
    rows.update({f"matched points {j + 1}": (p_, np.ones(len(p_["arm"]), bool)) for j, p_ in enumerate(pm)})
    network = {k: by_region(p_["arm"], lambda m, p_=p_, s_=s_: {**net_counts(p_["K"], m & s_), **surr_counts(p_["surr"], m & s_)}) for k, (p_, s_) in rows.items()}
    cm = st_n == 0
    El = W.eligible(P)
    quota = W.quotas(El, pl["arm"][cm], {k: v[cm] for k, v in pl["surr"].items()}, same_keys)
    same = [same_surroundings(P, net, T_["arm"], El, quota, S["seed"], j) for j in range(N_SAME)]
    for j, d_ in enumerate(same):
        network[f"{SAME} {j + 1}"] = by_region(d_["arm"], lambda m, d_=d_: {**net_counts(d_["K"], m), **surr_counts(d_["surr"], m)})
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
    for j, d_ in enumerate(same):
        merged[f"{SAME} {j + 1}, same number"] = d_["merged"]
    merged["9SMI-only waters found by the list, at 9SMI's positions"] = [int(found.sum())] + net.merged(S["only_xyz"][found], T_["arm"])
    merged["the list's waters that find them, at the list's positions"] = [len(kf)] + net.merged(S["xyz"][kf], T_["arm"])
    merged["9SMI-only waters not found, at 9SMI's positions"] = [int((~found).sum())] + net.merged(S["only_xyz"][~found], T_["arm"])
    lab0 = net.lab
    groups = {"groups": int(len(np.unique(lab0))), "groups that hold a titratable residue": int(len(np.unique(lab0[:net.nR]))),
              "groups that hold a titratable residue of the membrane-arm core": int(len(np.unique(lab0[:net.nR][T_["arm"]]))),
              "titratable residues": int(net.nR), "deposited waters": int(net.nW), "residues named but without a side chain": int(T_["no_side_chain"])}

    # the two tables of waters
    k_new = np.flatnonzero(new)
    A_rows = []
    for c, k in enumerate(k_new):
        K = pl["K"][c]
        A_rows.append(dict(zip(NEW_COLS, [int(k) + 1, S["tier"][k], f"{S['p'][k]:.4f}", f"{S['score'][k]:.4f}", *(f"{v:.3f}" for v in S["xyz"][k]), STATE[st[k]],
                                          f"{S['d_ref'][k]:.2f}" if st[k] < 3 and np.isfinite(S["d_ref"][k]) else "", MZ.EV4[ev[k]], pl["chain"][c], sub(pl["chain"][c]),
                                          P["mol"][pl["chain"][c]], int(pl["arm"][c]), pl["near"][c], len(pl["links"][c]), link_text(P, net, pl["links"][c]), int(K[0]), int(K[1]),
                                          KLASS[min(int(K[0]), 2)], int(K[1] >= 2), ("2" if ev[k] == 3 else "1") if st[k] == 0 else "", int(k) + 1 if st[k] == 0 else ""])))
    B_rows = []
    order = np.concatenate([np.flatnonzero(found), np.flatnonzero(~found)])
    num = {int(c): n + 1 for n, c in enumerate(order)}
    for c in range(len(S["only"])):
        K, w, k = po["K"][c], S["only"][c], S["only_k"][c]
        B_rows.append(dict(zip(REF_COLS, [D["ref_label"][w], *(f"{v:.3f}" for v in D["ref_xyz"][w]), *(f"{v:.3f}" for v in S["only_xyz"][c]), int(found[c]),
                                          int(k) + 1 if found[c] else "", S["tier"][k] if found[c] else "", f"{S['only_d'][c]:.2f}", po["chain"][c], sub(po["chain"][c]),
                                          P["mol"][po["chain"][c]], int(po["arm"][c]), po["near"][c], len(po["links"][c]), link_text(P, net, po["links"][c]), int(K[0]), int(K[1]),
                                          KLASS[min(int(K[0]), 2)], int(K[1] >= 2), "3" if found[c] else "4", num[c]])))
    J = {"target": a.target, "ref": a.ref_name, "seed": S["seed"],
         "sets": {"new": int(new.sum()), "comparable": int((new & (st < 3)).sum()), "on": int(conf.sum()), "on_no_evidence": int((conf & (ev == 3)).sum()),
                  "only": int(len(S["only"])), "only_found": int(found.sum())},
         "regions": regions, "subunits": subunits, "network": network, "merged": merged, "groups": groups,
         "nd_chains": {n: c for c, n in sorted(P["nd"].items(), key=lambda t: t[1])},
         "near_wall_pct": {"new waters": round(100 * S["near_wall"], 1), **{f"matched points {j + 1}": round(100 * m["near_wall"], 1) for j, m in enumerate(S["matched"])}},
         "same_surroundings": {"draws": N_SAME, "matched_on": ["region"] + list(same_keys), "places_left_empty": [d_["empty"] for d_ in same], "eligible_points": int(len(El["xyz"])),
                               "strata_of_the_confirmed": len(strata(pl["arm"][cm], {k: v[cm] for k, v in pl["surr"].items()})),
                               "strata_equal": [strata(d_["arm"], d_["surr"]) == strata(pl["arm"][cm], {k: v[cm] for k, v in pl["surr"].items()}) for d_ in same]},
         "settings": {"link": r_link, "on": MATCH_R, "beside": MIN_SEP, "draws": N_DRAWS, "residues": W.MAIN_SET, "G_INT": X.G_INT, "near_wall": MZ.NEAR_WALL}}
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
    n = sum(v["holds"] for v in t.values())
    end = {2: "Both hold against the stricter floor as well.", 1: "Only one of the two holds against the stricter floor.",
           0: "Neither holds against the stricter floor: the confirmed waters link the network no more than free cavity points with the same surroundings."}[n]
    return (f"E3 and E5 are judged against matched points, as written. Against the same-surroundings points ({ns} draws, added after the first run): "
            f"apart {t['E3']['value']:.1f}% against {mean_rng(t['E3']['draws'])}% ({t['E3']['side']}); groups that hold a titratable residue fewer "
            f"{t['E5']['value']:,} against {mean_rng(t['E5']['draws'], '{:.0f}')} ({t['E5']['side']}). {end}")


# ----------------------------------------------------------------------------- the page and the files
def rng(v, f="{:.1f}"):
    lo, hi = f.format(min(v)), f.format(max(v))
    return lo if lo == hi else f"{lo}-{hi}"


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


def links_of(links):
    """a water's links without the distances: residues as chain:name+number, a deposited water as `water chain:number`"""
    out = []
    for t in links.split("; "):
        if t:
            lab = t.rsplit(" ", 1)[0]
            out.append("water " + lab.split(":")[0] + ":" + lab.split(":")[1][3:] if ":HOH" in lab else lab)
    return ", ".join(out)


def per_floor(J, region):
    """the list's confirmed share as a multiple of the matched points' mean share"""
    return on_share(J["regions"][region]["new waters"]) / float(np.mean(draws(J, None, region, "regions")))


def lead(J):
    S, R, N, M = J["sets"], J["regions"], J["network"], J["merged"]
    a, r = R[ARM]["new waters"], R[REST]["new waters"]
    c, nd = N["confirmed new waters"], J["settings"]["draws"]
    core = sorted([s for s in J["subunits"] if s["arm_core"]], key=lambda s: -s["on"])
    other = sorted([s for s in J["subunits"] if not s["arm_core"]], key=lambda s: (-s["on"], s["subunit"]))[:3]
    ne_a, ne_r = R[ARM]["confirmed, no evidence before"], R[REST]["confirmed, no evidence before"]
    j_all, j_arm = same_draws(J, "joins 2+ groups"), same_draws(J, "joins 2+ groups", ARM)
    x_all, x_arm = rate(J, "confirmed new waters", "joins 2+ groups"), rate(J, "confirmed new waters", "joins 2+ groups", ARM)
    m, sm = M["confirmed new waters"], same_merged(J, 2)
    return [f"- **Where:** {a['on']:,} of the {S['on']:,} confirmed new waters ({pct(a['on'], S['on']):.0f}%) lie in the membrane-arm core (the seven ND subunits): "
            + ", ".join(f"{s['subunit']} {s['on']:,}" for s in core) + f". The other {r['on']:,} lie in the rest of the complex, most in "
            + ", ".join(f"{s['subunit']} ({s['on']:,})" for s in other) + ".",
            f"- **Share confirmed:** {on_share(a):.1f}% of the comparable new waters in the membrane-arm core, {on_share(r):.1f}% in the rest. Matched points are confirmed at "
            f"{rng(draws(J, None, ARM, 'regions'))}% and {rng(draws(J, None, REST, 'regions'))}%: the list's share is {per_floor(J, ARM):.1f} times its matched points' in the core "
            f"and {per_floor(J, REST):.1f} times in the rest.",
            f"- **Waters with no evidence before:** {ne_a:,} of the core's {a['on']:,} confirmed waters ({pct(ne_a, a['on']):.0f}%) had neither a density peak nor a water in another structure, "
            f"against {ne_r:,} of {r['on']:,} ({pct(ne_r, r['on']):.0f}%) in the rest.",
            f"- **What they would link:** tested alone, {c[ALL]['joins 2+ groups']:,} of the {S['on']:,} ({x_all:.1f}%) would join two or more groups of 7R44's network; "
            f"random points with the same surroundings do so at {mean_rng(j_all)}% ({side(x_all, j_all)}). In the membrane-arm core: {c[ARM]['joins 2+ groups']:,} of {c[ARM]['n']:,} "
            f"({x_arm:.1f}%) against {mean_rng(j_arm)}% ({side(x_arm, j_arm)}). {c[ARM]['joins titratable residues']:,} waters of the core would join groups that each hold a titratable residue; "
            "they are listed below.",
            f"- **Added together,** the {m[0]:,} confirmed new waters leave {m[2]:,} fewer groups that hold a titratable residue ({m[3]:,} of the membrane-arm core); "
            f"the same number of same-surroundings points {mean_rng(sm, '{:.0f}')} ({side(m[2], sm)}), of matched points "
            f"{rng([M[f'matched points {j + 1}, same number'][2] for j in range(nd)], '{:,}')}.",
            "- **So:** " + {2: "the confirmed waters link the network more than free cavity points with the same surroundings.",
                            1: "against free cavity points with the same surroundings the confirmed waters link more by one of the two measures only.",
                            0: "the confirmed waters are real places for a water, but they link the network no more than free cavity points with the same surroundings do. "
                               "The page says where they are; it does not show that the list picks out linking positions."}[sum(v["holds"] for v in stricter(J).values())]]


def render(J, A_rows, B_rows):
    S, R, N, M, E, G = J["sets"], J["regions"], J["network"], J["merged"], J["expectations"], J["groups"]
    nd, ns = J["settings"]["draws"], J["same_surroundings"]["draws"]
    o = [f"# Where the waters of the 9SMI test sit in {J['target']}", "",
         f"Made by `scripts/where.py run`; every count is recomputed by `scripts/where.py check`. The sets are those of `results_cionly/missed` "
         f"(bovine {J['target']}, 2.40 A, against {J['ref']}, the same enzyme at 2.01 A, which no training, label or evidence step read). "
         "Subunit names, the membrane-arm core and the network test are those of `results_cionly/wires`. Nothing was tuned on this page.", "",
         "## Short answer", "", *lead(J), "",
         "## Words", "",
         f"- **New water:** a water of the list more than {MIN_SEP} A from every water of {J['target']}'s deposited model ({S['new']:,}; {S['comparable']:,} can be compared in {J['ref']}).",
         f"- **Confirmed:** a new water with a {J['ref']} water within {MATCH_R:g} A ({S['on']:,}; {S['on_no_evidence']:,} of them had no evidence before: no density peak, no water in another structure).",
         f"- **{J['ref']}-only water:** a {J['ref']} water in a cavity of {J['target']}, more than {MIN_SEP} A from every deposited water of {J['target']} ({S['only']:,}); "
         f"*found* = a water of the list within {MATCH_R:g} A ({S['only_found']:,}).",
         f"- **Subunit:** the chain of the nearest protein atom of {J['target']}, named from the PDB header. **Membrane-arm core:** that chain is one of the seven ND subunits "
         f"({', '.join(f'{n} = chain {c}' for n, c in J['nd_chains'].items())}).",
         f"- **Network:** the titratable side chains ({J['settings']['residues']}; {G['titratable residues']:,}) and the deposited waters ({G['deposited waters']:,}) of {J['target']}, "
         f"linked when two of their N or O atoms lie within {J['settings']['link']} A. A **group** is a connected part ({G['groups']:,} groups; a lone residue or water is a group of one). "
         "A point tested alone is *apart* (no link), in *one group*, or *joins 2+ groups*. The models have no hydrogens: a link is a distance, not a proven hydrogen bond.",
         f"- **Matched points:** random new cavity points, {MIN_SEP} A apart, as far from the nearest atom as the list's new waters ({nd} draws; the floor of the 9SMI page).",
         f"- **Same-surroundings points:** random new cavity points, {MIN_SEP} A apart, one for each confirmed new water, in its region and with its surroundings: the number of N and O atoms "
         f"within 3.5 A, a carbon within 3 A or not, an N or O atom within 3 A or not, the number of deposited waters within 3.5 A ({ns} draws; the wire page's rule). "
         "Used for the network test only.", "",
         "## Table 1. By region", "",
         "| | new waters | comparable | confirmed | matched points confirmed | confirmed with no evidence before | " + f"{J['ref']}-only waters | found by the list | deposited waters of {J['target']} |",
         "|---|---|---|---|---|---|---|---|---|"]
    for r in REGIONS:
        t, q = R[r]["new waters"], R[r]["9SMI-only waters"]
        o.append(f"| {r} | {t['n']:,} | {t['comparable']:,} | {t['on']:,} ({on_share(t):.1f}%) | {rng(draws(J, None, r, 'regions'))}% | {R[r]['confirmed, no evidence before']:,} | "
                 f"{q['n']:,} | {n_pct(q['found'], q['n'])} | {R[r]['deposited waters']['n']:,} |")
    o += ["", f"Confirmed: per cent of the comparable new waters. Matched points: the same share for the {nd} draws. "
          f"The list's share is {per_floor(J, ARM):.1f} times its matched points' mean in the membrane-arm core and {per_floor(J, REST):.1f} times in the rest.", "",
          "## Table 2. By subunit", "",
          f"| subunit | chain | deposited waters | new waters | comparable | confirmed | no evidence before | {J['ref']}-only waters | found by the list |", "|---|---|---|---|---|---|---|---|---|"]
    core = [s for s in J["subunits"] if s["arm_core"]]
    other = sorted([s for s in J["subunits"] if not s["arm_core"]], key=lambda s: (-s["on"], s["subunit"]))
    shown = core + other[:8]
    for s in shown:
        o.append(f"| {s['subunit']} | {s['chain']} | {s['deposited']:,} | {s['n']:,} | {s['comparable']:,} | {n_pct(s['on'], s['comparable'])} | {s['on_no_evidence']:,} | {s['only']:,} | {n_pct(s['only_found'], s['only'])} |")
    rest = other[8:]
    o += [f"| the other {len(rest)} subunits | | {sum(s['deposited'] for s in rest):,} | {sum(s['n'] for s in rest):,} | {sum(s['comparable'] for s in rest):,} | "
          f"{n_pct(sum(s['on'] for s in rest), sum(s['comparable'] for s in rest))} | {sum(s['on_no_evidence'] for s in rest):,} | {sum(s['only'] for s in rest):,} | "
          f"{n_pct(sum(s['only_found'] for s in rest), sum(s['only'] for s in rest))} |", "",
          "The seven ND subunits first, then the eight other subunits with the most confirmed waters. Short names other than ND are made from the header's molecule names by rule "
          "(iron-sulfur protein 2 -> NDUFS2, 1 alpha subcomplex subunit 9 -> NDUFA9); the header's names are in the CSV files.", "",
          "## Table 3. What a water would link, tested alone", ""]
    for r in (ALL, ARM):
        o += [f"**{r}**", "", "| | n | apart | one group | joins 2+ groups | joins titratable residues | carbon within 3 A | no polar atom within 3.5 A | no deposited water within 3.5 A |",
              "|---|---|---|---|---|---|---|---|---|"]
        for row in ("confirmed new waters", "confirmed, no evidence before", "new waters beside a 9SMI water", "new waters with no 9SMI water",
                    "9SMI-only waters found by the list", "9SMI-only waters not found", "deposited internal waters, each left out"):
            t = N[row][r]
            o.append(f"| {row} | {t['n']:,} | " + " | ".join(f"{pct(t[k], t['n']):.1f}%" for k in NET[1:] + SURR) + " |")
        o.append(f"| points with the surroundings of the confirmed new waters ({ns} draws) | {rng([N[f'{SAME} {j + 1}'][r]['n'] for j in range(ns)], '{:,}')} | "
                 + " | ".join(mean_rng(same_draws(J, k, r)) + "%" for k in NET[1:] + SURR) + " |")
        o.append(f"| matched points ({nd} draws) | {rng([N[f'matched points {j + 1}'][r]['n'] for j in range(nd)], '{:,}')} | "
                 + " | ".join(rng(draws(J, k, r)) + "%" for k in NET[1:] + SURR) + " |")
        o.append("")
    nw, emp = J["near_wall_pct"], J["same_surroundings"]["places_left_empty"]
    o += [f"The {J['ref']}-only waters are tested at {J['ref']}'s positions carried into {J['target']}; the new waters at the list's grid points. "
          "The last three columns describe the place, not the test: they show how far the rows differ in their surroundings. "
          f"Matched points share the list's distance to the nearest atom and nothing else (less than {J['settings']['near_wall']} A from the nearest atom: "
          f"{nw['new waters']:.1f}% of the new waters, {rng([nw[f'matched points {j + 1}'] for j in range(nd)])}% of the matched points). "
          f"Same-surroundings points: mean of {ns} draws with the lowest and highest draw; places a draw could not fill {MIN_SEP} A apart: {rng(emp, '{:,}')} of {S['on']:,}.", "",
          "## Table 4. Sets of waters added together", "",
          "| waters added to the network | n | groups fewer | groups that hold a titratable residue fewer | of the membrane-arm core fewer |", "|---|---|---|---|---|"]
    mm = [M[f"matched points {j + 1}, same number"] for j in range(nd)]
    for k, v in M.items():
        if k.startswith(("matched points", SAME)):
            continue
        o.append(f"| {k} | {v[0]:,} | {v[1]:,} | {v[2]:,} | {v[3]:,} |")
        if k == "confirmed new waters":
            o.append(f"| points with their surroundings, same number ({ns} draws) | {rng(same_merged(J, 0), '{:,}')} | " + " | ".join(mean_rng(same_merged(J, c), "{:.0f}") for c in (1, 2, 3)) + " |")
            o.append(f"| matched points, same number ({nd} draws) | " + " | ".join(rng([v_[c] for v_ in mm], "{:,}") for c in range(4)) + " |")
    o += ["", f"Before any water is added the network has {G['groups']:,} groups; {G['groups that hold a titratable residue']:,} hold a titratable residue, "
          f"{G['groups that hold a titratable residue of the membrane-arm core']:,} one of the membrane-arm core. A set that removes a group has linked it to another.", "",
          "## Confirmed new waters of the membrane-arm core that would join titratable residues", ""]
    lk, lr = linking(A_rows), linking_ref(B_rows)
    o += [f"{len(lk):,} waters; " + (f"the {TOP} with the best score:" if len(lk) > TOP else "all of them:"), "",
          "| rank | tier | subunit | evidence before | linked to | nearest 9SMI water |", "|---|---|---|---|---|---|"]
    for x in lk[:TOP]:
        o.append(f"| {x['rank']} | {x['tier']} | {x['subunit']} | {'none' if x['evidence_before'] == NEITHER else 'yes'} | {links_of(x['links'])} | {x['dist_9SMI_water']} A |")
    o += ["", "Residues as chain:name+number of the deposited model; `water` = a deposited water of it. A water joins titratable residues when two of the groups it links hold one: "
          "a group can be reached through a deposited water. All waters with their links are in `new_waters_7R44.csv`.", "",
          f"## {J['ref']}-only waters of the membrane-arm core that would join titratable residues", "",
          f"{len(lr):,} waters, at {J['ref']}'s positions; {sum(int(x['found_by_list']) for x in lr):,} of them found by the list:", "",
          f"| {J['ref']} water | subunit | found by the list | rank, tier | linked to |", "|---|---|---|---|---|"]
    for x in lr[:TOP]:
        o.append(f"| {x['water_9SMI'].rsplit(':', 1)[0]} | {x['subunit']} | {'yes' if int(x['found_by_list']) else 'no'} | "
                 f"{(str(x['list_rank']) + ', ' + x['list_tier']) if int(x['found_by_list']) else ''} | {links_of(x['links'])} |")
    o += ["", f"Links counted from {J['ref']}'s position: a found water can link other groups here than the list's grid point does in the table above.", "",
          "## Written down before the run", "",
          "| | expectation | values | chance if there were no effect | |", "|---|---|---|---|---|"]
    fm = {"E1": lambda v: f"{v[0]:.1f}% core, {v[1]:.1f}% rest", "E2": lambda v: f"{v[0]:.1f}% against {v[1]:.1f}%", "E3": lambda v: f"{v[0]:.1f}% against {rng(v[1:])}%",
          "E4": lambda v: f"{v[0]:.1f}% found, {v[1]:.1f}% not found", "E5": lambda v: f"{v[0]:,} against {rng(v[1:], '{:,}')}"}
    for k, e in E.items():
        o.append(f"| {k} | {e['says']} | {fm[k](e['values'])} | {e['chance']} | **{e['verdict']}** |")
    held = [k for k, e in E.items() if e["verdict"] == "holds"]
    o += ["", f"{len(held)} of {len(E)} hold ({', '.join(held) if held else 'none'}). The brief with these lines was committed before the script existed.", "",
          stricter_text(J), "",
          "## How to read it", "",
          f"- **Confirmed means seen in {J['ref']}, not proven.** {J['ref']} models waters where its map is good. A region where few new waters are confirmed can be a region where {J['ref']} shows few waters "
          "(Table 2 gives the deposited and the 9SMI-only waters beside the new ones).",
          "- **A water that joins groups is a place where a water could link them.** It does not show that protons move there, and the page does not say which residues form a proton path: "
          "it lists the residues each water links, read from the model.",
          "- **The rows of Table 3 differ in their surroundings**, and the class of a point follows its surroundings (the wire page measured this). A difference between two rows is a description, "
          "not an effect of being confirmed; only the same-surroundings row is a like-for-like comparison, and only for the confirmed new waters.",
          f"- **One pair of structures from one laboratory**, in different states: where the two differ, a water of one has no place in the other.",
          f"- The list's waters sit on a 0.5 A grid, up to {MATCH_R:g} A from the {J['ref']} water that confirms them; a link within {J['settings']['link']} A is counted from the grid point.", "",
          "## Changed after the first run", "",
          f"- Added: the same-surroundings points (Tables 3 and 4, {ns} draws). The first run held the network classes against matched points only, which share the distance to the nearest atom "
          "but not the chemistry of the place. E3 and E5 are judged against matched points, as written; the same-surroundings rows stand beside them.",
          f"- Added: the list of {J['ref']}-only waters that would join titratable residues; deposited waters among a water's links (the first run printed the residues only); "
          "the list's share as a multiple of its matched points' (Table 1); the short answer in place of one sentence.",
          "- No count of the first run changed.", "",
          "## Files", "",
          f"- `new_waters_7R44.csv`: the {S['new']:,} new waters with rank, tier, scores, position, state in {J['ref']} (`in_9SMI`), evidence before, subunit, nearest residues, links and network class.",
          f"- `waters_9SMI_only.csv`: the {S['only']:,} {J['ref']}-only waters with their {J['ref']} label, both positions, found or not, subunit, links and network class.",
          f"- `7R44_where.pdb`, `7R44_where.pml`: for PyMOL, in {J['target']}'s frame (`pymol 7R44_where.pml`). " + " ".join(f"Chain {c} ({COLOR[c]}): {t}." for c, t in CHAIN.items()),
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
    t, core = J["target"], "+".join(J["nd_chains"].values())
    o = [f"# PyMOL: where the waters of the 9SMI test sit in {t}, next to the deposited model. Run in this folder: pymol {t}_where.pml",
         f"fetch {t}, deposited, async=0", f"# or: load /your/path/{t}.pdb, deposited", f"load {t}_where.pdb, {OBJ}", f"hide everything, {OBJ}", f"show spheres, {OBJ}",
         f"set sphere_scale, 0.35, {OBJ}"]
    o += [f"color {COLOR[c]}, {OBJ} and chain {c}" for c in CHAIN]
    o += [f"# {c} ({COLOR[c]}) = {txt}" for c, txt in CHAIN.items()]
    o += [f"# always select with '{OBJ} and ...'. The list's score is the occupancy of chains 1 and 2:  select strong, {OBJ} and chain 1+2 and q > 0.35",
          f"select arm_core, deposited and chain {core}", "deselect",
          f"# one water, e.g. rank 12:  zoom {OBJ} and chain 1+2 and resi 12, 12;  show sticks, byres (deposited within 5 of ({OBJ} and chain 1+2 and resi 12))",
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
# union-find: nothing of wires.py or common.py is used for the numbers it compares with.
TITR2 = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2"), "HIS": ("ND1", "NE2"), "LYS": ("NZ",), "ARG": ("NE", "NH1", "NH2"), "TYR": ("OH",)}
ND_7R44 = {"H": "ND1", "N": "ND2", "A": "ND3", "M": "ND4", "K": "ND4L", "L": "ND5", "J": "ND6"}  # typed from the COMPND records of 7R44
R_LINK2, R_POLAR2, R_CARBON2, NPOL_CAP2, NWAT_CAP2 = 3.5, 3.5, 3.0, 5, 2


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
        self.ax, self.an, self.nR, self.r = R["xyz"][t], np.array([ids[k] for k in key], int), len(ids), r
        self.arm = np.array([k[0] in arm_chains for k in ids], bool)
        self.wx = R["xyz"][R["water_O"]]
        self.p = list(range(self.nR + len(self.wx)))
        for i, j in near2(self.ax, self.ax, r):
            if self.an[i] != self.an[j]:
                self.join(self.p, self.an[i], self.an[j])
        for i, j in near2(self.wx, self.wx, r):
            if i != j:
                self.join(self.p, self.nR + i, self.nR + j)
        for i, j in near2(self.wx, self.ax, r):
            self.join(self.p, self.nR + i, self.an[j])

    @staticmethod
    def join(p, x, y):
        x, y = find(p, int(x)), find(p, int(y))
        if x != y:
            p[x] = y

    def nodes(self, q):
        """per point: the nodes it links (a residue once)"""
        out = [set() for _ in q]
        for i, j in near2(q, self.ax, self.r):
            out[i].add(int(self.an[j]))
        for i, j in near2(q, self.wx, self.r):
            out[i].add(self.nR + int(j))
        return out

    def klass(self, q):
        """per point: links, groups among the linked nodes, groups among them that hold a titratable residue"""
        p = list(self.p)
        has = {find(p, n) for n in range(self.nR)}
        out = []
        for nd_ in self.nodes(np.atleast_2d(q)):
            g = {find(p, n) for n in nd_}
            out.append((len(nd_), len(g), len(g & has)))
        return np.array(out, int).reshape(-1, 3)

    def merged(self, pts):
        """a set of points added together: groups fewer among the nodes; among the residues; among the residues of the membrane-arm core"""
        n0, p = len(self.p), list(self.p) + list(range(len(self.p), len(self.p) + len(pts)))
        count = lambda pp: [len({find(pp, n) for n in range(n0)}), len({find(pp, n) for n in range(self.nR)}), len({find(pp, n) for n in np.flatnonzero(self.arm)})]  # noqa: E731
        before = count(list(self.p))
        for c, nd_ in enumerate(self.nodes(pts)):
            for n in nd_:
                self.join(p, n0 + c, n)
        for i, j in near2(pts, pts, self.r):
            if i != j:
                self.join(p, n0 + i, n0 + j)
        return [b_ - a_ for b_, a_ in zip(before, count(p))]


def surr2(R, q, chunk=32):
    """per point: [a carbon within 3 A, no N or O atom within 3.5 A, no deposited water within 3.5 A, the stratum the same-surroundings points are matched on]"""
    nw = ~R["water"]
    pol, car, wat = R["xyz"][nw & np.isin(R["el"], ["N", "O"])], R["xyz"][nw & (R["el"] == "C")], R["xyz"][R["water_O"]]
    out = []
    for i in range(0, len(q), chunk):
        x = q[i:i + chunk]
        dp, dc, dw = (np.sqrt(((x[:, None, :] - Y[None]) ** 2).sum(2)) for Y in (pol, car, wat))
        npol, carbon, close, nwat = np.minimum((dp <= R_POLAR2).sum(1), NPOL_CAP2), dc.min(1) <= R_CARBON2, dp.min(1) <= R_CARBON2, np.minimum((dw <= R_POLAR2).sum(1), NWAT_CAP2)
        out += [(int(c), int(n == 0), int(w == 0), (int(n), int(c), int(cl), int(w))) for n, c, cl, w in zip(npol, carbon, close, nwat)]
    return out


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


# ---- the lines of the check. Each returns the list of what is wrong ([] = ok). X: the inputs read again, O: the output folder read from disk
def c_sets(X_, O):
    m = json.load(open(os.path.join(X_["a"].missed, "missed.json")))
    want = {"new": m["rows"]["model|new"]["n"], "comparable": m["rows"]["model|new"]["comparable"], "on": m["rows"]["model|new"]["on"],
            "on_no_evidence": m["by_evidence"]["model"][NEITHER]["on"], "only": m["reverse"]["missed_in_a_cavity"], "only_found": m["reverse"]["lists"]["model"]["found"]}
    return diff_counts(want, O["J"]["sets"], "sets")


def c_rows(X_, O):
    """the rows are the published list's rows and the points this script computed; the 9SMI waters are 9SMI's"""
    bad, S, a = [], X_["S"], X_["a"]
    pub = {int(r["rank"]): r for r in csv.DictReader(open(a.published)) if r["structure"] == a.target}
    cut = json.load(open(os.path.join(a.model, "model.json")))["tier_cutoffs"]
    # the published list prints p and the score to four decimals and has no tier column: the cut-offs are applied again to the stored score of that rank
    tier = lambda rank: "ABCD"[sum(float(S["score"][rank - 1]) < cut[t] for t in "ABC")] if 0 < rank <= len(S["score"]) else "?"  # noqa: E731
    n = sum(1 for r in O["A"] if int(r["rank"]) not in pub or any(abs(float(r[c]) - float(pub[int(r["rank"])][c])) > 5e-4 for c in "xyz")
            or r["order_score"] != pub[int(r["rank"])]["order_score"] or r["p"] != pub[int(r["rank"])]["p"]
            or r["tier"] != tier(int(r["rank"])) or not pub[int(r["rank"])]["class"].startswith("new"))
    bad += [f"{n:,} new waters differ from the published row of their rank"] if n else []
    if len(O["A"]) != int(S["new"].sum()) or np.abs(xyz_of(O["A"]) - S["xyz"][S["new"]]).max() > 6e-4:
        bad.append("the new waters' positions are not the list's")
    if len(O["B"]) != len(S["only"]) or np.abs(xyz_of(O["B"]) - S["only_xyz"]).max() > 6e-4:
        bad.append("the 9SMI-only waters' positions are not the carried positions")
    ref = X_["Rref"]
    lab = {f"{c.strip() or '_'}:{rs}{i}:{n_}": x for c, rs, i, n_, x in zip(ref["chain"][ref["water_O"]], ref["res"][ref["water_O"]], ref["resid"][ref["water_O"]], ref["name"][ref["water_O"]], ref["xyz"][ref["water_O"]])}
    n = sum(1 for r in O["B"] if r["water_9SMI"] not in lab or np.abs(lab[r["water_9SMI"]] - np.array([float(r[c]) for c in ("x_9SMI", "y_9SMI", "z_9SMI")])).max() > 6e-4)
    bad += [f"{n:,} 9SMI-only waters are not the 9SMI water of their label"] if n else []
    return bad


def c_subunit(X_, O):
    bad, R, (mol, nd) = [], X_["R"], X_["head"]
    if nd != ND_7R44:
        return [f"the header's ND chains read again are {nd}"]
    prot = R["rec"] == "ATOM"
    px, pc = R["xyz"][prot & ~R["water"]], R["chain"][prot & ~R["water"]]
    for name, rows in (("new waters", O["A"]), ("9SMI-only waters", O["B"])):
        q = xyz_of(rows)
        ch = np.concatenate([pc[((q[i:i + 48, None, :] - px[None]) ** 2).sum(2).argmin(1)] for i in range(0, len(q), 48)])
        n = sum(r["protein_chain"] != c for r, c in zip(rows, ch))
        bad += [f"{name}: {n:,} with another chain than the nearest protein atom's"] if n else []
        n = sum(r["molecule"] != mol[c] or r["subunit"] != short_name(mol[c], ND_7R44.get(c)) or int(r["arm_core"]) != int(c in ND_7R44) for r, c in zip(rows, ch))
        bad += [f"{name}: {n:,} with another molecule, subunit name or region than the header gives"] if n else []
    want = {ND_7R44[c]: c for c in ND_7R44}
    bad += [f"nd_chains: {O['J']['nd_chains']}"] if O["J"]["nd_chains"] != dict(sorted(want.items())) else []
    return bad


def c_network(X_, O):
    """the class of every water by the second implementation, at the positions this script computed"""
    bad, S, net = [], X_["S"], X_["net2"]
    for name, rows, q in (("new waters", O["A"], S["xyz"][S["new"]]), ("9SMI-only waters", O["B"], S["only_xyz"])):
        if len(rows) != len(q):
            bad.append(f"{name}: {len(rows):,} rows for {len(q):,} points")
            continue
        K = net.klass(q)
        n = sum((int(r["n_links"]), int(r["n_groups"]), int(r["n_titr_groups"])) != tuple(int(v) for v in k) or r["network_class"] != KLASS[min(int(k[1]), 2)]
                or int(r["joins_titratable"]) != int(k[2] >= 2) or len([t for t in r["links"].split("; ") if t]) != int(k[0]) for r, k in zip(rows, K))
        bad += [f"{name}: {n:,} with other links, groups or class than the second implementation finds"] if n else []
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
    return {"sets": sets_, "regions": regions, "subunits": {c: {k: int(v) for k, v in t.items()} for c, t in sub.items()}, "network": {k: reg(v, net) for k, v in rows.items()}}


def c_tables(X_, O):
    J, T = O["J"], tables_of(O["A"], O["B"])
    got = {"sets": J["sets"], "regions": J["regions"], "network": J["network"],
           "subunits": {s["chain"]: s for s in J["subunits"]}}
    bad = diff_counts({k: v for k, v in T.items() if k != "subunits"}, got)
    bad += diff_counts(T["subunits"], got["subunits"], "subunits")
    bad += [f"subunits/{s['chain']}: counts in the page, no water in the tables" for s in J["subunits"] if s["chain"] not in T["subunits"] and (s["n"] or s["only"])]
    if expectations(J) != J["expectations"]:
        bad.append("the verdicts stored are not those the stored counts give")
    return bad


def c_merged(X_, O):
    """Table 4 by the second implementation, for the sets the CSV files mark"""
    S, net, M = X_["S"], X_["net2"], O["J"]["merged"]
    qa, qb = S["xyz"][S["new"]], S["only_xyz"]
    if len(O["A"]) != len(qa) or len(O["B"]) != len(qb):
        return ["the tables do not have the points' number of rows"]
    conf = np.array([r["in_9SMI"] == "on" for r in O["A"]], bool)
    found = np.array([int(r["found_by_list"]) == 1 for r in O["B"]], bool)
    want = {"confirmed new waters": [int(conf.sum())] + net.merged(qa[conf]), "9SMI-only waters found by the list, at 9SMI's positions": [int(found.sum())] + net.merged(qb[found]),
            "9SMI-only waters not found, at 9SMI's positions": [int((~found).sum())] + net.merged(qb[~found])}
    return [f"{k}: {M[k]} in the page, {v} by the second implementation" for k, v in want.items() if M[k] != v]


def c_floors(X_, O):
    """the random sets are what the page says they are"""
    bad, S, R, D, J = [], X_["S"], X_["R"], X_["D"], O["J"]
    xyz = D["L"]["xyz"]
    wat = R["xyz"][R["water_O"]]
    dw = cKDTree(wat).query(xyz)[0]
    new_grid = np.flatnonzero(dw > MIN_SEP)
    # the stored waters are single precision: a grid point exactly 2.4 A from a water can fall on either side. Everywhere else the script's pool must be every new point
    odd = np.setxor1d(new_grid, S["new_grid"])
    if len(odd) and np.abs(dw[odd] - MIN_SEP).max() > 1e-3:
        bad.append(f"the pool of new cavity points differs from the file's in {len(odd):,} points away from the {MIN_SEP} A limit")
    d_atom = cKDTree(R["xyz"][~R["water"]]).query(xyz)[0]
    target = d_atom[S["idx"][S["new"]]]
    for j, m in enumerate(S["matched"]):
        again = MZ.matched_points(xyz, S["new_grid"], d_atom, target, np.random.default_rng([S["seed"], j, 7]))
        if len(again) != len(m["idx"]) or (again != m["idx"]).any():
            bad.append(f"matched points {j + 1} are not a draw from every new cavity point")
        if (dw[m["idx"]] <= MIN_SEP - 1e-3).any():
            bad.append(f"matched points {j + 1} hold points that are not new")
        if abs(100 * float((d_atom[m["idx"]] < MZ.NEAR_WALL).mean()) - 100 * float((target < MZ.NEAR_WALL).mean())) > 1.0:
            bad.append(f"matched points {j + 1} are not as far from the nearest atom as the new waters")
    SS = J["same_surroundings"]
    if SS["matched_on"] != ["region"] + list(W.FEAT) or not all(SS["strata_equal"]):
        bad.append(f"same-surroundings points are matched on {SS['matched_on']}; strata equal in {sum(SS['strata_equal'])} of {len(SS['strata_equal'])} draws")
    # draw 1 again, and its surroundings counted by plain distances
    P, net = D["P"], X_["net"]
    pl = X_["place_new"]
    cm = S["state"][S["new"]] == 0
    El = X_["eligible"]
    d1 = same_surroundings(P, net, X_["T"]["arm"], El, W.quotas(El, pl["arm"][cm], {k: v[cm] for k, v in pl["surr"].items()}, W.FEAT), S["seed"], 0)
    row = by_region(d1["arm"], lambda m: {**net_counts(d1["K"], m), **surr_counts(d1["surr"], m)})
    bad += [f"{SAME} 1: {x}" for x in diff_counts(row, J["network"][f"{SAME} 1"])]
    s_conf, s_draw = surr2(R, S["xyz"][S["new"]][cm]), surr2(R, d1["xyz"])
    arm2 = lambda q: np.array([c in ND_7R44 for c in X_["pc"][cKDTree(X_["px"]).query(q)[1]]], int)  # noqa: E731
    hist = lambda ss, arm: sorted((int(a_),) + s_[3] for a_, s_ in zip(arm, ss))  # noqa: E731
    if hist(s_conf, arm2(S["xyz"][S["new"]][cm])) != hist(s_draw, arm2(d1["xyz"])):
        bad.append(f"{SAME} 1 do not have the confirmed waters' region and surroundings, counted by plain distances")
    if cKDTree(wat).query(d1["xyz"])[0].min() <= MIN_SEP or cKDTree(R["xyz"][~R["water"]]).query(d1["xyz"])[0].min() < MIN_SEP - 1e-6:
        bad.append(f"{SAME} 1 hold points that are not free cavity points")
    return bad


def c_surr(X_, O):
    """the surroundings columns of Table 3, counted by plain distances"""
    S, R, N = X_["S"], X_["R"], O["J"]["network"]
    sa, sb = surr2(R, S["xyz"][S["new"]]), surr2(R, S["only_xyz"])
    st, found = S["state"][S["new"]], S["only_found"]
    want = {"confirmed new waters": [s_ for s_, m in zip(sa, st == 0) if m], "new waters with no 9SMI water": [s_ for s_, m in zip(sa, st == 2) if m],
            "9SMI-only waters found by the list": [s_ for s_, m in zip(sb, found) if m], "9SMI-only waters not found": [s_ for s_, m in zip(sb, ~found) if m]}
    bad = []
    for k, v in want.items():
        got, cnt = [N[k][ALL][c] for c in SURR], [sum(s_[c] for s_ in v) for c in range(3)]
        bad += [f"{k}: {got} in the page, {cnt} by plain distances"] if got != cnt else []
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
    v = [(ln[21], int(ln[22:26]), float(ln[30:38]), float(ln[38:46]), float(ln[46:54])) for ln in O[f"{J['target']}_where.pdb"].splitlines() if ln.startswith("HETATM")]
    w = [(c, n, x, y, z) for c, n, x, y, z, _, _ in viewer_rows(O["A"], O["B"])]
    if len(v) != len(w) or [t[:2] for t in v] != [t[:2] for t in w] or np.abs(np.array([t[2:] for t in v]) - np.array([t[2:] for t in w])).max() > 6e-4:
        bad.append("the viewer file's waters are not the tables' waters")
    S_ = J["sets"]
    want = {"1": S_["on"] - S_["on_no_evidence"], "2": S_["on_no_evidence"], "3": S_["only_found"], "4": S_["only"] - S_["only_found"]}
    cmd, text = pymol_load(a, X_["folder"], J)
    if cmd is None:
        return bad + ["the viewer script does not fetch the model and load the viewer file under the names expected"]
    if OBJ not in cmd.get_object_list() or "deposited" not in cmd.get_object_list():
        return bad + [f"PyMOL: the script leaves the objects {cmd.get_object_list()}, not deposited and {OBJ}"]
    got = {c: cmd.count_atoms(f"{OBJ} and chain {c}") for c in CHAIN}
    bad += [f"PyMOL: atoms by chain {got}, the page's sets {want}"] if got != want else []
    for c in CHAIN:
        col = set()
        cmd.iterate(f"{OBJ} and chain {c}", "col.add(color)", space={"col": col})
        if col != {cmd.get_color_index(COLOR[c])}:
            bad.append(f"PyMOL: chain {c} is not {COLOR[c]}")
    core = cmd.count_atoms("arm_core and name CA")
    # every residue with a C-alpha atom, the formyl-methionine at the start of each ND chain (a HETATM record) included
    n_ca = int(((X_["R"]["name"] == "CA") & (X_["R"]["el"] == "C") & np.isin(X_["R"]["chain"], list(ND_7R44))).sum())
    bad += [f"PyMOL: selection arm_core holds {core:,} C-alpha atoms, the seven ND chains {n_ca:,}"] if core != n_ca else []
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
        open(f, "w").write("\n".join(lines) + "\nEND\n")
        s, R = C.read_structure(f), raw_atoms(f)
    P = {"s": s, "xyz": s["xyz"].astype(float), "isatom": np.array([ln.startswith("ATOM") for ln in s["lines"]]), "nd": {"A": "ND1"}}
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
    st = [int(v) for v in state_of(np.array([True, True, True, False, True]), np.array([0.4, 1.0, 2.4, 0.2, 2.41]))]
    bad += [f"state_of: {st}"] if st != [0, 0, 1, 3, 2] else []
    words = [verdict(True), verdict(False), side(5, [1, 2]), side(0, [1, 2]), side(1.5, [1, 2]), side(2, [1, 2])]
    bad += [f"words: {words}"] if words != ["holds", "does not hold", "above every draw", "below every draw", "inside the draws' range", "inside the draws' range"] else []
    names = [short_name("NADH DEHYDROGENASE [UBIQUINONE] IRON-SULFUR PROTEIN 2, MITOCHONDRIAL"), short_name("NADH DEHYDROGENASE [UBIQUINONE] 1 BETA SUBCOMPLEX SUBUNIT 10"),
             short_name("NADH-UBIQUINONE OXIDOREDUCTASE 75 KDA SUBUNIT, MITOCHONDRIAL"), short_name("x", "ND4L"), short_name("SOMETHING ELSE")]
    bad += [f"short names: {names}"] if names != ["NDUFS2", "NDUFB10", "NDUFS1", "ND4L", "SOMETHING ELSE"] else []
    oc = others_changed(" M water_ab/results_cionly/missed/missed.md\n?? water_ab/results_cionly/where/where.md\n M water_ab/scripts/where.py\nR  a -> water_ab/results_cionly/wires/x.csv\n")
    bad += [f"others_changed: {oc}"] if oc != ["water_ab/results_cionly/missed/missed.md", "water_ab/results_cionly/wires/x.csv"] else []
    J = {"settings": {"draws": 2}, "regions": {ARM: {"new waters": {"on": 1, "comparable": 10}}, REST: {"new waters": {"on": 2, "comparable": 10}}},
         "network": {"confirmed new waters": {ALL: {"n": 10, "apart": 4, "joins 2+ groups": 3}}, "new waters with no 9SMI water": {ALL: {"n": 10, "apart": 9, "joins 2+ groups": 1}},
                     "matched points 1": {ALL: {"n": 10, "apart": 5}}, "matched points 2": {ALL: {"n": 10, "apart": 4}},
                     "9SMI-only waters found by the list": {ALL: {"n": 10, "apart": 5}}, "9SMI-only waters not found": {ALL: {"n": 10, "apart": 5}}},
         "merged": {"confirmed new waters": [10, 9, 7, 1], "matched points 1, same number": [10, 5, 6, 0], "matched points 2, same number": [10, 5, 3, 0]}}
    got = [e["verdict"] for e in expectations(J).values()]
    bad += [f"expectations on made-up counts: {got}"] if got != ["holds", "holds", "does not hold", "does not hold", "holds"] else []
    return bad


def c_others(X_, O):
    r = subprocess.run(["git", "status", "--porcelain", "--", "."], capture_output=True, text=True, cwd=os.path.dirname(os.path.abspath(X_["a"].out)) or ".")
    return [f"git: {r.stderr.strip()[:100]}"] if r.returncode else [f"changed since the last commit: {p}" for p in others_changed(r.stdout)]


LINES = (("the sets are the 9SMI page's (counts equal results_cionly/missed)", c_sets), ("the rows are the published list's rows, the points computed and 9SMI's own waters", c_rows),
         ("subunit of every water: nearest protein atom by plain distances, names read again from the header", c_subunit),
         ("network class of every water by a second implementation (plain distances, union-find)", c_network),
         ("Tables 1-3 and the verdicts counted again from the two CSV files", c_tables), ("Table 4 by the second implementation", c_merged),
         ("the random sets: drawn again, new points, matched as the page says", c_floors), ("surroundings columns by plain distances", c_surr),
         ("viewer file = the tables; PyMOL loads the script, chains, colours and selection as described", c_viewer),
         ("every file is what its own counts and rows give", c_page), ("the results folder is what the inputs give now (not stale, not edited)", c_fresh),
         ("both views of each structure hold the file's waters", c_same_waters), ("made-up cases with known answers: both implementations, the words, the verdicts", c_made_up),
         ("no other results folder changed since the last commit", c_others))


def inputs(a):
    """everything read and computed again from the inputs, once"""
    D = load(a)
    S = sets(a, D)
    J, A_rows, B_rows = describe(a, D, S)
    t = os.path.join(a.ci_dir, f"{a.target}.pdb")
    R = raw_atoms(t)
    prot = (R["rec"] == "ATOM") & ~R["water"]
    P = D["P"]
    T_ = W.titratable(P, W.TITR)
    net = W.Net(T_, P["wx"], W.R_LINK)
    return {"a": a, "D": D, "S": S, "R": R, "Rref": raw_atoms(os.path.join(a.ref_dir, f"{a.ref_name}.pdb")), "head": header2(t), "net2": Net2(R, R_LINK2, set(ND_7R44)),
            "px": R["xyz"][prot], "pc": R["chain"][prot], "T": T_, "net": net, "place_new": place(P, net, S["xyz"][S["new"]]), "eligible": W.eligible(P),
            "fresh": files(J, A_rows, B_rows), "folder": a.out}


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


def broken_copies(a, X_):
    """(what is broken, the line that must fail, the files of the broken copy). File edits start from the fresh files; rule changes run the script's own code with the rule broken."""
    F, D, S = X_["fresh"], X_["D"], X_["S"]
    L = dict(LINES)
    name = {fn: n for n, fn in LINES}
    out = []
    ed = lambda f, text: {**F, f: text}  # noqa: E731
    first_on = lambda rows: next(i for i, r in enumerate(rows) if r["in_9SMI"] == "on")  # noqa: E731
    A, B = "new_waters_7R44.csv", "waters_9SMI_only.csv"
    out.append(("a water's chain changed in the table", c_subunit, ed(A, edit_csv(F[A], 5, "protein_chain", lambda v: "B" if v != "B" else "C"))))
    out.append(("a water's network class changed in the table", c_network, ed(A, edit_csv(F[A], first_on, "network_class", lambda v: KLASS[2] if v != KLASS[2] else KLASS[0]))))
    out.append(("a confirmed water marked as not seen in 9SMI", c_tables, ed(A, edit_csv(F[A], first_on, "in_9SMI", "none"))))
    out.append(("a 9SMI-only water's found flag turned over", c_tables, ed(B, edit_csv(F[B], 0, "found_by_list", lambda v: str(1 - int(v))))))
    J = json.loads(F["where.json"])
    J["regions"][ARM]["new waters"]["on"] += 1
    out.append(("one more confirmed water in the membrane-arm core of Table 1", c_tables, ed("where.json", json.dumps(J, indent=1) + "\n")))
    J = json.loads(F["where.json"])
    J["expectations"]["E1"]["verdict"] = verdict(J["expectations"]["E1"]["verdict"] != "holds")
    out.append(("the verdict of E1 turned over", c_tables, ed("where.json", json.dumps(J, indent=1) + "\n")))
    J = json.loads(F["where.json"])
    J["merged"]["confirmed new waters"][2] += 5
    out.append(("five more groups removed in Table 4", c_merged, ed("where.json", json.dumps(J, indent=1) + "\n")))
    n_on = json.loads(F["where.json"])["sets"]["on"]
    out.append(("a number typed over on the page", c_page, ed("where.md", F["where.md"].replace(f"{n_on:,} confirmed new waters", f"{n_on + 40:,} confirmed new waters", 1))))
    t = a.target
    pdb = F[f"{t}_where.pdb"].split("\n")
    k = next(i for i, ln in enumerate(pdb) if ln.startswith("HETATM"))
    pdb[k] = pdb[k][:30] + f"{float(pdb[k][30:38]) + 1.0:8.3f}" + pdb[k][38:]
    out.append(("a water of the viewer file moved 1 A", c_viewer, ed(f"{t}_where.pdb", "\n".join(pdb))))
    out.append(("the colour line of chain 2 taken out of the viewer script", c_viewer, ed(f"{t}_where.pml", F[f"{t}_where.pml"].replace(f"color {COLOR['2']}, {OBJ} and chain 2\n", ""))))
    out.append(("the viewer script loads the file under another name", c_viewer, ed(f"{t}_where.pml", F[f"{t}_where.pml"].replace(f"load {t}_where.pdb, {OBJ}", f"load {t}_where.pdb, cnf"))))
    out.append(("a water's score changed in the table", c_rows, ed(A, edit_csv(F[A], 7, "order_score", lambda v: f"{float(v) + 0.01:.4f}"))))
    out.append(("a water moved 0.5 A in the table", c_rows, ed(A, edit_csv(F[A], 9, "x", lambda v: f"{float(v) + 0.5:.3f}"))))
    out.append(("a 9SMI-only water given another 9SMI label", c_rows, ed(B, edit_csv(F[B], 3, "water_9SMI", lambda v: list(csv.DictReader(io.StringIO(F[B])))[4]["water_9SMI"]))))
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
    out.append(("rule: matched points drawn from the p >= 0.5 points", c_floors, (files(*describe(a, D, S_pool)), S_pool)))
    return [(what, name[fn], fn, f_) for what, fn, f_ in out]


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
        copies = broken_copies(a, X_)
        caught = 0
        for what, label, fn, f_ in copies:
            S_ = None
            if isinstance(f_, tuple):
                f_, S_ = f_
            with tempfile.TemporaryDirectory() as d:
                for k, text in f_.items():
                    open(os.path.join(d, k), "w").write(text)
                state, detail = run_line(fn, {**X_, "folder": d, **({"S": S_} if S_ is not None else {})}, read_out(d))
            ok = state == "FAIL"
            caught += ok
            print(f"  {'caught' if ok else 'NOT CAUGHT' if state == 'ok' else 'NOT RUN':10s} {what}  ->  {label}\n       {detail[:230]}", flush=True)
        print(f"{caught} of {len(copies)} broken copies caught")
        fails += caught != len(copies)
        crit = {"(1) the sets are the 9SMI page's": ("rule: 9SMI's waters moved 3 A",),
                "(2) subunit = chain of the nearest protein atom, named from the header": ("a water's chain changed in the table", "rule: the names of ND1 and ND2 exchanged", "rule: every chain counted as membrane-arm core"),
                "(3) network classes agree with a second implementation": ("a water's network class changed in the table", "rule: links counted within 3.2 A", "rule: all new waters added together in place of the confirmed ones"),
                "(4) comparison sets are what the page says": ("rule: matched points drawn from the p >= 0.5 points", "rule: same-surroundings points matched on the region only"),
                "(5) the files recount to the page": ("a confirmed water marked as not seen in 9SMI", "a number typed over on the page", "a water of the viewer file moved 1 A", "the viewer script loads the file under another name"),
                "(7) verdicts as written": ("the verdict of E1 turned over",)}
        have = {w for w, _, _, _ in copies}
        miss = [k for k, v in crit.items() if not set(v) <= have]
        print("criteria of the brief with a broken copy each: " + ("all" if not miss else "MISSING for " + "; ".join(miss)))
        fails += bool(miss)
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
