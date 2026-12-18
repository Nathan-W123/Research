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


def describe(a, D, S, r_link=W.R_LINK, nd_swap=False, arm_all=False, merged_all_new=False):
    """every count of the page and the rows of the two tables. r_link, nd_swap (the names of two ND subunits exchanged),
    arm_all, merged_all_new (all new waters added together in place of the confirmed ones): broken copies"""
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
        A_rows.append(dict(zip(NEW_COLS, [int(k) + 1, S["tier"][k], f"{S['p'][k]:.4f}", f"{S['score'][k]:.6f}", *(f"{v:.3f}" for v in S["xyz"][k]), STATE[st[k]],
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
         "settings": {"link": r_link, "on": MATCH_R, "beside": MIN_SEP, "draws": N_DRAWS, "residues": W.MAIN_SET, "G_INT": X.G_INT}}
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


# ----------------------------------------------------------------------------- the page and the files
def rng(v, f="{:.1f}"):
    lo, hi = f.format(min(v)), f.format(max(v))
    return lo if lo == hi else f"{lo}-{hi}"


def n_pct(a, b):
    return f"{a:,} ({pct(a, b):.1f}%)" if b else f"{a:,}"


def linking(A_rows, top=None):
    """confirmed new waters of the membrane-arm core that join titratable residues, best score first"""
    r = [x for x in A_rows if x["in_9SMI"] == "on" and int(x["arm_core"]) and int(x["joins_titratable"])]
    r.sort(key=lambda x: -float(x["order_score"]))
    return r if top is None else r[:top]


def residues_of(links):
    """the titratable residues among a water's links (waters left out)"""
    return ", ".join(t.rsplit(" ", 1)[0] for t in links.split("; ") if t and ":HOH" not in t)


def lead(J):
    S, R = J["sets"], J["regions"]
    a, r = R[ARM]["new waters"], R[REST]["new waters"]
    c = J["network"]["confirmed new waters"]
    return (f"**{a['on']:,} of the {S['on']:,} confirmed new waters ({pct(a['on'], S['on']):.0f}%) lie in the membrane-arm core (the seven ND subunits); "
            f"there {on_share(a):.1f}% of the comparable new waters are confirmed, against {on_share(r):.1f}% in the rest of the complex.** "
            f"Tested alone against 7R44's network, {c[ALL]['joins 2+ groups']:,} of the {S['on']:,} would join two or more groups "
            f"({c[ARM]['joins 2+ groups']:,} of {c[ARM]['n']:,} in the membrane-arm core), {c[ALL]['joins titratable residues']:,} of them groups that each hold a titratable residue "
            f"({c[ARM]['joins titratable residues']:,} in the core).")


def render(J, A_rows):
    S, R, N, M, E, G = J["sets"], J["regions"], J["network"], J["merged"], J["expectations"], J["groups"]
    nd = J["settings"]["draws"]
    o = [f"# Where the waters of the 9SMI test sit in {J['target']}", "",
         f"Made by `scripts/where.py run`; every count is recomputed by `scripts/where.py check`. The sets are those of `results_cionly/missed` "
         f"(bovine {J['target']}, 2.40 A, against {J['ref']}, the same enzyme at 2.01 A, which no training, label or evidence step read). "
         "Subunit names, the membrane-arm core and the network test are those of `results_cionly/wires`. Nothing was tuned on this page.", "",
         lead(J), "",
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
         f"- **Matched points:** random new cavity points, {MIN_SEP} A apart, as far from the nearest atom as the list's new waters (three draws; the floor of the 9SMI page).", "",
         "## Table 1. By region", "",
         "| | new waters | comparable | confirmed | matched points confirmed | confirmed with no evidence before | " + f"{J['ref']}-only waters | found by the list | deposited waters of {J['target']} |",
         "|---|---|---|---|---|---|---|---|---|"]
    for r in REGIONS:
        t, q = R[r]["new waters"], R[r]["9SMI-only waters"]
        o.append(f"| {r} | {t['n']:,} | {t['comparable']:,} | {t['on']:,} ({on_share(t):.1f}%) | {rng(draws(J, None, r, 'regions'))}% | {R[r]['confirmed, no evidence before']:,} | "
                 f"{q['n']:,} | {n_pct(q['found'], q['n'])} | {R[r]['deposited waters']['n']:,} |")
    o += ["", f"Confirmed: per cent of the comparable new waters. Matched points: the same share for the {nd} draws.", "",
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
        o.append(f"| matched points ({nd} draws) | {rng([N[f'matched points {j + 1}'][r]['n'] for j in range(nd)], '{:,}')} | "
                 + " | ".join(rng(draws(J, k, r)) + "%" for k in NET[1:] + SURR) + " |")
        o.append("")
    o += [f"The {J['ref']}-only waters are tested at {J['ref']}'s positions carried into {J['target']}; the new waters at the list's grid points. "
          "The last three columns describe the place, not the test: they show how far the rows differ in their surroundings. "
          "Matched points share the list's distance to the nearest atom and nothing else.", "",
          "## Table 4. Sets of waters added together", "",
          "| waters added to the network | n | groups fewer | groups that hold a titratable residue fewer | of the membrane-arm core fewer |", "|---|---|---|---|---|"]
    mm = [M[f"matched points {j + 1}, same number"] for j in range(nd)]
    for k, v in M.items():
        if k.startswith("matched points"):
            continue
        o.append(f"| {k} | {v[0]:,} | {v[1]:,} | {v[2]:,} | {v[3]:,} |")
        if k == "confirmed new waters":
            o.append(f"| matched points, same number ({nd} draws) | " + " | ".join(rng([v_[c] for v_ in mm], "{:,}") for c in range(4)) + " |")
    o += ["", f"Before any water is added the network has {G['groups']:,} groups; {G['groups that hold a titratable residue']:,} hold a titratable residue, "
          f"{G['groups that hold a titratable residue of the membrane-arm core']:,} one of the membrane-arm core. A set that removes a group has linked it to another.", "",
          "## Confirmed new waters of the membrane-arm core that would join titratable residues", ""]
    lk = linking(A_rows)
    o += [f"{len(lk):,} waters; " + (f"the {TOP} with the best score:" if len(lk) > TOP else "all of them:"), "",
          "| rank | tier | subunit | evidence before | residues linked | nearest 9SMI water |", "|---|---|---|---|---|---|"]
    for x in lk[:TOP]:
        o.append(f"| {x['rank']} | {x['tier']} | {x['subunit']} | {'none' if x['evidence_before'] == NEITHER else 'yes'} | {residues_of(x['links'])} | {x['dist_9SMI_water']} A |")
    o += ["", "Residues as chain:name+number of the deposited model. All waters with their links are in `new_waters_7R44.csv`.", "",
          "## Written down before the run", "",
          "| | expectation | values | chance if there were no effect | |", "|---|---|---|---|---|"]
    fm = {"E1": lambda v: f"{v[0]:.1f}% core, {v[1]:.1f}% rest", "E2": lambda v: f"{v[0]:.1f}% against {v[1]:.1f}%", "E3": lambda v: f"{v[0]:.1f}% against {rng(v[1:])}%",
          "E4": lambda v: f"{v[0]:.1f}% found, {v[1]:.1f}% not found", "E5": lambda v: f"{v[0]:,} against {rng(v[1:], '{:,}')}"}
    for k, e in E.items():
        o.append(f"| {k} | {e['says']} | {fm[k](e['values'])} | {e['chance']} | **{e['verdict']}** |")
    held = [k for k, e in E.items() if e["verdict"] == "holds"]
    o += ["", f"{len(held)} of {len(E)} hold ({', '.join(held) if held else 'none'}). The brief with these lines was committed before the script existed.", "",
          "## How to read it", "",
          f"- **Confirmed means seen in {J['ref']}, not proven.** {J['ref']} models waters where its map is good. A region where few new waters are confirmed can be a region where {J['ref']} shows few waters "
          "(Table 2 gives the deposited and the 9SMI-only waters beside the new ones).",
          "- **A water that joins groups is a place where a water could link them.** It does not show that protons move there, and the page does not say which residues form a proton path: "
          "it lists the residues each water links, read from the model.",
          "- **The rows of Table 3 differ in their surroundings**, and the class of a point follows its surroundings (the wire page measured this). A difference between two rows is a description, not an effect of being confirmed.",
          f"- **One pair of structures from one laboratory**, in different states: where the two differ, a water of one has no place in the other.",
          f"- The list's waters sit on a 0.5 A grid, up to {MATCH_R:g} A from the {J['ref']} water that confirms them; a link within {J['settings']['link']} A is counted from the grid point.", "",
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
    return {"where.json": json.dumps(J, indent=1) + "\n", "where.md": render(J, A_rows), "new_waters_7R44.csv": csv_text(NEW_COLS, A_rows),
            "waters_9SMI_only.csv": csv_text(REF_COLS, B_rows), "7R44_where.pdb": pdb_text(J, A_rows, B_rows), "7R44_where.pml": pml_text(J)}


def cmd_run(a):
    D = load(a)
    J, A_rows, B_rows = describe(a, D, sets(a, D))
    F = files(J, A_rows, B_rows)   # every text is made before a file is opened
    os.makedirs(a.out, exist_ok=True)
    for name, text in F.items():
        open(os.path.join(a.out, name), "w").write(text)
    print(F["where.md"])


def cmd_check(a):
    raise SystemExit("NOT RUN: the self-check is not written yet")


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
