#!/usr/bin/env python3
"""Water wires: which candidate waters of Complex I would link parts of the hydrogen-bond network that the deposited
models leave apart.

Network of one structure: titratable side chains (Asp, Glu, His, Lys, Arg, Tyr: their side-chain N and O atoms) and
the deposited waters. Two of them are linked when two such atoms lie within 3.5 A. The models carry no hydrogens, so
a link is a distance, not a proven hydrogen bond. A group is a connected part of this network.

Every candidate water (results_candidates: the waters a structure itself places in the 715 candidate sites) is tested
alone against the network of its structure:
  apart            no link
  one group        links to one group
  joins 2+ groups  links to two or more groups that the deposited model leaves apart
  joins titratable residues   two or more of those groups hold a titratable residue

Beside every candidate rate the tables give
  deposited waters, each left out and tested the same way at its own position
  placed waters on a deposited water (list evidence "own model"), tested at the list's grid point with that water left out
  random cavity points under the candidates' rules (2.4 A from every model atom and deposited water, 2.4 A apart,
  the same number per structure and region), and the same matched on the number of polar atoms within 3.5 A

Membrane-arm core: the nearest protein atom belongs to ND1-ND6 or ND4L (chain letters from the PDB headers).

  python3 scripts/wires.py run     # -> <out>/wire_waters.csv, wire_sites.csv, <id>_wires.pml, wires.json, wires.md
  python3 scripts/wires.py check   # links and groups by a second method, every number recounted; --tamper: broken copies
  python3 scripts/wires.py figure  # one joining site drawn with PyMOL
"""
import argparse
import copy
import csv
import json
import os
import re
import sys
import tempfile
import zlib
from collections import Counter

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import sites as ST  # noqa: E402
import waterlist as WL  # noqa: E402
from followup import MIN_SEP  # noqa: E402

IDS = ST.IDS
TITR = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2"), "HIS": ("ND1", "NE2"), "LYS": ("NZ",), "ARG": ("NE", "NH1", "NH2"), "TYR": ("OH",)}
SETS = {"Asp Glu His Lys Arg Tyr": TITR,
        "Asp Glu His Lys Arg Tyr Ser Thr": {**TITR, "SER": ("OG",), "THR": ("OG1",)},
        "Asp Glu His Lys": {k: TITR[k] for k in ("ASP", "GLU", "HIS", "LYS")}}
MAIN_SET = "Asp Glu His Lys Arg Tyr"
R_LINK = 3.5
CUTS = (3.2, 3.5, 3.8)
R_POLAR, R_CARBON = 3.5, 3.0
NPOL_CAP = 5        # polar atoms within 3.5 A: 0, 1, 2, 3, 4, 5 or more
DRAWS = 100         # random draws for the main tables
DRAWS_SENS = 20     # random draws for the sensitivity rows
SHUFFLES = 1000     # site level: which water joins, shuffled within each structure
ND = ("ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6")
ARM = "membrane-arm core"
REGIONS = ("all", ARM)
KLASS = ("apart", "one group", "joins 2+ groups")
COUNT = ("n", "apart", "one group", "joins 2+ groups", "joins titratable residues", "joins 2+ groups, each a lone residue or water")
ROWS = ("candidate waters", "random cavity points", "random cavity points, same polar surroundings", "deposited waters, each left out",
        "deposited internal waters, each left out", "real waters at the list's grid points")
RANDOM = ROWS[1:3]
MERGED = ("groups", "groups that hold a titratable residue", "groups that hold a titratable residue of the membrane-arm core")
WATER = ("site", "structure", "chain", "resnum", "group", "x", "y", "z", "score", "tier", "density_peak", "protein_chain", "subunit", "molecule", "arm_core",
         "n_links", "links", "n_groups", "n_titr_groups", "class", "joins_titratable", "lone_groups", "group_sizes", "residues_linked", "chain_with", "class_3.2", "class_3.8",
         "class_extended", "n_polar", "dist_carbon")
SITE = ("site", "chain", "group", "n_placed", "placed_in", "n_lineages", "n_joins", "joins_in", "n_joins_titratable", "joins_titratable_in", "n_joins_3.2",
        "n_joins_extended", "n_arm_core", "n_arm_joins", "n_arm_joins_titratable", "subunits", "joins_lineages", "peak_where_it_joins")
SITE_STATS = ("joins 2+ groups in at least one structure", "in two or more structures", "in structures of two or more lineages",
              "joins titratable residues in at least one structure", "joins titratable residues in two or more structures",
              "membrane-arm core water joins 2+ groups in at least one structure", "membrane-arm core water joins titratable residues in at least one structure")
SUPPORTED = ("new: other structure", "new: other structure + density peak")  # list evidence: placed here, modelled by another structure
EXTENDED = "deposited waters + placed waters that another structure models"  # the extended network
COLOR = {"t": "magenta", "u": "orange", "v": "yellow", "0": "cyan"}


# ----------------------------------------------------------------------------- structures
def header(path):
    """chain letter -> molecule name of the PDB header; chain letter -> ND1 ... ND6, ND4L for the seven core membrane subunits"""
    txt = "".join(ln[10:80].rstrip() + " " for ln in open(path) if ln.startswith("COMPND"))
    mol, nd = {}, {}
    for m in re.split(r"MOL_ID:\s*\d+;", txt):
        name, chains = re.search(r"MOLECULE:\s*(.*?);", m), re.search(r"CHAIN:\s*(.*?);", m)
        if not (name and chains):
            continue
        k = re.search(r"(?:OXIDOREDUCTASE CHAIN|DEHYDROGENASE SUBUNIT) (4L|[1-6])\b", name.group(1).upper())
        for c in chains.group(1).split(","):
            mol[c.strip()] = " ".join(name.group(1).split())
            if k:
                nd[c.strip()] = "ND" + k.group(1)
    if sorted(nd.values()) != sorted(ND):
        raise ValueError(f"{path}: the seven ND subunits were not found in the header: {nd}")
    return mol, nd


def load(a):
    G = {"P": {}, "cand": {}, "own": {}, "own_ab": {}, "supported": {}, "E": {}}
    rows = [r for r in csv.DictReader(open(os.path.join(a.candidates, "candidate_waters.csv"))) if r["state"] == "placed"]
    G["sites"] = list(csv.DictReader(open(os.path.join(a.candidates, "candidate_sites.csv"))))
    lst = list(csv.DictReader(open(os.path.join(a.list, "complex1_waters.csv"))))
    for p in IDS:
        path = os.path.join(a.ci_dir, f"{p}.pdb")
        s = C.read_structure(path)
        xyz, water = s["xyz"].astype(np.float64), s["is_water"]
        isatom = np.array([ln.startswith("ATOM") for ln in s["lines"]])
        chain = np.array([ln[21] for ln in s["lines"]])
        npz = np.load(os.path.join(a.features, f"{p}_candidates.npz"))
        wx = xyz[s["water_O"]]
        mol, nd = header(path)
        prot = isatom & ~water
        G["P"][p] = {"s": s, "xyz": xyz, "isatom": isatom, "chain": chain, "wx": wx, "wlabel": [WL.label(ln) for ln, w in zip(s["lines"], s["water_O"]) if w],
                     "internal": cKDTree(npz["pos_xyz"].astype(np.float64)).query(wx)[0] < 1e-3, "mol": mol, "nd": nd,
                     "heavy": cKDTree(xyz[~water]), "prot": cKDTree(xyz[prot]), "prot_chain": chain[prot],
                     "carbon": cKDTree(xyz[~water & (s["el"] == "C")]), "polar": cKDTree(xyz[~water & np.isin(s["el"], ["N", "O"])]),
                     "wt": cKDTree(wx), "grid": npz["xyz"].astype(np.float64)}
        rr = [r for r in rows if r["structure"] == p]
        G["cand"][p] = {"rows": rr, "xyz": np.array([[float(r[c]) for c in "xyz"] for r in rr])}
        oo = [r for r in lst if r["structure"] == p and r["evidence"] == "own model"]
        G["own"][p] = np.array([[float(r[c]) for c in "xyz"] for r in oo])
        G["own_ab"][p] = np.array([r["tier"] in "AB" for r in oo])
        sup = np.array([[float(r[c]) for c in "xyz"] for r in lst if r["structure"] == p and r["evidence"] in SUPPORTED])
        G["supported"][p] = sup[cKDTree(G["cand"][p]["xyz"]).query(sup)[0] > 1e-3]  # a candidate is never part of the network it is tested against
    return G


def chain_of(P, q):
    return P["prot_chain"][P["prot"].query(np.atleast_2d(q))[1]]


def in_arm(P, q):
    return np.array([c in P["nd"] for c in chain_of(P, q)], bool)


def n_polar(P, q):
    return np.minimum(P["polar"].query_ball_point(np.atleast_2d(q), R_POLAR, return_length=True), NPOL_CAP)


def titratable(P, resset):
    s, m = P["s"], np.zeros(len(P["xyz"]), bool)
    for res, names in resset.items():
        m |= (s["res"] == res) & np.isin(s["fullname"], names) & P["isatom"]
    idx = np.flatnonzero(m)
    key = [(s["lines"][i][21], s["lines"][i][22:27]) for i in idx]
    num = {k: n for n, k in enumerate(dict.fromkeys(key))}
    first = {num[k]: i for k, i in reversed(list(zip(key, idx)))}
    lab = [f"{s['lines'][first[n]][21].strip() or '_'}:{s['res'][first[n]]}{s['lines'][first[n]][22:27].strip()}" for n in range(len(num))]
    return {"xyz": P["xyz"][idx], "res": np.array([num[k] for k in key]), "atom": s["fullname"][idx], "label": lab,
            "arm": np.array([s["lines"][first[n]][21] in P["nd"] for n in range(len(num))], bool)}


# ----------------------------------------------------------------------------- the network
def parts(n, I, J):
    return connected_components(coo_matrix((np.ones(len(I)), (I, J)), shape=(n, n)), directed=False)[1]


class Net:
    """titratable residues (nodes 0 .. nR-1) and deposited waters (nodes nR ..) of one structure, linked within r"""

    def __init__(self, T, wx, r):
        self.T, self.wx, self.r, self.nR, self.nW = T, wx, r, len(T["label"]), len(wx)
        self.tt, self.wt = cKDTree(T["xyz"]), cKDTree(wx)
        I, J = [], []
        for x, y in self.tt.query_pairs(r):
            if T["res"][x] != T["res"][y]:
                I.append(T["res"][x]), J.append(T["res"][y])
        for x, y in self.wt.query_pairs(r):
            I.append(self.nR + x), J.append(self.nR + y)
        for x, nb in enumerate(self.wt.query_ball_tree(self.tt, r)):
            for y in nb:
                I.append(self.nR + x), J.append(T["res"][y])
        self.I, self.J = np.array(I, int), np.array(J, int)
        self.lab = self.groups()
        self.has = self.holds(self.lab)

    def groups(self, drop=None):
        I, J = self.I, self.J
        if drop is not None:
            keep = (I != drop) & (J != drop)
            I, J = I[keep], J[keep]
        return parts(self.nR + self.nW, I, J)

    def holds(self, lab):
        """per group: does it hold a titratable residue"""
        has = np.zeros(lab.max() + 1, bool)
        has[lab[:self.nR]] = True
        return has

    def links(self, q, skip=None):
        """per point: its links as (node, distance, titratable atom or -1), nearest first; a residue counts once, by its closest atom"""
        q = np.atleast_2d(q)
        out = []
        for i, (x, ta, wa) in enumerate(zip(q, self.tt.query_ball_point(q, self.r), self.wt.query_ball_point(q, self.r))):
            best = {}
            for y in ta:
                d, n = float(np.linalg.norm(self.T["xyz"][y] - x)), int(self.T["res"][y])
                if n not in best or (d, y) < best[n]:
                    best[n] = (d, int(y))
            L = [(n, d, y) for n, (d, y) in best.items()]
            L += [(self.nR + int(w), float(np.linalg.norm(self.wx[w] - x)), -1) for w in wa if skip is None or w != skip[i]]
            out.append(sorted(L, key=lambda t: (t[1], t[0])))
        return out

    def klass(self, L, lab=None, has=None):
        """(groups among the linked nodes, groups among them that hold a titratable residue, 1 if every such group is a
        lone residue or a lone water)"""
        lab, has = (self.lab, self.has) if lab is None else (lab, has)
        g = {int(lab[n]) for n, _, _ in L}
        size = np.bincount(lab, minlength=lab.max() + 1)
        return len(g), int(sum(has[x] for x in g)), int(all(size[x] == 1 for x in g))

    def left_out(self, w, x=None):
        """deposited water w taken out of the network and tested as a point, at its own position or at x"""
        L = self.links(self.wx[w] if x is None else x, skip=[w])[0]
        if len(L) < 2:
            return len(L), 0, 0
        lab = self.groups(drop=self.nR + w)
        return self.klass(L, lab, self.holds(lab))

    def merged(self, pts, arm):
        """a set of waters added together: how many groups fewer, counted over all groups, over the groups that hold a
        titratable residue, and over those that hold one of the membrane-arm core"""
        n0 = self.nR + self.nW
        I, J = list(self.I), list(self.J)
        for c, L in enumerate(self.links(pts)):
            for n, _, _ in L:
                I.append(n0 + c), J.append(n)
        for x, y in cKDTree(pts).query_pairs(self.r):
            I.append(n0 + x), J.append(n0 + y)
        lab = parts(n0 + len(pts), np.array(I, int), np.array(J, int))
        return [len(np.unique(self.lab)) - len(np.unique(lab[:n0])), len(np.unique(self.lab[:self.nR])) - len(np.unique(lab[:self.nR])),
                len(np.unique(self.lab[:self.nR][arm])) - len(np.unique(lab[:self.nR][arm]))]


def counts(K, m=None):
    K = np.asarray(K).reshape(-1, 3)
    K = K if m is None else K[m]
    return [len(K), int((K[:, 0] == 0).sum()), int((K[:, 0] == 1).sum()), int((K[:, 0] >= 2).sum()), int((K[:, 1] >= 2).sum()),
            int(((K[:, 0] >= 2) & (K[:, 2] == 1)).sum())]


def both(K, arm):
    return {REGIONS[0]: counts(K), REGIONS[1]: counts(K, arm)}


# ----------------------------------------------------------------------------- random cavity points
def eligible(P, extra=None):
    """grid points that could hold a candidate: 2.4 A from every model atom, more than 2.4 A from every deposited water
    (and 2.4 A from the placed waters added to the network, if any)"""
    g = P["grid"]
    g = g[(P["heavy"].query(g)[0] >= MIN_SEP - 1e-6) & (P["wt"].query(g)[0] > MIN_SEP)]
    if extra is not None and len(extra):
        g = g[cKDTree(extra).query(g)[0] >= MIN_SEP - 1e-6]
    return {"xyz": g, "arm": in_arm(P, g), "npol": n_polar(P, g)}


def draw(E, quota, rng):
    """quota: stratum (boolean mask over the eligible points) and the candidates of that stratum. One random point per
    candidate, 2.4 A apart, taken in a random order. Returns the points and, per point, the candidate whose place it takes."""
    n = sum(len(c) for _, c in quota)
    xyz, slot, got = np.empty((n, 3)), np.empty(n, int), 0
    for mask, cand in quota:
        k = 0
        for i in rng.permutation(np.flatnonzero(mask)):
            if k == len(cand):
                break
            if got == 0 or np.linalg.norm(xyz[:got] - E["xyz"][i], axis=1).min() >= MIN_SEP:
                xyz[got], slot[got] = E["xyz"][i], cand[k]
                got, k = got + 1, k + 1
    return xyz[:got], slot[:got], n - got


def quotas(E, arm, npol, matched):
    if not matched:
        return [(E["arm"] == r, np.flatnonzero(arm == r)) for r in (True, False)]
    return [((E["arm"] == r) & (E["npol"] == k), np.flatnonzero((arm == r) & (npol == k))) for r in (True, False) for k in range(NPOL_CAP + 1)]


def seed(*key):
    return np.random.default_rng(zlib.crc32(" ".join(str(k) for k in key).encode()))


# ----------------------------------------------------------------------------- one setting
def analyse(G, r, setname, draws, detail=False, fuller=False):
    """every structure under one cut-off and one residue set: class of each candidate, reference rows, random rows.
    fuller: the placed waters that another structure models are added to the network as waters."""
    out = {}
    for p in IDS:
        P, cq = G["P"][p], G["cand"][p]["xyz"]
        T = titratable(P, SETS[setname])
        extra = G["supported"][p] if fuller else None
        net = Net(T, np.vstack([P["wx"], extra]) if fuller else P["wx"], r)
        nW = len(P["wx"])
        R = {"net": net, "T": T}
        R["links"] = net.links(cq)
        R["K"] = np.array([net.klass(L) for L in R["links"]]).reshape(-1, 3)
        R["arm"], R["npol"] = in_arm(P, cq), n_polar(P, cq)
        dep = np.array([net.left_out(w) for w in range(nW)]).reshape(-1, 3)
        darm = in_arm(P, P["wx"])
        own = G["own"][p]
        ow = P["wt"].query(own)[1]
        grid = np.array([net.left_out(w, x) for w, x in zip(ow, own)]).reshape(-1, 3)
        R["rows"] = {ROWS[0]: both(R["K"], R["arm"]), ROWS[3]: both(dep, darm), ROWS[4]: both(dep[P["internal"]], darm[P["internal"]]),
                     ROWS[5]: both(grid, in_arm(P, own))}
        R["position"] = Counter((min(int(a), 2), min(int(b), 2)) for a, b in zip(dep[ow, 0], grid[:, 0]))
        R["position_tier"] = Counter((bool(t), min(int(a), 2) == min(int(b), 2)) for t, a, b in zip(G["own_ab"][p], dep[ow, 0], grid[:, 0]))
        R["position_titr"] = Counter((int(a >= 2), int(b >= 2)) for a, b in zip(dep[ow, 1], grid[:, 1]))
        E = G["E"].get((p, fuller)) or G["E"].setdefault((p, fuller), eligible(P, extra))
        R["draws"], R["short"], R["merged"], R["slot"], R["sub"] = {}, {}, {ROWS[0]: net.merged(cq, T["arm"])}, {}, {}
        for name in RANDOM:
            acc, mer, short, slots, sub = [], [], 0, np.full((draws, len(cq), 3), -1), {n: np.zeros(6, int) for n in ND}
            for j in range(draws):
                pts, slot, sh = draw(E, quotas(E, R["arm"], R["npol"], name == RANDOM[1]), seed(p, name, j))
                K = np.array([net.klass(L) for L in net.links(pts)]).reshape(-1, 3)
                acc.append(both(K, in_arm(P, pts)))
                slots[j, slot] = K
                short += sh
                if detail:
                    nd = np.array([P["nd"].get(c, "") for c in chain_of(P, pts)])
                    for n in ND:
                        sub[n] += counts(K, nd == n)
                    mer.append(net.merged(pts, T["arm"]))
            R["draws"][name], R["short"][name], R["slot"][name], R["sub"][name] = acc, short, slots, sub
            if mer:
                R["merged"][name] = mer
        sizes = np.bincount(net.lab)
        R["stats"] = {"titratable residues": net.nR, "titratable residues of the membrane-arm core": int(T["arm"].sum()), "deposited waters": nW,
                      "placed waters added to the network": net.nW - nW,
                      "links": len(set(zip(np.minimum(net.I, net.J).tolist(), np.maximum(net.I, net.J).tolist()))), "groups": len(sizes), "groups of one": int((sizes == 1).sum()), "largest group": int(sizes.max()),
                      "groups with 2+ titratable residues": int((np.bincount(net.lab[:net.nR], minlength=len(sizes)) >= 2).sum()),
                      "eligible cavity points": len(E["xyz"]), "eligible cavity points of the membrane-arm core": int(E["arm"].sum())}
        out[p] = R
    return out


def pooled(A, name, region):
    """counts of one row over the five structures; for a random row the mean over the draws and the range of its two rates"""
    if name not in RANDOM:
        return {"counts": [int(v) for v in np.sum([A[p]["rows"][name][region] for p in IDS], axis=0)]}
    D = np.array([[A[p]["draws"][name][j][region] for p in IDS] for j in range(len(A[IDS[0]]["draws"][name]))]).sum(axis=1)  # draws x 5 counts
    pc = 100 * D[:, 3:5] / np.maximum(D[:, :1], 1)
    return {"counts": [round(float(v), 2) for v in D.mean(axis=0)], "range_joins": [round(float(pc[:, 0].min()), 1), round(float(pc[:, 0].max()), 1)],
            "range_titratable": [round(float(pc[:, 1].min()), 1), round(float(pc[:, 1].max()), 1)], "draws": len(D),
            "short": int(sum(A[p]["short"][name] for p in IDS))}


def one(A, p, name, region):
    if name not in RANDOM:
        return {"counts": [int(v) for v in A[p]["rows"][name][region]]}
    D = np.array([d[region] for d in A[p]["draws"][name]])
    return {"counts": [round(float(v), 2) for v in D.mean(axis=0)]}


def rates(A):
    return {"pooled": {name: {reg: pooled(A, name, reg) for reg in REGIONS} for name in ROWS},
            "by_structure": {p: {name: {reg: one(A, p, name, reg) for reg in REGIONS} for name in ROWS} for p in IDS}}


# ----------------------------------------------------------------------------- tables
def link_text(P, net, L):
    T = net.T
    return "; ".join(f"{T['label'][n]}:{T['atom'][y]} {d:.2f}" if n < net.nR else f"{P['wlabel'][n - net.nR]} {d:.2f}" for n, d, y in L)


def build(G, A, other):
    """one row per candidate water; other: the class of every candidate at the other cut-offs"""
    W = []
    for p in IDS:
        P, R = G["P"][p], A[p]
        net, T, cq, rr = R["net"], R["T"], G["cand"][p]["xyz"], G["cand"][p]["rows"]
        nres = np.bincount(net.lab[:net.nR], minlength=net.lab.max() + 1)
        nwat = np.bincount(net.lab[net.nR:], minlength=net.lab.max() + 1)
        ch = chain_of(P, cq)
        gsets = [{int(net.lab[n]) for n, _, _ in L} for L in R["links"]]
        near = cKDTree(cq).query_ball_point(cq, net.r)
        for i, (r, L) in enumerate(zip(rr, R["links"])):
            k, kt, lone = (int(v) for v in R["K"][i])
            mates = sorted(rr[j]["site"] for j in near[i] if j != i and k < 2 and gsets[i] and gsets[j] and len(gsets[i] | gsets[j]) >= 2)
            W.append({"site": r["site"], "structure": p, "chain": r["chain"], "resnum": r["resnum"], "group": r["group"], "x": r["x"], "y": r["y"], "z": r["z"],
                      "score": r["score"], "tier": r["tier"], "density_peak": r["density_peak"], "protein_chain": ch[i], "subunit": P["nd"].get(ch[i], ""),
                      "molecule": P["mol"].get(ch[i], ""), "arm_core": int(R["arm"][i]), "n_links": len(L), "links": link_text(P, net, L),
                      "n_groups": k, "n_titr_groups": kt, "class": KLASS[min(k, 2)], "joins_titratable": int(kt >= 2), "lone_groups": int(k >= 2 and lone == 1),
                      "group_sizes": " | ".join(f"{nres[g]} res, {nwat[g]} wat" for g in sorted(gsets[i], key=lambda g: (-nres[g] - nwat[g], g))),
                      "residues_linked": " ".join(T["label"][n] for n, _, _ in L if n < net.nR), "chain_with": " ".join(mates),
                      **{f"class_{c}": KLASS[min(int(other[c][p][i]), 2)] for c in other}, "n_polar": r["n_polar"], "dist_carbon": r["dist_carbon"]})
    return W


def site_rows(G, W):
    by = {}
    for w in W:
        by.setdefault(w["site"], []).append(w)
    S = []
    for s in G["sites"]:
        ww = by[s["site"]]
        j, jt = [w for w in ww if w["class"] == KLASS[2]], [w for w in ww if w["joins_titratable"] == 1]
        S.append({"site": s["site"], "chain": s["chain"], "group": s["group"], "n_placed": s["n_placed"], "placed_in": s["placed_in"], "n_lineages": s["n_lineages"],
                  "n_joins": len(j), "joins_in": "+".join(w["structure"] for w in j), "n_joins_titratable": len(jt),
                  "joins_titratable_in": "+".join(w["structure"] for w in jt), "n_joins_3.2": sum(w["class_3.2"] == KLASS[2] for w in ww),
                  "n_joins_extended": sum(w["class_extended"] == KLASS[2] for w in ww), "n_arm_core": sum(w["arm_core"] for w in ww),
                  "n_arm_joins": sum(w["arm_core"] for w in j), "n_arm_joins_titratable": sum(w["arm_core"] for w in jt), "subunits": " ".join(sorted({w["subunit"] for w in ww if w["subunit"]})),
                  "joins_lineages": len({G["lineage"][w["structure"]] for w in j}), "peak_where_it_joins": sum(int(w["density_peak"]) for w in j)})
    return S


def site_stats(site, lin, joins, titr, arm):
    """arrays over the candidate waters -> the seven site counts of SITE_STATS"""
    n = int(site.max()) + 1
    nj, nt = np.bincount(site[joins], minlength=n), np.bincount(site[titr], minlength=n)
    nl = sum((np.bincount(site[joins & (lin == x)], minlength=n) > 0).astype(int) for x in sorted(set(lin)))
    return [int((nj >= 1).sum()), int((nj >= 2).sum()), int((nl >= 2).sum()), int((nt >= 1).sum()), int((nt >= 2).sum()),
            int((np.bincount(site[joins & arm], minlength=n) >= 1).sum()), int((np.bincount(site[titr & arm], minlength=n) >= 1).sum())]


def water_arrays(G, W):
    return (np.array([int(w["site"][1:]) for w in W]), np.array([G["lineage"][w["structure"]] for w in W]), np.array([w["class"] == KLASS[2] for w in W]),
            np.array([w["joins_titratable"] == 1 for w in W]), np.array([w["arm_core"] == 1 for w in W]))


def mean_range(X):
    X = np.asarray(X, float)
    return [[round(float(X[:, k].mean()), 1), int(X[:, k].min()), int(X[:, k].max())] for k in range(X.shape[1])]


def shuffled(W, draws=SHUFFLES):
    """sites whose water joins groups in 2+ structures, when the joining waters are dealt out at random within each structure
    and region (the number of joining waters per structure and region is kept)"""
    rng, out = seed("shuffle"), []
    idx = {}
    for i, w in enumerate(W):
        idx.setdefault((w["structure"], w["arm_core"]), []).append(i)
    y, site = np.array([w["class"] == KLASS[2] for w in W]), np.array([int(w["site"][1:]) for w in W])
    for _ in range(draws):
        z = y.copy()
        for ii in idx.values():
            z[ii] = y[rng.permutation(ii)]
        out.append(int((np.bincount(site[z]) >= 2).sum()))
    return out


def pct(a, b):
    return round(100 * a / b, 1) if b else 0.0


def chemistry(W, peak_chance):
    out = {}
    for name, sel in ((KLASS[2], lambda w: w["class"] == KLASS[2]), ("joins titratable residues", lambda w: w["joins_titratable"] == 1),
                      (KLASS[1], lambda w: w["class"] == KLASS[1]), (KLASS[0], lambda w: w["class"] == KLASS[0]), ("all candidate waters", lambda w: True)):
        ww = [w for w in W if sel(w)]
        out[name] = {"n": len(ww), "carbon within 3 A": sum(float(w["dist_carbon"]) <= R_CARBON for w in ww), "no polar atom within 3.5 A": sum(int(w["n_polar"]) == 0 for w in ww),
                     "on a density peak": sum(int(w["density_peak"]) for w in ww), "own score 0.5 or more": sum(float(w["score"]) >= 0.5 for w in ww),
                     "tier A or B": sum(w["tier"] in "AB" for w in ww),
                     "density peak by chance": round(sum(peak_chance[w["tier"]] for w in ww) / 100, 1)}
    return out


def summary(G, A, W, S, sens, peak_chance):
    J = {"settings": {"cut-off": R_LINK, "residues": MAIN_SET, "atoms": {k: list(v) for k, v in TITR.items()}, "draws": DRAWS, "draws_sensitivity": DRAWS_SENS,
                      "spacing": MIN_SEP, "membrane-arm core": {p: {v: k for k, v in sorted(G["P"][p]["nd"].items(), key=lambda t: t[1])} for p in IDS},
                      "not paired by the sequence match": G["nd_none"]},
         "network": {p: A[p]["stats"] for p in IDS}, "rates": rates(A), "sensitivity": sens}
    pos = sum((A[p]["position"] for p in IDS), Counter())
    post = sum((A[p]["position_titr"] for p in IDS), Counter())
    J["position"] = {"matrix": [[pos[(a, b)] for b in range(3)] for a in range(3)], "titratable": [[post[(a, b)] for b in range(2)] for a in range(2)],
                     "same class by own tier": position_tier(sum((A[p]["position_tier"] for p in IDS), Counter()))}
    J["merged"] = {p: {ROWS[0]: A[p]["merged"][ROWS[0]], **{n: [round(float(v), 2) for v in np.mean(A[p]["merged"][n], axis=0)] for n in RANDOM}} for p in IDS}
    tot = {n: np.sum([A[p]["merged"][n] for p in IDS], axis=0) for n in RANDOM}  # draws x 3
    J["merged"]["all five"] = {ROWS[0]: [int(v) for v in np.sum([A[p]["merged"][ROWS[0]] for p in IDS], axis=0)],
                               **{n: [round(float(v), 2) for v in tot[n].mean(axis=0)] for n in RANDOM},
                               "range": {n: [[int(tot[n][:, k].min()), int(tot[n][:, k].max())] for k in range(3)] for n in RANDOM}}
    t = {}
    site, lin, joins, titr, arm = water_arrays(G, W)
    slot = {name: np.concatenate([A[p]["slot"][name] for p in IDS], axis=1) for name in RANDOM}  # draws x candidate waters x 2
    chain = np.array([w["chain"] for w in W])
    t["by_chain"] = {c: {"candidate waters": counts_of([w for w in W if w["chain"] == c]),
                         **{name: [round(float(v), 2) for v in np.mean([counts(K[(chain == c) & (K[:, 0] >= 0)]) for K in slot[name]], axis=0)] for name in RANDOM}}
                     for c in COLOR}
    tier = np.array([w["tier"] in "AB" for w in W])
    t["by_tier"] = {name: {"candidate waters": counts_of([w for w, x in zip(W, m) if x]),
                           **{rn: [round(float(v), 2) for v in np.mean([counts(K[m & (K[:, 0] >= 0)]) for K in slot[rn]], axis=0)] for rn in RANDOM}}
                    for name, m in (("own tier A or B", tier), ("own tier C or D", ~tier))}
    t["by_subunit"] = {n: {"candidate waters": counts_of([w for w in W if w["subunit"] == n]),
                           **{name: [round(float(v), 2) for v in np.sum([A[p]["sub"][name][n] for p in IDS], axis=0) / DRAWS] for name in RANDOM}} for n in ND}
    t["by_structure_arm"] = {p: counts_of([w for w in W if w["structure"] == p and w["arm_core"]]) for p in IDS}
    t["holds_at_3.2"] = {reg: [sum(w["class"] == KLASS[2] for w in ww), sum(w["class"] == KLASS[2] and w["class_3.2"] == KLASS[2] for w in ww)]
                         for reg, ww in ((REGIONS[0], W), (REGIONS[1], [w for w in W if w["arm_core"]]))}
    t["chain_with"] = {reg: sum(bool(w["chain_with"]) for w in ww) for reg, ww in ((REGIONS[0], W), (REGIONS[1], [w for w in W if w["arm_core"]]))}
    sh = shuffled(W)
    t["sites"] = {"sites": len(S), "candidate waters": site_stats(site, lin, joins, titr, arm),
                  **{name: mean_range([site_stats(site, lin, K[:, 0] >= 2, K[:, 1] >= 2, arm) for K in slot[name]]) for name in RANDOM},
                  "shuffled in two or more structures": [round(float(np.mean(sh)), 1), int(np.percentile(sh, 2.5)), int(np.percentile(sh, 97.5))], "shuffles": len(sh)}
    full = [w["class_extended"] == KLASS[2] for w in W]
    t["extended"] = {reg: {"joins": int(joins[m].sum()), "still joins": int((joins & full)[m].sum()), "joins only with the extended network": int((~joins & full)[m].sum())}
                   for reg, m in ((REGIONS[0], np.ones(len(W), bool)), (REGIONS[1], arm))}
    t["extended"]["placed waters added"] = {p: int(len(G["supported"][p])) for p in IDS}
    t["chemistry"] = chemistry(W, peak_chance)
    t["reference"] = reference(G)
    J["tables"] = t
    return J


def position_tier(c):
    """placed waters on a deposited water, by own tier: [waters, with the same class at the grid point]"""
    return {"A or B": [c[(True, True)] + c[(True, False)], c[(True, True)]], "C or D": [c[(False, True)] + c[(False, False)], c[(False, True)]]}


def reference(G):
    """deposited internal waters: how many have a carbon within 3 A, and no polar atom within 3.5 A"""
    out = np.zeros(3, int)
    for p in IDS:
        P = G["P"][p]
        x = P["wx"][P["internal"]]
        out += [len(x), int((P["carbon"].query(x)[0] <= R_CARBON).sum()), int((P["polar"].query_ball_point(x, R_POLAR, return_length=True) == 0).sum())]
    return {"n": int(out[0]), "carbon within 3 A": int(out[1]), "no polar atom within 3.5 A": int(out[2])}


def counts_of(ww):
    return [len(ww), sum(w["class"] == KLASS[0] for w in ww), sum(w["class"] == KLASS[1] for w in ww), sum(w["class"] == KLASS[2] for w in ww),
            sum(w["joins_titratable"] == 1 for w in ww), sum(w["lone_groups"] == 1 for w in ww)]


def sensitivity(G, main):
    """the pooled rates under the other cut-offs (same residues) and the other residue sets (same cut-off)"""
    out, other = [], {}
    for r, name, fuller in [(c, MAIN_SET, False) for c in CUTS] + [(R_LINK, n, False) for n in SETS if n != MAIN_SET] + [(R_LINK, MAIN_SET, True)]:
        A = main if (r, name, fuller) == (R_LINK, MAIN_SET, False) else analyse(G, r, name, DRAWS_SENS, fuller=fuller)
        if name == MAIN_SET and (r != R_LINK or fuller):
            other["extended" if fuller else str(r)] = {p: A[p]["K"][:, 0].copy() for p in IDS}
        out.append({"cut-off": r, "residues": name, "network": EXTENDED if fuller else "deposited waters", "draws": DRAWS if A is main else DRAWS_SENS,
                    "rows": {row: {reg: pooled(A, row, reg)["counts"] for reg in REGIONS} for row in (ROWS[0], ROWS[1], ROWS[2], ROWS[3])}})
    return out, other


# ----------------------------------------------------------------------------- report
def f1(c, k):
    return f"{100 * c[k] / c[0]:.1f}" if c[0] else "-"


def rate_row(name, e):
    c = e["counts"]
    rng = f" ({e['range_joins'][0]}-{e['range_joins'][1]})" if "range_joins" in e else ""
    rngt = f" ({e['range_titratable'][0]}-{e['range_titratable'][1]})" if "range_titratable" in e else ""
    n = f"{c[0]:,.0f}"
    return f"| {name} | {n} | {f1(c, 1)} | {f1(c, 2)} | {f1(c, 3)}{rng} | {f1(c, 4)}{rngt} | {f1(c, 5)} |"


def ratio(a, b):
    return f"{(a[3] / a[0]) / (b[3] / b[0]):.1f}" if a[0] and b[0] and b[3] else "-"


def render_md(W, S, J):
    st, t = J["settings"], J["tables"]
    P = J["rates"]["pooled"]
    cand, rnd, rnp, dep, grd = (P[ROWS[k]] for k in (0, 1, 2, 3, 5))
    sv = dict(zip(SITE_STATS, t["sites"]["candidate waters"]))
    L = ["# Water wires: which candidate waters would link parts of the hydrogen-bond network", "",
         f"Made by `scripts/wires.py run` from `results_candidates` (the {cand['all']['counts'][0]:,} waters that the five Complex I structures place in the "
         f"{t['sites']['sites']} candidate sites) and the five deposited models. All counts are recomputed by `scripts/wires.py check`.", "",
         "## What is measured", "",
         f"- **Network of a structure:** its titratable side chains ({st['residues']}; side-chain N and O atoms) and its deposited waters. "
         f"Two of them are linked when two such atoms lie within {st['cut-off']} A. The models have no hydrogens: a link is a distance, not a proven hydrogen bond.",
         "- **Group:** a connected part of that network. A lone residue or a lone water is a group of one.",
         "- **A candidate water is tested alone** against the network of its own structure: *apart* (no link), *one group*, or *joins 2+ groups* "
         "(it would link groups that the deposited model leaves apart). *Joins titratable residues*: two or more of the joined groups hold a titratable residue.",
         f"- **Membrane-arm core:** the nearest protein atom belongs to ND1-ND6 or ND4L (chain letters from the PDB headers).",
         "- **Reference rows.** *Deposited waters, each left out*: taken out of the network and tested at its own position. *Placed waters on a deposited water* "
         "(list evidence \"own model\"): tested at the list's grid point with that water taken out; these are real waters seen at the list's positions, "
         f"the fairest comparison for a candidate. *Random cavity points*: grid points under the candidates' rules ({st['spacing']} A from every model atom and every "
         f"deposited water, {st['spacing']} A apart), one per candidate in the same structure and region, {st['draws']} draws; the second random row also has the "
         f"candidate's number of polar atoms within {R_POLAR} A.",
         "- A call says that a water at this grid point could link the groups. It does not show that the water is there or that protons move along it.",
         f"- The cut-off ({st['cut-off']} A) and the residue set were fixed before the first run; Table 6 gives the other settings.", "",
         "## Short answer", ""]
    ca, cm = cand["all"]["counts"], cand[ARM]["counts"]
    ra, rm = rnd["all"], rnd[ARM]
    ch = t["chemistry"]
    f = t["extended"]
    L += [f"- **{ca[3]} of {ca[0]:,} candidate waters ({f1(ca, 3)}%) would join two or more groups.** Random cavity points under the same rules: "
          f"{f1(ra['counts'], 3)}% ({ra['range_joins'][0]}-{ra['range_joins'][1]} over {ra['draws']} draws); with the same polar surroundings "
          f"{f1(rnp['all']['counts'], 3)}%; real waters at the list's grid points {f1(grd['all']['counts'], 3)}%.",
          f"- **In the membrane-arm core: {cm[3]} of {cm[0]} ({f1(cm, 3)}%).** Random cavity points {f1(rm['counts'], 3)}% ({rm['range_joins'][0]}-{rm['range_joins'][1]}); "
          f"with the same polar surroundings {f1(rnp[ARM]['counts'], 3)}%; real waters at the list's grid points {f1(grd[ARM]['counts'], 3)}%. "
          f"{cm[4]} of the {cm[3]} would join groups that each hold a titratable residue ({ca[4]} of {ca[3]} over the whole complex).",
          f"- So a candidate links the network {ratio(ca, ra['counts'])} times as often as a random cavity point ({ratio(ca, rnp['all']['counts'])} times with the same polar "
          f"surroundings) and {ratio(ca, grd['all']['counts'])} times as often as a real water at the list's grid point; in the membrane-arm core {ratio(cm, rm['counts'])}, "
          f"{ratio(cm, rnp[ARM]['counts'])} and {ratio(cm, grd[ARM]['counts'])}. "
          f"{100 - float(f1(ca, 3)):.1f}% of the candidate waters would not join anything.",
          f"- By site: a water joins 2+ groups in at least one structure for {sv[SITE_STATS[0]]} of {t['sites']['sites']} candidate sites, in two or more structures for "
          f"{sv[SITE_STATS[1]]}; {sv[SITE_STATS[5]]} sites have a joining water in the membrane-arm core, {sv[SITE_STATS[6]]} one that joins titratable residues (Table 8).",
          f"- Extended network (the {sum(f['placed waters added'].values()):,} placed waters that another structure models added as waters): "
          f"{f['all']['still joins']} of the {f['all']['joins']} still join and {f['all']['joins only with the extended network']} more do "
          f"(membrane-arm core: {f[ARM]['still joins']} of {f[ARM]['joins']}, {f[ARM]['joins only with the extended network']} more).",
          f"- Joining is not extra evidence that a water is there: {pct(ch[KLASS[2]]['on a density peak'], ch[KLASS[2]]['n'])}% of the joining candidate waters sit on a "
          f"density peak of their own map, against {pct(ch['all candidate waters']['on a density peak'], ch['all candidate waters']['n'])}% of all candidate waters "
          f"(Table 9). {ca[5]} of the {ca[3]} join only lone residues or lone waters (Table 1).", ""]
    L += ["## Table 1. Classes, all five structures", "",
          "| | n | apart % | one group % | joins 2+ groups % | joins titratable residues % | joins 2+ groups, each a lone residue or water % |", "|---|---|---|---|---|---|---|"]
    for reg in REGIONS:
        L.append(f"| **{'whole complex' if reg == 'all' else reg}** | | | | | | |")
        L += [rate_row(name, P[name][reg]) for name in ROWS]
    L += ["", f"Random rows: mean of {st['draws']} draws, range of the draws in brackets. "
          + "Points that a draw could not place under the spacing rule: " + ", ".join(f"{P[n]['all']['short']} ({n})" for n in RANDOM) + ".", "",
          "## Table 2. Joins 2+ groups, by structure (%)", "",
          "| Structure | Deposited waters | Candidate waters | n | Random cavity points | Random cavity points, same polar surroundings | Real waters at the list's grid points | "
          "Deposited waters, each left out | Membrane-arm core: candidate waters | n | Random cavity points | Random cavity points, same polar surroundings | "
          "Real waters at the list's grid points | Deposited waters, each left out |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    B = J["rates"]["by_structure"]
    for p in IDS:
        b = B[p]
        L.append(f"| {p} | {J['network'][p]['deposited waters']:,} | {f1(b[ROWS[0]]['all']['counts'], 3)} | {b[ROWS[0]]['all']['counts'][0]} | {f1(b[ROWS[1]]['all']['counts'], 3)} | "
                 f"{f1(b[ROWS[2]]['all']['counts'], 3)} | {f1(b[ROWS[5]]['all']['counts'], 3)} | {f1(b[ROWS[3]]['all']['counts'], 3)} | {f1(b[ROWS[0]][ARM]['counts'], 3)} | "
                 f"{b[ROWS[0]][ARM]['counts'][0]} | {f1(b[ROWS[1]][ARM]['counts'], 3)} | {f1(b[ROWS[2]][ARM]['counts'], 3)} | {f1(b[ROWS[5]][ARM]['counts'], 3)} | "
                 f"{f1(b[ROWS[3]][ARM]['counts'], 3)} |")
    L += ["", "## Table 3. The networks", "",
          "| Structure | Titratable residues | of the membrane-arm core | Deposited waters | Links | Groups | Groups of one | Largest group | Groups with 2+ titratable residues | "
          "Eligible cavity points | of the membrane-arm core |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    keys = ("titratable residues", "titratable residues of the membrane-arm core", "deposited waters", "links", "groups", "groups of one", "largest group",
            "groups with 2+ titratable residues", "eligible cavity points", "eligible cavity points of the membrane-arm core")
    L += [f"| {p} | " + " | ".join(f"{J['network'][p][k]:,}" for k in keys) + " |" for p in IDS]
    m = J["position"]["matrix"]
    n = sum(map(sum, m))
    same = sum(m[k][k] for k in range(3))
    rec, prec = pct(m[2][2], sum(m[2])), pct(m[2][2], sum(r[2] for r in m))
    mt, pt = J["position"]["titratable"], J["position"]["same class by own tier"]
    ch = t["chemistry"]
    L += ["", "## Table 4. What the grid position does to a real water", "",
          f"The {n:,} placed waters that sit on a deposited water (within 1 A), tested at the grid point and at the deposited position, each time with that water "
          "taken out of the network.", "",
          "| Class at the deposited position | n | apart at the grid point | one group | joins 2+ groups |", "|---|---|---|---|---|"]
    L += [f"| {KLASS[k]} | {sum(m[k]):,} | {m[k][0]:,} | {m[k][1]:,} | {m[k][2]:,} |" for k in range(3)]
    L += ["", f"Same class for {pct(same, n)}%. Of the waters that join 2+ groups at their deposited position, {rec}% also do at the grid point; "
          f"of those that do at the grid point, {prec}% do at the deposited position. Joins titratable residues: {pct(mt[1][1], sum(mt[1]))}% and "
          f"{pct(mt[1][1], mt[0][1] + mt[1][1])}%. Same class by the placed water's own tier: A or B {pct(pt['A or B'][1], pt['A or B'][0])}% of {pt['A or B'][0]:,}, "
          f"C or D {pct(pt['C or D'][1], pt['C or D'][0])}% of {pt['C or D'][0]:,}; {pct(ch['all candidate waters']['tier A or B'], ch['all candidate waters']['n'])}% of the "
          "candidate waters are tier A or B. For the candidates no deposited position exists, so their error is not known; this table is the nearest check.", "",
          "## Table 5. All candidates of a structure added together: how many groups fewer", "",
          "| Structure | " + " | ".join(f"{k}: candidate waters | random cavity points | same polar surroundings" for k in MERGED) + " |", "|---|" + "---|" * (3 * len(MERGED))]
    for p in IDS + ["all five"]:
        e = J["merged"][p]
        L.append(f"| {p} | " + " | ".join(f"{e[ROWS[0]][k]} | " + " | ".join(f"{e[n][k]:.1f}" + (f" ({e['range'][n][k][0]}-{e['range'][n][k][1]})" if "range" in e else "")
                                                                               for n in RANDOM) for k in range(3)) + " |")
    L += ["", f"Random points: mean of {st['draws']} draws (range for all five). Chains of candidates count here: two candidates within the cut-off of each other "
          f"can link two groups together. {t['chain_with']['all']} candidate waters ({t['chain_with'][ARM]} in the membrane-arm core) join nothing alone but would "
          "with a candidate next to them (column `chain_with`).", "",
          "## Table 6. Other cut-offs, residue sets and the extended network (joins 2+ groups %; joins titratable residues % in brackets)", "",
          "| Cut-off A | Residues | Waters of the network | Candidate waters | Random cavity points | Random cavity points, same polar surroundings | Deposited waters, each left out | "
          "Membrane-arm core: candidate waters | Random cavity points | Random cavity points, same polar surroundings | Deposited waters, each left out |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for e in J["sensitivity"]:
        cells = [f"{f1(e['rows'][row][reg], 3)} ({f1(e['rows'][row][reg], 4)})" for reg in REGIONS for row in (ROWS[0], ROWS[1], ROWS[2], ROWS[3])]
        L.append(f"| {e['cut-off']} | {e['residues']} | {e['network']} | " + " | ".join(cells) + " |")
    h = t["holds_at_3.2"]
    L += ["", f"Random rows of the other settings: {st['draws_sensitivity']} draws. Of the {h['all'][0]} candidate waters that join 2+ groups at {st['cut-off']} A, "
          f"{h['all'][1]} still do at 3.2 A ({h[ARM][1]} of {h[ARM][0]} in the membrane-arm core); columns `class_3.2`, `class_3.8` and `class_extended`. "
          "Extended network: the waters the list places in this structure where another structure has a deposited water (list evidence \"new: other structure\"), "
          "added as waters; random points then also keep 2.4 A from them.", "",
          "## Table 7. By chain letter of the candidate files, own tier and subunit", "",
          "| | n | apart % | one group % | joins 2+ groups % | n joins | joins titratable residues | Random cavity points: joins 2+ groups % | "
          "Random cavity points, same polar surroundings: joins 2+ groups % |",
          "|---|---|---|---|---|---|---|---|---|"]
    names = {"t": "t: tier A/B water and a density peak in the site", "u": "u: tier A/B water", "v": "v: tiers C and D only",
             "0": "0: a deposited water of another structure within 2.4 A"}
    for key, label in (("by_chain", names), ("by_tier", {k: k for k in t["by_tier"]}), ("by_subunit", {n: n for n in ND})):
        for c, e in t[key].items():
            v = e["candidate waters"]
            L.append(f"| {label[c]} | {v[0]} | {f1(v, 1)} | {f1(v, 2)} | {f1(v, 3)} | {v[3]} | {v[4]} | {f1(e[RANDOM[0]], 3)} | {f1(e[RANDOM[1]], 3)} |")
    L += [f"| {p}, membrane-arm core | {v[0]} | {f1(v, 1)} | {f1(v, 2)} | {f1(v, 3)} | {v[3]} | {v[4]} | {f1(B[p][ROWS[1]][ARM]['counts'], 3)} | "
          f"{f1(B[p][ROWS[2]][ARM]['counts'], 3)} |" for p, v in t["by_structure_arm"].items()]
    s = t["sites"]
    L += ["", "Chain letters and own tier: the random points are those drawn in the place of the candidates of that row (same structures and regions). "
          "Subunits: the random points whose own nearest protein atom is in that subunit.", "",
          "## Table 8. By site", "",
          f"Random columns: every candidate water replaced by its random point ({st['draws']} draws; mean and range).", "",
          "| A water of the site ... | Sites | Random points | Random, same polar surroundings |", "|---|---|---|---|"]
    L += [f"| {name} | {s['candidate waters'][k]} | {s[RANDOM[0]][k][0]} ({s[RANDOM[0]][k][1]}-{s[RANDOM[0]][k][2]}) | {s[RANDOM[1]][k][0]} ({s[RANDOM[1]][k][1]}-{s[RANDOM[1]][k][2]}) |"
          for k, name in enumerate(SITE_STATS)]
    z = s["shuffled in two or more structures"]
    L += ["", f"{s['sites']} candidate sites. Random points in two structures are unrelated places, so a site joining in two or more structures is rare for them by construction. "
          f"A stricter comparison keeps the joining waters and deals them out at random among the candidates of each structure and region ({s['shuffles']} shuffles): "
          f"{z[0]} sites ({z[1]}-{z[2]}) would then join in two or more structures, against {s['candidate waters'][1]} seen. "
          "The same site has the same residues around it in related structures, so this agreement shows that the calls are consistent between structures, "
          "not that the water is there.", "",
          "## Table 9. Do the joining candidates look like waters", "",
          "| Candidate waters | n | carbon within 3 A % | no polar atom within 3.5 A % | on a density peak % | by chance % | own score 0.5 or more % | tier A or B % |",
          "|---|---|---|---|---|---|---|---|"]
    for name, e in t["chemistry"].items():
        L.append(f"| {name} | {e['n']:,} | {pct(e['carbon within 3 A'], e['n'])} | {pct(e['no polar atom within 3.5 A'], e['n'])} | {pct(e['on a density peak'], e['n'])} | "
                 f"{pct(e['density peak by chance'], e['n'])} | {pct(e['own score 0.5 or more'], e['n'])} | {pct(e['tier A or B'], e['n'])} |")
    ref = t["reference"]
    L += [f"| deposited internal waters | {ref['n']:,} | {pct(ref['carbon within 3 A'], ref['n'])} | {pct(ref['no polar atom within 3.5 A'], ref['n'])} | | | | |", "",
          "Density peak by chance: the water list's level for random cavity points, by tier, weighted to these waters (results_waters_stage2).", "",
          "## Membrane-arm core: candidate waters that would join titratable residues", "",
          "Strongest sites first (chain t, u, v, 0; then the number of structures in which the site joins). The full list is `wire_waters.csv`. "
          "Joined groups: titratable residues and deposited waters in each group the water would link.", "",
          "| Site | Chain | Structure | Subunit | Own score | Tier | Density peak | Links (A) | Joined groups | Still joins at 3.2 A | With the extended network |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    nj = {x["site"]: x["n_joins"] for x in S}
    top = sorted((w for w in W if w["arm_core"] and w["joins_titratable"] == 1),
                 key=lambda w: ("tuv0".index(w["chain"]), -nj[w["site"]], w["site"], IDS.index(w["structure"])))
    L += [f"| {w['site']} | {w['chain']} | {w['structure']} | {w['subunit']} | {float(w['score']):.2f} | {w['tier']} | {w['density_peak']} | {w['links']} | "
          f"{w['group_sizes'].replace(' | ', ' / ')} | {'yes' if w['class_3.2'] == KLASS[2] else 'no'} | {'yes' if w['class_extended'] == KLASS[2] else 'no'} |" for w in top]
    L += ["", "## Files", "",
          "- `wire_waters.csv`: one row per candidate water: site, structure, chain letter and residue number in `results_candidates/<ID>_candidates.pdb`, "
          "subunit, every link with its distance, the groups it touches and their sizes, class, class at 3.2 and 3.8 A and with the extended network.",
          "- `wire_sites.csv`: one row per candidate site: in which structures its water joins groups.",
          "- `<ID>_wires.pml`: PyMOL script; shows the joining candidates of the structure with the residues and waters they link.",
          "- `wires.json`: every number of this file.", "",
          "## Limits", "",
          "- Links are distances between heavy atoms at grid positions; no hydrogens, no angles, no energies.",
          "- The deposited networks differ in how many waters they hold (Table 3). In a sparse model a candidate has fewer waters to link to and more groups are left "
          "apart; the extended-network row of Table 6 shows how much that moves the calls.",
          "- Only titratable side chains and waters are nodes. Backbone atoms and other polar side chains are left out; Table 6 shows the rates with Ser and Thr added "
          "and with Arg and Tyr left out.",
          "- The membrane-arm core is the seven ND subunits; accessory subunits and the hydrophilic arm are in the whole-complex rows.",
          "- Agreement between lineages is limited by the site table: its sequence match (xstruct.py) leaves these ND subunits without a partner chain "
          "(structure > structure): " + (", ".join(st["not paired by the sequence match"]) or "none") + ". Sites there are compared across those structures only "
          "through the C-alpha atoms of neighbouring chains.",
          "- Candidate waters are predictions; most have no support beyond the model and the agreement between structures (results_candidates). "
          "Real waters at the same grid positions join groups more than twice as often, so either many candidates are not waters or the candidate sites lie in "
          "less connected places; this analysis cannot tell which."]
    return "\n".join(L) + "\n"


def pml_text(pid, W):
    ww = [w for w in W if w["structure"] == pid and w["class"] == KLASS[2]]
    def sel(rows):
        by = {}
        for w in rows:
            by.setdefault(w["chain"], []).append(int(w["resnum"]))
        return " or ".join(f"(chain {c} and resi {'+'.join(str(n) for n in sorted(v))})" for c, v in sorted(by.items())) or "none"
    titr = " or ".join(f"(resn {r} and name {'+'.join(n)})" for r, n in TITR.items())
    L = [f"# PyMOL: candidate waters of {pid} that would join two or more groups of the hydrogen-bond network (results_wires/wires.md).",
         f"# Run in this folder: pymol {pid}_wires.pml", f"fetch {pid}, deposited, async=0", f"# or: load /your/path/{pid}.pdb, deposited",
         f"load ../results_candidates/{pid}_candidates.pdb, cand", "hide everything, cand",
         f"select joins, cand and ({sel(ww)})",
         f"select joins_titr, cand and ({sel([w for w in ww if w['joins_titratable'] == 1])})",
         f"select joins_arm, cand and ({sel([w for w in ww if w['arm_core']])})",
         f"select titr_atoms, deposited and polymer and ({titr})",
         f"select partners, (byres (titr_atoms within {R_LINK} of joins)) or (deposited and resn HOH within {R_LINK} of joins)",
         "show spheres, joins", "set sphere_scale, 0.35, cand"]
    L += [f"color {c}, cand and chain {k}" for k, c in COLOR.items()]
    L += ["show sticks, partners and not resn HOH", "show nb_spheres, partners and resn HOH",
          f"distance links, joins, titr_atoms or (deposited and resn HOH), {R_LINK}", "hide labels, links", "set dash_color, grey40",
          "# joins = joins 2+ groups; joins_titr = the groups hold titratable residues; joins_arm = membrane-arm core (ND1-ND6, ND4L)",
          "# one site:  zoom cand and chain <letter> and resi <site number>, 12" + (f"   e.g. zoom cand and chain {ww[0]['chain']} and resi {ww[0]['resnum']}, 12" if ww else ""),
          "zoom joins_arm"]
    return "\n".join(L) + "\n"


def write_out(d, W, S, J, md=None, pml=None):
    os.makedirs(d, exist_ok=True)
    for name, cols, rows in (("wire_waters.csv", WATER, W), ("wire_sites.csv", SITE, S)):
        with open(os.path.join(d, name), "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=cols)
            wr.writeheader()
            wr.writerows(rows)
    json.dump(J, open(os.path.join(d, "wires.json"), "w"), indent=1)
    open(os.path.join(d, "wires.md"), "w").write(render_md(W, S, J) if md is None else md)
    for p in IDS:
        open(os.path.join(d, f"{p}_wires.pml"), "w").write(pml_text(p, W) if pml is None else pml[p])


def typed(W, S):
    for w in W:
        for k in ("arm_core", "n_links", "n_groups", "n_titr_groups", "joins_titratable", "lone_groups"):
            w[k] = int(w[k])
    for s in S:
        for k in ("n_joins", "n_joins_titratable", "n_joins_3.2", "n_joins_extended", "n_arm_core", "n_arm_joins", "n_arm_joins_titratable", "joins_lineages",
                  "peak_where_it_joins"):
            s[k] = int(s[k])
    return W, S


def read_out(d):
    W, S = typed(list(csv.DictReader(open(os.path.join(d, "wire_waters.csv")))), list(csv.DictReader(open(os.path.join(d, "wire_sites.csv")))))
    return W, S, json.load(open(os.path.join(d, "wires.json")))


def peak_chance(a):
    t = json.load(open(os.path.join(a.list, "waters.json")))["by_tier"]["second-stage order"]
    return {k: t[k]["chance_matched"] for k in "ABCD"}


def lineages(a):
    import candidates as CA
    return {p: CA.lineage(CA.organism(os.path.join(a.ci_dir, f"{p}.pdb"))) for p in IDS}


def compute(a, G=None):
    G = G or load(a)
    G["lineage"] = lineages(a)
    G["nd_wrong"], G["nd_none"] = nd_pairs(a, {p: G["P"][p]["nd"] for p in IDS})
    main = analyse(G, R_LINK, MAIN_SET, DRAWS, detail=True)
    sens, other = sensitivity(G, main)
    W = build(G, main, other)
    S = site_rows(G, W)
    W, S = typed(json.loads(json.dumps(W)), json.loads(json.dumps(S)))
    J = json.loads(json.dumps(summary(G, main, W, S, sens, peak_chance(a))))
    G["main"] = main
    return G, W, S, J


def cmd_run(a):
    G, W, S, J = compute(a)
    write_out(a.out, W, S, J)
    P = J["rates"]["pooled"]
    for reg in REGIONS:
        print(reg)
        for name in ROWS:
            c = P[name][reg]["counts"]
            print(f"  {name:55s} n={c[0]:8.1f}  apart {f1(c, 1):>5}%  one group {f1(c, 2):>5}%  joins {f1(c, 3):>5}%  joins titratable {f1(c, 4):>5}%")
    print("wrote", a.out)


# ----------------------------------------------------------------------------- check
def num(x):
    """a table value as a number; not a number if it is empty or not one, so that a comparison with it fails instead of stopping the check"""
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def near(X, Y, r, chunk=300):
    """brute force: for every point of X the indices of Y within r and their distances"""
    out = []
    for a0 in range(0, len(X), chunk):
        d = np.sqrt(((X[a0:a0 + chunk, None, :] - Y[None, :, :]) ** 2).sum(-1))
        for row in d:
            j = np.flatnonzero(row <= r)
            out.append((j, row[j]))
    return out


def nearest(X, Y, chunk=40):
    """brute force: for every point of X the index of the nearest point of Y and its distance"""
    idx, dist = np.empty(len(X), int), np.empty(len(X))
    for a0 in range(0, len(X), chunk):
        d = np.sqrt(((X[a0:a0 + chunk, None, :] - Y[None, :, :]) ** 2).sum(-1))
        idx[a0:a0 + chunk], dist[a0:a0 + chunk] = d.argmin(1), d.min(1)
    return idx, dist


def walk(adj, nR, starts, skip=None):
    """the connected parts that the start nodes fall into, without node skip: (residues, waters, smallest node) per part"""
    seen, out = set(), []
    for s0 in starts:
        if s0 in seen:
            continue
        stack, nres, nwat, low = [s0], 0, 0, s0
        seen.add(s0)
        while stack:
            n = stack.pop()
            nres, nwat, low = nres + (n < nR), nwat + (n >= nR), min(low, n)
            for m in adj.get(n, ()):
                if m != skip and m not in seen:
                    seen.add(m)
                    stack.append(m)
        out.append((nres, nwat, low))
    return out


class Second:
    """One structure by a second route: read with gemmi, distances by brute force, groups by a walk over an adjacency list."""

    def __init__(self, a, G, p):
        import gemmi
        model = gemmi.read_structure(os.path.join(a.ci_dir, f"{p}.pdb"))[0]
        seen, rec = set(), []
        for ch in model:
            for res in ch:
                for at in res:
                    key = (ch.name, res.seqid.num, res.seqid.icode, res.name, at.name)
                    if at.element.name in ("H", "D") or key in seen:
                        continue
                    seen.add(key)
                    rec.append((ch.name.strip() or "_", res.name, f"{res.seqid.num}{res.seqid.icode.strip()}", at.name, at.element.name, res.het_flag,
                                at.pos.x, at.pos.y, at.pos.z))
        self.p, self.rec = p, rec
        self.xyz = np.array([r[6:] for r in rec], float)
        water = np.array([r[1] in C.WATER_RES for r in rec])
        self.heavy = self.xyz[~water]
        prot = ~water & np.array([r[5] == "A" for r in rec])
        self.prot, self.prot_chain = self.xyz[prot], np.array([r[0] for r in rec])[prot]
        self.polar = self.xyz[~water & np.array([r[4] in ("N", "O") for r in rec])]
        self.carbon = self.xyz[~water & np.array([r[4] == "C" for r in rec])]
        wo = np.flatnonzero(water & np.array([r[4] == "O" for r in rec]))
        self.wx, self.wlabel = self.xyz[wo], [f"{rec[i][0]}:{rec[i][1]}{rec[i][2]}:{rec[i][3]}" for i in wo]
        ti = [i for i, r in enumerate(rec) if r[5] == "A" and r[3] in TITR.get(r[1], ())]
        keys = [(rec[i][0], rec[i][2]) for i in ti]
        numb = {k: n for n, k in enumerate(dict.fromkeys(keys))}
        self.tx, self.tres, self.tatom = self.xyz[ti], np.array([numb[k] for k in keys]), [rec[i][3] for i in ti]
        self.rlabel = {numb[(rec[i][0], rec[i][2])]: f"{rec[i][0]}:{rec[i][1]}{rec[i][2]}" for i in ti}
        self.nR = len(numb)
        self.mol, self.nd = header(os.path.join(a.ci_dir, f"{p}.pdb"))
        grid = np.load(os.path.join(a.features, f"{p}_candidates.npz"))
        self.grid = {tuple(v) for v in np.round(grid["xyz"].astype(np.float64), 3).tolist()}
        inner = {tuple(v) for v in np.round(grid["pos_xyz"].astype(np.float64), 3).tolist()}
        self.internal = np.array([tuple(v) in inner for v in np.round(self.wx, 3).tolist()])
        self.sup = G["supported"][p]
        self.adj = {}

    def network(self, r, fuller=False):
        """adjacency list of the network at cut-off r: node -> linked nodes"""
        if (r, fuller) not in self.adj:
            wx = np.vstack([self.wx, self.sup]) if fuller else self.wx
            X, node = np.vstack([self.tx, wx]), np.r_[self.tres, self.nR + np.arange(len(wx))]
            adj = {}
            for i, (j, _) in enumerate(near(X, X, r)):
                for m in node[j]:
                    if m != node[i]:
                        adj.setdefault(int(node[i]), set()).add(int(m))
            self.adj[(r, fuller)] = (adj, wx)
        return self.adj[(r, fuller)]

    def links(self, q, r, fuller=False, skip=None):
        """per point: its links as (node, distance, text)"""
        _, wx = self.network(r, fuller)
        out = []
        for i, ((ta, td), (wa, wd)) in enumerate(zip(near(q, self.tx, r), near(q, wx, r))):
            best = {}
            for y, d in zip(ta, td):
                n = int(self.tres[y])
                if n not in best or d < best[n][0]:
                    best[n] = (float(d), int(y))
            L = [(n, d, f"{self.rlabel[n]}:{self.tatom[y]} {d:.2f}") for n, (d, y) in best.items()]
            L += [(self.nR + int(w), float(d), f"{self.wlabel[w] if w < len(self.wlabel) else 'placed'} {d:.2f}") for w, d in zip(wa, wd) if skip is None or w != skip[i]]
            out.append(L)
        return out

    def classes(self, q, r, fuller=False, skip=None):
        """per point: the parts of the network it links to, as (residues, waters, smallest node)"""
        adj, _ = self.network(r, fuller)
        return [walk(adj, self.nR, [n for n, _, _ in L], None if skip is None else self.nR + int(skip[i]))
                for i, L in enumerate(self.links(q, r, fuller, skip))]

    def chain(self, q):
        return self.prot_chain[nearest(q, self.prot)[0]]

    def arm(self, q):
        return np.array([c in self.nd for c in self.chain(q)], bool)

    def npol(self, q):
        return np.array([min(len(j), NPOL_CAP) for j, _ in near(q, self.polar, R_POLAR)])

    def stats(self, r=R_LINK):
        adj, wx = self.network(r)
        parts_ = walk(adj, self.nR, range(self.nR + len(wx)))
        return {"titratable residues": self.nR, "deposited waters": len(wx), "links": sum(len(v) for v in adj.values()) // 2, "groups": len(parts_),
                "groups of one": sum(a + b == 1 for a, b, _ in parts_), "largest group": max(a + b for a, b, _ in parts_),
                "groups with 2+ titratable residues": sum(a >= 2 for a, _, _ in parts_)}


def kk(parts_):
    return len(parts_), sum(a > 0 for a, _, _ in parts_), int(all(a + b == 1 for a, b, _ in parts_))


def second(a, G, r_random=R_LINK):
    """every quantity the checks compare with the files, by the second route"""
    out = {}
    for p in IDS:
        Z = Second(a, G, p)
        cq = G["cand"][p]["xyz"]
        L = Z.links(cq, R_LINK)
        cl = {key: Z.classes(cq, r, f) for key, r, f in (("main", R_LINK, False), ("3.2", 3.2, False), ("3.8", 3.8, False), ("extended", R_LINK, True))}
        gs = [{low for _, _, low in c} for c in cl["main"]]
        mates = []
        for i, (j, _) in enumerate(near(cq, cq, R_LINK)):
            mates.append({G["cand"][p]["rows"][m]["site"] for m in j if m != i and len(gs[i]) < 2 and gs[i] and gs[m] and len(gs[i] | gs[m]) >= 2})
        ch = Z.chain(cq)
        dep = np.array([kk(c) for c in Z.classes(Z.wx, R_LINK, skip=np.arange(len(Z.wx)))]).reshape(-1, 3)
        own = G["own"][p]
        ow = nearest(own, Z.wx)[0]
        grid = np.array([kk(c) for c in Z.classes(own, R_LINK, skip=ow)]).reshape(-1, 3)
        inner = Z.wx[Z.internal]
        darm = Z.arm(Z.wx)
        R = {"links": [[t for _, _, t in x] for x in L], "class": {k: [kk(c) for c in v] for k, v in cl.items()},
             "sizes": [sorted((a_, b_) for a_, b_, _ in c) for c in cl["main"]], "residues": [{Z.rlabel[n] for n, _, _ in x if n < Z.nR} for x in L],
             "mates": mates, "chain": ch, "nd": Z.nd, "mol": Z.mol, "arm": np.array([c in Z.nd for c in ch]),
             "rows": {ROWS[3]: both(dep, darm), ROWS[4]: both(dep[Z.internal], darm[Z.internal]), ROWS[5]: both(grid, Z.arm(own))},
             "position": Counter((min(int(x), 2), min(int(y), 2)) for x, y in zip(dep[ow, 0], grid[:, 0])),
             "position_titr": Counter((int(x >= 2), int(y >= 2)) for x, y in zip(dep[ow, 1], grid[:, 1])), "stats": Z.stats(),
             "position_tier": Counter((bool(t), min(int(x), 2) == min(int(y), 2)) for t, x, y in zip(G["own_ab"][p], dep[ow, 0], grid[:, 0])),
             "reference": [len(inner), int((nearest(inner, Z.carbon)[1] <= R_CARBON).sum()), sum(len(j) == 0 for j, _ in near(inner, Z.polar, R_POLAR))]}
        # the candidates and the first draw of each random row: do the points obey the rules, and their classes by this route
        E = G["E"][(p, False)]
        carm, cnp = Z.arm(cq), Z.npol(cq)
        R["rules"], R["draw0"] = {}, {}
        for name, pts in [("candidate waters", cq)] + [(n, draw(E, quotas(E, G["main"][p]["arm"], G["main"][p]["npol"], n == RANDOM[1]), seed(p, n, 0))[0]) for n in RANDOM]:
            parm = Z.arm(pts)
            bad = {"off the grid": sum(tuple(v) not in Z.grid for v in np.round(pts, 3).tolist()), "within 2.4 A of a model atom": int((nearest(pts, Z.heavy)[1] < MIN_SEP - 1e-6).sum()),
                   "within 2.4 A of a deposited water": int((nearest(pts, Z.wx)[1] <= MIN_SEP).sum()),
                   "closer than 2.4 A to each other": sum(len(j) > 1 for j, _ in near(pts, pts, MIN_SEP - 1e-6)),
                   "number per region": int(Counter(parm.tolist()) != Counter(carm.tolist()))}
            if name == RANDOM[1]:
                bad["polar surroundings"] = int(Counter(zip(parm.tolist(), Z.npol(pts).tolist())) != Counter(zip(carm.tolist(), cnp.tolist())))
            R["rules"][name] = {k: v for k, v in bad.items() if v}
            if name in RANDOM:
                R["draw0"][name] = both(np.array([kk(c) for c in Z.classes(pts, r_random)]).reshape(-1, 3), parm)
        out[p] = R
    return out


def nd_pairs(a, nd):
    """the ND labels of the headers against the sequence match between structures (xstruct.py, the match behind the site
    table): pairs whose matched chain carries another label, and pairs that the match leaves without a partner"""
    import xstruct as XS
    X = XS.Complexes(a.ci_dir)
    wrong, none = [], []
    for x in IDS:
        for y in IDS:
            if x != y:
                for c, label in sorted(nd[x].items(), key=lambda t: t[1]):
                    m = X.chain_map[(x, y)].get(c)
                    if m is None:
                        none.append(f"{label} {x}>{y}")
                    elif nd[y].get(m) != label:
                        wrong.append(f"{label} {x}>{y}")
    return wrong, none


def prepare(a):
    G, W, S, J = compute(a)
    return {"G": G, "W": W, "S": S, "J": J, "second": second(a, G), "pymol": {}, "peak": peak_chance(a)}


def recount_sites(W, sites, lineage):
    """the site table from the water table, written out again without the run's code path"""
    out = []
    for s in sites:
        ww = [w for w in W if w["site"] == s["site"]]
        j = [w for w in ww if w["n_groups"] >= 2]
        jt = [w for w in ww if w["n_titr_groups"] >= 2]
        out.append({"site": s["site"], "chain": s["chain"], "group": s["group"], "n_placed": s["n_placed"], "placed_in": s["placed_in"], "n_lineages": s["n_lineages"],
                    "n_joins": len(j), "joins_in": "+".join(w["structure"] for w in j), "n_joins_titratable": len(jt), "joins_titratable_in": "+".join(w["structure"] for w in jt),
                    "n_joins_3.2": len([w for w in ww if w["class_3.2"] == KLASS[2]]), "n_joins_extended": len([w for w in ww if w["class_extended"] == KLASS[2]]),
                    "n_arm_core": len([w for w in ww if w["arm_core"] == 1]), "n_arm_joins": len([w for w in j if w["arm_core"] == 1]),
                    "n_arm_joins_titratable": len([w for w in jt if w["arm_core"] == 1]), "subunits": " ".join(sorted({w["subunit"] for w in ww if w["subunit"]})),
                    "joins_lineages": len({lineage[w["structure"]] for w in j}), "peak_where_it_joins": sum(int(num(w["density_peak"])) for w in j)})
    return out


def diff(x, y, path=""):
    """the paths at which two JSON values differ"""
    if isinstance(x, dict) and isinstance(y, dict):
        return [d for k in sorted(set(x) | set(y)) for d in (diff(x[k], y[k], f"{path}/{k}") if k in x and k in y else [f"{path}/{k}"])]
    if isinstance(x, list) and isinstance(y, list) and len(x) == len(y):
        return [d for k, (u, v) in enumerate(zip(x, y)) for d in diff(u, v, f"{path}/{k}")]
    return [] if x == y else [path]


def pymol_run(a, p, text):
    """the PyMOL script of structure p, with the deposited model and the candidate file read from disk"""
    from pymol import cmd
    cmd.reinitialize()
    cmd.feedback("disable", "all", "everything")
    cmd.set("fetch_path", tempfile.gettempdir())
    model, cand = os.path.abspath(os.path.join(a.ci_dir, p + ".pdb")), os.path.abspath(a.candidates) + os.sep
    for ln in text.splitlines():
        ln = ln.strip()
        if ln and not ln.startswith("#"):
            cmd.do(ln.replace(f"fetch {p}, deposited, async=0", f"load {model}, deposited").replace("load ../results_candidates/", f"load {cand}"))
    return cmd


def pymol_probe(a, p, text, cache):
    """what PyMOL selects and links after running the script: cached by the script's text"""
    if (p, text) not in cache:
        cmd = pymol_run(a, p, text)
        info, sel = {}, {}
        cmd.iterate("deposited or cand", "info[(model, index)] = (chain, resi, resn)", space={"info": info})
        for name in ("joins", "joins_titr", "joins_arm"):
            got = []
            cmd.iterate(name, "got.append((chain, resi))", space={"got": got})
            sel[name] = sorted(got)
        pairs = {(info[x][:2], info[y]) for x, y in cmd.find_pairs("joins", "titr_atoms or (deposited and resn HOH)", cutoff=R_LINK, mode=0)}
        cache[(p, text)] = {"sel": sel, "pairs": pairs, "waters": cmd.count_atoms("deposited and resn HOH and elem O"), "objects": sorted(cmd.get_names("objects"))}
    return cache[(p, text)]


def run_checks(a, d, F):
    G, sec, res = F["G"], F["second"], []
    W, S, J = read_out(d)
    cand = [r for p in IDS for r in G["cand"][p]["rows"]]
    flat = {k: [x for p in IDS for x in sec[p][k]] for k in ("links", "sizes", "residues", "mates", "chain", "arm")}
    kl = {k: [x for p in IDS for x in sec[p]["class"][k]] for k in ("main", "3.2", "3.8", "extended")}
    same = len(W) == len(cand)

    def add(name, bad, good):
        res.append((name, not bad, good if not bad else bad))

    # 1 a row dropped, doubled or moved; a coordinate or a copied column changed
    keys = ("site", "structure", "chain", "resnum", "group", "x", "y", "z", "score", "tier", "density_peak", "n_polar", "dist_carbon")
    bad = [] if same else [f"{len(W)} water rows, {len(cand)} candidate waters"]
    n = sum(any(str(w[k]) != str(r[k]) for k in keys) for w, r in zip(W, cand))
    bad += [f"{n} water rows differ from results_candidates"] if n else []
    n = (len(S) != len(G["sites"])) + sum(any(str(s[k]) != str(c[k]) for k in ("site", "chain", "group", "n_placed", "placed_in", "n_lineages")) for s, c in zip(S, G["sites"]))
    bad += [f"{n} site rows differ from results_candidates"] if n else []
    add("one row per candidate water and per candidate site, copied columns equal to results_candidates", "; ".join(bad), f"{len(W)} waters, {len(S)} sites")
    if not same:
        return res + [("the other lines need one row per candidate water", False, "not run")]

    # 2 a link dropped, added or renamed; a distance changed
    n = 0
    for w, L in zip(W, flat["links"]):
        got = [x for x in w["links"].split("; ") if x]
        dist = [num(x.rsplit(" ", 1)[-1]) for x in got]
        n += not (sorted(got) == sorted(L) and w["n_links"] == len(L) and all(x <= y for x, y in zip(dist, dist[1:])))
    add("links of every candidate water: gemmi reader and brute-force distances", f"{n} rows differ" if n else "", f"{sum(len(L) for L in flat['links'])} links")

    # 3 a class, a group count or a group size changed
    n = 0
    for w, (k, kt, lone), sizes, resid in zip(W, kl["main"], flat["sizes"], flat["residues"]):
        got = sorted(tuple(int(num(v.split()[0])) for v in g.split(", ")) for g in w["group_sizes"].split(" | ") if g) if w["group_sizes"] else []
        n += not (w["n_groups"] == k and w["n_titr_groups"] == kt and w["class"] == KLASS[min(k, 2)] and w["joins_titratable"] == int(kt >= 2)
                  and w["lone_groups"] == int(k >= 2 and lone == 1) and got == sizes and set(w["residues_linked"].split()) == resid)
    add("groups and classes: walk over an adjacency list", f"{n} rows differ" if n else "", f"{sum(k[0] >= 2 for k in kl['main'])} join 2+ groups")

    # 4 a chain, subunit or region changed; ND labels that do not name the same subunit in two structures
    n = 0
    for w, ch in zip(W, flat["chain"]):
        z = sec[w["structure"]]
        n += not (w["protein_chain"] == ch and w["subunit"] == z["nd"].get(ch, "") and w["molecule"] == z["mol"].get(ch, "") and w["arm_core"] == int(ch in z["nd"]))
    bad = ([f"{n} rows differ"] if n else []) + ([f"ND labels that the sequence match pairs with another subunit: {F['G']['nd_wrong']}"] if F["G"]["nd_wrong"] else [])
    bad += ["the chain letters of wires.json differ"] if J["settings"]["membrane-arm core"] != {p: {v: k for k, v in sec[p]["nd"].items()} for p in IDS} else []
    add("subunit and region of every candidate water; ND chains against the sequence match between structures", "; ".join(bad),
        f"{sum(w['arm_core'] for w in W)} in the membrane-arm core")

    # 5 a class at another cut-off or with the extended network changed; a neighbouring candidate dropped
    n = sum(not (w["class_3.2"] == KLASS[min(a_[0], 2)] and w["class_3.8"] == KLASS[min(b_[0], 2)] and w["class_extended"] == KLASS[min(c_[0], 2)]
                 and set(w["chain_with"].split()) == m) for w, a_, b_, c_, m in zip(W, kl["3.2"], kl["3.8"], kl["extended"], flat["mates"]))
    add("classes at 3.2 and 3.8 A and with the extended network, neighbouring candidates", f"{n} rows differ" if n else "",
        f"{sum(k[0] >= 2 for k in kl['extended'])} join with the extended network")

    # 6 a site count changed
    want = recount_sites(W, G["sites"], G["lineage"])
    n = sum(any(str(s[k]) != str(t[k]) for k in SITE) for s, t in zip(S, want)) + (len(S) != len(want))
    add("site table recounted from the water table", f"{n} rows differ" if n else "", f"{sum(s['n_joins'] >= 1 for s in S)} sites join in 1+ structures")

    # 7 a number of wires.json changed: the run repeated, the candidate numbers recounted from the table, the reference rows by the second route
    bad = [f"differs from a fresh run at {', '.join(diff(J, F['J'])[:4])}"] if diff(J, F["J"]) else []
    try:
        arm = [w["arm_core"] == 1 for w in W]
        for p in IDS + ["pooled"]:
            ww = [w for w in W if p == "pooled" or w["structure"] == p]
            for reg in REGIONS:
                got = (J["rates"]["pooled"] if p == "pooled" else J["rates"]["by_structure"][p])[ROWS[0]][reg]["counts"]
                bad += [f"candidate counts {p} {reg}"] if got != counts_of([w for w in ww if reg == "all" or w["arm_core"]]) else []
                for name in (ROWS[3], ROWS[4], ROWS[5]):
                    got = (J["rates"]["pooled"] if p == "pooled" else J["rates"]["by_structure"][p])[name][reg]["counts"]
                    exp = [int(v) for v in np.sum([sec[q]["rows"][name][reg] for q in (IDS if p == "pooled" else [p])], axis=0)]
                    bad += [f"{name} {p} {reg}"] if got != exp else []
        pos = sum((sec[p]["position"] for p in IDS), Counter())
        post = sum((sec[p]["position_titr"] for p in IDS), Counter())
        bad += ["position table"] if J["position"] != {"matrix": [[pos[(x, y)] for y in range(3)] for x in range(3)], "titratable": [[post[(x, y)] for y in range(2)] for x in range(2)],
                                                       "same class by own tier": position_tier(sum((sec[p]["position_tier"] for p in IDS), Counter()))} else []
        ref = np.sum([sec[p]["reference"] for p in IDS], axis=0)
        bad += ["deposited internal waters of Table 9"] if list(J["tables"]["reference"].values()) != [int(v) for v in ref] else []
        bad += [f"network of {p}" for p in IDS if any(J["network"][p][k] != v for k, v in sec[p]["stats"].items())]
        t = J["tables"]
        bad += ["by chain"] if any(t["by_chain"][c]["candidate waters"] != counts_of([w for w in W if w["chain"] == c]) for c in COLOR) else []
        bad += ["by own tier"] if any(t["by_tier"][name]["candidate waters"] != counts_of([w for w in W if (w["tier"] in "AB") == ab])
                                      for name, ab in (("own tier A or B", True), ("own tier C or D", False))) else []
        bad += ["by subunit"] if any(t["by_subunit"][x]["candidate waters"] != counts_of([w for w in W if w["subunit"] == x]) for x in ND) else []
        bad += ["by structure, membrane-arm core"] if any(t["by_structure_arm"][p] != counts_of([w for w in W if w["structure"] == p and w["arm_core"]]) for p in IDS) else []
        j32 = [w["class"] == KLASS[2] and w["class_3.2"] == KLASS[2] for w in W]
        bad += ["holds at 3.2 A"] if t["holds_at_3.2"] != {"all": [sum(w["class"] == KLASS[2] for w in W), sum(j32)],
                                                          ARM: [sum(w["class"] == KLASS[2] and w["arm_core"] for w in W), sum(x and y for x, y in zip(j32, arm))]} else []
        bad += ["chains of candidates"] if t["chain_with"] != {"all": sum(bool(w["chain_with"]) for w in W), ARM: sum(bool(w["chain_with"]) and w["arm_core"] for w in W)} else []
        st = [sum(s["n_joins"] >= 1 for s in S), sum(s["n_joins"] >= 2 for s in S), sum(s["joins_lineages"] >= 2 for s in S), sum(s["n_joins_titratable"] >= 1 for s in S),
              sum(s["n_joins_titratable"] >= 2 for s in S), sum(s["n_arm_joins"] >= 1 for s in S), sum(s["n_arm_joins_titratable"] >= 1 for s in S)]
        bad += ["site counts"] if t["sites"]["candidate waters"] != st or t["sites"]["sites"] != len(S) else []
        for reg in REGIONS:
            ww = [w for w in W if reg == "all" or w["arm_core"]]
            exp = {"joins": sum(w["class"] == KLASS[2] for w in ww), "still joins": sum(w["class"] == KLASS[2] and w["class_extended"] == KLASS[2] for w in ww),
                   "joins only with the extended network": sum(w["class"] != KLASS[2] and w["class_extended"] == KLASS[2] for w in ww)}
            bad += [f"extended network {reg}"] if t["extended"][reg] != exp else []
        bad += ["chemistry table"] if t["chemistry"] != json.loads(json.dumps(chemistry(W, F["peak"]))) else []
    except Exception as e:  # a broken file must fail the line, not stop the check
        bad.append(f"not readable: {type(e).__name__} {e}")
    add("wires.json: the run repeated; candidate numbers recounted from the table; deposited and grid-point rows, position table and networks by the second route",
        "; ".join(bad[:6]), "every number")

    # 8 (a check of the method, not of a file) random points that break the candidates' rules; classes of random points that the second route does not reproduce
    bad = [f"{p} {name}: {v}" for p in IDS for name, v in sec[p]["rules"].items() if v]
    bad += [f"{p} {name}: classes of the first draw" for p in IDS for name in RANDOM if sec[p]["draw0"][name] != G["main"][p]["draws"][name][0]]
    add("candidates and the first draw of both random rows obey the rules (on the grid, 2.4 A from atoms, waters and each other, numbers per region and polar "
        "surroundings); classes of those draws by the second route", "; ".join(bad[:4]), f"{len(IDS)} structures")

    # 9 a number of the report changed
    add("wires.md is the rendering of the tables and wires.json", "differs" if open(os.path.join(d, "wires.md")).read() != render_md(W, S, J) else "", "")

    # 10 a PyMOL script that selects or links something else than the table says
    bad = []
    try:
        import pymol  # noqa: F401
        have = True
    except ImportError:
        have = False
    for p in IDS:
        text = open(os.path.join(d, f"{p}_wires.pml")).read()
        bad += [f"{p}: text"] if text != pml_text(p, W) else []
        if not have:
            continue
        got = pymol_probe(a, p, text, F["pymol"])
        ww = [w for w in W if w["structure"] == p and w["class"] == KLASS[2]]
        for name, rows in (("joins", ww), ("joins_titr", [w for w in ww if w["joins_titratable"] == 1]), ("joins_arm", [w for w in ww if w["arm_core"]])):
            bad += [f"{p}: selection {name}"] if got["sel"][name] != sorted((w["chain"], str(w["resnum"])) for w in rows) else []
        exp = set()
        for w in ww:
            for x in w["links"].split("; "):
                c, r, _ = x.rsplit(" ", 1)[0].split(":")
                exp.add(((w["chain"], str(w["resnum"])), (c, r[3:], r[:3])))
        bad += [f"{p}: {len(exp ^ got['pairs'])} links differ"] if exp != got["pairs"] else []
        bad += [f"{p}: waters"] if got["waters"] != len(G["P"][p]["wx"]) else []
        bad += [f"{p}: objects {got['objects']}"] if not {"deposited", "cand", "links"} <= set(got["objects"]) else []
    add("PyMOL scripts: text; in PyMOL the selections and the drawn links equal the table" + ("" if have else " (PyMOL not installed: text only)"), "; ".join(bad[:5]), "")
    return res


def tampered(W, S, J, d0):
    """broken copies: name -> (W, S, J, md or None, pml or None); md None = rendered from the broken tables"""
    out = {}

    def fresh():
        return copy.deepcopy(W), copy.deepcopy(S), copy.deepcopy(J)

    ji = next(i for i, w in enumerate(W) if w["class"] == KLASS[2] and w["n_links"] >= 3)
    jt = next(i for i, w in enumerate(W) if w["joins_titratable"] == 1 and w["arm_core"] == 1)
    w, s, j = fresh()
    del w[7]
    out["a water row dropped"] = (w, s, j)
    w, s, j = fresh()
    w[3]["x"] = f"{float(w[3]['x']) + 0.5:.3f}"
    out["a coordinate moved by 0.5 A"] = (w, s, j)
    w, s, j = fresh()
    s[11]["placed_in"] = "8OM1+7O71"
    s[11]["n_placed"] = "2" if s[11]["n_placed"] != "2" else "3"
    out["a site row with another set of placing structures"] = (w, s, j)
    w, s, j = fresh()
    parts_ = w[ji]["links"].split("; ")
    w[ji]["links"] = "; ".join([parts_[0].rsplit(" ", 1)[0] + f" {float(parts_[0].rsplit(' ', 1)[1]) + 0.2:.2f}"] + parts_[1:])
    out["a link distance changed by 0.2 A"] = (w, s, j)
    w, s, j = fresh()
    w[ji]["links"] = "; ".join(w[ji]["links"].split("; ")[:-1])
    w[ji]["n_links"] -= 1
    out["a link left out"] = (w, s, j)
    w, s, j = fresh()
    x = w[jt]["links"].split("; ")
    k = next(i for i, v in enumerate(x) if "HOH" not in v)
    c, r, rest = x[k].split(":", 2)
    x[k] = f"{c}:{r[:3]}{int(''.join(ch for ch in r[3:] if ch.isdigit())) + 1}:{rest}"
    w[jt]["links"] = "; ".join(x)
    out["a linked residue renumbered"] = (w, s, j)
    w, s, j = fresh()
    w[ji].update({"class": KLASS[1], "n_groups": 1})
    out["a joining water called one group"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(w) if v["class"] == KLASS[2] and v["joins_titratable"] == 0)
    w[k].update({"joins_titratable": 1, "n_titr_groups": 2})
    out["a water marked as joining titratable residues"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(w) if v["class"] == KLASS[2] and v["lone_groups"] == 0)
    w[k]["lone_groups"] = 1
    out["a joining water said to link only lone residues or waters"] = (w, s, j)
    w, s, j = fresh()
    g = w[ji]["group_sizes"].split(" | ")
    a_, b_ = g[0].split(", ")
    w[ji]["group_sizes"] = " | ".join([f"{int(a_.split()[0]) + 1} res, {b_}"] + g[1:])
    out["a group size changed"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(w) if v["arm_core"] == 0)
    w[k]["arm_core"] = 1
    out["a water moved into the membrane-arm core"] = (w, s, j)
    w, s, j = fresh()
    w[jt]["subunit"] = "ND3" if w[jt]["subunit"] != "ND3" else "ND1"
    out["a subunit renamed"] = (w, s, j)
    w, s, j = fresh()
    a_, b_ = j["settings"]["membrane-arm core"][IDS[1]]["ND1"], j["settings"]["membrane-arm core"][IDS[1]]["ND2"]
    j["settings"]["membrane-arm core"][IDS[1]].update({"ND1": b_, "ND2": a_})
    out["two ND chain letters swapped in wires.json"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(w) if v["class"] == KLASS[2] and v["class_3.2"] != KLASS[2])
    w[k]["class_3.2"] = KLASS[2]
    out["a class at 3.2 A changed"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(w) if v["class_extended"] != v["class"])
    w[k]["class_extended"] = w[k]["class"]
    out["a class with the extended network changed"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(w) if v["chain_with"])
    w[k]["chain_with"] = ""
    out["a neighbouring candidate left out"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(s) if v["n_joins"] == 1)
    s[k]["n_joins"] = 2
    out["a site said to join in two structures"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(s) if v["n_arm_joins"] == 0 and v["n_joins"] >= 1)
    s[k]["n_arm_joins"] = 1
    out["a site given a joining water in the membrane-arm core"] = (w, s, j)
    w, s, j = fresh()
    j["rates"]["pooled"][ROWS[0]]["all"]["counts"][3] += 5
    out["wires.json: five more joining candidates"] = (w, s, j)
    w, s, j = fresh()
    j["rates"]["pooled"][ROWS[1]]["all"]["counts"][3] -= 20
    out["wires.json: the random rate lowered"] = (w, s, j)
    w, s, j = fresh()
    j["rates"]["pooled"][ROWS[2]][ARM]["range_joins"][1] = 5.0
    out["wires.json: the range of a random row narrowed"] = (w, s, j)
    w, s, j = fresh()
    j["rates"]["by_structure"][IDS[2]][ROWS[3]]["all"]["counts"][3] -= 30
    out["wires.json: fewer joining deposited waters in one structure"] = (w, s, j)
    w, s, j = fresh()
    j["rates"]["pooled"][ROWS[5]][ARM]["counts"][3] -= 30
    out["wires.json: fewer joining real waters at grid points"] = (w, s, j)
    w, s, j = fresh()
    j["position"]["matrix"][2][2] += 40
    j["position"]["matrix"][2][1] -= 40
    out["wires.json: the grid position made to look better"] = (w, s, j)
    w, s, j = fresh()
    j["sensitivity"][0]["rows"][ROWS[1]]["all"][3] = round(j["sensitivity"][0]["rows"][ROWS[1]]["all"][3] + 20, 2)
    out["wires.json: a sensitivity cell changed"] = (w, s, j)
    w, s, j = fresh()
    j["tables"]["sites"][RANDOM[0]][1] = [0.5, 0, 2]
    out["wires.json: the chance level of a site count lowered"] = (w, s, j)
    w, s, j = fresh()
    j["merged"]["all five"]["random cavity points"][0] = 60.0
    out["wires.json: fewer groups joined by random points"] = (w, s, j)
    w, s, j = fresh()
    j["network"][IDS[0]]["largest group"] = 100
    out["wires.json: a network number changed"] = (w, s, j)
    w, s, j = fresh()
    j["tables"]["chemistry"][KLASS[2]]["on a density peak"] += 10
    out["wires.json: more density peaks among the joining waters"] = (w, s, j)
    w, s, j = fresh()
    j["tables"]["reference"]["carbon within 3 A"] += 200
    out["wires.json: more deposited waters next to a carbon"] = (w, s, j)
    w, s, j = fresh()
    j["position"]["same class by own tier"]["C or D"][1] += 15
    out["wires.json: the grid position made to look better for tiers C and D"] = (w, s, j)
    w, s, j = fresh()
    j["tables"]["by_tier"]["own tier A or B"][RANDOM[1]][3] = 10.0
    out["wires.json: a random rate by own tier lowered"] = (w, s, j)
    w, s, j = fresh()
    md = render_md(w, s, j)
    k = f"{j['rates']['pooled'][ROWS[0]]['all']['counts'][3]} of "
    assert md.count(k) >= 1
    out["wires.md: the headline count changed"] = (w, s, j, md.replace(k, f"{j['rates']['pooled'][ROWS[0]]['all']['counts'][3] + 30} of ", 1))
    w, s, j = fresh()
    pml = {p: pml_text(p, w) for p in IDS}
    row = next(v for v in w if v["structure"] == IDS[1] and v["class"] == KLASS[2])
    pml[IDS[1]] = pml[IDS[1]].replace(f"{row['resnum']}+", "", 1) if f"{row['resnum']}+" in pml[IDS[1]] else pml[IDS[1]].replace(f"+{row['resnum']}", "", 1)
    assert pml[IDS[1]] != pml_text(IDS[1], w)
    out["a PyMOL script without one joining water"] = (w, s, j, None, pml)
    w, s, j = fresh()
    pml = {p: pml_text(p, w) for p in IDS}
    pml[IDS[3]] = pml[IDS[3]].replace(f"titr_atoms or (deposited and resn HOH), {R_LINK}", "titr_atoms or (deposited and resn HOH), 4.0")
    assert pml[IDS[3]] != pml_text(IDS[3], w)
    out["a PyMOL script that draws links up to 4.0 A"] = (w, s, j, None, pml)
    return out


def cmd_check(a):
    F = prepare(a)
    res = run_checks(a, a.out, F)
    for k, (name, ok, detail) in enumerate(res):
        print(f"{k + 1:2d} [{'ok' if ok else 'FAIL'}] {name}" + (f" - {detail}" if detail else ""), flush=True)
    good = all(ok for _, ok, _ in res)
    if a.tamper:
        W, S, J = read_out(a.out)
        print("\nbroken copies (each has to fail):")
        lines, fired = [name for name, _, _ in res], set()
        for what, t in tampered(W, S, J, a.out).items():
            t = tuple(t) + (None,) * (5 - len(t))
            with tempfile.TemporaryDirectory() as d:
                write_out(d, t[0], t[1], t[2], t[3], t[4])
                try:
                    failed = [k + 1 for k, (_, ok, _) in enumerate(run_checks(a, d, F)) if not ok]
                except Exception as e:  # a crash is not a catch
                    failed = []
                    print(f"   the check stopped on this copy: {type(e).__name__} {e}")
            fired.update(failed)
            print(f"[{'caught' if failed else 'NOT CAUGHT'}] {what} - by line {', '.join(map(str, failed)) or '-'}", flush=True)
            good &= bool(failed)
        # line 8 tests the method, not a file: the second route run at another cut-off has to disagree
        F2 = dict(F, second=second(a, F["G"], r_random=R_LINK - 0.3))
        failed = [k + 1 for k, (_, ok, _) in enumerate(run_checks(a, a.out, F2)) if not ok]
        fired.update(failed)
        print(f"[{'caught' if failed else 'NOT CAUGHT'}] the second route classifying the random points at {R_LINK - 0.3:.1f} A - by line {', '.join(map(str, failed)) or '-'}")
        good &= bool(failed)
        quiet = [k + 1 for k in range(len(lines)) if k + 1 not in fired]
        print("lines that no broken copy sets off: " + (", ".join(map(str, quiet)) if quiet else "none"))
        good &= not quiet
    print("PASS" if good else "FAIL")
    raise SystemExit(0 if good else 1)


def cmd_figure(a):
    """one joining site in one structure, drawn with PyMOL: the candidate, what it links and the residues around it"""
    W, S, J = read_out(a.out)
    nj = {x["site"]: x["n_joins"] for x in S}
    top = sorted((w for w in W if w["arm_core"] and w["joins_titratable"] == 1 and w["class_3.2"] == KLASS[2]),
                 key=lambda w: ("tuv0".index(w["chain"]), -nj[w["site"]], -int(w["density_peak"]), w["site"], IDS.index(w["structure"])))
    w = next((x for x in W if x["site"] == a.site and x["structure"] == a.structure), None) if a.site else top[0]
    cmd = pymol_run(a, w["structure"], open(os.path.join(a.out, f"{w['structure']}_wires.pml")).read())
    me = f"cand and chain {w['chain']} and resi {w['resnum']}"
    for ln in ("hide everything", "delete links", f"select shell8, byres (deposited within 6 of ({me}))", "show sticks, shell8 and not resn HOH and not name N+C+O",
               f"show nb_spheres, deposited and resn HOH within 10 of ({me})", f"show spheres, {me}", f"set sphere_scale, 0.4, {me}",
               "color grey80, deposited and elem C", "color marine, deposited and resn HOH",
               f"select linked, byres (titr_atoms within {R_LINK} of ({me}))", "color palegreen, linked and elem C",
               f"distance wire, {me}, titr_atoms or (deposited and resn HOH), {R_LINK}", "set dash_color, black", "set dash_width, 3", "set label_size, 18",
               "set label_color, black", "bg_color white", "set ray_opaque_background, 1", f"orient linked or ({me})", f"zoom {me}, 8"):
        cmd.do(ln)
    out = os.path.join(a.out, f"example_{w['site']}_{w['structure']}.png")
    cmd.png(out, width=1400, height=1000, dpi=200, ray=1)
    print("wrote", out, "-", w["site"], w["structure"], "chain", w["chain"], w["subunit"], "links", w["links"], "| groups", w["group_sizes"])



if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "check", "figure"])
    ap.add_argument("--ci-dir", default="../../wang-py/dowsernn/test_data", help="folder with the 5 Complex I PDB files")
    ap.add_argument("--list", default="results_waters_stage2", help="the water list (waterlist2.py)")
    ap.add_argument("--candidates", default="results_candidates", help="the candidate files (candidates.py)")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--out", default="results_wires")
    ap.add_argument("--tamper", action="store_true", help="check: also build broken copies of the files and require the check to fail on each")
    ap.add_argument("--site", default="", help="figure: the site to draw (default: the strongest membrane-arm site that joins titratable residues)")
    ap.add_argument("--structure", default="", help="figure: the structure to draw it in")
    a = ap.parse_args()
    {"run": cmd_run, "check": cmd_check, "figure": cmd_figure}[a.cmd](a)
