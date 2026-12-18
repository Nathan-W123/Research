#!/usr/bin/env python3
"""Water wires: which candidate waters of Complex I would link parts of the hydrogen-bond network that the deposited
models leave apart.

Network of one structure: titratable side chains (Asp, Glu, His, Lys, Arg, Tyr: their side-chain N and O atoms) and
the deposited waters. Two of them are linked when two such atoms lie within 3.5 A. The models carry no hydrogens, so
a link is a distance, not a proven hydrogen bond. A group is a connected part of this network.

Every candidate water (--candidates: the waters a structure itself places in the candidate sites) is tested
alone against the network of its structure:
  apart            no link
  one group        links to one group
  joins 2+ groups  links to two or more groups that the deposited model leaves apart
  joins titratable residues   two or more of those groups hold a titratable residue

Beside every candidate rate the tables give
  deposited waters, each left out and tested the same way at its own position
  real waters at the list's grid points: placed waters on a deposited water (list evidence "own model"), tested at
  the grid point with that water left out
  new placed waters outside the candidate sites (placed by one structure only)
  random cavity points under the candidates' rules (2.4 A from every model atom and deposited water, 2.4 A apart,
  the same number per structure and region); the same matched on the number of polar atoms within 3.5 A; and the
  same matched on the surroundings (carbon contact, number of polar atoms, a polar atom within 3.0 A, deposited
  waters within 3.5 A). Only the last row is made of places that look like the candidates' places.

A join is called firm when it holds under four tests: links at 3.2 A, links at 3.8 A, groups linked at 4.0 A, and
other polar atoms of the model (backbone, other side chains, ligands) counted as connectors between groups.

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
import subprocess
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
        "Asp Glu His Lys": {k: TITR[k] for k in ("ASP", "GLU", "HIS", "LYS")}}  # the last one is DEHK below
MAIN_SET = "Asp Glu His Lys Arg Tyr"
DEHK = "Asp Glu His Lys"   # the residue set without Arg and Tyr
R_LINK = 3.5
CUTS = (3.2, 3.5, 3.8)
R_POLAR, R_CARBON, R_CLOSE = 3.5, 3.0, 3.0
CARBON_TOL = 1e-3  # the candidate table prints the carbon distance to 3 decimals: measured again from the table's position it differs by at most 0.0005 A
R_GROUPS = 4.0      # firmness test: the groups of the network linked at this distance, the water's own links at R_LINK
NPOL_CAP = 5        # polar atoms within 3.5 A: 0, 1, 2, 3, 4, 5 or more
NWAT_CAP = 2        # deposited waters within 3.5 A: 0, 1, 2 or more
FEAT = ("npol", "carbon", "close", "nwat")  # surroundings of a point that a random row can be matched on
DRAWS = 100         # random draws for the main tables
DRAWS_SENS = 20     # random draws for the sensitivity rows
SHUFFLES = 1000     # site level: which water joins, shuffled within each structure
ND = ("ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6")
ARM = "membrane-arm core"
REGIONS = ("all", ARM)
KLASS = ("apart", "one group", "joins 2+ groups")
COUNT = ("n", "apart", "one group", "joins 2+ groups", "joins titratable residues", "joins 2+ groups, each a lone residue or water",
         "joins 2+ groups, the second largest a lone residue or water", "joins two groups of 3+ members")
ROWS = ("candidate waters", "random cavity points", "random cavity points, same number of polar atoms", "random cavity points, same surroundings",
        "deposited waters, each left out", "deposited internal waters, each left out", "real waters at the list's grid points",
        "new placed waters outside the candidate sites")
CAND, RND, RNP, RNS, DEP, DEPI, GRID, NEW = ROWS
RANDOM = (RND, RNP, RNS)
MATCH = {RND: (), RNP: ("npol",), RNS: FEAT}  # what each random row shares with the candidates, beside structure and region
LADDER = {"random cavity points, same carbon contact": ("carbon",),
          "random cavity points, same number of polar atoms and carbon contact": ("npol", "carbon")}  # two more rows, for the table of controls only
TESTS = ("links at 3.2 A", "links at 3.8 A", "groups linked at 4.0 A", "other polar atoms as connectors")
TCOUNT = ("joins at 3.5 A",) + TESTS[:2] + ("all three cut-offs",) + TESTS[2:] + ("all four tests (firm)",)
SURR = ("n", "carbon within 3 A", "no polar atom within 3.5 A", "a polar atom within 3.0 A", "no deposited water within 3.5 A")
NEWLIST = ("new: no support", "new: density peak")  # list evidence of a new placed water that no structure models
MERGED = ("groups", "groups that hold a titratable residue", "groups that hold a titratable residue of the membrane-arm core")
# names in the pages and file headers; main() sets them from the arguments
NAMES = {"list": "results_waters_stage2", "candidates": "results_candidates", "wires": "results_wires", "cand_rel": "../results_candidates", "note": ""}
WATER = ("site", "structure", "chain", "resnum", "site_group", "x", "y", "z", "score", "tier", "density_peak", "protein_chain", "subunit", "molecule", "arm_core",
         "n_links", "links", "n_groups", "n_titr_groups", "class", "joins_titratable", "lone_groups", "second_group", "group_sizes", "residues_linked", "chain_with",
         "class_3.2", "class_3.8", "class_groups_4.0", "class_other_polar", "firm", "firm_titratable", "joins_titratable_DEHK", "class_extended",
         "n_polar", "dist_carbon", "polar_within_3.0", "n_waters_near")
SITE = ("site", "chain", "site_group", "n_placed", "placed_in", "n_lineages", "n_joins", "joins_in", "n_joins_titratable", "joins_titratable_in", "n_firm", "firm_in",
        "n_joins_3.2", "n_joins_extended", "n_arm_core", "n_arm_joins", "n_arm_joins_titratable", "n_arm_firm_titratable", "subunits", "joins_lineages",
        "peak_where_it_joins")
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
    G = {"P": {}, "cand": {}, "own": {}, "own_ab": {}, "supported": {}, "newout": {}, "E": {}}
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
                     "wt": cKDTree(wx), "grid": npz["xyz"].astype(np.float64), "polar_idx": np.flatnonzero(~water & np.isin(s["el"], ["N", "O"]))}
        rr = [r for r in rows if r["structure"] == p]
        G["cand"][p] = {"rows": rr, "xyz": np.array([[float(r[c]) for c in "xyz"] for r in rr])}
        oo = [r for r in lst if r["structure"] == p and r["evidence"] == "own model"]
        G["own"][p] = np.array([[float(r[c]) for c in "xyz"] for r in oo])
        G["own_ab"][p] = np.array([r["tier"] in "AB" for r in oo])
        sup = np.array([[float(r[c]) for c in "xyz"] for r in lst if r["structure"] == p and r["evidence"] in SUPPORTED])
        G["supported"][p] = sup[cKDTree(G["cand"][p]["xyz"]).query(sup)[0] > 1e-3]  # a candidate is never part of the network it is tested against
        new = np.array([[float(r[c]) for c in "xyz"] for r in lst if r["structure"] == p and r["evidence"] in NEWLIST])
        G["newout"][p] = new[cKDTree(G["cand"][p]["xyz"]).query(new)[0] > 1e-3]  # the list's new waters that are not candidate waters
    return G


def chain_of(P, q):
    return P["prot_chain"][P["prot"].query(np.atleast_2d(q))[1]]


def in_arm(P, q):
    return np.array([c in P["nd"] for c in chain_of(P, q)], bool)


def n_polar(P, q):
    return np.minimum(P["polar"].query_ball_point(np.atleast_2d(q), R_POLAR, return_length=True), NPOL_CAP)


def surroundings(P, q, own=None):
    """what a random row can be matched on (FEAT), on the deposited model. own: per point the deposited water that sits there and is not counted"""
    q = np.atleast_2d(q)
    nw = P["wt"].query_ball_point(q, R_POLAR, return_length=True)
    if own is not None:
        nw = nw - (np.linalg.norm(P["wx"][own] - q, axis=1) <= R_POLAR)
    return {"npol": n_polar(P, q), "carbon": (P["carbon"].query(q)[0] <= R_CARBON).astype(int), "close": (P["polar"].query(q)[0] <= R_CLOSE).astype(int),
            "nwat": np.minimum(nw, NWAT_CAP)}


def surr_counts(f, m=None):
    f = f if m is None else {k: v[m] for k, v in f.items()}
    return [len(f["npol"]), int(f["carbon"].sum()), int((f["npol"] == 0).sum()), int(f["close"].sum()), int((f["nwat"] == 0).sum())]


def titratable(P, resset):
    s, m = P["s"], np.zeros(len(P["xyz"]), bool)
    for res, names in resset.items():
        m |= (s["res"] == res) & np.isin(s["fullname"], names) & P["isatom"]
    idx = np.flatnonzero(m)
    key = [(s["lines"][i][21], s["lines"][i][22:27]) for i in idx]
    num = {k: n for n, k in enumerate(dict.fromkeys(key))}
    first = {num[k]: i for k, i in reversed(list(zip(key, idx)))}
    lab = [f"{s['lines'][first[n]][21].strip() or '_'}:{s['res'][first[n]]}{s['lines'][first[n]][22:27].strip()}" for n in range(len(num))]
    named = {(s["lines"][i][21], s["lines"][i][22:27]) for i in np.flatnonzero(np.isin(s["res"], list(resset)) & P["isatom"])}
    return {"xyz": P["xyz"][idx], "res": np.array([num[k] for k in key]), "atom": s["fullname"][idx], "label": lab, "idx": idx,
            "arm": np.array([s["lines"][first[n]][21] in P["nd"] for n in range(len(num))], bool), "no_side_chain": len(named - set(key))}


# ----------------------------------------------------------------------------- the network
def parts(n, I, J):
    return connected_components(coo_matrix((np.ones(len(I)), (I, J)), shape=(n, n)), directed=False)[1]


class Net:
    """titratable residues (nodes 0 .. nR-1) and deposited waters (nodes nR ..) of one structure, linked within r.
    bridge: atoms that connect every two nodes they lie within r of (the other polar atoms of the model, for one test)"""

    def __init__(self, T, wx, r, bridge=None):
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
        if bridge is not None and len(bridge):
            bt = cKDTree(bridge)
            for ta, wa in zip(bt.query_ball_tree(self.tt, r), bt.query_ball_tree(self.wt, r)):
                nodes = sorted({int(T["res"][y]) for y in ta} | {self.nR + int(w) for w in wa})
                for x in range(len(nodes)):
                    for y in range(x + 1, len(nodes)):
                        I.append(nodes[x]), J.append(nodes[y])
        self.I, self.J = np.array(I, int), np.array(J, int)
        self.lab = self.groups()
        self.has = self.holds(self.lab)
        self.size = np.bincount(self.lab)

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
        lone residue or a lone water, members of the second largest of these groups or 0). The links may come from
        another network of the same nodes."""
        if lab is None:
            lab, has, size = self.lab, self.has, self.size
        else:
            size = np.bincount(lab)
        g = {int(lab[n]) for n, _, _ in L}
        sz = sorted((int(size[x]) for x in g), reverse=True)
        return len(g), int(sum(has[x] for x in g)), int(all(v == 1 for v in sz)), sz[1] if len(sz) > 1 else 0

    def left_out(self, w, x=None, L=None):
        """deposited water w taken out of the network and tested as a point, at its own position or at x; L: its links,
        if they were found by another network of the same nodes"""
        if L is None:
            L = self.links(self.wx[w] if x is None else x, skip=[w])[0]
        if len(L) < 2:
            return len(L), 0, 0, 0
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
    """COUNT of a set of points; K: one klass() row per point"""
    K = np.asarray(K).reshape(-1, 4)
    K = K if m is None else K[m]
    j = K[:, 0] >= 2
    return [len(K), int((K[:, 0] == 0).sum()), int((K[:, 0] == 1).sum()), int(j.sum()), int((K[:, 1] >= 2).sum()), int((j & (K[:, 2] == 1)).sum()),
            int((j & (K[:, 3] == 1)).sum()), int((j & (K[:, 3] >= 3)).sum())]


def both(K, arm):
    return {REGIONS[0]: counts(K), REGIONS[1]: counts(K, arm)}


# ----------------------------------------------------------------------------- firmness tests
def variants(P, T, wx):
    """the networks of the four tests (TESTS)"""
    other = np.setdiff1d(P["polar_idx"], T["idx"])  # N and O atoms of the model that are neither water nor part of the network
    return [Net(T, wx, CUTS[0]), Net(T, wx, CUTS[2]), Net(T, wx, R_GROUPS), Net(T, wx, R_LINK, bridge=P["xyz"][other])]


def tested(V, pts, L, K, skip=None):
    """the points that join 2+ groups, under the four tests: per point and test (groups, groups with a titratable
    residue); zero for the other points. The first two tests find their own links at their cut-off; the last two keep
    the links L of the main network and change the groups. skip: the deposited water left out with the point."""
    out = np.zeros((len(pts), len(TESTS), 2), int)
    for i in np.flatnonzero(np.asarray(K).reshape(-1, 4)[:, 0] >= 2):
        for t, v in enumerate(V):
            if skip is None:
                k = v.klass(v.links(pts[i])[0] if t < 2 else L[i])
            else:
                k = v.left_out(int(skip[i]), pts[i]) if t < 2 else v.left_out(int(skip[i]), L=L[i])
            out[i, t] = k[:2]
    return out


def test_counts(K, Tst, m=None):
    """TCOUNT, for the points that join 2+ groups and for those that join titratable residues"""
    K = np.asarray(K).reshape(-1, 4)
    out = {}
    for c, name in ((0, "joins"), (1, "titratable")):
        j = (K[:, c] >= 2) if m is None else (K[:, c] >= 2) & m
        ok = Tst[:, :, c] >= 2
        out[name] = [int(j.sum()), int((j & ok[:, 0]).sum()), int((j & ok[:, 1]).sum()), int((j & ok[:, 0] & ok[:, 1]).sum()), int((j & ok[:, 2]).sum()),
                     int((j & ok[:, 3]).sum()), int((j & ok.all(1)).sum())]
    return out


def tboth(K, Tst, arm):
    return {REGIONS[0]: test_counts(K, Tst), REGIONS[1]: test_counts(K, Tst, arm)}


def sboth(f, arm):
    return {REGIONS[0]: surr_counts(f), REGIONS[1]: surr_counts(f, arm)}


def by_waters(K, nwat, m=None):
    """per number of deposited waters within 3.5 A (0, 1, 2 or more): points, joins 2+ groups, joins titratable residues"""
    K = np.asarray(K).reshape(-1, 4)
    m = np.ones(len(K), bool) if m is None else m
    return [[int((m & (nwat == k)).sum()), int((m & (nwat == k) & (K[:, 0] >= 2)).sum()), int((m & (nwat == k) & (K[:, 1] >= 2)).sum())] for k in range(NWAT_CAP + 1)]


def wboth(K, nwat, arm):
    return {REGIONS[0]: by_waters(K, nwat), REGIONS[1]: by_waters(K, nwat, arm)}


# ----------------------------------------------------------------------------- random cavity points
def eligible(P, extra=None):
    """grid points that could hold a candidate: 2.4 A from every model atom, more than 2.4 A from every deposited water
    (and 2.4 A from the placed waters added to the network, if any); with their region and surroundings"""
    g = P["grid"]
    g = g[(P["heavy"].query(g)[0] >= MIN_SEP - 1e-6) & (P["wt"].query(g)[0] > MIN_SEP)]
    if extra is not None and len(extra):
        g = g[cKDTree(extra).query(g)[0] >= MIN_SEP - 1e-6]
    return {"xyz": g, "arm": in_arm(P, g), **surroundings(P, g)}


def draw(E, quota, rng):
    """quota: stratum (indices of its eligible points) and the candidates of that stratum. One random point per
    candidate, 2.4 A apart, taken in a random order. Returns the eligible points taken (indices), per point the
    candidate whose place it takes, and how many places stayed empty."""
    n = sum(len(c) for _, c in quota)
    xyz, idx, slot, got = np.empty((n, 3)), np.empty(n, int), np.empty(n, int), 0
    for members, cand in quota:
        k = 0
        for i in rng.permutation(members):
            if k == len(cand):
                break
            if got == 0 or np.linalg.norm(xyz[:got] - E["xyz"][i], axis=1).min() >= MIN_SEP:
                xyz[got], idx[got], slot[got] = E["xyz"][i], i, cand[k]
                got, k = got + 1, k + 1
    return idx[:got], slot[:got], n - got


def quotas(E, arm, feat, keys):
    """one stratum per region and per value of the matched surroundings: its eligible points and its candidates (indices)"""
    base = [2] + [{"npol": NPOL_CAP + 1, "carbon": 2, "close": 2, "nwat": NWAT_CAP + 1}[k] for k in keys]
    code = lambda cols: np.ravel_multi_index([np.asarray(c, int) for c in cols], base)
    ek, ck = code([E["arm"]] + [E[k] for k in keys]), code([arm] + [feat[k] for k in keys])
    order = np.argsort(ek, kind="stable")
    lo, hi = np.searchsorted(ek[order], np.unique(ck)), np.searchsorted(ek[order], np.unique(ck), side="right")
    return [(order[a:b], np.flatnonzero(ck == s)) for s, a, b in sorted(zip(np.unique(ck).tolist(), lo.tolist(), hi.tolist()), reverse=True)]


def seed(*key):
    return np.random.default_rng(zlib.crc32(" ".join(str(k) for k in key).encode()))


# ----------------------------------------------------------------------------- one setting
def analyse(G, r, setname, draws, detail=False, fuller=False, names=RANDOM):
    """every structure under one cut-off and one residue set: class of each candidate, reference rows, random rows.
    fuller: the placed waters that another structure models are added to the network as waters.
    detail (the main setting): also the firmness tests, the surroundings of every row and the two extra controls."""
    out = {}
    for p in IDS:
        P, cq = G["P"][p], G["cand"][p]["xyz"]
        T = titratable(P, SETS[setname])
        extra = G["supported"][p] if fuller else None
        wx = np.vstack([P["wx"], extra]) if fuller else P["wx"]
        net = Net(T, wx, r)
        nW = len(P["wx"])
        R = {"net": net, "T": T}
        R["links"] = net.links(cq)
        R["K"] = np.array([net.klass(L) for L in R["links"]]).reshape(-1, 4)
        R["arm"], R["feat"] = in_arm(P, cq), surroundings(P, cq)
        dep = np.array([net.left_out(w) for w in range(nW)]).reshape(-1, 4)
        darm = in_arm(P, P["wx"])
        own = G["own"][p]
        ow = P["wt"].query(own)[1]
        gl = [net.links(x, skip=[w])[0] for w, x in zip(ow, own)]
        grid = np.array([net.left_out(w, L=L) for w, L in zip(ow, gl)]).reshape(-1, 4)
        garm = in_arm(P, own)
        new = G["newout"][p]
        newK = np.array([net.klass(L) for L in net.links(new)]).reshape(-1, 4)
        narm = in_arm(P, new)
        inner = P["internal"]
        R["rows"] = {CAND: both(R["K"], R["arm"]), DEP: both(dep, darm), DEPI: both(dep[inner], darm[inner]), GRID: both(grid, garm), NEW: both(newK, narm)}
        R["position"] = Counter((min(int(a), 2), min(int(b), 2)) for a, b in zip(dep[ow, 0], grid[:, 0]))
        R["position_tier"] = Counter((bool(t), min(int(a), 2) == min(int(b), 2)) for t, a, b in zip(G["own_ab"][p], dep[ow, 0], grid[:, 0]))
        R["position_titr"] = Counter((int(a >= 2), int(b >= 2)) for a, b in zip(dep[ow, 1], grid[:, 1]))
        if detail:
            V = variants(P, T, wx)
            R["ctests"] = tested(V, cq, R["links"], R["K"])
            dl = [net.links(P["wx"][w], skip=[w])[0] if dep[w, 0] >= 2 else [] for w in range(nW)]
            R["tests"] = {CAND: tboth(R["K"], R["ctests"], R["arm"]), DEP: tboth(dep, tested(V, P["wx"], dl, dep, skip=np.arange(nW)), darm),
                          GRID: tboth(grid, tested(V, own, gl, grid, skip=ow), garm)}
            df, gf, nf = surroundings(P, P["wx"], np.arange(nW)), surroundings(P, own, ow), surroundings(P, new)
            R["surr"] = {CAND: sboth(R["feat"], R["arm"]), DEPI: sboth({k: v[inner] for k, v in df.items()}, darm[inner]), GRID: sboth(gf, garm), NEW: sboth(nf, narm)}
            R["bywat"] = {CAND: wboth(R["K"], R["feat"]["nwat"], R["arm"]), GRID: wboth(grid, gf["nwat"], garm), NEW: wboth(newK, nf["nwat"], narm)}
        E = G["E"].get((p, fuller)) or G["E"].setdefault((p, fuller), eligible(P, extra))
        R["draws"], R["short"], R["merged"], R["slot"], R["sub"], R["rsurr"], R["rtests"] = {}, {}, {CAND: net.merged(cq, T["arm"])}, {}, {}, {}, {}
        for name in list(names) + (list(LADDER) if detail else []):
            keys = MATCH[name] if name in MATCH else LADDER[name]
            full = detail and name in RANDOM
            acc, mer, short, slots, sub, sur, tst = [], [], 0, np.full((draws, len(cq), 4), -1), [], [], []
            quota = quotas(E, R["arm"], R["feat"], keys)
            for j in range(draws):
                idx, slot, sh = draw(E, quota, seed(p, name, j))
                pts, parm = E["xyz"][idx], E["arm"][idx]
                L = net.links(pts)
                K = np.array([net.klass(x) for x in L]).reshape(-1, 4)
                acc.append(both(K, parm))
                slots[j, slot] = K
                short += sh
                if detail:
                    sur.append(sboth({k: E[k][idx] for k in FEAT}, parm))
                if full:
                    nd = np.array([P["nd"].get(c, "") for c in chain_of(P, pts)])
                    sub.append([counts(K, nd == n) for n in ND])
                    mer.append(net.merged(pts, T["arm"]))
                    if name == RNS:
                        tst.append(tboth(K, tested(V, pts, L, K), parm))
            R["draws"][name], R["short"][name], R["slot"][name] = acc, short, slots
            if detail:
                R["rsurr"][name] = sur
            if full:
                R["sub"][name], R["merged"][name] = np.array(sub), mer
            if tst:
                R["rtests"][name] = tst
        sizes = np.bincount(net.lab)
        R["stats"] = {"titratable residues": net.nR, "titratable residues of the membrane-arm core": int(T["arm"].sum()),
                      "titratable residues without side-chain atoms in the model": int(T["no_side_chain"]), "deposited waters": nW,
                      "placed waters added to the network": net.nW - nW,
                      "links": len(set(zip(np.minimum(net.I, net.J).tolist(), np.maximum(net.I, net.J).tolist()))), "groups": len(sizes), "groups of one": int((sizes == 1).sum()), "largest group": int(sizes.max()),
                      "groups with 2+ titratable residues": int((np.bincount(net.lab[:net.nR], minlength=len(sizes)) >= 2).sum()),
                      "eligible cavity points": len(E["xyz"]), "eligible cavity points of the membrane-arm core": int(E["arm"].sum())}
        out[p] = R
    return out


def mid95(x):
    """the middle 95% of the draws"""
    return [round(float(np.percentile(x, 2.5)), 1), round(float(np.percentile(x, 97.5)), 1)]


def pooled(A, name, region):
    """counts of one row over the five structures; for a random row the mean over the draws and the middle 95% of its two rates"""
    if name not in A[IDS[0]]["draws"]:
        return {"counts": [int(v) for v in np.sum([A[p]["rows"][name][region] for p in IDS], axis=0)]}
    D = np.array([[A[p]["draws"][name][j][region] for p in IDS] for j in range(len(A[IDS[0]]["draws"][name]))]).sum(axis=1)  # draws x counts
    pc = 100 * D[:, 3:5] / np.maximum(D[:, :1], 1)
    return {"counts": [round(float(v), 2) for v in D.mean(axis=0)], "mid95_joins": mid95(pc[:, 0]), "mid95_titratable": mid95(pc[:, 1]), "draws": len(D),
            "short": int(sum(A[p]["short"][name] for p in IDS))}


def one(A, p, name, region):
    if name not in A[p]["draws"]:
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


def build(G, A, other, dehk):
    """one row per candidate water; other: the class of every candidate at the other cut-offs and with the extended
    network; dehk: its number of joined groups with a titratable residue when only Asp, Glu, His and Lys are residues"""
    W = []
    for p in IDS:
        P, R = G["P"][p], A[p]
        net, T, cq, rr, f = R["net"], R["T"], G["cand"][p]["xyz"], G["cand"][p]["rows"], R["feat"]
        nres = np.bincount(net.lab[:net.nR], minlength=net.lab.max() + 1)
        nwat = np.bincount(net.lab[net.nR:], minlength=net.lab.max() + 1)
        ch = chain_of(P, cq)
        gsets = [{int(net.lab[n]) for n, _, _ in L} for L in R["links"]]
        near = cKDTree(cq).query_ball_point(cq, net.r)
        for i, (r, L) in enumerate(zip(rr, R["links"])):
            k, kt, lone, second = (int(v) for v in R["K"][i])
            t, base = R["ctests"][i], KLASS[min(k, 2)]
            c32, c38 = KLASS[min(int(other["3.2"][p][i]), 2)], KLASS[min(int(other["3.8"][p][i]), 2)]
            assert k < 2 or (KLASS[min(int(t[0, 0]), 2)], KLASS[min(int(t[1, 0]), 2)]) == (c32, c38), "the tests and the other cut-offs disagree"
            mates = sorted(rr[j]["site"] for j in near[i] if j != i and k < 2 and gsets[i] and gsets[j] and len(gsets[i] | gsets[j]) >= 2)
            W.append({"site": r["site"], "structure": p, "chain": r["chain"], "resnum": r["resnum"], "site_group": r["group"], "x": r["x"], "y": r["y"], "z": r["z"],
                      "score": r["score"], "tier": r["tier"], "density_peak": r["density_peak"], "protein_chain": ch[i], "subunit": P["nd"].get(ch[i], ""),
                      "molecule": P["mol"].get(ch[i], ""), "arm_core": int(R["arm"][i]), "n_links": len(L), "links": link_text(P, net, L),
                      "n_groups": k, "n_titr_groups": kt, "class": base, "joins_titratable": int(kt >= 2), "lone_groups": int(k >= 2 and lone == 1),
                      "second_group": second,
                      "group_sizes": " | ".join(f"{nres[g]} res, {nwat[g]} wat" for g in sorted(gsets[i], key=lambda g: (-nres[g] - nwat[g], g))),
                      "residues_linked": " ".join(T["label"][n] for n, _, _ in L if n < net.nR), "chain_with": " ".join(mates),
                      "class_3.2": c32, "class_3.8": c38, "class_groups_4.0": KLASS[min(int(t[2, 0]), 2)] if k >= 2 else base,
                      "class_other_polar": KLASS[min(int(t[3, 0]), 2)] if k >= 2 else base, "firm": int(k >= 2 and bool((t[:, 0] >= 2).all())),
                      "firm_titratable": int(kt >= 2 and bool((t[:, 1] >= 2).all())), "joins_titratable_DEHK": int(dehk[p][i] >= 2),
                      "class_extended": KLASS[min(int(other["extended"][p][i]), 2)], "n_polar": r["n_polar"], "dist_carbon": r["dist_carbon"],
                      "polar_within_3.0": int(f["close"][i]), "n_waters_near": int(f["nwat"][i])})
    return W


def site_rows(G, W):
    by = {}
    for w in W:
        by.setdefault(w["site"], []).append(w)
    S = []
    for s in G["sites"]:
        ww = by[s["site"]]
        j, jt, fm = [w for w in ww if w["class"] == KLASS[2]], [w for w in ww if w["joins_titratable"] == 1], [w for w in ww if w["firm"] == 1]
        S.append({"site": s["site"], "chain": s["chain"], "site_group": s["group"], "n_placed": s["n_placed"], "placed_in": s["placed_in"], "n_lineages": s["n_lineages"],
                  "n_joins": len(j), "joins_in": "+".join(w["structure"] for w in j), "n_joins_titratable": len(jt),
                  "joins_titratable_in": "+".join(w["structure"] for w in jt), "n_firm": len(fm), "firm_in": "+".join(w["structure"] for w in fm),
                  "n_joins_3.2": sum(w["class_3.2"] == KLASS[2] for w in ww),
                  "n_joins_extended": sum(w["class_extended"] == KLASS[2] for w in ww), "n_arm_core": sum(w["arm_core"] for w in ww),
                  "n_arm_joins": sum(w["arm_core"] for w in j), "n_arm_joins_titratable": sum(w["arm_core"] for w in jt),
                  "n_arm_firm_titratable": sum(w["arm_core"] for w in ww if w["firm_titratable"] == 1), "subunits": " ".join(sorted({w["subunit"] for w in ww if w["subunit"]})),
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


def mean_mid(X):
    """per column: mean and the middle 95% of the draws"""
    X = np.asarray(X, float)
    return [[round(float(X[:, k].mean()), 1)] + mid95(X[:, k]) for k in range(X.shape[1])]


def shuffled(W, by_links=False, draws=SHUFFLES):
    """sites whose water joins groups in 2+ structures, when the joining waters are dealt out at random within each structure
    and region (the number of joining waters per structure and region is kept); by_links: also within the same number
    of links (0, 1, 2, 3 or more), so that only waters that could join are dealt a join"""
    rng, out = seed("shuffle", by_links), []
    idx = {}
    for i, w in enumerate(W):
        idx.setdefault((w["structure"], w["arm_core"]) + ((min(w["n_links"], 3),) if by_links else ()), []).append(i)
    y, site = np.array([w["class"] == KLASS[2] for w in W]), np.array([int(w["site"][1:]) for w in W])
    for _ in range(draws):
        z = y.copy()
        for ii in idx.values():
            z[ii] = y[rng.permutation(ii)]
        out.append(int((np.bincount(site[z]) >= 2).sum()))
    return [round(float(np.mean(out)), 1)] + mid95(out)


def pct(a, b):
    return round(100 * a / b, 1) if b else 0.0


def chemistry(W, peak_chance, carbon):
    """carbon: per water of W, whether a carbon lies within R_CARBON of its position (the rule of every other table of the page;
    the 3-decimal distance of the candidate table can say otherwise for a water that lies at the limit)"""
    out, near_c = {}, {id(w): int(c) for w, c in zip(W, carbon)}
    for name, sel in ((KLASS[2], lambda w: w["class"] == KLASS[2]), ("does not join", lambda w: w["class"] != KLASS[2]),
                      ("firm join (all four tests)", lambda w: w["firm"] == 1), ("joins titratable residues", lambda w: w["joins_titratable"] == 1),
                      ("all candidate waters", lambda w: True)):
        ww = [w for w in W if sel(w)]
        out[name] = {"n": len(ww), "carbon within 3 A": sum(near_c[id(w)] for w in ww), "no polar atom within 3.5 A": sum(int(w["n_polar"]) == 0 for w in ww),
                     "on a density peak": sum(int(w["density_peak"]) for w in ww), "own score 0.5 or more": sum(float(w["score"]) >= 0.5 for w in ww),
                     "tier A or B": sum(w["tier"] in "AB" for w in ww),
                     "density peak by chance": round(sum(peak_chance[w["tier"]] for w in ww) / 100, 1)}
    return out


def residue_types(W):
    """residue types among the residues that the joining candidate waters link, and how many joins of titratable
    residues remain when Arg and Tyr are not counted as titratable"""
    out = {}
    for reg, ww in ((REGIONS[0], W), (REGIONS[1], [w for w in W if w["arm_core"]])):
        jj = [w for w in ww if w["class"] == KLASS[2]]
        c = Counter(x.split(":")[1][:3] for w in jj for x in w["residues_linked"].split())
        out[reg] = {"residues": {k.capitalize(): c.get(k, 0) for k in TITR}, "joins titratable residues": sum(w["joins_titratable"] for w in ww),
                    "also without Arg and Tyr": sum(w["joins_titratable"] == 1 and w["joins_titratable_DEHK"] == 1 for w in ww),
                    "firm": sum(w["firm"] for w in ww), "firm, joins titratable residues": sum(w["firm_titratable"] for w in ww),
                    "firm, joins titratable residues, also without Arg and Tyr": sum(w["firm_titratable"] == 1 and w["joins_titratable_DEHK"] == 1 for w in ww)}
    return out


def summary(G, A, W, S, sens, peak_chance):
    J = {"settings": {"cut-off": R_LINK, "residues": MAIN_SET, "atoms": {k: list(v) for k, v in TITR.items()}, "draws": DRAWS, "draws_sensitivity": DRAWS_SENS,
                      "spacing": MIN_SEP, "membrane-arm core": {p: {v: k for k, v in sorted(G["P"][p]["nd"].items(), key=lambda t: t[1])} for p in IDS},
                      "not paired by the sequence match": G["nd_none"], "tests": list(TESTS), "matched": {k: list(v) for k, v in {**MATCH, **LADDER}.items()}},
         "network": {p: A[p]["stats"] for p in IDS}, "rates": rates(A), "sensitivity": sens}
    J["ladder"] = {name: {reg: pooled(A, name, reg) for reg in REGIONS} for name in LADDER}
    pos = sum((A[p]["position"] for p in IDS), Counter())
    post = sum((A[p]["position_titr"] for p in IDS), Counter())
    J["position"] = {"matrix": [[pos[(a, b)] for b in range(3)] for a in range(3)], "titratable": [[post[(a, b)] for b in range(2)] for a in range(2)],
                     "same class by own tier": position_tier(sum((A[p]["position_tier"] for p in IDS), Counter()))}
    J["merged"] = {p: {CAND: A[p]["merged"][CAND], **{n: [round(float(v), 2) for v in np.mean(A[p]["merged"][n], axis=0)] for n in RANDOM}} for p in IDS}
    tot = {n: np.sum([A[p]["merged"][n] for p in IDS], axis=0) for n in RANDOM}  # draws x 3
    J["merged"]["all five"] = {CAND: [int(v) for v in np.sum([A[p]["merged"][CAND] for p in IDS], axis=0)],
                               **{n: [round(float(v), 2) for v in tot[n].mean(axis=0)] for n in RANDOM},
                               "mid95": {n: [mid95(tot[n][:, k]) for k in range(3)] for n in RANDOM}}
    t = {}
    site, lin, joins, titr, arm = water_arrays(G, W)
    slot = {name: np.concatenate([A[p]["slot"][name] for p in IDS], axis=1) for name in RANDOM}  # draws x candidate waters x 4

    def drawn(m):
        """the random points drawn in the place of the candidates m: mean counts and the middle 95% of the rate that join"""
        out = {"candidate waters": counts_of([w for w, x in zip(W, m) if x]), "mid95": {}}
        for name in RANDOM:
            D = np.array([counts(K[m & (K[:, 0] >= 0)]) for K in slot[name]])
            out[name], out["mid95"][name] = [round(float(v), 2) for v in D.mean(axis=0)], mid95(100 * D[:, 3] / np.maximum(D[:, 0], 1))
        return out

    chain, tier = np.array([w["chain"] for w in W]), np.array([w["tier"] in "AB" for w in W])
    t["by_chain"] = {c: drawn(chain == c) for c in COLOR}
    t["by_tier"] = {name: drawn(m) for name, m in (("own tier A or B", tier), ("own tier C or D", ~tier))}
    t["by_subunit"] = {}
    for k, n in enumerate(ND):
        e = {"candidate waters": counts_of([w for w in W if w["subunit"] == n]), "mid95": {}}
        for name in RANDOM:
            D = np.sum([A[p]["sub"][name][:, k] for p in IDS], axis=0)  # draws x counts
            e[name], e["mid95"][name] = [round(float(v), 2) for v in D.mean(axis=0)], mid95(100 * D[:, 3] / np.maximum(D[:, 0], 1))
        t["by_subunit"][n] = e
    t["by_structure_arm"] = {p: counts_of([w for w in W if w["structure"] == p and w["arm_core"]]) for p in IDS}
    t["holds_at_3.2"] = {reg: [sum(w["class"] == KLASS[2] for w in ww), sum(w["class"] == KLASS[2] and w["class_3.2"] == KLASS[2] for w in ww)]
                         for reg, ww in ((REGIONS[0], W), (REGIONS[1], [w for w in W if w["arm_core"]]))}
    t["chain_with"] = {reg: sum(bool(w["chain_with"]) for w in ww) for reg, ww in ((REGIONS[0], W), (REGIONS[1], [w for w in W if w["arm_core"]]))}
    t["sites"] = {"sites": len(S), "candidate waters": site_stats(site, lin, joins, titr, arm),
                  **{name: mean_mid([site_stats(site, lin, K[:, 0] >= 2, K[:, 1] >= 2, arm) for K in slot[name]]) for name in RANDOM},
                  "shuffled in two or more structures": shuffled(W), "shuffled within the same number of links": shuffled(W, by_links=True), "shuffles": SHUFFLES}
    full = [w["class_extended"] == KLASS[2] for w in W]
    t["extended"] = {reg: {"joins": int(joins[m].sum()), "still joins": int((joins & full)[m].sum()), "joins only with the extended network": int((~joins & full)[m].sum())}
                   for reg, m in ((REGIONS[0], np.ones(len(W), bool)), (REGIONS[1], arm))}
    t["extended"]["placed waters added"] = {p: int(len(G["supported"][p])) for p in IDS}
    t["chemistry"] = chemistry(W, peak_chance, [int(v) for p in IDS for v in A[p]["feat"]["carbon"]])
    t["reference"] = reference(G)
    t["surroundings"] = {}
    for name in (CAND,) + RANDOM + tuple(LADDER) + (GRID, NEW, DEPI):
        if name in A[IDS[0]]["rsurr"]:
            t["surroundings"][name] = {reg: [round(float(v), 2) for v in np.mean([np.sum([A[p]["rsurr"][name][j][reg] for p in IDS], axis=0) for j in range(DRAWS)], axis=0)]
                                       for reg in REGIONS}
        else:
            t["surroundings"][name] = {reg: [int(v) for v in np.sum([A[p]["surr"][name][reg] for p in IDS], axis=0)] for reg in REGIONS}
    t["tests"] = {name: {reg: {k: [int(v) for v in np.sum([A[p]["tests"][name][reg][k] for p in IDS], axis=0)] for k in ("joins", "titratable")} for reg in REGIONS}
                  for name in (CAND, GRID, DEP)}
    t["tests"][RNS] = {}
    for reg in REGIONS:
        e = {}
        for k in ("joins", "titratable"):
            D = np.array([np.sum([A[p]["rtests"][RNS][j][reg][k] for p in IDS], axis=0) for j in range(DRAWS)])  # draws x TCOUNT
            e[k], e[f"mid95 firm, {k}"] = [round(float(v), 2) for v in D.mean(axis=0)], [int(np.percentile(D[:, -1], 2.5)), int(np.percentile(D[:, -1], 97.5))]
        t["tests"][RNS][reg] = e
    t["by_nearby_waters"] = {name: {reg: [[int(v) for v in row] for row in np.sum([A[p]["bywat"][name][reg] for p in IDS], axis=0)] for reg in REGIONS}
                             for name in (CAND, GRID, NEW)}
    t["residue_types"] = residue_types(W)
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
    """COUNT from rows of the water table"""
    j = [w for w in ww if w["class"] == KLASS[2]]
    return [len(ww), sum(w["class"] == KLASS[0] for w in ww), sum(w["class"] == KLASS[1] for w in ww), len(j),
            sum(w["joins_titratable"] == 1 for w in ww), sum(w["lone_groups"] == 1 for w in ww), sum(w["second_group"] == 1 for w in j),
            sum(w["second_group"] >= 3 for w in j)]


def sensitivity(G, main):
    """the pooled rates under the other cut-offs (same residues) and the other residue sets (same cut-off)"""
    out, other, dehk = [], {}, None
    for r, name, fuller in [(c, MAIN_SET, False) for c in CUTS] + [(R_LINK, n, False) for n in SETS if n != MAIN_SET] + [(R_LINK, MAIN_SET, True)]:
        A = main if (r, name, fuller) == (R_LINK, MAIN_SET, False) else analyse(G, r, name, DRAWS_SENS, fuller=fuller, names=(RND, RNS))
        if name == MAIN_SET and (r != R_LINK or fuller):
            other["extended" if fuller else str(r)] = {p: A[p]["K"][:, 0].copy() for p in IDS}
        if name == DEHK:
            dehk = {p: A[p]["K"][:, 1].copy() for p in IDS}
        out.append({"cut-off": r, "residues": name, "network": EXTENDED if fuller else "deposited waters", "draws": DRAWS if A is main else DRAWS_SENS,
                    "rows": {row: {reg: pooled(A, row, reg)["counts"] for reg in REGIONS} for row in (CAND, RND, RNS, DEP)}})
    return out, other, dehk


# ----------------------------------------------------------------------------- report
def f1(c, k):
    return f"{100 * c[k] / c[0]:.1f}" if c[0] else "-"


def mid(e, key="mid95_joins"):
    return f" ({e[key][0]}-{e[key][1]})" if key in e else ""


def rate_row(name, e):
    c = e["counts"]
    return f"| {name} | {c[0]:,.0f} | {f1(c, 1)} | {f1(c, 2)} | {f1(c, 3)}{mid(e)} | {f1(c, 4)}{mid(e, 'mid95_titratable')} | {f1(c, 5)} |"


def where(x, lo, hi):
    return "inside" if lo <= x <= hi else ("above" if x > hi else "below")


def headline(side, old=False):
    """the short answer's second point, by where the candidates' rate lies in the range of the same-surroundings points -> (first sentence, conclusion).
    old: the page of the older list (no --list-note), whose rate was inside the range; kept word for word."""
    if old:
        return ("That is the rate of any cavity point with the same surroundings.",
                "So the candidate sites hold no more linking positions than their surroundings predict, and a join is not evidence that the water is there.")
    first = {"inside": "That is the rate of cavity points with the same surroundings.", "below": "That is below the rate of cavity points with the same surroundings.",
             "above": "That is above the rate of cavity points with the same surroundings."}[side]
    return first, {"above": "So the candidate sites hold more linking positions than their surroundings predict; that alone is not evidence that a water is there.",
                   "below": "So the candidate sites hold fewer linking positions than their surroundings predict, and a join is not evidence that the water is there.",
                   "inside": "So the candidate sites hold no more linking positions than their surroundings predict, and a join is not evidence that the water is there."}[side]


def weighted(ref, cand, k):
    """the rate of the reference row (column k: 1 joins, 2 joins titratable) at the candidates' mix of nearby waters, %"""
    n = sum(r[0] for r in cand)
    return 100 * sum(c[0] * (r[k] / r[0] if r[0] else 0) for c, r in zip(cand, ref)) / n if n else 0.0


def true_share(m, rate):
    """if candidates err at the grid point like real waters: the share of the observed joins that are joins at the true
    position. m: position matrix (deposited class x grid class), rate: observed share of joins"""
    sens = m[2][2] / sum(m[2])
    fpr = (m[0][2] + m[1][2]) / (sum(m[0]) + sum(m[1]))
    prev = min(max((rate - fpr) / (sens - fpr), 0.0), 1.0)
    return 100 * sens * prev / rate if rate else 0.0


def fails(w):
    out = [n for n, k in (("3.2 A", "class_3.2"), ("3.8 A", "class_3.8"), ("groups at 4.0 A", "class_groups_4.0"), ("other polar atoms", "class_other_polar")) if w[k] != KLASS[2]]
    return ", ".join(out) or ("fewer than two groups with a residue under a test" if w["joins_titratable"] == 1 and w["firm_titratable"] == 0 else "-")


def render_md(W, S, J):
    st, t = J["settings"], J["tables"]
    P, B = J["rates"]["pooled"], J["rates"]["by_structure"]
    cand, rnd, rns, grd, new = (P[k] for k in (CAND, RND, RNS, GRID, NEW))
    sv = dict(zip(SITE_STATS, t["sites"]["candidate waters"]))
    ca, cm = cand["all"]["counts"], cand[ARM]["counts"]
    su, ch, f, ts, rt, bw = t["surroundings"], t["chemistry"], t["extended"], t["tests"], t["residue_types"], t["by_nearby_waters"]
    m = J["position"]["matrix"]
    L = ["# Water wires: which candidate waters would link parts of the hydrogen-bond network", "",
         f"Made by `scripts/wires.py run` from `{NAMES['candidates']}` (the {ca[0]:,} waters that the five Complex I structures place in the "
         f"{t['sites']['sites']} candidate sites) and the five deposited models. All counts are recomputed by `scripts/wires.py check`.", "",
         *([NAMES["note"], ""] if NAMES["note"] else []),
         "## What is measured", "",
         f"- **Network of a structure:** its titratable side chains ({st['residues']}; side-chain N and O atoms) and its deposited waters. "
         f"Two of them are linked when two such atoms lie within {st['cut-off']} A. The models have no hydrogens: a link is a distance, not a proven hydrogen bond.",
         "- **Group:** a connected part of that network. A lone residue or a lone water is a group of one.",
         "- **A candidate water is tested alone** against the network of its own structure: *apart* (no link), *one group*, or *joins 2+ groups* "
         "(it would link groups that the deposited model leaves apart). *Joins titratable residues*: at least two of the joined groups hold a titratable residue.",
         "- **Membrane-arm core:** the nearest protein atom (ATOM record) belongs to ND1-ND6 or ND4L (chain letters from the PDB headers).",
         "- **Reference rows.** *Deposited waters, each left out*: taken out of the network and tested at its own position; *deposited internal waters* are those "
         "inside a cavity (the positives of the training data). *Real waters at the list's grid points*: placed waters that sit on a deposited water (list evidence "
         "\"own model\"), tested at the list's grid point with that water taken out. *New placed waters outside the candidate sites*: the list's other new waters, "
         + ("placed by one structure only." if not NAMES["note"] else "placed by one structure only or in a site that holds a deposited water."),
         f"- **Random rows.** *Random cavity points*: grid points under the candidates' rules ({st['spacing']} A from every model atom and every deposited water, "
         f"{st['spacing']} A apart), one per candidate in the same structure and region, {st['draws']} draws. *Same number of polar atoms*: also the candidate's number "
         f"of N and O atoms within {R_POLAR} A. *Same surroundings*: also the same carbon contact (a carbon within {R_CARBON} A or not), a polar atom within {R_CLOSE} A "
         f"or not, and the same number of deposited waters within {R_POLAR} A (0, 1, 2 or more). Only the last row is made of places that look like the candidates' "
         "places (Table 2). Brackets after a random value: the middle 95% of the draws.",
         f"- **Firm join:** the water still joins 2+ groups under four tests: links at {CUTS[0]} A; links at {CUTS[2]} A; the groups of the network linked at "
         f"{R_GROUPS} A (the water's own links stay at {st['cut-off']} A); other polar atoms of the model (backbone, other side chains, ligands) counted as connectors "
         "between the nodes they lie within 3.5 A of.",
         "- A call says that a water at this grid point could link the groups. It does not show that the water is there or that protons move along it.",
         f"- The cut-off ({st['cut-off']} A) and the residue set were fixed before the first run. " + (
             "The same-surroundings row, the firmness tests and Tables 2, 6 and 7 were added after an independent review of the first version." if not NAMES["note"] else
             "The rows, tests and tables are the script's as it stands; none was added or changed for this list."), "",
         "## Short answer", ""]
    ra, rm = rns["all"], rns[ARM]
    side = where(float(f1(ca, 3)), *ra["mid95_joins"])
    hl = headline(side, old=not NAMES["note"])
    fa, fm = ts[CAND]["all"], ts[CAND][ARM]
    sa = su[CAND]["all"]
    sr, sg = su[RND]["all"], su[GRID]["all"]
    wj = weighted(bw[GRID]["all"], bw[CAND]["all"], 1)
    site = t["sites"]
    L += [f"- **{ca[3]} of {ca[0]:,} candidate waters ({f1(ca, 3)}%) would join two or more groups; {cm[3]} of {cm[0]} ({f1(cm, 3)}%) in the membrane-arm core.** "
          f"{ca[4]} join titratable residues ({cm[4]} in the core).",
          f"- **{hl[0]}** Random cavity points with the same carbon contact, polar atoms and nearby waters "
          f"join at {f1(ra['counts'], 3)}% ({ra['mid95_joins'][0]}-{ra['mid95_joins'][1]}); in the membrane-arm core {f1(rm['counts'], 3)}% "
          f"({rm['mid95_joins'][0]}-{rm['mid95_joins'][1]}). The candidates' {f1(ca, 3)}% is {where(float(f1(ca, 3)), *ra['mid95_joins'])} that range, "
          f"and their {f1(cm, 3)}% in the core is {where(float(f1(cm, 3)), *rm['mid95_joins'])} the core's range. {hl[1]} "
          "The list says what each candidate would link if it is a water.",
          f"- Unmatched random cavity points join at {f1(rnd['all']['counts'], 3)}% ({rnd['all']['mid95_joins'][0]}-{rnd['all']['mid95_joins'][1]}), but they are not places "
          f"a water would sit: {pct(sr[1], sr[0])}% have a carbon within {R_CARBON} A, against {pct(sa[1], sa[0])}% of the candidates (Table 2). "
          + ("The first version of this analysis compared with them and read the difference as a signal." if not NAMES["note"] else
             "They are not the comparison used here."),
          f"- Real waters at the list's grid points join at {f1(grd['all']['counts'], 3)}%. " + ("Most of the gap is the number of modelled waters around them: " if not NAMES["note"] else
             f"Of the gap to the candidates ({float(f1(grd['all']['counts'], 3)) - float(f1(ca, 3)):.1f} points), {float(f1(grd['all']['counts'], 3)) - round(wj, 1):.1f} points go "
             "with the number of modelled waters around them: ") +
          f"{100 - pct(sg[4], sg[0]):.1f}% have a deposited water within {R_POLAR} A, against {100 - pct(sa[4], sa[0]):.1f}% of the candidates. At the candidates' mix of nearby waters "
          f"the real waters would join at {wj:.1f}% (Table 6). New placed waters outside the candidate sites join at {f1(new['all']['counts'], 3)}%: "
          + ("agreement between structures does not raise the rate." if not NAMES["note"] else
             f"the candidates' {f1(ca, 3)}% is {'higher' if float(f1(ca, 3)) > float(f1(new['all']['counts'], 3)) else 'not higher'}, so being placed by two or more structures "
             f"{'goes with a higher rate' if float(f1(ca, 3)) > float(f1(new['all']['counts'], 3)) else 'does not raise the rate'}."),
          f"- **Firm joins: {fa['joins'][6]} of the {fa['joins'][0]}** ({fm['joins'][6]} of {fm['joins'][0]} in the membrane-arm core); {fa['titratable'][6]} of them join "
          f"titratable residues ({fm['titratable'][6]} in the core, {rt[ARM]['firm, joins titratable residues, also without Arg and Tyr']} of these also when Arg and Tyr are "
          f"not counted). Same-surroundings points: {ts[RNS]['all']['joins'][6]:.1f} firm joins ({ts[RNS]['all']['mid95 firm, joins'][0]}-{ts[RNS]['all']['mid95 firm, joins'][1]}) "
          "(Table 7). The membrane-arm list at the end puts the firm ones first.",
          f"- By site: a water joins 2+ groups in two or more structures for {sv[SITE_STATS[1]]} of {site['sites']} sites, against {site[RNS][1][0]} "
          f"({site[RNS][1][1]:.0f}-{site[RNS][1][2]:.0f}) for same-surroundings points and {site['shuffled within the same number of links'][0]} "
          f"({site['shuffled within the same number of links'][1]:.0f}-{site['shuffled within the same number of links'][2]:.0f}) when the joins are dealt out among candidates "
          f"with the same number of links. In at least one structure: {sv[SITE_STATS[0]]} sites, against {site[RNS][0][0]} "
          f"({site[RNS][0][1]:.0f}-{site[RNS][0][2]:.0f}) (Table 11).",
          f"- Extended network (the {sum(f['placed waters added'].values()):,} placed waters that another structure models, added as waters): "
          f"{f['all']['still joins']} of the {f['all']['joins']} still join and {f['all']['joins only with the extended network']} more do "
          f"(membrane-arm core: {f[ARM]['still joins']} of {f[ARM]['joins']}, {f[ARM]['joins only with the extended network']} more).",
          f"- Density: {pct(ch[KLASS[2]]['on a density peak'], ch[KLASS[2]]['n'])}% of the joining candidate waters sit on a peak of their own map, "
          f"{pct(ch['does not join']['on a density peak'], ch['does not join']['n'])}% of those that do not join (Table 12).", ""]
    L += ["## Table 1. Classes, all five structures", "",
          "| | n | apart % | one group % | joins 2+ groups % | joins titratable residues % | joins 2+ groups, each a lone residue or water % |", "|---|---|---|---|---|---|---|"]
    for reg in REGIONS:
        L.append(f"| **{'whole complex' if reg == 'all' else reg}** | | | | | | |")
        L += [rate_row(name, P[name][reg]) for name in ROWS]
    L += ["", f"Random rows: mean of {st['draws']} draws. Places that a draw could not fill under the spacing rule: "
          + ", ".join(f"{P[n]['all']['short']} ({n})" for n in RANDOM) + ".", "",
          "## Table 2. Which random points look like the candidates' places", "",
          "| | matched on | carbon within 3 A % | no polar atom within 3.5 A % | a polar atom within 3.0 A % | no deposited water within 3.5 A % | joins 2+ groups % | "
          "joins titratable residues % | membrane-arm core: joins 2+ groups % |", "|---|---|---|---|---|---|---|---|---|"]
    words = {"npol": "number of polar atoms", "carbon": "carbon contact", "close": "a polar atom within 3.0 A", "nwat": "deposited waters within 3.5 A"}
    lad = {**{n: P[n] for n in RANDOM}, **J["ladder"]}
    for name in (CAND, RND, list(LADDER)[0], RNP, list(LADDER)[1], RNS, GRID, NEW, DEPI):
        s_, e = su[name]["all"], (lad[name] if name in lad else P[name])
        how = "; ".join(words[k] for k in st["matched"][name]) or "nothing more" if name in st["matched"] else ""
        L.append(f"| {name} | {how} | {pct(s_[1], s_[0])} | {pct(s_[2], s_[0])} | {pct(s_[3], s_[0])} | {pct(s_[4], s_[0])} | {f1(e['all']['counts'], 3)}{mid(e['all'])} | "
                 f"{f1(e['all']['counts'], 4)}{mid(e['all'], 'mid95_titratable')} | {f1(e[ARM]['counts'], 3)}{mid(e[ARM])} |")
    L += ["", "Every random row has the candidates' number of points per structure and region. Surroundings are measured on the deposited model; for a real water at a "
          "grid point and for a deposited water its own water is not counted. The random points were not scored by the network, so they match the candidates in these "
          "four properties only.", "",
          "## Table 3. Joins 2+ groups, by structure (n and %)", ""]
    for reg in REGIONS:
        L += [f"**{'Whole complex' if reg == 'all' else 'Membrane-arm core'}**", "",
              "| Structure | Candidate waters n | % | Random cavity points % | Same number of polar atoms % | Same surroundings % | Real waters at the list's grid points n | % | "
              "New placed waters outside the candidate sites n | % | Deposited waters, each left out n | % |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for p in IDS:
            b = {k: B[p][k][reg]["counts"] for k in ROWS}
            L.append(f"| {p} | {b[CAND][0]} | {f1(b[CAND], 3)} | {f1(b[RND], 3)} | {f1(b[RNP], 3)} | {f1(b[RNS], 3)} | {b[GRID][0]:,} | {f1(b[GRID], 3)} | {b[NEW][0]:,} | "
                     f"{f1(b[NEW], 3)} | {b[DEP][0]:,} | {f1(b[DEP], 3)} |")
        L.append("")
    L += ["## Table 4. The networks", "",
          "| Structure | Titratable residues | of the membrane-arm core | without side-chain atoms in the model | Deposited waters | Links | Groups | Groups of one | Largest group | "
          "Groups with 2+ titratable residues | Eligible cavity points | of the membrane-arm core |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    keys = ("titratable residues", "titratable residues of the membrane-arm core", "titratable residues without side-chain atoms in the model", "deposited waters", "links",
            "groups", "groups of one", "largest group", "groups with 2+ titratable residues", "eligible cavity points", "eligible cavity points of the membrane-arm core")
    L += [f"| {p} | " + " | ".join(f"{J['network'][p][k]:,}" for k in keys) + " |" for p in IDS]
    n = sum(map(sum, m))
    same = sum(m[k][k] for k in range(3))
    rec, prec = pct(m[2][2], sum(m[2])), pct(m[2][2], sum(r[2] for r in m))
    mt, pt = J["position"]["titratable"], J["position"]["same class by own tier"]
    fj, fn = m[0][2] + m[1][2], sum(m[0]) + sum(m[1])
    L += ["", "Residues without side-chain atoms in the model are not part of the network.", "",
          "## Table 5. What the grid position does to a real water", "",
          f"The {n:,} placed waters that sit on a deposited water (within 1 A), tested at the grid point and at the deposited position, each time with that water "
          "taken out of the network.", "",
          "| Class at the deposited position | n | apart at the grid point | one group | joins 2+ groups |", "|---|---|---|---|---|"]
    L += [f"| {KLASS[k]} | {sum(m[k]):,} | {m[k][0]:,} | {m[k][1]:,} | {m[k][2]:,} |" for k in range(3)]
    L += ["", f"Same class for {pct(same, n)}%. Of the waters that join 2+ groups at their deposited position, {rec}% also do at the grid point; "
          f"of the waters that do not, {pct(fj, fn)}% ({fj} of {fn:,}) join at the grid point. Of those that join at the grid point, {prec}% do at the deposited position, "
          f"but that holds at these waters' rate of joins ({pct(sum(m[2]), n)}%). If the candidates err in the same way, about "
          f"{true_share(m, ca[3] / ca[0]):.0f}% of their joins would be joins at the true position ({true_share(m, cm[3] / cm[0]):.0f}% in the membrane-arm core). "
          f"Joins titratable residues: {pct(mt[1][1], sum(mt[1]))}% kept, {pct(mt[1][1], mt[0][1] + mt[1][1])}% of the grid calls true. "
          f"Same class by the placed water's own tier: A or B {pct(pt['A or B'][1], pt['A or B'][0])}% of {pt['A or B'][0]:,}, "
          f"C or D {pct(pt['C or D'][1], pt['C or D'][0])}% of {pt['C or D'][0]:,}; {pct(ch['all candidate waters']['tier A or B'], ch['all candidate waters']['n'])}% of the "
          "candidate waters are tier A or B. For the candidates no deposited position exists, so their error is not known.", "",
          f"## Table 6. Joins by the number of deposited waters within {R_POLAR} A", "",
          "| | region | none: n | joins 2+ groups % | one: n | joins 2+ groups % | two or more: n | joins 2+ groups % | all, at the candidates' mix of nearby waters % | "
          "joins titratable residues, same mix % |", "|---|---|---|---|---|---|---|---|---|---|"]
    for reg in REGIONS:
        for name in (CAND, GRID, NEW):
            r = bw[name][reg]
            L.append(f"| {name} | {'whole complex' if reg == 'all' else reg} | " + " | ".join(f"{x[0]:,} | {pct(x[1], x[0])}" for x in r)
                     + f" | {weighted(r, bw[CAND][reg], 1):.1f} | {weighted(r, bw[CAND][reg], 2):.1f} |")
    L += ["", f"Last two columns: the row's rates in the three classes, weighted by how many candidates are in each class. The gap between the candidates "
          f"({f1(ca, 3)}%) and the real waters at the list's grid points shrinks from {float(f1(grd['all']['counts'], 3)) - float(f1(ca, 3)):.1f} points to "
          f"{wj - float(f1(ca, 3)):.1f} at the candidates' mix. With no deposited water nearby a candidate joins at {pct(bw[CAND]['all'][0][1], bw[CAND]['all'][0][0])}%, "
          f"a real water at {pct(bw[GRID]['all'][0][1], bw[GRID]['all'][0][0])}%. For a real water its own deposited water is not counted.", "",
          "## Table 7. How firm are the joins", "",
          "Of the points that join 2+ groups at 3.5 A, how many still do under each test (count, and % of the joins). Second block: the same for joins of titratable residues.", "",
          "| | region | " + " | ".join(TCOUNT) + " | firm, % of all points |", "|---|---|" + "---|" * (len(TCOUNT) + 1)]
    for key, label in (("joins", "joins 2+ groups"), ("titratable", "joins titratable residues")):
        L.append(f"| **{label}** | |" + " |" * (len(TCOUNT) + 1))
        for reg in REGIONS:
            for name in (CAND, RNS, GRID, DEP):
                v, tot = ts[name][reg][key], P[name][reg]["counts"][0]
                fmt = (lambda x: f"{x:.1f}") if name == RNS else (lambda x: f"{x:,}")
                extra = f" ({ts[name][reg][f'mid95 firm, {key}'][0]}-{ts[name][reg][f'mid95 firm, {key}'][1]})" if name == RNS else ""
                L.append(f"| {name} | {'whole complex' if reg == 'all' else reg} | {fmt(v[0])} | " + " | ".join(f"{fmt(x)} ({pct(x, v[0])}%)" for x in v[1:-1])
                         + f" | {fmt(v[-1])}{extra} ({pct(v[-1], v[0])}%) | {pct(v[-1], tot)} |")
    r_all, r_arm = rt["all"], rt[ARM]
    L += ["", "At 3.2 A a link is lost; at 3.8 A and with groups linked at 4.0 A the groups are already one; with other polar atoms as connectors the groups already "
          "share a backbone or side-chain N or O atom. Random row: mean of the draws.", "",
          f"Residues linked by the joining candidate waters: " + ", ".join(f"{k} {v}" for k, v in r_all["residues"].items()) + " (membrane-arm core: "
          + ", ".join(f"{k} {v}" for k, v in r_arm["residues"].items()) + f"). When Arg and Tyr are not counted as titratable, {r_all['also without Arg and Tyr']} of the "
          f"{r_all['joins titratable residues']} joins of titratable residues remain ({r_arm['also without Arg and Tyr']} of {r_arm['joins titratable residues']} in the "
          f"membrane-arm core); column `joins_titratable_DEHK`. In {ca[6]} of the {ca[3]} joins the second largest joined group is a lone residue or water "
          f"({cm[6]} of {cm[3]} in the core); {ca[7]} join two groups of three or more members ({cm[7]} in the core). For the same-surroundings points "
          f"these two counts are {P[RNS]['all']['counts'][6]:.1f} and {P[RNS]['all']['counts'][7]:.1f} of {P[RNS]['all']['counts'][3]:.1f} joins.", "",
          "## Table 8. All candidates of a structure added together: how many groups fewer", "",
          "| Structure | " + " | ".join(f"{k}: candidate waters | random cavity points | same number of polar atoms | same surroundings" for k in MERGED) + " |",
          "|---|" + "---|" * (4 * len(MERGED))]
    for p in IDS + ["all five"]:
        e = J["merged"][p]
        L.append(f"| {p} | " + " | ".join(f"{e[CAND][k]} | " + " | ".join(f"{e[n][k]:.1f}" + (f" ({e['mid95'][n][k][0]:.0f}-{e['mid95'][n][k][1]:.0f})" if "mid95" in e else "")
                                                                             for n in RANDOM) for k in range(3)) + " |")
    L += ["", f"Random points: mean of {st['draws']} draws. Chains of candidates count here: two candidates within the cut-off of each other "
          f"can link two groups together. {t['chain_with']['all']} candidate waters ({t['chain_with'][ARM]} in the membrane-arm core) join nothing alone but would "
          "with a candidate next to them (column `chain_with`).", "",
          "## Table 9. Other cut-offs, residue sets and the extended network (joins 2+ groups %; joins titratable residues % in brackets)", "",
          "| Cut-off A | Residues | Waters of the network | Candidate waters | Random cavity points | Same surroundings | Deposited waters, each left out | "
          "Membrane-arm core: candidate waters | Random cavity points | Same surroundings | Deposited waters, each left out |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for e in J["sensitivity"]:
        cells = [f"{f1(e['rows'][row][reg], 3)} ({f1(e['rows'][row][reg], 4)})" for reg in REGIONS for row in (CAND, RND, RNS, DEP)]
        L.append(f"| {e['cut-off']} | {e['residues']} | {e['network']} | " + " | ".join(cells) + " |")
    h = t["holds_at_3.2"]
    L += ["", f"Random rows of the other settings: {st['draws_sensitivity']} draws. Of the {h['all'][0]} candidate waters that join 2+ groups at {st['cut-off']} A, "
          f"{h['all'][1]} still do at 3.2 A ({h[ARM][1]} of {h[ARM][0]} in the membrane-arm core); columns `class_3.2`, `class_3.8` and `class_extended`. "
          "Extended network: the waters the list places in this structure where another structure has a deposited water (list evidence \"new: other structure\"), "
          "added as waters; random points then also keep 2.4 A from them.", "",
          "## Table 10. By chain letter of the candidate files, own tier and subunit", "",
          "| | n | apart % | one group % | joins 2+ groups % | n joins | joins titratable residues | Random cavity points: joins 2+ groups % | "
          "Same surroundings: joins 2+ groups % |",
          "|---|---|---|---|---|---|---|---|---|"]
    names = {"t": "t: tier A/B water and a density peak in the site", "u": "u: tier A/B water", "v": "v: tiers C and D only",
             "0": "0: a deposited water of another structure within 2.4 A"}
    for key, label in (("by_chain", names), ("by_tier", {k: k for k in t["by_tier"]}), ("by_subunit", {n: n for n in ND})):
        for c, e in t[key].items():
            v = e["candidate waters"]
            L.append(f"| {label[c]} | {v[0]} | {f1(v, 1)} | {f1(v, 2)} | {f1(v, 3)} | {v[3]} | {v[4]} | {f1(e[RND], 3)} | "
                     f"{f1(e[RNS], 3)} ({e['mid95'][RNS][0]}-{e['mid95'][RNS][1]}) |")
    L += [f"| {p}, membrane-arm core | {v[0]} | {f1(v, 1)} | {f1(v, 2)} | {f1(v, 3)} | {v[3]} | {v[4]} | {f1(B[p][RND][ARM]['counts'], 3)} | "
          f"{f1(B[p][RNS][ARM]['counts'], 3)} |" for p, v in t["by_structure_arm"].items()]
    z, zl = site["shuffled in two or more structures"], site["shuffled within the same number of links"]
    L += ["", "Chain letters and own tier: the random points are those drawn in the place of the candidates of that row. "
          "Subunits: the random points whose own nearest protein atom is in that subunit; some subunits hold few candidates and their ranges are wide.", "",
          "## Table 11. By site", "",
          f"Random columns: every candidate water replaced by its random point ({st['draws']} draws).", "",
          "| A water of the site ... | Sites | Random cavity points | Same number of polar atoms | Same surroundings |", "|---|---|---|---|---|"]
    L += [f"| {name} | {site['candidate waters'][k]} | " + " | ".join(f"{site[r][k][0]} ({site[r][k][1]:.0f}-{site[r][k][2]:.0f})" for r in RANDOM) + " |"
          for k, name in enumerate(SITE_STATS)]
    L += ["", f"{site['sites']} candidate sites. Random points in two structures are unrelated places, so a site joining in two or more structures is rare for them by "
          f"construction. Two stricter comparisons keep the joining waters and deal them out at random ({site['shuffles']} shuffles): among the candidates of each structure "
          f"and region, {z[0]} sites ({z[1]:.0f}-{z[2]:.0f}) would join in two or more structures; among those with the same number of links as well, "
          f"{zl[0]} ({zl[1]:.0f}-{zl[2]:.0f}); seen {site['candidate waters'][1]}, of which {site['candidate waters'][2]} in two or more lineages. "
          "The same site has the same residues around it in related structures, so this agreement shows that the calls are consistent between structures, "
          f"not that the water is there. Sites with a firm join in at least one structure: {sum(s['n_firm'] >= 1 for s in S)}; with a firm join of titratable residues "
          f"by a membrane-arm core water: {sum(s['n_arm_firm_titratable'] >= 1 for s in S)}.", "",
          "## Table 12. Do the joining candidates look like waters", "",
          "| Candidate waters | n | carbon within 3 A % | no polar atom within 3.5 A % | on a density peak % | by chance % | own score 0.5 or more % | tier A or B % |",
          "|---|---|---|---|---|---|---|---|"]
    for name, e in t["chemistry"].items():
        L.append(f"| {name} | {e['n']:,} | {pct(e['carbon within 3 A'], e['n'])} | {pct(e['no polar atom within 3.5 A'], e['n'])} | {pct(e['on a density peak'], e['n'])} | "
                 f"{pct(e['density peak by chance'], e['n'])} | {pct(e['own score 0.5 or more'], e['n'])} | {pct(e['tier A or B'], e['n'])} |")
    ref = t["reference"]
    n_lim = sum(num(w["dist_carbon"]) <= R_CARBON for w in W) - t["chemistry"]["all candidate waters"]["carbon within 3 A"]
    at_limit = "" if n_lim == 0 else (f" Carbon within 3 A is measured from the water's position. {abs(n_lim)} candidate water{'s' * (abs(n_lim) != 1)} lie{'s' * (abs(n_lim) == 1)} at the limit: "
                                      f"the carbon distance of `wire_waters.csv`, printed to 3 decimals, puts {'them' if abs(n_lim) != 1 else 'it'} on the other side of 3 A.")
    L += [f"| deposited internal waters | {ref['n']:,} | {pct(ref['carbon within 3 A'], ref['n'])} | {pct(ref['no polar atom within 3.5 A'], ref['n'])} | | | | |", "",
          f"Density peak by chance: the water list's level for random cavity points, by tier, weighted to these waters ({NAMES['list']}). "
          "The rows overlap: firm joins and joins of titratable residues are among the joins." + at_limit, "",
          "## Membrane-arm core: candidate waters that would join titratable residues", "",
          "Firm joins first, then chain t, u, v, 0 and the number of structures in which the site joins. The full list is `wire_waters.csv`. "
          "Joined groups: titratable residues and deposited waters in each group the water would link. The chain letter before each linked residue is its protein chain; "
          "a water of the core can link residues of accessory subunits.", "",
          "| Site | Chain | Structure | Subunit | Own score | Tier | Density peak | Links (A) | Joined groups | Firm | Test it fails | Without Arg and Tyr | With the extended network |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    nj = {x["site"]: x["n_joins"] for x in S}
    top = sorted((w for w in W if w["arm_core"] and w["joins_titratable"] == 1),
                 key=lambda w: (-w["firm_titratable"], -w["firm"], "tuv0".index(w["chain"]), -nj[w["site"]], w["site"], IDS.index(w["structure"])))
    L += [f"| {w['site']} | {w['chain']} | {w['structure']} | {w['subunit']} | {float(w['score']):.2f} | {w['tier']} | {w['density_peak']} | {w['links']} | "
          f"{w['group_sizes'].replace(' | ', ' / ')} | {'yes' if w['firm_titratable'] else 'no'} | {fails(w)} | {'yes' if w['joins_titratable_DEHK'] else 'no'} | "
          f"{'yes' if w['class_extended'] == KLASS[2] else 'no'} |" for w in top]
    L += ["", "## Files", "",
          f"- `wire_waters.csv`: one row per candidate water: site, structure, chain letter and residue number in `{NAMES['candidates']}/<ID>_candidates.pdb`, "
          "subunit, every link with its distance, the groups it touches and their sizes, class, class under each test, `firm`, `firm_titratable`, "
          "`joins_titratable_DEHK` (without Arg and Tyr), class with the extended network, and its surroundings (`n_waters_near`: deposited waters within 3.5 A, 2 = two or more). "
          "`site_group` is the candidate files' evidence group of the site (1-3), not a group of the network.",
          "- `wire_sites.csv`: one row per candidate site: in which structures its water joins groups, and in which the join is firm.",
          "- `<ID>_wires.pml`: PyMOL script; shows the joining candidates of the structure with the residues and waters they link (selection `firm`: larger spheres). "
          "Dashes go to every network atom within 3.5 A; the table lists one link per residue, to its closest atom.",
          *([] if NAMES["note"] else ["- `example_<site>_<ID>.png`: one firm membrane-arm join drawn with `wires.py figure`."]),
          "- `wires.json`: every number of this file.", "",
          "## Limits", "",
          "- Links are distances between heavy atoms at grid positions; no hydrogens, no angles, no energies.",
          "- The same-surroundings points share four properties with the candidates. They were not scored by the network and may differ in others "
          "(for example the Dowser energy), so the comparison says " + (
              "that these four properties are enough to give the candidates' rate, not that nothing else matters." if not NAMES["note"] or side == "inside" else
              f"that points with these four properties join {'more' if side == 'below' else 'less'} often than the candidates, not why: something the four properties do not "
              f"capture goes with the candidates' {'lower' if side == 'below' else 'higher'} rate."),
          "- The deposited networks differ in how many waters they hold (Table 4). In a sparse model a candidate has fewer waters to link to and more groups are left "
          "apart; the extended-network row of Table 9 shows how much that moves the calls.",
          "- Only titratable side chains and waters are nodes. Backbone atoms and other polar side chains enter only in the fourth test; Table 9 shows the rates with "
          "Ser and Thr added and with Arg and Tyr left out.",
          "- The membrane-arm core is the seven ND subunits by nearest protein atom, not a depth in the membrane: it includes their loops outside the membrane. "
          "Accessory subunits and the hydrophilic arm are in the whole-complex rows.",
          "- Agreement between lineages is limited by the site table: its sequence match (xstruct.py) leaves these ND subunits without a partner chain "
          "(structure > structure): " + (", ".join(st["not paired by the sequence match"]) or "none") + ". Sites there are compared across those structures only "
          "through the C-alpha atoms of neighbouring chains.",
          f"- Candidate waters are predictions; most have no support beyond the model and the agreement between structures ({NAMES['candidates']}). "
          "Nothing here adds support for a single one of them."]
    return "\n".join(L) + "\n"


def pml_text(pid, W):
    ww = [w for w in W if w["structure"] == pid and w["class"] == KLASS[2]]
    def sel(rows):
        by = {}
        for w in rows:
            by.setdefault(w["chain"], []).append(int(w["resnum"]))
        return " or ".join(f"(chain {c} and resi {'+'.join(str(n) for n in sorted(v))})" for c, v in sorted(by.items())) or "none"
    titr = " or ".join(f"(resn {r} and name {'+'.join(n)})" for r, n in TITR.items())
    first = ([w for w in ww if w["arm_core"] and w["firm_titratable"]] or [w for w in ww if w["arm_core"] and w["firm"]] or [w for w in ww if w["arm_core"]] or ww or [None])[0]
    L = [f"# PyMOL: candidate waters of {pid} that would join two or more groups of the hydrogen-bond network ({NAMES['wires']}/wires.md).",
         f"# Run in this folder: pymol {pid}_wires.pml", f"fetch {pid}, deposited, async=0", f"# or: load /your/path/{pid}.pdb, deposited",
         f"load {NAMES['cand_rel']}/{pid}_candidates.pdb, cand", "hide everything, cand",
         f"select joins, cand and ({sel(ww)})",
         f"select joins_titr, cand and ({sel([w for w in ww if w['joins_titratable'] == 1])})",
         f"select joins_arm, cand and ({sel([w for w in ww if w['arm_core']])})",
         f"select firm, cand and ({sel([w for w in ww if w['firm'] == 1])})",
         f"select titr_atoms, deposited and polymer and ({titr})",
         f"select partners, (byres (titr_atoms within {R_LINK} of joins)) or (deposited and resn HOH within {R_LINK} of joins)",
         "show spheres, joins", "set sphere_scale, 0.35, cand", "set sphere_scale, 0.55, firm"]
    L += [f"color {c}, cand and chain {k}" for k, c in COLOR.items()]
    L += ["show sticks, partners and not resn HOH", "show nb_spheres, partners and resn HOH",
          f"distance links, joins, titr_atoms or (deposited and resn HOH), {R_LINK}", "hide labels, links", "set dash_color, grey40",
          "set cartoon_transparency, 0.8, deposited",
          "# Selections. joins: joins 2+ groups. joins_titr: at least two of the groups hold a titratable residue.",
          "# joins_arm: membrane-arm core (ND1-ND6 and ND4L). firm: the join holds under all four tests of wires.md (larger spheres).",
          "# Dashes go to every network atom within 3.5 A. The table lists one link per residue, to its closest atom.",
          "# Another site: zoom cand and chain <letter> and resi <site number>, 12",
          f"zoom cand and chain {first['chain']} and resi {first['resnum']}, 12" if first else "zoom cand", "deselect"]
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
        for k in ("arm_core", "n_links", "n_groups", "n_titr_groups", "joins_titratable", "lone_groups", "second_group", "firm", "firm_titratable",
                  "joins_titratable_DEHK", "polar_within_3.0", "n_waters_near"):
            w[k] = int(w[k])
    for s in S:
        for k in ("n_joins", "n_joins_titratable", "n_firm", "n_joins_3.2", "n_joins_extended", "n_arm_core", "n_arm_joins", "n_arm_joins_titratable",
                  "n_arm_firm_titratable", "joins_lineages", "peak_where_it_joins"):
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
    sens, other, dehk = sensitivity(G, main)
    W = build(G, main, other, dehk)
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
            print(f"  {name:55s} n={c[0]:8.1f}  apart {f1(c, 1):>5}%  one group {f1(c, 2):>5}%  joins {f1(c, 3):>5}%{mid(P[name][reg])}  joins titratable {f1(c, 4):>5}%")
    print("wrote", a.out)


# ----------------------------------------------------------------------------- check
def num(x):
    """a table value as a number; not a number if it is empty or not one, so that a comparison with it fails instead of stopping the check"""
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def near(X, Y, r, chunk=300):
    """brute force: for every point of X the indices of Y within r and their distances. For each chunk of X only the
    points of Y within r of the chunk's x-range are measured: the same answer, and quick when X is sorted along x"""
    out = []
    for a0 in range(0, len(X), chunk):
        x = X[a0:a0 + chunk]
        sel = np.flatnonzero((Y[:, 0] >= x[:, 0].min() - r) & (Y[:, 0] <= x[:, 0].max() + r))
        d = np.sqrt(((x[:, None, :] - Y[sel][None, :, :]) ** 2).sum(-1))
        for row in d:
            j = np.flatnonzero(row <= r)
            out.append((sel[j], row[j]))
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

    def __init__(self, a, G, p, resset=TITR, r_carbon=R_CARBON):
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
        self.p, self.rec, self.r_carbon = p, rec, r_carbon
        self.xyz = np.array([r[6:] for r in rec], float)
        water = np.array([r[1] in C.WATER_RES for r in rec])
        self.heavy = self.xyz[~water]
        prot = ~water & np.array([r[5] == "A" for r in rec])
        self.prot, self.prot_chain = self.xyz[prot], np.array([r[0] for r in rec])[prot]
        self.polar = self.xyz[~water & np.array([r[4] in ("N", "O") for r in rec])]
        self.carbon = self.xyz[~water & np.array([r[4] == "C" for r in rec])]
        wo = np.flatnonzero(water & np.array([r[4] == "O" for r in rec]))
        self.wx, self.wlabel = self.xyz[wo], [f"{rec[i][0]}:{rec[i][1]}{rec[i][2]}:{rec[i][3]}" for i in wo]
        ti = [i for i, r in enumerate(rec) if r[5] == "A" and r[3] in resset.get(r[1], ())]
        keys = [(rec[i][0], rec[i][2]) for i in ti]
        numb = {k: n for n, k in enumerate(dict.fromkeys(keys))}
        self.tx, self.tres, self.tatom = self.xyz[ti], np.array([numb[k] for k in keys]), [rec[i][3] for i in ti]
        self.rlabel = {numb[(rec[i][0], rec[i][2])]: f"{rec[i][0]}:{rec[i][1]}{rec[i][2]}" for i in ti}
        self.nR = len(numb)
        tset = set(ti)
        self.other = self.xyz[[i for i, r in enumerate(rec) if not water[i] and r[4] in ("N", "O") and i not in tset]]  # polar atoms outside the network
        self.no_side = len({(r[0], r[2]) for r in rec if r[5] == "A" and r[1] in resset} - set(keys))
        self.mol, self.nd = header(os.path.join(a.ci_dir, f"{p}.pdb"))
        grid = np.load(os.path.join(a.features, f"{p}_candidates.npz"))
        self.grid = {tuple(v) for v in np.round(grid["xyz"].astype(np.float64), 3).tolist()}
        gx = grid["xyz"].astype(np.float64)
        self.gxyz = gx[np.argsort(gx[:, 0], kind="stable")]  # the whole grid, sorted along x for near()
        inner = {tuple(v) for v in np.round(grid["pos_xyz"].astype(np.float64), 3).tolist()}
        self.internal = np.array([tuple(v) in inner for v in np.round(self.wx, 3).tolist()])
        self.sup = G["supported"][p]
        self.adj = {}

    def network(self, r, fuller=False, bridge=False):
        """adjacency list of the network at cut-off r: node -> linked nodes. bridge: every polar atom outside the network
        also links the nodes it lies within r of"""
        if (r, fuller, bridge) not in self.adj:
            wx = np.vstack([self.wx, self.sup]) if fuller else self.wx
            X, node = np.vstack([self.tx, wx]), np.r_[self.tres, self.nR + np.arange(len(wx))]
            adj = {}
            for i, (j, _) in enumerate(near(X, X, r)):
                for m in node[j]:
                    if m != node[i]:
                        adj.setdefault(int(node[i]), set()).add(int(m))
            if bridge:
                for j, _ in near(self.other, X, r):
                    nodes = {int(m) for m in node[j]}
                    for x in nodes:
                        adj.setdefault(x, set()).update(nodes - {x})
            self.adj[(r, fuller, bridge)] = (adj, wx)
        return self.adj[(r, fuller, bridge)]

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

    def classes(self, q, r, fuller=False, skip=None, groups=None):
        """per point: the parts of the network it links to, as (residues, waters, smallest node). The links are found at
        r; groups names another network (cut-off, bridge) whose parts are walked instead"""
        adj, _ = self.network(r, fuller) if groups is None else self.network(groups[0], fuller, groups[1])
        return [walk(adj, self.nR, [n for n, _, _ in L], None if skip is None else self.nR + int(skip[i]))
                for i, L in enumerate(self.links(q, r, fuller, skip))]

    def chain(self, q):
        return self.prot_chain[nearest(q, self.prot)[0]]

    def arm(self, q):
        return np.array([c in self.nd for c in self.chain(q)], bool)

    def feat1(self, k, q, own=None):
        """one of the surroundings of a point (FEAT)"""
        if k == "npol":
            return np.array([min(len(j), NPOL_CAP) for j, _ in near(q, self.polar, R_POLAR)], int)
        if k == "carbon":
            return (nearest(q, self.carbon)[1] <= self.r_carbon).astype(int)
        if k == "close":
            return (nearest(q, self.polar)[1] <= R_CLOSE).astype(int)
        nw = np.array([len(j) - (0 if own is None else int(own[i] in j)) for i, (j, _) in enumerate(near(q, self.wx, R_POLAR))], int)
        return np.minimum(nw, NWAT_CAP)

    def feat(self, q, own=None):
        """the surroundings of a point (FEAT); own: per point the deposited water that sits there and is not counted"""
        return {k: self.feat1(k, q, own) for k in FEAT}

    def stats(self, r=R_LINK):
        adj, wx = self.network(r)
        parts_ = walk(adj, self.nR, range(self.nR + len(wx)))
        return {"titratable residues": self.nR, "titratable residues without side-chain atoms in the model": self.no_side, "deposited waters": len(wx),
                "links": sum(len(v) for v in adj.values()) // 2, "groups": len(parts_),
                "groups of one": sum(a + b == 1 for a, b, _ in parts_), "largest group": max(a + b for a, b, _ in parts_),
                "groups with 2+ titratable residues": sum(a >= 2 for a, _, _ in parts_)}


def kk(parts_):
    size = sorted((a + b for a, b, _ in parts_), reverse=True)
    return len(parts_), sum(a > 0 for a, _, _ in parts_), int(all(s == 1 for s in size)), size[1] if len(size) > 1 else 0


def tests2(Z, q, K, skip=None):
    """the four tests by the second route, for the points that join 2+ groups: per point and test (groups, groups with a residue)"""
    out = np.zeros((len(q), len(TESTS), 2), int)
    j = np.flatnonzero(np.asarray(K).reshape(-1, 4)[:, 0] >= 2)
    if len(j):
        sk = None if skip is None else np.asarray(skip)[j]
        for t, (r, groups) in enumerate(((CUTS[0], None), (CUTS[2], None), (R_LINK, (R_GROUPS, False)), (R_LINK, (R_LINK, True)))):
            out[j, t] = [kk(c)[:2] for c in Z.classes(q[j], r, skip=sk, groups=groups)]
    return out


def kinds(carm, cf, keys):
    """the kind of each candidate's place: region and matched surroundings, in the order of the code that quotas() sorts by"""
    return [tuple([int(carm[i])] + [int(cf[k][i]) for k in keys]) for i in range(len(carm))]


def fillable(Z, taken, slot, carm, cf, keys, pool=None):
    """how many places of a draw stayed empty although a point of the place's kind was free when the kind's turn came.
    All by the second route: the points looked at are the whole grid as this route reads it (pool: these points only,
    for the made-up cases of the check); an eligible point is 2.4 A from every model atom and more than 2.4 A from every
    deposited water; the kind is the region and the matched surroundings; distances by brute force. draw() fills kind
    after kind in falling order of the kind's code, so the points taken by then are those that took the place of a
    candidate of the same or a higher kind. taken, slot: the points taken and the candidate whose place each takes."""
    kind = kinds(carm, cf, keys)
    left = Counter(kind[i] for i in set(range(len(carm))) - {int(v) for v in slot})
    out = 0
    for kd, n in sorted(left.items()):
        q = Z.gxyz if pool is None else np.asarray(pool, float).reshape(-1, 3)
        before = taken[np.array([kind[int(v)] >= kd for v in slot], bool)]
        if len(before) and len(q):
            q = q[nearest(q, before, chunk=2000)[1] >= MIN_SEP]
        if len(q):  # more than 2.4 A from every deposited water
            q = q[np.array([len(j) == 0 for j, _ in near(q, Z.wx, MIN_SEP)], bool)]
        for k in sorted(keys, key=("nwat", "npol", "close", "carbon").index):  # the cheapest surrounding first
            if len(q):
                q = q[Z.feat1(k, q) == kd[1 + keys.index(k)]]
        if len(q):  # 2.4 A from every model atom
            q = q[np.array([not (d < MIN_SEP - 1e-6).any() for _, d in near(q, Z.heavy, MIN_SEP)], bool)]
        out += n * int(any(bool((Z.arm(q[a0:a0 + 200]) == bool(kd[0])).any()) for a0 in range(0, len(q), 200)))
    return out


def fill_cases(Z, E, idx, slot, carm, cf, keys):
    """made-up cases for fillable() on a real first draw -> {case: (result, expected)}, or None if the draw has no place
    to build them on. One taken point x is given back, so its place is empty, and x is the only point looked at: it fills
    the place as long as the place asks for x's own region and surroundings. For the order of the kinds an eligible point
    y closer than 2.4 A to x stands in for another taken point: it blocks x only if its place is of the same or a higher kind."""
    kind, taken = kinds(carm, cf, keys), E["xyz"][idx]
    left = {kind[i] for i in set(range(len(carm))) - {int(v) for v in slot}}
    tk = [kind[int(v)] for v in slot]
    for j in range(len(slot)):
        K, i = tk[j], int(slot[j])
        lower, higher = [m for m, v in enumerate(tk) if v < K], [m for m, v in enumerate(tk) if v > K]
        same = [m for m, v in enumerate(tk) if v == K and m != j]
        if K in left or not (lower and higher and same) or all(K[t] == K[t + 1] for t in range(len(K) - 1)):
            continue
        d = np.linalg.norm(E["xyz"] - taken[j], axis=1)
        nb = np.flatnonzero((d > 0) & (d < MIN_SEP))
        nb = nb[~np.isin(nb, idx)]
        if not len(nb):
            continue
        x, y = taken[j], E["xyz"][nb[d[nb].argmin()]]
        gone = lambda pts: np.delete(pts, j, 0)
        out = {"its own point": (fillable(Z, gone(taken), gone(slot), carm, cf, keys, x), 1)}
        arm2 = np.array(carm).copy()
        arm2[i] = not arm2[i]
        out["a place of the other region"] = (fillable(Z, gone(taken), gone(slot), arm2, cf, keys, x), 0)
        for k in keys:
            cf2 = {kk: np.array(v).copy() for kk, v in cf.items()}
            top = {"npol": NPOL_CAP, "nwat": NWAT_CAP}.get(k, 1)
            cf2[k][i] = cf2[k][i] + 1 if cf2[k][i] < top else cf2[k][i] - 1
            out[f"a place with another {k}"] = (fillable(Z, gone(taken), gone(slot), carm, cf2, keys, x), 0)
        for what, m, exp in (("a lower kind (taken later)", lower[0], 1), ("a higher kind", higher[0], 0), ("its own kind", same[0], 0)):
            t2 = taken.copy()
            t2[m] = y
            out[f"blocked by a point of {what}"] = (fillable(Z, gone(t2), gone(slot), carm, cf, keys, x), exp)
        return out
    return None


def second(a, G, r_random=R_LINK, r_carbon=R_CARBON, self_test=False):
    """every quantity the checks compare with the files, by the second route"""
    lst = list(csv.DictReader(open(os.path.join(a.list, "complex1_waters.csv"))))
    out = {}
    for p in IDS:
        Z, Zd = Second(a, G, p, r_carbon=r_carbon), Second(a, G, p, resset=SETS[DEHK])
        cq = G["cand"][p]["xyz"]
        L = Z.links(cq, R_LINK)
        cl = {key: Z.classes(cq, r, f) for key, r, f in (("main", R_LINK, False), ("3.2", 3.2, False), ("3.8", 3.8, False), ("extended", R_LINK, True))}
        K = np.array([kk(c) for c in cl["main"]]).reshape(-1, 4)
        gs = [{low for _, _, low in c} for c in cl["main"]]
        mates = []
        for i, (j, _) in enumerate(near(cq, cq, R_LINK)):
            mates.append({G["cand"][p]["rows"][m]["site"] for m in j if m != i and len(gs[i]) < 2 and gs[i] and gs[m] and len(gs[i] | gs[m]) >= 2})
        ch = Z.chain(cq)
        carm, cf, ct = np.array([c in Z.nd for c in ch]), Z.feat(cq), tests2(Z, cq, K)
        nW = len(Z.wx)
        dep = np.array([kk(c) for c in Z.classes(Z.wx, R_LINK, skip=np.arange(nW))]).reshape(-1, 4)
        own = G["own"][p]
        ow = nearest(own, Z.wx)[0]
        grid = np.array([kk(c) for c in Z.classes(own, R_LINK, skip=ow)]).reshape(-1, 4)
        seen = {tuple(v) for v in np.round(cq, 3).tolist()}
        new = np.array([[float(r[c]) for c in "xyz"] for r in lst if r["structure"] == p and r["evidence"] in NEWLIST])
        new = new[[tuple(v) not in seen for v in np.round(new, 3).tolist()]]
        newK = np.array([kk(c) for c in Z.classes(new, R_LINK)]).reshape(-1, 4)
        inner = Z.wx[Z.internal]
        darm, garm, narm = Z.arm(Z.wx), Z.arm(own), Z.arm(new)
        df, gf, nf = Z.feat(Z.wx, np.arange(nW)), Z.feat(own, ow), Z.feat(new)
        R = {"links": [[t for _, _, t in x] for x in L], "class": {k: [kk(c) for c in v] for k, v in cl.items()},
             "sizes": [sorted((a_, b_) for a_, b_, _ in c) for c in cl["main"]], "residues": [{Z.rlabel[n] for n, _, _ in x if n < Z.nR} for x in L],
             "mates": mates, "chain": ch, "nd": Z.nd, "mol": Z.mol, "arm": carm, "ctests": list(ct), "close": cf["close"].tolist(), "nwat": cf["nwat"].tolist(), "carbon": cf["carbon"].tolist(),
             "dcarbon": nearest(cq, Z.carbon)[1].tolist(),
             "dehk": [kk(c)[1] for c in Zd.classes(cq, R_LINK)],
             "rows": {DEP: both(dep, darm), DEPI: both(dep[Z.internal], darm[Z.internal]), GRID: both(grid, garm), NEW: both(newK, narm)},
             "tests": {CAND: tboth(K, ct, carm), DEP: tboth(dep, tests2(Z, Z.wx, dep, np.arange(nW)), darm), GRID: tboth(grid, tests2(Z, own, grid, ow), garm)},
             "surr": {CAND: sboth(cf, carm), DEPI: sboth({k: v[Z.internal] for k, v in df.items()}, darm[Z.internal]), GRID: sboth(gf, garm), NEW: sboth(nf, narm)},
             "bywat": {CAND: wboth(K, cf["nwat"], carm), GRID: wboth(grid, gf["nwat"], garm), NEW: wboth(newK, nf["nwat"], narm)},
             "position": Counter((min(int(x), 2), min(int(y), 2)) for x, y in zip(dep[ow, 0], grid[:, 0])),
             "position_titr": Counter((int(x >= 2), int(y >= 2)) for x, y in zip(dep[ow, 1], grid[:, 1])), "stats": Z.stats(),
             "position_tier": Counter((bool(t), min(int(x), 2) == min(int(y), 2)) for t, x, y in zip(G["own_ab"][p], dep[ow, 0], grid[:, 0])),
             "reference": [len(inner), int((nearest(inner, Z.carbon)[1] <= R_CARBON).sum()), sum(len(j) == 0 for j, _ in near(inner, Z.polar, R_POLAR))]}
        # the candidates and the first draw of every random row: do the points obey the rules, do they have the surroundings
        # they were matched on, and their classes, surroundings and tests by this route
        E, M = G["E"][(p, False)], G["main"][p]
        R["rules"], R["draw0"], R["surr0"], R["empty0"] = {}, {}, {}, {}
        for name, keys in [(CAND, None)] + list({**MATCH, **LADDER}.items()):
            # slot: the candidate whose place each point takes; a place stays empty when the spacing rule leaves no point of its kind
            idx, slot, _ = (None, np.arange(len(cq)), 0) if keys is None else draw(E, quotas(E, M["arm"], M["feat"], keys), seed(p, name, 0))
            pts = cq if keys is None else E["xyz"][idx]
            parm = Z.arm(pts)
            bad = {"off the grid": sum(tuple(v) not in Z.grid for v in np.round(pts, 3).tolist()), "within 2.4 A of a model atom": int((nearest(pts, Z.heavy)[1] < MIN_SEP - 1e-6).sum()),
                   "within 2.4 A of a deposited water": int((nearest(pts, Z.wx)[1] <= MIN_SEP).sum()),
                   "closer than 2.4 A to each other": sum(len(j) > 1 for j, _ in near(pts, pts, MIN_SEP - 1e-6)),
                   "number per region": int(Counter(parm.tolist()) != Counter(carm[slot].tolist()))}
            if keys is not None:
                pf = Z.feat(pts)
                if keys:
                    bad["surroundings (" + ", ".join(keys) + ")"] = int(Counter(zip(parm.tolist(), *[pf[k].tolist() for k in keys]))
                                                                         != Counter(zip(carm[slot].tolist(), *[cf[k][slot].tolist() for k in keys])))
                n_left = len(cq) - len({int(v) for v in slot})  # places without a point, counted here and not taken from draw()
                bad["a place taken twice"] = int(len({int(v) for v in slot}) != len(slot))
                R["empty0"][name] = n_left
                if n_left:
                    bad["a place left empty that a free point of its kind could fill"] = fillable(Z, pts, slot, carm, cf, keys)
                if self_test and name == RNS and p == IDS[0]:
                    R["fill_self"] = fill_cases(Z, E, idx, slot, carm, cf, keys)
                Kp = np.array([kk(c) for c in Z.classes(pts, r_random)]).reshape(-1, 4)
                R["draw0"][name], R["surr0"][name] = both(Kp, parm), sboth(pf, parm)
                if name == RNS:
                    R["tests0"] = tboth(Kp, tests2(Z, pts, Kp), parm)
            R["rules"][name] = {k: v for k, v in bad.items() if v}
        if self_test:  # every draw of the three random rows: the places left empty, and those a free point could have filled
            R["empty_all"] = {}
            for name in RANDOM:
                quota, n_e, n_f = quotas(E, M["arm"], M["feat"], MATCH[name]), 0, 0
                for j in range(DRAWS):
                    idx, slot, _ = draw(E, quota, seed(p, name, j))
                    n = len(cq) - len({int(v) for v in slot})
                    n_e += n
                    if n:
                        n_f += fillable(Z, E["xyz"][idx], slot, carm, cf, MATCH[name])
                R["empty_all"][name] = (n_e, n_f)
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
    return {"G": G, "W": W, "S": S, "J": J, "second": second(a, G, self_test=True), "pymol": {}, "peak": peak_chance(a)}


def recount_sites(W, sites, lineage):
    """the site table from the water table, written out again without the run's code path"""
    out = []
    for s in sites:
        ww = [w for w in W if w["site"] == s["site"]]
        j = [w for w in ww if w["n_groups"] >= 2]
        jt = [w for w in ww if w["n_titr_groups"] >= 2]
        fm = [w for w in j if all(w[k] == KLASS[2] for k in ("class_3.2", "class_3.8", "class_groups_4.0", "class_other_polar"))]
        out.append({"site": s["site"], "chain": s["chain"], "site_group": s["group"], "n_placed": s["n_placed"], "placed_in": s["placed_in"], "n_lineages": s["n_lineages"],
                    "n_joins": len(j), "joins_in": "+".join(w["structure"] for w in j), "n_joins_titratable": len(jt), "joins_titratable_in": "+".join(w["structure"] for w in jt),
                    "n_firm": len(fm), "firm_in": "+".join(w["structure"] for w in fm),
                    "n_joins_3.2": len([w for w in ww if w["class_3.2"] == KLASS[2]]), "n_joins_extended": len([w for w in ww if w["class_extended"] == KLASS[2]]),
                    "n_arm_core": len([w for w in ww if w["arm_core"] == 1]), "n_arm_joins": len([w for w in j if w["arm_core"] == 1]),
                    "n_arm_joins_titratable": len([w for w in jt if w["arm_core"] == 1]),
                    "n_arm_firm_titratable": len([w for w in ww if w["arm_core"] == 1 and w["firm_titratable"] == 1]),
                    "subunits": " ".join(sorted({w["subunit"] for w in ww if w["subunit"]})),
                    "joins_lineages": len({lineage[w["structure"]] for w in j}), "peak_where_it_joins": sum(int(num(w["density_peak"])) for w in j)})
    return out


def diff(x, y, path=""):
    """the paths at which two JSON values differ"""
    if isinstance(x, dict) and isinstance(y, dict):
        return [d for k in sorted(set(x) | set(y)) for d in (diff(x[k], y[k], f"{path}/{k}") if k in x and k in y else [f"{path}/{k}"])]
    if isinstance(x, list) and isinstance(y, list) and len(x) == len(y):
        return [d for k, (u, v) in enumerate(zip(x, y)) for d in diff(u, v, f"{path}/{k}")]
    return [] if x == y else [path]


def local_paths(a, p, text):
    """the script with the deposited model and the candidate file read from disk instead of fetched"""
    model, cand = os.path.abspath(os.path.join(a.ci_dir, p + ".pdb")), os.path.abspath(a.candidates) + os.sep
    return text.replace(f"fetch {p}, deposited, async=0", f"load {model}, deposited").replace(f"load {NAMES['cand_rel']}/", f"load {cand}")


def pymol_run(a, p, text):
    """the PyMOL script of structure p, line by line in this process"""
    from pymol import cmd
    cmd.reinitialize()
    cmd.feedback("disable", "all", "everything")
    cmd.set("fetch_path", tempfile.gettempdir())
    for ln in local_paths(a, p, text).splitlines():
        ln = ln.strip()
        if ln and not ln.startswith("#"):
            cmd.do(ln)
    return cmd


def pymol_messages(a, p, text, cache):
    """the script run by PyMOL as a file, comment lines included, the way a user runs it: the lines of its output that report a problem"""
    if ("messages", p, text) not in cache:
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, f"{p}_wires.pml")
            open(f, "w").write(local_paths(a, p, text))
            r = subprocess.run([sys.executable, "-m", "pymol", "-cq", f], capture_output=True, text=True, timeout=900)
        # PyMOL prints the title records of the structure file as it loads it: those lines are the file's own text, not a message about the script
        head = {ln.strip() for ln in open(os.path.join(a.ci_dir, p + ".pdb")) if ln[:6] in ("HEADER", "TITLE ", "COMPND")}
        out = [ln.strip() for ln in (r.stdout + "\n" + r.stderr).splitlines()
               if ln.strip() not in head and re.search(r"error|traceback|malformed|invalid|unknown|unrecognized", ln, re.I)]
        cache[("messages", p, text)] = out + ([f"exit code {r.returncode}"] if r.returncode else [])
    return cache[("messages", p, text)]


def pymol_probe(a, p, text, cache):
    """what PyMOL selects and links after running the script: cached by the script's text"""
    if (p, text) not in cache:
        cmd = pymol_run(a, p, text)
        info, sel = {}, {}
        cmd.iterate("deposited or cand", "info[(model, index)] = (chain, resi, resn)", space={"info": info})
        for name in ("joins", "joins_titr", "joins_arm", "firm"):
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
    flat = {k: [x for p in IDS for x in sec[p][k]] for k in ("links", "sizes", "residues", "mates", "chain", "arm", "ctests", "close", "nwat", "dehk", "carbon", "dcarbon")}
    first_c = [int(v) for p in IDS for v in G["main"][p]["feat"]["carbon"]]  # the carbon contact of each candidate as the run has it
    kl = {k: [x for p in IDS for x in sec[p]["class"][k]] for k in ("main", "3.2", "3.8", "extended")}
    same = len(W) == len(cand)
    JOIN = KLASS[2]

    def add(name, bad, good):
        res.append((name, not bad, good if not bad else bad))

    # 1 a row dropped, doubled or moved; a coordinate or a copied column changed
    keys = ("site", "structure", "chain", "resnum", "x", "y", "z", "score", "tier", "density_peak", "n_polar", "dist_carbon")
    bad = [] if same else [f"{len(W)} water rows, {len(cand)} candidate waters"]
    n = sum(any(str(w[k]) != str(r[k]) for k in keys) or str(w["site_group"]) != str(r["group"]) for w, r in zip(W, cand))
    bad += [f"{n} water rows differ from {NAMES['candidates']}"] if n else []
    n = (len(S) != len(G["sites"])) + sum(any(str(s[k]) != str(c[k]) for k in ("site", "chain", "n_placed", "placed_in", "n_lineages")) or str(s["site_group"]) != str(c["group"])
                                          for s, c in zip(S, G["sites"]))
    bad += [f"{n} site rows differ from {NAMES['candidates']}"] if n else []
    add(f"one row per candidate water and per candidate site, copied columns equal to {NAMES['candidates']}", "; ".join(bad), f"{len(W)} waters, {len(S)} sites")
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
    for w, (k, kt, lone, second_), sizes, resid in zip(W, kl["main"], flat["sizes"], flat["residues"]):
        got = sorted(tuple(int(num(v.split()[0])) for v in g.split(", ")) for g in w["group_sizes"].split(" | ") if g) if w["group_sizes"] else []
        n += not (w["n_groups"] == k and w["n_titr_groups"] == kt and w["class"] == KLASS[min(k, 2)] and w["joins_titratable"] == int(kt >= 2)
                  and w["lone_groups"] == int(k >= 2 and lone == 1) and w["second_group"] == second_ and got == sizes and set(w["residues_linked"].split()) == resid)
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

    # 5 a class under a test or with the extended network changed; a firm flag, the call without Arg and Tyr, a surrounding or a neighbouring candidate changed
    n = 0
    for w, main_, a_, b_, c_, m, ct, cl_, nw, dk, cb, dc, fc in zip(W, kl["main"], kl["3.2"], kl["3.8"], kl["extended"], flat["mates"], flat["ctests"], flat["close"], flat["nwat"],
                                                                   flat["dehk"], flat["carbon"], flat["dcarbon"], first_c):
        k, kt = main_[0], main_[1]
        g4, po = (KLASS[min(int(ct[2, 0]), 2)], KLASS[min(int(ct[3, 0]), 2)]) if k >= 2 else (KLASS[min(k, 2)],) * 2
        n += not (w["class_3.2"] == KLASS[min(a_[0], 2)] and w["class_3.8"] == KLASS[min(b_[0], 2)] and w["class_extended"] == KLASS[min(c_[0], 2)]
                  and w["class_groups_4.0"] == g4 and w["class_other_polar"] == po and w["firm"] == int(k >= 2 and bool((ct[:, 0] >= 2).all()))
                  and w["firm_titratable"] == int(kt >= 2 and bool((ct[:, 1] >= 2).all())) and w["joins_titratable_DEHK"] == int(dk >= 2)
                  and w["polar_within_3.0"] == cl_ and w["n_waters_near"] == nw and abs(num(w["dist_carbon"]) - dc) <= CARBON_TOL and fc == cb
                  and set(w["chain_with"].split()) == m)
    add("classes under the four tests and with the extended network, firm flags, the call without Arg and Tyr, surroundings (the carbon distance to "
        f"{CARBON_TOL} A, the carbon contact by both routes), neighbouring candidates",
        f"{n} rows differ" if n else "", f"{sum(w['firm'] for w in W)} firm joins")

    # 6 a site count changed
    want = recount_sites(W, G["sites"], G["lineage"])
    n = sum(any(str(s[k]) != str(t[k]) for k in SITE) for s, t in zip(S, want)) + (len(S) != len(want))
    add("site table recounted from the water table", f"{n} rows differ" if n else "", f"{sum(s['n_joins'] >= 1 for s in S)} sites join in 1+ structures")

    # 7 a number of wires.json changed: the run repeated, the candidate numbers recounted from the table, the reference rows by the second route
    bad = [f"differs from a fresh run at {', '.join(diff(J, F['J'])[:4])}"] if diff(J, F["J"]) else []
    try:
        arm = [w["arm_core"] == 1 for w in W]
        t = J["tables"]
        for p in IDS + ["pooled"]:
            ww = [w for w in W if p == "pooled" or w["structure"] == p]
            for reg in REGIONS:
                got = (J["rates"]["pooled"] if p == "pooled" else J["rates"]["by_structure"][p])[CAND][reg]["counts"]
                bad += [f"candidate counts {p} {reg}"] if got != counts_of([w for w in ww if reg == "all" or w["arm_core"]]) else []
                for name in (DEP, DEPI, GRID, NEW):
                    got = (J["rates"]["pooled"] if p == "pooled" else J["rates"]["by_structure"][p])[name][reg]["counts"]
                    exp = [int(v) for v in np.sum([sec[q]["rows"][name][reg] for q in (IDS if p == "pooled" else [p])], axis=0)]
                    bad += [f"{name} {p} {reg}"] if got != exp else []
        for reg in REGIONS:
            ww = [w for w in W if reg == "all" or w["arm_core"]]
            jj = [w for w in ww if w["class"] == JOIN]
            exp = [len(jj), sum(w["class_3.2"] == JOIN for w in jj), sum(w["class_3.8"] == JOIN for w in jj), sum(w["class_3.2"] == JOIN and w["class_3.8"] == JOIN for w in jj),
                   sum(w["class_groups_4.0"] == JOIN for w in jj), sum(w["class_other_polar"] == JOIN for w in jj), sum(w["firm"] for w in jj)]
            bad += [f"tests of the candidates, from the table, {reg}"] if t["tests"][CAND][reg]["joins"] != exp else []
            tt = t["tests"][CAND][reg]["titratable"]
            bad += [f"firm joins of titratable residues, from the table, {reg}"] if [tt[0], tt[-1]] != [sum(w["joins_titratable"] for w in ww), sum(w["firm_titratable"] for w in ww)] else []
            for name in (CAND, GRID, DEP):
                exp = {k: [int(v) for v in np.sum([sec[q]["tests"][name][reg][k] for q in IDS], axis=0)] for k in ("joins", "titratable")}
                bad += [f"tests of {name} {reg}"] if t["tests"][name][reg] != exp else []
            for name in (CAND, GRID, NEW, DEPI):
                bad += [f"surroundings of {name} {reg}"] if t["surroundings"][name][reg] != [int(v) for v in np.sum([sec[q]["surr"][name][reg] for q in IDS], axis=0)] else []
            for name in (CAND, GRID, NEW):
                exp = [[int(v) for v in row] for row in np.sum([sec[q]["bywat"][name][reg] for q in IDS], axis=0)]
                bad += [f"by nearby waters, {name} {reg}"] if t["by_nearby_waters"][name][reg] != exp else []
            exp = [[sum(w["n_waters_near"] == k for w in ww), sum(w["n_waters_near"] == k and w["class"] == JOIN for w in ww),
                    sum(w["n_waters_near"] == k and w["joins_titratable"] == 1 for w in ww)] for k in range(NWAT_CAP + 1)]
            bad += [f"by nearby waters, from the table, {reg}"] if t["by_nearby_waters"][CAND][reg] != exp else []
            rt = t["residue_types"][reg]
            types = Counter(x.split(":")[1][:3] for w in jj for x in w["residues_linked"].split())
            exp = [sum(w["joins_titratable"] == 1 for w in ww), sum(w["joins_titratable"] == 1 and w["joins_titratable_DEHK"] == 1 for w in ww), sum(w["firm"] for w in ww),
                   sum(w["firm_titratable"] for w in ww), sum(w["firm_titratable"] == 1 and w["joins_titratable_DEHK"] == 1 for w in ww)]
            bad += [f"residue types {reg}"] if rt["residues"] != {k.capitalize(): types.get(k, 0) for k in TITR} or [v for k, v in rt.items() if k != "residues"] != exp else []
        pos = sum((sec[p]["position"] for p in IDS), Counter())
        post = sum((sec[p]["position_titr"] for p in IDS), Counter())
        bad += ["position table"] if J["position"] != {"matrix": [[pos[(x, y)] for y in range(3)] for x in range(3)], "titratable": [[post[(x, y)] for y in range(2)] for x in range(2)],
                                                       "same class by own tier": position_tier(sum((sec[p]["position_tier"] for p in IDS), Counter()))} else []
        ref = np.sum([sec[p]["reference"] for p in IDS], axis=0)
        bad += ["deposited internal waters of Table 12"] if list(t["reference"].values()) != [int(v) for v in ref] else []
        bad += [f"network of {p}" for p in IDS if any(J["network"][p][k] != v for k, v in sec[p]["stats"].items())]
        bad += ["by chain"] if any(t["by_chain"][c]["candidate waters"] != counts_of([w for w in W if w["chain"] == c]) for c in COLOR) else []
        bad += ["by own tier"] if any(t["by_tier"][name]["candidate waters"] != counts_of([w for w in W if (w["tier"] in "AB") == ab])
                                      for name, ab in (("own tier A or B", True), ("own tier C or D", False))) else []
        bad += ["by subunit"] if any(t["by_subunit"][x]["candidate waters"] != counts_of([w for w in W if w["subunit"] == x]) for x in ND) else []
        bad += ["by structure, membrane-arm core"] if any(t["by_structure_arm"][p] != counts_of([w for w in W if w["structure"] == p and w["arm_core"]]) for p in IDS) else []
        j32 = [w["class"] == JOIN and w["class_3.2"] == JOIN for w in W]
        bad += ["holds at 3.2 A"] if t["holds_at_3.2"] != {"all": [sum(w["class"] == JOIN for w in W), sum(j32)],
                                                          ARM: [sum(w["class"] == JOIN and w["arm_core"] for w in W), sum(x and y for x, y in zip(j32, arm))]} else []
        bad += ["chains of candidates"] if t["chain_with"] != {"all": sum(bool(w["chain_with"]) for w in W), ARM: sum(bool(w["chain_with"]) and w["arm_core"] for w in W)} else []
        st = [sum(s["n_joins"] >= 1 for s in S), sum(s["n_joins"] >= 2 for s in S), sum(s["joins_lineages"] >= 2 for s in S), sum(s["n_joins_titratable"] >= 1 for s in S),
              sum(s["n_joins_titratable"] >= 2 for s in S), sum(s["n_arm_joins"] >= 1 for s in S), sum(s["n_arm_joins_titratable"] >= 1 for s in S)]
        bad += ["site counts"] if t["sites"]["candidate waters"] != st or t["sites"]["sites"] != len(S) else []
        for reg in REGIONS:
            ww = [w for w in W if reg == "all" or w["arm_core"]]
            exp = {"joins": sum(w["class"] == JOIN for w in ww), "still joins": sum(w["class"] == JOIN and w["class_extended"] == JOIN for w in ww),
                   "joins only with the extended network": sum(w["class"] != JOIN and w["class_extended"] == JOIN for w in ww)}
            bad += [f"extended network {reg}"] if t["extended"][reg] != exp else []
        bad += ["chemistry table"] if t["chemistry"] != json.loads(json.dumps(chemistry(W, F["peak"], flat["carbon"]))) else []
    except Exception as e:  # a broken file must fail the line, not stop the check
        bad.append(f"not readable: {type(e).__name__} {e}")
    add("wires.json: the run repeated; candidate numbers recounted from the table; reference rows, tests, surroundings, position table and networks by the second route",
        "; ".join(bad[:6]), "every number")

    # 8 (a check of the method, not of a file) random points that break the candidates' rules or do not have the surroundings they were matched on;
    #   classes, surroundings and tests of random points that the second route does not reproduce
    M = G["main"]
    bad = [f"{p} {name}: {v}" for p in IDS for name, v in sec[p]["rules"].items() if v]
    bad += [f"{p} {name}: classes of the first draw" for p in IDS for name in sec[p]["draw0"] if sec[p]["draw0"][name] != M[p]["draws"][name][0]]
    bad += [f"{p} {name}: surroundings of the first draw" for p in IDS for name in sec[p]["surr0"] if sec[p]["surr0"][name] != M[p]["rsurr"][name][0]]
    bad += [f"{p}: tests of the first same-surroundings draw" for p in IDS if sec[p]["tests0"] != M[p]["rtests"][RNS][0]]
    n_empty = sum(v for p in IDS for v in sec[p]["empty0"].values())
    if all("empty_all" in sec[p] for p in IDS):  # the main second route only (not its re-runs with another setting)
        for name in RANDOM:
            n_e, n_f = (sum(sec[p]["empty_all"][name][t] for p in IDS) for t in (0, 1))
            try:
                short = J["rates"]["pooled"][name]["all"]["short"]
            except Exception:
                short = None
            bad += [f"{name}: {n_e} places left empty over the {DRAWS} draws by the second route, {short} in wires.json"] if short != n_e else []
            bad += [f"{name}: {n_f} empty places over the {DRAWS} draws that a free point could fill"] if n_f else []
    add("candidates and the first draw of the five random rows obey the rules (on the grid, 2.4 A from atoms, waters and each other, numbers per region, the "
        "surroundings they are matched on; a place stays empty only where no free eligible point of its kind was left); classes, surroundings and tests of "
        "those draws by the second route; the places left empty over all draws of the three random rows counted and proven the same way",
        "; ".join(bad[:4]), f"{len(IDS)} structures, {n_empty} empty place{'s' * (n_empty != 1)} in the first draws")

    # 9 a number of the report changed
    add("wires.md is the rendering of the tables and wires.json", "differs" if open(os.path.join(d, "wires.md")).read() != render_md(W, S, J) else "", "")

    # 10 a PyMOL script that selects or links something else than the table says, or that PyMOL reports a problem with when it runs the file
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
        msg = pymol_messages(a, p, text, F["pymol"])
        bad += [f"{p}: PyMOL reports {msg[0][:80]}"] if msg else []
        got = pymol_probe(a, p, text, F["pymol"])
        ww = [w for w in W if w["structure"] == p and w["class"] == JOIN]
        for name, rows in (("joins", ww), ("joins_titr", [w for w in ww if w["joins_titratable"] == 1]), ("joins_arm", [w for w in ww if w["arm_core"]]),
                           ("firm", [w for w in ww if w["firm"] == 1])):
            bad += [f"{p}: selection {name}"] if got["sel"][name] != sorted((w["chain"], str(w["resnum"])) for w in rows) else []
        exp = set()
        for w in ww:
            for x in w["links"].split("; "):
                c, r, _ = x.rsplit(" ", 1)[0].split(":")
                exp.add(((w["chain"], str(w["resnum"])), (c, r[3:], r[:3])))
        bad += [f"{p}: {len(exp ^ got['pairs'])} links differ"] if exp != got["pairs"] else []
        bad += [f"{p}: waters"] if got["waters"] != len(G["P"][p]["wx"]) else []
        bad += [f"{p}: objects {got['objects']}"] if not {"deposited", "cand", "links"} <= set(got["objects"]) else []
    add("PyMOL scripts: text; run by PyMOL as a file without a reported problem; the selections and the drawn links equal the table"
        + ("" if have else " (PyMOL not installed: text only)"), "; ".join(bad[:5]), "")
    return res


def tampered(W, S, J, d0):
    """broken copies: name -> (W, S, J, md or None, pml or None); md None = rendered from the broken tables"""
    out = {}
    JOIN = KLASS[2]

    def fresh():
        return copy.deepcopy(W), copy.deepcopy(S), copy.deepcopy(J)

    ji = next(i for i, w in enumerate(W) if w["class"] == JOIN and w["n_links"] >= 3)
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
    w[5]["site_group"] = "1" if str(w[5]["site_group"]) != "1" else "2"
    out["the evidence group of a site changed in a water row"] = (w, s, j)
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
    k = next(i for i, v in enumerate(w) if v["class"] == JOIN and v["joins_titratable"] == 0)
    w[k].update({"joins_titratable": 1, "n_titr_groups": 2})
    out["a water marked as joining titratable residues"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(w) if v["class"] == JOIN and v["lone_groups"] == 0)
    w[k]["lone_groups"] = 1
    out["a joining water said to link only lone residues or waters"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(w) if v["class"] == JOIN and v["second_group"] == 1)
    w[k]["second_group"] = 3
    out["the second joined group of a water made larger"] = (w, s, j)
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
    k = next(i for i, v in enumerate(w) if v["class"] == JOIN and v["class_3.2"] != JOIN)
    w[k]["class_3.2"] = JOIN
    out["a class at 3.2 A changed"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(w) if v["class"] == JOIN and v["class_groups_4.0"] != JOIN)
    w[k]["class_groups_4.0"] = JOIN
    out["a join said to hold with the groups linked at 4.0 A"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(w) if v["class"] == JOIN and v["class_other_polar"] != JOIN)
    w[k]["class_other_polar"] = JOIN
    out["a join said to hold with other polar atoms as connectors"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(w) if v["class"] == JOIN and v["firm"] == 0)
    w[k]["firm"] = 1
    out["a join marked firm"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(w) if v["joins_titratable"] == 1 and v["firm"] == 1 and v["firm_titratable"] == 0) if any(
        v["joins_titratable"] == 1 and v["firm"] == 1 and v["firm_titratable"] == 0 for v in w) else jt
    w[k]["firm_titratable"] = 1 - w[k]["firm_titratable"]
    out["the firm flag for titratable residues flipped"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(w) if v["joins_titratable"] == 1 and v["joins_titratable_DEHK"] == 0)
    w[k]["joins_titratable_DEHK"] = 1
    out["a join said to hold without Arg and Tyr"] = (w, s, j)
    w, s, j = fresh()
    k = next(i for i, v in enumerate(w) if v["n_waters_near"] == 0)
    w[k]["n_waters_near"] = 1
    out["a deposited water added to the surroundings of a candidate"] = (w, s, j)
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
    k = next(i for i, v in enumerate(s) if v["n_firm"] == 0 and v["n_joins"] >= 1)
    s[k]["n_firm"] = 1
    out["a site given a firm join"] = (w, s, j)

    w, s, j = fresh()
    k = next(i for i, v in enumerate(w) if abs(num(v["dist_carbon"]) - R_CARBON) > 0.5)
    w[k]["dist_carbon"] = f"{num(w[k]['dist_carbon']) + 0.01:.3f}"
    out["a carbon distance changed by 0.01 A (the 3 A contact stays as it is)"] = (w, s, j)

    def js(name, f):
        w, s, j = fresh()
        f(j)
        out["wires.json: " + name] = (w, s, j)

    def bump(path, by):
        def f(j):
            x = j
            for k in path[:-1]:
                x = x[k]
            x[path[-1]] = round(x[path[-1]] + by, 2)
        return f

    js("five more joining candidates", bump(("rates", "pooled", CAND, "all", "counts", 3), 5))
    js("the random rate lowered", bump(("rates", "pooled", RND, "all", "counts", 3), -20))
    js("the same-surroundings rate lowered", bump(("rates", "pooled", RNS, "all", "counts", 3), -60))
    js("the middle 95% of the same-surroundings row narrowed", bump(("rates", "pooled", RNS, ARM, "mid95_joins", 1), -3))
    js("fewer joining deposited waters in one structure", bump(("rates", "by_structure", IDS[2], DEP, "all", "counts", 3), -30))
    js("fewer joining real waters at grid points", bump(("rates", "pooled", GRID, ARM, "counts", 3), -30))
    js("more joining new placed waters outside the candidate sites", bump(("rates", "pooled", NEW, "all", "counts", 3), 100))
    js("a row of the table of controls changed", bump(("ladder", list(LADDER)[1], "all", "counts", 3), -60))
    js("the grid position made to look better", lambda j: (bump(("position", "matrix", 2, 2), 40)(j), bump(("position", "matrix", 2, 1), -40)(j)))
    js("a sensitivity cell changed", bump(("sensitivity", 0, "rows", RND, "all", 3), 20))
    js("the chance level of a site count lowered", lambda j: j["tables"]["sites"].__setitem__(RNS, [[0.5, 0, 2]] + j["tables"]["sites"][RNS][1:]))
    js("the shuffle within the same number of links lowered", bump(("tables", "sites", "shuffled within the same number of links", 0), -15))
    js("fewer groups joined by same-surroundings points", bump(("merged", "all five", RNS, 0), -100))
    js("a network number changed", lambda j: j["network"][IDS[0]].__setitem__("largest group", 100))
    js("residues without side-chain atoms hidden", lambda j: j["network"][IDS[3]].__setitem__("titratable residues without side-chain atoms in the model", 0))
    js("more density peaks among the joining waters", bump(("tables", "chemistry", JOIN, "on a density peak"), 10))
    js("more deposited waters next to a carbon", bump(("tables", "reference", "carbon within 3 A"), 200))
    js("two more candidates next to a carbon in the chemistry table", bump(("tables", "chemistry", "all candidate waters", "carbon within 3 A"), 2))
    js("the grid position made to look better for tiers C and D", bump(("position", "same class by own tier", "C or D", 1), 15))
    js("a random rate by own tier lowered", bump(("tables", "by_tier", "own tier A or B", RNS, 3), -20))
    js("fewer random points next to a carbon", bump(("tables", "surroundings", RND, "all", 1), -800))
    js("real waters at grid points given fewer waters around them", bump(("tables", "surroundings", GRID, "all", 4), 900))
    js("more firm joins among the candidates", bump(("tables", "tests", CAND, ARM, "joins", 6), 10))
    js("fewer firm joins among the real waters at grid points", bump(("tables", "tests", GRID, "all", "joins", 6), -100))
    js("fewer firm joins among the same-surroundings points", bump(("tables", "tests", RNS, "all", "joins", 6), -30))
    js("the joins of real waters with no water nearby lowered", bump(("tables", "by_nearby_waters", GRID, "all", 0, 1), -60))
    js("fewer Arg among the linked residues", bump(("tables", "residue_types", ARM, "residues", "Arg"), -8))
    w, s, j = fresh()
    md = render_md(w, s, j)
    k = f"**{j['rates']['pooled'][CAND]['all']['counts'][3]} of "
    assert md.count(k) >= 1
    out["wires.md: the headline count changed"] = (w, s, j, md.replace(k, f"**{j['rates']['pooled'][CAND]['all']['counts'][3] + 30} of ", 1))
    w, s, j = fresh()
    md = render_md(w, s, j)
    k = "The candidates are inside that range"
    out["wires.md: the candidates said to be above the same-surroundings range"] = (w, s, j, md.replace(k, "The candidates are above that range", 1) if k in md else md + "x")
    w, s, j = fresh()
    pml = {p: pml_text(p, w) for p in IDS}
    row = next(v for v in w if v["structure"] == IDS[1] and v["class"] == JOIN)
    pml[IDS[1]] = pml[IDS[1]].replace(f"{row['resnum']}+", "", 1) if f"{row['resnum']}+" in pml[IDS[1]] else pml[IDS[1]].replace(f"+{row['resnum']}", "", 1)
    assert pml[IDS[1]] != pml_text(IDS[1], w)
    out["a PyMOL script without one joining water"] = (w, s, j, None, pml)
    w, s, j = fresh()
    pml = {p: pml_text(p, w) for p in IDS}
    pml[IDS[3]] = pml[IDS[3]].replace(f"titr_atoms or (deposited and resn HOH), {R_LINK}", "titr_atoms or (deposited and resn HOH), 4.0")
    assert pml[IDS[3]] != pml_text(IDS[3], w)
    out["a PyMOL script that draws links up to 4.0 A"] = (w, s, j, None, pml)
    w, s, j = fresh()
    pml = {p: pml_text(p, w) for p in IDS}
    k = "# Selections. joins: joins 2+ groups."
    assert pml[IDS[2]].count(k) == 1
    pml[IDS[2]] = pml[IDS[2]].replace(k, "# joins = joins 2+ groups; joins_titr = the groups hold titratable residues; joins_arm = membrane-arm core")
    out["a PyMOL script with a comment line that PyMOL runs as a command (the defect of the first version)"] = (w, s, j, None, pml)
    return out


def cmd_check(a):
    F = prepare(a)
    res = run_checks(a, a.out, F)
    for k, (name, ok, detail) in enumerate(res):
        print(f"{k + 1:2d} [{'ok' if ok else 'FAIL'}] {name}" + (f" - {detail}" if detail else ""), flush=True)
    good = all(ok for _, ok, _ in res)
    hd = {side: headline(side) for side in ("inside", "below", "above")}
    ok_h = (where(5.0, 4.0, 6.0), where(3.9, 4.0, 6.0), where(6.1, 4.0, 6.0)) == ("inside", "below", "above") and len({h[0] for h in hd.values()}) == 3 \
        and "below" in hd["below"][0] and "above" in hd["above"][0] and "no more" in hd["inside"][1] and "fewer" in hd["below"][1] and "hold more" in hd["above"][1] and len({h[1] for h in hd.values()}) == 3 \
        and headline("below", old=True) == headline("above", old=True)
    print(f"   [{'ok' if ok_h else 'FAIL'}] the short answer's second point has its own first sentence for a rate inside, below and above the range of the same-surroundings "
          "points, and says 'more linking positions' only above it and 'fewer' only below it [made-up numbers]", flush=True)
    good = good and ok_h
    fs = F["second"][IDS[0]]["fill_self"]
    ok_f = bool(fs) and all(got == exp for got, exp in fs.values())
    print(f"   [{'ok' if ok_f else 'FAIL'}] the empty-place rule on the first same-surroundings draw of {IDS[0]} with one point given back [made-up cases, result/expected] - "
          + ("no place to build the cases on" if not fs else "; ".join(f"{k} {got}/{exp}" for k, (got, exp) in fs.items())), flush=True)
    good = good and ok_f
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
        # lines 7 and 8 also test the method, not only a file: the second route run with another setting has to disagree
        for what, kw in ((f"the second route classifying the random points at {R_LINK - 0.3:.1f} A", {"r_random": R_LINK - 0.3}),
                         ("the second route calling a carbon within 3.5 A a contact", {"r_carbon": 3.5})):
            failed = [k + 1 for k, (_, ok, _) in enumerate(run_checks(a, a.out, dict(F, second=second(a, F["G"], **kw)))) if not ok]
            fired.update(failed)
            print(f"[{'caught' if failed else 'NOT CAUGHT'}] {what} - by line {', '.join(map(str, failed)) or '-'}", flush=True)
            good &= bool(failed)
        # the chemistry table is recounted with the second route's carbon contacts: one contact flipped there has to show in line 7
        flip = copy.deepcopy({p: {k: v for k, v in F["second"][p].items() if k == "carbon"} for p in IDS})
        flip[IDS[0]]["carbon"][0] = 1 - flip[IDS[0]]["carbon"][0]
        failed = [k + 1 for k, (_, ok, _) in enumerate(run_checks(a, a.out, dict(F, second={p: {**F["second"][p], **flip[p]} for p in IDS}))) if not ok]
        fired.update(failed)
        print(f"[{'caught' if 7 in failed else 'NOT CAUGHT'}] the second route with the carbon contact of one candidate flipped (line 7 has to see it in the chemistry table) - "
              f"by line {', '.join(map(str, failed)) or '-'}", flush=True)
        good &= 7 in failed
        quiet = [k + 1 for k in range(len(lines)) if k + 1 not in fired]
        print("lines that no broken copy sets off: " + (", ".join(map(str, quiet)) if quiet else "none"))
        good &= not quiet
    print("PASS" if good else "FAIL")
    raise SystemExit(0 if good else 1)


def cmd_figure(a):
    """one joining site in one structure, drawn with PyMOL: the candidate, what it links and the residues around it"""
    W, S, J = read_out(a.out)
    nj = {x["site"]: x["n_joins"] for x in S}
    top = sorted((w for w in W if w["arm_core"] and w["firm_titratable"] == 1),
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
    for f in os.listdir(a.out):
        if f.startswith("example_") and f.endswith(".png"):
            os.remove(os.path.join(a.out, f))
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
    ap.add_argument("--list-name", default="", help="the list's name in the pages and file headers (default: --list)")
    ap.add_argument("--list-note", default="", help="a paragraph about the list, printed under the page's first paragraph")
    a = ap.parse_args()
    NAMES.update(list=a.list_name or a.list, candidates=a.candidates.rstrip("/"), wires=a.out.rstrip("/"), cand_rel=os.path.relpath(a.candidates, a.out), note=a.list_note)
    {"run": cmd_run, "check": cmd_check, "figure": cmd_figure}[a.cmd](a)
