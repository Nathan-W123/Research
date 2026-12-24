#!/usr/bin/env python3
"""Which breaks of the membrane arm's network the new waters of 7R44's list close.

The network of bovine 7R44 (titratable side chains and deposited waters, linked within 3.5 A) falls into many groups in
the membrane arm. The better-resolved 9SMI shows waters that 7R44's model lacks; carried into 7R44 they join some of
these groups. This script counts how many of those joins the new waters of 7R44's list make, and how many random
cavity points with the same surroundings make. Nothing is defined here: the sets are those of scripts/where.py, the
network and the random points those of scripts/wires.py, the carry that of scripts/xstruct.py.

  core group     a group of 7R44's network that holds a titratable residue of the membrane-arm core (ND1-ND6, ND4L)
  W9             9SMI's waters carried into 7R44: the fit holds, no non-water atom of 7R44 within 2.0 A,
                 more than 2.4 A from every deposited water of 7R44
  target pair    two core groups that lie in one group once W9 is added
  break          the core groups merged along the target pairs fall into clusters; a cluster of k groups is k-1 breaks
  closed         a set of points closes a target pair if the two core groups lie in one group once the set is added;
                 breaks closed = core groups minus the groups left when they are merged along the closed target pairs
  all merges     core groups minus the core groups left once the set is added; precision = breaks closed / all merges
  like points    random new cavity points with the region and surroundings of a set's points, one per point, 2.4 A apart

  python scripts/bridges.py run   -> results_cionly/bridges/ (bridges.json, bridges.md, pairs.csv, clusters.csv, bridges_7R44.pdb, bridges_7R44.pml)

compute() makes every count and writes nothing; render() makes the page from what compute() returns; files() makes the six texts.
The numbers fixed before any water of the list was added to the network are in GATE: the run stops if one of them is not reproduced.
"""
import argparse
import heapq
import json
import os
import sys
from collections import Counter

import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import missed as MZ  # noqa: E402
import where as WH  # noqa: E402
import wires as W  # noqa: E402
import xstruct as X  # noqa: E402
from evaluate import MATCH_R  # noqa: E402
from followup import MIN_SEP  # noqa: E402

N_DRAWS = 20  # draws of like points for each scored set
ALLNEW, TIER_AB, CONF = "all new waters", "new waters of tiers A and B", "confirmed new waters"
SETS = (ALLNEW, TIER_AB, CONF)
TAG = {ALLNEW: 23, TIER_AB: 29, CONF: 31}  # one stream of random numbers for each scored set (where.py uses 7, 11, 13, 17 and 19, missed.py 3 and 7)
N_PICK = 1000         # random sets of 9SMI's cavity waters, each as large as the set the list finds
SEED_PICK = 20261224  # their seed: the one of the run that E4's range was read from
BIG = 5               # a large group holds this many titratable residues or more
BIN = 20.0            # A: bins along the arm
LOW, HIGH = 2.5, 97.5  # percentiles of the random sets that E4 names
E4_POINTS = 14.0      # E4, per water: the two shares found lie within this many points
SIZE = (26, 36)       # the size forecast: breaks closed by all new waters
SIDE = ("above every draw", "below every draw", "inside the draws' range")
KLASS = ("needed", "in a group that joins core groups, not needed alone", "other")
ROWS = ("points", "all merges", "breaks closed", "breaks closed in reach", "pairs joined", "target pairs closed", "precision")
# the numbers fixed before any water of the list was added to the network; the run stops if one is not reproduced
GATE = {"groups": 1841, "groups that hold a titratable residue": 1573, "core groups": 234, "W9": 2720, "W9 in a cavity": 1142,
        "target pairs": 182, "groups in a target pair": 96, "breaks": 68, "clusters": 28, "breaks closed by the cavity waters alone": 33,
        "target pairs closed by the cavity waters alone": 51, "classes of W9": [109, 1224, 1387], "classes of the cavity waters": [49, 555, 538],
        "control, breaks closed": [35, 34, 36, 38, 31, 35, 32, 36, 32, 35], "control, all merges": [57, 58, 58, 57, 54, 60, 57, 64, 54, 62],
        "core groups of the reference's own model": 146}
CHAIN = {"1": "9SMI water of a cluster that is needed: without it a target pair comes apart (9SMI's position, carried into 7R44)",
         "2": "other 9SMI water in the group of a cluster (9SMI's position, carried into 7R44)",
         "3": "new water of the list on a way between two core groups, confirmed in 9SMI",
         "4": "new water of the list on a way between two core groups, not confirmed"}
COLOR = {"1": "magenta", "2": "cyan", "3": "orange", "4": "yellow"}  # not red: PyMOL draws deposited water oxygens red
OBJ = "bridges"
PAIR_COLS = ("group_a", "group_b", "residues_a", "residues_b", "subunits_a", "subunits_b", "cluster", "in_9SMI", "fewest_9SMI_waters", "closed_by_list",
             "closed_by_confirmed", "like_draws_that_close_it", "list_waters_on_a_way")
CLUSTER_COLS = ("cluster", "groups", "breaks", "core_residues", "subunits", "axis_min", "axis_max", "waters_9SMI", "in_reach", "closed_by_list", "like_mean", "like_lowest",
                "like_highest", "closed_by_confirmed", "like_confirmed_mean", "like_confirmed_lowest", "like_confirmed_highest")


# ----------------------------------------------------------------------------- the network and the points added to it
class Core:
    """the core groups of one model's network (wires.Net), and what a set of added points does to them"""

    def __init__(self, P, r=W.R_LINK):
        self.P, self.T = P, W.titratable(P, W.TITR)
        self.net = W.Net(self.T, P["wx"], r)
        self.nR, self.n0, self.arm = self.net.nR, self.net.nR + self.net.nW, self.T["arm"]
        lr = self.net.lab[:self.nR]
        ids = np.unique(lr[self.arm])                                         # the core groups, by their label in the network
        of = {int(g): k for k, g in enumerate(ids)}
        self.n = len(ids)
        self.group = np.array([of.get(int(g), -1) for g in lr])               # per titratable residue: its core group, or -1
        self.first = np.array([np.flatnonzero(self.group == k)[0] for k in range(self.n)])  # one residue of each core group
        self.target = self.reach = None                                       # the core groups after W9, and after its cavity waters alone

    def edges(self, pts):
        """the links of the network with the points pts added, by the rule of wires.Net.merged: every point links to the
        nodes within r and to the other points within r. Returns (I, J, nodes); the points are the last nodes"""
        pts = np.asarray(pts, float).reshape(-1, 3)
        I, J = list(self.net.I), list(self.net.J)
        if len(pts):
            for c, L in enumerate(self.net.links(pts)):
                for n, _, _ in L:
                    I.append(self.n0 + c), J.append(n)
            for x, y in cKDTree(pts).query_pairs(self.net.r):
                I.append(self.n0 + x), J.append(self.n0 + y)
        return np.array(I, int), np.array(J, int), self.n0 + len(pts)

    @staticmethod
    def parts(E, keep=None):
        """the group of every node. keep: the added points that stay (bool); the others lose their links"""
        I, J, n = E
        if keep is not None:
            alive = np.ones(n, bool)
            alive[n - len(keep):] = keep
            e = alive[I] & alive[J]
            I, J = I[e], J[e]
        return W.parts(n, I, J)

    def labels(self, pts):
        return self.parts(self.edges(pts))

    def count(self, lab):
        """what a larger network (the group of every node) does to the core groups"""
        c = lab[self.first]
        left = lambda *keys: len(set(zip(*(k.tolist() for k in keys))))               # noqa: E731  groups left when the core groups are merged along the pairs that share every key
        pairs = lambda *keys: sum(v * (v - 1) // 2 for v in Counter(zip(*(k.tolist() for k in keys))).values())  # noqa: E731
        size = np.bincount(lab[:self.nR])                                             # titratable residues in each group
        t = {"all merges": self.n - left(c), "pairs joined": pairs(c), "core residues in large groups": int((size[lab[:self.nR]] >= BIG)[self.arm].sum())}
        if self.target is not None:
            t.update({"breaks closed": self.n - left(c, self.target), "breaks closed in reach": self.n - left(c, self.reach), "target pairs closed": pairs(c, self.target)})
        return t

    def large(self, lab):
        """per titratable residue: does it lie in a group of BIG or more titratable residues"""
        return np.bincount(lab[:self.nR])[lab[:self.nR]] >= BIG


def like_points(K, S, pts, tag, n):
    """n draws of random new cavity points with the region and the surroundings (wires.FEAT) of the points pts, one per point, 2.4 A apart;
    with each draw the places it could not fill"""
    El = S["El"]
    quota = W.quotas(El, W.in_arm(K.P, pts), W.surroundings(K.P, pts), W.FEAT)
    out = []
    for j in range(n):
        k, _, empty = W.draw(El, quota, np.random.default_rng([S["seed"], j, tag]))
        out.append((El["xyz"][k], int(empty)))
    return out


def arm_axis(A, nd):
    """first principal axis of the C-alpha atoms of the seven core chains, pointing from ND1 to ND5; zero at the lowest core C-alpha"""
    ca = A["ca"][np.concatenate([A["chains"][c] for c in sorted(nd)])]
    c = ca.mean(0)
    u = np.linalg.svd(ca - c, full_matrices=False)[2][0]
    cen = {n: A["ca"][A["chains"][ch]].mean(0) for ch, n in nd.items()}
    if (cen["ND5"] - cen["ND1"]) @ u < 0:
        u = -u
    pr = (ca - c) @ u
    return {"c": c, "u": u, "zero": float(pr.min()), "length": float(pr.max() - pr.min())}


def ways(K, E):
    """the network as a graph of whole groups: every group of the model is one node, every added point one node (after the groups)"""
    I, J, n = E
    nG = int(K.net.lab.max()) + 1
    adj = [set() for _ in range(nG + n - K.n0)]
    for x, y in zip(I.tolist(), J.tolist()):
        if x < K.n0 and y < K.n0:
            continue
        x, y = (int(K.net.lab[v]) if v < K.n0 else nG + v - K.n0 for v in (x, y))
        adj[x].add(y), adj[y].add(x)
    return [sorted(s) for s in adj], nG


def cheapest(G, src, key):
    """from the group src to every node: the way with the fewest added points on it; among those the smallest sum of the points' keys,
    then the smallest keys in order. A group on the way costs nothing. Returns per node (points, sum of keys, the keys in order)"""
    adj, nG = G
    best, done, heap = {src: (0, 0, ())}, set(), [((0, 0, ()), src)]
    while heap:
        d, v = heapq.heappop(heap)
        if v in done:
            continue
        done.add(v)
        for u in adj[v]:
            if u in done:
                continue
            nd = (d[0] + 1, d[1] + key[u - nG], tuple(sorted(d[2] + (key[u - nG],)))) if u >= nG else d
            if u not in best or nd < best[u]:
                best[u] = nd
                heapq.heappush(heap, (nd, u))
    return best


def gate(name, got, want=None):
    want = GATE[name] if want is None else want
    if got != want:
        raise ValueError(f"not reproduced: {name} is {got}, fixed in advance as {want}")
    return got


# ----------------------------------------------------------------------------- every count of the page
def compute(a, D=None, S=None, n_draws=N_DRAWS, n_pick=N_PICK, gates=True):
    """every count of the page (J) and the rows of the files (tables). Writes nothing. gates: stop if a number fixed in advance is not reproduced"""
    D = WH.load(a) if D is None else D
    S = WH.sets(a, D) if S is None else S
    chk = gate if gates else (lambda name, got, want=None: got)
    P = D["P"]
    K = Core(P)
    net, T, arm, nR = K.net, K.T, K.arm, K.nR
    E0 = K.edges(np.zeros((0, 3)))
    lab0 = K.parts(E0)
    groups = {"groups": chk("groups", int(len(np.unique(lab0)))), "groups that hold a titratable residue": chk("groups that hold a titratable residue", int(len(np.unique(lab0[:nR])))),
              "core groups": chk("core groups", int(K.n)), "titratable residues": int(nR), "titratable residues of the core": int(arm.sum()), "deposited waters": int(net.nW)}

    # W9: 9SMI's waters carried into 7R44, as where.sets carries them
    A, B = D["A"], D["B"]
    m_ba, _ = X.match_chains(B, A)
    ok, d_own, _, out, fitted = X.carry(B, A, m_ba, B["water"])
    w9 = np.flatnonzero(ok & (d_own > MIN_SEP))
    internal = np.zeros(len(out), bool)
    internal[fitted] = cKDTree(D["L"]["xyz"]).query(out[fitted])[0] <= X.G_INT
    cav = internal[w9]                                   # over W9: in a cavity of 7R44
    if not (np.array_equal(w9[cav], S["only"]) and np.array_equal(out[w9[cav]], S["only_xyz"])):
        raise ValueError("the cavity waters of W9 are not the 9SMI-only waters of where.sets")
    x9 = out[w9]
    found = np.zeros(len(w9), bool)                      # over W9: a cavity water with a water of the list within 1 A
    found[np.flatnonzero(cav)[S["only_found"]]] = True
    chk("W9", int(len(w9))), chk("W9 in a cavity", int(cav.sum()))
    E9 = K.edges(x9)
    lab9 = K.parts(E9)
    K.target, K.reach = lab9[K.first], K.parts(E9, cav)[K.first]
    t9, t_cav = K.count(lab9), K.count(K.parts(E9, cav))
    if t9["all merges"] != net.merged(x9, arm)[2]:
        raise ValueError("W9: the core groups left differ from wires.Net.merged")
    size9 = Counter(K.target.tolist())
    cl_lab = sorted(g for g, v in size9.items() if v >= 2)   # the groups of the network with W9 that hold two or more core groups
    targets = {"pairs": chk("target pairs", t9["pairs joined"]), "groups": chk("groups in a target pair", int(sum(size9[g] for g in cl_lab))),
               "breaks": chk("breaks", t9["all merges"]), "clusters": chk("clusters", len(cl_lab)),
               "cavity waters alone": {"breaks": chk("breaks closed by the cavity waters alone", t_cav["all merges"]),
                                       "pairs": chk("target pairs closed by the cavity waters alone", t_cav["pairs joined"])}}
    if (t9["breaks closed"], t_cav["breaks closed"], t_cav["breaks closed in reach"]) != (targets["breaks"], targets["cavity waters alone"]["breaks"], targets["cavity waters alone"]["breaks"]):
        raise ValueError("the breaks closed by W9 are not its merges")

    # the arm's axis; one position for each titratable residue (the mean of its N and O atoms)
    ax = arm_axis(A, P["nd"])
    at = (T["xyz"] - ax["c"]) @ ax["u"] - ax["zero"]
    pos = np.bincount(T["res"], weights=at, minlength=nR) / np.bincount(T["res"], minlength=nR)
    b_lo = int(np.floor(pos[arm].min() / BIN))
    bin_of = np.floor(pos / BIN).astype(int) - b_lo
    n_bin = int(bin_of[arm].max()) + 1
    by_bin = lambda m: [int(v) for v in np.bincount(bin_of[arm & m], minlength=n_bin)]  # noqa: E731
    sub = np.array([P["nd"].get(lb.split(":")[0], "") for lb in T["label"]])            # ND name of a core residue
    name = lambda r: f"{sub[r]}:{T['label'][r].split(':')[1]}"                            # noqa: E731

    # each W9 water: needed, in a group that joins core groups, other
    in_join = np.isin(lab9[K.n0:], cl_lab)
    needed = np.zeros(len(w9), bool)
    for k in np.flatnonzero(in_join):
        keep = np.ones(len(w9), bool)
        keep[k] = False
        needed[k] = K.count(K.parts(E9, keep))["pairs joined"] < targets["pairs"]
    klass = np.where(needed, 0, np.where(in_join, 1, 2))
    classes = {"W9": chk("classes of W9", [int((klass == c).sum()) for c in range(3)]), "cavity waters": chk("classes of the cavity waters", [int(((klass == c) & cav).sum()) for c in range(3)]),
               "found": [int(((klass == c) & found).sum()) for c in range(3)]}

    # the choice among 9SMI's cavity waters: those the list finds against random sets of the same number
    rng, idx_cav, n_found = np.random.default_rng(SEED_PICK), np.flatnonzero(cav), int(found.sum())
    picks = []
    for _ in range(n_pick):
        keep = np.zeros(len(w9), bool)
        keep[rng.choice(idx_cav, n_found, replace=False)] = True
        picks.append(K.count(K.parts(E9, keep))["breaks closed"])
    kf = np.unique(S["only_k"][S["only_found"]])
    choice = {"cavity waters": int(cav.sum()), "found": n_found, "breaks closed by the found waters": K.count(K.parts(E9, found))["breaks closed"],
              "random sets": {"n": n_pick, "seed": SEED_PICK, "breaks closed": picks, "mean": float(np.mean(picks)), "low": float(np.percentile(picks, LOW)), "high": float(np.percentile(picks, HIGH))},
              "waters of the list that find them": int(len(kf)), "breaks closed by those waters of the list": K.count(K.labels(S["xyz"][kf]))["breaks closed"]}

    # the control's level with the map page's own draws, before any draw of this page
    ctl = [K.count(K.labels(d_["xyz"])) for d_ in S["like"]]
    control = {"breaks closed": chk("control, breaks closed", [t["breaks closed"] for t in ctl]), "all merges": chk("control, all merges", [t["all merges"] for t in ctl])}

    # the three scored sets, each against its own draws of like points
    new, conf = S["new"], S["new"] & (S["state"] == 0)
    member = {ALLNEW: new, TIER_AB: new & np.isin(np.asarray(S["tier"]), ["A", "B"]), CONF: conf}
    sets, lab_set, lab_like, pts_like = {}, {}, [], []
    for name_ in SETS:
        pts = S["xyz"][member[name_]]
        lab_set[name_] = K.labels(pts)
        own = {"points": int(len(pts)), **K.count(lab_set[name_])}
        if own["all merges"] != net.merged(pts, arm)[2]:
            raise ValueError(f"{name_}: the core groups left differ from wires.Net.merged")
        rows, empty = [], []
        for q, e in like_points(K, S, pts, TAG[name_], n_draws):
            lab = K.labels(q)
            rows.append({"points": int(len(q)), **K.count(lab)})
            empty.append(e)
            if name_ == ALLNEW:
                lab_like.append(lab), pts_like.append(q)
        sets[name_] = {"tag": TAG[name_], "list": own, "like": rows, "places_left_empty": empty}

    # confirmed points only: the confirmed new waters against each like draw's own confirmed points
    lab_like_conf, like_conf = [], []
    for q in pts_like:
        q = q[S["carry"](q)[0] == 0]
        lab_like_conf.append(K.labels(q))
        like_conf.append({"points": int(len(q)), **K.count(lab_like_conf[-1])})
    confirmed_only = {"list": sets[CONF]["list"], "like": like_conf}

    # made after the expectations: the core's titratable residues in large groups, whole arm and along it
    K9 = Core(WH.view(os.path.join(a.ref_dir, f"{a.ref_name}.pdb")))
    lab_ref = K9.labels(np.zeros((0, 3)))
    networks = {a.target: {"core groups": K.n, "titratable residues of the core": int(arm.sum()), "core residues in large groups": K.count(lab0)["core residues in large groups"]},
                f"{a.target} with W9": {"core groups": K.n - t9["all merges"], "titratable residues of the core": int(arm.sum()), "core residues in large groups": t9["core residues in large groups"]},
                f"{a.ref_name}, its own model": {"core groups": chk("core groups of the reference's own model", int(K9.n)), "titratable residues of the core": int(K9.arm.sum()),
                                                 "core residues in large groups": K9.count(lab_ref)["core residues in large groups"], "titratable residues": int(K9.nR), "waters": int(K9.net.nW)}}
    along = {"bin": BIN, "from": [float(BIN * (b_lo + b)) for b in range(n_bin)], "core residues": by_bin(np.ones(nR, bool)), a.target: by_bin(K.large(lab0)),
             f"{a.target} with W9": by_bin(K.large(lab9)), ALLNEW: by_bin(K.large(lab_set[ALLNEW])), "like": [by_bin(K.large(lab)) for lab in lab_like]}

    # the clusters: the core groups that W9 joins, numbered along the axis
    core_res = [np.flatnonzero((K.group == g) & arm) for g in range(K.n)]
    g_pos = np.array([pos[r].mean() for r in core_res])
    g_num = np.empty(K.n, int)
    g_num[np.argsort(g_pos, kind="stable")] = np.arange(1, K.n + 1)                      # the core groups numbered along the axis
    members = {c: np.flatnonzero(K.target == c) for c in cl_lab}
    atoms = lambda gs: at[np.isin(T["res"], np.concatenate([core_res[g] for g in gs]))]   # noqa: E731  the N and O atoms of the core residues of these groups, along the axis
    span = {c: (float(atoms(m).min()), float(atoms(m).max())) for c, m in members.items()}
    cl_lab = sorted(cl_lab, key=lambda c: (span[c][0], int(g_num[members[c]].min())))
    cl_of = {c: n + 1 for n, c in enumerate(cl_lab)}
    nd_order = {n: k for k, n in enumerate(W.ND)}
    res_text = lambda gs: " ".join(name(r) for r in sorted(np.concatenate([core_res[g] for g in gs]).tolist(), key=lambda r: (nd_order[sub[r]], r)))  # noqa: E731  file order within a subunit
    subs = lambda gs: sorted({sub[r] for g in gs for r in core_res[g]}, key=nd_order.get)  # noqa: E731
    closed_in = lambda lab, m: int(len(m) - len(set(lab[K.first][m].tolist())))            # noqa: E731  breaks of one cluster closed in a larger network
    c_list, c_conf, c_cav = lab_set[ALLNEW], lab_set[CONF], K.parts(E9, cav)
    cl_rows = []
    for c in cl_lab:
        m = members[c]
        lk, lc = [closed_in(lab, m) for lab in lab_like], [closed_in(lab, m) for lab in lab_like_conf]
        cl_rows.append(dict(zip(CLUSTER_COLS, [cl_of[c], len(m), len(m) - 1, res_text(m), " ".join(subs(m)), f"{span[c][0]:.1f}", f"{span[c][1]:.1f}", int((lab9[K.n0:] == c).sum()),
                                               closed_in(c_cav, m), closed_in(c_list, m), f"{np.mean(lk):.2f}", min(lk), max(lk), closed_in(c_conf, m), f"{np.mean(lc):.2f}", min(lc), max(lc)])))
    by_sub = {}
    for n_ in W.ND:
        gs = [g for g in range(K.n) if n_ in subs([g])]
        cs = [c for c in cl_lab if n_ in subs(members[c])]
        lk = [sum(closed_in(lab, members[c]) for c in cs) for lab in lab_like]
        by_sub[n_] = {"core groups": len(gs), "in a cluster": int(sum(size9[K.target[g]] >= 2 for g in gs)), "clusters": len(cs), "breaks": int(sum(len(members[c]) - 1 for c in cs)),
                      "closed by the cavity waters alone": int(sum(closed_in(c_cav, members[c]) for c in cs)), "closed by all new waters": int(sum(closed_in(c_list, members[c]) for c in cs)),
                      "like": lk}
    one = [c for c in cl_lab if len(subs(members[c])) == 1]
    targets["clusters of one subunit"] = {"clusters": len(one), "breaks": int(sum(len(members[c]) - 1 for c in one))}
    targets["largest cluster"] = {"groups": int(max(len(m) for m in members.values())), "cluster": int(cl_of[max(cl_lab, key=lambda c: (len(members[c]), -cl_of[c]))])}
    targets["by_subunit"] = by_sub

    # the pairs: every two core groups that W9 joins or that all new waters join, with a way between them
    c9, cL, cC = K.target, c_list[K.first], c_conf[K.first]
    cK = [lab[K.first] for lab in lab_like]
    k_new = np.flatnonzero(new)
    G9, GL = ways(K, E9), ways(K, K.edges(S["xyz"][new]))
    rank = (k_new + 1).tolist()
    way9, wayL = {}, {}
    pr_rows, on_way = [], {}
    order = sorted(range(K.n), key=lambda g: int(g_num[g]))
    for i, g in enumerate(order):
        for h in order[i + 1:]:
            in9, inL = bool(c9[g] == c9[h]), bool(cL[g] == cL[h])
            if not (in9 or inL):
                continue
            lg, lh = int(net.lab[K.first[g]]), int(net.lab[K.first[h]])
            if in9 and g not in way9:
                way9[g] = cheapest(G9, lg, [0] * len(w9))
            if inL and g not in wayL:
                wayL[g] = cheapest(GL, lg, rank)
            on = wayL[g][lh][2] if inL else ()
            cl = cl_of[int(c9[g])] if in9 else ""
            for r in on:
                on_way.setdefault(r, cl if cl else 0)
                on_way[r] = on_way[r] or (cl if cl else 0)
            pr_rows.append(dict(zip(PAIR_COLS, [int(g_num[g]), int(g_num[h]), res_text([g]), res_text([h]), " ".join(subs([g])), " ".join(subs([h])), cl, int(in9),
                                                way9[g][lh][0] if in9 else "", int(inL), int(cC[g] == cC[h]), int(sum(c_[g] == c_[h] for c_ in cK)),
                                                " ".join(f"{r}:{S['tier'][r - 1]}:{int(conf[r - 1])}" for r in on)])))
    pr_rows.sort(key=lambda r: (r["cluster"] == "", r["cluster"] or 0, r["group_a"], r["group_b"]))
    if sum(r["in_9SMI"] for r in pr_rows) != targets["pairs"] or sum(r["closed_by_list"] for r in pr_rows) != sets[ALLNEW]["list"]["pairs joined"]:
        raise ValueError("the rows of the pairs do not add up to the pairs counted")
    waters_on = [len(r["list_waters_on_a_way"].split()) for r in pr_rows if r["closed_by_list"]]
    by_count = lambda v: {str(k): n_ for k, n_ in sorted(Counter(v).items())}  # noqa: E731  how many pairs have each count
    ways_ = {"pairs": len(pr_rows), "in 9SMI": targets["pairs"], "joined by all new waters": sets[ALLNEW]["list"]["pairs joined"],
             "in 9SMI and closed by all new waters": int(sum(r["in_9SMI"] and r["closed_by_list"] for r in pr_rows)),
             "fewest 9SMI waters": by_count(int(r["fewest_9SMI_waters"]) for r in pr_rows if r["in_9SMI"]),
             "list waters on a way": by_count(waters_on), "list waters on the ways": len(on_way), "of them confirmed": int(sum(conf[r - 1] for r in on_way)),
             "closed by the list, by like draws": by_count(r["like_draws_that_close_it"] for r in pr_rows if r["in_9SMI"] and r["closed_by_list"]),
             "not closed by the list, by like draws": by_count(r["like_draws_that_close_it"] for r in pr_rows if r["in_9SMI"] and not r["closed_by_list"])}

    # the viewer's rows: the W9 waters in the groups of the clusters, and the list's waters on the ways
    view = [("1" if needed[k] else "2", int(k) + 1, *map(float, x9[k]), 1.0, float(cl_of[int(lab9[K.n0 + k])])) for k in np.flatnonzero(in_join)]
    view += [("3" if conf[r - 1] else "4", int(r), *map(float, S["xyz"][r - 1]), float(S["score"][r - 1]), float(cl)) for r, cl in on_way.items()]
    J = {"target": a.target, "ref": a.ref_name, "seed": S["seed"], "titles": D["titles"],
         "settings": {"link": net.r, "on": MATCH_R, "beside": MIN_SEP, "clash": X.CLASH, "G_INT": X.G_INT, "residues": W.MAIN_SET, "draws": n_draws, "tags": dict(TAG), "matched_on": ["region"] + list(W.FEAT),
                      "random_sets": n_pick, "random_sets_seed": SEED_PICK, "large": BIG, "bin": BIN, "percentiles": [LOW, HIGH], "eligible_points": int(len(S["El"]["xyz"]))},
         "nd_chains": {n: c for c, n in sorted(P["nd"].items(), key=lambda t: t[1])}, "axis": {"length": round(ax["length"], 1)},
         "groups": groups, "networks": networks, "sizes": {"W9": int(len(w9)), "in a cavity": int(cav.sum()), "found by the list": n_found, "waters of the reference": int(len(out)),
                                                            "new": int(new.sum()), "confirmed": int(conf.sum()), "tiers A and B": int(member[TIER_AB].sum())},
         "targets": targets, "classes": classes, "choice": choice, "control": control, "sets": sets, "confirmed_only": confirmed_only, "along": along, "ways": ways_,
         "viewer": {c: int(sum(v[0] == c for v in view)) for c in CHAIN}, "example_cluster": int(targets["largest cluster"]["cluster"])}
    J["expectations"] = expectations(J)
    return J, {"pairs": pr_rows, "clusters": cl_rows, "viewer": sorted(view)}


# ----------------------------------------------------------------------------- reading the counts
def side(x, v):
    """where a value lies against the draws; a tie with the highest or the lowest draw is inside the range"""
    return SIDE[0] if x > max(v) else SIDE[1] if x < min(v) else SIDE[2]


def verdict(ok):
    return "holds" if ok else "does not hold"


def value(t, row):
    """one row of the tables of a scored set; precision = breaks closed / all merges"""
    if row == "precision":
        return t["breaks closed"] / t["all merges"] if t["all merges"] else float("nan")
    if row == "per 100 points":
        return 100.0 * t["breaks closed"] / t["points"] if t["points"] else float("nan")
    return t[row]


def against(s, row):
    """a set's value and the values of its draws"""
    return value(s["list"], row), [value(t, row) for t in s["like"]]


def share_found(J):
    """the cavity waters found by the list: among the needed ones, among the others (each as found, waters)"""
    c, f = J["classes"]["cavity waters"], J["classes"]["found"]
    return (f[0], c[0]), (f[1] + f[2], c[1] + c[2])


def expectations(J):
    """E1-E5 and the size forecast, judged as written before any water of the list was added to the network"""
    S, C, ch, T = J["sets"], J["confirmed_only"], J["choice"], J["targets"]
    part = lambda measure, forecast, x, v, ok: {"measure": measure, "forecast": forecast, "value": x, "draws": v, "side": side(x, v), "verdict": verdict(ok(side(x, v)))}  # noqa: E731
    b1, p1, b3, r3 = against(S[ALLNEW], "breaks closed"), against(S[ALLNEW], "precision"), against(C, "breaks closed"), against(C, "per 100 points")
    b5, p5 = against(S[TIER_AB], "breaks closed"), against(S[TIER_AB], "precision")
    x4, rs = ch["breaks closed by the found waters"], ch["random sets"]
    (fa, na), (fb, nb) = share_found(J)
    gap = abs(100.0 * fa / na - 100.0 * fb / nb)
    return {"E1": {"about": f"breaks closed by all {J['sizes']['new']:,} new waters, against like points",
                   "parts": [part("breaks closed", "inside the draws' range or below it (holds if not above every draw)", *b1, lambda s: s != SIDE[0])]},
            "E2": {"about": "precision of all new waters, against like points", "parts": [part("precision", "above every draw", *p1, lambda s: s == SIDE[0])]},
            "E3": {"about": f"the {J['sizes']['confirmed']:,} confirmed new waters alone, against each like draw's own confirmed points",
                   "parts": [part("breaks closed", "above every draw", *b3, lambda s: s == SIDE[0]), part("breaks closed per 100 confirmed points", "not above every draw", *r3, lambda s: s != SIDE[0])]},
            "E4": {"about": f"breaks closed by the {ch['found']:,} found {J['ref']}-only waters at {J['ref']}'s positions, against {rs['n']:,} random sets of {ch['found']:,} of the {ch['cavity waters']:,}",
                   "parts": [{"measure": "breaks closed", "forecast": f"inside the {LOW:g}th-{HIGH:g}th percentile range (ends included)", "value": x4, "range": [rs["low"], rs["high"]],
                              "verdict": verdict(rs["low"] <= x4 <= rs["high"])},
                             {"measure": "share found among the needed cavity waters against the share among the others", "forecast": f"within {E4_POINTS:g} points",
                              "value": [[fa, na], [fb, nb]], "points": round(gap, 4), "verdict": verdict(gap <= E4_POINTS)}]},
            "E5": {"about": "the new waters of tiers A and B, against like points drawn for them",
                   "parts": [part("breaks closed", "inside the draws' range", *b5, lambda s: s == SIDE[2]), part("precision", "above every draw", *p5, lambda s: s == SIDE[0])]},
            "size": {"about": f"all new waters close {SIZE[0]}-{SIZE[1]} of the {T['breaks']} breaks", "value": b1[0], "inside": bool(SIZE[0] <= b1[0] <= SIZE[1])}}


# ----------------------------------------------------------------------------- the page and the files
MORE = {SIDE[0]: "more of these breaks than like points in every draw", SIDE[1]: "fewer of these breaks than like points in every draw",
        SIDE[2]: "as many of these breaks as like points do (inside the draws' range)"}
SHARE = {SIDE[0]: "a larger share of their merges are breaks that 9SMI closes than in every draw of like points",
         SIDE[1]: "a smaller share of their merges are breaks that 9SMI closes than in every draw of like points",
         SIDE[2]: "the share of their merges that are breaks 9SMI closes is inside the range of the like points' draws"}
RATE = {"precision": "{:.3f}", "per 100 points": "{:.2f}"}  # how a rate is printed; a count is printed whole


def mean_rng(v, f="{:,.1f}", ends="{:,}"):
    """mean of the draws with their lowest and highest"""
    return f"{f.format(float(np.mean(v)))} ({ends.format(min(v))}-{ends.format(max(v))})"


def share(a, b):
    return f"{a:,} of {b:,} ({WH.pct(a, b):.1f}%)"


def cells(s, row):
    """one row of a set against its draws: the set's value, the draws' mean with the lowest and highest, the word"""
    x, v = against(s, row)
    f = RATE.get(row)
    own = f"{s['list']['breaks closed']:,} of {s['list']['all merges']:,} ({f.format(x)})" if row == "precision" else f.format(x) if f else f"{x:,}"
    return own, mean_rng(v, f, f) if f else mean_rng(v), side(x, v)


def held(s, row):
    own, like, word = cells(s, row)
    return f"{own} against {like}: {word}"


def beyond(s):
    """breaks closed beyond those in reach of the cavity waters: the set's count and its draws'"""
    d = lambda t: t["breaks closed"] - t["breaks closed in reach"]  # noqa: E731
    return d(s["list"]), [d(t) for t in s["like"]]


def row_names(J):
    """the rows of Table 2 in the page's words"""
    T = J["targets"]
    return {"points": "points", "all merges": "all merges (core groups fewer)", "breaks closed": f"breaks closed (of {T['breaks']:,})",
            "breaks closed in reach": f"breaks closed among the {T['cavity waters alone']['breaks']:,} in reach", "pairs joined": "pairs of core groups joined",
            "target pairs closed": f"target pairs closed (of {T['pairs']:,})", "precision": "precision: breaks closed of all merges"}


def intro(J):
    t, ref, G, Z, T, S, C = J["target"], J["ref"], J["groups"], J["sizes"], J["targets"], J["sets"], J["confirmed_only"]
    a = S[ALLNEW]
    return (f"Made by `scripts/bridges.py run`. The network of bovine {t} (2.40 A; titratable side chains and deposited waters, linked within {J['settings']['link']} A) falls into "
            f"{G['core groups']:,} groups in the membrane-arm core. The waters of {ref} (the same enzyme at 2.01 A), carried into {t}, join {T['groups']:,} of these groups into "
            f"{T['clusters']:,} clusters: {T['breaks']:,} breaks closed. The question was whether the {Z['new']:,} new waters of {t}'s list close these breaks, and whether they close more of them "
            f"than random free cavity points with the same surroundings (like points). They close {a['list']['breaks closed']:,} of the {T['breaks']:,}; like points close "
            f"{mean_rng(against(a, 'breaks closed')[1])}, so the list's count is {side(*against(a, 'breaks closed'))}. Of the list's {a['list']['all merges']:,} merges, {a['list']['breaks closed']:,} are breaks "
            f"that {ref} closes (precision {value(a['list'], 'precision'):.3f}); like points reach {mean_rng(against(a, 'precision')[1], RATE['precision'], RATE['precision'])}: "
            f"{side(*against(a, 'precision'))}. The {Z['confirmed']:,} confirmed new waters alone close {C['list']['breaks closed']:,}; the confirmed points of the like draws close "
            f"{mean_rng(against(C, 'breaks closed')[1])}: {side(*against(C, 'breaks closed'))}. Nothing was tuned on this page; the expectations near the end were written before any water of the list "
            "was added to the network.")


def lead(J):
    t, ref, G, Z, T, S, C, ch, n = J["target"], J["ref"], J["groups"], J["sizes"], J["targets"], J["sets"], J["confirmed_only"], J["choice"], J["settings"]["draws"]
    a, ab, cf, rs, cav = S[ALLNEW], S[TIER_AB], S[CONF], ch["random sets"], T["cavity waters alone"]
    (fa, na), (fb, nb) = share_found(J)
    return [f"- **The target, made without the list:** {t}'s network has {G['core groups']:,} core groups. The {Z['W9']:,} carried waters of {ref} (W9) join {T['groups']:,} of them into {T['clusters']:,} clusters: "
            f"{T['pairs']:,} target pairs, {T['breaks']:,} breaks. The {Z['in a cavity']:,} of them that lie in a cavity of {t} close {cav['breaks']:,} of the {T['breaks']:,} alone ({cav['pairs']:,} pairs); "
            f"for the other {T['breaks'] - cav['breaks']:,}, {ref}'s way runs through a water outside the cavities, where the list places no water.",
            f"- **All {Z['new']:,} new waters** (E1, E2; like points: mean of {n} draws with the lowest and highest): breaks closed {held(a, 'breaks closed')}. All merges {held(a, 'all merges')}. "
            f"Precision {held(a, 'precision')}.",
            f"- **The {ab['list']['points']:,} new waters of tiers A and B** (E5), against like points drawn for them: breaks closed {held(ab, 'breaks closed')}. Precision {held(ab, 'precision')}.",
            f"- **The {cf['list']['points']:,} confirmed new waters** (E3), against the confirmed points of the like draws of all new waters ({mean_rng(against(C, 'points')[1])} points a draw): "
            f"breaks closed {held(C, 'breaks closed')}; per 100 confirmed points {held(C, 'per 100 points')}. Against like points drawn for the confirmed waters themselves, {cf['list']['points']:,} a draw "
            f"(not among the expectations): breaks closed {held(cf, 'breaks closed')}; all merges {held(cf, 'all merges')}; precision {held(cf, 'precision')}.",
            f"- **Which of {ref}'s cavity waters the list has** (E4): the {ch['found']:,} that the list finds close {ch['breaks closed by the found waters']:,} breaks at {ref}'s positions; "
            f"random sets of {ch['found']:,} of the {ch['cavity waters']:,} close {rs['mean']:.1f} ({LOW:g}th-{HIGH:g}th percentile {rs['low']:g}-{rs['high']:g}). "
            f"The list finds {share(fa, na)} of the needed cavity waters and {share(fb, nb)} of the others.",
            f"- **So:** the list's new waters close {MORE[side(*against(a, 'breaks closed'))]}, and {SHARE[side(*against(a, 'precision'))]}. "
            f"Like points close {mean_rng(against(a, 'breaks closed')[1])} of the {T['breaks']:,} breaks, so a break closed by the list does not show that the water is there. "
            "A closed break is a statement about distances in two models; the page does not show that protons move along any of these links."]


def verdict_rows(J):
    """the rows of the expectations table"""
    E, n, rs = J["expectations"], J["settings"]["draws"], J["choice"]["random sets"]
    out = []
    for k, e in E.items():
        if k == "size":
            continue
        for p in e["parts"]:
            if "draws" in p:
                f = RATE["precision"] if p["measure"] == "precision" else RATE["per 100 points"] if "per 100" in p["measure"] else None
                val = f.format(p["value"]) if f else f"{p['value']:,}"
                drw = (mean_rng(p["draws"], f, f) if f else mean_rng(p["draws"])) + f"; the value is above {sum(p['value'] > d for d in p['draws'])} of the {n} draws"
                word = p["side"]
            elif "range" in p:
                val, drw = f"{p['value']:,}", f"mean {rs['mean']:.1f}, {LOW:g}th-{HIGH:g}th percentile {p['range'][0]:g}-{p['range'][1]:g}"
                word = "inside that range" if p["range"][0] <= p["value"] <= p["range"][1] else "outside that range"
            else:
                (fa, na), (fb, nb) = p["value"]
                val, drw, word = f"{share(fa, na)} against {share(fb, nb)}", "", f"{p['points']:.1f} points apart"
            out.append(f"| {k} | {e['about']} | {p['measure']} | {p['forecast']} | {val} | {drw} | {word} | {p['verdict']} |")
    return out


def render(J, tables):
    t, ref, G, N, Z, T, S, C, ch, cls, AL, E, st, WY = (J[k] for k in ("target", "ref", "groups", "networks", "sizes", "targets", "sets", "confirmed_only", "choice", "classes", "along", "expectations", "settings", "ways"))
    n, cav, rs, a = st["draws"], T["cavity waters alone"], ch["random sets"], S[ALLNEW]
    big = lambda x: share(x["core residues in large groups"], x["titratable residues of the core"])  # noqa: E731
    o = [f"# The breaks that {ref} closes in the membrane arm's network of {t}, and the list's new waters", "", intro(J), "",
         "## Short answer", "", *lead(J), "",
         "## Words", "",
         f"- **Network, group, core group:** the titratable side chains ({st['residues']}; {G['titratable residues']:,}) and the deposited waters ({G['deposited waters']:,}) of {t}, linked when two of their "
         f"N or O atoms lie within {st['link']} A (the wire page's network). A *group* is a connected part ({G['groups']:,} groups; {G['groups that hold a titratable residue']:,} hold a titratable residue). "
         f"A *core group* holds a titratable residue of the membrane-arm core, the seven ND subunits ({G['core groups']:,} groups; {G['titratable residues of the core']:,} such residues).",
         f"- **W9:** the waters of {ref}'s model carried into {t} (the local fit of `xstruct.py`, as on the map page) and kept when the fit holds, no non-water atom of {t} lies within {st['clash']:.1f} A "
         f"and every deposited water of {t} is more than {st['beside']} A away: {Z['W9']:,} of {ref}'s {Z['waters of the reference']:,} waters. *Cavity waters*: the {Z['in a cavity']:,} of them within "
         f"{st['G_INT']} A of a cavity grid point of {t} (the map page's {ref}-only waters); the list *finds* {Z['found by the list']:,} of them (a water of the list within {st['on']:g} A).",
         f"- **Adding points:** the points of a set are added to the network together. Each links to the residues and waters within {st['link']} A and to the other points of the set within {st['link']} A.",
         f"- **Target pair, cluster, break:** a *target pair* is two core groups that lie in one group once W9 is added ({T['pairs']:,} pairs among {T['groups']:,} groups). Merged along the target pairs "
         f"these groups fall into {T['clusters']:,} *clusters*; a cluster of k groups is k-1 *breaks* ({T['breaks']:,}). A set of points *closes* a target pair if the two groups lie in one group once the set "
         f"is added. *Breaks closed* by a set: {G['core groups']:,} minus the groups left when the core groups are merged along the target pairs it closes. *In reach*: the {cav['breaks']:,} breaks that the "
         "cavity waters close alone.",
         f"- **All merges, precision:** *all merges* of a set: {G['core groups']:,} minus the core groups left once the set is added, whether {ref} joins them or not. *Precision*: breaks closed / all merges.",
         f"- **The list, new water, confirmed:** as on the map page (`results_cionly/where`). The list is the published water list of {t}; tiers A to D are bands of its score. A *new water* is a water of the list "
         f"more than {st['beside']} A from every deposited water ({Z['new']:,}). *Confirmed*: a new water with a {ref} water within {st['on']:g} A after it is carried into {ref} ({Z['confirmed']:,}).",
         f"- **Like points** of a set: random new cavity points (on the 0.5 A grid, {st['beside']} A from every atom of the model, more than {st['beside']} A from every deposited water; {st['eligible_points']:,} "
         f"such points), one for each point of the set, {st['beside']} A apart, each in the region and with the surroundings of the point whose place it takes (the wire page's rule: the number of N and O atoms "
         f"within 3.5 A, a carbon within 3 A or not, an N or O atom within 3 A or not, the number of deposited waters within 3.5 A). {n} draws for each set. They are free cavity points, not points without a water.",
         "- **Above every draw, below every draw, inside the draws' range:** a value is *above every draw* if it is greater than the highest draw, *below every draw* if it is less than the lowest, "
         "otherwise *inside the draws' range*; a tie with the highest or the lowest draw is inside.",
         "- **Needed water:** a W9 water without which at least one target pair comes apart, the other W9 waters staying in place.", "",
         "## Table 1. The networks and the target (no water of the list)", "",
         f"| network | waters in it | core groups | core residues in groups of {st['large']} or more titratable residues |", "|---|---|---|---|",
         f"| {t} | {G['deposited waters']:,} deposited | {N[t]['core groups']:,} | {big(N[t])} |",
         f"| {t} with W9 | {G['deposited waters']:,} deposited and {Z['W9']:,} carried from {ref} | {N[f'{t} with W9']['core groups']:,} | {big(N[f'{t} with W9'])} |",
         f"| {ref}, its own model (its own residues and waters) | {N[f'{ref}, its own model']['waters']:,} | {N[f'{ref}, its own model']['core groups']:,} | {big(N[f'{ref}, its own model'])} |", "",
         f"W9 leaves {N[f'{t} with W9']['core groups']:,} of the {G['core groups']:,} core groups: {T['breaks']:,} breaks closed, {T['pairs']:,} target pairs among {T['groups']:,} groups in {T['clusters']:,} clusters "
         f"(Table 6). The cavity waters alone close {cav['breaks']:,} of the {T['breaks']:,} breaks ({cav['pairs']:,} of the {T['pairs']:,} pairs). {T['clusters of one subunit']['clusters']:,} of the "
         f"{T['clusters']:,} clusters hold core residues of one subunit only ({T['clusters of one subunit']['breaks']:,} breaks); the largest cluster (number {T['largest cluster']['cluster']}) joins "
         f"{T['largest cluster']['groups']:,} groups. By subunit:", "",
         "| subunit | core groups | of them in a cluster | clusters | their breaks | in reach | closed by all new waters | closed by like points | |", "|---|---|---|---|---|---|---|---|---|"]
    for k, v in T["by_subunit"].items():
        o.append(f"| {k} | {v['core groups']:,} | {v['in a cluster']:,} | {v['clusters']:,} | {v['breaks']:,} | {v['closed by the cavity waters alone']:,} | {v['closed by all new waters']:,} | "
                 f"{mean_rng(v['like'])} | {side(v['closed by all new waters'], v['like'])} |")
    lb = row_names(J)
    emp = lambda s: WH.rng(s["places_left_empty"], "{:,}")  # noqa: E731
    o += ["", "A core group counts for every subunit it holds a core residue of, and a cluster for every subunit of its groups, so the rows add to more than the totals. "
          f"Like points: those of all new waters, mean of {n} draws with the lowest and highest.", "",
          "## Table 2. Three sets of the list's new waters, each against its own like points", "",
          f"| | all new waters | their like points | | tiers A and B | their like points | | confirmed new waters | their like points | |", "|---|---|---|---|---|---|---|---|---|---|"]
    for row in ROWS:
        o.append(f"| {lb[row]} | " + " | ".join(" | ".join(cells(S[k], row)) for k in SETS) + " |")
    off = [f"{k}, {lb[row].split(' (')[0].split(':')[0]}: {cells(S[k], row)[2]}" for k in SETS for row in ROWS[1:] if cells(S[k], row)[2] != SIDE[2]]
    o += ["", f"Like points: mean of {n} draws with the lowest and highest draw; each set has its own draws, one point for each water of the set. Places a draw could not fill: "
          + ", ".join(f"{emp(S[k])} of {S[k]['list']['points']:,}" for k in SETS) + ". Pairs joined: every two core groups that end in one group, target pair or not. "
          + (f"Outside the draws' range: {'; '.join(off)}. " if off else "No value of the table lies outside the draws' range. ")
          + f"The table holds {len(SETS) * (len(ROWS) - 1)} comparisons beside the first row, and they are not independent; a value that is itself a like draw falls outside the range of {n} draws "
          f"2 times in {n + 1}.", "",
          "## Table 3. Confirmed points only", "",
          f"| | the {C['list']['points']:,} confirmed new waters | the confirmed points of each like draw of all new waters | |", "|---|---|---|---|"]
    for row, name_ in (("points", "confirmed points"), ("breaks closed", lb["breaks closed"]), ("per 100 points", "breaks closed per 100 confirmed points")):
        o.append(f"| {name_} | " + " | ".join(cells(C, row)) + " |")
    (fa, na), (fb, nb) = share_found(J)
    o += ["", f"A like draw's confirmed points are those of its points with a {ref} water within {st['on']:g} A after the carry into {ref}: the test the confirmed new waters passed. "
          f"They are fewer than the confirmed new waters, so the count and the rate are both given. Mean of {n} draws with the lowest and highest.", "",
          f"## Table 4. Which of {ref}'s cavity waters the list has", "",
          "| waters added to the network | waters | breaks closed |", "|---|---|---|",
          f"| cavity waters found by the list, at {ref}'s positions | {ch['found']:,} | {ch['breaks closed by the found waters']:,} |",
          f"| random sets of {ch['found']:,} of the {ch['cavity waters']:,} cavity waters, at {ref}'s positions ({rs['n']:,} sets) | {ch['found']:,} | mean {rs['mean']:.1f}; {LOW:g}th-{HIGH:g}th percentile "
          f"{rs['low']:g}-{rs['high']:g}; lowest-highest {min(rs['breaks closed']):,}-{max(rs['breaks closed']):,} |",
          f"| the list's waters that find them, at the list's own positions | {ch['waters of the list that find them']:,} | {ch['breaks closed by those waters of the list']:,} |", "",
          f"| a W9 water is | of all {Z['W9']:,} | of the {Z['in a cavity']:,} cavity waters | of these found by the list |", "|---|---|---|---|"]
    o += [f"| {k} | {cls['W9'][c]:,} | {cls['cavity waters'][c]:,} | {share(cls['found'][c], cls['cavity waters'][c])} |" for c, k in enumerate(KLASS)]
    o += ["", f"Needed against the rest: the list finds {share(fa, na)} of the needed cavity waters and {share(fb, nb)} of the others. The third row of the first table is a description: "
          f"the random sets are sets of {ref}'s positions, the list's waters lie up to {st['on']:g} A from them.", "",
          "## Table 5. Core residues in large groups (made after the expectations were written; a description, no verdict)", "",
          f"| network | core residues in groups of {st['large']} or more titratable residues | with the set's like points in its place | |", "|---|---|---|---|",
          f"| {t} | {big(N[t])} | | |", f"| {t} with W9 | {big(N[f'{t} with W9'])} | | |"]
    nc = G["titratable residues of the core"]
    for k in SETS:
        x, v = against(S[k], "core residues in large groups")
        o.append(f"| {t} with {'the ' if k != ALLNEW else ''}{k} | {share(x, nc)} | {mean_rng(v)} of {nc:,} | {side(x, v)} |")
    o += ["", f"By position along the arm (bins of {AL['bin']:g} A; the axis is the first principal axis of the C-alpha atoms of the seven ND subunits, from ND1 to ND5, zero at the lowest of these atoms; "
          "a residue stands at the mean of its titratable N and O atoms). Each cell: core residues in large groups of the bin's core residues.", "",
          "| along the arm (A) | " + " | ".join(f"{x:g} to {x + AL['bin']:g}" for x in AL["from"]) + " |", "|---|" + "---|" * len(AL["from"])]
    for name_, v in ((t, AL[t]), (f"{t} with W9", AL[f"{t} with W9"]), (f"{t} with all new waters", AL[ALLNEW])):
        o.append(f"| {name_} | " + " | ".join(f"{x:,} of {b:,}" for x, b in zip(v, AL["core residues"])) + " |")
    by_bin = list(zip(*AL["like"]))   # per bin: the draws
    o.append(f"| {t} with their like points ({n} draws) | " + " | ".join(f"{mean_rng(v)} of {b:,}" for v, b in zip(by_bin, AL["core residues"])) + " |")
    wb = Counter(side(x, v) for x, v in zip(AL[ALLNEW], by_bin))
    o += ["", f"All new waters against their like points, bin by bin: {', '.join(f'{k} in {wb[k]:,}' for k in SIDE)} of the {len(by_bin):,} bins."]
    o += ["", f"## Table 6. The {T['clusters']:,} clusters", "",
          f"| cluster | subunits | along the arm (A) | groups | breaks | in reach | W9 waters in its group | closed by all new waters | by their like points | closed by the confirmed new waters | "
          "by the like draws' confirmed points |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    w_all, w_conf = Counter(), Counter()
    tot = {k: 0 for k in ("groups", "breaks", "in_reach", "closed_by_list", "closed_by_confirmed")}
    for r in tables["clusters"]:
        o.append(f"| {r['cluster']} | {r['subunits']} | {float(r['axis_min']):.0f} to {float(r['axis_max']):.0f} | {r['groups']} | {r['breaks']} | {r['in_reach']} | {int(r['waters_9SMI']):,} | {r['closed_by_list']} | "
                 f"{float(r['like_mean']):.1f} ({r['like_lowest']}-{r['like_highest']}) | {r['closed_by_confirmed']} | "
                 f"{float(r['like_confirmed_mean']):.1f} ({r['like_confirmed_lowest']}-{r['like_confirmed_highest']}) |")
        w_all[side(int(r["closed_by_list"]), [int(r["like_lowest"]), int(r["like_highest"])])] += 1
        w_conf[side(int(r["closed_by_confirmed"]), [int(r["like_confirmed_lowest"]), int(r["like_confirmed_highest"])])] += 1
        for k in tot:
            tot[k] += int(r[k])
    full = sum(int(r["closed_by_list"]) == int(r["breaks"]) for r in tables["clusters"])
    none = sum(int(r["closed_by_list"]) == 0 for r in tables["clusters"])
    o += [f"| all | | | {tot['groups']:,} | {tot['breaks']:,} | {tot['in_reach']:,} | | {tot['closed_by_list']:,} | {mean_rng(against(a, 'breaks closed')[1])} | "
          f"{tot['closed_by_confirmed']:,} | {mean_rng(against(C, 'breaks closed')[1])} |", "",
          f"Clusters are numbered along the arm. Breaks closed of one cluster: its groups minus the groups left when they are merged along the target pairs the set closes. All new waters close every break of "
          f"{full:,} clusters and no break of {none:,}. Like points: mean of {n} draws with the lowest and highest. Cluster by cluster the count of all new waters is "
          f"{', '.join(f'{k} in {w_all[k]:,}' for k in SIDE)} of the {len(tables['clusters']):,} clusters; the count of the confirmed new waters {', '.join(f'{k} in {w_conf[k]:,}' for k in SIDE)}; "
          f"over all clusters: {side(*against(a, 'breaks closed'))} for all new waters, {side(*against(C, 'breaks closed'))} for the confirmed new waters. "
          "`clusters.csv` holds these rows with the core residues of each cluster (as `ND4:GLU123`). "
          f"`pairs.csv` has one row for each of the {WY['pairs']:,} pairs of core groups that W9 joins ({WY['in 9SMI']:,}) or that all new waters join ({WY['joined by all new waters']:,}; "
          f"{WY['in 9SMI and closed by all new waters']:,} are both): the fewest {ref} waters on a way between the two groups, how many of the {n} like draws close the pair, and the list's waters on one way with "
          f"the fewest of them, each as rank:tier:confirmed. `bridges_{t}.pdb` and `bridges_{t}.pml` show the {J['viewer']['1'] + J['viewer']['2']:,} W9 waters in the groups of the clusters "
          f"({J['viewer']['1']:,} of them needed) and the {WY['list waters on the ways']:,} waters of the list on these ways ({WY['of them confirmed']:,} confirmed) in PyMOL.", "",
          "## Written down before the run", "",
          "| | about | measure | forecast, as written | value | like points, or the random sets | | verdict |", "|---|---|---|---|---|---|---|---|", *verdict_rows(J)]
    parts = [(k, p) for k, e in E.items() if k != "size" for p in e["parts"]]
    lost = [f"{k} ({p['measure']}: forecast {p['forecast'].split(' (')[0]}, found {p['side']})" if "side" in p else f"{k} ({p['measure']})" for k, p in parts if p["verdict"] != "holds"]
    ctl = J["control"]
    cp = [b / m for b, m in zip(ctl["breaks closed"], ctl["all merges"])]
    o += ["", f"{sum(p['verdict'] == 'holds' for _, p in parts)} of the {len(parts)} forecasts hold" + (f"; not: {'; '.join(lost)}." if lost else ".")
          + f" Size forecast (not a verdict on the list): {E['size']['about']}. They close {E['size']['value']:,}: {'inside' if E['size']['inside'] else 'outside'} the forecast.", "",
          f"These lines were written after a pilot on the two deposited models and after the control's level was measured with the map page's {len(cp)} draws of like points (breaks closed "
          f"{min(ctl['breaks closed'])}-{max(ctl['breaks closed'])}, precision {min(cp):.2f}-{max(cp):.2f}), and before any water of the list was added to the network. "
          f"With {n} draws a like draw comes out *above every draw* of the others 1 time in {n + 1}. One merge can turn a verdict at the edge of the range.", "",
          "## Limits", "",
          f"- **One pair of structures, in two states of the enzyme.** {t} is \"{J['titles'][t]}\", {ref} is \"{J['titles'][ref]}\". A water or a link of one state need not exist in the other. "
          f"The targets are what {ref}'s waters join in {t}'s model.",
          f"- **A link is a distance** between N and O atoms ({st['link']} A). The models have no hydrogens, so a link is not a proven hydrogen bond.",
          "- **A closed break is geometry.** It says that waters at these positions would link two groups of residues. It does not show that protons move there, and the page names no proton path.",
          f"- **Random points close many of the same breaks.** Like points close {mean_rng(against(a, 'breaks closed')[1])} of the {T['breaks']:,} breaks, the list {a['list']['breaks closed']:,}. "
          f"Of the {WY['in 9SMI and closed by all new waters']:,} target pairs the list closes, {sum(v for k, v in WY['closed by the list, by like draws'].items() if int(k) > 0):,} are also closed by at least one of the "
          f"{n} like draws and {sum(v for k, v in WY['closed by the list, by like draws'].items() if 2 * int(k) >= n):,} by half of them or more. So a closed break is weak evidence that the water is there.",
          f"- **Reach.** The list places waters only at cavity grid points of {t}. The cavity waters alone close {cav['breaks']:,} of the {T['breaks']:,} breaks; the other {T['breaks'] - cav['breaks']:,} need a "
          f"{ref} water outside {t}'s cavities and are out of the list's reach by construction, unless cavity points join the same groups another way. Beyond the {cav['breaks']:,} the list closes "
          f"{beyond(a)[0]:,} breaks, like points {mean_rng(beyond(a)[1])} ({side(*beyond(a))}).",
          "- **No residue list from the literature was used.** The core is the seven ND subunits and the residues are all their Asp, Glu, His, Lys, Arg and Tyr. The page does not say which of them carry protons.", "",
          "## What the check covers", "", "The self-check is added in the next step.", ""]
    return "\n".join(o)


def pdb_text(J, tables):
    t = J["target"]
    o = [f"REMARK 999 The breaks that {J['ref']} closes in the membrane arm's network of {t}, and the list's waters on the ways (water_ab/scripts/bridges.py).",
         f"REMARK 999 Same coordinate frame as the deposited model {t}."]
    o += [f"REMARK 999 Chain {c}: {txt}." for c, txt in CHAIN.items()]
    o += ["REMARK 999 Chains 1, 2: residue number = the water's number among the W9 waters (the order of 9SMI's file), B = cluster number of clusters.csv.",
          "REMARK 999 Chains 3, 4: residue number = rank in the list, occupancy = the list's score, B = cluster number of a pair it helps to close (0: only pairs that 9SMI does not join)."]
    for n, (c, num, x, y, z, occ, b) in enumerate(tables["viewer"]):
        o.append(f"HETATM{n + 1:5d}  O   HOH {c}{num:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{b:6.2f}           O")
    return "\n".join(o + ["END", ""])


def pml_text(J):
    t, core, k = J["target"], "+".join(J["nd_chains"].values()), J["example_cluster"]
    o = [f"# PyMOL: the breaks that {J['ref']} closes in the membrane arm's network of {t}, and the list's waters on the ways. Run in this folder: pymol bridges_{t}.pml",
         "# the next line needs a network connection. Without one, comment it out and use the load line below it",
         f"fetch {t}, deposited, async=0", f"# or: load /your/path/{t}.pdb, deposited", f"load bridges_{t}.pdb, {OBJ}", f"hide everything, {OBJ}", f"show spheres, {OBJ}",
         f"set sphere_scale, 0.35, {OBJ}"]
    o += [f"color {COLOR[c]}, {OBJ} and chain {c}" for c in CHAIN]
    o += [f"# {c} ({COLOR[c]}) = {txt}" for c, txt in CHAIN.items()]
    o += [f"# always select with '{OBJ} and ...'. The B factor is the cluster number of clusters.csv (0 for a water of the list that only helps to close pairs 9SMI does not join)",
          f"select arm_core, deposited and chain {core}", "deselect",
          f"# one cluster, e.g. number {k}:  zoom {OBJ} and b > {k - 0.5} and b < {k + 0.5}, 12",
          f"# and what surrounds it:  show sticks, byres (deposited within 5 of ({OBJ} and b > {k - 0.5} and b < {k + 0.5}))",
          f"# the list's waters alone:  hide spheres, {OBJ} and chain 1+2",
          f"zoom {OBJ}", ""]
    return "\n".join(o)


def files(J, tables):
    t = J["target"]
    return {"bridges.json": json.dumps(J, indent=1) + "\n", "bridges.md": render(J, tables), "pairs.csv": WH.csv_text(PAIR_COLS, tables["pairs"]),
            "clusters.csv": WH.csv_text(CLUSTER_COLS, tables["clusters"]), f"bridges_{t}.pdb": pdb_text(J, tables), f"bridges_{t}.pml": pml_text(J)}


def cmd_run(a):
    J, tables = compute(a)
    F = files(J, tables)   # every text is made before a file is opened
    os.makedirs(a.out, exist_ok=True)
    for name, text in F.items():
        open(os.path.join(a.out, name), "w").write(text)
    print(F["bridges.md"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run"])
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
    ap.add_argument("--out", default="results_cionly/bridges")
    a = ap.parse_args()
    cmd_run(a)


if __name__ == "__main__":
    main()
