#!/usr/bin/env python3
"""Which breaks of the membrane arm's network the new waters of 7R44's list close.

The network of bovine 7R44 (titratable side chains and deposited waters, linked within 3.5 A) falls into many groups in
the membrane arm. The better-resolved 9SMI shows waters that 7R44's model lacks; carried into 7R44 they join some of
these groups. This script counts how many of those joins the new waters of 7R44's list make, and how many random
cavity points with the same surroundings make. Nothing is defined here: the sets are those of scripts/where.py, the
network and the random points those of scripts/wires.py, the carry that of scripts/xstruct.py.

  core group     a group of 7R44's network that holds a titratable residue of the membrane-arm core (ND1-ND6, ND4L)
  W9             9SMI's waters carried into 7R44: the fit holds, no non-water atom of 7R44 closer than 2.0 A,
                 more than 2.4 A from every deposited water of 7R44
  target pair    two core groups that lie in one group once W9 is added
  break          the core groups merged along the target pairs fall into clusters; a cluster of k groups is k-1 breaks
  closed         a set of points closes a target pair if the two core groups lie in one group once the set is added;
                 breaks closed = core groups minus the groups left when they are merged along the closed target pairs
  all merges     core groups minus the core groups left once the set is added; precision = breaks closed / all merges
  like points    random new cavity points with the region and surroundings of a set's points, one per point, 2.4 A apart

  python scripts/bridges.py run   -> results_cionly/bridges/ (bridges.json, bridges.md, pairs.csv, clusters.csv, bridges_7R44.pdb, bridges_7R44.pml)
  python scripts/bridges.py check [--tamper]   the self-check: the page counted again from the inputs with other code; with --tamper, on broken copies as well

compute() makes every count and writes nothing; render() makes the page from what compute() returns; files() makes the six texts.
The numbers fixed before any water of the list was added to the network are in GATE: the run stops if one of them is not reproduced.

After the first run (commit 491a1cb) and one independent review, a fix round added counts that the expectations do not name: other link distances, further draws of like
points, what the like points overlap, two stricter controls, the links between points, other sizes of a large group. after() makes them; they go under the key "after" of
bridges.json and change no count made before. The page marks them "made after the expectations" and gives them no verdict.

A second independent review counted the key "after" again (as it stands at commit 18078fc) and found no wrong number. The round after it added the levels that some
rates stood without: the three shares of Table 8 among all eligible points, the distances exactly at a limit, Table 9's like draws one by one, the confirmed rows under
a second carry (Table 10). after2() makes them; they go under the key "after2" and change no count made before. The page marks them "made after the second review".
"""
import argparse
import copy
import csv
import hashlib
import heapq
import io
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import zlib
from collections import Counter
from fractions import Fraction
from types import SimpleNamespace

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
# made after the expectations were written (the fix round after the review of the first run); nothing here enters a count made before
FIRST_RUN = "491a1cb"         # the commit of the first run, which the independent review counted again
DISTANCES = (3.2, 3.5, 3.8)   # A: the link distances of Table 7; the expectations name 3.5 only
N_MORE, TAG_MORE = 100, 37    # further draws of like points for all new waters, and their stream of random numbers
AWAY_LIST, AWAY_BOTH = "away from the list", "away from the list and from W9"  # the two stricter controls of Table 8
TAG_AWAY = {AWAY_LIST: 41, AWAY_BOTH: 43}   # their streams of random numbers
SIZES = (3, 4, 5, 6, 8, 10)   # titratable residues that make a group large, in Table 5's second table
WIDTH = (("1", 1, 1), ("2", 2, 2), ("3 or 4", 3, 4), ("5 or more", 5, None))  # Table 9: the target pairs by the fewest 9SMI waters on a way (label, from, to)
W9_APART = (MATCH_R, None)    # two other rules for W9: kept from this distance of a deposited water on; None: no such rule
SLIM = ("points", "all merges", "breaks closed")  # what is kept of a set's counts where the page prints no more
# made after the second independent review; nothing here enters a count made before
SECOND_RUN = "18078fc"        # the commit whose key "after" the second review counted again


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


def like_points(K, S, pts, tag, n, keys=W.FEAT):
    """n draws of random new cavity points with the region and the surroundings (wires.FEAT) of the points pts, one per point, 2.4 A apart;
    with each draw the places it could not fill. keys: the surroundings matched (all of them; fewer in a broken copy of the self-check)"""
    El = S["El"]
    quota = W.quotas(El, W.in_arm(K.P, pts), W.surroundings(K.P, pts), keys)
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


# ----------------------------------------------------------------------------- made after the expectations were written
# Added in the fix round after the independent review of the first run. These functions change no count made before: compute calls after() last and stores what it returns
# under the key "after". Nothing here was forecast; the page gives it no verdict.
def drawn(K, S, pts, tag, n, keys=W.FEAT, far_from=(), away=MATCH_R):
    """n draws of like points of the points pts, by the rule of like_points, from the stream of random numbers `tag`. far_from: sets of points that the draws keep away from: only
    eligible points more than MATCH_R (1 A) from every one of them are taken; the quotas stay those of pts. Returns the draws, each as (points, places not filled), and the number
    of eligible points the draws take from. away: a switch of the self-check (another distance in place of MATCH_R)"""
    El, seed_ = S["El"], S["seed"]
    free = np.ones(len(El["xyz"]), bool)
    for x in far_from:
        free &= cKDTree(x).query(El["xyz"])[0] > away
    region, feat = W.in_arm(K.P, pts), W.surroundings(K.P, pts)
    quota = [(m[free[m]], cand) for m, cand in W.quotas(El, region, feat, keys)]
    out = []
    for j in range(n):
        k, _, empty = W.draw(El, quota, np.random.default_rng([seed_, j, tag]))
        out.append((El["xyz"][k], int(empty)))
    return out, int(free.sum())


def scored(K, pts):
    """what a set of points does to the core groups of K, with the number of points"""
    return {"points": int(len(pts)), **K.count(K.labels(pts))}


def trim(t):
    return {k: t[k] for k in SLIM}


def linked(K, pts):
    """how a set of points is spread: the links between two of its points (within the link distance), and how many of its points link to a node of a core group"""
    core = np.zeros(int(K.net.lab.max()) + 1, bool)
    core[K.net.lab[K.first]] = True
    return {"links between points": int(len(cKDTree(pts).query_pairs(K.net.r))) if len(pts) else 0,
            "points linked to a core group": int(sum(any(core[K.net.lab[n]] for n, _, _ in L) for L in K.net.links(pts))) if len(pts) else 0}


def at_distance(c, r):
    """Table 7: everything defined again with the link distance r: the network, its core groups, the target that W9 makes, and what each set of points closes. The points are the
    same at every distance, and so are the random sets of cavity waters. Returns what the page prints, and every count of the sets (to hold against the counts made before).
    Two switches of the self-check, each a rule broken on purpose, come in c.sw: "target_r" (W9 added with the links of another distance) and "like_at" (other like points at a distance)"""
    K = Core(c.P, r)
    K.net.r = c.sw.get("target_r", r)
    E9 = K.edges(c.x9)
    K.net.r = r
    like = c.sw.get("like_at", {}).get(r, c.like)
    lab9, lab_cav = K.parts(E9), K.parts(E9, c.cav)
    K.target, K.reach = lab9[K.first], lab_cav[K.first]
    t9, t_cav = K.count(lab9), K.count(lab_cav)
    joined = [v for v in Counter(K.target.tolist()).values() if v >= 2]   # the clusters, by the number of their core groups
    full = {"sets": {k: {"list": scored(K, c.pts[k]), "like": [scored(K, q) for q in like[k]]} for k in SETS},
            "confirmed_only": {"list": scored(K, c.pts[CONF]), "like": [scored(K, q) for q in c.like_conf]}}
    sets_rng, cavity = getattr(c, "rng", None) or np.random.default_rng(c.pick_seed), np.flatnonzero(c.cav)
    got = []
    for _ in range(c.n_pick):
        some = np.zeros(len(c.x9), bool)
        some[sets_rng.choice(cavity, c.n_found, replace=False)] = True
        got.append(K.count(K.parts(E9, some))["breaks closed"])
    full["choice"] = {"breaks closed by the found waters": K.count(K.parts(E9, c.found))["breaks closed"], "random sets": {"n": c.n_pick, "breaks closed": got}}
    both = lambda s: {"list": trim(s["list"]), "like": [trim(t) for t in s["like"]]}   # noqa: E731
    page = {"core groups": int(K.n),
            "targets": {"pairs": t9["pairs joined"], "groups": int(sum(joined)), "breaks": t9["all merges"], "clusters": len(joined),
                        "cavity waters alone": {"breaks": t_cav["all merges"], "pairs": t_cav["pairs joined"]}},
            "sets": {k: both(full["sets"][k]) for k in (ALLNEW, TIER_AB)}, "confirmed_only": both(full["confirmed_only"]),
            "further": [trim(scored(K, q)) for q in c.more],
            "choice": {**full["choice"], "random sets": {**full["choice"]["random sets"], "lowest percentile": float(np.percentile(got, LOW)), "highest percentile": float(np.percentile(got, HIGH))}}}
    return page, full


def after(c):
    """every count made after the expectations were written: Tables 7 to 9 of the page and the rows and sentences it marks so. c: what compute has at hand.
    c.sw: switches of the self-check, each a rule broken on purpose (none: the page's rules). c.kept receives the points of the further draws and of the stricter controls"""
    K, S, P, sw = c.K, c.S, c.P, c.sw
    new_xyz = c.pts[ALLNEW]
    more, _ = drawn(K, S, new_xyz, sw.get("tag_more", TAG_MORE), c.n_more, c.keys)
    c.more = c.kept["further"] = [q for q, _ in more]
    if sw.get("redraw"):   # broken on purpose: other like points at every distance but the first one made
        sw["like_at"] = {r: {k: [q for q, _ in drawn(K, S, c.pts[k], TAG[k] + int(round(10 * r)), c.n_draws, c.keys)[0]] for k in SETS} for r in DISTANCES if r != K.net.r}
    if sw.get("one_stream"):   # broken on purpose: the random sets of cavity waters not drawn again from their seed at each distance
        c.rng = np.random.default_rng(c.pick_seed)

    # other link distances; at the distance of the expectations the counts made before must come out again
    distances = {}
    for r in DISTANCES:
        distances[f"{r:g}"], full = at_distance(c, r)
        if c.gates and r == K.net.r:
            was = {"sets": {k: {"list": c.sets[k]["list"], "like": c.sets[k]["like"]} for k in SETS}, "confirmed_only": c.confirmed_only,
                   "choice": {"breaks closed by the found waters": c.choice["breaks closed by the found waters"], "random sets": {"n": c.choice["random sets"]["n"], "breaks closed": c.choice["random sets"]["breaks closed"]}}}
            if full != was or distances[f"{r:g}"]["core groups"] != K.n or distances[f"{r:g}"]["targets"] != {k: c.targets[k] for k in distances[f"{r:g}"]["targets"]}:
                raise ValueError(f"the counts made again at {r:g} A are not the counts made before")

    # what the like points are: how many stand where the list or W9 has a water; the confirmed points of the like draws against the confirmed new waters
    t_new, t_w9, t_conf = cKDTree(new_xyz), cKDTree(c.x9), cKDTree(c.pts[CONF])
    within = (lambda d: d < MATCH_R) if sw.get("on_strict") else (lambda d: d <= MATCH_R)   # noqa: E731
    on = lambda tree, q: int(within(tree.query(q)[0]).sum()) if len(q) else 0   # noqa: E731
    overlap = {"like": [{"points": int(len(q)), "on a new water": on(t_new, q), "nearer than the spacing to a new water": int((t_new.query(q)[0] < sw.get("beside", MIN_SEP)).sum()), "on a W9 water": on(t_w9, q)}
                        for q in c.like[ALLNEW]],
               "new waters on a W9 water": on(t_w9, new_xyz),
               "confirmed points of the like draws": [{"points": int(len(q)), "on a confirmed new water": on(t_conf, q)} for q in c.like_conf]}

    # two stricter controls: like points of all new waters drawn only away from the list's new waters, and away from them and from W9
    controls = {}
    for name, far in ((AWAY_LIST, (new_xyz,)), (AWAY_BOTH, (new_xyz, c.x9))):
        draws, pool = drawn(K, S, new_xyz, sw.get("tag_away", TAG_AWAY)[name], c.n_draws, c.keys, far[:sw.get("masks", {}).get(name, len(far))], sw.get("away", MATCH_R))
        c.kept[name] = [q for q, _ in draws]
        controls[name] = {"tag": TAG_AWAY[name], "eligible points": pool, "like": [trim(scored(K, q)) for q, _ in draws], "places_left_empty": [e for _, e in draws]}

    # how the points of a set lie to each other, which the rule for like points does not match
    links = {k: {"list": linked(K, c.pts[k]), "like": [linked(K, q) for q in c.like[k]]} for k in SETS}

    # W9 waters off the cavity grid and near an atom
    d_list, d_new, d_atom = cKDTree(S["xyz"]).query(c.x9)[0], t_new.query(c.x9)[0], P["heavy"].query(c.x9)[0]
    off, tight = ~c.cav, d_atom < MIN_SEP
    reach = {"W9 outside the cavities": int(off.sum()), "with a water of the list on it": int((off & (d_list <= MATCH_R)).sum()), "with a new water of the list on it": int((off & (d_new <= MATCH_R)).sum()),
             "needed W9 outside the cavities": int((off & c.needed).sum()), "needed, with a water of the list on it": int((off & c.needed & (d_list <= MATCH_R)).sum()),
             "W9 nearer than the spacing to an atom": int(tight.sum()), "of them cavity waters": int((tight & c.cav).sum()), "of them needed": int((tight & c.needed).sum()),
             "new waters nearer than the spacing to an atom": int((P["heavy"].query(new_xyz)[0] < MIN_SEP - 1e-6).sum())}

    # other sizes of a large group
    big = lambda lab, k: int((np.bincount(lab[:K.nR])[lab[:K.nR]] >= k)[K.arm].sum())   # noqa: E731  core residues in groups of k or more titratable residues
    lab_like = {k: [K.labels(q) for q in c.like[k]] for k in SETS}
    large = {"sizes": list(SIZES), "model": [big(c.lab0, k) for k in SIZES], "with W9": [big(c.lab9, k) for k in SIZES],
             "sets": {k: {"list": [big(c.lab_set[k], s) for s in SIZES], "like": [[big(lab, s) for s in SIZES] for lab in lab_like[k]]} for k in SETS}}
    if c.gates and BIG in SIZES:
        i = SIZES.index(BIG)
        if any(large["sets"][k]["list"][i] != c.sets[k]["list"]["core residues in large groups"] or [v[i] for v in large["sets"][k]["like"]] != [t["core residues in large groups"] for t in c.sets[k]["like"]] for k in SETS):
            raise ValueError("the residues in large groups counted again are not the counts made before")

    # the clusters a set closes whole, and those it closes no break of
    left = lambda lab, m: len(set(lab[K.first][m].tolist()))   # noqa: E731  the groups left of one cluster
    whole = lambda lab: int(sum(left(lab, m) == 1 for m in c.members))   # noqa: E731
    none = lambda lab: int(sum(left(lab, m) == len(m) for m in c.members))   # noqa: E731
    clusters = {"every break closed": {"list": whole(c.lab_set[ALLNEW]), "like": [whole(lab) for lab in lab_like[ALLNEW]]},
                "no break closed": {"list": none(c.lab_set[ALLNEW]), "like": [none(lab) for lab in lab_like[ALLNEW]]}}

    # the list's waters on the named ways: on a way of a target pair, or only on ways of pairs that 9SMI does not join
    hit, miss = [r for r, cl in c.on_way.items() if cl], [r for r, cl in c.on_way.items() if not cl]
    on_ways = {"target pairs": {"waters": len(hit), "confirmed": int(sum(c.conf[r - 1] for r in hit))}, "other pairs only": {"waters": len(miss), "confirmed": int(sum(c.conf[r - 1] for r in miss))}}

    # the target pairs by the fewest 9SMI waters on a way between the two groups
    by_fewest = {}
    for label, lo, hi in WIDTH:
        rows = [r for r in c.pairs if r["in_9SMI"] and lo <= int(r["fewest_9SMI_waters"]) and (hi is None or int(r["fewest_9SMI_waters"]) <= hi)]
        by_fewest[label] = {"pairs": len(rows), "closed by all new waters": int(sum(r["closed_by_list"] for r in rows)), "closed, summed over the like draws": int(sum(r["like_draws_that_close_it"] for r in rows))}

    # the target under two other rules for W9
    rules = []
    for apart in W9_APART:
        keep = c.ok if apart is None else c.ok & (c.d_own > apart)
        t = K.count(K.labels(c.out[keep]))
        rules.append({"apart": apart, "waters": int(keep.sum()), "pairs": t["pairs joined"], "breaks": t["all merges"], "same pairs": bool(t["target pairs closed"] == t["pairs joined"] == c.targets["pairs"])})

    return {"settings": {"distances": list(DISTANCES), "further draws": c.n_more, "further tag": TAG_MORE, "away": MATCH_R, "away tags": dict(TAG_AWAY), "sizes": list(SIZES), "first run": FIRST_RUN},
            "distances": distances, "further": {"places_left_empty": [e for _, e in more]}, "overlap": overlap, "controls": controls, "links": links, "reach": reach, "large": large,
            "clusters": clusters, "on ways": on_ways, "found": {"waters of the list that find them, not new": int((~c.new[c.kf]).sum())}, "by fewest": by_fewest, "w9 rules": rules}


# ----------------------------------------------------------------------------- made after the second independent review
# Added in the round after the second review. These functions change no count made before: compute calls after2() after after() and stores what it returns under the key
# "after2". Nothing here was forecast; the page gives it no verdict.
def carry_two(a):
    """a second carry of points of the target into the reference, for Table 10: the carry that the self-check holds the map page's carry against (where.states3). Both files are
    read by where.py's second parser; a point is carried by the rigid fit of the C-alpha atoms within where.LOCAL_R2 of it (residues paired by chain letter and number, pairs
    further apart than where.FIT_CUT2 after the fit dropped once). Returns the function points -> state of each: 0 a water of the reference within 1 A of the carried point
    (confirmed), 1 one within 2.4 A, 2 none, 3 no fit or no room"""
    R, Rr = (WH.raw_atoms(os.path.join(d, f"{p}.pdb")) for d, p in ((a.ci_dir, a.target), (a.ref_dir, a.ref_name)))
    Xs = {"local": WH.local_setup(R, Rr), "trees": {"wat_ref": cKDTree(Rr["xyz"][Rr["water_O"]])}}
    return lambda q: WH.states3(Xs, np.asarray(q, float).reshape(-1, 3))[0] if len(q) else np.zeros(0, int)


def after2(c, AF):
    """every count made after the second independent review: the level of Table 8's shares among all eligible points, the distances exactly at a limit, Table 9's like draws one
    by one, the confirmed rows under a second carry (Table 10). c: what compute has at hand, as for after(); AF: what after() returned, which some counts here must add up to.
    c.sw: switches of the self-check, each a rule broken on purpose (none: the page's rules)"""
    K, S, sw = c.K, c.S, c.sw
    new_xyz, El = c.pts[ALLNEW], S["El"]["xyz"]
    t_new, t_w9 = cKDTree(new_xyz), cKDTree(c.x9)

    # the level of Table 8's three shares: the same three counts over all eligible points, the points that every like draw is taken from
    d_el, level_on = t_new.query(El)[0], sw.get("level_on", MATCH_R)
    levels = {"eligible points": int(len(El)), "on a new water": int((d_el <= level_on).sum()), "nearer than the spacing to a new water": int((d_el < MIN_SEP).sum()),
              "on a W9 water": int((t_w9.query(El)[0] <= level_on).sum())}

    # distances exactly at a limit: points at exactly MATCH_R from the nearest new water (they count as within it), links of exactly the link distance between two points
    # of a set (they count as links)
    tol = sw.get("tie_tol", 0.0)
    at = lambda d, r: np.abs(d - r) <= tol   # noqa: E731

    def tied(pts):
        if len(pts) < 2:
            return 0
        pr = cKDTree(pts).query_pairs(K.net.r, output_type="ndarray")
        return int(at(np.linalg.norm(pts[pr[:, 0]] - pts[pr[:, 1]], axis=1), K.net.r).sum())
    d_like = [t_new.query(q)[0] for q in c.like[ALLNEW]]
    ties = {"eligible points at the distance of a new water": int(at(d_el, MATCH_R).sum()),
            "like": [{"points": int(len(q)), "at the distance of a new water": int(at(d, MATCH_R).sum()), "closer than the distance to a new water": int((d < MATCH_R).sum())} for q, d in zip(c.like[ALLNEW], d_like)],
            "links at the link distance": {k: {"list": tied(c.pts[k]), "like": [tied(q) for q in c.like[k]]} for k in SETS}}
    if c.gates and [t["at the distance of a new water"] + t["closer than the distance to a new water"] for t in ties["like"]] != [t["on a new water"] for t in AF["overlap"]["like"]]:
        raise ValueError("the like points at 1 A from a new water and those closer do not add up to those within 1 A")

    # Table 9, the like draws one by one: the target pairs of each class that a draw closes
    group = {int(n): g for g, n in enumerate(c.g_num)}   # a core group by its number along the arm
    joins = lambda lab, r: lab[group[r["group_a"]]] == lab[group[r["group_b"]]]   # noqa: E731
    per_draw = {}
    for label, low, high in WIDTH:
        mine = [r for r in c.pairs if r["in_9SMI"] and low <= int(r["fewest_9SMI_waters"]) and (high is None or int(r["fewest_9SMI_waters"]) <= high)]
        per_draw[label] = {"closed by each like draw": [int(sum(joins(lab, r) for r in mine)) for lab in c.cK]}
        if c.gates and sum(per_draw[label]["closed by each like draw"]) != AF["by fewest"][label]["closed, summed over the like draws"]:
            raise ValueError(f"Table 9, {label}: the pairs closed draw by draw do not add up to the sum over the draws")
    if c.gates and [sum(v) for v in zip(*(p["closed by each like draw"] for p in per_draw.values()))] != [t["target pairs closed"] for t in c.sets[ALLNEW]["like"]]:
        raise ValueError("Table 9: the pairs a like draw closes, class by class, do not add up to its target pairs closed")

    # the confirmed rows under a second carry: the new waters it confirms, the points of each like draw it confirms, and what both close at each link distance
    off = np.array([sw.get("carry2_off", 0.0), 0.0, 0.0])
    s_new = c.carry2(new_xyz + off)
    pts2, like2 = new_xyz[s_new == 0], [q[c.carry2(q + off) == 0] for q in c.like[ALLNEW]]
    rows = {}
    for r in DISTANCES:
        Kr = K
        if r != K.net.r:   # the network, its core groups and the target of W9 again at this distance, as at_distance makes them
            Kr = Core(c.P, r)
            E9 = Kr.edges(c.x9)
            Kr.target, Kr.reach = Kr.parts(E9)[Kr.first], Kr.parts(E9, c.cav)[Kr.first]
        rows[f"{r:g}"] = {"list": trim(scored(Kr, pts2)), "like": [trim(scored(Kr, q)) for q in like2]}
    first = c.conf[c.new]   # over the new waters: confirmed by the map page's carry
    second = {"new waters confirmed by both carries": int((first & (s_new == 0)).sum()), "by the second carry only": int((~first & (s_new == 0)).sum()),
              "by the first carry only": int((first & (s_new != 0)).sum()), "distances": rows}
    return {"settings": {"second review": SECOND_RUN, "second carry": {"C-alpha atoms within": WH.LOCAL_R2, "pairs at least": WH.LOCAL_MIN2, "pairs dropped beyond": WH.FIT_CUT2, "room": WH.CLASH2}},
            "levels": levels, "ties": ties, "by fewest": per_draw, "second carry": second}


# ----------------------------------------------------------------------------- every count of the page
def compute(a, D=None, S=None, n_draws=N_DRAWS, n_pick=N_PICK, gates=True, r_link=W.R_LINK, w9_sep=MIN_SEP, w9_extra=None, arm_all=False, tags=None, like_keys=W.FEAT,
            pick_seed=SEED_PICK, list_xyz=None, found_seed=None, ties_above=False, kept=None, n_more=N_MORE, after_sw=None):
    """every count of the page (J) and the rows of the files (tables). Writes nothing. gates: stop if a number fixed in advance is not reproduced.
    The keywords after gates are switches of the self-check, each a rule broken on purpose (the defaults are the page's rules): r_link the link distance; w9_sep how far a W9 water
    must lie from every deposited water; w9_extra points counted among W9 that are not 9SMI's waters; arm_all every chain taken as membrane-arm core; tags and like_keys the random
    streams and the matched surroundings of the like points; pick_seed the seed of the random sets; list_xyz other positions in place of the list's; found_seed the found flags
    shuffled; ties_above a tie with the highest draw read as above. kept: a dict that receives the points of the like draws, of the further draws and of the stricter controls.
    n_more: the further draws of like points that after() makes (the counts made after the expectations; they are stored under the key "after" and enter no other count).
    after_sw: switches for after(), each a rule broken on purpose"""
    D = WH.load(a) if D is None else D
    S = WH.sets(a, D) if S is None else S
    kept = {} if kept is None else kept
    TIES["above"] = bool(ties_above)
    S = S if list_xyz is None else {**S, "xyz": np.asarray(list_xyz, float)}
    tags = dict(TAG) if tags is None else tags
    chk = gate if gates else (lambda name, got, want=None: got)
    P = D["P"]
    if arm_all:
        P = {**P, "nd": {c: P["nd"].get(c, W.ND[k % len(W.ND)]) for k, c in enumerate(dict.fromkeys(P["prot_chain"].tolist()))}}
    K = Core(P, r_link)
    net, T, arm, nR = K.net, K.T, K.arm, K.nR
    E0 = K.edges(np.zeros((0, 3)))
    lab0 = K.parts(E0)
    groups = {"groups": chk("groups", int(len(np.unique(lab0)))), "groups that hold a titratable residue": chk("groups that hold a titratable residue", int(len(np.unique(lab0[:nR])))),
              "core groups": chk("core groups", int(K.n)), "titratable residues": int(nR), "titratable residues of the core": int(arm.sum()), "deposited waters": int(net.nW)}

    # W9: 9SMI's waters carried into 7R44, as where.sets carries them
    A, B = D["A"], D["B"]
    m_ba, _ = X.match_chains(B, A)
    ok, d_own, _, out, fitted = X.carry(B, A, m_ba, B["water"])
    w9 = np.flatnonzero(ok & (d_own > w9_sep))
    internal = np.zeros(len(out), bool)
    internal[fitted] = cKDTree(D["L"]["xyz"]).query(out[fitted])[0] <= X.G_INT
    cav = internal[w9]                                   # over W9: in a cavity of 7R44
    if not (np.array_equal(w9[cav], S["only"]) and np.array_equal(out[w9[cav]], S["only_xyz"])):
        raise ValueError("the cavity waters of W9 are not the 9SMI-only waters of where.sets")
    x9 = out[w9]
    found = np.zeros(len(w9), bool)                      # over W9: a cavity water with a water of the list within 1 A
    found[np.flatnonzero(cav)[S["only_found"] if found_seed is None else np.random.default_rng(found_seed).permutation(S["only_found"])]] = True
    if w9_extra is not None:
        x9, w9 = np.vstack([x9, w9_extra]), np.r_[w9, np.full(len(w9_extra), -1)]
        cav, found = np.r_[cav, np.zeros(len(w9_extra), bool)], np.r_[found, np.zeros(len(w9_extra), bool)]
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
    rng, idx_cav, n_found = np.random.default_rng(pick_seed), np.flatnonzero(cav), int(found.sum())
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
        for q, e in like_points(K, S, pts, tags[name_], n_draws, like_keys):
            if kept is not None:
                kept.setdefault(name_, []).append(q)
            lab = K.labels(q)
            rows.append({"points": int(len(q)), **K.count(lab)})
            empty.append(e)
            if name_ == ALLNEW:
                lab_like.append(lab), pts_like.append(q)
        sets[name_] = {"tag": TAG[name_], "list": own, "like": rows, "places_left_empty": empty}

    # confirmed points only: the confirmed new waters against each like draw's own confirmed points
    lab_like_conf, like_conf, pts_like_conf = [], [], []
    for q in pts_like:
        st = S["carry"](q)[0]
        kept.setdefault("states", []).append(st)   # for the self-check: the state of every point of the draw, as the carry gave it
        q = q[st == 0]
        pts_like_conf.append(q)
        lab_like_conf.append(K.labels(q))
        like_conf.append({"points": int(len(q)), **K.count(lab_like_conf[-1])})
    confirmed_only = {"list": sets[CONF]["list"], "like": like_conf}

    # made after the expectations: the core's titratable residues in large groups, whole arm and along it
    K9 = Core(WH.view(os.path.join(a.ref_dir, f"{a.ref_name}.pdb")), r_link)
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
    # made after the expectations were written: counted last, from what is at hand, and stored under one key of its own
    at_hand = SimpleNamespace(P=P, K=K, S=S, keys=like_keys, gates=gates, n_draws=n_draws, n_more=n_more, n_pick=n_pick, pick_seed=pick_seed, x9=x9, cav=cav, found=found, needed=needed,
                              n_found=n_found, out=out, ok=ok, d_own=d_own, new=new, conf=conf, kf=kf, pts={k: S["xyz"][member[k]] for k in SETS}, like={k: kept[k][-n_draws:] for k in SETS},
                              like_conf=pts_like_conf, lab0=lab0, lab9=lab9, lab_set=lab_set, members=[members[m_] for m_ in cl_lab], on_way=on_way, pairs=pr_rows, sets=sets,
                              confirmed_only=confirmed_only, choice=choice, targets=targets, sw=dict(after_sw or {}), kept=kept)
    J["after"] = after(at_hand)
    # made after the second independent review: counted after everything else, and stored under a second key of its own
    at_hand.cK, at_hand.g_num, at_hand.carry2 = cK, g_num, S["carry2"] if "carry2" in S else carry_two(a)
    J["after2"] = after2(at_hand, J["after"])
    return J, {"pairs": pr_rows, "clusters": cl_rows, "viewer": sorted(view)}


# ----------------------------------------------------------------------------- reading the counts
TIES = {"above": False}  # compute's switch ties_above sets it for a broken copy of the self-check


def side(x, v):
    """where a value lies against the draws; a tie with the highest or the lowest draw is inside the range"""
    return SIDE[0] if x > max(v) or (TIES["above"] and x == max(v)) else SIDE[1] if x < min(v) else SIDE[2]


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
    gap = abs(100.0 * fa / na - 100.0 * fb / nb) if na and nb else None   # no needed cavity water, or no other one: that side has no share, and the forecast cannot hold
    return {"E1": {"about": f"breaks closed by all {J['sizes']['new']:,} new waters, against like points",
                   "parts": [part("breaks closed", "inside the draws' range or below it (holds if not above every draw)", *b1, lambda s: s != SIDE[0])]},
            "E2": {"about": "precision of all new waters, against like points", "parts": [part("precision", "above every draw", *p1, lambda s: s == SIDE[0])]},
            "E3": {"about": f"the {J['sizes']['confirmed']:,} confirmed new waters alone, against each like draw's own confirmed points",
                   "parts": [part("breaks closed", "above every draw", *b3, lambda s: s == SIDE[0]), part("breaks closed per 100 confirmed points", "not above every draw", *r3, lambda s: s != SIDE[0])]},
            "E4": {"about": f"breaks closed by the {ch['found']:,} found {J['ref']}-only waters at {J['ref']}'s positions, against {rs['n']:,} random sets of {ch['found']:,} of the {ch['cavity waters']:,}",
                   "parts": [{"measure": "breaks closed", "forecast": f"inside the {LOW:g}th-{HIGH:g}th percentile range (ends included)", "value": x4, "range": [rs["low"], rs["high"]],
                              "verdict": verdict(rs["low"] <= x4 <= rs["high"])},
                             {"measure": "share found among the needed cavity waters against the share among the others", "forecast": f"within {E4_POINTS:g} points",
                              "value": [[fa, na], [fb, nb]], "points": None if gap is None else round(gap, 4), "verdict": verdict(gap is not None and gap <= E4_POINTS)}]},
            "E5": {"about": "the new waters of tiers A and B, against like points drawn for them",
                   "parts": [part("breaks closed", "inside the draws' range", *b5, lambda s: s == SIDE[2]), part("precision", "above every draw", *p5, lambda s: s == SIDE[0])]},
            "size": {"about": f"all new waters close {SIZE[0]}-{SIZE[1]} of the {T['breaks']} breaks", "value": b1[0], "inside": bool(SIZE[0] <= b1[0] <= SIZE[1])}}


# ----------------------------------------------------------------------------- the page and the files
MORE = {SIDE[0]: "more of these breaks than like points in every draw", SIDE[1]: "fewer of these breaks than like points in every draw",
        SIDE[2]: "as many of these breaks as like points do (inside the draws' range)"}
PREC = {SIDE[0]: "At the distance of the expectations the list is more precise than like points in every draw, but the comparison is not like for like",
        SIDE[1]: "At the distance of the expectations the list is less precise than like points in every draw, but the comparison is not like for like",
        SIDE[2]: "Whether the list is more precise than like points is not settled either way, and the comparison is not like for like"}
RATE = {"precision": "{:.3f}", "per 100 points": "{:.2f}"}  # how a rate is printed; a count is printed whole
E_CELL = {(ALLNEW, "breaks closed"): "E1", (ALLNEW, "precision"): "E2", (TIER_AB, "breaks closed"): "E5", (TIER_AB, "precision"): "E5"}  # the cells of Table 2 that an expectation names
LATER = "made after the expectations were written; a description, no verdict"
LATER_B = "made after the second review; a description, no verdict"
HALF = Fraction(29, 4)   # the example of the rounding rule under Words
FEW = 2                  # Table 9's sentence: the target pairs that at most this many waters join
CONTROL = {AWAY_LIST: "like points more than {r:g} A from every new water of the list", AWAY_BOTH: "like points more than {r:g} A from every new water of the list and from every W9 water"}


def exact(x):
    """a whole number, or a rate that came from dividing two whole numbers, as an exact fraction"""
    if isinstance(x, Fraction):
        return x
    if isinstance(x, (int, np.integer)):
        return Fraction(int(x))
    return Fraction(float(x)).limit_denominator(10 ** 6)


def rounded(x, f="{:,.1f}"):
    """x printed by the format f ("{:,.1f}", "{:.3f}", "{:,}"): rounded from its exact value, a value exactly half-way goes up. The one rule for every mean, share and rate of the page"""
    if isinstance(x, float) and math.isnan(x):
        return "not defined"
    m = re.search(r"\.(\d+)f", f)
    nd = int(m.group(1)) if m else 0
    k = math.floor(exact(x) * 10 ** nd + Fraction(1, 2))
    sign, k = ("-", -k) if k < 0 else ("", k)
    return sign + (f"{k // 10 ** nd:,}" if "," in f else f"{k // 10 ** nd}") + (f".{k % 10 ** nd:0{nd}d}" if nd else "")


def mean_rng(v, f="{:,.1f}", ends="{:,}"):
    """mean of the draws with their lowest and highest; the mean comes from the exact sum (rounded)"""
    if any(isinstance(x, float) and math.isnan(x) for x in v):
        return "not defined"
    return f"{rounded(sum(map(exact, v)) / len(v), f)} ({rounded(min(v), ends)}-{rounded(max(v), ends)})"


def share(a, b):
    return f"{a:,} of {b:,} ({rounded(Fraction(100 * a, b), '{:.1f}') if b else 'not defined'}%)"


def pct(a, b):
    """a share in per cent, from two whole numbers"""
    return f"{rounded(Fraction(100 * a, b), '{:.1f}')}%" if b else "not defined"


def of_all(a, b):
    """a share of all free cavity points in words: two thirds when it is between 64 and 69 in a hundred, half between 48 and 52, otherwise the per cent"""
    return "two thirds" if 64 * b <= 100 * a <= 69 * b else "half" if 48 * b <= 100 * a <= 52 * b else pct(a, b)


def pct_rng(parts):
    """a share of every draw, given as (part, whole): the mean share in per cent with the lowest and highest"""
    v = [Fraction(100 * a, b) for a, b in parts]
    return f"{rounded(sum(v) / len(v), '{:.1f}')}% ({rounded(min(v), '{:.1f}')}-{rounded(max(v), '{:.1f}')}%)"


def among(x, v, long=False):
    """where a value lies among its draws, as a count and without a verdict: how many draws it is above, and how many it equals. For everything made after the expectations.
    long: for a sentence ("above 19 of the 20 draws and equal to 1"); otherwise for a cell ("above 19 of 20, equal to 1")"""
    up, eq = sum(x > d for d in v), sum(x == d for d in v)
    if long:
        return f"above {up} of the {len(v)} draws" + (f" and equal to {eq}" if eq else "")
    return f"above {up} of {len(v)}" + (f", equal to {eq}" if eq else "")


def split(x, v):
    """how many of the values v lie above x, equal it, lie below it"""
    return sum(d > x for d in v), sum(d == x for d in v), sum(d < x for d in v)


def cells(s, row):
    """one row of a set against its draws: the set's value, the draws' mean with the lowest and highest, the word"""
    x, v = against(s, row)
    f = RATE.get(row)
    own = f"{s['list']['breaks closed']:,} of {s['list']['all merges']:,} ({rounded(x, f)})" if row == "precision" else rounded(x, f) if f else f"{x:,}"
    return own, mean_rng(v, f, f) if f else mean_rng(v), side(x, v)


def held(s, row):
    own, like, word = cells(s, row)
    return f"{own} against {like}: {word}"


def told(s, row):
    """a set against its draws as a description: the value, the draws, and how many of the draws the value is above; no verdict word"""
    own, like, _ = cells(s, row)
    return f"{own} against {like} ({among(*against(s, row))})"


def beyond(s):
    """breaks closed beyond those that the cavity waters close alone: the set's count and its draws'"""
    d = lambda t: t["breaks closed"] - t["breaks closed in reach"]  # noqa: E731
    return d(s["list"]), [d(t) for t in s["like"]]


def further(d):
    """the further draws of like points at one link distance, against all new waters: how many lie above the list, equal it, lie below it; on breaks closed, then on precision"""
    own = d["sets"][ALLNEW]["list"]
    return split(own["breaks closed"], [t["breaks closed"] for t in d["further"]]), split(value(own, "precision"), [value(t, "precision") for t in d["further"]])


def spread(J, k, what="links between points"):
    """how the points of a set lie to each other: the list's count and its draws'"""
    L = J["after"]["links"][k]
    return L["list"][what], [t[what] for t in L["like"]]


def row_names(J):
    """the rows of Table 2 in the page's words"""
    T = J["targets"]
    return {"points": "points", "all merges": "all merges (core groups fewer)", "breaks closed": f"breaks closed (of {T['breaks']:,})",
            "breaks closed in reach": f"breaks closed among the {T['cavity waters alone']['breaks']:,} that the cavity waters close alone", "pairs joined": "pairs of core groups joined",
            "target pairs closed": f"target pairs closed (of {T['pairs']:,})", "precision": "precision: breaks closed of all merges"}


def outside(J):
    """Table 2 beside its first row: the comparisons of a value of the list with its draws, and those where the value is above every draw or below every draw"""
    lb = row_names(J)
    every = [(k, row) for k in SETS for row in ROWS[1:]]
    off = [f"{k}, {lb[row].split(' (')[0].split(':')[0]} ({among(*against(J['sets'][k], row))})" for k, row in every
           if against(J["sets"][k], row)[0] > max(against(J["sets"][k], row)[1]) or against(J["sets"][k], row)[0] < min(against(J["sets"][k], row)[1])]
    return len(every), off


def intro(J):
    """the lead: five short paragraphs"""
    t, ref, G, Z, T, S, C, st, AF = (J[k] for k in ("target", "ref", "groups", "sizes", "targets", "sets", "confirmed_only", "settings", "after"))
    a, n, DS, link, LV = S[ALLNEW], st["draws"], AF["distances"], f"{st['link']:g}", J["after2"]["levels"]
    (xb, vb), (xp, vp), (xl, vl) = against(a, "breaks closed"), against(a, "precision"), spread(J, ALLNEW)
    n_more = AF["settings"]["further draws"]

    def other(r):   # breaks closed by all new waters at another link distance
        d = DS[r]
        x, v = against(d["sets"][ALLNEW], "breaks closed")
        o = f"With links within {r} A the list closes {x:,} of {d['targets']['breaks']:,} breaks and like points {mean_rng(v)}: the list is {among(x, v, True)}."
        if x > max(v):
            (hi, eq, _), _ = further(d)
            o += f" That is {x - max(v):,} more than the highest draw. Of {n_more:,} further draws of like points, {hi:,} close more breaks than the list and {eq:,} as many."
        return o
    reach = lambda r: sum(further(DS[r])[1][:2])   # noqa: E731  further draws with the list's precision or a higher one
    return [f"Made by `scripts/bridges.py run`. The network of bovine {t} (2.40 A; titratable side chains and deposited waters, linked within {st['link']} A) falls into "
            f"{G['core groups']:,} groups in the membrane-arm core. The waters of {ref} (the same enzyme at 2.01 A), carried into {t}, join {T['groups']:,} of these groups into "
            f"{T['clusters']:,} clusters: {T['breaks']:,} breaks closed. The question was whether the {Z['new']:,} new waters of {t}'s list close these breaks, and whether they close more of them "
            f"than like points do. Like points are random free cavity points with the same surroundings. They are another filling of the same cavities: "
            f"{pct_rng([(d['on a new water'], d['points']) for d in AF['overlap']['like']])} of them lie within {st['on']:g} A of a new water of the list, and "
            f"{pct(LV['on a new water'], LV['eligible points'])} of all {LV['eligible points']:,} free cavity points they are drawn from do (this level was counted after the second review).",
            f"**Breaks closed.** With links within {st['link']} A, the distance fixed before the run, the list closes {xb:,} of the {T['breaks']:,} breaks and like points close "
            f"{mean_rng(vb)}: the list is {among(xb, vb, True)}. The other distances were tried after the expectations were written. " + " ".join(other(r) for r in DS if r != link),
            f"**Precision.** Of the list's {a['list']['all merges']:,} merges at {st['link']} A, {xb:,} are breaks that {ref} closes (precision {rounded(xp, RATE['precision'])}); like points reach "
            f"{mean_rng(vp, RATE['precision'], RATE['precision'])}. The list is {among(xp, vp, True)} at {link} A. Made after the expectations: it is "
            + " and ".join(f"{among(*against(DS[r]['sets'][ALLNEW], 'precision'), True)} at {r} A" for r in DS if r != link)
            + f". Of the {n_more:,} further draws, the number that reach the list's precision is " + ", ".join(f"{reach(r):,} at {r} A" for r in DS) + ". "
            f"{PREC[side(xp, vp)]}: the list's waters have {xl:,} links between two of them and like points have {mean_rng(vl)} "
            f"({sum(d > xl for d in vl)} of the {n} draws have more than the list). Such links change what a set merges (Table 8).",
            f"**Confirmed waters.** The {Z['confirmed']:,} confirmed new waters alone close {C['list']['breaks closed']:,} breaks. The confirmed points of a like draw, {mean_rng(against(C, 'points')[1])} of them, "
            f"close {mean_rng(against(C, 'breaks closed')[1])}.",
            f"**What this shows.** A closed break is a statement about distances in two models. Like points close {mean_rng(vb)} of the {T['breaks']:,} breaks, so a break closed by the list does not show "
            f"that the water is there. The expectations near the end were written before any water of the list was added to the network. They are judged at {link} A with the {n} draws made for them. "
            "Whatever is marked *made after the expectations* is named in no expectation: it is a description and has no verdict."]


def lead(J):
    t, ref, G, Z, T, S, C, ch, st, AF = (J[k] for k in ("target", "ref", "groups", "sizes", "targets", "sets", "confirmed_only", "choice", "settings", "after"))
    a, ab, cf, rs, cav, n, DS, link, OV = S[ALLNEW], S[TIER_AB], S[CONF], ch["random sets"], T["cavity waters alone"], st["draws"], AF["distances"], f"{st['link']:g}", AF["overlap"]
    (fa, na), (fb, nb) = share_found(J)
    (xb, vb), (xp, vp) = against(a, "breaks closed"), against(a, "precision")
    n_more = AF["settings"]["further draws"]
    shares = lambda key: pct_rng([(d[key], d["points"]) for d in OV["like"]])   # noqa: E731
    ctl = lambda k: mean_rng([d["breaks closed"] for d in AF["controls"][k]["like"]])   # noqa: E731
    LV = J["after2"]["levels"]
    level = lambda key: pct(LV[key], LV["eligible points"])   # noqa: E731

    def so(r):   # all new waters at another link distance, in words that hold whatever the counts are
        d = DS[r]
        x, v = against(d["sets"][ALLNEW], "breaks closed")
        if x > max(v):
            (hi, eq, _), _ = further(d)
            return f"at {r} A it closes {x - max(v):,} more than the highest of the {len(v)} draws, and {hi + eq:,} of {n_more:,} further draws close as many breaks as the list or more"
        return f"at {r} A it is {among(x, v, True)}"
    return [f"- **The target, made without the list:** {t}'s network has {G['core groups']:,} core groups. The {Z['W9']:,} carried waters of {ref} (W9) join {T['groups']:,} of them into {T['clusters']:,} clusters: "
            f"{T['pairs']:,} target pairs, {T['breaks']:,} breaks. The {Z['in a cavity']:,} of them that lie in a cavity of {t} (the cavity waters) close {cav['breaks']:,} of the {T['breaks']:,} alone "
            f"({cav['pairs']:,} pairs). The other {T['breaks'] - cav['breaks']:,} are closed only when W9 waters outside the cavity grid are added as well. Of those {T['breaks'] - cav['breaks']:,} "
            f"the list closes {beyond(a)[0]:,} and like points {mean_rng(beyond(a)[1])}.",
            f"- **All {Z['new']:,} new waters** (E1, E2; like points: mean of {n} draws with the lowest and highest): breaks closed {held(a, 'breaks closed')}. Precision {held(a, 'precision')}. "
            f"All merges, which no expectation names: {told(a, 'all merges')}.",
            f"- **The {ab['list']['points']:,} new waters of tiers A and B** (E5), against like points drawn for them: breaks closed {held(ab, 'breaks closed')}. Precision {held(ab, 'precision')}.",
            f"- **The {cf['list']['points']:,} confirmed new waters** (E3), against the confirmed points of the like draws of all new waters. The two sides differ in size: {cf['list']['points']:,} points "
            f"against {mean_rng(against(C, 'points')[1])} a draw. Breaks closed {held(C, 'breaks closed')}; per 100 confirmed points {held(C, 'per 100 points')}. "
            f"{pct_rng([(d['on a confirmed new water'], d['points']) for d in OV['confirmed points of the like draws']])} of a like draw's confirmed points lie within {st['on']:g} A of a confirmed new water "
            f"of the list, so the two sides stand in many of the same places. Against like points drawn for the confirmed waters themselves, {cf['list']['points']:,} a draw (no expectation names this; "
            f"a description): breaks closed {told(cf, 'breaks closed')}; all merges {told(cf, 'all merges')}; precision {told(cf, 'precision')}.",
            f"- **Which of {ref}'s cavity waters the list has** (E4): the {ch['found']:,} that the list finds close {ch['breaks closed by the found waters']:,} breaks at {ref}'s positions; "
            f"random sets of {ch['found']:,} of the {ch['cavity waters']:,} close {rounded(Fraction(sum(rs['breaks closed']), len(rs['breaks closed'])))} ({LOW:g}th-{HIGH:g}th percentile {rs['low']:g}-{rs['high']:g}). "
            f"The list finds {share(fa, na)} of the needed cavity waters and {share(fb, nb)} of the others.",
            "- **Other link distances** (made after the expectations; Table 7). Every link, group and target is defined again with the other distance; the like points stay the same. "
            + " ".join(f"At {r} A all new waters close {DS[r]['sets'][ALLNEW]['list']['breaks closed']:,} of {DS[r]['targets']['breaks']:,} breaks against "
                       f"{mean_rng(against(DS[r]['sets'][ALLNEW], 'breaks closed')[1])} ({among(*against(DS[r]['sets'][ALLNEW], 'breaks closed'))}); precision {told(DS[r]['sets'][ALLNEW], 'precision')}." for r in DS if r != link)
            + f" Of {n_more:,} further draws of like points, "
            + "; ".join(("at {} A {:,} close more breaks than the list, {:,} as many and {:,} fewer" if i == 0 else "at {} A {:,}, {:,} and {:,}").format(r, *further(DS[r])[0]) for i, r in enumerate(DS)) + ".",
            f"- **What the like points are** (made after the expectations; Table 8). {shares('on a new water')} of them lie within {st['on']:g} A of a new water of the list, "
            f"{shares('nearer than the spacing to a new water')} less than {st['beside']} A from one, and {shares('on a W9 water')} within {st['on']:g} A of a W9 water "
            f"(of the list's own new waters: {share(OV['new waters on a W9 water'], Z['new'])}). Among all {LV['eligible points']:,} eligible points, the free cavity points that the draws "
            f"are taken from, the three shares are {level('on a new water')}, {level('nearer than the spacing to a new water')} and {level('on a W9 water')} (counted after the second review). "
            "So *no better than like points* means no better than another dense filling of the same cavities. "
            f"It does not mean no better than chance in the protein. Two stricter controls: like points drawn only more than {AF['settings']['away']:g} A from every new water of the list close "
            f"{ctl(AWAY_LIST)} breaks; drawn more than {AF['settings']['away']:g} A from every new water of the list and from every W9 water, {ctl(AWAY_BOTH)}. The list closes {xb:,}.",
            f"- **So:** with links within {link} A, the distance of the expectations, the list's new waters close {MORE[side(xb, vb)]}. At the other distances (made after the expectations): "
            + "; ".join(so(r) for r in DS if r != link) + f". On precision the list is {among(xp, vp, True)} at {link} A ("
            + "; ".join(f"{among(*against(DS[r]['sets'][ALLNEW], 'precision'))} at {r} A" for r in DS if r != link) + f"). {PREC[side(xp, vp)]} (Table 8). "
            f"Like points close {mean_rng(vb)} of the {T['breaks']:,} breaks, so a break closed by the list does not show that the water is there. "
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
                val = rounded(p["value"], f) if f else f"{p['value']:,}"
                drw = (mean_rng(p["draws"], f, f) if f else mean_rng(p["draws"])) + f"; the value is above {sum(p['value'] > d for d in p['draws'])} of the {n} draws"
                word = p["side"]
            elif "range" in p:
                val, drw = f"{p['value']:,}", f"mean {rounded(Fraction(sum(rs['breaks closed']), len(rs['breaks closed'])))}, {LOW:g}th-{HIGH:g}th percentile {p['range'][0]:g}-{p['range'][1]:g}"
                word = "inside that range" if p["range"][0] <= p["value"] <= p["range"][1] else "outside that range"
            else:
                (fa, na), (fb, nb) = p["value"]
                val, drw, word = f"{share(fa, na)} against {share(fb, nb)}", "", "a share is not defined" if p["points"] is None else f"{rounded(p['points'], '{:.1f}')} points apart"
            out.append(f"| {k} | {e['about']} | {p['measure']} | {p['forecast']} | {val} | {drw} | {word} | {p['verdict']} |")
    return out


def check_covers():
    """the page's last section, written from the lists of the self-check below: its lines, its broken copies, the shortcuts of the run with broken copies, what no line covers,
    and at its end what was reviewed independently and what was not"""
    n = len(EDITS) + len(RULES) + len(CODE)
    at = {fn.__name__: k + 1 for k, (_, fn) in enumerate(LINES)}
    o = [f"`python scripts/bridges.py check` reads the inputs again and prints {len(LINES)} numbered lines, each `ok` or `FAIL` with what is wrong. The counts are made a second time with other code: "
         "both structure files are read by the map page's second parser, links are plain distances, every pair of core groups is held as an explicit pair and the groups come from a union-find of the check's own. "
         f"Lines {at['c_distances']} to {at['c_ways']} make every count under the key `after` of `bridges.json` again in that way: at each link distance the network, its core groups, the target of W9 and "
         "every set are built again at that distance; the further draws and the stricter controls are drawn again from their seeds and must be the points the script used; what stands where is "
         f"found by plain distances. Line {at['c_first']} reads the files of the first run from git, and line {at['c_second']} the key `after` as the second review counted it. "
         f"Lines {at['c_levels']} to {at['c_carry2']} make every count under the key `after2` again: the levels and the ties by plain distances, Table 9's draws from the check's own rows and pairs, "
         "the second carry by a fit typed again in the check. "
         "The expectations are read again from the text committed before the run, and every line of this page down to this section is built again from `bridges.json` and the two CSV files "
         "by a second builder with its own arithmetic and its own rounding. "
         f"`check --tamper` then makes {n} broken copies, each of which must fail the line named for it: {len(EDITS)} edits of the stored files, {len(RULES)} rules broken through switches of the analysis "
         f"and {len(CODE)} one-line changes of the script's own analysis code (the changed script's own check judges what it writes; how much of the analysis a copy runs again is said under the shortcuts below). "
         f"A changed script that stops before it writes leaves the folder as it was; such a copy is named for line {at['c_fresh']}, which then says that the run stops.", "",
         "What each line rebuilds:", ""]
    o += [f"{k + 1}. {label[0].upper()}{label[1:]}." for k, (label, _) in enumerate(LINES)]
    o += ["", "Shortcuts of `check --tamper` (the plain check has none):", ""] + [f"- {x}" for x in SHORTCUTS]
    o += ["", "Not covered by any line:", ""] + [f"- {x}" for x in NOT_COVERED]
    o += ["", "Clauses that no broken copy aims at:", ""] + [f"- {x}" for x in NO_AIM]
    o += ["", "Carried over from the pages this one stands on:", ""] + [f"- {x}" for x in CARRIED]
    return o + ["", REVIEW2]


def table7(J):
    """other link distances"""
    t, ref, Z, st, AF = (J[k] for k in ("target", "ref", "sizes", "settings", "after"))
    DS, n, link, n_more = AF["distances"], st["draws"], f"{st['link']:g}", AF["settings"]["further draws"]
    row = lambda name, fn: f"| {name} | " + " | ".join(fn(DS[r]) for r in DS) + " |"   # noqa: E731
    mean = lambda v: rounded(Fraction(sum(v), len(v)))   # noqa: E731

    def e4(d):
        c = d["choice"]
        return (f"{c['breaks closed by the found waters']:,} against mean {mean(c['random sets']['breaks closed'])} ({LOW:g}th-{HIGH:g}th percentile "
                f"{c['random sets']['lowest percentile']:g}-{c['random sets']['highest percentile']:g})")
    o = [f"## Table 7. Other link distances ({LATER})", "",
         "| links within | " + " | ".join(f"{r} A" + (" (the distance of the expectations)" if r == link else "") for r in DS) + " |", "|---|" + "---|" * len(DS),
         row("core groups", lambda d: f"{d['core groups']:,}"),
         row("core groups that W9 joins, and the clusters they make", lambda d: f"{d['targets']['groups']:,} in {d['targets']['clusters']:,}"),
         row("target pairs", lambda d: f"{d['targets']['pairs']:,}"),
         row(f"breaks that {ref} closes", lambda d: f"{d['targets']['breaks']:,}"),
         row("of them closed by the cavity waters alone", lambda d: f"{d['targets']['cavity waters alone']['breaks']:,}")]
    for k, name in ((ALLNEW, "all new waters"), (TIER_AB, "tiers A and B")):
        o += [row(f"{name}: {what}", lambda d, k=k, what=what: told(d["sets"][k], what)) for what in ("breaks closed", "all merges", "precision")]
        if k == ALLNEW:
            o += [row(f"of {n_more:,} further draws: close more breaks than all new waters, as many, fewer", lambda d: "{:,}, {:,}, {:,}".format(*further(d)[0])),
                  row(f"of {n_more:,} further draws: precision above that of all new waters, equal to it, below it", lambda d: "{:,}, {:,}, {:,}".format(*further(d)[1]))]
    o += [row("confirmed new waters against the confirmed points of each like draw: breaks closed", lambda d: told(d["confirmed_only"], "breaks closed")),
          row("the same: breaks closed per 100 confirmed points", lambda d: told(d["confirmed_only"], "per 100 points")),
          row("the same: all merges", lambda d: told(d["confirmed_only"], "all merges")),
          row("the same: precision", lambda d: told(d["confirmed_only"], "precision")),
          row(f"the cavity waters the list finds, at {ref}'s positions, against the {st['random_sets']:,} random sets: breaks closed", e4)]
    # the cells where the list lies above every one of its draws, or below every one
    cell = [(f"{name}, {what} at {r} A", against(DS[r][key] if k is None else DS[r][key][k], what)) for r in DS
            for key, k, name, rows in (("sets", ALLNEW, "all new waters", ("breaks closed", "all merges", "precision")), ("sets", TIER_AB, "tiers A and B", ("breaks closed", "all merges", "precision")),
                                       ("confirmed_only", None, "confirmed new waters against the like draws' confirmed points", ("breaks closed", "per 100 points", "all merges", "precision"))) for what in rows]
    top, low = [nm for nm, (x, v) in cell if x > max(v)], [nm for nm, (x, v) in cell if x < min(v)]
    lead_ = []
    for r in DS:
        x, v = against(DS[r]["sets"][ALLNEW], "breaks closed")
        if x > max(v):
            (hi, eq, lo), _ = further(DS[r])
            lead_.append(f"At {r} A all new waters close {x - max(v):,} more than the highest of the {n} draws; of the {n_more:,} further draws {hi:,} close more breaks than the list, {eq:,} as many and {lo:,} fewer.")
    o += ["", f"The expectations name {link} A only; the other columns were made after them. In each column everything is defined again with that distance: the links of {t}'s network, its core groups, the target pairs "
          f"and breaks that W9 makes, and the links of every added point. The like points are the same {n} draws in every column (their rule does not use the link distance), and so are the "
          f"{st['random_sets']:,} random sets of cavity waters. A cell gives the list's value against the like points' mean (lowest-highest), then how many of the {n} draws the list is above. "
          f"In the rows of the confirmed new waters the two sides differ in size, as in Table 3: {J['confirmed_only']['list']['points']:,} points against "
          f"{mean_rng(against(J['confirmed_only'], 'points')[1])} a draw. "
          f"The {n_more:,} further draws are like points of all new waters, drawn by the same rule from another stream of random numbers (places a draw could not fill: "
          f"{WH.rng(AF['further']['places_left_empty'], '{:,}')} of {Z['new']:,}).", "",
          f"The list lies above all {n} of its draws in {len(top):,} of the {len(cell):,} cells of the table" + (f": {'; '.join(top)}" if top else "") + f". It lies below all {n} in {len(low):,}"
          + (f": {'; '.join(low)}" if low else "") + f". By chance about {rounded(Fraction(2 * len(cell), n + 1))} of {len(cell):,} such cells would lie above or below all draws (see under Table 2), "
          "and the cells are not independent: the columns share the draws, and the rows share the points." + ("".join(" " + x for x in lead_))]
    return o


def table8(J):
    """what the like points are: where they stand, two stricter controls, how the points of a set lie to each other"""
    ref, Z, T, S, st, AF, A2 = (J[k] for k in ("ref", "sizes", "targets", "sets", "settings", "after", "after2"))
    OV, CT, n, a, away, LV, TI = AF["overlap"], AF["controls"], st["draws"], S[ALLNEW], AF["settings"]["away"], A2["levels"], A2["ties"]
    shares = lambda key: pct_rng([(d[key], d["points"]) for d in OV["like"]])   # noqa: E731
    level = lambda key: f"{LV[key]:,} ({pct(LV[key], LV['eligible points'])})"   # noqa: E731  the same count among all eligible points
    brk = lambda like: mean_rng([t["breaks closed"] for t in like])   # noqa: E731
    xl, vl = spread(J, ALLNEW)
    links_word = "more" if sum(vl) > xl * len(vl) else "fewer" if sum(vl) < xl * len(vl) else "as many"
    empty = a["places_left_empty"]
    short = f" (but for {sum(empty):,} place{'s' if sum(empty) != 1 else ''} that {sum(1 for e in empty if e):,} of the {n} draws could not fill)" if any(empty) else ""
    near = "nearer than the spacing to a new water"
    less_el = LV["on a new water"] - TI["eligible points at the distance of a new water"]
    in_all = "" if of_all(LV[near], LV["eligible points"]) == pct(LV[near], LV["eligible points"]) else f" ({pct(LV[near], LV['eligible points'])})"   # the per cent beside the words
    rows3 = ("all merges", "breaks closed", "precision")
    ctl = lambda like: " | ".join(f"{cells(s, what)[1]}; the list is {among(*against(s, what))}" for s in ({"list": a["list"], "like": like},) for what in rows3)   # noqa: E731
    o = [f"## Table 8. What the like points are ({LATER})", "",
         f"| of the like points of all new waters ({n} draws) | share of a draw's points: mean (lowest-highest) | of all {LV['eligible points']:,} eligible points ({LATER_B}) |", "|---|---|---|",
         f"| within {st['on']:g} A of a new water of the list | {shares('on a new water')} | {level('on a new water')} |",
         f"| less than {st['beside']} A from a new water of the list | {shares(near)} | {level(near)} |",
         f"| within {st['on']:g} A of a W9 water | {shares('on a W9 water')} | {level('on a W9 water')} |",
         f"| for comparison: of the list's own new waters, within {st['on']:g} A of a W9 water | {share(OV['new waters on a W9 water'], Z['new'])} | |", "",
         f"Like points are free cavity points with the surroundings of the list's new waters. They are not points far from water. Points of one set keep {st['beside']} A apart, so a like point less than "
         f"{st['beside']} A from a new water of the list could not stand beside that water: it stands in that water's place or crowds it. The last column is the level among the points the draws are "
         f"taken from: {of_all(LV[near], LV['eligible points'])} of all free cavity points{in_all} are that close to a new water of the list, whatever their surroundings. "
         f"Like points are therefore another filling of the same cavities: the same number of points in the same regions{short}, with {links_word} links between its own points "
         f"({mean_rng(vl)} against the list's {xl:,}; third table below). "
         "On this page *no better than like points* means no better than another dense filling of the same cavities. It does not mean no better than chance in the protein.", "",
         f"Distances exactly at a limit ({LATER_B}). The cavity grid points and the list's new waters stand on one 0.5 A grid, so such distances occur. *Within {st['on']:g} A* counts a distance of "
         f"exactly {st['on']:g} A: {mean_rng([t['at the distance of a new water'] for t in TI['like']])} points of a like draw stand at exactly {st['on']:g} A from the nearest new water of the list, "
         f"and {TI['eligible points at the distance of a new water']:,} of all eligible points. Read as *less than {st['on']:g} A*, the first row would be "
         f"{pct_rng([(t['closer than the distance to a new water'], t['points']) for t in TI['like']])} in place of {shares('on a new water')}, and {less_el:,} "
         f"({pct(less_el, LV['eligible points'])}) among all eligible points. A link counts a distance of exactly {st['link']} A as well: the third table below gives the links of exactly that length in its second row.", "",
         f"| points added to the network | eligible points to draw from | places a draw could not fill (of {Z['new']:,}) | all merges | breaks closed (of {T['breaks']:,}) | precision |", "|---|---|---|---|---|---|",
         f"| all new waters of the list | | | {a['list']['all merges']:,} | {a['list']['breaks closed']:,} | {cells(a, 'precision')[0]} |",
         f"| like points (Table 2) | {st['eligible_points']:,} | {mean_rng(a['places_left_empty'])} | {ctl(a['like'])} |"]
    o += [f"| {CONTROL[k].format(r=away)} | {CT[k]['eligible points']:,} | {mean_rng(CT[k]['places_left_empty'])} | {ctl(CT[k]['like'])} |" for k in CT]
    o += ["", f"The second row is the control of the expectations. The two rows below it are stricter controls, {n} draws each, drawn by the same rule and for the same quotas: one point for each new water of the list, "
          f"in its region and with its surroundings. They differ in where a point may stand. The third row takes only eligible points more than {away:g} A from every new water of the list, so it leaves out "
          f"the list's own places. The fourth row also takes no point within {away:g} A of a W9 water, so it leaves out the places where {ref} has a water as well. The breaks are the ones that "
          f"{ref}'s waters close, and the fourth row may not stand where those waters are: its draws close {brk(CT[AWAY_BOTH]['like'])} breaks, those of the third row {brk(CT[AWAY_LIST]['like'])} "
          f"and the like points of Table 2 {brk(a['like'])}. How much of that difference the rule makes is not measured. Both stricter controls are still dense fillings of the same "
          f"cavities. Each cell of the like rows: mean of {n} draws with the lowest and highest, then how many of the draws the list's value is above.", "",
          f"| | all new waters | their like points | among its {n} draws | tiers A and B | their like points | among its {n} draws | confirmed new waters | their like points | among its {n} draws |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for what, name in (("links between points", f"links between two points of the set (within {st['link']} A)"), ("points linked to a core group", "points with a link to a core group")):
        o.append(f"| {name} | " + " | ".join(f"{x:,} | {mean_rng(v)} | {among(x, v)}" for x, v in (spread(J, k, what) for k in SETS)) + " |")
    tied = TI["links at the link distance"]
    o.insert(-1, f"| of these links, exactly {st['link']} A long ({LATER_B}) | " + " | ".join(f"{tied[k]['list']:,} | {mean_rng(tied[k]['like'])} | {among(tied[k]['list'], tied[k]['like'])}" for k in SETS) + " |")
    fewer = [k for k in SETS if spread(J, k)[0] < min(spread(J, k)[1])]
    o += ["", f"The like points here are those of Table 2, each set with its own {n} draws. The rule for like points matches the surroundings of each point. It does not match how the points of a set lie to each other. "
          f"The {Z['new']:,} new waters of the list have {xl:,} links between two of them; their like points have {mean_rng(vl)}. "
          + (f"The list has fewer such links than every one of its {n} draws for {len(fewer):,} of the {len(SETS):,} sets ({'; '.join(fewer)}). " if fewer else f"For no set does the list have fewer such links than every one of its {n} draws. ")
          + "Points that link to each other more make longer chains, and a chain of points can join groups that single points do not join. This can give like points more merges and more pairs joined "
          "than the list, and with more merges a lower precision. The page does not measure how much of the differences in Table 2 comes from this. It is one reason why the precision comparison "
          "(E2, E5) is not like for like."]
    return o


def table9(J):
    """the target pairs by the fewest 9SMI waters on a way between the two groups"""
    ref, st, BF, BD = J["ref"], J["settings"], J["after"]["by fewest"], J["after2"]["by fewest"]
    n = st["draws"]
    shut = lambda rows: sum(v["closed by all new waters"] for v in rows)   # noqa: E731
    draws = lambda labels: [sum(v) for v in zip(*(BD[lb]["closed by each like draw"] for lb in labels))]   # noqa: E731  the pairs of these classes that each like draw closes
    counts = lambda labels: f"{mean_rng(draws(labels))} | {among(shut([BF[lb] for lb in labels]), draws(labels))}"   # noqa: E731
    like = lambda rows: f"{rounded(Fraction(100 * sum(v['closed, summed over the like draws'] for v in rows), n * sum(v['pairs'] for v in rows)), '{:.1f}')}%"   # noqa: E731
    line = lambda label, labels: (lambda rows: f"| {label} | {sum(v['pairs'] for v in rows):,} | {share(shut(rows), sum(v['pairs'] for v in rows))} | {like(rows)} | {counts(labels)} |")([BF[lb] for lb in labels])   # noqa: E731
    lb_few, lb_many = [lb for lb, lo, hi in WIDTH if hi is not None and hi <= FEW], [lb for lb, lo, hi in WIDTH if hi is None or hi > FEW]
    few, many = [BF[lb] for lb in lb_few], [BF[lb] for lb in lb_many]
    told9 = lambda labels: (lambda rows: f"{sum(v['pairs'] for v in rows):,} pairs, all new waters close {shut(rows):,} and a like draw {mean_rng(draws(labels))}: "   # noqa: E731
                            f"all new waters are {among(shut(rows), draws(labels), True)}")([BF[lb] for lb in labels])
    return [f"## Table 9. The target pairs by the number of {ref} waters between the two groups ({LATER})", "",
            f"| fewest {ref} waters on a way between the two groups | target pairs | closed by all new waters | closed by a like draw: mean share of the {n} draws | "
            f"closed by a like draw: mean count (lowest-highest) ({LATER_B}) | all new waters among the {n} draws ({LATER_B}) |", "|---|---|---|---|---|---|",
            *[line(lb, [lb]) for lb in BF], line("all", list(BF)), "",
            f"The first column is the column `fewest_9SMI_waters` of `pairs.csv`: the smallest number of W9 waters on any way from one core group of the pair to the other. The fourth column: how many of the "
            f"{n} like draws close a pair, as a share, averaged over the pairs of the row. Of the target pairs that {FEW} waters or fewer can join, all new waters close "
            f"{share(sum(v['closed by all new waters'] for v in few), sum(v['pairs'] for v in few))} and a like draw {like(few)}; of the pairs that need more than {FEW}, "
            f"{share(sum(v['closed by all new waters'] for v in many), sum(v['pairs'] for v in many))} and {like(many)}. The table counts pairs, not breaks: a cluster of many groups has many pairs. "
            f"The last two columns were made after the second review. They give the like draws one by one: how many pairs of the row a draw closes (mean of the {n} draws with the lowest and highest), "
            f"and how many of the draws all new waters are above. In the rows of {FEW} waters or fewer together there are {told9(lb_few)}. In the rows of more than {FEW} there are {told9(lb_many)}. "
            "The rows share the draws, and the row *all* is the row of target pairs closed in Table 2."]


def table10(J):
    """the confirmed rows under a second carry"""
    t, ref, Z, st, AF, A2 = (J[k] for k in ("target", "ref", "sizes", "settings", "after", "after2"))
    DS, SC, n, link, rule = AF["distances"], A2["second carry"], st["draws"], f"{st['link']:g}", A2["settings"]["second carry"]
    D2 = SC["distances"]
    two, first_c = next(iter(D2.values())), next(iter(DS.values()))["confirmed_only"]   # which points a carry confirms does not depend on the link distance: the first distance's rows
    both, only2, only1 = SC["new waters confirmed by both carries"], SC["by the second carry only"], SC["by the first carry only"]
    cells_ = [(r, against(DS[r]["confirmed_only"], "breaks closed"), against(D2[r], "breaks closed")) for r in DS]
    turn = [r for r, one, other in cells_ if among(*one) != among(*other)]
    level = [r for r, one, other in cells_ if one[0] in one[1] or other[0] in other[1]]   # the list's value equals that of a draw, under one carry or the other
    return [f"## Table 10. The confirmed points under a second carry ({LATER_B})", "",
            f"| | the map page's carry (Tables 3 and 7) | the second carry |", "|---|---|---|",
            f"| new waters of the list that the carry confirms | {Z['confirmed']:,} | {two['list']['points']:,} ({both:,} of the {Z['confirmed']:,}, and {only2:,} others) |",
            f"| confirmed points of a like draw of all new waters | {mean_rng(against(first_c, 'points')[1])} | {mean_rng(against(two, 'points')[1])} |",
            *[f"| breaks closed with links within {r} A: the confirmed new waters against the confirmed points of each like draw | {told(DS[r]['confirmed_only'], 'breaks closed')} | {told(D2[r], 'breaks closed')} |"
              for r in DS], "",
            f"Which points count as confirmed depends on the carry between the two structures. The first column repeats Tables 3 and 7: the map page's carry (the local fit of `xstruct.py`). "
            f"The second column gives the same rows under a second carry, the one the self-check holds the first against: a point of {t} is carried into {ref} by the rigid fit of the C-alpha atoms within "
            f"{rule['C-alpha atoms within']:g} A of it (both files read by a second parser; residues paired by chain letter and number; at least {rule['pairs at least']} pairs; pairs more than "
            f"{rule['pairs dropped beyond']:g} A apart after the fit dropped once). As under the first carry, a point is confirmed when it has room in {ref} ({rule['room']:.1f} A or more from every "
            f"non-water atom) and a {ref} water within {st['on']:g} A of the carried position. Both sides change with the carry: the list's confirmed waters ({only1:,} of the {Z['confirmed']:,} are not "
            f"confirmed by the second carry, {only2:,} others are) and the confirmed points of every like draw. Each cell of the last rows: the breaks the confirmed new waters close against the draws' "
            f"confirmed points (mean of {n} draws with the lowest and highest), then how many of the draws the list's value is above. "
            + (f"The count of draws differs between the two carries at {' and '.join(f'{r} A' for r in turn)}. " if turn else "The count of draws is the same under both carries at every distance. ")
            + (f"At {' and '.join(f'{r} A' for r in level)} the list's value equals that of a draw, so one break more or fewer in one draw would change the count there. " if level else "")
            + f"No third way of carrying a point was tried. E3 was written and judged with the map page's carry at {link} A; this table changes no verdict."]


def changed(J):
    """what the fix round after the review changed"""
    AF, st = J["after"], J["settings"]
    return ["## Changed after the first run", "",
            f"The first run of this page is commit {AF['settings']['first run']}. One independent review then counted every number of that run again with its own code and found none wrong. "
            "It found that the page said more than its numbers show. This round changes the page for that. No expectation, no verdict and no count of the first run was changed: "
            "each stands in `bridges.json` under the name it had, and the new counts stand under the key `after`.", "",
            "- **Added, all made after the expectations and without a verdict:** Table 7 (other link distances, with "
            f"{AF['settings']['further draws']:,} further draws of like points); Table 8 (where the like points stand, two stricter controls, the links between the points of a set); Table 9 (the target pairs by the "
            "number of waters between the groups); the second table of Table 5 (other sizes of a large group); the like points' value beside counts that stood alone (the clusters closed whole, "
            "the target pairs the list does not close, the waters on the ways); the W9 waters near an atom; the target under two other rules for W9.",
            "- **Reworded:** the lead paragraph and the short answer (what holds at which link distance; precision is not settled); under Words the entries for W9, the cavity waters the list finds, "
            "confirmed and like points; the limits on like points and on the cavity grid. *In reach* is now *closed by the cavity waters alone*: the first run said the other breaks were out of the "
            "list's reach, and that was wrong.",
            "- **Verdict words removed** from every comparison that no expectation names (in Tables 1, 2, 3, 5 and 6 and in the limits). A count of draws stands there now.",
            "- **Rounding:** every mean, share and rate is now rounded by one rule (see Words), so a few last digits differ from the first run. The stored counts are the same.",
            "- **Table 6:** the extents along the arm are the one-decimal values of `clusters.csv` as they stand there. The first run printed them without decimals, rounded a second time, which put two of them 1 A off.", "",
            "A second independent review then counted the additions of this round again (see the next section)."]


def changed2(J):
    """what the round after the second review changed"""
    A2, n = J["after2"], J["settings"]["draws"]
    return ["## Changed after the second review", "",
            f"A second independent review counted again, with its own code, every count that the round above added: the key `after` of `bridges.json` as it stands at commit {A2['settings']['second review']}. "
            "It found none wrong. It found lines of the self-check whose text said more than they test, one false sentence in the last section of this page, and rates that stood without their base level. "
            "This round changes the page and the self-check for that. No count of the first run and no count under the key `after` was changed; the new counts stand under the key `after2`. "
            "All of them were made after the second review and after every other result was seen: each is a description without a verdict.", "",
            "- **Added:** in Table 8 the three shares among all eligible points, the distances exactly at a limit, and the breaks that the stricter controls close in the sentence that compares them; "
            f"in Table 9 the like draws as counts (mean, lowest and highest, all new waters among the {n} draws); Table 10 (the confirmed rows under a second carry); under the second table of Table 5 "
            "the chance level and what ties its counts together.",
            "- **Reworded:** under Table 8, *about as dense as the list* is now the number of points and of links, and *biased against closing these breaks by construction* is now the measured counts; "
            "the limits say, as the lead does, that a break closed by the list does not show that the water is there (they said *weak evidence*); Words says what *the list* stands for in its two uses.",
            "- **The self-check:** the lines that tested less than their text now say what they test, the counts in the last section are built from the check's own tables, and lines were added for the "
            "key `after2` and for the key `after` as the second review counted it (see *What the check covers*).", "",
            "The additions of this second round and its changes to the self-check have not been reviewed independently."]


def render(J, tables):
    t, ref, G, N, Z, T, S, C, ch, cls, AL, E, st, WY, AF = (J[k] for k in ("target", "ref", "groups", "networks", "sizes", "targets", "sets", "confirmed_only", "choice", "classes", "along", "expectations",
                                                                              "settings", "ways", "after"))
    n, cav, rs, a, RC, OV, LV = st["draws"], T["cavity waters alone"], ch["random sets"], S[ALLNEW], AF["reach"], AF["overlap"], J["after2"]["levels"]
    big = lambda x: share(x["core residues in large groups"], x["titratable residues of the core"])  # noqa: E731
    w9_rule = lambda v: (f"when it is more than {v['apart']:g} A from every deposited water ({v['waters']:,} waters)" if v["apart"] is not None   # noqa: E731
                         else f"whatever its distance to a deposited water ({v['waters']:,} waters)")
    w9_same = all(v["same pairs"] for v in AF["w9 rules"])
    C2 = next(iter(J["after2"]["second carry"]["distances"].values()))   # the points confirmed are the same at every link distance
    turn2 = any(among(*against(AF["distances"][r]["confirmed_only"], "breaks closed")) != among(*against(d, "breaks closed")) for r, d in J["after2"]["second carry"]["distances"].items())
    o = [f"# The breaks that {ref} closes in the membrane arm's network of {t}, and the list's new waters", "", *[x for p in intro(J) for x in (p, "")],
         "## Short answer", "", *lead(J), "",
         "## Words", "",
         f"- **Network, group, core group:** the titratable side chains ({st['residues']}; {G['titratable residues']:,}) and the deposited waters ({G['deposited waters']:,}) of {t}, linked when two of their "
         f"N or O atoms lie within {st['link']} A (the wire page's network). A *group* is a connected part ({G['groups']:,} groups; {G['groups that hold a titratable residue']:,} hold a titratable residue). "
         f"A *core group* holds a titratable residue of the membrane-arm core, the seven ND subunits ({G['core groups']:,} groups; {G['titratable residues of the core']:,} such residues).",
         f"- **W9:** the waters of {ref}'s model carried into {t} (the local fit of `xstruct.py`, as on the map page). A water is kept when the fit holds, no non-water atom of {t} lies closer than "
         f"{st['clash']:.1f} A (a water at exactly {st['clash']:.1f} A is kept) and every deposited water of {t} is more than {st['beside']} A away: {Z['W9']:,} of {ref}'s {Z['waters of the reference']:,} waters. "
         f"*Cavity waters*: the {Z['in a cavity']:,} of them within {st['G_INT']} A of a cavity grid point of {t} (the map page's {ref}-only waters). The list *finds* a cavity water when any water of the list, "
         f"new or not, lies within {st['on']:g} A of it: it finds {Z['found by the list']:,}.",
         f"- **Adding points:** the points of a set are added to the network together. Each links to the residues and waters within {st['link']} A and to the other points of the set within {st['link']} A.",
         f"- **Target pair, cluster, break:** a *target pair* is two core groups that lie in one group once W9 is added ({T['pairs']:,} pairs among {T['groups']:,} groups). Merged along the target pairs "
         f"these groups fall into {T['clusters']:,} *clusters*; a cluster of k groups is k-1 *breaks* ({T['breaks']:,}). A set of points *closes* a target pair if the two groups lie in one group once the set "
         f"is added. *Breaks closed* by a set: {G['core groups']:,} minus the groups left when the core groups are merged along the target pairs it closes. *Closed by the cavity waters alone*: the "
         f"{cav['breaks']:,} breaks that are closed when only the cavity waters are added. This describes {ref}'s waters. It is not a limit of what the list can close.",
         f"- **All merges, precision:** *all merges* of a set: {G['core groups']:,} minus the core groups left once the set is added, whether {ref} joins them or not. *Precision*: breaks closed / all merges.",
         f"- **The list, new water, confirmed:** as on the map page (`results_cionly/where`). The list is the published water list of {t}; tiers A to D are bands of its score. A *new water* is a water of the list "
         f"more than {st['beside']} A from every deposited water ({Z['new']:,}). *Confirmed*: a new water that can be carried into {ref} (the C-alpha atoms around it fit), has room there "
         f"({st['clash']:.1f} A or more from every non-water atom of {ref}) and has a {ref} water within {st['on']:g} A of the carried position ({Z['confirmed']:,}). "
         f"*The list* stands for two things on this page. Where it *finds* a cavity water, it is every water of the published list, new or not. Where the list closes breaks or is set against "
         f"like points, it is its {Z['new']:,} new waters only.",
         f"- **Like points** of a set: random new cavity points (on the 0.5 A grid, {st['beside']} A from every atom of the model, more than {st['beside']} A from every deposited water; {st['eligible_points']:,} "
         f"such points), one for each point of the set, {st['beside']} A apart, each in the region and with the surroundings of the point whose place it takes (the wire page's rule: the number of N and O atoms "
         f"within 3.5 A, a carbon within 3 A or not, an N or O atom within 3 A or not, the number of deposited waters within 3.5 A). {n} draws for each set. They are free cavity points, not points without a water: "
         f"{pct_rng([(d['on a new water'], d['points']) for d in OV['like']])} of the like points of all new waters lie within {st['on']:g} A of a new water of the list, and "
         f"{pct(LV['on a new water'], LV['eligible points'])} of all eligible points do (Table 8). "
         "*No better than like points* therefore means no better than another dense filling of the same cavities, not no better than chance in the protein.",
         "- **Above every draw, below every draw, inside the draws' range:** a value is *above every draw* if it is greater than the highest draw, *below every draw* if it is less than the lowest, "
         "otherwise *inside the draws' range*; a tie with the highest or the lowest draw is inside. These three phrases are the words of the expectations. The page uses them only for the comparisons "
         "that an expectation names.",
         f"- **Above k of {n}:** for every other comparison the page counts draws. *Above k of {n}* says that k of the set's {n} like draws have a lower value than the list. *Equal to m* says that m more "
         "have the same value. The remaining draws are higher. No verdict goes with such a count.",
         "- **Made after the expectations:** a table, row or sentence marked so is named in no expectation. It was not forecast, so it is a description and not a test. "
         "What the round after the first review added (see *Changed after the first run*) was also made after the first results were seen.",
         "- **Made after the second review:** a column, row or sentence marked so was added after the second independent review (see *Changed after the second review*). "
         "It is named in no expectation and was made after every other result was seen: a description, without a verdict.",
         "- **Needed water:** a W9 water without which at least one target pair comes apart, the other W9 waters staying in place.",
         "- **Rounding:** a mean, a share or a rate is worked out exactly from whole numbers and then rounded; a value exactly half-way goes up "
         f"({rounded(HALF, '{:.2f}')} is printed as {rounded(HALF)}).", "",
         "## Table 1. The networks and the target (no water of the list)", "",
         f"| network | waters in it | core groups | core residues in groups of {st['large']} or more titratable residues |", "|---|---|---|---|",
         f"| {t} | {G['deposited waters']:,} deposited | {N[t]['core groups']:,} | {big(N[t])} |",
         f"| {t} with W9 | {G['deposited waters']:,} deposited and {Z['W9']:,} carried from {ref} | {N[f'{t} with W9']['core groups']:,} | {big(N[f'{t} with W9'])} |",
         f"| {ref}, its own model (its own residues and waters) | {N[f'{ref}, its own model']['waters']:,} | {N[f'{ref}, its own model']['core groups']:,} | {big(N[f'{ref}, its own model'])} |", "",
         f"W9 leaves {N[f'{t} with W9']['core groups']:,} of the {G['core groups']:,} core groups: {T['breaks']:,} breaks closed, {T['pairs']:,} target pairs among {T['groups']:,} groups in {T['clusters']:,} clusters "
         f"(Table 6). The cavity waters alone close {cav['breaks']:,} of the {T['breaks']:,} breaks ({cav['pairs']:,} of the {T['pairs']:,} pairs). {T['clusters of one subunit']['clusters']:,} of the "
         f"{T['clusters']:,} clusters hold core residues of one subunit only ({T['clusters of one subunit']['breaks']:,} breaks); the largest cluster (number {T['largest cluster']['cluster']}) joins "
         f"{T['largest cluster']['groups']:,} groups. Made after the expectations: the rule that a W9 water lies more than {st['beside']} A from every deposited water "
         + ("does not decide the target. " if w9_same else "was changed in two ways. ") + "If a carried water is kept " + ", or ".join(w9_rule(v) for v in AF["w9 rules"]) + ", W9 joins "
         + (f"the same {T['pairs']:,} target pairs and closes the same {T['breaks']:,} breaks" if w9_same else " and ".join(f"{v['pairs']:,} target pairs and closes {v['breaks']:,} breaks" for v in AF["w9 rules"]))
         + ". By subunit:", "",
         f"| subunit | core groups | of them in a cluster | clusters | their breaks | closed by the cavity waters alone | closed by all new waters | closed by like points | all new waters among the {n} draws |",
         "|---|---|---|---|---|---|---|---|---|"]
    for k, v in T["by_subunit"].items():
        o.append(f"| {k} | {v['core groups']:,} | {v['in a cluster']:,} | {v['clusters']:,} | {v['breaks']:,} | {v['closed by the cavity waters alone']:,} | {v['closed by all new waters']:,} | "
                 f"{mean_rng(v['like'])} | {among(v['closed by all new waters'], v['like'])} |")
    lb = row_names(J)
    emp = lambda s: WH.rng(s["places_left_empty"], "{:,}")  # noqa: E731
    n_cmp, off = outside(J)

    def third(k, row):   # the third cell of a set in Table 2: a count of draws; where an expectation names the cell, its word as well
        if row == "points":
            return ""
        return among(*against(S[k], row)) + (f"; {E_CELL[(k, row)]}: {cells(S[k], row)[2]}" if (k, row) in E_CELL else "")
    o += ["", "A core group counts for every subunit it holds a core residue of, and a cluster for every subunit of its groups, so the rows add to more than the totals. "
          f"Like points: those of all new waters, mean of {n} draws with the lowest and highest. The split by subunit is named in no expectation: the last column is a description, made after the "
          "expectations were written.", "",
          "## Table 2. Three sets of the list's new waters, each against its own like points", "",
          f"| | all new waters | their like points | the set among its {n} draws | tiers A and B | their like points | the set among its {n} draws | confirmed new waters | their like points | the set among its {n} draws |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for row in ROWS:
        o.append(f"| {lb[row]} | " + " | ".join(" | ".join((*cells(S[k], row)[:2], third(k, row))) for k in SETS) + " |")
    xl, vl = spread(J, ALLNEW)
    o += ["", f"Like points: mean of {n} draws with the lowest and highest draw; each set has its own draws, one point for each water of the set. Places a draw could not fill: "
          + ", ".join(f"{emp(S[k])} of {S[k]['list']['points']:,}" for k in SETS) + ". Pairs joined: every two core groups that end in one group, target pair or not. "
          f"The third column of each set counts draws (see Words). {len(E_CELL)} cells are the comparisons of the expectations ({', '.join(dict.fromkeys(E_CELL.values()))}) and carry their word as well; "
          "their verdicts stand in the table *Written down before the run*. Every other cell is a description made after the expectations were written.", "",
          f"Beside the first row the table makes {n_cmp} comparisons of a value of the list with {n} draws. If the list were one more like draw, its value would lie above all {n} draws or below all of them "
          f"2 times in {n + 1} by chance. That gives about {rounded(Fraction(2 * n_cmp, n + 1))} of the {n_cmp} comparisons. {len(off)} of the list's values lie there"
          + (f": {'; '.join(off)}. " if off else ". ")
          + f"The {n_cmp} comparisons are not independent, and they can share a cause: like points link to each other more than the list's waters do ({mean_rng(vl)} links between two points against "
          f"{xl:,}; Table 8), and more such links can mean more merges, more pairs joined and a lower precision.", "",
          "## Table 3. Confirmed points only", "",
          f"| | the {C['list']['points']:,} confirmed new waters | the confirmed points of each like draw of all new waters | |", "|---|---|---|---|"]
    for row, name_ in (("points", "confirmed points"), ("breaks closed", lb["breaks closed"]), ("per 100 points", "breaks closed per 100 confirmed points")):
        o.append(f"| {name_} | " + " | ".join((*cells(C, row)[:2], "" if row == "points" else cells(C, row)[2])) + " |")
    (fa, na), (fb, nb) = share_found(J)
    kf = ch["waters of the list that find them"]
    o += ["", f"A like draw's confirmed points are those of its points that pass the test the confirmed new waters passed: carried into {ref}, with room there and a {ref} water within {st['on']:g} A. "
          f"The two sides differ in size: {C['list']['points']:,} confirmed new waters against {mean_rng(against(C, 'points')[1])} confirmed points a draw. So the count and the rate are both given. "
          f"Mean of {n} draws with the lowest and highest. The two rows of breaks are E3's comparisons. Made after the expectations: "
          f"{pct_rng([(d['on a confirmed new water'], d['points']) for d in OV['confirmed points of the like draws']])} of a like draw's confirmed points lie within {st['on']:g} A of a confirmed new water "
          "of the list. The two sides stand in many of the same places, so this is not a comparison of the list with points far from it.", "",
          f"## Table 4. Which of {ref}'s cavity waters the list has", "",
          "| waters added to the network | waters | breaks closed |", "|---|---|---|",
          f"| cavity waters found by the list, at {ref}'s positions | {ch['found']:,} | {ch['breaks closed by the found waters']:,} |",
          f"| random sets of {ch['found']:,} of the {ch['cavity waters']:,} cavity waters, at {ref}'s positions ({rs['n']:,} sets) | {ch['found']:,} | mean "
          f"{rounded(Fraction(sum(rs['breaks closed']), len(rs['breaks closed'])))}; {LOW:g}th-{HIGH:g}th percentile "
          f"{rs['low']:g}-{rs['high']:g}; lowest-highest {min(rs['breaks closed']):,}-{max(rs['breaks closed']):,} |",
          f"| the list's waters that find them, at the list's own positions | {kf:,} | {ch['breaks closed by those waters of the list']:,} |", "",
          f"| a W9 water is | of all {Z['W9']:,} | of the {Z['in a cavity']:,} cavity waters | of these found by the list |", "|---|---|---|---|"]
    o += [f"| {k} | {cls['W9'][c]:,} | {cls['cavity waters'][c]:,} | {share(cls['found'][c], cls['cavity waters'][c])} |" for c, k in enumerate(KLASS)]
    nc = G["titratable residues of the core"]
    LG = AF["large"]
    o += ["", f"Needed against the rest: the list finds {share(fa, na)} of the needed cavity waters and {share(fb, nb)} of the others. The third row of the first table is a description: "
          f"the random sets are sets of {ref}'s positions, the list's waters lie up to {st['on']:g} A from them. That row has no random counterpart. {AF['found']['waters of the list that find them, not new']:,} "
          f"of its {kf:,} waters of the list are not new waters: they lie within {st['beside']} A of a deposited water of {t}.", "",
          f"## Table 5. Core residues in large groups ({LATER})", "",
          f"| network | core residues in groups of {st['large']} or more titratable residues | with the set's like points in its place | the set among its {n} draws |", "|---|---|---|---|",
          f"| {t} | {big(N[t])} | | |", f"| {t} with W9 | {big(N[f'{t} with W9'])} | | |"]
    for k in SETS:
        x, v = against(S[k], "core residues in large groups")
        o.append(f"| {t} with {'the ' if k != ALLNEW else ''}{k} | {share(x, nc)} | {mean_rng(v)} of {nc:,} | {among(x, v)} |")
    o += ["", f"Other sizes of a large group, added after the review. Each cell: core residues in groups of that many titratable residues or more, of the {nc:,} core residues. "
          f"For a set: its count, then its like points (mean of {n} draws with the lowest and highest), then how many of the draws the set is above.", "",
          f"| a large group holds | {t} | {t} with W9 | with all new waters | with their like points | among its {n} draws | with the new waters of tiers A and B | with their like points | among its {n} draws | "
          f"with the confirmed new waters | with their like points | among its {n} draws |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for i, size in enumerate(LG["sizes"]):
        o.append(f"| {size} or more | {LG['model'][i]:,} | {LG['with W9'][i]:,} | "
                 + " | ".join(f"{LG['sets'][k]['list'][i]:,} | {mean_rng([d[i] for d in LG['sets'][k]['like']])} | {among(LG['sets'][k]['list'][i], [d[i] for d in LG['sets'][k]['like']])}" for k in SETS) + " |")
    lg = [(f"{k}, {size} or more", LG["sets"][k]["list"][i], [d[i] for d in LG["sets"][k]["like"]]) for k in SETS for i, size in enumerate(LG["sizes"])]
    lg_low, lg_top = [nm for nm, x, v in lg if x < min(v)], [nm for nm, x, v in lg if x > max(v)]
    o += ["", f"Of the {len(lg):,} counts of a set in this table, {len(lg_low):,} lie below all {n} draws of the set's like points" + (f" ({'; '.join(lg_low)})" if lg_low else "")
          + f" and {len(lg_top):,} lie above all {n}" + (f" ({'; '.join(lg_top)})" if lg_top else "")
          + f". By chance about {rounded(Fraction(2 * len(lg), n + 1))} of the {len(lg):,} counts would lie above or below all {n} draws (see under Table 2). The {len(lg):,} counts are not "
          f"independent: the {len(LG['sizes'])} sizes are nested thresholds on the same groups (a residue in a group of {max(LG['sizes'])} or more is also in a group of {min(LG['sizes'])} or more), "
          "and tiers A and B and the confirmed new waters are parts of all new waters. One reason can be that like points link to each other more than the list's waters do (Table 8)."]
    o += ["", f"By position along the arm (bins of {AL['bin']:g} A; the axis is the first principal axis of the C-alpha atoms of the seven ND subunits, from ND1 to ND5, zero at the lowest of these atoms; "
          f"a residue stands at the mean of its titratable N and O atoms). Each cell: core residues in groups of {st['large']} or more titratable residues, of the bin's core residues.", "",
          "| along the arm (A) | " + " | ".join(f"{x:g} to {x + AL['bin']:g}" for x in AL["from"]) + " |", "|---|" + "---|" * len(AL["from"])]
    for name_, v in ((t, AL[t]), (f"{t} with W9", AL[f"{t} with W9"]), (f"{t} with all new waters", AL[ALLNEW])):
        o.append(f"| {name_} | " + " | ".join(f"{x:,} of {b:,}" for x, b in zip(v, AL["core residues"])) + " |")
    by_bin = list(zip(*AL["like"]))   # per bin: the draws
    o.append(f"| {t} with their like points ({n} draws) | " + " | ".join(f"{mean_rng(v)} of {b:,}" for v, b in zip(by_bin, AL["core residues"])) + " |")
    o += ["", f"Bin by bin, the count of all new waters is above all {n} of its draws in {sum(x > max(v) for x, v in zip(AL[ALLNEW], by_bin)):,} of the {len(by_bin):,} bins and below all {n} in "
          f"{sum(x < min(v) for x, v in zip(AL[ALLNEW], by_bin)):,}."]
    o += ["", f"## Table 6. The {T['clusters']:,} clusters", "",
          f"| cluster | subunits | along the arm (A) | groups | breaks | closed by the cavity waters alone | W9 waters in its group | closed by all new waters | by their like points | closed by the confirmed new waters | "
          "by the like draws' confirmed points |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    one = lambda x: rounded(Fraction(x), "{:.1f}")  # noqa: E731  a mean of the table, stored with two decimals, printed with one
    tot = {k: 0 for k in ("groups", "breaks", "in_reach", "closed_by_list", "closed_by_confirmed")}
    for r in tables["clusters"]:
        o.append(f"| {r['cluster']} | {r['subunits']} | {r['axis_min']} to {r['axis_max']} | {r['groups']} | {r['breaks']} | {r['in_reach']} | {int(r['waters_9SMI']):,} | {r['closed_by_list']} | "
                 f"{one(r['like_mean'])} ({r['like_lowest']}-{r['like_highest']}) | {r['closed_by_confirmed']} | "
                 f"{one(r['like_confirmed_mean'])} ({r['like_confirmed_lowest']}-{r['like_confirmed_highest']}) |")
        for k in tot:
            tot[k] += int(r[k])
    full = sum(int(r["closed_by_list"]) == int(r["breaks"]) for r in tables["clusters"])
    none = sum(int(r["closed_by_list"]) == 0 for r in tables["clusters"])
    edge = lambda mine, lo, hi: (sum(int(r[mine]) > int(r[hi]) for r in tables["clusters"]), sum(int(r[mine]) < int(r[lo]) for r in tables["clusters"]))  # noqa: E731  clusters above all draws, below all
    CL, OW = AF["clusters"], AF["on ways"]
    if (full, none) != (CL["every break closed"]["list"], CL["no break closed"]["list"]):
        raise ValueError("the clusters closed whole in clusters.csv are not those counted")
    o += [f"| all | | | {tot['groups']:,} | {tot['breaks']:,} | {tot['in_reach']:,} | | {tot['closed_by_list']:,} | {mean_rng(against(a, 'breaks closed')[1])} | "
          f"{tot['closed_by_confirmed']:,} | {mean_rng(against(C, 'breaks closed')[1])} |", "",
          f"Clusters are numbered along the arm. Breaks closed of one cluster: its groups minus the groups left when they are merged along the target pairs the set closes. Like points: mean of {n} draws with the "
          f"lowest and highest. All new waters close every break of {full:,} clusters and no break of {none:,}; a like draw closes every break of {mean_rng(CL['every break closed']['like'])} clusters and no break of "
          f"{mean_rng(CL['no break closed']['like'])}. Cluster by cluster, as a description made after the expectations: the count of all new waters is above all {n} draws in "
          "{:,} of the {:,} clusters and below all {} in {:,}; ".format(edge("closed_by_list", "like_lowest", "like_highest")[0], len(tables["clusters"]), n, edge("closed_by_list", "like_lowest", "like_highest")[1])
          + "the count of the confirmed new waters is above all {} draws in {:,} and below all {} in {:,}. ".format(n, edge("closed_by_confirmed", "like_confirmed_lowest", "like_confirmed_highest")[0], n,
                                                                                                                  edge("closed_by_confirmed", "like_confirmed_lowest", "like_confirmed_highest")[1])
          + "`clusters.csv` holds these rows with the core residues of each cluster (as `ND4:GLU123`); its column `in_reach` is the column *closed by the cavity waters alone*. "
          f"`pairs.csv` has one row for each of the {WY['pairs']:,} pairs of core groups that W9 joins ({WY['in 9SMI']:,}) or that all new waters join ({WY['joined by all new waters']:,}; "
          f"{WY['in 9SMI and closed by all new waters']:,} are both): the fewest {ref} waters on a way between the two groups, how many of the {n} like draws close the pair, and the list's waters on one way with "
          f"the fewest of them, each as rank:tier:confirmed. `bridges_{t}.pdb` and `bridges_{t}.pml` show the {J['viewer']['1'] + J['viewer']['2']:,} W9 waters in the groups of the clusters "
          f"({J['viewer']['1']:,} of them needed) and the {WY['list waters on the ways']:,} new waters of the list on these ways ({WY['of them confirmed']:,} confirmed) in PyMOL. "
          f"Of the {WY['list waters on the ways']:,}, {OW['target pairs']['waters']:,} lie on the way of a target pair ({share(OW['target pairs']['confirmed'], OW['target pairs']['waters'])} confirmed) and "
          f"{OW['other pairs only']['waters']:,} only on ways of pairs that {ref} does not join ({share(OW['other pairs only']['confirmed'], OW['other pairs only']['waters'])} confirmed). "
          f"Of all new waters {share(Z['confirmed'], Z['new'])} are confirmed.", "",
          *table7(J), "", *table8(J), "", *table9(J), "", *table10(J), "",
          "## Written down before the run", "",
          "| | about | measure | forecast, as written | value | like points, or the random sets | | verdict |", "|---|---|---|---|---|---|---|---|", *verdict_rows(J)]
    parts = [(k, p) for k, e in E.items() if k != "size" for p in e["parts"]]
    lost = [f"{k} ({p['measure']}: forecast {p['forecast'].split(' (')[0]}, found {p['side']})" if "side" in p else f"{k} ({p['measure']})" for k, p in parts if p["verdict"] != "holds"]
    ctl = J["control"]
    cp = [b / m for b, m in zip(ctl["breaks closed"], ctl["all merges"])]
    by_draws = lambda d: (sum(v for k, v in d.items() if int(k) > 0), sum(v for k, v in d.items() if 2 * int(k) >= n))  # noqa: E731  target pairs closed by at least one like draw, by half of them or more
    DS, link = AF["distances"], f"{st['link']:g}"
    o += ["", f"{sum(p['verdict'] == 'holds' for _, p in parts)} of the {len(parts)} forecasts hold" + (f"; not: {'; '.join(lost)}." if lost else ".")
          + f" Size forecast (not a verdict on the list): {E['size']['about']}. They close {E['size']['value']:,}: {'inside' if E['size']['inside'] else 'outside'} the forecast.", "",
          f"These lines were written after a pilot on the two deposited models and after the control's level was measured with the map page's {len(cp)} draws of like points (breaks closed "
          f"{min(ctl['breaks closed'])}-{max(ctl['breaks closed'])}, precision {rounded(min(cp), '{:.2f}')}-{rounded(max(cp), '{:.2f}')}), and before any water of the list was added to the network. "
          f"With {n} draws a like draw comes out *above every draw* of the others 1 time in {n + 1}. One merge can turn a verdict at the edge of the range.", "",
          *changed(J), "", *changed2(J), "",
          "## Limits", "",
          f"- **One pair of structures, in two states of the enzyme.** {t} is \"{J['titles'][t]}\", {ref} is \"{J['titles'][ref]}\". A water or a link of one state need not exist in the other. "
          f"The targets are what {ref}'s waters join in {t}'s model.",
          f"- **A link is a distance** between N and O atoms ({st['link']} A). The models have no hydrogens, so a link is not a proven hydrogen bond. The counts change with this distance (Table 7): "
          f"{ref} closes " + ", ".join(f"{DS[r]['targets']['breaks']:,} breaks at {r} A" for r in DS) + f". The expectations were written and judged at {link} A only.",
          "- **A closed break is geometry.** It says that waters at these positions would link two groups of residues. It does not show that protons move there, and the page names no proton path.",
          f"- **Like points close many of the same breaks, and they are not chance.** Like points close {mean_rng(against(a, 'breaks closed')[1])} of the {T['breaks']:,} breaks, the list {a['list']['breaks closed']:,}. "
          f"Of the {WY['in 9SMI and closed by all new waters']:,} target pairs the list closes, {by_draws(WY['closed by the list, by like draws'])[0]:,} are also closed by at least one of the "
          f"{n} like draws and {by_draws(WY['closed by the list, by like draws'])[1]:,} by half of them or more. Of the {WY['in 9SMI'] - WY['in 9SMI and closed by all new waters']:,} target pairs the list does not "
          f"close, {by_draws(WY['not closed by the list, by like draws'])[0]:,} are closed by at least one draw and {by_draws(WY['not closed by the list, by like draws'])[1]:,} by half of them or more. "
          "So a break closed by the list does not show that the water is there. Like points are another dense filling of the same cavities (Table 8), so *no better than like points* does not mean "
          "no better than chance in the protein. The page has no control that stands for chance in the protein.",
          "- **The precision comparison is not like for like.** Like points link to each other more than the list's waters do (Table 8). The page does not measure what that does to their merges, "
          "so it cannot say whether the list is more precise than like points.",
          f"- **Which points count as confirmed depends on the carry** between the two structures. Tables 3 and 7 and E3 use the map page's carry. Table 10 gives the confirmed rows a second time "
          f"under another carry: it confirms {C2['list']['points']:,} new waters where the first confirms {Z['confirmed']:,}, and "
          + ("the list's place among the draws changes at one distance or more. " if turn2 else "the list's place among the draws stays as it is at every distance. ") + "No third way of carrying a point was tried.",
          f"- **The cavity grid.** The list's new waters and the like points stand on cavity grid points of {t}, {st['beside']} A or more from every non-water atom "
          f"({RC['new waters nearer than the spacing to an atom']:,} of the {Z['new']:,} new waters lie closer). The cavity waters alone close {cav['breaks']:,} of the {T['breaks']:,} breaks; the other "
          f"{T['breaks'] - cav['breaks']:,} are closed only when W9 waters outside the cavity grid are added as well. That does not put them out of the list's reach: beyond the {cav['breaks']:,} the list "
          f"closes {beyond(a)[0]:,} breaks and like points {mean_rng(beyond(a)[1])} ({among(*beyond(a))}; made after the expectations). Points on the grid can join the same groups another way, "
          f"and a water of the list can lie close to a W9 water that is off the grid: {RC['with a water of the list on it']:,} of the {RC['W9 outside the cavities']:,} W9 waters outside the cavity grid have a "
          f"water of the list within {st['on']:g} A ({RC['with a new water of the list on it']:,} of them a new water). Of the {cls['W9'][0]:,} needed W9 waters, {RC['needed W9 outside the cavities']:,} lie "
          f"outside the cavity grid, and {RC['needed, with a water of the list on it']:,} of these has a water of the list within {st['on']:g} A. "
          f"{RC['W9 nearer than the spacing to an atom']:,} of the {Z['W9']:,} W9 waters lie closer than {st['beside']} A to a non-water atom of {t} "
          f"({RC['of them cavity waters']:,} of them cavity waters, {RC['of them needed']:,} of them needed). No new water of the list and no like point can stand at exactly such a position, because both "
          f"keep {st['beside']} A from every atom; they can only stand near it.",
          "- **No residue list from the literature was used.** The core is the seven ND subunits and the residues are all their Asp, Glu, His, Lys, Arg and Tyr. The page does not say which of them carry protons.", "",
          "## What the check covers", "", *check_covers(), ""]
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


# ----------------------------------------------------------------------------- self-check
# The check reads both structure files again with where.py's second parser and takes the network of the deposited model from where.Net2 (plain distances, a union-find):
# nothing of wires.Net, wires.parts or the class Core above is used for the numbers it compares with. What this page adds is counted again here with other code: every group
# of the model is one node, points are added by explicit links, the pairs of core groups are explicit sets, and the groups come from a union-find. The like points are drawn
# again with wires.py's draw, then tested and counted with the check's code. The brief fixes the number of draws (20) and no seed: the seed is made from the two structures'
# names (as where.py makes it, and again in recount below) and the streams of random numbers are typed in the script (TAG) and typed again here (TAG2).
# The numbers and the expectations typed below are the brief's.
R_LINK2, ON2, BESIDE2, CLASH2, G_INT2, BIG2, BIN2 = 3.5, 1.0, 2.4, 2.0, 0.45, 5, 20.0
N_DRAWS2, N_PICK2, SEED_PICK2, LOW2, HIGH2, POINTS2, SIZE2 = 20, 1000, 20261224, 2.5, 97.5, 14.0, (26, 36)
ALL2, AB2, CONF2 = "all new waters", "new waters of tiers A and B", "confirmed new waters"
SETS2 = (ALL2, AB2, CONF2)
TAG2 = {ALL2: 23, AB2: 29, CONF2: 31}
ROWS2 = ("points", "all merges", "breaks closed", "breaks closed in reach", "pairs joined", "target pairs closed")
LARGE2 = "core residues in large groups"
SIDE_W = ("above every draw", "below every draw", "inside the draws' range")
HOLDS = {True: "holds", False: "does not hold"}
ND2 = ("ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6")
KLASS2 = ("needed", "in a group that joins core groups, not needed alone", "other")
# the numbers of the task's definitions, typed from the brief
BRIEF = {"groups": 1841, "groups that hold a titratable residue": 1573, "core groups": 234, "W9": 2720, "W9 in a cavity": 1142, "target pairs": 182, "groups in a target pair": 96,
         "clusters": 28, "breaks": 68, "breaks closed by the cavity waters alone": 33, "new": 2366, "confirmed": 704, "found": 684}
# the expectations as committed before the run, typed from the brief: about, then (measure, forecast as written) for each part
FORECAST = {"E1": ("breaks closed by all 2,366 new waters, against like points", (("breaks closed", "inside the draws' range or below it (holds if not above every draw)"),)),
            "E2": ("precision of all new waters, against like points", (("precision", "above every draw"),)),
            "E3": ("the 704 confirmed new waters alone, against each like draw's own confirmed points",
                   (("breaks closed", "above every draw"), ("breaks closed per 100 confirmed points", "not above every draw"))),
            "E4": ("breaks closed by the 684 found 9SMI-only waters at 9SMI's positions, against 1,000 random sets of 684 of the 1,142",
                   (("breaks closed", "inside the 2.5th-97.5th percentile range (ends included)"),
                    ("share found among the needed cavity waters against the share among the others", "within 14 points"))),
            "E5": ("the new waters of tiers A and B, against like points drawn for them", (("breaks closed", "inside the draws' range"), ("precision", "above every draw")))}
SIZE_TEXT = "all new waters close 26-36 of the 68 breaks"
# what the fix round added (the key "after" of bridges.json), typed from its description: the link distances of Table 7, the further draws and their stream, the two stricter controls
# and their streams, the sizes of a large group, the classes of Table 9 (label, from, to), the two other rules for W9 (kept from this distance of a deposited water on; None: no rule)
DIST2 = (3.2, 3.5, 3.8)
N_MORE2, TAG_MORE2 = 100, 37
AWAY2 = ("away from the list", "away from the list and from W9")
TAG_AWAY2 = {AWAY2[0]: 41, AWAY2[1]: 43}
SIZES2 = (3, 4, 5, 6, 8, 10)
WIDTH2 = (("1", 1, 1), ("2", 2, 2), ("3 or 4", 3, 4), ("5 or more", 5, None))
APART2 = (1.0, None)
FIRST2 = "491a1cb"
SLIM2 = ("points", "all merges", "breaks closed")
KEYS_AFTER = ("settings", "distances", "further", "overlap", "controls", "links", "reach", "large", "clusters", "on ways", "found", "by fewest", "w9 rules")
# what the round after the second review added (the key "after2"), typed from its description: the commit whose key "after" the second review counted, the keys, and the rule
# of the second carry (C-alpha pairs within 12 A of the point, at least 4, pairs more than 2 A apart after the fit dropped once, room of 2.0 A)
SECOND2 = "18078fc"
KEYS_AFTER2 = ("settings", "levels", "ties", "by fewest", "second carry")
LOCAL2 = {"C-alpha atoms within": 12.0, "pairs at least": 4, "pairs dropped beyond": 2.0, "room": 2.0}
CARRY_DRAWS = 5   # the like draws of all new waters whose states line 5 holds against the check's own carry, together
# the viewer's legend: words that the line of each chain must hold
LEGEND2 = {"1": ("9SMI water", "needed"), "2": ("other 9SMI water",), "3": ("new water of the list", ", confirmed"), "4": ("new water of the list", "not confirmed")}
# 9SMI's waters carried into 7R44: the script's carry (xstruct.py, the map page's) against the check's own (where.carry3, the rigid fit of the C-alpha pairs within 12 A).
# Measured on the 2,720 W9 waters: all of them fitted by the check's carry, 99.5% within 0.25 A of it. The limits are the map page's for its 9SMI-only waters
BACK_R, BACK_SHARE, BACK_FIT = WH.BACK_R, WH.BACK_SHARE, WH.AGREE_COMP


def w_mean(v):
    return math.fsum(v) / len(v)


def w_side(x, v):
    """the brief's words: above every draw (strictly greater than the highest), below every draw (strictly less than the lowest), otherwise inside the draws' range"""
    s = sorted(v)
    return SIDE_W[0] if x > s[-1] else SIDE_W[1] if x < s[0] else SIDE_W[2]


def w_pctl(v, q):
    """the q-th percentile by straight-line interpolation between the sorted values"""
    s = sorted(v)
    pos = (len(s) - 1) * q / 100.0
    lo = int(math.floor(pos))
    return float(s[lo]) if lo + 1 >= len(s) else float(s[lo] + (pos - lo) * (s[lo + 1] - s[lo]))


def w_rng(v):
    return f"{min(v):,}" if min(v) == max(v) else f"{min(v):,}-{max(v):,}"


def w_prec(t):
    return t["breaks closed"] / t["all merges"] if t["all merges"] else float("nan")


def w_rate(t):
    return 100.0 * t["breaks closed"] / t["points"] if t["points"] else float("nan")


def q_dec(text):
    """a number written with decimals ("12.35"), as a ratio of whole numbers"""
    s = str(text).strip()
    neg, s = s.startswith("-"), s.lstrip("+-")
    whole, _, part = s.partition(".")
    p = int(whole or "0") * 10 ** len(part) + int(part or "0")
    return (-p if neg else p, 10 ** len(part))


def q_round(x, nd=1, comma=True):
    """the ratio x = (p, q) of two whole numbers printed with nd decimals: worked out exactly and then rounded, a value exactly half-way goes up. The page's one rounding rule,
    by the check's own whole-number arithmetic (no division of floats, no format of Python rounds here). None, or a ratio with nothing below the line: not defined"""
    if x is None or not x[1]:
        return "not defined"
    p, q = (x[0], x[1]) if x[1] > 0 else (-x[0], -x[1])
    k = (2 * p * 10 ** nd + q) // (2 * q)   # the whole number below p/q * 10^nd + 1/2, or that number itself
    sign, k = ("-", -k) if k < 0 else ("", k)
    whole, part = divmod(k, 10 ** nd)
    return sign + (f"{whole:,}" if comma else str(whole)) + (f".{part:0{nd}d}" if nd else "")


def q_cmp(x, y):
    """1, 0 or -1 as the ratio x is greater than y, equal to it or less (cross-multiplied whole numbers); None if one of them is not defined"""
    if x is None or y is None or not x[1] or not y[1]:
        return None
    l, r = x[0] * y[1], y[0] * x[1]   # what stands below the line is a count: greater than zero
    return (l > r) - (l < r)


def q_all(v):
    """whole numbers as ratios; ratios stay"""
    return [x if x is None or isinstance(x, tuple) else (int(x), 1) for x in v]


def q_ends(v):
    """the lowest and the highest of ratios"""
    lo = hi = v[0]
    for x in v[1:]:
        lo, hi = (x if q_cmp(x, lo) < 0 else lo), (x if q_cmp(x, hi) > 0 else hi)
    return lo, hi


def q_mean(v):
    """the mean of ratios, as a ratio: the exact sum over a common denominator"""
    L = 1
    for _, q in v:
        L = L * q // math.gcd(L, q)
    return (sum(p * (L // q) for p, q in v), L * len(v))


def q_mr(v, nd=1, ends=0, comma=True):
    """mean (lowest-highest) of whole numbers or ratios: the mean with nd decimals, the ends with `ends` decimals"""
    v = q_all(v)
    if any(x is None or not x[1] for x in v):
        return "not defined"
    lo, hi = q_ends(v)
    return f"{q_round(q_mean(v), nd, comma)} ({q_round(lo, ends, comma)}-{q_round(hi, ends, comma)})"


def q_share(a, b):
    return f"{a:,} of {b:,} ({q_round((100 * a, b), 1, False)}%)"


def q_pct(parts):
    """a share of every draw, each given as (part, whole): the mean share in per cent with the lowest and the highest"""
    v = [(100 * a, b) for a, b in parts]
    lo, hi = q_ends(v)
    return f"{q_round(q_mean(v), 1, False)}% ({q_round(lo, 1, False)}-{q_round(hi, 1, False)}%)"


def q_split(x, v):
    """how many of the values v lie above x, equal it, lie below it"""
    x = x if x is None or isinstance(x, tuple) else (int(x), 1)
    c = [q_cmp(d, x) for d in q_all(v)]
    return sum(1 for k in c if k == 1), sum(1 for k in c if k == 0), sum(1 for k in c if k == -1)


def q_among(x, v, long=False):
    """where a value lies among its draws, as a count: how many draws it is above, how many it equals. long: the words of a sentence, otherwise of a cell"""
    up, eq, _ = (lambda s: (s[2], s[1], s[0]))(q_split(x, v))
    if long:
        return f"above {up} of the {len(v)} draws" + (f" and equal to {eq}" if eq else "")
    return f"above {up} of {len(v)}" + (f", equal to {eq}" if eq else "")


def q_side(x, v):
    """the three words of the expectations for a value against its draws; a tie with the highest or the lowest draw is inside"""
    above, equal, below = q_split(x, v)
    return SIDE_W[0] if below == len(v) else SIDE_W[1] if above == len(v) else SIDE_W[2]


def q_val(t, kind):
    """one measure of a scored set as a ratio of whole numbers: precision = breaks closed / all merges, per 100 points = 100 * breaks closed / points; None where not defined"""
    if kind == "precision":
        return (t["breaks closed"], t["all merges"]) if t["all merges"] else None
    if kind == "per 100 points":
        return (100 * t["breaks closed"], t["points"]) if t["points"] else None
    return (t[kind], 1)


def differ(want, got, path=""):
    """places where two nested counts differ, either way"""
    if isinstance(want, dict):
        if not isinstance(got, dict):
            return [f"{path}: {str(got)[:40]} in the file, a table of counts expected"]
        bad = [x for k in want for x in (differ(want[k], got[k], f"{path}/{k}") if k in got else [f"{path}/{k}: missing in the file"])]
        return bad + [f"{path}/{k}: in the file, not counted by the check" for k in got if k not in want]
    if isinstance(want, (list, tuple)) and isinstance(got, (list, tuple)) and len(want) == len(got) and want and isinstance(want[0], (dict, list, tuple)):
        return [x for n, (w_, g_) in enumerate(zip(want, got)) for x in differ(w_, g_, f"{path}[{n + 1}]")]
    same = list(want) == list(got) if isinstance(want, (list, tuple)) and isinstance(got, (list, tuple)) else want == got and type(want) is type(got) or (
        isinstance(want, (int, float)) and isinstance(got, (int, float)) and not isinstance(want, bool) and not isinstance(got, bool) and want == got)
    return [] if same else [f"{path}: {str(got)[:60]} in the file, {str(want)[:60]} counted again"]


def beside(X, Y, r, block=64):
    """index pairs (i of X, j of Y) within r, with their distances, by plain distances. The points of X are taken in the order of their first coordinate, and a block of them is held
    against the slab of Y beside it only: inside the slab every distance is worked out, as where.near2 does over all points"""
    X, Y = np.asarray(X, float).reshape(-1, 3), np.asarray(Y, float).reshape(-1, 3)
    ox, oy = np.argsort(X[:, 0], kind="stable"), np.argsort(Y[:, 0], kind="stable")
    xs, ys = X[ox], Y[oy]
    I, J_, Dd = [np.zeros(0, int)], [np.zeros(0, int)], [np.zeros(0)]
    for k in range(0, len(xs), block):
        x = xs[k:k + block]
        lo, hi = int(np.searchsorted(ys[:, 0], x[0, 0] - r - 1e-6, "left")), int(np.searchsorted(ys[:, 0], x[-1, 0] + r + 1e-6, "right"))
        if hi > lo:
            d = np.sqrt(((x[:, None, :] - ys[None, lo:hi, :]) ** 2).sum(2))
            i, j = np.nonzero(d <= r)
            I.append(ox[k + i]), J_.append(oy[lo + j]), Dd.append(d[i, j])
    return np.concatenate(I), np.concatenate(J_), np.concatenate(Dd)


def with_one(X, Y, r, less=False):
    """per point of X: does a point of Y lie within r of it (less: closer than r), by plain distances"""
    I, _, Dd = beside(X, Y, r)
    out = np.zeros(len(np.asarray(X).reshape(-1, 3)), bool)
    out[I[Dd < r] if less else I] = True
    return out


class Again:
    """the network of one model again, on where.Net2 (the file read by the second parser, plain distances): every group of the model is one node; points are added by
    explicit links and the groups come from the check's own union-find"""

    def __init__(self, net, names):
        self.net, self.r, self.nR, self.names = net, net.r, net.nR, names
        p = list(net.p)
        root = [WH.find(p, n) for n in range(len(p))]
        num = {g: k for k, g in enumerate(dict.fromkeys(root))}
        self.of = [num[g] for g in root]                                              # node of the model -> its group
        self.nG = len(num)
        self.arm = [bool(v) for v in net.arm]
        self.core = sorted({self.of[n] for n in range(self.nR) if self.arm[n]})       # the core groups
        self.sub = [names.get(lb.split(":")[0], "") for lb in net.rlabel]
        self.name = [f"{s}:{lb.split(':')[1]}" for s, lb in zip(self.sub, net.rlabel)]
        self.res = {g: [n for n in range(self.nR) if self.arm[n] and self.of[n] == g] for g in self.core}   # the core residues of each core group, in file order

    def links(self, pts, slow=False):
        """the points' links: per point the groups of the model it links to, and the pairs of points within r. slow: by where.Net2.links and where.near2, over all atoms (the
        check's first way; recount holds the quick search against it)"""
        pts = np.asarray(pts, float).reshape(-1, 3)
        if not len(pts):
            return [], []
        if slow:
            return [sorted({self.of[n] for n in L}) for L in self.net.links(pts)], sorted((int(i), int(j)) for i, j in WH.near2(pts, pts, self.r) if i < j)
        gl = [set() for _ in pts]
        for i, j in zip(*(v.tolist() for v in beside(pts, self.net.ax, self.r)[:2])):
            gl[i].add(self.of[int(self.net.an[j])])
        for i, j in zip(*(v.tolist() for v in beside(pts, self.net.wx, self.r)[:2])):
            gl[i].add(self.of[self.nR + j])
        return [sorted(g) for g in gl], sorted((i, j) for i, j in zip(*(v.tolist() for v in beside(pts, pts, self.r)[:2])) if i < j)

    def spread(self, E):
        """how the points of a set lie to each other: the links between two of its points, and the points with at least one link to a node of a core group"""
        gl, pp = E
        core = set(self.core)
        return {"links between points": len(pp), "points linked to a core group": sum(1 for gs in gl if any(g in core for g in gs))}

    def short(self, joined, target):
        """all merges and breaks closed of a set of points, from the pairs of core groups it joins"""
        return {"all merges": len(self.core) - self.left(joined), "breaks closed": len(self.core) - self.left(joined & target)}

    def core_sizes(self, lab):
        """per core residue: the titratable residues of its group"""
        size = Counter(lab[self.of[n]] for n in range(self.nR))
        return [size[lab[self.of[n]]] for n in range(self.nR) if self.arm[n]]

    def groups(self, E, keep=None):
        """the group of every model group and of every point (the points are the last nodes). keep: the points that stay"""
        gl, pp = E
        p = list(range(self.nG + len(gl)))
        for c, gs in enumerate(gl):
            if keep is None or keep[c]:
                for g in gs:
                    WH.Net2.join(p, self.nG + c, g)
        for i, j in pp:
            if keep is None or (keep[i] and keep[j]):
                WH.Net2.join(p, self.nG + i, self.nG + j)
        return [WH.find(p, k) for k in range(len(p))]

    def pairs(self, lab):
        """the explicit set of the pairs of core groups that lie in one group"""
        by = {}
        for g in self.core:
            by.setdefault(lab[g], []).append(g)
        return {(g, h) for m in by.values() for i, g in enumerate(m) for h in m[i + 1:]}

    def left(self, pairs, among=None):
        """the groups left when the core groups (or those of `among`) are merged along these pairs"""
        among = self.core if among is None else among
        k = {g: i for i, g in enumerate(among)}
        p = list(range(len(k)))
        for g, h in pairs:
            if g in k and h in k:
                WH.Net2.join(p, k[g], k[h])
        return len({WH.find(p, i) for i in range(len(p))})

    def large(self, lab):
        """per titratable residue: does its group hold BIG2 or more titratable residues"""
        size = Counter(lab[self.of[n]] for n in range(self.nR))
        return [size[lab[self.of[n]]] >= BIG2 for n in range(self.nR)]

    def tally(self, lab, target=None, reach=None):
        """the brief's measures of a set of points, from the groups after it is added"""
        joined, lg = self.pairs(lab), self.large(lab)
        t = {"all merges": len(self.core) - self.left(joined), "pairs joined": len(joined), LARGE2: sum(1 for n in range(self.nR) if self.arm[n] and lg[n])}
        if target is not None:
            t.update({"breaks closed": len(self.core) - self.left(joined & target), "breaks closed in reach": len(self.core) - self.left(joined & target & reach),
                      "target pairs closed": len(joined & target)})
        return t

    def text(self, gs):
        """the core residues of these groups as ND4:GLU123, by subunit and file order"""
        return " ".join(self.name[n] for n in sorted((n for g in gs for n in self.res[g]), key=lambda n: (ND2.index(self.sub[n]), n)))

    def subs(self, gs):
        return sorted({self.sub[n] for g in gs for n in self.res[g]}, key=ND2.index)


def axis2(R, names):
    """the arm's axis again: the C-alpha atoms of the amino acids (N, CA and C present) of the seven ND chains; the eigenvector of their covariance with the largest
    eigenvalue, turned to point from ND1 to ND5; zero at the lowest of these atoms"""
    key = list(zip(R["chain"].tolist(), R["resid"].tolist(), R["res"].tolist()))
    back = {}
    for k, n in zip(key, R["name"].tolist()):
        if n in ("N", "C"):
            back.setdefault(k, set()).add(n)
    ca = np.array([n == "CA" and e == "C" and not w and k[0] in names and len(back.get(k, ())) == 2 for k, n, e, w in zip(key, R["name"].tolist(), R["el"].tolist(), R["water"].tolist())], bool)
    x = R["xyz"][ca]
    c = x.mean(0)
    u = np.linalg.eigh(np.cov((x - c).T))[1][:, -1]
    cen = {names[ch]: R["xyz"][ca & (R["chain"] == ch)].mean(0) for ch in names}
    u = -u if (cen["ND5"] - cen["ND1"]) @ u < 0 else u
    pr = (x - c) @ u
    return {"c": c, "u": u, "zero": float(pr.min()), "length": float(pr.max() - pr.min())}


def graph_of(nG, E):
    """neighbours of every node of a network with points added: the model's groups first, then the points"""
    gl, pp = E
    adj = [[] for _ in range(nG + len(gl))]
    for c, gs in enumerate(gl):
        for g in gs:
            adj[nG + c].append(g), adj[g].append(nG + c)
    for i, j in pp:
        adj[nG + i].append(nG + j), adj[nG + j].append(nG + i)
    return adj


WAY = 10 ** 9  # one added point on a way weighs more than any sum of ranks


def fewest(adj, nG, src, cost):
    """the check's own search from the group src: per node the smallest (added points on a way) * WAY + (sum of their costs). A group on the way costs nothing"""
    best, heap = {src: 0}, [(0, src)]
    while heap:
        d, v = heapq.heappop(heap)
        if d > best[v]:
            continue
        for u in adj[v]:
            nd_ = d + (WAY + cost[u - nG] if u >= nG else 0)
            if u not in best or nd_ < best[u]:
                best[u] = nd_
                heapq.heappush(heap, (nd_, u))
    return best


def needed2(N, E, lab, n_pts):
    """per added point: is it needed (left out alone, at least one pair of core groups comes apart), and does it lie in a group that joins core groups.
    Each group of the larger network is taken alone: its points, its links, its core groups; one union-find for every point left out"""
    gl, pp = E
    by = {}
    for g in N.core:
        by.setdefault(lab[g], []).append(g)
    comp = [lab[N.nG + k] for k in range(n_pts)]
    joins = {c for c, m in by.items() if len(m) >= 2}
    pts_of, pp_of = {}, {}
    for k in range(n_pts):
        if comp[k] in joins:
            pts_of.setdefault(comp[k], []).append(k)
    for i, j in pp:
        if comp[i] in joins:
            pp_of.setdefault(comp[i], []).append((i, j))
    needed = [False] * n_pts
    for c, pts in pts_of.items():
        cg = by[c]
        full = len(cg) * (len(cg) - 1) // 2
        for out in pts:
            p = {}

            def find(x):
                p.setdefault(x, x)
                while p[x] != x:
                    p[x] = p[p[x]]
                    x = p[x]
                return x
            for k in pts:
                if k != out:
                    for g in gl[k]:
                        x, y = find(N.nG + k), find(g)
                        if x != y:
                            p[x] = y
            for i, j in pp_of.get(c, ()):
                if i != out and j != out:
                    x, y = find(N.nG + i), find(N.nG + j)
                    if x != y:
                        p[x] = y
            still = sum(1 for i, g in enumerate(cg) for h in cg[i + 1:] if find(g) == find(h))
            needed[out] = still < full
    return needed, [c in joins for c in comp]


def held_back(Xw, ref_pos, x9):
    """the carry clause of line 2: 9SMI's waters (at their positions in 9SMI, ref_pos) carried into 7R44 by the check's own fit, against the positions x9 that the script's carry
    gives them. Returns the share that the check's fit can carry, and of those the share within BACK_R of the script's position"""
    back = WH.carry3(Xw["local_back"], ref_pos)
    fb = ~np.isnan(back[:, 0])
    return float(fb.mean()), float((np.linalg.norm(back[fb] - x9[fb], axis=1) <= BACK_R).mean()) if fb.any() else 0.0


def recount(a, D, S, Xw):
    """every count of the page again, in the layout of bridges.json, with the rows of the two CSV files and what the lines of the check need beside them.
    Xw: where.independent (the second parser's atoms, where.Net2 of the deposited model, search trees, the check's own fits)"""
    t, ref, R, Rr, names, T = a.target, a.ref_name, Xw["R"], Xw["Rref"], Xw["head"][1], Xw["trees"]
    plain_draw, plain_carry = getattr(W.draw, "plain", W.draw), getattr(S["carry"], "plain", S["carry"])
    N = Again(Xw["net2"], names)
    nC, base = len(N.core), list(range(N.nG))
    G, Q = {}, {"N": N}
    G["groups"] = {"groups": N.nG, "groups that hold a titratable residue": len({N.of[n] for n in range(N.nR)}), "core groups": nC, "titratable residues": N.nR,
                   "titratable residues of the core": sum(N.arm), "deposited waters": len(N.net.wx)}
    # the list as the map page's two files give it: rank, tier, confirmed; the 9SMI-only waters with their found flags
    A_rows = list(csv.DictReader(open(os.path.join(a.where, f"new_waters_{t}.csv"))))
    B_rows = list(csv.DictReader(open(os.path.join(a.where, f"waters_{ref}_only.csv"))))
    rank = np.array([int(r["rank"]) for r in A_rows], int)
    lx = S["xyz"][rank - 1]
    member = {ALL2: np.ones(len(rank), bool), AB2: np.array([r["tier"] in ("A", "B") for r in A_rows], bool), CONF2: np.array([r["in_9SMI"] == "on" for r in A_rows], bool)}
    Q.update({"A_rows": A_rows, "B_rows": B_rows, "rank": rank, "lx": lx, "tier_of": {int(r["rank"]): r["tier"] for r in A_rows}, "conf_of": {int(r["rank"]): int(r["in_9SMI"] == "on") for r in A_rows},
              "list_off": float(np.abs(lx - np.array([[float(r[c]) for c in "xyz"] for r in A_rows])).max()), "pub_off": float(np.abs(lx - Xw["pub"][rank - 1]).max())})
    # W9 by the check's own rule, from the positions the map page's carry gives 9SMI's waters (read here by the second parser)
    ref_w = Rr["xyz"][Rr["water_O"]]
    out = X.carry(D["B"], D["A"], X.match_chains(D["B"], D["A"])[0], ref_w)[3]
    fit = ~np.isnan(out[:, 0])
    ok = fit.copy()
    room, d_wat = fit.copy(), np.full(len(out), np.inf)
    room[fit], d_wat[fit] = T["heavy"].query(out[fit])[0] >= CLASH2, T["wat"].query(out[fit])[0]
    ok = room & (d_wat > BESIDE2)
    w9 = np.flatnonzero(ok)
    x9 = out[w9]
    cav = cKDTree(D["L"]["xyz"]).query(x9)[0] <= G_INT2
    n9 = len(w9)
    Q.update({"x9": x9, "cav": cav, "w9": w9, "out": out, "room": room, "d_wat": d_wat, "ref_w9": ref_w[w9], "carry3": held_back(Xw, ref_w[w9], x9)})
    bx = np.array([[float(r[c]) for c in "xyz"] for r in B_rows], float).reshape(-1, 3)
    Q["cav_off"] = float(np.abs(bx - x9[cav]).max()) if len(bx) == int(cav.sum()) else float("inf")
    found = np.zeros(n9, bool)
    if len(bx) == int(cav.sum()):
        found[np.flatnonzero(cav)[np.array([int(r["found_by_list"]) == 1 for r in B_rows], bool)]] = True
    d_pub = cKDTree(Xw["pub"]).query(x9)[0]
    Q["found_off"] = int(((d_pub <= ON2) != found)[cav & (np.abs(d_pub - ON2) > 2e-3)].sum())   # the map page's flags against plain distances to the published list's printed positions
    # the target
    E9 = N.links(x9)
    E9_slow, EL_slow = N.links(x9, slow=True), (N.links(lx), N.links(lx, slow=True))
    Q["links_off"] = E9 != E9_slow or EL_slow[0] != EL_slow[1]   # the check's two searches for links, on W9 and on the list's new waters
    lab9, lab_cav = N.groups(E9), N.groups(E9, keep=cav.tolist())
    TP, RP = N.pairs(lab9), N.pairs(lab_cav)
    by9 = {}
    for g in N.core:
        by9.setdefault(lab9[g], []).append(g)
    clus = {c: m for c, m in by9.items() if len(m) >= 2}
    t9, t_cav = N.tally(lab9, TP, RP), N.tally(lab_cav, TP, RP)
    G["targets"] = {"pairs": len(TP), "groups": sum(len(m) for m in clus.values()), "breaks": nC - N.left(TP), "clusters": len(clus),
                    "cavity waters alone": {"breaks": nC - N.left(RP), "pairs": len(RP)}}
    # the axis, the bins, the numbers of the groups and of the clusters
    ax = axis2(R, names)
    at = (N.net.ax - ax["c"]) @ ax["u"] - ax["zero"]
    pos = [w_mean(at[N.net.an == n].tolist()) for n in range(N.nR)]
    armv = np.array(N.arm, bool)
    b_lo = int(math.floor(min(p for p, m in zip(pos, N.arm) if m) / BIN2))
    bin_of = np.array([int(math.floor(p / BIN2)) - b_lo for p in pos], int)
    n_bin = int(bin_of[armv].max()) + 1
    by_bin = lambda lg: [int(((bin_of == b) & armv & np.array(lg, bool)).sum()) for b in range(n_bin)]  # noqa: E731
    gpos = {g: w_mean([pos[n] for n in N.res[g]]) for g in N.core}
    gnum = {g: k + 1 for k, g in enumerate(sorted(N.core, key=lambda g: (gpos[g], g)))}
    span = {c: (min(float(at[N.net.an == n].min()) for g in m for n in N.res[g]), max(float(at[N.net.an == n].max()) for g in m for n in N.res[g])) for c, m in clus.items()}
    c_order = sorted(clus, key=lambda c: (span[c][0], min(gnum[g] for g in clus[c])))
    cnum = {c: k + 1 for k, c in enumerate(c_order)}
    Q.update({"gnum": gnum, "group_of": {v: k for k, v in gnum.items()}, "TP": TP})
    # needed, in a group that joins core groups, other
    needed, in_join = needed2(N, E9, lab9, n9)
    klass = np.where(np.array(needed, bool), 0, np.where(np.array(in_join, bool), 1, 2))
    G["classes"] = {"W9": [int((klass == c).sum()) for c in range(3)], "cavity waters": [int(((klass == c) & cav).sum()) for c in range(3)], "found": [int(((klass == c) & found).sum()) for c in range(3)]}
    # the random sets of cavity waters
    rng, idx_cav, n_found = np.random.default_rng(SEED_PICK2), np.flatnonzero(cav), int(found.sum())
    closed = lambda lab: nC - N.left(N.pairs(lab) & TP)  # noqa: E731
    picks = []
    for _ in range(N_PICK2):
        keep = np.zeros(n9, bool)
        keep[rng.choice(idx_cav, n_found, replace=False)] = True
        picks.append(closed(N.groups(E9, keep=keep.tolist())))
    finders = sorted({int(r["list_rank"]) for r in B_rows if int(r["found_by_list"])})
    def count(pts):   # of a set of points: groups, pairs joined, measures, and how its points lie to each other
        E = N.links(pts)
        lab = N.groups(E)
        return lab, N.pairs(lab), N.tally(lab, TP, RP), N.spread(E)
    G["choice"] = {"cavity waters": int(cav.sum()), "found": n_found, "breaks closed by the found waters": closed(N.groups(E9, keep=found.tolist())),
                   "random sets": {"n": N_PICK2, "seed": SEED_PICK2, "breaks closed": picks, "mean": w_mean(picks), "low": w_pctl(picks, LOW2), "high": w_pctl(picks, HIGH2)},
                   "waters of the list that find them": len(finders), "breaks closed by those waters of the list": count(S["xyz"][np.array(finders, int) - 1])[2]["breaks closed"]}
    ctl = [count(d_["xyz"])[2] for d_ in S["like"]]
    G["control"] = {"breaks closed": [c_["breaks closed"] for c_ in ctl], "all merges": [c_["all merges"] for c_ in ctl]}
    # the three sets and their like points, drawn again from the seed made above and the streams typed in the check (the brief fixes neither: see the head of the self-check)
    P, seed = D["P"], zlib.crc32(f"{t}|{ref}".encode())
    El = W.eligible(P)
    grid = D["L"]["xyz"]
    free = grid[(T["heavy"].query(grid)[0] >= BESIDE2 - 1e-6) & (T["wat"].query(grid)[0] > BESIDE2)]   # the eligible points by the check's own distances to the second parser's atoms
    Q["eligible_off"] = float(np.abs(free - El["xyz"]).max()) if len(free) == len(El["xyz"]) else float("inf")
    pub_rows = sorted((r for r in csv.DictReader(open(a.published)) if r["structure"] == t), key=lambda r: int(r["rank"]))
    Q["score_off"] = float(np.abs(np.asarray(S["score"], float) - np.array([float(r["order_score"]) for r in pub_rows])).max()) if len(pub_rows) == len(S["score"]) else float("inf")
    draws, own, like = {}, {}, {}
    for k in SETS2:
        pts = lx[member[k]]
        quota = W.quotas(El, W.in_arm(P, pts), W.surroundings(P, pts), W.FEAT)
        draws[k] = [El["xyz"][plain_draw(El, quota, np.random.default_rng([seed, j, TAG2[k]]))[0]] for j in range(N_DRAWS2)]
        own[k], like[k] = count(pts), [count(q) for q in draws[k]]
    states = [plain_carry(q)[0] for q in draws[ALL2]]
    like_conf = [count(q[st == 0]) for q, st in zip(draws[ALL2], states)]
    row = lambda n, c_: {"points": int(n), **c_[2]}  # noqa: E731
    G["sets"] = {k: {"tag": TAG2[k], "list": row(member[k].sum(), own[k]), "like": [row(len(q), c_) for q, c_ in zip(draws[k], like[k])],
                     "places_left_empty": [int(member[k].sum()) - len(q) for q in draws[k]]} for k in SETS2}
    G["confirmed_only"] = {"list": G["sets"][CONF2]["list"], "like": [row(int((st == 0).sum()), c_) for st, c_ in zip(states, like_conf)]}
    Q.update({"draws": draws, "states": states, "member": member, "seed": seed, "eligible": len(free), "El": El, "found": found, "needed": np.array(needed, bool), "finders": finders, "RP": RP,
              "clus": clus, "own": own, "like": like, "like_conf": like_conf, "lab9": lab9, "base": base})
    # the networks of Table 1 and the residues in large groups along the arm
    names9 = WH.header2(Xw["paths"][1])[1]
    N9 = Again(WH.Net2(Rr, R_LINK2, set(names9)), names9)
    G["networks"] = {t: {"core groups": nC, "titratable residues of the core": sum(N.arm), LARGE2: N.tally(base)[LARGE2]},
                     f"{t} with W9": {"core groups": nC - t9["all merges"], "titratable residues of the core": sum(N.arm), LARGE2: t9[LARGE2]},
                     f"{ref}, its own model": {"core groups": len(N9.core), "titratable residues of the core": sum(N9.arm), LARGE2: N9.tally(list(range(N9.nG)))[LARGE2],
                                               "titratable residues": N9.nR, "waters": len(N9.net.wx)}}
    G["along"] = {"bin": BIN2, "from": [float(BIN2 * (b_lo + b)) for b in range(n_bin)], "core residues": by_bin([True] * N.nR), t: by_bin(N.large(base)), f"{t} with W9": by_bin(N.large(lab9)),
                  ALL2: by_bin(N.large(own[ALL2][0])), "like": [by_bin(N.large(c_[0])) for c_ in like[ALL2]]}
    G["axis"] = {"length": round(ax["length"], 1)}
    # the clusters and the table by subunit
    shut = lambda joined, m: len(m) - N.left(joined, among=m)  # noqa: E731  breaks of one cluster closed by a set: its groups minus the groups left when merged along the pairs joined
    JL, JC, Jk, Jc = own[ALL2][1], own[CONF2][1], [c_[1] for c_ in like[ALL2]], [c_[1] for c_ in like_conf]
    cl_rows = []
    for c in c_order:
        m = clus[c]
        lk, lc = [shut(j_, m) for j_ in Jk], [shut(j_, m) for j_ in Jc]
        cl_rows.append(dict(zip(CLUSTER_COLS2, (str(v) for v in (cnum[c], len(m), len(m) - 1, N.text(m), " ".join(N.subs(m)), f"{span[c][0]:.1f}", f"{span[c][1]:.1f}",
                                                                 sum(1 for k in range(n9) if lab9[N.nG + k] == c), shut(RP, m), shut(JL, m), f"{w_mean(lk):.2f}", min(lk), max(lk),
                                                                 shut(JC, m), f"{w_mean(lc):.2f}", min(lc), max(lc))))))
    by_sub = {}
    for s in ND2:
        gs = [g for g in N.core if s in N.subs([g])]
        cs = [c for c in c_order if s in N.subs(clus[c])]
        by_sub[s] = {"core groups": len(gs), "in a cluster": sum(1 for g in gs if lab9[g] in clus), "clusters": len(cs), "breaks": sum(len(clus[c]) - 1 for c in cs),
                     "closed by the cavity waters alone": sum(shut(RP, clus[c]) for c in cs), "closed by all new waters": sum(shut(JL, clus[c]) for c in cs),
                     "like": [sum(shut(j_, clus[c]) for c in cs) for j_ in Jk]}
    one = [c for c in c_order if len(N.subs(clus[c])) == 1]
    big = max(c_order, key=lambda c: (len(clus[c]), -cnum[c]))
    G["targets"].update({"clusters of one subunit": {"clusters": len(one), "breaks": sum(len(clus[c]) - 1 for c in one)}, "largest cluster": {"groups": len(clus[big]), "cluster": cnum[big]},
                         "by_subunit": by_sub})
    G["example_cluster"] = cnum[big]
    # the pairs: every two core groups that W9 joins or that all new waters join; the fewest added points on a way by the check's own search
    adj9, EL = graph_of(N.nG, E9), N.links(lx)
    adjL = graph_of(N.nG, EL)
    order = sorted(N.core, key=gnum.get)
    pr_rows, way = [], {}
    for i, g in enumerate(order):
        b9 = bL = None
        for h in order[i + 1:]:
            key = (min(g, h), max(g, h))
            in9, inL = key in TP, key in JL
            if not (in9 or inL):
                continue
            b9 = fewest(adj9, N.nG, g, [0] * n9) if in9 and b9 is None else b9
            bL = fewest(adjL, N.nG, g, rank.tolist()) if inL and bL is None else bL
            way[(gnum[g], gnum[h])] = (divmod(bL[h], WAY) if inL else None)
            pr_rows.append(dict(zip(PAIR_COLS2[:-1], (str(v) for v in (gnum[g], gnum[h], N.text([g]), N.text([h]), " ".join(N.subs([g])), " ".join(N.subs([h])), cnum[lab9[g]] if in9 else "", int(in9),
                                                                      b9[h] // WAY if in9 else "", int(inL), int(key in JC), sum(1 for j_ in Jk if key in j_))))))
    pr_rows.sort(key=lambda r: (r["cluster"] == "", int(r["cluster"] or 0), int(r["group_a"]), int(r["group_b"])))
    # the viewer's W9 waters: those in the groups of the clusters
    view9 = [("1" if needed[k] else "2", k + 1, float(x9[k][0]), float(x9[k][1]), float(x9[k][2]), 1.0, float(cnum[lab9[N.nG + k]])) for k in range(n9) if in_join[k]]
    G["sizes"] = {"W9": n9, "in a cavity": int(cav.sum()), "found by the list": n_found, "waters of the reference": len(ref_w), "new": len(rank), "confirmed": int(member[CONF2].sum()),
                  "tiers A and B": int(member[AB2].sum())}
    G["nd_chains"] = {n_: c for c, n_ in sorted(names.items(), key=lambda kv: kv[1])}
    Q.update({"clusters": cl_rows, "pairs": pr_rows, "way": way, "view9": view9, "G": G})
    return Q


def recount_after(a, D, S, Xw, Q):
    """every count under the key "after" of bridges.json again, in its layout (Q["G"]["after"]), by the second implementation: at each link distance where.Net2 is built again from
    the second parser's atoms and the network, its core groups, the target that W9 makes and every set are counted with explicit links, explicit pairs and the check's union-find.
    The further draws and the two stricter controls are drawn again from the seeds typed above (the controls with a mask of the check's own, from plain distances); overlaps and
    links are plain distances. Nothing of after(), at_distance(), drawn(), linked() or the class Core is used. The waters on the ways come from pairs.csv, in the line that reads them"""
    N, R, T, P = Q["N"], Xw["R"], Xw["trees"], D["P"]
    x9, cav, found, lx, member, El, seed = Q["x9"], Q["cav"], Q["found"], Q["lx"], Q["member"], Q["El"], Q["seed"]
    plain_draw = getattr(W.draw, "plain", W.draw)
    pts = {k: lx[member[k]] for k in SETS2}
    new, n_found = pts[ALL2], int(found.sum())
    conf_like = [q[st == 0] for q, st in zip(Q["draws"][ALL2], Q["states"])]
    # the further draws and the stricter controls, drawn again. The quotas are those of all new waters; a control takes only the eligible points that the check's own mask leaves
    quota = W.quotas(El, W.in_arm(P, new), W.surroundings(P, new), W.FEAT)
    more = [El["xyz"][plain_draw(El, quota, np.random.default_rng([seed, j, TAG_MORE2]))[0]] for j in range(N_MORE2)]
    far_list, far_w9 = ~with_one(El["xyz"], new, ON2), ~with_one(El["xyz"], x9, ON2)
    free = {AWAY2[0]: far_list, AWAY2[1]: far_list & far_w9}
    away = {k: [El["xyz"][plain_draw(El, [(m[free[k][m]], cand) for m, cand in quota], np.random.default_rng([seed, j, TAG_AWAY2[k]]))[0]] for j in range(N_DRAWS2)] for k in AWAY2}
    Q.update({"more": more, "away": away, "more_bad": like_props(Xw, D, new, more, "further draw"), "away_bad": []})
    for k in AWAY2:
        Q["away_bad"] += like_props(Xw, D, new, away[k], f"{k}, draw")
        for j, q in enumerate(away[k]):   # what makes the control stricter, by plain distances
            n_list, n_w9 = int(with_one(q, new, ON2).sum()), int(with_one(q, x9, ON2).sum())
            if n_list or (n_w9 and k == AWAY2[1]):
                Q["away_bad"].append(f"{k}, draw {j + 1}: {n_list:,} points within {ON2:g} A of a new water of the list" + (f", {n_w9:,} within {ON2:g} A of a W9 water" if k == AWAY2[1] else ""))
    # the link distances: everything again at each
    dist, short_at = {}, {}
    for r in DIST2:
        Nr = N if r == R_LINK2 else Again(WH.Net2(R, r, set(WH.ND_7R44)), N.names)
        nC = len(Nr.core)
        E9 = Nr.links(x9)
        lab9, lab_cav = Nr.groups(E9), Nr.groups(E9, keep=cav.tolist())
        TP, RP = Nr.pairs(lab9), Nr.pairs(lab_cav)
        by = {}
        for g in Nr.core:
            by.setdefault(lab9[g], []).append(g)
        clus = [m for m in by.values() if len(m) >= 2]
        short = short_at[r] = lambda q, Nr=Nr, TP=TP: {"points": int(len(q)), **Nr.short(Nr.pairs(Nr.groups(Nr.links(q))), TP)}   # noqa: E731
        closed = lambda lab: nC - Nr.left(Nr.pairs(lab) & TP)   # noqa: E731
        rng, idx, picks = np.random.default_rng(SEED_PICK2), np.flatnonzero(cav), []
        for _ in range(N_PICK2):
            keep = np.zeros(len(x9), bool)
            keep[rng.choice(idx, n_found, replace=False)] = True
            picks.append(closed(Nr.groups(E9, keep=keep.tolist())))
        dist[f"{r:g}"] = {"core groups": nC,
                          "targets": {"pairs": len(TP), "groups": sum(len(m) for m in clus), "breaks": nC - Nr.left(TP), "clusters": len(clus), "cavity waters alone": {"breaks": nC - Nr.left(RP), "pairs": len(RP)}},
                          "sets": {k: {"list": short(pts[k]), "like": [short(q) for q in Q["draws"][k]]} for k in (ALL2, AB2)},
                          "confirmed_only": {"list": short(pts[CONF2]), "like": [short(q) for q in conf_like]},
                          "further": [short(q) for q in more],
                          "choice": {"breaks closed by the found waters": closed(Nr.groups(E9, keep=found.tolist())),
                                     "random sets": {"n": N_PICK2, "breaks closed": picks, "lowest percentile": w_pctl(picks, LOW2), "highest percentile": w_pctl(picks, HIGH2)}}}
    # what the like points overlap: plain distances to the list's new waters, to W9, and of the draws' confirmed points to the confirmed new waters
    on = lambda q, Y, r=ON2, less=False: int(with_one(q, Y, r, less).sum())   # noqa: E731
    overlap = {"like": [{"points": int(len(q)), "on a new water": on(q, new), "nearer than the spacing to a new water": on(q, new, BESIDE2, True), "on a W9 water": on(q, x9)} for q in Q["draws"][ALL2]],
               "new waters on a W9 water": on(new, x9),
               "confirmed points of the like draws": [{"points": int(len(q)), "on a confirmed new water": on(q, pts[CONF2])} for q in conf_like]}
    controls = {k: {"tag": TAG_AWAY2[k], "eligible points": int(free[k].sum()), "like": [short_at[R_LINK2](q) for q in away[k]], "places_left_empty": [int(len(new) - len(q)) for q in away[k]]} for k in AWAY2}
    links = {k: {"list": Q["own"][k][3], "like": [c_[3] for c_ in Q["like"][k]]} for k in SETS2}
    # the W9 waters outside the cavity grid and near an atom
    off, needed, on_list, on_new = ~cav, Q["needed"], with_one(x9, S["xyz"], ON2), with_one(x9, new, ON2)
    heavy = R["xyz"][~R["water"]]
    tight = with_one(x9, heavy, BESIDE2, True)
    reach = {"W9 outside the cavities": int(off.sum()), "with a water of the list on it": int((off & on_list).sum()), "with a new water of the list on it": int((off & on_new).sum()),
             "needed W9 outside the cavities": int((off & needed).sum()), "needed, with a water of the list on it": int((off & needed & on_list).sum()),
             "W9 nearer than the spacing to an atom": int(tight.sum()), "of them cavity waters": int((tight & cav).sum()), "of them needed": int((tight & needed).sum()),
             "new waters nearer than the spacing to an atom": int(with_one(new, heavy, BESIDE2 - 1e-6, True).sum())}
    # other sizes of a large group; the clusters closed whole and not at all
    sizes = lambda lab: (lambda v: [sum(1 for x in v if x >= k) for k in SIZES2])(N.core_sizes(lab))   # noqa: E731
    large = {"sizes": list(SIZES2), "model": sizes(Q["base"]), "with W9": sizes(Q["lab9"]),
             "sets": {k: {"list": sizes(Q["own"][k][0]), "like": [sizes(c_[0]) for c_ in Q["like"][k]]} for k in SETS2}}
    shut = lambda joined, m: len(m) - N.left(joined, among=m)   # noqa: E731
    whole = lambda joined: sum(1 for m in Q["clus"].values() if shut(joined, m) == len(m) - 1)   # noqa: E731
    none = lambda joined: sum(1 for m in Q["clus"].values() if shut(joined, m) == 0)   # noqa: E731
    JL, Jk = Q["own"][ALL2][1], [c_[1] for c_ in Q["like"][ALL2]]
    clusters = {"every break closed": {"list": whole(JL), "like": [whole(j) for j in Jk]}, "no break closed": {"list": none(JL), "like": [none(j) for j in Jk]}}
    # the list's waters that find a cavity water and are not new; the target pairs by the fewest 9SMI waters, from the check's own rows; the target under two other rules for W9
    is_new = set(Q["rank"].tolist())
    rules = []
    for apart in APART2:
        keep = Q["room"] if apart is None else Q["room"] & (Q["d_wat"] > apart)
        joined = N.pairs(N.groups(N.links(Q["out"][keep])))
        rules.append({"apart": apart, "waters": int(keep.sum()), "pairs": len(joined), "breaks": len(N.core) - N.left(joined), "same pairs": joined == Q["TP"]})
    Q["short_at"] = short_at
    Q["G"]["after"] = {"settings": {"distances": list(DIST2), "further draws": N_MORE2, "further tag": TAG_MORE2, "away": ON2, "away tags": dict(TAG_AWAY2), "sizes": list(SIZES2), "first run": FIRST2},
                       "distances": dist, "further": {"places_left_empty": [int(len(new) - len(q)) for q in more]}, "overlap": overlap, "controls": controls, "links": links, "reach": reach,
                       "large": large, "clusters": clusters, "found": {"waters of the list that find them, not new": sum(1 for k in Q["finders"] if k not in is_new)},
                       "by fewest": by_fewest(Q["pairs"]), "w9 rules": rules}
    return Q


def by_fewest(rows):
    """the target pairs by the fewest 9SMI waters on a way, from rows of pairs.csv: the pairs of each class, those all new waters close, the like draws that close them (summed)"""
    num = lambda r, c: int(r[c])  # noqa: E731
    out = {}
    for label, lo, hi in WIDTH2:
        mine = [r for r in rows if num(r, "in_9SMI") and lo <= num(r, "fewest_9SMI_waters") and (hi is None or num(r, "fewest_9SMI_waters") <= hi)]
        out[label] = {"pairs": len(mine), "closed by all new waters": sum(num(r, "closed_by_list") for r in mine), "closed, summed over the like draws": sum(num(r, "like_draws_that_close_it") for r in mine)}
    return out


def fit_again(P, Q):
    """the rotation and the shift that put the points P on the points Q by least squares, by Horn's method: the rotation is the unit quaternion that is the eigenvector of the
    largest eigenvalue of a 4 x 4 matrix made from the sums of products of the centred coordinates. Not the singular-value method of where.kabsch2"""
    pc, qc = P.mean(0), Q.mean(0)
    (sxx, sxy, sxz), (syx, syy, syz), (szx, szy, szz) = (P - pc).T @ (Q - qc)
    M = np.array([[sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
                  [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
                  [szx - sxz, sxy + syx, syy - sxx - szz, syz + szy],
                  [sxy - syx, szx + sxz, syz + szy, szz - sxx - syy]])
    w, x, y, z = np.linalg.eigh(M)[1][:, -1]
    rot = np.array([[w * w + x * x - y * y - z * z, 2 * (x * y - w * z), 2 * (x * z + w * y)],
                    [2 * (x * y + w * z), w * w - x * x + y * y - z * z, 2 * (y * z - w * x)],
                    [2 * (x * z - w * y), 2 * (y * z + w * x), w * w - x * x - y * y + z * z]])
    return rot, qc - rot @ pc


def carry_again(R, Rr, q):
    """the second carry typed again, for Table 10: each point q of the model R carried into the model Rr by the rigid fit (fit_again) of the C-alpha pairs within 12 A of it.
    A pair is a C-alpha atom of R and the one of Rr with the same chain letter and residue number; fewer than 4 pairs: no fit; pairs more than 2 A apart after the fit are
    dropped once and the rest fitted again (fewer than 4 left: no fit). Neighbours, room and waters by the check's plain distances. Returns the state of each point: 0 a water
    of Rr within 1 A of the carried point, 1 one within 2.4 A, 2 none, 3 no fit, or a non-water atom of Rr closer than 2.0 A"""
    ca = lambda A: (A["name"] == "CA") & (A["el"] == "C") & ~A["water"]  # noqa: E731
    there = {}
    for ch, num, x in zip(Rr["chain"][ca(Rr)], Rr["resid"][ca(Rr)], Rr["xyz"][ca(Rr)]):
        there[(ch, num)] = x
    pair = [(x, there[(ch, num)]) for ch, num, x in zip(R["chain"][ca(R)], R["resid"][ca(R)], R["xyz"][ca(R)]) if (ch, num) in there]
    A, B = np.array([x for x, _ in pair], float).reshape(-1, 3), np.array([y for _, y in pair], float).reshape(-1, 3)
    q = np.asarray(q, float).reshape(-1, 3)
    I, J_, _ = beside(q, A, LOCAL2["C-alpha atoms within"])
    order = np.argsort(I, kind="stable")
    I, J_ = I[order], J_[order]
    start = np.searchsorted(I, np.arange(len(q) + 1))
    out, fit = np.zeros((len(q), 3)), np.zeros(len(q), bool)
    for n in range(len(q)):
        idx = np.sort(J_[start[n]:start[n + 1]])
        if len(idx) < LOCAL2["pairs at least"]:
            continue
        P, T_ = A[idx], B[idx]
        rot, shift = fit_again(P, T_)
        keep = np.sqrt(((P @ rot.T + shift - T_) ** 2).sum(1)) <= LOCAL2["pairs dropped beyond"]
        if keep.sum() < LOCAL2["pairs at least"]:
            continue
        if not keep.all():
            rot, shift = fit_again(P[keep], T_[keep])
        out[n], fit[n] = rot @ q[n] + shift, True
    state = np.full(len(q), 3, int)
    c = out[fit]
    tight = with_one(c, Rr["xyz"][~Rr["water"]], LOCAL2["room"], True)
    on, near = with_one(c, Rr["xyz"][Rr["water_O"]], ON2), with_one(c, Rr["xyz"][Rr["water_O"]], BESIDE2)
    state[fit] = np.where(tight, 3, np.where(on, 0, np.where(near, 1, 2)))
    return state


def recount_after2(a, D, S, Xw, Q):
    """every count under the key "after2" of bridges.json again, in its layout (Q["G"]["after2"]). The levels among the eligible points and the points at a limit by the
    check's plain distances (a point is at a limit if a new water lies within it and none closer); the links of exactly the link distance from the distances of the check's own
    search; Table 9 draw by draw from the check's own rows and the explicit pairs that each of its own draws joins; the second carry by carry_again on the second parser's atoms,
    and what its confirmed points close at each link distance by the second implementation. Nothing of after2(), carry_two() or where.states3 is used"""
    lx, member, e, x9 = Q["lx"], Q["member"], Q["El"]["xyz"], Q["x9"]
    new = lx[member[ALL2]]
    on, closer = with_one(e, new, ON2), with_one(e, new, ON2, True)
    levels = {"eligible points": int(len(e)), "on a new water": int(on.sum()), "nearer than the spacing to a new water": int(with_one(e, new, BESIDE2, True).sum()), "on a W9 water": int(with_one(e, x9, ON2).sum())}

    def tied(pts):   # the pairs of points exactly the link distance apart
        I, J_, d = beside(pts, pts, R_LINK2)
        return int(((I < J_) & (d == R_LINK2)).sum())
    like = []
    for q in Q["draws"][ALL2]:
        w, less = with_one(q, new, ON2), with_one(q, new, ON2, True)
        like.append({"points": int(len(q)), "at the distance of a new water": int((w & ~less).sum()), "closer than the distance to a new water": int(less.sum())})
    ties = {"eligible points at the distance of a new water": int((on & ~closer).sum()), "like": like,
            "links at the link distance": {k: {"list": tied(lx[member[k]]), "like": [tied(q) for q in Q["draws"][k]]} for k in SETS2}}
    # Table 9, draw by draw: the check's own rows of the target pairs, and the pairs of core groups that each of its draws joins
    joined, per_draw = [c_[1] for c_ in Q["like"][ALL2]], {}
    for label, lo, hi in WIDTH2:
        mine = [r for r in Q["pairs"] if int(r["in_9SMI"]) and lo <= int(r["fewest_9SMI_waters"]) and (hi is None or int(r["fewest_9SMI_waters"]) <= hi)]
        keys = [(Q["group_of"][int(r["group_a"])], Q["group_of"][int(r["group_b"])]) for r in mine]
        per_draw[label] = {"closed by each like draw": [sum(1 for g, h in keys if (g, h) in j_ or (h, g) in j_) for j_ in joined]}
    # the second carry: the state of every new water and of every point of the check's own draws, in one go
    sets = [new] + list(Q["draws"][ALL2])
    state = carry_again(Xw["R"], Xw["Rref"], np.concatenate(sets))
    cut = np.cumsum([0] + [len(x) for x in sets])
    s_new, conf = state[:cut[1]], member[CONF2]
    pts2, like2 = new[s_new == 0], [q[state[cut[k + 1]:cut[k + 2]] == 0] for k, q in enumerate(sets[1:])]
    second = {"new waters confirmed by both carries": int((conf & (s_new == 0)).sum()), "by the second carry only": int((~conf & (s_new == 0)).sum()), "by the first carry only": int((conf & (s_new != 0)).sum()),
              "distances": {f"{r:g}": {"list": Q["short_at"][r](pts2), "like": [Q["short_at"][r](q) for q in like2]} for r in DIST2}}
    Q["G"]["after2"] = {"settings": {"second review": SECOND2, "second carry": dict(LOCAL2)}, "levels": levels, "ties": ties, "by fewest": per_draw, "second carry": second}
    return Q


OBJ2 = "bridges"   # the viewer's object, and the columns of the two tables, typed again
PAIR_COLS2 = ("group_a", "group_b", "residues_a", "residues_b", "subunits_a", "subunits_b", "cluster", "in_9SMI", "fewest_9SMI_waters", "closed_by_list", "closed_by_confirmed",
              "like_draws_that_close_it", "list_waters_on_a_way")
CLUSTER_COLS2 = ("cluster", "groups", "breaks", "core_residues", "subunits", "axis_min", "axis_max", "waters_9SMI", "in_reach", "closed_by_list", "like_mean", "like_lowest", "like_highest",
                 "closed_by_confirmed", "like_confirmed_mean", "like_confirmed_lowest", "like_confirmed_highest")


def judge(J):
    """E1-E5 and the size forecast read again from the committed text (FORECAST): the stored counts in, the layout of the stored expectations out"""
    S_, ch, cls = J["sets"], J["choice"], J["classes"]
    brk = lambda x: x["breaks closed"]  # noqa: E731

    def drawn(k, i, fn, s, holds):
        x, v = fn(s["list"]), [fn(d) for d in s["like"]]
        return {"measure": FORECAST[k][1][i][0], "forecast": FORECAST[k][1][i][1], "value": x, "draws": v, "side": w_side(x, v), "verdict": HOLDS[holds(w_side(x, v))]}
    above, not_above, inside = (lambda w: w == SIDE_W[0]), (lambda w: w != SIDE_W[0]), (lambda w: w == SIDE_W[2])
    x4, picks = ch["breaks closed by the found waters"], ch["random sets"]["breaks closed"]
    lo, hi = w_pctl(picks, LOW2), w_pctl(picks, HIGH2)
    fa, na, fb, nb = cls["found"][0], cls["cavity waters"][0], sum(cls["found"][1:]), sum(cls["cavity waters"][1:])
    gap = abs(100.0 * fa / na - 100.0 * fb / nb) if na and nb else None   # a side with no cavity water has no share: the forecast does not hold
    return {"E1": {"about": FORECAST["E1"][0], "parts": [drawn("E1", 0, brk, S_[ALL2], not_above)]},
            "E2": {"about": FORECAST["E2"][0], "parts": [drawn("E2", 0, w_prec, S_[ALL2], above)]},
            "E3": {"about": FORECAST["E3"][0], "parts": [drawn("E3", 0, brk, J["confirmed_only"], above), drawn("E3", 1, w_rate, J["confirmed_only"], not_above)]},
            "E4": {"about": FORECAST["E4"][0], "parts": [{"measure": FORECAST["E4"][1][0][0], "forecast": FORECAST["E4"][1][0][1], "value": x4, "range": [lo, hi], "verdict": HOLDS[lo <= x4 <= hi]},
                                                         {"measure": FORECAST["E4"][1][1][0], "forecast": FORECAST["E4"][1][1][1], "value": [[fa, na], [fb, nb]], "points": None if gap is None else round(gap, 4),
                                                          "verdict": HOLDS[gap is not None and gap <= POINTS2]}]},
            "E5": {"about": FORECAST["E5"][0], "parts": [drawn("E5", 0, brk, S_[AB2], inside), drawn("E5", 1, w_prec, S_[AB2], above)]},
            "size": {"about": SIZE_TEXT, "value": brk(S_[ALL2]["list"]), "inside": SIZE2[0] <= brk(S_[ALL2]["list"]) <= SIZE2[1]}}


# ---- the page's lines, built again from the stored counts and rows: the check's own arithmetic, formats and table of words
MORE_W = {SIDE_W[0]: "more of these breaks than like points in every draw", SIDE_W[1]: "fewer of these breaks than like points in every draw",
          SIDE_W[2]: "as many of these breaks as like points do (inside the draws' range)"}
PREC_W = {SIDE_W[0]: "At the distance of the expectations the list is more precise than like points in every draw, but the comparison is not like for like",
          SIDE_W[1]: "At the distance of the expectations the list is less precise than like points in every draw, but the comparison is not like for like",
          SIDE_W[2]: "Whether the list is more precise than like points is not settled either way, and the comparison is not like for like"}
LATER2 = "made after the expectations were written; a description, no verdict"
LATER3 = "made after the second review; a description, no verdict"
CONTROL2 = {AWAY2[0]: "like points more than {r:g} A from every new water of the list", AWAY2[1]: "like points more than {r:g} A from every new water of the list and from every W9 water"}
E_CELL2 = {(ALL2, "breaks closed"): "E1", (ALL2, "precision"): "E2", (AB2, "breaks closed"): "E5", (AB2, "precision"): "E5"}   # the cells of Table 2 that an expectation names
FEW2 = 2          # Table 9's sentence: the target pairs that at most this many waters join
HALF2 = (29, 4)   # the example of the rounding rule under Words: 7.25
LAST = "## What the check covers"


def on_ways2(rows):
    """the list's waters named on the ways of pairs.csv: those on the way of a target pair, and those only on ways of pairs that 9SMI does not join; of each, the confirmed ones"""
    hit = {tk for r in rows if int(r["in_9SMI"]) for tk in r["list_waters_on_a_way"].split()}
    rest = {tk for r in rows if not int(r["in_9SMI"]) for tk in r["list_waters_on_a_way"].split()} - hit
    conf = lambda s: sum(1 for tk in s if tk.endswith(":1"))  # noqa: E731
    return {"target pairs": {"waters": len(hit), "confirmed": conf(hit)}, "other pairs only": {"waters": len(rest), "confirmed": conf(rest)}}


def words_of(J, pairs, clusters, titles):
    """(what, line) for every line of the page down to the heading of its last section, built again from bridges.json and the rows of the two CSV files. Nothing of render or of
    the functions it words with is called: the sentences are typed again, every mean, share and rate comes from the check's whole-number arithmetic (q_round and the functions
    on it). What the rows hold is counted from the rows; the settings are the check's typed constants; the expectations are judge()'s"""
    t, ref = J["target"], J["ref"]
    G, N, Z, T, S_, C_, ch, cls, AL, st, AF = (J[k] for k in ("groups", "networks", "sizes", "targets", "sets", "confirmed_only", "choice", "classes", "along", "settings", "after"))
    a, ab, cf, n = S_[ALL2], S_[AB2], S_[CONF2], N_DRAWS2
    DS, OV, CT, RC, LG = AF["distances"], AF["overlap"], AF["controls"], AF["reach"], AF["large"]
    link, dists = f"{R_LINK2:g}", [f"{r:g}" for r in DIST2]
    others = [r for r in dists if r != link]
    num = lambda r, c: int(r[c])  # noqa: E731
    core, ncl, breaks, in_cl, reach = G["core groups"], len(clusters), sum(num(r, "breaks") for r in clusters), sum(num(r, "groups") for r in clusters), sum(num(r, "in_reach") for r in clusters)
    tp = sum(num(r, "in_9SMI") for r in pairs)
    cavp = T["cavity waters alone"]["pairs"]
    of = lambda s, kind: (q_val(s["list"], kind), [q_val(d, kind) for d in s["like"]])  # noqa: E731
    ND = {"precision": 3, "per 100 points": 2}
    high = lambda x, v: q_side(x, v) == SIDE_W[0]   # noqa: E731  above every draw
    top_of = lambda v: q_ends(q_all(v))[1][0]   # noqa: E731  the highest of whole numbers

    def cells(s, kind):
        x, v = of(s, kind)
        nd = ND.get(kind)
        own = f"{s['list']['breaks closed']:,} of {s['list']['all merges']:,} ({q_round(x, 3, False)})" if kind == "precision" else q_round(x, nd, False) if nd else f"{x[0]:,}"
        return own, q_mr(v, nd, nd, False) if nd else q_mr(v), q_side(x, v)
    held = lambda s, kind: "{} against {}: {}".format(*cells(s, kind))  # noqa: E731
    told = lambda s, kind: "{} against {} ({})".format(*cells(s, kind)[:2], q_among(*of(s, kind)))  # noqa: E731
    cnt = lambda s, kind: (s["list"][kind], [d[kind] for d in s["like"]])  # noqa: E731
    (xb, vb), (xp, vp), (xc, vc) = cnt(a, "breaks closed"), of(a, "precision"), cnt(C_, "breaks closed")
    pts_c = [d["points"] for d in C_["like"]]
    spread = lambda k, what="links between points": (AF["links"][k]["list"][what], [d[what] for d in AF["links"][k]["like"]])  # noqa: E731
    xl, vl = spread(ALL2)
    pct = lambda key: q_pct([(d[key], d["points"]) for d in OV["like"]])  # noqa: E731
    # made after the second review: the key after2
    A2 = J["after2"]
    LV, TI, BD, SC = A2["levels"], A2["ties"], A2["by fewest"], A2["second carry"]
    n_el = LV["eligible points"]
    per = lambda x, y: f"{q_round((100 * x, y), 1, False)}%" if y else "not defined"   # noqa: E731  a share in per cent
    level = lambda key: f"{LV[key]:,} ({per(LV[key], n_el)})"   # noqa: E731  a count among all eligible points, with its share
    pct_conf = q_pct([(d["on a confirmed new water"], d["points"]) for d in OV["confirmed points of the like draws"]])

    def more(r):   # the further draws at one distance against all new waters: above the list, equal, below; on breaks closed, then on precision
        own = DS[r]["sets"][ALL2]["list"]
        return q_split(own["breaks closed"], [d["breaks closed"] for d in DS[r]["further"]]), q_split(q_val(own, "precision"), [q_val(d, "precision") for d in DS[r]["further"]])
    out = []
    add = lambda what, text: out.append((what, text))  # noqa: E731
    add("the title", f"# The breaks that {ref} closes in the membrane arm's network of {t}, and the list's new waters")
    add("", "")
    add("the lead: the question",
        f"Made by `scripts/bridges.py run`. The network of bovine {t} (2.40 A; titratable side chains and deposited waters, linked within {R_LINK2} A) falls into "
        f"{core:,} groups in the membrane-arm core. The waters of {ref} (the same enzyme at 2.01 A), carried into {t}, join {in_cl:,} of these groups into "
        f"{ncl:,} clusters: {breaks:,} breaks closed. The question was whether the {Z['new']:,} new waters of {t}'s list close these breaks, and whether they close more of them "
        f"than like points do. Like points are random free cavity points with the same surroundings. They are another filling of the same cavities: "
        f"{pct('on a new water')} of them lie within {ON2:g} A of a new water of the list, and "
        f"{per(LV['on a new water'], n_el)} of all {n_el:,} free cavity points they are drawn from do (this level was counted after the second review).")
    add("", "")

    def other(r):   # breaks closed by all new waters at another link distance
        x, v = cnt(DS[r]["sets"][ALL2], "breaks closed")
        o = f"With links within {r} A the list closes {x:,} of {DS[r]['targets']['breaks']:,} breaks and like points {q_mr(v)}: the list is {q_among(x, v, True)}."
        if high(x, v):
            hi, eq, _ = more(r)[0]
            o += f" That is {x - top_of(v):,} more than the highest draw. Of {N_MORE2:,} further draws of like points, {hi:,} close more breaks than the list and {eq:,} as many."
        return o
    add("the lead: breaks closed",
        f"**Breaks closed.** With links within {R_LINK2} A, the distance fixed before the run, the list closes {xb:,} of the {breaks:,} breaks and like points close "
        f"{q_mr(vb)}: the list is {q_among(xb, vb, True)}. The other distances were tried after the expectations were written. " + " ".join(other(r) for r in others))
    add("", "")
    add("the lead: precision",
        f"**Precision.** Of the list's {a['list']['all merges']:,} merges at {R_LINK2} A, {xb:,} are breaks that {ref} closes (precision {q_round(xp, 3, False)}); like points reach "
        f"{q_mr(vp, 3, 3, False)}. The list is {q_among(xp, vp, True)} at {link} A. Made after the expectations: it is "
        + " and ".join(f"{q_among(*of(DS[r]['sets'][ALL2], 'precision'), True)} at {r} A" for r in others)
        + f". Of the {N_MORE2:,} further draws, the number that reach the list's precision is " + ", ".join(f"{sum(more(r)[1][:2]):,} at {r} A" for r in dists) + ". "
        f"{PREC_W[q_side(xp, vp)]}: the list's waters have {xl:,} links between two of them and like points have {q_mr(vl)} "
        f"({sum(1 for d in vl if d > xl)} of the {n} draws have more than the list). Such links change what a set merges (Table 8).")
    add("", "")
    add("the lead: confirmed waters",
        f"**Confirmed waters.** The {Z['confirmed']:,} confirmed new waters alone close {xc:,} breaks. The confirmed points of a like draw, {q_mr(pts_c)} of them, close {q_mr(vc)}.")
    add("", "")
    add("the lead: what this shows",
        f"**What this shows.** A closed break is a statement about distances in two models. Like points close {q_mr(vb)} of the {breaks:,} breaks, so a break closed by the list does not show "
        f"that the water is there. The expectations near the end were written before any water of the list was added to the network. They are judged at {link} A with the {n} draws made for them. "
        "Whatever is marked *made after the expectations* is named in no expectation: it is a description and has no verdict.")
    add("", "")
    add("heading", "## Short answer")
    add("", "")
    fa, na, fb, nb = cls["found"][0], cls["cavity waters"][0], sum(cls["found"][1:]), sum(cls["cavity waters"][1:])
    picks = ch["random sets"]["breaks closed"]
    p_mean, p_lo, p_hi = q_round((sum(picks), len(picks))), w_pctl(picks, LOW2), w_pctl(picks, HIGH2)
    gap = lambda s: (s["list"]["breaks closed"] - s["list"]["breaks closed in reach"], [d["breaks closed"] - d["breaks closed in reach"] for d in s["like"]])  # noqa: E731  beyond the cavity waters' breaks
    add("short answer: the target",
        f"- **The target, made without the list:** {t}'s network has {core:,} core groups. The {Z['W9']:,} carried waters of {ref} (W9) join {in_cl:,} of them into {ncl:,} clusters: "
        f"{tp:,} target pairs, {breaks:,} breaks. The {Z['in a cavity']:,} of them that lie in a cavity of {t} (the cavity waters) close {reach:,} of the {breaks:,} alone "
        f"({cavp:,} pairs). The other {breaks - reach:,} are closed only when W9 waters outside the cavity grid are added as well. Of those {breaks - reach:,} "
        f"the list closes {gap(a)[0]:,} and like points {q_mr(gap(a)[1])}.")
    add("short answer: all new waters",
        f"- **All {Z['new']:,} new waters** (E1, E2; like points: mean of {n} draws with the lowest and highest): breaks closed {held(a, 'breaks closed')}. Precision {held(a, 'precision')}. "
        f"All merges, which no expectation names: {told(a, 'all merges')}.")
    add("short answer: tiers A and B",
        f"- **The {ab['list']['points']:,} new waters of tiers A and B** (E5), against like points drawn for them: breaks closed {held(ab, 'breaks closed')}. Precision {held(ab, 'precision')}.")
    add("short answer: the confirmed new waters",
        f"- **The {cf['list']['points']:,} confirmed new waters** (E3), against the confirmed points of the like draws of all new waters. The two sides differ in size: {cf['list']['points']:,} points "
        f"against {q_mr(pts_c)} a draw. Breaks closed {held(C_, 'breaks closed')}; per 100 confirmed points {held(C_, 'per 100 points')}. "
        f"{pct_conf} of a like draw's confirmed points lie within {ON2:g} A of a confirmed new water "
        f"of the list, so the two sides stand in many of the same places. Against like points drawn for the confirmed waters themselves, {cf['list']['points']:,} a draw (no expectation names this; "
        f"a description): breaks closed {told(cf, 'breaks closed')}; all merges {told(cf, 'all merges')}; precision {told(cf, 'precision')}.")
    add("short answer: which cavity waters the list has",
        f"- **Which of {ref}'s cavity waters the list has** (E4): the {ch['found']:,} that the list finds close {ch['breaks closed by the found waters']:,} breaks at {ref}'s positions; "
        f"random sets of {ch['found']:,} of the {ch['cavity waters']:,} close {p_mean} ({LOW2:g}th-{HIGH2:g}th percentile {p_lo:g}-{p_hi:g}). "
        f"The list finds {q_share(fa, na)} of the needed cavity waters and {q_share(fb, nb)} of the others.")
    add("short answer: other link distances",
        "- **Other link distances** (made after the expectations; Table 7). Every link, group and target is defined again with the other distance; the like points stay the same. "
        + " ".join(f"At {r} A all new waters close {DS[r]['sets'][ALL2]['list']['breaks closed']:,} of {DS[r]['targets']['breaks']:,} breaks against "
                   f"{q_mr(cnt(DS[r]['sets'][ALL2], 'breaks closed')[1])} ({q_among(*cnt(DS[r]['sets'][ALL2], 'breaks closed'))}); precision {told(DS[r]['sets'][ALL2], 'precision')}." for r in others)
        + f" Of {N_MORE2:,} further draws of like points, "
        + "; ".join(("at {} A {:,} close more breaks than the list, {:,} as many and {:,} fewer" if i == 0 else "at {} A {:,}, {:,} and {:,}").format(r, *more(r)[0]) for i, r in enumerate(dists)) + ".")
    ctl = lambda k: q_mr([d["breaks closed"] for d in CT[k]["like"]])  # noqa: E731
    add("short answer: what the like points are",
        f"- **What the like points are** (made after the expectations; Table 8). {pct('on a new water')} of them lie within {ON2:g} A of a new water of the list, "
        f"{pct('nearer than the spacing to a new water')} less than {BESIDE2} A from one, and {pct('on a W9 water')} within {ON2:g} A of a W9 water "
        f"(of the list's own new waters: {q_share(OV['new waters on a W9 water'], Z['new'])}). Among all {n_el:,} eligible points, the free cavity points that the draws "
        f"are taken from, the three shares are {per(LV['on a new water'], n_el)}, {per(LV['nearer than the spacing to a new water'], n_el)} and {per(LV['on a W9 water'], n_el)} "
        "(counted after the second review). So *no better than like points* means no better than another dense filling of the same cavities. "
        f"It does not mean no better than chance in the protein. Two stricter controls: like points drawn only more than {ON2:g} A from every new water of the list close "
        f"{ctl(AWAY2[0])} breaks; drawn more than {ON2:g} A from every new water of the list and from every W9 water, {ctl(AWAY2[1])}. The list closes {xb:,}.")

    def so(r):   # all new waters at another link distance, in words that hold whatever the counts are
        x, v = cnt(DS[r]["sets"][ALL2], "breaks closed")
        if high(x, v):
            hi, eq, _ = more(r)[0]
            return f"at {r} A it closes {x - top_of(v):,} more than the highest of the {len(v)} draws, and {hi + eq:,} of {N_MORE2:,} further draws close as many breaks as the list or more"
        return f"at {r} A it is {q_among(x, v, True)}"
    add("short answer: so",
        f"- **So:** with links within {link} A, the distance of the expectations, the list's new waters close {MORE_W[q_side(xb, vb)]}. At the other distances (made after the expectations): "
        + "; ".join(so(r) for r in others) + f". On precision the list is {q_among(xp, vp, True)} at {link} A ("
        + "; ".join(f"{q_among(*of(DS[r]['sets'][ALL2], 'precision'))} at {r} A" for r in others) + f"). {PREC_W[q_side(xp, vp)]} (Table 8). "
        f"Like points close {q_mr(vb)} of the {breaks:,} breaks, so a break closed by the list does not show that the water is there. "
        "A closed break is a statement about distances in two models; the page does not show that protons move along any of these links.")
    add("", "")
    add("heading", "## Words")
    add("", "")
    add("words: network, group, core group",
        f"- **Network, group, core group:** the titratable side chains (Asp Glu His Lys Arg Tyr; {G['titratable residues']:,}) and the deposited waters ({G['deposited waters']:,}) of {t}, linked when two of their "
        f"N or O atoms lie within {R_LINK2} A (the wire page's network). A *group* is a connected part ({G['groups']:,} groups; {G['groups that hold a titratable residue']:,} hold a titratable residue). "
        f"A *core group* holds a titratable residue of the membrane-arm core, the seven ND subunits ({core:,} groups; {G['titratable residues of the core']:,} such residues).")
    add("words: W9",
        f"- **W9:** the waters of {ref}'s model carried into {t} (the local fit of `xstruct.py`, as on the map page). A water is kept when the fit holds, no non-water atom of {t} lies closer than "
        f"{CLASH2:.1f} A (a water at exactly {CLASH2:.1f} A is kept) and every deposited water of {t} is more than {BESIDE2} A away: {Z['W9']:,} of {ref}'s {Z['waters of the reference']:,} waters. "
        f"*Cavity waters*: the {Z['in a cavity']:,} of them within {G_INT2} A of a cavity grid point of {t} (the map page's {ref}-only waters). The list *finds* a cavity water when any water of the list, "
        f"new or not, lies within {ON2:g} A of it: it finds {Z['found by the list']:,}.")
    add("words: adding points",
        f"- **Adding points:** the points of a set are added to the network together. Each links to the residues and waters within {R_LINK2} A and to the other points of the set within {R_LINK2} A.")
    add("words: target pair, cluster, break",
        f"- **Target pair, cluster, break:** a *target pair* is two core groups that lie in one group once W9 is added ({tp:,} pairs among {in_cl:,} groups). Merged along the target pairs "
        f"these groups fall into {ncl:,} *clusters*; a cluster of k groups is k-1 *breaks* ({breaks:,}). A set of points *closes* a target pair if the two groups lie in one group once the set "
        f"is added. *Breaks closed* by a set: {core:,} minus the groups left when the core groups are merged along the target pairs it closes. *Closed by the cavity waters alone*: the "
        f"{reach:,} breaks that are closed when only the cavity waters are added. This describes {ref}'s waters. It is not a limit of what the list can close.")
    add("words: all merges, precision",
        f"- **All merges, precision:** *all merges* of a set: {core:,} minus the core groups left once the set is added, whether {ref} joins them or not. *Precision*: breaks closed / all merges.")
    add("words: the list, new water, confirmed",
        f"- **The list, new water, confirmed:** as on the map page (`results_cionly/where`). The list is the published water list of {t}; tiers A to D are bands of its score. A *new water* is a water of the list "
        f"more than {BESIDE2} A from every deposited water ({Z['new']:,}). *Confirmed*: a new water that can be carried into {ref} (the C-alpha atoms around it fit), has room there "
        f"({CLASH2:.1f} A or more from every non-water atom of {ref}) and has a {ref} water within {ON2:g} A of the carried position ({Z['confirmed']:,}). "
        f"*The list* stands for two things on this page. Where it *finds* a cavity water, it is every water of the published list, new or not. Where the list closes breaks or is set against "
        f"like points, it is its {Z['new']:,} new waters only.")
    add("words: like points",
        f"- **Like points** of a set: random new cavity points (on the 0.5 A grid, {BESIDE2} A from every atom of the model, more than {BESIDE2} A from every deposited water; {st['eligible_points']:,} "
        f"such points), one for each point of the set, {BESIDE2} A apart, each in the region and with the surroundings of the point whose place it takes (the wire page's rule: the number of N and O atoms "
        f"within 3.5 A, a carbon within 3 A or not, an N or O atom within 3 A or not, the number of deposited waters within 3.5 A). {n} draws for each set. They are free cavity points, not points without a water: "
        f"{pct('on a new water')} of the like points of all new waters lie within {ON2:g} A of a new water of the list, and "
        f"{per(LV['on a new water'], n_el)} of all eligible points do (Table 8). "
        "*No better than like points* therefore means no better than another dense filling of the same cavities, not no better than chance in the protein.")
    add("words: above, below, inside",
        "- **Above every draw, below every draw, inside the draws' range:** a value is *above every draw* if it is greater than the highest draw, *below every draw* if it is less than the lowest, "
        "otherwise *inside the draws' range*; a tie with the highest or the lowest draw is inside. These three phrases are the words of the expectations. The page uses them only for the comparisons "
        "that an expectation names.")
    add("words: above k of the draws",
        f"- **Above k of {n}:** for every other comparison the page counts draws. *Above k of {n}* says that k of the set's {n} like draws have a lower value than the list. *Equal to m* says that m more "
        "have the same value. The remaining draws are higher. No verdict goes with such a count.")
    add("words: made after the expectations",
        "- **Made after the expectations:** a table, row or sentence marked so is named in no expectation. It was not forecast, so it is a description and not a test. "
        "What the round after the first review added (see *Changed after the first run*) was also made after the first results were seen.")
    add("words: made after the second review",
        "- **Made after the second review:** a column, row or sentence marked so was added after the second independent review (see *Changed after the second review*). "
        "It is named in no expectation and was made after every other result was seen: a description, without a verdict.")
    add("words: needed water", "- **Needed water:** a W9 water without which at least one target pair comes apart, the other W9 waters staying in place.")
    add("words: rounding",
        "- **Rounding:** a mean, a share or a rate is worked out exactly from whole numbers and then rounded; a value exactly half-way goes up "
        f"({q_round(HALF2, 2, False)} is printed as {q_round(HALF2)}).")
    add("", "")
    add("heading", "## Table 1. The networks and the target (no water of the list)")
    add("", "")
    big = lambda x: q_share(x[LARGE2], x["titratable residues of the core"])  # noqa: E731
    own9 = N[f"{ref}, its own model"]
    add("Table 1: labels", f"| network | waters in it | core groups | core residues in groups of {BIG2} or more titratable residues |")
    add("Table 1: rule", "|---|---|---|---|")
    add("Table 1: the deposited model", f"| {t} | {G['deposited waters']:,} deposited | {N[t]['core groups']:,} | {big(N[t])} |")
    add("Table 1: with W9", f"| {t} with W9 | {G['deposited waters']:,} deposited and {Z['W9']:,} carried from {ref} | {N[f'{t} with W9']['core groups']:,} | {big(N[f'{t} with W9'])} |")
    add("Table 1: 9SMI's own model", f"| {ref}, its own model (its own residues and waters) | {own9['waters']:,} | {own9['core groups']:,} | {big(own9)} |")
    add("", "")
    one = [r for r in clusters if len(r["subunits"].split()) == 1]
    top = max(clusters, key=lambda r: (num(r, "groups"), -num(r, "cluster")))
    WR = AF["w9 rules"]
    same = all(v["same pairs"] for v in WR)
    kept_when = lambda v: (f"when it is more than {v['apart']:g} A from every deposited water ({v['waters']:,} waters)" if v["apart"] is not None  # noqa: E731
                           else f"whatever its distance to a deposited water ({v['waters']:,} waters)")
    add("Table 1: the target in words, the other rules for W9",
        f"W9 leaves {core - breaks:,} of the {core:,} core groups: {breaks:,} breaks closed, {tp:,} target pairs among {in_cl:,} groups in {ncl:,} clusters "
        f"(Table 6). The cavity waters alone close {reach:,} of the {breaks:,} breaks ({cavp:,} of the {tp:,} pairs). {len(one):,} of the "
        f"{ncl:,} clusters hold core residues of one subunit only ({sum(num(r, 'breaks') for r in one):,} breaks); the largest cluster (number {top['cluster']}) joins "
        f"{num(top, 'groups'):,} groups. Made after the expectations: the rule that a W9 water lies more than {BESIDE2} A from every deposited water "
        + ("does not decide the target. " if same else "was changed in two ways. ") + "If a carried water is kept " + ", or ".join(kept_when(v) for v in WR) + ", W9 joins "
        + (f"the same {tp:,} target pairs and closes the same {breaks:,} breaks" if same else " and ".join(f"{v['pairs']:,} target pairs and closes {v['breaks']:,} breaks" for v in WR))
        + ". By subunit:")
    add("", "")
    add("by subunit: labels",
        f"| subunit | core groups | of them in a cluster | clusters | their breaks | closed by the cavity waters alone | closed by all new waters | closed by like points | all new waters among the {n} draws |")
    add("by subunit: rule", "|---|---|---|---|---|---|---|---|---|")
    for s in ND2:
        v, mine = T["by_subunit"][s], [r for r in clusters if s in r["subunits"].split()]
        tot = lambda c: sum(num(r, c) for r in mine)  # noqa: E731
        add(f"by subunit: {s}", f"| {s} | {v['core groups']:,} | {v['in a cluster']:,} | {len(mine):,} | {tot('breaks'):,} | {tot('in_reach'):,} | {tot('closed_by_list'):,} | "
            f"{q_mr(v['like'])} | {q_among(tot('closed_by_list'), v['like'])} |")
    add("", "")
    add("by subunit: note", "A core group counts for every subunit it holds a core residue of, and a cluster for every subunit of its groups, so the rows add to more than the totals. "
        f"Like points: those of all new waters, mean of {n} draws with the lowest and highest. The split by subunit is named in no expectation: the last column is a description, made after the "
        "expectations were written.")
    add("", "")
    add("heading", "## Table 2. Three sets of the list's new waters, each against its own like points")
    add("", "")
    add("Table 2: labels",
        f"| | all new waters | their like points | the set among its {n} draws | tiers A and B | their like points | the set among its {n} draws | confirmed new waters | their like points | the set among its {n} draws |")
    add("Table 2: rule", "|---|---|---|---|---|---|---|---|---|---|")
    name2 = {"points": "points", "all merges": "all merges (core groups fewer)", "breaks closed": f"breaks closed (of {breaks:,})",
             "breaks closed in reach": f"breaks closed among the {reach:,} that the cavity waters close alone", "pairs joined": "pairs of core groups joined",
             "target pairs closed": f"target pairs closed (of {tp:,})", "precision": "precision: breaks closed of all merges"}
    short2 = {"all merges": "all merges", "breaks closed": "breaks closed", "breaks closed in reach": f"breaks closed among the {reach:,} that the cavity waters close alone",
              "pairs joined": "pairs of core groups joined", "target pairs closed": "target pairs closed", "precision": "precision"}
    rows2 = ("points", "all merges", "breaks closed", "breaks closed in reach", "pairs joined", "target pairs closed", "precision")

    def third(k, row):   # the third cell of a set: a count of draws; where an expectation names the cell, its word as well
        if row == "points":
            return ""
        return q_among(*of(S_[k], row)) + (f"; {E_CELL2[(k, row)]}: {cells(S_[k], row)[2]}" if (k, row) in E_CELL2 else "")
    for row in rows2:
        add(f"Table 2: {row}", f"| {name2[row]} | " + " | ".join(" | ".join((*cells(S_[k], row)[:2], third(k, row))) for k in SETS2) + " |")
    n_cmp = len(SETS2) * (len(rows2) - 1)
    off = [f"{k}, {short2[row]} ({q_among(*of(S_[k], row))})" for k in SETS2 for row in rows2[1:] if cells(S_[k], row)[2] != SIDE_W[2]]
    add("", "")
    add("Table 2: note",
        f"Like points: mean of {n} draws with the lowest and highest draw; each set has its own draws, one point for each water of the set. Places a draw could not fill: "
        + ", ".join(f"{w_rng(S_[k]['places_left_empty'])} of {S_[k]['list']['points']:,}" for k in SETS2) + ". Pairs joined: every two core groups that end in one group, target pair or not. "
        f"The third column of each set counts draws (see Words). {len(E_CELL2)} cells are the comparisons of the expectations ({', '.join(dict.fromkeys(E_CELL2.values()))}) and carry their word as well; "
        "their verdicts stand in the table *Written down before the run*. Every other cell is a description made after the expectations were written.")
    add("", "")
    add("Table 2: how many comparisons, and those above or below every draw",
        f"Beside the first row the table makes {n_cmp} comparisons of a value of the list with {n} draws. If the list were one more like draw, its value would lie above all {n} draws or below all of them "
        f"2 times in {n + 1} by chance. That gives about {q_round((2 * n_cmp, n + 1))} of the {n_cmp} comparisons. {len(off)} of the list's values lie there"
        + (f": {'; '.join(off)}. " if off else ". ")
        + f"The {n_cmp} comparisons are not independent, and they can share a cause: like points link to each other more than the list's waters do ({q_mr(vl)} links between two points against "
        f"{xl:,}; Table 8), and more such links can mean more merges, more pairs joined and a lower precision.")
    add("", "")
    add("heading", "## Table 3. Confirmed points only")
    add("", "")
    add("Table 3: labels", f"| | the {C_['list']['points']:,} confirmed new waters | the confirmed points of each like draw of all new waters | |")
    add("Table 3: rule", "|---|---|---|---|")
    for kind, label in (("points", "confirmed points"), ("breaks closed", name2["breaks closed"]), ("per 100 points", "breaks closed per 100 confirmed points")):
        add(f"Table 3: {label}", f"| {label} | " + " | ".join((*cells(C_, kind)[:2], "" if kind == "points" else cells(C_, kind)[2])) + " |")
    add("", "")
    add("Table 3: note",
        f"A like draw's confirmed points are those of its points that pass the test the confirmed new waters passed: carried into {ref}, with room there and a {ref} water within {ON2:g} A. "
        f"The two sides differ in size: {C_['list']['points']:,} confirmed new waters against {q_mr(pts_c)} confirmed points a draw. So the count and the rate are both given. "
        f"Mean of {n} draws with the lowest and highest. The two rows of breaks are E3's comparisons. Made after the expectations: "
        f"{pct_conf} of a like draw's confirmed points lie within {ON2:g} A of a confirmed new water "
        "of the list. The two sides stand in many of the same places, so this is not a comparison of the list with points far from it.")
    add("", "")
    add("heading", f"## Table 4. Which of {ref}'s cavity waters the list has")
    add("", "")
    kf = ch["waters of the list that find them"]
    add("Table 4: labels", "| waters added to the network | waters | breaks closed |")
    add("Table 4: rule", "|---|---|---|")
    add("Table 4: the found cavity waters", f"| cavity waters found by the list, at {ref}'s positions | {ch['found']:,} | {ch['breaks closed by the found waters']:,} |")
    add("Table 4: the random sets",
        f"| random sets of {ch['found']:,} of the {ch['cavity waters']:,} cavity waters, at {ref}'s positions ({len(picks):,} sets) | {ch['found']:,} | mean {p_mean}; {LOW2:g}th-{HIGH2:g}th percentile "
        f"{p_lo:g}-{p_hi:g}; lowest-highest {min(picks):,}-{max(picks):,} |")
    add("Table 4: the list's waters that find them", f"| the list's waters that find them, at the list's own positions | {kf:,} | {ch['breaks closed by those waters of the list']:,} |")
    add("", "")
    add("Table 4, classes: labels", f"| a W9 water is | of all {Z['W9']:,} | of the {Z['in a cavity']:,} cavity waters | of these found by the list |")
    add("Table 4, classes: rule", "|---|---|---|---|")
    for c, k in enumerate(KLASS2):
        add(f"Table 4, classes: {k}", f"| {k} | {cls['W9'][c]:,} | {cls['cavity waters'][c]:,} | {q_share(cls['found'][c], cls['cavity waters'][c])} |")
    add("", "")
    add("Table 4: note",
        f"Needed against the rest: the list finds {q_share(fa, na)} of the needed cavity waters and {q_share(fb, nb)} of the others. The third row of the first table is a description: "
        f"the random sets are sets of {ref}'s positions, the list's waters lie up to {ON2:g} A from them. That row has no random counterpart. {AF['found']['waters of the list that find them, not new']:,} "
        f"of its {kf:,} waters of the list are not new waters: they lie within {BESIDE2} A of a deposited water of {t}.")
    add("", "")
    add("heading", f"## Table 5. Core residues in large groups ({LATER2})")
    add("", "")
    nc = G["titratable residues of the core"]
    add("Table 5: labels", f"| network | core residues in groups of {BIG2} or more titratable residues | with the set's like points in its place | the set among its {n} draws |")
    add("Table 5: rule", "|---|---|---|---|")
    add("Table 5: the deposited model", f"| {t} | {big(N[t])} | | |")
    add("Table 5: with W9", f"| {t} with W9 | {big(N[f'{t} with W9'])} | | |")
    for k in SETS2:
        x, v = cnt(S_[k], LARGE2)
        add(f"Table 5: {k}", f"| {t} with {'' if k == ALL2 else 'the '}{k} | {q_share(x, nc)} | {q_mr(v)} of {nc:,} | {q_among(x, v)} |")
    add("", "")
    add("Table 5: other sizes in words",
        f"Other sizes of a large group, added after the review. Each cell: core residues in groups of that many titratable residues or more, of the {nc:,} core residues. "
        f"For a set: its count, then its like points (mean of {n} draws with the lowest and highest), then how many of the draws the set is above.")
    add("", "")
    add("Table 5, other sizes: labels",
        f"| a large group holds | {t} | {t} with W9 | with all new waters | with their like points | among its {n} draws | with the new waters of tiers A and B | with their like points | among its {n} draws | "
        f"with the confirmed new waters | with their like points | among its {n} draws |")
    add("Table 5, other sizes: rule", "|---|---|---|---|---|---|---|---|---|---|---|---|")
    at = lambda k, i: (LG["sets"][k]["list"][i], [d[i] for d in LG["sets"][k]["like"]])  # noqa: E731
    for i, size in enumerate(SIZES2):
        add(f"Table 5, other sizes: {size} or more",
            f"| {size} or more | {LG['model'][i]:,} | {LG['with W9'][i]:,} | " + " | ".join(f"{at(k, i)[0]:,} | {q_mr(at(k, i)[1])} | {q_among(*at(k, i))}" for k in SETS2) + " |")
    lg = [(f"{k}, {size} or more", *at(k, i)) for k in SETS2 for i, size in enumerate(SIZES2)]
    lg_low, lg_top = [nm for nm, x, v in lg if q_side(x, v) == SIDE_W[1]], [nm for nm, x, v in lg if q_side(x, v) == SIDE_W[0]]
    add("", "")
    add("Table 5, other sizes: the counts below and above every draw",
        f"Of the {len(lg):,} counts of a set in this table, {len(lg_low):,} lie below all {n} draws of the set's like points" + (f" ({'; '.join(lg_low)})" if lg_low else "")
        + f" and {len(lg_top):,} lie above all {n}" + (f" ({'; '.join(lg_top)})" if lg_top else "")
        + f". By chance about {q_round((2 * len(lg), n + 1))} of the {len(lg):,} counts would lie above or below all {n} draws (see under Table 2). The {len(lg):,} counts are not "
        f"independent: the {len(SIZES2)} sizes are nested thresholds on the same groups (a residue in a group of {SIZES2[-1]} or more is also in a group of {SIZES2[0]} or more), "
        "and tiers A and B and the confirmed new waters are parts of all new waters. One reason can be that like points link to each other more than the list's waters do (Table 8).")
    add("", "")
    add("Table 5: the bins in words",
        f"By position along the arm (bins of {BIN2:g} A; the axis is the first principal axis of the C-alpha atoms of the seven ND subunits, from ND1 to ND5, zero at the lowest of these atoms; "
        f"a residue stands at the mean of its titratable N and O atoms). Each cell: core residues in groups of {BIG2} or more titratable residues, of the bin's core residues.")
    add("", "")
    add("bins: labels", "| along the arm (A) | " + " | ".join(f"{x:g} to {x + BIN2:g}" for x in AL["from"]) + " |")
    add("bins: rule", "|---|" + "---|" * len(AL["from"]))
    for label, v in ((t, AL[t]), (f"{t} with W9", AL[f"{t} with W9"]), (f"{t} with all new waters", AL[ALL2])):
        add(f"bins: {label}", f"| {label} | " + " | ".join(f"{x:,} of {b:,}" for x, b in zip(v, AL["core residues"])) + " |")
    per_bin = [[d[b] for d in AL["like"]] for b in range(len(AL["from"]))]
    add("bins: the like points", f"| {t} with their like points ({n} draws) | " + " | ".join(f"{q_mr(v)} of {b:,}" for v, b in zip(per_bin, AL["core residues"])) + " |")
    wb = [q_side(x, v) for x, v in zip(AL[ALL2], per_bin)]
    add("", "")
    add("bins: note", f"Bin by bin, the count of all new waters is above all {n} of its draws in {wb.count(SIDE_W[0]):,} of the {len(per_bin):,} bins and below all {n} in {wb.count(SIDE_W[1]):,}.")
    add("", "")
    add("heading", f"## Table 6. The {ncl:,} clusters")
    add("", "")
    add("Table 6: labels",
        "| cluster | subunits | along the arm (A) | groups | breaks | closed by the cavity waters alone | W9 waters in its group | closed by all new waters | by their like points | closed by the confirmed new waters | "
        "by the like draws' confirmed points |")
    add("Table 6: rule", "|---|---|---|---|---|---|---|---|---|---|---|")
    one_dec = lambda text: q_round(q_dec(text), 1, False)  # noqa: E731  a mean of the table, stored with two decimals, printed with one
    for r in clusters:
        add(f"Table 6: cluster {r['cluster']}",
            f"| {r['cluster']} | {r['subunits']} | {r['axis_min']} to {r['axis_max']} | {r['groups']} | {r['breaks']} | {r['in_reach']} | {num(r, 'waters_9SMI'):,} | "
            f"{r['closed_by_list']} | {one_dec(r['like_mean'])} ({r['like_lowest']}-{r['like_highest']}) | {r['closed_by_confirmed']} | "
            f"{one_dec(r['like_confirmed_mean'])} ({r['like_confirmed_lowest']}-{r['like_confirmed_highest']}) |")
    tot = lambda c: sum(num(r, c) for r in clusters)  # noqa: E731
    add("Table 6: all", f"| all | | | {in_cl:,} | {breaks:,} | {reach:,} | | {tot('closed_by_list'):,} | {q_mr(vb)} | {tot('closed_by_confirmed'):,} | {q_mr(vc)} |")
    add("", "")
    edge = lambda mine, lo, hi: (sum(1 for r in clusters if num(r, mine) > num(r, hi)), sum(1 for r in clusters if num(r, mine) < num(r, lo)))  # noqa: E731  clusters above all draws, below all
    e_all, e_conf = edge("closed_by_list", "like_lowest", "like_highest"), edge("closed_by_confirmed", "like_confirmed_lowest", "like_confirmed_highest")
    both = [r for r in pairs if num(r, "in_9SMI") and num(r, "closed_by_list")]
    on_way = {tk for r in pairs for tk in r["list_waters_on_a_way"].split()}
    n_way, CL, OW = len({tk.split(":")[0] for tk in on_way}), AF["clusters"], on_ways2(pairs)
    add("Table 6: note and the files",
        f"Clusters are numbered along the arm. Breaks closed of one cluster: its groups minus the groups left when they are merged along the target pairs the set closes. Like points: mean of {n} draws with the "
        f"lowest and highest. All new waters close every break of {sum(1 for r in clusters if num(r, 'closed_by_list') == num(r, 'breaks')):,} clusters and no break of "
        f"{sum(1 for r in clusters if num(r, 'closed_by_list') == 0):,}; a like draw closes every break of {q_mr(CL['every break closed']['like'])} clusters and no break of "
        f"{q_mr(CL['no break closed']['like'])}. Cluster by cluster, as a description made after the expectations: the count of all new waters is above all {n} draws in "
        f"{e_all[0]:,} of the {ncl:,} clusters and below all {n} in {e_all[1]:,}; the count of the confirmed new waters is above all {n} draws in {e_conf[0]:,} and below all {n} in {e_conf[1]:,}. "
        "`clusters.csv` holds these rows with the core residues of each cluster (as `ND4:GLU123`); its column `in_reach` is the column *closed by the cavity waters alone*. "
        f"`pairs.csv` has one row for each of the {len(pairs):,} pairs of core groups that W9 joins ({tp:,}) or that all new waters join ({sum(num(r, 'closed_by_list') for r in pairs):,}; "
        f"{len(both):,} are both): the fewest {ref} waters on a way between the two groups, how many of the {n} like draws close the pair, and the list's waters on one way with "
        f"the fewest of them, each as rank:tier:confirmed. `bridges_{t}.pdb` and `bridges_{t}.pml` show the {tot('waters_9SMI'):,} W9 waters in the groups of the clusters "
        f"({cls['W9'][0]:,} of them needed) and the {n_way:,} new waters of the list on these ways ({len({tk.split(':')[0] for tk in on_way if tk.endswith(':1')}):,} confirmed) in PyMOL. "
        f"Of the {n_way:,}, {OW['target pairs']['waters']:,} lie on the way of a target pair ({q_share(OW['target pairs']['confirmed'], OW['target pairs']['waters'])} confirmed) and "
        f"{OW['other pairs only']['waters']:,} only on ways of pairs that {ref} does not join ({q_share(OW['other pairs only']['confirmed'], OW['other pairs only']['waters'])} confirmed). "
        f"Of all new waters {q_share(Z['confirmed'], Z['new'])} are confirmed.")
    add("", "")
    # Table 7: the other link distances
    add("heading", f"## Table 7. Other link distances ({LATER2})")
    add("", "")
    row7 = lambda name, fn: add(f"Table 7: {name}", f"| {name} | " + " | ".join(fn(DS[r], r) for r in dists) + " |")  # noqa: E731
    add("Table 7: labels", "| links within | " + " | ".join(f"{r} A" + (" (the distance of the expectations)" if r == link else "") for r in dists) + " |")
    add("Table 7: rule", "|---|" + "---|" * len(dists))
    row7("core groups", lambda d, r: f"{d['core groups']:,}")
    row7("core groups that W9 joins, and the clusters they make", lambda d, r: f"{d['targets']['groups']:,} in {d['targets']['clusters']:,}")
    row7("target pairs", lambda d, r: f"{d['targets']['pairs']:,}")
    row7(f"breaks that {ref} closes", lambda d, r: f"{d['targets']['breaks']:,}")
    row7("of them closed by the cavity waters alone", lambda d, r: f"{d['targets']['cavity waters alone']['breaks']:,}")
    for k, name in ((ALL2, "all new waters"), (AB2, "tiers A and B")):
        for what in ("breaks closed", "all merges", "precision"):
            row7(f"{name}: {what}", lambda d, r, k=k, what=what: told(d["sets"][k], what))
        if k == ALL2:
            row7(f"of {N_MORE2:,} further draws: close more breaks than all new waters, as many, fewer", lambda d, r: "{:,}, {:,}, {:,}".format(*more(r)[0]))
            row7(f"of {N_MORE2:,} further draws: precision above that of all new waters, equal to it, below it", lambda d, r: "{:,}, {:,}, {:,}".format(*more(r)[1]))
    row7("confirmed new waters against the confirmed points of each like draw: breaks closed", lambda d, r: told(d["confirmed_only"], "breaks closed"))
    row7("the same: breaks closed per 100 confirmed points", lambda d, r: told(d["confirmed_only"], "per 100 points"))
    row7("the same: all merges", lambda d, r: told(d["confirmed_only"], "all merges"))
    row7("the same: precision", lambda d, r: told(d["confirmed_only"], "precision"))

    def e4(d, r):
        v = d["choice"]["random sets"]["breaks closed"]
        return (f"{d['choice']['breaks closed by the found waters']:,} against mean {q_round((sum(v), len(v)))} ({LOW2:g}th-{HIGH2:g}th percentile "
                f"{w_pctl(v, LOW2):g}-{w_pctl(v, HIGH2):g})")
    row7(f"the cavity waters the list finds, at {ref}'s positions, against the {N_PICK2:,} random sets: breaks closed", e4)
    cell7 = [(f"{name}, {what} at {r} A", of(DS[r]["sets"][k] if k else DS[r]["confirmed_only"], what)) for r in dists
             for k, name, whats in ((ALL2, "all new waters", ("breaks closed", "all merges", "precision")), (AB2, "tiers A and B", ("breaks closed", "all merges", "precision")),
                                    (None, "confirmed new waters against the like draws' confirmed points", ("breaks closed", "per 100 points", "all merges", "precision"))) for what in whats]
    top7, low7 = [nm for nm, (x, v) in cell7 if q_side(x, v) == SIDE_W[0]], [nm for nm, (x, v) in cell7 if q_side(x, v) == SIDE_W[1]]
    lead7 = []
    for r in dists:
        x, v = cnt(DS[r]["sets"][ALL2], "breaks closed")
        if high(x, v):
            lead7.append(f"At {r} A all new waters close {x - top_of(v):,} more than the highest of the {n} draws; of the {N_MORE2:,} further draws {more(r)[0][0]:,} close more breaks than the list, "
                         f"{more(r)[0][1]:,} as many and {more(r)[0][2]:,} fewer.")
    add("", "")
    add("Table 7: note",
        f"The expectations name {link} A only; the other columns were made after them. In each column everything is defined again with that distance: the links of {t}'s network, its core groups, the target pairs "
        f"and breaks that W9 makes, and the links of every added point. The like points are the same {n} draws in every column (their rule does not use the link distance), and so are the "
        f"{N_PICK2:,} random sets of cavity waters. A cell gives the list's value against the like points' mean (lowest-highest), then how many of the {n} draws the list is above. "
        f"In the rows of the confirmed new waters the two sides differ in size, as in Table 3: {C_['list']['points']:,} points against "
        f"{q_mr(pts_c)} a draw. "
        f"The {N_MORE2:,} further draws are like points of all new waters, drawn by the same rule from another stream of random numbers (places a draw could not fill: "
        f"{w_rng(AF['further']['places_left_empty'])} of {Z['new']:,}).")
    add("", "")
    add("Table 7: the cells above and below every draw",
        f"The list lies above all {n} of its draws in {len(top7):,} of the {len(cell7):,} cells of the table" + (f": {'; '.join(top7)}" if top7 else "") + f". It lies below all {n} in {len(low7):,}"
        + (f": {'; '.join(low7)}" if low7 else "") + f". By chance about {q_round((2 * len(cell7), n + 1))} of {len(cell7):,} such cells would lie above or below all draws (see under Table 2), "
        "and the cells are not independent: the columns share the draws, and the rows share the points." + "".join(" " + x for x in lead7))
    add("", "")
    # Table 8: what the like points are
    add("heading", f"## Table 8. What the like points are ({LATER2})")
    add("", "")
    near = "nearer than the spacing to a new water"
    add("Table 8, where they stand: labels",
        f"| of the like points of all new waters ({n} draws) | share of a draw's points: mean (lowest-highest) | of all {n_el:,} eligible points ({LATER3}) |")
    add("Table 8, where they stand: rule", "|---|---|---|")
    add("Table 8: on a new water", f"| within {ON2:g} A of a new water of the list | {pct('on a new water')} | {level('on a new water')} |")
    add("Table 8: nearer than the spacing to a new water", f"| less than {BESIDE2} A from a new water of the list | {pct(near)} | {level(near)} |")
    add("Table 8: on a W9 water", f"| within {ON2:g} A of a W9 water | {pct('on a W9 water')} | {level('on a W9 water')} |")
    add("Table 8: the list's new waters on a W9 water", f"| for comparison: of the list's own new waters, within {ON2:g} A of a W9 water | {q_share(OV['new waters on a W9 water'], Z['new'])} | |")
    add("", "")
    hundred = 100 * LV[near]   # the share of all eligible points in words: two thirds from 64 to 69 in a hundred, half from 48 to 52
    part_w = "two thirds" if 64 * n_el <= hundred <= 69 * n_el else "half" if 48 * n_el <= hundred <= 52 * n_el else per(LV[near], n_el)
    links_w = "more" if sum(vl) > xl * len(vl) else "fewer" if sum(vl) < xl * len(vl) else "as many"
    gaps = a["places_left_empty"]
    short_w = f" (but for {sum(gaps):,} place{'s' if sum(gaps) != 1 else ''} that {sum(1 for e in gaps if e):,} of the {n} draws could not fill)" if any(gaps) else ""
    add("Table 8: what like points are, in words",
        f"Like points are free cavity points with the surroundings of the list's new waters. They are not points far from water. Points of one set keep {BESIDE2} A apart, so a like point less than "
        f"{BESIDE2} A from a new water of the list could not stand beside that water: it stands in that water's place or crowds it. The last column is the level among the points the draws are "
        f"taken from: {part_w} of all free cavity points{'' if part_w == per(LV[near], n_el) else f' ({per(LV[near], n_el)})'} are that close to a new water of the list, whatever their surroundings. "
        f"Like points are therefore another filling of the same cavities: the same number of points in the same regions{short_w}, with {links_w} links between its own points "
        f"({q_mr(vl)} against the list's {xl:,}; third table below). "
        "On this page *no better than like points* means no better than another dense filling of the same cavities. It does not mean no better than chance in the protein.")
    add("", "")
    at_el = TI["eligible points at the distance of a new water"]
    add("Table 8: the distances exactly at a limit",
        f"Distances exactly at a limit ({LATER3}). The cavity grid points and the list's new waters stand on one 0.5 A grid, so such distances occur. *Within {ON2:g} A* counts a distance of "
        f"exactly {ON2:g} A: {q_mr([d['at the distance of a new water'] for d in TI['like']])} points of a like draw stand at exactly {ON2:g} A from the nearest new water of the list, "
        f"and {at_el:,} of all eligible points. Read as *less than {ON2:g} A*, the first row would be "
        f"{q_pct([(d['closer than the distance to a new water'], d['points']) for d in TI['like']])} in place of {pct('on a new water')}, and {LV['on a new water'] - at_el:,} "
        f"({per(LV['on a new water'] - at_el, n_el)}) among all eligible points. A link counts a distance of exactly {R_LINK2} A as well: the third table below gives the links of exactly that length in its second row.")
    add("", "")
    add("Table 8, controls: labels",
        f"| points added to the network | eligible points to draw from | places a draw could not fill (of {Z['new']:,}) | all merges | breaks closed (of {breaks:,}) | precision |")
    add("Table 8, controls: rule", "|---|---|---|---|---|---|")
    ctl3 = lambda like: " | ".join(f"{cells(s, what)[1]}; the list is {q_among(*of(s, what))}" for s in ({"list": a["list"], "like": like},) for what in ("all merges", "breaks closed", "precision"))  # noqa: E731
    add("Table 8, controls: all new waters", f"| all new waters of the list | | | {a['list']['all merges']:,} | {a['list']['breaks closed']:,} | {cells(a, 'precision')[0]} |")
    add("Table 8, controls: like points", f"| like points (Table 2) | {st['eligible_points']:,} | {q_mr(a['places_left_empty'])} | {ctl3(a['like'])} |")
    for k in AWAY2:
        add(f"Table 8, controls: {k}", f"| {CONTROL2[k].format(r=ON2)} | {CT[k]['eligible points']:,} | {q_mr(CT[k]['places_left_empty'])} | {ctl3(CT[k]['like'])} |")
    add("", "")
    add("Table 8: the stricter controls in words",
        f"The second row is the control of the expectations. The two rows below it are stricter controls, {n} draws each, drawn by the same rule and for the same quotas: one point for each new water of the list, "
        f"in its region and with its surroundings. They differ in where a point may stand. The third row takes only eligible points more than {ON2:g} A from every new water of the list, so it leaves out "
        f"the list's own places. The fourth row also takes no point within {ON2:g} A of a W9 water, so it leaves out the places where {ref} has a water as well. The breaks are the ones that "
        f"{ref}'s waters close, and the fourth row may not stand where those waters are: its draws close {ctl(AWAY2[1])} breaks, those of the third row {ctl(AWAY2[0])} "
        f"and the like points of Table 2 {q_mr(vb)}. How much of that difference the rule makes is not measured. Both stricter controls are still dense fillings of the same "
        f"cavities. Each cell of the like rows: mean of {n} draws with the lowest and highest, then how many of the draws the list's value is above.")
    add("", "")
    add("Table 8, links: labels",
        f"| | all new waters | their like points | among its {n} draws | tiers A and B | their like points | among its {n} draws | confirmed new waters | their like points | among its {n} draws |")
    add("Table 8, links: rule", "|---|---|---|---|---|---|---|---|---|---|")
    for what, name in (("links between points", f"links between two points of the set (within {R_LINK2} A)"), ("points linked to a core group", "points with a link to a core group")):
        add(f"Table 8, links: {what}", f"| {name} | " + " | ".join(f"{x:,} | {q_mr(v)} | {q_among(x, v)}" for x, v in (spread(k, what) for k in SETS2)) + " |")
        if what == "links between points":   # under it, the links of exactly the link distance
            tied = TI["links at the link distance"]
            add("Table 8, links: links of exactly the link distance",
                f"| of these links, exactly {R_LINK2} A long ({LATER3}) | " + " | ".join(f"{tied[k]['list']:,} | {q_mr(tied[k]['like'])} | {q_among(tied[k]['list'], tied[k]['like'])}" for k in SETS2) + " |")
    fewer = [k for k in SETS2 if q_side(*spread(k)) == SIDE_W[1]]
    add("", "")
    add("Table 8: the links in words",
        f"The like points here are those of Table 2, each set with its own {n} draws. The rule for like points matches the surroundings of each point. It does not match how the points of a set lie to each other. "
        f"The {Z['new']:,} new waters of the list have {xl:,} links between two of them; their like points have {q_mr(vl)}. "
        + (f"The list has fewer such links than every one of its {n} draws for {len(fewer):,} of the {len(SETS2):,} sets ({'; '.join(fewer)}). " if fewer else f"For no set does the list have fewer such links than every one of its {n} draws. ")
        + "Points that link to each other more make longer chains, and a chain of points can join groups that single points do not join. This can give like points more merges and more pairs joined "
        "than the list, and with more merges a lower precision. The page does not measure how much of the differences in Table 2 comes from this. It is one reason why the precision comparison "
        "(E2, E5) is not like for like.")
    add("", "")
    # Table 9: the target pairs by the fewest 9SMI waters, from the rows of pairs.csv
    BF = by_fewest(pairs)
    add("heading", f"## Table 9. The target pairs by the number of {ref} waters between the two groups ({LATER2})")
    add("", "")
    psum = lambda rows, key: sum(v[key] for v in rows)  # noqa: E731
    like9 = lambda rows: f"{q_round((100 * psum(rows, 'closed, summed over the like draws'), n * psum(rows, 'pairs')), 1, False)}%"  # noqa: E731
    shut9 = lambda rows: q_share(psum(rows, "closed by all new waters"), psum(rows, "pairs"))  # noqa: E731
    each9 = lambda labels: [sum(BD[lb]["closed by each like draw"][j] for lb in labels) for j in range(n)]   # noqa: E731  the pairs of these classes that each like draw closes
    own9 = lambda labels: psum([BF[lb] for lb in labels], "closed by all new waters")   # noqa: E731
    cnt9 = lambda labels: f"{q_mr(each9(labels))} | {q_among(own9(labels), each9(labels))}"   # noqa: E731
    add("Table 9: labels", f"| fewest {ref} waters on a way between the two groups | target pairs | closed by all new waters | closed by a like draw: mean share of the {n} draws | "
        f"closed by a like draw: mean count (lowest-highest) ({LATER3}) | all new waters among the {n} draws ({LATER3}) |")
    add("Table 9: rule", "|---|---|---|---|---|---|")
    for label, _, _ in WIDTH2:
        add(f"Table 9: {label}", f"| {label} | {BF[label]['pairs']:,} | {shut9([BF[label]])} | {like9([BF[label]])} | {cnt9([label])} |")
    every9 = [lb for lb, _, _ in WIDTH2]
    add("Table 9: all", f"| all | {psum(list(BF.values()), 'pairs'):,} | {shut9(list(BF.values()))} | {like9(list(BF.values()))} | {cnt9(every9)} |")
    lb_few, lb_many = [lb for lb, _, hi in WIDTH2 if hi is not None and hi <= FEW2], [lb for lb, _, hi in WIDTH2 if hi is None or hi > FEW2]
    few, many = [BF[lb] for lb in lb_few], [BF[lb] for lb in lb_many]
    told9 = lambda labels: (f"{psum([BF[lb] for lb in labels], 'pairs'):,} pairs, all new waters close {own9(labels):,} and a like draw {q_mr(each9(labels))}: "   # noqa: E731
                            f"all new waters are {q_among(own9(labels), each9(labels), True)}")
    add("", "")
    add("Table 9: note",
        f"The first column is the column `fewest_9SMI_waters` of `pairs.csv`: the smallest number of W9 waters on any way from one core group of the pair to the other. The fourth column: how many of the "
        f"{n} like draws close a pair, as a share, averaged over the pairs of the row. Of the target pairs that {FEW2} waters or fewer can join, all new waters close "
        f"{shut9(few)} and a like draw {like9(few)}; of the pairs that need more than {FEW2}, "
        f"{shut9(many)} and {like9(many)}. The table counts pairs, not breaks: a cluster of many groups has many pairs. "
        f"The last two columns were made after the second review. They give the like draws one by one: how many pairs of the row a draw closes (mean of the {n} draws with the lowest and highest), "
        f"and how many of the draws all new waters are above. In the rows of {FEW2} waters or fewer together there are {told9(lb_few)}. In the rows of more than {FEW2} there are {told9(lb_many)}. "
        "The rows share the draws, and the row *all* is the row of target pairs closed in Table 2.")
    add("", "")
    # Table 10: the confirmed rows under a second carry
    D2, two = SC["distances"], SC["distances"][link]
    c_both, c_only2, c_only1 = SC["new waters confirmed by both carries"], SC["by the second carry only"], SC["by the first carry only"]
    cell10 = [(r, cnt(DS[r]["confirmed_only"], "breaks closed"), cnt(D2[r], "breaks closed")) for r in dists]
    turn = [r for r, one, other_ in cell10 if q_among(*one) != q_among(*other_)]
    level10 = [r for r, one, other_ in cell10 if q_split(*one)[1] or q_split(*other_)[1]]   # the list's value equals that of a draw, under one carry or the other
    add("heading", f"## Table 10. The confirmed points under a second carry ({LATER3})")
    add("", "")
    add("Table 10: labels", "| | the map page's carry (Tables 3 and 7) | the second carry |")
    add("Table 10: rule", "|---|---|---|")
    add("Table 10: the new waters confirmed", f"| new waters of the list that the carry confirms | {Z['confirmed']:,} | {two['list']['points']:,} ({c_both:,} of the {Z['confirmed']:,}, and {c_only2:,} others) |")
    add("Table 10: the confirmed points of a like draw",
        f"| confirmed points of a like draw of all new waters | {q_mr([d['points'] for d in DS[link]['confirmed_only']['like']])} | {q_mr([d['points'] for d in two['like']])} |")
    for r in dists:
        add(f"Table 10: breaks closed at {r} A",
            f"| breaks closed with links within {r} A: the confirmed new waters against the confirmed points of each like draw | {told(DS[r]['confirmed_only'], 'breaks closed')} | {told(D2[r], 'breaks closed')} |")
    add("", "")
    add("Table 10: note",
        f"Which points count as confirmed depends on the carry between the two structures. The first column repeats Tables 3 and 7: the map page's carry (the local fit of `xstruct.py`). "
        f"The second column gives the same rows under a second carry, the one the self-check holds the first against: a point of {t} is carried into {ref} by the rigid fit of the C-alpha atoms within "
        f"{LOCAL2['C-alpha atoms within']:g} A of it (both files read by a second parser; residues paired by chain letter and number; at least {LOCAL2['pairs at least']} pairs; pairs more than "
        f"{LOCAL2['pairs dropped beyond']:g} A apart after the fit dropped once). As under the first carry, a point is confirmed when it has room in {ref} ({LOCAL2['room']:.1f} A or more from every "
        f"non-water atom) and a {ref} water within {ON2:g} A of the carried position. Both sides change with the carry: the list's confirmed waters ({c_only1:,} of the {Z['confirmed']:,} are not "
        f"confirmed by the second carry, {c_only2:,} others are) and the confirmed points of every like draw. Each cell of the last rows: the breaks the confirmed new waters close against the draws' "
        f"confirmed points (mean of {n} draws with the lowest and highest), then how many of the draws the list's value is above. "
        + (f"The count of draws differs between the two carries at {' and '.join(f'{r} A' for r in turn)}. " if turn else "The count of draws is the same under both carries at every distance. ")
        + (f"At {' and '.join(f'{r} A' for r in level10)} the list's value equals that of a draw, so one break more or fewer in one draw would change the count there. " if level10 else "")
        + f"No third way of carrying a point was tried. E3 was written and judged with the map page's carry at {link} A; this table changes no verdict.")
    add("", "")
    add("heading", "## Written down before the run")
    add("", "")
    add("expectations: labels", "| | about | measure | forecast, as written | value | like points, or the random sets | | verdict |")
    add("expectations: rule", "|---|---|---|---|---|---|---|---|")
    E, parts = judge(J), []
    by_measure = {"precision": "precision", "breaks closed per 100 confirmed points": "per 100 points"}
    src = {"E1": a, "E2": a, "E3": C_, "E5": ab}
    for k, (about, fc) in FORECAST.items():
        for p in E[k]["parts"]:
            parts.append((k, p))
            if "draws" in p:
                kind = by_measure.get(p["measure"], p["measure"])
                x, v = of(src[k], kind)
                nd = ND.get(kind)
                val = q_round(x, nd, False) if nd else f"{x[0]:,}"
                drw = (q_mr(v, nd, nd, False) if nd else q_mr(v)) + f"; the value is above {q_split(x, v)[2]} of the {n} draws"
                word = p["side"]
            elif "range" in p:
                val, drw = f"{p['value']:,}", f"mean {p_mean}, {LOW2:g}th-{HIGH2:g}th percentile {p['range'][0]:g}-{p['range'][1]:g}"
                word = "inside that range" if p["range"][0] <= p["value"] <= p["range"][1] else "outside that range"
            else:
                val, drw, word = f"{q_share(fa, na)} against {q_share(fb, nb)}", "", f"{q_round((abs(100 * (fa * nb - fb * na)), na * nb), 1, False)} points apart" if na and nb else "a share is not defined"
            add(f"expectations: {k}, {p['measure']}", f"| {k} | {about} | {p['measure']} | {p['forecast']} | {val} | {drw} | {word} | {p['verdict']} |")
    lost = [f"{k} ({p['measure']}: forecast {p['forecast'].split(' (')[0]}, found {p['side']})" if "side" in p else f"{k} ({p['measure']})" for k, p in parts if p["verdict"] != HOLDS[True]]
    ctl = J["control"]
    cp = [(b, m) for b, m in zip(ctl["breaks closed"], ctl["all merges"])]
    add("", "")
    add("expectations: how many hold, the size forecast",
        f"{sum(1 for _, p in parts if p['verdict'] == HOLDS[True])} of the {len(parts)} forecasts hold" + (f"; not: {'; '.join(lost)}." if lost else ".")
        + f" Size forecast (not a verdict on the list): {E['size']['about']}. They close {E['size']['value']:,}: {'inside' if E['size']['inside'] else 'outside'} the forecast.")
    add("", "")
    add("expectations: when they were written, the control's level",
        f"These lines were written after a pilot on the two deposited models and after the control's level was measured with the map page's {len(cp)} draws of like points (breaks closed "
        f"{min(ctl['breaks closed'])}-{max(ctl['breaks closed'])}, precision {q_round(q_ends(cp)[0], 2, False)}-{q_round(q_ends(cp)[1], 2, False)}), and before any water of the list was added to the network. "
        f"With {n} draws a like draw comes out *above every draw* of the others 1 time in {n + 1}. One merge can turn a verdict at the edge of the range.")
    add("", "")
    # what the fix round changed
    add("heading", "## Changed after the first run")
    add("", "")
    add("changed: the first run and its review",
        f"The first run of this page is commit {FIRST2}. One independent review then counted every number of that run again with its own code and found none wrong. "
        "It found that the page said more than its numbers show. This round changes the page for that. No expectation, no verdict and no count of the first run was changed: "
        "each stands in `bridges.json` under the name it had, and the new counts stand under the key `after`.")
    add("", "")
    add("changed: added",
        "- **Added, all made after the expectations and without a verdict:** Table 7 (other link distances, with "
        f"{N_MORE2:,} further draws of like points); Table 8 (where the like points stand, two stricter controls, the links between the points of a set); Table 9 (the target pairs by the "
        "number of waters between the groups); the second table of Table 5 (other sizes of a large group); the like points' value beside counts that stood alone (the clusters closed whole, "
        "the target pairs the list does not close, the waters on the ways); the W9 waters near an atom; the target under two other rules for W9.")
    add("changed: reworded",
        "- **Reworded:** the lead paragraph and the short answer (what holds at which link distance; precision is not settled); under Words the entries for W9, the cavity waters the list finds, "
        "confirmed and like points; the limits on like points and on the cavity grid. *In reach* is now *closed by the cavity waters alone*: the first run said the other breaks were out of the "
        "list's reach, and that was wrong.")
    add("changed: verdict words removed",
        "- **Verdict words removed** from every comparison that no expectation names (in Tables 1, 2, 3, 5 and 6 and in the limits). A count of draws stands there now.")
    add("changed: rounding",
        "- **Rounding:** every mean, share and rate is now rounded by one rule (see Words), so a few last digits differ from the first run. The stored counts are the same.")
    add("changed: Table 6",
        "- **Table 6:** the extents along the arm are the one-decimal values of `clusters.csv` as they stand there. The first run printed them without decimals, rounded a second time, which put two of them 1 A off.")
    add("", "")
    add("changed: the second review", "A second independent review then counted the additions of this round again (see the next section).")
    add("", "")
    add("heading", "## Changed after the second review")
    add("", "")
    add("changed after the second review: what it found",
        f"A second independent review counted again, with its own code, every count that the round above added: the key `after` of `bridges.json` as it stands at commit {SECOND2}. "
        "It found none wrong. It found lines of the self-check whose text said more than they test, one false sentence in the last section of this page, and rates that stood without their base level. "
        "This round changes the page and the self-check for that. No count of the first run and no count under the key `after` was changed; the new counts stand under the key `after2`. "
        "All of them were made after the second review and after every other result was seen: each is a description without a verdict.")
    add("", "")
    add("changed after the second review: added",
        "- **Added:** in Table 8 the three shares among all eligible points, the distances exactly at a limit, and the breaks that the stricter controls close in the sentence that compares them; "
        f"in Table 9 the like draws as counts (mean, lowest and highest, all new waters among the {n} draws); Table 10 (the confirmed rows under a second carry); under the second table of Table 5 "
        "the chance level and what ties its counts together.")
    add("changed after the second review: reworded",
        "- **Reworded:** under Table 8, *about as dense as the list* is now the number of points and of links, and *biased against closing these breaks by construction* is now the measured counts; "
        "the limits say, as the lead does, that a break closed by the list does not show that the water is there (they said *weak evidence*); Words says what *the list* stands for in its two uses.")
    add("changed after the second review: the self-check",
        "- **The self-check:** the lines that tested less than their text now say what they test, the counts in the last section are built from the check's own tables, and lines were added for the "
        "key `after2` and for the key `after` as the second review counted it (see *What the check covers*).")
    add("", "")
    add("changed after the second review: what is not reviewed", REVIEW_PAGE)
    add("", "")
    add("heading", "## Limits")
    add("", "")
    like_of = lambda rows: [num(r, "like_draws_that_close_it") for r in rows]  # noqa: E731
    by_draws, not_closed = like_of(both), like_of([r for r in pairs if num(r, "in_9SMI") and not num(r, "closed_by_list")])
    some, half = (lambda v: sum(1 for x in v if x > 0)), (lambda v: sum(1 for x in v if 2 * x >= n))
    add("limits: the two titles (compared without regard to case and spacing)",
        f"- **One pair of structures, in two states of the enzyme.** {t} is \"{titles[0]}\", {ref} is \"{titles[1]}\". A water or a link of one state need not exist in the other. "
        f"The targets are what {ref}'s waters join in {t}'s model.")
    add("limits: a link is a distance",
        f"- **A link is a distance** between N and O atoms ({R_LINK2} A). The models have no hydrogens, so a link is not a proven hydrogen bond. The counts change with this distance (Table 7): "
        f"{ref} closes " + ", ".join(f"{DS[r]['targets']['breaks']:,} breaks at {r} A" for r in dists) + f". The expectations were written and judged at {link} A only.")
    add("limits: a closed break is geometry",
        "- **A closed break is geometry.** It says that waters at these positions would link two groups of residues. It does not show that protons move there, and the page names no proton path.")
    add("limits: like points close many of the same breaks",
        f"- **Like points close many of the same breaks, and they are not chance.** Like points close {q_mr(vb)} of the {breaks:,} breaks, the list {xb:,}. "
        f"Of the {len(both):,} target pairs the list closes, {some(by_draws):,} are also closed by at least one of the "
        f"{n} like draws and {half(by_draws):,} by half of them or more. Of the {tp - len(both):,} target pairs the list does not "
        f"close, {some(not_closed):,} are closed by at least one draw and {half(not_closed):,} by half of them or more. "
        "So a break closed by the list does not show that the water is there. Like points are another dense filling of the same cavities (Table 8), so *no better than like points* does not mean "
        "no better than chance in the protein. The page has no control that stands for chance in the protein.")
    add("limits: the precision comparison",
        "- **The precision comparison is not like for like.** Like points link to each other more than the list's waters do (Table 8). The page does not measure what that does to their merges, "
        "so it cannot say whether the list is more precise than like points.")
    add("limits: the carry",
        f"- **Which points count as confirmed depends on the carry** between the two structures. Tables 3 and 7 and E3 use the map page's carry. Table 10 gives the confirmed rows a second time "
        f"under another carry: it confirms {two['list']['points']:,} new waters where the first confirms {Z['confirmed']:,}, and "
        + ("the list's place among the draws changes at one distance or more. " if turn else "the list's place among the draws stays as it is at every distance. ") + "No third way of carrying a point was tried.")
    add("limits: the cavity grid",
        f"- **The cavity grid.** The list's new waters and the like points stand on cavity grid points of {t}, {BESIDE2} A or more from every non-water atom "
        f"({RC['new waters nearer than the spacing to an atom']:,} of the {Z['new']:,} new waters lie closer). The cavity waters alone close {reach:,} of the {breaks:,} breaks; the other "
        f"{breaks - reach:,} are closed only when W9 waters outside the cavity grid are added as well. That does not put them out of the list's reach: beyond the {reach:,} the list "
        f"closes {gap(a)[0]:,} breaks and like points {q_mr(gap(a)[1])} ({q_among(*gap(a))}; made after the expectations). Points on the grid can join the same groups another way, "
        f"and a water of the list can lie close to a W9 water that is off the grid: {RC['with a water of the list on it']:,} of the {RC['W9 outside the cavities']:,} W9 waters outside the cavity grid have a "
        f"water of the list within {ON2:g} A ({RC['with a new water of the list on it']:,} of them a new water). Of the {cls['W9'][0]:,} needed W9 waters, {RC['needed W9 outside the cavities']:,} lie "
        f"outside the cavity grid, and {RC['needed, with a water of the list on it']:,} of these has a water of the list within {ON2:g} A. "
        f"{RC['W9 nearer than the spacing to an atom']:,} of the {Z['W9']:,} W9 waters lie closer than {BESIDE2} A to a non-water atom of {t} "
        f"({RC['of them cavity waters']:,} of them cavity waters, {RC['of them needed']:,} of them needed). No new water of the list and no like point can stand at exactly such a position, because both "
        f"keep {BESIDE2} A from every atom; they can only stand near it.")
    add("limits: no residue list",
        "- **No residue list from the literature was used.** The core is the seven ND subunits and the residues are all their Asp, Glu, His, Lys, Arg and Tyr. The page does not say which of them carry protons.")
    add("", "")
    add("heading", LAST)
    return out


OUT = ("bridges.json", "bridges.md", "pairs.csv", "clusters.csv", "bridges_{t}.pdb", "bridges_{t}.pml")


def parse_out(F, t="7R44"):
    """the six files as texts, with the counts, the rows and the viewer's atoms read from them"""
    O = dict(F)
    O.update({"J": json.loads(F["bridges.json"]), "pairs": list(csv.DictReader(io.StringIO(F["pairs.csv"]))), "clusters": list(csv.DictReader(io.StringIO(F["clusters.csv"]))),
              "viewer": [(ln[21], int(ln[22:26]), float(ln[30:38]), float(ln[38:46]), float(ln[46:54]), float(ln[54:60]), float(ln[60:66])) for ln in F[f"bridges_{t}.pdb"].splitlines() if ln.startswith("HETATM")]})
    return O


def read_out(folder, t="7R44"):
    """the files of a folder. A page that is not there is left out (a broken copy made without it); a line that reads the page then cannot run, and a line that cannot run has not passed"""
    return parse_out({f.format(t=t): open(os.path.join(folder, f.format(t=t))).read() for f in OUT if f != "bridges.md" or os.path.exists(os.path.join(folder, f))}, t)


def others_changed(status_text, top="water_ab/", own="results_cionly/bridges"):
    """the paths that `git status --porcelain` reports in a results folder of this project (top + "results..."), but for this page's own folder (top + own + "/").
    Both names of a renamed file are read"""
    paths = [x.strip().strip('"') for ln in status_text.splitlines() if ln.strip() for x in ln[3:].split(" -> ")]
    return [p for p in paths if p.startswith(top + "results") and not (p + "/").startswith(top + own.strip("/") + "/")]


def spaced(pts, r):
    """no two points closer than r"""
    return len(cKDTree(pts).query_pairs(r - 1e-9)) == 0


def slim(t):
    """the measures of Table 2 without the residues in large groups (Table 5 has those)"""
    return {k: v for k, v in t.items() if k != LARGE2}


# ---- the lines of the check. Each returns the list of what is wrong ([] = ok). X_: the inputs read and counted again, O: the output folder read from disk
def c_inputs(X_, O):
    """the list is the published list; the sets are the map page's and have the brief's sizes; the settings are the brief's; the group counts are the map page's"""
    J, Q, a, D = O["J"], X_["Q"], X_["a"], X_["D"]
    bad = list(Q["pub_bad"])
    pub = {int(r["rank"]): r for r in csv.DictReader(open(a.published)) if r["structure"] == a.target}
    n = sum(1 for r in Q["A_rows"] if int(r["rank"]) not in pub or not pub[int(r["rank"])]["class"].startswith("new"))
    bad += [f"{n:,} new waters of the map page are not new waters of the published list"] if n or sum(1 for r in pub.values() if r["class"].startswith("new")) != len(Q["A_rows"]) else []
    bad += [f"the list's positions differ from the map page's or the published list's by up to {max(Q['list_off'], Q['pub_off']):.4f} A"] if max(Q["list_off"], Q["pub_off"]) > 6e-4 else []
    bad += ["the points the like draws are taken from are not the grid points free by the check's own distances"] if Q["eligible_off"] > 1e-9 else []
    bad += [f"the list's scores differ from the published list's by up to {Q['score_off']:.5f}"] if Q["score_off"] > 5.1e-5 else []   # the published list prints four decimals
    wj = json.load(open(os.path.join(a.where, "where.json")))
    ws = wj["sets"]
    bad += differ({"new": ws["new"], "confirmed": ws["on"], "in a cavity": ws["only"], "found by the list": ws["only_found"]}, {k: J["sizes"].get(k) for k in ("new", "confirmed", "in a cavity", "found by the list")},
                  "sizes against the map page's where.json")
    bad += differ({"new": BRIEF["new"], "confirmed": BRIEF["confirmed"], "in a cavity": BRIEF["W9 in a cavity"], "found by the list": BRIEF["found"]},
                  {k: J["sizes"].get(k) for k in ("new", "confirmed", "in a cavity", "found by the list")}, "sizes against the brief")
    bad += differ(Q["G"]["sizes"], J["sizes"], "sizes")
    wg = wj["groups"]
    bad += differ({"groups": wg["groups"], "groups that hold a titratable residue": wg["groups that hold a titratable residue"], "core groups": wg["groups that hold a titratable residue of the membrane-arm core"],
                   "titratable residues": wg["titratable residues"], "deposited waters": wg["deposited waters"]}, {k: v for k, v in J["groups"].items() if k != "titratable residues of the core"},
                  "groups against the map page's where.json")
    bad += differ(Q["G"]["groups"], J["groups"], "groups")
    bad += differ({k: BRIEF[k] for k in ("groups", "groups that hold a titratable residue", "core groups")}, {k: J["groups"].get(k) for k in ("groups", "groups that hold a titratable residue", "core groups")},
                  "groups against the brief")
    want = {"link": R_LINK2, "on": ON2, "beside": BESIDE2, "clash": CLASH2, "G_INT": G_INT2, "residues": "Asp Glu His Lys Arg Tyr", "draws": N_DRAWS2, "tags": TAG2,
            "matched_on": ["region", "npol", "carbon", "close", "nwat"], "random_sets": N_PICK2, "random_sets_seed": SEED_PICK2, "large": BIG2, "bin": BIN2, "percentiles": [LOW2, HIGH2],
            "eligible_points": Q["eligible"]}
    bad += differ(want, J["settings"], "settings") + differ(Q["G"]["nd_chains"], J["nd_chains"], "nd_chains")
    bad += [f"seed: {J.get('seed')} in the file, {Q['seed']} from the two names"] if J.get("seed") != Q["seed"] else []
    bad += [f"nd_chains: the header read again gives {Q['G']['nd_chains']}, the map page's check holds {WH.ND_7R44}"] if Q["G"]["nd_chains"] != {v: k for k, v in WH.ND_7R44.items()} else []
    for pid, tt in zip((a.target, a.ref_name), Q["titles2"]):
        bad += [f"title of {pid}: {J['titles'].get(pid)!r} in the file, {tt!r} as gemmi reads it"] if " ".join(J["titles"].get(pid, "").split()).upper() != tt.upper() else []
    return bad


def c_target(X_, O):
    """the network, W9 and the targets by the second implementation; Table 1's networks; the table by subunit"""
    J, Q, S = O["J"], X_["Q"], X_["S"]
    G = Q["G"]
    bad = [f"W9: only {100 * Q['carry3'][1]:.1f}% of the waters lie within {BACK_R} A of their 9SMI position carried by the check's own fit ({100 * Q['carry3'][0]:.1f}% fitted by it)"] \
        if Q["carry3"][1] < BACK_SHARE or Q["carry3"][0] < BACK_FIT else []
    bad += ["the check's two searches for links (all atoms by where.near2; the sorted slabs) do not give the same links for W9 or for the list's new waters"] if Q["links_off"] else []
    cav = Q["cav"]
    if int(cav.sum()) != len(S["only"]) or not np.array_equal(Q["w9"][cav], S["only"]) or np.abs(Q["x9"][cav] - S["only_xyz"]).max() > 1e-9 or Q["cav_off"] > 6e-4:
        bad.append("the cavity waters of W9, by the check's rule, are not the 9SMI-only waters of where.sets and of the map page's file")
    tg = {k: v for k, v in J["targets"].items()}
    got = {"groups": J["groups"].get("groups"), "groups that hold a titratable residue": J["groups"].get("groups that hold a titratable residue"), "core groups": J["groups"].get("core groups"),
           "W9": J["sizes"].get("W9"), "W9 in a cavity": J["sizes"].get("in a cavity"), "target pairs": tg.get("pairs"), "groups in a target pair": tg.get("groups"), "clusters": tg.get("clusters"),
           "breaks": tg.get("breaks"), "breaks closed by the cavity waters alone": tg.get("cavity waters alone", {}).get("breaks")}
    bad += differ({k: v for k, v in BRIEF.items() if k in got}, got, "the brief's numbers")
    bad += differ({k: G["sizes"][k] for k in ("W9", "in a cavity", "waters of the reference")}, {k: J["sizes"].get(k) for k in ("W9", "in a cavity", "waters of the reference")}, "sizes")
    return bad + differ(G["targets"], tg, "targets") + differ({k: {x: y for x, y in v.items() if x != LARGE2} for k, v in G["networks"].items()},
                                                               {k: {x: y for x, y in v.items() if x != LARGE2} for k, v in J["networks"].items()}, "networks")


def c_sets(X_, O):
    """Table 2, the list's three sets: points added by explicit links, pairs as explicit sets, the check's union-find"""
    J, G = O["J"], X_["Q"]["G"]
    bad = [f"the sets of the file are {list(J['sets'])}"] if list(J["sets"]) != list(SETS2) else []
    for k in SETS2:
        bad += differ(slim(G["sets"][k]["list"]), slim(J["sets"].get(k, {}).get("list", {})), f"sets/{k}/list")
        bad += [f"sets/{k}/tag: {J['sets'].get(k, {}).get('tag')} in the file, the stream typed in the check is {TAG2[k]}"] if J["sets"].get(k, {}).get("tag") != TAG2[k] else []
    return bad


def like_props(Xw, D, pts, draws, name, slow=0):
    """what is wrong with draws of like points of the points pts: every point must be a free new cavity point of the grid, the points of a draw 2.4 A apart, and a draw must have,
    stratum by stratum, the region and the surroundings of the waters whose places it takes (the check's own counts of both). slow: so many points counted by plain distances too"""
    T, bad = Xw["trees"], []
    grid = D["grid_tree"] if "grid_tree" in D else cKDTree(D["L"]["xyz"])
    feat = lambda q, fast=True: [(int(a_),) + s_[3] for a_, s_ in zip(WH.arm2(Xw, q), WH.surr_fast(Xw, q) if fast else WH.surr2(Xw["R"], q))]  # noqa: E731
    tgt = Counter(feat(pts))
    if slow and feat(pts[:slow], fast=False) != feat(pts[:slow]):
        bad.append("the check's two ways of counting surroundings disagree")
    for j, q in enumerate(draws):
        tag = f"{name} {j + 1}"
        if not len(q):
            bad.append(f"{tag} holds no point")
            continue
        if T["wat"].query(q)[0].min() <= BESIDE2 - 1e-3 or T["heavy"].query(q)[0].min() < BESIDE2 - 1e-3 or grid.query(q)[0].max() > 1e-3 or not spaced(q, BESIDE2):
            bad.append(f"{tag} holds points that are not free new cavity points {BESIDE2} A apart")
        have = Counter(feat(q))
        if sum((have - tgt).values()) or sum((tgt - have).values()) != len(pts) - len(q):
            bad.append(f"{tag} does not have the region and surroundings of the waters whose places it takes ({len(pts) - len(q)} places empty)")
    return bad


def draw_props(Xw, Q, D):
    """what is wrong with the like points of the three sets as the check draws them from its seed and the streams typed in it"""
    return [x for k in SETS2 for x in like_props(Xw, D, Q["lx"][Q["member"][k]], Q["draws"][k], f"{k}, like draw", slow=150 if k == ALL2 else 0)]


def c_draws(X_, O):
    """the like draws: drawn again from the seeds they are the points compute draws; free new cavity points, 2.4 A apart, matched stratum by stratum; every row recounted"""
    J, Q = O["J"], X_["Q"]
    G, bad = Q["G"], list(Q["draw_bad"])
    for k in SETS2:
        kept = X_["kept"].get(k, [])
        if len(kept) != N_DRAWS2:
            bad.append(f"{k}: compute made {len(kept)} draws, the brief says {N_DRAWS2}")
        for j, q in enumerate(Q["draws"][k]):
            if j < len(kept) and (len(kept[j]) != len(q) or np.abs(np.asarray(kept[j]) - q).max() > 1e-9):
                bad.append(f"{k}, like draw {j + 1}: the points compute draws are not the draw from the check's seed and stream [{Q['seed']}, {j}, {TAG2[k]}] with every surrounding matched")
        got = J["sets"].get(k, {})
        bad += differ([slim(x) for x in G["sets"][k]["like"]], [slim(x) for x in got.get("like", [])], f"sets/{k}/like")
        bad += differ(G["sets"][k]["places_left_empty"], got.get("places_left_empty"), f"sets/{k}/places_left_empty")
    return bad + differ(G["control"], J["control"], "control")


def c_confirmed(X_, O):
    """Table 3: the confirmed points of each like draw of all new waters (their state after the carry), their number and their breaks; the states compute gave the first five
    draws against the check's own carry (carry_clause)"""
    J, Q = O["J"], X_["Q"]
    bad = differ({"list": slim(Q["G"]["confirmed_only"]["list"]), "like": [slim(x) for x in Q["G"]["confirmed_only"]["like"]]},
                 {"list": slim(J["confirmed_only"]["list"]), "like": [slim(x) for x in J["confirmed_only"]["like"]]}, "confirmed_only")
    return bad + carry_clause(X_)


def carry_clause(X_):
    """the carry clause of line 5: the states that compute's carry gave the points of the first CARRY_DRAWS like draws of all new waters (the map page's carry), pooled, against
    the states the check's own carry (where.states3) gives the same points, within the map page's limits (where.agree: the same state for 97.5% of the points both carries can
    compare, 96% of the points one carry confirms confirmed by the other, 98% of the points one can compare comparable by the other). It is loose: the two carries need not agree
    point by point, and a carry that is off by less than these limits passes"""
    Q, kept = X_["Q"], X_.get("kept") or {}
    st, mine, pts = kept.get("states", []), kept.get(ALL2, [])[-N_DRAWS2:], Q["draws"][ALL2][:CARRY_DRAWS]
    if len(st) < CARRY_DRAWS or len(mine) < CARRY_DRAWS or any(len(s_) != len(q) or len(m) != len(q) or (len(q) and np.abs(np.asarray(m) - q).max() > 1e-9) for s_, m, q in zip(st, mine, pts)):
        return [f"the carry clause cannot run: compute gave states for {len(st)} like draws, and they must be one for each point of the check's own first {CARRY_DRAWS} draws"]
    return WH.agree(X_, np.concatenate(pts), np.concatenate([np.asarray(s_) for s_ in st[:CARRY_DRAWS]]), f"the first {CARRY_DRAWS} like draws of all new waters, together")


def c_choice(X_, O):
    """Table 4: the found flags, the random sets drawn again and recounted, the classes by leave-one-out, the shares"""
    J, Q = O["J"], X_["Q"]
    bad = [f"{Q['found_off']:,} cavity waters whose found flag in the map page's file is not what plain distances to the published list give"] if Q["found_off"] else []
    return bad + differ(Q["G"]["choice"], J["choice"], "choice") + differ(Q["G"]["classes"], J["classes"], "classes")


def c_large(X_, O):
    """Table 5: the core residues in large groups of every network, set and draw; the bins along the arm with the axis found again"""
    J, G = O["J"], X_["Q"]["G"]
    bad = differ({k: v[LARGE2] for k, v in G["networks"].items()}, {k: v.get(LARGE2) for k, v in J["networks"].items()}, "networks, residues in large groups")
    for k in SETS2:
        got = J["sets"].get(k, {})
        bad += differ([G["sets"][k]["list"][LARGE2]] + [x[LARGE2] for x in G["sets"][k]["like"]], [got.get("list", {}).get(LARGE2)] + [x.get(LARGE2) for x in got.get("like", [])], f"sets/{k}, residues in large groups")
    bad += differ([x[LARGE2] for x in G["confirmed_only"]["like"]], [x.get(LARGE2) for x in J["confirmed_only"]["like"]], "confirmed_only, residues in large groups")
    return bad + differ(G["along"], J["along"], "along") + differ(G["axis"], J["axis"], "axis")


def c_clusters(X_, O):
    """clusters.csv: every cell of every row counted again"""
    Q, rows = X_["Q"], O["clusters"]
    bad = [f"clusters.csv has {len(rows)} rows, the check counts {len(Q['clusters'])} clusters"] if len(rows) != len(Q["clusters"]) else []
    bad += [f"clusters.csv has the columns {list(rows[0])}"] if rows and list(rows[0]) != list(CLUSTER_COLS2) else []
    for r, w in zip(rows, Q["clusters"]):
        off = [f"{c} {r.get(c)!r} in the file, {w[c]!r} counted again" for c in CLUSTER_COLS2 if r.get(c) != w[c]]
        bad += [f"cluster {w['cluster']}: " + "; ".join(off[:3])] if off else []
    return bad + differ(Q["G"]["example_cluster"], O["J"].get("example_cluster"), "example_cluster")


def way_of(text):
    """the list's waters named on a way: (rank, tier, confirmed) of each, or None if the cell is not written as rank:tier:confirmed"""
    out = []
    for tk in text.split():
        m = re.fullmatch(r"(\d+):([A-D]):([01])", tk)
        if not m:
            return None
        out.append((int(m.group(1)), m.group(2), int(m.group(3))))
    return out


def ways_of(pairs, conf_of):
    """the counts of the ways that bridges.json holds, from the rows of pairs.csv"""
    tally = lambda v: {str(k): n for k, n in sorted(Counter(v).items())}  # noqa: E731
    num = lambda r, c: int(r[c])  # noqa: E731
    on = {int(tk.split(":")[0]) for r in pairs for tk in r["list_waters_on_a_way"].split()}
    both = [r for r in pairs if num(r, "in_9SMI") and num(r, "closed_by_list")]
    return {"pairs": len(pairs), "in 9SMI": sum(num(r, "in_9SMI") for r in pairs), "joined by all new waters": sum(num(r, "closed_by_list") for r in pairs), "in 9SMI and closed by all new waters": len(both),
            "fewest 9SMI waters": tally(num(r, "fewest_9SMI_waters") for r in pairs if num(r, "in_9SMI")), "list waters on a way": tally(len(r["list_waters_on_a_way"].split()) for r in pairs if num(r, "closed_by_list")),
            "list waters on the ways": len(on), "of them confirmed": sum(conf_of.get(k, 0) for k in on), "closed by the list, by like draws": tally(num(r, "like_draws_that_close_it") for r in both),
            "not closed by the list, by like draws": tally(num(r, "like_draws_that_close_it") for r in pairs if num(r, "in_9SMI") and not num(r, "closed_by_list"))}


def c_pairs(X_, O):
    """pairs.csv: every row counted again; each named way joins its two groups when added alone, has the fewest list waters and, among such ways, the smallest sum of ranks
    (the check's own search); the fewest 9SMI waters; the counts of the ways in bridges.json from the rows"""
    Q, rows, S = X_["Q"], O["pairs"], X_["S"]
    N, bad = Q["N"], []
    bad += [f"pairs.csv has {len(rows)} rows, the check counts {len(Q['pairs'])} pairs"] if len(rows) != len(Q["pairs"]) else []
    if not rows or list(rows[0]) != list(PAIR_COLS2):
        return bad + [f"pairs.csv has the columns {list(rows[0]) if rows else []}"]
    n_way = 0
    for r, w in zip(rows, Q["pairs"]):
        off = [f"{c} {r.get(c)!r} in the file, {w[c]!r} counted again" for c in PAIR_COLS2[:-1] if r.get(c) != w[c]]
        bad += [f"pair {w['group_a']}-{w['group_b']}: " + "; ".join(off[:3])] if off else []
        best, named = Q["way"].get((int(w["group_a"]), int(w["group_b"]))), way_of(r.get("list_waters_on_a_way", ""))
        if best is None:
            n_way += bool(r.get("list_waters_on_a_way"))
            continue
        if named is None or len({k for k, _, _ in named}) != len(named) or any(Q["tier_of"].get(k) != tr or Q["conf_of"].get(k) != cf for k, tr, cf in named):
            bad.append(f"pair {w['group_a']}-{w['group_b']}: the waters on the way are not new waters of the list written as rank:tier:confirmed ({r.get('list_waters_on_a_way', '')[:40]})")
            continue
        ranks = [k for k, _, _ in named]
        if (len(ranks), sum(ranks)) != best or ranks != sorted(ranks):
            n_way += 1
            bad.append(f"pair {w['group_a']}-{w['group_b']}: the way named has {len(ranks)} waters of the list (ranks adding to {sum(ranks)}); the check's search finds {best[0]} (adding to {best[1]})")
            continue
        lab = N.groups(N.links(S["xyz"][np.array(ranks, int) - 1]))
        if lab[Q["group_of"][int(w["group_a"])]] != lab[Q["group_of"][int(w["group_b"])]]:
            n_way += 1
            bad.append(f"pair {w['group_a']}-{w['group_b']}: the waters named, added alone, do not join the two groups")
    bad += [f"{n_way:,} rows whose way is not a way with the fewest waters of the list"] if n_way else []
    return bad + differ(ways_of(rows, Q["conf_of"]), O["J"]["ways"], "ways")


def c_expect(X_, O):
    """the expectations as committed: the stored verdicts and the page's rows against the check's own reading of the brief's text"""
    J, page = O["J"], O["bridges.md"]
    E = judge(J)
    bad = differ(E, J["expectations"], "expectations")
    i = page.find("## Written down before the run")
    rows = [[c.strip() for c in ln.split("|")[1:-1]] for ln in page[i:page.find("\n\n", page.find("|---", i))].splitlines() if ln.startswith("| E")] if i >= 0 else []
    want = [(k, about, p["measure"], p["forecast"], p["verdict"]) for k, (about, _) in FORECAST.items() for p in E[k]["parts"]]
    got = [(r[0], r[1], r[2], r[3], r[7]) for r in rows if len(r) == 8]
    bad += [f"the page's row of {w[0]} ({w[2]}) does not give the committed text and the verdict it leads to: {g}" for w, g in zip(want, got) if w != g]
    bad += [f"the page has {len(got)} rows of expectations, the brief {len(want)} forecasts"] if len(got) != len(want) else []
    size = f"Size forecast (not a verdict on the list): {SIZE_TEXT}. They close {E['size']['value']:,}: {'inside' if E['size']['inside'] else 'outside'} the forecast."
    return bad + ([f"the page does not say: {size}"] if size not in page else [])


def c_words(X_, O):
    """every line of the page down to the heading of its last section, built again by words_of: each must stand on the page, in its place"""
    page = O["bridges.md"].split("\n")
    built = words_of(O["J"], O["pairs"], O["clusters"], X_["Q"]["titles2"])
    bad = c_last(O["bridges.md"])
    if len(page) > len(built) and page[len(built) - 1] != LAST:
        bad.append("the page's last section does not start where the lines built again end")
    for n, (what, text) in enumerate(built):
        got = page[n] if n < len(page) else None
        loose = "without regard to case" in what
        ok = got is not None and (" ".join(text.split()).upper() == " ".join(got.split()).upper() if loose else text == got)
        if not ok:
            k = next((i for i, (x, y) in enumerate(zip(text, got or "")) if x != y), min(len(text), len(got or "")))
            bad.append(f"line {n + 1} ({what or 'an empty line'}) is not what the stored counts give: the page has ...{(got or '')[max(k - 30, 0):k + 40]!r}, built again ...{text[max(k - 30, 0):k + 40]!r}")
    return bad


def pymol_load(a, folder, J):
    """the viewer script run line by line in this process, the deposited model read from disk"""
    from pymol import cmd
    t = J["target"]
    text = raw = open(os.path.join(folder, f"bridges_{t}.pml")).read()
    text = text.replace(f"fetch {t}, deposited, async=0", f"load {os.path.abspath(os.path.join(a.ci_dir, t + '.pdb'))}, deposited").replace(f"load bridges_{t}.pdb", f"load {os.path.abspath(folder)}{os.sep}bridges_{t}.pdb")
    if text == raw or f"load {os.path.abspath(folder)}{os.sep}bridges_{t}.pdb, {OBJ2}\n" not in text:
        return None, raw
    cmd.reinitialize()
    cmd.feedback("disable", "all", "everything")
    for ln in text.splitlines():
        if ln.strip() and not ln.strip().startswith("#"):
            cmd.do(ln.strip())
    return cmd, raw


def c_viewer(X_, O):
    """the viewer files: the atoms are the sets the legend names, at the positions counted again; every legend line agrees with its colour command and with what PyMOL shows"""
    J, Q, S, a = O["J"], X_["Q"], X_["S"], X_["a"]
    t, bad, v = J["target"], [], O["viewer"]
    # the list's waters on the ways, from the rows of pairs.csv: the cluster of the first pair (by group numbers) that 9SMI joins too, else 0
    on = {}
    for r in sorted(O["pairs"], key=lambda r: (int(r["group_a"]), int(r["group_b"]))):
        for tk in r["list_waters_on_a_way"].split():
            k = int(tk.split(":")[0])
            on[k] = on.get(k) or int(r["cluster"] or 0)
    w = sorted(Q["view9"] + [("3" if Q["conf_of"].get(k) else "4", k, *(float(x) for x in S["xyz"][k - 1]), float(S["score"][k - 1]), float(c)) for k, c in on.items()])
    if len(v) != len(w) or [x[:2] for x in v] != [x[:2] for x in w] or np.abs(np.array([x[2:5] for x in v]) - np.array([x[2:5] for x in w])).max() > 6e-4:
        bad.append(f"the viewer file's waters ({len(v):,}) are not the W9 waters in the groups of the clusters and the list's waters on the ways ({len(w):,}), at their positions")
    elif [(f"{x[5]:.2f}", f"{x[6]:.2f}") for x in v] != [(f"{x[5]:.2f}", f"{x[6]:.2f}") for x in w]:
        bad.append("the viewer file's occupancy or B column is not the list's score or the cluster number")
    if v and X_["trees"]["heavy"].query(np.array([x[2:5] for x in v]))[0].min() < CLASH2 - 0.01:
        bad.append(f"the viewer file holds waters closer than {CLASH2:g} A to an atom of {t}: not in its frame")
    want = {c: sum(1 for x in w if x[0] == c) for c in LEGEND2}
    bad += differ(want, J["viewer"], "viewer")
    pdb = O[f"bridges_{t}.pdb"]
    cmd, text = pymol_load(a, X_["folder"], J)
    if cmd is None:
        return bad + ["the viewer script does not fetch the model and load the viewer file under the names expected"]
    if OBJ2 not in cmd.get_object_list() or "deposited" not in cmd.get_object_list():
        return bad + [f"PyMOL: the script leaves the objects {cmd.get_object_list()}, not deposited and {OBJ2}"]
    got = {c: cmd.count_atoms(f"{OBJ2} and chain {c}") for c in LEGEND2}
    bad += [f"PyMOL: atoms by chain {got}, the sets counted again {want}"] if got != want else []
    shown = {c: cmd.count_atoms(f"{OBJ2} and chain {c} and rep spheres") for c in LEGEND2}
    bad += [f"PyMOL: atoms shown as spheres by chain {shown}, the legend names {want}"] if shown != want else []
    col_cmd = {m_.group(2): m_.group(1) for m_ in re.finditer(r"^color (\w+), (?:\w+) and chain (\w+)[ \t]*$", text, re.M)}
    legend = {m_.group(1): (m_.group(2), m_.group(3)) for m_ in re.finditer(r"^# (\w+) \((\w+)\) = (.*)$", text, re.M)}
    remark = {m_.group(1): m_.group(2) for m_ in re.finditer(r"^REMARK 999 Chain (\w+): (.*)\.$", pdb, re.M)}
    for c in LEGEND2:
        if c not in legend or c not in col_cmd or c not in remark:
            bad.append(f"the viewer files have no legend line, no colour command or no remark for chain {c}")
            continue
        seen = set()
        cmd.iterate(f"{OBJ2} and chain {c}", "seen.add(color)", space={"seen": seen})
        if legend[c][0] != col_cmd[c] or seen != {cmd.get_color_index(legend[c][0])}:
            bad.append(f"PyMOL: the legend calls chain {c} {legend[c][0]}; its colour command says {col_cmd[c]}")
        if any(x not in legend[c][1] for x in LEGEND2[c]) or legend[c][1] != remark[c]:
            bad.append(f"the legend of chain {c} does not say {' ... '.join(LEGEND2[c])}, or differs from the remark of the .pdb file: {legend[c][1][:70]}")
    bad += ["two chains of the viewer have one colour"] if len(set(col_cmd.values())) != len(col_cmd) else []
    core = cmd.count_atoms("arm_core and name CA")
    n_ca = int(((X_["R"]["name"] == "CA") & (X_["R"]["el"] == "C") & np.isin(X_["R"]["chain"], list(WH.ND_7R44))).sum())
    bad += [f"PyMOL: selection arm_core holds {core:,} C-alpha atoms, the seven ND chains {n_ca:,}"] if core != n_ca else []
    if any(";" in ln for ln in text.splitlines() if ln.lstrip().startswith("#")):
        bad.append("PyMOL: a comment line of the script holds a semicolon, and PyMOL runs what follows one")
    k = Q["G"]["example_cluster"]
    n_ex = sum(1 for x in w if x[6] == k)
    if f"b > {k - 0.5} and b < {k + 0.5}" not in text or f"number {k}:" not in text or cmd.count_atoms(f"{OBJ2} and b > {k - 0.5} and b < {k + 0.5}") != n_ex:
        bad.append(f"PyMOL: the example of the script does not select the {n_ex:,} waters of the largest cluster (number {k})")
    return bad


def c_page(X_, O):
    """the six texts made again by files() from what the stored files hold. A real test for bridges.md, the viewer script and the remarks of the .pdb file: they are built
    from bridges.json, the rows of the two CSV files and the atoms of the .pdb, so a text typed over, or a table changed without the page, shows. For bridges.json, the two CSV
    files and the atom lines of the .pdb it is only the same file read and written again: it shows a file that the script would not write so (the indentation, the form of
    a number, a quoting, a line ending) and nothing about its counts. The order of the keys is not among these: they are written again in the order read (line 25 holds the
    order of the top-level keys, line 15 the whole file)"""
    F = files(O["J"], {"pairs": O["pairs"], "clusters": O["clusters"], "viewer": O["viewer"]})
    return [f"{f} is not what the stored counts and rows give" for f in F if F[f] != O[f]]


def c_fresh(X_, O):
    if X_.get("fresh") is None:
        return [f"run stops on the inputs and writes nothing: {X_.get('fresh_error')}"]
    return [f"{f} differs from the file made again from the inputs" for f in X_["fresh"] if X_["fresh"][f] != O.get(f)]


def c_others(X_, O):
    """no results folder of this project but this page's own changed since the last commit: git is asked about the whole project folder, and every path under a folder
    whose name starts with "results" counts, but for the paths under this page's own folder. A broken copy hands the line a made-up status text in place of git's answer
    (X_["git_status"]): such a copy tests how the status is read, not the call to git"""
    here = os.path.dirname(HERE)
    own = os.path.relpath(os.path.abspath(X_["a"].out), here).replace(os.sep, "/")
    if X_.get("git_status") is not None:
        return [f"changed since the last commit: {p}" for p in others_changed(X_["git_status"], os.path.basename(here) + "/", own)]
    top = subprocess.run(["git", "rev-parse", "--show-prefix"], capture_output=True, text=True, cwd=here)
    r = subprocess.run(["git", "status", "--porcelain", "--", "."], capture_output=True, text=True, cwd=here)
    if top.returncode or r.returncode:
        return [f"git: {(top.stderr or r.stderr).strip()[:100]}"]
    return [f"changed since the last commit: {p}" for p in others_changed(r.stdout, top.stdout.strip(), own)]


# ---- the lines for what the fix round added (the key "after" of bridges.json). Each holds the stored counts against recount_after's
def stored_after(O):
    """the counts made after the expectations, as bridges.json stores them ({} if it stores none)"""
    return O["J"].get("after") or {}


def same_points(kept, mine, name, seed_of):
    """what is wrong if the points compute drew are not the check's own draws from the typed seeds"""
    bad = [f"{name}: compute made {len(kept)} draws, the check {len(mine)}"] if len(kept) != len(mine) else []
    for j, (p, q) in enumerate(zip(kept, mine)):
        if len(p) != len(q) or (len(q) and np.abs(np.asarray(p) - q).max() > 1e-9):
            bad.append(f"{name} {j + 1}: the points compute draws are not the draw from the seed {seed_of(j)} by the page's rule")
    return bad


def c_distances(X_, O):
    """Table 7: the settings of the additions; at 3.2, 3.5 and 3.8 A the network, the core groups, the target of W9, the sets, their like draws, the confirmed points and E4's random
    sets by the second implementation; the column of 3.5 A against the counts of Tables 1 to 4"""
    J, Q, AF = O["J"], X_["Q"], stored_after(O)
    GA, got = Q["G"]["after"], AF.get("distances", {})
    names = [f"{r:g}" for r in DIST2]
    bad = [f'bridges.json holds under "after": {sorted(AF)}'] if sorted(AF) != sorted(KEYS_AFTER) else []
    bad += differ(GA["settings"], AF.get("settings", {}), "after/settings")
    bad += [f"after/distances: the columns are {list(got)}, the page names {names}"] if list(got) != names else []
    less = lambda d: {k: v for k, v in d.items() if k != "further"}  # noqa: E731  the further draws have their own line
    for r in names:
        bad += differ(less(GA["distances"][r]), less(got.get(r, {})), f"after/distances/{r}")
    cut = lambda s: {"list": {k: s["list"][k] for k in SLIM2}, "like": [{k: x[k] for k in SLIM2} for x in s["like"]]}  # noqa: E731
    rs = J["choice"]["random sets"]
    was = {"core groups": J["groups"]["core groups"], "targets": {k: J["targets"][k] for k in ("pairs", "groups", "breaks", "clusters", "cavity waters alone")},
           "sets": {k: cut(J["sets"][k]) for k in (ALL2, AB2)}, "confirmed_only": cut(J["confirmed_only"]),
           "choice": {"breaks closed by the found waters": J["choice"]["breaks closed by the found waters"],
                      "random sets": {"n": rs["n"], "breaks closed": rs["breaks closed"], "lowest percentile": rs["low"], "highest percentile": rs["high"]}}}
    return bad + differ(was, less(got.get(f"{R_LINK2:g}", {})), f"after/distances/{R_LINK2:g} against the counts made for the expectations")


def c_further(X_, O):
    """the 100 further draws of like points: drawn again from their seeds they are the points compute draws; like points by the check's own tests; their rows at the three distances"""
    Q, AF = X_["Q"], stored_after(O)
    GA = Q["G"]["after"]
    bad = list(Q["more_bad"]) + same_points(X_["kept"].get("further", []), Q["more"], "further draw", lambda j: [Q["seed"], j, TAG_MORE2])
    bad += differ(GA["further"], AF.get("further", {}), "after/further")
    for r in (f"{r:g}" for r in DIST2):
        bad += differ(GA["distances"][r]["further"], AF.get("distances", {}).get(r, {}).get("further", []), f"after/distances/{r}/further")
    return bad


def c_overlap(X_, O):
    """Table 8, first and third table: where the like points stand, and how the points of a set lie to each other, by plain distances and the check's own links"""
    Q, AF = X_["Q"], stored_after(O)
    return differ(Q["G"]["after"]["overlap"], AF.get("overlap", {}), "after/overlap") + differ(Q["G"]["after"]["links"], AF.get("links", {}), "after/links")


def c_controls(X_, O):
    """Table 8, second table: the two stricter controls drawn again with the check's own mask; no point within 1 A of what the control keeps away from; like points otherwise"""
    Q, AF = X_["Q"], stored_after(O)
    bad = list(Q["away_bad"])
    for k in AWAY2:
        bad += same_points(X_["kept"].get(k, []), Q["away"][k], f"{k}, draw", lambda j, k=k: [Q["seed"], j, TAG_AWAY2[k]])
    return bad + differ(Q["G"]["after"]["controls"], AF.get("controls", {}), "after/controls")


def c_reach(X_, O):
    """the W9 waters outside the cavity grid and near an atom; the list's waters that find a cavity water and are not new; the target under two other rules for W9"""
    Q, AF = X_["Q"], stored_after(O)
    GA = Q["G"]["after"]
    return differ(GA["reach"], AF.get("reach", {}), "after/reach") + differ(GA["found"], AF.get("found", {}), "after/found") + differ(GA["w9 rules"], AF.get("w9 rules", []), "after/w9 rules")


def c_sizes(X_, O):
    """Table 5, second table: six sizes of a large group for every network, set and draw; the clusters a set closes whole or not at all"""
    J, Q, AF = O["J"], X_["Q"], stored_after(O)
    GA, LG, CL = Q["G"]["after"], AF.get("large", {}), AF.get("clusters", {})
    bad = differ(GA["large"], LG, "after/large") + differ(GA["clusters"], CL, "after/clusters")
    # two comparisons of stored counts with stored counts (no recount): the size of the first table as bridges.json holds it for Table 5, and the list's clusters as the rows
    # of clusters.csv give them. They run whatever the recounts above say
    i = SIZES2.index(BIG2)
    for k in SETS2:
        mine = LG.get("sets", {}).get(k, {})
        bad += differ([J["sets"][k]["list"][LARGE2]] + [x[LARGE2] for x in J["sets"][k]["like"]], [(mine.get("list") or [None] * len(SIZES2))[i]] + [x[i] for x in mine.get("like", [])],
                      f"after/large/{k} at {BIG2}, stored, against the stored counts of the first table")
    rows = O["clusters"]
    bad += differ({"every break closed": sum(1 for r in rows if int(r["closed_by_list"]) == int(r["breaks"])), "no break closed": sum(1 for r in rows if int(r["closed_by_list"]) == 0)},
                  {k: CL.get(k, {}).get("list") for k in ("every break closed", "no break closed")}, "after/clusters, stored, against the rows of clusters.csv")
    return bad


def c_ways(X_, O):
    """the list's waters on the named ways and Table 9, from the rows of pairs.csv; Table 9 from the check's own rows as well"""
    Q, AF, rows = X_["Q"], stored_after(O), O["pairs"]
    if not rows or list(rows[0]) != list(PAIR_COLS2):
        return [f"pairs.csv has the columns {list(rows[0]) if rows else []}"]
    odd = [r for r in rows if r["in_9SMI"] not in ("0", "1") or (r["in_9SMI"] == "1") != r["fewest_9SMI_waters"].isdigit()]
    if odd:   # a target pair has a way of 9SMI waters, and only a target pair has one
        return [f"pairs.csv: {len(odd)} rows are marked as target pairs without a number of 9SMI waters on a way, or the other way round (the first: groups {odd[0]['group_a']} and {odd[0]['group_b']})"]
    hit = {int(tk.split(":")[0]) for r in rows if int(r["in_9SMI"]) for tk in r["list_waters_on_a_way"].split()}
    rest = {int(tk.split(":")[0]) for r in rows if not int(r["in_9SMI"]) for tk in r["list_waters_on_a_way"].split()} - hit
    conf = lambda s: sum(Q["conf_of"].get(k, 0) for k in s)  # noqa: E731  confirmed, by the map page's state of each new water
    mine = {"target pairs": {"waters": len(hit), "confirmed": conf(hit)}, "other pairs only": {"waters": len(rest), "confirmed": conf(rest)}}
    bad = differ(mine, AF.get("on ways", {}), "after/on ways") + differ(on_ways2(rows), AF.get("on ways", {}), "after/on ways, by the marks of pairs.csv")
    bf = by_fewest(rows)
    bad += [f"Table 9's classes hold {sum(v['pairs'] for v in bf.values()):,} pairs, pairs.csv has {sum(int(r['in_9SMI']) for r in rows):,} target pairs"] if sum(v["pairs"] for v in bf.values()) != sum(int(r["in_9SMI"]) for r in rows) else []
    return bad + differ(bf, AF.get("by fewest", {}), "after/by fewest") + differ(Q["G"]["after"]["by fewest"], AF.get("by fewest", {}), "after/by fewest, from the check's own rows")


FIRST_FILES = {}   # the files of the first run, as git gives them


def c_first(X_, O):
    """no count of the first run was changed: bridges.json without the key "after", the two CSV files and the two viewer files are the files of the first run's commit"""
    a = X_["a"]
    rel = os.path.relpath(os.path.abspath(a.out), os.path.dirname(HERE))
    if rel not in FIRST_FILES:
        got = {}
        for f in OUT:
            r = subprocess.run(["git", "show", f"{FIRST2}:./{rel}/{f.format(t=a.target)}"], capture_output=True, text=True, cwd=os.path.dirname(HERE))
            if r.returncode:
                return [f"git does not give {f.format(t=a.target)} of commit {FIRST2}: {r.stderr.strip()[:100]}"]
            got[f.format(t=a.target)] = r.stdout
        FIRST_FILES[rel] = got
    was = FIRST_FILES[rel]
    bad = differ(json.loads(was["bridges.json"]), {k: v for k, v in O["J"].items() if k not in ("after", "after2")}, f"bridges.json against commit {FIRST2}")
    return bad + [f"{f} is not the file of commit {FIRST2}" for f in was if f not in ("bridges.json", "bridges.md") and was[f] != O.get(f)]


SECOND_FILE = {}   # bridges.json of the commit that the second review counted, as git gives it


def c_second(X_, O):
    """no count under the key "after" was changed after the second review: the key is that of the second review's commit, read from git; bridges.json holds the keys it
    held there, in their order, and after them the key "after2" alone"""
    a = X_["a"]
    rel = os.path.relpath(os.path.abspath(a.out), os.path.dirname(HERE))
    if rel not in SECOND_FILE:
        r = subprocess.run(["git", "show", f"{SECOND2}:./{rel}/bridges.json"], capture_output=True, text=True, cwd=os.path.dirname(HERE))
        if r.returncode:
            return [f"git does not give bridges.json of commit {SECOND2}: {r.stderr.strip()[:100]}"]
        SECOND_FILE[rel] = json.loads(r.stdout)
    was = SECOND_FILE[rel]
    bad = differ(was.get("after", {}), O["J"].get("after", {}), f"bridges.json, the key after, against commit {SECOND2}")
    return bad + ([f"bridges.json holds the keys {list(O['J'])}: not those of commit {SECOND2} followed by after2"] if list(O["J"]) != list(was) + ["after2"] else [])


def stored_after2(O):
    """the counts made after the second review, as bridges.json stores them ({} if it stores none)"""
    return O["J"].get("after2") or {}


def c_levels(X_, O):
    """Table 8, the levels and the distances at a limit: the three counts among all eligible points, the points at exactly 1 A from the nearest new water and the points closer
    (of every like draw, and at 1 A of all eligible points), the links of exactly the link distance for every set and draw; the keys and the settings of the key after2"""
    Q, A2 = X_["Q"], stored_after2(O)
    GA = Q["G"]["after2"]
    bad = [f'bridges.json holds under "after2": {sorted(A2)}'] if sorted(A2) != sorted(KEYS_AFTER2) else []
    return bad + differ(GA["settings"], A2.get("settings", {}), "after2/settings") + differ(GA["levels"], A2.get("levels", {}), "after2/levels") + differ(GA["ties"], A2.get("ties", {}), "after2/ties")


def c_draws9(X_, O):
    """Table 9, the like draws one by one: the target pairs of each class that each draw closes, from the check's own rows and the pairs its own draws join"""
    return differ(X_["Q"]["G"]["after2"]["by fewest"], stored_after2(O).get("by fewest", {}), "after2/by fewest")


def c_carry2(X_, O):
    """Table 10: the new waters that the second carry confirms (by both carries, by one only), the points of each like draw it confirms, and what they close at each distance"""
    return differ(X_["Q"]["G"]["after2"]["second carry"], stored_after2(O).get("second carry", {}), "after2/second carry")


def made_up(b1, m1, like1, c3, like3, b5, m5, like5, x4, found):
    """counts with known answers for the expectations: all new waters (breaks, merges) and their draws; the confirmed waters (breaks, points) and the draws' confirmed points;
    tiers A and B; the breaks of the found waters against random sets whose 2.5th and 97.5th percentiles are 9 and 20; the found cavity waters by class, of 10, 50 and 50"""
    s = lambda b, m, n=100: {"points": n, "breaks closed": b, "all merges": m}  # noqa: E731
    picks = [9] * 50 + [20] * 50
    return {"ref": "BBBB", "sizes": {"new": 100, "confirmed": c3[1]}, "targets": {"breaks": 68},
            "sets": {ALL2: {"list": s(b1, m1), "like": [s(b, m) for b, m in like1]}, AB2: {"list": s(b5, m5), "like": [s(b, m) for b, m in like5]}},
            "confirmed_only": {"list": s(c3[0], 1, c3[1]), "like": [s(b, 1, n_) for b, n_ in like3]},
            "choice": {"found": 69, "cavity waters": 110, "breaks closed by the found waters": x4, "random sets": {"n": 100, "breaks closed": picks, "low": 9.0, "high": 20.0}},
            "classes": {"cavity waters": [10, 50, 50], "found": list(found)}}


def c_made_up(X_=None, O=None):
    """cases with a known answer: the words and the expectations, clause by clause; both implementations of the network on a made-up model; the ways and their tie-break;
    the axis; the formats; the rounding rule on half-way values; the counts of draws; points within a distance; the links between points; Table 9's classes"""
    bad = []
    # the three words, ties included
    cases = ((6, [1, 5], 0), (5, [1, 5], 2), (3, [1, 5], 2), (1, [1, 5], 2), (0, [1, 5], 1), (0.8, [0.6, 0.8], 2), (0.6, [0.6, 0.8], 2), (2, [2, 2], 2), (0.81, [0.6, 0.8], 0), (0.59, [0.6, 0.8], 1))
    got = [(side(x, v), w_side(x, v)) for x, v, _ in cases]
    bad += [f"the words on made-up values: {got}"] if got != [(SIDE_W[k], SIDE_W[k]) for _, _, k in cases] else []
    bad += [f"verdict: {verdict(True)!r}, {verdict(False)!r}"] if (verdict(True), verdict(False)) != ("holds", "does not hold") else []
    # the eight forecasts, each holding and not holding, with ties at both ends; the size forecast inside and outside
    A = made_up(30, 40, [(30, 50), (31, 50)], (12, 600), [(5, 250), (11, 400)], 16, 20, [(16, 32), (11, 22)], 20, (5, 30, 34))
    B = made_up(40, 50, [(30, 50), (36, 45)], (11, 400), [(5, 250), (11, 500)], 16, 20, [(11, 22), (15, 16)], 21, (5, 30, 35))
    C_ = made_up(20, 40, [(25, 40), (30, 40)], (3, 600), [(5, 250), (11, 400)], 10, 20, [(11, 22), (15, 16)], 8, (8, 30, 34))
    want = {"A": (["holds"] * 8, True, [2, 0, 0, 2, 2, 0]), "B": (["does not hold"] * 8, False, [0, 2, 2, 0, 0, 2]),
            "C": (["holds", "does not hold", "does not hold", "holds", "does not hold", "does not hold", "does not hold", "does not hold"], False, [1, 1, 1, 1, 1, 2])}
    for name, J_ in (("A", A), ("B", B), ("C", C_)):
        for who, fn in (("the script", expectations), ("the check", judge)):
            E = fn(J_)
            got = ([p["verdict"] for k in FORECAST for p in E[k]["parts"]], E["size"]["inside"], [SIDE_W.index(p["side"]) for k in FORECAST for p in E[k]["parts"] if "side" in p])
            bad += [f"expectations on made-up counts {name}, by {who}: {got}, expected {want[name]}"] if got != want[name] else []
            text = [(E[k]["about"].split(",")[0][:20], p["measure"], p["forecast"]) for k in FORECAST for p in E[k]["parts"]]
            bad += [f"expectations on made-up counts {name}, by {who}: the measures and forecasts are not the committed ones"] if [x[1:] for x in text] != [m for k in FORECAST for m in FORECAST[k][1]] else []
    sizes = [[fn({**A, "sets": {**A["sets"], ALL2: {**A["sets"][ALL2], "list": {"points": 100, "breaks closed": b, "all merges": 40}}}})["size"]["inside"] for b in (25, 26, 36, 37)] for fn in (expectations, judge)]
    bad += [f"the size forecast at its ends: {sizes}"] if sizes != [[False, True, True, False]] * 2 else []
    e4 = [[fn({**A, "choice": {**A["choice"], "breaks closed by the found waters": x}})["E4"]["parts"][0]["verdict"] for x in (8, 9, 20, 21)] for fn in (expectations, judge)]
    bad += [f"E4 at the ends of its range: {e4}"] if e4 != [["does not hold", "holds", "holds", "does not hold"]] * 2 else []
    pc = [w_pctl([9] * 50 + [20] * 50, LOW2), w_pctl([9] * 50 + [20] * 50, HIGH2), w_pctl([1, 2, 3, 4, 5], 50), round(w_pctl([0, 10], 2.5), 6), float(np.percentile([3, 1, 2, 10], 97.5)), w_pctl([3, 1, 2, 10], 97.5)]
    bad += [f"percentiles on made-up values: {pc}"] if pc[:4] != [9.0, 20.0, 3.0, 0.25] or abs(pc[4] - pc[5]) > 1e-12 else []
    # a made-up model: six core groups in chain A (Asp 1, Glu 5, Lys 9, Tyr 20 with a deposited water, Arg 60, Glu 70) and a histidine of another chain
    atoms = [WH.atom_line(1, "OD1", "ASP", "A", 1, 0, 0, 0), WH.atom_line(2, "OE1", "GLU", "A", 5, 6, 0, 0), WH.atom_line(3, "NZ", "LYS", "A", 9, 12, 0, 0), WH.atom_line(4, "OH", "TYR", "A", 20, 30, 0, 0),
             WH.atom_line(5, "NH1", "ARG", "A", 60, 0, 20, 0), WH.atom_line(6, "OE1", "GLU", "A", 70, 6, 20, 0), WH.atom_line(7, "NE2", "HIS", "B", 40, 18, 0, 0),
             WH.atom_line(8, "O", "HOH", "W", 1, 33, 0, 0, rec="HETATM")]
    # the made-up W9: a row of waters from Asp 1 to Tyr 20 (the first one doubled), and one far away. Only the first two lie in a cavity
    x9 = np.array([[3.0, 0, 0], [3.0, 1.0, 0], [9.0, 0, 0], [15.0, 0, 0], [21.0, 0, 0], [24.0, 0, 0], [27.0, 0, 0], [50.0, 0, 0]])
    cav = np.array([True, True, False, False, False, False, False, False])
    sets_ = {"one water between Asp 1 and Glu 5": (x9[:1], [1, 1, 0, 1, 1, 1]), "waters from Glu 5 to Lys 9 and on to the histidine": (x9[2:4], [1, 1, 0, 1, 0, 1]),
             "one water between Arg 60 and Glu 70, which W9 does not join": (np.array([[3.0, 20.0, 0]]), [1, 1, 0, 0, 0, 0]), "all of W9": (x9, [3, 6, 4, 3, 1, 6]), "no point": (np.zeros((0, 3)), [0, 0, 0, 0, 0, 0])}
    keys = ("all merges", "pairs joined", LARGE2, "breaks closed", "breaks closed in reach", "target pairs closed")
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "made_up.pdb")
        open(f, "w").write("\n".join(atoms) + "\nEND\n")
        s, R = WH.C.read_structure(f), WH.raw_atoms(f)
    P = {"s": s, "xyz": s["xyz"].astype(float), "isatom": np.array([ln.startswith("ATOM") for ln in s["lines"]]), "nd": {"A": "ND1"}}
    P["wx"] = P["xyz"][s["water_O"]]
    K = Core(P)
    E9 = K.edges(x9)
    K.target, K.reach = K.parts(E9)[K.first], K.parts(E9, cav)[K.first]
    N = Again(WH.Net2(R, R_LINK2, {"A"}), {"A": "ND1"})
    F9 = N.links(x9)
    l9 = N.groups(F9)
    TP, RP = N.pairs(l9), N.pairs(N.groups(F9, keep=cav.tolist()))
    size = [K.n, len(N.core), len(TP), len(RP), len(N.core) - N.left(TP), len(N.core) - N.left(RP)]
    bad += [f"the made-up model: core groups, target pairs, pairs in reach, breaks, breaks in reach {size}, expected [6, 6, 6, 1, 3, 1]"] if size != [6, 6, 6, 1, 3, 1] else []
    for name, (pts, w) in sets_.items():
        t1, t2 = K.count(K.labels(pts)), N.tally(N.groups(N.links(pts)), TP, RP)
        g1, g2 = [int(t1[k]) for k in keys], [int(t2[k]) for k in keys]
        bad += [f"{name}: the script counts {g1}, expected {w}"] if g1 != w else []
        bad += [f"{name}: the check counts {g2}, expected {w}"] if g2 != w else []
    lg = [[bool(v) for v in K.large(K.labels(x9))], N.large(N.groups(N.links(x9)))]
    bad += [f"residues in large groups on the made-up model: {[sum(v) for v in lg]}, expected 5 residues each"] if [sum(v) for v in lg] != [5, 5] else []
    nd_ = needed2(N, F9, l9, len(x9))
    bad += [f"needed waters on the made-up model: {nd_}"] if nd_ != ([False, False, True, True, True, True, True, False], [True] * 7 + [False]) else []
    # a point that stays out keeps no link (the cavity waters alone): the pairs in reach above; and the ways: two waters between Asp 1 and Glu 5, ranks 7 and 2
    q, rk = x9[:2], [7, 2]
    g_of = lambda res: int(K.net.lab[K.T["label"].index(res)])  # noqa: E731
    w1 = cheapest(ways(K, K.edges(q)), g_of("A:ASP1"), rk)[g_of("A:GLU5")]
    n_of = lambda res: N.of[N.net.rlabel.index(res)]  # noqa: E731
    w2 = fewest(graph_of(N.nG, N.links(q)), N.nG, n_of("A:ASP1"), rk)[n_of("A:GLU5")]
    bad += [f"the way between Asp 1 and Glu 5 with two waters of ranks 7 and 2: the script {w1}, the check {divmod(w2, WAY)}, expected one water, rank 2"] if w1 != (1, 2, (2,)) or w2 != WAY + 2 else []
    # the tie-break on a made-up graph: groups 0, 1, 2; two ways of two points with the same sum of ranks (1 + 4 and 2 + 3), a way through group 2 that costs more
    adj, key = [[3, 5, 7], [4, 6, 8], [7, 8], [0, 4], [1, 3], [0, 6], [1, 5], [0, 2], [1, 2]], [1, 4, 2, 3, 9, 1]
    b1, b2 = cheapest((adj, 3), 0, key), fewest(adj, 3, 0, key)
    bad += [f"the tie-break on a made-up graph: the script {b1.get(1)}, {b1.get(2)}; the check {b2.get(1)}, {b2.get(2)}"] if (b1.get(1), b1.get(2), b2.get(1), b2.get(2)) != ((2, 5, (1, 4)), (1, 9, (9,)), 2 * WAY + 5, WAY + 9) else []
    # the axis: two made-up chains of three residues along x, ND1 at the low end
    res = lambda n, ch, num, x, y: [WH.atom_line(n, "N", "ALA", ch, num, x - 1, y, 1, el="N"), WH.atom_line(n + 1, "CA", "ALA", ch, num, x, y, 0, el="C"), WH.atom_line(n + 2, "C", "ALA", ch, num, x + 1, y, 1, el="C")]  # noqa: E731
    lines = sum((res(1 + 3 * k, ch, k + 1, x, y) for k, (ch, x, y) in enumerate((("H", 0, 0), ("H", 10, 1), ("H", 20, -1), ("L", 30, 0), ("L", 40, 1), ("L", 50, -1)))), [])
    lines.append(WH.atom_line(30, "CA", " CA", "H", 99, 500, 0, 0, rec="HETATM", el="CA"))   # a calcium ion is no C-alpha atom
    with tempfile.TemporaryDirectory() as d:
        open(os.path.join(d, "AXIS.pdb"), "w").write("\n".join(lines) + "\nEND\n")
        A_, R_ = X.load_structure("AXIS", d), WH.raw_atoms(os.path.join(d, "AXIS.pdb"))
    for nd_names, sign in (({"H": "ND1", "L": "ND5"}, 1.0), ({"H": "ND5", "L": "ND1"}, -1.0)):
        a1, a2 = arm_axis(A_, nd_names), axis2(R_, nd_names)
        ok = all(abs(v["u"][0] - sign) < 0.01 and abs(v["length"] - 50.0) < 0.05 and abs((np.array([0.0 if sign > 0 else 50.0, 0, 0]) - v["c"]) @ v["u"] - v["zero"]) < 0.05 for v in (a1, a2))
        bad += [f"the axis on made-up chains: the script {a1['u'].round(3).tolist()}, {a1['length']:.2f}; the check {a2['u'].round(3).tolist()}, {a2['length']:.2f}"] if not ok or abs(a1["zero"] - a2["zero"]) > 1e-6 else []
    # the formats and the small counts the page words with
    t_ = {"points": 50, "breaks closed": 3, "all merges": 4, "breaks closed in reach": 1}
    s_ = {"list": t_, "like": [{"points": 50, "breaks closed": 2, "all merges": 8, "breaks closed in reach": 2}, {"points": 40, "breaks closed": 4, "all merges": 5, "breaks closed in reach": 1}]}
    fm = [mean_rng([1, 2, 6]), mean_rng([0.25, 0.5], "{:.3f}", "{:.3f}"), mean_rng([1000, 3000]), share(1, 4), share(1234, 2000), value(t_, "precision"), value(t_, "per 100 points"), value(t_, "points"),
          against(s_, "precision"), cells(s_, "precision"), cells(s_, "breaks closed"), cells(s_, "per 100 points"), held(s_, "all merges"), beyond(s_),
          share_found({"classes": {"cavity waters": [10, 50, 50], "found": [5, 30, 34]}})]
    want_f = ["3.0 (1-6)", "0.375 (0.250-0.500)", "2,000.0 (1,000-3,000)", "1 of 4 (25.0%)", "1,234 of 2,000 (61.7%)", 0.75, 6.0, 50, (0.75, [0.25, 0.8]), ("3 of 4 (0.750)", "0.525 (0.250-0.800)", SIDE_W[2]),
              ("3", "3.0 (2-4)", SIDE_W[2]), ("6.00", "7.00 (4.00-10.00)", SIDE_W[2]), "4 against 6.5 (5-8): below every draw", (2, [0, 3]), ((5, 10), (64, 100))]
    bad += [f"the script's formats on made-up values: {[x for x, y in zip(fm, want_f) if x != y]}"] if fm != want_f else []
    fw = [q_mr([1, 2, 6]), q_mr([(1, 4), (1, 2)], 3, 3, False), q_mr([1000, 3000]), q_share(1, 4), q_share(1234, 2000), w_prec(t_), w_rate(t_), w_rng([0, 0]), w_rng([0, 1]), round(w_mean([0.1, 0.2, 0.3]), 12),
          q_val(t_, "precision"), q_val(t_, "per 100 points"), q_val(t_, "points"), q_val({**t_, "all merges": 0}, "precision"), q_mr([(1, 2), None], 3, 3, False), q_round(None), q_round((1, 0))]
    bad += [f"the check's formats on made-up values: {fw}"] if fw != ["3.0 (1-6)", "0.375 (0.250-0.500)", "2,000.0 (1,000-3,000)", "1 of 4 (25.0%)", "1,234 of 2,000 (61.7%)", 0.75, 6.0, "0", "0-1", 0.2,
                                                                         (3, 4), (300, 50), (50, 1), None, "not defined", "not defined", "not defined"] else []
    # the one rounding rule: the script's (exact fractions) and the check's (whole numbers). A value exactly half-way goes up (7.25, 12.35, 0.5625, 2365.95); any other goes to the nearest
    fmt = {(0, True): "{:,}", (1, True): "{:,.1f}", (2, False): "{:.2f}", (3, False): "{:.3f}"}
    cases = (((29, 4), 1, True, "7.3"), ((247, 20), 1, True, "12.4"), ((9, 16), 3, False, "0.563"), ((47319, 20), 1, True, "2,366.0"), ((29, 4), 2, False, "7.25"), ((1, 3), 2, False, "0.33"),
             ((2, 3), 1, True, "0.7"), ((724, 100), 1, True, "7.2"), ((-1, 4), 1, True, "-0.2"), ((5, 2), 0, True, "3"), ((1999, 2), 0, True, "1,000"), ((7, 1), 1, True, "7.0"), ((1, 16), 2, False, "0.06"))
    r1 = [rounded(Fraction(p_, q_), fmt[(nd, cm)]) for (p_, q_), nd, cm, _ in cases] + [rounded(7.25), rounded(12.35), rounded(0.5625, "{:.3f}"), rounded(2365.95), rounded(1 / 3, "{:.2f}"), rounded(float("nan")), rounded(41)]
    r2 = [q_round(x, nd, cm) for x, nd, cm, _ in cases] + [q_round(q_dec("7.25")), q_round(q_dec("12.35")), q_round(q_dec("0.5625"), 3, False), q_round(q_dec("2365.95")), q_round((1, 3), 2, False), q_round(None), q_round((41, 1))]
    want_r = [w for _, _, _, w in cases] + ["7.3", "12.4", "0.563", "2,366.0", "0.33", "not defined", "41.0"]
    bad += [f"the rounding rule on made-up values, by the script: {[(x, y) for x, y in zip(r1, want_r) if x != y]}"] if r1 != want_r else []
    bad += [f"the rounding rule on made-up values, by the check: {[(x, y) for x, y in zip(r2, want_r) if x != y]}"] if r2 != want_r else []
    bad += [f"q_dec: {q_dec('-0.8')}, {q_dec('12')}, {q_dec('0.05')}"] if (q_dec("-0.8"), q_dec("12"), q_dec("0.05")) != ((-8, 10), (12, 1), (5, 100)) else []
    v20 = [13] * 7 + [12] * 13   # twenty draws whose mean is 12.35
    m1 = [mean_rng([7, 8, 7, 7]), mean_rng(v20), share(1, 16), share(1, 8), pct_rng([(1, 4), (1, 2)]), pct_rng([(1, 3), (2, 3)]), pct_rng([(1, 16), (1, 16)]), mean_rng([0.25, 0.5, float("nan")], "{:.3f}", "{:.3f}")]
    m2 = [q_mr([7, 8, 7, 7]), q_mr(v20), q_share(1, 16), q_share(1, 8), q_pct([(1, 4), (1, 2)]), q_pct([(1, 3), (2, 3)]), q_pct([(1, 16), (1, 16)]), q_mr([(1, 4), (1, 2), None], 3, 3, False)]
    want_m = ["7.3 (7-8)", "12.4 (12-13)", "1 of 16 (6.3%)", "1 of 8 (12.5%)", "37.5% (25.0-50.0%)", "50.0% (33.3-66.7%)", "6.3% (6.3-6.3%)", "not defined"]
    bad += [f"means and shares on made-up values, by the script: {[(x, y) for x, y in zip(m1, want_m) if x != y]}"] if m1 != want_m else []
    bad += [f"means and shares on made-up values, by the check: {[(x, y) for x, y in zip(m2, want_m) if x != y]}"] if m2 != want_m else []
    # where a value lies among its draws, as a count: ties counted apart
    a1 = [among(5, [1, 5, 5, 9]), among(5, [1, 5, 5, 9], True), among(10, [1, 2]), among(0, [1, 2], True), among(0.5, [0.25, 0.5, 0.75]), split(5, [1, 5, 5, 9]), split(0.75, [0.25, 0.8])]
    a2 = [q_among(5, [1, 5, 5, 9]), q_among(5, [1, 5, 5, 9], True), q_among(10, [1, 2]), q_among(0, [1, 2], True), q_among((1, 2), [(1, 4), (2, 4), (3, 4)]), q_split(5, [1, 5, 5, 9]), q_split((3, 4), [(1, 4), (4, 5)])]
    want_a = ["above 1 of 4, equal to 2", "above 1 of the 4 draws and equal to 2", "above 2 of 2", "above 0 of the 2 draws", "above 1 of 3, equal to 1", (1, 2, 1), (1, 0, 1)]
    bad += [f"among the draws on made-up values, by the script: {[(x, y) for x, y in zip(a1, want_a) if x != y]}"] if a1 != want_a else []
    bad += [f"among the draws on made-up values, by the check: {[(x, y) for x, y in zip(a2, want_a) if x != y]}"] if a2 != want_a else []
    sd = [q_side(x, v) for x, v in ((6, [1, 5]), (5, [1, 5]), (0, [1, 5]), ((4, 5), [(3, 5), (4, 5)]), ((81, 100), [(3, 5), (4, 5)]), ((1, 2), [(3, 5), (4, 5)]))]
    bad += [f"the check's three words on made-up ratios: {sd}"] if sd != [SIDE_W[0], SIDE_W[2], SIDE_W[1], SIDE_W[2], SIDE_W[0], SIDE_W[1]] else []
    # points within a distance: at the distance itself, just inside, far; the check's two searches on scattered points
    px_, py_ = np.array([[0.0, 0, 0], [1.0, 0, 0], [0, 2.4, 0], [0, 0, 2.39], [10.0, 0, 0]]), np.array([[0.0, 0, 0], [40.0, 0, 0]])
    w1 = [with_one(px_, py_, 1.0).tolist(), with_one(px_, py_, 1.0, True).tolist(), with_one(px_, py_, 2.4, True).tolist(), with_one(px_, np.zeros((0, 3)), 5.0).tolist()]
    bad += [f"points within a distance of made-up points: {w1}"] if w1 != [[True, True, False, False, False], [True, False, False, False, False], [True, True, False, True, False], [False] * 5] else []
    rs_ = np.random.default_rng(1)
    qa, qb = rs_.uniform(0, 25, (300, 3)), rs_.uniform(0, 25, (200, 3))
    bad += ["the check's two searches for pairs within 3.5 A differ on scattered points"] if sorted(zip(*(v.tolist() for v in beside(qa, qb, 3.5)[:2]))) != sorted((int(i), int(j)) for i, j in WH.near2(qa, qb, 3.5)) else []
    # how the points of a set lie to each other, on the made-up model with its W9: three links between two waters; five waters linked to a core group
    sp = [linked(K, x9), N.spread(N.links(x9)), N.spread(N.links(x9, slow=True)), linked(K, x9[:0]), N.spread(N.links(x9[:0]))]
    bad += [f"links between points and points linked to a core group on the made-up model: {sp}"] if sp != [{"links between points": 3, "points linked to a core group": 5}] * 3 + [{"links between points": 0, "points linked to a core group": 0}] * 2 else []
    cs = [sorted(N.core_sizes(l9)), sorted(N.core_sizes(N.groups(N.links(x9[:0]))))]
    bad += [f"the sizes of the core residues' groups on the made-up model: {cs}"] if cs != [[1, 1, 5, 5, 5, 5], [1] * 6] else []
    # Table 9's classes and the waters on the ways, from made-up rows of pairs.csv
    mk = lambda in9, few_, shut_, like_, way: {"in_9SMI": str(in9), "fewest_9SMI_waters": str(few_), "closed_by_list": str(shut_), "like_draws_that_close_it": str(like_), "list_waters_on_a_way": way}  # noqa: E731
    rows_ = [mk(1, 1, 1, 20, "3:A:1 9:B:0"), mk(1, 2, 0, 5, ""), mk(1, 4, 1, 0, "9:B:0"), mk(1, 7, 0, 3, ""), mk(1, 3, 1, 4, ""), mk(0, 0, 1, 2, "9:B:0 12:C:1 15:D:0")]
    bf_ = by_fewest(rows_)
    want_b = {"1": {"pairs": 1, "closed by all new waters": 1, "closed, summed over the like draws": 20}, "2": {"pairs": 1, "closed by all new waters": 0, "closed, summed over the like draws": 5},
              "3 or 4": {"pairs": 2, "closed by all new waters": 2, "closed, summed over the like draws": 4}, "5 or more": {"pairs": 1, "closed by all new waters": 0, "closed, summed over the like draws": 3}}
    bad += [f"Table 9's classes on made-up rows: {bf_}"] if bf_ != want_b else []
    ow_ = on_ways2(rows_)
    bad += [f"the waters on the ways of made-up rows: {ow_}"] if ow_ != {"target pairs": {"waters": 2, "confirmed": 1}, "other pairs only": {"waters": 2, "confirmed": 1}} else []
    # the reading of git's status: every results folder of the project but this page's own; a folder whose name only starts like this page's; both names of a renamed file
    oc = others_changed(" M water_ab/results_cionly/missed/missed.md\n?? water_ab/results_cionly/bridges/bridges.md\n M water_ab/scripts/bridges.py\nR  a -> water_ab/results_cionly/where/x.csv\n"
                        " M water_ab/results_wires/wires.md\n?? water_ab/results_cionly/bridges_old/bridges.md\n M other/results_x/y.md\n"
                        "R  water_ab/results_cionly/bridges/old.csv -> water_ab/results_cionly/bridges/new.csv\nR  water_ab/results/t.csv -> water_ab/results_cionly/bridges/t.csv\n"
                        'R  water_ab/results_cionly/bridges/u.csv -> "water_ab/results cionly/u.csv"\n')
    want_oc = ["water_ab/results_cionly/missed/missed.md", "water_ab/results_cionly/where/x.csv", "water_ab/results_wires/wires.md", "water_ab/results_cionly/bridges_old/bridges.md",
               "water_ab/results/t.csv", "water_ab/results cionly/u.csv"]
    bad += [f"others_changed: {oc}"] if oc != want_oc else []
    oc2 = others_changed(" M results_wires/wires.md\n M results_cionly/bridges/bridges.md\n M scripts/bridges.py\n", "", "results_cionly/bridges/")
    bad += [f"others_changed, asked from the project folder itself: {oc2}"] if oc2 != ["results_wires/wires.md"] else []
    # made after the second review. A side of E4 with no cavity water has no share: the forecast does not hold, and nothing divides by nothing
    for who, fn in (("the script", expectations), ("the check", judge)):
        for name, cls_, fnd in (("no needed cavity water", [0, 50, 50], (0, 30, 34)), ("no other cavity water", [10, 0, 0], (5, 0, 0))):
            try:
                part_ = fn({**A, "classes": {"cavity waters": cls_, "found": list(fnd)}})["E4"]["parts"][1]
                got = (part_["points"], part_["verdict"])
            except Exception as e:  # a division by nothing is the defect this case is for: it must be said, not stop the line
                got = f"{type(e).__name__}: {e}"
            bad += [f"E4's shares with {name}, by {who}: {got}, expected no share and a forecast that does not hold"] if got != (None, "does not hold") else []
    sh = [share(0, 0), q_share(0, 0), pct(1, 3), pct(0, 0), of_all(2, 3), of_all(1, 2), of_all(1, 4), of_all(69, 100), of_all(7, 10)]
    bad += [f"shares of nothing and shares in words on made-up values: {sh}"] if sh != ["0 of 0 (not defined%)"] * 2 + ["33.3%", "not defined", "two thirds", "half", "25.0%", "two thirds", "70.0%"] else []
    # the fit typed again in the check (Horn's method): a quarter turn about z and a shift are found again from four points, and from points in another order
    turn, shift_ = np.array([[0.0, -1, 0], [1, 0, 0], [0, 0, 1]]), np.array([5.0, -2, 3])
    P4 = np.array([[1.0, 0, 0], [0, 2, 0], [0, 0, 3], [1, 1, 1], [4, -1, 2]])
    rot_, sh_ = fit_again(P4, P4 @ turn.T + shift_)
    rot2, sh2 = WH.kabsch2(P4[::-1], (P4 @ turn.T + shift_)[::-1])
    bad += [f"the check's rigid fit on a made-up quarter turn: {rot_.round(6).tolist()}, {sh_.round(6).tolist()}"] if np.abs(rot_ - turn).max() > 1e-9 or np.abs(sh_ - shift_).max() > 1e-9 or np.abs(rot2 - turn).max() > 1e-9 else []
    # the second carry on a made-up pair of models: eight C-alpha atoms, the second model the first turned and shifted, with one residue 6 A out of place (dropped from the fit),
    # one water at the carried place of the first point, one 2 A from the carried second point. Expected states: confirmed, beside a water, no water, no fit (far from the
    # protein), no room (on an atom of the second model); by the script's second carry and by the check's
    ca8 = np.array([[0.0, 0, 0], [3.8, 0, 0], [3.8, 3.8, 0], [0, 3.8, 0], [0, 0, 3.8], [3.8, 0, 3.8], [3.8, 3.8, 3.8], [0, 3.8, 3.8]])
    there8 = ca8 @ turn.T + shift_
    there8[7] += np.array([6.0, 0, 0])
    q5 = np.array([[1.9, 1.9, 1.9], [1.9, 1.9, -3.0], [1.9, -4.0, 1.9], [60.0, 0, 0], [0.5, 0, 0]])
    wat2 = np.array([q5[0] @ turn.T + shift_, q5[1] @ turn.T + shift_ + np.array([0, 0, -2.0])])
    m1 = [WH.atom_line(k + 1, "CA", "ALA", "A", k + 1, *x, el="C") for k, x in enumerate(ca8)]
    m2 = [WH.atom_line(k + 1, "CA", "ALA", "A", k + 1, *x, el="C") for k, x in enumerate(there8)] + [WH.atom_line(20 + k, "O", "HOH", "W", k + 1, *x, rec="HETATM") for k, x in enumerate(wat2)]
    with tempfile.TemporaryDirectory() as d:
        for nm, lines_ in (("AAAA", m1), ("BBBB", m2)):
            open(os.path.join(d, f"{nm}.pdb"), "w").write("\n".join(lines_) + "\nEND\n")
        s1 = carry_two(SimpleNamespace(ci_dir=d, ref_dir=d, target="AAAA", ref_name="BBBB"))(q5).tolist()
        s2 = carry_again(WH.raw_atoms(os.path.join(d, "AAAA.pdb")), WH.raw_atoms(os.path.join(d, "BBBB.pdb")), q5).tolist()
    bad += [f"the second carry on a made-up pair of models: the script's states {s1}, the check's {s2}, expected [0, 1, 2, 3, 3]"] if s1 != [0, 1, 2, 3, 3] or s2 != [0, 1, 2, 3, 3] else []
    wy = way_of("12:A:1 7:D:0"), way_of("12:A"), way_of("")
    bad += [f"way_of: {wy}"] if wy != ([(12, "A", 1), (7, "D", 0)], None, []) else []
    return bad


LINES = (("inputs and sets: the list is the published list (positions and scores); 2,366 new, 704 confirmed, 1,142 cavity waters, 684 found, as in the map page's files and in the brief; the settings; "
          "the eligible points counted by the check's own distances; the group counts are the map page's (where.json) and the second implementation's; the titles as gemmi reads them", c_inputs),
         ("the network and the targets again (second parser, plain distances, explicit links, the check's union-find; W9 by the check's rule from the carried positions; the carried positions "
          f"held loosely against the check's own rigid fit: it must carry at least {100 * BACK_FIT:g}% of the W9 waters, and at least {100 * BACK_SHARE:g}% of those to within {BACK_R} A of the script's position): "
          "234 / 2,720 / 1,142 / 182 / 96 / 28 / 68 / 33, the three networks of Table 1, the table by subunit; the check's quick search for links against its search over all atoms", c_target),
         ("Table 2, the list's three sets: every measure by the second implementation (pairs of core groups as explicit sets)", c_sets),
         ("the like draws: drawn again from the seed (made from the two structures' names) and the streams typed in the script and typed again in the check (the brief fixes the number of "
          f"draws, {N_DRAWS2}, and no seed or stream), they are the points compute draws; every point a free new cavity point, 2.4 A apart, region and surroundings matched "
          "stratum by stratum; every draw's row of Table 2 and the control's level by the second implementation", c_draws),
         ("Table 3: the confirmed points of each like draw of all new waters (their state after the map page's carry), their number and their breaks; the states that the carry gave the "
          f"first {CARRY_DRAWS} draws, together, against the check's own carry within the map page's limits (the same state for {100 * WH.AGREE_SAME:g}% of the points both carries can compare, "
          f"{100 * WH.AGREE_ON:g}% of one carry's confirmed points confirmed by the other, {100 * WH.AGREE_COMP:g}% comparable): a loose test of the carry, not a recount of it", c_confirmed),
         ("Table 4: the found flags by plain distances, the 1,000 random sets drawn again and recounted, the needed / joining / other classes by leave-one-out with the second implementation", c_choice),
         ("Table 5, first table: the residues in large groups of every network, set and draw; the bins along the arm with the axis found again", c_large),
         ("the rows of clusters.csv: every cell of every row counted again (numbering, residues, extent, W9 waters, breaks closed by each set and by every draw)", c_clusters),
         ("the rows of pairs.csv: every row counted again; each named way joins its two groups when added alone and no way has fewer list waters or a smaller sum of ranks (the check's own search); "
          "the fewest 9SMI waters; the counts of the ways from the rows", c_pairs),
         ("the expectations: the stored verdicts and the page's rows against the check's own reading of the committed text (about, measure, forecast typed from the brief)", c_expect),
         ("made-up cases with known answers: the three words with ties at both ends, each of the eight forecasts holding and not holding, the size forecast, both implementations of the "
          "network on a made-up model, the ways and their tie-break, the axis, the formats; the rounding rule of the script and of the check on half-way values (7.25, 12.35, 0.5625, 2365.95) and on others; "
          "the counts of draws with ties; points at, inside and outside a distance; the links between points; Table 9's classes on made-up rows; the reading of git's status; "
          "a side of E4 without a cavity water; the check's rigid fit and both second carries on a made-up pair of models", c_made_up),
         ("the page's words: every line of bridges.md down to its last section built again from bridges.json and the two CSV files by a second builder with its own arithmetic and its own rounding; "
          "the last section: the parts of its sentences that carry counts (the numbers of lines and of broken copies of each kind, how much of the analysis the copies of changed code run "
          "again, the numbers of the lines it names) built again from the check's tables, its lists entry by entry, and at its end what was reviewed independently and what was not", c_words),
         ("the viewer files: the atoms are the sets the legend names, at the positions counted again; each legend line against its colour command, the .pdb remark and what PyMOL shows; "
          "the selection of the core, the example", c_viewer),
         ("the six files made again from what the stored files hold. A real test for bridges.md, the viewer script and the remarks of the .pdb file: they must be what the stored bridges.json, "
          "the rows of the two CSV files and the stored atoms give (nothing typed over). For bridges.json, the two CSV files and the atom lines of the .pdb file it is only the same file read "
          "and written again: it tests the form of the file, not its counts", c_page),
         ("the stored files are what run writes now from the inputs (not stale, not edited)", c_fresh),
         ("no results folder of this project but this page's own changed since the last commit: git's status of the whole project folder, every path under a folder whose name starts "
          "with `results`, but for the paths under `results_cionly/bridges/`", c_others),
         ("Table 7, made after the expectations: at 3.2, 3.5 and 3.8 A the network, its core groups and the target of W9 are built again at that distance by the second implementation "
          "(where.Net2 on the second parser's atoms, explicit links and pairs, the check's union-find); the sets, their like draws, the confirmed points and E4's 1,000 random sets counted at each; "
          "the column of 3.5 A is the counts made for the expectations; the settings of the additions", c_distances),
         ("the 100 further draws (stream 37): drawn again from their seeds they are the points compute draws; every point a free new cavity point, 2.4 A apart, region and surroundings matched; "
          "their rows at the three distances by the second implementation; the places a draw could not fill", c_further),
         ("Table 8, where the like points stand and how the points of a set lie to each other: the points within 1.0 A of a new water of the list, less than 2.4 A from one, within 1.0 A of a W9 water, "
          "and the draws' confirmed points within 1.0 A of a confirmed new water, by plain distances; the links between two points of a set and the points linked to a core group, "
          "for every set and every draw, by the check's own links", c_overlap),
         ("Table 8, the two stricter controls (streams 41 and 43): drawn again with a mask of the check's own (plain distances) they are the points compute draws; no point within 1.0 A of a new water "
          "of the list, in the second control none within 1.0 A of a W9 water either; the like-point properties of line 4; the eligible points, the rows and the places not filled", c_controls),
         ("the W9 waters outside the cavity grid and near an atom (1,578 / 46 / 44; 60 / 1; 266 / 85 / 16) by plain distances to the second parser's atoms; the 26 waters of the list that find "
          "a cavity water and are not new; the target under two other rules for W9 (2,812 and 3,628 waters: pairs, breaks, the same pairs) by the second implementation", c_reach),
         ("Table 5, second table, and the clusters closed whole: core residues in groups of 3, 4, 5, 6, 8 and 10 or more titratable residues for both networks, every set and every draw; "
          "the clusters of which a set closes every break, and no break, for the list and every draw; and two comparisons of stored counts with stored counts (no recount): "
          "the counts at size 5 against those of the first table, the list's clusters closed whole and not at all against the rows of clusters.csv", c_sizes),
         ("Table 9 and the waters on the ways, from the rows of pairs.csv: the target pairs by the fewest 9SMI waters (pairs, closed by all new waters, closed summed over the like draws; "
          "from the check's own rows as well); the list's waters on the way of a target pair and those only on other ways, with the confirmed ones", c_ways),
         (f"no count of the first run was changed: bridges.json without the keys `after` and `after2`, the two CSV files and the two viewer files are the files of commit {FIRST2}, read from git", c_first),
         (f"no count under the key `after` was changed after the second review: the key is that of commit {SECOND2}, read from git; bridges.json holds the keys of that commit, in their order, "
          "and after them the key `after2` alone", c_second),
         (f"Table 8, the levels and the distances at a limit (made after the second review): among all eligible points those within {ON2:g} A of a new water of the list, less than {BESIDE2} A "
          f"from one, within {ON2:g} A of a W9 water; the points of each like draw at exactly {ON2:g} A from the nearest new water and those closer; the links of exactly {R_LINK2} A between two "
          "points of a set, for every set and every draw; all by the check's plain distances; the keys and the settings of `after2`", c_levels),
         ("Table 9, the like draws one by one (made after the second review): the target pairs of each class that each draw closes, from the check's own rows of the pairs and the explicit "
          "pairs of core groups that each of the check's own draws joins", c_draws9),
         (f"Table 10, the second carry (made after the second review): a rigid fit typed again in the check (Horn's method on the C-alpha pairs within {LOCAL2['C-alpha atoms within']:g} A, "
          "neighbours, room and waters by the check's plain distances to the second parser's atoms); the new waters it confirms, with and without the first carry; the points of the check's own "
          "draws it confirms; what they close at " + ", ".join(f"{r:g}" for r in DIST2[:-1]) + f" and {DIST2[-1]:g} A by the second implementation", c_carry2))
# how the page's last section must end: what had an independent review, and what had none
REVIEW2 = (f"Independent review. The numbers of the first run (commit {FIRST2}) were counted again by one independent review with its own code; it found no wrong number. "
           f"A second independent review counted again every count under the key `after` of `bridges.json` as it stands at commit {SECOND2} (Tables 7 to 9 as they stood there, the second table "
           "of Table 5, the rows and sentences marked *made after the expectations*) and found none wrong. "
           "What the round after it added (every count under the key `after2`, Table 10, the columns, rows and sentences marked *made after the second review*, the reworded sentences) "
           "and the self-check as it stands now have not been reviewed independently.")
REVIEW_PAGE = "The additions of this second round and its changes to the self-check have not been reviewed independently."   # the last line of the section "Changed after the second review"


def levels_of():
    """the copies of changed code by how much of the analysis each runs again, counted from the table CODE as run_copy reads it: those that run the whole analysis, those that
    take the unbroken run's counts and make only the expectations and the files again, those that make no file. And what is wrong with a copy's level: a copy that makes no file
    must be named for the made-up cases; a copy that takes the unbroken run's counts must change code below the counting (from the heading "reading the counts" of the analysis
    code on: of that code the counting calls expectations alone, which such a copy makes again)"""
    src = open(os.path.abspath(__file__)).read()
    k = re.search(r"^# -+ self-check$", src, re.M).start()
    head = re.search(r"^# -+ reading the counts$", src[:k], re.M)
    n, bad = {"compute": 0, "words": 0, "": 0}, [] if head else ["the analysis code has no heading 'reading the counts'"]
    for what, old, _, line, level in CODE:
        if level not in n:
            bad.append(f"the copy {what[:60]!r} has the level {level!r}, which run_copy does not know")
            continue
        n[level] += 1
        if not level and line != "c_made_up":
            bad.append(f"the copy {what[:60]!r} makes no file and is named for a line that reads files")
        if level == "words" and head and not 0 <= head.start() < src[:k].find(old):
            bad.append(f"the copy {what[:60]!r} takes the unbroken run's counts, and its change is in the code that counts")
    return n, bad


def c_last(page):
    """what is wrong with the page's last section. The parts of its sentences that carry counts are built again here from the check's tables (LINES, EDITS, RULES, CODE): the
    numbers of lines and of copies, the lines it names by number, how much of the analysis the copies of changed code run again (levels_of). Its four lists must stand there
    entry by entry, the list of the lines label by label, and it must end with what was reviewed independently and what was not"""
    i = page.find(LAST)
    part = page[i:] if i >= 0 else ""
    at = {fn.__name__: k + 1 for k, (_, fn) in enumerate(LINES)}
    lv, bad = levels_of()
    counts = [f"prints {len(LINES)} numbered lines", f"makes {len(EDITS) + len(RULES) + len(CODE)} broken copies", f"{len(EDITS)} edits of the stored files", f"{len(RULES)} rules broken",
              f"{len(CODE)} one-line changes", f"Lines {at['c_distances']} to {at['c_ways']} make every count under the key `after` of", f"Line {at['c_first']} reads the files of the first run from git",
              f"line {at['c_second']} the key `after` as the second review counted it", f"Lines {at['c_levels']} to {at['c_carry2']} make every count under the key `after2` again",
              f"such a copy is named for line {at['c_fresh']}", f"before the {len(LINES)} numbered lines of `check --tamper` run", f"The {len(RULES)} copies of a broken rule run the whole analysis",
              f"Of the {len(CODE)} copies of changed code, {lv['compute']} run the whole analysis", f"{lv['words']} take the counts of the unbroken run", f"{lv['']} make no file",
              f"only line {at['c_made_up']} is run with the changed script", f"The {len(EDITS)} edits change the files", f"line {at['c_words']} tests that each such change lies there",
              f"the copy of line {at['c_confirmed']}'s carry clause", f"line {at['c_fresh']} cannot fail", f"the copies of changed code named for line {at['c_fresh']} are those whose changed script stops"]
    need = [REVIEW2] + counts + ["Shortcuts of `check --tamper` (the plain check has none):", "Not covered by any line:", "Clauses that no broken copy aims at:", "Carried over from the pages this one stands on:"] + [
        f"- {x}" for x in SHORTCUTS + NOT_COVERED + NO_AIM + CARRIED] + [f"{n + 1}. {label[0].upper()}{label[1:]}." for n, (label, _) in enumerate(LINES)]
    bad += [f"the last section of the page does not say: {x[:120]}" for x in need if x not in part]
    return bad + (["the last section of the page does not end with what was reviewed independently and what was not"] if not part.rstrip().endswith(REVIEW2) else [])


def independent(a, D, S):
    """what the check reads and counts without this script's analysis: where.py's independent part (both files by the second parser, where.Net2, search trees, the check's own
    fits, the published list) and the page's counts again"""
    Xw = WH.independent(a, D)
    Q = recount(a, D, S, Xw)
    Q["pub_bad"] = [f"the list is not the published list: {x}" for x in MZ.rows_differ(D) + MZ.evidence_differs(D)]
    Q["titles2"] = [WH.title2(p) for p in Xw["paths"]]
    Q["draw_bad"] = draw_props(Xw, Q, D)
    recount_after(a, D, S, Xw, Q)
    recount_after2(a, D, S, Xw, Q)
    return {**Xw, "Q": Q}


INDEP = ("R", "Rref", "head", "net2", "px", "pc", "pc_ref", "trees", "fits2", "local", "local_back", "pub", "paths", "wch", "internal2", "Q")


def inputs(a, D=None, S=None, base=None, gates=True):
    """everything read and computed again from the inputs, once. base: the independent part of an earlier call. gates: as in compute"""
    D = WH.load(a) if D is None else D
    S = WH.sets(a, D) if S is None else S
    X_ = {"a": a, "D": D, "S": S, "folder": a.out, "kept": {}, "fresh": None}
    try:
        J, tables = compute(a, D, S, gates=gates, kept=X_["kept"])
        X_.update({"fresh": files(J, tables), "JT": (J, tables)})
    except Exception as e:  # the line that needs the fresh files then cannot run
        X_["fresh_error"] = f"{type(e).__name__}: {e}"
    return {**(independent(a, D, S) if base is None else base), **X_}


def run_line(fn, X_, O):
    """(state, detail): ok, FAIL with what is wrong, or NOT RUN with the error"""
    try:
        bad = fn(X_, O)
    except Exception as e:  # a line that cannot run has not passed
        return "NOT RUN", f"{type(e).__name__}: {e}"
    return ("ok", "") if not bad else ("FAIL", "; ".join(str(b) for b in bad[:4]) + (f"; and {len(bad) - 4} more" if len(bad) > 4 else ""))


def changed_script(old, new):
    """this script with one piece of its analysis code changed, as a module of its own (where.py's method). The check's code below the analysis is the same text,
    but every function of the analysis it calls is the changed one: the changed script checks its own output"""
    import types
    src = open(os.path.abspath(__file__)).read()
    k = re.search(r"^# -+ self-check$", src, re.M).start()
    if src[:k].count(old) != 1:
        raise ValueError(f"the text to change is found {src[:k].count(old)} times in the analysis code")
    mod = types.ModuleType("bridges_changed")
    mod.__file__ = os.path.abspath(__file__)
    exec(compile(src[:k].replace(old, new) + src[k:], mod.__file__, "exec"), mod.__dict__)
    return mod.__dict__


def kept_results(fn, key):
    """fn with its results kept by key: for the broken copies, which draw the same sets and carry the same points many times. fn.plain is fn itself"""
    kept = {}

    def again(*args):
        k = key(*args)
        if k not in kept:
            kept[k] = fn(*args)
        return kept[k]
    again.plain = fn
    return again


def digest(*arrays):
    return hashlib.sha1(b"".join(np.ascontiguousarray(x).tobytes() for x in arrays)).hexdigest()


def kept_links(fn):
    """wires.Net.links with its results kept by everything it reads: the points of its two trees, the atoms, their residues, the waters, the link distance and the points asked about.
    For the broken copies, which link the same points to the same network many times. fn.plain is fn itself"""
    kept = {}

    def again(self, q, skip=None):
        if skip is not None:
            return fn(self, q, skip)
        q2 = np.atleast_2d(np.asarray(q, float))
        parts = (self.tt.data, self.wt.data, self.T["xyz"], self.T["res"], self.wx, q2)
        k = (float(self.r), int(self.nR), tuple(np.shape(x) for x in parts), tuple(digest(x) for x in parts))
        if k not in kept:
            kept[k] = fn(self, q)
        return kept[k]
    again.plain = fn
    return again


# ---- broken copies. Each names the line that must fail
# (c) one-line changes of the script's own analysis code: (what is changed, the text, its replacement, the line that must fail, what the changed script makes again:
# "compute" every count from the inputs, "words" the expectations and the six files from the counts, "" nothing: a function without inputs, the made-up cases judge it)
CODE = (
    ("adding points: two points of a set linked only within 2.5 A (the script's own comparison with wires.py stops the run: it writes nothing)", "cKDTree(pts).query_pairs(self.net.r)",
     "cKDTree(pts).query_pairs(self.net.r - 1.0)", "c_fresh", "compute"),
    ("adding points: each point linked to one node only (the script's own comparison with wires.py stops the run: it writes nothing)", "for n, _, _ in L:", "for n, _, _ in L[:1]:", "c_fresh", "compute"),
    ("adding points: the points left out of a set keep their links", "e = alive[I] & alive[J]", "e = alive[I] | alive[J]", "c_target", "compute"),
    ("adding points: the wrong points left out of a set (the mask reversed)", "alive[n - len(keep):] = keep", "alive[n - len(keep):] = keep[::-1]", "c_target", "compute"),
    ("pairs: every pair a set joins counted as a target pair closed", '"target pairs closed": pairs(c, self.target)', '"target pairs closed": pairs(c)', "c_sets", "compute"),
    ("breaks closed: merged along every pair the set joins, target pair or not", '"breaks closed": self.n - left(c, self.target)', '"breaks closed": self.n - left(c)', "c_sets", "compute"),
    ("breaks in reach: counted against the whole target", '"breaks closed in reach": self.n - left(c, self.reach)', '"breaks closed in reach": self.n - left(c, self.target)', "c_sets", "compute"),
    ("large groups: more than five titratable residues, in the counts", "(size[lab[:self.nR]] >= BIG)[self.arm].sum()", "(size[lab[:self.nR]] > BIG)[self.arm].sum()", "c_large", "compute"),
    ("large groups: more than five titratable residues, in the bins", "return np.bincount(lab[:self.nR])[lab[:self.nR]] >= BIG", "return np.bincount(lab[:self.nR])[lab[:self.nR]] > BIG", "c_large", "compute"),
    ("like draws: every draw from the seed of the first", 'np.random.default_rng([S["seed"], j, tag])', 'np.random.default_rng([S["seed"], 0, tag])', "c_draws", "compute"),
    ("like draws: the region of one water with the surroundings of another", "W.surroundings(K.P, pts), keys)", "W.surroundings(K.P, pts[::-1]), keys)", "c_draws", "compute"),
    ("the axis: pointing from ND5 to ND1", 'if (cen["ND5"] - cen["ND1"]) @ u < 0:', 'if (cen["ND5"] - cen["ND1"]) @ u > 0:', "c_clusters", "compute"),
    ("the axis: zero at the mean of the C-alpha atoms", '"zero": float(pr.min()), "length"', '"zero": 0.0, "length"', "c_large", "compute"),
    ("ways: two neighbouring points taken as one", "nG + v - K.n0 for v in (x, y))", "nG + (v - K.n0) // 2 for v in (x, y))", "c_pairs", "compute"),
    ("ways: a water named by the rank before its own", "rank = (k_new + 1).tolist()", "rank = k_new.tolist()", "c_pairs", "compute"),
    ("ways, the tie-break: among the ways with the fewest waters, the largest sum of ranks", "nd = (d[0] + 1, d[1] + key[u - nG], ", "nd = (d[0] + 1, d[1] - key[u - nG], ", "c_pairs", "compute"),
    ("ways: a group on the way counted like a water once three waters lie on the way", "if u >= nG else d", "if u >= nG else (d[0] + (d[0] > 2), d[1], d[2])", "c_pairs", "compute"),
    ("ways: a group on the way counted like a water (no pair is left that one 9SMI water joins: the script stops at Table 9 and writes nothing)", "if u >= nG else d", "if u >= nG else (d[0] + 1, d[1], d[2])",
     "c_fresh", "compute"),
    ("needed classes: joining and other exchanged", "klass = np.where(needed, 0, np.where(in_join, 1, 2))", "klass = np.where(needed, 0, np.where(in_join, 2, 1))", "c_choice", "compute"),
    ("needed classes: a water left out with only the cavity waters in place", "keep = np.ones(len(w9), bool)\n        keep[k] = False", "keep = cav.copy()\n        keep[k] = False", "c_choice", "compute"),
    ("random sets: waters drawn with replacement", "keep[rng.choice(idx_cav, n_found, replace=False)] = True", "keep[rng.choice(idx_cav, n_found, replace=True)] = True", "c_choice", "compute"),
    ("random sets: the lowest set in place of the 2.5th percentile", '"low": float(np.percentile(picks, LOW))', '"low": float(np.min(picks))', "c_choice", "compute"),
    ("the found waters' breaks: every cavity water added", '"breaks closed by the found waters": K.count(K.parts(E9, found))["breaks closed"]',
     '"breaks closed by the found waters": K.count(K.parts(E9, cav))["breaks closed"]', "c_choice", "compute"),
    ("tiers A and B: tier C counted in", 'np.isin(np.asarray(S["tier"]), ["A", "B"])', 'np.isin(np.asarray(S["tier"]), ["A", "B", "C"])', "c_sets", "compute"),
    ("confirmed new waters: the waters beside a 9SMI water counted in", 'new, conf = S["new"], S["new"] & (S["state"] == 0)', 'new, conf = S["new"], S["new"] & (S["state"] <= 1)', "c_sets", "compute"),
    ("confirmed points of a like draw: the points beside a 9SMI water counted in", 'q = q[st == 0]', 'q = q[st <= 1]', "c_confirmed", "compute"),
    ("Table 1: the groups left by W9 counted from the pairs", '"core groups": K.n - t9["all merges"]', '"core groups": K.n - t9["pairs joined"]', "c_target", "compute"),
    ("bins: a residue put in the nearest bin, not the one it lies in", "bin_of = np.floor(pos / BIN).astype(int) - b_lo", "bin_of = np.round(pos / BIN).astype(int) - b_lo", "c_large", "compute"),
    ("clusters: numbered by their upper end", "cl_lab = sorted(cl_lab, key=lambda c: (span[c][0], ", "cl_lab = sorted(cl_lab, key=lambda c: (span[c][1], ", "c_clusters", "compute"),
    ("clusters.csv: the breaks the cavity waters close alone filled with those the list closes", 'closed_in(c_cav, m), closed_in(c_list, m), f"{np.mean(lk):.2f}"',
     'closed_in(c_list, m), closed_in(c_list, m), f"{np.mean(lk):.2f}"', "c_clusters", "compute"),
    ("clusters.csv: in reach and closed by the list exchanged (the script's own comparison of clusters.csv with the clusters it counted stops the run)", 'closed_in(c_cav, m), closed_in(c_list, m), f"{np.mean(lk):.2f}"',
     'closed_in(c_list, m), closed_in(c_cav, m), f"{np.mean(lk):.2f}"', "c_fresh", "compute"),
    ("by subunit: a group counted as in a cluster only from three groups up", "int(sum(size9[K.target[g]] >= 2 for g in gs))", "int(sum(size9[K.target[g]] >= 3 for g in gs))", "c_target", "compute"),
    ("pairs.csv: closed by the confirmed waters taken from all new waters", "int(inL), int(cC[g] == cC[h])", "int(inL), int(cL[g] == cL[h])", "c_pairs", "compute"),
    ("pairs.csv: the like draws that close a pair counted over the first ten", "for c_ in cK))", "for c_ in cK[:10]))", "c_pairs", "compute"),
    ("the counts of the ways: in 9SMI or closed by the list, in place of and", 'int(sum(r["in_9SMI"] and r["closed_by_list"] for r in pr_rows))', 'int(sum(r["in_9SMI"] or r["closed_by_list"] for r in pr_rows))', "c_pairs", "compute"),
    ("the control's level from the first five draws of the map page", 'for d_ in S["like"]]', 'for d_ in S["like"][:5]]', "c_draws", "compute"),
    ("Table 3: the list's side taken from all new waters", '{"list": sets[CONF]["list"], "like": like_conf}', '{"list": sets[ALLNEW]["list"], "like": like_conf}', "c_confirmed", "compute"),
    ("clusters: the extent taken from the first group only", "float(atoms(m).min()), float(atoms(m).max())", "float(atoms(m[:1]).min()), float(atoms(m).max())", "c_clusters", "compute"),
    ("clusters of one subunit: two subunits counted in", "one = [c for c in cl_lab if len(subs(members[c])) == 1]", "one = [c for c in cl_lab if len(subs(members[c])) <= 2]", "c_target", "compute"),
    ("pairs.csv: the groups numbered from the far end of the arm", 'np.argsort(g_pos, kind="stable")', 'np.argsort(-g_pos, kind="stable")', "c_pairs", "compute"),
    ("pairs.csv: the rows sorted by the group numbers only", 'pr_rows.sort(key=lambda r: (r["cluster"] == "", r["cluster"] or 0, r["group_a"], r["group_b"]))',
     'pr_rows.sort(key=lambda r: (r["group_a"], r["group_b"]))', "c_pairs", "compute"),
    ("viewer: a list water loses its cluster number at a pair that 9SMI does not join", "on_way[r] = on_way[r] or (cl if cl else 0)", "on_way[r] = on_way[r] and (cl if cl else 0)", "c_viewer", "compute"),
    ("viewer: the occupancy of a list water taken from p, not from the score", 'float(S["score"][r - 1]), float(cl))', 'float(S["p"][r - 1]), float(cl))', "c_viewer", "compute"),
    ("viewer: needed and other W9 waters exchanged", 'view = [("1" if needed[k] else "2", ', 'view = [("2" if needed[k] else "1", ', "c_viewer", "compute"),
    ("side: a tie with the lowest draw read as below", "SIDE[1] if x < min(v) else SIDE[2]", "SIDE[1] if x <= min(v) else SIDE[2]", "c_made_up", ""),
    ("side: a tie with the highest draw read as above", 'return SIDE[0] if x > max(v) or (TIES["above"] and x == max(v))', 'return SIDE[0] if x >= max(v) or (TIES["above"] and x == max(v))', "c_made_up", ""),
    ("verdict: the two words exchanged", 'return "holds" if ok else "does not hold"', 'return "does not hold" if ok else "holds"', "c_expect", "words"),
    ("precision: breaks closed over the number of points", 'return t["breaks closed"] / t["all merges"] if t["all merges"] else float("nan")',
     'return t["breaks closed"] / t["points"] if t["all merges"] else float("nan")', "c_expect", "words"),
    ("precision: breaks closed over the pairs joined (the script stops at Table 7, whose counts hold no pairs joined, and writes nothing)",
     'return t["breaks closed"] / t["all merges"] if t["all merges"] else float("nan")', 'return t["breaks closed"] / t["pairs joined"] if t["all merges"] else float("nan")', "c_fresh", "words"),
    ("a set held against its first ten draws only", '[value(t, row) for t in s["like"]]', '[value(t, row) for t in s["like"][:10]]', "c_expect", "words"),
    ("expectations, E4: the share among the others taken over the joining waters only", "return (f[0], c[0]), (f[1] + f[2], c[1] + c[2])", "return (f[0], c[0]), (f[1], c[1])", "c_expect", "words"),
    ("expectations, E1 judged as: holds only inside the draws' range", "*b1, lambda s: s != SIDE[0])", "*b1, lambda s: s == SIDE[2])", "c_made_up", ""),
    ("expectations, E2 judged as: holds unless below every draw", "*p1, lambda s: s == SIDE[0])", "*p1, lambda s: s != SIDE[1])", "c_made_up", ""),
    ("expectations, E3 judged as: the count holds unless below every draw", "*b3, lambda s: s == SIDE[0])", "*b3, lambda s: s != SIDE[1])", "c_made_up", ""),
    ("expectations, E3 judged as: the rate holds only inside the draws' range", "*r3, lambda s: s != SIDE[0])", "*r3, lambda s: s == SIDE[2])", "c_made_up", ""),
    ("expectations, E4 judged without the ends of the range", 'verdict(rs["low"] <= x4 <= rs["high"])', 'verdict(rs["low"] < x4 < rs["high"])', "c_made_up", ""),
    ("expectations, E4 judged as: fewer than 14 points apart", "gap is not None and gap <= E4_POINTS)", "gap is not None and gap < E4_POINTS)", "c_made_up", ""),
    ("expectations, E5 judged as: the count holds unless above every draw", "*b5, lambda s: s == SIDE[2])", "*b5, lambda s: s != SIDE[0])", "c_made_up", ""),
    ("expectations, E5 judged as: the precision holds unless below every draw", "*p5, lambda s: s == SIDE[0])", "*p5, lambda s: s != SIDE[1])", "c_made_up", ""),
    ("expectations, the size forecast judged without its ends", "bool(SIZE[0] <= b1[0] <= SIZE[1])", "bool(SIZE[0] < b1[0] < SIZE[1])", "c_made_up", ""),
    ("every table: the mean of the draws replaced by their median", "{rounded(sum(map(exact, v)) / len(v), f)} ({rounded(min(v), ends)}",
     "{rounded(sorted(map(exact, v))[len(v) // 2], f)} ({rounded(min(v), ends)}", "c_words", "words"),
    ("every share: the part and its base exchanged", 'return f"{a:,} of {b:,} ({rounded(Fraction(100 * a, b)', 'return f"{b:,} of {a:,} ({rounded(Fraction(100 * a, b)', "c_words", "words"),
    ("every precision cell: the merges replaced by the number of points", "{s['list']['breaks closed']:,} of {s['list']['all merges']:,} ({rounded(x, f)})",
     "{s['list']['breaks closed']:,} of {s['list']['points']:,} ({rounded(x, f)})", "c_words", "words"),
    ("short answer: the list's value and the like points' exchanged", 'return f"{own} against {like}: {word}"', 'return f"{like} against {own}: {word}"', "c_words", "words"),
    ("limits, reach: all merges beyond the breaks in reach", 'd = lambda t: t["breaks closed"] - t["breaks closed in reach"]', 'd = lambda t: t["all merges"] - t["breaks closed in reach"]', "c_words", "words"),
    ("Table 2, the row label of the breaks the cavity waters close alone: the pairs in place of the breaks", "f\"breaks closed among the {T['cavity waters alone']['breaks']:,} that the cavity waters close alone\"",
     "f\"breaks closed among the {T['cavity waters alone']['pairs']:,} that the cavity waters close alone\"", "c_words", "words"),
    ("lead paragraph: the list's merges given as the breaks it closes", "the list closes {xb:,} of the {T['breaks']:,} breaks and like points close ",
     "the list closes {a['list']['all merges']:,} of the {T['breaks']:,} breaks and like points close ", "c_words", "words"),
    ("short answer: tiers A and B held against the like points of all new waters", "against like points drawn for them: breaks closed {held(ab, 'breaks closed')}",
     "against like points drawn for them: breaks closed {held(a, 'breaks closed')}", "c_words", "words"),
    ("short answer: the two shares found exchanged", 'f"The list finds {share(fa, na)} of the needed cavity waters and {share(fb, nb)} of the others."',
     'f"The list finds {share(fb, nb)} of the needed cavity waters and {share(fa, na)} of the others."', "c_words", "words"),
    ("the expectations table: the ends of E4's range exchanged", "percentile {p['range'][0]:g}-{p['range'][1]:g}\"", "percentile {p['range'][1]:g}-{p['range'][0]:g}\"", "c_words", "words"),
    ("Words: the core groups given as the groups that hold a titratable residue", "{G['groups that hold a titratable residue']:,} hold a titratable residue). \"",
     "{G['core groups']:,} hold a titratable residue). \"", "c_words", "words"),
    ("Table 1: the cavity waters given as the waters carried", "deposited and {Z['W9']:,} carried from {ref}", "deposited and {Z['in a cavity']:,} carried from {ref}", "c_words", "words"),
    ("by subunit: in reach and closed by all new waters exchanged", "{v['closed by the cavity waters alone']:,} | {v['closed by all new waters']:,} | \"",
     "{v['closed by all new waters']:,} | {v['closed by the cavity waters alone']:,} | \"", "c_words", "words"),
    ("Table 2, the note: the first row counted among the comparisons", "every = [(k, row) for k in SETS for row in ROWS[1:]]", "every = [(k, row) for k in SETS for row in ROWS]", "c_words", "words"),
    ("Table 3: the confirmed waters held against like points drawn for them, not the draws' confirmed points", '" | ".join((*cells(C, row)[:2], "" if row == "points" else cells(C, row)[2]))',
     '" | ".join((*cells(S[CONF], row)[:2], "" if row == "points" else cells(S[CONF], row)[2]))', "c_words", "words"),
    ("Table 4: the found waters as a share of all W9 waters of the class", "{share(cls['found'][c], cls['cavity waters'][c])}", "{share(cls['found'][c], cls['W9'][c])}", "c_words", "words"),
    ("Table 5: the share taken of all titratable residues", "| {share(x, nc)} | {mean_rng(v)} of {nc:,} |", "| {share(x, G['titratable residues'])} | {mean_rng(v)} of {nc:,} |", "c_words", "words"),
    ("bins: the rows of W9 and of all new waters exchanged", '(f"{t} with W9", AL[f"{t} with W9"]), (f"{t} with all new waters", AL[ALLNEW])',
     '(f"{t} with W9", AL[ALLNEW]), (f"{t} with all new waters", AL[f"{t} with W9"])', "c_words", "words"),
    ("Table 6: the list's column filled with the confirmed waters' counts", "{int(r['waters_9SMI']):,} | {r['closed_by_list']} | \"", "{int(r['waters_9SMI']):,} | {r['closed_by_confirmed']} | \"", "c_words", "words"),
    ("the files sentence: the other W9 waters given as the needed ones", "({J['viewer']['1']:,} of them needed)", "({J['viewer']['2']:,} of them needed)", "c_words", "words"),
    ("the forecasts that hold listed as those that do not", 'for k, p in parts if p["verdict"] != "holds"]', 'for k, p in parts if p["verdict"] == "holds"]', "c_words", "words"),
    ("the control's precision turned over", 'cp = [b / m for b, m in zip(ctl["breaks closed"], ctl["all merges"])]', 'cp = [m / b for b, m in zip(ctl["breaks closed"], ctl["all merges"])]', "c_words", "words"),
    ("limits, the cavity grid: every break said to be closed only with waters outside the cavity grid", "{T['breaks'] - cav['breaks']:,} are closed only when W9 waters outside the cavity grid are added as well. That does not",
     "{T['breaks']:,} are closed only when W9 waters outside the cavity grid are added as well. That does not", "c_words", "words"),
    ("limits: the two titles exchanged", r'''{t} is \"{J['titles'][t]}\", {ref} is \"{J['titles'][ref]}\"''', r'''{t} is \"{J['titles'][ref]}\", {ref} is \"{J['titles'][t]}\"''', "c_words", "words"),
    ("Table 4: the highest random set one too low", "lowest-highest {min(rs['breaks closed']):,}-{max(rs['breaks closed']):,} |", "lowest-highest {min(rs['breaks closed']):,}-{max(rs['breaks closed']) - 1:,} |", "c_words", "words"),
    ("Table 6, the row of all clusters: the confirmed set's like points under all new waters", "| {tot['closed_by_list']:,} | {mean_rng(against(a, 'breaks closed')[1])} | \"",
     "| {tot['closed_by_list']:,} | {mean_rng(against(C, 'breaks closed')[1])} | \"", "c_words", "words"),
    ("limits, random points: half of the draws or more read as more than half", "if 2 * int(k) >= n", "if 2 * int(k) > n", "c_words", "words"),
    ("viewer file: the remarks of the chains in reverse order", 'o += [f"REMARK 999 Chain {c}: {txt}." for c, txt in CHAIN.items()]',
     'o += [f"REMARK 999 Chain {c}: {txt}." for c, txt in zip(CHAIN, reversed(list(CHAIN.values())))]', "c_viewer", "words"),
    ("the files: pairs.csv asked for without its last column (the call stops)", '"pairs.csv": WH.csv_text(PAIR_COLS, tables["pairs"])', '"pairs.csv": WH.csv_text(PAIR_COLS[:-1], tables["pairs"])', "c_fresh", "words"),
    ("the files: pairs.csv written without the column of the ways", '"pairs.csv": WH.csv_text(PAIR_COLS, tables["pairs"])',
     '"pairs.csv": WH.csv_text(PAIR_COLS[:-1], [{k: r[k] for k in PAIR_COLS[:-1]} for r in tables["pairs"]])', "c_pairs", "words"),
    ("viewer file: occupancy and B exchanged", "{occ:6.2f}{b:6.2f}", "{b:6.2f}{occ:6.2f}", "c_viewer", "words"),
    ("viewer script: the legend texts in reverse order", 'o += [f"# {c} ({COLOR[c]}) = {txt}" for c, txt in CHAIN.items()]',
     'o += [f"# {c} ({COLOR[c]}) = {txt}" for c, txt in zip(CHAIN, reversed(list(CHAIN.values())))]', "c_viewer", "words"),
    ("viewer script: the core selected without its last chain", '"+".join(J["nd_chains"].values())', '"+".join(list(J["nd_chains"].values())[:-1])', "c_viewer", "words"),
    # the two ideas left from the first check
    ("all merges: counted from the pairs joined (the script's own comparison with wires.py stops the run)", '{"all merges": self.n - left(c), ', '{"all merges": pairs(c), ', "c_fresh", "compute"),
    ("like draws: a draw's row filled with the counts of the set itself", 'rows.append({"points": int(len(q)), **K.count(lab)})', 'rows.append({"points": int(len(q)), **K.count(lab_set[name_])})', "c_draws", "compute"),
    # what the fix round added. drawn: the further draws and the stricter controls
    ("stricter controls: the mask turned round (only points within 1 A of what a control keeps away from)", 'free &= cKDTree(x).query(El["xyz"])[0] > away', 'free &= cKDTree(x).query(El["xyz"])[0] <= away', "c_controls", "compute"),
    ("stricter controls: a point at exactly 1 A taken (>= for >)", 'free &= cKDTree(x).query(El["xyz"])[0] > away', 'free &= cKDTree(x).query(El["xyz"])[0] >= away', "c_controls", "compute"),
    ("stricter controls: the points counted as left, the draw not held to them", "quota = [(m[free[m]], cand) for m, cand in W.quotas(El, region, feat, keys)]", "quota = [(m, cand) for m, cand in W.quotas(El, region, feat, keys)]",
     "c_controls", "compute"),
    ("stricter controls: the eligible points counted before the mask", "return out, int(free.sum())", "return out, len(free)", "c_controls", "compute"),
    ("further draws: every draw from the seed of the first", "np.random.default_rng([seed_, j, tag])", "np.random.default_rng([seed_, 0, tag])", "c_further", "compute"),
    ("further draws: drawn for the new waters of tiers A and B", 'more, _ = drawn(K, S, new_xyz, sw.get("tag_more", TAG_MORE)', 'more, _ = drawn(K, S, c.pts[TIER_AB], sw.get("tag_more", TAG_MORE)', "c_further", "compute"),
    ("further draws: the surroundings not matched (the region only)", 'sw.get("tag_more", TAG_MORE), c.n_more, c.keys)', 'sw.get("tag_more", TAG_MORE), c.n_more, ())', "c_further", "compute"),
    ("further draws: scored without their last point", '"further": [trim(scored(K, q)) for q in c.more]', '"further": [trim(scored(K, q[:-1])) for q in c.more]', "c_further", "compute"),
    ("further draws: the places not filled taken from the first draw", '"further": {"places_left_empty": [e for _, e in more]}', '"further": {"places_left_empty": [more[0][1] + 1 for _, e in more]}', "c_further", "compute"),
    ("stricter controls: the second keeps away from the list only", "(AWAY_BOTH, (new_xyz, c.x9))", "(AWAY_BOTH, (new_xyz,))", "c_controls", "compute"),
    ("stricter controls: the rows of the first control given for both", '"like": [trim(scored(K, q)) for q, _ in draws], "places_left_empty"', '"like": [trim(scored(K, q)) for q in c.kept[AWAY_LIST]], "places_left_empty"',
     "c_controls", "compute"),
    # at_distance: Table 7
    ("Table 7: the network built with links within 3.5 A in every column", "K = Core(c.P, r)", "K = Core(c.P)", "c_distances", "compute"),
    ("Table 7: the cavity waters' breaks counted with all of W9", "lab9, lab_cav = K.parts(E9), K.parts(E9, c.cav)", "lab9, lab_cav = K.parts(E9), K.parts(E9)", "c_distances", "compute"),
    ("Table 7: a cluster counted from three groups on", "if v >= 2]   # the clusters, by the number of their core groups", "if v >= 3]   # the clusters, by the number of their core groups", "c_distances", "compute"),
    ("Table 7: the like draws themselves in place of their confirmed points", '"like": [scored(K, q) for q in c.like_conf]}', '"like": [scored(K, q) for q in c.like[ALLNEW]]}', "c_distances", "compute"),
    ("Table 7: the random sets one water smaller", "sets_rng.choice(cavity, c.n_found, replace=False)", "sets_rng.choice(cavity, c.n_found - 1, replace=False)", "c_distances", "compute"),
    ("Table 7: the breaks of the found waters counted with every cavity water", 'K.count(K.parts(E9, c.found))["breaks closed"]', 'K.count(K.parts(E9, c.cav))["breaks closed"]', "c_distances", "compute"),
    ("Table 7: the median of the random sets given as their highest percentile", '"highest percentile": float(np.percentile(got, HIGH))', '"highest percentile": float(np.percentile(got, 50))', "c_distances", "compute"),
    ("Table 7: the target pairs counted as breaks", '"targets": {"pairs": t9["pairs joined"], "groups"', '"targets": {"pairs": t9["all merges"], "groups"', "c_distances", "compute"),
    ("Table 7: tiers A and B given the counts of all new waters", '"sets": {k: both(full["sets"][k]) for k in (ALLNEW, TIER_AB)}', '"sets": {k: both(full["sets"][ALLNEW]) for k in (ALLNEW, TIER_AB)}', "c_distances", "compute"),
    ("Table 7: the like draws scored without their first point", '"like": [scored(K, q) for q in like[k]]} for k in SETS}', '"like": [scored(K, q[1:]) for q in like[k]]} for k in SETS}', "c_distances", "compute"),
    ("Table 7: the core groups of the model at 3.5 A stored in every column", 'page = {"core groups": int(K.n),', 'page = {"core groups": int(c.K.n),', "c_distances", "compute"),
    ("Table 7 and the controls: a set's number of points counted one too many", 'return {"points": int(len(pts)), **K.count(K.labels(pts))}', 'return {"points": int(len(pts)) + 1, **K.count(K.labels(pts))}',
     "c_distances", "compute"),
    ("Table 7 and the controls: the merges kept where the breaks closed stand", "return {k: t[k] for k in SLIM}", "return {k: t[SLIM[1] if k == SLIM[2] else k] for k in SLIM}", "c_controls", "compute"),
    ("the core groups: taken from every titratable residue, not from those of the arm's core (the script's own comparison with wires.py stops the run)", "ids = np.unique(lr[self.arm])", "ids = np.unique(lr)",
     "c_fresh", "compute"),
    ("a description: the list's value and the draws' exchanged", 'return f"{own} against {like} ({among(*against(s, row))})"', 'return f"{like} against {own} ({among(*against(s, row))})"', "c_words", "words"),
    ("Table 8: the links of a set held against its first ten draws only", 'return L["list"][what], [t[what] for t in L["like"]]', 'return L["list"][what], [t[what] for t in L["like"][:10]]', "c_words", "words"),
    # after: where the like points stand, the links
    ("overlap: the confirmed points of the draws held against all new waters", '"on a confirmed new water": on(t_conf, q)', '"on a confirmed new water": on(t_new, q)', "c_overlap", "compute"),
    ("overlap: the like points held against the cavity waters only, not all of W9", "cKDTree(new_xyz), cKDTree(c.x9), cKDTree(c.pts[CONF])", "cKDTree(new_xyz), cKDTree(c.x9[c.cav]), cKDTree(c.pts[CONF])", "c_overlap", "compute"),
    ("overlap: the spacing counted for the first draw's points in every draw", 'int((t_new.query(q)[0] < sw.get("beside", MIN_SEP)).sum())', 'int((t_new.query(c.like[ALLNEW][0])[0] < sw.get("beside", MIN_SEP)).sum())',
     "c_overlap", "compute"),
    ("overlap: the list's new waters on W9 counted among the confirmed ones only", '"new waters on a W9 water": on(t_w9, new_xyz)', '"new waters on a W9 water": on(t_w9, c.pts[CONF])', "c_overlap", "compute"),
    ("links between points: counted within the link distance less 1 A", "cKDTree(pts).query_pairs(K.net.r)", "cKDTree(pts).query_pairs(K.net.r - 1.0)", "c_overlap", "compute"),
    ("points linked to a core group: every point with a link counted", "any(core[K.net.lab[n]] for n, _, _ in L)", "any(True for n, _, _ in L)", "c_overlap", "compute"),
    ("points linked to a core group: the links counted, not the points", "int(sum(any(core[K.net.lab[n]]", "int(sum(sum(core[K.net.lab[n]]", "c_overlap", "compute"),
    ("points linked to a core group: every group with a titratable residue taken as a core group", "core[K.net.lab[K.first]] = True", "core[K.net.lab[:K.nR]] = True", "c_overlap", "compute"),
    ("links: every set given the links of all new waters", '{"list": linked(K, c.pts[k]), "like"', '{"list": linked(K, c.pts[ALLNEW]), "like"', "c_overlap", "compute"),
    # after: reach, found, the other rules for W9
    ("reach: the cavity waters counted as the W9 waters outside the cavities", "off, tight = ~c.cav, d_atom < MIN_SEP", "off, tight = c.cav, d_atom < MIN_SEP", "c_reach", "compute"),
    ("reach: near an atom read as closer than 2.0 A", "~c.cav, d_atom < MIN_SEP", "~c.cav, d_atom < MIN_SEP - 0.4", "c_reach", "compute"),
    ("reach: the new waters taken as all waters of the list", "d_new, d_atom = cKDTree(S[\"xyz\"]).query(c.x9)[0], t_new.query(c.x9)[0]", "d_new, d_atom = cKDTree(S[\"xyz\"]).query(c.x9)[0], cKDTree(S[\"xyz\"]).query(c.x9)[0]",
     "c_reach", "compute"),
    ("reach: every needed W9 water counted as outside the cavities", '"needed W9 outside the cavities": int((off & c.needed).sum())', '"needed W9 outside the cavities": int(c.needed.sum())', "c_reach", "compute"),
    ("reach: the W9 waters near an atom that are needed, counted among the cavity waters only", '"of them needed": int((tight & c.needed).sum())', '"of them needed": int((tight & c.needed & c.cav).sum())', "c_reach", "compute"),
    ("found: the new waters counted where the page counts those that are not new", "int((~c.new[c.kf]).sum())", "int((c.new[c.kf]).sum())", "c_reach", "compute"),
    ("other rules for W9: kept from 2.0 A on, not 1.0 A", "c.ok & (c.d_own > apart)", "c.ok & (c.d_own > 2 * apart)", "c_reach", "compute"),
    ("other rules for W9: the pairs given as the breaks", '"pairs": t["pairs joined"], "breaks": t["all merges"], "same pairs"', '"pairs": t["pairs joined"], "breaks": t["pairs joined"], "same pairs"', "c_reach", "compute"),
    ("other rules for W9: the waters counted before the rule", '{"apart": apart, "waters": int(keep.sum()),', '{"apart": apart, "waters": int(c.ok.sum()),', "c_reach", "compute"),
    # after: other sizes of a large group, the clusters closed whole
    ("other sizes: counted over all titratable residues, not those of the core", "(np.bincount(lab[:K.nR])[lab[:K.nR]] >= k)[K.arm].sum()", "(np.bincount(lab[:K.nR])[lab[:K.nR]] >= k).sum()", "c_sizes", "compute"),
    ("other sizes: k or more read as more than k", "[lab[:K.nR]] >= k)[K.arm]", "[lab[:K.nR]] > k)[K.arm]", "c_sizes", "compute"),
    ("other sizes: the network with W9 given the counts of the model", '"with W9": [big(c.lab9, k) for k in SIZES]', '"with W9": [big(c.lab0, k) for k in SIZES]', "c_sizes", "compute"),
    ("other sizes: every set's draws given those of all new waters", '"like": [[big(lab, s) for s in SIZES] for lab in lab_like[k]]}', '"like": [[big(lab, s) for s in SIZES] for lab in lab_like[ALLNEW]]}', "c_sizes", "compute"),
    ("clusters closed whole: the draws' clusters with no break closed given as those closed whole", '"like": [none(lab) for lab in lab_like[ALLNEW]]}}', '"like": [whole(lab) for lab in lab_like[ALLNEW]]}}', "c_sizes", "compute"),
    ("clusters closed whole: the draws counted with the labels of the tiers' draws", '"like": [whole(lab) for lab in lab_like[ALLNEW]]}', '"like": [whole(lab) for lab in lab_like[TIER_AB]]}', "c_sizes", "compute"),
    ("clusters closed whole: a cluster with one break left counted as closed (the script's own comparison with clusters.csv stops the run)", "left(lab, m) == 1 for m in c.members", "left(lab, m) <= 2 for m in c.members",
     "c_fresh", "compute"),
    # after: the waters on the ways, Table 9
    ("waters on the ways: every water counted as only on other ways", "[r for r, cl in c.on_way.items() if not cl]", "[r for r, cl in c.on_way.items()]", "c_ways", "compute"),
    ("waters on the ways: the confirmed ones of a target pair's ways counted over all ways", "int(sum(c.conf[r - 1] for r in hit))", "int(sum(c.conf[r - 1] for r in c.on_way))", "c_ways", "compute"),
    ("Table 9: a class takes the pairs of one water more than its upper end", '(hi is None or int(r["fewest_9SMI_waters"]) <= hi)]', '(hi is None or int(r["fewest_9SMI_waters"]) <= hi + 1)]', "c_ways", "compute"),
    ("Table 9: the classes filled with the pairs the list closes, not the target pairs (the script stops at a pair without a way of 9SMI waters and writes nothing)",
     'rows = [r for r in c.pairs if r["in_9SMI"] and lo <=', 'rows = [r for r in c.pairs if r["closed_by_list"] and lo <=', "c_fresh", "compute"),
    ("Table 9: the draws summed over every pair in each class", 'int(sum(r["like_draws_that_close_it"] for r in rows))', 'int(sum(r["like_draws_that_close_it"] for r in c.pairs))', "c_ways", "compute"),
    ("Table 9: closed by the confirmed new waters given as closed by all new waters", '"closed by all new waters": int(sum(r["closed_by_list"] for r in rows))', '"closed by all new waters": int(sum(r["closed_by_confirmed"] for r in rows))',
     "c_ways", "compute"),
    # the rounding rule and the counts of draws: functions without inputs, judged by the made-up cases; and what they do to the page
    ("rounding: a value exactly half-way goes down", "k = math.floor(exact(x) * 10 ** nd + Fraction(1, 2))", "k = math.ceil(exact(x) * 10 ** nd - Fraction(1, 2))", "c_made_up", ""),
    ("rounding: Python's own rounding of the float", "k = math.floor(exact(x) * 10 ** nd + Fraction(1, 2))", "k = round(float(x) * 10 ** nd)", "c_made_up", ""),
    ("rounding: a float not brought back to its fraction", "return Fraction(float(x)).limit_denominator(10 ** 6)", "return Fraction(float(x))", "c_made_up", ""),
    ("rounding on the page: a value exactly half-way goes down", "k = math.floor(exact(x) * 10 ** nd + Fraction(1, 2))", "k = math.ceil(exact(x) * 10 ** nd - Fraction(1, 2))", "c_words", "words"),
    ("counting draws: a tie counted as above", "up, eq = sum(x > d for d in v), sum(x == d for d in v)", "up, eq = sum(x >= d for d in v), sum(x == d for d in v)", "c_made_up", ""),
    ("counting draws on the page: the draws above the value counted", "up, eq = sum(x > d for d in v), sum(x == d for d in v)", "up, eq = sum(x < d for d in v), sum(x == d for d in v)", "c_words", "words"),
    ("counting draws: the equal draws left out of the sentence", 'return f"above {up} of the {len(v)} draws" + (f" and equal to {eq}" if eq else "")', 'return f"above {up} of the {len(v)} draws"', "c_made_up", ""),
    ("the further draws: equal draws counted as below", "return sum(d > x for d in v), sum(d == x for d in v), sum(d < x for d in v)", "return sum(d > x for d in v), sum(d == x for d in v), sum(d <= x for d in v)",
     "c_made_up", ""),
    ("every share of the draws: the lowest share printed for the mean", "return f\"{rounded(sum(v) / len(v), '{:.1f}')}% (", "return f\"{rounded(min(v), '{:.1f}')}% (", "c_words", "words"),
    ("every share of the draws: per thousand, not per cent", "v = [Fraction(100 * a, b) for a, b in parts]", "v = [Fraction(1000 * a, b) for a, b in parts]", "c_made_up", ""),
    # the sentences the fix round reworded, and its tables
    ("lead: the further draws that reach the list's precision counted on breaks closed", "reach = lambda r: sum(further(DS[r])[1][:2])", "reach = lambda r: sum(further(DS[r])[0][:2])", "c_words", "words"),
    ("lead: the draws with fewer links than the list counted as those with more", "({sum(d > xl for d in vl)} of the {n} draws have more than the list)", "({sum(d < xl for d in vl)} of the {n} draws have more than the list)", "c_words", "words"),
    ("lead: the like points on a new water taken from those on a W9 water", "{pct_rng([(d['on a new water'], d['points']) for d in AF['overlap']['like']])} of them lie within {st['on']:g} A of a new water of the list, and \"",
     "{pct_rng([(d['on a W9 water'], d['points']) for d in AF['overlap']['like']])} of them lie within {st['on']:g} A of a new water of the list, and \"", "c_words", "words"),
    ("lead: the precision at the other distances said for the distance of the expectations", '" and ".join(f"{among(*against(DS[r][\'sets\'][ALLNEW], \'precision\'), True)} at {r} A" for r in DS if r != link)',
     '" and ".join(f"{among(*against(DS[link][\'sets\'][ALLNEW], \'precision\'), True)} at {r} A" for r in DS if r != link)', "c_words", "words"),
    ("short answer: the two stricter controls exchanged", "{ctl(AWAY_LIST)} breaks; drawn more than", "{ctl(AWAY_BOTH)} breaks; drawn more than", "c_words", "words"),
    ("short answer: beyond the cavity waters' breaks, the breaks among them given", 'd = lambda t: t["breaks closed"] - t["breaks closed in reach"]', 'd = lambda t: t["breaks closed in reach"]', "c_words", "words"),
    ("short answer: all merges given a verdict word again", "All merges, which no expectation names: {told(a, 'all merges')}.", "All merges, which no expectation names: {held(a, 'all merges')}.", "c_words", "words"),
    ("short answer: the further draws at the other distances counted on precision", '.format(r, *further(DS[r])[0]) for i, r in enumerate(DS)) + "."', '.format(r, *further(DS[r])[1]) for i, r in enumerate(DS)) + "."', "c_words", "words"),
    ("short answer: the list's new waters on W9 given as a share of all W9 waters", "(of the list's own new waters: {share(OV['new waters on a W9 water'], Z['new'])})", "(of the list's own new waters: {share(OV['new waters on a W9 water'], Z['W9'])})",
     "c_words", "words"),
    ("Words: the example of the rounding rule printed with two decimals twice", "is printed as {rounded(HALF)})", "is printed as {rounded(HALF, '{:.2f}')})", "c_words", "words"),
    ("Table 1's sentence: the other rules for W9 always said to change the target", 'w9_same = all(v["same pairs"] for v in AF["w9 rules"])', "w9_same = False", "c_words", "words"),
    ("Table 1, by subunit: the last column counts against the first draw only", "{mean_rng(v['like'])} | {among(v['closed by all new waters'], v['like'])} |", "{mean_rng(v['like'])} | {among(v['closed by all new waters'], v['like'][:1])} |",
     "c_words", "words"),
    ("Table 2: the word of the expectation left out of its cells", '(f"; {E_CELL[(k, row)]}: {cells(S[k], row)[2]}" if (k, row) in E_CELL else "")', '(f"; {E_CELL[(k, row)]}: {cells(S[k], row)[2]}" if False else "")', "c_words", "words"),
    ("Table 2's note: by chance one side counted (1 in 21)", "That gives about {rounded(Fraction(2 * n_cmp, n + 1))} of the {n_cmp} comparisons.", "That gives about {rounded(Fraction(n_cmp, n + 1))} of the {n_cmp} comparisons.", "c_words", "words"),
    ("Table 4's note: the waters that are not new given as the waters that find them", "{AF['found']['waters of the list that find them, not new']:,} \"", "{kf:,} \"", "c_words", "words"),
    ("Table 5, other sizes: the draws of the first size in every row", "{mean_rng([d[i] for d in LG['sets'][k]['like']])} | {among(LG['sets'][k]['list'][i], [d[i] for d in LG['sets'][k]['like']])}",
     "{mean_rng([d[0] for d in LG['sets'][k]['like']])} | {among(LG['sets'][k]['list'][i], [d[i] for d in LG['sets'][k]['like']])}", "c_words", "words"),
    ("Table 5, other sizes: the counts below every draw found with ties", "lg_low, lg_top = [nm for nm, x, v in lg if x < min(v)]", "lg_low, lg_top = [nm for nm, x, v in lg if x <= max(v)]", "c_words", "words"),
    ("Table 6's note: a like draw's clusters closed whole taken from those with no break closed", "a like draw closes every break of {mean_rng(CL['every break closed']['like'])} clusters",
     "a like draw closes every break of {mean_rng(CL['no break closed']['like'])} clusters", "c_words", "words"),
    ("Table 6's note: the confirmed waters on other ways as a share of those on target ways", "({share(OW['other pairs only']['confirmed'], OW['other pairs only']['waters'])} confirmed)",
     "({share(OW['other pairs only']['confirmed'], OW['target pairs']['waters'])} confirmed)", "c_words", "words"),
    ("Table 7: the distance of the expectations marked on the other columns", '(" (the distance of the expectations)" if r == link else "")', '(" (the distance of the expectations)" if r != link else "")', "c_words", "words"),
    ("Table 7: the pairs printed where the groups in a cluster stand", "f\"{d['targets']['groups']:,} in {d['targets']['clusters']:,}\"", "f\"{d['targets']['pairs']:,} in {d['targets']['clusters']:,}\"", "c_words", "words"),
    ("Table 7: the further draws counted against tiers A and B", 'own = d["sets"][ALLNEW]["list"]', 'own = d["sets"][TIER_AB]["list"]', "c_words", "words"),
    ("Table 7: the confirmed rows filled from the like points of all new waters", 'lambda d: told(d["confirmed_only"], "breaks closed")', 'lambda d: told(d["sets"][ALLNEW], "breaks closed")', "c_words", "words"),
    ("Table 7: the highest percentile of the random sets printed twice", "{c['random sets']['lowest percentile']:g}-{c['random sets']['highest percentile']:g}", "{c['random sets']['highest percentile']:g}-{c['random sets']['highest percentile']:g}",
     "c_words", "words"),
    ("Table 7's note: by chance one side counted", "By chance about {rounded(Fraction(2 * len(cell), n + 1))} of", "By chance about {rounded(Fraction(len(cell), n + 1))} of", "c_words", "words"),
    ("Table 7's note: the cells below every draw listed as above", "top, low = [nm for nm, (x, v) in cell if x > max(v)], [nm for nm, (x, v) in cell if x < min(v)]",
     "top, low = [nm for nm, (x, v) in cell if x < min(v)], [nm for nm, (x, v) in cell if x > max(v)]", "c_words", "words"),
    ("Table 7's note: the places the further draws left empty taken from the like draws", "{WH.rng(AF['further']['places_left_empty'], '{:,}')} of {Z['new']:,}", "{WH.rng(J['sets'][ALLNEW]['places_left_empty'], '{:,}')} of {Z['new']:,}",
     "c_words", "words"),
    ("Table 8: the share on a W9 water printed in the row of the spacing", "A from a new water of the list | {shares(near)} |", "A from a new water of the list | {shares('on a W9 water')} |", "c_words", "words"),
    ("Table 8: the controls held against their own first draw, not the list", '({"list": a["list"], "like": like},)', '({"list": like[0], "like": like},)', "c_words", "words"),
    ("Table 8: the eligible points of the second control printed for both", "{CT[k]['eligible points']:,} | {mean_rng(CT[k]['places_left_empty'])}", "{CT[AWAY_BOTH]['eligible points']:,} | {mean_rng(CT[k]['places_left_empty'])}", "c_words", "words"),
    ("Table 8: the row of the links filled with the points linked to a core group", '(("links between points", f"links between two points of the set', '(("points linked to a core group", f"links between two points of the set', "c_words", "words"),
    ("Table 8's note: fewer links said of a set that is below its highest draw", "fewer = [k for k in SETS if spread(J, k)[0] < min(spread(J, k)[1])]", "fewer = [k for k in SETS if spread(J, k)[0] > min(spread(J, k)[1])]", "c_words", "words"),
    ("Table 9: the like draws' share not divided by the number of draws", "n * sum(v['pairs'] for v in rows)), '{:.1f}')}%\"", "sum(v['pairs'] for v in rows)), '{:.1f}')}%\"", "c_words", "words"),
    ("Table 9's note: the pairs of 3 or 4 waters counted among those of two or fewer", "if hi is not None and hi <= FEW]", "if hi is not None and hi <= 2 * FEW]", "c_words", "words"),
    ("Table 9: the row of all pairs left out", '*[line(lb, [lb]) for lb in BF], line("all", list(BF)), "",', '*[line(lb, [lb]) for lb in BF], "",', "c_words", "words"),
    ("Changed after the first run: the number of like draws given for the further draws", "f\"{AF['settings']['further draws']:,} further draws of like points); Table 8", "f\"{st['draws']:,} further draws of like points); Table 8", "c_words", "words"),
    ("Changed after the second review: the sentence on what is not reviewed left out", '"The additions of this second round and its changes to the self-check have not been reviewed independently."]', '""]', "c_words", "words"),
    ("limits: the pairs closed by half of the draws counted only when every draw closes them", "sum(v for k, v in d.items() if 2 * int(k) >= n))", "sum(v for k, v in d.items() if int(k) >= n))", "c_words", "words"),
    ("limits: the breaks at each distance taken from the cavity waters", "f\"{DS[r]['targets']['breaks']:,} breaks at {r} A\" for r in DS)", "f\"{DS[r]['targets']['cavity waters alone']['breaks']:,} breaks at {r} A\" for r in DS)", "c_words", "words"),
    ("limits, the cavity grid: the W9 waters with a new water on them given for those with any water", "{RC['with a water of the list on it']:,} of the {RC['W9 outside the cavities']:,} W9 waters",
     "{RC['with a new water of the list on it']:,} of the {RC['W9 outside the cavities']:,} W9 waters", "c_words", "words"),
    ("limits, the cavity grid: the list's place among the draws beyond the cavity waters' breaks, on all breaks", "({among(*beyond(a))}; made after the expectations)", "({among(*against(a, 'breaks closed'))}; made after the expectations)", "c_words", "words"),
    ("the last section: the sentence on the review left out", 'return o + ["", REVIEW2]', "return o", "c_words", "words"),
    ("the last section: a carried-over limit left out", '[f"- {x}" for x in CARRIED]', '[f"- {x}" for x in CARRIED[:-1]]', "c_words", "words"),
    ("the last section: the last line of the check not listed", "for k, (label, _) in enumerate(LINES)]\n    o += [\"\", \"Shortcuts", "for k, (label, _) in enumerate(LINES[:-1])]\n    o += [\"\", \"Shortcuts", "c_words", "words"),
    ("the last section: a shortcut of the run with broken copies left out", '[f"- {x}" for x in SHORTCUTS]', '[f"- {x}" for x in SHORTCUTS[:1]]', "c_words", "words"),
    ("the last section: the edits counted among the changes of code", "and {len(CODE)} one-line changes of the script's own analysis code", "and {len(CODE) + len(EDITS)} one-line changes of the script's own analysis code", "c_words", "words"),
    # made after the second review: after2() and the page's new columns, rows and sentences
    ("Table 8's levels: the eligible points on a W9 water counted from the new waters", "int((t_w9.query(El)[0] <= level_on).sum())", "int((t_new.query(El)[0] <= level_on).sum())", "c_levels", "compute"),
    ("Table 8's levels: within 1 A read as less than 1 A among the eligible points", '"on a new water": int((d_el <= level_on).sum())', '"on a new water": int((d_el < level_on).sum())', "c_levels", "compute"),
    ("Table 8's levels: less than 2.4 A read as less than 1 A among the eligible points", "int((d_el < MIN_SEP).sum())", "int((d_el < MATCH_R).sum())", "c_levels", "compute"),
    ("the distances at a limit: a like point at exactly 1 A counted among those closer", '"closer than the distance to a new water": int((d < MATCH_R).sum())',
     '"closer than the distance to a new water": int((d <= MATCH_R).sum())', "c_levels", "compute"),
    ("the distances at a limit: the links of exactly 3.5 A looked for among the pairs within 3.4 A", 'pr = cKDTree(pts).query_pairs(K.net.r, output_type="ndarray")',
     'pr = cKDTree(pts).query_pairs(K.net.r - 0.1, output_type="ndarray")', "c_levels", "compute"),
    ("the distances at a limit: the eligible points at 1 A counted with those within 1 A", '"eligible points at the distance of a new water": int(at(d_el, MATCH_R).sum())',
     '"eligible points at the distance of a new water": int((d_el <= MATCH_R).sum())', "c_levels", "compute"),
    ("Table 9's draws: a pair counted as closed whatever group its second group lies in", 'lab[group[r["group_a"]]] == lab[group[r["group_b"]]]', 'lab[group[r["group_a"]]] == lab[group[r["group_a"]]]', "c_draws9", "compute"),
    ("Table 9's draws: a class takes the pairs of one water more than its upper end", 'int(r["fewest_9SMI_waters"]) <= high)]', 'int(r["fewest_9SMI_waters"]) <= high + 1)]', "c_draws9", "compute"),
    ("Table 9's draws: a class without the pairs at its lower end", 'mine = [r for r in c.pairs if r["in_9SMI"] and low <=', 'mine = [r for r in c.pairs if r["in_9SMI"] and low <', "c_draws9", "compute"),
    ("Table 10: the points beside a 9SMI water counted as confirmed by the second carry", "pts2, like2 = new_xyz[s_new == 0], [q[c.carry2(q + off) == 0] for q in c.like[ALLNEW]]",
     "pts2, like2 = new_xyz[s_new <= 1], [q[c.carry2(q + off) <= 1] for q in c.like[ALLNEW]]", "c_carry2", "compute"),
    ("Table 10: the rows of every distance counted with the network of 3.5 A", "        if r != K.net.r:   # the network", "        if False:   # the network", "c_carry2", "compute"),
    ("Table 10: every new water the second carry confirms counted as confirmed by both", '"new waters confirmed by both carries": int((first & (s_new == 0)).sum())',
     '"new waters confirmed by both carries": int((s_new == 0).sum())', "c_carry2", "compute"),
    ("Table 10: the second carry's draws scored without the first of them", '"like": [trim(scored(Kr, q)) for q in like2]}', '"like": [trim(scored(Kr, q)) for q in like2[1:] + like2[:1]]}', "c_carry2", "compute"),
    ("the second carry: the two models exchanged", "for d, p in ((a.ci_dir, a.target), (a.ref_dir, a.ref_name))", "for d, p in ((a.ref_dir, a.ref_name), (a.ci_dir, a.target))", "c_made_up", ""),
    ("expectations, E4: a side without a cavity water judged as holding", "verdict(gap is not None and gap <= E4_POINTS)", "verdict(gap is None or gap <= E4_POINTS)", "c_made_up", ""),
    ("expectations, E4: the shares divided whatever stands below the line", "if na and nb else None   # no needed cavity water", "if True else None   # no needed cavity water", "c_made_up", ""),
    ("the lead: the level among all eligible points taken from those on a W9 water", "{pct(LV['on a new water'], LV['eligible points'])} of all {LV['eligible points']:,} free cavity points",
     "{pct(LV['on a W9 water'], LV['eligible points'])} of all {LV['eligible points']:,} free cavity points", "c_words", "words"),
    ("Words: the list said to be its confirmed waters where it closes breaks", "it is its {Z['new']:,} new waters only", "it is its {Z['confirmed']:,} new waters only", "c_words", "words"),
    ("Table 5's note: the chance level of one side only", "By chance about {rounded(Fraction(2 * len(lg), n + 1))} of the {len(lg):,} counts", "By chance about {rounded(Fraction(len(lg), n + 1))} of the {len(lg):,} counts",
     "c_words", "words"),
    ("Table 8: the level of the first row printed in the row of the spacing", "A from a new water of the list | {shares(near)} | {level(near)} |",
     "A from a new water of the list | {shares(near)} | {level('on a new water')} |", "c_words", "words"),
    ("Table 8: a level given as a share of the list's new waters", "level = lambda key: f\"{LV[key]:,} ({pct(LV[key], LV['eligible points'])})\"", "level = lambda key: f\"{LV[key]:,} ({pct(LV[key], Z['new'])})\"", "c_words", "words"),
    ("Table 8's note: the links said to be fewer when they are more", 'links_word = "more" if sum(vl) > xl * len(vl)', 'links_word = "fewer" if sum(vl) > xl * len(vl)', "c_words", "words"),
    ("Table 8's note: two thirds said of a share between 34 and 39 in a hundred", 'return "two thirds" if 64 * b <= 100 * a <= 69 * b', 'return "two thirds" if 34 * b <= 100 * a <= 39 * b', "c_words", "words"),
    ("Table 8, the distances at a limit: the points at exactly 1 A taken from the points closer", "{mean_rng([t['at the distance of a new water'] for t in TI['like']])} points of a like draw",
     "{mean_rng([t['closer than the distance to a new water'] for t in TI['like']])} points of a like draw", "c_words", "words"),
    ("Table 8: the row of the links of exactly 3.5 A held against the first ten draws", "{among(tied[k]['list'], tied[k]['like'])}", "{among(tied[k]['list'], tied[k]['like'][:10])}", "c_words", "words"),
    ("Table 8's note: the breaks of the third row given for the fourth", "its draws close {brk(CT[AWAY_BOTH]['like'])} breaks", "its draws close {brk(CT[AWAY_LIST]['like'])} breaks", "c_words", "words"),
    ("Table 9: the draws of the row of one water printed in every row", 'for lb in labels))]   # noqa: E731  the pairs of these classes', 'for lb in list(BD)[:1]))]   # noqa: E731  the pairs of these classes',
     "c_words", "words"),
    ("Table 9's note: the pairs of more than two waters told with the draws of two or fewer", "In the rows of more than {FEW} there are {told9(lb_many)}", "In the rows of more than {FEW} there are {told9(lb_few)}", "c_words", "words"),
    ("Table 10: the first carry's column filled from the second", "| {told(DS[r]['confirmed_only'], 'breaks closed')} | {told(D2[r], 'breaks closed')} |",
     "| {told(D2[r], 'breaks closed')} | {told(D2[r], 'breaks closed')} |", "c_words", "words"),
    ("Table 10's note: the count of draws said to differ where it is the same under both carries", "turn = [r for r, one, other in cells_ if among(*one) != among(*other)]",
     "turn = [r for r, one, other in cells_ if among(*one) == among(*other)]", "c_words", "words"),
    ("Table 10's note: the distances where the list's value equals a draw's given as those where it does not", "if one[0] in one[1] or other[0] in other[1]]",
     "if one[0] not in one[1] or other[0] not in other[1]]", "c_words", "words"),
    ("Limits: the list's place among the draws said to change under the second carry", "\"the list's place among the draws changes at one distance or more. \" if turn2 else",
     "\"the list's place among the draws changes at one distance or more. \" if not turn2 else", "c_words", "words"),
    ("Limits: the second carry's confirmed waters given as the first's", "it confirms {C2['list']['points']:,} new waters where the first confirms", "it confirms {Z['confirmed']:,} new waters where the first confirms",
     "c_words", "words"),
    ("the last section: the lines that count the key after2 again named one too high", "f\"Lines {at['c_levels']} to {at['c_carry2']} make", "f\"Lines {at['c_levels'] + 1} to {at['c_carry2']} make", "c_words", "words"),
    ("the last section: the list of the clauses no copy aims at left out", '    o += ["", "Clauses that no broken copy aims at:", ""] + [f"- {x}" for x in NO_AIM]\n', "", "c_words", "words"),
)


def plus(*path, by=1):
    """a change of one stored count"""
    def change(J):
        for k in path[:-1]:
            J = J[k]
        J[path[-1]] = J[path[-1]] + by
    return change


def put(*path, value):
    def change(J):
        for k in path[:-1]:
            J = J[k]
        J[path[-1]] = value(J[path[-1]]) if callable(value) else value
    return change


def remade(F, change, again=True):
    """a stored count changed and every file made again from it, the verdicts too (again): only a recount can notice"""
    O = parse_out(F)
    change(O["J"])
    if again:
        O["J"]["expectations"] = expectations(O["J"])
    return files(O["J"], O)


def typed(F, f, old, new):
    """a text of one file typed over, once"""
    if old not in F[f]:
        raise ValueError(f"{old[:50]!r} is not in {f}")
    return {**F, f: F[f].replace(old, new, 1)}


def bump(F, f, pattern, by=1):
    """the whole number that the pattern's group finds first in one file, typed over"""
    m = re.search(pattern, F[f], re.M)
    if not m:
        raise ValueError(f"nothing in {f} matches {pattern}")
    v = int(m.group(1).replace(",", "")) + by
    return {**F, f: F[f][:m.start(1)] + (f"{v:,}" if "," in m.group(1) else str(v)) + F[f][m.end(1):]}


def reword(F, f, pattern, words):
    """the word that the pattern's group finds first replaced by the next of `words`"""
    m = re.search(pattern, F[f], re.M)
    if not m:
        raise ValueError(f"nothing in {f} matches {pattern}")
    return {**F, f: F[f][:m.start(1)] + words[(words.index(m.group(1)) + 1) % len(words)] + F[f][m.end(1):]}


def cell(F, f, row, col, value, page=True):
    """one cell of a table changed; page: the page made again from the rows"""
    G = {**F, f: WH.edit_csv(F[f], row, col, value)}
    return {**G, "bridges.md": render(json.loads(G["bridges.json"]), parse_out(G))} if page else G


def rows_of(F, f, change):
    """the lines of one file put in another order, or some of them changed or dropped"""
    return {**F, f: "\n".join(change(F[f].split("\n")))}


def atom(F, pick, change, t="7R44"):
    """the first atom of the viewer file that `pick` takes, changed (or dropped: change gives nothing)"""
    f = f"bridges_{t}.pdb"
    L = F[f].split("\n")
    i = next(k for k, ln in enumerate(L) if ln.startswith("HETATM") and pick(ln))
    return {**F, f: "\n".join(L[:i] + [x for x in [change(L[i])] if x] + L[i + 1:])}


def other_water(X_, row):
    """rank:tier:confirmed of the first new water of the list that is not on the way of this row"""
    on = {int(tk.split(":")[0]) for tk in row["list_waters_on_a_way"].split()}
    k = next(k for k in sorted(X_["Q"]["tier_of"]) if k not in on)
    return f"{k}:{X_['Q']['tier_of'][k]}:{X_['Q']['conf_of'][k]}"


def longer_way(X_, row):
    """the way of a row with one more water of the list on it, in the order of the ranks"""
    tk = row["list_waters_on_a_way"].split() + [other_water(X_, row)]
    return " ".join(sorted(tk, key=lambda x: int(x.split(":")[0])))


def whole_cluster(F):
    """clusters.csv with one more cluster closed whole by all new waters: the first cluster of which they close no break gets all its breaks. The page is left as it was:
    the script's page writer stops on rows that do not give the stored counts of the clusters"""
    rows = parse_out(F)["clusters"]
    i = next(k for k, r in enumerate(rows) if int(r["closed_by_list"]) == 0)
    return cell(F, "clusters.csv", i, "closed_by_list", rows[i]["breaks"], page=False)


def carry_off(X_, shift):
    """the copy for the carry clause of line 5. The whole analysis is run with the map page's carry moved: every point is carried from a place `shift` A beside its own. The
    check's confirmed rows are counted again with the same moved carry, by the second implementation, so that the stored counts and the recount agree and only the carry clause
    (the states the carry gave, against the check's own carry) can notice. Returns the files of that run and what the line is handed with them"""
    S, Q, a = X_["S"], X_["Q"], X_["a"]
    plain, off = getattr(S["carry"], "plain", S["carry"]), np.array([shift, 0.0, 0.0])
    moved = lambda q: plain(np.asarray(q, float).reshape(-1, 3) + off)   # noqa: E731
    kept = {}
    J, tables = compute(a, X_["D"], {**S, "carry": moved}, gates=False, kept=kept)
    N, like = Q["N"], []
    for q in Q["draws"][ALL2]:
        c = q[moved(q)[0] == 0]
        like.append({"points": int(len(c)), **N.tally(N.groups(N.links(c)), Q["TP"], Q["RP"])})
    return files(J, tables), {"kept": kept, "Q": {**Q, "G": {**Q["G"], "confirmed_only": {"list": Q["G"]["confirmed_only"]["list"], "like": like}}}}


WITH_WAY = lambda rows: next(i for i, r in enumerate(rows) if r["list_waters_on_a_way"])  # noqa: E731  the first pair with a way of list waters
FLIP = lambda v: HOLDS[v != HOLDS[True]]  # noqa: E731
PML, PDB, MD = "bridges_7R44.pml", "bridges_7R44.pdb", "bridges.md"
# (a) edits of the stored files: (what is broken, the line that must fail, the copy from the files as run writes them and the check's inputs)
EDITS = (
    ("a group count changed in bridges.json, every file made again", "c_inputs", lambda F, X_: remade(F, plus("groups", "groups"))),
    ("the seed changed in bridges.json, every file made again", "c_inputs", lambda F, X_: remade(F, plus("seed"))),
    ("the stream of a set's like draws changed in the settings, every file made again", "c_inputs", lambda F, X_: remade(F, plus("settings", "tags", ALL2))),
    ("the number of confirmed new waters changed in bridges.json, every file made again", "c_inputs", lambda F, X_: remade(F, plus("sizes", "confirmed"))),
    ("the title of 7R44 replaced by 9SMI's, every file made again", "c_inputs", lambda F, X_: remade(F, lambda J: J["titles"].update({J["target"]: J["titles"][J["ref"]]}))),
    ("the link distance changed in the settings, every file made again", "c_inputs", lambda F, X_: remade(F, put("settings", "link", value=3.4))),
    ("the target pairs changed in bridges.json, every file made again", "c_target", lambda F, X_: remade(F, plus("targets", "pairs"))),
    ("the number of W9 waters changed in bridges.json, every file made again", "c_target", lambda F, X_: remade(F, plus("sizes", "W9"))),
    ("a draw's count of one subunit changed in bridges.json, every file made again", "c_target", lambda F, X_: remade(F, lambda J: J["targets"]["by_subunit"]["ND4"]["like"].__setitem__(0, J["targets"]["by_subunit"]["ND4"]["like"][0] + 1))),
    ("the core groups of 9SMI's own model changed in bridges.json, every file made again", "c_target", lambda F, X_: remade(F, plus("networks", "9SMI, its own model", "core groups"))),
    ("the breaks closed by all new waters changed in bridges.json, every file and verdict made again", "c_sets", lambda F, X_: remade(F, plus("sets", ALL2, "list", "breaks closed"))),
    ("the merges of tiers A and B changed in bridges.json, every file and verdict made again", "c_sets", lambda F, X_: remade(F, plus("sets", AB2, "list", "all merges"))),
    ("the breaks closed by one like draw changed in bridges.json, every file and verdict made again", "c_draws", lambda F, X_: remade(F, lambda J: plus("breaks closed")(J["sets"][ALL2]["like"][7]))),
    ("the places one draw left empty changed in bridges.json, every file made again", "c_draws", lambda F, X_: remade(F, lambda J: plus(3)(J["sets"][CONF2]["places_left_empty"]))),
    ("the control's level changed in bridges.json, every file made again", "c_draws", lambda F, X_: remade(F, lambda J: plus(0)(J["control"]["breaks closed"]))),
    ("the confirmed points of one like draw changed in bridges.json, every file and verdict made again", "c_confirmed", lambda F, X_: remade(F, lambda J: plus("points")(J["confirmed_only"]["like"][4]))),
    ("the breaks closed by one draw's confirmed points changed in bridges.json, every file and verdict made again", "c_confirmed", lambda F, X_: remade(F, lambda J: plus("breaks closed")(J["confirmed_only"]["like"][2]))),
    ("the breaks closed by one random set changed in bridges.json, every file made again", "c_choice", lambda F, X_: remade(F, lambda J: plus(10)(J["choice"]["random sets"]["breaks closed"]))),
    ("one found water moved from joining to needed in bridges.json, every file and verdict made again", "c_choice", lambda F, X_: remade(F, lambda J: (plus(0)(J["classes"]["found"]), plus(1, by=-1)(J["classes"]["found"])))),
    ("the breaks closed by the found waters changed in bridges.json, every file and verdict made again", "c_choice", lambda F, X_: remade(F, plus("choice", "breaks closed by the found waters"))),
    ("the mean of the random sets changed in bridges.json, every file made again", "c_choice", lambda F, X_: remade(F, plus("choice", "random sets", "mean", by=0.5))),
    ("the residues in large groups with all new waters changed in bridges.json, every file made again", "c_large", lambda F, X_: remade(F, plus("sets", ALL2, "list", LARGE2))),
    ("one bin of one like draw changed in bridges.json, every file made again", "c_large", lambda F, X_: remade(F, lambda J: plus(2)(J["along"]["like"][5]))),
    ("the bins shifted by 20 A in bridges.json, every file made again", "c_large", lambda F, X_: remade(F, put("along", "from", value=lambda v: [x + 20.0 for x in v]))),
    ("the verdict of E2 turned over in bridges.json, every file made again", "c_expect", lambda F, X_: remade(F, lambda J: put("verdict", value=FLIP)(J["expectations"]["E2"]["parts"][0]), again=False)),
    ("the forecast of E1 written stricter in bridges.json, every file made again", "c_expect", lambda F, X_: remade(F, lambda J: put("forecast", value="inside the draws' range")(J["expectations"]["E1"]["parts"][0]), again=False)),
    ("the size forecast widened in bridges.json, every file made again", "c_expect", lambda F, X_: remade(F, put("expectations", "size", "about", value="all new waters close 20-40 of the 68 breaks"), again=False)),
    ("the points between the two shares of E4 changed in bridges.json, every file made again", "c_expect", lambda F, X_: remade(F, lambda J: plus("points", by=1.0)(J["expectations"]["E4"]["parts"][1]), again=False)),
    ("the verdict word of E2 typed over on the page", "c_expect", lambda F, X_: reword(F, MD, r"^\| E2 \|.*\| (holds|does not hold) \|$", [HOLDS[True], HOLDS[False]])),
    ("the forecast of E3's rate typed over on the page", "c_expect", lambda F, X_: typed(F, MD, "| breaks closed per 100 confirmed points | not above every draw |", "| breaks closed per 100 confirmed points | above every draw |")),
    ("the number of list waters on the ways changed in bridges.json, every file made again", "c_pairs", lambda F, X_: remade(F, plus("ways", "list waters on the ways"))),
    ("pairs.csv: the like draws that close a pair, one more (the page made again)", "c_pairs", lambda F, X_: cell(F, "pairs.csv", 0, "like_draws_that_close_it", lambda v: str(int(v) + 1))),
    ("pairs.csv: the fewest 9SMI waters of a pair, one more (the page made again)", "c_pairs", lambda F, X_: cell(F, "pairs.csv", 0, "fewest_9SMI_waters", lambda v: str(int(v) + 1))),
    ("pairs.csv: a pair's residues changed (the page made again)", "c_pairs", lambda F, X_: cell(F, "pairs.csv", 3, "residues_a", lambda v: v.replace("GLU", "ASP", 1) if "GLU" in v else v + " ND1:GLU1")),
    ("pairs.csv: the way of a pair named with another water of the list", "c_pairs", lambda F, X_: cell(F, "pairs.csv", WITH_WAY, "list_waters_on_a_way", lambda v: other_water(X_, {"list_waters_on_a_way": v}))),
    ("pairs.csv: a way with one more water of the list than needed", "c_pairs", lambda F, X_: cell(F, "pairs.csv", WITH_WAY, "list_waters_on_a_way", lambda v: longer_way(X_, {"list_waters_on_a_way": v}))),
    ("pairs.csv: the confirmed flag of a water on a way turned over", "c_pairs", lambda F, X_: cell(F, "pairs.csv", WITH_WAY, "list_waters_on_a_way", lambda v: v[:-1] + str(1 - int(v[-1])))),
    ("pairs.csv: closed by the confirmed waters turned over in one row (the page made again)", "c_pairs", lambda F, X_: cell(F, "pairs.csv", 5, "closed_by_confirmed", lambda v: str(1 - int(v)))),
    ("pairs.csv: two rows exchanged", "c_pairs", lambda F, X_: rows_of(F, "pairs.csv", lambda L: [L[0], L[2], L[1]] + L[3:])),
    ("pairs.csv: a row dropped", "c_pairs", lambda F, X_: rows_of(F, "pairs.csv", lambda L: L[:10] + L[11:])),
    ("clusters.csv: the upper end of a cluster changed (the page made again)", "c_clusters", lambda F, X_: cell(F, "clusters.csv", 3, "axis_max", lambda v: f"{float(v) + 3.0:.1f}")),
    ("clusters.csv: a subunit added to a cluster (the page made again)", "c_clusters", lambda F, X_: cell(F, "clusters.csv", 0, "subunits", lambda v: "ND4L" if v == "ND6" else "ND6" if v == "ND4L" else v + " ND4L")),
    ("clusters.csv: the breaks all new waters close in one cluster, one more (the page made again)", "c_clusters", lambda F, X_: cell(F, "clusters.csv", lambda rows: next(i for i, r in enumerate(rows) if 1 <= int(r["closed_by_list"]) < int(r["breaks"]) - 1), "closed_by_list", lambda v: str(int(v) + 1))),
    ("clusters.csv: a residue of a cluster renamed (the page made again)", "c_clusters", lambda F, X_: cell(F, "clusters.csv", 5, "core_residues", lambda v: v.replace(":", ":X", 1))),
    ("clusters.csv: the like points' mean of one cluster changed (the page made again)", "c_clusters", lambda F, X_: cell(F, "clusters.csv", 7, "like_mean", lambda v: f"{float(v) + 0.5:.2f}")),
    ("clusters.csv: the W9 waters of a cluster, one more (the page made again)", "c_clusters", lambda F, X_: cell(F, "clusters.csv", 1, "waters_9SMI", lambda v: str(int(v) + 1))),
    ("the largest cluster's number changed in bridges.json, every file made again", "c_clusters", lambda F, X_: remade(F, plus("example_cluster"))),
    ("a number typed over in the lead paragraph", "c_words", lambda F, X_: bump(F, MD, r"clusters: (\d+) breaks closed")),
    ("a word of the three typed over in the short answer", "c_words", lambda F, X_: reword(F, MD, r"^- \*\*All .*?(above every draw|below every draw|inside the draws' range)", list(SIDE_W))),
    ("a number typed over in the definitions", "c_words", lambda F, X_: bump(F, MD, r"\(([\d,]+) groups; ")),
    ("a cell of Table 1 typed over", "c_words", lambda F, X_: bump(F, MD, r"^\| 7R44 \| ([\d,]+) deposited")),
    ("a cell of the table by subunit typed over", "c_words", lambda F, X_: bump(F, MD, r"^\| ND4 \| (\d+) \|")),
    ("a cell of Table 2 typed over", "c_words", lambda F, X_: bump(F, MD, r"^\| pairs of core groups joined \| ([\d,]+) \|")),
    ("a cell of Table 3 typed over", "c_words", lambda F, X_: bump(F, MD, r"^\| confirmed points \| ([\d,]+) \|")),
    ("a cell of Table 4 typed over", "c_words", lambda F, X_: bump(F, MD, r"^\| needed \| ([\d,]+) \|")),
    ("a cell of Table 5 typed over", "c_words", lambda F, X_: bump(F, MD, r"^\| 7R44 with W9 \| ([\d,]+) of")),
    ("a cell of the bins typed over", "c_words", lambda F, X_: bump(F, MD, r"^\| 7R44 with all new waters \| (\d+) of")),
    ("a column label typed over", "c_words", lambda F, X_: typed(F, MD, "| subunit | core groups |", "| subunit | groups |")),
    ("a number typed over in the limits", "c_words", lambda F, X_: bump(F, MD, r"breaks, the list (\d+)\. Of the")),
    ("a sentence of the limits deleted", "c_words", lambda F, X_: typed(F, MD, " The models have no hydrogens, so a link is not a proven hydrogen bond.", "")),
    ("a sentence added to the limits", "c_words", lambda F, X_: typed(F, MD, "So a break closed by the list does not show that the water is there. Like points are another dense",
                                                                        "So a break closed by the list does not show that the water is there. The breaks the list closes are real. Like points are another dense")),
    ("two rows of Table 6 exchanged on the page", "c_words", lambda F, X_: {**F, MD: re.sub(r"^(\| 1 \|.*)\n(\| 2 \|.*)$", r"\2\n\1", F[MD], count=1, flags=re.M)}),
    ("the sentence on the review deleted from the last section", "c_words", lambda F, X_: typed(F, MD, REVIEW2, "")),
    ("the number of broken copies typed over in the last section", "c_words", lambda F, X_: bump(F, MD, r"makes (\d+) broken copies")),
    ("a cell of Table 6 typed over on the page", "c_page", lambda F, X_: bump(F, MD, r"^\| all \| \| \| (\d+) \|")),
    ("a cell of clusters.csv changed, the page left as it was", "c_page", lambda F, X_: cell(F, "clusters.csv", 4, "closed_by_confirmed", lambda v: str(int(v) + 1), page=False)),
    ("a line of what is not covered deleted from the last section", "c_page", lambda F, X_: typed(F, MD, "- " + NOT_COVERED[0] + "\n", "")),
    ("a sentence added to the last section: the check called reviewed", "c_page", lambda F, X_: typed(F, MD, REVIEW2, REVIEW2 + " A reviewer found no error.")),
    ("a remark of the viewer file typed over", "c_page", lambda F, X_: typed(F, PDB, "B = cluster number of clusters.csv", "B = number of the pair in pairs.csv")),
    ("the number of needed W9 waters of the viewer changed in bridges.json, every file made again", "c_viewer", lambda F, X_: remade(F, plus("viewer", "1"))),
    ("a water of the viewer file moved 1 A", "c_viewer", lambda F, X_: atom(F, lambda ln: True, lambda ln: ln[:30] + f"{float(ln[30:38]) + 1.0:8.3f}" + ln[38:])),
    ("a water of the list moved from the confirmed chain to the other", "c_viewer", lambda F, X_: atom(F, lambda ln: ln[21] == "3", lambda ln: ln[:21] + "4" + ln[22:])),
    ("a water dropped from the viewer file", "c_viewer", lambda F, X_: atom(F, lambda ln: ln[21] == "2", lambda ln: "")),
    ("the cluster number of a water changed in the viewer file", "c_viewer", lambda F, X_: atom(F, lambda ln: ln[21] == "1", lambda ln: ln[:60] + f"{float(ln[60:66]) + 1.0:6.2f}" + ln[66:])),
    ("the score of a list water changed in the viewer file", "c_viewer", lambda F, X_: atom(F, lambda ln: ln[21] == "4", lambda ln: ln[:54] + f"{(float(ln[54:60]) + 0.5) % 1.0:6.2f}" + ln[60:])),
    ("two waters of the viewer file exchange their positions", "c_viewer", lambda F, X_: rows_of(F, PDB, lambda L: (lambda i: L[:i] + [L[i][:30] + L[i + 1][30:54] + L[i][54:], L[i + 1][:30] + L[i][30:54] + L[i + 1][54:]] + L[i + 2:])(
        next(k for k, ln in enumerate(L) if ln.startswith("HETATM"))))),
    ("a water of the viewer file renumbered", "c_viewer", lambda F, X_: atom(F, lambda ln: ln[21] == "2", lambda ln: ln[:22] + f"{int(ln[22:26]) + 1:4d}" + ln[26:])),
    ("a line added to the viewer script that hides chain 4", "c_viewer", lambda F, X_: typed(F, PML, "\nzoom bridges\n", "\nhide spheres, bridges and chain 4\nzoom bridges\n")),
    ("the legend of chain 3 given the colour of chain 4 in the viewer script", "c_viewer", lambda F, X_: typed(F, PML, "# 3 (orange) =", "# 3 (yellow) =")),
    ("the legend texts of chains 1 and 2 exchanged in the viewer script", "c_viewer",
     lambda F, X_: {**F, PML: re.sub(r"^# 1 \((\w+)\) = (.*)\n# 2 \((\w+)\) = (.*)$", r"# 1 (\1) = \4\n# 2 (\3) = \2", F[PML], count=1, flags=re.M)}),
    ("the colour command of chain 1 changed in the viewer script", "c_viewer", lambda F, X_: typed(F, PML, "color magenta, bridges and chain 1", "color cyan, bridges and chain 1")),
    ("the remark of chain 4 changed in the viewer file", "c_viewer", lambda F, X_: typed(F, PDB, "between two core groups, not confirmed.", "between two core groups, confirmed in 9SMI.")),
    ("the core selected without one of its chains in the viewer script", "c_viewer", lambda F, X_: {**F, PML: re.sub(r"^(select arm_core, deposited and chain .*)\+\w+$", r"\1", F[PML], count=1, flags=re.M)}),
    ("the example of the viewer script pointed at another cluster", "c_viewer", lambda F, X_: {**F, PML: re.sub(r"number (\d+):", lambda m: f"number {int(m.group(1)) + 1}:", F[PML], count=1)}),
    ("the viewer script loads the file under another name", "c_viewer", lambda F, X_: typed(F, PML, "load bridges_7R44.pdb, bridges", "load bridges_7R44.pdb, waters")),
    ("a count changed and every file made again from it: the folder is not what the inputs give", "c_fresh", lambda F, X_: remade(F, plus("axis", "length", by=0.1))),
    ("another results folder changed since the last commit (the copy hands the line a made-up status text: it tests the reading of the status, not the call to git)", "c_others",
     lambda F, X_: (F, {"git_status": " M water_ab/results_cionly/where/where.md\n"})),
    # what the fix round added: a count under each part of the key "after" changed and every file made again from it
    ("the number of further draws changed in the settings of the additions, every file made again", "c_distances", lambda F, X_: remade(F, plus("after", "settings", "further draws"))),
    ("the stream of the second stricter control changed in the settings of the additions, every file made again", "c_distances", lambda F, X_: remade(F, plus("after", "settings", "away tags", AWAY2[1]))),
    ("the commit of the first run changed in bridges.json, every file made again", "c_distances", lambda F, X_: remade(F, put("after", "settings", "first run", value="491a1cc"))),
    ("the core groups at 3.2 A changed in bridges.json, every file made again", "c_distances", lambda F, X_: remade(F, plus("after", "distances", "3.2", "core groups"))),
    ("the breaks 9SMI closes at 3.8 A changed in bridges.json, every file made again", "c_distances", lambda F, X_: remade(F, plus("after", "distances", "3.8", "targets", "breaks"))),
    ("the cavity waters' breaks at 3.8 A changed in bridges.json, every file made again", "c_distances", lambda F, X_: remade(F, plus("after", "distances", "3.8", "targets", "cavity waters alone", "breaks"))),
    ("the breaks closed by all new waters at 3.2 A changed in bridges.json, every file made again", "c_distances", lambda F, X_: remade(F, plus("after", "distances", "3.2", "sets", ALL2, "list", "breaks closed"))),
    ("the merges of one like draw of tiers A and B at 3.8 A changed in bridges.json, every file made again", "c_distances", lambda F, X_: remade(F, lambda J: plus("all merges")(J["after"]["distances"]["3.8"]["sets"][AB2]["like"][6]))),
    ("the breaks closed by one draw's confirmed points at 3.2 A changed in bridges.json, every file made again", "c_distances",
     lambda F, X_: remade(F, lambda J: plus("breaks closed")(J["after"]["distances"]["3.2"]["confirmed_only"]["like"][3]))),
    ("the breaks closed by one random set at 3.8 A changed in bridges.json, every file made again", "c_distances", lambda F, X_: remade(F, lambda J: plus(10)(J["after"]["distances"]["3.8"]["choice"]["random sets"]["breaks closed"]))),
    ("the breaks closed by the found waters at 3.2 A changed in bridges.json, every file made again", "c_distances", lambda F, X_: remade(F, plus("after", "distances", "3.2", "choice", "breaks closed by the found waters"))),
    ("the highest percentile of the random sets at 3.2 A changed in bridges.json, every file made again", "c_distances",
     lambda F, X_: remade(F, plus("after", "distances", "3.2", "choice", "random sets", "highest percentile", by=1.0))),
    ("a count of the 3.5 A column of Table 7 changed in bridges.json (no longer the count of Table 2), every file made again", "c_distances",
     lambda F, X_: remade(F, lambda J: plus("all merges")(J["after"]["distances"]["3.5"]["sets"][AB2]["like"][0]))),
    ("the breaks closed by one further draw at 3.2 A changed in bridges.json, every file made again", "c_further", lambda F, X_: remade(F, lambda J: plus("breaks closed")(J["after"]["distances"]["3.2"]["further"][17]))),
    ("the merges of one further draw at 3.5 A changed in bridges.json, every file made again", "c_further", lambda F, X_: remade(F, lambda J: plus("all merges")(J["after"]["distances"]["3.5"]["further"][99]))),
    ("the places one further draw left empty changed in bridges.json, every file made again", "c_further", lambda F, X_: remade(F, lambda J: plus(5)(J["after"]["further"]["places_left_empty"]))),
    ("one further draw dropped at 3.8 A in bridges.json, every file made again", "c_further", lambda F, X_: remade(F, lambda J: J["after"]["distances"]["3.8"]["further"].pop())),
    ("the like points of one draw on a new water changed in bridges.json, every file made again", "c_overlap", lambda F, X_: remade(F, lambda J: plus("on a new water")(J["after"]["overlap"]["like"][0]))),
    ("the like points of one draw nearer than the spacing to a new water changed in bridges.json, every file made again", "c_overlap",
     lambda F, X_: remade(F, lambda J: plus("nearer than the spacing to a new water")(J["after"]["overlap"]["like"][3]))),
    ("the like points of one draw on a W9 water changed in bridges.json, every file made again", "c_overlap", lambda F, X_: remade(F, lambda J: plus("on a W9 water")(J["after"]["overlap"]["like"][9]))),
    ("the list's new waters on a W9 water changed in bridges.json, every file made again", "c_overlap", lambda F, X_: remade(F, plus("after", "overlap", "new waters on a W9 water"))),
    ("the confirmed points of one draw on a confirmed new water changed in bridges.json, every file made again", "c_overlap",
     lambda F, X_: remade(F, lambda J: plus("on a confirmed new water")(J["after"]["overlap"]["confirmed points of the like draws"][12]))),
    ("the links between two new waters of the list changed in bridges.json, every file made again", "c_overlap", lambda F, X_: remade(F, plus("after", "links", ALL2, "list", "links between points"))),
    ("the points of one like draw of tiers A and B linked to a core group changed in bridges.json, every file made again", "c_overlap",
     lambda F, X_: remade(F, lambda J: plus("points linked to a core group")(J["after"]["links"][AB2]["like"][5]))),
    ("the eligible points of the first stricter control changed in bridges.json, every file made again", "c_controls", lambda F, X_: remade(F, plus("after", "controls", AWAY2[0], "eligible points"))),
    ("the breaks closed by one draw of the second stricter control changed in bridges.json, every file made again", "c_controls",
     lambda F, X_: remade(F, lambda J: plus("breaks closed")(J["after"]["controls"][AWAY2[1]]["like"][8]))),
    ("the places one draw of a stricter control left empty changed in bridges.json, every file made again", "c_controls", lambda F, X_: remade(F, lambda J: plus(2)(J["after"]["controls"][AWAY2[0]]["places_left_empty"]))),
    ("the stream of a stricter control changed under its rows in bridges.json, every file made again", "c_controls", lambda F, X_: remade(F, plus("after", "controls", AWAY2[0], "tag"))),
    ("the W9 waters outside the cavities changed in bridges.json, every file made again", "c_reach", lambda F, X_: remade(F, plus("after", "reach", "W9 outside the cavities"))),
    ("the W9 waters nearer than the spacing to an atom changed in bridges.json, every file made again", "c_reach", lambda F, X_: remade(F, plus("after", "reach", "W9 nearer than the spacing to an atom"))),
    ("the needed W9 waters outside the cavities with a water of the list on them changed in bridges.json, every file made again", "c_reach", lambda F, X_: remade(F, plus("after", "reach", "needed, with a water of the list on it"))),
    ("the new waters nearer than the spacing to an atom changed in bridges.json, every file made again", "c_reach", lambda F, X_: remade(F, plus("after", "reach", "new waters nearer than the spacing to an atom"))),
    ("the waters of the list that find a cavity water and are not new changed in bridges.json, every file made again", "c_reach", lambda F, X_: remade(F, plus("after", "found", "waters of the list that find them, not new"))),
    ("the waters kept under the first other rule for W9 changed in bridges.json, every file made again", "c_reach", lambda F, X_: remade(F, lambda J: plus("waters")(J["after"]["w9 rules"][0]))),
    ("the second other rule for W9 said to change the target pairs in bridges.json, every file made again", "c_reach", lambda F, X_: remade(F, lambda J: put("same pairs", value=False)(J["after"]["w9 rules"][1]))),
    ("the core residues in groups of 3 or more with all new waters changed in bridges.json, every file made again", "c_sizes", lambda F, X_: remade(F, lambda J: plus(0)(J["after"]["large"]["sets"][ALL2]["list"]))),
    ("the core residues in groups of 10 or more of the model changed in bridges.json, every file made again", "c_sizes", lambda F, X_: remade(F, lambda J: plus(5)(J["after"]["large"]["model"]))),
    ("one like draw of the confirmed new waters at 8 or more changed in bridges.json, every file made again", "c_sizes", lambda F, X_: remade(F, lambda J: plus(4)(J["after"]["large"]["sets"][CONF2]["like"][11]))),
    ("the sizes of a large group changed in bridges.json (2 for 3), every file made again", "c_sizes", lambda F, X_: remade(F, lambda J: plus(0, by=-1)(J["after"]["large"]["sizes"]))),
    ("the clusters one like draw closes whole changed in bridges.json, every file made again", "c_sizes", lambda F, X_: remade(F, lambda J: plus(4)(J["after"]["clusters"]["every break closed"]["like"]))),
    ("the clusters of which one like draw closes no break changed in bridges.json, every file made again", "c_sizes", lambda F, X_: remade(F, lambda J: plus(15)(J["after"]["clusters"]["no break closed"]["like"]))),
    ("the list's waters on the way of a target pair changed in bridges.json, every file made again", "c_ways", lambda F, X_: remade(F, plus("after", "on ways", "target pairs", "waters"))),
    ("the confirmed waters only on other ways changed in bridges.json, every file made again", "c_ways", lambda F, X_: remade(F, plus("after", "on ways", "other pairs only", "confirmed"))),
    ("the target pairs that one 9SMI water joins changed in bridges.json, every file made again", "c_ways", lambda F, X_: remade(F, plus("after", "by fewest", "1", "pairs"))),
    ("the pairs of five or more waters closed by all new waters changed in bridges.json, every file made again", "c_ways", lambda F, X_: remade(F, plus("after", "by fewest", "5 or more", "closed by all new waters"))),
    ("the like draws that close the pairs of 3 or 4 waters changed in bridges.json, every file made again", "c_ways", lambda F, X_: remade(F, plus("after", "by fewest", "3 or 4", "closed, summed over the like draws"))),
    ("pairs.csv: a target pair of one 9SMI water written as a pair of five (the page made again)", "c_ways",
     lambda F, X_: cell(F, "pairs.csv", lambda rows: next(i for i, r in enumerate(rows) if r["in_9SMI"] == "1" and r["fewest_9SMI_waters"] == "1"), "fewest_9SMI_waters", "5")),
    ("pairs.csv: a pair that 9SMI does not join marked as a target pair (the page made again)", "c_ways",
     lambda F, X_: cell(F, "pairs.csv", lambda rows: next(i for i, r in enumerate(rows) if r["in_9SMI"] == "0" and r["list_waters_on_a_way"]), "in_9SMI", "1")),
    ("a count of the first run changed in bridges.json and every file made again (the page says no count of the first run was changed)", "c_first", lambda F, X_: remade(F, plus("groups", "deposited waters"))),
    ("a cell of pairs.csv changed (the page made again): no longer the first run's file", "c_first", lambda F, X_: cell(F, "pairs.csv", 1, "closed_by_confirmed", lambda v: str(1 - int(v)))),
    ("a count of the first run stored under another name in bridges.json, every file left as it was", "c_first",
     lambda F, X_: {**F, "bridges.json": F["bridges.json"].replace('"waters of the list that find them":', '"list waters that find them":', 1)}),
    # the page: a cell of each new table, each reworded sentence that carries a number
    ("a cell of Table 7 typed over", "c_words", lambda F, X_: bump(F, MD, r"^\| core groups \| (\d+) \|")),
    ("a count of further draws typed over in Table 7", "c_words", lambda F, X_: bump(F, MD, r"^\| of 100 further draws: close more breaks than all new waters, as many, fewer \| (\d+),")),
    ("a count of draws typed over in Table 7 (above k of 20)", "c_words", lambda F, X_: bump(F, MD, r"^\| tiers A and B: breaks closed \|.*?\(above (\d+) of 20")),
    ("a share typed over in Table 8", "c_words", lambda F, X_: bump(F, MD, r"^\| within 1 A of a W9 water \| (\d+)\.")),
    ("a cell of the stricter controls typed over in Table 8", "c_words", lambda F, X_: bump(F, MD, r"^\| like points more than 1 A from every new water of the list \| ([\d,]+) \|")),
    ("a cell of the links typed over in Table 8", "c_words", lambda F, X_: bump(F, MD, r"^\| points with a link to a core group \| ([\d,]+) \|")),
    ("a cell of Table 9 typed over", "c_words", lambda F, X_: bump(F, MD, r"^\| 3 or 4 \| (\d+) \|")),
    ("a share of Table 9 typed over", "c_words", lambda F, X_: bump(F, MD, r"^\| all \| \d+ \| \d+ of \d+ \([\d.]+%\) \| (\d+)\.")),
    ("a cell of the second table of Table 5 typed over", "c_words", lambda F, X_: bump(F, MD, r"^\| 8 or more \| (\d+) \|")),
    ("a count of draws typed over in Table 2 (above k of 20)", "c_words", lambda F, X_: bump(F, MD, r"^\| pairs of core groups joined \|.*?above (\d+) of 20")),
    ("a count of draws typed over in the table by subunit", "c_words", lambda F, X_: bump(F, MD, r"^\| ND5 \|.*\| above (\d+) of 20")),
    ("the lead: the further draws that reach the list's precision typed over", "c_words", lambda F, X_: bump(F, MD, r"reach the list's precision is (\d+) at")),
    ("the lead: the links between the list's waters typed over", "c_words", lambda F, X_: bump(F, MD, r"the list's waters have ([\d,]+) links")),
    ("the lead: the list's place among its draws replaced by a verdict word", "c_words",
     lambda F, X_: {**F, MD: (lambda t_: t_ if t_ != F[MD] else None)(re.sub(r"the list is above \d+ of the 20 draws and equal to \d+\.", "the list is inside the draws' range.", F[MD], count=1))}),
    ("the short answer: the breaks closed beyond the cavity waters' typed over", "c_words", lambda F, X_: bump(F, MD, r"Of those \d+ the list closes (\d+) and like points")),
    ("the short answer: a stricter control's mean typed over", "c_words", lambda F, X_: bump(F, MD, r"from every new water of the list close (\d+)\.")),
    ("the short answer: the further draws that close more breaks at 3.2 A typed over", "c_words", lambda F, X_: bump(F, MD, r"at 3\.2 A (\d+) close more breaks than the list")),
    ("Words: the like points within 1 A of a new water typed over", "c_words", lambda F, X_: bump(F, MD, r"not points without a water: (\d+)\.")),
    ("Words: the example of the rounding rule typed over", "c_words", lambda F, X_: typed(F, MD, "7.25 is printed as 7.3", "7.25 is printed as 7.2")),
    ("Table 1's sentence: the waters kept under another rule for W9 typed over", "c_words", lambda F, X_: bump(F, MD, r"from every deposited water \(([\d,]+) waters\)")),
    ("Table 4's note: the waters of the list that are not new typed over", "c_words", lambda F, X_: bump(F, MD, r"no random counterpart\. (\d+) of its")),
    ("Table 6's note: the clusters a like draw closes whole typed over", "c_words", lambda F, X_: bump(F, MD, r"a like draw closes every break of (\d+)\.")),
    ("Table 6's note: the waters on the way of a target pair typed over", "c_words", lambda F, X_: bump(F, MD, r"Of the \d+, (\d+) lie on the way of a target pair")),
    ("Table 7's note: the cells above every draw typed over", "c_words", lambda F, X_: bump(F, MD, r"The list lies above all 20 of its draws in (\d+) of the \d+ cells")),
    ("Table 9's note: the pairs of two waters or fewer that the list closes typed over", "c_words", lambda F, X_: bump(F, MD, r"or fewer can join, all new waters close (\d+) of")),
    ("the limits: the target pairs the list does not close that a draw closes typed over", "c_words", lambda F, X_: bump(F, MD, r"close, (\d+) are closed by at least one draw")),
    ("the limits: the W9 waters outside the cavity grid typed over", "c_words", lambda F, X_: bump(F, MD, r"of the ([\d,]+) W9 waters outside the cavity grid have")),
    ("the limits: the W9 waters closer than the spacing to an atom typed over", "c_words", lambda F, X_: bump(F, MD, r"\. (\d+) of the [\d,]+ W9 waters lie closer than")),
    ("the limits: the breaks 9SMI closes at 3.2 A typed over", "c_words", lambda F, X_: bump(F, MD, r"closes (\d+) breaks at 3\.2 A")),
    ("Changed after the first run: the commit typed over", "c_words", lambda F, X_: typed(F, MD, f"commit {FIRST2}. One independent review", "commit 491a1cc. One independent review")),
    ("Changed after the second review: the additions said to be reviewed", "c_words", lambda F, X_: typed(F, MD, REVIEW_PAGE, REVIEW_PAGE.replace("have not been", "have been"))),
    ("the last section: the additions and the self-check said to be reviewed", "c_words", lambda F, X_: typed(F, MD, REVIEW2, REVIEW2.replace("have not been", "have been"))),
    ("the last section: the sentence on the review moved up from the end", "c_words", lambda F, X_: typed(typed(F, MD, "\n\n" + REVIEW2, ""), MD, "Not covered by any line:", REVIEW2 + "\n\nNot covered by any line:")),
    ("a limit carried over deleted from the last section", "c_words", lambda F, X_: typed(F, MD, "- " + CARRIED[2] + "\n", "")),
    ("a shortcut of the run with broken copies deleted from the last section", "c_words", lambda F, X_: typed(F, MD, "- " + SHORTCUTS[1] + "\n", "")),
    ("the number of broken rules typed over in the last section", "c_words", lambda F, X_: bump(F, MD, r"(\d+) rules broken through switches")),
    ("a cell of Table 8 typed over on the page", "c_page", lambda F, X_: bump(F, MD, r"^\| links between two points of the set \(within 3\.5 A\) \| ([\d,]+) \|")),
    ("a cell of Table 9 typed over on the page", "c_page", lambda F, X_: bump(F, MD, r"^\| 5 or more \| (\d+) \| \d+ of ")),
    ("a count changed under the key after and every file made again from it: the folder is not what the inputs give", "c_fresh", lambda F, X_: remade(F, plus("after", "reach", "of them needed"))),
    # made after the second review
    ("a count under the key after changed in bridges.json and every file made again (the page says no count under after was changed)", "c_second", lambda F, X_: remade(F, plus("after", "reach", "W9 outside the cavities"))),
    ("a like draw's count under the key after changed in bridges.json and every file made again", "c_second", lambda F, X_: remade(F, lambda J: plus("on a W9 water")(J["after"]["overlap"]["like"][17]))),
    ("a key added to bridges.json after the key after2, every other file left as it was", "c_second", lambda F, X_: {**F, "bridges.json": json.dumps({**json.loads(F["bridges.json"]), "after3": {}}, indent=1) + "\n"}),
    ("the key after2 stored before the key after in bridges.json, every other file left as it was", "c_second",
     lambda F, X_: {**F, "bridges.json": json.dumps((lambda J: {**{k: v for k, v in J.items() if k != "after"}, "after": J["after"]})(json.loads(F["bridges.json"])), indent=1) + "\n"}),
    ("the eligible points within 1 A of a new water changed in bridges.json, every file made again", "c_levels", lambda F, X_: remade(F, plus("after2", "levels", "on a new water"))),
    ("the eligible points less than 2.4 A from a new water changed in bridges.json, every file made again", "c_levels", lambda F, X_: remade(F, plus("after2", "levels", "nearer than the spacing to a new water"))),
    ("the eligible points within 1 A of a W9 water changed in bridges.json, every file made again", "c_levels", lambda F, X_: remade(F, plus("after2", "levels", "on a W9 water"))),
    ("the number of eligible points changed under after2 in bridges.json, every file made again", "c_levels", lambda F, X_: remade(F, plus("after2", "levels", "eligible points"))),
    ("the points of one like draw at exactly 1 A from a new water changed in bridges.json, every file made again", "c_levels",
     lambda F, X_: remade(F, lambda J: plus("at the distance of a new water")(J["after2"]["ties"]["like"][3]))),
    ("the points of one like draw closer than 1 A to a new water changed in bridges.json, every file made again", "c_levels",
     lambda F, X_: remade(F, lambda J: plus("closer than the distance to a new water")(J["after2"]["ties"]["like"][7]))),
    ("the eligible points at exactly 1 A from a new water changed in bridges.json, every file made again", "c_levels", lambda F, X_: remade(F, plus("after2", "ties", "eligible points at the distance of a new water"))),
    ("the links of exactly 3.5 A between two new waters of the list changed in bridges.json, every file made again", "c_levels", lambda F, X_: remade(F, plus("after2", "ties", "links at the link distance", ALL2, "list"))),
    ("the links of exactly 3.5 A of one like draw of the confirmed new waters changed in bridges.json, every file made again", "c_levels",
     lambda F, X_: remade(F, lambda J: plus(5)(J["after2"]["ties"]["links at the link distance"][CONF2]["like"]))),
    ("the commit of the second review changed under after2 in bridges.json, every file made again", "c_levels", lambda F, X_: remade(F, put("after2", "settings", "second review", value="18078fd"))),
    ("the room of the second carry changed under after2 in bridges.json, every file made again", "c_levels", lambda F, X_: remade(F, put("after2", "settings", "second carry", "room", value=2.5))),
    ("a key added under after2 in bridges.json, every file made again", "c_levels", lambda F, X_: remade(F, lambda J: J["after2"].__setitem__("more", 1))),
    ("the pairs of one water that one like draw closes changed in bridges.json, every file made again", "c_draws9", lambda F, X_: remade(F, lambda J: plus(0)(J["after2"]["by fewest"]["1"]["closed by each like draw"]))),
    ("one pair of a like draw moved from the class of 2 waters to that of 3 or 4 in bridges.json (the draw's total the same), every file made again", "c_draws9",
     lambda F, X_: remade(F, lambda J: (plus(4, by=-1)(J["after2"]["by fewest"]["2"]["closed by each like draw"]), plus(4)(J["after2"]["by fewest"]["3 or 4"]["closed by each like draw"])))),
    ("the pairs of five or more waters that the last like draw closes changed in bridges.json, every file made again", "c_draws9",
     lambda F, X_: remade(F, lambda J: plus(19)(J["after2"]["by fewest"]["5 or more"]["closed by each like draw"]))),
    ("the new waters confirmed by both carries changed in bridges.json, every file made again", "c_carry2", lambda F, X_: remade(F, plus("after2", "second carry", "new waters confirmed by both carries"))),
    ("the new waters confirmed by the second carry only changed in bridges.json, every file made again", "c_carry2", lambda F, X_: remade(F, plus("after2", "second carry", "by the second carry only"))),
    ("the new waters confirmed by the first carry only changed in bridges.json, every file made again", "c_carry2", lambda F, X_: remade(F, plus("after2", "second carry", "by the first carry only"))),
    ("the confirmed points of one like draw under the second carry changed in bridges.json, every file made again", "c_carry2",
     lambda F, X_: remade(F, lambda J: plus("points")(J["after2"]["second carry"]["distances"]["3.5"]["like"][6]))),
    ("the breaks that the second carry's confirmed waters close at 3.8 A changed in bridges.json, every file made again", "c_carry2",
     lambda F, X_: remade(F, lambda J: plus("breaks closed")(J["after2"]["second carry"]["distances"]["3.8"]["list"]))),
    ("the breaks that one draw's confirmed points close at 3.2 A under the second carry changed in bridges.json, every file made again", "c_carry2",
     lambda F, X_: remade(F, lambda J: plus("breaks closed")(J["after2"]["second carry"]["distances"]["3.2"]["like"][11]))),
    ("the carry of the analysis moved: every like point carried from a place 0.5 A beside its own, the whole analysis run with it and the check's confirmed rows counted with the same carry "
     "(only the carry clause can notice)", "c_confirmed", lambda F, X_: carry_off(X_, 0.5)),
    ("the carry clause of line 2 handed W9 positions moved by 0.5 A (a made-up input: no file is changed; the clause's reading of the positions is tested, not the carry of xstruct.py)", "c_target",
     lambda F, X_: (F, {"Q": {**X_["Q"], "carry3": held_back(X_, X_["Q"]["ref_w9"], X_["Q"]["x9"] + np.array([0.5, 0.0, 0.0]))}})),
    ("a file of a results folder outside results_cionly changed since the last commit (the copy hands the line a made-up status text: it tests the reading of the status, not the call to git)", "c_others",
     lambda F, X_: (F, {"git_status": " M water_ab/results/summary.md\n"})),
    ("a folder beside this page's whose name starts like it changed since the last commit (a made-up status text)", "c_others",
     lambda F, X_: (F, {"git_status": "?? water_ab/results_cionly/bridges_old/bridges.md\n M water_ab/results_cionly/bridges/bridges.md\n"})),
    ("a file renamed out of another results folder into this page's since the last commit (a made-up status text)", "c_others",
     lambda F, X_: (F, {"git_status": "R  water_ab/results_cionly/where/where.md -> water_ab/results_cionly/bridges/where.md\n"})),
    ("the first table's count at size 5 of one like draw changed in bridges.json, every file made again (the second table left as it was: stored against stored)", "c_sizes",
     lambda F, X_: remade(F, lambda J: plus(LARGE2)(J["sets"][ALL2]["like"][3]))),
    ("clusters.csv: a cluster of which all new waters close no break written as closed whole (the page and the stored counts of the clusters left as they were: stored against stored)", "c_sizes",
     lambda F, X_: whole_cluster(F)),
    ("a cell of clusters.csv changed (the page made again): no longer the first run's file", "c_first", lambda F, X_: cell(F, "clusters.csv", 2, "closed_by_confirmed", lambda v: str(int(v) + 1))),
    ("a water of the viewer file moved 1 A: no longer the first run's file", "c_first", lambda F, X_: atom(F, lambda ln: True, lambda ln: ln[:30] + f"{float(ln[30:38]) + 1.0:8.3f}" + ln[38:])),
    ("a colour of the viewer script changed: no longer the first run's file", "c_first", lambda F, X_: typed(F, PML, f"color {COLOR['1']}, ", "color purple, ")),
    ("bridges.json written with another indentation (the counts and the order of the keys the same): not the form the script writes", "c_page",
     lambda F, X_: {**F, "bridges.json": json.dumps(json.loads(F["bridges.json"]), indent=2) + "\n"}),
    ("Table 8: a level among all eligible points typed over on the page", "c_words", lambda F, X_: bump(F, MD, r"^\| within 1 A of a new water of the list \| [^|]+ \| ([\d,]+) \(")),
    ("Table 8: the eligible points at exactly 1 A typed over on the page", "c_words", lambda F, X_: bump(F, MD, r"and ([\d,]+) of all eligible points\. Read as")),
    ("Table 8: the list's links of exactly 3.5 A typed over on the page", "c_words", lambda F, X_: bump(F, MD, r"^\| of these links, exactly 3\.5 A long [^|]+\| ([\d,]+) \|")),
    ("Table 9: how many draws all new waters are above typed over on the page", "c_words", lambda F, X_: bump(F, MD, r"^\| 5 or more \|.*\| above (\d+) of 20")),
    ("Table 10: the new waters the second carry confirms typed over on the page", "c_words", lambda F, X_: bump(F, MD, r"^\| new waters of the list that the carry confirms \| \d+ \| (\d+) \(")),
    ("Table 5's note: the chance level typed over on the page", "c_words", lambda F, X_: bump(F, MD, r"By chance about \d+\.(\d) of the 18 counts")),
    ("Words: the sentence on the two uses of *the list* deleted", "c_words", lambda F, X_: (lambda m: {**F, MD: F[MD][:m.start()] + F[MD][m.end():]})(re.search(r" \*The list\* stands for two things on this page\..*?new waters only\.", F[MD]))),
    ("Limits: *does not show* typed back to *weak evidence*", "c_words",
     lambda F, X_: typed(F, MD, "So a break closed by the list does not show that the water is there. Like points are another dense", "So a closed break is weak evidence that the water is there. Like points are another dense")),
    ("Table 8's note: *biased by construction* typed back in for what is not measured", "c_words",
     lambda F, X_: typed(F, MD, "How much of that difference the rule makes is not measured.", "The fourth row is biased against closing these breaks by construction.")),
    ("Table 8's note: *about as dense as the list* typed back in", "c_words", lambda F, X_: (lambda m: {**F, MD: F[MD][:m.start()] + "about as dense as the list. " + F[MD][m.end():]})(
        re.search(r"the same number of points in the same regions.*?third table below\)\. ", F[MD]))),
    ("Changed after the first run: the second review said not to have counted the additions", "c_words",
     lambda F, X_: typed(F, MD, "A second independent review then counted the additions of this round again", "No review counted the additions of this round again")),
    ("the last section: the number of copies that run the whole analysis typed over", "c_words", lambda F, X_: bump(F, MD, r"copies of changed code, (\d+) run the whole analysis")),
    ("the last section: the number of copies that take the unbroken run's counts typed over", "c_words", lambda F, X_: bump(F, MD, r"\. (\d+) take the counts of the unbroken run")),
    ("the last section: the number of copies that make no file typed over", "c_words", lambda F, X_: bump(F, MD, r"\. (\d+) make no file")),
    ("the last section: the lines that count the key after2 again typed over", "c_words", lambda F, X_: bump(F, MD, r"Lines (\d+) to \d+ make every count under the key `after2`")),
    ("the last section: a clause that no copy aims at deleted", "c_words", lambda F, X_: typed(F, MD, "- " + NO_AIM[0] + "\n", "")),
    ("the last section: the shortcut of the copies that take the unbroken run's counts not called a shortcut", "c_words", lambda F, X_: typed(F, MD, "with the changed script: a shortcut. Their change", "with the changed script. Their change")),
)


def w9_apart(a, D, S, sep):
    """the sets as where.sets gives them, with the 9SMI-only waters of a W9 kept from `sep` A on (the rule broken in where's terms too, so that compute runs)"""
    A, B = D["A"], D["B"]
    ok, d_own, _, out, fitted = X.carry(B, A, X.match_chains(B, A)[0], B["water"])
    w9 = np.flatnonzero(ok & (d_own > sep))
    internal = np.zeros(len(out), bool)
    internal[fitted] = cKDTree(D["L"]["xyz"]).query(out[fitted])[0] <= X.G_INT
    only = w9[internal[w9]]
    d, k = cKDTree(S["xyz"]).query(out[only])
    return {**S, "only": only, "only_xyz": out[only], "only_found": d <= MATCH_R, "only_k": k}


def other_list(S):
    """the list with every new water replaced by a point of the map page's first like draw: another set of the same size"""
    xyz = np.array(S["xyz"], float)
    xyz[np.flatnonzero(S["new"])[:len(S["like"][0]["xyz"])]] = S["like"][0]["xyz"][:int(S["new"].sum())]
    return xyz


# (b) rules broken through the switches of compute: (what is broken, the line that must fail, the switches, the sets if they change with the rule)
RULES = (
    ("rule: links within 3.2 A in the analysis", "c_target", lambda a, D, S: ({"r_link": 3.2}, None)),
    ("rule: links within 3.8 A in the analysis", "c_target", lambda a, D, S: ({"r_link": 3.8}, None)),
    ("rule: W9 kept from 1.0 A of a deposited water on", "c_target", lambda a, D, S: ({"w9_sep": 1.0}, w9_apart(a, D, S, 1.0))),
    ("rule: fifty waters of the list counted among W9", "c_target", lambda a, D, S: ({"w9_extra": S["xyz"][S["new"]][:50]}, None)),
    ("rule: every chain taken as membrane-arm core", "c_target", lambda a, D, S: ({"arm_all": True}, None)),
    ("rule: links within 3.45 A in the analysis", "c_target", lambda a, D, S: ({"r_link": 3.45}, None)),
    ("rule: W9 kept from 2.3 A of a deposited water on", "c_target", lambda a, D, S: ({"w9_sep": 2.3}, w9_apart(a, D, S, 2.3))),
    ("rule: one water of the list counted among W9", "c_target", lambda a, D, S: ({"w9_extra": S["xyz"][S["new"]][:1]}, None)),
    ("rule: the like points matched without the number of deposited waters", "c_draws", lambda a, D, S: ({"like_keys": tuple(k for k in W.FEAT if k != "nwat")}, None)),
    ("rule: the streams of all new waters and of tiers A and B exchanged", "c_draws", lambda a, D, S: ({"tags": {ALL2: TAG2[AB2], AB2: TAG2[ALL2], CONF2: TAG2[CONF2]}}, None)),
    ("rule: ten draws of like points for each set", "c_draws", lambda a, D, S: ({"n_draws": 10}, None)),
    ("rule: 500 random sets of cavity waters", "c_choice", lambda a, D, S: ({"n_pick": 500}, None)),
    ("rule: the like draws from other streams of random numbers", "c_draws", lambda a, D, S: ({"tags": {k: v + 100 for k, v in TAG2.items()}}, None)),
    ("rule: the like points matched on the region only", "c_draws", lambda a, D, S: ({"like_keys": ()}, None)),
    ("rule: the random sets from another seed", "c_choice", lambda a, D, S: ({"pick_seed": 1}, None)),
    ("rule: the list's new waters replaced by another set of the same size", "c_sets", lambda a, D, S: ({"list_xyz": other_list(S)}, None)),
    ("rule: the found flags shuffled among the cavity waters", "c_choice", lambda a, D, S: ({"found_seed": 5}, None)),
    # the rules of what the fix round added, through the switches of after()
    ("rule: the further draws from another stream of random numbers (38 for 37)", "c_further", lambda a, D, S: ({"after_sw": {"tag_more": TAG_MORE2 + 1}}, None)),
    ("rule: 50 further draws", "c_further", lambda a, D, S: ({"n_more": 50}, None)),
    ("rule: the first stricter control drawn without its mask", "c_controls", lambda a, D, S: ({"after_sw": {"masks": {AWAY2[0]: 0}}}, None)),
    ("rule: the second stricter control drawn without its mask for W9", "c_controls", lambda a, D, S: ({"after_sw": {"masks": {AWAY2[1]: 1}}}, None)),
    ("rule: the stricter controls keep 0.5 A away, not 1.0 A", "c_controls", lambda a, D, S: ({"after_sw": {"away": 0.5}}, None)),
    ("rule: the stricter controls keep 1.5 A away, not 1.0 A", "c_controls", lambda a, D, S: ({"after_sw": {"away": 1.5}}, None)),
    ("rule: the streams of the two stricter controls exchanged", "c_controls", lambda a, D, S: ({"after_sw": {"tag_away": {AWAY2[0]: TAG_AWAY2[AWAY2[1]], AWAY2[1]: TAG_AWAY2[AWAY2[0]]}}}, None)),
    ("rule: less than 2.4 A from a new water read as less than 2.0 A", "c_overlap", lambda a, D, S: ({"after_sw": {"beside": 2.0}}, None)),
    ("rule: within 1.0 A read as less than 1.0 A (< for <=)", "c_overlap", lambda a, D, S: ({"after_sw": {"on_strict": True}}, None)),
    ("rule: links within 3.45 A in the analysis (the links between the points of a set)", "c_overlap", lambda a, D, S: ({"r_link": 3.45}, None)),
    ("rule: a column of Table 7 built with the target of 3.5 A (W9 added with links within 3.5 A at every distance)", "c_distances", lambda a, D, S: ({"after_sw": {"target_r": R_LINK2}}, None)),
    ("rule: the like points drawn again for each other distance of Table 7", "c_distances", lambda a, D, S: ({"after_sw": {"redraw": True}}, None)),
    ("rule: the random sets of Table 7 not drawn again from their seed at each distance", "c_distances", lambda a, D, S: ({"after_sw": {"one_stream": True}}, None)),
    ("rule: the random sets from another seed (Table 7's row of E4)", "c_distances", lambda a, D, S: ({"pick_seed": 1}, None)),
    ("rule: fifty waters of the list counted among W9 (the W9 waters outside the cavities)", "c_reach", lambda a, D, S: ({"w9_extra": S["xyz"][S["new"]][:50]}, None)),
    ("rule: ten draws of like points for each set (the second table of Table 5, the clusters closed whole)", "c_sizes", lambda a, D, S: ({"n_draws": 10}, None)),
    ("rule: ten draws of like points for each set (Table 9's sums over the draws)", "c_ways", lambda a, D, S: ({"n_draws": 10}, None)),
    ("rule: 500 random sets of cavity waters (no longer the counts of the first run)", "c_first", lambda a, D, S: ({"n_pick": 500}, None)),
    # the rules of what the round after the second review added, through the switches of after2()
    ("rule: within 1.0 A read as within 0.9 A for the levels among all eligible points", "c_levels", lambda a, D, S: ({"after_sw": {"level_on": 0.9}}, None)),
    ("rule: a distance counted as exactly at its limit when it is within 0.25 A of it", "c_levels", lambda a, D, S: ({"after_sw": {"tie_tol": 0.25}}, None)),
    ("rule: links within 3.45 A in the analysis (the links of exactly the link distance)", "c_levels", lambda a, D, S: ({"r_link": 3.45}, None)),
    ("rule: ten draws of like points for each set (Table 9's draws one by one)", "c_draws9", lambda a, D, S: ({"n_draws": 10}, None)),
    ("rule: the second carry takes every point from a place 0.5 A beside its own", "c_carry2", lambda a, D, S: ({"after_sw": {"carry2_off": 0.5}}, None)),
)


def broken_copies():
    return [(w, ln, ("edit", fn)) for w, ln, fn in EDITS] + [(w, ln, ("rule", fn)) for w, ln, fn in RULES] + [("code: " + w, ln, ("code", (old, new, level))) for w, old, new, ln, level in CODE]


def run_copy(a, X_, line, c):
    """one broken copy through the line that must fail: (state, detail). A copy that leaves every file as the unbroken script writes it is not a broken copy: it cannot be run"""
    kind, spec = c
    if kind == "code":
        old, new, level = spec
        G = changed_script(old, new)
        if not level:
            return G["run_line"](G[line], None, None)
        if level == "compute":
            Xm = G["inputs"](a, X_["D"], X_["S"], {k: X_[k] for k in INDEP}, gates=False)
        else:   # the counts as they are; the changed script's own verdicts, page, tables and viewer files
            J, tables = copy.deepcopy(X_["JT"])
            try:
                J["expectations"] = G["expectations"](J)
                Xm = {**X_, "fresh": G["files"](J, tables)}
            except Exception as e:  # the changed script stops before it writes a file
                Xm = {**X_, "fresh": None, "fresh_error": f"{type(e).__name__}: {e}"}
        F = Xm["fresh"] if Xm["fresh"] is not None else X_["fresh"]   # a changed script that stops writes nothing: the folder stays as it was
        if Xm["fresh"] is not None and F == X_["fresh"]:
            raise ValueError("the copy is not broken: the changed script writes the same files")
    elif kind == "rule":
        kw, S2 = spec(a, X_["D"], X_["S"])
        kept = {}
        try:
            J, tables = compute(a, X_["D"], X_["S"] if S2 is None else S2, gates=False, kept=kept, **kw)
            F = files(J, tables)
        finally:
            TIES["above"] = False
        if F == X_["fresh"]:
            raise ValueError("the copy is not broken: the rule changes no file")
        G, Xm = globals(), {**X_, "fresh": F, "kept": kept}
    else:
        out = spec(X_["fresh"], X_)
        F, more = out if isinstance(out, tuple) else (out, {})
        if F == X_["fresh"] and not more:
            raise ValueError("the copy is not broken: the edit changes nothing")
        G, Xm = globals(), {**X_, **more}
    with tempfile.TemporaryDirectory() as d:
        for k, text in F.items():
            open(os.path.join(d, k), "w").write(text)
        return G["run_line"](G[line], {**Xm, "folder": d}, G["read_out"](d))


# the criteria of the brief, (1) to (7), and those of the two fix rounds, (8) to (13) and (14) to (20), each with broken copies that fail it
CRITERIA = {"(1) the network of 7R44 has the group counts of the map page": ("a group count changed in bridges.json, every file made again", "rule: links within 3.2 A in the analysis", "rule: links within 3.8 A in the analysis"),
            "(2) the targets are defined from the two deposited models alone": ("rule: fifty waters of the list counted among W9", "rule: W9 kept from 1.0 A of a deposited water on",
                                                                               "rule: every chain taken as membrane-arm core", "code: adding points: the points left out of a set keep their links"),
            "(3) the expectations are judged as written": ("the verdict of E2 turned over in bridges.json, every file made again", "the forecast of E1 written stricter in bridges.json, every file made again",
                                                           "code: side: a tie with the highest draw read as above", "code: expectations, E1 judged as: holds only inside the draws' range",
                                                           "code: expectations, E5 judged as: the count holds unless above every draw", "code: side: a tie with the lowest draw read as below"),
            "(4) every rate beside the same rate of like random points, a share beside its base": (
                "rule: the like draws from other streams of random numbers", "rule: the like points matched on the region only", "rule: the list's new waters replaced by another set of the same size",
                "code: Table 3: the confirmed waters held against like points drawn for them, not the draws' confirmed points", "code: Table 4: the found waters as a share of all W9 waters of the class",
                "code: Table 5: the share taken of all titratable residues", "code: precision: breaks closed over the number of points"),
            "(5) the files recount to the page": ("pairs.csv: the like draws that close a pair, one more (the page made again)", "clusters.csv: the breaks all new waters close in one cluster, one more (the page made again)",
                                                  "a cell of Table 6 typed over on the page", "a water of the viewer file moved 1 A", "a cell of clusters.csv changed, the page left as it was"),
            "(6) the check rebuilds from the inputs; every sentence, column and label has a line": (
                "a count changed and every file made again from it: the folder is not what the inputs give", "a column label typed over", "a sentence of the limits deleted", "a number typed over in the lead paragraph",
                "the legend of chain 3 given the colour of chain 4 in the viewer script"),
            "(7) what is not reviewed is said on the page": ("the sentence on the review deleted from the last section", "a line of what is not covered deleted from the last section",
                                                             "the last section: the additions and the self-check said to be reviewed", "Changed after the second review: the additions said to be reviewed",
                                                             "the last section: the sentence on the review moved up from the end"),
            # the fix round
            "(8) Table 7 is built again at each distance: network, core groups, W9 targets and every set": (
                "the breaks closed by all new waters at 3.2 A changed in bridges.json, every file made again", "rule: a column of Table 7 built with the target of 3.5 A (W9 added with links within 3.5 A at every distance)",
                "rule: the like points drawn again for each other distance of Table 7", "code: Table 7: the network built with links within 3.5 A in every column"),
            "(9) the further draws and the stricter controls are drawn again from their seeds and are what their rule says": (
                "rule: the further draws from another stream of random numbers (38 for 37)", "rule: 50 further draws", "rule: the first stricter control drawn without its mask",
                "rule: the second stricter control drawn without its mask for W9", "code: stricter controls: a point at exactly 1 A taken (>= for >)"),
            "(10) within 1.0 A counts 1.0 A, less than 2.4 A does not count 2.4 A": (
                "rule: less than 2.4 A from a new water read as less than 2.0 A", "rule: within 1.0 A read as less than 1.0 A (< for <=)", "code: links between points: counted within the link distance less 1 A"),
            "(11) one rounding rule: the exact value, a value exactly half-way goes up": (
                "code: rounding: a value exactly half-way goes down", "code: rounding: Python's own rounding of the float", "code: rounding on the page: a value exactly half-way goes down",
                "Words: the example of the rounding rule typed over"),
            "(12) no count of the first run was changed": (
                "a count of the first run changed in bridges.json and every file made again (the page says no count of the first run was changed)",
                "rule: 500 random sets of cavity waters (no longer the counts of the first run)"),
            "(13) every count under the key after is counted again by the second implementation": (
                "the W9 waters outside the cavities changed in bridges.json, every file made again", "the core residues in groups of 3 or more with all new waters changed in bridges.json, every file made again",
                "the clusters one like draw closes whole changed in bridges.json, every file made again", "the target pairs that one 9SMI water joins changed in bridges.json, every file made again",
                "the waters kept under the first other rule for W9 changed in bridges.json, every file made again", "the links between two new waters of the list changed in bridges.json, every file made again"),
            # the round after the second review
            "(14) every count under the key after2 is counted again by other code": (
                "the eligible points less than 2.4 A from a new water changed in bridges.json, every file made again", "the points of one like draw at exactly 1 A from a new water changed in bridges.json, every file made again",
                "the links of exactly 3.5 A between two new waters of the list changed in bridges.json, every file made again", "the pairs of one water that one like draw closes changed in bridges.json, every file made again",
                "the new waters confirmed by both carries changed in bridges.json, every file made again", "the breaks that the second carry's confirmed waters close at 3.8 A changed in bridges.json, every file made again",
                "rule: within 1.0 A read as within 0.9 A for the levels among all eligible points", "rule: a distance counted as exactly at its limit when it is within 0.25 A of it",
                "rule: the second carry takes every point from a place 0.5 A beside its own", "code: Table 9's draws: a pair counted as closed whatever group its second group lies in",
                "code: Table 10: the points beside a 9SMI water counted as confirmed by the second carry"),
            "(15) no count under the key after was changed after the second review": (
                "a count under the key after changed in bridges.json and every file made again (the page says no count under after was changed)",
                "a key added to bridges.json after the key after2, every other file left as it was"),
            "(16) the carry clauses of lines 2 and 5 notice a carry that is 0.5 A off": (
                "the carry of the analysis moved: every like point carried from a place 0.5 A beside its own, the whole analysis run with it and the check's confirmed rows counted with the same carry "
                "(only the carry clause can notice)",
                "the carry clause of line 2 handed W9 positions moved by 0.5 A (a made-up input: no file is changed; the clause's reading of the positions is tested, not the carry of xstruct.py)"),
            "(17) line 16 reads every results folder of the project but this page's own": (
                "a file of a results folder outside results_cionly changed since the last commit (the copy hands the line a made-up status text: it tests the reading of the status, not the call to git)",
                "a folder beside this page's whose name starts like it changed since the last commit (a made-up status text)",
                "a file renamed out of another results folder into this page's since the last commit (a made-up status text)"),
            "(18) line 24 notices a change of each file of the first run": (
                "a cell of pairs.csv changed (the page made again): no longer the first run's file", "a cell of clusters.csv changed (the page made again): no longer the first run's file",
                "a water of the viewer file moved 1 A: no longer the first run's file", "a colour of the viewer script changed: no longer the first run's file"),
            "(19) a wrong set of points added to the network is noticed by a line that counts, not only by a stop of the script": (
                "code: adding points: the points left out of a set keep their links",),
            "(20) the counts of the page's last section come from the check's tables": (
                "the last section: the number of copies that run the whole analysis typed over", "the last section: the number of copies that take the unbroken run's counts typed over",
                "the last section: the lines that count the key after2 again typed over")}
NO_COPY = {}
# the lines that read nothing under the key "after" of bridges.json and nothing of the page: a broken rule or changed code that names one of them is made without both
AT = {fn.__name__: k + 1 for k, (_, fn) in enumerate(LINES)}   # the number of each line
LEVELS = Counter(level for *_, level in CODE)                  # the copies of changed code by how much of the analysis each runs again (run_copy)
# the shortcuts of the run with broken copies, in the page's words; the counts come from the tables above
SHORTCUTS = (
    "A draw of like points is kept by what goes into it (the eligible points, the quotas and the lengths of their arrays, the state of its stream of random numbers), and a carry into 9SMI "
    "by the points carried. A copy that draws the same points again or carries the same points again takes the kept result. This holds for the map page's carry and for the second carry of "
    "Table 10; the second carry is set up once by the unbroken script and handed to every copy with the sets. "
    f"The keeping is switched on before the {len(LINES)} numbered lines of `check --tamper` run, so the analysis that those lines hold the stored files against goes through it as well "
    "(each result is worked out once there and then kept; the plain check keeps nothing). The draws and the carries that the check makes itself, to hold the script's against, are never taken from there.",
    "The links of a set of points to a network (`wires.Net.links`) are kept by what goes into them: the atoms and waters of the network, the link distance and the points. A copy that links the same "
    "points to the same network again takes the kept result. This starts after the numbered lines have run; the check's own links are made by other code and never taken from there.",
    f"How much of the analysis a broken copy runs again, counted from the check's tables of copies. The {len(RULES)} copies of a broken rule run the whole analysis with the rule's switch and write "
    f"all six files. Of the {len(CODE)} copies of changed code, {LEVELS['compute']} run the whole analysis with the changed script and write all six files. {LEVELS['words']} take the counts of the unbroken run "
    "as they are and make only the expectations and the six files again with the changed script: a shortcut. Their change lies below the counting, in the code that reads the counts, judges the "
    f"expectations and writes the page and the files; of that code the counting calls `expectations` alone, and line {AT['c_words']} tests that each such change lies there. "
    f"{LEVELS['']} make no file: their change is in code that a made-up case judges, and only line {AT['c_made_up']} is run with the changed script. "
    f"The {len(EDITS)} edits change the files that the unbroken run writes, or what a line is handed, and run no analysis, but for the copy of line {AT['c_confirmed']}'s carry clause, which runs the whole "
    f"analysis with the carry moved. Every copy runs its named line as the plain check does, against the recount of the unbroken check; a copy that hands its line something else "
    f"(a made-up input, or for line {AT['c_confirmed']}'s carry clause the confirmed rows of that recount made again with the moved carry) says so in its description. For a copy of changed code that writes its files, "
    f"line {AT['c_fresh']} cannot fail, because the folder it reads is what the changed script wrote: the copies of changed code named for line {AT['c_fresh']} are those whose changed script stops. "
    "A copy that writes files and leaves every one as the unbroken script writes it does not count as caught, whatever its line says.")
# what no line of the check covers, in the page's words
NOT_COVERED = (
    "Among ways with the same number of list waters and the same sum of ranks, which one is named is tested on a made-up graph only. The waters on the ways are those of the named ways.",
    "The two resolutions in the lead paragraph (2.40 A, 2.01 A) are typed text. The titles are compared without regard to case and spacing.",
    "Sentences without a number (the definitions, the limits, what the two fix rounds reworded) are held to the committed wording; whether they are true is not something the check can tell. "
    "That a table, a row or a sentence was made after the expectations, or after the second review, is such a statement, and so is what the page says about the two reviews.",
    f"A distance exactly at a limit. *Within {ON2:g} A* counts a distance of exactly {ON2:g} A, *less than {BESIDE2} A* does not count {BESIDE2} A, a link counts a distance of exactly {R_LINK2} A, "
    f"and a stricter control takes a point only if it is more than {ON2:g} A from what it keeps away from. The cavity grid points and the list's new waters stand on one 0.5 A grid, so distances of "
    f"exactly {ON2:g} A and of exactly {R_LINK2} A occur; how many is counted beside Table 8 (line {AT['c_levels']}). The script and the check work a distance out "
    "the same way (the root of the summed squares), so they decide these cases alike; another way of working a distance out could decide some of them differently.",
    "The viewer is run in PyMOL without a display: atoms, selections and colours are read from the loaded objects, the picture is not looked at.",
    f"This section is written from the check's own tables and lists. Line {AT['c_words']} builds again the parts of its sentences that carry counts (the numbers of lines and of broken copies, "
    "how much of the analysis the copies of changed code run again, the numbers of the lines named) and looks for the list of the lines, every entry of the four lists below it and the sentence "
    f"on the review at the end. The other words of this section are not built a second time: line {AT['c_page']} holds them to what the script writes.")
# the clauses of a line that no broken copy aims at, in the page's words
NO_AIM = (
    f"The carry of `xstruct.py` itself. The copy for the carry clause of line {AT['c_confirmed']} runs the analysis with every point carried from a place 0.5 A beside its own, and the copy for "
    f"the carry clause of line {AT['c_target']} hands that clause carried positions moved by 0.5 A. No copy changes `xstruct.py`, and both clauses are loose (see the list below).",
    f"The calls to git. The copies of line {AT['c_others']} hand it a made-up status text: they test how the status is read, not that git is asked about the right folder. No copy makes git fail "
    f"for lines {AT['c_first']} and {AT['c_second']}; if git does not give the files of a commit, these lines fail and say so.",
    f"The setting up of the second carry in the analysis (`carry_two`). In `check --tamper` it is made once and handed to every copy, so only line {AT['c_made_up']} tests a change of it "
    "(on a made-up pair of models).",
    "This list is not the outcome of a search through every clause of every line. It names the clauses that the two reviews and the round after the second found without a copy and that are still without one.")
# what this page takes from the pages before it, and the check with it
CARRIED = (
    "The carry of 9SMI's waters into 7R44 is the map page's (`xstruct.py`). The check takes the carried positions from it, applies its own rule for W9 to them and holds them against its own rigid fit: "
    f"that fit must carry at least {100 * BACK_FIT:g}% of the W9 waters, and at least {100 * BACK_SHARE:g}% of those must lie within {BACK_R} A of the script's position. "
    "An error of the carry below that is not noticed. The two other rules for W9 use the same carried positions.",
    "The cavity grid, the list's scores and tiers, the confirmed state of each new water and the 9SMI-only waters are the map page's: they are read, not built again "
    "(the list's positions and scores are held against the published list, the found flags against plain distances).",
    "The like points, the further draws and the stricter controls are drawn with `wires.quotas` and `wires.draw`. The check draws them again with the same two functions, for the stricter controls "
    "from the points that a mask of its own leaves, and tests the points with its own counts (free new cavity points, 2.4 A apart, region and surroundings matched, away from what a control "
    "keeps away from); an error inside the draw that keeps these properties is not noticed.",
    f"The confirmed state of a like point is the map page's carry; it is held against the check's own carry for the first {CARRY_DRAWS} draws together, by the map page's limits "
    f"(the same state for {100 * WH.AGREE_SAME:g}% of the points both carries can compare, {100 * WH.AGREE_ON:g}% of one carry's confirmed points confirmed by the other, {100 * WH.AGREE_COMP:g}% comparable). "
    "A carry that is off by less is not noticed. The same states are used at every link distance.",
    "The second carry of Table 10 is the carry that the map page's self-check holds the first against (`where.states3`, on the atoms that `where.raw_atoms` reads). "
    f"Line {AT['c_carry2']} counts it again with a fit typed again in this script's check and with plain distances, on the same rule and the same reading of the two files; "
    "an error in that reading is not noticed.")

def cmd_check(a):
    import time
    D = WH.load(a)
    S = WH.sets(a, D)
    if a.tamper:   # the broken copies draw the same sets and carry the same points many times: results kept by what goes in. The check's own redraw uses the plain functions
        W.draw = kept_results(W.draw, lambda E, quota, rng: (id(E), tuple((len(m), len(c)) for m, c in quota), digest(*[x for m, c in quota for x in (m, c)]), str(rng.bit_generator.state)))
        S = {**S, "carry": kept_results(S["carry"], lambda q: digest(np.asarray(q, float))), "carry2": kept_results(carry_two(a), lambda q: (np.shape(q), digest(np.asarray(q, float))))}
    X_ = inputs(a, D, S)
    O = read_out(a.out)
    fails = 0
    print(f"self-check of {a.out}")
    for n, (label, fn) in enumerate(LINES):
        state, detail = run_line(fn, X_, O)
        fails += state != "ok"
        print(f"  {n + 1:2d} {state:8s}{label}" + (f"\n       {detail}" if detail else ""), flush=True)
    if a.tamper:
        print("broken copies: each must fail the line named")
        W.Net.links = kept_links(W.Net.links)   # from here on: the lines above ran without it
        label = {fn.__name__: n + 1 for n, (_, fn) in enumerate(LINES)}
        copies = broken_copies()
        caught = 0
        if X_["fresh"] is None:
            copies, fails = [], fails + 1
            print(f"  no copy made: compute does not run on the inputs ({X_.get('fresh_error')})")
        if a.only:   # a part of the copies, for trying them out: such a run never passes
            copies = [c for c in copies if re.search(a.only, c[0]) or re.search(a.only, c[1])]
            fails += 1
            print(f"  only the {len(copies)} copies that match {a.only!r}")
        for what, line, c in copies:
            t0 = time.time()
            try:
                state, detail = run_copy(a, X_, line, c)
            except Exception as e:  # a copy that cannot be made has not been caught
                state, detail = "NOT RUN", f"{type(e).__name__}: {e}"
            ok = state == "FAIL"
            caught += ok
            print(f"  {'caught' if ok else 'NOT CAUGHT' if state == 'ok' else 'NOT RUN':10s} {what}  ->  line {label[line]}  [{time.time() - t0:.0f} s]\n       {detail[:230]}", flush=True)
        n_code = sum(c[0] == "code" for _, _, c in copies)
        print(f"{caught} of {len(copies)} broken copies caught ({sum(c[0] == 'edit' for _, _, c in copies)} edits of the stored files, {sum(c[0] == 'rule' for _, _, c in copies)} broken rules, "
              f"{n_code} changes of the script's own code)")
        fails += caught != len(copies)
        have = {w for w, _, _ in copies}
        miss = [k for k, v in CRITERIA.items() if not set(v) <= have]
        print("criteria of the brief and of the two fix rounds with a broken copy each: " + ("all" if not miss else "MISSING for " + "; ".join(miss)))
        named = {ln for _, ln, _ in copies}
        bare = [str(label[fn.__name__]) for _, fn in LINES if fn.__name__ not in named and fn.__name__ not in NO_COPY]
        print("lines of the check with a broken copy each: " + ("MISSING for line " + ", ".join(bare) if bare else "all" + ("" if not NO_COPY else " but " + "; ".join(f"{label[k]} ({v})" for k, v in NO_COPY.items()))))
        fails += bool(miss) + bool(bare)
        print(f"clauses that no broken copy aims at, as the page's last section lists them: {len(NO_AIM) - 1}")
        for x in NO_AIM:
            print(f"  - {x}")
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
    ap.add_argument("--where", default="results_cionly/where", help="the map page's results folder")
    ap.add_argument("--out", default="results_cionly/bridges")
    ap.add_argument("--tamper", action="store_true")
    ap.add_argument("--only", default="", help="with --tamper: only the broken copies whose description or line matches this pattern (for trying copies out; such a run does not pass)")
    a = ap.parse_args()
    if a.cmd == "run":
        cmd_run(a)
    else:
        cmd_check(a)


if __name__ == "__main__":
    main()
