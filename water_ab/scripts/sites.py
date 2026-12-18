#!/usr/bin/env python3
"""One table of water sites across the five Complex I structures.

The ranked water list (waterlist2.py) has one row per placed water and structure, so a place that two structures lack
is listed twice. Here every water is carried into the other four structures with the local C-alpha fit of xstruct.py,
and waters that land on each other are grouped into one site.

  water    a placed water of the second-stage list (--list; results_waters_stage2 by default), or a deposited water of a structure
  link     two waters of different structures: one, carried into the other's structure, lies within 1 A of it
           (LINK_R); a placed and a deposited water of the same structure within 1 A
  site     a group of linked waters. Links are added shortest first, and a link that would put two placed waters, or
           two deposited waters, of one structure into the same site is skipped. So a site holds at most one placed
           and one deposited water per structure. (Rule fixed from `pilot`: with plain linking 83 groups, 3.6% of the
           waters, chain two neighbouring sites.) A site is a group at the 1 A scale: two waters 1 to 2.4 A apart
           are usually two sites of one place.
  agreement  of a placed water: the number of other structures whose list has a placed water within 1 A of the
           water's carried position (counted directly, not through the sites)

  python3 scripts/sites.py carry    # carry every water into the other four structures -> data/sites/carry.npz
  python3 scripts/sites.py pilot    # how cleanly do the waters group: plain against mutual links, 1 A against 0.75 A
  python3 scripts/sites.py run      # -> <out>/complex1_sites.csv, complex1_waters_sites.csv, sites.json, sites.md
  python3 scripts/sites.py report   # tables and sites.md again from the files
  python3 scripts/sites.py check    # files against the list, the structures, a fresh carry and fresh controls;
                                    # --tamper: broken copies have to fail
"""
import argparse
import copy
import csv
import json
import os
import sys
import tempfile
import zlib
from collections import Counter
from types import SimpleNamespace

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import waterlist as WL  # noqa: E402
import xstruct as XS  # noqa: E402
from evaluate import MATCH_R  # noqa: E402
from followup import MIN_SEP, ens_p, greedy, load_part  # noqa: E402
from train import CI_IDS  # noqa: E402

LINK_R = MATCH_R  # 1 A, the project's match radius
PLACED, DEPOSITED = 0, 1
N_NULL = 2000     # random isolated cavity points per structure (chance level of agreement)
N_RANDOM = 3      # random-order lists: the first stage's p >= 0.5 points placed in a random order
LOCAL_R = 8.0     # deposited waters of the own structure between 2.4 and 8 A: how densely the region is modelled
GRID_R = 0.45     # a position is on a structure's search grid when a candidate point lies within this (0.5 A grid)
RADII = (1.0, 1.5, 2.0, 2.4)          # agreement between lists at these radii
SITE_RADII = (0.75, 1.0, 1.25, 1.5)   # the number of sites at these link radii
JITTER = 0.05     # A, noise on the link lengths: how much of the grouping depends on the order of the links
DRAWS = 2000      # bootstrap draws (sites resampled)
IDS = list(CI_IDS)
TIERS = list("ABCD") + ["All"]
CELL = ("state", "room", "rank", "tier", "score", "deposited", "internal", "dist", "to_placed", "to_deposited", "x", "y", "z", "residue")
HEAD = ("site", "class", "n_placed", "n_deposited", "n_room", "n_no_room", "n_not_comparable", "best_tier", "best_score", "n_density_peak",
        "nearest_deposited", "spread")
ADDED = ("site", "site_class", "n_other_placed", "n_other_deposited", "n_other_comparable", "direct_other_comparable", "direct_other_placed", "own_waters_around")
NEW_KINDS = ("no deposited water in the site", "and no placed water within 2.4 A of a deposited water of its structure",
             "and no deposited water of any structure within 2.4 A")
ROOM = ("deposited water within 2.4 A", "placed water within 2.4 A", "outside the search grid", "scored below 0.5", "open")


# ----------------------------------------------------------------------------- waters, carried positions, links
def load_nodes(a, X):
    """per structure: coordinates of its placed waters (list order) followed by its deposited waters, with their kind"""
    rows = list(csv.DictReader(open(os.path.join(a.list, "complex1_waters.csv"))))
    N, off = {}, 0
    for pid in IDS:
        rr = [r for r in rows if r["structure"] == pid]
        xp = np.array([[float(r["x"]), float(r["y"]), float(r["z"])] for r in rr])
        xw = X.S[pid]["water"].astype(np.float64)
        s = C.read_structure(os.path.join(a.ci_dir, f"{pid}.pdb"))
        assert np.abs(s["xyz"][s["water_O"]] - xw).max() < 1e-6
        pos = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))["pos_xyz"].astype(np.float64)
        N[pid] = {"xyz": np.vstack([xp, xw]), "kind": np.r_[np.full(len(xp), PLACED), np.full(len(xw), DEPOSITED)],
                  "rows": rr, "off": off, "n_placed": len(xp),
                  "water_label": [WL.label(ln) for ln, w in zip(s["lines"], s["water_O"]) if w],
                  "heavy_label": [WL.label(ln) for ln, w in zip(s["lines"], s["is_water"]) if not w],
                  "heavy_tree": cKDTree(s["xyz"][~s["is_water"]]),
                  "internal": cKDTree(pos).query(xw)[0] < 1e-3}  # deposited water inside a cavity (the project's internal waters)
        off += len(xp) + len(xw)
    return N, off


def fresh_carry(X, N):
    out = {}
    for s in IDS:
        for t in IDS:
            if s != t:
                ok, _, rmsd, xyz, fitted = XS.carry(X.S[s], X.S[t], X.map[(s, t)], N[s]["xyz"], X.tree[s])
                out[f"{s}>{t}:xyz"], out[f"{s}>{t}:fitted"], out[f"{s}>{t}:ok"], out[f"{s}>{t}:rmsd"] = xyz, fitted, ok, rmsd
    return out


def cmd_carry(a):
    X = XS.Complexes(a.ci_dir)
    N, _ = load_nodes(a, X)
    out = fresh_carry(X, N)
    for s in IDS:
        for t in IDS:
            if s != t:
                print(f"{s} -> {t}: {len(out[f'{s}>{t}:xyz'])} waters, fitted {100 * out[f'{s}>{t}:fitted'].mean():.1f}%, "
                      f"fitted with room {100 * out[f'{s}>{t}:ok'].mean():.1f}%", flush=True)
    os.makedirs(a.store, exist_ok=True)
    np.savez_compressed(os.path.join(a.store, "carry.npz"), **out)
    print("wrote", os.path.join(a.store, "carry.npz"))


def load_carry(a):
    """the carried positions, in memory (reading one array out of the compressed file unpacks it every time)"""
    with np.load(os.path.join(a.store, "carry.npz")) as z:
        return {k: z[k] for k in z.files}


def directed(N, Cy, radius=LINK_R):
    """directed links i -> j between structures: i carried into j's structure lies within `radius` of j.
    Returns global ids i, j and the distance."""
    I, J, D = [], [], []
    for s in IDS:
        for t in IDS:
            if s == t:
                continue
            fit = np.flatnonzero(Cy[f"{s}>{t}:fitted"])
            if not len(fit):
                continue
            tree = cKDTree(N[t]["xyz"])
            for i, nb in zip(fit, tree.query_ball_point(Cy[f"{s}>{t}:xyz"][fit], radius)):
                for j in nb:
                    I.append(N[s]["off"] + i)
                    J.append(N[t]["off"] + j)
                    D.append(float(np.linalg.norm(Cy[f"{s}>{t}:xyz"][i] - N[t]["xyz"][j])))
    return np.array(I, int), np.array(J, int), np.array(D)


def own_links(N, radius=LINK_R):
    """a placed and a deposited water of the same structure within `radius`"""
    I, J, D = [], [], []
    for pid, n in N.items():
        k = n["n_placed"]
        if k and len(n["xyz"]) > k:
            for i, nb in enumerate(cKDTree(n["xyz"][k:]).query_ball_point(n["xyz"][:k], radius)):
                for j in nb:
                    I.append(n["off"] + i)
                    J.append(n["off"] + k + j)
                    D.append(float(np.linalg.norm(n["xyz"][i] - n["xyz"][k + j])))
    return np.array(I, int), np.array(J, int), np.array(D)


def components(n, I, J):
    g = coo_matrix((np.ones(len(I)), (I, J)), shape=(n, n))
    return connected_components(g, directed=False)[1]


def node_table(N):
    """structure index and kind of every water, by global id"""
    st = np.concatenate([np.full(len(n["xyz"]), k) for k, n in enumerate(N.values())])
    kind = np.concatenate([n["kind"] for n in N.values()])
    return st, kind


def conflicts(lab, st, kind):
    """sites that hold two waters of the same structure and kind, and the waters in them"""
    key = lab.astype(np.int64) * 10 + st * 2 + kind
    u, c = np.unique(key, return_counts=True)
    bad = np.unique(u[c > 1] // 10)
    return bad, int(np.isin(lab, bad).sum())


def cmd_pilot(a):
    X = XS.Complexes(a.ci_dir)
    N, n = load_nodes(a, X)
    Cy = load_carry(a)
    st, kind = node_table(N)
    print(f"{n} waters: {int((kind == PLACED).sum())} placed, {int((kind == DEPOSITED).sum())} deposited")
    for radius in (1.0, 0.75):
        oi, oj, _ = own_links(N, radius)
        I, J, D = directed(N, Cy, radius)
        pair = set(zip(I.tolist(), J.tolist()))
        mut = np.array([(j, i) in pair for i, j in zip(I.tolist(), J.tolist())])
        print(f"link radius {radius} A: {len(I)} directed links between structures, {100 * mut.mean():.1f}% of them returned the other way")
        for name, use in (("plain (either direction)", np.ones(len(I), bool)), ("mutual (both directions)", mut)):
            lab = components(n, np.r_[I[use], oi], np.r_[J[use], oj])
            size = np.bincount(lab)
            bad, nb = conflicts(lab, st, kind)
            multi = int((size > 1).sum())
            print(f"  {name}: {len(size)} sites, {multi} with more than one water, largest {size.max()} waters; "
                  f"{len(bad)} sites hold two waters of one structure and kind ({nb} waters, {100 * nb / n:.1f}% of all); "
                  f"sizes of those: {dict(sorted(Counter(size[bad].tolist()).items())[:8])}{' ...' if len(set(size[bad].tolist())) > 8 else ''}")


def all_links(N, Cy, radius=LINK_R):
    """undirected links with their length (the shorter direction), shortest first"""
    best = {}
    I, J, D = directed(N, Cy, radius)
    for i, j, d in zip(I.tolist(), J.tolist(), D.tolist()):
        k = (i, j) if i < j else (j, i)
        if k not in best or d < best[k]:
            best[k] = d
    oi, oj, od = own_links(N, radius)
    for i, j, d in zip(oi.tolist(), oj.tolist(), od.tolist()):
        best[(i, j)] = d
    return sorted((d, i, j) for (i, j), d in best.items())


def build_sites(n, links, st, kind):
    """links added in the order given; a link that would put two waters of one structure and kind in a site is skipped"""
    parent = list(range(n))
    mask = [1 << int(s * 2 + k) for s, k in zip(st, kind)]

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    skipped = []
    for d, i, j in links:
        ri, rj = find(i), find(j)
        if ri == rj:
            continue
        if mask[ri] & mask[rj]:
            skipped.append((i, j, d))
            continue
        parent[rj] = ri
        mask[ri] |= mask[rj]
    root = np.array([find(x) for x in range(n)])
    return np.unique(root, return_inverse=True)[1], skipped


def site_order(lab, st, kind, score):
    """sites sorted by the number of structures that place them, then that model them, then the best score"""
    k = lab.max() + 1
    n_pl, n_dep, best = np.zeros(k, int), np.zeros(k, int), np.full(k, -1.0)
    np.add.at(n_pl, lab[kind == PLACED], 1)
    np.add.at(n_dep, lab[kind == DEPOSITED], 1)
    np.maximum.at(best, lab, score)
    order = np.lexsort((np.arange(k), -best, -n_dep, -n_pl))
    new = np.empty(k, int)
    new[order] = np.arange(k)
    return new[lab]


def members_of(lab):
    out = [[] for _ in range(lab.max() + 1)]
    for g, k in enumerate(lab):
        out[k].append(g)
    return out


def mates_changed(a, b):
    """waters whose set of site-mates differs between two groupings"""
    ka, kb = [tuple(m) for m in members_of(a)], [tuple(m) for m in members_of(b)]
    return sum(ka[a[g]] != kb[b[g]] for g in range(len(a)))


# ----------------------------------------------------------------------------- what a site is near
def nearest_deposited(N, Cy):
    """per water: distance to the nearest deposited water of its own structure (0 for a deposited water), and the
    smallest such distance over all five structures (the water carried into the others)"""
    own, anyw = [], []
    for s in IDS:
        nn = N[s]
        kp = nn["n_placed"]
        d = np.zeros(len(nn["xyz"]))
        d[:kp] = cKDTree(nn["xyz"][kp:]).query(nn["xyz"][:kp])[0]
        m = d.copy()
        for t in IDS:
            if t != s:
                f = Cy[f"{s}>{t}:fitted"]
                dt = np.full(len(d), np.inf)
                dt[f] = cKDTree(N[t]["xyz"][N[t]["n_placed"]:]).query(Cy[f"{s}>{t}:xyz"][f])[0]
                m = np.minimum(m, dt)
        own.append(d)
        anyw.append(m)
    return np.concatenate(own), np.concatenate(anyw)


def site_counts(lab, kind, d_own, d_any):
    k = lab.max() + 1
    npl, ndep = np.bincount(lab[kind == PLACED], minlength=k), np.bincount(lab[kind == DEPOSITED], minlength=k)
    beside = np.zeros(k, bool)
    np.logical_or.at(beside, lab[kind == PLACED], d_own[kind == PLACED] <= MIN_SEP)
    near = np.full(k, np.inf)
    np.minimum.at(near, lab, d_any)
    return npl, ndep, beside, near


def composition(npl, ndep, beside, near):
    """sites by the number of structures that place / model them, and the new sites under three definitions:
    [placed in 1+, 2+, 3+ structures]"""
    new = ndep == 0
    return {"composition": [[int(((npl == i) & (ndep == j)).sum()) for j in range(6)] for i in range(6)],
            "new": {name: [int((m & (npl >= j)).sum()) for j in (1, 2, 3)] for name, m in zip(NEW_KINDS, (new, new & ~beside, new & (near > MIN_SEP)))}}


def tied(N, lab):
    """deposited internal waters that are missed by 1 to 2.4 A (nearest placed water of the same structure): how many
    share a site with a placed water of their structure. [tied, missed by 1 to 2.4 A]"""
    n_tied = n_el = 0
    for p in IDS:
        nn = N[p]
        kp = nn["n_placed"]
        d = cKDTree(nn["xyz"][:kp]).query(nn["xyz"][kp:])[0]
        el = nn["internal"] & (d > LINK_R) & (d <= MIN_SEP)
        has = np.isin(lab[nn["off"] + kp:nn["off"] + len(nn["xyz"])], lab[nn["off"]:nn["off"] + kp])
        n_tied += int((el & has).sum())
        n_el += int(el.sum())
    return [n_tied, n_el]


def spread(N, Cy, members, gid):
    """per site: the largest distance between two of its waters, all carried into one structure (largest over the five)"""
    out = np.zeros(len(members))
    for k, mem in enumerate(members):
        if len(mem) < 2:
            continue
        for t in IDS:
            pts = []
            for g in mem:
                s, i = gid[g]
                if s == t:
                    pts.append(N[t]["xyz"][i])
                elif Cy[f"{s}>{t}:fitted"][i]:
                    pts.append(Cy[f"{s}>{t}:xyz"][i])
            if len(pts) >= 2:
                P = np.array(pts)
                out[k] = max(out[k], float(np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1)).max()))
    return out


def dtext(x):
    """a distance with 3 decimals; with 6 where 3 would put it on the other side of 1 A or 2.4 A, so that the file
    answers 'within 1 A' and 'within 2.4 A' exactly as the coordinates do"""
    s = f"{x:.3f}"
    return f"{x:.6f}" if any((x <= cut) != (float(s) <= cut) for cut in (LINK_R, MIN_SEP)) else s


class Around:
    """what one structure has around a position: its waters, its search grid and the first stage's scores"""

    def __init__(self, nn, c):
        kp = nn["n_placed"]
        self.placed, self.dep = cKDTree(nn["xyz"][:kp]), cKDTree(nn["xyz"][kp:])
        self.grid, self.p = cKDTree(c["xyz"]), ens_p(c["m"])

    def room(self, x):
        """why a structure with room at a carried position has no water of the site there"""
        if self.dep.query(x)[0] <= MIN_SEP:
            return ROOM[0]
        if self.placed.query(x)[0] <= MIN_SEP:
            return ROOM[1]
        if self.grid.query(x)[0] > GRID_R:
            return ROOM[2]
        return ROOM[4] if self.p[self.grid.query_ball_point(x, LINK_R)].max() >= 0.5 else ROOM[3]


def carried_state(Cy, mem, t, gid):
    """a site without a water in structure t: carried position from the member whose local fit is best"""
    best = None
    for g in mem:
        s, i = gid[g]
        if s != t and Cy[f"{s}>{t}:fitted"][i]:
            r = float(Cy[f"{s}>{t}:rmsd"][i])
            if best is None or r < best[0]:
                best = (r, Cy[f"{s}>{t}:xyz"][i], bool(Cy[f"{s}>{t}:ok"][i]))
    if best is None:
        return "not comparable", None
    return ("room" if best[2] else "no room"), best[1]


# ----------------------------------------------------------------------------- agreement, counted directly
def target_trees(N):
    return {t: (cKDTree(N[t]["xyz"][:N[t]["n_placed"]]), cKDTree(N[t]["xyz"][N[t]["n_placed"]:])) for t in IDS}


def carried_dist(trees, carried):
    """carried: {t: (xyz, fitted, ok)} -> {t: (fitted, ok, distance to the nearest placed water of t, to the nearest deposited)}"""
    out = {}
    for t, (xyz, fitted, ok) in carried.items():
        dp, dd = np.full(len(xyz), np.inf), np.full(len(xyz), np.inf)
        if fitted.any():
            dp[fitted] = trees[t][0].query(xyz[fitted])[0]
            dd[fitted] = trees[t][1].query(xyz[fitted])[0]
        out[t] = (fitted, ok, dp, dd)
    return out


def comparable(Dm):
    """a point can be compared with structure t: the fit works, and there is room or a water (1 A) at the place"""
    return {t: f & (ok | (dp <= LINK_R) | (dd <= LINK_R)) for t, (f, ok, dp, dd) in Dm.items()}


def summarise(Dm, comp, use=None, radius=LINK_R):
    """points comparable with at least one other structure, and of those how many 1+ / 2+ others place within
    `radius`; per other structure [comparable there, placed there, modelled there]"""
    ncomp = np.sum(list(comp.values()), axis=0)
    npl = np.sum([comp[t] & (Dm[t][2] <= radius) for t in Dm], axis=0)
    ndep = np.sum([comp[t] & (Dm[t][3] <= radius) for t in Dm], axis=0)
    use = np.ones(len(ncomp), bool) if use is None else use
    c = use & (ncomp >= 1)
    return {"n": int(use.sum()), "comparable": int(c.sum()), "placed_1": int((npl[c] >= 1).sum()), "placed_2": int((npl[c] >= 2).sum()),
            "deposited_1": int((ndep[c] >= 1).sum()),
            "pairs": {t: [int((use & comp[t]).sum()), int((use & comp[t] & (Dm[t][2] <= radius)).sum()), int((use & comp[t] & (Dm[t][3] <= radius)).sum())] for t in Dm}}


def by_radius(Dm, comp):
    out = {}
    for r in RADII:
        s = summarise(Dm, comp, None, r)
        out[str(r)] = [s["comparable"], s["placed_1"]]
    return out


def tested_carry(N, Cy, s):
    kp = N[s]["n_placed"]
    return {t: (Cy[f"{s}>{t}:xyz"][:kp], Cy[f"{s}>{t}:fitted"][:kp], Cy[f"{s}>{t}:ok"][:kp]) for t in IDS if t != s}


def first_stage(a):
    if getattr(a, "ci_scores", ""):  # the networks trained on Complex I only (ci_sites.py), instead of the stored X-ray-trained ones
        import ci_sites
        return {c["pid"]: c for c in ci_sites.parts(a.features, a.ci_scores)}
    return {c["pid"]: c for c in load_part(SimpleNamespace(runs=a.base_runs, cache=a.cache, features=a.features), a.tag, a.arch, "ci_out")}


def random_acc(c, pid, j):
    """the first stage's p >= 0.5 points of one structure placed in a random order (the same draws as waterlist2.py) -> their indices"""
    pool = np.flatnonzero(ens_p(c["m"]) >= 0.5)
    return greedy(c["xyz"], pool[np.random.default_rng(zlib.crc32(f"{pid}random{j}".encode())).permutation(len(pool))], MIN_SEP)


def random_order(c, pid, j):
    """those points' coordinates"""
    return c["xyz"][random_acc(c, pid, j)].astype(np.float64)


def random_nodes(X, N, Cy, parts, j):
    """every structure's list replaced by its random-order list; deposited waters and their carried positions unchanged"""
    R, off = {}, 0
    for p in IDS:
        pts, kp = random_order(parts[p], p, j), N[p]["n_placed"]
        R[p] = {"xyz": np.vstack([pts, N[p]["xyz"][kp:]]), "kind": np.r_[np.full(len(pts), PLACED), np.full(len(N[p]["xyz"]) - kp, DEPOSITED)],
                "off": off, "n_placed": len(pts), "internal": N[p]["internal"]}
        off += len(R[p]["xyz"])
    Cr = {}
    for s in IDS:
        for t in IDS:
            if s != t:
                kp, kr = N[s]["n_placed"], R[s]["n_placed"]
                ok, _, rmsd, xyz, fitted = XS.carry(X.S[s], X.S[t], X.map[(s, t)], R[s]["xyz"][:kr], X.tree[s])
                for key, v in (("xyz", xyz), ("fitted", fitted), ("ok", ok), ("rmsd", rmsd)):
                    Cr[f"{s}>{t}:{key}"] = np.concatenate([v, Cy[f"{s}>{t}:{key}"][kp:]])
    return R, Cr, off


def controls(a, X, N, Cy, parts):
    """Every number that does not come from the two table files: the links, the agreement of the list's waters, the
    chance levels (random cavity points; random-order lists), the site table under random-order lists, and how much
    the grouping depends on the link radius and on the order of the links."""
    st, kind = node_table(N)
    n = len(st)
    links = all_links(N, Cy)
    lab, skipped = build_sites(n, links, st, kind)
    plain = components(n, [i for _, i, j in links], [j for _, i, j in links])
    bad, nb = conflicts(plain, st, kind)
    out = {"links": {"n": len(links), "skipped": len(skipped), "plain_sites": int(plain.max() + 1), "plain_sites_with_two_of_a_kind": int(len(bad)),
                     "waters_in_them": nb, "sites_after_split": int(len(np.unique(lab[np.isin(plain, bad)])))},
           "waters": {"all": n, "placed": int((kind == PLACED).sum()), "deposited": int((kind == DEPOSITED).sum())}, "sites": int(lab.max() + 1),
           "site_counts": composition(*site_counts(lab, kind, *nearest_deposited(N, Cy))), "tied": tied(N, lab)}
    trees = target_trees(N)
    # ---- the list's waters
    tested, tested_r, comp_real, car_real = {"all": {}, "new": {}}, {}, {}, {}
    for s in IDS:
        car_real[s] = tested_carry(N, Cy, s)
        Dm = carried_dist(trees, car_real[s])
        comp_real[s] = comparable(Dm)
        tier = np.array([r["tier"] for r in N[s]["rows"]])
        new = np.array([r["evidence"].startswith("new") for r in N[s]["rows"]])
        for name in TIERS:
            sel = np.ones(len(tier), bool) if name == "All" else tier == name
            for key, use in (("all", sel), ("new", sel & new)):
                tested[key].setdefault(name, {})[s] = summarise(Dm, comp_real[s], use)
        tested_r[s] = by_radius(Dm, comp_real[s])
    out["tested"], out["tested_by_radius"] = tested, tested_r
    # ---- chance levels
    draws = [random_nodes(X, N, Cy, parts, j) for j in range(N_RANDOM)]
    rc, ro, roa, tar = {}, [{} for _ in draws], [{} for _ in draws], [{} for _ in draws]
    for s in IDS:
        c = parts[s]
        iso = np.flatnonzero(cKDTree(X.S[s]["water"]).query(c["xyz"])[0] > MIN_SEP)
        pts = c["xyz"][np.random.default_rng(zlib.crc32((s + "sites").encode())).choice(iso, min(N_NULL, len(iso)), replace=False)]
        car = {}
        for t in IDS:
            if t != s:
                ok, _, _, xyz, fitted = XS.carry(X.S[s], X.S[t], X.map[(s, t)], pts, X.tree[s])
                car[t] = (xyz, fitted, ok)
        Dm = carried_dist(trees, car)
        comp = comparable(Dm)
        rc[s] = {"all": summarise(Dm, comp), "new": summarise(Dm, comp), "by_radius": by_radius(Dm, comp)}
        for j, (R, Cr, _) in enumerate(draws):
            car = tested_carry(R, Cr, s)
            new = cKDTree(X.S[s]["water"]).query(R[s]["xyz"][:R[s]["n_placed"]])[0] > MIN_SEP
            Dm = carried_dist(trees, car)  # this structure in a random order, the others as they are
            comp = comparable(Dm)
            ro[j][s] = {"all": summarise(Dm, comp), "new": summarise(Dm, comp, new), "by_radius": by_radius(Dm, comp)}
            trees_r = target_trees(R)
            Dm = carried_dist(trees_r, car)  # all five lists in a random order
            comp = comparable(Dm)
            roa[j][s] = {"all": summarise(Dm, comp), "new": summarise(Dm, comp, new)}
            Dm = carried_dist(trees_r, car_real[s])  # the list's waters against the random-order lists of the others
            tar[j][s] = np.sum([comp_real[s][t] & (Dm[t][2] <= LINK_R) for t in Dm], axis=0).tolist()
        print("chance levels", s, flush=True)
    out["random cavity points"], out["random order"], out["random order, all lists"], out["tested_against_random_order"] = rc, ro, roa, tar
    # ---- the site table under random-order lists
    out["random_order_sites"] = []
    for j, (R, Cr, nr) in enumerate(draws):
        st_r, kind_r = node_table(R)
        lab_r, sk = build_sites(nr, all_links(R, Cr), st_r, kind_r)
        out["random_order_sites"].append({"placed": int((kind_r == PLACED).sum()), "sites": int(lab_r.max() + 1), "skipped": len(sk),
                                          **composition(*site_counts(lab_r, kind_r, *nearest_deposited(R, Cr))), "tied": tied(R, lab_r)})
        print("random-order sites", j, out["random_order_sites"][-1]["sites"], flush=True)
    # ---- how much the grouping depends on the radius and on the order of the links
    sens = {"radius": {}, "jitter": []}
    for r in SITE_RADII:
        ll = links if r == LINK_R else all_links(N, Cy, r)
        lb, sk = build_sites(n, ll, st, kind)
        sens["radius"][str(r)] = {"links": len(ll), "sites": int(lb.max() + 1), "skipped": len(sk)}
    for j in range(N_RANDOM):
        rng = np.random.default_rng(j)
        lb, _ = build_sites(n, sorted((d + rng.normal(0, JITTER), i, k) for d, i, k in links), st, kind)
        sens["jitter"].append({"sites": int(lb.max() + 1), "waters_with_other_site_mates": mates_changed(lab, lb)})
    out["sensitivity"] = sens
    return json.loads(json.dumps(out, default=lambda o: o.item()))


# ----------------------------------------------------------------------------- the two files
def context(N, Cy, parts):
    st, kind = node_table(N)
    d_own, d_any = nearest_deposited(N, Cy)
    direct = {}
    trees = target_trees(N)
    for s in IDS:
        nn = N[s]
        kp = nn["n_placed"]
        Dm = carried_dist(trees, tested_carry(N, Cy, s))
        comp = comparable(Dm)
        tw = cKDTree(nn["xyz"][kp:])
        direct[s] = (np.sum(list(comp.values()), axis=0), np.sum([comp[t] & (Dm[t][2] <= LINK_R) for t in Dm], axis=0),
                     np.array([len(x) for x in tw.query_ball_point(nn["xyz"][:kp], LOCAL_R)]) - np.array([len(x) for x in tw.query_ball_point(nn["xyz"][:kp], MIN_SEP)]))
    return {"st": st, "kind": kind, "gid": [(p, i) for p in IDS for i in range(len(N[p]["xyz"]))], "d_own": d_own, "d_any": d_any,
            "around": {p: Around(N[p], parts[p]) for p in IDS}, "direct": direct}


def site_rows(N, Cy, members, ctx):
    """one row per site, in the order of `members`; every cell from the site's waters and the carried positions"""
    kind, gid, ar = ctx["kind"], ctx["gid"], ctx["around"]
    sp = spread(N, Cy, members, gid)
    S = []
    for sid, mem in enumerate(members):
        row = {"site": f"S{sid + 1:05d}"}
        per, tiers, scores, peak = {}, [], [], 0
        for g in mem:
            pid, i = gid[g]
            per.setdefault(pid, {})["placed" if kind[g] == PLACED else "deposited"] = i
        for pid in IDS:
            nn, d = N[pid], per.get(pid, {})
            cell = {c: "" for c in CELL}
            xyz = None
            if "placed" in d:
                r = nn["rows"][d["placed"]]
                cell.update(rank=r["rank"], tier=r["tier"], score=r["score"])
                tiers.append(r["tier"])
                scores.append(float(r["score"]))
                peak += int(r["density_peak"])
                xyz = nn["xyz"][d["placed"]]
            if "deposited" in d:
                j = d["deposited"] - nn["n_placed"]
                cell.update(deposited=nn["water_label"][j], internal=str(int(nn["internal"][j])))
                xyz = nn["xyz"][d["deposited"]]  # the deposited water's own position where there is one
            if len(d) == 2:  # both in one site: within 1 A of each other, or joined through a water of another structure
                cell["dist"] = dtext(np.linalg.norm(nn["xyz"][d["placed"]] - nn["xyz"][d["deposited"]]))
            if d:
                cell["state"] = "placed + deposited" if len(d) == 2 else next(iter(d))
            else:
                cell["state"], xyz = carried_state(Cy, mem, pid, gid)
            if xyz is not None:
                cell.update(x=f"{xyz[0]:.3f}", y=f"{xyz[1]:.3f}", z=f"{xyz[2]:.3f}", residue=nn["heavy_label"][nn["heavy_tree"].query(xyz)[1]],
                            to_placed=dtext(ar[pid].placed.query(xyz)[0]), to_deposited=dtext(ar[pid].dep.query(xyz)[0]))
                if cell["state"] == "room":
                    cell["room"] = ar[pid].room(xyz)
            row.update({f"{pid}_{c}": v for c, v in cell.items()})
        states = [row[f"{pid}_state"] for pid in IDS]
        npl, ndep = sum(s.startswith("placed") for s in states), sum("deposited" in s for s in states)
        beside = any(ctx["d_own"][g] <= MIN_SEP for g in mem if kind[g] == PLACED)
        cls = ("modelled + placed" if "placed + deposited" in states else "modelled, placed elsewhere" if ndep and npl else "modelled, not placed" if ndep
               else "beside a modelled water" if beside else "new")
        row.update({"class": cls, "n_placed": str(npl), "n_deposited": str(ndep), "n_room": str(states.count("room")), "n_no_room": str(states.count("no room")),
                    "n_not_comparable": str(states.count("not comparable")), "best_tier": min(tiers) if tiers else "",
                    "best_score": f"{max(scores):.6f}" if scores else "", "n_density_peak": str(peak) if tiers else "",
                    "nearest_deposited": dtext(min(ctx["d_any"][g] for g in mem)), "spread": f"{sp[sid]:.3f}"})
        S.append({c: row[c] for c in list(HEAD) + [f"{p}_{c}" for p in IDS for c in CELL]})
    return S


def water_rows(N, S, site_of, ctx):
    """the list with the site of every placed water (site_of: row of S for every water, by global id)"""
    W = []
    for pid in IDS:
        nn = N[pid]
        d = ctx["direct"][pid]
        other = [t for t in IDS if t != pid]
        for i, r in enumerate(nn["rows"]):
            srow = S[site_of[nn["off"] + i]]
            W.append({**r, "site": srow["site"], "site_class": srow["class"], "n_other_placed": str(sum(srow[f"{t}_state"].startswith("placed") for t in other)),
                      "n_other_deposited": str(sum("deposited" in srow[f"{t}_state"] for t in other)),
                      "n_other_comparable": str(sum(srow[f"{t}_state"] not in ("not comparable", "no room") for t in other)),
                      "direct_other_comparable": str(int(d[0][i])), "direct_other_placed": str(int(d[1][i])), "own_waters_around": str(int(d[2][i]))})
    return W


def build(N, Cy, ctx, links):
    st, kind = ctx["st"], ctx["kind"]
    score = np.concatenate([np.r_[[float(r["score"]) for r in nn["rows"]], np.full(len(nn["xyz"]) - nn["n_placed"], -1.0)] for nn in N.values()])
    lab0, _ = build_sites(len(st), links, st, kind)
    lab = site_order(lab0, st, kind, score)
    assert conflicts(lab, st, kind)[1] == 0
    S = site_rows(N, Cy, members_of(lab), ctx)
    return S, water_rows(N, S, lab, ctx)


def write_out(d, S, W, J, md=None):
    os.makedirs(d, exist_ok=True)
    for name, rows in (("complex1_sites.csv", S), ("complex1_waters_sites.csv", W)):
        with open(os.path.join(d, name), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    json.dump(J, open(os.path.join(d, "sites.json"), "w"), indent=1)
    open(os.path.join(d, "sites.md"), "w").write(render_md(*read_out(d), J) if md is None else md)


def read_out(d):
    return (list(csv.DictReader(open(os.path.join(d, "complex1_sites.csv")))),
            list(csv.DictReader(open(os.path.join(d, "complex1_waters_sites.csv")))))


def cmd_run(a):
    X = XS.Complexes(a.ci_dir)
    N, n = load_nodes(a, X)
    Cy, parts = load_carry(a), first_stage(a)
    ctx = context(N, Cy, parts)
    S, W = build(N, Cy, ctx, all_links(N, Cy))
    J = {"settings": {"link_radius": LINK_R, "list": a.list_name or a.list, **({"list_note": a.list_note, "page": 2, "list_folder": a.list, "first_stage_scores": a.ci_scores} if a.list_note else {}), "n_null": N_NULL, "n_random": N_RANDOM,
                      "draws": DRAWS}, "controls": controls(a, X, N, Cy, parts)}
    write_out(a.out, S, W, J, md="")
    J["tables"] = tables(*read_out(a.out), J["controls"])
    write_out(a.out, S, W, J)
    print("wrote", a.out)


def cmd_report(a):
    S, W = read_out(a.out)
    J = json.load(open(os.path.join(a.out, "sites.json")))
    J["tables"] = tables(S, W, J["controls"])
    write_out(a.out, S, W, J)
    print("wrote", os.path.join(a.out, "sites.md"))


# ----------------------------------------------------------------------------- tables
def at_equal_score(st, score, group, y, site, extras=(), bins=10, draws=DRAWS):
    """Rate of y in `group` minus the rate in the rest, compared inside the same structure and the same score band
    (bands = quantiles of the group's scores per structure), weighted by the group. extras: (values, "thirds" |
    "exact") to hold equal as well (thirds per structure, or the exact value). 95% interval: sites resampled."""
    group = group.astype(bool)
    y = y.astype(float)
    cell = np.full(len(st), -1, np.int64)
    for k, pid in enumerate(np.unique(st)):
        m = st == pid
        if (m & group).sum() < bins:
            continue
        e = np.quantile(score[m & group], np.linspace(0, 1, bins + 1))
        inside = m & (score >= e[0]) & (score <= e[-1])
        cell[inside] = k * bins + np.clip(np.searchsorted(e, score[inside], side="right") - 1, 0, bins - 1)
    for values, how in extras:
        code = np.zeros(len(st), np.int64)
        if how == "thirds":
            for pid in np.unique(st):
                m = st == pid
                code[m] = np.searchsorted(np.quantile(values[m], [1 / 3, 2 / 3]), values[m], side="right")
        else:
            code = np.unique(values, return_inverse=True)[1]
        cell = np.where(cell >= 0, cell * (code.max() + 1) + code, -1)
    use = cell >= 0
    if not use.any():
        return None
    cid = np.unique(cell[use], return_inverse=True)[1]
    u, inv = np.unique(site[use], return_inverse=True)
    nc = cid.max() + 1

    def mat(w):
        return csr_matrix((w[use].astype(float), (cid, inv)), shape=(nc, len(u)))

    M = [mat(group), mat(~group), mat(group * y), mat(~group * y)]

    def est(g, r, gy, ry):  # arrays (draws, cells)
        ok = (g > 0) & (r > 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            d = np.where(ok, g * (gy / g - ry / r), 0.0)
        return 100 * d.sum(1) / np.where(ok, g, 0.0).sum(1)

    point = float(est(*[np.asarray(m.sum(1)).T for m in M])[0])
    rng, boot = np.random.default_rng(0), []
    for _ in range(draws // 250):
        K = rng.multinomial(len(u), np.full(len(u), 1 / len(u)), size=250).astype(float)
        boot.append(est(*[(m @ K.T).T for m in M]))
    boot = np.concatenate(boot)
    return {"diff": point, "lo": float(np.nanpercentile(boot, 2.5)), "hi": float(np.nanpercentile(boot, 97.5)),
            "n_group": int((group & use).sum()), "n_rest": int((~group & use).sum())}


def weighted_chance(tested, null, what="placed_1"):
    """the null's rate per structure, weighted by where the tested waters sit (their comparable counts per structure)"""
    num = den = 0.0
    for pid, t in tested.items():
        if null[pid]["comparable"]:
            num += t["comparable"] * null[pid][what] / null[pid]["comparable"]
            den += t["comparable"]
    return 100 * num / den if den else None


def pooled(draws, key):
    """the draws of a random-order control added up, per structure"""
    return {p: {x: sum(d[p][key][x] for d in draws) for x in ("comparable", "placed_1", "placed_2", "deposited_1")} for p in IDS}


def tables(S, W, D):
    T = {}
    npl = np.array([int(s["n_placed"]) for s in S])
    ndep = np.array([int(s["n_deposited"]) for s in S])
    cls = np.array([s["class"] for s in S])
    near = np.array([float(s["nearest_deposited"]) for s in S])
    sp = np.array([float(s["spread"]) for s in S])
    T["composition"] = [[int(((npl == i) & (ndep == j)).sum()) for j in range(6)] for i in range(6)]
    # ---- kinds of site
    close = np.array([any(s[f"{p}_state"] == "deposited" and float(s[f"{p}_to_placed"]) <= MIN_SEP for p in IDS) for s in S])
    T["classes"] = {k: int((cls == k).sum()) for k in ("modelled + placed", "modelled, placed elsewhere", "modelled, not placed", "beside a modelled water", "new")}
    T["classes"]["modelled, not placed: a placed water of the same structure within 2.4 A"] = int(((cls == "modelled, not placed") & close).sum())
    T["classes"]["new: no deposited water of any structure within 2.4 A"] = int(((cls == "new") & (near > MIN_SEP)).sum())
    # ---- new sites under three definitions, each site once
    ab = np.array([s["best_tier"] in ("A", "B") for s in S])
    peak = np.array([bool(s["n_density_peak"]) and int(s["n_density_peak"]) > 0 for s in S])
    nodep = ndep == 0
    T["new_sites"] = {}
    for name, m in zip(NEW_KINDS, (nodep, cls == "new", (cls == "new") & (near > MIN_SEP))):
        T["new_sites"][name] = {"placed_in": [int((m & (npl >= j)).sum()) for j in (1, 2, 3)], "by_n": [int((m & (npl == j)).sum()) for j in range(1, 6)],
                                "2+ tier_AB": int((m & (npl >= 2) & ab).sum()), "2+ peak": int((m & (npl >= 2) & peak).sum()),
                                "2+ tier_AB_peak": int((m & (npl >= 2) & ab & peak).sum()), "1 tier_AB": int((m & (npl == 1) & ab).sum()),
                                "1 tier_AB_peak": int((m & (npl == 1) & ab & peak).sum()),
                                "random_order": [d["new"][name] for d in D["random_order_sites"]]}
    # ---- single-structure new sites: what the other structures have at the place
    room, states = Counter(), Counter()
    for s in S:
        if s["class"] == "new" and s["n_placed"] == "1":
            for p in IDS:
                states[s[f"{p}_state"]] += 1
                if s[f"{p}_state"] == "room":
                    room[s[f"{p}_room"]] += 1
    single = [s for s in S if s["class"] == "new" and s["n_placed"] == "1"]
    T["single_new_sites"] = {"sites": len(single), "cells": dict(states), "room": {k: room.get(k, 0) for k in ROOM},
                             "sites_with_a_water_near_elsewhere": sum(any(s[f"{p}_room"] in ROOM[:2] for p in IDS) for s in single),
                             "sites_not_comparable": sum(all(s[f"{p}_state"] in ("placed", "not comparable", "no room") for p in IDS) for s in single)}
    # ---- the list's own flags, counted per site
    site_of = {s["site"]: i for i, s in enumerate(S)}
    wi = np.array([site_of[w["site"]] for w in W])
    ev = np.array([w["evidence"] for w in W])
    tier = np.array([w["tier"] for w in W])
    isnew = np.array([e.startswith("new") for e in ev])
    flag = np.array([bool(w["other_structures"]) for w in W])
    nod = np.array([int(w["n_other_deposited"]) for w in W])
    nop = np.array([int(w["n_other_placed"]) for w in W])
    noc = np.array([int(w["n_other_comparable"]) for w in W])

    def once(m):
        return {"waters": int(m.sum()), "sites": int(len(np.unique(wi[m]))), "sites_placed_in_2": int(len(np.unique(wi[m & (nop >= 1)])))}

    tab = np.isin(tier, ("A", "B"))
    T["modelled_elsewhere"] = {"list flag, all tiers": once(isnew & flag), "list flag, tier A/B": once(isnew & flag & tab),
                               "site, all tiers": once(isnew & (nod >= 1)), "site, tier A/B": once(isnew & (nod >= 1) & tab),
                               "flag without site": int((isnew & flag & (nod == 0)).sum()), "site without flag": int((isnew & ~flag & (nod >= 1)).sum())}
    own = ev == "own model"
    has_own = np.array([S[i][f"{w['structure']}_state"] == "placed + deposited" for i, w in zip(wi, W)])
    dist = np.array([float(S[i][f"{w['structure']}_dist"] or "nan") for i, w in zip(wi, W)])
    other_dep = np.array([bool(own[k] and has_own[k] and S[i][f"{w['structure']}_deposited"] != w["own_water"]) for k, (i, w) in enumerate(zip(wi, W))])
    far = ~own & has_own
    T["own_model"] = {"list": int(own.sum()), "site": int(has_own.sum()), "list not site": int((own & ~has_own).sum()), "site not list": int(far.sum()),
                      "site not list, median distance": float(np.median(dist[far])), "site not list, largest distance": float(dist[far].max()),
                      "site not list, beside a modelled water": int((far & (ev == "beside a modelled water")).sum()),
                      "beside a modelled water": int((ev == "beside a modelled water").sum()),
                      "own model, another deposited water in the site": int(other_dep.sum())}
    # ---- agreement against chance (direct: a water carried into another structure, a placed water within 1 A there)
    R = {}
    for key in ("all", "new"):
        R[key] = {}
        ro, roa = pooled(D["random order"], key), pooled(D["random order, all lists"], key)
        rc = {p: D["random cavity points"][p][key] for p in IDS}
        for t in TIERS:
            te = D["tested"][key][t]
            R[key][t] = {"n": sum(v["n"] for v in te.values()), "comparable": sum(v["comparable"] for v in te.values()),
                         "placed_1": sum(v["placed_1"] for v in te.values()), "placed_2": sum(v["placed_2"] for v in te.values()),
                         "random_order_1": weighted_chance(te, ro), "random_order_2": weighted_chance(te, ro, "placed_2"),
                         "random_all_1": weighted_chance(te, roa), "random_all_2": weighted_chance(te, roa, "placed_2"),
                         "random_points_1": weighted_chance(te, rc), "random_points_2": weighted_chance(te, rc, "placed_2")}
    T["agreement_vs_chance"] = R
    te = D["tested"]["all"]["All"]
    T["by_radius"] = {}
    wsum = sum(te[p]["comparable"] for p in IDS)
    for r in RADII:
        k = str(r)
        num = lambda null: 100 * sum(te[p]["comparable"] * null(p)[1] / null(p)[0] for p in IDS) / wsum  # noqa: E731
        T["by_radius"][k] = {"tested": num(lambda p: D["tested_by_radius"][p][k]),
                             "random order": num(lambda p: [sum(d[p]["by_radius"][k][x] for d in D["random order"]) for x in (0, 1)]),
                             "random cavity points": num(lambda p: D["random cavity points"][p]["by_radius"][k])}
    T["pairs"] = {s: {t: {"tested": te[s]["pairs"][t], "random order": [sum(d[s]["all"]["pairs"][t][x] for d in D["random order"]) for x in range(3)]}
                      for t in IDS if t != s} for s in IDS}
    # ---- what agreement adds inside a tier
    st = np.array([w["structure"] for w in W])
    score = np.array([float(w["score"]) for w in W])
    pk = np.array([int(w["density_peak"]) for w in W]).astype(float)
    dop = np.array([int(w["direct_other_placed"]) for w in W])
    ncomp = np.array([int(w["direct_other_comparable"]) for w in W])
    comp = ncomp >= 1
    around = np.array([float(w["own_waters_around"]) for w in W])
    V = {}

    def pair(m, group, extras=()):
        mn = m & isnew
        ex = lambda mm: [(v[mm], how) for v, how in extras]  # noqa: E731
        return {"own_model": at_equal_score(st[m], score[m], group[m], own[m], wi[m], ex(m)),
                "new_peak": at_equal_score(st[mn], score[mn], group[mn], pk[mn], wi[mn], ex(mn))}

    region = [(around, "thirds")]
    for t in TIERS:
        m = comp & (np.ones(len(W), bool) if t == "All" else tier == t)
        row = {}
        for name, g in (("0", dop == 0), ("1", dop == 1), ("2+", dop >= 2)):
            row[name] = {"n": int((m & g).sum()), "own_model": int((m & g & own).sum()), "new": int((m & g & isnew).sum()), "new_peak": int((m & g & isnew & (pk > 0)).sum()),
                         "median_own_waters_around": float(np.median(around[m & g])) if (m & g).any() else None}
        row["equal_score"] = pair(m, dop >= 1)
        row["equal_score_and_region"] = pair(m, dop >= 1, region)
        V[t] = row
    T["value_of_agreement"] = V
    T["value_by_structure"] = {p: pair(comp & (st == p), dop >= 1, region) for p in IDS}
    T["value_tiers_AB_by_structure"] = {p: pair(comp & (st == p) & tab, dop >= 1, region) for p in IDS}
    tr = [np.concatenate([np.array(d[p]) for p in IDS]) for d in D["tested_against_random_order"]]
    T["value_checks"] = {"equal score, region and number of comparable structures": pair(comp, dop >= 1, [(around, "thirds"), (ncomp, "exact")]),
                         "two or more others against exactly one": pair(comp & (dop >= 1), dop >= 2, region),
                         "without 6YJ4": pair(comp & (st != "6YJ4"), dop >= 1, region),
                         "without 8OM1": pair(comp & (st != "8OM1"), dop >= 1, region),
                         "against the random-order lists of the other structures": [pair(comp, x >= 1, region) for x in tr],
                         "comparable with all four, %": {"placed by 1+ others": 100 * float((ncomp[comp & (dop >= 1)] == 4).mean()),
                                                         "placed by none": 100 * float((ncomp[comp & (dop == 0)] == 4).mean())}}
    scomp = noc >= 1
    T["site_vs_direct"] = {"site_placed_1": int((scomp & (nop >= 1)).sum()), "site_comparable": int(scomp.sum()),
                           "direct_placed_1": int((comp & (dop >= 1)).sum()), "direct_comparable": int(comp.sum())}
    # ---- deposited waters: by plain distance to the nearest placed water of their structure, and by site
    dep = {"internal": Counter(), "other": Counter()}
    for s in S:
        for p in IDS:
            if s[f"{p}_deposited"]:
                c = dep["internal" if s[f"{p}_internal"] == "1" else "other"]
                d = float(s[f"{p}_to_placed"])
                c["all"] += 1
                c["within 1 A" if d <= LINK_R else "1 to 2.4 A" if d <= MIN_SEP else "none within 2.4 A"] += 1
                if s[f"{p}_state"] == "placed + deposited":
                    c["site: placed here within 1 A" if float(s[f"{p}_dist"]) <= LINK_R else "site: placed here, further"] += 1
                else:
                    elsewhere = any(s[f"{q}_state"].startswith("placed") for q in IDS if q != p)
                    c["site: placed only in another structure" if elsewhere else "site: placed nowhere"] += 1
                    c["site: not placed here, a placed water 1 to 2.4 A away"] += LINK_R < d <= MIN_SEP
    T["deposited"] = {k: dict(v) for k, v in dep.items()}
    T["deposited"]["tied"] = {"the lists": D["tied"], "random order": [d["tied"] for d in D["random_order_sites"]]}
    inter = np.array([any(s[f"{p}_internal"] == "1" for p in IDS) for s in S])
    T["missed"] = {str(k): {"n": int(((npl == 0) & (ndep == k)).sum()), "inside_a_cavity": int(((npl == 0) & (ndep == k) & inter).sum()),
                            "placed_within_2.4": int(((npl == 0) & (ndep == k) & close).sum())} for k in range(1, 6)}
    # ---- per structure
    P = {}
    for p in IDS:
        stt = np.array([s[f"{p}_state"] for s in S])
        rm = np.array([s[f"{p}_room"] for s in S])
        od = np.array([sum("deposited" in s[f"{q}_state"] for q in IDS if q != p) for s in S])
        P[p] = {"deposited": sum("deposited" in x for x in stt), "placed": sum(x.startswith("placed") for x in stt),
                "placed, modelled in another structure": int(((stt == "placed") & (od >= 1)).sum()),
                "room, modelled in another structure": int(((stt == "room") & (od >= 1)).sum()),
                **{f"room: {k}": int(((stt == "room") & (od >= 1) & (rm == k)).sum()) for k in ROOM},
                "placed, new site, also placed in another": int(((stt == "placed") & (cls == "new") & (npl >= 2)).sum()),
                "placed, new site, alone": int(((stt == "placed") & (cls == "new") & (npl == 1)).sum())}
    T["by_structure"] = P
    size = npl + ndep
    T["spread"] = {"sites with 2+ waters": int((size >= 2).sum()), "largest site": int(size.max()), "largest spread": float(sp.max()),
                   **{f"over {r}": {"sites": int((sp > r).sum()), "waters": int(size[sp > r].sum())} for r in (1.0, 1.5, 2.0, 2.4)}}
    return json.loads(json.dumps(T, default=lambda o: o.item()))


def pct(a, b):
    return f"{100 * a / b:.1f}" if b else "-"


def rng_(xs):
    return f"{min(xs)}-{max(xs)}" if min(xs) != max(xs) else str(xs[0])


def iv(e):
    return "-" if e is None else f"{e['diff']:+.1f} ({e['lo']:+.1f}, {e['hi']:+.1f})"


def render_md(S, W, J):
    if "tables" not in J:
        return ""
    T, D = J["tables"], J["controls"]
    lk, cl = D["links"], T["classes"]
    # page 2 (a list given with --list-note): three sentences that were worded for the older list's numbers give the numbers instead.
    # Pages without the mark keep their sentences, so the older folders still equal their rendering.
    v2 = J["settings"].get("page", 1) >= 2
    L = ["# Water sites across the five Complex I structures", "",
         f"{D['waters']['placed']} placed waters (the second-stage list, `{J['settings']['list']}`) and {D['waters']['deposited']} deposited waters, "
         f"grouped into **{D['sites']} sites**. A site holds at most one placed and one deposited water per structure.", "",
         *([J["settings"]["list_note"], ""] if J["settings"].get("list_note") else []),
         f"Two waters are linked when one, carried into the other's structure by a local C-alpha fit, lies within {J['settings']['link_radius']:.0f} A of it "
         f"(or a placed and a deposited water of one structure within {J['settings']['link_radius']:.0f} A). {lk['n']} links. Linked without a rule, "
         f"{lk['plain_sites_with_two_of_a_kind']} groups ({lk['waters_in_them']} waters) would hold two waters of one structure; adding links shortest "
         f"first and skipping {lk['skipped']} of them splits those groups into {lk['sites_after_split']} sites.", "",
         "A site is a group at the 1 A scale, not a place: two waters 1 to 2.4 A apart are usually in two sites. The columns `nearest_deposited`, "
         "`<structure>_to_placed` and `<structure>_to_deposited` say what lies within 2.4 A.", "",
         "## Sites by how many structures place and model them", "",
         "| placed in | modelled in 0 | 1 | 2 | 3 | 4 | 5 | all |", "|---|---|---|---|---|---|---|---|"]
    for i, r in enumerate(T["composition"]):
        L.append(f"| {i} structures | " + " | ".join(str(x) if (i or j) else "-" for j, x in enumerate(r)) + f" | {sum(r)} |")
    L.append("| all | " + " | ".join(str(sum(r[j] for r in T["composition"])) for j in range(6)) + f" | {D['sites']} |")
    L += ["", "| Kind of site (column `class`) | sites |", "|---|---|",
          f"| modelled + placed (a structure has both in the site) | {cl['modelled + placed']} |",
          f"| modelled, placed elsewhere (only structures that do not model it place it) | {cl['modelled, placed elsewhere']} |",
          f"| modelled, not placed | {cl['modelled, not placed']} |",
          f"| - of those, a placed water of the same structure 1 to 2.4 A from the deposited water | {cl['modelled, not placed: a placed water of the same structure within 2.4 A']} |",
          f"| beside a modelled water (no deposited water in the site, but a placed water within 2.4 A of one in its structure) | {cl['beside a modelled water']} |",
          f"| new (no deposited water in the site, every placed water more than 2.4 A from the deposited waters of its structure) | {cl['new']} |",
          f"| - of those, no deposited water of any structure within 2.4 A of the carried positions | {cl['new: no deposited water of any structure within 2.4 A']} |"]
    ns, ro = T["new_sites"], D["random_order_sites"]
    L += ["", "## New sites, each counted once, against random-order lists", "",
          "Random order: the same grouping with every list replaced by its random-order list (the first stage's p >= 0.5 points placed in a random order, three draws; "
          "deposited waters unchanged). This is what the first stage gives before any ordering.", "",
          "| Definition of a new site | placed in | the lists | random order |", "|---|---|---|---|"]
    for name in NEW_KINDS:
        for j, lab in enumerate(("1 or more structures", "2 or more", "3 or more")):
            L.append(f"| {name if j == 0 else ''} | {lab} | {ns[name]['placed_in'][j]} | {rng_([r[j] for r in ns[name]['random_order']])} |")
    c0 = T["composition"]
    f2 = lambda c: sum(c[i][j] for i in range(2, 6) for j in range(1, 6))  # noqa: E731
    f0 = lambda c: sum(c[0][j] for j in range(1, 6))  # noqa: E731
    L += [f"| modelled sites | placed in 2 or more | {f2(c0)} | {rng_([f2(r['composition']) for r in ro])} |",
          f"| modelled sites | placed nowhere | {f0(c0)} | {rng_([f0(r['composition']) for r in ro])} |",
          f"| all sites | | {D['sites']} | {rng_([r['sites'] for r in ro])} |",
          f"| placed waters | | {D['waters']['placed']} | {rng_([r['placed'] for r in ro])} |"]
    k = NEW_KINDS[1]
    L += ["", f"By the second definition (the column `class` = new): {ns[k]['placed_in'][0]} new sites, {ns[k]['placed_in'][1]} placed in two or more structures; of those "
          f"{ns[k]['2+ tier_AB']} have a tier A or B water, {ns[k]['2+ peak']} a density peak in a structure that places them, {ns[k]['2+ tier_AB_peak']} both. "
          f"Placed in one structure: {ns[k]['by_n'][0]} ({ns[k]['1 tier_AB']} tier A or B, {ns[k]['1 tier_AB_peak']} also with a density peak).", "",
          f"By the third definition: {ns[NEW_KINDS[2]]['placed_in'][1]} placed in two or more, {ns[NEW_KINDS[2]]['2+ tier_AB']} with a tier A or B water, "
          f"{ns[NEW_KINDS[2]]['2+ tier_AB_peak']} also with a density peak."]
    sn = T["single_new_sites"]
    rtot = sum(sn["room"].values())
    L += ["", f"The {sn['sites']} new sites placed in one structure: what the other four structures have at the carried position ({sum(sn['cells'].values()) - sn['sites']} cells)", "",
          "| the other structure | cells |", "|---|---|",
          f"| cannot be compared (no fit) | {sn['cells'].get('not comparable', 0)} |", f"| no room (a protein atom within 2 A) | {sn['cells'].get('no room', 0)} |",
          f"| room | {rtot} |"] + [f"| - {k} | {v} ({pct(v, rtot)}%) |" for k, v in sn["room"].items()]
    L += ["", f"{sn['sites_with_a_water_near_elsewhere']} of these sites have a water of another structure within 2.4 A of the carried position; "
          f"{sn['sites_not_comparable']} cannot be compared with any other structure. " + (
              "'Room without a water' is rarely a disagreement: the place is mostly outside the other structure's search grid, or its water sits 1 to 2.4 A away." if not v2 else
              f"In {pct(rtot - sn['room'].get('scored below 0.5', 0) - sn['room'].get('open', 0), rtot)}% of the room cells the place is outside the other structure's search "
              f"grid or a water of that structure lies within 2.4 A; in {pct(sn['room'].get('scored below 0.5', 0) + sn['room'].get('open', 0), rtot)}% that structure's own "
              "networks score the place below 0.5 or leave it open, which is a disagreement between the two lists.")]
    m = T["modelled_elsewhere"]
    L += ["", "## New waters that another structure models, per water and per site", "",
          "| | waters (rows of the list) | sites | of those sites, placed in 2+ structures |", "|---|---|---|---|"]
    for k in ("list flag, all tiers", "list flag, tier A/B", "site, all tiers", "site, tier A/B"):
        L.append(f"| {k} | {m[k]['waters']} | {m[k]['sites']} | {m[k]['sites_placed_in_2']} |")
    om = T["own_model"]
    L += ["", f"'List flag' is the list's own column (a deposited water of another structure within 1 A of the carried position). 'Site' asks whether the water's site "
          f"holds a deposited water of another structure. {m['flag without site']} flagged waters are in a site without one (the link was skipped: that deposited water "
          f"is in a neighbouring site), and {m['site without flag']} unflagged waters are in a site with one (reached through a third structure, or from the other direction).",
          "", f"Own model: {om['list']} placed waters lie within 1 A of a deposited water of their own structure (the list's definition, and the one behind "
          f"'recovered'). {om['site']} share a site with one. The extra {om['site not list']} are 1 to {om['site not list, largest distance']:.1f} A "
          f"from it (median {om['site not list, median distance']:.2f} A) and are joined to it through a water of another structure; "
          f"{om['site not list, beside a modelled water']} of them are among the list's {om['beside a modelled water']} 'beside a modelled water'. "
          f"They are not counted as recovered anywhere. {om['list not site']} waters within 1 A are in a neighbouring site (joining the two would put two waters of one structure "
          f"into one site), and {om['own model, another deposited water in the site']} own-model waters share their site with a different deposited water of their structure. "
          "The site table gives the distance in `<structure>_dist`."]
    R = T["agreement_vs_chance"]
    L += ["", "## Do the lists of different structures agree more than chance", "",
          "A placed water is carried into the other four structures; counted are waters that can be compared with at least one of them (the fit works, and there is room or a "
          "water at the place). Three chance levels, all weighted to the structures the tested waters come from: this structure's points in a random order against the other "
          "structures' lists as they are; all five lists in a random order; random cavity points away from the deposited waters.", "",
          "| Waters | tier | comparable | another structure places a water within 1 A (%) | random order, this structure | random order, all lists | random cavity points | "
          "two or more others (%) | random order, this structure |", "|---|---|---|---|---|---|---|---|---|"]
    for key in ("all", "new"):
        for t in TIERS:
            r = R[key][t]
            L.append(f"| {key} | {t} | {r['comparable']} | {pct(r['placed_1'], r['comparable'])} | {r['random_order_1']:.1f} | {r['random_all_1']:.1f} | "
                     f"{r['random_points_1']:.1f} | {pct(r['placed_2'], r['comparable'])} | {r['random_order_2']:.1f} |")
    L += ["", "The same at larger radii (all placed waters):", "", "| another structure's placed water within | the lists (%) | random order, this structure | random cavity points |",
          "|---|---|---|---|"]
    L += [f"| {r} A | {v['tested']:.1f} | {v['random order']:.1f} | {v['random cavity points']:.1f} |" for r, v in T["by_radius"].items()]
    sd = T["site_vs_direct"]
    L += ["", "The lists agree on where water is; the order adds agreement on the exact position (within 1 A), and nothing at 2 A." if not v2 else
          "The lists minus the random order of the same structure, in points (from the rounded numbers of the table): "
          + ", ".join(f"{round(v['tested'], 1) - round(v['random order'], 1):+.1f} at {r} A" for r, v in T["by_radius"].items()) + ".", "",
          f"Counted by site instead (the table files): {pct(sd['site_placed_1'], sd['site_comparable'])}% of {sd['site_comparable']} comparable waters share their site with a "
          f"placed water of another structure (direct count above: {pct(sd['direct_placed_1'], sd['direct_comparable'])}% of {sd['direct_comparable']}). A site also joins waters "
          "through a deposited water or a third structure, so it counts more.", "",
          "Share of a structure's placed waters that the other structure also places, where the two can be compared (random order, this structure, in brackets):", "",
          "| from \\ in | " + " | ".join(IDS) + " |", "|---|" + "---|" * len(IDS)]
    for s in IDS:
        cells = []
        for t in IDS:
            if s == t:
                cells.append("-")
            else:
                p = T["pairs"][s][t]
                cells.append(f"{pct(p['tested'][1], p['tested'][0])} ({pct(p['random order'][1], p['random order'][0])})")
        L.append(f"| {s} | " + " | ".join(cells) + " |")
    V = T["value_of_agreement"]
    L += ["", "## What agreement adds inside a tier", "",
          "Waters comparable with at least one other structure, split by the number of other structures that place a water within 1 A of the carried position (counted "
          "directly, not through the sites, so that a deposited water cannot be the link). 'Own model' = the structure's own deposited model has a water within 1 A. "
          "'Density peak' is for new waters only (no deposited water within 2.4 A). 'Waters around' = median number of the structure's own deposited waters 2.4 to 8 A away.", "",
          "| Tier | others placing | waters | own model (%) | new waters | density peak (%) | waters around |", "|---|---|---|---|---|---|---|"]
    for t in TIERS:
        for g in ("0", "1", "2+"):
            r = V[t][g]
            L.append(f"| {t} | {g} | {r['n']} | {pct(r['own_model'], r['n'])} | {r['new']} | {pct(r['new_peak'], r['new'])} | {r['median_own_waters_around']:.0f} |")
    L += ["", f"Placed by 1+ others minus placed by none, in points (95% interval from resampling sites, {J['settings']['draws']} draws): at equal score (inside one structure and one "
          "score band), and also at an equal number of own deposited waters around (thirds per structure), because well-ordered regions have more modelled waters, more density "
          "peaks and more agreement at once.", "",
          "| Tier | own model, equal score | equal score and region | density peak of new waters, equal score | equal score and region |", "|---|---|---|---|---|"]
    for t in TIERS:
        L.append(f"| {t} | {iv(V[t]['equal_score']['own_model'])} | {iv(V[t]['equal_score_and_region']['own_model'])} | {iv(V[t]['equal_score']['new_peak'])} | "
                 f"{iv(V[t]['equal_score_and_region']['new_peak'])} |")
    L += ["", "By structure (equal score and region):", "", "| Structure | own model, all tiers | density peak of new waters, all tiers | own model, tiers A and B | density peak, tiers A and B |",
          "|---|---|---|---|---|"]
    for p in IDS:
        b, ab = T["value_by_structure"][p], T["value_tiers_AB_by_structure"][p]
        L.append(f"| {p} | {iv(b['own_model'])} | {iv(b['new_peak'])} | {iv(ab['own_model'])} | {iv(ab['new_peak'])} |")
    vc = T["value_checks"]
    L += ["", "| Variant (all tiers, equal score and region) | own model | density peak of new waters |", "|---|---|---|"]
    for k in ("equal score, region and number of comparable structures", "two or more others against exactly one", "without 6YJ4", "without 8OM1"):
        L.append(f"| {k} | {iv(vc[k]['own_model'])} | {iv(vc[k]['new_peak'])} |")
    rr = vc["against the random-order lists of the other structures"]
    L.append(f"| agreement with the random-order lists of the other structures (3 draws) | {min(e['own_model']['diff'] for e in rr):+.1f} to {max(e['own_model']['diff'] for e in rr):+.1f} | "
             f"{min(e['new_peak']['diff'] for e in rr):+.1f} to {max(e['new_peak']['diff'] for e in rr):+.1f} |")
    c4 = vc["comparable with all four, %"]
    L += ["", f"The two groups differ in how many structures they can be compared with: {c4['placed by 1+ others']:.0f}% of the waters placed by 1+ others can be compared with all four, "
          f"{c4['placed by none']:.0f}% of the others (the first variant row holds this equal)."]
    d = T["deposited"]
    kinds = ("within 1 A", "1 to 2.4 A", "none within 2.4 A")
    L += ["", "## Deposited waters: the nearest placed water of the same structure", "",
          "| Deposited waters | all | within 1 A (recovered) | 1 to 2.4 A | none within 2.4 A |", "|---|---|---|---|---|"]
    for k, name in (("internal", "inside a cavity (the waters the model is scored on)"), ("other", "outside the cavities")):
        L.append(f"| {name} | {d[k]['all']} | " + " | ".join(f"{d[k].get(x, 0)} ({pct(d[k].get(x, 0), d[k]['all'])}%)" for x in kinds) + " |")
    ti = d["tied"]
    miss = d["internal"]["all"] - d["internal"].get("within 1 A", 0)
    L += ["", "Misses are positional, not absences. By site the same waters read:" if not v2 else
          f"Of the {miss} deposited waters inside a cavity that are not recovered, {d['internal'].get('1 to 2.4 A', 0)} ({pct(d['internal'].get('1 to 2.4 A', 0), miss)}%) have a "
          "placed water of their structure 1 to 2.4 A away. By site the same waters read:", "",
          "| Deposited waters | placed water of the structure in the site, within 1 A | in the site, further | site placed only in another structure | site placed nowhere |",
          "|---|---|---|---|---|"]
    for k, name in (("internal", "inside a cavity"), ("other", "outside the cavities")):
        L.append(f"| {name} | " + " | ".join(str(d[k].get("site: " + x, 0)) for x in ("placed here within 1 A", "placed here, further", "placed only in another structure", "placed nowhere")) + " |")
    L += ["", f"'Placed nowhere' and 'placed only in another structure' are statements about the 1 A site, not about the place: "
          f"{d['internal'].get('site: not placed here, a placed water 1 to 2.4 A away', 0)} of those "
          f"{d['internal'].get('site: placed only in another structure', 0) + d['internal'].get('site: placed nowhere', 0)} internal waters have a placed water of their structure 1 to 2.4 A away. "
          f"Of the {ti['the lists'][1]} internal waters missed by 1 to 2.4 A, {ti['the lists'][0]} ({pct(*ti['the lists'])}%) share a site with a placed water of their structure; "
          f"random-order lists give {', '.join(pct(*x) for x in ti['random order'])}% (of {rng_([x[1] for x in ti['random order']])}), so the tie is what the grouping does, not evidence."]
    L += ["", "Sites modelled but placed in no structure:", "", "| modelled in | sites | with a water inside a cavity | a placed water of the same structure 1 to 2.4 A from a deposited one |",
          "|---|---|---|---|"]
    L += [f"| {k} | {T['missed'][str(k)]['n']} | {T['missed'][str(k)]['inside_a_cavity']} | {T['missed'][str(k)]['placed_within_2.4']} |" for k in range(1, 6)]
    P = T["by_structure"]
    cols = list(P[IDS[0]])
    L += ["", "## Per structure", "", "| Structure | " + " | ".join(cols) + " |", "|---|" + "---|" * len(cols)]
    L += [f"| {p} | " + " | ".join(str(P[p][c]) for c in cols) + " |" for p in IDS]
    sp, se = T["spread"], D["sensitivity"]
    L += ["", "## How firm the grouping is", "",
          f"- Sites are chains of 1 A links. Of {sp['sites with 2+ waters']} sites with two or more waters, the two furthest waters (carried into one structure) are more than 1.5 A apart in "
          f"{sp['over 1.5']['sites']} sites ({sp['over 1.5']['waters']} waters), more than 2 A in {sp['over 2.0']['sites']} ({sp['over 2.0']['waters']}), more than 2.4 A in "
          f"{sp['over 2.4']['sites']} ({sp['over 2.4']['waters']}); largest {sp['largest spread']:.2f} A. The largest site has {sp['largest site']} waters. Column `spread`.",
          "- Number of sites by link radius: " + ", ".join(f"{r} A: {v['sites']}" for r, v in se["radius"].items()) + ".",
          f"- Order of the links: with {JITTER} A of noise on the link lengths, {rng_([x['waters_with_other_site_mates'] for x in se['jitter']])} of the {D['waters']['all']} waters "
          f"get other site-mates (three draws; sites {rng_([x['sites'] for x in se['jitter']])}). The split inside the {lk['plain_sites_with_two_of_a_kind']} chained groups is arbitrary at that level."]
    top = [s for s in S if s["class"] == "new" and int(s["n_placed"]) >= 4][:15]
    L += ["", "## New sites placed in most structures (first 15)", "", "| Site | placed in | nearest deposited water (A) | " + " | ".join(IDS) + " |", "|---|---|---|" + "---|" * len(IDS)]
    for s in top:
        L.append(f"| {s['site']} | {s['n_placed']} | {float(s['nearest_deposited']):.1f} | " + " | ".join(
            (f"rank {s[p + '_rank']} {s[p + '_tier']}, {s[p + '_residue']}" if s[f"{p}_rank"] else s[f"{p}_state"]) for p in IDS) + " |")
    L += ["", "Files: `complex1_sites.csv` (one row per site: class, counts, best tier and score, nearest deposited water, spread; per structure its state, why a room cell has no water, "
          "rank, tier, score, deposited water, cavity flag, distance placed to deposited, distance to the nearest placed and deposited water of that structure, coordinates, nearest "
          "protein atom), `complex1_waters_sites.csv` (the list with the site of every water, its class, and the number of other structures that place / model / can be compared), `sites.json`."]
    return "\n".join(L) + "\n"


# ----------------------------------------------------------------------------- check
def geometry(a):
    X = XS.Complexes(a.ci_dir)
    N, n = load_nodes(a, X)
    Cy, parts = load_carry(a), first_stage(a)
    print("carrying every water again and running the controls again (about 4 minutes)", flush=True)
    return {"X": X, "N": N, "n": n, "Cy": Cy, "parts": parts, "ctx": context(N, Cy, parts), "links": all_links(N, Cy), "carry": fresh_carry(X, N),
            "controls": controls(a, X, N, Cy, parts)}


def carry_differs(store, fresh):
    """largest difference between the stored and the freshly carried positions; flags that differ"""
    worst, flags = 0.0, 0
    for k, v in fresh.items():
        if k not in store or store[k].shape != v.shape:
            return float("inf"), -1
        if k.endswith(":xyz"):
            f = fresh[k[:-3] + "fitted"]
            if f.any():
                worst = max(worst, float(np.abs(store[k][f] - v[f]).max()))
        elif k.endswith(":fitted") or k.endswith(":ok"):
            flags += int((store[k] != v).sum())
    return worst, flags


def run_checks(a, d, G, store=None, list_dir=None):
    """The files in folder d against the list, the structures, the carried positions and the controls. Every line
    names the defect it is there to catch. Returns [(line, passed, detail)]."""
    N, n, Cy, links, ctx = G["N"], G["n"], G["Cy"], G["links"], G["ctx"]
    st, kind = ctx["st"], ctx["kind"]
    S, W = read_out(d)
    J = json.load(open(os.path.join(d, "sites.json")))
    ld = a.list if list_dir is None else list_dir
    out = []

    def say(name, ok, detail=""):
        out.append((name, bool(ok), detail))

    # 1. members of every row, as global water ids
    rank_i = {p: {r["rank"]: i for i, r in enumerate(N[p]["rows"])} for p in IDS}
    lab_i = {p: {x: j for j, x in enumerate(N[p]["water_label"])} for p in IDS}
    site_of, twice, unknown = np.full(n, -1), 0, 0
    for k, row in enumerate(S):
        for p in IDS:
            for key, table, base in ((f"{p}_rank", rank_i[p], 0), (f"{p}_deposited", lab_i[p], N[p]["n_placed"])):
                if row[key]:
                    if row[key] not in table:
                        unknown += 1
                        continue
                    g = N[p]["off"] + base + table[row[key]]
                    twice += site_of[g] >= 0
                    site_of[g] = k
    missing = int((site_of < 0).sum())
    say("every placed and every deposited water is in exactly one site [a water dropped, listed twice, or not of that structure]",
        missing == 0 and twice == 0 and unknown == 0, f"{n} waters, {len(S)} sites; missing {missing}, twice {twice}, unknown {unknown}")
    if missing:
        return out
    # 2-5. the grouping rule
    I, K, Dl = np.array([i for _, i, j in links]), np.array([j for _, i, j in links]), np.array([d_ for d_, i, j in links])
    same = site_of[I] == site_of[K]
    comp = components(n, I[same], K[same])
    apart = len(np.unique(np.c_[site_of, comp], axis=0)) - len(S)
    say("the waters of a site are joined by links of 1 A or less [a water put into a site it has no link to; two sites merged]", apart == 0,
        f"{int(same.sum())} links inside sites; {apart} sites fall apart")
    mask = np.zeros(len(S), np.int64)
    np.bitwise_or.at(mask, site_of, np.left_shift(1, st * 2 + kind))
    free = ~same & ((mask[site_of[I]] & mask[site_of[K]]) == 0)
    say("every link between two sites is one the rule has to skip: together they would hold two waters of one structure and kind [a site split in two; a water left out of its site]",
        free.sum() == 0, f"{int((~same).sum())} links between sites, {int(free.sum())} of them could be joined")
    parent, pm = list(range(n)), [1 << int(s * 2 + k) for s, k in zip(st, kind)]  # the links in order of length, written out again here

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    early = 0
    for e in np.argsort(Dl, kind="stable"):
        ri, rj = find(I[e]), find(K[e])
        if same[e]:
            if ri != rj:
                parent[rj] = ri
                pm[ri] |= pm[rj]
        else:
            early += (pm[ri] & pm[rj]) == 0  # at its turn the two groups could still be joined: a longer link was taken first
    say("each link between two sites was blocked at its turn: the groups made by the shorter links already held two waters of one structure and kind [links taken in another order]",
        early == 0, f"{early} links were free at their turn")
    lab, _ = build_sites(n, links, st, kind)
    moved = len(np.unique(np.c_[site_of, lab], axis=0)) - len(S)
    say("the sites equal a rebuild from the links, shortest first [files older than the list or the carried positions]", moved == 0 and lab.max() + 1 == len(S),
        f"rebuild gives {lab.max() + 1} sites; {moved} differ")
    # 6, 7. every cell
    want = site_rows(N, Cy, members_of(site_of), ctx)
    bad = Counter()
    for row, w in zip(S, want):
        for c in w:
            if c != "site" and row.get(c) != w[c]:
                bad[c.split("_", 1)[1] if c[:4] in IDS else c] += 1
    say("every cell equals the cell rebuilt from the site's waters: state, rank, tier, score, position, distances, nearest atom, cavity flag, class, counts, spread; "
        "cells without a water are empty [cells swapped between rows; a stale or edited cell]", sum(bad.values()) == 0 and list(S[0]) == list(want[0]),
        "; ".join(f"{k}: {v}" for k, v in bad.items()) or f"{len(S)} rows, {len(S[0])} columns")
    key = [(-int(r["n_placed"]), -int(r["n_deposited"]), -float(r["best_score"] or -1)) for r in S]
    say("sites are in the stated order and numbered in it [rows reordered or renumbered]", key == sorted(key) and [r["site"] for r in S] == [f"S{k + 1:05d}" for k in range(len(S))])
    # 8, 9. the waters file
    base = list(csv.DictReader(open(os.path.join(ld, "complex1_waters.csv"))))
    cols = list(base[0])
    same_rows = len(W) == len(base) and list(W[0]) == cols + list(ADDED) and all(all(w[c] == b[c] for c in cols) for w, b in zip(W, base))
    say("the waters file is the list, row for row, with columns added [a row lost, reordered or edited]", same_rows, f"{len(W)} rows, {len(cols)} columns of the list")
    if not same_rows:
        return out
    wrong = Counter()
    n_dir = {p: (np.zeros(N[p]["n_placed"], int), np.zeros(N[p]["n_placed"], int)) for p in IDS}
    for p in IDS:  # direct agreement by another route: all waters within the radius, not the nearest one
        kp = N[p]["n_placed"]
        for t in IDS:
            if t == p:
                continue
            fit, xyz = Cy[f"{p}>{t}:fitted"][:kp], Cy[f"{p}>{t}:xyz"][:kp]
            hit_p, hit_d, f = np.zeros(kp, bool), np.zeros(kp, bool), np.flatnonzero(fit)
            hit_p[f] = [len(x) > 0 for x in cKDTree(N[t]["xyz"][:N[t]["n_placed"]]).query_ball_point(xyz[f], LINK_R)]
            hit_d[f] = [len(x) > 0 for x in cKDTree(N[t]["xyz"][N[t]["n_placed"]:]).query_ball_point(xyz[f], LINK_R)]
            c = fit & (Cy[f"{p}>{t}:ok"][:kp] | hit_p | hit_d)
            n_dir[p][0][:] += c
            n_dir[p][1][:] += c & hit_p
    pos = {p: 0 for p in IDS}
    for w in W:
        p = w["structure"]
        i = pos[p]
        pos[p] += 1
        row = S[site_of[N[p]["off"] + i]]
        other = [t for t in IDS if t != p]
        wrong["site"] += w["site"] != row["site"]
        wrong["site_class"] += w["site_class"] != row["class"]
        wrong["n_other_placed"] += int(w["n_other_placed"]) != sum(row[f"{t}_state"].startswith("placed") for t in other)
        wrong["n_other_deposited"] += int(w["n_other_deposited"]) != sum("deposited" in row[f"{t}_state"] for t in other)
        wrong["n_other_comparable"] += int(w["n_other_comparable"]) != sum(row[f"{t}_state"] not in ("not comparable", "no room") for t in other)
        wrong["direct_other_comparable"] += int(w["direct_other_comparable"]) != n_dir[p][0][i]
        wrong["direct_other_placed"] += int(w["direct_other_placed"]) != n_dir[p][1][i]
    for p in IDS:  # deposited waters around, by all distances
        nn = N[p]
        kp = nn["n_placed"]
        dd = np.linalg.norm(nn["xyz"][:kp, None, :] - nn["xyz"][None, kp:, :], axis=2)
        cnt = ((dd > MIN_SEP) & (dd <= LOCAL_R)).sum(1)
        wrong["own_waters_around"] += int((cnt != np.array([int(w["own_waters_around"]) for w in W if w["structure"] == p])).sum())
    say("every water's site and its counts of other structures follow from the site table and the carried positions [a water pointing at another site; an edited count]",
        sum(wrong.values()) == 0, "; ".join(f"{k}: {v}" for k, v in wrong.items() if v) or f"{len(W)} waters")
    # 10. the list's own columns against the sites: every difference has its reason in the coordinates
    off = {p: 0 for p in IDS}
    unexplained, n_list_only, n_site_only, n_other = 0, 0, 0, 0
    for w in W:
        p = w["structure"]
        i = off[p]
        off[p] += 1
        nn = N[p]
        mine = site_of[nn["off"] + i]
        row = S[mine]
        own = w["evidence"] == "own model"
        if row[f"{p}_deposited"]:
            dist = np.linalg.norm(nn["xyz"][i] - nn["xyz"][nn["n_placed"] + lab_i[p][row[f"{p}_deposited"]]])
            n_site_only += not own
            unexplained += (dist <= LINK_R) and not own  # within 1 A of a deposited water but not 'own model' in the list
            if own and row[f"{p}_deposited"] != w["own_water"]:  # the list's own water is another one: it has to be in another site
                n_other += 1
                unexplained += site_of[nn["off"] + nn["n_placed"] + lab_i[p][w["own_water"]]] == mine
        elif own:  # 'own model' in the list, but that deposited water is in another site: only if the two sites cannot be joined
            n_list_only += 1
            unexplained += (mask[mine] & mask[site_of[nn["off"] + nn["n_placed"] + lab_i[p][w["own_water"]]]]) == 0
    say("the list's 'own model' against the sites: differences are a deposited water more than 1 A away joined through another structure, or one in a site that cannot be joined "
        "with the water's site [a list whose evidence column contradicts its coordinates; sites that contradict the reviewed list]", unexplained == 0,
        f"in the list only {n_list_only}, by site only {n_site_only}, another deposited water in the site {n_other}, unexplained {unexplained}")
    # 11-13. the numbers from the two files
    D = J["controls"]
    tier = np.array([w["tier"] for w in W])
    new = np.array([w["evidence"].startswith("new") for w in W])
    dc = np.array([int(w["direct_other_comparable"]) for w in W]) >= 1
    dp = np.array([int(w["direct_other_placed"]) for w in W])
    diff = 0
    for key, sel in (("all", np.ones(len(W), bool)), ("new", new)):
        for t in TIERS:
            m = sel & dc & (np.ones(len(W), bool) if t == "All" else tier == t)
            te = D["tested"][key][t]
            diff += sum(v["comparable"] for v in te.values()) != m.sum() or sum(v["placed_1"] for v in te.values()) != (m & (dp >= 1)).sum() \
                or sum(v["placed_2"] for v in te.values()) != (m & (dp >= 2)).sum()
    say("the agreement counts in sites.json equal the per-water columns [summary and files from different runs]", diff == 0, f"{diff} of 10 rows differ")
    fresh = tables(S, W, D)
    wj = json.load(open(os.path.join(ld, "waters.json")))["tally_deposited"]["second-stage order"]
    rec = fresh["deposited"]["internal"]["within 1 A"]
    say("the recovered count from the coordinates in the site table equals the list's own tally [a table built from another list than the reported one]",
        rec == round(wj["recovered_pct"] * wj["n_internal"] / 100) and len(W) == wj["placed"], f"{rec} of {wj['n_internal']}")
    stale = [k for k in fresh if json.dumps(fresh[k], sort_keys=True) != json.dumps(J.get("tables", {}).get(k), sort_keys=True)]
    arr = fresh["composition"] == D["site_counts"]["composition"] and all(fresh["new_sites"][k]["placed_in"] == D["site_counts"]["new"][k] for k in NEW_KINDS)
    say("the tables in sites.json equal a recount from the two files, and the site counts from the files equal those from the grouping [tables older than the files; an edited number]",
        not stale and arr, "differ: " + ", ".join(stale) if stale else f"{len(fresh)} tables")
    # 14-16. what does not come from the two files
    odd = [k for k in G["controls"] if json.dumps(G["controls"][k], sort_keys=True) != json.dumps(D.get(k), sort_keys=True)]
    say("the links, totals, chance levels, random-order site tables and sensitivity numbers in sites.json equal a fresh run of them [an edited or stale control number]",
        not odd and set(D) == set(G["controls"]), "differ: " + ", ".join(odd) if odd else f"{len(G['controls'])} blocks")
    worst, flags = carry_differs(Cy if store is None else store, G["carry"])
    say("the stored carried positions equal a fresh carry of every water [a store from other structures or another fit]", worst < 1e-6 and flags == 0,
        f"largest difference {worst:.1e} A, {flags} flags differ")
    md = open(os.path.join(d, "sites.md")).read()
    say("sites.md is the rendering of the files [a report older than the tables; an edited number]", md == render_md(S, W, J), f"{len(md.splitlines())} lines")
    return out


def tampered(G, S, W, J):
    """broken copies: name -> (S, W, J, md or None, store or None, changes to the list or None). Each one is a defect
    the check has to catch."""
    num = {r["site"]: k for k, r in enumerate(S)}
    p, q = IDS[0], IDS[1]

    def fresh():
        return copy.deepcopy(S), copy.deepcopy(W), copy.deepcopy(J)

    def cells(x):
        return [c for c in S[0] if c.startswith(x + "_")]

    def recount(j, s=S, w=W):
        j["tables"] = tables(s, w, j["controls"])
        return j

    out = {}
    two = [k for k, r in enumerate(S) if r[f"{p}_state"] == "placed" and int(r["n_placed"]) >= 3 and int(r["n_deposited"]) == 0][:2]
    s, w, j = fresh()
    for c in cells(p):
        s[two[0]][c], s[two[1]][c] = s[two[1]][c], s[two[0]][c]
    for r in w:
        if r["structure"] == p and num[r["site"]] in two:
            r["site"] = S[two[1] if num[r["site"]] == two[0] else two[0]]["site"]
    out["a placed water moved to another site"] = (s, w, j)
    s, w, j = fresh()
    k = next(k for k, r in enumerate(S) if r[f"{p}_state"] == "deposited")
    s[k].update({f"{p}_deposited": "", f"{p}_internal": "", f"{p}_state": "room"})
    out["a deposited water dropped from the table"] = (s, w, j)
    s, w, j = fresh()
    k = next(k for k, r in enumerate(S) if r[f"{p}_state"] == "placed" and int(r["n_placed"]) == 2 and int(r["n_deposited"]) == 0)
    extra = {c: "" for c in S[0]}
    extra.update({c: s[k][c] for c in cells(p)})
    extra.update({"site": f"S{len(S) + 1:05d}", "class": s[k]["class"], "n_placed": "1", "n_deposited": "0", "n_room": "0", "n_no_room": "0", "n_not_comparable": "4",
                  "best_tier": s[k][f"{p}_tier"], "best_score": s[k][f"{p}_score"], "n_density_peak": "0", "nearest_deposited": s[k]["nearest_deposited"], "spread": "0.000"})
    for x in IDS[1:]:
        extra[f"{x}_state"] = "not comparable"
    for c in cells(p):
        s[k][c] = ""
    s[k].update({f"{p}_state": "room", "n_placed": "1", "n_room": str(int(s[k]["n_room"]) + 1)})
    s.append(extra)
    for r in w:
        if r["structure"] == p and r["site"] == S[k]["site"]:
            r["site"] = extra["site"]
    out["a site split in two"] = (s, w, j)
    s, w, j = fresh()
    ka = next(k for k, r in enumerate(S) if int(r["n_placed"]) == 1 and int(r["n_deposited"]) == 0 and r[f"{p}_state"] == "placed" and r[f"{q}_state"] == "not comparable")
    kb = next(k for k, r in enumerate(S) if int(r["n_placed"]) == 1 and int(r["n_deposited"]) == 0 and r[f"{q}_state"] == "placed" and r[f"{p}_state"] == "not comparable")
    for c in cells(q):
        s[ka][c] = S[kb][c]
    s[ka].update(n_placed="2", n_not_comparable=str(int(s[ka]["n_not_comparable"]) - 1))
    for r in w:
        if r["site"] == S[kb]["site"]:
            r["site"] = S[ka]["site"]
    del s[kb]
    out["two sites without a link merged"] = (s, w, j)
    s2, w2 = build(G["N"], G["Cy"], G["ctx"], G["links"][::-1])
    out["sites rebuilt with the links longest first, both files and the tables consistent"] = (s2, w2, recount(copy.deepcopy(J), s2, w2))
    s, w, j = fresh()
    s[10]["n_placed"] = str(int(s[10]["n_placed"]) - 1)
    out["a count column edited"] = (s, w, j)
    s, w, j = fresh()
    ka, kb = [k for k, r in enumerate(S) if r[f"{p}_score"]][:2]
    s[ka][f"{p}_score"], s[kb][f"{p}_score"] = S[kb][f"{p}_score"], S[ka][f"{p}_score"]
    out["scores swapped between two rows"] = (s, w, j)
    s, w, j = fresh()
    k = next(k for k, r in enumerate(S) if r[f"{p}_state"] == "room")
    s[k].update({f"{p}_state": "no room", f"{p}_room": "", "n_room": str(int(s[k]["n_room"]) - 1), "n_no_room": str(int(s[k]["n_no_room"]) + 1)})
    out["a state changed from room to no room"] = (s, w, j)
    s, w, j = fresh()
    k = next(k for k, r in enumerate(S) if r[f"{p}_room"] == ROOM[2])
    s[k][f"{p}_room"] = ROOM[3]
    out["a room cell changed from 'outside the search grid' to 'scored below 0.5', tables recounted"] = (s, w, recount(j, s, w))
    s, w, j = fresh()
    k = next(k for k, r in enumerate(S) if r[f"{p}_x"])
    s[k][f"{p}_x"] = f"{float(s[k][f'{p}_x']) + 0.5:.3f}"
    out["a position moved by 0.5 A"] = (s, w, j)
    s, w, j = fresh()
    k = next(k for k, r in enumerate(S) if r[f"{p}_state"] == "placed")
    s[k][f"{p}_dist"] = "0.800"
    out["a distance written into a cell that has no deposited water, tables recounted"] = (s, w, recount(j, s, w))
    s, w, j = fresh()
    k = next(k for k, r in enumerate(S) if r["class"] == "beside a modelled water")
    s[k]["class"] = "new"
    for r in w:
        if r["site"] == S[k]["site"]:
            r["site_class"] = "new"
    out["a site's class changed from 'beside a modelled water' to 'new' in both files, tables recounted"] = (s, w, recount(j, s, w))
    for col in ("n_other_placed", "direct_other_placed", "own_waters_around"):
        s, w, j = fresh()
        w[5][col] = str(int(w[5][col]) + 1)
        out[f"waters file: {col} edited"] = (s, w, j)
    s, w, j = fresh()
    w[5]["site"] = S[num[w[5]["site"]] + 1]["site"]
    out["waters file: a water pointed at another site"] = (s, w, j)
    s, w, j = fresh()
    w[5]["score"] = f"{float(w[5]['score']) / 2:.6f}"
    out["waters file: a score edited"] = (s, w, j)
    s, w, j = fresh()
    j["tables"]["new_sites"][NEW_KINDS[1]]["placed_in"][1] += 1
    out["sites.json: a table number edited"] = (s, w, j)
    s, w, j = fresh()
    for r in j["controls"]["random_order_sites"]:
        r["new"][NEW_KINDS[1]][1] -= 100
    out["sites.json: the random-order site counts lowered, tables recounted"] = (s, w, recount(j))
    s, w, j = fresh()
    j["controls"]["links"]["skipped"] += 20
    out["sites.json: the number of skipped links edited"] = (s, w, recount(j))
    s, w, j = fresh()
    for dr in j["controls"]["random order"]:
        for x in IDS:
            for key in ("all", "new"):
                dr[x][key]["placed_1"] //= 2
    out["sites.json: the random-order chance level halved, tables recounted"] = (s, w, recount(j))
    s, w, j = fresh()
    for x in IDS:
        j["controls"]["random cavity points"][x]["new"]["placed_1"] *= 2
    out["sites.json: the random-cavity chance level doubled, tables recounted"] = (s, w, recount(j))
    s, w, j = fresh()
    j["controls"]["tested"]["all"]["All"][p]["pairs"][IDS[2]][1] += 500
    out["sites.json: a pair count of the tested waters raised, tables recounted"] = (s, w, recount(j))
    s, w, j = fresh()
    j["controls"]["tested_against_random_order"][0][p] = [min(x + 1, 4) for x in j["controls"]["tested_against_random_order"][0][p]]
    out["sites.json: the agreement with a random-order list raised, tables recounted"] = (s, w, recount(j))
    s, w, j = fresh()
    j["controls"]["waters"]["placed"] += 100
    j["controls"]["waters"]["deposited"] -= 100
    out["sites.json: placed and deposited totals edited, sum kept"] = (s, w, recount(j))
    s, w, j = fresh()
    j["controls"]["sensitivity"]["radius"]["0.75"]["sites"] -= 500
    out["sites.json: the number of sites at 0.75 A edited"] = (s, w, recount(j))
    s, w, j = fresh()
    md = render_md(s, w, j)
    out["sites.md: a number edited"] = (s, w, j, md.replace(f"**{j['controls']['sites']} sites**", f"**{j['controls']['sites'] + 1} sites**"))
    shifted = dict(G["Cy"])
    shifted[f"{p}>{IDS[2]}:xyz"] = shifted[f"{p}>{IDS[2]}:xyz"] + np.array([0.6, 0.0, 0.0])
    out["the stored carried positions shifted by 0.6 A between two structures"] = (*fresh(), None, shifted)
    # the list itself differs from what the files say (the check reads the list beside the files)
    s, w, j = fresh()
    i = next(i for i, r in enumerate(W) if r["structure"] == p and r["site_class"] == "new" and r["n_other_placed"] == "0"
             and int(r["direct_other_comparable"]) >= 1 and r["evidence"].startswith("new"))
    kb = next(k for k, r in enumerate(S) if r["n_placed"] == "0" and r["n_deposited"] == "1" and r[f"{p}_state"] == "deposited")
    edit = {"evidence": "own model", "own_water": S[kb][f"{p}_deposited"]}
    w[i].update(edit)
    out["the list and the waters file: a new water relabelled 'own model' of a deposited water that is in another site, tables recounted"] = (
        s, w, recount(j, s, w), None, None, {"rows": {i: edit}})
    out["the list's own tally says 63.4% recovered"] = (*fresh(), None, None, {"tally": {"recovered_pct": 63.4}})
    return out


def list_copy(a, d, edit):
    """a copy of the list folder in d, with rows of the list or its tally changed"""
    rows = list(csv.DictReader(open(os.path.join(a.list, "complex1_waters.csv"))))
    for i, e in edit.get("rows", {}).items():
        rows[i].update(e)
    with open(os.path.join(d, "complex1_waters.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    j = json.load(open(os.path.join(a.list, "waters.json")))
    j["tally_deposited"]["second-stage order"].update(edit.get("tally", {}))
    json.dump(j, open(os.path.join(d, "waters.json"), "w"))
    return d


def cmd_check(a):
    G = geometry(a)
    res = run_checks(a, a.out, G)
    for k, (name, ok, detail) in enumerate(res):
        print(f"{k + 1:2d} [{'ok' if ok else 'FAIL'}] {name}" + (f" - {detail}" if detail else ""), flush=True)
    good = all(ok for _, ok, _ in res)
    if a.tamper:
        S, W = read_out(a.out)
        J = json.load(open(os.path.join(a.out, "sites.json")))
        print("\nbroken copies (each has to fail):")
        lines = [name for name, _, _ in res]
        fired = set()
        for what, t in tampered(G, S, W, J).items():
            t = tuple(t) + (None,) * (6 - len(t))  # files, report, stored carry, changes to the list
            with tempfile.TemporaryDirectory() as d, tempfile.TemporaryDirectory() as ld:
                write_out(d, t[0], t[1], t[2], t[3])
                failed = [lines.index(name) + 1 for name, ok, _ in run_checks(a, d, G, t[4], list_copy(a, ld, t[5]) if t[5] else None) if not ok]
            fired.update(failed)
            print(f"[{'caught' if failed else 'NOT CAUGHT'}] {what} - by line {', '.join(map(str, failed)) or '-'}", flush=True)
            good &= bool(failed)
        quiet = [k + 1 for k in range(len(lines)) if k + 1 not in fired]
        print("lines that no broken copy sets off: " + (", ".join(map(str, quiet)) if quiet else "none"))
    print("PASS" if good else "FAIL")
    raise SystemExit(0 if good else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["carry", "pilot", "run", "report", "check"])
    ap.add_argument("--ci-dir", default="../../wang-py/dowsernn/test_data", help="folder with the 5 Complex I PDB files")
    ap.add_argument("--list", default="results_waters_stage2", help="the water list to group (waterlist2.py)")
    ap.add_argument("--store", default="data/sites")
    ap.add_argument("--out", default="results_sites")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--base-runs", default="data/runs")
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--tag", default="shellhn")
    ap.add_argument("--arch", default="h4")
    ap.add_argument("--tamper", action="store_true", help="check: also build broken copies of the files and require the check to fail on each")
    ap.add_argument("--ci-scores", default="", help="first-stage scores of the networks trained on Complex I only (data/cionly/scores/v2_B_h4.npz), for the room test "
                                                    "and the random-order lists; default: the stored scores of --tag and --arch")
    ap.add_argument("--list-name", default="", help="the list's name in the pages and file headers (default: --list)")
    ap.add_argument("--list-note", default="", help="a paragraph about the list, printed under the page's first paragraph")
    a = ap.parse_args()
    {"carry": cmd_carry, "pilot": cmd_pilot, "run": cmd_run, "report": cmd_report, "check": cmd_check}[a.cmd](a)
