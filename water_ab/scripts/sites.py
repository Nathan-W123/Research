#!/usr/bin/env python3
"""One table of water sites across the five Complex I structures.

The ranked water list (waterlist2.py) has one row per placed water and structure, so a site that two structures lack
is listed twice. Here every water is carried into the other four structures with the local C-alpha fit of xstruct.py,
and waters that land on each other are grouped into one site.

  water    a placed water of the second-stage list (results_waters_stage2), or a deposited water of a structure
  link     two waters of different structures: one, carried into the other's structure, lies within 1 A of it
           (LINK_R); a placed and a deposited water of the same structure within 1 A
  site     a group of linked waters

  site     a group of linked waters. Links are added shortest first, and a link that would put two placed waters, or
           two deposited waters, of one structure into the same site is skipped. So a site holds at most one placed
           and one deposited water per structure. (Rule fixed from `pilot`: with plain linking 83 groups, 3.6% of the
           waters, chain two neighbouring sites.)
  agreement  of a placed water: the number of other structures that place a water in the same site

  python3 scripts/sites.py carry    # carry every water into the other four structures -> data/sites/carry.npz
  python3 scripts/sites.py pilot    # how cleanly do the waters group: plain against mutual links
  python3 scripts/sites.py run      # -> <out>/complex1_sites.csv, complex1_waters_sites.csv, sites.json, sites.md
  python3 scripts/sites.py check    # files against each other and the list; --tamper: broken copies have to fail
"""
import argparse
import csv
import json
import os
import sys
from collections import Counter

import numpy as np
from scipy.sparse import coo_matrix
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
STATES = ("placed + deposited", "placed", "deposited", "room", "no room", "not comparable")


def load_nodes(a, X):
    """per structure: coordinates of its placed waters (list order) followed by its deposited waters, with their kind"""
    rows = list(csv.DictReader(open(os.path.join(a.list, "complex1_waters.csv"))))
    N, off = {}, 0
    for pid in CI_IDS:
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


def cmd_carry(a):
    X = XS.Complexes(a.ci_dir)
    N, _ = load_nodes(a, X)
    out = {}
    for s in CI_IDS:
        for t in CI_IDS:
            if s != t:
                ok, _, rmsd, xyz, fitted = XS.carry(X.S[s], X.S[t], X.map[(s, t)], N[s]["xyz"], X.tree[s])
                out[f"{s}>{t}:xyz"], out[f"{s}>{t}:fitted"], out[f"{s}>{t}:ok"], out[f"{s}>{t}:rmsd"] = xyz, fitted, ok, rmsd
                print(f"{s} -> {t}: {len(xyz)} waters, fitted {100 * fitted.mean():.1f}%, fitted with room {100 * ok.mean():.1f}%", flush=True)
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
    for s in CI_IDS:
        for t in CI_IDS:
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
    oi, oj, _ = own_links(N)
    for radius in (1.0, 0.75):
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


# ----------------------------------------------------------------------------- sites
def all_links(N, Cy):
    """undirected links with their length (the shorter direction), shortest first"""
    best = {}
    I, J, D = directed(N, Cy)
    for i, j, d in zip(I.tolist(), J.tolist(), D.tolist()):
        k = (i, j) if i < j else (j, i)
        if k not in best or d < best[k]:
            best[k] = d
    oi, oj, od = own_links(N)
    for i, j, d in zip(oi.tolist(), oj.tolist(), od.tolist()):
        best[(i, j)] = d
    return sorted((d, i, j) for (i, j), d in best.items())


def build_sites(n, links, st, kind):
    """links added shortest first; a link that would put two waters of one structure and kind in a site is skipped"""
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


def carried_state(N, Cy, members, t, gid):
    """a site without a water in structure t: carried position from the member whose local fit is best"""
    best = None
    for g in members:
        s, i = gid[g]
        if s != t and Cy[f"{s}>{t}:fitted"][i]:
            r = float(Cy[f"{s}>{t}:rmsd"][i])
            if best is None or r < best[0]:
                best = (r, Cy[f"{s}>{t}:xyz"][i], bool(Cy[f"{s}>{t}:ok"][i]))
    if best is None:
        return "not comparable", None
    return ("room" if best[2] else "no room"), best[1]


def agreement_direct(N, src, carried):
    """for points of structure `src` with their carries {t: (xyz, fitted, ok)}: per other structure, is the point
    comparable there (fit, and room or a water at the place) and does that structure place / model a water within 1 A"""
    out = {}
    for t, (xyz, fitted, ok) in carried.items():
        n = N[t]
        k = n["n_placed"]
        dp, dd = np.full(len(xyz), np.inf), np.full(len(xyz), np.inf)
        if fitted.any():
            dp[fitted] = cKDTree(n["xyz"][:k]).query(xyz[fitted])[0]
            dd[fitted] = cKDTree(n["xyz"][k:]).query(xyz[fitted])[0]
        pl, dep = dp <= LINK_R, dd <= LINK_R
        out[t] = (fitted & (ok | pl | dep), pl, dep)
    return out


def summarise_direct(A, use=None):
    """points comparable in at least one other structure, and of those how many 1+ / 2+ others place; per other
    structure [comparable there, placed there, modelled there]"""
    comp = np.sum([v[0] for v in A.values()], axis=0)
    npl = np.sum([v[0] & v[1] for v in A.values()], axis=0)
    ndep = np.sum([v[0] & v[2] for v in A.values()], axis=0)
    use = np.ones(len(comp), bool) if use is None else use
    c = use & (comp >= 1)
    return {"n": int(use.sum()), "comparable": int(c.sum()), "placed_1": int((npl[c] >= 1).sum()), "placed_2": int((npl[c] >= 2).sum()),
            "deposited_1": int((ndep[c] >= 1).sum()),
            "pairs": {t: [int((use & v[0]).sum()), int((use & v[0] & v[1]).sum()), int((use & v[0] & v[2]).sum())] for t, v in A.items()}}


def first_stage(a):
    from types import SimpleNamespace
    return {c["pid"]: c for c in load_part(SimpleNamespace(runs=a.base_runs, cache=a.cache, features=a.features), a.tag, a.arch, "ci_out")}


def random_order(c, pid, j):
    """the first stage's p >= 0.5 points of one structure placed in a random order (the same draws as waterlist2.py)"""
    import zlib
    pool = np.flatnonzero(ens_p(c["m"]) >= 0.5)
    return c["xyz"][greedy(c["xyz"], pool[np.random.default_rng(zlib.crc32(f"{pid}random{j}".encode())).permutation(len(pool))], MIN_SEP)].astype(np.float64)


def random_points(a, X, N, parts):
    """chance levels of agreement, per structure: random isolated cavity points, and the random-order points"""
    import zlib
    out = {"random cavity points": {}, "random order": [{} for _ in range(N_RANDOM)]}
    for s in CI_IDS:
        c = parts[s]
        dw = cKDTree(X.S[s]["water"]).query(c["xyz"])[0]
        iso = np.flatnonzero(dw > MIN_SEP)
        sets = [("random cavity points", None, c["xyz"][np.random.default_rng(zlib.crc32((s + "sites").encode())).choice(iso, min(N_NULL, len(iso)), replace=False)])]
        sets += [("random order", j, random_order(c, s, j)) for j in range(N_RANDOM)]
        for name, j, pts in sets:
            car = {}
            for t in CI_IDS:
                if t != s:
                    ok, _, _, xyz, fitted = XS.carry(X.S[s], X.S[t], X.map[(s, t)], pts, X.tree[s])
                    car[t] = (xyz, fitted, ok)
            A = agreement_direct(N, s, car)
            new = cKDTree(X.S[s]["water"]).query(pts)[0] > MIN_SEP
            r = {"all": summarise_direct(A), "new": summarise_direct(A, new)}
            if j is None:
                out[name][s] = r
            else:
                out[name][j][s] = r
        print("chance levels", s, flush=True)
    return out


def random_sites(a, X, N, Cy, parts):
    """The same grouping with every structure's list replaced by its random-order list (deposited waters unchanged):
    what the first stage gives before any ordering. Returns the composition of the sites per draw."""
    out = []
    for j in range(N_RANDOM):
        R, off = {}, 0
        for p in CI_IDS:
            pts, kp = random_order(parts[p], p, j), N[p]["n_placed"]
            R[p] = {"xyz": np.vstack([pts, N[p]["xyz"][kp:]]), "kind": np.r_[np.full(len(pts), PLACED), np.full(len(N[p]["xyz"]) - kp, DEPOSITED)], "off": off, "n_placed": len(pts)}
            off += len(R[p]["xyz"])
        Cr = {}
        for s in CI_IDS:
            for t in CI_IDS:
                if s != t:
                    kp, kr = N[s]["n_placed"], R[s]["n_placed"]
                    ok, _, rmsd, xyz, fitted = XS.carry(X.S[s], X.S[t], X.map[(s, t)], R[s]["xyz"][:kr], X.tree[s])
                    for key, v in (("xyz", xyz), ("fitted", fitted), ("ok", ok), ("rmsd", rmsd)):
                        Cr[f"{s}>{t}:{key}"] = np.concatenate([v, Cy[f"{s}>{t}:{key}"][kp:]])
        st, kind = node_table(R)
        lab, skipped = build_sites(off, all_links(R, Cr), st, kind)
        k = lab.max() + 1
        npl, ndep = np.zeros(k, int), np.zeros(k, int)
        np.add.at(npl, lab[kind == PLACED], 1)
        np.add.at(ndep, lab[kind == DEPOSITED], 1)
        out.append({"placed": int((kind == PLACED).sum()), "sites": int(k), "skipped": len(skipped),
                    "composition": [[int(((npl == x) & (ndep == y)).sum()) for y in range(6)] for x in range(6)]})
        print("random-order sites", j, out[-1]["sites"], flush=True)
    return out


def cmd_run(a):
    X = XS.Complexes(a.ci_dir)
    N, n = load_nodes(a, X)
    Cy = load_carry(a)
    st, kind = node_table(N)
    gid = [(pid, i) for pid, nn in N.items() for i in range(len(nn["xyz"]))]
    score = np.concatenate([np.r_[[float(r["score"]) for r in nn["rows"]], np.full(len(nn["xyz"]) - nn["n_placed"], -1.0)] for nn in N.values()])
    links = all_links(N, Cy)
    lab0, skipped = build_sites(n, links, st, kind)
    lab = site_order(lab0, st, kind, score)
    plain = components(n, [i for _, i, j in links], [j for _, i, j in links])
    bad, nb = conflicts(plain, st, kind)
    assert conflicts(lab, st, kind)[1] == 0
    k = lab.max() + 1
    members = [[] for _ in range(k)]
    for g, s_ in enumerate(lab):
        members[s_].append(g)
    ids = list(CI_IDS)
    # ---- one row per site
    S = []
    for sid, mem in enumerate(members):
        row = {"site": f"S{sid + 1:05d}"}
        per, tiers, scores, peak = {}, [], [], 0
        for g in mem:
            pid, i = gid[g]
            per.setdefault(pid, {})["placed" if kind[g] == PLACED else "deposited"] = i
        for pid in ids:
            nn, d = N[pid], per.get(pid, {})
            cell = {"state": "", "rank": "", "tier": "", "score": "", "deposited": "", "internal": "", "dist": "", "x": "", "y": "", "z": "", "residue": ""}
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
                cell.update(deposited=nn["water_label"][j], internal=int(nn["internal"][j]))
                xyz = nn["xyz"][d["deposited"]]  # the deposited water's own position where there is one
            if len(d) == 2:  # both in one site: within 1 A of each other, or joined through a water of another structure
                cell["dist"] = f"{np.linalg.norm(nn['xyz'][d['placed']] - nn['xyz'][d['deposited']]):.3f}"
            if d:
                cell["state"] = "placed + deposited" if len(d) == 2 else next(iter(d))
            else:
                cell["state"], xyz = carried_state(N, Cy, mem, pid, gid)
            if xyz is not None:
                da, ia = nn["heavy_tree"].query(xyz)
                cell.update(x=f"{xyz[0]:.3f}", y=f"{xyz[1]:.3f}", z=f"{xyz[2]:.3f}", residue=nn["heavy_label"][ia])
            row.update({f"{pid}_{c}": v for c, v in cell.items()})
        states = [row[f"{pid}_state"] for pid in ids]
        row.update(n_placed=sum(s_.startswith("placed") for s_ in states), n_deposited=sum("deposited" in s_ for s_ in states),
                   n_room=states.count("room"), n_no_room=states.count("no room"), n_not_comparable=states.count("not comparable"),
                   best_tier=min(tiers) if tiers else "", best_score=f"{max(scores):.6f}" if scores else "", n_density_peak=peak if tiers else "")
        S.append(row)
    os.makedirs(a.out, exist_ok=True)
    head = ["site", "n_placed", "n_deposited", "n_room", "n_no_room", "n_not_comparable", "best_tier", "best_score", "n_density_peak"]
    cols = head + [f"{pid}_{c}" for pid in ids for c in ("state", "rank", "tier", "score", "deposited", "internal", "dist", "x", "y", "z", "residue")]
    with open(os.path.join(a.out, "complex1_sites.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(S)
    # ---- direct agreement of every placed water (no grouping: the water carried into another structure has a placed
    #      water of that structure within 1 A), and the number of deposited waters of its own structure around it
    tested, direct = {"all": {}, "new": {}}, {}
    for s in ids:
        nn = N[s]
        kp = nn["n_placed"]
        car = {t: (Cy[f"{s}>{t}:xyz"][:kp], Cy[f"{s}>{t}:fitted"][:kp], Cy[f"{s}>{t}:ok"][:kp]) for t in ids if t != s}
        A = agreement_direct(N, s, car)
        tw = cKDTree(nn["xyz"][kp:])
        direct[s] = (np.sum([v[0] for v in A.values()], axis=0), np.sum([v[0] & v[1] for v in A.values()], axis=0),
                     np.array([len(x) for x in tw.query_ball_point(nn["xyz"][:kp], LOCAL_R)]) - np.array([len(x) for x in tw.query_ball_point(nn["xyz"][:kp], MIN_SEP)]))
        tier = np.array([r["tier"] for r in nn["rows"]])
        new = np.array([r["evidence"].startswith("new") for r in nn["rows"]])
        for name in list("ABCD") + ["All"]:
            sel = np.ones(kp, bool) if name == "All" else tier == name
            for key, use in (("all", sel), ("new", sel & new)):
                tested[key].setdefault(name, {})[s] = summarise_direct(A, use)
    # ---- the list with the site of every placed water
    W = []
    for pid in ids:
        nn = N[pid]
        for i, r in enumerate(nn["rows"]):
            srow = S[lab[nn["off"] + i]]
            other = [t for t in ids if t != pid]
            W.append({**r, "site": srow["site"], "n_other_placed": sum(srow[f"{t}_state"].startswith("placed") for t in other),
                      "n_other_deposited": sum("deposited" in srow[f"{t}_state"] for t in other),
                      "n_other_comparable": sum(srow[f"{t}_state"] != "not comparable" and srow[f"{t}_state"] != "no room" for t in other),
                      "direct_other_comparable": int(direct[pid][0][i]), "direct_other_placed": int(direct[pid][1][i]), "own_waters_around": int(direct[pid][2][i])})
    with open(os.path.join(a.out, "complex1_waters_sites.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(W[0]))
        w.writeheader()
        w.writerows(W)
    out = {"settings": {"link_radius": LINK_R, "list": a.list, "n_null": N_NULL, "n_random": N_RANDOM},
           "waters": {"all": n, "placed": int((kind == PLACED).sum()), "deposited": int((kind == DEPOSITED).sum())},
           "links": {"n": len(links), "skipped": len(skipped), "plain_sites": int(plain.max() + 1), "plain_sites_with_two_of_a_kind": int(len(bad)), "waters_in_them": nb,
                     "sites_after_split": int(len(np.unique(lab[np.isin(plain, bad)])))},
           "sites": int(k)}
    parts = first_stage(a)
    out["direct_agreement"] = {"tested": tested, **random_points(a, X, N, parts)}
    out["random_order_sites"] = random_sites(a, X, N, Cy, parts)
    out["tables"] = tables(*read_out(a.out), out["direct_agreement"])
    json.dump(out, open(os.path.join(a.out, "sites.json"), "w"), indent=1, default=lambda o: o.item())
    write_md(a)


# ----------------------------------------------------------------------------- tables
def read_out(d):
    return (list(csv.DictReader(open(os.path.join(d, "complex1_sites.csv")))),
            list(csv.DictReader(open(os.path.join(d, "complex1_waters_sites.csv")))))


def at_equal_score(st, score, group, y, site, extra=None, bins=10, draws=300):
    """rate of y in `group` minus the rate in the rest, compared inside the same structure and the same score band
    (bands = quantiles of the group's scores per structure; with `extra`, also inside the same third of `extra` per
    structure), weighted by the group. 95% interval: sites resampled."""
    cell = np.full(len(st), -1)
    nx = 1 if extra is None else 3
    for k, pid in enumerate(np.unique(st)):
        m = st == pid
        if (m & group).sum() < bins:
            continue
        e = np.quantile(score[m & group], np.linspace(0, 1, bins + 1))
        inside = m & (score >= e[0]) & (score <= e[-1])
        cell[inside] = (k * bins + np.clip(np.searchsorted(e, score[inside], side="right") - 1, 0, bins - 1)) * nx
        if extra is not None:
            cell[inside] += np.searchsorted(np.quantile(extra[m], [1 / 3, 2 / 3]), extra[inside], side="right")
    if cell.max() < 0:
        return None
    use = cell >= 0
    size = cell.max() + 1

    def est(w):
        g = np.bincount(cell[use], weights=(w * group)[use], minlength=size)
        r = np.bincount(cell[use], weights=(w * ~group)[use], minlength=size)
        gy = np.bincount(cell[use], weights=(w * group * y)[use], minlength=size)
        ry = np.bincount(cell[use], weights=(w * ~group * y)[use], minlength=size)
        ok = (g > 0) & (r > 0)
        return 100 * float((g[ok] * (gy[ok] / g[ok] - ry[ok] / r[ok])).sum() / g[ok].sum()) if ok.any() else float("nan")

    u, inv = np.unique(site, return_inverse=True)
    rng = np.random.default_rng(0)
    boot = [est(np.bincount(rng.integers(0, len(u), len(u)), minlength=len(u))[inv].astype(float)) for _ in range(draws)]
    return {"diff": est(np.ones(len(st))), "lo": float(np.nanpercentile(boot, 2.5)), "hi": float(np.nanpercentile(boot, 97.5)),
            "n_group": int((group & use).sum()), "n_rest": int((~group & use).sum())}


def weighted_chance(tested, null, what="placed_1"):
    """the null's rate per structure, weighted by where the tested waters sit (their comparable counts per structure)"""
    num = den = 0.0
    for pid, t in tested.items():
        if null[pid]["comparable"]:
            num += t["comparable"] * null[pid][what] / null[pid]["comparable"]
            den += t["comparable"]
    return 100 * num / den if den else None


def tables(S, W, D):
    ids = list(CI_IDS)
    T = {}
    npl = np.array([int(s["n_placed"]) for s in S])
    ndep = np.array([int(s["n_deposited"]) for s in S])
    T["composition"] = [[int(((npl == i) & (ndep == j)).sum()) for j in range(6)] for i in range(6)]
    both = np.array([any(s[f"{p}_state"] == "placed + deposited" for p in ids) for s in S])
    T["classes"] = {"modelled and placed in the same structure": int(both.sum()),
                    "modelled, placed only in structures that do not model it": int(((ndep > 0) & (npl > 0) & ~both).sum()),
                    "modelled, placed nowhere": int(((ndep > 0) & (npl == 0)).sum()),
                    "placed, modelled nowhere (new)": int(((ndep == 0) & (npl > 0)).sum())}
    # ---- new sites, each once
    ab = np.array([s["best_tier"] in ("A", "B") for s in S])
    peak = np.array([bool(s["n_density_peak"]) and int(s["n_density_peak"]) > 0 for s in S])
    room = np.array([int(s["n_room"]) for s in S])
    new = ndep == 0
    T["new_sites"] = {str(k): {"n": int((new & (npl == k)).sum()), "tier_AB": int((new & (npl == k) & ab).sum()), "peak": int((new & (npl == k) & peak).sum()),
                               "tier_AB_peak": int((new & (npl == k) & ab & peak).sum())} for k in range(1, 6)}
    T["new_sites"]["one structure, room in another"] = int((new & (npl == 1) & (room > 0)).sum())
    T["new_sites"]["one structure, nowhere else comparable"] = int((new & (npl == 1) & (room == 0)).sum())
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
    far = ~own & has_own
    T["own_model"] = {"list": int(own.sum()), "site": int(has_own.sum()), "list not site": int((own & ~has_own).sum()), "site not list": int(far.sum()),
                      "site not list, median distance": float(np.median(dist[far])), "site not list, largest distance": float(dist[far].max()),
                      "site not list, beside a modelled water": int((far & (ev == "beside a modelled water")).sum()),
                      "beside a modelled water": int((ev == "beside a modelled water").sum())}
    # ---- agreement against chance (direct: a water carried into another structure, a placed water within 1 A there)
    R = {}
    for key in ("all", "new"):
        R[key] = {}
        for t in list("ABCD") + ["All"]:
            te = D["tested"][key][t]
            ro = {p: {x: sum(d[p][key][x] for d in D["random order"]) for x in ("comparable", "placed_1", "placed_2", "deposited_1")} for p in ids}
            rc = {p: D["random cavity points"][p][key] for p in ids}
            c = sum(v["comparable"] for v in te.values())
            R[key][t] = {"n": sum(v["n"] for v in te.values()), "comparable": c,
                         "placed_1": sum(v["placed_1"] for v in te.values()), "placed_2": sum(v["placed_2"] for v in te.values()),
                         "random_order_1": weighted_chance(te, ro), "random_order_2": weighted_chance(te, ro, "placed_2"),
                         "random_points_1": weighted_chance(te, rc), "random_points_2": weighted_chance(te, rc, "placed_2")}
    T["agreement_vs_chance"] = R
    T["pairs"] = {s: {t: {"tested": D["tested"]["all"]["All"][s]["pairs"][t],
                          "random order": [sum(d[s]["all"]["pairs"][t][x] for d in D["random order"]) for x in range(3)]} for t in ids if t != s} for s in ids}
    # ---- what agreement adds inside a tier. Direct agreement (no grouping), so that a deposited water of the own
    #      structure cannot be what joins the water to the other structure's placed water.
    st = np.array([w["structure"] for w in W])
    score = np.array([float(w["score"]) for w in W])
    pk = np.array([int(w["density_peak"]) for w in W]).astype(float)
    dop = np.array([int(w["direct_other_placed"]) for w in W])
    comp = np.array([int(w["direct_other_comparable"]) for w in W]) >= 1
    around = np.array([float(w["own_waters_around"]) for w in W])
    V = {}
    for t in list("ABCD") + ["All"]:
        m = comp & (np.ones(len(W), bool) if t == "All" else tier == t)
        row = {}
        for name, g in (("0", dop == 0), ("1", dop == 1), ("2+", dop >= 2)):
            row[name] = {"n": int((m & g).sum()), "own_model": int((m & g & own).sum()), "new": int((m & g & isnew).sum()), "new_peak": int((m & g & isnew & (pk > 0)).sum()),
                         "median_own_waters_around": float(np.median(around[m & g])) if (m & g).any() else None}
        mn = m & isnew
        row["own_model_at_equal_score"] = at_equal_score(st[m], score[m], (dop >= 1)[m], own[m].astype(float), wi[m])
        row["new_peak_at_equal_score"] = at_equal_score(st[mn], score[mn], (dop >= 1)[mn], pk[mn], wi[mn])
        row["own_model_at_equal_score_and_region"] = at_equal_score(st[m], score[m], (dop >= 1)[m], own[m].astype(float), wi[m], around[m])
        row["new_peak_at_equal_score_and_region"] = at_equal_score(st[mn], score[mn], (dop >= 1)[mn], pk[mn], wi[mn], around[mn])
        V[t] = row
    T["value_of_agreement"] = V
    scomp = noc >= 1
    T["site_vs_direct"] = {"site_placed_1": int((scomp & (nop >= 1)).sum()), "site_comparable": int(scomp.sum()),
                           "direct_placed_1": int((comp & (dop >= 1)).sum()), "direct_comparable": int(comp.sum())}
    assert T["site_vs_direct"]["direct_placed_1"] == R["all"]["All"]["placed_1"] and T["site_vs_direct"]["direct_comparable"] == R["all"]["All"]["comparable"]
    # ---- deposited waters: what the lists do at their site
    dep = {"internal": Counter(), "other": Counter()}
    for s in S:
        for p in ids:
            if s[f"{p}_deposited"]:
                k = "internal" if s[f"{p}_internal"] == "1" else "other"
                elsewhere = any(s[f"{q}_state"].startswith("placed") for q in ids if q != p)
                if s[f"{p}_state"] == "placed + deposited":
                    dep[k]["placed here within 1 A" if float(s[f"{p}_dist"]) <= LINK_R else "placed here, further"] += 1
                    dep[k]["placed here, further, and placed in another structure"] += float(s[f"{p}_dist"]) > LINK_R and elsewhere
                else:
                    dep[k]["placed only in another structure" if elsewhere else "placed nowhere"] += 1
    for p in ids:  # the project's count: a placed water of the same structure within 1 A, whatever its site
        placed = np.array([[float(w[c]) for c in "xyz"] for w in W if w["structure"] == p])
        rows = [s for s in S if s[f"{p}_deposited"]]
        hit = cKDTree(placed).query(np.array([[float(s[f"{p}_{c}"]) for c in "xyz"] for s in rows]))[0] <= LINK_R + 5e-4
        for s, h in zip(rows, hit):
            dep["internal" if s[f"{p}_internal"] == "1" else "other"]["recovered"] += bool(h)
    T["deposited"] = {k: dict(v) for k, v in dep.items()}
    inter = np.array([any(s[f"{p}_internal"] == "1" for p in ids) for s in S])
    T["missed"] = {str(k): {"n": int(((npl == 0) & (ndep == k)).sum()), "inside_a_cavity": int(((npl == 0) & (ndep == k) & inter).sum())} for k in range(1, 6)}
    # ---- per structure: what it could add
    P = {}
    for p in ids:
        stt = np.array([s[f"{p}_state"] for s in S])
        od = np.array([sum("deposited" in s[f"{q}_state"] for q in ids if q != p) for s in S])
        op = np.array([sum(s[f"{q}_state"].startswith("placed") for q in ids if q != p) for s in S])
        P[p] = {"deposited": sum("deposited" in x for x in stt), "placed": sum(x.startswith("placed") for x in stt),
                "placed, modelled in another structure": int(((stt == "placed") & (od >= 1)).sum()),
                "room, modelled in another structure": int(((stt == "room") & (od >= 1)).sum()),
                "placed, modelled nowhere, placed in another": int(((stt == "placed") & (ndep == 0) & (op >= 1)).sum()),
                "placed, modelled nowhere, alone": int(((stt == "placed") & (ndep == 0) & (op == 0)).sum())}
    T["by_structure"] = P
    return T


def pct(a, b):
    return f"{100 * a / b:.1f}" if b else "-"


def write_md(a):
    S, W = read_out(a.out)
    J = json.load(open(os.path.join(a.out, "sites.json")))
    T, ids = J["tables"], list(CI_IDS)
    L = ["# Water sites across the five Complex I structures", "",
         f"{J['waters']['placed']} placed waters (the second-stage list, `{J['settings']['list']}`) and {J['waters']['deposited']} deposited waters, "
         f"grouped into **{J['sites']} sites**. A site holds at most one placed and one deposited water per structure.", "",
         f"Two waters are linked when one, carried into the other's structure by a local C-alpha fit, lies within {J['settings']['link_radius']:.0f} A of it "
         f"(or a placed and a deposited water of one structure within {J['settings']['link_radius']:.0f} A). {J['links']['n']} links. Linked without a rule, "
         f"{J['links']['plain_sites_with_two_of_a_kind']} groups ({J['links']['waters_in_them']} waters) would hold two waters of one structure; adding links shortest "
         f"first and skipping {J['links']['skipped']} of them splits those groups into {J['links']['sites_after_split']} sites.", "",
         "## Sites by how many structures place and model them", "",
         "| placed in | modelled in 0 | 1 | 2 | 3 | 4 | 5 | all |", "|---|---|---|---|---|---|---|---|"]
    for i, r in enumerate(T["composition"]):
        L.append(f"| {i} structures | " + " | ".join(str(x) if (i or j) else "-" for j, x in enumerate(r)) + f" | {sum(r)} |")
    L.append("| all | " + " | ".join(str(sum(r[j] for r in T["composition"])) for j in range(6)) + f" | {J['sites']} |")
    L += ["", "| Kind of site | sites |", "|---|---|"] + [f"| {k} | {v} |" for k, v in T["classes"].items()]
    ro = J["random_order_sites"]
    L += ["", "The same grouping with every list replaced by its random-order list (the first stage's p >= 0.5 points placed in a random order, three draws; deposited waters "
          "unchanged). This is the level the ordered lists have to beat:", "",
          "| | the lists | random order |", "|---|---|---|",
          f"| placed waters | {J['waters']['placed']} | {', '.join(str(r['placed']) for r in ro)} |",
          f"| sites | {J['sites']} | {', '.join(str(r['sites']) for r in ro)} |"]
    comp = T["composition"]
    for name, f in (("new sites (modelled nowhere)", lambda c: sum(c[i][0] for i in range(1, 6))),
                    ("new sites placed in 2 or more structures", lambda c: sum(c[i][0] for i in range(2, 6))),
                    ("new sites placed in 3 or more structures", lambda c: sum(c[i][0] for i in range(3, 6))),
                    ("modelled sites placed in 1 or more structures", lambda c: sum(c[i][j] for i in range(1, 6) for j in range(1, 6))),
                    ("modelled sites placed in 2 or more structures", lambda c: sum(c[i][j] for i in range(2, 6) for j in range(1, 6))),
                    ("modelled sites placed nowhere", lambda c: sum(c[0][j] for j in range(1, 6)))):
        L.append(f"| {name} | {f(comp)} | {', '.join(str(f(r['composition'])) for r in ro)} |")
    n = T["new_sites"]
    L += ["", "## New sites (no structure models a water there), each counted once", "",
          "| placed in | sites | best tier A or B | density peak in a structure that places it | both |", "|---|---|---|---|---|"]
    for k in range(1, 6):
        L.append(f"| {k} structure{'s' if k > 1 else ''} | {n[str(k)]['n']} | {n[str(k)]['tier_AB']} | {n[str(k)]['peak']} | {n[str(k)]['tier_AB_peak']} |")
    two = {x: sum(n[str(k)][x] for k in range(2, 6)) for x in ("n", "tier_AB", "peak", "tier_AB_peak")}
    L.append(f"| 2 or more | {two['n']} | {two['tier_AB']} | {two['peak']} | {two['tier_AB_peak']} |")
    L += ["", f"Of the {n['1']['n']} new sites placed in one structure, {n['one structure, room in another']} "
          f"have room in another structure that does not place a water there; {n['one structure, nowhere else comparable']} cannot be compared with any other structure."]
    m = T["modelled_elsewhere"]
    L += ["", "## New waters that another structure models, per water and per site", "",
          "| | waters (rows of the list) | sites | of those sites, placed in 2+ structures |", "|---|---|---|---|"]
    for k in ("list flag, all tiers", "list flag, tier A/B", "site, all tiers", "site, tier A/B"):
        L.append(f"| {k} | {m[k]['waters']} | {m[k]['sites']} | {m[k]['sites_placed_in_2']} |")
    L += ["", f"'List flag' is the list's own column (a deposited water of another structure within 1 A of the carried position). 'Site' asks whether the water's site "
          f"holds a deposited water of another structure. {m['flag without site']} flagged waters are in a site without one (the link was skipped: that deposited water "
          f"is in a neighbouring site), and {m['site without flag']} unflagged waters are in a site with one (reached through a third structure, or from the other direction).",
          "", f"Own model: {T['own_model']['list']} placed waters lie within 1 A of a deposited water of their own structure (the list's definition, and the one behind "
          f"'recovered'). {T['own_model']['site']} share a site with one. The extra {T['own_model']['site not list']} are 1 to {T['own_model']['site not list, largest distance']:.1f} A "
          f"from it (median {T['own_model']['site not list, median distance']:.2f} A) and are joined to it because both match the same water of another structure; "
          f"{T['own_model']['site not list, beside a modelled water']} of them are among the list's {T['own_model']['beside a modelled water']} 'beside a modelled water'. "
          f"They are not counted as recovered anywhere. {T['own_model']['list not site']} waters within 1 A are in a neighbouring site (joining the two would put two waters of one structure into one site). "
          "The site table gives the distance in `<structure>_dist`."]
    R = T["agreement_vs_chance"]
    L += ["", "## Do the lists of different structures agree more than chance", "",
          "A placed water is carried into the other four structures; counted are waters that can be compared with at least one of them (the fit works, and there is room or a "
          "water at the place). Chance levels: the first stage's points (p >= 0.5) placed in a random order, and random cavity points away from the deposited waters; both weighted "
          "to the structures the tested waters come from.", "",
          "| Waters | tier | comparable | another structure places a water within 1 A (%) | random order | random cavity points | two or more others (%) | random order | random cavity points |",
          "|---|---|---|---|---|---|---|---|---|"]
    for key in ("all", "new"):
        for t in list("ABCD") + ["All"]:
            r = R[key][t]
            L.append(f"| {key} | {t} | {r['comparable']} | {pct(r['placed_1'], r['comparable'])} | {r['random_order_1']:.1f} | {'-' if key == 'all' else format(r['random_points_1'], '.1f')} | "
                     f"{pct(r['placed_2'], r['comparable'])} | {r['random_order_2']:.1f} | {'-' if key == 'all' else format(r['random_points_2'], '.1f')} |")
    sd = T["site_vs_direct"]
    L += ["", f"Counted by site instead (the table files): {pct(sd['site_placed_1'], sd['site_comparable'])}% of {sd['site_comparable']} comparable waters share their site with a "
          f"placed water of another structure (direct count above: {pct(sd['direct_placed_1'], sd['direct_comparable'])}% of {sd['direct_comparable']}). A site also joins waters "
          "through a deposited water or a third structure, so it counts more.", "",
          "Share of a structure's placed waters that the other structure also places, where the two can be compared (random order in brackets):", "",
          "| from \\ in | " + " | ".join(ids) + " |", "|---|" + "---|" * len(ids)]
    for s in ids:
        cells = []
        for t in ids:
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
    for t in list("ABCD") + ["All"]:
        for g in ("0", "1", "2+"):
            r = V[t][g]
            L.append(f"| {t} | {g} | {r['n']} | {pct(r['own_model'], r['n'])} | {r['new']} | {pct(r['new_peak'], r['new'])} | {r['median_own_waters_around']:.0f} |")
    L += ["", "Placed by 1+ others minus placed by none, in points (95% interval from resampling sites): at equal score (inside one structure and one score band), and also at an "
          "equal number of own deposited waters around (thirds per structure), because well-ordered regions have more modelled waters, more density peaks and more agreement at once.", "",
          "| Tier | own model, equal score | equal score and region | density peak of new waters, equal score | equal score and region |", "|---|---|---|---|---|"]
    for t in list("ABCD") + ["All"]:
        f = lambda e: "-" if e is None else f"{e['diff']:+.1f} ({e['lo']:+.1f}, {e['hi']:+.1f})"  # noqa: E731
        L.append(f"| {t} | {f(V[t]['own_model_at_equal_score'])} | {f(V[t]['own_model_at_equal_score_and_region'])} | {f(V[t]['new_peak_at_equal_score'])} | {f(V[t]['new_peak_at_equal_score_and_region'])} |")
    d = T["deposited"]
    kinds = ("placed here within 1 A", "placed here, further", "placed only in another structure", "placed nowhere")
    L += ["", "## Deposited waters: what the lists do at their site", "",
          "| Deposited waters | all | a placed water of the same structure within 1 A, same site | same site, 1 to 3 A away | placed only in another structure | placed nowhere |", "|---|---|---|---|---|---|"]
    for k, name in (("internal", "inside a cavity (the waters the model is scored on)"), ("other", "outside the cavities")):
        tot = sum(d[k].get(x, 0) for x in kinds)
        L.append(f"| {name} | {tot} | " + " | ".join(f"{d[k].get(x, 0)} ({pct(d[k].get(x, 0), tot)}%)" for x in kinds) + " |")
    L += ["", f"'Recovered' as everywhere else in this project (a placed water of the same structure within 1 A, whatever its site): {d['internal']['recovered']} of the waters inside "
          f"a cavity ({pct(d['internal']['recovered'], sum(d['internal'].get(x, 0) for x in kinds))}%); {d['internal']['recovered'] - d['internal'].get(kinds[0], 0)} of them have that "
          "placed water in a neighbouring site. The second column is not recovered: the placed water misses its deposited water by more than 1 A and is tied to it because both "
          "match the same water of another structure."]
    L += ["", "Sites modelled but placed in no structure:", "", "| modelled in | sites | with a water inside a cavity |", "|---|---|---|"]
    L += [f"| {k} | {T['missed'][str(k)]['n']} | {T['missed'][str(k)]['inside_a_cavity']} |" for k in range(1, 6)]
    P = T["by_structure"]
    cols = list(P[ids[0]])
    L += ["", "## Per structure", "", "| Structure | " + " | ".join(cols) + " |", "|---|" + "---|" * len(cols)]
    L += [f"| {p} | " + " | ".join(str(P[p][c]) for c in cols) + " |" for p in ids]
    top = [s for s in S if int(s["n_deposited"]) == 0 and int(s["n_placed"]) >= 4][:15]
    L += ["", "## New sites placed in most structures (first 15)", "", "| Site | placed in | " + " | ".join(ids) + " |", "|---|---|" + "---|" * len(ids)]
    for s in top:
        L.append(f"| {s['site']} | {s['n_placed']} | " + " | ".join(
            (f"rank {s[p + '_rank']} {s[p + '_tier']}, {s[p + '_residue']}" if s[f"{p}_rank"] else s[f"{p}_state"]) for p in ids) + " |")
    L += ["", "Files: `complex1_sites.csv` (one row per site: per structure its state, rank, tier, score, deposited water, coordinates, nearest protein atom), "
          "`complex1_waters_sites.csv` (the list with the site of every water and the number of other structures that place / model / can be compared), `sites.json`."]
    open(os.path.join(a.out, "sites.md"), "w").write("\n".join(L) + "\n")
    print("wrote", os.path.join(a.out, "sites.md"))


def cmd_report(a):
    J = json.load(open(os.path.join(a.out, "sites.json")))
    J["tables"] = tables(*read_out(a.out), J["direct_agreement"])
    json.dump(J, open(os.path.join(a.out, "sites.json"), "w"), indent=1, default=lambda o: o.item())
    write_md(a)


# ----------------------------------------------------------------------------- check
def geometry(a):
    X = XS.Complexes(a.ci_dir)
    N, n = load_nodes(a, X)
    Cy = load_carry(a)
    st, kind = node_table(N)
    return N, n, Cy, st, kind, all_links(N, Cy)


def run_checks(a, d, G):
    """The files in folder d against the list, the structures and the carried positions. Every line names the defect
    it is there to catch. Returns [(line, passed, detail)]."""
    N, n, Cy, st, kind, links = G
    S, W = read_out(d)
    J = json.load(open(os.path.join(d, "sites.json")))
    ids, out = list(CI_IDS), []

    def say(name, ok, detail=""):
        out.append((name, bool(ok), detail))

    # 1. members of every row, as global water ids
    rank_i = {p: {r["rank"]: i for i, r in enumerate(N[p]["rows"])} for p in ids}
    lab_i = {p: {x: j for j, x in enumerate(N[p]["water_label"])} for p in ids}
    site_of, twice, unknown = np.full(n, -1), 0, 0
    for k, row in enumerate(S):
        for p in ids:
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
    # 2, 3. the grouping rule, from the links alone (not by rebuilding)
    I, K = np.array([i for _, i, j in links]), np.array([j for _, i, j in links])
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
    lab, _ = build_sites(n, links, st, kind)
    moved = len(np.unique(np.c_[site_of, lab], axis=0)) - len(S)
    say("the sites equal a rebuild from the links, shortest first [files older than the list or the carried positions]", moved == 0 and lab.max() + 1 == len(S),
        f"rebuild gives {lab.max() + 1} sites; {moved} differ")
    # 4. cells
    members = [[] for _ in S]
    for g, k in enumerate(site_of):
        members[k].append(g)
    gid = [(p, i) for p in ids for i in range(len(N[p]["xyz"]))]
    bad = Counter()
    for k, row in enumerate(S):
        tiers, scores, peaks = [], [], 0
        for p in ids:
            nn, xyz, have = N[p], None, []
            if row[f"{p}_rank"]:
                i = rank_i[p][row[f"{p}_rank"]]
                r = nn["rows"][i]
                bad["tier or score of a placed water"] += row[f"{p}_tier"] != r["tier"] or row[f"{p}_score"] != r["score"]
                tiers.append(r["tier"])
                scores.append(float(r["score"]))
                peaks += int(r["density_peak"])
                xyz, have = nn["xyz"][i], ["placed"]
            else:
                bad["tier or score without a placed water"] += bool(row[f"{p}_tier"] or row[f"{p}_score"])
            if row[f"{p}_deposited"]:
                j = lab_i[p][row[f"{p}_deposited"]]
                bad["cavity flag of a deposited water"] += row[f"{p}_internal"] != str(int(nn["internal"][j]))
                if have:
                    bad["distance placed to deposited"] += abs(float(row[f"{p}_dist"] or -9) - np.linalg.norm(xyz - nn["xyz"][nn["n_placed"] + j])) > 6e-4
                xyz = nn["xyz"][nn["n_placed"] + j]
                have.append("deposited")
            state = " + ".join(have)
            if not have:
                state, xyz = carried_state(N, Cy, members[k], p, gid)
            bad["state"] += row[f"{p}_state"] != state
            if xyz is None:
                bad["position where the site cannot be carried"] += bool(row[f"{p}_x"])
            else:
                got = np.array([float(row[f"{p}_{c}"] or "nan") for c in "xyz"])
                bad["position"] += not np.abs(got - xyz).max() < 6e-4
                bad["nearest protein atom"] += row[f"{p}_residue"] != nn["heavy_label"][nn["heavy_tree"].query(xyz)[1]]
        states = [row[f"{p}_state"] for p in ids]
        want = {"n_placed": sum(x.startswith("placed") for x in states), "n_deposited": sum("deposited" in x for x in states), "n_room": states.count("room"),
                "n_no_room": states.count("no room"), "n_not_comparable": states.count("not comparable")}
        bad["count columns"] += any(int(row[c]) != v for c, v in want.items())
        bad["best tier, best score or density peaks"] += (row["best_tier"], row["best_score"], row["n_density_peak"]) != (
            (min(tiers), f"{max(scores):.6f}", str(peaks)) if tiers else ("", "", ""))
    say("each cell carries its own water: tier, score, position, nearest atom, cavity flag, state; the row's counts follow from its cells [cells swapped between rows; a stale state or count]",
        sum(bad.values()) == 0, "; ".join(f"{k}: {v}" for k, v in bad.items() if v) or f"{len(S)} rows, {len(S) * len(ids)} cells")
    key = [(-int(r["n_placed"]), -int(r["n_deposited"]), -float(r["best_score"] or -1)) for r in S]
    say("sites are in the stated order and numbered in it [rows reordered or renumbered]", key == sorted(key) and [r["site"] for r in S] == [f"S{k + 1:05d}" for k in range(len(S))])
    # 5. the waters file
    base = list(csv.DictReader(open(os.path.join(a.list, "complex1_waters.csv"))))
    cols = list(base[0])
    same_rows = len(W) == len(base) and all(all(w[c] == b[c] for c in cols) for w, b in zip(W, base))
    say("the waters file is the list, row for row, with columns added [a row lost, reordered or edited]", same_rows, f"{len(W)} rows, {len(cols)} columns of the list")
    if not same_rows:
        return out
    wrong = Counter()
    n_dir = {p: (np.zeros(N[p]["n_placed"], int), np.zeros(N[p]["n_placed"], int)) for p in ids}
    for p in ids:  # direct agreement by another route: the links themselves
        nn = N[p]
        for t in ids:
            if t == p:
                continue
            kp = nn["n_placed"]
            fit = Cy[f"{p}>{t}:fitted"][:kp]
            xyz = Cy[f"{p}>{t}:xyz"][:kp]
            hit_p = np.zeros(kp, bool)
            hit_d = np.zeros(kp, bool)
            f = np.flatnonzero(fit)
            near_p = cKDTree(N[t]["xyz"][:N[t]["n_placed"]]).query_ball_point(xyz[f], LINK_R)
            near_d = cKDTree(N[t]["xyz"][N[t]["n_placed"]:]).query_ball_point(xyz[f], LINK_R)
            hit_p[f] = [len(x) > 0 for x in near_p]
            hit_d[f] = [len(x) > 0 for x in near_d]
            c = fit & (Cy[f"{p}>{t}:ok"][:kp] | hit_p | hit_d)
            n_dir[p][0][:] += c
            n_dir[p][1][:] += c & hit_p
    pos = {p: 0 for p in ids}
    for w in W:
        p = w["structure"]
        i = pos[p]
        pos[p] += 1
        row = S[site_of[N[p]["off"] + i]]
        other = [t for t in ids if t != p]
        wrong["site"] += w["site"] != row["site"]
        wrong["n_other_placed"] += int(w["n_other_placed"]) != sum(row[f"{t}_state"].startswith("placed") for t in other)
        wrong["n_other_deposited"] += int(w["n_other_deposited"]) != sum("deposited" in row[f"{t}_state"] for t in other)
        wrong["n_other_comparable"] += int(w["n_other_comparable"]) != sum(row[f"{t}_state"] not in ("not comparable", "no room") for t in other)
        wrong["direct_other_comparable"] += int(w["direct_other_comparable"]) != n_dir[p][0][i]
        wrong["direct_other_placed"] += int(w["direct_other_placed"]) != n_dir[p][1][i]
    for p in ids:  # deposited waters around, by all distances
        nn = N[p]
        kp = nn["n_placed"]
        dd = np.linalg.norm(nn["xyz"][:kp, None, :] - nn["xyz"][None, kp:, :], axis=2)
        cnt = ((dd > MIN_SEP) & (dd <= LOCAL_R)).sum(1)
        wrong["own_waters_around"] += int((cnt != np.array([int(w["own_waters_around"]) for w in W if w["structure"] == p])).sum())
    say("every water's site and its counts of other structures follow from the site table and the carried positions [a water pointing at another site; an edited count]",
        sum(wrong.values()) == 0, "; ".join(f"{k}: {v}" for k, v in wrong.items() if v) or f"{len(W)} waters")
    # 6. the list's own columns against the sites: every difference has its reason in the coordinates
    off = {p: 0 for p in ids}
    unexplained, n_list_only, n_site_only = 0, 0, 0
    for w in W:
        p = w["structure"]
        i = off[p]
        off[p] += 1
        nn = N[p]
        row = S[site_of[nn["off"] + i]]
        own = w["evidence"] == "own model"
        if row[f"{p}_deposited"]:
            dist = np.linalg.norm(nn["xyz"][i] - nn["xyz"][nn["n_placed"] + lab_i[p][row[f"{p}_deposited"]]])
            n_site_only += not own
            unexplained += (dist <= LINK_R) and not own  # within 1 A of a deposited water but not 'own model' in the list
        elif own:  # 'own model' in the list, but that deposited water is in another site: only if the two sites cannot be joined
            n_list_only += 1
            j = lab_i[p][w["own_water"]]
            unexplained += (mask[site_of[nn["off"] + i]] & mask[site_of[nn["off"] + nn["n_placed"] + j]]) == 0
    say("the list's 'own model' against the sites: differences are a deposited water more than 1 A away joined through another structure, or one in a site that cannot be joined "
        "with the water's site [sites that contradict the reviewed list]", unexplained == 0, f"in the list only {n_list_only}, by site only {n_site_only}, unexplained {unexplained}")
    # 7. the numbers
    D = J["direct_agreement"]
    tier = np.array([w["tier"] for w in W])
    new = np.array([w["evidence"].startswith("new") for w in W])
    dc = np.array([int(w["direct_other_comparable"]) for w in W]) >= 1
    dp = np.array([int(w["direct_other_placed"]) for w in W])
    diff = 0
    for key, sel in (("all", np.ones(len(W), bool)), ("new", new)):
        for t in list("ABCD") + ["All"]:
            m = sel & dc & (np.ones(len(W), bool) if t == "All" else tier == t)
            te = D["tested"][key][t]
            diff += sum(v["comparable"] for v in te.values()) != m.sum() or sum(v["placed_1"] for v in te.values()) != (m & (dp >= 1)).sum() \
                or sum(v["placed_2"] for v in te.values()) != (m & (dp >= 2)).sum()
    say("the agreement counts in sites.json equal the per-water columns [summary and files from different runs]", diff == 0, f"{diff} of 10 rows differ")
    fresh = json.loads(json.dumps(tables(S, W, D), default=lambda o: o.item()))
    stale = [k for k in fresh if json.dumps(fresh[k], sort_keys=True) != json.dumps(J["tables"].get(k), sort_keys=True)]
    wj = json.load(open(os.path.join(a.list, "waters.json")))["tally_deposited"]["second-stage order"]
    rec = fresh["deposited"]["internal"]["recovered"]
    say("the recovered count from the coordinates in the two files equals the list's own tally [a table built from another list than the reported one]",
        rec == round(wj["recovered_pct"] * wj["n_internal"] / 100) and len(W) == wj["placed"], f"{rec} of {wj['n_internal']}")
    say("the tables in sites.json equal a recount from the two files [tables older than the files; an edited number]",
        not stale and J["sites"] == len(S) and J["waters"]["all"] == n and J["links"]["n"] == len(links), "differ: " + ", ".join(stale) if stale else f"{len(fresh)} tables")
    return out


def tampered(S, W, J):
    """broken copies of the three files: name -> (S, W, J). Each one is a defect the check has to catch."""
    import copy
    ids = list(CI_IDS)
    num = {r["site"]: k for k, r in enumerate(S)}

    def fresh():
        return copy.deepcopy(S), copy.deepcopy(W), copy.deepcopy(J)

    def cells(p):
        return [c for c in S[0] if c.startswith(p + "_")]

    out = {}
    p = ids[0]
    # a placed water moved to another site (the cells of one structure swapped between two sites with several waters)
    two = [k for k, r in enumerate(S) if r[f"{p}_state"] == "placed" and int(r["n_placed"]) >= 3 and int(r["n_deposited"]) == 0][:2]
    s, w, j = fresh()
    for c in cells(p):
        s[two[0]][c], s[two[1]][c] = s[two[1]][c], s[two[0]][c]
    for r in w:
        if r["structure"] == p and num[r["site"]] in two:
            r["site"] = S[two[1] if num[r["site"]] == two[0] else two[0]]["site"]
    out["a placed water moved to another site"] = (s, w, j)
    # a deposited water dropped
    s, w, j = fresh()
    k = next(k for k, r in enumerate(S) if r[f"{p}_state"] == "deposited")
    s[k].update({f"{p}_deposited": "", f"{p}_internal": "", f"{p}_state": "room"})
    out["a deposited water dropped from the table"] = (s, w, j)
    # a site split in two
    s, w, j = fresh()
    k = next(k for k, r in enumerate(S) if r[f"{p}_state"] == "placed" and int(r["n_placed"]) == 2 and int(r["n_deposited"]) == 0)
    extra = {c: "" for c in S[0]}
    extra.update({c: s[k][c] for c in cells(p)}, site=f"S{len(S) + 1:05d}", n_placed="1", n_deposited="0", n_room="0", n_no_room="0", n_not_comparable="4",
                 best_tier=s[k][f"{p}_tier"], best_score=s[k][f"{p}_score"], n_density_peak="0")
    for q in ids[1:]:
        extra[f"{q}_state"] = "not comparable"
    for c in cells(p):
        s[k][c] = ""
    s[k].update({f"{p}_state": "room", "n_placed": "1", "n_room": str(int(s[k]["n_room"]) + 1)})
    s.append(extra)
    for r in w:
        if r["structure"] == p and r["site"] == S[k]["site"]:
            r["site"] = extra["site"]
    out["a site split in two"] = (s, w, j)
    # two sites merged
    s, w, j = fresh()
    q = ids[1]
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
    # single edits
    s, w, j = fresh()
    s[10]["n_placed"] = str(int(s[10]["n_placed"]) - 1)
    out["a count column edited"] = (s, w, j)
    s, w, j = fresh()
    ka, kb = [k for k, r in enumerate(S) if r[f"{p}_score"]][:2]
    s[ka][f"{p}_score"], s[kb][f"{p}_score"] = S[kb][f"{p}_score"], S[ka][f"{p}_score"]
    out["scores swapped between two rows"] = (s, w, j)
    s, w, j = fresh()
    k = next(k for k, r in enumerate(S) if r[f"{p}_state"] == "room")
    s[k].update({f"{p}_state": "no room", "n_room": str(int(s[k]["n_room"]) - 1), "n_no_room": str(int(s[k]["n_no_room"]) + 1)})
    out["a state changed from room to no room"] = (s, w, j)
    s, w, j = fresh()
    k = next(k for k, r in enumerate(S) if r[f"{p}_x"])
    s[k][f"{p}_x"] = f"{float(s[k][f'{p}_x']) + 0.5:.3f}"
    out["a position moved by 0.5 A"] = (s, w, j)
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
    j["tables"]["new_sites"]["2"]["n"] += 1
    out["sites.json: a table number edited"] = (s, w, j)
    s, w, j = fresh()
    j["direct_agreement"]["random order"][0][p]["new"]["placed_1"] += 50
    out["sites.json: a chance level edited"] = (s, w, j)
    return out


def write_out(d, S, W, J):
    os.makedirs(d, exist_ok=True)
    for name, rows in (("complex1_sites.csv", S), ("complex1_waters_sites.csv", W)):
        with open(os.path.join(d, name), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    json.dump(J, open(os.path.join(d, "sites.json"), "w"), indent=1)


def cmd_check(a):
    G = geometry(a)
    res = run_checks(a, a.out, G)
    for name, ok, detail in res:
        print(f"[{'ok' if ok else 'FAIL'}] {name}" + (f" - {detail}" if detail else ""), flush=True)
    good = all(ok for _, ok, _ in res)
    if a.tamper:
        import tempfile
        S, W = read_out(a.out)
        J = json.load(open(os.path.join(a.out, "sites.json")))
        print("\nbroken copies (each has to fail):")
        lines = [name for name, _, _ in res]
        for what, (s, w, j) in tampered(S, W, J).items():
            with tempfile.TemporaryDirectory() as d:
                write_out(d, s, w, j)
                failed = [lines.index(name) + 1 if name in lines else name for name, ok, _ in run_checks(a, d, G) if not ok]
            print(f"[{'caught' if failed else 'NOT CAUGHT'}] {what} - by line {', '.join(map(str, failed)) or '-'}", flush=True)
            good &= bool(failed)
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
    a = ap.parse_args()
    {"carry": cmd_carry, "pilot": cmd_pilot, "run": cmd_run, "report": cmd_report, "check": cmd_check}[a.cmd](a)
