#!/usr/bin/env python3
"""What the list still misses after the position step, and a placement that centres while it places (not kept).

After the position step (recentre.py) about 1,000 deposited internal waters are still missed, and about half of them
have two placed waters within 2.4 A of the site. The placement takes the best point of a scored region, closes the
points within 2.4 A of it and places the next water on what is left, so two waters can end either side of one site,
and the step cannot move either to the middle because the other is in the way.

Variants (loop records, commit 168caa2, written before any of them was counted against waters or maps):
  A  place, centre, close: waters best first by q x p; each new water is moved at once to the centre of the p >= 0.5
     points within R of it (weights q x p), inside the step's limits (2.4 A from every heavy atom and from every water
     placed before; else 3/4, 1/2, 1/4 of the move; else it stays); then the points within r of the moved water are
     closed. R 1.0 or 1.5 A; r 2.4 or 2.8 A; the centre over all p >= 0.5 points or over those still open.
  C  the plain placement at a spacing of 2.6 or 2.8 A, then the position step (R 1.5 A, q x p).
Baseline: the list after the position step. Rule: the one of recentre.py (its CONDITIONS), the setting of a structure
chosen on the other four, the same number of placed waters per structure.

The page also sorts the waters still missed: by the placed waters around the site, by cause, and by whether the site
has an N or O atom of the model to bond to. Sorting reads the deposited and map waters; nothing is fitted to them.

  run    -> <out>/misses.md, misses.json
  check  the numbers again, the limits, the centring move from its definition, counts redone without the search trees
         and from the structure files' text, broken copies that must be caught
"""
import argparse
import json
import os
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ci_only as CO  # noqa: E402
import common as C  # noqa: E402
import recentre as RC  # noqa: E402
from build_features import PHYS_NAMES  # noqa: E402
from evaluate import MATCH_R  # noqa: E402
from followup import MIN_SEP  # noqa: E402
from train import CI_IDS  # noqa: E402

N_REF = RC.N_REF
PARTNER_R = 3.5  # an N or O atom within this distance of a water can hold a hydrogen bond to it
SETTINGS_A = [(R, r, o) for R in (1.0, 1.5) for r in (2.4, 2.8) for o in (False, True)]  # the eight settings of the brief, in its order
SPACINGS_C = (2.6, 2.8)
GRID_LINK = 0.87  # two points of the 0.5 A grid are neighbours when they share a face, an edge or a corner (0.5, 0.71, 0.87 A)
REGION_BINS = ((1, 1), (2, 2), (3, 5), (6, 20), (21, None))
RADII = RC.RADIUS_TABLE


def name_a(s):
    return f"A: R {s[0]} Å, closes {s[1]} Å, centre over {'open' if s[2] else 'all'} points"


def name_c(r):
    return f"C: spacing {r} Å, then the step"


# ----------------------------------------------------------------------------- the variants
def place_centred(d, R, r, open_only, on=True, seeds=False):
    """variant A for one structure: positions (three decimals, best first) and the count of moves (a target within float tolerance of the water, about 0.003 A here,
    counts as no move, as in recentre.limits). R = 0: no move, the plain placement. seeds: also each water's grid point, as a position in the pool."""
    px, val, heavy, pt = d["px"], d["val"], d["heavy"], d["pt"]
    alive, n, P, grid = np.ones(len(px), bool), 0, np.zeros((1024, 3)), []
    st = {"full": 0, "shortened": 0, "stays": 0, "none": 0}
    lim2 = (MIN_SEP - RC.EPS) ** 2
    for i in np.argsort(-val, kind="stable"):
        if not alive[i]:
            continue
        x0 = px[i].astype(np.float64)
        x = x0
        if R > 0:
            nb = np.asarray(pt.query_ball_point(px[i], R), int)
            if open_only:
                nb = nb[alive[nb]]
            w = val[nb]
            tgt = (px[nb] * w[:, None]).sum(0) / w.sum() if len(nb) and w.sum() > 0 else x0
            if np.allclose(tgt, x0):
                st["none"] += 1
            else:
                for f in RC.FRACTIONS:
                    c = x0 + f * (tgt - x0)
                    if on and (heavy.query(c)[0] < MIN_SEP - RC.EPS or (((P[:n] - c) ** 2).sum(1) < lim2).any()):
                        continue
                    x = c
                    st["full" if f == 1.0 else "shortened"] += 1
                    break
                else:
                    st["stays"] += 1
        if n == len(P):
            P = np.vstack([P, np.zeros_like(P)])
        P[n] = np.round(x, 3)
        grid.append(i)
        alive[pt.query_ball_point(P[n], r)] = False
        alive[i] = False
        n += 1
    return (P[:n].copy(), st, np.array(grid, int)) if seeds else (P[:n].copy(), st)


def plain(d, r):
    """the pipeline's placement at spacing r: positions in the pool, best first"""
    px, val, pt = d["px"], d["val"], d["pt"]
    alive, acc = np.ones(len(px), bool), []
    for i in np.argsort(-val, kind="stable"):
        if alive[i]:
            acc.append(i)
            alive[pt.query_ball_point(px[i], r)] = False
    return np.array(acc, int)


def variants(E, D):
    """every setting's positions and tallies at N_REF placed waters per structure"""
    pos = {name_a(s): {T: place_centred(D[T], *s)[0] for T in CI_IDS} for s in SETTINGS_A}
    for r in SPACINGS_C:
        pos[name_c(r)] = {T: RC.step(dict(D[T], orig=D[T]["px"][plain(D[T], r)].astype(np.float64)), *RC.NEW)[0] for T in CI_IDS}
    for k, v in pos.items():
        assert all(len(v[T]) >= N_REF[T] for T in CI_IDS), f"{k}: a list is shorter than its number of placed waters"
    return pos, {k: RC.tallied(E, v) for k, v in pos.items()}


# ----------------------------------------------------------------------------- sorting the misses
def atoms(a, T):
    """the model's atoms without its waters: positions, elements, and the positions of the N and O atoms"""
    s = C.read_structure(os.path.join(a.ci_dir, f"{T}.pdb"))
    env = ~s["is_water"]
    return s["xyz"][env], s["el"][env], s["xyz"][env & np.isin(s["el"], ["N", "O"])]


def waters(E, T, s):
    return E.cand[T]["pos"].astype(np.float64) if s == "deposited" else np.asarray(E.S[T]["map_waters"], np.float64)


def regions(d, n):
    """the p >= 0.5 points as connected regions of the grid: each point's region, each region's size and the number of the first n placed waters in it"""
    pr = np.array(sorted(d["pt"].query_pairs(GRID_LINK)))
    g = coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(d["px"]),) * 2)
    nc, comp = connected_components(g, directed=False)
    seeds = np.searchsorted(d["pool"], d["lst"][:n])  # the list's own grid points; the pool is sorted
    assert np.array_equal(d["pool"][seeds], d["lst"][:n])
    return comp, np.bincount(comp, minlength=nc), np.bincount(comp[seeds], minlength=nc)


def bin_of(k):
    return next(f"{lo}" if lo == hi else f"{lo} or more" if hi is None else f"{lo} to {hi}" for lo, hi in REGION_BINS if k >= lo and (hi is None or k <= hi))


STANDS = ("two or more placed waters within 2.4 Å of the site: neither of the nearest two is on another deposited water",
          "two or more placed waters within 2.4 Å of the site: one of the nearest two is on another deposited water",
          "two or more placed waters within 2.4 Å of the site: both of the nearest two are on other deposited waters",
          "one placed water within 2.4 Å, 1.0 to 1.5 Å from the site, on no deposited water",
          "one placed water within 2.4 Å, over 1.5 Å from the site, on no deposited water",
          "one placed water within 2.4 Å, and it is on another deposited water",
          "no placed water within 2.4 Å")


def stands(E, D, pos_by, match=MATCH_R, with_regions=True):
    """the deposited internal waters with no placed water within 1 A, by the placed waters around the site; for the first class, the midpoint and the region"""
    n, mid, reg, per_placed = dict.fromkeys(STANDS, 0), 0, {}, {}
    for T in CI_IDS:
        x, pos = pos_by[T][:N_REF[T]], E.cand[T]["pos"].astype(np.float64)
        dpl, ipl = cKDTree(x).query(pos, k=2)
        on = cKDTree(E.cand[T]["water"]).query(x)[0] <= match
        comp, _, per = regions(D[T], N_REF[T]) if with_regions else (None, None, np.zeros(0, int))
        dpool, ipool = D[T]["pt"].query(pos)
        for k in per[per > 0]:
            per_placed[bin_of(k)] = per_placed.get(bin_of(k), 0) + int(k)
        for w in np.flatnonzero(dpl[:, 0] > match):
            A, B = ipl[w]
            if dpl[w, 0] > MIN_SEP:
                n[STANDS[6]] += 1
            elif dpl[w, 1] > MIN_SEP:
                n[STANDS[5] if on[A] else STANDS[3] if dpl[w, 0] <= 1.5 else STANDS[4]] += 1
            else:
                k = int(on[A]) + int(on[B])
                n[STANDS[k]] += 1
                if k == 0:
                    mid += int(np.linalg.norm((x[A] + x[B]) / 2 - pos[w]) <= match)
                if k == 0 and with_regions:
                    b = bin_of(per[comp[ipool[w]]]) if dpool[w] <= match and per[comp[ipool[w]]] else "no placed water in the region, or no p ≥ 0.5 point within 1 Å"
                    reg[b] = reg.get(b, 0) + 1
    return {"classes": n, "midpoint within 1 A": mid, "regions of the first class": reg, "placed waters by region": per_placed}


CAUSES = ("found: a placed water within 1 Å", "no p ≥ 0.5 point within 1 Å (the first stage)", "a p ≥ 0.5 point within 1 Å, a placed water 1 to 2.4 Å away (position)",
          "a p ≥ 0.5 point within 1 Å, no placed water within 2.4 Å (order)")


def causes(d, x, w):
    """recentre.loss for any set of waters w of one structure"""
    dn, has = cKDTree(x).query(w)[0], d["pt"].query(w)[0] <= MATCH_R
    return [int(m.sum()) for m in (dn <= MATCH_R, (dn > MATCH_R) & ~has, (dn > MATCH_R) & has & (dn <= MIN_SEP), (dn > MIN_SEP) & has)]


PARTNERS = ("an N or O atom within 3.5 Å", "no N or O atom within 3.5 Å", "an atom within 2.4 Å (no candidate point can be there)")


SHELL = ("all", "a deposited water within 3.5 Å", "a deposited or map water within 3.5 Å", "the nearest atom is a carbon", "missed after the step")


def partner_class(w, heavy, polar, partner_r=PARTNER_R):
    """0, 1, 2 = PARTNERS. Internal deposited waters are never in the last class: a candidate point is at least 2.4 A from every heavy atom."""
    k = np.where(polar.query(w)[0] <= partner_r, 0, 1)
    k[heavy.query(w)[0] < MIN_SEP] = 2
    return k


def partners(a, E, D, before, after, with_waters=False):
    """deposited internal and map waters by PARTNERS: how many, found before and after the step, with a p >= 0.5 point within 1 A; and the waters around the second class"""
    out = {s: {c: [0, 0, 0, 0] for c in PARTNERS} for s in ("deposited", "map")}
    shell = {s: {c: dict.fromkeys(SHELL, 0) for c in PARTNERS[:2]} for s in ("deposited", "map")}
    for T in CI_IDS:
        allx, el, polx = atoms(a, T)
        ta = cKDTree(allx)
        wat, mp = E.cand[T]["water"].astype(np.float64), np.asarray(E.S[T]["map_waters"], np.float64)
        assert np.abs(D[T]["heavy"].query(allx)[0]).max() < 1e-3, "the model's atoms read here are not the ones the limits use"
        polar = cKDTree(np.vstack([polx, wat]) if with_waters else polx)  # with_waters: a broken copy for the self-check
        t0, t1, tw, tm = cKDTree(before[T][:N_REF[T]]), cKDTree(after[T][:N_REF[T]]), cKDTree(wat), cKDTree(mp)
        for s, w in (("deposited", E.cand[T]["pos"].astype(np.float64)), ("map", mp)):
            k = partner_class(w, D[T]["heavy"], polar)
            f0, f1, sc = t0.query(w)[0] <= MATCH_R, t1.query(w)[0] <= MATCH_R, D[T]["pt"].query(w)[0] <= MATCH_R
            for c, name in enumerate(PARTNERS):
                m = k == c
                out[s][name] = [u + int(v) for u, v in zip(out[s][name], (m.sum(), (m & f0).sum(), (m & f1).sum(), (m & sc).sum()))]
            dwat = tw.query(w, k=2)[0][:, 1] if s == "deposited" else tw.query(w)[0]  # the nearest other deposited water
            dmap = tm.query(w, k=2)[0][:, 1] if s == "map" else tm.query(w)[0]
            carbon = el[ta.query(w)[1]] == "C"
            for c, name in enumerate(PARTNERS[:2]):
                m = k == c
                for key, v in zip(SHELL, (m, m & (dwat <= PARTNER_R), m & ((dwat <= PARTNER_R) | (dmap <= PARTNER_R)), m & carbon, m & ~f1)):
                    shell[s][name][key] += int(v.sum())
    return out, shell


def direction(a, E, D, pos_by):
    """is the placed water off in a direction the atoms or the Dowser energy could name? Each deposited internal water against the placed water nearest it."""
    assert PHYS_NAMES[0] == "dowser_E"
    rows = {"found (within 1 Å)": [], "missed, a placed water 1 to 2.4 Å away": []}
    for T in CI_IDS:
        cd = np.load(os.path.join(a.features, f"{T}_candidates.npz"))
        tc, en = cKDTree(cd["xyz"].astype(np.float64)), cd["phys"][:, 0].astype(np.float64)
        polar = cKDTree(atoms(a, T)[2])
        x, pos = pos_by[T][:N_REF[T]], E.cand[T]["pos"].astype(np.float64)
        dn, i = cKDTree(x).query(pos)
        for key, m in zip(rows, (dn <= MATCH_R, (dn > MATCH_R) & (dn <= MIN_SEP))):
            rows[key].append(np.column_stack([polar.query(pos[m])[0], polar.query(x[i[m]])[0], en[tc.query(pos[m])[1]], en[tc.query(x[i[m]])[1]]]))
    out = {}
    for key, v in rows.items():
        b = np.vstack(v)
        out[key] = {"n": int(len(b)), "nearest N or O, water": float(np.median(b[:, 0])), "nearest N or O, placed": float(np.median(b[:, 1])),
                    "placed farther from N or O by over 0.3 A": int((b[:, 1] - b[:, 0] > 0.3).sum()), "placed nearer by over 0.3 A": int((b[:, 0] - b[:, 1] > 0.3).sum()),
                    "energy lower at the water by over 2": int((b[:, 3] - b[:, 2] > 2).sum()), "energy lower at the placed water by over 2": int((b[:, 2] - b[:, 3] > 2).sum()),
                    "energy lower at the water": int((b[:, 2] < b[:, 3]).sum()), "energy lower at the placed water": int((b[:, 3] < b[:, 2]).sum())}
    return out


RHOS = (0.5, 0.75, 1.0)


def energy_move(a, E, pos_by):
    """a literal move towards lower energy: each placed water 1 to 2.4 A from a missed deposited water goes to the candidate point of lowest Dowser energy within rho of it.
    Counted: farther from the water, nearer, or unchanged (the lowest point is the candidate point nearest the placed water, or there is none)."""
    out = {str(r): [0, 0, 0] for r in RHOS}
    for T in CI_IDS:
        cd = np.load(os.path.join(a.features, f"{T}_candidates.npz"))
        cx, en = cd["xyz"].astype(np.float64), cd["phys"][:, 0].astype(np.float64)
        tc, x, pos = cKDTree(cx), pos_by[T][:N_REF[T]], E.cand[T]["pos"].astype(np.float64)
        dn, i = cKDTree(x).query(pos)
        for w in np.flatnonzero((dn > MATCH_R) & (dn <= MIN_SEP)):
            p_, c0 = x[i[w]], tc.query(x[i[w]])[1]
            for r in RHOS:
                nb = np.asarray(tc.query_ball_point(p_, r), int)
                c = nb[np.argmin(en[nb])] if len(nb) else c0
                out[str(r)][2 if c == c0 else 0 if np.linalg.norm(cx[c] - pos[w]) > dn[w] else 1] += 1
    return out


def gained_lost(E, base, pos):
    """waters found (within 1 A) by one list and not the other: [gained, lost] for the deposited internal and the map waters"""
    out = {}
    for s in ("deposited", "map"):
        g = l_ = 0
        for T in CI_IDS:
            w = waters(E, T, s)
            b, v = cKDTree(base[T][:N_REF[T]]).query(w)[0] <= MATCH_R, cKDTree(pos[T][:N_REF[T]]).query(w)[0] <= MATCH_R
            g, l_ = g + int((v & ~b).sum()), l_ + int((b & ~v).sum())
        out[s] = [g, l_]
    return out


JOIN_D = (2.6, 3.0)


def join_by_distance(E, pos_by, d_max):
    """each pair of placed waters at most d_max apart, taken alone: one water at their midpoint in place of the two. Deposited internal waters within 1 A of the
    midpoint and of neither water are gained, those within 1 A of one of the two and not of the midpoint are lost. Returns pairs, pairs that gain more than they lose,
    pairs that lose more than they gain, waters gained, waters lost. The freed place is not refilled."""
    n = up = down = gain = loss = 0
    for T in CI_IDS:
        x, tw = pos_by[T][:N_REF[T]], cKDTree(E.cand[T]["pos"])
        for i, j in sorted(cKDTree(x).query_pairs(d_max)):
            before = set(tw.query_ball_point(x[i], MATCH_R)) | set(tw.query_ball_point(x[j], MATCH_R))
            after = set(tw.query_ball_point((x[i] + x[j]) / 2, MATCH_R))
            g, l_ = len(after - before), len(before - after)
            n, up, down, gain, loss = n + 1, up + (g > l_), down + (l_ > g), gain + g, loss + l_
    return [n, up, down, gain, loss]


def new_on_reference(a, E, x):
    """the new waters among the first placed waters of the target's list x that have a water of the reference structure within 1 A: [on, comparable] (recentre.outside)"""
    o = RC.outside(a, E, {"orig": x}, x)
    return None if o is None else [o["re-centred, new waters, first"]["on"], o["re-centred, new waters, first"]["comparable"]]


def radii(E, pos_by):
    """deposited internal and map waters with a placed water within each radius, and the median distance from a deposited internal water to its placed water (within 2.4 A)"""
    n, dist = {str(r): [0, 0] for r in RADII}, []
    for T in CI_IDS:
        t = cKDTree(pos_by[T][:N_REF[T]])
        d0, d1 = t.query(E.cand[T]["pos"])[0], t.query(np.asarray(E.S[T]["map_waters"], np.float64))[0]
        for r in RADII:
            n[str(r)] = [n[str(r)][0] + int((d0 <= r).sum()), n[str(r)][1] + int((d1 <= r).sum())]
        dist.append(d0[d0 <= MIN_SEP])
    return {"found": n, "median distance": float(np.median(np.concatenate(dist)))}


# ----------------------------------------------------------------------------- run
def one_run(a, E, D):
    r = RC.one_run(E, D)
    base, unmoved = r["nested"], {T: D[T]["orig"] for T in CI_IDS}
    same = all(np.array_equal(place_centred(D[T], 0.0, MIN_SEP, False)[0], np.round(D[T]["orig"], 3)) and np.array_equal(D[T]["pool"][plain(D[T], MIN_SEP)], D[T]["lst"])
               for T in CI_IDS)
    pos, res = variants(E, D)
    out = {"final list": RC.total(r["base"]), "after the step": RC.total(base), "no move gives the stored list": bool(same), "settings": {}, "nested": {}}
    for k, v in res.items():
        vd = RC.verdict(v, base)
        out["settings"][k] = {"total": RC.total(v), "gain": vd["gain"], "kept": vd["kept"], "failed": vd["failed"],
                              "structures up": sum(RC.both(v, [p]) > RC.both(base, [p]) for p in CI_IDS)}
    picked = {}
    for fam, names in (("A", [name_a(s) for s in SETTINGS_A]), ("C", [name_c(x) for x in SPACINGS_C])):
        by, pick = RC.nested(res, names)
        out["nested"][fam] = {"total": RC.total(by), "verdict": RC.verdict(by, base), "pick": pick, "structures up": sum(RC.both(by, [p]) > RC.both(base, [p]) for p in CI_IDS)}
        picked[fam] = {T: pos[pick[T]][T] for T in CI_IDS}
    out["partners"], out["second shell"] = partners(a, E, D, unmoved, r["pos"])
    first = name_a(SETTINGS_A[0])
    short = lambda t: [sum(t["classes"][k] for k in STANDS[:3]), t["classes"][STANDS[0]], t["midpoint within 1 A"]]  # noqa: E731
    out["straddled"] = {"after the step": short(stands(E, D, r["pos"], with_regions=False)), first: short(stands(E, D, pos[first], with_regions=False))}
    fixed = r["settings"][RC.NEW + (1,)]  # the step with its one fixed setting on all five structures
    out["against the fixed setting"] = {"baseline": RC.both(base) - RC.both(fixed), **{k: RC.both(res[k]) - RC.both(fixed) for k in [first] + [name_c(x) for x in SPACINGS_C]}}
    out["radius nudged"] = {str(R): RC.verdict(RC.tallied(E, {T: place_centred(D[T], R, *SETTINGS_A[0][1:])[0] for T in CI_IDS}), base)["gain"]
                            for R in (SETTINGS_A[0][0] - 0.01, SETTINGS_A[0][0] + 0.01)}
    out["gained and lost"] = gained_lost(E, r["pos"], pos[first])
    return out, r, pos, picked


def compute(a):
    E = CO.Evidence(a.work, a.features)
    J, keep = {"n_ref": N_REF, "runs": {}}, {}
    for name, stage2, scores in RC.RUNS:
        D = RC.load_lists(a, E, stage2, scores)
        J["runs"][name], r, pos, picked = one_run(a, E, D)
        if name == RC.RUNS[0][0]:
            keep = {"D": D, "r": r, "pos": pos, "picked": picked}
        print(name, "after the step", J["runs"][name]["after the step"]["found"], J["runs"][name]["after the step"]["map_found"],
              {f: v["verdict"]["gain"] for f, v in J["runs"][name]["nested"].items()}, flush=True)
    D, r = keep["D"], keep["r"]
    J["stands"] = stands(E, D, r["pos"])
    J["causes"] = {s: [sum(v) for v in zip(*(causes(D[T], r["pos"][T][:N_REF[T]], w(T)) for T in CI_IDS))]
                   for s, w in (("deposited", lambda T: E.cand[T]["pos"].astype(np.float64)), ("map", lambda T: np.asarray(E.S[T]["map_waters"], np.float64)))}
    J["direction"] = direction(a, E, D, r["pos"])
    J["energy move"] = energy_move(a, E, r["pos"])
    J["join by distance"] = {str(x): join_by_distance(E, r["pos"], x) for x in JOIN_D}
    J["placed in regions of six or more"] = [sum(v for k, v in J["stands"]["placed waters by region"].items() if k in ("6 to 20", "21 or more")), sum(N_REF.values())]
    first = name_a(SETTINGS_A[0])  # the one setting that gains in every run; its R is 1.0 A, the baseline's 1.5 A, so the step at R 1.0 A is counted beside it
    J["radii"] = {"after the step": radii(E, r["pos"]), first: radii(E, keep["pos"][first]),
                  f"the step at R {SETTINGS_A[0][0]} Å": radii(E, {T: RC.step(D[T], SETTINGS_A[0][0], RC.NEW[1])[0] for T in CI_IDS})}
    J["reference"] = {"target": a.target, "name": a.ref_name, "after the step": new_on_reference(a, E, r["pos"][a.target]), first: new_on_reference(a, E, keep["pos"][first][a.target])}
    J["moves, A"] = {k: {s: sum(place_centred(D[T], *st)[1][s] for T in CI_IDS) for s in ("full", "shortened", "stays", "none")}
                     for k, st in ((name_a(s), s) for s in SETTINGS_A[:1])}
    return J, keep, E


def pct(x, n):
    return f"{100 * x / n:.1f}%"


def signed(xs):
    return ", ".join(f"{x:+d}" for x in xs)


def render(J):
    runs = J["runs"]
    r0 = runs[RC.RUNS[0][0]]
    first_a = name_a(SETTINGS_A[0])
    gains = {f: [v["nested"][f]["verdict"]["gain"] for v in runs.values()] for f in ("A", "C")}
    best = [max(s["gain"] for s in v["settings"].values()) for v in runs.values()]
    need = int(np.ceil((r0["after the step"]["n_int"] + r0["after the step"]["n_map"]) / 100))
    # the sentences below say "not kept" and "no setting": stop if the numbers say otherwise
    assert not any(v["nested"][f]["verdict"]["kept"] for v in runs.values() for f in ("A", "C")) and not any(s["kept"] for v in runs.values() for s in v["settings"].values())
    assert all(v["no move gives the stored list"] for v in runs.values()) and max(best) < need
    st, cl = J["stands"], J["stands"]["classes"]
    missed = sum(cl.values())
    assert missed == r0["after the step"]["n_int"] - r0["after the step"]["found"] == sum(J["causes"]["deposited"][1:])
    crowded, first = sum(cl[k] for k in STANDS[:3]), cl[STANDS[0]]
    reg = st["regions of the first class"]
    big = sum(v for k, v in reg.items() if k in ("6 to 20", "21 or more"))
    big_all, placed_all = J["placed in regions of six or more"]
    sd = [(v["straddled"]["after the step"], v["straddled"][first_a]) for v in runs.values()]
    assert sd[0][0] == [crowded, first, st["midpoint within 1 A"]] and all(a_[0] > 0.9 * b[0] for b, a_ in sd)  # "does not remove": the class is still there in every run
    jn = J["join by distance"]
    assert all(v[2] > v[1] and v[4] > v[3] for v in jn.values())  # "distance alone loses more than it finds"
    P, sh = r0["partners"], r0["second shell"]
    share = lambda s, c, j: [100 * v["partners"][s][c][j] / v["partners"][s][c][0] for v in runs.values()]  # noqa: E731
    rng = lambda x: f"{min(x):.1f}% to {max(x):.1f}%" if round(min(x), 1) != round(max(x), 1) else f"{x[0]:.1f}%"  # noqa: E731
    with_, without = PARTNERS[0], PARTNERS[1]
    assert max(share("deposited", without, 2)) < min(share("deposited", with_, 2)) / 2 and max(share("map", without, 2)) < min(share("map", with_, 2)) / 2
    near = lambda s, c, key=SHELL[1]: (sh[s][c][key], sh[s][c]["all"])  # noqa: E731
    assert near("deposited", without)[0] / near("deposited", without)[1] > near("deposited", with_)[0] / near("deposited", with_)[1] + 0.15  # "waters next to water", deposited
    mis_dep, mis_map = sum(J["causes"]["deposited"][1:]), sum(J["causes"]["map"][1:])
    fx, fb = [v["against the fixed setting"][first_a] for v in runs.values()], [v["against the fixed setting"]["baseline"] for v in runs.values()]
    nud = {R: [v["radius nudged"][R] for v in runs.values()] for R in r0["radius nudged"]}
    fa = [v["settings"][first_a]["gain"] for v in runs.values()]
    L = ["# What the list still misses after the position step", "",
         f"**Result.** A placement that centres each water while it places is not kept, and it does not do what it was built for. Chosen per structure on the other four, it changes deposited plus map waters found by "
         f"{signed(gains['A'])} in the three runs against the list after the position step; the rule asks for {need}. No single setting passes the rule in any run. "
         f"The misses with two or more placed waters within 2.4 Å of the site number {sd[0][0][0]} after the step and {sd[0][1][0]} with the best setting "
         f"({'; '.join(f'{b[0]} and {a_[0]}' for b, a_ in sd[1:])} in the other runs). A wider spacing loses waters. The final list and the position step stay as they are.", "",
         f"**What the misses show.** Of the {missed:,} deposited internal waters still missed, {crowded} have two or more placed waters within 2.4 Å of the site. No rule was found that picks the pairs to join: "
         f"distance alone loses more than it finds (of {jn[str(JOIN_D[0])][0]:,} pairs of placed waters up to {JOIN_D[0]} Å apart, one water at the midpoint gains for {jn[str(JOIN_D[0])][1]} and loses for {jn[str(JOIN_D[0])][2]:,}), "
         "and a rule that reads the pair's scores was not tried. "
         f"The lowest found rate is at waters with no N or O atom of the model within {PARTNER_R} Å: {rng(share('deposited', without, 2))} of the deposited ones are found and "
         f"{rng(share('map', without, 2))} of the map waters, against {rng(share('deposited', with_, 2))} and {rng(share('map', with_, 2))} for waters with one. "
         f"The class holds {sh['deposited'][without][SHELL[4]]} of the {mis_dep:,} deposited misses and {sh['map'][without][SHELL[4]]} of the {mis_map:,} map misses. "
         f"Of its deposited waters {near('deposited', without)[0]} of {near('deposited', without)[1]} have another deposited water within {PARTNER_R} Å, against {near('deposited', with_)[0]:,} of {near('deposited', with_)[1]:,} of the rest: "
         "they are waters next to water, and each point is scored against the model's atoms alone. For the map waters the difference is small, and some of those peaks may not be waters.", "",
         "Everything here is from stored arrays and the structure files. Sorting the misses reads the deposited and map waters; nothing is fitted to them. "
         f"Counts are at the reference number of placed waters ({' / '.join(f'{N_REF[T]:,}' for T in CI_IDS)}), a match is a placed water within {MATCH_R:g} Å, and where no run is named it is the reported run.", "",
         "## A placement that centres while it places", "",
         "The pipeline takes the best point of a scored region, closes the points within 2.4 Å of it and places the next water on what is left. A water placed at the edge of a region leaves the far edge open, "
         "and a second water goes there. Variant A moves each new water to the centre of the p ≥ 0.5 points around it before it closes the points around the water, so that a region is closed from its middle. "
         "Variant C keeps the placement and widens the spacing. The variants and the rule were written down (loop records, commit 168caa2) before any of them was counted.", "",
         "| setting (the same on all five structures) | deposited found | map waters found | new waters on a density peak | change in both sets: reported, second, third run | kept |", "|---|---|---|---|---|---|",
         f"| the final list | {r0['final list']['found']:,} | {r0['final list']['map_found']:,} | {pct(r0['final list']['new_density'], r0['final list']['new'])} | | |",
         f"| after the position step (baseline) | {r0['after the step']['found']:,} | {r0['after the step']['map_found']:,} | {pct(r0['after the step']['new_density'], r0['after the step']['new'])} | 0, 0, 0 | |"]
    for k, s in r0["settings"].items():
        t = s["total"]
        L += [f"| {k} | {t['found']:,} | {t['map_found']:,} | {pct(t['new_density'], t['new'])} | {signed([v['settings'][k]['gain'] for v in runs.values()])} | no |"]
    for f, lab in (("A", "A, the setting of each structure chosen on the other four"), ("C", "C, chosen on the other four")):
        t = r0["nested"][f]["total"]
        L += [f"| **{lab}** | {t['found']:,} | {t['map_found']:,} | {pct(t['new_density'], t['new'])} | {signed(gains[f])} | **no** |"]
    ra, rb, rs, mv = J["radii"][first_a], J["radii"]["after the step"], J["radii"][f"the step at R {SETTINGS_A[0][0]} Å"], J["moves, A"][first_a]
    at = lambda x, r: x["found"][str(r)][0]  # noqa: E731
    assert at(ra, 0.5) > at(rs, 0.5) > at(rb, 0.5) and at(ra, 0.5) - at(rs, 0.5) < at(rs, 0.5) - at(rb, 0.5) and at(ra, 1.5) < at(rb, 1.5)  # "closer, but mostly as the step at its radius does"
    lose28 = [s["gain"] for v in runs.values() for k, s in v["settings"].items() if "closes 2.8" in k]
    gl = r0["gained and lost"]
    L += ["", f"Baseline of the other runs: {', '.join(f'{v['after the step']['found']:,} and {v['after the step']['map_found']:,}' for v in list(runs.values())[1:])}. "
          f"The rule needs +{need} and four of five structures up; variant A has {', '.join(str(v['nested']['A']['structures up']) for v in runs.values())} structures up.", "",
          "- **It does not remove the straddled sites.** Deposited internal waters missed with two or more placed waters within 2.4 Å of the site, after the step and with the best setting (R 1.0 Å, closing at 2.4 Å, the centre over all points): "
          + "; ".join(f"{b[0]} and {a_[0]}" for b, a_ in sd) + " in the three runs. Of them with neither of the nearest two on a deposited water: " + "; ".join(f"{b[1]} and {a_[1]}" for b, a_ in sd)
          + ". With the midpoint of the two within 1 Å of the site: " + "; ".join(f"{b[2]} and {a_[2]}" for b, a_ in sd) + ".",
          f"- **The best setting's gain depends on the baseline and on the exact radius.** Against the baseline of the rule it is {signed(fa)}. Against the position step with its one fixed setting on all five structures "
          f"(R {RC.NEW[0]} Å, {RC.W_NAME[RC.NEW[1]]}) it is {signed(fx)}: the baseline of the rule is {signed(fb)} against that. "
          + " ".join(f"With R {R} Å it is {signed(v)}." for R, v in nud.items()) + " Points exactly 1.0 Å from a water are in or out of its neighbourhood by float round-off. "
          f"Variant C against the fixed setting: {'; '.join(signed([v['against the fixed setting'][name_c(x)] for v in runs.values()]) + f' at {x} Å' for x in SPACINGS_C)}. "
          f"Closing at 2.8 Å loses {-max(lose28)} to {-min(lose28)} waters in every run: true waters do sit closer than 2.8 Å to each other, as the earlier spacing work found.",
          f"- **It puts waters closer, but mostly as the step at its radius does.** At a match radius of 0.5 Å the best setting finds {at(ra, 0.5):,} deposited waters, the position step at R 1.0 Å {at(rs, 0.5):,} "
          f"and the baseline (R 1.5 Å) {at(rb, 0.5):,}; at 1.5 Å {at(ra, 1.5):,}, {at(rs, 1.5):,} and {at(rb, 1.5):,}. "
          f"The median distance from a deposited water to its placed water is {ra['median distance']:.3f}, {rs['median distance']:.3f} and {rb['median distance']:.3f} Å. "
          f"A smaller radius trades waters 1 to 1.5 Å away for waters within 0.5 Å; centring while placing adds {at(ra, 0.5) - at(rs, 0.5)} waters at 0.5 Å to that. "
          f"At 1 Å the best setting finds {gl['deposited'][0]} deposited waters the baseline misses and misses {gl['deposited'][1]} it finds (map waters: {gl['map'][0]} and {gl['map'][1]})."]
    ref = J["reference"]
    if ref["after the step"]:
        (b_on, b_n), (a_on, a_n) = ref["after the step"], ref[first_a]
        L += [f"- **Against {ref['name']}** ({ref['target']}'s enzyme, solved again): of {ref['target']}'s new waters that can be carried over, {b_on} of {b_n:,} ({pct(b_on, b_n)}) have a {ref['name']} water within 1 Å after the step "
              f"and {a_on} of {a_n:,} ({pct(a_on, a_n)}) with the best setting."]
    L += [f"- **The code is the pipeline's when the move is switched off.** With no move and closing at 2.4 Å it gives the stored list back, water for water, in all three runs. "
          f"In the best setting {mv['full']:,} waters move in full, {mv['shortened']:,} part of the way, {mv['stays']:,} are held by the limits and {mv['none']:,} have no move to make (whole lists).",
          "- **Not run.** Variant B of the brief, joining pairs after placement by a rule on the region's shape, was to be tried only if the misses pointed to such a rule. None came out of the counts below, "
          "and joining by distance alone loses more than it finds. A learned rule on the scores of the pair is open. The brief also named a random-join control (it guards a gain against \"any thinning helps\"); "
          "there is no gain, and it was not run. The lists of the two outside structures were for a kept variant.", "",
          "## The misses by the placed waters around the site", "",
          f"The {missed:,} deposited internal waters with no placed water within 1 Å after the step:", "", "| | waters |", "|---|---|"]
    L += [f"| {k} | {v:,} |" for k, v in cl.items()]
    L += ["", f"In {st['midpoint within 1 A']} of the {first} of the first row the midpoint of the nearest two placed waters is within 1 Å of the site: one water where two were placed would find it. "
          "The p ≥ 0.5 points form connected regions of the grid, and the first row's waters sort by the number of placed waters in their region like this:", "",
          "| placed waters in the region | missed waters of the first row | all placed waters |", "|---|---|---|"]
    order = [bin_of(lo) for lo, _ in REGION_BINS]
    L += [f"| {b} | {reg.get(b, 0)} | {st['placed waters by region'].get(b, 0):,} |" for b in order]
    other = sum(v for k, v in reg.items() if k not in order)
    L += [f"| none, or no p ≥ 0.5 point within 1 Å | {other} | |", "",
          f"Region size does not single these waters out: {big} of the {first} ({pct(big, first)}) lie in regions that hold six or more placed waters, and so do {big_all:,} of all {placed_all:,} placed waters ({pct(big_all, placed_all)}). "
          "Distance between the two placed waters does not either:", "",
          "| pairs of placed waters | pairs | gain more than they lose | lose more than they gain | deposited waters gained | lost |", "|---|---|---|---|---|---|"]
    L += [f"| up to {d_} Å apart | {v[0]:,} | {v[1]:,} | {v[2]:,} | {v[3]:,} | {v[4]:,} |" for d_, v in jn.items()]
    L += ["", "One water at the midpoint in place of the two, each pair taken alone, the freed place not refilled; deposited internal waters within 1 Å count. "
          "A rule that reads the scores of the pair was not tried.", "",
          "## The misses by cause, deposited and map waters", "", "| | deposited internal | map waters |", "|---|---|---|"]
    L += [f"| {c} | {J['causes']['deposited'][k]:,} | {J['causes']['map'][k]:,} |" for k, c in enumerate(CAUSES)]
    assert J["causes"]["deposited"][2] == max(J["causes"]["deposited"][1:]) and J["causes"]["map"][2] == max(J["causes"]["map"][1:])  # "position is the largest loss in both sets"
    L += [f"| all | {sum(J['causes']['deposited']):,} | {sum(J['causes']['map']):,} |", "",
          f"Position is the largest loss in both sets. For the map waters the first stage is the second: {J['causes']['map'][1]:,} have no p ≥ 0.5 point within 1 Å.", "",
          "## The misses by what the water can bond to", "",
          f"Each water is sorted by the model's atoms around it (waters left out): an N or O atom within {PARTNER_R} Å, none, or any atom within 2.4 Å. "
          "A candidate point is at least 2.4 Å from every atom, so the last class has no point of its own; no deposited internal water is in it.", "",
          "| | waters | found by the final list | found after the step | a p ≥ 0.5 point within 1 Å |", "|---|---|---|---|---|"]
    for s, lab in (("deposited", "deposited internal"), ("map", "map waters")):
        for c in PARTNERS:
            n, f0, f1, sc = P[s][c]
            if n:
                L += [f"| {lab}: {c} | {n:,} | {f0:,} ({pct(f0, n)}) | {f1:,} ({pct(f1, n)}) | {pct(sc, n)} |"]
    close = [(v["partners"]["map"][PARTNERS[2]][1], v["partners"]["map"][PARTNERS[2]][2]) for v in runs.values()]
    assert all(b_ <= a_ for a_, b_ in close)  # "the step does not raise them"
    L += ["", f"Over the three runs, after the step: deposited {rng(share('deposited', with_, 2))} with an N or O atom near and {rng(share('deposited', without, 2))} without; "
          f"map waters {rng(share('map', with_, 2))} and {rng(share('map', without, 2))}.", "",
          f"- **For the deposited waters the class is waters next to water.** {near('deposited', without)[0]} of the {near('deposited', without)[1]} have another deposited water within {PARTNER_R} Å ({pct(*near('deposited', without))}), "
          f"against {near('deposited', with_)[0]:,} of the {near('deposited', with_)[1]:,} with an N or O atom near ({pct(*near('deposited', with_))}). Distance is all that is measured.",
          f"- **For the map waters it is less clear.** {near('map', without, SHELL[2])[0]} of the {near('map', without)[1]} have a deposited or map water within {PARTNER_R} Å ({pct(*near('map', without, SHELL[2]))}), "
          f"against {near('map', with_, SHELL[2])[0]:,} of {near('map', with_)[1]:,} ({pct(*near('map', with_, SHELL[2]))}); {near('map', without)[0]} have a deposited water, and the nearest atom is a carbon for {near('map', without, SHELL[3])[0]}. "
          "Some of these peaks may not be waters, and then a low found rate is partly right.",
          f"- **The class is small**: {pct(near('deposited', without)[1], sum(J['causes']['deposited']))} of the deposited internal waters and {pct(near('map', without)[1], sum(J['causes']['map']))} of the map waters; "
          f"{sh['deposited'][without][SHELL[4]]} of the {mis_dep:,} deposited misses and {sh['map'][without][SHELL[4]]} of the {mis_map:,} map misses.",
          "- **Both stages lose them.** The first stage marks fewer of their sites (last column), and of the marked ones fewer are found.",
          f"- **The map waters with an atom within 2.4 Å** ({P['map'][PARTNERS[2]][0]:,}) have no candidate point of their own, and the step does not raise them: "
          f"{'; '.join(f'{a_} and {b_}' for a_, b_ in close)} found before and after it in the three runs.",
          "- **An earlier test gave the network its neighbouring waters as inputs** and gained nothing on Complex I (README, earlier work; commit eb70401). It was counted on all waters, not on this class.", "",
          "## Is the placed water off in a direction that could be named?", ""]
    d, df, em = J["direction"]["missed, a placed water 1 to 2.4 Å away"], J["direction"]["found (within 1 Å)"], J["energy move"]
    assert all(v[0] > v[1] for v in em.values())  # "farther more often than nearer"
    L += [f"Weakly, and not in a way a move could use. For the {d['n']} missed deposited waters with a placed water 1 to 2.4 Å away, the nearest N or O atom is {d['nearest N or O, water']:.2f} Å from the water and "
          f"{d['nearest N or O, placed']:.2f} Å from the placed water (medians); the placed water is farther by over 0.3 Å for {d['placed farther from N or O by over 0.3 A']} and nearer for {d['placed nearer by over 0.3 A']}. "
          f"The placed water sits at the lower Dowser energy for {d['energy lower at the placed water']} and the true water for {d['energy lower at the water']} "
          f"(the energy of the nearest candidate point; for the {df['n']:,} found waters {df['energy lower at the placed water']:,} and {df['energy lower at the water']}). "
          f"A move to the candidate point of lowest energy within {', '.join(em)} Å of the placed water takes it farther from the water for {', '.join(str(v[0]) for v in em.values())} "
          f"and nearer for {', '.join(str(v[1]) for v in em.values())} (no move for {', '.join(str(v[2]) for v in em.values())}).", "",
          "## Limits", "",
          "- The split of the misses by placed waters was counted before the rule was written (it is why the variants were tried). The regions, the causes for the map waters, the partner classes, "
          f"the join by distance and the direction were counted after the variants' result, and their thresholds ({PARTNER_R} Å, {' and '.join(str(x) for x in JOIN_D)} Å, the region bins, 0.3 Å, the radii of the energy move) were chosen then.",
          "- The sorting of the misses reads the waters of the tested structures. It says where the list fails, not how to fix it.",
          "- The baseline of the rule is the step with each structure's setting chosen on the other four. In the second run it is below the step with one fixed setting, which flatters the variants there (second bullet above).",
          "- Regions are grid-connected p ≥ 0.5 points; the number of placed waters in a region counts the list's own grid points, before the step.",
          f"- The N or O atoms are those of the deposited models, lipids and cofactors included; {PARTNER_R} Å is a common limit for a hydrogen bond, not fitted. Whether a water bonds to another water is judged by distance alone.",
          "- A target within about 0.003 Å of a water (float tolerance) counts as no move, here and in the position step.",
          "- The partner classes of runs two and three use those runs' lists; the tables are the reported run.",
          "- One independent review recounted the first version (commit cba7f44) with its own code and got every count of it, the variants' lists included. Its findings on the text are worked in: "
          "the straddled sites under variant A, the join by distance in place of a claim about shape, the fixed-setting baseline and the nudged radius, the map waters' weaker case, the energy move, "
          "the gained and lost waters and the count against 9SMI that the brief had named, and the first sentence of these limits. The added counts and the corrected text were not reviewed again.", "",
          "Files: `misses.json` (every number above)."]
    return "\n".join(L) + "\n"


def cmd_run(a):
    J, _, _ = compute(a)
    os.makedirs(a.out, exist_ok=True)
    json.dump(J, open(os.path.join(a.out, "misses.json"), "w"), indent=1)
    open(os.path.join(a.out, "misses.md"), "w").write(render(J))
    print("wrote", a.out)


# ----------------------------------------------------------------------------- self-check
def brute_min(x, y, k=1):
    """the k smallest distances from each row of x to the rows of y, with no search tree"""
    out = np.empty((len(x), k))
    for i in range(0, len(x), 128):
        d = np.sqrt(((x[i:i + 128, None, :] - y[None, :, :]) ** 2).sum(2))
        out[i:i + 128] = np.sort(d, axis=1)[:, :k] if k > 1 else d.min(1, keepdims=True)
    return out


def text_atoms(path):
    """N and O atoms and all heavy atoms straight from the file's text: first model, first altloc, waters and hydrogens left out"""
    seen, xyz, polar = set(), [], []
    for ln in open(path):
        if ln.startswith("ENDMDL"):
            break
        if not ln.startswith(("ATOM  ", "HETATM")) or ln[17:20].strip() in C.WATER_RES:
            continue
        el = ln[76:78].strip().upper() or ln[12:14].strip().lstrip("0123456789")[:1]
        key = (ln[21], ln[22:27], ln[17:20], ln[12:16])
        if el in ("H", "D") or key in seen:
            continue
        seen.add(key)
        xyz.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        polar.append(el in ("N", "O"))
    return np.array(xyz), np.array(polar)


def cmd_check(a):
    ok_all = True

    def line(ok, msg):
        nonlocal ok_all
        ok_all &= bool(ok)
        print(("ok    " if ok else "FAIL  ") + msg, flush=True)

    stored = json.load(open(os.path.join(a.out, "misses.json")))
    J, keep, E = compute(a)
    same = json.loads(json.dumps(J)) == stored
    line(same, "every number of misses.json again from the stored arrays and the structure files (the same code run again)")
    line(open(os.path.join(a.out, "misses.md")).read() == render(stored), "the page is the one the stored numbers give")
    line(all(v["no move gives the stored list"] for v in J["runs"].values()), "variant A with no move, and the plain placement at 2.4 A, give the stored list back in all three runs")
    D, r = keep["D"], keep["r"]
    hold = all(RC.limits_hold(place_centred(D[T], *s)[0], D[T]["heavy"]) for s in SETTINGS_A for T in CI_IDS)
    loose = all(RC.limits_hold(place_centred(D[T], *SETTINGS_A[0], on=False)[0], D[T]["heavy"]) for T in CI_IDS)
    line(hold and not loose, f"variant A keeps every water 2.4 A from every atom and every other water in all eight settings (reported run); a copy with the limits off does not ({'caught' if not loose else 'NOT caught'})")
    # the centring move from its definition, with no search tree: every 4th water of one structure must sit on the line from its grid point to the centre, at an allowed fraction
    T, (R, r_close, _) = a.target, SETTINGS_A[0]
    d = D[T]
    P, _, grid = place_centred(d, R, r_close, False, seeds=True)
    bad = moved = 0
    for k in range(0, N_REF[T], 4):
        x0 = d["px"][grid[k]].astype(np.float64)
        dist = np.sqrt(((d["px"] - x0) ** 2).sum(1))
        hit = False
        for edge in (1e-9, -1e-9):  # a point exactly R away is in or out by round-off: either reading is taken
            nb = dist <= R + edge
            tgt = (d["px"][nb] * d["val"][nb, None]).sum(0) / d["val"][nb].sum()
            hit |= any(np.abs(P[k] - np.round(x0 + f * (tgt - x0), 3)).max() < 1.5e-3 for f in RC.FRACTIONS + (0.0,))
        bad += not hit
        moved += bool(np.abs(P[k] - np.round(x0, 3)).max() > 1e-3)
    line(bad == 0 and moved > 100, f"the centring move from its definition, no search tree: {N_REF[T] // 4 + (N_REF[T] % 4 > 0)} waters of {T}, {moved} moved, {bad} off the line from grid point to centre")
    # the split of the misses again, with no search tree, for every structure
    n, sub, mid = dict.fromkeys(("missed", "two", "one", "none"), 0), [0, 0, 0], 0
    cause = {"deposited": [0, 0, 0, 0], "map": [0, 0, 0, 0]}
    for T in CI_IDS:
        x, pos = r["pos"][T][:N_REF[T]], E.cand[T]["pos"].astype(np.float64)
        d2 = brute_min(pos, x, 2)
        on = brute_min(x, E.cand[T]["water"].astype(np.float64))[:, 0] <= MATCH_R
        miss = d2[:, 0] > MATCH_R
        n["missed"] += int(miss.sum())
        n["two"] += int((miss & (d2[:, 1] <= MIN_SEP)).sum())
        n["one"] += int((miss & (d2[:, 0] <= MIN_SEP) & (d2[:, 1] > MIN_SEP)).sum())
        n["none"] += int((miss & (d2[:, 0] > MIN_SEP)).sum())
        for w in np.flatnonzero(miss & (d2[:, 1] <= MIN_SEP)):
            two = np.argsort(np.sqrt(((x - pos[w]) ** 2).sum(1)))[:2]
            k = int(on[two[0]]) + int(on[two[1]])
            sub[k] += 1
            mid += int(k == 0 and np.sqrt(((x[two].mean(0) - pos[w]) ** 2).sum()) <= MATCH_R)
        for s_ in cause:
            w = waters(E, T, s_)
            dn, has = brute_min(w, x)[:, 0], brute_min(w, D[T]["px"].astype(np.float64))[:, 0] <= MATCH_R
            for j, m in enumerate((dn <= MATCH_R, (dn > MATCH_R) & ~has, (dn > MATCH_R) & has & (dn <= MIN_SEP), (dn > MIN_SEP) & has)):
                cause[s_][j] += int(m.sum())
    cl = stored["stands"]["classes"]
    line([n["two"], n["one"], n["none"]] == [sum(cl[k] for k in STANDS[:3]), sum(cl[k] for k in STANDS[3:6]), cl[STANDS[6]]] and n["missed"] == sum(cl.values())
         and sub == [cl[k] for k in STANDS[:3]] and mid == stored["stands"]["midpoint within 1 A"],
         f"the misses by the placed waters around the site, counted with no search tree: {n['two']} / {n['one']} / {n['none']} of {n['missed']}; {sub[0]} / {sub[1]} / {sub[2]}; midpoint {mid}")
    line(cause == stored["causes"], f"the misses by cause, counted with no search tree: deposited {cause['deposited']}, map {cause['map']}")
    # the partner classes again from the structure files' text, with no search tree
    cnt, found = {"deposited": [0, 0, 0], "map": [0, 0, 0]}, {"deposited": [0, 0, 0], "map": [0, 0, 0]}
    for T in CI_IDS:
        xyz, pol = text_atoms(os.path.join(a.ci_dir, f"{T}.pdb"))
        for s_ in cnt:
            w = waters(E, T, s_)
            dp, dh, dn = brute_min(w, xyz[pol])[:, 0], brute_min(w, xyz)[:, 0], brute_min(w, r["pos"][T][:N_REF[T]])[:, 0]
            k = np.where(dh < MIN_SEP, 2, np.where(dp <= PARTNER_R, 0, 1))
            for c in range(3):
                cnt[s_][c] += int((k == c).sum())
                found[s_][c] += int(((k == c) & (dn <= MATCH_R)).sum())
    Ps = stored["runs"][RC.RUNS[0][0]]["partners"]
    line(all(cnt[s_] == [Ps[s_][c][0] for c in PARTNERS] and found[s_] == [Ps[s_][c][2] for c in PARTNERS] for s_ in cnt),
         f"waters by partner, read from the files' text with no search tree: deposited {cnt['deposited']} found {found['deposited']}, map {cnt['map']} found {found['map']}")
    # broken copies: each shows that a count moves under a gross change, not that a subtle error would be caught
    unmoved = {T: D[T]["orig"] for T in CI_IDS}
    Pd = Ps["deposited"]
    wrong = partners(a, E, D, unmoved, r["pos"], with_waters=True)[0]["deposited"][PARTNERS[1]][0]
    line(wrong != Pd[PARTNERS[1]][0], f"broken copy: waters counted among the partner atoms leave {wrong} deposited waters without a partner, not {Pd[PARTNERS[1]][0]} ({'caught' if wrong != Pd[PARTNERS[1]][0] else 'NOT caught'})")
    loose = sum(stands(E, D, r["pos"], match=1.2, with_regions=False)["classes"].values())
    line(loose != sum(cl.values()), f"broken copy: a match radius of 1.2 A leaves {loose} misses, not {sum(cl.values())} ({'caught' if loose != sum(cl.values()) else 'NOT caught'})")
    shifted = RC.verdict(RC.tallied(E, {T: v + np.array([1.0, 0, 0]) for T, v in keep["picked"]["A"].items()}), r["nested"])["gain"]
    line(shifted < -500, f"broken copy: variant A with every water 1 A off changes both sets by {shifted:+d} (caught if far below zero)")
    print("ALL OK" if ok_all else "SOME CHECKS FAILED")
    sys.exit(0 if ok_all else 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["run", "check"])
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--ci-dir", default=os.environ.get("CI_DIR", "/home/user/wang-py/dowsernn/test_data"))
    ap.add_argument("--target", default="7R44")
    ap.add_argument("--ref-name", default="9SMI")
    ap.add_argument("--ref-dir", default="data/outside", help="folder that holds <ref-name>.pdb")
    ap.add_argument("--out", default="results_cionly/misses")
    a = ap.parse_args()
    {"run": cmd_run, "check": cmd_check}[a.cmd](a)


if __name__ == "__main__":
    main()
