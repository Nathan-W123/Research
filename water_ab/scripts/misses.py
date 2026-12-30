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
  check  the numbers again, the limits, counts redone without the search trees and from the structure file's text,
         broken copies that must be caught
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
def place_centred(d, R, r, open_only, on=True):
    """variant A for one structure: positions (three decimals, best first) and the count of moves. R = 0: no move, the plain placement."""
    px, val, heavy, pt = d["px"], d["val"], d["heavy"], d["pt"]
    alive, n, P = np.ones(len(px), bool), 0, np.zeros((1024, 3))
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
        alive[pt.query_ball_point(P[n], r)] = False
        alive[i] = False
        n += 1
    return P[:n].copy(), st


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
    """the model's atoms without its waters: all of them, and the N and O atoms"""
    s = C.read_structure(os.path.join(a.ci_dir, f"{T}.pdb"))
    env = ~s["is_water"]
    return s["xyz"][env], s["xyz"][env & np.isin(s["el"], ["N", "O"])]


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


def stands(E, D, pos_by, match=MATCH_R):
    """the deposited internal waters with no placed water within 1 A, by the placed waters around the site; for the first class, the midpoint and the region"""
    n, mid, reg, per_placed = dict.fromkeys(STANDS, 0), 0, {}, {}
    for T in CI_IDS:
        x, pos = pos_by[T][:N_REF[T]], E.cand[T]["pos"].astype(np.float64)
        dpl, ipl = cKDTree(x).query(pos, k=2)
        on = cKDTree(E.cand[T]["water"]).query(x)[0] <= match
        comp, _, per = regions(D[T], N_REF[T])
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


def partner_class(w, heavy, polar, partner_r=PARTNER_R):
    """0, 1, 2 = PARTNERS. Internal deposited waters are never in the last class: a candidate point is at least 2.4 A from every heavy atom."""
    k = np.where(polar.query(w)[0] <= partner_r, 0, 1)
    k[heavy.query(w)[0] < MIN_SEP] = 2
    return k


def partners(a, E, D, before, after, with_waters=False):
    """deposited internal and map waters by PARTNERS: how many, found before and after the step, with a p >= 0.5 point within 1 A; and the waters around the second class"""
    out = {s: {c: [0, 0, 0, 0] for c in PARTNERS} for s in ("deposited", "map")}
    shell = {s: {"all": 0, "a deposited water within 3.5 Å": 0, "a deposited or map water within 3.5 Å": 0} for s in ("deposited", "map")}
    for T in CI_IDS:
        allx, polx = atoms(a, T)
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
            m = k == 1
            dwat = tw.query(w, k=2)[0][:, 1] if s == "deposited" else tw.query(w)[0]  # the nearest other deposited water
            dmap = tm.query(w, k=2)[0][:, 1] if s == "map" else tm.query(w)[0]
            shell[s]["all"] += int(m.sum())
            shell[s]["a deposited water within 3.5 Å"] += int((m & (dwat <= PARTNER_R)).sum())
            shell[s]["a deposited or map water within 3.5 Å"] += int((m & ((dwat <= PARTNER_R) | (dmap <= PARTNER_R))).sum())
    return out, shell


def direction(a, E, D, pos_by):
    """is the placed water off in a direction the atoms or the Dowser energy could name? Each deposited internal water against the placed water nearest it."""
    assert PHYS_NAMES[0] == "dowser_E"
    rows = {"found (within 1 Å)": [], "missed, a placed water 1 to 2.4 Å away": []}
    for T in CI_IDS:
        cd = np.load(os.path.join(a.features, f"{T}_candidates.npz"))
        tc, en = cKDTree(cd["xyz"].astype(np.float64)), cd["phys"][:, 0].astype(np.float64)
        polar = cKDTree(atoms(a, T)[1])
        x, pos = pos_by[T][:N_REF[T]], E.cand[T]["pos"].astype(np.float64)
        dn, i = cKDTree(x).query(pos)
        for key, m in zip(rows, (dn <= MATCH_R, (dn > MATCH_R) & (dn <= MIN_SEP))):
            rows[key].append(np.column_stack([polar.query(pos[m])[0], polar.query(x[i[m]])[0], en[tc.query(pos[m])[1]], en[tc.query(x[i[m]])[1]]]))
    out = {}
    for key, v in rows.items():
        b = np.vstack(v)
        out[key] = {"n": int(len(b)), "nearest N or O, water": float(np.median(b[:, 0])), "nearest N or O, placed": float(np.median(b[:, 1])),
                    "placed farther from N or O by over 0.3 A": int((b[:, 1] - b[:, 0] > 0.3).sum()), "placed nearer by over 0.3 A": int((b[:, 0] - b[:, 1] > 0.3).sum()),
                    "energy lower at the water by over 2": int((b[:, 3] - b[:, 2] > 2).sum()), "energy lower at the placed water by over 2": int((b[:, 2] - b[:, 3] > 2).sum())}
    return out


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
    first = name_a(SETTINGS_A[0])  # the one setting that gains in every run; its R is 1.0 A, the baseline's 1.5 A, so the step at R 1.0 A is counted beside it
    J["radii"] = {"after the step": radii(E, r["pos"]), first: radii(E, keep["pos"][first]),
                  f"the step at R {SETTINGS_A[0][0]} Å": radii(E, {T: RC.step(D[T], SETTINGS_A[0][0], RC.NEW[1])[0] for T in CI_IDS})}
    J["moves, A"] = {k: {s: sum(place_centred(D[T], *st)[1][s] for T in CI_IDS) for s in ("full", "shortened", "stays", "none")}
                     for k, st in ((name_a(s), s) for s in SETTINGS_A[:1])}
    return J, keep, E


def pct(x, n):
    return f"{100 * x / n:.1f}%"


def render(J):
    runs = J["runs"]
    r0 = runs[RC.RUNS[0][0]]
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
    two = reg.get("2", 0)
    P, sh = r0["partners"], r0["second shell"]
    share = lambda s, c, j: [100 * v["partners"][s][c][j] / v["partners"][s][c][0] for v in runs.values()]  # noqa: E731
    rng = lambda x: f"{min(x):.1f}% to {max(x):.1f}%" if round(min(x), 1) != round(max(x), 1) else f"{x[0]:.1f}%"  # noqa: E731
    with_, without = PARTNERS[0], PARTNERS[1]
    assert max(share("deposited", without, 2)) < min(share("deposited", with_, 2)) / 2 and max(share("map", without, 2)) < min(share("map", with_, 2)) / 2
    d = J["direction"]["missed, a placed water 1 to 2.4 Å away"]
    L = ["# What the list still misses after the position step", "",
         f"**Result.** A placement that centres each water while it places is not kept. Chosen per structure on the other four, it changes deposited plus map waters found by "
         f"{', '.join(f'{g:+d}' for g in gains['A'])} in the three runs against the list after the position step; the rule asks for {need}. "
         f"No single setting passes the rule in any run (best: {', '.join(f'{g:+d}' for g in best)}). A wider spacing loses waters ({', '.join(f'{g:+d}' for g in gains['C'])}). "
         "The final list and the position step stay as they are.", "",
         f"**What the misses show.** Of the {missed:,} deposited internal waters still missed, {crowded} have two placed waters within 2.4 Å of the site. "
         f"These are not pairs that a rule could join: {big} of the {first} with neither placed water on a deposited water lie in scored regions that hold six or more placed waters, {two} in regions that hold two. "
         f"The largest gap is elsewhere. Waters with no N or O atom of the model within {PARTNER_R} Å are found {rng(share('deposited', without, 2))} of the time (deposited) and "
         f"{rng(share('map', without, 2))} (map waters), against {rng(share('deposited', with_, 2))} and {rng(share('map', with_, 2))} for waters with one. "
         f"{sh['deposited']['a deposited water within 3.5 Å']} of those {sh['deposited']['all']} deposited waters have another deposited water within {PARTNER_R} Å: they bond to water, "
         "and each point is scored against the model's atoms alone.", "",
         "Everything here is from stored arrays and the structure files. Sorting the misses reads the deposited and map waters; nothing is fitted to them. "
         f"Counts are at the reference number of placed waters ({' / '.join(f'{N_REF[T]:,}' for T in CI_IDS)}), a match is a placed water within {MATCH_R:g} Å, and where no run is named it is the reported run.", "",
         "## A placement that centres while it places", "",
         "The pipeline takes the best point of a scored region, closes the points within 2.4 Å of it and places the next water on what is left. A water placed at the edge of a region leaves the far edge open, "
         "and a second water goes there. Variant A moves each new water to the centre of the p ≥ 0.5 points around it before it closes the points around the water, so the region is closed from its middle. "
         "Variant C keeps the placement and widens the spacing. The variants and the rule were written down (loop records, commit 168caa2) before any of them was counted.", "",
         "| setting (the same on all five structures) | deposited found | map waters found | new waters on a density peak | change in both sets: reported, second, third run | kept |", "|---|---|---|---|---|---|",
         f"| the final list | {r0['final list']['found']:,} | {r0['final list']['map_found']:,} | {pct(r0['final list']['new_density'], r0['final list']['new'])} | | |",
         f"| after the position step (baseline) | {r0['after the step']['found']:,} | {r0['after the step']['map_found']:,} | {pct(r0['after the step']['new_density'], r0['after the step']['new'])} | 0, 0, 0 | |"]
    for k, s in r0["settings"].items():
        t = s["total"]
        L += [f"| {k} | {t['found']:,} | {t['map_found']:,} | {pct(t['new_density'], t['new'])} | {', '.join(f'{v['settings'][k]['gain']:+d}' for v in runs.values())} | no |"]
    for f, lab in (("A", "A, the setting of each structure chosen on the other four"), ("C", "C, chosen on the other four")):
        t = r0["nested"][f]["total"]
        L += [f"| **{lab}** | {t['found']:,} | {t['map_found']:,} | {pct(t['new_density'], t['new'])} | {', '.join(f'{g:+d}' for g in gains[f])} | **no** |"]
    first_a = name_a(SETTINGS_A[0])
    ra, rb, rs, mv = J["radii"][first_a], J["radii"]["after the step"], J["radii"][f"the step at R {SETTINGS_A[0][0]} Å"], J["moves, A"][first_a]
    fa = [v["settings"][first_a]["gain"] for v in runs.values()]
    at = lambda x, r: x["found"][str(r)][0]  # noqa: E731
    # the sentences below: this setting is the only one that gains in every run; it is closer than the baseline at 0.5 A, and most of that is the radius
    assert min(fa) > 0 and all(min(v["settings"][k]["gain"] for v in runs.values()) < 0 for k in r0["settings"] if k != first_a)
    assert at(ra, 0.5) > at(rs, 0.5) > at(rb, 0.5) and at(ra, 0.5) - at(rs, 0.5) < at(rs, 0.5) - at(rb, 0.5) and at(ra, 1.5) < at(rb, 1.5)
    lose28 = [s["gain"] for v in runs.values() for k, s in v["settings"].items() if "closes 2.8" in k]
    L += ["", f"Baseline of the other runs: {', '.join(f'{v['after the step']['found']:,} and {v['after the step']['map_found']:,}' for v in list(runs.values())[1:])}. "
          f"The rule needs +{need} and four of five structures up; variant A has {', '.join(str(v['nested']['A']['structures up']) for v in runs.values())} structures up.",
          "", f"- **One setting gains in every run** (R 1.0 Å, closing at 2.4 Å, the centre over all points): {', '.join(f'{g:+d}' for g in fa)} waters, where the rule asks for {need}. "
          f"Closing at 2.8 Å loses {-max(lose28)} to {-min(lose28)} waters in every run: true waters do sit closer than 2.8 Å to each other, as the earlier spacing work found.",
          f"- **It puts waters closer, but mostly as the step at its radius does.** At a match radius of 0.5 Å that setting finds {at(ra, 0.5):,} deposited waters, the position step at R 1.0 Å {at(rs, 0.5):,} "
          f"and the baseline (R 1.5 Å) {at(rb, 0.5):,}; at 1.5 Å {at(ra, 1.5):,}, {at(rs, 1.5):,} and {at(rb, 1.5):,}. "
          f"The median distance from a deposited water to its placed water is {ra['median distance']:.3f}, {rs['median distance']:.3f} and {rb['median distance']:.3f} Å. "
          f"A smaller radius trades waters 1 to 1.5 Å away for waters within 0.5 Å; centring while placing adds {at(ra, 0.5) - at(rs, 0.5)} waters at 0.5 Å to that. "
          "The rule counts at 1 Å, where the three differ by "
          f"{max(at(x, 1.0) for x in (ra, rs, rb)) - min(at(x, 1.0) for x in (ra, rs, rb))} waters.",
          f"- **The code is the pipeline's when the move is switched off.** With no move and closing at 2.4 Å it gives the stored list back, water for water, in all three runs. "
          f"In the first setting {mv['full']:,} waters move in full, {mv['shortened']:,} part of the way, {mv['stays']:,} are held by the limits and {mv['none']:,} have no move to make (whole lists).",
          "- **Not run.** Joining pairs after placement by a rule on the region's shape (variant B of the brief) was to be tried only if the misses pointed to such a rule; they do not (next section). "
          "The random-join control and the counts on 9SMI and the two outside structures were for a kept variant, and there is none.", "",
          "## The misses by the placed waters around the site", "",
          f"The {missed:,} deposited internal waters with no placed water within 1 Å after the step:", "", "| | waters |", "|---|---|"]
    L += [f"| {k} | {v:,} |" for k, v in cl.items()]
    L += ["", f"In {st['midpoint within 1 A']} of the {first} of the first row the midpoint of the two placed waters is within 1 Å of the site: one water where two were placed would find it. "
          "But the scored regions are not water-sized. The p ≥ 0.5 points form connected regions of the grid, and the first row's waters sort by the number of placed waters in their region like this:", "",
          "| placed waters in the region | missed waters of the first row | all placed waters |", "|---|---|---|"]
    order = [bin_of(lo) for lo, _ in REGION_BINS]
    L += [f"| {b} | {reg.get(b, 0)} | {st['placed waters by region'].get(b, 0):,} |" for b in order]
    other = sum(v for k, v in reg.items() if k not in order)
    L += [f"| none, or no p ≥ 0.5 point within 1 Å | {other} | |", "",
          "Most of these waters are in regions packed with many waters, where the placed waters and the true waters are two different packings of one volume. No shape tells which two placed waters stand for one true water.", "",
          "## The misses by cause, deposited and map waters", "", "| | deposited internal | map waters |", "|---|---|---|"]
    L += [f"| {c} | {J['causes']['deposited'][k]:,} | {J['causes']['map'][k]:,} |" for k, c in enumerate(CAUSES)]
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
    L += ["", f"Over the three runs, after the step: deposited {rng(share('deposited', with_, 2))} with an N or O atom near and {rng(share('deposited', without, 2))} without; "
          f"map waters {rng(share('map', with_, 2))} and {rng(share('map', without, 2))}.", "",
          f"- **The waters without an N or O atom near are waters bonded to water.** {sh['deposited']['a deposited water within 3.5 Å']} of the {sh['deposited']['all']} deposited ones have another deposited water within {PARTNER_R} Å, "
          f"and {sh['map']['a deposited or map water within 3.5 Å']} of the {sh['map']['all']} map waters have a deposited or map water within {PARTNER_R} Å.",
          f"- **They are a small part of the deposited waters and a fifth of the map waters**: {pct(sh['deposited']['all'], sum(J['causes']['deposited']))} and {pct(sh['map']['all'], sum(J['causes']['map']))}.",
          "- **Both stages lose them.** The first stage marks fewer of their sites (last column), and of the marked ones fewer are found.",
          f"- **The map waters with an atom within 2.4 Å** ({P['map'][PARTNERS[2]][0]:,}) are found only when a candidate point happens to lie within 1 Å; the step cannot move a water there.",
          "- **An earlier test gave the network its neighbouring waters as inputs** and gained nothing on Complex I (README, earlier work; commit eb70401). It was counted on all waters, not on this class.", "",
          "## Is the placed water off in a direction that could be named?", "",
          f"No. For the {d['n']} missed deposited waters with a placed water 1 to 2.4 Å away, the nearest N or O atom is {d['nearest N or O, water']:.2f} Å from the water and {d['nearest N or O, placed']:.2f} Å from the placed water (medians); "
          f"the placed water is farther by over 0.3 Å for {d['placed farther from N or O by over 0.3 A']} and nearer for {d['placed nearer by over 0.3 A']}. "
          f"The Dowser energy of the nearest candidate point is lower at the placed water by over 2 for {d['energy lower at the placed water by over 2']} and lower at the true water for {d['energy lower at the water by over 2']}: "
          "moving a placed water towards lower energy would move it away from the water more often than towards it.", "",
          "## Limits", "",
          "- The split of the misses was counted before the rule was written (it is why the variants were tried); the variants' counts came after.",
          "- The sorting of the misses reads the waters of the tested structures. It says where the list fails, not how to fix it.",
          "- Regions are grid-connected p ≥ 0.5 points; the number of placed waters in a region counts the list's own grid points, before the step.",
          f"- The N or O atoms are those of the deposited models, lipids and cofactors included; {PARTNER_R} Å is a common limit for a hydrogen bond, not fitted.",
          "- The partner classes of runs two and three use those runs' lists; the tables are the reported run.",
          "- Not reviewed independently yet.", "",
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
    for i in range(0, len(x), 256):
        d = np.sqrt(((x[i:i + 256, None, :] - y[None, :, :]) ** 2).sum(2))
        out[i:i + 256] = np.sort(d, axis=1)[:, :k]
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
    line(same, "every number of misses.json again from the stored arrays and the structure files")
    line(open(os.path.join(a.out, "misses.md")).read() == render(stored), "the page is the one the stored numbers give")
    line(all(v["no move gives the stored list"] for v in J["runs"].values()), "variant A with no move, and the plain placement at 2.4 A, give the stored list back in all three runs")
    D, r = keep["D"], keep["r"]
    hold = all(RC.limits_hold(place_centred(D[T], *s)[0], D[T]["heavy"]) for s in SETTINGS_A for T in CI_IDS)
    loose = all(RC.limits_hold(place_centred(D[T], *SETTINGS_A[0], on=False)[0], D[T]["heavy"]) for T in CI_IDS)
    line(hold and not loose, f"variant A keeps every water 2.4 A from every atom and every other water in all eight settings; a copy with the limits off does not ({'caught' if not loose else 'NOT caught'})")
    # the split of the misses again, with no search tree, for every structure
    n = dict.fromkeys(("missed", "two", "one", "none"), 0)
    for T in CI_IDS:
        d2 = brute_min(E.cand[T]["pos"].astype(np.float64), r["pos"][T][:N_REF[T]], 2)
        miss = d2[:, 0] > MATCH_R
        n["missed"] += int(miss.sum())
        n["two"] += int((miss & (d2[:, 1] <= MIN_SEP)).sum())
        n["one"] += int((miss & (d2[:, 0] <= MIN_SEP) & (d2[:, 1] > MIN_SEP)).sum())
        n["none"] += int((miss & (d2[:, 0] > MIN_SEP)).sum())
    cl = stored["stands"]["classes"]
    line([n["two"], n["one"], n["none"]] == [sum(cl[k] for k in STANDS[:3]), sum(cl[k] for k in STANDS[3:6]), cl[STANDS[6]]] and n["missed"] == sum(cl.values()),
         f"the misses by the number of placed waters within 2.4 A, counted with no search tree: {n['two']} / {n['one']} / {n['none']} of {n['missed']}")
    # the partner classes again from the structure files' text, with no search tree, deposited internal waters
    cnt, found = [0, 0, 0], [0, 0, 0]
    for T in CI_IDS:
        xyz, pol = text_atoms(os.path.join(a.ci_dir, f"{T}.pdb"))
        w = E.cand[T]["pos"].astype(np.float64)
        dp, dh, dn = brute_min(w, xyz[pol])[:, 0], brute_min(w, xyz)[:, 0], brute_min(w, r["pos"][T][:N_REF[T]])[:, 0]
        k = np.where(dh < MIN_SEP, 2, np.where(dp <= PARTNER_R, 0, 1))
        for c in range(3):
            cnt[c] += int((k == c).sum())
            found[c] += int(((k == c) & (dn <= MATCH_R)).sum())
    Pd = stored["runs"][RC.RUNS[0][0]]["partners"]["deposited"]
    line(cnt == [Pd[c][0] for c in PARTNERS] and found == [Pd[c][2] for c in PARTNERS],
         f"deposited waters by partner, read from the files' text with no search tree: {cnt[0]} / {cnt[1]} / {cnt[2]}, found after the step {found[0]} / {found[1]}")
    # broken copies
    unmoved = {T: D[T]["orig"] for T in CI_IDS}
    wrong = partners(a, E, D, unmoved, r["pos"], with_waters=True)[0]["deposited"][PARTNERS[1]][0]
    line(wrong != Pd[PARTNERS[1]][0], f"broken copy: waters counted among the partner atoms leave {wrong} deposited waters without a partner, not {Pd[PARTNERS[1]][0]} ({'caught' if wrong != Pd[PARTNERS[1]][0] else 'NOT caught'})")
    loose = sum(stands(E, D, r["pos"], match=1.2)["classes"].values())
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
    ap.add_argument("--out", default="results_cionly/misses")
    a = ap.parse_args()
    {"run": cmd_run, "check": cmd_check}[a.cmd](a)


if __name__ == "__main__":
    main()
