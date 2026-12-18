#!/usr/bin/env python3
"""Are the new waters real?  The waters placed in one Complex I structure, tested against a better-resolved
structure of the same enzyme that no training, label or evidence step has read.

  7R44  bovine, 2.40 A, 905 deposited waters. Its list was placed by networks that never saw it.
  9SMI  bovine, 2.01 A, 3,797 deposited waters. No training, label or evidence step has read it. (The stored model
        of model/ was run on it before, results_cionly/model5/outside.md; the list tested here is not that one.)

Each point of 7R44 is carried into 9SMI by fitting its surroundings (xstruct.py, settings unchanged: matched
chains, C-alpha atoms within 12 A, fit rmsd <= 1.5 A). A point is comparable when the fit holds and the place has
room for a water in 9SMI (no other atom within 2.0 A). A comparable point is on a 9SMI water (<= 1 A), beside one
(1 - 2.4 A) or has none. Only a placed water more than 2.4 A from every water of 7R44's own model ("new") can
show a water that model lacks.

  ceiling   7R44's deposited internal waters, carried the same way: what a known, ordered water scores
  floors    random cavity points, and the same p >= 0.5 points walked in a random order; of each only the
            points that are new as well (more than 2.4 A from every 7R44 water), three draws. Added after an
            independent review: the floors' points split by the evidence they have, and random new cavity points
            drawn as far from the cavity wall as the list's new waters

The other way round, 9SMI's waters are carried into 7R44: those in a cavity of 7R44 with no 7R44 water within
2.4 A are waters the 2.4 A model lacks, and each list is asked how many of them it has a water on.

  python scripts/missed.py run              # -> results_cionly/missed/missed.json, missed.md
  python scripts/missed.py check            # every count made again from the inputs; made-up cases
  python scripts/missed.py check --tamper   # ... and the broken copies, each of which has to fail
"""
import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import sys
import tempfile
import zlib

import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ci_only as CO  # noqa: E402
import model5 as M5  # noqa: E402
import predict as PR  # noqa: E402
import xstruct as X  # noqa: E402
from evaluate import MATCH_R  # noqa: E402
from followup import MIN_SEP, ens_p, greedy  # noqa: E402

N_DRAWS = M5.N_DRAWS
OWN = ("on a deposited water", "beside a deposited water", "new")  # a point of 7R44 by its distance to 7R44's own waters
EVID = ("new: other structure", "new: density peak", "new: no evidence")  # the published list's classes of a new water
EV4 = ("a peak in the own map and a water in another structure", "a peak in the own map only", "a water in another structure only", "neither")  # the two kinds of evidence taken apart
EV4_OF = {EVID[1]: (0, 1), EVID[0]: (2,), EVID[2]: (3,)}  # the published list names the peak first: its class "density peak" holds the waters with both
ROOM_BIN = 0.1  # A: bins of the distance to the nearest atom, for the floor matched on room
NEAR_WALL = 2.6  # A: a point less than this from the nearest atom is called near the cavity wall (the grid starts at 2.4 A)
CSV_OWN = {"deposited": 0, "beside a deposited water": 1, **{e: 2 for e in EVID}}
FLOORS = ("random points", "random order")
PUBLISHED = M5.PUBLISHED


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# ----------------------------------------------------------------------------- counting
def own_class(dw):
    """0 on a water of the own model, 1 beside one, 2 new"""
    return np.where(dw <= MATCH_R, 0, np.where(dw <= MIN_SEP, 1, 2))


def tally(c, sel=None):
    """c: the carried points (fitted, ok, d). n points; fitted = surroundings fit; comparable = fitted and room for a water;
    of the comparable ones: on a water of the other structure, beside one, none"""
    s = np.ones(len(c["ok"]), bool) if sel is None else sel
    ok, d = c["ok"][s], c["d"][s]
    return {"n": int(s.sum()), "fitted": int(c["fitted"][s].sum()), "comparable": int(ok.sum()), "on": int((ok & (d <= MATCH_R)).sum()),
            "beside": int((ok & (d > MATCH_R) & (d <= MIN_SEP)).sum()), "none": int((ok & (d > MIN_SEP)).sum())}


def share(t, key="on"):
    """per cent of the comparable points"""
    return 100.0 * t[key] / t["comparable"] if t["comparable"] else float("nan")


def falls(vals):
    """the word for `each value above the next`"""
    return "holds" if all(a > b for a, b in zip(vals, vals[1:])) else "does not hold"


# ----------------------------------------------------------------------------- inputs
def load(a):
    T = a.target
    A = X.load_structure(T, a.ci_dir)
    B = X.load_structure(a.ref_name, a.ref_dir)
    d = np.load(os.path.join(a.features, f"{T}_candidates.npz"))
    S = np.load(os.path.join(a.work, "scores", f"{a.labels}_{M5.WHICH}_{M5.ARCH}.npz"))
    Z = np.load(os.path.join(a.work, CO.stage2_file(a.labels, M5.TARGET)))
    rows = [r for r in csv.DictReader(open(a.published)) if r["structure"] == T]
    cut = json.load(open(os.path.join(a.model, "model.json")))["tier_cutoffs"]
    L = {"xyz": d["xyz"].astype(np.float64), "pool": Z[f"{T}|pool"], "idx": Z[f"{T}|i"], "score": Z[f"{T}|s"], "p_all": ens_p(S[T])}
    heads = {p: header(os.path.join(a.ref_dir if p == a.ref_name else a.ci_dir, f"{p}.pdb")) for p in [a.ref_name] + list(CO.CI_IDS)}
    return {"T": T, "A": A, "B": B, "L": L, "rows": rows, "cut": cut, "water": d["water_xyz"].astype(np.float64), "internal": d["pos_xyz"].astype(np.float64),
            "E": CO.Evidence(a.work, a.features), "heads": heads}


def header(path):
    """the authors and the starting model named in a PDB file's header"""
    au, start = [], None
    for ln in open(path, errors="replace"):
        if ln.startswith("AUTHOR"):
            au += [x.strip() for x in ln[10:80].split(",") if x.strip()]
        m = re.match(r"REMARK   3\s+PDB ENTRY\s*:\s*(\w{4})\b", ln)
        start = m.group(1) if m and start is None else start
        if ln.startswith(("ATOM", "HETATM")):
            break
    return {"authors": au, "start_model": start}


def evid_of(E, T, pts, peak_shift=None):
    """the two kinds of evidence the published list reads, for any points of the target: a free peak of its own map within 1 A,
    a water of another of the five structures within 1 A. peak_shift: the peaks moved by this vector (a broken copy)"""
    q = pts if peak_shift is None else pts - np.asarray(peak_shift, float)
    return E.peak(T, q) >= E.h_min, E.other(T, pts)


def ev4_of(pk, ot):
    """index into EV4"""
    return np.where(pk & ot, 0, np.where(pk, 1, np.where(ot, 2, 3)))


def evidence_differs(D, peak_shift=None):
    """what differs between the evidence taken again for the list's waters and the published columns ([] = nothing)"""
    L, rows, bad = D["L"], D["rows"], []
    pk, ot = evid_of(D["E"], D["T"], L["xyz"][L["idx"]], peak_shift)
    n = sum(int(r["density_peak"]) != int(p) for r, p in zip(rows, pk))
    bad += [f"{n:,} waters: a peak or not"] if n else []
    n = sum(bool(r["other_structures"].strip()) != bool(o) for r, o in zip(rows, ot))
    bad += [f"{n:,} waters: a water in another structure or not"] if n else []
    ev = ev4_of(pk, ot)
    n = sum(r["class"] in EV4_OF and int(e) not in EV4_OF[r["class"]] for r, e in zip(rows, ev))
    bad += [f"{n:,} classes of new waters"] if n else []
    return bad


def matched_points(xyz, pop, d_atom, target_d, rng):
    """points of `pop`, 2.4 A apart, drawn in a random order so that every bin (ROOM_BIN) of the distance to the nearest atom holds
    as many of them as it holds of `target_d`: random points that sit as far from the cavity wall as the tested ones.
    A bin that cannot be filled 2.4 A apart is left short"""
    lo = min(float(d_atom[pop].min()), float(target_d.min()))
    b_pop, b_t = ((d_atom[pop] - lo) / ROOM_BIN).astype(int), ((target_d - lo) / ROOM_BIN).astype(int)
    quota = np.bincount(b_t, minlength=int(max(b_pop.max(), b_t.max())) + 1)
    cells, out, left = {}, [], int(len(target_d))
    for k in rng.permutation(len(pop)):
        if not quota[b_pop[k]]:
            continue
        p = xyz[pop[k]]
        cx, cy, cz = (int(v) for v in np.floor(p / MIN_SEP))
        if any(np.linalg.norm(q - p) < MIN_SEP for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1) for q in cells.get((cx + dx, cy + dy, cz + dz), ())):
            continue
        cells.setdefault((cx, cy, cz), []).append(p)
        out.append(pop[k])
        quota[b_pop[k]] -= 1
        left -= 1
        if not left:
            break
    return np.array(out, int)


def floors_differ(lists, L):
    """what is wrong with the floors ([] = nothing). Random points have to come from the whole cavity grid, random orders from the
    p >= 0.5 points in an order of their own"""
    xyz, pool, bad = L["xyz"], L["pool"], []
    grid_share = len(pool) / len(xyz)
    for j in range(N_DRAWS):
        rp, ro = lists[f"random points {j + 1}"], lists[f"random order {j + 1}"]
        s = float(np.isin(rp, pool).mean())
        if abs(s - grid_share) > 0.10:
            bad.append(f"{100 * s:.0f}% of the random points of draw {j + 1} have p >= 0.5 ({100 * grid_share:.0f}% of the cavity grid has)")
        if len(rp) != len(lists["model"]):
            bad.append(f"draw {j + 1}: {len(rp):,} random points, {len(lists['model']):,} placed waters")
        if not np.isin(ro, pool).all():
            bad.append(f"random order {j + 1} holds points with p < 0.5")
        if any(len(ro) == len(lists[k]) and np.array_equal(ro, lists[k]) for k in ("model", "first stage")):
            bad.append(f"random order {j + 1} is the list itself")
        if any(np.array_equal(ro, lists[f"random order {i + 1}"]) or np.array_equal(rp, lists[f"random points {i + 1}"]) for i in range(j)):
            bad.append(f"draw {j + 1} repeats an earlier draw")
    return bad


def rows_differ(D):
    """what differs between the stored list and the published rows of the structure ([] = the same list, row for row)"""
    L, rows, bad = D["L"], D["rows"], []
    xa = L["xyz"][L["idx"]]
    if len(rows) != len(xa):
        return [f"{len(xa):,} stored waters, {len(rows):,} published rows"]
    n = sum(any(abs(float(r[c]) - xa[i, k]) > 6e-4 for k, c in enumerate("xyz")) for i, r in enumerate(rows))
    bad += [f"{n:,} positions"] if n else []
    n = sum(int(r["rank"]) != i + 1 or r["order_score"] != f"{L['score'][i]:.4f}" for i, r in enumerate(rows))
    bad += [f"{n:,} ranks or scores"] if n else []
    own = own_class(cKDTree(D["water"]).query(xa)[0])
    n = sum(CSV_OWN[r["class"]] != own[i] for i, r in enumerate(rows))
    bad += [f"{n:,} classes (deposited / beside / new) against the distances to the waters of the model"] if n else []
    if not np.array_equal(np.flatnonzero(L["p_all"] >= 0.5), L["pool"]):
        bad.append("the points with p >= 0.5 of the stored scores are not the second stage's points")
    wa = D["A"]["water"]
    if len(wa) != len(D["water"]) or float(cKDTree(wa).query(D["water"])[0].max()) > 1e-3:
        bad.append("the waters of the structure file are not the waters stored with the cavity grid")
    return bad


# ----------------------------------------------------------------------------- the comparison
def compute(a, D=None, ref_shift=None, swap=False):
    """every count of the page. ref_shift: the reference's waters moved by this vector (a broken copy); swap: the atom pairing of the
    other direction used for the carry (a broken copy)"""
    D = D or load(a)
    bad = rows_differ(D) + evidence_differs(D)
    if bad:
        raise ValueError("the list is not the published list: " + "; ".join(bad))
    A, B, L, E, T = D["A"], dict(D["B"]), D["L"], D["E"], D["T"]
    if ref_shift is not None:
        B["water"] = B["water"] + np.asarray(ref_shift, float)
    m_ab, ch_ab = X.match_chains(A, B)
    m_ba, ch_ba = X.match_chains(B, A)
    if swap:  # a pairing that belongs to the other direction: each atom of the target gets the partner listed for the reference's atom of the same number
        m_ab = np.where(np.resize(m_ba, len(A["ca"])) < len(B["ca"]), np.resize(m_ba, len(A["ca"])), -1)
    xyz, wat = L["xyz"], D["water"]
    seed = zlib.crc32(f"{a.target}|{a.ref_name}".encode())
    lists = M5.outside_lists(L, seed)
    tree_a, wt, grid = cKDTree(A["ca"]), cKDTree(wat), cKDTree(xyz)
    dw_grid = wt.query(xyz)[0]
    d_atom = cKDTree(A["heavy"]).query(xyz)[0]
    new_of = lambda i: i[dw_grid[i] > MIN_SEP]  # noqa: E731
    # a third floor: random new cavity points that sit as far from the cavity wall as the list's new waters
    extra = {f"matched points {j + 1}": matched_points(xyz, np.flatnonzero(dw_grid > MIN_SEP), d_atom, d_atom[new_of(lists["model"])], np.random.default_rng([seed, j, 7])) for j in range(N_DRAWS)}
    every = {**lists, **extra}

    def carried(pts):
        ok, d, rmsd, out, fitted = X.carry(A, B, m_ab, pts, tree_a)
        return {"ok": ok, "d": d, "fitted": fitted, "rmsd": rmsd, "out": out}

    # every list point once
    u = np.unique(np.concatenate(list(every.values())))
    cu = carried(xyz[u])
    pos = {int(i): k for k, i in enumerate(u)}
    own_u = own_class(dw_grid[u])
    ev_u = ev4_of(*evid_of(E, T, xyz[u]))

    def of(i):
        k = np.array([pos[int(j)] for j in i], int)
        return {key: v[k] for key, v in cu.items()}, own_u[k], ev_u[k]

    rows, by_ev = {}, {}
    for name, i in every.items():
        c, own, ev = of(i)
        for o, lab in enumerate(OWN):
            rows[f"{name}|{lab}"] = tally(c, own == o)
        by_ev[name] = {e: tally(c, (own == 2) & (ev == k)) for k, e in enumerate(EV4)}
    for lab, pts in (("deposited internal waters", D["internal"]), ("deposited waters", A["water"])):
        rows[lab] = tally(carried(pts))

    c, own, _ = of(lists["model"])
    tier = np.array([PR.tier_of(s, D["cut"]) for s in L["score"]])
    ev = np.array([r["class"] for r in D["rows"]])
    tiers = {t: tally(c, (own == 2) & (tier == t)) for t in PR.TIERS}
    evid = {e: tally(c, ev == e) for e in EVID}
    cross = {t: {e: tally(c, (tier == t) & (ev == e)) for e in EVID} for t in PR.TIERS}
    rm = c["rmsd"][c["ok"] & (own == 2)]

    # the first k comparable new waters of an ordered list, k = the tiers' counts added up: the first stage's order at equal rank
    ks = np.cumsum([tiers[t]["comparable"] for t in PR.TIERS])

    def first_k(name):
        cc, oo, _ = of(lists[name])
        on = cc["d"][(oo == 2) & cc["ok"]] <= MATCH_R
        return [{"k": int(min(k, len(on))), "on": int(on[:k].sum())} for k in ks]

    # the evidence itself, counted the same way: new points in a cavity of the target
    inside = lambda p: p[(wt.query(p)[0] > MIN_SEP) & (grid.query(p)[0] <= X.G_INT)] if len(p) else p  # noqa: E731
    base = {"free peaks of the own map": tally(carried(inside(E.S[T]["map_waters"])))}
    base.update({f"waters of {b}": tally(carried(inside(p))) for b, p in E.S[T]["carried"].items()})

    # the other way round: the reference's waters in the target
    ok, d_own, _, out, fitted = X.carry(B, A, m_ba, B["water"])
    internal = np.zeros(len(out), bool)
    internal[fitted] = grid.query(out[fitted])[0] <= X.G_INT
    missed = ok & (d_own > MIN_SEP)
    target_w = out[missed & internal]
    n_eq = min(len(i) for i in lists.values())
    pool_d = cKDTree(xyz[L["pool"]]).query(target_w)[0] if len(target_w) else np.zeros(0)
    rev = {"waters": int(len(out)), "fitted": int(fitted.sum()), "comparable": int(ok.sum()),
           "on": int((ok & (d_own <= MATCH_R)).sum()), "beside": int((ok & (d_own > MATCH_R) & (d_own <= MIN_SEP)).sum()), "missed": int(missed.sum()),
           "missed_in_a_cavity": int(len(target_w)), "missed_outside_the_cavity_grid": int((missed & ~internal).sum()),
           "with_a_p05_point_within_1A": int((pool_d <= MATCH_R).sum()), "equal_number": int(n_eq),
           "lists": {k: {"placed": int(len(i)), "found": M5.found(target_w, xyz[i]), "found_at_equal_number": M5.found(target_w, xyz[i[:n_eq]]),
                         "with_a_placed_water_within_2.4A": M5.found(target_w, xyz[i], MIN_SEP), "found_of_all_missed": M5.found(out[missed], xyz[i])} for k, i in lists.items()}}

    # there and back: a deposited water of the target carried to the reference and back again
    cw = carried(A["water"])
    back = X.carry(B, A, m_ba, cw["out"][cw["fitted"]])
    trip = np.linalg.norm(back[3][back[4]] - A["water"][cw["fitted"]][back[4]], axis=1)
    r3 = lambda x: round(float(x), 3)  # noqa: E731
    wall = lambda i: round(100 * float((d_atom[new_of(i)] < NEAR_WALL).mean()), 1)  # noqa: E731
    packed = [k for k in lists if not k.startswith("random points")]
    hT, hR = D["heads"][a.target], D["heads"][a.ref_name]
    return {"target": a.target, "ref": a.ref_name, "seed": int(seed), "rows": rows, "tiers": tiers, "evidence": evid, "cross": cross, "by_evidence": by_ev,
            "first_k": {k: first_k(k) for k in ("model", "first stage")}, "evidence_itself": base, "reverse": rev,
            "near_wall_pct": {k: wall(i) for k, i in every.items()},
            "p05_points_within_2.4A_of_the_list_pct": {k: round(100 * float((cKDTree(xyz[lists[k]]).query(xyz[L["pool"]])[0] <= MIN_SEP + 1e-9).mean()), 2) for k in packed},
            "random_points_with_p05_pct": {"cavity grid": round(100 * len(L["pool"]) / len(xyz), 1),
                                           **{f"random points {j + 1}": round(100 * float(np.isin(lists[f"random points {j + 1}"], L["pool"]).mean()), 1) for j in range(N_DRAWS)}},
            "built_by": {"authors_in_common": len(set(hT["authors"]) & set(hR["authors"])), "authors_of_ref": len(hR["authors"]),
                         "training_structures_sharing_an_author": [p for p in CO.CI_IDS if p != a.target and set(D["heads"][p]["authors"]) & set(hR["authors"])],
                         "start_model_of_ref": hR["start_model"]},
            "structures": {a.target: {"waters": int(len(A["water"])), "internal_waters": int(len(D["internal"])), "c_alpha": int(len(A["ca"])), "chains": len(A["chains"])},
                           a.ref_name: {"waters": int(len(B["water"])), "c_alpha": int(len(B["ca"])), "chains": len(B["chains"])}},
            "chains": {"pairs_target_to_ref": len(ch_ab), "pairs_ref_to_target": len(ch_ba), "same_pairs_both_ways": bool({(x, y) for x, y in ch_ab.items()} == {(y, x) for x, y in ch_ba.items()}),
                       "c_alpha_paired": int((m_ab >= 0).sum()),
                       "identical_residues_pct": round(100 * float((A["ca_res"][m_ab >= 0] == B["ca_res"][np.minimum(m_ab[m_ab >= 0], len(B["ca_res"]) - 1)]).mean()), 2) if (m_ab >= 0).any() else None},
            "fit": {"rmsd_median_new_waters": round(float(np.median(rm)), 3) if len(rm) else None,
                    "there_and_back": {"n": int(len(trip)), "median": r3(np.median(trip)) if len(trip) else None, "p95": r3(np.percentile(trip, 95)) if len(trip) else None, "max": r3(trip.max()) if len(trip) else None}},
            "settings": {"R_ENV": X.R_ENV, "MAX_RMSD": X.MAX_RMSD, "CLASH": X.CLASH, "MIN_PAIRS": X.MIN_PAIRS, "MIN_COVER": X.MIN_COVER, "G_INT": X.G_INT, "on": MATCH_R, "beside": MIN_SEP, "draws": N_DRAWS,
                         "ROOM_BIN": ROOM_BIN, "NEAR_WALL": NEAR_WALL},
            "list_tiers": {t: int((tier == t).sum()) for t in PR.TIERS}}


# ----------------------------------------------------------------------------- the page
def draws(J, kind, lab="new"):
    return [J["rows"][f"{kind} {j + 1}|{lab}"] for j in range(N_DRAWS)]


def ev_draws(J, kind, e):
    return [J["by_evidence"][f"{kind} {j + 1}"][e] for j in range(N_DRAWS)]


def add(ts):
    """several point sets counted together"""
    return {k: sum(t[k] for t in ts) for k in ("n", "fitted", "comparable", "on", "beside", "none")}


def within(t):
    """per cent of the comparable points with a water of the other structure within 2.4 A (on it or beside it)"""
    return 100.0 * (t["on"] + t["beside"]) / t["comparable"] if t["comparable"] else float("nan")


def first_version_estimate(J):
    """the estimate the first version of the page printed and this one does not: where the new waters' rate lies between a floor (0)
    and the ceiling (100), lowest and highest over the draws"""
    s, c = share(J["rows"]["model|new"]), share(J["rows"]["deposited internal waters"])
    return {k: sorted(100 * (s - share(t)) / (c - share(t)) for t in draws(J, k)) for k in FLOORS}


def expectations(J):
    """the six expectations of the brief, each with the numbers it rests on, and the readings added later"""
    new = J["rows"]["model|new"]
    s = share(new)
    fl = {k: [share(t) for t in draws(J, k)] for k in FLOORS}
    ts = [share(J["tiers"][t]) for t in PR.TIERS]
    es = [share(J["evidence"][e]) for e in EVID]
    R = J["reverse"]["lists"]
    others = [R[f"{k} {j + 1}"]["found"] for k in FLOORS for j in range(N_DRAWS)]
    others_eq = [R[f"{k} {j + 1}"]["found_at_equal_number"] for k in FLOORS for j in range(N_DRAWS)]
    none = {k: [share(t) for t in ev_draws(J, k, EV4[3])] for k in FLOORS}
    return {"P1": {"word": M5.verdict(s, fl["random points"]), "x": s, "others": fl["random points"]},
            "P2": {"word": M5.verdict(s, fl["random order"]), "x": s, "others": fl["random order"]},
            "P3": {"word": falls(ts), "values": ts},
            "P4": {"word": falls(es), "values": es},
            "P5": {"word": M5.verdict(es[2], fl["random points"]), "x": es[2], "others": fl["random points"],
                   "word_random_order": M5.verdict(es[2], fl["random order"]), "random_order": fl["random order"],
                   "word_matched": M5.verdict(es[2], none["random points"]), "matched": none["random points"],
                   "word_matched_order": M5.verdict(es[2], none["random order"]), "matched_order": none["random order"]},
            "P6": {"word": M5.verdict(R["model"]["found"], others), "x": R["model"]["found"], "others": others,
                   "word_at_equal_number": M5.verdict(R["model"]["found_at_equal_number"], others_eq), "x_eq": R["model"]["found_at_equal_number"], "others_eq": others_eq}}


def rng_txt(v, f="{:.1f}"):
    lo, hi = f.format(min(v)), f.format(max(v))
    return lo if lo == hi else f"{lo}-{hi}"


def line(lab, t):
    return (f"| {lab} | {t['n']:,} | {t['comparable']:,} | {share(t):.1f} ({t['on']:,}) | {share(t, 'beside'):.1f} ({t['beside']:,}) | {share(t, 'none'):.1f} ({t['none']:,}) |")


def line_draws(lab, ts):
    f = lambda k: rng_txt([t[k] for t in ts], "{:,}")  # noqa: E731
    return (f"| {lab} | {f('n')} | {f('comparable')} | {rng_txt([share(t) for t in ts])} ({f('on')}) | {rng_txt([share(t, 'beside') for t in ts])} ({f('beside')}) | "
            f"{rng_txt([share(t, 'none') for t in ts])} ({f('none')}) |")


def cell(t, pct=""):
    return f"{share(t):.1f}{pct} ({t['on']:,} of {t['comparable']:,})" if t["comparable"] else "-"


def tiers_under(J, kind):
    """the tiers whose new waters are on a water of the other structure less often than every draw of a floor"""
    lo = min(share(t) for t in draws(J, kind))
    return [t for t in PR.TIERS if J["tiers"][t]["comparable"] and share(J["tiers"][t]) < lo]


def names(v):
    return "none" if not v else "tier " + v[0] if len(v) == 1 else "tiers " + ", ".join(v[:-1]) + " and " + v[-1]


def lost(t):
    """per cent of a point set that cannot be compared"""
    return 100.0 * (t["n"] - t["comparable"]) / t["n"] if t["n"] else float("nan")


RANDOM_ORDER = "waters placed by walking the same p >= 0.5 points in a random order"


def lead_sentence(J, E):
    new, T, R = J["rows"]["model|new"], J["target"], J["ref"]
    mp = [share(t) for t in draws(J, "matched points")]
    fl = [share(t) for k in FLOORS for t in draws(J, k)] + mp
    s = share(new)
    rp = f"random cavity points ({rng_txt(E['P1']['others'])}%; {rng_txt(mp)}% when they are drawn as far from the cavity wall as the list's new waters)"
    if s > max(fl):
        how = f"more than of {rp} or of {RANDOM_ORDER} ({rng_txt(E['P2']['others'])}%)"
    elif s < min(fl):
        how = f"fewer than of {rp} and of {RANDOM_ORDER} ({rng_txt(E['P2']['others'])}%)"
    else:
        how = f"within the range of the floors: {rp}, {RANDOM_ORDER} ({rng_txt(E['P2']['others'])}%)"
    under = tiers_under(J, "random points")
    n_under = sum(J["tiers"][t]["n"] for t in under)
    spread = f"By tier the share runs from {E['P3']['values'][0]:.1f}% (A) to {E['P3']['values'][-1]:.1f}% (D)"
    spread += (f"; {names(under)}, {n_under:,} of the new waters ({100 * n_under / max(new['n'], 1):.0f}%), {'is' if len(under) == 1 else 'are'} below every draw of random cavity points." if under else ".")
    return (f"Of the {new['n']:,} new waters placed in {T}, {new['comparable']:,} can be compared in {R}, and {new['on']:,} of those ({s:.1f}%) have a water of {R} within 1 A: {how}. "
            f"{spread} A deposited internal water of {T} scores {share(J['rows']['deposited internal waters']):.1f}% by the same count.")


def render(J):
    T, R, E = J["target"], J["ref"], expectations(J)
    rows, st, rev, bev = J["rows"], J["structures"], J["reverse"], J["by_evidence"]
    new, ceil = rows["model|new"], rows["deposited internal waters"]
    LATER = "Not among the expectations written down beforehand"
    H = "| points of {T} | n | comparable in {R} | on a {R} water, % | beside one (1-2.4 A), % | none within 2.4 A, % |\n|---|---|---|---|---|---|".format(T=T, R=R)
    ro_w, rp_wall, mp_wall = [within(t) for t in draws(J, "random order")], [J["near_wall_pct"][f"random points {j + 1}"] for j in range(N_DRAWS)], [J["near_wall_pct"][f"matched points {j + 1}"] for j in range(N_DRAWS)]
    cover = J["p05_points_within_2.4A_of_the_list_pct"]
    o = [f"# Are the new waters of {T} in {R}?", "", lead_sentence(J, E), "",
         f"{T} (bovine, 2.40 A, active, with an inhibitor) has {st[T]['waters']:,} deposited waters, {st[T]['internal_waters']:,} of them in a cavity. Its list was placed by networks and a second stage "
         f"that never saw it. {R} (bovine, 2.01 A, deactive, reduced with NADH) has {st[R]['waters']:,} deposited waters; no training, label or evidence step has read it. "
         f"A point of {T} is carried into {R} by fitting the C-alpha atoms within {J['settings']['R_ENV']:.0f} A of it (xstruct.py, settings unchanged). It is comparable when the fit holds "
         f"(rmsd <= {J['settings']['MAX_RMSD']} A) and no atom of {R} other than a water lies within {J['settings']['CLASH']:.0f} A of the carried place. Percentages are of the comparable points.", "",
         "## The placed waters", "", H,
         line(f"deposited internal waters of {T} (ceiling)", ceil),
         line("placed, on a deposited water", rows["model|on a deposited water"]),
         line("placed, beside a deposited water (1-2.4 A)", rows["model|beside a deposited water"]),
         line("**placed, new** (more than 2.4 A from every deposited water)", new),
         line("first stage alone, new", rows["first stage|new"]),
         line_draws(f"{RANDOM_ORDER}, new ({N_DRAWS} draws)", draws(J, "random order")),
         line_draws(f"random cavity points, new ({N_DRAWS} draws)", draws(J, "random points")),
         line_draws(f"random new cavity points as far from the cavity wall as the list's new waters ({N_DRAWS} draws; added after the review)", draws(J, "matched points")), "",
         f"- A new water with no {R} water is not thereby wrong: {R}'s water model is incomplete too, and the two structures are in different states. A new water beside a {R} water (1-2.4 A) "
         f"cannot be there together with it: it is that water placed off its position, or a wrong one.",
         f"- **What the random order is a floor for.** The list, the first stage's list and each random-order list are made from the same p >= 0.5 points, 2.4 A apart"
         + (": every one of those points lies within 2.4 A of a water of each of them, so they fill the same patches." if min(cover.values()) >= 100.0 else
            f" ({rng_txt(list(cover.values()))}% of those points lie within 2.4 A of a water of each).")
         + f" Within 2.4 A of a {R} water lie {within(new):.1f}% of the list's new waters and {rng_txt(ro_w)}% of the random orders'"
         + (": the list is ahead there as well." if within(new) > max(ro_w) else ": the list is not ahead there. Its lead over the random order is where inside a patch the water is put (within 1 A), not which patches are filled.")
         + " Whether a patch holds a water at all is what the random cavity points are the floor for.",
         f"- **Room.** Random cavity points sit closer to the cavity wall than the list's new waters: {rng_txt(rp_wall)}% of them lie less than {J['settings']['NEAR_WALL']} A from the nearest atom of {T}, "
         f"against {J['near_wall_pct']['model']}%. The last row draws them with the list's distances to the nearest atom instead ({rng_txt(mp_wall)}% under {J['settings']['NEAR_WALL']} A): "
         f"{rng_txt([share(t) for t in draws(J, 'matched points')])}% on a {R} water.", "",
         "## New waters by tier", "", H]
    o += [line(f"tier {t}", J["tiers"][t]) for t in PR.TIERS]
    o += ["", f"Tiers are parts of the order (cut at the scores of model.json), not probabilities. The floors of the table above apply: random cavity points {rng_txt(E['P1']['others'])}%, "
          f"the random order {rng_txt(E['P2']['others'])}%. Below every draw of random cavity points: {names(tiers_under(J, 'random points'))}. "
          f"Below every random-order list: {names(tiers_under(J, 'random order'))}.", "",
          f"The second stage's order against the first stage's, at equal rank: the first k comparable new waters of each list, k = the tiers added up. {LATER}.", "",
          f"| the first k comparable new waters | the list, on a {R} water, % | first stage alone, % |", "|---|---|---|"]
    o += [f"| {m['k']:,} | {100 * m['on'] / max(m['k'], 1):.1f} ({m['on']:,}) | {100 * f['on'] / max(f['k'], 1):.1f} ({f['on']:,} of {f['k']:,}) |" for m, f in zip(J["first_k"]["model"], J["first_k"]["first stage"])]
    ev_name = {EVID[0]: f"a water there in another of the five structures, and no peak in {T}'s own map", EVID[1]: f"a peak in {T}'s own map, with or without a water in another structure", EVID[2]: "neither (no evidence)"}
    o += ["", "## New waters by the evidence they had before", "",
          "The classes of the published list, as the expectations were written for them. The list names the peak first, so its class \"density peak\" also holds the waters that have both.", "", H]
    o += [line(ev_name[e], J["evidence"][e]) for e in EVID]
    m4 = bev["model"]
    any_peak, any_other, had = add([m4[EV4[0]], m4[EV4[1]]]), add([m4[EV4[0]], m4[EV4[2]]]), add([m4[e] for e in EV4[:3]])
    o += ["", f"The two kinds of evidence taken apart, and the same split for the floors' points: on a {R} water in % of the comparable new points. {LATER}; added after the review.", "",
          f"| evidence the point had | the list | first stage alone | random order ({N_DRAWS} draws) | random cavity points ({N_DRAWS} draws) |", "|---|---|---|---|---|"]
    o += [f"| {e} | {cell(m4[e])} | {cell(bev['first stage'][e])} | {rng_txt([share(t) for t in ev_draws(J, 'random order', e)])} | {rng_txt([share(t) for t in ev_draws(J, 'random points', e)])} |" for e in EV4]
    o += ["", f"- A peak, with or without a water in another structure: {cell(any_peak, '%')}. A water in another structure, with or without a peak: {cell(any_other, '%')}. "
          f"Alone, each kind scores about the same ({share(m4[EV4[1]]):.1f}% and {share(m4[EV4[2]]):.1f}%); together {share(m4[EV4[0]]):.1f}%; neither {share(m4[EV4[3]]):.1f}%.",
          f"- **What the list adds.** {had['on']:,} of the {new['on']:,} new waters seen in {R} already had a peak or a water in another structure; {m4[EV4[3]]['on']:,} had neither. "
          f"Those {m4[EV4[3]]['on']:,} ({share(m4[EV4[3]]):.1f}% of the comparable waters with no evidence) are the ones nothing but the list pointed to; random cavity points with no evidence score "
          f"{rng_txt(E['P5']['matched'])}%, the random order's {rng_txt(E['P5']['matched_order'])}%.", "",
          f"The evidence itself, counted the same way (points of {T}'s frame more than 2.4 A from each of its waters, in a cavity). {LATER}.", "", H]
    o += [line(f"free peaks of {T}'s own map (the map waters)", J["evidence_itself"]["free peaks of the own map"])]
    o += [line(f"waters of {k.split()[-1]} carried into {T}", t) for k, t in J["evidence_itself"].items() if k.startswith("waters of ")]
    ab, others = add([J["tiers"]["A"], J["tiers"]["B"]]), [t for k, t in J["evidence_itself"].items() if k.startswith("waters of ") and t["comparable"]]
    o += [line("the list's new waters, tiers A and B together", ab), "",
          f"The evidence the list was checked with before, counted the same way: the free peaks score {share(J['evidence_itself']['free peaks of the own map']):.1f}%, the waters of the other four structures "
          f"{rng_txt([share(t) for t in others])}%, and the list's first two tiers {share(ab):.1f}%.",
          "", f"Tier by evidence (the published classes), on a {R} water in % of the comparable ones. {LATER}.", "",
          "| | " + " | ".join(ev_name[e] for e in EVID) + " |", "|---|---|---|---|"]
    o += [f"| tier {t} | " + " | ".join(cell(J["cross"][t][e]) for e in EVID) + " |" for t in PR.TIERS]
    best = max(rev["lists"][f"{k} {j + 1}"]["found"] for k in FLOORS for j in range(N_DRAWS))
    M, W24 = max(rev["missed_in_a_cavity"], 1), "with_a_placed_water_within_2.4A"
    o += ["", f"## The waters {T}'s model lacks", "",
          f"{R}'s {rev['waters']:,} waters carried into {T}: {rev['comparable']:,} are comparable; {rev['on']:,} of them lie on a water of {T}, {rev['beside']:,} beside one, and {rev['missed']:,} more than 2.4 A "
          f"from every water of {T}. Of those, {rev['missed_in_a_cavity']:,} lie in a cavity of {T} (within {J['settings']['G_INT']} A of a point of its cavity grid): waters the 2.4 A model lacks, at places the lists can reach "
          f"(or waters present in {R}'s state only; the two cannot be told apart here). The other {rev['missed_outside_the_cavity_grid']:,} lie outside the cavity grid, where no list places anything: "
          f"of all {rev['missed']:,} the list has a water within 1 A of {rev['lists']['model']['found_of_all_missed']:,} ({100 * rev['lists']['model']['found_of_all_missed'] / max(rev['missed'], 1):.1f}%). "
          f"{rev['with_a_p05_point_within_1A']:,} of the {rev['missed_in_a_cavity']:,} have a point with p >= 0.5 within 1 A: no order of those points can find more, and with 2.4 A between waters it may be fewer.", "",
          f"| list | placed | of the {rev['missed_in_a_cavity']:,} found within 1 A | % | at equal number placed ({rev['equal_number']:,}) | % | with a placed water within 2.4 A |", "|---|---|---|---|---|---|---|"]
    for k, lab in (("model", "the list"), ("first stage", "first stage alone")):
        r = rev["lists"][k]
        o.append(f"| {lab} | {r['placed']:,} | {r['found']:,} | {100 * r['found'] / M:.1f} | {r['found_at_equal_number']:,} | {100 * r['found_at_equal_number'] / M:.1f} | {r[W24]:,} |")
    for k, lab in (("random order", "the same p >= 0.5 points walked in a random order"), ("random points", "random cavity points")):
        rr = [rev["lists"][f"{k} {j + 1}"] for j in range(N_DRAWS)]
        f = lambda key: rng_txt([r[key] for r in rr], "{:,}")  # noqa: E731
        g = lambda key: rng_txt([100 * r[key] / M for r in rr])  # noqa: E731
        o.append(f"| {lab} ({N_DRAWS} draws) | {f('placed')} | {f('found')} | {g('found')} | {f('found_at_equal_number')} | {g('found_at_equal_number')} | {f(W24)} |")
    P5 = E["P5"]
    o += ["", "## Written down before the run", "",
          "Six expectations were committed before anything was run on these two structures, each with its measure. With three draws a list no better than its floor lies above all three 1 time in 4, "
          "so the sizes carry the result, not the words.", "",
          f"1. The new waters' share on a {R} water is above every draw of random new cavity points: **{E['P1']['word']}** ({E['P1']['x']:.1f}% against {rng_txt(E['P1']['others'])}%). By chance 1 in 4.",
          f"2. It is above every random-order list of the same points: **{E['P2']['word']}** ({E['P2']['x']:.1f}% against {rng_txt(E['P2']['others'])}%). By chance 1 in 4.",
          f"3. It falls from tier A to D: **{E['P3']['word']}** ({', '.join(f'{v:.1f}%' for v in E['P3']['values'])}). By chance 1 in 24.",
          f"4. It falls from the class \"other structure\", to the class \"density peak\", to no evidence: **{E['P4']['word']}** ({', '.join(f'{v:.1f}%' for v in E['P4']['values'])}). By chance 1 in 6. "
          f"The class \"density peak\" holds the waters with both kinds of evidence; taken apart (table above) the two kinds alone score {share(m4[EV4[2]]):.1f}% and {share(m4[EV4[1]]):.1f}%, "
          f"so this does not show that one kind of evidence is the stronger.",
          f"5. The waters with no evidence alone are above every draw of random new cavity points: **{P5['word']}** ({P5['x']:.1f}% against {rng_txt(P5['others'])}%). By chance 1 in 4. "
          f"Readings not written down beforehand: above every random-order list, {P5['word_random_order']} ({rng_txt(P5['random_order'])}%); above the random cavity points that have no evidence either, "
          f"{P5['word_matched']} ({rng_txt(P5['matched'])}%); above the random orders' waters with no evidence, {P5['word_matched_order']} ({rng_txt(P5['matched_order'])}%).",
          f"6. The list finds more of the waters {T}'s model lacks, in a cavity, than each random-order list and each set of random points: **{E['P6']['word']}** ({E['P6']['x']:,} against at most {best:,}). "
          f"By chance about 1 in 7. At equal number placed, a reading not written down beforehand: {E['P6']['word_at_equal_number']} ({E['P6']['x_eq']:,} against at most {max(E['P6']['others_eq']):,}).", ""]
    bb, est = J["built_by"], first_version_estimate(J)
    lab = (f"{R} and {T} have no author in common" if not bb["authors_in_common"] else f"every author of {R} ({bb['authors_of_ref']}) is an author of {T} as well" if bb["authors_in_common"] == bb["authors_of_ref"]
           else f"{bb['authors_in_common']} of {R}'s {bb['authors_of_ref']} authors are authors of {T} as well")
    lab = lab[0].upper() + lab[1:]
    lab += (f"; {R} also shares an author with the training structure{'s' if len(bb['training_structures_sharing_an_author']) > 1 else ''} {' and '.join(bb['training_structures_sharing_an_author'])}" if bb["training_structures_sharing_an_author"] else "")
    lab += (f"; {R}'s header names PDB entry {bb['start_model_of_ref']} as its starting model" if bb["start_model_of_ref"] else "")
    o += ["## How to read it", "",
          f"- **{share(new):.1f}% is the share seen in {R}, not the share that is real.** {R}'s water model is incomplete as well, so a new water it does not show is not thereby wrong. "
          f"A water that was built at 2.4 A is nearly always in {R} ({share(ceil):.1f}%); how often {R} shows a water that was too weak to build at 2.4 A is not known. "
          f"No rate on this page is a bound in either direction.",
          f"- **One pair of structures, in different states.** {new['n'] - new['comparable']:,} of the {new['n']:,} new waters cannot be compared "
          f"({new['n'] - new['fitted']:,} because the surroundings do not fit, {new['fitted'] - new['comparable']:,} because an atom of {R} takes the place); nothing is said about them. "
          f"That is {lost(new):.1f}% of them, against {rng_txt([lost(t) for t in draws(J, 'random points')])}% of the random new cavity points and {lost(ceil):.1f}% of the deposited internal waters. "
          f"Counted over all {new['n']:,} new waters, the comparable or not, {100 * new['on'] / max(new['n'], 1):.1f}% have a {R} water within 1 A. "
          f"A water that {R} has and {T} lacks may also be there in {R}'s state only; the two cases cannot be told apart here.",
          f"- **The same laboratory.** {lab}. {R} was read by no step here, but the two water models may share how waters were built, which would raise the ceiling and the agreement alike. "
          f"Nothing here can test that.",
          f"- **The carry.** The median fit rmsd of the comparable new waters is {J['fit']['rmsd_median_new_waters']} A. A deposited water of {T} carried to {R} and back lands "
          f"{J['fit']['there_and_back']['median']} A from where it started (median; 95% within {J['fit']['there_and_back']['p95']} A): the two directions agree. That the carry puts a point in the right place "
          f"is shown by the ceiling and by a made-up pair of structures in the check.",
          f"- **Chains.** {J['chains']['pairs_target_to_ref']} chain pairs; {J['chains']['identical_residues_pct']}% of the {J['chains']['c_alpha_paired']:,} paired residues are identical.",
          f"- **Nothing was tuned on these numbers.** The list, its tiers and the fit settings are those published before {R} was read.", "",
          "## Changed after the first run", "",
          "The counts of the first run stand; the page around them changed twice.", "",
          f"- **Removed.** The first version printed an estimate of the share of the new waters that is real: where {share(new):.1f}% lies between a floor and the ceiling "
          f"({rng_txt(est['random points'], '{:.0f}')}% by the random cavity points, {rng_txt(est['random order'], '{:.0f}')}% by the random order). It was taken out after the first run and before the results were "
          f"committed: random cavity points hold real water sites too, so a floor is not what a wrong water scores, and the number had no meaning.",
          "- **Added after the first run, before an independent review:** the tier-by-evidence table, the tiers below the floors, the share that cannot be compared beside the floor's, "
          f"and the note that a water of {R} may be there in its state only.",
          "- **Added after the review:** the two kinds of evidence taken apart with the floors split the same way, the evidence itself as rows, the first stage at equal rank, the floor matched on room, "
          "what the random order is a floor for, the column within 2.4 A, the count over all new waters, the note on the laboratory, and this section. The review recounted every number with its own code "
          "and found none wrong; it found the evidence rows mislabelled and two faults the check did not catch (the room rule switched off; random points drawn from the p >= 0.5 points). "
          "Both are now among the broken copies the check has to reject."]
    return "\n".join(o) + "\n"


def cmd_run(a):
    J = compute(a)
    J["inputs_sha256"] = inputs_sha(a)
    page = render(J)  # before any file is opened (L-18)
    os.makedirs(a.out, exist_ok=True)
    json.dump(J, open(os.path.join(a.out, "missed.json"), "w"), indent=1)
    open(os.path.join(a.out, "missed.md"), "w").write(page)
    print(page)


def inputs_sha(a):
    f = {"target structure": os.path.join(a.ci_dir, f"{a.target}.pdb"), "reference structure": os.path.join(a.ref_dir, f"{a.ref_name}.pdb"), "published list": a.published,
         "model.json": os.path.join(a.model, "model.json")}
    return {k: sha(v)[:16] for k, v in f.items()}


# ----------------------------------------------------------------------------- check
def made_up_pair(A, seed=5):
    """a copy of the structure turned and moved as one body, one region of it pushed out of shape"""
    rng = np.random.default_rng(seed)
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    Q *= np.sign(np.linalg.det(Q))
    t = np.array([40.0, -25.0, 60.0])
    mv = lambda x: x @ Q.T + t  # noqa: E731
    B = dict(A, ca=mv(A["ca"]), heavy=mv(A["heavy"]), water=mv(A["water"]))
    centre = A["water"][0]
    bent = np.linalg.norm(A["ca"] - centre, axis=1) <= 16.0
    B["ca"] = B["ca"].copy()
    B["ca"][bent] += rng.normal(scale=4.0, size=(int(bent.sum()), 3))
    return B, mv, centre


def room_case(A, seed=5):
    """what is wrong with the room rule on a made-up pair ([] = nothing): one atom is put 1.9 A from a carried water and one 2.1 A
    from another; the first has no room for a water, the second has"""
    Bm, mv, centre = made_up_pair(A, seed)
    m, _ = X.match_chains(A, Bm)
    far = A["water"][np.linalg.norm(A["water"] - centre, axis=1) > 40.0]
    open_ = np.flatnonzero(cKDTree(Bm["heavy"]).query(mv(far))[0] >= 2.5)  # waters with no atom of the copy near: only the added atom decides
    if len(open_) < 2:
        return ["no two waters to test with"]
    i = open_[0]
    j = next((k for k in open_[1:] if np.linalg.norm(far[k] - far[i]) > 10.0), None)
    if j is None:
        return ["no two waters to test with"]
    B2 = dict(Bm, heavy=np.vstack([Bm["heavy"], mv(far[[i]])[0] + [1.9, 0.0, 0.0], mv(far[[j]])[0] + [2.1, 0.0, 0.0]]))
    ok, _, _, _, fitted = X.carry(A, B2, m, far[[i, j]])
    bad = [] if fitted.all() else ["a test water does not fit"]
    bad += ["a point with an atom 1.9 A away counts as having room"] if ok[0] else []
    bad += ["a point whose nearest atom is 2.1 A away counts as having no room"] if fitted[1] and not ok[1] else []
    return bad


def by_hand(A, B, m_ab, pts):
    """a row counted without tally(): the distances to the reference's waters taken again from the carried positions"""
    ok, _, _, out, _ = X.carry(A, B, m_ab, pts)
    d2 = cKDTree(B["water"]).query(out[ok])[0] if ok.any() else np.zeros(0)
    return {"n": int(len(pts)), "comparable": int(ok.sum()), "on": int(sum(1 for x in d2 if x <= MATCH_R)), "beside": int(sum(1 for x in d2 if MATCH_R < x <= MIN_SEP)), "none": int(sum(1 for x in d2 if x > MIN_SEP))}


def verify(folder, J):
    """what differs between the results folder and the counts J made again from the inputs ([] = nothing)"""
    bad = []
    F = json.load(open(os.path.join(folder, "missed.json")))
    F.pop("inputs_sha256", None)
    G = json.loads(json.dumps(J))
    for k in sorted(set(G) | set(F)):
        if F.get(k) != G.get(k):
            bad.append(f"missed.json: {k}")
    if open(os.path.join(folder, "missed.md")).read() != render(G):
        bad.append("missed.md is not the page these counts give")
    return bad


def cmd_check(a):
    D = load(a)
    J = compute(a, D)
    A, B, L, T = D["A"], D["B"], D["L"], D["T"]
    n, fails = 0, 0

    def say(ok, text):
        nonlocal n, fails
        n += 1
        fails += not ok
        print(f"{n:2d} [{'ok' if ok else 'FAIL'}] {text}", flush=True)

    bad = rows_differ(D)
    say(not bad, f"the list used is the published list of {a.target}, row for row ({len(D['rows']):,} waters: positions, ranks, scores, classes), the points with p >= 0.5 are the second stage's, "
        f"and the waters of the structure file are those stored with the cavity grid" + ("" if not bad else ": " + "; ".join(bad)))
    bad = evidence_differs(D)
    n_new = sum(r["class"] in EV4_OF for r in D["rows"])
    say(not bad and n_new == J["rows"]["model|new"]["n"], f"the two kinds of evidence taken again for every placed water (a free peak of the own map, a water of another structure) give the published columns "
        f"and the published class of all {n_new:,} new waters; the class \"density peak\" is the one that also holds the waters with both" + ("" if not bad else ": " + "; ".join(bad)))

    # the carry on a made-up pair
    Bm, mv, centre = made_up_pair(A)
    m, _ = X.match_chains(A, Bm)
    far = A["water"][np.linalg.norm(A["water"] - centre, axis=1) > 40.0]
    near = centre + np.random.default_rng(11).normal(scale=1.5, size=(50, 3))  # made-up points in the middle of the region pushed out of shape
    ok, d, _, out, fitted = X.carry(A, Bm, m, far)
    err = float(np.abs(out[fitted] - mv(far)[fitted]).max())
    okn = X.carry(A, Bm, m, near)[4]
    itself = X.carry(A, A, np.arange(len(A["ca"])), far)[4]  # the same waters carried onto the structure itself
    paired = m >= 0
    say(bool(fitted.sum() > 100 and np.array_equal(fitted, itself) and err < 1e-6 and float(d[fitted].max()) < 1e-6 and not okn.any() and len(near) > 0
             and paired.mean() > 0.95 and (m[paired] == np.flatnonzero(paired)).all()),
        f"the carry on a made-up pair [the structure turned and moved as one body, one region pushed out of shape]: {int(fitted.sum()):,} of {len(far):,} waters away from that region land on their known place "
        f"(largest error {err:.1e} A) and on their own water, the same waters that fit when the structure is carried onto itself; none of {len(near)} points in the middle of that region is carried; "
        f"{100 * paired.mean():.1f}% of the C-alpha atoms are paired, each with itself")
    bad = room_case(A)
    say(not bad, "room for a water on the made-up pair: a carried water with an atom put 1.9 A from it is not comparable, one with an atom put 2.1 A from it is" + ("" if not bad else ": " + "; ".join(bad)))

    # the real pair
    ch = J["chains"]
    say(bool(ch["same_pairs_both_ways"] and ch["identical_residues_pct"] > 99.0 and ch["pairs_target_to_ref"] >= 0.9 * min(len(A["chains"]), len(B["chains"]))),
        f"chains: {ch['pairs_target_to_ref']} pairs out of {len(A['chains'])} chains of {a.target} and {len(B['chains'])} of {a.ref_name}, the same pairs in both directions, "
        f"{ch['identical_residues_pct']}% of {ch['c_alpha_paired']:,} paired residues identical (one species)")
    tb = J["fit"]["there_and_back"]
    say(bool(tb["median"] < 0.1 and tb["p95"] < 0.5), f"the two directions agree (this does not show that either is right): {tb['n']:,} deposited waters of {a.target} carried to {a.ref_name} and back land "
        f"{tb['median']} A from their start (median; 95% within {tb['p95']} A, largest {tb['max']} A)")

    # the tallies
    F5 = ("n", "comparable", "on", "beside", "none")
    T_all = (list(J["rows"].values()) + list(J["tiers"].values()) + list(J["evidence"].values()) + [t for x in J["cross"].values() for t in x.values()]
             + [t for x in J["by_evidence"].values() for t in x.values()] + list(J["evidence_itself"].values()))
    adds = all(t["on"] + t["beside"] + t["none"] == t["comparable"] <= t["fitted"] <= t["n"] for t in T_all)
    lists = M5.outside_lists(L, J["seed"])
    parts = all(sum(J["rows"][f"{k}|{o}"]["n"] for o in OWN) == len(i) for k, i in lists.items())
    tiers_add = all(sum(J[key][x][f] for x in J[key]) == J["rows"]["model|new"][f] for key in ("tiers", "evidence") for f in F5)
    tiers_add &= all(sum(J["cross"][t][e][f] for e in EVID) == J["tiers"][t][f] for t in PR.TIERS for f in F5) and all(sum(J["cross"][t][e][f] for t in PR.TIERS) == J["evidence"][e][f] for e in EVID for f in F5)
    ev_add = all(sum(J["by_evidence"][k][e][f] for e in EV4) == J["rows"][f"{k}|new"][f] for k in J["by_evidence"] for f in F5)
    ev_add &= all(sum(J["by_evidence"]["model"][EV4[k]][f] for k in EV4_OF[e]) == J["evidence"][e][f] for e in EVID for f in F5)
    fk = J["first_k"]["model"]
    cum = np.cumsum([J["tiers"][t]["on"] for t in PR.TIERS])
    say(bool(adds and parts and tiers_add and ev_add and [x["on"] for x in fk] == [int(c) for c in cum]),
        "tallies: on + beside + none = comparable <= fitted <= n in every row; the three classes of each list add up to the list; the tiers and the evidence classes each add up to the new waters, "
        "the cells of the tier-by-evidence table add up to both; the four evidence classes add up to the new points of every list and floor, and to the three published classes for the list; "
        "the list's first k comparable new waters are its tiers added up")
    xyz, wat = L["xyz"], D["water"]
    dw_grid, d_atom = cKDTree(wat).query(xyz)[0], cKDTree(A["heavy"]).query(xyz)[0]
    seedj = lambda j: np.random.default_rng([J["seed"], j, 7])  # noqa: E731
    new_m = lists["model"][dw_grid[lists["model"]] > MIN_SEP]
    matched = {f"matched points {j + 1}": matched_points(xyz, np.flatnonzero(dw_grid > MIN_SEP), d_atom, d_atom[new_m], seedj(j)) for j in range(N_DRAWS)}
    every = {**lists, **matched}
    spaced = all(len(i) < 2 or float(cKDTree(xyz[i]).query(xyz[i], k=2)[0][:, 1].min()) >= MIN_SEP - 1e-9 for i in every.values())
    new_ok = all(int((dw_grid[i] > MIN_SEP).sum()) == J["rows"][f"{k}|new"]["n"] for k, i in every.items())
    m_ok = all(0.98 * len(new_m) <= len(i) <= len(new_m) and (dw_grid[i] > MIN_SEP).all() and abs(float((d_atom[i] < NEAR_WALL).mean()) - float((d_atom[new_m] < NEAR_WALL).mean())) < 0.01
               for i in matched.values())
    bad = floors_differ(lists, L)
    wp = J["random_points_with_p05_pct"]
    say(bool(spaced and new_ok and m_ok and not bad and np.array_equal(lists["model"], L["idx"]) and min(J["p05_points_within_2.4A_of_the_list_pct"].values()) >= 100.0),
        f"the lists: every list and floor is 2.4 A apart; the rows called new hold the points more than 2.4 A from every deposited water, counted again; the random-order lists hold points with p >= 0.5 only, "
        f"each in an order of its own; the random points come from the whole cavity grid ({rng_txt([wp[f'random points {j + 1}'] for j in range(N_DRAWS)])}% of them have p >= 0.5, {wp['cavity grid']}% of the grid has) "
        f"and are as many as the list; the room-matched points are new, as many as the list's new waters (at least 98% of them) and as near the wall (within 1 point); every p >= 0.5 point lies within 2.4 A of a water of the list, "
        f"of the first stage's list and of each random order" + ("" if not bad else ": " + "; ".join(bad)))

    # rows counted by hand, without tally()
    m_ab, _ = X.match_chains(A, B)
    score_new = L["score"][dw_grid[lists["model"]] > MIN_SEP]
    tier_b = new_m[(score_new >= D["cut"]["B"]) & (score_new < D["cut"]["A"])]
    rp2, ro1 = lists["random points 2"], lists["random order 1"]
    rp1_new = lists["random points 1"][dw_grid[lists["random points 1"]] > MIN_SEP]
    pk, ot = evid_of(D["E"], T, xyz[rp1_new])
    hand = [("the headline row", J["rows"]["model|new"], new_m), ("tier B", J["tiers"]["B"], tier_b), ("the new points of random points 2", J["rows"]["random points 2|new"], rp2[dw_grid[rp2] > MIN_SEP]),
            ("the new waters of random order 1", J["rows"]["random order 1|new"], ro1[dw_grid[ro1] > MIN_SEP]),
            ("the new points of random points 1 with no evidence", J["by_evidence"]["random points 1"][EV4[3]], rp1_new[~pk & ~ot])]
    got = [(lab, t, by_hand(A, B, m_ab, xyz[i])) for lab, t, i in hand]
    say(bool(all(t[k] == h[k] for _, t, h in got for k in F5)),
        "rows counted again without the tally function, the distances to " + a.ref_name + "'s waters taken again from the carried positions: " + "; ".join(f"{lab} {h['on']:,} of {h['comparable']:,}" for lab, _, h in got))
    # the reverse count by hand
    i = lists["model"]
    m_ba, _ = X.match_chains(B, A)
    okr, dr, _, outr, fr = X.carry(B, A, m_ba, B["water"])
    grid = cKDTree(xyz)
    tw = np.array([x for x, o, dd in zip(outr, okr, dr) if o and dd > MIN_SEP and grid.query(x)[0] <= X.G_INT]).reshape(-1, 3)
    hand = int(sum(1 for x in tw if np.linalg.norm(xyz[i] - x, axis=1).min() <= MATCH_R))
    hand24 = int(sum(1 for x in tw if np.linalg.norm(xyz[i] - x, axis=1).min() <= MIN_SEP))
    d_tw = cKDTree(wat).query(tw)[0] if len(tw) else np.zeros(0)
    rl = J["reverse"]["lists"]["model"]
    say(bool(len(tw) == J["reverse"]["missed_in_a_cavity"] and hand == rl["found"] and hand24 == rl["with_a_placed_water_within_2.4A"] and (d_tw > MIN_SEP).all()
             and J["reverse"]["missed_in_a_cavity"] + J["reverse"]["missed_outside_the_cavity_grid"] == J["reverse"]["missed"]),
        f"the other way round by hand: {len(tw):,} waters of {a.ref_name} in a cavity of {a.target} more than 2.4 A from each of its waters (distances taken again), {hand:,} with a placed water within 1 A, {hand24:,} within 2.4 A")

    # words
    cases = [(M5.verdict(5.0, [4.0, 4.9, 3.0]), "holds"), (M5.verdict(5.0, [4.0, 5.0, 3.0]), "does not hold"), (M5.verdict(5.0, [4.0, 6.0, 3.0]), "does not hold"),
             (falls([4, 3, 2, 1]), "holds"), (falls([4, 3, 3, 1]), "does not hold"), (falls([4, 2, 3, 1]), "does not hold"), (falls([1, 2]), "does not hold")]
    t0 = {"n": 10, "fitted": 9, "comparable": 8, "on": 2, "beside": 1, "none": 5}
    c0 = {"ok": np.array([1, 1, 1, 0, 1], bool), "fitted": np.array([1, 1, 1, 1, 1], bool), "d": np.array([1.0, 1.0001, 2.4, 0.1, 2.4001])}
    mk = lambda on, comp=100: {"n": comp, "fitted": comp, "comparable": comp, "on": on, "beside": 0, "none": comp - on}  # noqa: E731
    Jt = {"tiers": {"A": mk(50), "B": mk(10), "C": mk(9), "D": mk(0, 0)}, "rows": {f"random points {j + 1}|new": mk(x) for j, x in enumerate((10, 11, 12))}}
    b4 = [bool(x) for x in (1, 1, 0, 0)], [bool(x) for x in (1, 0, 1, 0)]
    say(bool(all(x == y for x, y in cases) and share(t0) == 25.0 and share(t0, "none") == 62.5 and lost(t0) == 20.0 and within(t0) == 37.5 and add([t0, t0])["on"] == 4
             and tally(c0) == {"n": 5, "fitted": 5, "comparable": 4, "on": 1, "beside": 2, "none": 1} and list(own_class(np.array([1.0, 1.0001, 2.4, 2.4001]))) == [0, 1, 1, 2]
             and list(ev4_of(np.array(b4[0]), np.array(b4[1]))) == [0, 1, 2, 3]
             and tiers_under(Jt, "random points") == ["C"] and [names(v) for v in ([], ["D"], ["C", "D"], ["B", "C", "D"])] == ["none", "tier D", "tiers C and D", "tiers B, C and D"]
             and rng_txt([7.04, 6.96]) == "7.0" and rng_txt([7.04, 7.06]) == "7.0-7.1"),
        "words and counts [made-up cases]: above every draw (a tie and one draw above both fail), falls strictly (a tie and a rise fail), a share of the comparable points, the share within 2.4 A, the limits at 1 A and 2.4 A, "
        "the four evidence classes, a tier below every draw of a floor (a tie with the lowest draw and an empty tier are not below), a range that prints as one number is printed once")
    Jm = json.loads(json.dumps(J))
    Jm["rows"]["model|new"] = dict(Jm["rows"]["model|new"], on=1, beside=0, none=Jm["rows"]["model|new"]["comparable"] - 1)
    low = lead_sentence(Jm, expectations(Jm))
    Jm["rows"]["model|new"] = dict(Jm["rows"]["model|new"], on=Jm["rows"]["model|new"]["comparable"], beside=0, none=0)
    high = lead_sentence(Jm, expectations(Jm))
    fl = sorted(share(t) for k in FLOORS + ("matched points",) for t in draws(J, k))
    mid = int(round((fl[0] + fl[-1]) / 200 * J["rows"]["model|new"]["comparable"]))
    Jm["rows"]["model|new"] = dict(Jm["rows"]["model|new"], on=mid, beside=0, none=J["rows"]["model|new"]["comparable"] - mid)
    between = lead_sentence(Jm, expectations(Jm))
    Jm = json.loads(json.dumps(J))
    for t in PR.TIERS:
        Jm["tiers"][t] = dict(Jm["tiers"][t], on=Jm["tiers"][t]["comparable"], beside=0, none=0)
    no_tail = lead_sentence(Jm, expectations(Jm))
    say(bool("fewer than of" in low and "more than of" in high and "within the range" in between and fl[0] < fl[-1] and "below every draw" not in no_tail),
        "the lead sentence follows the numbers [the new waters' count made up]: one water found reads fewer than the floors, all found reads more, a count between the lowest and the highest floor reads within their range; "
        "with every tier above the floor no tier is called below it")

    folder_ok = os.path.exists(os.path.join(a.out, "missed.json"))
    if folder_ok:
        bad = verify(a.out, J)
        stale = json.load(open(os.path.join(a.out, "missed.json"))).get("inputs_sha256") != inputs_sha(a)
        say(not bad and not stale, f"{a.out} is not stale or edited: the counts and the page made again from the inputs are the ones on file (the same code makes both; what the counts are is the business of the lines above)"
            + ("" if not bad else ": " + "; ".join(bad)) + (" (the inputs on file are not the ones of the page)" if stale else ""))
    else:
        say(False, f"{a.out}: NOT RUN, no results on file")

    missed = []
    if a.tamper:
        print("\nbroken copies (each has to fail):", flush=True)

        def broken(what, bad):
            if not bad:
                missed.append(what)
            print(f"[{'caught' if bad else 'NOT CAUGHT'}] {what}" + (f" - {bad[0] if isinstance(bad, list) else bad}" if bad else ""), flush=True)

        tmp = tempfile.mkdtemp()
        try:
            for what, edit in (("one count of the results file changed by 1", lambda F: F["rows"]["model|new"].__setitem__("on", F["rows"]["model|new"]["on"] + 1)),
                               ("the reverse count of one random-order list changed by 1", lambda F: F["reverse"]["lists"]["random order 2"].__setitem__("found", F["reverse"]["lists"]["random order 2"]["found"] + 1)),
                               ("one count of the evidence-matched floors changed by 1", lambda F: F["by_evidence"]["random points 3"][EV4[3]].__setitem__("on", F["by_evidence"]["random points 3"][EV4[3]]["on"] + 1))):
                shutil.copytree(a.out, os.path.join(tmp, "c"), dirs_exist_ok=True)
                F = json.load(open(os.path.join(tmp, "c", "missed.json")))
                edit(F)
                json.dump(F, open(os.path.join(tmp, "c", "missed.json"), "w"), indent=1)
                broken(what + " (the page left as it was)", verify(os.path.join(tmp, "c"), J))
                open(os.path.join(tmp, "c", "missed.md"), "w").write(render(F))
                broken(what + " and the page written again from it", verify(os.path.join(tmp, "c"), J))
            shutil.copytree(a.out, os.path.join(tmp, "c"), dirs_exist_ok=True)
            page = open(os.path.join(a.out, "missed.md")).read()
            k = next(i for i, ch in enumerate(page) if ch.isdigit() and i > page.index("## The placed waters"))
            open(os.path.join(tmp, "c", "missed.md"), "w").write(page[:k] + str((int(page[k]) + 1) % 10) + page[k + 1:])
            broken("one digit of the page changed", verify(os.path.join(tmp, "c"), J))
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        # the list moved against its rows
        D2 = dict(D, L=dict(L, xyz=L["xyz"] + np.array([0.5, 0.0, 0.0])))
        broken("the cavity grid moved by 0.5 A against the published rows", rows_differ(D2))
        D2 = dict(D, L=dict(L, idx=np.r_[L["idx"][1:], L["idx"][:1]]))
        broken("the stored list turned by one row against the published rows", rows_differ(D2))
        D2 = dict(D, water=D["water"] + np.array([0.0, 3.0, 0.0]))
        broken("the deposited waters of the cavity-grid file moved by 3 A (the classes on / beside / new would be taken from wrong waters)", rows_differ(D2))
        broken("the peaks of the map moved by 3 A (the evidence classes would be taken from wrong peaks)", evidence_differs(D, peak_shift=(3.0, 0.0, 0.0)))
        # the room rule switched off
        keep = X.CLASH
        try:
            X.CLASH = 0.0
            broken("the room rule switched off (a point counts as comparable whatever atom lies on it)", room_case(A))
        finally:
            X.CLASH = keep
        # a floor drawn from the wrong points
        pool_pts = {f"random points {j + 1}": greedy(xyz, np.random.default_rng([J["seed"], j, 3]).permutation(L["pool"]), MIN_SEP)[:len(lists["model"])] for j in range(N_DRAWS)}
        broken("the random cavity points drawn from the p >= 0.5 points only", floors_differ({**lists, **pool_pts}, L))
        broken("a random-order list that is the list itself", floors_differ({**lists, "random order 2": lists["model"]}, L))
        # the reference's waters moved: the result has to depend on where they are
        Js = compute(a, D, ref_shift=(0.0, 0.0, 3.0))
        s0, s1 = share(J["rows"]["model|new"]), share(Js["rows"]["model|new"])
        c0, c1 = share(J["rows"]["deposited internal waters"]), share(Js["rows"]["deposited internal waters"])
        broken(f"{a.ref_name}'s waters moved by 3 A: the ceiling falls from {c0:.1f}% to {c1:.1f}% and the new waters from {s0:.1f}% to {s1:.1f}% (the counts follow where the waters are)",
               ["the counts differ"] if (c1 < 0.5 * c0 and Js["rows"] != J["rows"]) else [])
        Jw = compute(a, D, swap=True)
        broken(f"the atom pairing of the other direction used for the carry: {Jw['rows']['deposited internal waters']['comparable']:,} deposited internal waters comparable "
               f"(with the right pairing {J['rows']['deposited internal waters']['comparable']:,}); a wrong pairing that still fitted would show in the ceiling",
               ["the counts differ"] if Jw["rows"] != J["rows"] and Jw["rows"]["deposited internal waters"]["comparable"] < 0.5 * J["rows"]["deposited internal waters"]["comparable"] else [])
        print("broken copies not caught: " + (", ".join(missed) if missed else "none"))
    print("PASS" if not fails and not missed else "FAIL")
    sys.exit(0 if not fails and not missed else 1)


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
    ap.add_argument("--published", default=PUBLISHED)
    ap.add_argument("--model", default="model")
    ap.add_argument("--out", default="results_cionly/missed")
    ap.add_argument("--tamper", action="store_true")
    a = ap.parse_args()
    {"run": cmd_run, "check": cmd_check}[a.cmd](a)


if __name__ == "__main__":
    main()
