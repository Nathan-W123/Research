#!/usr/bin/env python3
"""Are the new waters real?  The waters placed in one Complex I structure, tested against a better-resolved
structure of the same enzyme that no training, label or evidence step has read.

  7R44  bovine, 2.40 A, 905 deposited waters. Its list was placed by networks that never saw it.
  9SMI  bovine, 2.01 A, 3,797 deposited waters. Read here for the first time.

Each point of 7R44 is carried into 9SMI by fitting its surroundings (xstruct.py, settings unchanged: matched
chains, C-alpha atoms within 12 A, fit rmsd <= 1.5 A). A point is comparable when the fit holds and the place has
room for a water in 9SMI (no other atom within 2.0 A). A comparable point is on a 9SMI water (<= 1 A), beside one
(1 - 2.4 A) or has none. Only a placed water more than 2.4 A from every water of 7R44's own model ("new") can
show a water that model lacks.

  ceiling   7R44's deposited internal waters, carried the same way: what a known, ordered water scores
  floors    random cavity points, and the same p >= 0.5 points walked in a random order; of each only the
            points that are new as well (more than 2.4 A from every 7R44 water), three draws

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
from followup import MIN_SEP, ens_p  # noqa: E402

N_DRAWS = M5.N_DRAWS
OWN = ("on a deposited water", "beside a deposited water", "new")  # a point of 7R44 by its distance to 7R44's own waters
EVID = ("new: other structure", "new: density peak", "new: no evidence")  # the published list's classes of a new water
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
    return {"A": A, "B": B, "L": L, "rows": rows, "cut": cut, "water": d["water_xyz"].astype(np.float64), "internal": d["pos_xyz"].astype(np.float64)}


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
    bad = rows_differ(D)
    if bad:
        raise ValueError("the list is not the published list: " + "; ".join(bad))
    A, B, L = D["A"], dict(D["B"]), D["L"]
    if ref_shift is not None:
        B["water"] = B["water"] + np.asarray(ref_shift, float)
    m_ab, ch_ab = X.match_chains(A, B)
    m_ba, ch_ba = X.match_chains(B, A)
    if swap:  # a pairing that belongs to the other direction: each atom of the target gets the partner listed for the reference's atom of the same number
        m_ab = np.where(np.resize(m_ba, len(A["ca"])) < len(B["ca"]), np.resize(m_ba, len(A["ca"])), -1)
    xyz, wat = L["xyz"], D["water"]
    seed = zlib.crc32(f"{a.target}|{a.ref_name}".encode())
    lists = M5.outside_lists(L, seed)
    tree_a = cKDTree(A["ca"])

    def carried(pts):
        ok, d, rmsd, out, fitted = X.carry(A, B, m_ab, pts, tree_a)
        return {"ok": ok, "d": d, "fitted": fitted, "rmsd": rmsd, "out": out}

    # every list point once
    u = np.unique(np.concatenate(list(lists.values())))
    cu = carried(xyz[u])
    pos = {int(i): k for k, i in enumerate(u)}
    own_u = own_class(cKDTree(wat).query(xyz[u])[0])

    def of(i):
        k = np.array([pos[int(j)] for j in i], int)
        return {key: v[k] for key, v in cu.items()}, own_u[k]

    rows = {}
    for name, i in lists.items():
        c, own = of(i)
        for o, lab in enumerate(OWN):
            rows[f"{name}|{lab}"] = tally(c, own == o)
    for lab, pts in (("deposited internal waters", D["internal"]), ("deposited waters", A["water"])):
        rows[lab] = tally(carried(pts))

    c, own = of(lists["model"])
    tier = np.array([PR.tier_of(s, D["cut"]) for s in L["score"]])
    ev = np.array([r["class"] for r in D["rows"]])
    tiers = {t: tally(c, (own == 2) & (tier == t)) for t in PR.TIERS}
    evid = {e: tally(c, ev == e) for e in EVID}
    cross = {t: {e: tally(c, (tier == t) & (ev == e)) for e in EVID} for t in PR.TIERS}
    rm = c["rmsd"][c["ok"] & (own == 2)]

    # the other way round: the reference's waters in the target
    ok, d_own, _, out, fitted = X.carry(B, A, m_ba, B["water"])
    internal = np.zeros(len(out), bool)
    internal[fitted] = cKDTree(xyz).query(out[fitted])[0] <= X.G_INT
    missed = ok & (d_own > MIN_SEP)
    target_w = out[missed & internal]
    n_eq = min(len(i) for i in lists.values())
    pool_d = cKDTree(xyz[L["pool"]]).query(target_w)[0] if len(target_w) else np.zeros(0)
    rev = {"waters": int(len(out)), "fitted": int(fitted.sum()), "comparable": int(ok.sum()),
           "on": int((ok & (d_own <= MATCH_R)).sum()), "beside": int((ok & (d_own > MATCH_R) & (d_own <= MIN_SEP)).sum()), "missed": int(missed.sum()),
           "missed_in_a_cavity": int(len(target_w)), "with_a_p05_point_within_1A": int((pool_d <= MATCH_R).sum()), "equal_number": int(n_eq),
           "lists": {k: {"placed": int(len(i)), "found": M5.found(target_w, xyz[i]), "found_at_equal_number": M5.found(target_w, xyz[i[:n_eq]])} for k, i in lists.items()}}

    # there and back: a deposited water of the target carried to the reference and back again
    cw = carried(A["water"])
    back = X.carry(B, A, m_ba, cw["out"][cw["fitted"]])
    trip = np.linalg.norm(back[3][back[4]] - A["water"][cw["fitted"]][back[4]], axis=1)
    r3 = lambda x: round(float(x), 3)  # noqa: E731
    return {"target": a.target, "ref": a.ref_name, "seed": int(seed), "rows": rows, "tiers": tiers, "evidence": evid, "cross": cross, "reverse": rev,
            "structures": {a.target: {"waters": int(len(A["water"])), "internal_waters": int(len(D["internal"])), "c_alpha": int(len(A["ca"])), "chains": len(A["chains"])},
                           a.ref_name: {"waters": int(len(B["water"])), "c_alpha": int(len(B["ca"])), "chains": len(B["chains"])}},
            "chains": {"pairs_target_to_ref": len(ch_ab), "pairs_ref_to_target": len(ch_ba), "same_pairs_both_ways": bool({(x, y) for x, y in ch_ab.items()} == {(y, x) for x, y in ch_ba.items()}),
                       "c_alpha_paired": int((m_ab >= 0).sum()),
                       "identical_residues_pct": round(100 * float((A["ca_res"][m_ab >= 0] == B["ca_res"][np.minimum(m_ab[m_ab >= 0], len(B["ca_res"]) - 1)]).mean()), 2) if (m_ab >= 0).any() else None},
            "fit": {"rmsd_median_new_waters": round(float(np.median(rm)), 3) if len(rm) else None,
                    "there_and_back": {"n": int(len(trip)), "median": r3(np.median(trip)) if len(trip) else None, "p95": r3(np.percentile(trip, 95)) if len(trip) else None, "max": r3(trip.max()) if len(trip) else None}},
            "settings": {"R_ENV": X.R_ENV, "MAX_RMSD": X.MAX_RMSD, "CLASH": X.CLASH, "MIN_PAIRS": X.MIN_PAIRS, "MIN_COVER": X.MIN_COVER, "G_INT": X.G_INT, "on": MATCH_R, "beside": MIN_SEP, "draws": N_DRAWS},
            "list_tiers": {t: int((tier == t).sum()) for t in PR.TIERS}}


# ----------------------------------------------------------------------------- the page
def draws(J, kind, lab="new"):
    return [J["rows"][f"{kind} {j + 1}|{lab}"] for j in range(N_DRAWS)]


def expectations(J):
    """the six expectations of the brief, each with the numbers it rests on"""
    new = J["rows"]["model|new"]
    s = share(new)
    fl = {k: [share(t) for t in draws(J, k)] for k in FLOORS}
    ts = [share(J["tiers"][t]) for t in PR.TIERS]
    es = [share(J["evidence"][e]) for e in EVID]
    R = J["reverse"]["lists"]
    others = [R[f"{k} {j + 1}"]["found"] for k in FLOORS for j in range(N_DRAWS)]
    others_eq = [R[f"{k} {j + 1}"]["found_at_equal_number"] for k in FLOORS for j in range(N_DRAWS)]
    return {"P1": {"word": M5.verdict(s, fl["random points"]), "x": s, "others": fl["random points"]},
            "P2": {"word": M5.verdict(s, fl["random order"]), "x": s, "others": fl["random order"]},
            "P3": {"word": falls(ts), "values": ts},
            "P4": {"word": falls(es), "values": es},
            "P5": {"word": M5.verdict(es[2], fl["random points"]), "x": es[2], "others": fl["random points"]},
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


def tiers_under(J, kind):
    """the tiers whose new waters are on a water of the other structure less often than every draw of a floor"""
    lo = min(share(t) for t in draws(J, kind))
    return [t for t in PR.TIERS if J["tiers"][t]["comparable"] and share(J["tiers"][t]) < lo]


def names(v):
    return "none" if not v else "tier " + v[0] if len(v) == 1 else "tiers " + ", ".join(v[:-1]) + " and " + v[-1]


def lost(t):
    """per cent of a point set that cannot be compared"""
    return 100.0 * (t["n"] - t["comparable"]) / t["n"] if t["n"] else float("nan")


def lead_sentence(J, E):
    new, T, R = J["rows"]["model|new"], J["target"], J["ref"]
    fl = [share(t) for k in FLOORS for t in draws(J, k)]
    s = share(new)
    if s > max(fl):
        how = f"more than of random cavity points ({rng_txt(E['P1']['others'])}%) or of the same points taken in a random order ({rng_txt(E['P2']['others'])}%)"
    elif s < min(fl):
        how = f"fewer than of random cavity points ({rng_txt(E['P1']['others'])}%) and of the same points taken in a random order ({rng_txt(E['P2']['others'])}%)"
    else:
        how = f"within the range of the floors (random cavity points {rng_txt(E['P1']['others'])}%, the same points in a random order {rng_txt(E['P2']['others'])}%)"
    return (f"Of the {new['n']:,} new waters placed in {T}, {new['comparable']:,} can be compared in {R}, and {new['on']:,} of those ({s:.1f}%) have a water of {R} within 1 A: {how}. "
            f"A deposited internal water of {T} scores {share(J['rows']['deposited internal waters']):.1f}% by the same count.")


def render(J):
    T, R, E = J["target"], J["ref"], expectations(J)
    rows, st, rev = J["rows"], J["structures"], J["reverse"]
    H = "| points of {T} | n | comparable in {R} | on a {R} water, % | beside one (1-2.4 A), % | none within 2.4 A, % |\n|---|---|---|---|---|---|".format(T=T, R=R)
    o = [f"# Are the new waters of {T} in {R}?", "", lead_sentence(J, E), "",
         f"{T} (bovine, 2.40 A, active, with an inhibitor) has {st[T]['waters']:,} deposited waters, {st[T]['internal_waters']:,} of them in a cavity. Its list was placed by networks and a second stage "
         f"that never saw it. {R} (bovine, 2.01 A, deactive, reduced with NADH) has {st[R]['waters']:,} deposited waters; no training, label or evidence step has read it. "
         f"A point of {T} is carried into {R} by fitting the C-alpha atoms within {J['settings']['R_ENV']:.0f} A of it (xstruct.py, settings unchanged). It is comparable when the fit holds "
         f"(rmsd <= {J['settings']['MAX_RMSD']} A) and no atom of {R} other than a water lies within {J['settings']['CLASH']:.0f} A of the carried place. Percentages are of the comparable points.", "",
         "## The placed waters", "", H,
         line(f"deposited internal waters of {T} (ceiling)", rows["deposited internal waters"]),
         line("placed, on a deposited water", rows["model|on a deposited water"]),
         line("placed, beside a deposited water (1-2.4 A)", rows["model|beside a deposited water"]),
         line("**placed, new** (more than 2.4 A from every deposited water)", rows["model|new"]),
         line("first stage alone, new", rows["first stage|new"]),
         line_draws(f"the same p >= 0.5 points in a random order, new ({N_DRAWS} draws)", draws(J, "random order")),
         line_draws(f"random cavity points, new ({N_DRAWS} draws)", draws(J, "random points")), "",
         f"A new water with no {R} water is not thereby wrong: {R}'s water model is incomplete too, and the two structures are in different states. A new water beside a {R} water (1-2.4 A) "
         f"cannot be there together with it: it is that water placed off its position, or a wrong one.", "",
         "## New waters by tier", "", H]
    o += [line(f"tier {t}", J["tiers"][t]) for t in PR.TIERS]
    o += ["", f"Tiers are parts of the order (cut at the scores of model.json), not probabilities. The floors of the table above apply: random cavity points {rng_txt(E['P1']['others'])}%, "
          f"the same points in a random order {rng_txt(E['P2']['others'])}%. Below every draw of random cavity points: {names(tiers_under(J, 'random points'))}. "
          f"Below every random-order list: {names(tiers_under(J, 'random order'))}.", "", "## New waters by the evidence they had before", "", H]
    ev_name = {EVID[0]: "a water there in another of the five structures", EVID[1]: f"a peak in {T}'s own map", EVID[2]: "no evidence"}
    o += [line(ev_name[e], J["evidence"][e]) for e in EVID]
    cell = lambda t: f"{share(t):.1f} ({t['on']:,} of {t['comparable']:,})" if t["comparable"] else "-"  # noqa: E731
    o += ["", f"Tier by evidence, on a {R} water in % (of the comparable ones). This table was not among the expectations written down beforehand.", "",
          "| | " + " | ".join(ev_name[e] for e in EVID) + " |", "|---|---|---|---|"]
    o += [f"| tier {t} | " + " | ".join(cell(J["cross"][t][e]) for e in EVID) + " |" for t in PR.TIERS]
    best = max(rev["lists"][f"{k} {j + 1}"]["found"] for k in FLOORS for j in range(N_DRAWS))
    o += ["", f"## The waters {T}'s model lacks", "",
          f"{R}'s {rev['waters']:,} waters carried into {T}: {rev['comparable']:,} are comparable; {rev['on']:,} of them lie on a water of {T}, {rev['beside']:,} beside one, and {rev['missed']:,} more than 2.4 A "
          f"from every water of {T}. Of those, {rev['missed_in_a_cavity']:,} lie in a cavity of {T} (within {J['settings']['G_INT']} A of a point of its cavity grid): waters the 2.4 A model lacks, at places the lists can reach "
          f"(or waters present in {R}'s state only; the two cannot be told apart here). "
          f"{rev['with_a_p05_point_within_1A']:,} of them have a point with p >= 0.5 within 1 A, which is the most any order of those points could find.", "",
          f"| list | placed | of the {rev['missed_in_a_cavity']:,} found within 1 A | % | at equal number placed ({rev['equal_number']:,}) | % |", "|---|---|---|---|---|---|"]
    M = max(rev["missed_in_a_cavity"], 1)
    for k, lab in (("model", "the list"), ("first stage", "first stage alone")):
        r = rev["lists"][k]
        o.append(f"| {lab} | {r['placed']:,} | {r['found']:,} | {100 * r['found'] / M:.1f} | {r['found_at_equal_number']:,} | {100 * r['found_at_equal_number'] / M:.1f} |")
    for k, lab in (("random order", "the same p >= 0.5 points in a random order"), ("random points", "random cavity points")):
        rr = [rev["lists"][f"{k} {j + 1}"] for j in range(N_DRAWS)]
        f = lambda key: rng_txt([r[key] for r in rr], "{:,}")  # noqa: E731
        g = lambda key: rng_txt([100 * r[key] / M for r in rr])  # noqa: E731
        o.append(f"| {lab} ({N_DRAWS} draws) | {f('placed')} | {f('found')} | {g('found')} | {f('found_at_equal_number')} | {g('found_at_equal_number')} |")
    o += ["", "## Written down before the run", "",
          "Six expectations were committed before anything was run on these two structures, each with its measure. With three draws a list no better than its floor lies above all three 1 time in 4, "
          "so the sizes carry the result, not the words.", "",
          f"1. The new waters' share on a {R} water is above every draw of random new cavity points: **{E['P1']['word']}** ({E['P1']['x']:.1f}% against {rng_txt(E['P1']['others'])}%).",
          f"2. It is above every random-order list of the same points: **{E['P2']['word']}** ({E['P2']['x']:.1f}% against {rng_txt(E['P2']['others'])}%).",
          f"3. It falls from tier A to D: **{E['P3']['word']}** ({', '.join(f'{v:.1f}%' for v in E['P3']['values'])}). By chance 1 in 24.",
          f"4. It falls from a water in another structure, to a peak in the own map, to no evidence: **{E['P4']['word']}** ({', '.join(f'{v:.1f}%' for v in E['P4']['values'])}). By chance 1 in 6.",
          f"5. The waters with no evidence alone are above every draw of random new cavity points: **{E['P5']['word']}** ({E['P5']['x']:.1f}% against {rng_txt(E['P5']['others'])}%).",
          f"6. The list finds more of the waters {T}'s model lacks than each random-order list and each set of random points: **{E['P6']['word']}** ({E['P6']['x']:,} against at most {best:,}). "
          f"At equal number placed, a reading not written down beforehand: {E['P6']['word_at_equal_number']} ({E['P6']['x_eq']:,} against at most {max(E['P6']['others_eq']):,}).", "",
          "## How to read it", "",
          f"- **{share(rows['model|new']):.1f}% is the share seen in {R}, not the share that is real.** {R}'s water model is incomplete as well, so a new water it does not show is not thereby wrong. "
          f"A water that was built at 2.4 A is nearly always in {R} ({share(rows['deposited internal waters']):.1f}%); how often {R} shows a water that was too weak to build at 2.4 A is not known. "
          f"No rate on this page is a bound in either direction.",
          f"- **One pair of structures, in different states.** {rows['model|new']['n'] - rows['model|new']['comparable']:,} of the {rows['model|new']['n']:,} new waters cannot be compared "
          f"({rows['model|new']['n'] - rows['model|new']['fitted']:,} because the surroundings do not fit, {rows['model|new']['fitted'] - rows['model|new']['comparable']:,} because an atom of {R} takes the place); nothing is said about them. "
          f"That is {lost(rows['model|new']):.1f}% of them, against {rng_txt([lost(t) for t in draws(J, 'random points')])}% of the random new cavity points. "
          f"A water that {R} has and {T} lacks may also be there in {R}'s state only; the two cases cannot be told apart here.",
          f"- **The carry.** The median fit rmsd of the comparable new waters is {J['fit']['rmsd_median_new_waters']} A. A deposited water of {T} carried to {R} and back lands "
          f"{J['fit']['there_and_back']['median']} A from where it started (median; 95% within {J['fit']['there_and_back']['p95']} A). The error of the carry lowers every row alike, the ceiling included.",
          f"- **Chains.** {J['chains']['pairs_target_to_ref']} chain pairs; {J['chains']['identical_residues_pct']}% of the {J['chains']['c_alpha_paired']:,} paired residues are identical.",
          f"- **Nothing was tuned on these numbers.** The list, its tiers and the fit settings are those published before {R} was read."]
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


def verify(folder, J):
    """what differs between the results folder and the counts J made again from the inputs ([] = nothing)"""
    bad = []
    F = json.load(open(os.path.join(folder, "missed.json")))
    F.pop("inputs_sha256", None)
    G = json.loads(json.dumps(J))
    for k in G:
        if F.get(k) != G[k]:
            bad.append(f"missed.json: {k}")
    if open(os.path.join(folder, "missed.md")).read() != render(G):
        bad.append("missed.md is not the page these counts give")
    return bad


def cmd_check(a):
    D = load(a)
    J = compute(a, D)
    A, B, L = D["A"], D["B"], D["L"]
    n, fails = 0, 0

    def say(ok, text):
        nonlocal n, fails
        n += 1
        fails += not ok
        print(f"{n:2d} [{'ok' if ok else 'FAIL'}] {text}", flush=True)

    bad = rows_differ(D)
    say(not bad, f"the list used is the published list of {a.target}, row for row ({len(D['rows']):,} waters: positions, ranks, scores, classes), the points with p >= 0.5 are the second stage's, "
        f"and the waters of the structure file are those stored with the cavity grid" + ("" if not bad else ": " + "; ".join(bad)))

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

    # the real pair
    ch = J["chains"]
    say(bool(ch["same_pairs_both_ways"] and ch["identical_residues_pct"] > 99.0 and ch["pairs_target_to_ref"] >= 0.9 * min(len(A["chains"]), len(B["chains"]))),
        f"chains: {ch['pairs_target_to_ref']} pairs out of {len(A['chains'])} chains of {a.target} and {len(B['chains'])} of {a.ref_name}, the same pairs in both directions, "
        f"{ch['identical_residues_pct']}% of {ch['c_alpha_paired']:,} paired residues identical (one species)")
    tb = J["fit"]["there_and_back"]
    say(bool(tb["median"] < 0.1 and tb["p95"] < 0.5), f"there and back: {tb['n']:,} deposited waters of {a.target} carried to {a.ref_name} and back land {tb['median']} A from their start (median; 95% within {tb['p95']} A, largest {tb['max']} A)")

    # the tallies
    T = list(J["rows"].values()) + list(J["tiers"].values()) + list(J["evidence"].values()) + [t for x in J["cross"].values() for t in x.values()]
    adds = all(t["on"] + t["beside"] + t["none"] == t["comparable"] <= t["fitted"] <= t["n"] for t in T)
    lists = M5.outside_lists(L, J["seed"])
    parts = all(sum(J["rows"][f"{k}|{o}"]["n"] for o in OWN) == len(i) for k, i in lists.items())
    F5 = ("n", "comparable", "on", "beside", "none")
    tiers_add = all(sum(J[key][x][f] for x in J[key]) == J["rows"]["model|new"][f] for key in ("tiers", "evidence") for f in F5)
    tiers_add &= all(sum(J["cross"][t][e][f] for e in EVID) == J["tiers"][t][f] for t in PR.TIERS for f in F5) and all(sum(J["cross"][t][e][f] for t in PR.TIERS) == J["evidence"][e][f] for e in EVID for f in F5)
    say(bool(adds and parts and tiers_add), "tallies: on + beside + none = comparable <= fitted <= n in every row; the three classes of each list add up to the list; the tiers and the evidence classes each add up to the new waters, "
        "and the cells of the tier-by-evidence table add up to both")
    xyz, wat = L["xyz"], D["water"]
    spaced = all(len(i) < 2 or float(cKDTree(xyz[i]).query(xyz[i], k=2)[0][:, 1].min()) >= MIN_SEP - 1e-9 for i in lists.values())
    in_pool = all(np.isin(lists[f"random order {j + 1}"], L["pool"]).all() for j in range(N_DRAWS))
    new_ok = True
    for k, i in lists.items():
        dw = cKDTree(wat).query(xyz[i])[0]
        new_ok &= int((dw > MIN_SEP).sum()) == J["rows"][f"{k}|new"]["n"]
    same_n = all(len(lists[f"random points {j + 1}"]) == len(lists["model"]) for j in range(N_DRAWS))
    say(bool(spaced and in_pool and new_ok and same_n and np.array_equal(lists["model"], L["idx"])),
        "the lists: every list is 2.4 A apart; the random-order lists hold points with p >= 0.5 only; the random point sets are as long as the list; the rows called new hold the points more than 2.4 A from every deposited water, counted again")

    # one row counted by hand, without tally()
    i = lists["model"]
    dw = cKDTree(wat).query(xyz[i])[0]
    newp = xyz[i][dw > MIN_SEP]
    m_ab, _ = X.match_chains(A, B)
    ok, d, _, out, fitted = X.carry(A, B, m_ab, newp)
    by_hand = {"n": len(newp), "comparable": int(ok.sum()), "on": int(sum(1 for o, x in zip(ok, d) if o and x <= MATCH_R)), "none": int(sum(1 for o, x in zip(ok, d) if o and x > MIN_SEP))}
    d2 = cKDTree(B["water"]).query(out[ok])[0]
    say(bool(all(J["rows"]["model|new"][k] == v for k, v in by_hand.items()) and int((d2 <= MATCH_R).sum()) == by_hand["on"]),
        f"the headline row counted again without the tally function, the distances to {a.ref_name}'s waters taken again from the carried positions: {by_hand['on']:,} of {by_hand['comparable']:,} comparable new waters on a water")
    # the reverse count by hand
    m_ba, _ = X.match_chains(B, A)
    okr, dr, _, outr, fr = X.carry(B, A, m_ba, B["water"])
    grid = cKDTree(xyz)
    tw = np.array([x for x, o, dd in zip(outr, okr, dr) if o and dd > MIN_SEP and grid.query(x)[0] <= X.G_INT]).reshape(-1, 3)
    hand = int(sum(1 for x in tw if np.linalg.norm(xyz[i] - x, axis=1).min() <= MATCH_R))
    d_tw = cKDTree(wat).query(tw)[0] if len(tw) else np.zeros(0)
    say(bool(len(tw) == J["reverse"]["missed_in_a_cavity"] and hand == J["reverse"]["lists"]["model"]["found"] and (d_tw > MIN_SEP).all()),
        f"the other way round by hand: {len(tw):,} waters of {a.ref_name} in a cavity of {a.target} more than 2.4 A from each of its waters (distances taken again), {hand:,} with a placed water within 1 A")

    # words
    cases = [(M5.verdict(5.0, [4.0, 4.9, 3.0]), "holds"), (M5.verdict(5.0, [4.0, 5.0, 3.0]), "does not hold"), (M5.verdict(5.0, [4.0, 6.0, 3.0]), "does not hold"),
             (falls([4, 3, 2, 1]), "holds"), (falls([4, 3, 3, 1]), "does not hold"), (falls([4, 2, 3, 1]), "does not hold"), (falls([1, 2]), "does not hold")]
    t0 = {"n": 10, "fitted": 9, "comparable": 8, "on": 2, "beside": 1, "none": 5}
    c0 = {"ok": np.array([1, 1, 1, 0, 1], bool), "fitted": np.array([1, 1, 1, 1, 1], bool), "d": np.array([1.0, 1.0001, 2.4, 0.1, 2.4001])}
    mk = lambda on, comp=100: {"n": comp, "fitted": comp, "comparable": comp, "on": on, "beside": 0, "none": comp - on}  # noqa: E731
    Jt = {"tiers": {"A": mk(50), "B": mk(10), "C": mk(9), "D": mk(0, 0)}, "rows": {f"random points {j + 1}|new": mk(x) for j, x in enumerate((10, 11, 12))}}
    say(bool(all(x == y for x, y in cases) and share(t0) == 25.0 and share(t0, "none") == 62.5 and lost(t0) == 20.0
             and tally(c0) == {"n": 5, "fitted": 5, "comparable": 4, "on": 1, "beside": 2, "none": 1} and list(own_class(np.array([1.0, 1.0001, 2.4, 2.4001]))) == [0, 1, 1, 2]
             and tiers_under(Jt, "random points") == ["C"] and [names(v) for v in ([], ["D"], ["C", "D"], ["B", "C", "D"])] == ["none", "tier D", "tiers C and D", "tiers B, C and D"]
             and rng_txt([7.04, 6.96]) == "7.0" and rng_txt([7.04, 7.06]) == "7.0-7.1"),
        "words and counts [made-up cases]: above every draw (a tie and one draw above both fail), falls strictly (a tie and a rise fail), a share of the comparable points, the limits at 1 A and 2.4 A, "
        "a tier below every draw of a floor (a tie with the lowest draw and an empty tier are not below), a range that prints as one number is printed once")
    Jm = json.loads(json.dumps(J))
    Jm["rows"]["model|new"] = dict(Jm["rows"]["model|new"], on=1, beside=0, none=Jm["rows"]["model|new"]["comparable"] - 1)
    low = lead_sentence(Jm, expectations(Jm))
    Jm["rows"]["model|new"] = dict(Jm["rows"]["model|new"], on=Jm["rows"]["model|new"]["comparable"], beside=0, none=0)
    high = lead_sentence(Jm, expectations(Jm))
    fl = sorted(share(t) for k in FLOORS for t in draws(J, k))
    mid = int(round((fl[0] + fl[-1]) / 200 * J["rows"]["model|new"]["comparable"]))
    Jm["rows"]["model|new"] = dict(Jm["rows"]["model|new"], on=mid, beside=0, none=J["rows"]["model|new"]["comparable"] - mid)
    between = lead_sentence(Jm, expectations(Jm))
    say(bool("fewer than" in low and "more than of" in high and "within the range" in between and fl[0] < fl[-1]),
        "the lead sentence follows the numbers [the new waters' count made up]: one water found reads fewer than the floors, all found reads more, a count between the lowest and the highest floor reads within their range")

    folder_ok = os.path.exists(os.path.join(a.out, "missed.json"))
    if folder_ok:
        bad = verify(a.out, J)
        stale = json.load(open(os.path.join(a.out, "missed.json"))).get("inputs_sha256") != inputs_sha(a)
        say(not bad and not stale, f"{a.out}: every count and the page come out again from the inputs" + ("" if not bad else ": " + "; ".join(bad)) + (" (the inputs on file are not the ones of the page)" if stale else ""))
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
                               ("the reverse count of one random-order list changed by 1", lambda F: F["reverse"]["lists"]["random order 2"].__setitem__("found", F["reverse"]["lists"]["random order 2"]["found"] + 1))):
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
        # the reference's waters moved: the result has to depend on where they are
        Js = compute(a, D, ref_shift=(0.0, 0.0, 3.0))
        s0, s1 = share(J["rows"]["model|new"]), share(Js["rows"]["model|new"])
        c0, c1 = share(J["rows"]["deposited internal waters"]), share(Js["rows"]["deposited internal waters"])
        broken(f"{a.ref_name}'s waters moved by 3 A: the ceiling falls from {c0:.1f}% to {c1:.1f}% and the new waters from {s0:.1f}% to {s1:.1f}%",
               ["the counts differ"] if (c1 < 0.5 * c0 and Js["rows"] != J["rows"]) else [])
        Jw = compute(a, D, swap=True)
        broken(f"the atom pairing of the other direction used for the carry: {Jw['rows']['deposited internal waters']['comparable']:,} deposited internal waters comparable "
               f"(with the right pairing {J['rows']['deposited internal waters']['comparable']:,})",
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
