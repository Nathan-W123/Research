#!/usr/bin/env python3
"""Ranked water list for the five Complex I structures, placed in the second-stage order.

Same first-stage models, candidate points, 2.4 A spacing and evidence tests as waterlist.py. What changes is the order
in which the p >= 0.5 points are walked: q x p instead of p, where q is the second stage of position.py (the share of
"this point is within 1 A of a crystal water"), averaged over five refits (`position.py ensemble`).

  score   q x p. It orders the placement and ranks the list. It is not a probability.
  tier    a band of the score. The cut-offs are set so that each tier holds as many waters as the probability band of
          the same letter holds in the reference-order list (results_waters), counted over the five structures. No
          modelled water of Complex I is used to set them.
  evidence, other columns: as waterlist.py.

  python3 scripts/waterlist2.py run     # -> <out>/complex1_waters.csv, <structure>_waters.pdb, waters.md, waters.json
  python3 scripts/waterlist2.py check   # the reference order through this code against results_waters and results_map;
                                        # the new files against each other, the stored scores and the deposited models
"""
import argparse
import csv
import json
import os
import sys
import textwrap
import zlib
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import mapcheck as MC  # noqa: E402
import position as PO  # noqa: E402
import waterlist as WL  # noqa: E402
import xstruct as XS  # noqa: E402
from evaluate import MATCH_R  # noqa: E402
from followup import MIN_SEP, ens_p, greedy, load_part, place, tally  # noqa: E402
from train import CI_IDS  # noqa: E402

CHAIN, B_CODE, EV = WL.CHAIN, WL.B_CODE, list(WL.B_CODE)
FIELDS = WL.FIELDS[:4] + ["q", "score"] + WL.FIELDS[4:]
OTHER = EV[1:3]  # the two classes of new waters that another structure models
N_RANDOM = 3  # random-order lists: the same p >= 0.5 points and spacing rule, walked in a random order
RANK_EDGES = [1000, 3000, 5000, 8000, 11000, 13000]  # pooled rank bins for "where in the list did it change"
LATE = ("f2", "f3", "f4")  # X-ray folds not used to choose the second stage


def ns(a):
    return SimpleNamespace(runs=a.base_runs, cache=a.cache, features=a.features)


class Site:
    """one structure: its candidate points, deposited model, map, and the pool behind the matched chance level"""

    def __init__(self, a, X, c):
        self.pid = pid = c["pid"]
        self.c, self.X = c, X
        cand = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
        self.xyz, self.water = cand["xyz"].astype(np.float64), cand["water_xyz"].astype(np.float64)
        self.pos = cand["pos_xyz"].astype(np.float64)
        self.n_internal, self.n_water = int(len(self.pos)), int(len(self.water))
        self.p = ens_p(c["m"])
        s = C.read_structure(os.path.join(a.ci_dir, f"{pid}.pdb"))
        clash = {ln[21] for ln in s["lines"]} & set(CHAIN.values())
        if clash:
            raise ValueError(f"{pid}: the deposited model already uses chain {sorted(clash)}")
        self.hl = [ln for ln, w in zip(s["lines"], s["is_water"]) if not w]
        self.wl = [ln for ln, w in zip(s["lines"], s["water_O"]) if w]
        self.heavy, self.wxyz = s["xyz"][~s["is_water"]], s["xyz"][s["water_O"]]
        self.polar = np.isin(s["el"][~s["is_water"]], ["N", "O"])
        self.d = MC.Density(pid, X.S[pid], self.xyz, self.water, a.maps)
        # isolated cavity points with their distance to the nearest atom: the pool of mapcheck.py, same draw
        iso = np.flatnonzero(XS.klass(cKDTree(self.water).query(self.xyz)[0]) == 2)
        px = self.xyz[np.random.default_rng(zlib.crc32((pid + "pool").encode())).choice(iso, min(MC.N_POOL, len(iso)), replace=False)]
        self.pool_dist, self.pool_h = self.d.tree_heavy.query(px)[0], self.d.best(px, True, MATCH_R)

    def rows(self, acc, score, p, q, h_min):
        """one record per placed water, ranked by score (ties keep the placement order); tier is filled in later"""
        xa = self.xyz[acc]
        dw = cKDTree(self.water).query(xa)[0]
        ka = XS.klass(dw)
        found = self.X.found(self.pid, xa)
        others = [" ".join(b for b, (ok, dd) in found.items() if ok[i] and dd[i] <= MATCH_R) for i in range(len(xa))]
        h = np.where(ka == 0, self.d.best(xa, False), self.d.best(xa, True))
        da, ia = cKDTree(self.heavy).query(xa)
        dwf, iw = cKDTree(self.wxyz).query(xa)
        npol = [len(j) for j in cKDTree(self.heavy[self.polar]).query_ball_point(xa, WL.R_POLAR)]
        dist_map = self.d.tree_heavy.query(xa)[0]  # distance behind the matched chance level, as mapcheck.py
        out = []
        for rank, i in enumerate(np.lexsort((np.arange(len(acc)), -score.astype(np.float64))), 1):
            out.append({"structure": self.pid, "rank": rank, "tier": "", "p": f"{p[acc[i]]:.6f}", "q": f"{q[i]:.6f}", "score": f"{score[i]:.6f}",
                        "x": f"{xa[i, 0]:.3f}", "y": f"{xa[i, 1]:.3f}", "z": f"{xa[i, 2]:.3f}",
                        "evidence": WL.evidence(ka[i], others[i], h[i] >= h_min), "dist_own_water": f"{dw[i]:.2f}",
                        "own_water": WL.label(self.wl[iw[i]]) if dwf[i] <= MIN_SEP else "", "other_structures": others[i],
                        "density_peak": int(h[i] >= h_min), "peak_height": f"{h[i]:.2f}" if h[i] >= 0 else "",
                        "nearest_residue": WL.label(self.hl[ia[i]]), "dist_nearest_atom": f"{da[i]:.2f}", "n_polar_3.5": npol[i],
                        "_score": float(score[i]), "_point": int(acc[i]), "_dist_map": float(dist_map[i])})
        return out

    def chance(self, rr):
        """density-peak rate of the pool re-weighted to these new waters' distance from the protein (%), and their number"""
        if not rr:
            return None, 0
        ct = MC.cells(np.array([r["_dist_map"] for r in rr]), np.array([int(r["density_peak"]) for r in rr]))
        return 100.0 * MC.matched_rate(ct, MC.cells(self.pool_dist, self.pool_h >= self.h_min)), len(rr)


def second_order(c, p, pool, q):
    """the reference's placement rule with the p >= 0.5 points walked in the order q x p -> points, score, q"""
    s = q * p[pool]
    k = np.argsort(-s, kind="stable")
    acc = greedy(c["xyz"], pool[k], MIN_SEP) if len(pool) else pool
    at = {int(j): i for i, j in enumerate(pool)}
    ii = np.array([at[int(j)] for j in acc], int)
    return acc, s[ii], q[ii]


def cutoffs(scores, sizes):
    """score at the ranks that close tiers A, B and C when the pooled waters are sorted by score"""
    s = np.sort(np.asarray(scores))[::-1]
    return [float(s[n - 1]) for n in np.cumsum(sizes)[:3]]


def tier_of(s, cut):
    return "ABCD"[int(sum(s < t for t in cut))]


def build(a, order, sites=None):
    """rows of every structure for one order: 'p' = the reference list (tiers = probability bands), 'stage2' = the new one"""
    h_min = json.load(open(os.path.join(a.map_results, "mapcheck.json")))["settings"]["H_MIN"]
    ens = PO.stored(SimpleNamespace(store=a.store), f"ens_{a.split}") if order == "stage2" else None
    if sites is None:
        X = XS.Complexes(a.ci_dir)
        sites = {c["pid"]: Site(a, X, c) for c in load_part(ns(a), a.tag, a.arch, a.split)}
    rows, tl = [], {}
    for S in sites.values():
        c = S.c
        S.h_min = h_min
        p = S.p
        if order == "p":
            acc = place(c, p, nms=MIN_SEP)
            score, q = p[acc].astype(np.float64), np.ones(len(acc))
        else:
            pool, qm = ens[c["pid"]]
            assert np.array_equal(pool, np.flatnonzero(p >= 0.5))
            acc, score, q = second_order(c, p, pool, qm)
        rows += S.rows(acc, score, p, q, h_min)
        tl[c["pid"]] = tally(c, acc)
        print(order, c["pid"], "placed", len(acc), flush=True)
    return sites, rows, tl, h_min


def by_tier(sites, rows, chance_pid=None):
    """evidence tally and flag rates of the new waters per tier, with both chance levels. chance_pid: other-structure
    rate of random isolated cavity points per structure; it runs from 1.5 to 7.7%, so it is weighted to where the new waters are."""
    out = {}
    for name in list("ABCD") + ["All"]:
        rr = [r for r in rows if name == "All" or r["tier"] == name]
        new = [r for r in rr if r["evidence"].startswith("new")]
        ch = [S.chance([r for r in new if r["structure"] == pid]) for pid, S in sites.items()]
        n_ch = sum(n for c, n in ch if c is not None)
        no = [r for r in new if not r["other_structures"]]
        out[name] = {**WL.tally(rr), "new": len(new), "new_other": sum(bool(r["other_structures"]) for r in new),
                     "new_peak": sum(int(r["density_peak"]) for r in new), "chance_matched": sum(c * n for c, n in ch if c is not None) / n_ch if n_ch else None,
                     "new_no_other": len(no), "new_no_other_peak": sum(int(r["density_peak"]) for r in no),
                     "new_flagged": sum(bool(r["other_structures"]) or int(r["density_peak"]) for r in new),
                     "chance_other_weighted": sum(chance_pid[r["structure"]] for r in new) / max(len(new), 1) if chance_pid else None}
    return out


def pooled(rows):
    return sorted(rows, key=lambda r: -r["_score"])  # stable: ties keep the structure order


def rank_bins(rows):
    rr = pooled(rows)
    return [{"from": lo + 1, "to": min(hi, len(rr)), **WL.tally(rr[lo:hi])} for lo, hi in zip([0] + RANK_EDGES, RANK_EDGES + [len(rr)]) if lo < len(rr)]


def random_lists(sites, h_min):
    """The same p >= 0.5 points and the same 2.4 A rule, walked in a random order. This is what the first stage gives
    before any ordering: the level an order has to beat, for the flags and for 'the same water is placed again'."""
    out = []
    for j in range(N_RANDOM):
        rows, tl, pts = [], {}, {}
        for pid, S in sites.items():
            pool = np.flatnonzero(S.p >= 0.5)
            acc = greedy(S.c["xyz"], pool[np.random.default_rng(zlib.crc32(f"{pid}random{j}".encode())).permutation(len(pool))], MIN_SEP)
            rows += S.rows(acc, -np.arange(len(acc), dtype=float), S.p, np.ones(len(acc)), h_min)
            tl[pid], pts[pid] = tally(S.c, acc), acc
        new = [r for r in rows if r["evidence"].startswith("new")]
        out.append({"tally": total(tl), "evidence": WL.tally(rows), "new": len(new), "new_other": sum(bool(r["other_structures"]) for r in new),
                    "new_peak": sum(int(r["density_peak"]) for r in new), "points": pts})
        print("random order", j, "placed", len(rows), flush=True)
    return out


def shared(sites, rows, others):
    """others: name -> {structure: placed points of another list}. Share of this list's waters, per tier, that sit on a
    point of the other list, and that have one within 1 A."""
    out = {}
    for name, pts_o in others.items():
        same, near, n = ({t: 0 for t in "ABCD"} for _ in range(3))
        for pid, S in sites.items():
            rr = [r for r in rows if r["structure"] == pid]
            pts, tr = np.array([r["_point"] for r in rr]), np.array([r["tier"] for r in rr])
            hit, d = np.isin(pts, pts_o[pid]), cKDTree(S.xyz[pts_o[pid]]).query(S.xyz[pts])[0]
            for t in "ABCD":
                n[t] += int((tr == t).sum())
                same[t] += int(hit[tr == t].sum())
                near[t] += int((d[tr == t] <= MATCH_R).sum())
        tot = sum(n.values())
        out[name] = {**{t: {"n": n[t], "same_point_pct": 100.0 * same[t] / max(n[t], 1), "within_1A_pct": 100.0 * near[t] / max(n[t], 1)} for t in "ABCD"},
                     "All": {"n": tot, "same_point_pct": 100.0 * sum(same.values()) / tot, "within_1A_pct": 100.0 * sum(near.values()) / tot}}
    return out


def gained_lost(sites, ref, rows):
    """internal modelled waters recovered by one list and not the other"""
    out = {}
    for pid, S in sites.items():
        a, b = (cKDTree(S.xyz[[r["_point"] for r in rr if r["structure"] == pid]]).query(S.pos)[0] <= MATCH_R for rr in (ref, rows))
        out[pid] = {"gained": int((b & ~a).sum()), "lost": int((a & ~b).sum()), "both": int((a & b).sum())}
    out["All"] = {k: sum(v[k] for v in out.values()) for k in ("gained", "lost", "both")}
    return out


def xray_reading(a, cut):
    """The bands on the X-ray folds, where the crystal waters are near complete: % of placed waters within 1 A of one.
    Reference order by probability band. Second-stage order two ways: by rank bands of the score that hold as many
    waters as the probability bands hold on the same proteins (equal size, the fair comparison), and by the score
    cut-offs of the Complex I list (what a score value means on X-ray proteins). All folds, and folds f2-f4 alone."""
    ens = PO.stored(SimpleNamespace(store=a.store), "ens_xray_cv")
    P = {"p": [], "stage2": []}
    for c in load_part(ns(a), a.tag, a.arch, "xray_cv"):
        p = ens_p(c["m"])
        tree = cKDTree(c["water"])
        acc = place(c, p, nms=MIN_SEP)
        acc2, s2, _ = second_order(c, p, *ens[c["pid"]])
        for o, pts, sc in (("p", acc, p[acc]), ("stage2", acc2, s2)):
            if len(pts):
                P[o].append(np.c_[sc, tree.query(c["xyz"][pts])[0] <= MATCH_R, np.full(len(pts), c["fold"] in LATE)])
    P = {o: np.vstack(v) for o, v in P.items()}
    share = lambda hit, band: {"placed": [int((band == i).sum()) for i in range(4)],  # noqa: E731
                               "on_a_crystal_water_pct": [100.0 * float(hit[band == i].mean()) if (band == i).any() else None for i in range(4)],
                               "all_pct": 100.0 * float(hit.mean())}
    out = {}
    for name, late in (("all folds", False), ("folds f2-f4", True)):
        ref, st = (v[v[:, 2] == 1] if late else v for v in (P["p"], P["stage2"]))
        b_ref = np.array(["ABCD".index(WL.tier_of(v)) for v in ref[:, 0]])
        st = st[np.argsort(-st[:, 0], kind="stable")]
        edges = np.cumsum([int((b_ref == i).sum()) for i in range(3)])
        out[name] = {"p": share(ref[:, 1], b_ref), "stage2_equal_size": share(st[:, 1], np.searchsorted(edges, np.arange(len(st)), side="right")),
                     "stage2_cutoffs": share(st[:, 1], np.array(["ABCD".index(tier_of(v, cut)) for v in st[:, 0]]))}
    return out


def other_lists(a, sites, ref, rnd):
    """the lists this one is compared with: point indices per structure"""
    st = SimpleNamespace(store=a.store)
    per, per2, mean2 = PO.stored_seeds(st, f"ens_{a.split}"), PO.stored_seeds(st, f"ens2_{a.split}"), PO.stored(st, f"ens2_{a.split}")
    out = {"reference-order list": {pid: np.array([r["_point"] for r in ref if r["structure"] == pid]) for pid in sites},
           "average of five other refits": {pid: second_order(S.c, S.p, *mean2[pid])[0] for pid, S in sites.items()}}
    for name, src in (("refit in the average", per), ("independent single refit", per2)):
        for j in range(next(iter(src.values()))[1].shape[0]):
            out[f"{name} {j}"] = {pid: second_order(S.c, S.p, src[pid][0], src[pid][1][j])[0] for pid, S in sites.items()}
    for j, r in enumerate(rnd):
        out[f"random order {j}"] = r["points"]
    return out


def total(tl):
    n = sum(t["n_pos"] for t in tl.values())
    return {"placed": sum(t["placed"] for t in tl.values()), "recovered_pct": 100.0 * sum(t["rec"] for t in tl.values()) / n,
            "false_per_100": 100.0 * sum(t["false"] for t in tl.values()) / n, "n_internal": n}


def cmd_run(a):
    os.makedirs(a.out, exist_ok=True)
    sites, ref, tl_ref, h_min = build(a, "p")
    for r in ref:
        r["tier"] = WL.tier_of(float(r["_score"]))
    _, rows, tl, _ = build(a, "stage2", sites)
    sizes = [sum(r["tier"] == t for r in ref) for t in "ABCD"]
    cut = cutoffs([r["_score"] for r in rows], sizes)
    for r in rows:
        r["tier"] = tier_of(r["_score"], cut)
    for pid in sites:
        write_pdb(os.path.join(a.out, f"{pid}_waters.pdb"), pid, [r for r in rows if r["structure"] == pid], a, cut)
    with open(os.path.join(a.out, "complex1_waters.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    mc = json.load(open(os.path.join(a.map_results, "mapcheck.json")))
    er = MC.add(*[mc["fixed"][p]["evidence, random isolated"] for p in sites])
    ch = {p: 100.0 * (e["elsewhere_only"] + e["both"]) / e["n"] for p, e in ((p, mc["fixed"][p]["evidence, random isolated"]) for p in sites)}
    rnd = random_lists(sites, h_min)
    ens = PO.stored(SimpleNamespace(store=a.store), f"ens_{a.split}")
    tl_q = {pid: tally(S.c, second_order(S.c, np.ones(len(S.p)), *ens[pid])[0]) for pid, S in sites.items()}  # the order q alone
    pr, pn = pooled(ref), pooled(rows)
    both = (("reference order", ref), ("second-stage order", rows))
    out = {"settings": {"tag": a.tag, "arch": a.arch, "split": a.split, "label": XS.SPLITS[a.split], "H_MIN": h_min, "score_cutoffs": dict(zip("ABC", cut)),
                        "tier_sizes_reference_list": dict(zip("ABCD", sizes)), "refits": json.load(open(os.path.join(a.position_results, "ensemble.json")))["seeds"]},
           "chance_other_structure_pct": 100.0 * (er["elsewhere_only"] + er["both"]) / er["n"], "chance_other_structure_by_structure_pct": ch,
           "structures": {pid: {"placed": sum(r["structure"] == pid for r in rows), "placed_reference": sum(r["structure"] == pid for r in ref),
                                "modelled_internal": S.n_internal, "modelled_all": S.n_water} for pid, S in sites.items()},
           "tally_deposited": {"reference order": total(tl_ref), "second-stage order": total(tl), "order q alone": total(tl_q)},
           "by_structure_tally": {"reference order": tl_ref, "second-stage order": tl},
           "by_tier": {"reference order": by_tier(sites, ref, ch), "second-stage order": by_tier(sites, rows, ch)},
           # tier D of the new list holds more waters than tier D of the reference list: its first part of equal size, and the rest
           "tier_D_equal_size": WL.tally(pn[sum(sizes[:3]):sum(sizes)]), "beyond_reference_size": WL.tally(pn[sum(sizes):]),
           "rank_bins": {"reference order": rank_bins(ref), "second-stage order": rank_bins(rows)},
           "by_structure": {o: {pid: {**WL.tally([r for r in rr if r["structure"] == pid]),
                                      "other_AB": sum(r["structure"] == pid and r["evidence"] in OTHER and r["tier"] in "AB" for r in rr),
                                      "other_AB_peak": sum(r["structure"] == pid and r["evidence"] == EV[1] and r["tier"] in "AB" for r in rr),
                                      "tier_A": WL.tally([r for r in rr if r["structure"] == pid and r["tier"] == "A"])} for pid in sites} for o, rr in both},
           "median_dist_own": {o: float(np.median([float(r["dist_own_water"]) for r in rr if r["evidence"] == "own model"])) for o, rr in both},
           "gained_lost": gained_lost(sites, ref, rows),
           "random_order": [{k: v for k, v in r.items() if k != "points"} for r in rnd],
           "xray_reading": xray_reading(a, cut), "shared": shared(sites, rows, other_lists(a, sites, ref, rnd))}
    json.dump(out, open(os.path.join(a.out, "waters.json"), "w"), indent=1)
    write_md(a, out)


def write_pdb(path, pid, rows, a, cut):
    bands = [f"{CHAIN['A']} = tier A (score {cut[0]:.4f} or more)", f"{CHAIN['B']} = tier B ({cut[1]:.4f}-{cut[0]:.4f})",
             f"{CHAIN['C']} = tier C ({cut[2]:.4f}-{cut[1]:.4f})", f"{CHAIN['D']} = tier D (below {cut[2]:.4f})"]
    notes = [f"Waters placed in {pid} by the DowserPy water-site network (models {XS.SPLITS[a.split]}), in the order of the second-stage score "
             "q x p (scripts/position.py, mean of five refits). Same coordinate frame as the deposited model.",
             "Positions are points of the 0.5 A search grid, not refined coordinates.",
             "Chain = confidence tier, a band of the score: " + ", ".join(bands) + ". These letters are unused in the deposited model.",
             "Residue number = rank by score within the structure. Occupancy = score to two decimals (not a probability); use the rank to order waters within a tier.",
             "B-factor = evidence: " + "; ".join(f"{v:.0f} {k}" for k, v in B_CODE.items()) + "."]
    L = ["REMARK   " + ln for note in notes for ln in textwrap.wrap(note, 70)]
    for n, r in enumerate(rows, 1):
        L.append("HETATM%5d  O   HOH %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f           O" % (
            n, CHAIN[r["tier"]], r["rank"], float(r["x"]), float(r["y"]), float(r["z"]), min(float(r["score"]), 1.0), B_CODE[r["evidence"]]))
    L.append("END")
    open(path, "w").write("\n".join(L) + "\n")


def write_md(a, out):
    R, N = "reference order", "second-stage order"
    T, cut, sz = out["by_tier"], out["settings"]["score_cutoffs"], out["settings"]["tier_sizes_reference_list"]
    td, ids, B = out["tally_deposited"], list(out["structures"]), out["by_structure"]
    rnd, sh, gl = out["random_order"], out["shared"], out["gained_lost"]
    band = {"A": f"≥ {cut['A']:.4f}", "B": f"{cut['B']:.4f}–{cut['A']:.4f}", "C": f"{cut['C']:.4f}–{cut['B']:.4f}", "D": f"< {cut['C']:.4f}", "All": "all"}
    pband = {"A": "0.999–1", "B": "0.99–0.999", "C": "0.9–0.99", "D": "0.5–0.9", "All": "≥ 0.5"}
    oth = lambda t: t[EV[1]] + t[EV[2]]  # noqa: E731
    new_of = lambda t: t[EV[1]] + t[EV[2]] + t[EV[3]] + t[EV[5]]  # noqa: E731
    pc = lambda x, n: f"{100 * x / max(n, 1):.0f}"  # noqa: E731
    f1 = lambda x, n: f"{100 * x / max(n, 1):.1f}"  # noqa: E731
    mean = lambda v: sum(v) / len(v)  # noqa: E731

    def rng(v, d=1):
        return f"{min(v):.{d}f}–{max(v):.{d}f}" if f"{min(v):.{d}f}" != f"{max(v):.{d}f}" else f"{min(v):.{d}f}"

    def over(prefix, t, k):  # range over the lists whose name starts with prefix
        return rng([v[t][k] for name, v in sh.items() if name.startswith(prefix)])

    rt, re = [r["tally"] for r in rnd], [r["evidence"] for r in rnd]
    ro, rp = [100 * r["new_other"] / r["new"] for r in rnd], [100 * r["new_peak"] / r["new"] for r in rnd]
    n_ind = sum(name.startswith("independent single refit") for name in sh)
    L = ["### Ranked water list for the five Complex I structures, second-stage order", "",
         f"Same models as the reference-order list in `results_waters` (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing, models {out['settings']['label']}). "
         f"The p ≥ 0.5 points are walked in the order q × p, where q is the second stage of `position.py` averaged over {len(out['settings']['refits'])} refits. "
         "`complex1_waters.csv` holds every placed water; `<structure>_waters.pdb` holds the same waters in the frame of the deposited model "
         "(chain = tier, residue number = rank, occupancy = score, B-factor = evidence code). Positions are points of the 0.5 Å search grid.", "",
         "Score = q × p. It ranks the waters; it is not a probability. Tiers are bands of the score whose cut-offs give each tier as many waters as the probability band of the same letter "
         f"holds in the reference-order list ({sz['A']}, {sz['B']}, {sz['C']}; the rest are tier D). No modelled water of Complex I is used to set them.", "",
         "Evidence: own model = a modelled water of the same structure within 1 Å; beside = one 1–2.4 Å away; new = none within 2.4 Å, "
         "with a modelled water within 1 Å in another structure, a density peak within 1 Å in the own map, both, or neither.", "",
         f"Random order = the same p ≥ 0.5 points and the same 2.4 Å rule, walked in a random order ({len(rnd)} draws). It is what the first stage gives before any ordering, "
         "so it is the level an order has to beat.", "",
         "**1. The lists, number of waters:**", "",
         f"| | Random order (mean of {len(rnd)} draws) | Reference order (p) | Second-stage order (q × p) |", "|---|---|---|---|",
         f"| placed | {mean([r['placed'] for r in rt]):.0f} | {T[R]['All']['n']} | {T[N]['All']['n']} |",
         f"| internal modelled waters recovered ({td[R]['n_internal']}), % | {rng([r['recovered_pct'] for r in rt])} | {td[R]['recovered_pct']:.1f} | {td[N]['recovered_pct']:.1f} |",
         f"| placed with no modelled water within 1 Å, per 100 internal modelled waters | {rng([r['false_per_100'] for r in rt], 0)} | {td[R]['false_per_100']:.0f} | {td[N]['false_per_100']:.0f} |",
         f"| own model | {mean([e['own model'] for e in re]):.0f} | {T[R]['All']['own model']} | {T[N]['All']['own model']} |",
         f"| beside a modelled water | {mean([e[EV[4]] for e in re]):.0f} | {T[R]['All'][EV[4]]} | {T[N]['All'][EV[4]]} |",
         f"| new (no modelled water within 2.4 Å) | {mean([r['new'] for r in rnd]):.0f} | {T[R]['All']['new']} | {T[N]['All']['new']} |",
         f"| new: water in another structure | {mean([r['new_other'] for r in rnd]):.0f} | {T[R]['All']['new_other']} | {T[N]['All']['new_other']} |",
         f"| ... of those in tier A or B | | {sum(oth(T[R][t]) for t in 'AB')} | {sum(oth(T[N][t]) for t in 'AB')} |",
         f"| new: density peak only | {mean([e[EV[3]] for e in re]):.0f} | {T[R]['All'][EV[3]]} | {T[N]['All'][EV[3]]} |",
         f"| new: no support | {mean([e[EV[5]] for e in re]):.0f} | {T[R]['All'][EV[5]]} | {T[N]['All'][EV[5]]} |", "",
         f"- The order q alone, without p: {td['order q alone']['recovered_pct']:.1f}% recovered; {td['order q alone']['false_per_100']:.0f} per 100.",
         f"- Recovered by the second-stage order and not by the reference order: {gl['All']['gained']} internal modelled waters. The other way: {gl['All']['lost']} "
         f"({100 * gl['All']['lost'] / (gl['All']['lost'] + gl['All']['both']):.0f}% of those the reference order recovers).",
         f"- {sh['reference-order list']['All']['same_point_pct']:.0f}% of the waters of the new list sit on a grid point the reference-order list also places and "
         f"{sh['reference-order list']['All']['within_1A_pct']:.0f}% lie within 1 Å of one. A random order shares {over('random order', 'All', 'same_point_pct')}% and {over('random order', 'All', 'within_1A_pct')}% (table 6).", "",
         "**2. By tier, % of the tier's waters (reference order → second-stage order; tiers A to C hold the same number of waters in both lists):**", "",
         "| Tier | score | p band of the reference list | placed | own model | new: water in another structure | new: density peak only | beside a modelled water | new: no support |", "|---|---|---|---|---|---|---|---|---|"]
    line = lambda name, sc, pb, r, n: (f"| {name} | {sc} | {pb} | {r['n']} → {n['n']} | {pc(r['own model'], r['n'])} → {pc(n['own model'], n['n'])} | {pc(oth(r), r['n'])} → {pc(oth(n), n['n'])} | "  # noqa: E731
                                       f"{pc(r[EV[3]], r['n'])} → {pc(n[EV[3]], n['n'])} | {pc(r[EV[4]], r['n'])} → {pc(n[EV[4]], n['n'])} | {pc(r[EV[5]], r['n'])} → {pc(n[EV[5]], n['n'])} |")
    for t in "ABCD":
        L.append(line(t, band[t], pband[t], T[R][t], T[N][t]))
    de, dx = out["tier_D_equal_size"], out["beyond_reference_size"]
    L += [line(f"D, its first {de['n']}", "", pband["D"], T[R]["D"], de), line("All", band["All"], pband["All"], T[R]["All"], T[N]["All"]), "",
          f"Tier D of the new list holds {T[N]['D']['n'] - T[R]['D']['n']} more waters than tier D of the reference-order list; the row below it compares equal numbers. "
          f"The {dx['n']} waters of the new list beyond the size of the reference-order list: {pc(dx['own model'], dx['n'])}% own model, {pc(dx[EV[5]], dx['n'])}% without support.", "",
          "By rank, the waters of the five structures pooled and sorted by p (reference order) or by score (second-stage order), %:", "",
          "| Pooled rank | own model | new: no support |", "|---|---|---|"]
    for r, n in zip(out["rank_bins"][R], out["rank_bins"][N]):
        last = r["to"] != n["to"]
        L.append(f"| {r['from']}–{'end' if last else r['to']}" + (f" ({r['n']} → {n['n']} waters)" if last else "") +
                 f" | {pc(r['own model'], r['n'])} → {pc(n['own model'], n['n'])} | {pc(r[EV[5]], r['n'])} → {pc(n[EV[5]], n['n'])} |")
    chs = out["chance_other_structure_by_structure_pct"]
    L += ["", "**3. New waters of the second-stage list: how often each flag appears, %.** In brackets: the reference-order list. Chance = random cavity points with no modelled water within 2.4 Å. "
          f"For another structure it is weighted to the structures the tier's new waters sit in (it runs from {min(chs.values()):.1f}% in {min(chs, key=chs.get)} to {max(chs.values()):.1f}% in {max(chs, key=chs.get)}; "
          f"{out['chance_other_structure_pct']:.1f}% with the structures weighted equally). For a density peak it is re-weighted to these waters' distance from the protein (as results_map).", "",
          "| Tier | new waters | water in another structure | chance | density peak | matched chance | density peak where no other structure has a water |", "|---|---|---|---|---|---|---|"]
    for t in list("ABCD") + ["All"]:
        r, n = T[R][t], T[N][t]
        L.append(f"| {t} | {n['new']} ({r['new']}) | {f1(n['new_other'], n['new'])} ({f1(r['new_other'], r['new'])}) | {n['chance_other_weighted']:.1f} ({r['chance_other_weighted']:.1f}) | "
                 f"{f1(n['new_peak'], n['new'])} ({f1(r['new_peak'], r['new'])}) | {n['chance_matched']:.1f} ({r['chance_matched']:.1f}) | "
                 f"{f1(n['new_no_other_peak'], n['new_no_other'])} ({f1(r['new_no_other_peak'], r['new_no_other'])}) |")
    L.append(f"| Random order | {mean([r['new'] for r in rnd]):.0f} | {rng(ro)} | | {rng(rp)} | | |")
    na = T[N]["All"]
    exp_o = sum(T[N][t]["new"] * T[N][t]["chance_other_weighted"] / 100 for t in "ABCD")
    exp_d = sum(T[N][t]["new"] * T[N][t]["chance_matched"] / 100 for t in "ABCD")
    exp_ab = sum(T[N][t]["new"] * T[N][t]["chance_other_weighted"] / 100 for t in "AB")
    above = lambda t: (100 * T[N][t]["new_other"] / T[N][t]["new"] - mean(ro), 100 * T[N][t]["new_peak"] / T[N][t]["new"] - mean(rp))  # noqa: E731
    L += ["", f"- Against random cavity points: about {exp_o:.0f} other-structure flags are expected by chance among the {na['new']} new waters ({na['new_other']} seen) and {exp_d:.0f} density flags "
          f"({na['new_peak']} seen). So at most about {exp_o + exp_d:.0f} of the {na['new_flagged']} flagged waters ({100 * (exp_o + exp_d) / na['new_flagged']:.0f}%) are what random cavity points would score.",
          f"- Against a random order of the first stage's points ({rng(ro)}% and {rng(rp)}%), in points, other structure / density peak: "
          + "; ".join(f"{t} {above(t)[0]:+.0f} / {above(t)[1]:+.0f}" for t in list("ABCD") + ["All"]) +
          ". A tier at or below zero is no better supported than an unranked water of the first stage. The order sorts the supported new waters to the top; it does not add many.",
          f"- Of the {sum(oth(T[N][t]) for t in 'AB')} tier A or B waters with a water in another structure, about {exp_ab:.0f} are expected from random cavity points. "
          "A site that two structures lack and a third models is listed once in each of the two.", "",
          "**4. By structure, number of waters (second-stage order; in brackets the reference order):**", "",
          "| Structure | modelled waters (internal) | placed | own model | new: water in another structure | of those in tier A or B | ... and with a density peak | new: density peak only | beside a modelled water | new: no support |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    both = lambda f: f"{f(N)} ({f(R)})"  # noqa: E731
    for pid in ids + ["All"]:
        g = lambda o, k: sum(B[o][p][k] for p in ids) if pid == "All" else B[o][pid][k]  # noqa: E731
        stt = out["structures"]
        mod = (sum(stt[p]["modelled_all"] for p in ids), sum(stt[p]["modelled_internal"] for p in ids)) if pid == "All" else (stt[pid]["modelled_all"], stt[pid]["modelled_internal"])
        L.append(f"| {pid} | {mod[0]} ({mod[1]}) | " + " | ".join(both(f) for f in (
            lambda o: g(o, "n"), lambda o: g(o, "own model"), lambda o: g(o, EV[1]) + g(o, EV[2]), lambda o: g(o, "other_AB"), lambda o: g(o, "other_AB_peak"),
            lambda o: g(o, EV[3]), lambda o: g(o, EV[4]), lambda o: g(o, EV[5]))) + " |")
    tl = out["by_structure_tally"]
    L += ["", "Reference order → second-stage order:", "",
          "| Structure | internal modelled waters recovered, % | recovered by the new list only | by the reference-order list only | placed with no modelled water within 1 Å | tier A waters | tier A: own model, % | tier A new waters: water in another structure, % |",
          "|---|---|---|---|---|---|---|---|"]
    for p in ids:
        ar, an = B[R][p]["tier_A"], B[N][p]["tier_A"]
        L.append(f"| {p} | {100 * tl[R][p]['rec'] / tl[R][p]['n_pos']:.1f} → {100 * tl[N][p]['rec'] / tl[N][p]['n_pos']:.1f} | {gl[p]['gained']} | {gl[p]['lost']} | {tl[R][p]['false']} → {tl[N][p]['false']} | "
                 f"{ar['n']} → {an['n']} | {pc(ar['own model'], ar['n'])} → {pc(an['own model'], an['n'])} | {pc(oth(ar), new_of(ar))} → {pc(oth(an), new_of(an))} |")
    xr, xa = out["xray_reading"]["folds f2-f4"], out["xray_reading"]["all folds"]
    L += ["", "**5. What a tier means where the crystal waters are near complete.** X-ray folds f2–f4 (not used to choose the second stage; each protein scored by models that did not see it): "
          "% of placed waters within 1 Å of a crystal water. The second-stage bands are rank bands of the score that hold as many waters as the probability bands hold on the same proteins.", "",
          "| Tier | waters | reference order (probability band): on a crystal water, % | second-stage order (rank band of equal size): on a crystal water, % |", "|---|---|---|---|"]
    for i, t in enumerate("ABCD"):
        L.append(f"| {t} | {xr['p']['placed'][i]} | {xr['p']['on_a_crystal_water_pct'][i]:.1f} | {xr['stage2_equal_size']['on_a_crystal_water_pct'][i]:.1f} |")
    cu, nA = xr["stage2_cutoffs"], T[N]["A"]["n"] / T[N]["All"]["n"]
    L += [f"| All | {sum(xr['p']['placed'])} → {sum(xr['stage2_equal_size']['placed'])} | {xr['p']['all_pct']:.1f} | {xr['stage2_equal_size']['all_pct']:.1f} |", "",
          f"- All five folds (f0–f1 were used to choose the second stage): " + "; ".join(f"{t} {xa['p']['on_a_crystal_water_pct'][i]:.1f} → {xa['stage2_equal_size']['on_a_crystal_water_pct'][i]:.1f}" for i, t in enumerate("ABCD")) + ".",
          f"- A score value does not mean the same on the two sets. The tier A cut-off of the Complex I list ({cut['A']:.4f}) takes in {100 * cu['placed'][0] / sum(cu['placed']):.0f}% of the placed waters "
          f"of these X-ray proteins ({cu['on_a_crystal_water_pct'][0]:.1f}% of them on a crystal water) and {100 * nA:.0f}% on Complex I.",
          "- Complex I has more false waters than the X-ray proteins at every score, so these shares are a reading of the bands, not the share to expect on Complex I.", "",
          "**6. How much the list depends on the fit.** Share of the list's waters that another list also places, at the same grid point and within 1 Å, %. "
          f"Independent single refit = one of {n_ind} refits that are not part of the average (range). Random order: range of {len(rnd)} draws.", "",
          "| Tier | waters | independent single refit: same point | within 1 Å | average of five other refits: same point | within 1 Å | reference-order list: same point | within 1 Å | random order: same point | within 1 Å |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for t in list("ABCD") + ["All"]:
        o5, rl = sh["average of five other refits"][t], sh["reference-order list"][t]
        L.append(f"| {t} | {o5['n']} | {over('independent single refit', t, 'same_point_pct')} | {over('independent single refit', t, 'within_1A_pct')} | {o5['same_point_pct']:.1f} | {o5['within_1A_pct']:.1f} | "
                 f"{rl['same_point_pct']:.1f} | {rl['within_1A_pct']:.1f} | {over('random order', t, 'same_point_pct')} | {over('random order', t, 'within_1A_pct')} |")
    L += ["", f"The five refits inside the average each share {over('refit in the average', 'All', 'same_point_pct')}% of the grid points ({over('refit in the average', 'All', 'within_1A_pct')}% within 1 Å); "
          "they are part of the average, so that is not an independent comparison.", "",
          "Column notes:", "",
          f"- `x y z`: a point of the 0.5 Å search grid, not a refined position. Placed waters on a modelled water lie a median {out['median_dist_own'][N]:.2f} Å from it "
          f"({out['median_dist_own'][R]:.2f} Å in the reference-order list).",
          "- `p`: Model B's probability at the point; `q`: the second stage's score for 'within 1 Å of a crystal water', mean of the refits; `score` = q × p. `tier` is set from the unrounded score.",
          "- `own_water`: the modelled water of the same structure within 2.4 Å (own model and beside rows).",
          "- `density_peak` is the flag (height ≥ " + f"{out['settings']['H_MIN']:g}" + "). `peak_height` is the highest peak within 1 Å, also when it is below the threshold; 0 = empty cavity, 1 = local protein density, not capped at 1.",
          "- `n_polar_3.5`: N and O atoms of the model within 3.5 Å; waters are not counted.",
          "- `nearest_residue` can be a lipid, detergent or cofactor.", ""]
    path = os.path.join(a.out, "waters.md")
    open(path, "w").write("\n".join(L))
    print("\n".join(L))
    print("wrote", path)


def cmd_check(a):
    import gemmi
    ok = True

    def say(name, good, detail=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{'ok  ' if good else 'FAIL'} {name}{': ' + detail if detail else ''}", flush=True)

    # 1. the reference order through this code: the reviewed list and the reviewed chance levels
    sites, ref, tl_ref, h_min = build(a, "p")
    for r in ref:
        r["tier"] = WL.tier_of(float(r["_score"]))
    old = list(csv.DictReader(open(os.path.join(a.reference_list, "complex1_waters.csv"))))
    same = len(old) == len(ref) and all(all(str(r[k]) == o[k] for k in WL.FIELDS) for r, o in zip(ref, old))
    say("order p through this code equals results_waters/complex1_waters.csv row for row", same, f"{len(ref)} rows, {len(WL.FIELDS)} columns")
    mc = json.load(open(os.path.join(a.map_results, "mapcheck.json")))
    bp = {name: d for (lo, hi), d in zip(XS.P_BINS, MC.by_p_pooled(mc["splits"][a.split]["by_structure"], list(sites))) for name, tlo, _ in WL.TIERS if abs(lo - tlo) < 1e-9}
    T = by_tier(sites, ref)
    diff = max(abs(T[t]["chance_matched"] - bp[t]["chance_matched"]) for t in "ABCD")
    say("matched chance per probability band equals results_map", diff < 1e-9, f"largest difference {diff:.1e}")
    # 2. the new files
    out = json.load(open(os.path.join(a.out, "waters.json")))
    cut = [out["settings"]["score_cutoffs"][t] for t in "ABC"]
    rows = list(csv.DictReader(open(os.path.join(a.out, "complex1_waters.csv"))))
    by = {pid: [r for r in rows if r["structure"] == pid] for pid in CI_IDS}
    ens = PO.stored(SimpleNamespace(store=a.store), f"ens_{a.split}")
    per = PO.stored_seeds(SimpleNamespace(store=a.store), f"ens_{a.split}")
    one = PO.stored(SimpleNamespace(store=a.store), f"position_{a.split}")
    d0 = max(float(np.abs(per[p][1][0] - one[p][1]).max()) if np.array_equal(per[p][0], one[p][0]) else 9.0 for p in CI_IDS)
    say("refit 0 of the average is the single fit stored by `position.py run`", d0 < 1e-6, f"largest difference in q {d0:.1e}")
    sizes = [sum(r["tier"] == t for r in ref) for t in "ABCD"]
    got = [sum(r["tier"] == t for r in rows) for t in "ABCD"]
    by_score = np.sort(np.array([float(r["score"]) for r in rows]))[::-1]
    recut = [float(by_score[n - 1]) for n in np.cumsum(sizes)[:3]]
    say("tiers A to C hold as many waters as in the reference list, and the cut-offs in waters.json are the CSV's scores at those ranks",
        got[:3] == sizes[:3] and max(abs(x - y) for x, y in zip(recut, cut)) < 1e-6, f"reference {sizes}, new {got}, cut-offs {', '.join(f'{v:.4f}' for v in recut)}")
    rec = fal = npos = 0
    for pid in CI_IDS:
        S, rr = sites[pid], by[pid]
        x = np.array([[float(r["x"]), float(r["y"]), float(r["z"])] for r in rr])
        sc = np.array([float(r["score"]) for r in rr])
        # independent placement: one point at a time, highest stored score first, never within 2.4 A of a placed one
        p = ens_p(S.c["m"])
        pool, qm = ens[pid]
        s = qm * p[pool]
        taken, pts = [], []
        tree = cKDTree(S.xyz[pool])
        blocked = np.zeros(len(pool), bool)
        for i in np.argsort(-s, kind="stable"):
            if not blocked[i]:
                pts.append(pool[i])
                taken.append(s[i])
                blocked[tree.query_ball_point(S.xyz[pool[i]], MIN_SEP)] = True
        # every row against the placement: its coordinates are a grid point that was placed, and p, q and score are that point's
        at, q_at = dict(zip((int(j) for j in pts), taken)), dict(zip((int(j) for j in pool), qm))
        dg, ig = cKDTree(S.xyz).query(x)
        replaced = len(pts) == len(rr) == len(set(ig.tolist())) and dg.max() < 1e-3 and all(
            int(i) in at and abs(at[int(i)] - float(r["score"])) < 1e-6 and abs(float(p[i]) - float(r["p"])) < 1e-6 and abs(q_at[int(i)] - float(r["q"])) < 1e-6
            for i, r in zip(ig, rr))
        # tally on the deposited waters, from the coordinates in the file
        cand = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
        pos, wat = cand["pos_xyz"].astype(np.float64), cand["water_xyz"].astype(np.float64)
        rec += int((cKDTree(x).query(pos)[0] <= MATCH_R).sum())
        fal += int((cKDTree(wat).query(x)[0] > MATCH_R).sum())
        npos += len(pos)
        # the PDB file: same atoms, coordinates, tier and rank
        st = gemmi.read_structure(os.path.join(a.out, f"{pid}_waters.pdb"))
        at = [(ch.name, res.seqid.num, res.name, atom) for ch in st[0] for res in ch for atom in res]
        key = {(CHAIN[r["tier"]], int(r["rank"])): i for i, r in enumerate(rr)}
        lines = open(os.path.join(a.out, f"{pid}_waters.pdb")).read().splitlines()
        fmt = all(len(ln) <= 80 for ln in lines) and not ({ln[21] for ln in open(os.path.join(a.ci_dir, f"{pid}.pdb")) if ln.startswith(("ATOM  ", "HETATM"))} & set(CHAIN.values()))
        pdb = len(at) == len(rr) and all(nm == "HOH" and np.abs(np.array(atom.pos.tolist()) - x[key[(ch, num)]]).max() < 1e-3 and
                                         abs(atom.occ - min(sc[key[(ch, num)]], 1.0)) < 0.00501 and
                                         abs(atom.b_iso - B_CODE[rr[key[(ch, num)]]["evidence"]]) < 1e-6 for ch, num, nm, atom in at)
        apart = len(cKDTree(x).query_pairs(MIN_SEP - 1e-3)) == 0
        ranked = all(int(r["rank"]) == i + 1 for i, r in enumerate(rr)) and np.all(np.diff(sc) <= 1e-9) and \
            all(r["tier"] in (tier_of(float(r["score"]) - 5e-7, cut), tier_of(float(r["score"]) + 5e-7, cut)) for r in rr) and \
            all(abs(float(r["q"]) * float(r["p"]) - float(r["score"])) < 2e-6 for r in rr)
        # the deposited model, read independently: class and nearest atom
        dep = gemmi.read_structure(os.path.join(a.ci_dir, f"{pid}.pdb"))
        wat2, prot, lab = [], [], []
        for ch in dep[0]:
            for res in ch:
                for atom in res:
                    if atom.element.name in ("H", "D") or (atom.altloc not in ("\0", "A")):
                        continue
                    if res.name in C.WATER_RES:
                        if atom.element.name == "O":
                            wat2.append(atom.pos.tolist())
                    else:
                        prot.append(atom.pos.tolist())
                        lab.append(f"{ch.name}:{res.name}{res.seqid.num}{res.seqid.icode.strip()}:{atom.name}")
        dw = cKDTree(np.array(wat2)).query(x)[0]
        cls = np.where(dw <= MATCH_R, "own model", np.where(dw <= MIN_SEP, "beside a modelled water", "new"))
        agree = np.mean([r["evidence"].split(":")[0] == c for r, c in zip(rr, cls)])
        da, ia = cKDTree(np.array(prot)).query(x)
        near = np.mean([r["nearest_residue"] == lab[i] for r, i in zip(rr, ia)])
        dist = np.abs(da - np.array([float(r["dist_nearest_atom"]) for r in rr])).max()
        say(f"{pid}: {len(rr)} waters", replaced and pdb and fmt and apart and ranked and agree == 1.0 and near > 0.999 and dist < 0.02,
            f"same waters as a one-at-a-time placement on the stored scores, each row carrying its own point's p, q and score {bool(replaced)}; PDB file matches the CSV {pdb}; lines of 80 characters or fewer and chain letters unused {fmt}; "
            f"none within {MIN_SEP} Å {apart}; ranked by score, tier and q × p consistent {bool(ranked)}; class agrees with the deposited waters read by gemmi {100 * agree:.1f}%; "
            f"nearest residue agrees {100 * near:.1f}% (distance within {dist:.3f} Å)")
    e = json.load(open(os.path.join(a.position_results, "ensemble.json")))["parts"]["Complex I, held out"]["mean_q"]
    say("tally from the file's coordinates equals the averaged order in results_position/ensemble.json",
        abs(100 * rec / npos - e["recovered_pct"]) < 1e-9 and abs(100 * fal / npos - e["false_per_100"]) < 1e-9 and len(rows) == e["placed"],
        f"{100 * rec / npos:.2f}% recovered; {100 * fal / npos:.1f} false per 100; {len(rows)} placed")
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run", "check"])
    ap.add_argument("--ci-dir", default="../../wang-py/dowsernn/test_data", help="folder with the 5 Complex I PDB files")
    ap.add_argument("--maps", default="data/maps")
    ap.add_argument("--map-results", default="results_map", help="folder with mapcheck.json (peak height, chance levels)")
    ap.add_argument("--position-results", default="results_position", help="folder with ensemble.json")
    ap.add_argument("--reference-list", default="results_waters", help="check: the reference-order list written by waterlist.py")
    ap.add_argument("--store", default="data/position", help="second-stage scores written by `position.py ensemble`")
    ap.add_argument("--base-runs", default="data/runs")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--tag", default="shellhn")
    ap.add_argument("--arch", default="h4")
    ap.add_argument("--split", default="ci_out", choices=["ci_out"], help="models trained on X-ray proteins only, as the reference-order list")
    ap.add_argument("--out", default="results_waters_stage2")
    a = ap.parse_args()
    {"run": cmd_run, "check": cmd_check}[a.cmd](a)
