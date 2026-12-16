"""Are the Complex I "false" waters real?  A cross-structure check.

A placed water of one Complex I structure is carried into each of the other four by fitting its local protein
environment (matched chains, C-alpha atoms within 12 A), and is "found" there when a modelled water lies within
1 A. Two anchors say how to read the rate:
  own waters     the structure's internal crystal waters: what a real, ordered water scores
  random points  random cavity points: what chance scores
Points are split by their distance to the nearest water of their own structure:
  on a water  <= 1 A      beside a water  1 - 2.4 A (a displaced copy of it)      isolated  > 2.4 A
Only isolated points can show a water that the deposited model lacks.

  python3 scripts/xstruct.py selfcheck      # fit, alignment, chain matching, reference tally
  python3 scripts/xstruct.py run            # -> results_xstruct/xstruct.json, xstruct.md
  python3 scripts/xstruct.py plot           # -> results_xstruct/xstruct.png
"""
import argparse
import json
import os
import sys
import zlib
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
from evaluate import MATCH_R  # noqa: E402
from followup import MIN_SEP, ens_p, greedy, load_part, place, tally  # noqa: E402
from train import CI_IDS  # noqa: E402

R_ENV = 12.0      # C-alpha atoms within this distance of a point make its environment
W_SIGMA = 8.0     # fit weight of a C-alpha atom falls off with its distance to the point
FIT_CUT = 2.0     # pairs further apart than this after the fit are dropped and the fit repeated
MIN_PAIRS = 10    # pairs that must survive
MIN_COVER = 0.5   # ... and their share of the point's C-alpha atoms
MAX_RMSD = 1.5
CLASH = 2.0       # a carried point this close to a non-water atom has no room for a water there
NEAR = (MATCH_R, 1.5)  # "found" radii: the project's 1 A, and 1.5 A beside it
MIN_ID, MIN_ALIGNED, MIN_LEN = 0.20, 0.5, 30
SPLITS = {"ci_out": "trained on X-ray proteins only", "ci_loso": "leave-one-structure-out"}
P_BINS = [(0.0, 0.05), (0.05, 0.2), (0.2, 0.5), (0.5, 0.9), (0.9, 0.99), (0.99, 0.999), (0.999, 1.01)]
CLEAN_PAIRS = [("7R44", "8OM1"), ("6YJ4", "7O71")]  # bovine in mouse (both mammals); the two Y. lipolytica structures
SPECIES = {"8OM1": "mouse, 2.39 Å", "7R44": "bovine, 2.40 Å", "7O71": "Y. lipolytica, 2.40 Å",
           "6YJ4": "Y. lipolytica, 2.70 Å", "7ZMB": "C. thermophilum, 2.75 Å"}


# ----------------------------------------------------------------------------- structures
def load_structure(pid, ci_dir):
    s = C.read_structure(os.path.join(ci_dir, f"{pid}.pdb"))
    lines = s["lines"]
    key = np.array([ln[17:27] for ln in lines])  # residue name, chain, number
    backbone = {}
    for k, nm in zip(key, s["fullname"]):
        if nm in ("N", "C"):
            backbone.setdefault(k, set()).add(nm)
    is_ca = (s["fullname"] == "CA") & (s["el"] == "C") & ~s["is_water"]  # element C: not a calcium ion
    idx = np.array([i for i in np.flatnonzero(is_ca) if len(backbone.get(key[i], ())) == 2])  # amino acids only
    chain = np.array([lines[i][21] for i in idx])
    res = np.array([s["res"][i] if s["res"][i] in C.STANDARD else "UNK" for i in idx])
    chains = {}
    for k, ch in enumerate(chain):  # file order = sequence order
        chains.setdefault(ch, []).append(k)
    return {"pid": pid, "ca": s["xyz"][idx], "ca_res": res,
            "chains": {ch: np.array(v) for ch, v in chains.items()},
            "heavy": s["xyz"][~s["is_water"]], "water": s["xyz"][s["water_O"]]}


def kabsch(P, Q, w):
    """rotation R and shift t minimising sum w |R p + t - q|^2"""
    w = w / w.sum()
    pc, qc = w @ P, w @ Q
    U, _, Vt = np.linalg.svd((P - pc).T @ (w[:, None] * (Q - qc)))
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def robust_fit(P, Q, w, cut, rounds=3):
    keep = np.ones(len(P), bool)
    for _ in range(rounds):
        R, t = kabsch(P[keep], Q[keep], w[keep])
        dev = np.linalg.norm(P @ R.T + t - Q, axis=1)
        new = dev <= cut
        if new.sum() < 3 or (new == keep).all():
            keep = new
            break
        keep = new
    if keep.sum() < 3:
        return None
    R, t = kabsch(P[keep], Q[keep], w[keep])
    dev = np.linalg.norm(P[keep] @ R.T + t - Q[keep], axis=1)
    return R, t, keep, float(np.sqrt((w[keep] * dev ** 2).sum() / w[keep].sum()))


# ----------------------------------------------------------------------------- chain matching
def align_pairs(ra, rb, scoring):
    """index pairs (i in a, j in b) of the aligned residues, and the share that are identical"""
    import gemmi
    r = gemmi.align_string_sequences(list(ra), list(rb), [], scoring)
    i = j = 0
    pairs, num = [], ""
    for ch in r.cigar_str():
        if ch.isdigit():
            num += ch
            continue
        n, num = int(num), ""
        if ch == "M":
            pairs += [(i + k, j + k) for k in range(n)]
            i, j = i + n, j + n
        elif ch == "I":  # residues of a with no partner
            i += n
        else:            # "D": residues of b with no partner
            j += n
    pairs = np.array(pairs, int).reshape(-1, 2)
    ident = float((ra[pairs[:, 0]] == rb[pairs[:, 1]]).mean()) if len(pairs) else 0.0
    return pairs, ident, r.score


def match_chains(A, B):
    """for every C-alpha atom of A the index of its partner in B (or -1), and the chain pairs used.
    Homologous chains by sequence; where a chain has several homologues (the two acyl carrier proteins)
    the one that sits in the same place of the complex is taken."""
    import gemmi
    scoring = gemmi.AlignmentScoring("b")  # BLOSUM62
    cand = {}
    for a, ia in A["chains"].items():
        for b, ib in B["chains"].items():
            la, lb = len(ia), len(ib)
            if min(la, lb) < MIN_LEN or min(la, lb) / max(la, lb) < 0.5:
                continue
            pairs, ident, score = align_pairs(A["ca_res"][ia], B["ca_res"][ib], scoring)
            if ident >= MIN_ID and len(pairs) >= MIN_ALIGNED * min(la, lb):
                cand.setdefault(a, []).append((score, b, np.c_[ia[pairs[:, 0]], ib[pairs[:, 1]]]))
    best_b = {}
    for a, lst in cand.items():
        for score, b, _ in lst:
            if b not in best_b or score > best_b[b][0]:
                best_b[b] = (score, a)
    first = [max(lst, key=lambda x: x[0]) for a, lst in cand.items() if best_b[max(lst, key=lambda x: x[0])[1]][1] == a]
    pr = np.concatenate([x[2] for x in first])  # mutual best pairs -> whole-complex fit
    fit = robust_fit(A["ca"][pr[:, 0]], B["ca"][pr[:, 1]], np.ones(len(pr)), cut=6.0)
    R, t = fit[0], fit[1]
    chosen = {}
    for a, lst in cand.items():
        dev = [(float(np.median(np.linalg.norm(A["ca"][p[:, 0]] @ R.T + t - B["ca"][p[:, 1]], axis=1))), b, p) for _, b, p in lst]
        d, b, p = min(dev, key=lambda x: x[0])
        if d <= 8.0 and (b not in chosen or d < chosen[b][0]):
            chosen[b] = (d, a, p)
    m = np.full(len(A["ca"]), -1)
    for b, (d, a, p) in chosen.items():
        m[p[:, 0]] = p[:, 1]
    return m, {a: b for b, (d, a, p) in chosen.items()}


# ----------------------------------------------------------------------------- carrying points across
def carry(A, B, m, pts, tree_a=None):
    """each point of A carried into B. Returns ok (environment fits and the site has room), distance to the
    nearest modelled water of B, fit rmsd, and the carried coordinates."""
    tree_a = tree_a or cKDTree(A["ca"])
    out = np.full((len(pts), 3), np.nan)
    rmsd = np.full(len(pts), np.nan)
    for k, nb in enumerate(tree_a.query_ball_point(pts, R_ENV)):
        nb = np.asarray(nb, int)
        has = nb[m[nb] >= 0]
        if len(has) < MIN_PAIRS:
            continue
        P, Q = A["ca"][has], B["ca"][m[has]]
        w = np.exp(-(np.linalg.norm(P - pts[k], axis=1) / W_SIGMA) ** 2)
        fit = robust_fit(P, Q, w, FIT_CUT)
        if fit is None:
            continue
        R, t, keep, r = fit
        if keep.sum() < MIN_PAIRS or keep.sum() < MIN_COVER * len(nb) or r > MAX_RMSD:
            continue
        out[k], rmsd[k] = R @ pts[k] + t, r
    fitted = ~np.isnan(rmsd)
    d_wat = np.full(len(pts), np.inf)
    room = np.zeros(len(pts), bool)
    if fitted.any():
        d_wat[fitted] = cKDTree(B["water"]).query(out[fitted])[0]
        room[fitted] = cKDTree(B["heavy"]).query(out[fitted])[0] >= CLASH
    return fitted & room, d_wat, rmsd, out, fitted


class Complexes:
    def __init__(self, ci_dir, ids=CI_IDS):
        self.S = {p: load_structure(p, ci_dir) for p in ids}
        self.tree = {p: cKDTree(s["ca"]) for p, s in self.S.items()}
        self.map, self.chain_map = {}, {}
        for a in ids:
            for b in ids:
                if a != b:
                    self.map[(a, b)], self.chain_map[(a, b)] = match_chains(self.S[a], self.S[b])

    def found(self, a, pts):
        """per other structure: comparable there, distance to its nearest water"""
        res = {}
        for b in self.S:
            if b != a:
                ok, dw, _, _, _ = carry(self.S[a], self.S[b], self.map[(a, b)], pts, self.tree[a])
                res[b] = (ok, dw)
        return res


# ----------------------------------------------------------------------------- point sets
def klass(dw_own):
    """0 on a water, 1 beside a water, 2 isolated (by distance to the nearest water of the own structure)"""
    return np.where(dw_own <= MATCH_R, 0, np.where(dw_own <= MIN_SEP, 1, 2))


def spaced_sample(xyz, idx, n, rng):
    """up to n of the points idx, in random order, at least 2.4 A apart (as placed waters are)"""
    if len(idx) == 0:
        return idx
    idx = rng.permutation(idx)[: 6 * n]
    return greedy(xyz, idx, MIN_SEP)[:n]


def rate(found, r):
    """found: {b: (ok, dw)} for one point set. Per point: found within r in at least one structure, among
    points comparable in at least one. Per pair: the same per (point, structure) pair."""
    ok = np.array([v[0] for v in found.values()])
    hit = np.array([v[0] & (v[1] <= r) for v in found.values()])
    comp = ok.any(0)
    return {"n": int(ok.shape[1]), "comparable": int(comp.sum()), "found": int(hit.any(0)[comp].sum()),
            "pairs": int(ok.sum()), "pairs_found": int(hit.sum())}


def pct(d, per="point"):
    a, b = (d["found"], d["comparable"]) if per == "point" else (d["pairs_found"], d["pairs"])
    return 100.0 * a / b if b else float("nan")


def add(*ds):
    return {k: sum(d[k] for d in ds) for k in ds[0]}


def real_share(f, t, n):
    """share of a point set that behaves like real waters, placing its rate between chance (n) and own waters (t)"""
    return (f - n) / (t - n) if t > n else float("nan")


# ----------------------------------------------------------------------------- run
def cmd_run(a):
    global R_ENV, MAX_RMSD
    R_ENV, MAX_RMSD = a.r_env, a.max_rmsd
    X = Complexes(a.ci_dir)
    ns = SimpleNamespace(runs=a.base_runs, cache=a.cache, features=a.features)
    out = {"settings": {"R_ENV": R_ENV, "MIN_PAIRS": MIN_PAIRS, "MAX_RMSD": MAX_RMSD, "CLASH": CLASH, "radii": NEAR,
                        "tag": a.tag, "arch": a.arch},
           "chains_matched": {f"{x}>{y}": len(v) for (x, y), v in X.chain_map.items()}, "splits": {}}
    own, rnd = {}, {}
    cand = {}
    for pid in CI_IDS:  # sets that do not depend on the model
        c = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
        cand[pid] = {"xyz": c["xyz"].astype(np.float64), "water": c["water_xyz"], "pos": c["pos_xyz"]}
        cand[pid]["dw"] = cKDTree(c["water_xyz"]).query(cand[pid]["xyz"])[0]
        own[pid] = X.found(pid, cand[pid]["pos"].astype(np.float64))
        rng = np.random.default_rng(zlib.crc32(pid.encode()))
        k = klass(cand[pid]["dw"])
        rnd[pid] = {}
        for name, kk in (("beside", 1), ("isolated", 2)):
            idx = spaced_sample(cand[pid]["xyz"], np.flatnonzero(k == kk), a.n_random, rng)
            rnd[pid][name] = X.found(pid, cand[pid]["xyz"][idx])
        print(pid, "own waters and random points done", flush=True)
    for split in a.splits:
        res = {"label": SPLITS[split], "by_structure": {}, "pairs": {}}
        tl = []
        for c in load_part(ns, a.tag, a.arch, split):
            pid = c["pid"]
            p = ens_p(c["m"])
            acc = place(c, p, nms=MIN_SEP)  # the reference pipeline's placement
            tl.append(tally(c, acc))
            k = klass(cand[pid]["dw"])
            rng = np.random.default_rng(zlib.crc32((pid + split).encode()))
            sets = {"own waters": own[pid], "random, beside a water": rnd[pid]["beside"], "random, isolated": rnd[pid]["isolated"]}
            placed = X.found(pid, c["xyz"][acc])
            sub = lambda F, mask: {b: (ok[mask], dw[mask]) for b, (ok, dw) in F.items()}  # noqa: E731
            ka = k[acc]
            sets["placed, on a water"] = sub(placed, ka == 0)
            sets["placed, beside a water"] = sub(placed, ka == 1)
            sets["placed, isolated"] = sub(placed, ka == 2)
            row = {"n_internal": int(len(c["pos"])), "n_water": int(len(c["water"])), "placed": int(len(acc)),
                   "false": int((ka > 0).sum()), "false_beside": int((ka == 1).sum()), "false_isolated": int((ka == 2).sum()),
                   "sets": {name: {str(r): rate(F, r) for r in NEAR} for name, F in sets.items()}, "by_p": []}
            # isolated points by model probability: unplaced below 0.5, placed above
            unplaced = np.ones(len(p), bool)
            unplaced[acc] = False
            for lo, hi in P_BINS:
                if lo >= 0.5:
                    F = sub(placed, (ka == 2) & (p[acc] >= lo) & (p[acc] < hi))
                else:
                    idx = spaced_sample(c["xyz"], np.flatnonzero(unplaced & (k == 2) & (p >= lo) & (p < hi)), a.n_random, rng)
                    F = X.found(pid, c["xyz"][idx])
                row["by_p"].append({"lo": lo, "hi": min(hi, 1.0), **{str(r): rate(F, r) for r in NEAR}})
            for b in placed:  # per pair of structures
                res["pairs"][f"{pid}>{b}"] = {name: {str(r): rate({b: F[b]}, r) for r in NEAR}
                                               for name, F in sets.items() if name in ("own waters", "random, isolated", "placed, isolated")}
            res["by_structure"][pid] = row
            print(split, pid, "placed", len(acc), "false", row["false"], flush=True)
        n_pos = sum(t["n_pos"] for t in tl)
        res["reference"] = {"recovered_pct": 100.0 * sum(t["rec"] for t in tl) / n_pos, "false_per_100": 100.0 * sum(t["false"] for t in tl) / n_pos}
        summarise(res)
        out["splits"][split] = res
    os.makedirs(a.out, exist_ok=True)
    json.dump(out, open(os.path.join(a.out, f"xstruct{a.suffix}.json"), "w"), indent=1)
    write_md(a, out)


def summarise(res):
    """pooled rates, the share of isolated false waters that behave like real waters, corrected false count"""
    B = res["by_structure"]
    pooled = {name: {r: add(*[B[p]["sets"][name][r] for p in B]) for r in map(str, NEAR)} for name in next(iter(B.values()))["sets"]}
    res["pooled"] = pooled
    res["by_p"] = [{"lo": P_BINS[i][0], "hi": min(P_BINS[i][1], 1.0), **{r: add(*[B[p]["by_p"][i][r] for p in B]) for r in map(str, NEAR)}}
                   for i in range(len(P_BINS))]
    n_pos = sum(B[p]["n_internal"] for p in B)
    est = {}
    for r in map(str, NEAR):
        e = {"by_structure": {}}
        real = 0.0
        for p in B:
            s = B[p]["sets"]
            sh = real_share(pct(s["placed, isolated"][r]), pct(s["own waters"][r]), pct(s["random, isolated"][r]))
            e["by_structure"][p] = sh
            real += B[p]["false_isolated"] * min(max(sh, 0.0), 1.0)
        n_false = sum(B[p]["false"] for p in B)
        e["share"] = real / sum(B[p]["false_isolated"] for p in B)  # weighted by each structure's isolated false waters
        e["clean_pairs"] = {}
        for x, y in CLEAN_PAIRS:
            d = res["pairs"][f"{x}>{y}"]
            e["clean_pairs"][f"{x}>{y}"] = {"own": pct(d["own waters"][r], "pair"), "placed": pct(d["placed, isolated"][r], "pair"),
                                            "random": pct(d["random, isolated"][r], "pair")}
            e["clean_pairs"][f"{x}>{y}"]["share"] = real_share(*[e["clean_pairs"][f"{x}>{y}"][k] for k in ("placed", "own", "random")])
        e["false_per_100"] = 100.0 * n_false / n_pos
        e["isolated_per_100"] = 100.0 * sum(B[p]["false_isolated"] for p in B) / n_pos
        e["beside_per_100"] = 100.0 * sum(B[p]["false_beside"] for p in B) / n_pos
        e["likely_real_per_100"] = 100.0 * real / n_pos
        e["false_per_100_corrected"] = 100.0 * (n_false - real) / n_pos
        est[r] = e
    res["estimate"] = est


def f1(v):
    return "–" if v != v else f"{v:.1f}"


def write_md(a, out):
    L = ["### Are the Complex I \"false\" waters real? A cross-structure check\n",
         f"Reference pipeline (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, {MIN_SEP} Å spacing). "
         f"A point is carried into each of the other four Complex I structures by fitting its Cα environment "
         f"({R_ENV:.0f} Å, at least {MIN_PAIRS} pairs, fit RMSD ≤ {MAX_RMSD} Å) and is *found* when a modelled water lies within "
         f"1 Å there (1.5 Å in brackets). Rates are over points that can be compared in at least one other structure.\n"]
    r1, r2 = map(str, NEAR)
    for split, res in out["splits"].items():
        P, E = res["pooled"], res["estimate"]
        L += [f"\n#### Placements from models {res['label']}\n",
              f"Reference tally: {res['reference']['recovered_pct']:.1f}% recovered; {res['reference']['false_per_100']:.1f} false per 100 internal crystal waters.\n",
              "| Point set | points | comparable | found in another structure, % |", "|---|---|---|---|"]
        for name in ("own waters", "placed, on a water", "placed, beside a water", "placed, isolated", "random, beside a water", "random, isolated"):
            d = P[name]
            L.append(f"| {name} | {d[r1]['n']} | {d[r1]['comparable']} | {pct(d[r1]):.1f} ({pct(d[r2]):.1f}) |")
        L += ["\nBy structure, found within 1 Å, % (points comparable):\n",
              "| Structure | modelled waters | false per 100 (beside + isolated) | own waters | placed, isolated | random, isolated | isolated false waters that behave like real waters |",
              "|---|---|---|---|---|---|---|"]
        for p, row in res["by_structure"].items():
            s = row["sets"]
            L.append(f"| {p} ({SPECIES[p]}) | {row['n_water']} | {100 * row['false'] / row['n_internal']:.0f} "
                     f"({100 * row['false_beside'] / row['n_internal']:.0f} + {100 * row['false_isolated'] / row['n_internal']:.0f}) | "
                     + " | ".join(f"{pct(s[k][r1]):.1f} ({s[k][r1]['comparable']})" for k in ("own waters", "placed, isolated", "random, isolated"))
                     + f" | {100 * E[r1]['by_structure'][p]:.0f}% |")
        L += ["\nIsolated points by model probability (unplaced below 0.5, placed above), found within 1 Å:\n",
              "| p | " + " | ".join(f"{b['lo']:g}–{b['hi']:g}" for b in res["by_p"]) + " |", "|---|" + "---|" * len(res["by_p"]),
              "| found, % | " + " | ".join(f1(pct(b[r1])) for b in res["by_p"]) + " |",
              "| points comparable | " + " | ".join(str(b[r1]["comparable"]) for b in res["by_p"]) + " |"]
        e = E[r1]
        L += [f"\nFalse waters per 100 internal crystal waters: {e['false_per_100']:.0f} = {e['beside_per_100']:.0f} beside a modelled water "
              f"+ {e['isolated_per_100']:.0f} isolated. Of the isolated ones, {100 * e['share']:.0f}% behave like real waters "
              f"(per structure {', '.join(f'{100 * v:.0f}%' for v in e['by_structure'].values())}; "
              f"with the 1.5 Å radius {100 * E[r2]['share']:.0f}%). That is about {e['likely_real_per_100']:.0f} per 100, "
              f"leaving {e['false_per_100_corrected']:.0f} false per 100.\n",
              "The two cleanest pairs (found within 1 Å, %):\n",
              "| Pair | own waters | placed, isolated | random, isolated | isolated false waters that behave like real waters |", "|---|---|---|---|---|"]
        L += [f"| {k.replace('>', ' in ')} | {v['own']:.1f} | {v['placed']:.1f} | {v['random']:.1f} | {100 * v['share']:.0f}% |" for k, v in e["clean_pairs"].items()]
        L += ["",
              "Pairs of structures, found within 1 Å, %: own waters / placed, isolated / random, isolated\n",
              "| from \\ in | " + " | ".join(CI_IDS) + " |", "|---|" + "---|" * len(CI_IDS)]
        for x in CI_IDS:
            cells = []
            for y in CI_IDS:
                d = res["pairs"].get(f"{x}>{y}")
                cells.append("" if d is None else " / ".join(f1(pct(d[k][r1], "pair")) for k in ("own waters", "placed, isolated", "random, isolated")))
            L.append(f"| {x} | " + " | ".join(cells) + " |")
    open(os.path.join(a.out, f"xstruct{a.suffix}.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


# ----------------------------------------------------------------------------- self-check
def cmd_selfcheck(a):
    import gemmi
    rng = np.random.default_rng(0)
    # 1. alignment: three residues inserted in b
    exp = lambda s: np.array(gemmi.expand_one_letter_sequence(s, gemmi.ResidueKind.AA))  # noqa: E731
    pairs, ident, _ = align_pairs(exp("MKTAYIAKQRQISFVKSHFSRQ"), exp("MKTAYIAKQRGGGQISFVKSHFSRQ"), gemmi.AlignmentScoring("b"))
    assert len(pairs) == 22 and ident == 1.0 and (pairs[10:, 1] - pairs[10:, 0] == 3).all() and (pairs[:10, 0] == pairs[:10, 1]).all()
    print("alignment: 22 pairs, the 3 inserted residues skipped")
    # 2. a structure against a rotated, shifted copy of itself: every water must land on its copy
    A = load_structure(a.pid, a.ci_dir)
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    w, x, y, z = q
    R = np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                  [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                  [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])
    t = rng.normal(size=3) * 50
    B = dict(A, ca=A["ca"] @ R.T + t, heavy=A["heavy"] @ R.T + t, water=A["water"] @ R.T + t)
    m, cm = match_chains(A, B)
    assert (m == np.arange(len(m))).all() or (m >= 0).mean() > 0.99, "a copy must map onto itself"
    pts = A["water"][rng.choice(len(A["water"]), min(300, len(A["water"])), replace=False)]
    ok, dw, rmsd, out, fitted = carry(A, B, m, pts)
    err = np.linalg.norm(out[fitted] - (pts[fitted] @ R.T + t), axis=1).max()
    assert err < 1e-6 and dw[fitted].max() < 1e-6 and np.nanmax(rmsd) < 1e-6, (err, dw[fitted].max())
    print(f"rigid copy of {a.pid}: {fitted.sum()} of {len(pts)} waters carried, largest error {err:.1e} Å; {len(cm)} chains matched to themselves")
    # 3. a point with too few partners, or with no room at the other end, is not comparable
    far = A["ca"].max(0) + 40.0
    assert not carry(A, B, m, far[None])[0][0]
    on_atom = A["heavy"][:50]
    assert not carry(A, B, m, on_atom)[0].any(), "a point on a protein atom has no room for a water"
    print("points far from the protein, or on a protein atom, are not comparable")
    # 4. chain matching between structures that name their chains alike
    X = Complexes(a.ci_dir)
    for x, y in (("8OM1", "7R44"), ("7O71", "7ZMB"), ("7O71", "6YJ4")):
        cm = X.chain_map[(x, y)]
        same = sum(k == v for k, v in cm.items())
        cov = (X.map[(x, y)] >= 0).mean()
        print(f"{x} -> {y}: {len(cm)} chains matched ({same} with the same letter), {100 * cov:.0f}% of Cα atoms have a partner")
    assert sum(k == v for k, v in X.chain_map[("8OM1", "7R44")].items()) >= 43
    assert sum(k == v for k, v in X.chain_map[("7O71", "7ZMB")].items()) >= 36
    for x in CI_IDS:
        for y in CI_IDS:
            if x != y:
                back = X.chain_map[(y, x)]
                agree = sum(back.get(v) == k for k, v in X.chain_map[(x, y)].items())
                assert agree >= len(X.chain_map[(x, y)]) - 2, (x, y, agree)
    print("chain matches agree in both directions for all 20 pairs")
    # 5. the tally of the placements reproduces the reference
    ns = SimpleNamespace(runs=a.base_runs, cache=a.cache, features=a.features)
    for split, (rec, fal) in {"ci_out": (63.4, 262), "ci_loso": (66.1, 254)}.items():
        tl = []
        for c in load_part(ns, a.tag, a.arch, split):
            p = ens_p(c["m"])
            tl.append(tally(c, place(c, p, nms=MIN_SEP)))
        n = sum(t["n_pos"] for t in tl)
        r, f = 100 * sum(t["rec"] for t in tl) / n, 100 * sum(t["false"] for t in tl) / n
        assert abs(r - rec) < 0.06 and abs(f - fal) < 0.6, (split, r, f)
        print(f"{split}: {r:.1f}% recovered, {f:.0f} false per 100 (reference {rec}; {fal})")
    print("PASS")


# ----------------------------------------------------------------------------- plot
def cmd_plot(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    out = json.load(open(os.path.join(a.out, "xstruct.json")))
    res = out["splits"][a.splits[0]]
    r1 = str(NEAR[0])
    BLUE, GREY, INK = "#257de0", "#8a8a8a", "#222222"
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.8), gridspec_kw={"width_ratios": [1.1, 1]})
    # left: by structure
    ids = list(res["by_structure"])
    y = np.arange(len(ids))[::-1]
    for name, col, mk in (("own waters", INK, "D"), ("placed, isolated", BLUE, "o"), ("random, isolated", GREY, "s")):
        v = [pct(res["by_structure"][p]["sets"][name][r1]) for p in ids]
        ax[0].scatter(v, y, color=col, marker=mk, s=46, zorder=3, label={"own waters": "the structure's own waters",
                      "placed, isolated": "isolated \"false\" waters", "random, isolated": "random cavity points"}[name])
    for yy, p in zip(y, ids):
        s = res["by_structure"][p]["sets"]
        ax[0].plot([pct(s["random, isolated"][r1]), pct(s["own waters"][r1])], [yy, yy], color="#d0d0d0", lw=2, zorder=1)
    ax[0].set_yticks(y, [f"{p}\n{SPECIES[p]}" for p in ids])
    ax[0].set_xlabel("found as a modelled water in another Complex I structure, %")
    ax[0].set_xlim(0, 100)
    ax[0].legend(frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, fontsize=9, handletextpad=0.2, columnspacing=1.2)
    # right: by model probability
    b = res["by_p"]
    x = np.arange(len(b))
    v = [pct(k[r1]) for k in b]
    ax[1].bar(x, v, color=[GREY if k["lo"] < 0.5 else BLUE for k in b], width=0.7)
    for xi, vi in zip(x, v):
        ax[1].text(xi, vi + 1.2, f"{vi:.0f}", ha="center", fontsize=9)
    own = pct(res["pooled"]["own waters"][r1])
    ax[1].axhline(own, color=INK, lw=1, ls="--")
    ax[1].text(len(b) - 0.5, own + 1.5, f"own waters {own:.0f}%", ha="right", fontsize=9)
    ax[1].set_xticks(x, [f"{k['lo']:g}–{k['hi']:g}" for k in b], fontsize=8)
    ax[1].set_xlabel("model probability of the isolated point\n(grey: not placed, blue: placed as a water)")
    ax[1].set_ylabel("found in another structure, %")
    ax[1].set_ylim(0, max(100, own + 10))
    e = res["estimate"][r1]
    fig.suptitle(f"Complex I: {100 * e['share']:.0f}% of isolated \"false\" waters behave like real waters "
                 f"(found elsewhere {pct(res['pooled']['placed, isolated'][r1]):.0f}% of the time; real waters {own:.0f}%, random points "
                 f"{pct(res['pooled']['random, isolated'][r1]):.0f}%)", x=0.01, ha="left", fontsize=11.5)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(a.out, "xstruct.png"), dpi=170)
    print("wrote", os.path.join(a.out, "xstruct.png"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["selfcheck", "run", "plot"])
    ap.add_argument("--ci-dir", default="../../wang-py/dowsernn/test_data", help="folder with the 5 Complex I PDB files")
    ap.add_argument("--base-runs", default="data/runs")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--tag", default="shellhn", help="score tag of the pipeline whose placed waters are checked")
    ap.add_argument("--arch", default="h4")
    ap.add_argument("--splits", nargs="*", default=list(SPLITS))
    ap.add_argument("--n-random", type=int, default=2000, help="random / unplaced points sampled per structure and class")
    ap.add_argument("--pid", default="6YJ4", help="selfcheck: structure for the rigid-copy test")
    ap.add_argument("--r-env", type=float, default=R_ENV, help="radius of the Cα environment that is fitted")
    ap.add_argument("--max-rmsd", type=float, default=MAX_RMSD, help="largest fit RMSD for a point to be comparable")
    ap.add_argument("--suffix", default="", help="run: name suffix of the output files (sensitivity runs)")
    ap.add_argument("--out", default="results_xstruct")
    a = ap.parse_args()
    {"selfcheck": cmd_selfcheck, "run": cmd_run, "plot": cmd_plot}[a.cmd](a)
