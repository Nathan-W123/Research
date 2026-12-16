"""Are the Complex I "false" waters real?  A cross-structure check.

A placed water of one Complex I structure is carried into each of the other four by fitting its local protein
environment (matched chains, C-alpha atoms within 12 A), and is "found" there when a modelled water lies within
1 A. Two anchors say how to read the rate:
  own waters     the structure's internal crystal waters: what a real, ordered water scores
  random points  random cavity points: what chance scores
Points are split by their distance to the nearest water of their own structure:
  on a water  <= 1 A      beside a water  1 - 2.4 A (a displaced copy of it)      isolated  > 2.4 A
Only isolated points can show a water that the deposited model lacks.

The same fit run the other way gives a fuller reference for each structure: the waters of the other structures
are carried in and added where the structure has no water within 2.4 A. Placed waters are then tallied against
the deposited waters, against those plus the related structure's, and against those plus all four others'.

  python3 scripts/xstruct.py selfcheck      # fit, alignment, chain matching, reference tally
  python3 scripts/xstruct.py run            # -> results_xstruct/xstruct.json, xstruct.md
  python3 scripts/xstruct.py plot           # -> results_xstruct/xstruct.png
  python3 scripts/xstruct.py thresholds     # -> results_xstruct/thresholds.md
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
G_INT = 0.45      # a carried water is internal when a cavity grid point lies this close (the stored label of own waters agrees for 92-96%)
# other structures in the order their waters are added; the first is the related one (both mammals, or the same species)
SOURCES = {"8OM1": ["7R44", "7O71", "7ZMB", "6YJ4"], "7R44": ["8OM1", "7O71", "7ZMB", "6YJ4"], "7O71": ["6YJ4", "7ZMB", "8OM1", "7R44"],
           "6YJ4": ["7O71", "7ZMB", "8OM1", "7R44"], "7ZMB": ["7O71", "6YJ4", "8OM1", "7R44"]}
RELATED = {"8OM1": "7R44", "7R44": "8OM1", "7O71": "6YJ4", "6YJ4": "7O71"}  # 7ZMB has no close relative among the five
REFS = {"deposited": "the structure's deposited waters", "related": "+ waters of the related structure", "all": "+ waters of all four other structures"}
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
            "heavy": s["xyz"][~s["is_water"]], "water": s["xyz"][s["water_O"]],
            "water_b": np.array([float(lines[i][60:66]) for i in np.flatnonzero(s["water_O"])])}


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


# ----------------------------------------------------------------------------- a fuller reference
def added_waters(X, a, cand, sources):
    """waters of `sources` carried into structure a, kept where a has no water (its own, or one already added)
    within 2.4 A. Returns their coordinates and whether each is internal (on a's cavity grid)."""
    ref = [cand["water"].astype(np.float64)]
    for b in sources:
        ok, _, _, out, _ = carry(X.S[b], X.S[a], X.map[(b, a)], X.S[b]["water"], X.tree[b])
        x = out[ok]
        if len(x):
            x = x[cKDTree(np.vstack(ref)).query(x)[0] > MIN_SEP]
        if len(x):
            ref.append(x[greedy(x, np.arange(len(x)), MIN_SEP)])
    add = np.vstack(ref[1:]) if len(ref) > 1 else np.zeros((0, 3))
    internal = cKDTree(cand["xyz"]).query(add)[0] <= G_INT if len(add) else np.zeros(0, bool)
    return add, internal


def tally_ref(xa, ref_all, ref_int):
    """the project's tally against a given reference: recovered = internal reference water with a placed water
    within 1 A; false = placed water with no reference water of any kind within 1 A"""
    dw = cKDTree(ref_all).query(xa)[0]
    dp = cKDTree(xa).query(ref_int)[0]
    return {"placed": int(len(xa)), "false": int((dw > MATCH_R).sum()), "rec": int((dp <= MATCH_R).sum()), "n_int": int(len(ref_int))}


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
    out = {"settings": {"R_ENV": R_ENV, "MIN_PAIRS": MIN_PAIRS, "MAX_RMSD": MAX_RMSD, "CLASH": CLASH, "radii": NEAR, "G_INT": G_INT,
                        "tag": a.tag, "arch": a.arch},
           "chains_matched": {f"{x}>{y}": len(v) for (x, y), v in X.chain_map.items()}, "splits": {}}
    own, rnd = {}, {}
    cand, extra = {}, {}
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
        extra[pid] = {"related": added_waters(X, pid, cand[pid], [RELATED[pid]] if pid in RELATED else []),
                      "all": added_waters(X, pid, cand[pid], SOURCES[pid])}
        wi = cKDTree(X.S[pid]["water"]).query(cand[pid]["pos"])[1]  # own internal waters by B-factor quartile
        b = X.S[pid]["water_b"][wi]
        cand[pid]["b_quart"] = np.searchsorted(np.quantile(b, [0.25, 0.5, 0.75]), b, side="right")
        print(pid, "own waters, random points, added waters done:", {k: (len(v[0]), int(v[1].sum())) for k, v in extra[pid].items()}, flush=True)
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
            row["own_by_b"] = [rate(sub(own[pid], cand[pid]["b_quart"] == q), NEAR[0]) for q in range(4)]
            xa = c["xyz"][acc]  # tallies against the three references
            row["refs"] = {"deposited": tally_ref(xa, c["water"], c["pos"])}
            for name, (add, internal) in extra[pid].items():
                row["refs"][name] = tally_ref(xa, np.vstack([c["water"], add]), np.vstack([c["pos"], add[internal]]))
                row["refs"][name]["added"], row["refs"][name]["added_internal"] = int(len(add)), int(internal.sum())
                if internal.any():  # waters known to be missing from this model: how many does the pipeline find?
                    row["refs"][name]["added_recovered"] = int((cKDTree(xa).query(add[internal])[0] <= MATCH_R).sum())
            if pid in RELATED:  # the same placements scored in the related structure's frame against its waters
                ok, dw = placed[RELATED[pid]]
                row["in_related"] = {"structure": RELATED[pid], "comparable": int(ok.sum()), "on_water": int((ok & (dw <= MATCH_R)).sum())}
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
    """pooled rates and tallies; the share of isolated false waters that behave like the structure's own waters"""
    B = res["by_structure"]
    pooled = {name: {r: add(*[B[p]["sets"][name][r] for p in B]) for r in map(str, NEAR)} for name in next(iter(B.values()))["sets"]}
    res["pooled"] = pooled
    res["by_p"] = [{"lo": P_BINS[i][0], "hi": min(P_BINS[i][1], 1.0), **{r: add(*[B[p]["by_p"][i][r] for p in B]) for r in map(str, NEAR)}}
                   for i in range(len(P_BINS))]
    n_pos = sum(B[p]["n_internal"] for p in B)
    res["refs"] = {name: {k: sum(B[p]["refs"][name].get(k, 0) for p in B) for k in ("placed", "false", "rec", "n_int", "added", "added_internal", "added_recovered")}
                   for name in REFS}
    res["own_by_b"] = [add(*[B[p]["own_by_b"][q] for p in B]) for q in range(4)]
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
        est[r] = e
    res["estimate"] = est


def f1(v):
    return "–" if v != v else f"{v:.1f}"


def per100(d):
    return 100.0 * d["false"] / d["n_int"]


def write_md(a, out):
    r1, r2 = map(str, NEAR)
    L = ["### Are the Complex I \"false\" waters real? A cross-structure check\n",
         f"Reference pipeline (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, {MIN_SEP} Å spacing). "
         f"A point is carried from one Complex I structure into another by fitting its Cα environment "
         f"({R_ENV:.0f} Å, at least {MIN_PAIRS} pairs after dropping pairs more than {FIT_CUT:.0f} Å apart, at least "
         f"{100 * MIN_COVER:.0f}% of the point's Cα atoms) and needs {CLASH:.0f} Å of room there.\n"]
    for split, res in out["splits"].items():
        P, E, B, R = res["pooled"], res["estimate"], res["by_structure"], res["refs"]
        L += [f"\n#### Placements from models {res['label']}\n",
              "**1. Tally against a fuller reference.** Waters of the other structures are carried in and added where the structure "
              f"has no water within {MIN_SEP} Å. Recovered = internal reference water with a placed water within 1 Å; false = placed water "
              "with no reference water within 1 Å.\n",
              "| Reference | internal reference waters | recovered, % | false per 100 internal reference waters | placed waters that are false, % |",
              "|---|---|---|---|---|"]
        for name, lab in REFS.items():
            d = R[name]
            L.append(f"| {lab} | {d['n_int']} | {100 * d['rec'] / d['n_int']:.1f} | {per100(d):.0f} | {100 * d['false'] / d['placed']:.0f} |")
        L += ["\nBy structure, false per 100 internal reference waters (internal reference waters):\n",
              "| Structure | modelled waters | placed waters | " + " | ".join(REFS.values()) + " | added internal waters the pipeline recovers, % (related; all four) |",
              "|---|---|---|" + "---|" * (len(REFS) + 1)]
        for p, row in B.items():
            rr = row["refs"]
            got = " ; ".join("–" if not rr[k].get("added_internal") else f"{100 * rr[k].get('added_recovered', 0) / rr[k]['added_internal']:.1f} ({rr[k]['added_internal']})"
                             for k in ("related", "all"))
            L.append(f"| {p} ({SPECIES[p]}) | {row['n_water']} | {row['placed']} | "
                     + " | ".join(f"{per100(rr[k]):.0f} ({rr[k]['n_int']})" for k in REFS) + f" | {got} |")
        L += ["\nThe same placements scored in the related structure, against its waters (placed waters within 1 Å of a water, %):\n",
              "| Placements of | against its own waters | carried into | against that structure's waters (placements comparable) | that structure's own placements against its own waters |",
              "|---|---|---|---|---|"]
        for p, row in B.items():
            if "in_related" in row:
                q = row["in_related"]
                o = lambda x: 100 * (1 - B[x]["refs"]["deposited"]["false"] / B[x]["refs"]["deposited"]["placed"])  # noqa: E731
                L.append(f"| {p} | {o(p):.1f} | {q['structure']} | {100 * q['on_water'] / q['comparable']:.1f} ({q['comparable']}) | {o(q['structure']):.1f} |")
        L += ["\n**2. Is a point found as a modelled water in another structure?** Within 1 Å (1.5 Å in brackets), over points that can be "
              "compared in at least one other structure.\n",
              "| Point set | points | comparable | found in another structure, % |", "|---|---|---|---|"]
        for name in ("own waters", "placed, on a water", "placed, beside a water", "placed, isolated", "random, beside a water", "random, isolated"):
            d = P[name]
            L.append(f"| {name} | {d[r1]['n']} | {d[r1]['comparable']} | {pct(d[r1]):.1f} ({pct(d[r2]):.1f}) |")
        L += ["\nBy structure, found within 1 Å, % (points comparable):\n",
              "| Structure | false per 100 (beside + isolated) | own waters | placed, isolated | random, isolated | isolated false waters that behave like the structure's own waters |",
              "|---|---|---|---|---|---|"]
        for p, row in B.items():
            s = row["sets"]
            L.append(f"| {p} | {100 * row['false'] / row['n_internal']:.0f} "
                     f"({100 * row['false_beside'] / row['n_internal']:.0f} + {100 * row['false_isolated'] / row['n_internal']:.0f}) | "
                     + " | ".join(f"{pct(s[k][r1]):.1f} ({s[k][r1]['comparable']})" for k in ("own waters", "placed, isolated", "random, isolated"))
                     + f" | {100 * E[r1]['by_structure'][p]:.0f}% |")
        e = E[r1]
        L += [f"\nWeighted by each structure's isolated false waters, {100 * e['share']:.0f}% of them behave like the structure's own waters "
              f"({100 * E[r2]['share']:.0f}% with the 1.5 Å radius). This is a floor: the yardstick is the waters that were modelled, "
              "and those are the best ordered (next table).\n",
              "Own internal waters by B-factor quartile within their structure (lowest first), found within 1 Å, %:\n",
              "| | " + " | ".join(f"quartile {q + 1}" for q in range(4)) + " |", "|---|---|---|---|---|",
              "| found, % | " + " | ".join(f1(pct(d)) for d in res["own_by_b"]) + " |",
              "\nIsolated points by model probability (unplaced below 0.5, placed above), found within 1 Å:\n",
              "| p | " + " | ".join(f"{b['lo']:g}–{b['hi']:g}" for b in res["by_p"]) + " |", "|---|" + "---|" * len(res["by_p"]),
              "| found, % | " + " | ".join(f1(pct(b[r1])) for b in res["by_p"]) + " |",
              "| points comparable | " + " | ".join(str(b[r1]["comparable"]) for b in res["by_p"]) + " |",
              "\nThe two cleanest pairs (found within 1 Å, %):\n",
              "| Pair | own waters | placed, isolated | random, isolated |", "|---|---|---|---|"]
        L += [f"| {k.replace('>', ' in ')} | {v['own']:.1f} | {v['placed']:.1f} | {v['random']:.1f} |" for k, v in e["clean_pairs"].items()]
        L += ["\nPairs of structures, found within 1 Å, %: own waters / placed, isolated / random, isolated\n",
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
    # 3b. half the waters removed from the structure, then restored from its rotated copy
    kept, gone = A["water"][1::2], A["water"][0::2]
    half = dict(A, water=kept)
    Xs = SimpleNamespace(S={"half": half, "copy": B}, map={("copy", "half"): match_chains(B, half)[0]}, tree={"copy": cKDTree(B["ca"])})
    grid = np.load(os.path.join(a.features, f"{a.pid}_candidates.npz"))["xyz"].astype(np.float64)
    add, internal = added_waters(Xs, "half", {"water": kept, "xyz": grid}, ["copy"])
    back = cKDTree(gone).query(add)[0]
    lone = gone[(cKDTree(kept).query(gone)[0] > MIN_SEP) & (cKDTree(A["heavy"]).query(gone)[0] >= CLASH)]
    assert back.max() < 1e-6 and len(add) >= 0.9 * len(lone), (back.max(), len(add), len(lone))
    assert len(added_waters(Xs, "half", {"water": A["water"], "xyz": grid}, ["copy"])[0]) == 0, "nothing to add to a complete model"
    full, part = tally_ref(grid[::500], A["water"], A["water"]), tally_ref(grid[::500], np.vstack([kept, add]), np.vstack([kept, add]))
    print(f"fuller reference: {len(add)} of {len(lone)} removed waters with no kept water within {MIN_SEP} Å restored exactly; "
          f"nothing added to the complete model; false count {part['false']} against {full['false']} with the full water list")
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
    BLUE, MID, GREY, INK = "#257de0", "#8bb8ef", "#8a8a8a", "#222222"
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.9), gridspec_kw={"width_ratios": [1.15, 1]})
    # left: false per 100 by structure, against the three references
    B = res["by_structure"]
    ids = sorted(B, key=lambda p: -B[p]["n_water"])
    y = np.arange(len(ids))[::-1]
    for yy, p in zip(y, ids):
        v = [per100(B[p]["refs"][k]) for k in REFS]
        ax[0].plot([min(v), max(v)], [yy, yy], color="#d0d0d0", lw=2, zorder=1)
        ax[0].text(max(v) * 1.12, yy, f"{v[0]:.0f}", va="center", fontsize=9, color=GREY)
        ax[0].text(min(v) / 1.12, yy, f"{v[2]:.0f}", va="center", ha="right", fontsize=9, color=BLUE)
    for k, col, mk in zip(REFS, (GREY, MID, BLUE), ("s", "o", "o")):
        ax[0].scatter([per100(B[p]["refs"][k]) for p in ids], y, color=col, marker=mk, s=46, zorder=3, label=REFS[k])
    ax[0].set_xscale("log")
    ax[0].set_xlim(60, 2600)
    ax[0].set_xticks([100, 200, 500, 1000, 2000], ["100", "200", "500", "1,000", "2,000"])
    ax[0].minorticks_off()
    ax[0].set_yticks(y, [f"{p} ({SPECIES[p]})\n{B[p]['n_water']:,} waters modelled" for p in ids])
    ax[0].set_xlabel("false waters per 100 internal reference waters (log scale)")
    ax[0].legend(frameon=False, loc="lower left", bbox_to_anchor=(-0.45, 1.0), ncol=3, fontsize=9, handletextpad=0.2, columnspacing=1.0)
    # right: by model probability
    b = res["by_p"]
    x = np.arange(len(b))
    v = [pct(k[r1]) for k in b]
    ax[1].bar(x, v, color=[GREY if k["lo"] < 0.5 else BLUE for k in b], width=0.7)
    for xi, vi in zip(x, v):
        ax[1].text(xi, vi + 1.2, f"{vi:.0f}", ha="center", fontsize=9)
    own = pct(res["pooled"]["own waters"][r1])
    ax[1].axhline(own, color=INK, lw=1, ls="--")
    ax[1].text(len(b) - 0.5, own + 1.5, f"the structures' own waters {own:.0f}%", ha="right", fontsize=9)
    ax[1].set_xticks(x, [f"{k['lo']:g}–{k['hi']:g}" for k in b], fontsize=8)
    ax[1].set_xlabel("model probability of a point with no modelled water within 2.4 Å\n(grey: not placed, blue: placed as a water)")
    ax[1].set_ylabel("a water is modelled there in another structure, %")
    ax[1].set_ylim(0, max(100, own + 10))
    R = res["refs"]
    fig.suptitle(f"Complex I: false waters fall from {per100(R['deposited']):.0f} to {per100(R['all']):.0f} per 100 when the waters of all five "
                 f"structures are the reference", x=0.01, ha="left", fontsize=11.5)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(a.out, "xstruct.png"), dpi=170)
    print("wrote", os.path.join(a.out, "xstruct.png"))


def cmd_thresholds(a):
    """The reference pipeline's Complex I tally when only waters above a probability are kept (deposited waters as the reference)."""
    ns = SimpleNamespace(runs=a.base_runs, cache=a.cache, features=a.features)
    L = ["### Complex I tally by probability threshold (deposited waters as the reference)", "",
         "Reference pipeline, 2.4 Å spacing. False = no modelled water within 1 Å; beside = a modelled water at 1–2.4 Å; isolated = none within 2.4 Å.", ""]
    for split in a.splits:
        P = [(c, ens_p(c["m"])) for c in load_part(ns, a.tag, a.arch, split)]
        L += [f"#### Models {SPLITS[split]}", "", "| Threshold | placed | recovered, % | false per 100 | beside | isolated | placed waters that are false, % |",
              "|---|---|---|---|---|---|---|"]
        for thr in (0.5, 0.9, 0.99, 0.999):
            n = dict(rec=0, bes=0, iso=0, pos=0, placed=0)
            for c, p in P:
                acc = place(c, p, nms=MIN_SEP)
                xa = c["xyz"][acc[p[acc] >= thr]]
                dw = cKDTree(c["water"]).query(xa)[0]
                n["rec"] += int((cKDTree(xa).query(c["pos"])[0] <= MATCH_R).sum())
                n["bes"] += int(((dw > MATCH_R) & (dw <= MIN_SEP)).sum())
                n["iso"] += int((dw > MIN_SEP).sum())
                n["pos"] += len(c["pos"])
                n["placed"] += len(xa)
            k = 100.0 / n["pos"]
            L.append(f"| p ≥ {thr:g} | {n['placed']} | {k * n['rec']:.1f} | {k * (n['bes'] + n['iso']):.0f} | {k * n['bes']:.0f} | {k * n['iso']:.0f} | "
                     f"{100.0 * (n['bes'] + n['iso']) / n['placed']:.0f} |")
        L.append("")
    path = os.path.join(a.out, "thresholds.md")
    open(path, "w").write("\n".join(L))
    print("\n".join(L))
    print("wrote", path)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["selfcheck", "run", "plot", "thresholds"])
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
    {"selfcheck": cmd_selfcheck, "run": cmd_run, "plot": cmd_plot, "thresholds": cmd_thresholds}[a.cmd](a)
