"""Quick pilots on the second stage, reported run, stored scores: a sharper target, a regression target, a larger model.
One refit per variant; the baseline is the stored definition with the same one refit. Counted at the stored numbers, as placed and after the step."""
import os, sys, time, json
import numpy as np
from types import SimpleNamespace
from scipy.spatial import cKDTree
sys.path.insert(0, "/home/user/Research/water_ab/scripts")
import ci_only as CO, recentre as RC, position as PO
from followup import MIN_SEP, ens_p, greedy
from sklearn.ensemble import HistGradientBoostingClassifier as HC, HistGradientBoostingRegressor as HR

a = SimpleNamespace(work="data/cionly", features="data/features", labels="v2", ci_dir="/home/user/wang-py/dowsernn/test_data", maps="data/maps")
E = CO.Evidence(a.work, a.features)
outer, nested = np.load("data/cionly/scores/v2_B_h4.npz"), np.load("data/cionly/scores/v2pair_B_h4.npz")
S2 = np.load("data/cionly/stage2_v2_rest.npz")
FIVE, N = CO.CI_IDS, CO.N_REF


def data(T):
    rows = []
    for s in FIVE:
        if s != T:
            m = nested[f"{s}@{CO.fold_name(tuple(c for c in FIVE if c in (T, s)))}"]
            P, pool = PO.protein(a, s), np.flatnonzero(ens_p(m) >= 0.5)
            rows.append((CO.stage2_inputs(PO, P, m, pool, "B"), cKDTree(CO.fold_waters(a, (T,), s)).query(P["xyz"][pool])[0]))
    m = outer[T]
    P, pool = PO.protein(a, T), np.flatnonzero(ens_p(m) >= 0.5)
    return np.vstack([r[0] for r in rows]), np.concatenate([r[1] for r in rows]), pool, CO.stage2_inputs(PO, P, m, pool, "B"), ens_p(m)


def cls(r, gap, **kw):
    """positives within r of a water; points from r to 1.2 A left out (gap) or negatives"""
    def f(X, dw, XT, seed):
        use = (dw <= r) | (dw >= (1.2 if gap else r))
        return HC(random_state=seed, **{**PO.HGB, **kw}).fit(X[use], (dw[use] <= r).astype(int)).predict_proba(XT)[:, 1]
    return f


def reg(X, dw, XT, seed):
    """distance to the nearest water, capped at 2.4 A, turned into a score that falls with distance"""
    return 1.0 - HR(random_state=seed, **PO.HGB).fit(X, np.minimum(dw, 2.4)).predict(XT) / 2.4


VARIANTS = {"stored target (within 1.0, gap to 1.2)": cls(1.0, True), "within 0.5, gap to 1.2": cls(0.5, True), "within 0.5, rest negative": cls(0.5, False),
            "within 0.75, gap to 1.2": cls(0.75, True), "within 0.75, rest negative": cls(0.75, False), "distance (regression)": reg,
            "stored target, larger model (1000 trees, 63 leaves)": cls(1.0, True, max_iter=1000, max_leaf_nodes=63, learning_rate=0.05)}
pick = sys.argv[1:] or list(VARIANTS)
D = {T: data(T) for T in FIVE}
base = {w: RC.tallied(E, p_) for w, p_ in (("as placed", {T: E.cand[T]["xyz"][S2[f"{T}|i"]] for T in FIVE}),
                                           ("after the step", {T: RC.step(RC.site_inputs(E.cand[T]["xyz"], S2[f"{T}|i"], S2[f"{T}|pool"], S2[f"{T}|q"], ens_p(outer[T]), E.S[T]["heavy_tree"]), *RC.NEW)[0] for T in FIVE}))}
print("stored list (five refits):", {w: [RC.total(base[w])["found"], RC.total(base[w])["map_found"]] for w in base}, flush=True)
out = {}
for name in pick:
    t0, pos = time.time(), {"as placed": {}, "after the step": {}}
    for T in FIVE:
        X, dw, pool, XT, p = D[T]
        xyz = E.cand[T]["xyz"]
        q = VARIANTS[name](X, dw, XT, 0)
        sc = q * p[pool].astype(np.float64)
        acc = greedy(xyz, pool[np.argsort(-sc, kind="stable")], MIN_SEP)
        assert len(acc) >= N[T], (T, len(acc))
        pos["as placed"][T] = xyz[acc]
        pos["after the step"][T] = RC.step(RC.site_inputs(xyz, acc, pool, q, p, E.S[T]["heavy_tree"]), *RC.NEW)[0]
    res = {}
    for w in pos:
        by = RC.tallied(E, pos[w])
        t = RC.total(by)
        r05 = sum(int((cKDTree(pos[w][T][:N[T]]).query(E.cand[T]["pos"])[0] <= 0.5).sum()) for T in FIVE)
        res[w] = {"deposited": t["found"], "map": t["map_found"], "both vs stored list": RC.both(by) - RC.both(base[w]), "deposited within 0.5": r05, "kept": RC.verdict(by, base[w])["kept"]}
    out[name] = res
    print(f"{name}: " + "; ".join(f"{w}: dep {v['deposited']} map {v['map']} both {v['both vs stored list']:+d} (dep within 0.5 Å: {v['deposited within 0.5']})" for w, v in res.items()) + f"  [{time.time() - t0:.0f} s]", flush=True)
json.dump(out, open("data/pilots/p1_target.json", "w"), indent=1)
