"""Quick pilot: one second stage fed by several first stages (stacking). Points: any member's p >= 0.5. Inputs: the 75, and each member's score field.
Order: q x the members' mean p. Three refits. Counted at the final list's numbers, as placed and after the step."""
import os, sys, time, json
import numpy as np
from types import SimpleNamespace
from scipy.spatial import cKDTree
from sklearn.ensemble import HistGradientBoostingClassifier as HC
sys.path.insert(0, "/home/user/Research/water_ab/scripts")
import ci_only as CO, recentre as RC, position as PO, misses as MI
from followup import MIN_SEP, ens_p, greedy

a = SimpleNamespace(work="data/cionly", labels="v2", features="data/features", ci_dir="/home/user/wang-py/dowsernn/test_data", target="7R44", ref_name="9SMI", ref_dir="data/outside")
E = CO.Evidence(a.work, a.features)
FIVE, N, REFITS = CO.CI_IDS, CO.N_REF, 3
RUN = int(sys.argv[1]) if len(sys.argv) > 1 else 0  # 0 = the reported run's members and refits, 1 = the second run's
TAG = ["", ".s2"][RUN]
z = np.load("data/pilots/p3_boost_F" + (f"_run{RUN + 1}" if RUN else "") + "_scores.npz")
sc = lambda f: np.load(f"data/cionly/scores/{f}{TAG}.npz")  # noqa: E731
MEM = {"net": (sc("v2_B_h4"), sc("v2pair_B_h4")), "boost": (sc("v2_B_hgb"), sc("v2pair_B_hgb")), "net+extras": (sc("moreF_B_h4"), sc("moreFpair_B_h4")),
       "boost+extras": ({T: z[f"outer|{T}"] for T in FIVE}, {k[7:]: z[k] for k in z.files if k.startswith("nested|")})}
KEYS = list(MEM)


def rows(s, ms, wat):
    """a structure under the members' scores ms: the pool, the 75 inputs, each member's field, the members' mean p, the distance to the nearest water"""
    P = PO.protein(a, s)
    ps = [ens_p(m).astype(np.float64) for m in ms]
    pool = np.flatnonzero(np.max(ps, 0) >= 0.5)
    return pool, P["Z"][pool], [PO.field(P, m, pool).astype(np.float32) for m in ms], np.mean(ps, 0), None if wat is None else cKDTree(wat).query(P["xyz"][pool])[0]


t0, out = time.time(), {}
D = {}
for T in FIVE:
    tr = [rows(s, [MEM[k][1][f"{s}@{CO.fold_name(tuple(c for c in FIVE if c in (T, s)))}"] for k in KEYS], CO.fold_waters(a, (T,), s)) for s in FIVE if s != T]
    D[T] = (tr, rows(T, [MEM[k][0][T] for k in KEYS], None))
    print(T, "inputs built", f"{time.time() - t0:.0f} s", "rows", sum(len(r[0]) for r in tr), "pool", len(D[T][1][0]), flush=True)
base = {w: RC.tallied(E, p_) for w, p_ in (lambda L: (("as placed", {T: L[T]["orig"] for T in FIVE}), ("after the step", {T: RC.step(L[T], *RC.NEW)[0] for T in FIVE})))(RC.load_lists(a, E, RC.RUNS[RUN][1], RC.RUNS[RUN][2]))}
for name, use in ((("all four", KEYS), ("net + boost", ["net", "boost"]), ("net + boost+extras", ["net", "boost+extras"]), ("net alone, its own field (check)", ["net"]))[:4 if RUN == 0 else 1]):
    ix, pos = [KEYS.index(k) for k in use], {"as placed": {}, "after the step": {}}
    for T in FIVE:
        tr, (pool, Z, F, _, _) = D[T]
        X = np.vstack([np.column_stack([r[1]] + [r[2][i] for i in ix]) for r in tr])
        dw = np.concatenate([r[4] for r in tr])
        keep = (dw <= 1.0) | (dw >= 1.2)
        XT = np.column_stack([Z] + [F[i] for i in ix])
        q = np.mean([HC(random_state=k, **PO.HGB).fit(X[keep], (dw[keep] <= 1.0).astype(int)).predict_proba(XT)[:, 1] for k in range(5 * RUN, 5 * RUN + REFITS)], 0)
        p = np.mean([ens_p(MEM[k][0][T]).astype(np.float64) for k in use], 0)
        xyz = E.cand[T]["xyz"]
        acc = greedy(xyz, pool[np.argsort(-(q * p[pool]), kind="stable")], MIN_SEP)
        assert len(acc) >= N[T]
        pos["as placed"][T] = xyz[acc]
        pos["after the step"][T] = RC.step(RC.site_inputs(xyz, acc, pool, q, p, E.S[T]["heavy_tree"]), *RC.NEW)[0]
    out[name] = {}
    for w in pos:
        by = RC.tallied(E, pos[w])
        t, v = RC.total(by), RC.verdict(by, base[w])
        out[name][w] = {"deposited": t["found"], "map": t["map_found"], "gain": v["gain"], "kept": v["kept"], "structures up": sum(RC.both(by, [p_]) > RC.both(base[w], [p_]) for p_ in FIVE),
                        "new on density %": round(100 * t["new_density"] / t["new"], 1)}
        print(f"{name} | {w}: dep {t['found']} map {t['map_found']} both {v['gain']:+d} kept {v['kept']} up {out[name][w]['structures up']}/5 density {out[name][w]['new on density %']}%"
              f"  [{time.time() - t0:.0f} s]", flush=True)
    json.dump(out, open("data/pilots/p5_stack" + (f"_run{RUN + 1}" if RUN else "") + ".json", "w"), indent=1)
