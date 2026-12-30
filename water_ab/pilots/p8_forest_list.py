"""Quick pilot: the whole pipeline with a first stage of randomised trees (ExtraTrees, 200 trees per seed) trained on the four (or three) plus the extra Complex I structures:
a member of another model family for the mix of pipelines. The copy of p3_boost_list.py with boost1.fit replaced."""
import os, sys, time, json
import numpy as np
from types import SimpleNamespace
sys.path.insert(0, "/home/user/Research/water_ab/scripts")
import ci_only as CO, recentre as RC, boost1 as B1, more_structures as MS, position as PO, misses as MI
from followup import ens_p
from train import SEEDS

from sklearn.ensemble import ExtraTreesClassifier


class Forest:
    n_iter_ = 200

    def __init__(self, Z, y, seed):
        self.m = ExtraTreesClassifier(n_estimators=200, min_samples_leaf=3, max_features=0.33, n_jobs=4, random_state=int(seed)).fit(Z, y)

    def decision_function(self, X):
        p = np.clip(self.m.predict_proba(X)[:, 1], 1e-4, 1 - 1e-4)
        return np.log(p / (1 - p))

    def score(self, X, y):
        return self.m.score(X, y)


B1.fit = lambda Z, y, tr, va, seed: Forest(Z[tr], y[tr], seed)  # the validation blocks are left out of training, as for the other first stages
ARM = sys.argv[1] if len(sys.argv) > 1 else "F"
RUN = int(sys.argv[2]) if len(sys.argv) > 2 else 0  # 0 = the reported run's seeds and refits; 1, 2 = the second and third run's
SEEDS = [s + 5 * RUN for s in SEEDS]
OUT = f"data/pilots/p8_forest_{ARM}" + (f"_run{RUN + 1}" if RUN else "")
a = SimpleNamespace(work="data/cionly", labels="v2", features="data/features", ci_dir="/home/user/wang-py/dowsernn/test_data", target="7R44", ref_name="9SMI", ref_dir="data/outside")
E = CO.Evidence(a.work, a.features)
FIVE, N = CO.CI_IDS, CO.N_REF


def extra(ids):
    d = [np.load(f"data/more/points/{e}_points.npz") for e in ids]
    return (np.concatenate([np.repeat(e, len(x["y"])) for e, x in zip(ids, d)]), np.vstack([x["X"] for x in d]), np.vstack([x["phys"] for x in d]),
            np.concatenate([x["y"] for x in d]), np.vstack([x["xyz"] for x in d]))


t0 = time.time()
if os.path.exists(OUT + "_scores.npz"):
    z = np.load(OUT + "_scores.npz")
    outer, nested = {T: z[f"outer|{T}"] for T in FIVE}, {k[7:]: z[k] for k in z.files if k.startswith("nested|")}
else:
    outer, nested = {}, {}
    for held in CO.HELD:
        ids = MS.extras_for(ARM, held)
        assert not MS.leaks([s for s in FIVE if s not in held] + ids, held)
        m = B1.fold_scores(a, "ci_only" if len(held) == 1 else "ci_pair", held, "B", SEEDS, extra=extra(ids) if ids else None)[0]
        for T in held:
            if len(held) == 1:
                outer[T] = m[T]
            else:
                nested[f"{T}@{CO.fold_name(held)}"] = m[T]
        print(CO.fold_name(held), len(ids), "extras", f"{time.time() - t0:.0f} s", flush=True)
    np.savez_compressed(OUT + "_scores.npz", **{f"outer|{T}": v for T, v in outer.items()}, **{f"nested|{k}": v for k, v in nested.items()})

res = {}
def lists(name, D):
    pos = {"as placed": {T: D[T]["orig"] for T in FIVE}, "after the step": {T: RC.step(D[T], *RC.NEW)[0] for T in FIVE}}
    res[name] = {w: RC.tallied(E, pos[w]) for w in pos}
    return pos

P0 = lists("stored list", RC.load_lists(a, E, RC.RUNS[RUN][1], RC.RUNS[RUN][2]))
HG = [("stage2_v2.hgb_rest.npz", "v2_B_hgb.npz"), ("stage2_v2.hgb.s2_rest_s5.npz", "v2_B_hgb.s2.npz")]
if RUN < len(HG):
    lists("stored boosted list (four structures)", RC.load_lists(a, E, *HG[RUN]))
D, S2 = {}, {}
for T in FIVE:
    X, lab, pool, XT, p = CO.stage2_data(a, PO, E, outer, nested, T)
    q, acc = CO.stage2_fit(E.cand[T]["xyz"], X, lab, pool, XT, p, "rest", range(5 * RUN, 5 * RUN + 5))[:2]
    D[T] = RC.site_inputs(E.cand[T]["xyz"], acc, pool, q, p, E.S[T]["heavy_tree"])
    S2.update({f"{T}|i": acc, f"{T}|pool": pool, f"{T}|q": q.astype(np.float32)})
    print(T, "second stage: rows", len(X), "placed", len(acc), f"{time.time() - t0:.0f} s", flush=True)
np.savez_compressed(OUT + "_stage2.npz", **S2)
P1 = lists(f"forest + extras (arm {ARM})", D)
out = {}
for name, r in res.items():
    out[name] = {}
    for w in r:
        t, v = RC.total(r[w]), RC.verdict(r[w], res["stored list"][w])
        out[name][w] = {"deposited": t["found"], "map": t["map_found"], "new": t["new"], "new on density": t["new_density"], "gain": v["gain"], "kept": v["kept"], "failed": v["failed"],
                        "per structure": {T: [r[w][T]["found"] - res["stored list"][w][T]["found"], r[w][T]["map_found"] - res["stored list"][w][T]["map_found"]] for T in FIVE}}
        print(f"{name} | {w}: dep {t['found']} map {t['map_found']} both {v['gain']:+d} kept {v['kept']} new on density {100 * t['new_density'] / t['new']:.1f}% | {out[name][w]['per structure']} | failed {v['failed']}", flush=True)
for w in P1:
    print(w, "by radius, both sets, change:", {str(r_): sum(MI.radii(E, P1[w])["found"][str(r_)]) - sum(MI.radii(E, P0[w])["found"][str(r_)]) for r_ in MI.RADII},
          "| 9SMI stored", MI.new_on_reference(a, E, P0[w]["7R44"]), "new", MI.new_on_reference(a, E, P1[w]["7R44"]), flush=True)
json.dump(out, open(OUT + ".json", "w"), indent=1)
