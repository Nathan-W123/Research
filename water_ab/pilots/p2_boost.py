"""Quick pilot: gradient boosting as the first stage, trained on the four plus the 29 extra Complex I structures (leak rule as T-31). First pass at the stored numbers."""
import os, sys, time
import numpy as np
from types import SimpleNamespace
sys.path.insert(0, "/home/user/Research/water_ab/scripts")
import ci_only as CO, recentre as RC, boost1 as B1, more_structures as MS
from train import SEEDS

a = SimpleNamespace(work="data/cionly", labels="v2", features="data/features")
E = CO.Evidence(a.work, a.features)
FIVE = CO.CI_IDS


def extra(ids):
    d = [np.load(f"data/more/points/{e}_points.npz") for e in ids]
    return (np.concatenate([np.repeat(e, len(x["y"])) for e, x in zip(ids, d)]), np.vstack([x["X"] for x in d]), np.vstack([x["phys"] for x in d]),
            np.concatenate([x["y"] for x in d]), np.vstack([x["xyz"] for x in d]))


t0 = time.time()
S = {"boosting, four structures": {}, "boosting, four + extras (arm F)": {}, "boosting, four + other-species extras (arm S)": {}}
for T in FIVE:
    S["boosting, four structures"][T] = B1.fold_scores(a, "ci_only", (T,), "B", SEEDS)[0][T]
    for arm, name in (("F", "boosting, four + extras (arm F)"), ("S", "boosting, four + other-species extras (arm S)")):
        ids = MS.extras_for(arm, (T,))
        assert not MS.leaks([s for s in FIVE if s != T] + ids, (T,))
        m, prov = B1.fold_scores(a, "ci_only", (T,), "B", SEEDS, extra=extra(ids))
        S[name][T] = m[T]
    print(T, "done", f"{time.time() - t0:.0f} s", "iterations", [p["iterations"] for p in prov], "val acc", [round(p["val_accuracy"], 3) for p in prov], flush=True)
np.savez_compressed("data/pilots/p2_boost_scores.npz", **{f"{k}|{T}": v for k, d in S.items() for T, v in d.items()})
base = MS.pass_tally(E, np.load("data/cionly/scores/v2_B_h4.npz"))
b = RC.total(base)
print(f"stored networks, first pass: deposited {b['found']} map {b['map_found']}")
for name, sc in list(S.items()) + [("networks, arm F (T-31)", np.load("data/cionly/scores/moreF_B_h4.npz")), ("stored boosting scores (G1)", np.load("data/cionly/scores/v2_B_hgb.npz"))]:
    by = MS.pass_tally(E, sc)
    t = RC.total(by)
    print(f"{name}: deposited {t['found']} ({t['found'] - b['found']:+d}) map {t['map_found']} ({t['map_found'] - b['map_found']:+d}) both {RC.both(by) - RC.both(base):+d}; per structure "
          f"{ {T: [by[T]['found'] - base[T]['found'], by[T]['map_found'] - base[T]['map_found']] for T in FIVE} }", flush=True)
