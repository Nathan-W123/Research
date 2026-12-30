"""Quick pilot: what the mean of pipelines' q x p gains from. (1) the same pipeline run three times (seed control); (2) more stored pipelines in the mix;
(3) the mix chosen for each structure on the other four (so no structure picks its own mix)."""
import os, sys, json, itertools
import numpy as np
from types import SimpleNamespace
sys.path.insert(0, "/home/user/Research/water_ab/scripts")
import ci_only as CO, recentre as RC
from followup import MIN_SEP, ens_p, greedy

a = SimpleNamespace(work="data/cionly", labels="v2", features="data/features")
E = CO.Evidence(a.work, a.features)
FIVE, N = CO.CI_IDS, CO.N_REF
z = np.load("data/pilots/p3_boost_F_scores.npz")
FILES = {"net": ("stage2_v2_rest", "v2_B_h4"), "net, run 2": ("stage2_v2.h4.s2_rest_s5", "v2_B_h4.s2"), "net, run 3": ("stage2_v2.h4.s3_rest_s10", "v2_B_h4.s3"),
         "boost": ("stage2_v2.hgb_rest", "v2_B_hgb"), "boost, run 2": ("stage2_v2.hgb.s2_rest_s5", "v2_B_hgb.s2"),
         "net+extras": ("stage2_moreF_rest", "moreF_B_h4"), "net+extras, run 2": ("stage2_moreF.h4.s2_rest_s5", "moreF_B_h4.s2"), "net+extras, run 3": ("stage2_moreF.h4.s3_rest_s10", "moreF_B_h4.s3"),
         "net, no energy": ("stage2_v2-Apdab_rest", "v2_Apdab_h4"), "boost, no energy": ("stage2_v2-Apdab.hgb_rest", "v2_Apdab_hgb"), "net, name coding": ("stage2_v2-Oepdab_rest", "v2_Oepdab_h4")}
SC = {}
for k, (s2f, scf) in FILES.items():
    s2, sc = np.load(f"data/cionly/{s2f}.npz"), np.load(f"data/cionly/scores/{scf}.npz")
    SC[k] = {}
    for T in FIVE:
        p, pool = ens_p(sc[T]).astype(np.float64), s2[f"{T}|pool"]
        v = np.zeros(len(p))
        v[pool] = s2[f"{T}|q"].astype(np.float64) * p[pool]
        SC[k][T] = v
s2 = np.load("data/pilots/p3_boost_F_stage2.npz")
SC["boost+extras"] = {}
for T in FIVE:
    p, pool = ens_p(z[f"outer|{T}"]).astype(np.float64), s2[f"{T}|pool"]
    v = np.zeros(len(p))
    v[pool] = s2[f"{T}|q"].astype(np.float64) * p[pool]
    SC["boost+extras"][T] = v
_cache = {}


def tally(keys):
    keys = tuple(sorted(keys))
    if keys not in _cache:
        pos = {}
        for T in FIVE:
            v = np.mean([SC[k][T] for k in keys], 0)
            pool = np.flatnonzero(v > 0)
            pos[T] = E.cand[T]["xyz"][greedy(E.cand[T]["xyz"], pool[np.argsort(-v[pool], kind="stable")], MIN_SEP)]
            assert len(pos[T]) >= N[T]
        _cache[keys] = RC.tallied(E, pos)
    return _cache[keys]


base = tally(["net"])
def show(label, keys, ref=base):
    by = tally(keys)
    t = RC.total(by)
    print(f"{label}: dep {t['found']} map {t['map_found']} both {RC.both(by) - RC.both(ref):+d} up {sum(RC.both(by, [p]) > RC.both(ref, [p]) for p in FIVE)}/5 "
          f"density {100 * t['new_density'] / t['new']:.1f}%", flush=True)
    return RC.both(by) - RC.both(ref)

print("--- single pipelines (against the final list)")
for k in SC:
    show(k, [k])
print("--- the same pipeline run again and averaged (seed control)")
show("net x 3 runs", ["net", "net, run 2", "net, run 3"])
show("net+extras x 3 runs", ["net+extras", "net+extras, run 2", "net+extras, run 3"])
show("boost x 2 runs", ["boost", "boost, run 2"])
show("net x 2 runs", ["net", "net, run 2"])
print("--- mixes of different pipelines")
MAIN = ["net", "boost", "net+extras", "boost+extras"]
show("all four", MAIN)
show("all four + the three stored variants", MAIN + ["net, no energy", "boost, no energy", "net, name coding"])
show("the two boosted + boost, no energy", ["boost", "boost+extras", "boost, no energy"])
show("every pipeline and run (12)", list(SC))
print("--- the mix chosen for each structure on the other four (15 mixes of the four pipelines)")
mixes = [c for n in (1, 2, 3, 4) for c in itertools.combinations(MAIN, n)]
res = {" + ".join(c): tally(c) for c in mixes}
by, pick = RC.nested(res, list(res))
t = RC.total(by)
print(f"nested pick: dep {t['found']} map {t['map_found']} both {RC.both(by) - RC.both(base):+d} up {sum(RC.both(by, [p]) > RC.both(base, [p]) for p in FIVE)}/5; picks {pick}", flush=True)
print("verdict of the nested pick:", RC.verdict(by, base), "| of all four:", RC.verdict(tally(MAIN), base))
