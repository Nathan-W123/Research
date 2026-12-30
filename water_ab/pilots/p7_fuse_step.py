"""Quick pilot: the list placed on the mean of four pipelines' q x p, then the position step with its fixed setting (the mean score as the weight). Runs 1 and 2."""
import sys, json
import numpy as np
from types import SimpleNamespace
from scipy.spatial import cKDTree
sys.path.insert(0, "/home/user/Research/water_ab/scripts")
import ci_only as CO, recentre as RC, misses as MI
from followup import MIN_SEP, ens_p, greedy

a = SimpleNamespace(work="data/cionly", labels="v2", features="data/features", ci_dir="/home/user/wang-py/dowsernn/test_data", target="7R44", ref_name="9SMI", ref_dir="data/outside")
E = CO.Evidence(a.work, a.features)
FIVE, N = CO.CI_IDS, CO.N_REF
ld = lambda s2, scf: (np.load(f"data/cionly/{s2}.npz"), np.load(f"data/cionly/scores/{scf}.npz"))  # noqa: E731
out = {}
for RUN in (0, 1):
    R3 = "data/pilots/p3_boost_F" + (f"_run{RUN + 1}" if RUN else "")
    z = np.load(R3 + "_scores.npz")
    PIPE = [{"net": ld("stage2_v2_rest", "v2_B_h4"), "boost": ld("stage2_v2.hgb_rest", "v2_B_hgb"), "net+extras": ld("stage2_moreF_rest", "moreF_B_h4")},
            {"net": ld("stage2_v2.h4.s2_rest_s5", "v2_B_h4.s2"), "boost": ld("stage2_v2.hgb.s2_rest_s5", "v2_B_hgb.s2"), "net+extras": ld("stage2_moreF.h4.s2_rest_s5", "moreF_B_h4.s2")}][RUN]
    PIPE["boost+extras"] = (np.load(R3 + "_stage2.npz"), {T: z[f"outer|{T}"] for T in FIVE})
    D0 = RC.load_lists(a, E, RC.RUNS[RUN][1], RC.RUNS[RUN][2])
    base = {"as placed": RC.tallied(E, {T: D0[T]["orig"] for T in FIVE}), "after the step": RC.tallied(E, {T: RC.step(D0[T], *RC.NEW)[0] for T in FIVE})}
    pos = {"as placed": {}, "after the step": {}}
    for T in FIVE:
        xyz, vs = E.cand[T]["xyz"], []
        for k, (s2, sc) in PIPE.items():
            p, pool = ens_p(sc[T]).astype(np.float64), s2[f"{T}|pool"]
            v = np.zeros(len(p))
            v[pool] = s2[f"{T}|q"].astype(np.float64) * p[pool]
            vs.append(v)
        v = np.mean(vs, 0)
        pool = np.flatnonzero(v > 0)
        acc = greedy(xyz, pool[np.argsort(-v[pool], kind="stable")], MIN_SEP)
        d = {"orig": xyz[acc], "px": xyz[pool], "pt": cKDTree(xyz[pool]), "p": v[pool], "val": v[pool], "heavy": E.S[T]["heavy_tree"]}
        pos["as placed"][T], pos["after the step"][T] = d["orig"], RC.step(d, *RC.NEW)[0]
    out[RC.RUNS[RUN][0]] = {}
    for w in pos:
        by = RC.tallied(E, pos[w])
        t, b, v = RC.total(by), RC.total(base[w]), RC.verdict(by, base[w])
        out[RC.RUNS[RUN][0]][w] = {"deposited": t["found"], "map": t["map_found"], "stored deposited": b["found"], "stored map": b["map_found"], "gain": v["gain"], "kept": v["kept"],
                                   "structures up": sum(RC.both(by, [p_]) > RC.both(base[w], [p_]) for p_ in FIVE), "new on density %": round(100 * t["new_density"] / t["new"], 1),
                                   "stored new on density %": round(100 * b["new_density"] / b["new"], 1), "9SMI": MI.new_on_reference(a, E, pos[w]["7R44"]) if RUN == 0 else None,
                                   "by radius": {str(r_): sum(MI.radii(E, pos[w])["found"][str(r_)]) for r_ in MI.RADII}}
        print(RC.RUNS[RUN][0], w, out[RC.RUNS[RUN][0]][w], flush=True)
json.dump(out, open("data/pilots/p7_fuse_step.json", "w"), indent=1)
