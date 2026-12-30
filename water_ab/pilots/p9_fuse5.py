"""Quick pilot: the randomised-trees pipeline (p8) as a fifth member of the mean of pipelines' q x p. Reported run. As placed and after the position step."""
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
RUN = int(sys.argv[1]) if len(sys.argv) > 1 else 0  # 0 = the reported run's pipelines, 1 = the second run's (other seeds and refits throughout)
SUF = f"_run{RUN + 1}" if RUN else ""
ld = lambda s2, scf: (np.load(f"data/cionly/{s2}.npz"), np.load(f"data/cionly/scores/{scf}.npz"))  # noqa: E731
PIPE = [{"net": ld("stage2_v2_rest", "v2_B_h4"), "boost": ld("stage2_v2.hgb_rest", "v2_B_hgb"), "net+extras": ld("stage2_moreF_rest", "moreF_B_h4")},
        {"net": ld("stage2_v2.h4.s2_rest_s5", "v2_B_h4.s2"), "boost": ld("stage2_v2.hgb.s2_rest_s5", "v2_B_hgb.s2"), "net+extras": ld("stage2_moreF.h4.s2_rest_s5", "moreF_B_h4.s2")}][RUN]
for k, f in (("boost+extras", "p3_boost_F"), ("forest+extras", "p8_forest_F")):
    z = np.load(f"data/pilots/{f}{SUF}_scores.npz")
    PIPE[k] = (np.load(f"data/pilots/{f}{SUF}_stage2.npz"), {T: z[f"outer|{T}"] for T in FIVE})
V = {}
for k, (s2, sc) in PIPE.items():
    V[k] = {}
    for T in FIVE:
        p, pool = ens_p(sc[T]).astype(np.float64), s2[f"{T}|pool"]
        v = np.zeros(len(p))
        v[pool] = s2[f"{T}|q"].astype(np.float64) * p[pool]
        V[k][T] = v
D0 = RC.load_lists(a, E, RC.RUNS[RUN][1], RC.RUNS[RUN][2])
base = {"as placed": RC.tallied(E, {T: D0[T]["orig"] for T in FIVE}), "after the step": RC.tallied(E, {T: RC.step(D0[T], *RC.NEW)[0] for T in FIVE})}
out = {}
for name, keys in (("four (as before)", ["net", "boost", "net+extras", "boost+extras"]), ("five", list(PIPE)), ("no outside data: net + boost", ["net", "boost"]),
                   ("the three with extras", ["net+extras", "boost+extras", "forest+extras"]), ("boost + boost+extras + forest+extras", ["boost", "boost+extras", "forest+extras"]),
                   ("net + boost+extras + forest+extras", ["net", "boost+extras", "forest+extras"])):
    pos = {"as placed": {}, "after the step": {}}
    for T in FIVE:
        xyz, v = E.cand[T]["xyz"], np.mean([V[k][T] for k in keys], 0)
        pool = np.flatnonzero(v > 0)
        acc = greedy(xyz, pool[np.argsort(-v[pool], kind="stable")], MIN_SEP)
        d = {"orig": xyz[acc], "px": xyz[pool], "pt": cKDTree(xyz[pool]), "p": v[pool], "val": v[pool], "heavy": E.S[T]["heavy_tree"]}
        pos["as placed"][T], pos["after the step"][T] = d["orig"], RC.step(d, *RC.NEW)[0]
    out[name] = {}
    for w in pos:
        by = RC.tallied(E, pos[w])
        t, v = RC.total(by), RC.verdict(by, base[w])
        out[name][w] = {"deposited": t["found"], "map": t["map_found"], "gain": v["gain"], "kept": v["kept"], "structures up": sum(RC.both(by, [p_]) > RC.both(base[w], [p_]) for p_ in FIVE),
                        "new on density %": round(100 * t["new_density"] / t["new"], 1), "9SMI": MI.new_on_reference(a, E, pos[w]["7R44"])}
        print(name, "|", w, out[name][w], flush=True)
json.dump(out, open(f"data/pilots/p9_fuse5{SUF}.json", "w"), indent=1)
