"""Quick pilot: one list from several pipelines. Each pipeline gives q x p at its own p >= 0.5 points; the lists are placed on the mean of those scores (0 where a pipeline has no score)."""
import os, sys, json, itertools
import numpy as np
from types import SimpleNamespace
sys.path.insert(0, "/home/user/Research/water_ab/scripts")
import ci_only as CO, recentre as RC, misses as MI
from followup import MIN_SEP, ens_p, greedy

a = SimpleNamespace(work="data/cionly", labels="v2", features="data/features", ci_dir="/home/user/wang-py/dowsernn/test_data", target="7R44", ref_name="9SMI", ref_dir="data/outside")
E = CO.Evidence(a.work, a.features)
FIVE, N = CO.CI_IDS, CO.N_REF
P = "data/pilots/"
z = np.load(P + "p3_boost_F_scores.npz")
PIPE = {"net": (np.load("data/cionly/stage2_v2_rest.npz"), np.load("data/cionly/scores/v2_B_h4.npz")),
        "boost": (np.load("data/cionly/stage2_v2.hgb_rest.npz"), np.load("data/cionly/scores/v2_B_hgb.npz")),
        "net+extras": (np.load("data/cionly/stage2_moreF_rest.npz"), np.load("data/cionly/scores/moreF_B_h4.npz")),
        "boost+extras": (np.load(P + "p3_boost_F_stage2.npz"), {T: z[f"outer|{T}"] for T in FIVE})}
SC = {}
for k, (s2, sc) in PIPE.items():
    SC[k] = {}
    for T in FIVE:
        p = ens_p(sc[T]).astype(np.float64)
        pool = s2[f"{T}|pool"]
        assert np.array_equal(pool, np.flatnonzero(p >= 0.5))
        v = np.zeros(len(p))
        v[pool] = s2[f"{T}|q"].astype(np.float64) * p[pool]
        SC[k][T] = v
        assert np.array_equal(greedy(E.cand[T]["xyz"], pool[np.argsort(-v[pool], kind="stable")], MIN_SEP)[:N[T]], s2[f"{T}|i"][:N[T]]), (k, T)  # the stored list comes back


def place(keys):
    pos = {}
    for T in FIVE:
        v = np.mean([SC[k][T] for k in keys], 0)
        pool = np.flatnonzero(v > 0)
        acc = greedy(E.cand[T]["xyz"], pool[np.argsort(-v[pool], kind="stable")], MIN_SEP)
        assert len(acc) >= N[T]
        pos[T] = E.cand[T]["xyz"][acc]
    return pos


base_pos = place(["net"])
base = RC.tallied(E, base_pos)
b = RC.total(base)
print(f"final list: dep {b['found']} map {b['map_found']}", flush=True)
out = {}
for n in (1, 2, 3, 4):
    for keys in itertools.combinations(PIPE, n):
        pos = place(list(keys))
        by = RC.tallied(E, pos)
        t, v = RC.total(by), RC.verdict(by, base)
        r05 = sum(MI.radii(E, pos)["found"]["0.5"]) - sum(MI.radii(E, base_pos)["found"]["0.5"])
        out[" + ".join(keys)] = {"deposited": t["found"], "map": t["map_found"], "gain": v["gain"], "kept": v["kept"], "new on density %": round(100 * t["new_density"] / t["new"], 1),
                                 "structures up": sum(RC.both(by, [p]) > RC.both(base, [p]) for p in FIVE), "within 0.5": r05}
        print(f"{' + '.join(keys)}: dep {t['found']} ({t['found'] - b['found']:+d}) map {t['map_found']} ({t['map_found'] - b['map_found']:+d}) both {v['gain']:+d} kept {v['kept']} "
              f"up {out[' + '.join(keys)]['structures up']}/5 density {out[' + '.join(keys)]['new on density %']}% within0.5 {r05:+d}"
              + (f" 9SMI {MI.new_on_reference(a, E, pos['7R44'])}" if n == 4 or keys == ("net",) else ""), flush=True)
json.dump(out, open(P + "p4_fuse.json", "w"), indent=1)
