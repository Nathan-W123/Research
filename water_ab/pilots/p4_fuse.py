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
RUN = int(sys.argv[1]) if len(sys.argv) > 1 else 0  # 0 = the reported run's pipelines, 1 = the second run's (other seeds and refits throughout)
R3 = P + "p3_boost_F" + (f"_run{RUN + 1}" if RUN else "")
z = np.load(R3 + "_scores.npz")
ld = lambda s2, scf: (np.load(f"data/cionly/{s2}.npz"), np.load(f"data/cionly/scores/{scf}.npz"))  # noqa: E731
PIPE = [{"net": ld("stage2_v2_rest", "v2_B_h4"), "boost": ld("stage2_v2.hgb_rest", "v2_B_hgb"), "net+extras": ld("stage2_moreF_rest", "moreF_B_h4")},
        {"net": ld("stage2_v2.h4.s2_rest_s5", "v2_B_h4.s2"), "boost": ld("stage2_v2.hgb.s2_rest_s5", "v2_B_hgb.s2"), "net+extras": ld("stage2_moreF.h4.s2_rest_s5", "moreF_B_h4.s2")}][RUN]
PIPE["boost+extras"] = (np.load(R3 + "_stage2.npz"), {T: z[f"outer|{T}"] for T in FIVE})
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
        again = greedy(E.cand[T]["xyz"], pool[np.argsort(-v[pool], kind="stable")], MIN_SEP)[:N[T]]
        same = len(set(again.tolist()) & set(s2[f"{T}|i"][:N[T]].tolist())) / N[T]
        assert same > 0.99, (k, T, same)  # the stored list comes back (q is stored in single precision: near-ties can swap)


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
res = {}
for n in (1, 2, 3, 4):
    for keys in itertools.combinations(PIPE, n):
        res[" + ".join(keys)] = RC.tallied(E, place(list(keys)))
by, pick = RC.nested(res, list(res))
t = RC.total(by)
print(f"mix chosen for each structure on the other four: dep {t['found']} map {t['map_found']} both {RC.both(by) - RC.both(base):+d} kept {RC.verdict(by, base)['kept']}; picks {pick}", flush=True)
json.dump(out, open(P + "p4_fuse" + (f"_run{RUN + 1}" if RUN else "") + ".json", "w"), indent=1)
