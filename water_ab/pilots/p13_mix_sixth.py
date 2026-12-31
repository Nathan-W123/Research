"""Quick pilot: the second stage trained with the extras (p12, F_n29) as a member of the mix of five (reported run): added as a sixth, and in place of the networks member."""
import os
import sys
from types import SimpleNamespace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "scripts"))
import ci_only as CO  # noqa: E402
import mix as MX  # noqa: E402
import recentre as RC  # noqa: E402

a = SimpleNamespace(work="data/cionly", features="data/features", more="data/more", labels="v2")
E = CO.Evidence(a.work, a.features)
V = {m: MX.member(a, m, 0)[0] for m in MX.MEMBERS}
s2, sc = np.load("data/pilots/p12_F_n29_stage2.npz"), np.load(os.path.join(a.work, "scores", "v2_B_h4.npz"))
new = {}
for T in MX.FIVE:
    p, pool = CO.ens_p(sc[T]), s2[f"{T}|pool"]
    assert np.array_equal(np.flatnonzero(p >= 0.5), pool)
    new[T] = np.zeros(len(p))
    new[T][pool] = s2[f"{T}|q"].astype(np.float64) * p[pool].astype(np.float64)
P0 = MX.positions(RC.load_lists(a, E, *RC.RUNS[0][1:]))
base = {w: RC.tallied(E, P0[w]) for w in MX.WAYS}
for name, VS in (("mix of five", [V[m] for m in MX.MEMBERS]), ("five + the new second stage", [V[m] for m in MX.MEMBERS] + [new]),
                 ("the new second stage in place of the networks", [new] + [V[m] for m in MX.MEMBERS if m != "networks"])):
    for w, pos in MX.positions(MX.mixed(E, VS)).items():
        by = RC.tallied(E, pos)
        t, v = RC.total(by), RC.verdict(by, base[w])
        print(f"{name:46s} {w:15s} deposited {t['found']} map {t['map_found']} both {v['gain']:+d} kept {v['kept']}", flush=True)
