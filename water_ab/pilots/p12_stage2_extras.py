"""Long pilot: a second stage trained with the extra Complex I structures too (the first stage stays the final list's networks, trained on the five only).

For a held-out structure T the second stage's training rows are today the p >= 0.5 points of the other four. Here the p >= 0.5 points of the extras are added:
every cavity point of an extra is scored by T's own networks (trained on the other four of the five: they saw neither T nor the extra), and labelled against the
extra's deposited waters. An extra of T's family is left out (more_structures.py's rule). Everything is written as it is made, so a stopped run goes on where it was.

  grid   the cavity grid with the 75 inputs of every extra, the eight of other species first -> <more>/cand/<ID>_candidates.npz   (hours; goes on where it stopped)
  rows   the extras' second-stage rows for each held-out structure                             -> <more>/cand/rows/<T>/<ID>.npz
  fit    the second stage with the extras whose rows are there, the list, the tally            -> data/pilots/p12_<set>_n<count>_*.npz, pilots/p12_results/<set>_n<count>.json
         --set S = the other species only, F = every extra that is there, 0 = none (must give the stored list back)
  status what is there
"""
import argparse
import json
import os
import sys
import time
from types import SimpleNamespace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "scripts"))
import ci_only as CO  # noqa: E402
import more_structures as MS  # noqa: E402
import position as PO  # noqa: E402
import recentre as RC  # noqa: E402

FIVE, N = CO.CI_IDS, CO.N_REF
ORDER = list(MS.ARMS["S"]) + [e for e in MS.ARMS["F"] if e not in MS.ARMS["S"]]  # the other species first: every fold may use them


def log(a, *x):
    line = time.strftime("%H:%M:%S ") + " ".join(str(v) for v in x)
    print(line, flush=True)
    with open(os.path.join(a.more, "cand", "progress.log"), "a") as f:
        f.write(line + "\n")


def cand_file(a, e):
    return os.path.join(a.more, "cand", f"{e}_candidates.npz")


def done_grids(a):
    return [e for e in ORDER if os.path.exists(cand_file(a, e))]


def allowed(a, T, which):
    """the extras whose rows may be in T's second stage: of the set, not of T's family, and there"""
    return [e for e in ORDER if e in MS.extras_for(which, (T,)) and os.path.exists(os.path.join(a.more, "cand", "rows", T, f"{e}.npz"))] if which != "0" else []


def cmd_grid(a):
    import predict as PR
    work = os.path.join(a.more, "cand")
    os.makedirs(work, exist_ok=True)
    for e in ORDER[:a.first] if a.first else ORDER:
        if os.path.exists(cand_file(a, e)):
            continue
        t0 = time.time()
        pdb, _ = PR.as_pdb(os.path.join(a.more, "pdb", e, f"{e}.cif.gz"), work, e)
        PR.candidates(pdb, e, work, a.dowser_dir, workers=a.workers, say=lambda s: log(a, e, s))
        m = json.loads(str(np.load(cand_file(a, e))["meta"]))
        log(a, "grid", e, f"{len(done_grids(a))} of {len(ORDER)}", {k: m[k] for k in ("n_candidates", "n_waters", "n_atoms_unknown_name")}, f"{time.time() - t0:.0f} s")
    log(a, "grid: all there" if len(done_grids(a)) == len(ORDER) else f"grid: {len(done_grids(a))} of {len(ORDER)} there")


def cmd_rows(a):
    arch, seeds = CO.arch_seeds("h4")
    a2 = SimpleNamespace(features=os.path.join(a.more, "cand"))
    stored = np.load(os.path.join(a.work, "scores", "v2_B_h4.npz"))
    for T in FIVE:
        todo = [e for e in done_grids(a) if e in MS.extras_for("F", (T,)) and not os.path.exists(os.path.join(a.more, "cand", "rows", T, f"{e}.npz"))]
        if not todo:
            continue
        os.makedirs(os.path.join(a.more, "cand", "rows", T), exist_ok=True)
        mods = [CO.model(a.runs, "ci_only", T, "B", arch, s) for s in seeds]
        score = lambda c: np.stack([CO.margin(CO.inputs(c["X"], c["phys"], "B"), d["mu"], d["sd"], W) for d, W in mods]).astype(np.float32)  # noqa: E731
        assert all(T not in set(d["train_pids"]) and set(d["train_pids"]) <= set(FIVE) for d, _ in mods)  # T's networks: the other four of the five, no extra
        worst = float(np.abs(score(np.load(os.path.join(a.features, f"{T}_candidates.npz"))) - stored[T]).max())
        assert worst < 1e-3, (T, worst)  # this scoring path gives T's stored scores
        for e in todo:
            assert not MS.leaks([s for s in FIVE if s != T] + [e], (T,))
            t0, c = time.time(), np.load(cand_file(a, e))
            m = score(c)
            pool, X, lab = CO.stage2_rows(a2, PO, e, m, c["water_xyz"].astype(np.float64))
            PO._P.pop(e, None)
            f = os.path.join(a.more, "cand", "rows", T, f"{e}.npz")
            np.savez(f + ".tmp.npz", X=X.astype(np.float32), lab=lab.astype(np.int8), n_cand=len(c["xyz"]))
            os.replace(f + ".tmp.npz", f)
            log(a, "rows", T, e, f"{len(pool):,} of {len(c['xyz']):,} points, on a water {int((lab == 1).sum()):,}", f"{time.time() - t0:.0f} s")


def cmd_fit(a):
    E = CO.Evidence(a.work, a.features)
    outer, nested = np.load(os.path.join(a.work, "scores", "v2_B_h4.npz")), np.load(os.path.join(a.work, "scores", "v2pair_B_h4.npz"))
    stored = np.load(os.path.join(a.work, RC.RUNS[0][1]))
    D0 = RC.load_lists(a, E, *RC.RUNS[0][1:])
    ways = lambda D: {"as placed": {T: D[T]["orig"] for T in FIVE}, "after the step": {T: RC.step(D[T], *RC.NEW)[0] for T in FIVE}}  # noqa: E731
    base = {w: RC.tallied(E, p) for w, p in ways(D0).items()}
    used = {T: allowed(a, T, a.set) for T in FIVE}
    tag = f"{a.set}_n{max(len(v) for v in used.values())}" + (f"_r{a.refits}" if a.refits != 5 else "")
    os.makedirs("data/pilots", exist_ok=True)
    part = f"data/pilots/p12_{tag}_stage2.npz"
    S2 = dict(np.load(part)) if os.path.exists(part) else {}
    D, info = {}, {}
    for T in a.only or FIVE:
        t0 = time.time()
        X0, lab0, pool, XT, p = CO.stage2_data(a, PO, E, outer, nested, T)
        if f"{T}|q" not in S2:
            R = [np.load(os.path.join(a.more, "cand", "rows", T, f"{e}.npz")) for e in used[T]]
            X, lab = np.vstack([X0] + [r["X"] for r in R]), np.concatenate([lab0] + [r["lab"].astype(lab0.dtype) for r in R])
            del R
            q, acc = CO.stage2_fit(E.cand[T]["xyz"], X, lab, pool, XT, p, "rest", range(a.refits))[:2]
            S2.update({f"{T}|i": acc, f"{T}|pool": pool, f"{T}|q": q.astype(np.float32), f"{T}|rows": np.array([len(X0), len(X)])})
            np.savez_compressed(part + ".tmp.npz", **S2)
            os.replace(part + ".tmp.npz", part)
            del X
        q, acc = S2[f"{T}|q"].astype(np.float64), S2[f"{T}|i"]
        D[T] = RC.site_inputs(E.cand[T]["xyz"], acc, pool, q, p, E.S[T]["heavy_tree"])
        info[T] = {"extras": used[T], "rows": [int(v) for v in S2[f"{T}|rows"]], "same as the stored list": float(np.mean(np.isin(acc[:N[T]], stored[f"{T}|i"][:N[T]])))}
        log(a, "fit", tag, T, f"{len(used[T])} extras, rows {info[T]['rows'][0]:,} -> {info[T]['rows'][1]:,}", f"same points as the stored list {100 * info[T]['same as the stored list']:.1f}%", f"{time.time() - t0:.0f} s")
    if a.only:
        return
    out = {"set": a.set, "refits": a.refits, "structures": info}
    for w, pos in ways(D).items():
        by = RC.tallied(E, pos)
        t, b, v = RC.total(by), RC.total(base[w]), RC.verdict(by, base[w])
        out[w] = {"deposited": t["found"], "map": t["map_found"], "stored deposited": b["found"], "stored map": b["map_found"], "gain": v["gain"], "kept": v["kept"], "failed": v["failed"],
                  "new on density %": round(100 * t["new_density"] / t["new"], 1), "stored new on density %": round(100 * b["new_density"] / b["new"], 1),
                  "per structure": {T: [by[T]["found"] - base[w][T]["found"], by[T]["map_found"] - base[w][T]["map_found"]] for T in FIVE}}
        log(a, "RESULT", tag, w, f"deposited {t['found']} ({t['found'] - b['found']:+d}) map {t['map_found']} ({t['map_found'] - b['map_found']:+d}) both {v['gain']:+d} kept {v['kept']}", out[w]["per structure"])
    os.makedirs(os.path.join(HERE, "p12_results"), exist_ok=True)
    json.dump(out, open(os.path.join(HERE, "p12_results", f"{tag}.json"), "w"), indent=1)


def cmd_status(a):
    g = done_grids(a)
    print(f"grids {len(g)} of {len(ORDER)}:", " ".join(g))
    print("next:", next((e for e in ORDER if e not in g), "none"))
    for T in FIVE:
        print(T, "rows of", len(allowed(a, T, "F")), "extras;", "other species:", len(allowed(a, T, "S")))
    d = os.path.join(HERE, "p12_results")
    for f in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        j = json.load(open(os.path.join(d, f)))
        print(f, {w: (j[w]["deposited"], j[w]["map"], j[w]["gain"], j[w]["kept"]) for w in ("as placed", "after the step")})


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["grid", "rows", "fit", "status"])
    ap.add_argument("--more", default="data/more")
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--labels", default="v2")
    ap.add_argument("--runs", default="data/runs_cionly_v2")
    ap.add_argument("--dowser-dir", default=os.environ.get("DOWSER_DIR"))
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--first", type=int, default=0, help="grid: only the first so many of the order")
    ap.add_argument("--set", default="F", choices=["0", "S", "F"])
    ap.add_argument("--refits", type=int, default=5)
    ap.add_argument("--only", nargs="*", default=None, help="fit: these structures only (no tally)")
    a = ap.parse_args()
    {"grid": cmd_grid, "rows": cmd_rows, "fit": cmd_fit, "status": cmd_status}[a.cmd](a)
