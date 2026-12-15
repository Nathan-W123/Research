"""Where do the false waters sit? Diagnostic on existing models; no training.

Places waters exactly as evaluate.py does (5-seed ensemble p, greedy NMS 2.8 A, p >= 0.5),
then describes every placed water:

  hit    within 1 A of an internal crystal water
  edge   within 1 A of a crystal water that is not internal (neither recovered nor false)
  false  no crystal water of any kind within 1 A

For each one: distance to the nearest crystal water, the cavity it sits in (connected
candidate points) and how many crystal waters that cavity holds, neighbouring placed
waters, model score, seed spread, the physics features already in model B, and three
candidate inputs that model B does not have:

  free3   candidate points within 3 A (how much room the water has; low = tightly held)
  bz      mean B-factor of atoms within 6 A, as a z-score within the structure
  carbon  share of heavy atoms within 4.5 A that are carbon (how greasy the lining is)

  python3 scripts/diagnose_false.py --out results/false_waters
"""
import argparse
import json
import os
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
from evaluate import MATCH_R, load_cands, nms_accept, predict_cands  # noqa: E402
from train import SEEDS  # noqa: E402

HB_R = 3.5  # neighbour distance for "could hydrogen-bond"


def cavities(xyz, r=0.75):
    """Connected components of the candidate grid (0.5 A spacing; face + edge neighbours)."""
    pairs = cKDTree(xyz).query_pairs(r, output_type="ndarray")
    n = len(xyz)
    g = coo_matrix((np.ones(len(pairs), np.int8), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    return connected_components(g, directed=False)[1]


def load_env(tmp, pid):
    s = C.read_structure(os.path.join(tmp, f"{pid}_clean.pdb"))
    b = np.array([float(line[60:66]) for line in s["lines"]])
    bz = (b - b.mean()) / (b.std() if b.std() > 0 else 1.0)
    return s["xyz"], s["el"] == "C", bz


def describe(c, p, sd, env, t=0.5):
    xyz = c["xyz"]
    acc = nms_accept(xyz, p)
    acc = acc[p[acc] >= t]
    wat, pos = c["water"], c["pos"]
    if len(acc) == 0:
        return np.full(len(pos), np.inf), None
    xa = xyz[acc]
    tc = cKDTree(xyz)
    comp = cavities(xyz)
    d_any = cKDTree(wat).query(xa)[0] if len(wat) else np.full(len(xa), np.inf)
    d_int = cKDTree(pos).query(xa)[0] if len(pos) else np.full(len(xa), np.inf)
    kind = np.where(d_int <= MATCH_R, "hit", np.where(d_any <= MATCH_R, "edge", "false"))
    ta = cKDTree(xa)
    d_pos = ta.query(pos)[0] if len(pos) else np.zeros(0)  # crystal water -> nearest placed water

    # crystal waters per cavity: each internal crystal water joins the cavity of its nearest candidate
    n_comp = comp.max() + 1
    cav_crystal = np.zeros(n_comp, int)
    if len(pos):
        dc, ic = tc.query(pos)
        np.add.at(cav_crystal, comp[ic[dc <= 1.0]], 1)
    cav_points = np.bincount(comp, minlength=n_comp)

    balls = ta.query_ball_point(xa, HB_R)
    is_hit = kind == "hit"
    nb = np.array([len(x) - 1 for x in balls])
    nb_hit = np.array([int(is_hit[x].sum()) - int(is_hit[i]) for i, x in enumerate(balls)])

    exyz, is_c, bz = env
    te = cKDTree(exyz)
    near6 = te.query_ball_point(xa, 6.0)
    near45 = te.query_ball_point(xa, 4.5)
    ph = c["Z"][acc, -5:]  # dowser_E, esp, n_donor, n_acceptor, buried
    rec = {
        "kind": kind, "xyz": xa, "p": p[acc], "sd": sd[acc], "d_wat": d_any,
        "E": ph[:, 0], "esp": ph[:, 1], "polar": ph[:, 2] + ph[:, 3], "buried": ph[:, 4],
        "nb": nb, "nb_hit": nb_hit,
        "cav_points": cav_points[comp[acc]], "cav_crystal": cav_crystal[comp[acc]],
        "free3": tc.query_ball_point(xa, 3.0, return_length=True),
        "bz": np.array([bz[i].mean() if len(i) else 0.0 for i in near6]),
        "carbon": np.array([is_c[i].mean() if len(i) else 0.0 for i in near45]),
    }
    return d_pos, rec


def pct(x):
    return float(100 * np.mean(x)) if len(x) else float("nan")


def binned(v, edges, labels):
    idx = np.digitize(v, edges)
    return {lab: float(100 * np.mean(idx == i)) for i, lab in enumerate(labels)}


def summarise(R, d_pos):
    k = R["kind"]
    F, H = k == "false", k == "hit"
    n_pos = len(d_pos)
    s = {"n_internal_crystal": int(n_pos), "placed": int(len(k)), "hit": int(H.sum()),
         "edge": int((k == "edge").sum()), "false": int(F.sum()),
         "false_per_100": float(100 * F.sum() / max(n_pos, 1)),
         "recovered_pct_by_tolerance": {f"{t} A": pct(d_pos <= t) for t in (1.0, 1.5, 2.0)}}

    s["false_by_distance_to_nearest_crystal_water_pct"] = binned(
        R["d_wat"][F], [2.0, 3.5, 6.0], ["1-2 A (near miss)", "2-3.5 A (next to a water)", "3.5-6 A", "> 6 A (far from any)"])

    cav_idx = np.digitize(R["cav_crystal"], [1, 3, 11])
    s["by_cavity_crystal_waters"] = {}
    for i, lab in enumerate(["no crystal water", "1-2", "3-10", "> 10"]):
        m = cav_idx == i
        s["by_cavity_crystal_waters"][lab] = {
            "share_of_false_pct": float(100 * (F & m).sum() / max(F.sum(), 1)),
            "false": int((F & m).sum()), "hit": int((H & m).sum()),
            "false_per_hit": float((F & m).sum() / (H & m).sum()) if (H & m).sum() else None}

    def side(m):
        return {
            "n": int(m.sum()),
            "p_median": float(np.median(R["p"][m])), "p_gt_0.9_pct": pct(R["p"][m] > 0.9),
            "seed_sd_median": float(np.median(R["sd"][m])),
            "E_median": float(np.median(R["E"][m])),
            "polar_median": float(np.median(R["polar"][m])), "polar_le1_pct": pct(R["polar"][m] <= 1),
            "buried_median": float(np.median(R["buried"][m])),
            "no_placed_neighbour_pct": pct(R["nb"][m] == 0), "next_to_a_hit_pct": pct(R["nb_hit"][m] > 0),
            "free3_median": float(np.median(R["free3"][m])), "bz_median": float(np.median(R["bz"][m])),
            "carbon_median": float(np.median(R["carbon"][m])),
        }
    s["false_stats"], s["hit_stats"] = side(F), side(H)

    # how well one number separates hits from false waters among the placed waters
    # (0.5 = no better than chance; the sign says which way a hit leans)
    m = F | H
    auc = {}
    for name, v in [("model score p", R["p"]), ("Dowser energy", -R["E"]), ("polar partners", R["polar"]),
                    ("buriedness", R["buried"]), ("|ESP|", np.abs(R["esp"])),
                    ("placed neighbours within 3.5 A", R["nb"]),
                    ("free3 (room around the site)", -R["free3"]), ("bz (local B-factor)", -R["bz"]),
                    ("carbon share of lining", -R["carbon"])]:
        auc[name] = float(roc_auc_score(H[m], v[m]))
    s["auroc_hit_vs_false"] = auc

    cuts = {}
    for name, keep in [("p >= 0.9", R["p"] >= 0.9), ("polar partners >= 2", R["polar"] >= 2),
                       ("E <= -8 kcal/mol", R["E"] <= -8), ("local B-factor below structure mean", R["bz"] <= 0),
                       ("has a placed neighbour", R["nb"] >= 1)]:
        cuts[name] = {"false_removed_pct": pct(~keep[F]), "hits_lost_pct": pct(~keep[H])}
    s["simple_cuts"] = cuts
    return s


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--runs", default="data/runs")
    ap.add_argument("--tmp", default="data/features/tmp", help="cached *_clean.pdb")
    ap.add_argument("--splits", nargs="*", default=["xray_cv", "ci_out", "ci_loso"])
    ap.add_argument("--which", default="B")
    ap.add_argument("--arch", default="h4")
    ap.add_argument("--out", default="results/false_waters")
    a = ap.parse_args()

    folds = json.load(open(os.path.join(a.runs, "folds.json")))
    res = {}
    os.makedirs("data/diagnose", exist_ok=True)
    for split in a.splits:
        recs, dpos = [], []
        for f in [x for x in folds if x["split"] == split]:
            cands = load_cands(a.features, f["test"], a.which)
            sp = [predict_cands(a.runs, split, f["fold"], a.which, a.arch, sd, cands) for sd in SEEDS]
            for i, c in enumerate(cands):
                P = np.stack([s[i] for s in sp])
                d, r = describe(c, P.mean(0), P.std(0), load_env(a.tmp, c["pid"]))
                dpos.append(d)
                if r is not None:
                    recs.append(r)
            print(f"{split} {f['fold']}: {len(cands)} proteins", flush=True)
        R = {k: np.concatenate([r[k] for r in recs]) for k in recs[0]}
        res[split] = summarise(R, np.concatenate(dpos))
        np.savez_compressed(f"data/diagnose/{os.path.basename(a.out)}_{a.which}_{a.arch}_{split}.npz", **R)
    json.dump(res, open(a.out + ".json", "w"), indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
