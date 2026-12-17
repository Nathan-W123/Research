#!/usr/bin/env python3
"""Tally the waters of an outside predictor on the five Complex I structures with the project's rules.

An outside predictor places waters anywhere; the project's pipelines place them on the internal cavity grid only.
Region rule (the same for every method): a predicted water counts when a cavity grid point of the structure lies
within 0.45 A (xstruct.G_INT, the rule already used for waters carried in from other structures). Then, as in
rescore.py:
  recovered = internal reference water with a counted water within 1 A
  false     = counted water with no reference water of any kind within 1 A
under the structure's deposited waters and under the waters of all five structures.

The predictor's default output is cut at a score ("cap"), as HydraProt's own evaluation does (its notebook keeps the
waters of the default run, cap 0.05, with score >= cap); each cap gives one point. Each pipeline of the project is
compared with it at the same number of false waters:
  - where the predictor's caps bracket the pipeline's false count, the predictor's recovery is interpolated there
  - otherwise the pipeline's ordered list is cut at the predictor's nearest false count
gain = predictor's recovery minus the pipeline's, in points of the internal reference waters (positive: the outside
predictor recovers more). Read as a gain or a loss only when it is at least 1 point and at least four of the five
structures move that way (the rule of rescore.py, without seeds).

Input: <pred>/<ID>.npz as written by hydraprot_run.py (cap_005_xyz, cap_005_score: the default output and its scores;
cap_<c>_xyz for other caps: the last step of the predictor run again at that cap, shown beside the cut as a side check).

  python scripts/benchmark.py tally --pred data/benchmark/hp --name HydraProt
  python scripts/benchmark.py gate  --pred data/benchmark/hp_test --test-pdb data/benchmark/test_pdb
                                         # HydraProt on structures of its own test list, with its own evaluation rules,
                                         # beside the numbers of its notebook (test_sets_evaluation.ipynb)
  python scripts/benchmark.py selftest   # the project's reference pipeline written out as an outside predictor:
                                         # has to give the numbers of results_rescore/rescore.json; broken copies have to fail
"""
import argparse
import json
import os
import sys
import tempfile
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rescore as RS  # noqa: E402
import xstruct as XS  # noqa: E402
from evaluate import MATCH_R  # noqa: E402

CI, SETS = RS.CI, ("deposited", "all")
OURS = {"train/base/pub": "published pipeline (Model B, 2.8 Å apart)",
        "ctx/ref": "reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart)",
        "stage2/mean": "second stage, mean of five fits",
        "ab/Efull@2.4": "Dowser's energy alone, 2.4 Å apart, ties ordered by the energy"}
MIN_GAIN, SPLIT = RS.MIN_GAIN, "ci_out"
CUTS = (0.05, 0.08, 0.11, 0.15, 0.19, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95)
# HydraProt's notebook, 600 test structures, waters within 4 A of the protein: cap -> match radius -> (recall, precision)
PUBLISHED = {0.05: {1.5: (0.777, 0.469), 1.0: (0.679, 0.409), 0.5: (0.454, 0.274)},
             0.11: {1.5: (0.598, 0.621), 1.0: (0.547, 0.568), 0.5: (0.400, 0.416)},
             0.19: {1.5: (0.425, 0.747), 1.0: (0.401, 0.705), 0.5: (0.319, 0.560)}}
GATE_TOL = 0.05  # recall and precision at 1 A within 5 points of the notebook's (30 structures against 600)
AA = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}


def load_pred(folder, cuts=CUTS):
    """structure -> cap -> coordinates of the predicted waters: the default output cut at each score;
    and the same for the caps at which the predictor's last step was run again"""
    P, again = {}, {}
    for pid in CI:
        z = np.load(os.path.join(folder, f"{pid}.npz"))
        xyz, sc = z["cap_005_xyz"].astype(np.float64).reshape(-1, 3), z["cap_005_score"].astype(np.float64)
        P[pid] = {c: xyz[sc >= c] for c in cuts}
        again[pid] = {int(k[4:7]) / 100.0: z[k].astype(np.float64).reshape(-1, 3) for k in z.files if k.startswith("cap_") and k.endswith("_xyz") and k != "cap_005_xyz"}
    common = sorted(set.intersection(*(set(v) for v in again.values()))) if again else []
    return P, list(cuts), {pid: {c: v[c] for c in common} for pid, v in again.items()}, common


def tally_pred(w, cand, ref):
    """one structure, one cap, one reference: the project's tally of the waters inside the region, and beside it the
    recovery when every predicted water may recover (rec_any) and the predictor's own kind of numbers on all waters"""
    wa, wi, _ = ref
    inside = cKDTree(cand["xyz"]).query(w)[0] <= XS.G_INT if len(w) else np.zeros(0, bool)
    t = RS.tally(w[inside], ref)
    t["predicted"], t["in_region"] = int(len(w)), int(inside.sum())
    if len(w):
        tw = cKDTree(w)
        t["rec_any"] = int((tw.query(wi)[0] <= MATCH_R).sum())
        t["all_n"], t["all_rec"] = int(len(wa)), int((tw.query(wa)[0] <= MATCH_R).sum())
        t["all_true"] = int((cKDTree(wa).query(w)[0] <= MATCH_R).sum())
    else:
        t.update(rec_any=0, all_n=int(len(wa)), all_rec=0, all_true=0)
    return t


def pred_points(P, caps, cand, refs):
    """cap -> reference -> {pooled counts, by_structure}"""
    out = {}
    for c in caps:
        out[c] = {}
        for ref in SETS:
            by = {pid: tally_pred(P[pid][c], cand[pid], refs[pid][ref]) for pid in CI}
            out[c][ref] = {**{k: int(sum(v[k] for v in by.values())) for k in next(iter(by.values()))}, "by_structure": by}
    return out


def our_lists(place, rows, name):
    t = rows[name]["t"]
    L = {}
    for pid in CI:
        idx, s = place[f"{name}|ens|{pid}|i"], place[f"{name}|ens|{pid}|s"]
        L[pid] = (idx, s)
    return L, t


def same_false(ext, tl, cv, key="rec"):
    """ext: the predictor's (false, recovered) per cap; tl: the pipeline's tally at its own threshold; cv: its curve"""
    f, r = np.array([e["false"] for e in ext], float), np.array([e[key] for e in ext], float)
    o = np.argsort(f, kind="stable")
    f, r, n = f[o], r[o], tl["n_int"]
    if f[0] <= tl["false"] <= f[-1]:
        at, e, ours, how = float(tl["false"]), float(np.interp(tl["false"], f, r)), float(tl["rec"]), "predictor's cap interpolated at the pipeline's false count"
    else:
        at = float(f[-1] if tl["false"] > f[-1] else f[0])
        e = float(r[-1] if tl["false"] > f[-1] else r[0])
        if len(cv["false"]) == 0 or at > cv["false"][-1]:
            return None
        ours = float(np.interp(at, cv["false"], cv["rec"]))
        how = "pipeline's list cut at the predictor's false count at its " + ("lowest" if tl["false"] > f[-1] else "highest") + " cap"
    return {"at_false": at, "predictor": 100.0 * e / n, "pipeline": 100.0 * ours / n, "gain": 100.0 * (e - ours) / n, "how": how}


def reading(g, by):
    v = [x["gain"] for x in by.values() if x is not None]
    up, down = sum(x > 0 for x in v), sum(x < 0 for x in v)
    if g is None:
        return "not comparable"
    if abs(g["gain"]) >= MIN_GAIN and (up if g["gain"] > 0 else down) >= 4:
        return "predictor ahead" if g["gain"] > 0 else "pipeline ahead"
    return "unclear"


def compare(pts, caps, cand, refs, place, rows):
    out = {}
    for name in OURS:
        if f"{name}|ens|{CI[0]}|i" not in place:
            continue
        L, t = our_lists(place, rows, name)
        T = RS.tallies(L, t, cand, refs)
        out[name] = {"label": OURS[name], "t": t, "curve": {}}
        for ref in SETS:
            cv = RS.curve(L, cand, refs, ref)
            k = np.unique(np.linspace(0, len(cv["false"]) - 1, 400).astype(int)) if len(cv["false"]) else np.array([], int)
            out[name]["curve"][ref] = {"false": cv["false"][k].tolist(), "rec": (100.0 * cv["rec"][k] / cv["n_int"]).tolist()}  # for the figure
            o = {"pipeline": {k: v for k, v in T[ref].items() if k != "by_structure"}}
            for key, tag in (("rec", "region"), ("rec_any", "any")):
                g = same_false([pts[c][ref] for c in caps], T[ref], RS.curve(L, cand, refs, ref), key)
                by = {pid: same_false([pts[c][ref]["by_structure"][pid] for c in caps], T[ref]["by_structure"][pid], RS.curve(L, cand, refs, ref, pid), key) for pid in CI}
                o[tag] = {"pooled": g, "by_structure": by, "structures_predictor_ahead": sum(x is not None and x["gain"] > 0 for x in by.values()),
                          "reading": reading(g, by)}
            out[name][ref] = o
    return out


def load_project(a):
    ns = SimpleNamespace(features=a.features, work=a.work)
    cand = RS.load_cands(ns)
    refs = RS.ref_sets(cand, dict(np.load(os.path.join(a.work, "refs.npz"))))
    place = np.load(os.path.join(a.work, f"place_{SPLIT}.npz"))
    res = json.load(open(os.path.join(a.rescore, "rescore.json")))
    return cand, refs, place, res["splits"][SPLIT]


def run_tally(a, pred, name, cuts=CUTS):
    cand, refs, place, S = load_project(a)
    P, caps, again, caps2 = load_pred(pred, cuts)
    pts = pred_points(P, caps, cand, refs)
    pts2 = pred_points(again, caps2, cand, refs) if caps2 else {}
    strip = lambda t: {k: v for k, v in t.items() if k != "by_structure"}  # noqa: E731
    return {"predictor": name, "split": RS.SPLITS[SPLIT], "region_radius": XS.G_INT, "match_radius": MATCH_R, "caps": caps,
            "points": {f"{c:.2f}": pts[c] for c in caps}, "comparisons": compare(pts, caps, cand, refs, place, S["rows"]),
            "last_step_again": {f"{c:.2f}": {ref: strip(pts2[c][ref]) for ref in SETS} for c in caps2}}


def nf(x):
    return f"{x:,}"


def render(J):
    name, caps = J["predictor"], J["caps"]
    L = [f"# {name} on the five Complex I structures, tallied with the project's rules", "",
         f"Region rule: a predicted water counts when a cavity grid point lies within {J['region_radius']} Å. Recovered = internal "
         f"reference water with a counted water within {J['match_radius']:.0f} Å; false = counted water with no reference water within "
         f"{J['match_radius']:.0f} Å. Split of the project's pipelines: {J['split']}.", "",
         f"## {name} at each score cut-off", "",
         "| cap | predicted | in the region | recovered, deposited | false, deposited | recovered, all five | false, all five | all deposited waters found within 1 Å | predicted waters on a deposited water |",
         "|---|---|---|---|---|---|---|---|---|"]
    for c in caps:
        d, f = J["points"][f"{c:.2f}"]["deposited"], J["points"][f"{c:.2f}"]["all"]
        L.append(f"| {c:.2f} | {nf(d['predicted'])} | {nf(d['in_region'])} | {100 * d['rec'] / d['n_int']:.1f}% ({nf(d['rec'])} of {nf(d['n_int'])}) | {nf(d['false'])} | "
                 f"{100 * f['rec'] / f['n_int']:.1f}% ({nf(f['rec'])} of {nf(f['n_int'])}) | {nf(f['false'])} | "
                 f"{100 * d['all_rec'] / d['all_n']:.1f}% ({nf(d['all_rec'])} of {nf(d['all_n'])}) | {100 * d['all_true'] / max(d['predicted'], 1):.1f}% ({nf(d['all_true'])} of {nf(d['predicted'])}) |")
    L += ["", "## Against the project's pipelines at the same number of false waters", "",
          f"Gain = {name}'s recovery minus the pipeline's, in points. Region: only {name}'s waters inside the region can recover; any: all of them can (kinder to {name}).", "",
          "| pipeline | water set | false waters at the comparison | " + name + " | pipeline | gain | structures with " + name + " ahead | reading | gain, any | how |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for n, C in J["comparisons"].items():
        for ref in SETS:
            g, h = C[ref]["region"], C[ref]["any"]
            if g["pooled"] is None:
                L.append(f"| {C['label']} | {RS.SETS[ref]} | not comparable |  |  |  |  |  |  |  |")
                continue
            p = g["pooled"]
            L.append(f"| {C['label']} | {RS.SETS[ref]} | {nf(int(round(p['at_false'])))} | {p['predictor']:.1f}% | {p['pipeline']:.1f}% | {p['gain']:+.1f} | "
                     f"{g['structures_predictor_ahead']} of 5 | {g['reading']} | {h['pooled']['gain']:+.1f} | {p['how']} |")
    if J["last_step_again"]:
        L += ["", f"## Side check: the cut of the default output against {name}'s last step run again at that cap", "",
              "| cap | in the region, cut | in the region, run again | recovered, deposited: cut | run again | false, deposited: cut | run again |", "|---|---|---|---|---|---|---|"]
        for c, v in J["last_step_again"].items():
            if c not in J["points"]:
                continue
            x, y = J["points"][c]["deposited"], v["deposited"]
            L.append(f"| {c} | {nf(x['in_region'])} | {nf(y['in_region'])} | {nf(x['rec'])} | {nf(y['rec'])} | {nf(x['false'])} | {nf(y['false'])} |")
    return "\n".join(L) + "\n"


def read_pdb(path):
    """waters (oxygen), and the atoms HydraProt's evaluation measures the 4 A from: standard residues, no hydrogens, first conformer"""
    W, A = [], []
    for line in open(path):
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM", "HETATM")):
            continue
        xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        res, el = line[17:20], (line[76:78].strip() or line[12:14].strip()).upper()
        if line.startswith("HETATM") and res in ("HOH", "WAT", "TIP") and line[13] == "O":
            W.append(xyz)
        elif line.startswith("ATOM") and res in AA and el != "H" and line[16] in " A":
            A.append(xyz)
    return np.array(W).reshape(-1, 3), np.array(A).reshape(-1, 3)


def one_to_one(pred, true, r):
    """pairs within r, closest pairs first, every water used once"""
    if not len(pred) or not len(true):
        return 0
    d = cKDTree(pred).sparse_distance_matrix(cKDTree(true), r, output_type="coo_matrix")
    used_p, used_t, n = set(), set(), 0
    for k in np.argsort(d.data, kind="stable"):
        i, j = int(d.row[k]), int(d.col[k])
        if i not in used_p and j not in used_t:
            used_p.add(i)
            used_t.add(j)
            n += 1
    return n


def _pairs_round(idx, dmin, darg, matched):
    """port of HydraProt's matching_points (utils/utils.py): each crystal water takes its nearest prediction; when several
    take the same one, the closest keeps it and the others look again in the next round"""
    dup, settled = [], []
    for i in idx:
        if i in dup or i in settled:
            continue
        same = np.where(darg == darg[i])[0]
        if len(same) == 1:
            matched.append([i, darg[i]])
            continue
        k = same[np.argmin(dmin[same])]
        matched.append([k, darg[k]])
        dup += same[same != k].tolist()
        settled.append(k)
    return matched, dup


def authors_match(true, pred, r):
    """port of HydraProt's match_waters (utils/utils.py), written here from its source, for its evaluation's counts"""
    if not len(true) or not len(pred):
        return 0
    d = np.sqrt(((true[:, None, :] - pred[None, :, :]) ** 2).sum(-1))
    dmin, darg = d.min(1), d.argmin(1).copy()
    darg[dmin > r] = -1
    matched, dup = _pairs_round(np.where(dmin <= r)[0], dmin, darg, [])
    while len(dup):
        m = np.array(matched)
        dr = d.copy()
        dr[m[:, 0], :], dr[:, m[:, 1]] = 100, 100
        dmin, darg = dr.min(1), dr.argmin(1)
        if not (dmin <= r).any():
            break
        darg[dmin > r] = -1
        matched, dup = _pairs_round(np.where(dmin <= r)[0], dmin, darg, matched)
    return len(matched)


def cmd_gate(a):
    """HydraProt on structures of its own test list, by the rules of its notebook: crystal and predicted waters within
    4 A of the protein, one-to-one matches, counts pooled over the structures"""
    ids = sorted(f[:-4] for f in os.listdir(a.pred) if f.endswith(".npz") and os.path.exists(os.path.join(a.test_pdb, f[:-4] + ".pdb")))
    tot = {c: {r: [0, 0, 0] for r in (1.5, 1.0, 0.5)} for c in PUBLISHED}
    mine = {c: {r: 0 for r in (1.5, 1.0, 0.5)} for c in PUBLISHED}  # second route: closest pairs first
    per = []  # per structure at cap 0.05 and 1 A: what the pooled numbers are made of
    for pid in ids:
        z = np.load(os.path.join(a.pred, f"{pid}.npz"))
        W, A = read_pdb(os.path.join(a.test_pdb, f"{pid}.pdb"))
        t = cKDTree(A)
        W = W[t.query(W)[0] <= 4.0]
        # as the authors' evaluation reads them back from the PDB file HydraProt writes: coordinates to 3 decimals, scores to 2
        xyz, sc = np.round(z["cap_005_xyz"].astype(float).reshape(-1, 3), 3), np.round(z["cap_005_score"].astype(float), 2)
        for c in PUBLISHED:
            p = xyz[sc >= c]
            p = p[t.query(p)[0] <= 4.0] if len(p) else p
            for r in tot[c]:
                m = tot[c][r]
                m[0], m[1], m[2] = m[0] + authors_match(W, p, r), m[1] + len(p), m[2] + len(W)
                mine[c][r] += one_to_one(p, W, r)
                if c == 0.05 and r == 1.0:
                    tp = authors_match(W, p, r)
                    per.append((pid, len(A), len(W), len(p), tp))
    print(f"HydraProt on {len(ids)} structures of its own test list ({tot[0.05][1.0][2]:,} crystal waters within 4 Å of the protein)")
    print("| cap | match radius | recall, here | recall, its notebook (600 structures) | precision, here | precision, its notebook | matches, authors' rule | matches, closest pairs first |")
    print("|---|---|---|---|---|---|---|---|")
    ok = len(ids) > 0
    for c in PUBLISHED:
        for r in (1.5, 1.0, 0.5):
            tp, npred, ntrue = tot[c][r]
            rec, pre = tp / max(ntrue, 1), tp / max(npred, 1)
            print(f"| {c:.2f} | {r} Å | {rec:.3f} | {PUBLISHED[c][r][0]:.3f} | {pre:.3f} | {PUBLISHED[c][r][1]:.3f} | {tp:,} | {mine[c][r]:,} |")
            if r == 1.0:
                ok &= abs(rec - PUBLISHED[c][r][0]) <= GATE_TOL and abs(pre - PUBLISHED[c][r][1]) <= GATE_TOL
    print("\nPer structure, cap 0.05, 1 Å:\n| structure | protein atoms | crystal waters within 4 Å | per 100 atoms | predicted within 4 Å | recall | precision |\n|---|---|---|---|---|---|---|")
    for pid, na, nw, npred, tp in per:
        print(f"| {pid} | {na:,} | {nw:,} | {100 * nw / max(na, 1):.1f} | {npred:,} | {tp / max(nw, 1):.3f} | {tp / max(npred, 1):.3f} |")
    print(f"gate (recall and precision at 1 Å within {GATE_TOL:.2f} of the notebook at every cap):", "PASS" if ok else "FAIL")
    return 0 if ok else 1


INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
FIG_SERIES = (("HydraProt", "#257de0"), ("stage2/mean", "#f47230"), ("ctx/ref", "#00b894"), ("ab/Efull@2.4", "#f2a600"))  # fixed slot order


def figure(a):
    """recovery against false waters: the predictor at each score cut-off, the pipelines along their ordered lists"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    J = json.load(open(os.path.join(a.out, "benchmark.json")))
    name = J["predictor"]
    fig, axs = plt.subplots(1, 2, figsize=(13, 6.2), sharey=True)
    words = {"deposited": "the deposited waters of each structure", "all": "the waters of all five structures"}
    for ax, ref in zip(axs, SETS):
        right = 0
        for key, col in FIG_SERIES:
            if key == "HydraProt":
                P = [J["points"][f"{c:.2f}"][ref] for c in J["caps"]]
                x, y = [p["false"] for p in P], [100.0 * p["rec"] / p["n_int"] for p in P]
                lab = f"{name}, one dot per score cut ({J['caps'][0]:.2f} to {J['caps'][-1]:.2f})"
                ax.plot(x, y, "-", color=col, lw=2, zorder=3)
                ax.plot(x, y, "o", ms=8, color=col, mec="white", mew=2, zorder=4)
                ax.annotate(f"cut {J['caps'][0]:.2f}", (x[0], y[0]), xytext=(9, -4), textcoords="offset points", ha="left", va="top", fontsize=9, color=INK)
                right = max(right, max(x))
            else:
                if key not in J["comparisons"]:
                    continue
                C = J["comparisons"][key]
                x, y, lab = C["curve"][ref]["false"], C["curve"][ref]["rec"], C["label"]
                ax.plot(x, y, "-", color=col, lw=2, zorder=2)
                pt = C[ref]["pipeline"]
                ax.plot(pt["false"], 100.0 * pt["rec"] / pt["n_int"], "o", ms=8, color=col, mec="white", mew=2, zorder=4)
                right = max(right, pt["false"])
            ax.plot([], [], "-o", color=col, lw=2, ms=8, mec="white", mew=2, label=lab)
        ax.set_xlim(0, 1.25 * right)  # the energy list runs on far past every operating point
        ax.set_ylim(0, None)
        ax.set_title(f"tallied against {words[ref]}", fontsize=10.5, loc="left", color=INK)
        ax.set_xlabel("false waters placed in the five structures (no reference water within 1 Å)", fontsize=9.5, color=INK2)
        ax.grid(color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=0, labelcolor=INK2)
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_color(GRID)
    axs[0].set_ylabel("internal reference waters recovered within 1 Å (%)", fontsize=9.5, color=INK2)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=2, frameon=False, fontsize=9.5, labelcolor=INK)
    fig.suptitle(a.title or f"{name} against the project's pipelines on the five Complex I structures (dot = operating point)", x=0.01, ha="left", fontsize=12, color=INK)
    fig.tight_layout(rect=(0, 0.1, 1, 0.96))
    fig.savefig(os.path.join(a.out, "benchmark_curves.png"), dpi=200, facecolor="white")
    print("wrote", os.path.join(a.out, "benchmark_curves.png"))


def cmd_tally(a):
    J = run_tally(a, a.pred, a.name)
    text = render(J)  # rendered before any file is opened
    os.makedirs(a.out, exist_ok=True)
    json.dump(J, open(os.path.join(a.out, "benchmark.json"), "w"), indent=1)
    open(os.path.join(a.out, "benchmark.md"), "w").write(text)
    print(text)


def write_as_predictor(folder, cand, place, name, caps, shift=0.0, drop=None):
    """a pipeline of the project written in the outside predictor's file format: its waters with score >= cap"""
    for pid in CI:
        idx, s = place[f"{name}|ens|{pid}|i"], place[f"{name}|ens|{pid}|s"]
        on = s >= caps[0]
        xyz, sc = cand[pid]["xyz"][idx[on]] + np.array([shift, 0.0, 0.0]), s[on]
        if drop == pid:
            xyz, sc = xyz[:0], sc[:0]
        # the scores are written in double precision: a cut at 0.5 of single-precision scores would not be the pipeline's cut
        np.savez_compressed(os.path.join(folder, f"{pid}.npz"), cap_005_xyz=xyz.astype(np.float32), cap_005_score=sc.astype(np.float64))


def selftest_once(a, cand, place, S, shift=0.0, drop=None):
    """problems found when the reference pipeline is tallied as an outside predictor"""
    name, caps, bad = "ctx/ref", [0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95], []
    with tempfile.TemporaryDirectory() as tmp:
        write_as_predictor(tmp, cand, place, name, caps, shift, drop)
        J = run_tally(a, tmp, "self", caps)
    for ref in SETS:
        got, want = J["points"]["0.50"][ref], S["rows"][name]["refs"][ref]
        for k in ("placed", "false", "rec", "n_int"):
            if got[k] != want[k]:
                bad.append(f"{ref} {k}: {got[k]} against {want[k]} in rescore.json")
        if got["in_region"] != got["predicted"]:
            bad.append(f"{ref}: {got['predicted'] - got['in_region']} of the pipeline's own waters fall outside the region")
        me = J["comparisons"][name][ref]["region"]["pooled"]
        if me is None or abs(me["gain"]) > 1e-9:
            bad.append(f"{ref}: the pipeline against itself gives a gain of {None if me is None else me['gain']}")
        want = S["comparisons"][f"{name}|ab/Efull@2.4"][ref]
        g = J["comparisons"]["ab/Efull@2.4"][ref]["region"]
        if g["pooled"] is None or abs(g["pooled"]["gain"] - want["gain"]) > 1e-9:
            bad.append(f"{ref}: gain over the energy baseline {None if g['pooled'] is None else g['pooled']['gain']} against {want['gain']}")
        for pid in CI:
            x = g["by_structure"][pid]
            if x is None or abs(x["gain"] - want["gain_by_structure"][pid]) > 1e-9:
                bad.append(f"{ref} {pid}: gain over the energy baseline {None if x is None else x['gain']} against {want['gain_by_structure'][pid]}")
    return bad, J


def cmd_selftest(a):
    cand, refs, place, S = load_project(a)
    bad, J = selftest_once(a, cand, place, S)
    for b in bad:
        print("  ", b)
    print(f"reference pipeline written out as an outside predictor: {'same numbers as rescore.json' if not bad else 'DIFFERENT'} "
          f"(tallies under both water sets, the gain over the energy baseline pooled and per structure, the gain against itself)")
    ok = not bad
    for label, kw in (("every water moved by 0.6 Å", {"shift": 0.6}), ("the waters of 7R44 removed", {"drop": "7R44"})):
        b, _ = selftest_once(a, cand, place, S, **kw)
        print(f"broken copy, {label}: {'caught (' + str(len(b)) + ' differences)' if b else 'NOT CAUGHT'}")
        ok &= bool(b)
    print("selftest:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["tally", "selftest", "gate", "figure"])
    ap.add_argument("--title", default="")
    ap.add_argument("--pred", default="data/benchmark/hp")
    ap.add_argument("--name", default="HydraProt")
    ap.add_argument("--test-pdb", default="data/benchmark/test_pdb")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--work", default="data/rescore")
    ap.add_argument("--rescore", default="results_rescore")
    ap.add_argument("--out", default="results_benchmark")
    a = ap.parse_args()
    return {"tally": cmd_tally, "selftest": cmd_selftest, "gate": cmd_gate, "figure": figure}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
