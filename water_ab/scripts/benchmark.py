#!/usr/bin/env python3
"""Tally the waters of an outside predictor on the five Complex I structures with the project's rules.

An outside predictor places waters anywhere; the project's pipelines place them on the internal cavity grid only.
Region rule (the same for every method): a predicted water counts when a cavity grid point of the structure lies
within 0.45 A (xstruct.G_INT, the rule already used for waters carried in from other structures). Then, as in
rescore.py:
  recovered = internal reference water with a counted water within 1 A
  false     = counted water with no reference water of any kind within 1 A
under the structure's deposited waters and under the waters of all five structures.

The predictor's score cut-off ("cap") gives one point per cap. Each pipeline of the project is compared with it at
the same number of false waters:
  - where the predictor's caps bracket the pipeline's false count, the predictor's recovery is interpolated there
  - otherwise the pipeline's ordered list is cut at the predictor's nearest false count
gain = predictor's recovery minus the pipeline's, in points of the internal reference waters (positive: the outside
predictor recovers more). Read as a gain or a loss only when it is at least 1 point and at least four of the five
structures move that way (the rule of rescore.py, without seeds).

Input: <pred>/<ID>.npz as written by hydraprot_run.py (cap_<c>_xyz, cap_<c>_score).

  python scripts/benchmark.py tally --pred data/benchmark/hp --name HydraProt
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


def load_pred(folder):
    """structure -> cap -> coordinates of the predicted waters"""
    P = {}
    for pid in CI:
        z = np.load(os.path.join(folder, f"{pid}.npz"))
        P[pid] = {int(k[4:7]) / 100.0: z[k].astype(np.float64).reshape(-1, 3) for k in z.files if k.startswith("cap_") and k.endswith("_xyz")}
    caps = sorted(set.intersection(*(set(v) for v in P.values())))
    return P, caps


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
        out[name] = {"label": OURS[name], "t": t}
        for ref in SETS:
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


def run_tally(a, pred, name):
    cand, refs, place, S = load_project(a)
    P, caps = load_pred(pred)
    pts = pred_points(P, caps, cand, refs)
    return {"predictor": name, "split": RS.SPLITS[SPLIT], "region_radius": XS.G_INT, "match_radius": MATCH_R, "caps": caps,
            "points": {f"{c:.2f}": pts[c] for c in caps}, "comparisons": compare(pts, caps, cand, refs, place, S["rows"])}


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
    return "\n".join(L) + "\n"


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
        out = {}
        for c in caps:
            on = s >= c
            xyz = cand[pid]["xyz"][idx[on]] + np.array([shift, 0.0, 0.0])
            if drop == (pid, c):
                xyz = xyz[:0]
            out[f"cap_{int(round(100 * c)):03d}_xyz"], out[f"cap_{int(round(100 * c)):03d}_score"] = xyz.astype(np.float32), s[on].astype(np.float32)
        np.savez_compressed(os.path.join(folder, f"{pid}.npz"), **out)


def selftest_once(a, cand, place, S, shift=0.0, drop=None):
    """problems found when the reference pipeline is tallied as an outside predictor"""
    name, caps, bad = "ctx/ref", [0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95], []
    with tempfile.TemporaryDirectory() as tmp:
        write_as_predictor(tmp, cand, place, name, caps, shift, drop)
        J = run_tally(a, tmp, "self")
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
    for label, kw in (("every water moved by 0.6 Å", {"shift": 0.6}), ("the waters of 7R44 removed at cap 0.5", {"drop": ("7R44", 0.5)})):
        b, _ = selftest_once(a, cand, place, S, **kw)
        print(f"broken copy, {label}: {'caught (' + str(len(b)) + ' differences)' if b else 'NOT CAUGHT'}")
        ok &= bool(b)
    print("selftest:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["tally", "selftest"])
    ap.add_argument("--pred", default="data/benchmark/hp")
    ap.add_argument("--name", default="HydraProt")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--work", default="data/rescore")
    ap.add_argument("--rescore", default="results_rescore")
    ap.add_argument("--out", default="results_benchmark")
    a = ap.parse_args()
    return cmd_tally(a) if a.cmd == "tally" else cmd_selftest(a)


if __name__ == "__main__":
    sys.exit(main())
