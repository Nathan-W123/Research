"""Ranked list of the waters the reference pipeline places in the five Complex I structures.

Every placed water gets its model probability, a confidence tier (the probability band) and its evidence:
  own model        a modelled water of the same structure within 1 A: the placement recovers a known water
  beside           a modelled water of the same structure 1-2.4 A away: most likely a displaced copy of it
  new              no modelled water of the same structure within 2.4 A, with
                     other structure   a modelled water within 1 A in another Complex I structure (scripts/xstruct.py)
                     density peak      a cryo-EM density peak within 1 A in the structure's own map (scripts/mapcheck.py)
The placement, the two tests and their settings are exactly those tallied in results_xstruct and results_map.

  python3 scripts/waterlist.py run      # -> results_waters/complex1_waters.csv, <structure>_waters.pdb, waters.md, waters.json
  python3 scripts/waterlist.py check    # re-reads the files; compares them with results_map/mapcheck.json and the PDB files
"""
import argparse
import csv
import json
import os
import sys
import textwrap
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import mapcheck as MC  # noqa: E402
import xstruct as XS  # noqa: E402
from evaluate import MATCH_R  # noqa: E402
from followup import MIN_SEP, ens_p, load_part, place  # noqa: E402
from train import CI_IDS  # noqa: E402

TIERS = [("A", 0.999, 1.01), ("B", 0.99, 0.999), ("C", 0.9, 0.99), ("D", 0.5, 0.9)]  # the probability bands of xstruct.P_BINS
CHAIN = {"A": "w", "B": "x", "C": "y", "D": "z"}  # chain letter of each tier in the PDB files: letters none of the five deposited models uses
R_POLAR = 3.5  # N and O atoms of the model (waters not counted) within this distance: possible hydrogen-bond partners
# B-factor column of the PDB files: one code per evidence class
B_CODE = {"own model": 0.0, "new: other structure + density peak": 10.0, "new: other structure": 20.0, "new: density peak": 30.0,
          "beside a modelled water": 40.0, "new: no support": 50.0}
FIELDS = ["structure", "rank", "tier", "p", "x", "y", "z", "evidence", "dist_own_water", "own_water", "other_structures", "density_peak",
          "peak_height", "nearest_residue", "dist_nearest_atom", "n_polar_3.5"]


def tier_of(p):
    return next(name for name, lo, hi in TIERS if lo <= p < hi)


def label(line):
    """chain:residue+number:atom of a PDB line"""
    return f"{line[21].strip() or '_'}:{line[17:20].strip()}{line[22:27].strip()}:{line[12:16].strip()}"


def evidence(k, other, peak):
    if k == 0:
        return "own model"
    if k == 1:
        return "beside a modelled water"
    return {(True, True): "new: other structure + density peak", (True, False): "new: other structure",
            (False, True): "new: density peak", (False, False): "new: no support"}[(bool(other), bool(peak))]


def cmd_run(a):
    h_min = json.load(open(os.path.join(a.map_results, "mapcheck.json")))["settings"]["H_MIN"]
    X = XS.Complexes(a.ci_dir)
    ns = SimpleNamespace(runs=a.base_runs, cache=a.cache, features=a.features)
    os.makedirs(a.out, exist_ok=True)
    rows, summ = [], {}
    for c in load_part(ns, a.tag, a.arch, a.split):
        pid = c["pid"]
        cand = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
        xyz, water = cand["xyz"].astype(np.float64), cand["water_xyz"].astype(np.float64)
        s = C.read_structure(os.path.join(a.ci_dir, f"{pid}.pdb"))
        clash = {ln[21] for ln in s["lines"]} & set(CHAIN.values())
        if clash:
            raise ValueError(f"{pid}: the deposited model already uses chain {sorted(clash)}")
        hl = [ln for ln, w in zip(s["lines"], s["is_water"]) if not w]      # non-water atoms, in the order of X.S[pid]["heavy"]
        wl = [ln for ln, w in zip(s["lines"], s["water_O"]) if w]           # water oxygens
        polar = np.isin(s["el"][~s["is_water"]], ["N", "O"])
        heavy, wxyz = s["xyz"][~s["is_water"]], s["xyz"][s["water_O"]]
        d = MC.Density(pid, X.S[pid], xyz, water, a.maps)
        p = ens_p(c["m"])
        acc = place(c, p, nms=MIN_SEP)                                       # the reference pipeline's placement, highest p first
        xa, pa = xyz[acc], p[acc]
        dw = cKDTree(water).query(xa)[0]
        ka = XS.klass(dw)
        found = X.found(pid, xa)
        others = [" ".join(b for b, (ok, dd) in found.items() if ok[i] and dd[i] <= MATCH_R) for i in range(len(xa))]
        h = np.where(ka == 0, d.best(xa, False), d.best(xa, True))           # own waters keep their own peak; others: peaks not owned by a modelled water
        da, ia = cKDTree(heavy).query(xa)
        dwf, iw = cKDTree(wxyz).query(xa)
        npol = [len(j) for j in cKDTree(heavy[polar]).query_ball_point(xa, R_POLAR)]
        order = np.lexsort((np.arange(len(acc)), -pa.astype(np.float64)))    # by probability; ties keep the placement order
        for rank, i in enumerate(order, 1):
            rows.append({"structure": pid, "rank": rank, "tier": tier_of(pa[i]), "p": f"{pa[i]:.6f}",
                         "x": f"{xa[i, 0]:.3f}", "y": f"{xa[i, 1]:.3f}", "z": f"{xa[i, 2]:.3f}",
                         "evidence": evidence(ka[i], others[i], h[i] >= h_min), "dist_own_water": f"{dw[i]:.2f}",
                         "own_water": label(wl[iw[i]]) if dwf[i] <= MIN_SEP else "", "other_structures": others[i],
                         "density_peak": int(h[i] >= h_min), "peak_height": f"{h[i]:.2f}" if h[i] >= 0 else "",
                         "nearest_residue": label(hl[ia[i]]), "dist_nearest_atom": f"{da[i]:.2f}", "n_polar_3.5": npol[i]})
        write_pdb(os.path.join(a.out, f"{pid}_waters.pdb"), pid, [r for r in rows if r["structure"] == pid], a)
        summ[pid] = {"placed": int(len(acc)), "modelled_internal": int(len(cand["pos_xyz"])), "modelled_all": int(len(water))}
        print(pid, "placed", len(acc), flush=True)
    with open(os.path.join(a.out, "complex1_waters.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    out = {"settings": {"tag": a.tag, "arch": a.arch, "split": a.split, "label": XS.SPLITS[a.split], "H_MIN": h_min, "tiers": TIERS}, "structures": summ}
    json.dump(out, open(os.path.join(a.out, "waters.json"), "w"), indent=1)
    write_md(a, rows, out)


def write_pdb(path, pid, rows, a):
    notes = [f"Waters placed in {pid} by the DowserPy water-site network (models {XS.SPLITS[a.split]}). Same coordinate frame as the deposited model.",
             "Positions are points of the 0.5 A search grid, not refined coordinates.",
             "Chain = confidence tier: " + ", ".join(f"{CHAIN[n]} = tier {n} (p {lo:g}-{min(hi, 1):g})" for n, lo, hi in TIERS) + ". These letters are unused in the deposited model.",
             "Residue number = rank by probability within the structure. Occupancy = probability to two decimals; use the rank to order waters within a tier.",
             "B-factor = evidence: " + "; ".join(f"{v:.0f} {k}" for k, v in B_CODE.items()) + "."]
    L = ["REMARK   " + ln for note in notes for ln in textwrap.wrap(note, 70)]
    for n, r in enumerate(rows, 1):
        L.append("HETATM%5d  O   HOH %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f           O" % (
            n, CHAIN[r["tier"]], r["rank"], float(r["x"]), float(r["y"]), float(r["z"]), min(float(r["p"]), 1.0), B_CODE[r["evidence"]]))
    L.append("END")
    open(path, "w").write("\n".join(L) + "\n")


def tally(rows):
    ev = list(B_CODE)
    return {"n": len(rows), **{e: sum(r["evidence"] == e for r in rows) for e in ev},
            "beside_supported": sum(r["evidence"] == "beside a modelled water" and (bool(r["other_structures"]) or int(r["density_peak"])) for r in rows)}


def write_md(a, rows, out):
    mc = json.load(open(os.path.join(a.map_results, "mapcheck.json")))
    B, F = mc["splits"][a.split]["by_structure"], mc["fixed"]
    ids = list(out["structures"])
    ev = ["own model", "new: other structure + density peak", "new: other structure", "new: density peak", "beside a modelled water", "new: no support"]
    L = ["### Ranked water list for the five Complex I structures", "",
         f"Reference pipeline (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing), models {out['settings']['label']}. "
         "`complex1_waters.csv` holds every placed water; `<structure>_waters.pdb` holds the same waters in the frame of the deposited model "
         "(chain = tier, residue number = rank, occupancy = probability, B-factor = evidence code). Positions are points of the 0.5 Å search grid.", "",
         "Evidence: own model = a modelled water of the same structure within 1 Å; beside = one 1–2.4 Å away; new = none within 2.4 Å, "
         "with a modelled water within 1 Å in another structure, a density peak within 1 Å in the own map, both, or neither.", "",
         "**1. By tier, % of the tier's waters:**", "",
         "| Tier | p | placed | own model | new: other structure + density | new: other structure | new: density peak | beside a modelled water | new: no support |",
         "|---|---|---|---|---|---|---|---|---|"]
    line = lambda name, band, t: (f"| {name} | {band} | {t['n']} | " + " | ".join(f"{100 * t[e] / t['n']:.0f}" for e in ev) + " |")  # noqa: E731
    for name, lo, hi in TIERS:
        L.append(line(name, f"{lo:g}–{min(hi, 1):g}", tally([r for r in rows if r["tier"] == name])))
    L.append(line("All", "≥ 0.5", tally(rows)))
    # the two flags of the new waters beside their chance levels (results_map: random isolated cavity points)
    er = MC.add(*[F[p]["evidence, random isolated"] for p in ids])
    c_other = 100.0 * (er["elsewhere_only"] + er["both"]) / er["n"]
    bp = {name: d for (lo, hi), d in zip(XS.P_BINS, MC.by_p_pooled(B, ids)) for name, tlo, _ in TIERS if abs(lo - tlo) < 1e-9}
    new = [r for r in rows if r["evidence"].startswith("new")]
    L += ["", "**2. New waters: how often each flag appears, beside its chance level, %.** Chance for another structure = random cavity points with no modelled water within 2.4 Å; "
          "chance for a density peak = such points re-weighted to the placed waters' distance from the protein (results_map).", "",
          "| Tier | new waters | water in another structure | chance | density peak | matched chance | density peak where no other structure has a water |", "|---|---|---|---|---|---|---|"]
    exp_o = exp_d = 0.0
    for name, lo, hi in TIERS:
        nt = [r for r in new if r["tier"] == name]
        no = [r for r in nt if not r["other_structures"]]
        exp_o, exp_d = exp_o + len(nt) * c_other / 100, exp_d + len(nt) * bp[name]["chance_matched"] / 100
        L.append(f"| {name} | {len(nt)} | {100 * sum(bool(r['other_structures']) for r in nt) / len(nt):.1f} | {c_other:.1f} | "
                 f"{100 * sum(int(r['density_peak']) for r in nt) / len(nt):.1f} | {bp[name]['chance_matched']:.1f} | {100 * sum(int(r['density_peak']) for r in no) / len(no):.1f} |")
    n_o, n_d = sum(bool(r["other_structures"]) for r in new), sum(int(r["density_peak"]) for r in new)
    flagged = sum(bool(r["other_structures"]) or int(r["density_peak"]) for r in new)
    L += [f"| All | {len(new)} | {100 * n_o / len(new):.1f} | {c_other:.1f} | {100 * n_d / len(new):.1f} | {100 * exp_d / len(new):.1f} | "
          f"{100 * sum(int(r['density_peak']) and not r['other_structures'] for r in new) / sum(not r['other_structures'] for r in new):.1f} |", "",
          f"Expected by chance among the {len(new)} new waters: about {exp_o:.0f} other-structure flags ({n_o} seen) and {exp_d:.0f} density flags ({n_d} seen). "
          f"So at most about {exp_o + exp_d:.0f} of the {flagged} flagged waters ({100 * (exp_o + exp_d) / flagged:.0f}%) are what random cavity points would score. "
          "A water in another structure is the stronger flag; a density peak alone is weak below tier B.", "",
          "**3. By structure, number of waters:**", "",
          "| Structure | modelled waters (internal) | placed | own model | new: water in another structure | of those in tier A or B | ... and with a density peak | new: density peak only | beside a modelled water | new: no support |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    oth = ev[1:3]

    def srow(name, rr, mod_all, mod_int):
        t = tally(rr)
        ab = [r for r in rr if r["evidence"] in oth and r["tier"] in "AB"]
        return (f"| {name} | {mod_all} ({mod_int}) | {t['n']} | {t['own model']} | {sum(t[e] for e in oth)} | {len(ab)} | {sum(r['evidence'] == ev[1] for r in ab)} | "
                f"{t['new: density peak']} | {t['beside a modelled water']} | {t['new: no support']} |")
    for pid in ids:
        st = out["structures"][pid]
        L.append(srow(pid, [r for r in rows if r["structure"] == pid], st["modelled_all"], st["modelled_internal"]))
    L.append(srow("All", rows, sum(st["modelled_all"] for st in out["structures"].values()), sum(st["modelled_internal"] for st in out["structures"].values())))
    t = tally(rows)
    own = np.array([float(r["dist_own_water"]) for r in rows if r["evidence"] == "own model"])
    L += ["", f"{t['beside_supported']} of the waters beside a modelled water also have a water in another structure or a density peak; "
          "results_map counts those as supported, this list keeps them apart as likely displaced copies.", "",
          "Column notes:", "",
          f"- `x y z`: a point of the 0.5 Å search grid, not a refined position. Placed waters on a modelled water lie a median {np.median(own):.2f} Å from it.",
          "- `tier` is set from the unrounded probability; `p` is printed to 6 decimals.",
          "- `own_water`: the modelled water of the same structure within 2.4 Å (own model and beside rows).",
          "- `density_peak` is the flag (height ≥ " + f"{out['settings']['H_MIN']:g}" + "). `peak_height` is the highest peak within 1 Å, also when it is below the threshold; 0 = empty cavity, 1 = local protein density, not capped at 1.",
          "- `n_polar_3.5`: N and O atoms of the model within 3.5 Å; waters are not counted.",
          "- `nearest_residue` can be a lipid, detergent or cofactor.", ""]
    path = os.path.join(a.out, "waters.md")
    open(path, "w").write("\n".join(L))
    print("\n".join(L))
    print("wrote", path)


def cmd_check(a):
    """the files against (1) the tallies of results_map/mapcheck.json, (2) each other, (3) the deposited PDB files read with gemmi"""
    import gemmi
    ok = True

    def say(name, good, detail=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{'ok  ' if good else 'FAIL'} {name}{': ' + detail if detail else ''}")

    rows = list(csv.DictReader(open(os.path.join(a.out, "complex1_waters.csv"))))
    split = json.load(open(os.path.join(a.out, "waters.json")))["settings"]["split"]
    B = json.load(open(os.path.join(a.map_results, "mapcheck.json")))["splits"][split]["by_structure"]
    by = {pid: [r for r in rows if r["structure"] == pid] for pid in CI_IDS}
    say("placed waters per structure equal results_map", all(len(by[p]) == B[p]["placed"] for p in CI_IDS), f"{len(rows)} in all")
    # support by probability band: own model / supported / neither, as results_map counts them
    good, detail = True, []
    for i, (name, lo, hi) in enumerate(reversed(TIERS)):
        ref = {k: sum(B[p]["support_by_p"][i][k] for p in CI_IDS) for k in ("n", "own", "other", "neither")}
        rr = [r for r in rows if r["tier"] == name]
        sup = lambda r: bool(r["other_structures"]) or int(r["density_peak"])  # noqa: E731
        got = {"n": len(rr), "own": sum(r["evidence"] == "own model" for r in rr),
               "other": sum(r["evidence"] != "own model" and sup(r) for r in rr), "neither": sum(r["evidence"] != "own model" and not sup(r) for r in rr)}
        good &= got == ref and abs(ref and B[CI_IDS[0]]["support_by_p"][i]["lo"] - lo) < 1e-9
        detail.append(f"{name} {got['n']}: {got['own']} / {got['other']} / {got['neither']}")
    say("tier x evidence tally equals the support-by-probability table of results_map", good, "; ".join(detail))
    good = True
    for pid in CI_IDS:  # every evidence class, per structure
        t, e, sets = tally(by[pid]), B[pid]["evidence"], B[pid]["sets"]
        good &= (t["own model"] == sets["placed, on a water"]["n"] and t["beside a modelled water"] == e["beside"]["n"] and
                 t["new: other structure + density peak"] == e["isolated"]["both"] and t["new: other structure"] == e["isolated"]["elsewhere_only"] and
                 t["new: density peak"] == e["isolated"]["peak_only"] and t["new: no support"] == e["isolated"]["neither"] and
                 t["beside_supported"] == e["beside"]["n"] - e["beside"]["neither"])
    say("the six evidence classes equal results_map in every structure", good)
    for pid in CI_IDS:
        rr = by[pid]
        x = np.array([[float(r["x"]), float(r["y"]), float(r["z"])] for r in rr])
        p = np.array([float(r["p"]) for r in rr])
        # the PDB file of waters: same atoms, same coordinates, tier and rank in place
        st = gemmi.read_structure(os.path.join(a.out, f"{pid}_waters.pdb"))
        at = [(ch.name, res.seqid.num, res.name, atom) for ch in st[0] for res in ch for atom in res]
        key = {(CHAIN[r["tier"]], int(r["rank"])): i for i, r in enumerate(rr)}
        lines = open(os.path.join(a.out, f"{pid}_waters.pdb")).read().splitlines()
        fmt = all(len(ln) <= 80 for ln in lines) and not ({ln[21] for ln in open(os.path.join(a.ci_dir, f"{pid}.pdb")) if ln.startswith(("ATOM  ", "HETATM"))} & set(CHAIN.values()))
        same = len(at) == len(rr) and all(nm == "HOH" and np.abs(np.array(atom.pos.tolist()) - x[key[(ch, num)]]).max() < 1e-3 and
                                          abs(atom.occ - min(p[key[(ch, num)]], 1.0)) < 0.00501 and
                                          abs(atom.b_iso - B_CODE[rr[key[(ch, num)]]["evidence"]]) < 1e-6 for ch, num, nm, atom in at)
        apart = len(cKDTree(x).query_pairs(MIN_SEP - 1e-3)) == 0
        # p is written to 6 decimals, so a water within 5e-7 of a band edge may print as the edge value
        ranked = all(int(r["rank"]) == i + 1 for i, r in enumerate(rr)) and np.all(np.diff(p) <= 1e-9) and \
            all(r["tier"] in (tier_of(float(r["p"]) - 5e-7), tier_of(min(float(r["p"]) + 5e-7, 1.0))) for r in rr)
        # the deposited model, read independently: waters and nearest atom
        dep = gemmi.read_structure(os.path.join(a.ci_dir, f"{pid}.pdb"))
        dep.setup_entities()
        wat, prot, lab = [], [], []
        for ch in dep[0]:
            for res in ch:
                for atom in res:
                    if atom.element.name in ("H", "D") or (atom.altloc not in ("\0", "A")):
                        continue
                    if res.name in C.WATER_RES:
                        if atom.element.name == "O":
                            wat.append(atom.pos.tolist())
                    else:
                        prot.append(atom.pos.tolist())
                        lab.append(f"{ch.name}:{res.name}{res.seqid.num}{res.seqid.icode.strip()}:{atom.name}")
        dw = cKDTree(np.array(wat)).query(x)[0]
        cls = np.where(dw <= MATCH_R, "own model", np.where(dw <= MIN_SEP, "beside a modelled water", "new"))
        agree = np.mean([r["evidence"].split(":")[0] == c for r, c in zip(rr, cls)])
        da, ia = cKDTree(np.array(prot)).query(x)
        near = np.mean([r["nearest_residue"] == lab[i] for r, i in zip(rr, ia)])
        dist = np.abs(da - np.array([float(r["dist_nearest_atom"]) for r in rr])).max()
        say(f"{pid}: {len(rr)} waters", same and fmt and apart and ranked and agree == 1.0 and near > 0.999 and dist < 0.02,
            f"PDB file matches the CSV {same}; lines of 80 characters or fewer and chain letters unused in the deposited model {fmt}; none within {MIN_SEP} Å {apart}; ranked by p with the right tier {ranked}; "
            f"class agrees with the deposited waters read by gemmi {100 * agree:.1f}%; nearest residue agrees {100 * near:.1f}% (distance within {dist:.3f} Å)")
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run", "check"])
    ap.add_argument("--ci-dir", default="../../wang-py/dowsernn/test_data", help="folder with the 5 Complex I PDB files")
    ap.add_argument("--maps", default="data/maps")
    ap.add_argument("--map-results", default="results_map", help="folder with mapcheck.json (peak height; tallies for `check`)")
    ap.add_argument("--base-runs", default="data/runs")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--tag", default="shellhn")
    ap.add_argument("--arch", default="h4")
    ap.add_argument("--split", default="ci_out", choices=list(XS.SPLITS), help="ci_out: models trained on X-ray proteins only (evidence from other structures is then independent of the training data)")
    ap.add_argument("--out", default="results_waters")
    a = ap.parse_args()
    {"run": cmd_run, "check": cmd_check}[a.cmd](a)
