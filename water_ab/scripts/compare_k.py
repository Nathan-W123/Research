"""Side-by-side of two evaluate.py runs (e.g. 10 vs 30 nearest atoms).

  python3 scripts/compare_k.py results/metrics.json results_k30/metrics.json \
      --labels 10atoms 30atoms --out results_k30/compare.md
"""
import argparse
import json

SPLITS = [("xray_cv", "X-ray 5-fold"), ("ci_out", "Complex I held out"),
          ("ci_loso", "Complex I leave-one-out")]
ARCHS = [("h4", "4-2"), ("h64-32", "64-32-2")]


def ens_place(m):
    pl = m.get("placement", {})
    t = pl.get("t0.5_mean_std", {})
    rec = t.get("recovered_pct", [None, None])[0]
    false = t.get("false", [None, None])[0]
    npos = pl.get("n_internal_crystal_waters")
    per100 = (false / npos * 100) if (false is not None and npos) else None
    return rec, per100


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("metrics", nargs=2)
    ap.add_argument("--labels", nargs=2, default=["run1", "run2"])
    ap.add_argument("--out")
    a = ap.parse_args()
    M = [json.load(open(p)) for p in a.metrics]
    L = a.labels

    out = []
    out.append(f"## {L[0]} vs {L[1]}\n")
    out.append("PR-AUC is the 5-seed mean. Recovery and false waters are at p ≥ 0.5 "
               "(NMS 2.8 Å); false is per 100 internal crystal waters.\n")
    for akey, alab in ARCHS:
        out.append(f"\n### {alab} network\n")
        out.append(f"| Split | Model | PR-AUC {L[0]} | PR-AUC {L[1]} | Δ | "
                   f"Recov {L[0]} | Recov {L[1]} | False/100 {L[0]} | False/100 {L[1]} |")
        out.append("|---|---|" + "---|" * 7)
        for skey, slab in SPLITS:
            for which in ("A", "B"):
                row = [slab, which]
                prs = []
                for m in M:
                    r = m[skey][f"{which}_{akey}"]
                    prs.append(r["mean_std"]["PR_AUC"][0])
                recs, fals = [], []
                for m in M:
                    rec, f100 = ens_place(m[skey][f"{which}_{akey}"])
                    recs.append(rec)
                    fals.append(f100)
                row += [f"{prs[0]:.3f}", f"{prs[1]:.3f}", f"{prs[1]-prs[0]:+.3f}"]
                row += [f"{recs[0]:.1f}" if recs[0] is not None else "—",
                        f"{recs[1]:.1f}" if recs[1] is not None else "—",
                        f"{fals[0]:.0f}" if fals[0] is not None else "—",
                        f"{fals[1]:.0f}" if fals[1] is not None else "—"]
                out.append("| " + " | ".join(row) + " |")
    text = "\n".join(out) + "\n"
    print(text)
    if a.out:
        open(a.out, "w").write(text)


if __name__ == "__main__":
    main()
