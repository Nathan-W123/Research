# Do physics inputs improve the DowserPy water-site NN? (A/B test)

**Model A** is the current DowserNN input: 70 numbers per point (the 10 nearest atoms × 7).
**Model B** uses the same 70 plus 5 physics features: Dowser energy, electrostatic potential, H-bond donor count, H-bond acceptor count and buriedness.
Everything else is identical between A and B: data, splits, architecture, optimiser, seeds and early-stopping rule.

## Results

**Short answer: yes.** B beats A on every split, both architectures and every metric, and it is better in 100% of the protein-level bootstrap resamples.
Most of the gain comes from the Dowser energy: `dowser_E` alone (water if E < 0) almost matches B on PR-AUC and recovers slightly more crystal waters, but it places more false waters.
*Correction (re-scoring section below): on Complex I the energy-alone row was 1.8 points too low because of tied scores. With the ties ordered, Model B trained on X-ray proteins only is 1.8 points below energy alone at the same false count; Model B trained leave-one-out (+3.4) and the later reference pipeline (+2.4) stay ahead of it.*

![summary](results/summary.png)

### Point set (held-out proteins; p ≥ 0.5; mean ± std over 5 seeds)
| Split | Model | Precision | Recall | PR-AUC | TP / FP / FN / TN |
|---|---|---|---|---|---|
| X-ray 5-fold | A 70-4-2 | 0.846 ± 0.006 | 0.838 ± 0.008 | 0.916 ± 0.002 | 3215 / 585 / 622 / 4901 |
| | **B 75-4-2** | **0.968 ± 0.001** | **0.967 ± 0.003** | **0.993 ± 0.000** | 3709 / 124 / 128 / 5362 |
| | A 70-64-32-2 | 0.861 ± 0.008 | 0.842 ± 0.007 | 0.922 ± 0.002 | 3232 / 523 / 605 / 4963 |
| | B 75-64-32-2 | 0.960 ± 0.002 | 0.959 ± 0.003 | 0.991 ± 0.001 | 3681 / 154 / 156 / 5332 |
| | Dowser E alone | 0.909 | 0.995 | 0.991 | 3818 / 384 / 19 / 5102 |
| | always no | — | 0 | 0.412 | 0 / 0 / 3837 / 5486 |
| Complex I held out | A 70-4-2 | 0.675 ± 0.017 | 0.836 ± 0.036 | 0.773 ± 0.019 | 3387 / 1642 / 663 / 4144 |
| | **B 75-4-2** | **0.773 ± 0.015** | **0.932 ± 0.008** | **0.887 ± 0.011** | 3774 / 1111 / 276 / 4675 |
| | A 70-64-32-2 | 0.689 ± 0.006 | 0.841 ± 0.011 | 0.794 ± 0.010 | 3405 / 1535 / 645 / 4251 |
| | B 75-64-32-2 | 0.759 ± 0.009 | 0.927 ± 0.007 | 0.865 ± 0.017 | 3753 / 1194 / 297 / 4592 |
| | Dowser E alone | 0.704 | 0.996 | 0.876 | 4032 / 1695 / 18 / 4091 |
| | always no | — | 0 | 0.412 | 0 / 0 / 4050 / 5786 |
| Complex I leave-one-out | A 70-4-2 | 0.744 ± 0.007 | 0.774 ± 0.027 | 0.831 ± 0.002 | 3133 / 1081 / 917 / 4705 |
| | **B 75-4-2** | **0.838 ± 0.003** | **0.899 ± 0.003** | **0.922 ± 0.002** | 3641 / 702 / 409 / 5084 |
| | A 70-64-32-2 | 0.751 ± 0.004 | 0.805 ± 0.009 | 0.837 ± 0.005 | 3262 / 1081 / 788 / 4705 |
| | B 75-64-32-2 | 0.834 ± 0.002 | 0.887 ± 0.007 | 0.916 ± 0.002 | 3591 / 716 / 459 / 5070 |

TP/FP/FN/TN are rounded seed means. Full table, with ECE and ensemble values: [`results/point_metrics.md`](results/point_metrics.md).

**B − A in PR-AUC (5-seed ensemble, protein-level bootstrap 95% CI):**
| Split | 4-2 | 64-32-2 |
|---|---|---|
| X-ray 5-fold | +0.072 [0.064, 0.079] | +0.060 [0.052, 0.067] |
| Complex I held out | +0.091 [0.082, 0.108] | +0.069 [0.061, 0.077] |
| Complex I leave-one-out | +0.081 [0.069, 0.099] | +0.068 [0.061, 0.082] |

The Complex I CIs resample only 5 structures, so treat them as rough.

### Placement (all candidate points, NMS 2.8 Å, p ≥ 0.5)
"Recovered" means a placed water within 1 Å of an internal crystal water. "False" means a placed water with no crystal water within 1 Å, reported per 100 internal crystal waters.

| Split (internal crystal waters) | A 70-4-2 | B 75-4-2 | A 70-64-32-2 | B 75-64-32-2 | Dowser E < 0 |
|---|---|---|---|---|---|
| X-ray (3,837) — % recovered | 56.5 ± 0.5 | **73.2 ± 0.7** | 56.4 ± 0.7 | 70.5 ± 0.8 | 76.3 |
| X-ray — false / 100 | 259 | **101** | 277 | 115 | 168 |
| Complex I held out (4,050) — % recovered | 45.4 ± 0.8 | **55.3 ± 0.7** | 44.8 ± 0.5 | 53.5 ± 0.9 | 58.4 |
| Complex I held out — false / 100 | 439 | **302** | 444 | 316 | 381 |
| Complex I leave-one-out (4,050) — % recovered | 48.8 ± 0.5 | **60.5 ± 0.3** | 48.4 ± 0.7 | 58.0 ± 0.6 | 58.4 |
| Complex I leave-one-out — false / 100 | 407 | **268** | 423 | 279 | 381 |

These numbers keep placed waters at least 2.8 Å apart. That rule turned out to be too wide: at 2.4 Å every model recovers about 5–8 points more and B still leads A by 10–17 points (see "Near-miss negatives and the spacing rule" below; [`results_nms24/`](results_nms24/placement_metrics.md)).

"Always no" places nothing (0% recovered, 0 false). Recall/false-water curves over all thresholds are in `results/placement_*.png`; on them B sits on or just left of the Dowser-E curve, and A is clearly worse than both. Full table: [`results/placement_metrics.md`](results/placement_metrics.md).

*Correction (re-scoring section below): the Dowser-E column and curve for Complex I were computed from energies in single precision, where every point below about −17 ties at p = 1 and tied points were placed in grid order. With the ties ordered by the energy the Complex I row is 60.2% recovered and 379 false per 100, not 58.4% and 381, and on Complex I held out B sits right of that curve (−1.8 points at the same false count, 0 of 5 structures); leave-one-out B stays left of it (+3.4). The X-ray row (76.3%) was not re-run.*

### Calibration and seed-spread uncertainty (5-seed ensemble)
| Split | Model | ECE | Brier | AUROC (seed std → error) | Error rate, low / mid / high std tercile |
|---|---|---|---|---|---|
| X-ray 5-fold | A 4-2 | 0.044 | 0.092 | 0.82 | 0.9 / 7.1 / 29.3% |
| | B 4-2 | **0.009** | **0.020** | **0.93** | 0.0 / 0.3 / 6.9% |
| | A 64-32 | 0.037 | 0.081 | 0.83 | 0.8 / 5.2 / 26.4% |
| | B 64-32 | 0.009 | 0.022 | 0.93 | 0.1 / 0.4 / 8.2% |
| Complex I held out | A 4-2 | 0.098 | 0.158 | 0.76 | 3.8 / 22.7 / 39.3% |
| | B 4-2 | 0.098 | **0.112** | **0.83** | 0.7 / 9.2 / 31.7% |
| | A 64-32 | 0.108 | 0.157 | 0.76 | 3.3 / 21.3 / 38.5% |
| | B 64-32 | 0.101 | 0.119 | 0.82 | 0.8 / 10.3 / 33.2% |
| Complex I leave-one-out | A 4-2 | 0.058 | 0.134 | 0.76 | 2.3 / 18.5 / 36.0% |
| | B 4-2 | 0.055 | **0.085** | **0.85** | 0.0 / 5.7 / 26.9% |
| | A 64-32 | 0.070 | 0.130 | 0.78 | 2.1 / 16.3 / 34.5% |
| | B 64-32 | 0.055 | 0.086 | 0.85 | 0.1 / 5.8 / 27.6% |

- On X-ray proteins, B is well calibrated (ECE 0.009).
- On Complex I trained on X-ray only, A and B are equally miscalibrated (ECE ≈ 0.10). Both over-predict water above p ≈ 0.4 (see `results/calibration_ci_out.png`).
- The seed spread is a useful uncertainty signal. The most uncertain third of points is wrong 7–39% of the time, versus 0–4% for the least uncertain third. B's spread ranks its errors better than A's does (AUROC 0.82–0.93 vs 0.76–0.83).

### Architecture
The 4-unit and 64-32 networks perform almost the same. The 4-unit net is slightly better for B, and the 64-32 net is slightly better for A on the point set. The extra capacity buys nothing in placement.

### Context check: 10 vs 30 nearest atoms
**More atom context does not help.** All 220 models were retrained on a 210-number descriptor (30 atoms × 7) with the same points, physics features, splits and seeds. The 10th-nearest atom lies a median 3.9 Å from a point; the 30th lies at 5.2 Å.

4-2 network, p ≥ 0.5 (10 atoms → 30 atoms):

| Split | Model | PR-AUC | % recovered | False / 100 |
|---|---|---|---|---|
| X-ray 5-fold | A | 0.916 → 0.923 | 56.5 → 59.3 | 259 → 251 |
| | B | 0.993 → 0.992 | 73.2 → 71.3 | 101 → 117 |
| Complex I held out | A | 0.773 → 0.764 | 45.4 → 41.6 | 439 → 383 |
| | B | 0.887 → 0.853 | 55.3 → 50.9 | 302 → 331 |
| Complex I leave-one-out | A | 0.831 → 0.823 | 48.8 → 46.9 | 407 → 384 |
| | B | 0.922 → 0.912 | 60.5 → 58.0 | 268 → 285 |

- **Model B** is worse on every split and both measures, by more than the seed spread.
- **Model A** is mixed: fewer false waters on Complex I, but also fewer recovered and a lower PR-AUC, so it is more cautious rather than more accurate.
- **B still beats A at 30 atoms** by +0.06 to +0.09 PR-AUC, ahead in 100% of bootstrap resamples.
- The 64-32-2 network shows the same pattern. Full table: [`results_k30/compare.md`](results_k30/compare.md); all 30-atom outputs are in `results_k30/`.

A wider atom window is therefore not what limits the network. This does not test a different representation (for example a graph) or information about neighbouring waters.

```bash
python3 scripts/rebuild_desc.py --check                      # env rebuild matches stored 10-atom descriptors
python3 scripts/rebuild_desc.py --k 30 --dst data/features_k30   # ~1 min, reuses cached physics
python3 scripts/train.py --features data/features_k30 --runs data/runs_k30          # ~17 min
python3 scripts/evaluate.py --features data/features_k30 --runs data/runs_k30 --out results_k30   # ~12 min
python3 scripts/compare_k.py results/metrics.json results_k30/metrics.json --labels 10 30 --out results_k30/compare.md
```

### Where the false waters sit
Diagnosis of Model B (4-2 network, 5-seed ensemble, p ≥ 0.5) on held-out proteins. No training; about 8 minutes.

```bash
python3 scripts/diagnose_false.py --out results/false_waters   # writes results/false_waters.json
```

| | X-ray | Complex I held out | Complex I leave-one-out |
|---|---|---|---|
| Placed / hits / false | 7,006 / 2,855 / 3,718 | 14,419 / 2,322 / 11,774 | 13,344 / 2,506 / 10,514 |
| Crystal waters recovered within 1.0 / 1.5 / 2.0 Å | 74.4 / 87.5 / 94.8% | 57.3 / 80.0 / 93.5% | 61.9 / 81.0 / 92.8% |
| False waters 1–2 Å from a crystal water (near miss) | 27.5% | 16.0% | 15.1% |
| False waters > 6 Å from any crystal water | 30.3% | 48.6% | 49.6% |
| False waters scored p > 0.9 | 65% | 84% | 77% |
| Median Dowser energy, false vs hit (kcal/mol) | −6.4 vs −11.9 | −7.8 vs −10.8 | −8.7 vs −11.2 |

How well one number separates hits from false waters among the placed waters (AUROC; 0.5 is chance):

| Number | In Model B? | X-ray | Complex I held out | Complex I leave-one-out |
|---|---|---|---|---|
| Model score p | — | 0.85 | 0.71 | 0.74 |
| Dowser energy | yes | 0.84 | 0.70 | 0.68 |
| Polar partners within 3.5 Å | yes | 0.64 | 0.59 | 0.57 |
| Local B-factor (z-score, atoms within 6 Å) | no | 0.56 | 0.68 | 0.68 |
| Carbon share of the lining (within 4.5 Å) | no | 0.63 | 0.51 | 0.53 |
| Placed neighbours within 3.5 Å | no | 0.56 | 0.49 | 0.52 |
| Room around the site (candidate points within 3 Å) | no | 0.50 | 0.50 | 0.49 |

- **Position, not site, is the main miss.** The model finds 93–95% of crystal-water sites within 2 Å but only 57–74% within 1 Å. Each near miss counts as both a missed water and a false water.
- **The model is confident about its false waters.** Raising the threshold to p ≥ 0.9 removes only 16–35% of them.
- **Training never showed it this kind of negative.** False waters have favourable energy (median −6 to −9 kcal/mol), but only 7% of X-ray and 29% of Complex I training negatives have an energy below 0.
- **Neighbouring waters carry almost no signal** (AUROC 0.49–0.56), so a second pass on neighbour scores is unlikely to help.
- **Local B-factor does separate them on Complex I** (0.68, close to the model score itself). It marks where waters can be resolved, not where they exist, so it suits a confidence flag better than a filter.

### Three fixes tried on Model B's false waters

Hard negatives, a position rule and a B-factor flag were tested on Model B (4-2 network). **On Complex I none of them is worth more than about 3 points of recovery over simply raising the threshold.** On X-ray proteins, hard negatives cut false waters from 97 to 56 per 100 at unchanged recovery. Full tables: [`results_followup/followup.md`](results_followup/followup.md).

Each pipeline is compared with baseline B whose threshold alone is raised until it places the same number of false waters. Gain = recovery above that reference (5-seed ensemble, p ≥ 0.5):

| Pipeline | X-ray: recovered; false/100; gain | Complex I held out | Complex I leave-one-out |
|---|---|---|---|
| Baseline B | 74.4%; 97; — | 57.3%; 291; — | 61.9%; 260; — |
| + centre shift | 75.0%; 94; +0.8 | 59.5%; 278; +2.4 | 63.4%; 248; +1.9 |
| Hard-negative B | 74.7%; 56; **+2.7** | 53.2%; 223; −1.7 | 60.0%; 211; +0.1 |
| Hard-negative B + centre shift | 74.3%; 54; +2.7 | 55.0%; 213; +0.7 | 61.5%; 201; +2.4 |
| Baseline B, ordered regions only | 65.4%; 79; −8.3 | 53.0%; 206; −0.9 | 57.3%; 184; −0.7 |
| Hard-negative B + centre shift, ordered regions only | 64.9%; 42; −4.6 | 50.7%; 152; +2.5 | 56.8%; 142; +2.9 |

![hard negatives](results_followup/hardneg_curves.png)

**1. Hard negatives** (`scripts/build_hardneg.py`). In each X-ray protein, 47% of the negatives (2,601 of 5,486) were swapped for favourable-energy sites with no crystal water within 3 Å (median energy −3.9 kcal/mol; the original negatives' median is +30). Set size and class balance are unchanged; Complex I points are untouched. Model B was retrained (110 models) and tested on the original held-out points.

| Split | Baseline B: recovered; false/100 | Hard-negative B | Point PR-AUC |
|---|---|---|---|
| X-ray | 73.2 ± 0.7%; 101 ± 3 | 73.9 ± 0.6%; 59 ± 1 | 0.993 → 0.994 |
| Complex I held out | 55.3 ± 0.7%; 302 ± 11 | 52.4 ± 1.4%; 230 ± 9 | 0.887 → 0.842 |
| Complex I leave-one-out | 60.5 ± 0.3%; 268 ± 4 | 58.8 ± 0.3%; 216 ± 4 | 0.922 → 0.915 |

(mean ± std over 5 seeds.) On held-out X-ray proteins the retrained model calls 17.8 ± 0.6% of empty favourable sites water, down from 40.5 ± 0.7%, so it did learn them. That does not carry to Complex I: there the two curves coincide (leave-one-out) or the retrained model is slightly worse (held out), so the lower false count is a stricter threshold and nothing more.

**2. Position** (`scripts/followup.py refine`, no retraining). The cause proposed earlier, scores tied at p = 1, is wrong: at most 5% of placed waters have p exactly 1. Recovered %; false per 100, baseline B:

| Rule for the exact position | X-ray f0–f1 (chosen on) | X-ray f2–f4 | Complex I held out | Complex I leave-one-out |
|---|---|---|---|---|
| Published: highest p | 73.9; 96 | 74.7; 97 | 57.3; 291 | 61.9; 260 |
| Highest pre-softmax score | 74.4; 97 | 73.9; 98 | 58.7; 290 | 61.6; 260 |
| Centre of region (mean p within 1 Å) | 75.8; 93 | 72.4; 98 | 54.6; 293 | 59.4; 253 |
| Lowest energy in region | 76.2; 96 | 76.3; 98 | 59.0; 299 | 58.9; 266 |
| Shift to p-weighted centre, 1.0 Å | 74.6; 93 | 75.3; 94 | 59.5; 278 | 63.4; 248 |
| Shift to p-weighted centre, 1.5 Å | 68.8; 85 | 69.1; 87 | 54.3; 243 | 58.0; 214 |
| Shift to energy minimum, 1.0 Å | 71.2; 89 | 71.8; 88 | 52.6; 245 | 56.5; 224 |
| Upper bound: best point within 1.0 Å | 87.1; 72 | 86.6; 73 | 75.9; 217 | 77.5; 198 |

The rules that look best on the choosing folds do not hold elsewhere. Only the 1.0 Å centre shift is ahead on all four partitions (+0.6 to +2.2 points recovered, 3–5% fewer false waters); it was picked after seeing all four, so treat that gain as indicative. The upper bound shows 12–19 points are available from position alone; simple rules reach about 2 of them.

**3. B-factor flag.** A placed water is flagged when the atoms within 6 Å have a mean B-factor above the structure's mean (not tuned).

| Split | Tier | Placed | False share | Crystal waters recovered there |
|---|---|---|---|---|
| X-ray | ordered / flagged | 5,874 / 1,132 | 52% / 60% | 65.4% / 9.0% |
| Complex I held out | ordered / flagged | 10,786 / 3,633 | 77% / 94% | 53.0% / 4.3% |
| Complex I leave-one-out | ordered / flagged | 10,044 / 3,300 | 74% / 93% | 57.3% / 4.6% |

On Complex I the flag marks a quarter of the placed waters, 93–94% of them unconfirmed, at a cost of 4–5 points of recovery. Used as a filter it is no better than a stricter threshold (−0.7 to −0.9 points), and on X-ray it is much worse (−8.3). It is a label for "the map could not confirm this", not a model improvement.

**What is left.** Even in ordered regions of Complex I, 69–77% of placed waters have no modelled water within 1 Å. The data cannot say how many of those are real waters the cryo-EM maps did not resolve (the cross-structure check further down gives a partial answer).

### Near-miss negatives and the spacing rule

Retraining Model B with near-miss negatives (cavity points 1.2–2.4 Å from a crystal water) did **not** fix the position error. The check of why turned up something larger: the 2.8 Å minimum spacing between placed waters was itself blocking waters that sit next to other waters. At 2.4 Å spacing recovery rises 4–5 points on every split at the same false-water count, with no retraining.

**Best configuration: near-miss + hard negatives at 2.4 Å spacing.** It beats the published pipeline on both recovery and false waters in all three splits (4-2 network, 5-seed ensemble, p ≥ 0.5). Hard negatives alone at 2.4 Å also do, but by less on Complex I (60.7%; 284 and 65.8%; 259).

| Split | Published (2.8 Å): recovered; false/100 | Near-miss + hard negatives, 2.4 Å | Change |
|---|---|---|---|
| X-ray | 74.4%; 97 | 79.9%; 70 | +5.5 points, 28% fewer false |
| Complex I held out | 57.3%; 291 | 63.4%; 262 | +6.1 points, 10% fewer false |
| Complex I leave-one-out | 61.9%; 260 | 66.1%; 254 | +4.2 points, 2% fewer false |

**1. Near-miss negatives** (`build_hardneg.py --shell-frac`). Half of every protein's negatives (5,640 of 11,272) were replaced by random cavity points 1.2–2.4 Å from a crystal water, Complex I included. Published placement, 2.8 Å spacing, mean ± std over 5 seeds; gain is against baseline B at the same false count:

| Split | Baseline B: recovered; false/100 | Near-miss B | Gain (points) | Near-miss points called water |
|---|---|---|---|---|
| X-ray | 73.2 ± 0.7%; 101 ± 3 | 73.4 ± 0.6%; 103 ± 2 | −0.6 | 23% → 16% |
| Complex I held out | 55.3 ± 0.7%; 302 ± 11 | 59.3 ± 0.5%; 257 ± 6 | **+4.6** | 44% → 21% |
| Complex I leave-one-out | 60.5 ± 0.3%; 268 ± 4 | 60.9 ± 1.1%; 261 ± 4 | −0.5 | 31% → 18% |

The network learned to reject near-miss points, but the water it places still lands in the same spot: recovery within 1.5 and 2 Å does not improve on any split. The one real gain is on Complex I when trained on X-ray proteins only. The cost is point recall on waters: X-ray 96.7% → 92.9%, Complex I 93.2% → 80.5% (held out) and 89.9% → 81.6% (leave-one-out).

![near-miss negatives](results_followup/nearmiss_curves.png)

**2. Where the position error sits** (`followup.py neighbours`). Internal crystal waters grouped by how many other crystal waters lie within 3.5 Å, baseline B, % recovered within 1 Å:

| Split | No water neighbour | 1 neighbour | 2+ neighbours |
|---|---|---|---|
| Share of internal waters, X-ray / Complex I | 37% / 34% | 38% / 35% | 25% / 31% |
| X-ray, 2.8 Å spacing | 91 | 75 | 49 |
| X-ray, 2.4 Å spacing | 92 | 80 | 60 |
| Complex I held out, 2.8 Å | 70 | 59 | 42 |
| Complex I held out, 2.4 Å | 75 | 67 | 51 |
| Complex I leave-one-out, 2.8 Å | 74 | 62 | 48 |
| Complex I leave-one-out, 2.4 Å | 77 | 68 | 56 |

Isolated waters are found; waters in pairs and clusters are not. Two causes:

- **The spacing rule.** 35% of X-ray and 18.5% of Complex I internal waters have another crystal water 2.4–2.8 Å away, so a 2.8 Å rule cannot place both where they are. Only 2.6% of X-ray waters have one closer than 2.4 Å (10% in Complex I).
- **No water–water information.** For a water with 2+ water neighbours, the true site outscores its surroundings in only 45% of X-ray cases (93% for isolated waters), and by Dowser energy alone in 37%. Each point is scored against the protein only, so the model cannot see what a neighbouring water does to the best position. Near-miss training leaves this unchanged (46%).

**3. Spacing 2.8 → 2.4 Å** (`evaluate.py --nms 2.4`, no retraining; mean ± std over 5 seeds):

| Split | B, 2.8 Å: recovered; false/100 | B, 2.4 Å | B, 2.4 Å at the 2.8 Å false count | A, 2.4 Å |
|---|---|---|---|---|
| X-ray | 73.2 ± 0.7%; 101 | 78.6 ± 0.9%; 116 | 78.8% (+4.4) | 62.1 ± 0.6%; 294 |
| Complex I held out | 55.3 ± 0.7%; 302 | 62.9 ± 0.7%; 377 | 62.5% (+5.2) | 52.4 ± 0.8%; 545 |
| Complex I leave-one-out | 60.5 ± 0.3%; 268 | 66.3 ± 0.3%; 328 | 65.6% (+3.7) | 54.8 ± 0.7%; 497 |

The fourth column raises the threshold until the 2.4 Å placement makes as many false waters as the published one (5-seed ensemble). The 2.4 Å curve is on or above the 2.8 Å curve at every threshold:

![spacing](results_followup/spacing_curves.png)

2.4 Å was not tuned: it is the closest approach already allowed between a candidate point and a protein atom. On the choosing folds recovery keeps rising as the spacing shrinks (85.7% at 2.0 Å), so there is no optimum to pick and the limit has to come from what waters physically do. The A-versus-B result is unchanged at 2.4 Å.

**What is left.** With 2.4 Å spacing, waters with 2+ water neighbours are still recovered only 51–60% of the time. That part needs a model that knows about neighbouring waters when it scores a point.

### Neighbouring waters as an input, and a swap step in placement

**Short answer: no change to the best pipeline.** With the *true* neighbouring waters as an input, recovery at the same false-water count is 7–8 points higher on every split, but that is an oracle, not a method. With the waters the model places itself, the new input adds about 1 point on X-ray proteins and nothing on Complex I. A swap step in placement adds about 1 more point on X-ray proteins and nothing on Complex I.

**Model C** = Model B's 75 inputs + 5 numbers about waters already placed at least 2.4 Å away: how many sit 2.4–3.2 Å away, how many 3.2–4.5 Å away, how well the distances fit a hydrogen bond (plain and weighted by each water's probability), and the distance to the nearest one (`scripts/wctx.py`). The control is Model B retrained on the same points, seeds and splits, so only the inputs differ. Both train on the near-miss + hard set with 15% of each X-ray protein's negatives moved to points 2.4–3.0 Å from a crystal water; without those, "a water at hydrogen-bond distance" would mark waters by construction.

Points of recovery gained over the best pipeline when the threshold is moved to give the same number of false waters (4-2 network, 5-seed ensemble, 2.4 Å spacing):

| Pipeline | X-ray, all folds (95% interval) | X-ray, folds f2–f4 | Complex I held out | Complex I leave-one-out | Recovered with 2+ water neighbours, % |
|---|---|---|---|---|---|
| Best so far (reference): recovered; false/100 | 79.9%; 70 | 79.5%; 71 | 63.4%; 262 | 66.1%; 254 | 59 / 52 / 54 |
| Model B retrained (control) | +0.1 (−0.6 to +0.7) | +0.4 | +0.6 | −0.3 | 60 / 52 / 54 |
| Model C, two-pass | +0.8 (−0.2 to +1.7) | +1.0 | −1.1 | −0.5 | 62 / 50 / 55 |
| Model C, two-pass, repeated once | +1.1 (+0.1 to +2.0) | +1.6 | +0.1 | −0.3 | 63 / 53 / 56 |
| Model C, one water at a time | +1.1 (+0.1 to +2.0) | +1.1 | −0.2 | +0.7 | 63 / 52 / 55 |
| Model C trained on crystal-water context, two-pass | +0.6 (−0.5 to +1.7) | +0.6 | −2.8 | −2.0 | 64 / 51 / 54 |
| Model B + swap step | +1.3 (+0.7 to +1.9) | +1.0 | −0.7 | +0.2 | 62 / 52 / 55 |
| Model C, two-pass + swap step | +1.5 (+0.5 to +2.5) | +1.8 | −1.5 | −0.5 | 64 / 51 / 55 |
| Model C, two-pass, repeated once + swap step | +1.8 (+0.8 to +2.7) | +2.2 | −0.3 | 0.0 | 65 / 53 / 56 |
| Model C, two-pass + swap step scored by Model C | +1.7 (+0.6 to +2.7) | +1.9 | −1.5 | −0.5 | 64 / 51 / 55 |
| Oracle: true neighbouring waters as input (not a method) | +7.3 (+5.8 to +8.8) | +7.5 | +6.9 | +7.5 | 79 / 68 / 69 |

How to read it:

- Two-pass: Model B places waters, Model C re-scores every point with those waters as input, waters are placed again. One at a time: Model C places the best point, updates the inputs of the points around it, and repeats. The last column is X-ray / Complex I held out / Complex I leave-one-out.
- The swap step's one setting was chosen on X-ray folds f0–f1, so f2–f4 is the clean X-ray column for the swap rows.
- The X-ray interval resamples the 233 proteins with the threshold fixed and one set of trained models, so it is on the narrow side; a lower end of +0.1 is not a clear gain. The spread between separately trained 5-seed ensembles was not measured. The control row is the yardstick: two equivalent trainings differ by up to 0.6 points.
- Complex I has five structures, so no interval is given (per-structure values are in `results_wctx/wctx.md`).
- The rows were not chosen in advance. +1.8 is the best of ten variants, and which Model C scores get the swap step was decided with all folds visible.

![neighbouring waters](results_wctx/wctx_gain.png)

Against the three criteria set before the runs:

| Criterion | Result |
|---|---|
| 1. Waters with 2+ water neighbours are recovered more often on all three splits | X-ray: 59% → 62–65%. Complex I: within ±2 points (4–22 waters of 1,249), the size of the control's own change. Not shown on Complex I. |
| 2. Recovery at equal false count beats the reference beyond noise on every split | Not met. X-ray +1 to +2 points; Complex I none. |
| 3. A strict re-run on Complex I held out agrees | Agrees: two-pass −1.0 (main run −1.1), repeated once −1.1 (main +0.1). No gain either way. |

The strict re-run trains Model C with context waters from first-pass models that never saw Complex I. In the main runs the first-pass models that place the *training* proteins' context waters were trained with the test proteins present, on every split. Test labels can then reach Model C only through waters placed on other proteins, but a fully nested run (about 475 more models) was done only for Complex I held out.

**1. Why waters are still missed** (`wctx.py missed`; best pipeline, % of internal crystal waters with 0 / 1 / 2+ other crystal waters within 3.5 Å):

| | X-ray | Complex I held out | Complex I leave-one-out |
|---|---|---|---|
| Recovered | 91.7 / 82.0 / 59.5 | 71.5 / 65.4 / 52.1 | 75.0 / 67.9 / 54.3 |
| Missed: no point within 1 Å scores p ≥ 0.5 | 1.9 / 1.0 / 1.6 | 4.0 / 2.8 / 1.9 | 3.4 / 3.2 / 6.1 |
| Missed: the site scores p ≥ 0.5 but a placed water within 2.4 Å blocks it | 6.4 / 16.9 / 38.9 | 24.4 / 31.7 / 46.0 | 21.6 / 28.9 / 39.6 |
| … blocker sits on another crystal water | 0.0 / 2.1 / 6.6 | 0.0 / 1.7 / 4.1 | 0.0 / 1.7 / 5.7 |
| … blocker has two crystal waters within 2 Å and none within 1 Å (it sits between two) | 0.1 / 7.1 / 14.8 | 0.0 / 4.0 / 12.0 | 0.1 / 4.6 / 10.3 |
| … blocker is displaced from this water, or false | 6.4 / 7.7 / 17.5 | 24.4 / 26.0 / 29.9 | 21.6 / 22.6 / 23.6 |

The network scores 96–99% of water sites as water (94–99% within each group). What fails is the choice of which point to place: a higher-scoring point nearby is placed first and blocks the site.

**2. Swap step** (`scripts/joint.py`, no retraining). After the usual placement, a placed water is replaced by two points it alone was blocking when p_a + p_b − p_placed > 0.98; it may also move to a better point it alone was blocking, and anything left unblocked is placed. The setting was chosen on X-ray folds f0–f1 before the other folds and Complex I were scored (`results_wctx/swap_tune.md`): +1.8 points there, +1.0 on f2–f4, −0.7 and +0.2 on Complex I. Without the setting the step splits single waters in two: on folds f0–f1 at p ≥ 0.5, false waters rise from 68 to 92 per 100 for +0.4 points of recovery. Scoring the two new waters with Model C, each seeing the other, gives the same result as the plain step on the same scores (+1.7 against +1.5 on X-ray, −1.5 and −0.5 on Complex I for both).

**3. What separates the oracle from the method** (`wctx.py bound`). Model C trained on crystal-water context, given crystal waters with one fault of the first-pass placement at a time; same measure as the first table:

| Neighbouring waters given to the model | X-ray | Complex I held out | Complex I leave-one-out |
|---|---|---|---|
| All internal crystal waters, exact positions (oracle) | +7.3 | +6.9 | +7.5 |
| Only the crystal waters the first pass found, exact positions | +3.1 | +3.1 | +3.1 |
| The same waters, where the first pass placed them | +2.0 | +1.3 | +2.8 |
| All internal crystal waters + the first pass's false waters | +4.5 | 0.0 | +1.5 |
| Everything the first pass placed (two-pass) | +0.6 | −2.8 | −2.0 |

- **Missing neighbours cost about 4 points on every split** (7 → 3.1): the waters that are missed are the ones whose neighbours are also missed.
- **False waters cost 3 points on X-ray proteins and 6–7 on Complex I** (6.9 → 0.0, 7.5 → 1.5), where the first pass places 2.6 false waters per crystal water.
- **Position error of the placed neighbours costs 0–2 points.**

This model was trained only on exact crystal-water context and never saw a wrong neighbour, so part of these losses is that mismatch. The fair test of the method is the models trained on placed waters (rows 3–5 of the first table).

**What this means.** With these five inputs and the 4-2 network, neighbour information taken from the model's own placements does not change the result on Complex I. The oracle shows the information itself is valuable. What degrades it most is the waters the first pass misses and, on Complex I, the 2.6 "false" waters it places per crystal water. The next section checks whether those are wrong, or real waters missing from the cryo-EM models.

Not run: the 64-32 network, and nested first-pass models for the X-ray folds and Complex I leave-one-out.

### Are the Complex I "false" waters real? A cross-structure check

**Short answer: 13% of the pipeline's false waters (1,415 of 10,604) sit on a water that another of the five structures models.** Scored against the waters of all five structures, the pipeline places 133 false waters per 100 internal waters, not 262 (174 if only the related structure's waters are added), but most of that drop comes from the water set growing from 4,050 to 6,887. 68% of placed waters still match no modelled water in any of the five.

*Correction (re-scoring section below): this line used to read "about half of the false-water ratio comes from waters the deposited models lack". That holds for the ratio and misleads about the count, which falls by 13%.*

The five structures were modelled with very different numbers of waters (275 to 2,945), while the pipeline places about the same number in each (2,515 to 2,825). `scripts/xstruct.py` carries points between structures by fitting the local protein environment (matched chains, Cα atoms within 12 Å). Placed waters come from the best pipeline with models trained on X-ray proteins only, so nothing in them comes from Complex I.

**1. A fuller reference.** The waters of the other structures are carried into each structure and added where it has no water within 2.4 Å. The related structure is the other mammal (mouse, bovine) or the other *Y. lipolytica* structure.

| Reference | internal reference waters | recovered, % | false per 100 | placed waters that are false, % |
|---|---|---|---|---|
| The structure's deposited waters | 4,050 | 63.4 | 262 | 78 |
| + waters of the related structure | 5,547 | 61.2 | 174 | 71 |
| + waters of all four other structures | 6,887 | 55.4 | 133 | 68 |

| Structure | waters modelled | waters placed | false per 100: deposited | + related structure | + all four others |
|---|---|---|---|---|---|
| 8OM1 (mouse, 2.39 Å) | 2,945 | 2,825 | 111 | 108 | 101 |
| 7O71 (*Y. lipolytica*, 2.40 Å) | 1,616 | 2,806 | 234 | 219 | 146 |
| 7ZMB (*C. thermophilum*, 2.75 Å) | 1,593 | 2,630 | 233 | 233 (none) | 156 |
| 7R44 (bovine, 2.40 Å) | 905 | 2,515 | 380 | 131 | 117 |
| 6YJ4 (*Y. lipolytica*, 2.70 Å) | 275 | 2,786 | 1,532 | 244 | 158 |

![cross-structure check](results_xstruct/xstruct.png)

- **The ratio follows the reference, not the placements.** Per structure it runs from 111 to 1,532 with the deposited waters and from 101 to 158 with the fuller reference.
- **The same placements score the same against the same water model.** Bovine placements carried into the mouse structure lie on a mouse water 39.2% of the time, exactly the rate of the mouse structure's own placements (39.2%); against the bovine model they score 19.2%. For the two *Y. lipolytica* structures: 22.0% against 23.9%, and 4.3% against the sparse model.
- **The pipeline finds waters a model lacks about as often as waters it has.** Of 697 internal mouse waters missing from the bovine model it recovers 52.1%; of 726 waters of 7O71 missing from 6YJ4, 57.6% (deposited waters: 63.4%).
- **About 1.3 false waters per real water remain** (1.0 to 1.6 by structure). The mouse model, the most complete, barely moves (111 to 101). For X-ray proteins the figure is 0.7.

**2. Is a point found as a modelled water in another structure?** Within 1 Å after carrying it over (1.5 Å in brackets). Isolated = no modelled water of its own structure within 2.4 Å.

| Point set (all five structures) | points | found in another structure, % |
|---|---|---|
| The structure's own internal waters | 4,050 | 56.3 (65.0) |
| Placed, on a modelled water (≤ 1 Å) | 2,958 | 59.6 (69.3) |
| Placed, beside a modelled water (1–2.4 Å): false | 2,646 | 21.5 (45.2) |
| Placed, isolated: false | 7,958 | 22.8 (34.7) |
| Random cavity points, isolated | 10,000 | 4.8 (12.4) |

- **The test has power.** Real waters are found elsewhere 12 times as often as random points.
- **About 28% of the isolated false waters behave like the structure's own waters** (10% for the mouse structure up to 39% for 6YJ4; per structure, each one's rate placed between its random points and its own waters, weighted by its isolated false waters). The yardstick is the waters that were modelled, and those are the best ordered. By B-factor quartile within a structure, own waters are found elsewhere 80%, 57%, 45% and 42% of the time. The share also grows with the match radius (33% at 1.5 Å), so some isolated false waters are near-misses of a real water rather than exact hits. *Revised (re-scoring section below): this line called 28% a floor. On the two structures with enough known-missing waters (7R44, 6YJ4) and the same three target structures the share is 35% (30–42%) with own waters, 47% (40–55%) with waters known to be missing and 39% (33–46%) with the known-missing waters the pipeline itself recovers; the ranges overlap, so it is an estimate of about 35–47%, not a floor.*
- **False waters beside a modelled water (65 of the 262 per 100) are most likely displaced copies of it.** They sit 1–2.4 Å from a water the model has.
- **The model's probability carries real information.** Isolated points are found elsewhere 2% of the time below p = 0.05, 11% at 0.5–0.9, 21% at 0.9–0.99, 28% at 0.99–0.999 and 37% above 0.999.

Raising the threshold is still a poor fix (deposited waters as the reference; `results_xstruct/thresholds.md`):

| Threshold | recovered, % | false per 100 (beside + isolated) |
|---|---|---|
| p ≥ 0.5 | 63.4 | 262 (65 + 196) |
| p ≥ 0.9 | 57.2 | 184 (49 + 135) |
| p ≥ 0.99 | 44.6 | 111 (30 + 81) |
| p ≥ 0.999 | 29.5 | 56 (16 + 40) |

With leave-one-structure-out models the answer is the same (254 → 168 → 128 false per 100). It does not move with the fit settings (9 Å environment: 175 and 137; 16 Å: 174 and 133).

Limits:

- **Still incomplete.** A water missing from all five models cannot be seen by this test (false count too high), and a water carried from another structure need not exist in this one (false count too low), so the false count under all five is an estimate. Checking the cryo-EM maps directly is the next level of evidence.
- **Waters of another species may not exist in this one.** The all-four reference can over-count real waters; the related-structure row (174) is the cautious version, and 7ZMB has no close relative among the five.
- **Added waters are internal by an approximation.** A carried water counts as internal when a cavity grid point lies within 0.45 Å, which agrees with the stored label for 92–96% of a structure's own waters.
- **Checked independently.** A fresh review re-implemented the fit for two pairs (rates within 2 points), reproduced every table from the results file, and found the first write-up's conclusion too pessimistic: it had corrected the false count but kept the deposited waters as the denominator. Section 1 is the fix.

### Do the Complex I placed waters sit on cryo-EM density?

**Short answer: about one in four lies near a density peak, against one in ten by chance.** Of the placed waters with no modelled water within 2.4 Å, 23% lie within 1 Å of a density peak in the structure's own cryo-EM map. Comparable random cavity points score 9% and modelled waters 96%. Counting every kind of evidence, 47% of all placed waters have support and 53% have none.

`scripts/mapcheck.py` reads each structure's deposited EMDB map and finds density peaks: local maxima 2 to 5 Å from the modelled non-water atoms and above the map's empty-cavity level. Maps with voxels above 0.55 Å are first interpolated onto a finer grid, because a coarse grid loses peaks. Peak height is measured on the map's own scale, from 0 (empty cavity) to 1 (the modelled atoms within 8 Å). A point is near a peak when one of height ≥ 0.4 lies within 1 Å. That height is the one that best separates modelled waters from random cavity points; the placed waters play no part in choosing it. Placed waters come from models trained on X-ray proteins only.

| Point set (all five structures) | points | within 1 Å of a density peak, % |
|---|---|---|
| Own internal waters (built into this map) | 4,050 | 96.1 |
| Waters of the related structure that this model lacks | 1,497 | 50.4 |
| Placed, on a modelled water | 2,958 | 90.3 |
| Placed, beside a modelled water (1–2.4 Å): false | 2,646 | 4.3 |
| Placed, isolated: false | 7,958 | 23.0 |
| Random cavity points, isolated | 10,000 | 6.4 |
| Random cavity points at the placed waters' distance from the protein (matched chance) | 300,000 | 9.2 |

| Structure (deposited map) | own waters | related structure's waters missing here | placed, isolated | random, isolated | matched chance |
|---|---|---|---|---|---|
| 8OM1 (sharpened) | 96.3 | too few (27) | 15.9 | 3.6 | 6.3 |
| 7O71 (post-processed) | 95.4 | too few (47) | 29.1 | 11.9 | 15.6 |
| 7ZMB (density-modified) | 95.9 | none | 12.5 | 4.2 | 6.1 |
| 7R44 (composite of 3 focused maps) | 99.4 | 41.5 | 26.2 | 6.0 | 7.8 |
| 6YJ4 (post-processed) | 88.5 | 59.2 | 25.0 | 6.2 | 8.9 |

![density check](results_map/mapcheck.png)

- **Chance depends on the room for a peak.** A peak must lie 2 Å from every atom, and random cavity points sit closer to the protein than placed waters (median 2.5–2.6 Å against 2.7 Å). Random points re-weighted to the placed waters' distances score 9.2%, not 6.4%.
- **About 16% of the isolated false waters behave like modelled waters** (95% interval 15–17%; 7–20% by structure; 19% with unmatched chance). This is an estimate, not a bound. It falls to 9% at peak height 0.7 and moves with the match radius: 5% at 0.5 Å, 11% at 0.75 Å, 26% at 1.5 Å.
- **Against the related structure's missing waters the share is higher**: 55% in 7R44 (47–64%) and 32% in 6YJ4 (28–36%). Those waters are near a peak only 50% of the time. Some may not exist here and some are carried over slightly off, but it shows that a missing peak does not rule a water out.
- **The two tests agree.** Isolated false waters found in another structure are near a peak 43% of the time, the others 18%.
- **The model's probability tracks the evidence.** Isolated placed waters are near a peak 16% of the time at p 0.5–0.9 and 34% above 0.999, while their matched chance level falls from 12% to 7%.

The cross-structure check and the density check together, for the false placed waters (%):

| False placed waters | number | another structure only | density peak only | both | neither |
|---|---|---|---|---|---|
| Beside a modelled water | 2,646 | 18.8 | 3.1 | 1.3 | 76.9 |
| Isolated | 7,958 | 11.9 | 14.2 | 8.8 | 65.1 |
| Random cavity points, isolated (chance) | 10,000 | 3.3 | 5.3 | 1.1 | 90.3 |

All 13,562 placed waters, by model probability (%):

| p | placed waters | on a modelled water of the own structure | another structure or a density peak | neither |
|---|---|---|---|---|
| 0.5–0.9 | 3,436 | 8 | 20 | 71 |
| 0.9–0.99 | 3,525 | 17 | 24 | 59 |
| 0.99–0.999 | 2,953 | 24 | 28 | 48 |
| 0.999–1 | 3,648 | 38 | 28 | 34 |
| All | 13,562 | 22 | 25 | 53 |

- **Support rises with probability, from 29% to 66%.**
- **"Supported" is generous**: 10% of random isolated cavity points pass one of the two tests, and 612 of the supported waters lie beside a modelled water (most likely displaced copies).
- **"Neither" is an upper limit on wrong placements, not an estimate.** Each test misses real waters.

**Density peaks the models lack are not a usable reference.** Peaks of height ≥ 0.4 with no modelled water within 2.4 Å, internal:

| Structure | modelled internal waters | unmodelled peaks | found as a water in another structure, %: peaks / own waters / random | placed by the pipeline, %: peaks / own waters / random |
|---|---|---|---|---|
| 8OM1 | 1,545 | 390 | 5 / 43 / 1 | 25 / 61 / 6 |
| 7O71 | 914 | 1,690 | 9 / 52 / 3 | 20 / 66 / 8 |
| 7ZMB | 882 | 666 | 7 / 48 / 3 | 21 / 58 / 9 |
| 7R44 | 535 | 769 | 44 / 90 / 7 | 53 / 76 / 10 |
| 6YJ4 | 174 | 1,214 | 42 / 65 / 8 | 42 / 56 / 11 |

- **Where the model is sparse (7R44, 6YJ4) many unmodelled peaks are waters**: 44% and 42% are confirmed in another structure, and the pipeline places 53% and 42% of them.
- **In the other three maps few are confirmed elsewhere** (5–9%), so the peaks are not added to the reference.
- **Counting every unmodelled peak as a water barely lowers the false count**: 10,604 → 8,925 false placed waters (78% → 66% of placed waters). The ratio per 100 internal waters falls from 262 to 102 mainly because the reference doubles (4,050 → 8,779 waters), so it is not a bound.

With leave-one-structure-out models the answer is the same (24% of isolated false waters near a peak, matched chance 10%, share 17%; 51% of placed waters unsupported).

Limits:

- **A peak is not proof of a water, and no peak is not proof of absence.** Peaks can be ions, lipid or noise; waters with high B-factors are not resolved at 2.4–2.75 Å.
- **"Near a peak" means within 1 Å.** Only 5% of the isolated placed waters have a peak within 0.5 Å, against 89% of modelled waters.
- **The five maps were processed differently.** Heights are relative to each map, but noise still differs: matched chance runs from 6% to 16%, so raw rates are not comparable across maps.
- **Matching for distance to the protein is one of several possible chance models.** It cannot tell more room for a peak from a more water-like site, so the true chance level lies between 6% and 9%.
- **Deposited maps only.** Half maps and unsharpened maps were not used, so noise peaks cannot be told from signal.
- **Checked independently.** A fresh review re-implemented the map reader and peak finder for all five structures (headline rates within 1.5 points, on the deposited grids) and found the first write-up overstated three things: two "floors" that were not bounds, a chance level that was too low, and rates that depended on the map's voxel size. The matched chance level, the finer grid and the wording above are the fixes.

### Ranked water list for the five Complex I structures

**`results_waters/` lists every water the pipeline places in the five Complex I structures, with a confidence tier and its evidence.** The strongest new candidates are the 975 tier A or B sites where another Complex I structure models a water; 490 of them also have a density peak.

| File | Content |
|---|---|
| `complex1_waters.csv` | One row per water: structure, rank, tier, probability, coordinates, evidence, the modelled water within 2.4 Å, the structures with a water at that site, density peak height, nearest residue |
| `<structure>_waters.pdb` | The same waters in the frame of the deposited model. Chain = tier (w, x, y, z for A, B, C, D; letters no deposited model uses), residue number = rank, occupancy = probability, B-factor = evidence code |
| `waters.md` | The tables below and the column notes |

B-factor codes: 0 own model; 10 new, other structure + density peak; 20 new, other structure; 30 new, density peak; 40 beside a modelled water; 50 new, no support.

Example: 6YJ4 rank 4 (tier A, p = 1.00) lies 2.6 Å from Asp556 of chain G. The 6YJ4 model has no water within 18 Å, but 8OM1, 7O71 and 7R44 each model a water at that site, and the 6YJ4 map has a density peak of height 0.53 there.

By tier, % of the tier's waters. Own model = a modelled water of the same structure within 1 Å; beside = one 1–2.4 Å away, most likely a displaced copy; new = none within 2.4 Å:

| Tier | p | placed | own model | new: other structure + density | new: other structure | new: density peak | beside a modelled water | new: no support |
|---|---|---|---|---|---|---|---|---|
| A | 0.999–1 | 3,648 | 38 | 8 | 7 | 7 | 17 | 23 |
| B | 0.99–0.999 | 2,953 | 24 | 7 | 7 | 9 | 20 | 34 |
| C | 0.9–0.99 | 3,525 | 17 | 4 | 8 | 8 | 22 | 42 |
| D | 0.5–0.9 | 3,436 | 8 | 2 | 5 | 9 | 19 | 55 |
| All | ≥ 0.5 | 13,562 | 22 | 5 | 7 | 8 | 20 | 38 |

The two flags of the 7,958 new waters beside their chance levels (random cavity points; for density, matched for distance to the protein), %:

| Tier | new waters | water in another structure | chance | density peak | matched chance | density peak where no other structure has a water |
|---|---|---|---|---|---|---|
| A | 1,639 | 34.2 | 4.3 | 33.6 | 6.6 | 23.7 |
| B | 1,661 | 25.0 | 4.3 | 27.2 | 7.8 | 20.5 |
| C | 2,172 | 19.0 | 4.3 | 20.1 | 9.6 | 16.8 |
| D | 2,486 | 10.3 | 4.3 | 15.8 | 11.6 | 14.6 |
| All | 7,958 | 20.6 | 4.3 | 23.0 | 9.2 | 17.9 |

By structure, number of waters:

| Structure | modelled waters (internal) | placed | own model | new: water in another structure | of those in tier A or B | ... and with a density peak | new: density peak only | beside a modelled water | new: no support |
|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 2,945 (1,545) | 2,825 | 1,106 | 42 | 20 | 8 | 115 | 908 | 654 |
| 7O71 | 1,616 (914) | 2,806 | 671 | 201 | 109 | 60 | 369 | 567 | 998 |
| 7R44 | 905 (535) | 2,515 | 483 | 512 | 305 | 158 | 242 | 269 | 1,009 |
| 7ZMB | 1,593 (882) | 2,630 | 577 | 164 | 99 | 24 | 135 | 695 | 1,059 |
| 6YJ4 | 275 (174) | 2,786 | 121 | 723 | 442 | 240 | 272 | 207 | 1,463 |
| All | 7,334 (4,050) | 13,562 | 2,958 | 1,642 | 975 | 490 | 1,133 | 2,646 | 5,183 |

- **A water in another structure is the stronger flag.** 21% of new waters have one, against 4% of random cavity points, and the rate rises from 10% in tier D to 34% in tier A.
- **A density peak alone is weak evidence.** Where no other structure has a water, 18% of new waters are near a peak against 9% by chance, and in tier D the rate (15%) barely exceeds chance (12%).
- **Up to 39% of the flags are chance.** Random cavity points would give about 345 other-structure flags (1,642 seen) and 735 density flags (1,831 seen), so at most about 1,080 of the 2,775 flagged new waters.
- **Added with the second-stage list (below): two stricter chance levels.** Weighted to the structures the new waters sit in, the other-structure chance is 5.1% instead of 4.3% (about 405 flags expected, so up to 41%). The same p ≥ 0.5 points placed in a random order give 17% and 19% for the two flags; tier C is 1 to 2 points above that and tier D is below it.
- **"No support" is not "wrong".** A water that the related structure models but this one lacks is near a density peak here only 50% of the time.
- **Positions are points of the 0.5 Å search grid, not refined coordinates.** Placed waters on a modelled water lie a median 0.58 Å from it.
- **The evidence is independent of the training data.** The models were trained on X-ray proteins only and never saw a Complex I structure.
- **Checked.** `waterlist.py check` compares the files with the density-check results (every evidence class, per structure), with each other, and with the deposited models read by a second reader (gemmi). An independent review re-derived classes and nearest residues exactly, the other-structure flag for two structures with its own superposition (98% agreement) and the density flag with its own map reading (93–94%). It asked for the chance levels, the unused chain letters and the column notes, which are now in.

### Mined near-miss negatives: training on the model's own blockers

**Short answer: it does not help, so the reference pipeline stays.** A fifth of the placed waters sit 1–2.4 Å from a crystal water and block its site. Removing those once, using the crystal waters, would lift recovery from 79.9% to 88.5% on X-ray proteins and from 63.4% to 75.3% on Complex I; removing every replacement as well, to 94.8% and 93.0%. Retraining Model B with those points as negatives gets none of that: at the same false count recovery is 10 points lower on X-ray proteins, 2 lower on Complex I held out and 9 lower on leave-one-out. A milder version changes nothing on X-ray proteins and loses 1–3 points on Complex I. The check did turn up a lead: a second classifier, trained only to tell a site from the points beside it, adds about 2 points on X-ray proteins.

**What was tried** (`scripts/mine.py`). The reference training set draws its near-miss negatives at random from the cavity points 1.2–2.4 Å from a crystal water. Here the model chooses them: a model that never saw the protein scores its cavity points, and the near-miss points it takes for water become the negatives.

| Training set | Near-miss negatives |
|---|---|
| Placed blockers | waters the held-out model places 1.2–2.4 Å from a crystal water replace random near misses |
| High-score near misses | all redrawn from the near-miss points the held-out model scores p ≥ 0.5 |
| Blockers + high-score | the placed blockers, the rest redrawn from the p ≥ 0.5 points |
| Placed blockers, X-ray only | as the first, but Complex I structures keep their random near misses (X-ray folds only) |

Set size and the water : non-water ratio are those of the reference set; same 75 inputs, 4-2 network, 5 seeds. The model that mines a protein was trained on neither that protein nor the test proteins of the model being trained (50 extra miner models, 190 retrained models; `scripts/run_mine.sh`). In X-ray proteins the placed blockers replace about half of the random near misses. In Complex I structures there are more blockers than near-miss negatives, so they replace 96–98% of the random near misses and 9–12% of the original random negatives as well.

**Result.** Recovered %; false per 100 at p ≥ 0.5, then the difference in recovery at the reference's false count (threshold moved; paired by protein, 95% interval from resampling proteins):

| Training negatives | X-ray folds f2–f4 | Complex I held out | Complex I leave-one-out |
|---|---|---|---|
| Reference (random near misses) | 79.5; 71 | 63.4; 262 | 66.1; 254 |
| Placed blockers | 69.3; 66 · −9.6 (−11.4 to −7.7) | 60.0; 242 · −2.1 (−2.7 to −1.5) | 56.7; 239 · −8.6 (−10.6 to −7.2) |
| High-score near misses | 79.8; 64 · +0.8 (−0.7 to +2.4) | 52.4; 169 · −2.6 (−3.5 to −1.8) | 62.6; 216 · −1.1 (−1.9 to −0.7) |
| Blockers + high-score | 69.0; 65 · −9.6 (−11.9 to −7.3) | 54.1; 177 · −3.3 (−5.2 to −1.8) | 57.8; 230 · −6.7 (−9.9 to −5.1) |
| Placed blockers, X-ray only | 77.3; 66 · −1.7 (−3.4 to +0.0) | same set as "placed blockers" | not run |

![Recovery against false waters for the reference and the three mined training sets](results_mine/mine_curves.png)

- **No set is adopted.** The choice was to be made on X-ray folds f0–f1; the best there (high-score near misses) is −0.4 points (−2.2 to +1.4). The Complex I intervals rest on five related structures; with the 4-2 network every structure is lower for every set except one (6YJ4, placed blockers, held out: +0.6).
- **Fewer false waters at p ≥ 0.5 is a stricter threshold, not a gain.** High-score near misses place 169 false per 100 on Complex I held out instead of 262, but recovery falls to 52.4%; at 262 false it recovers 60.8% against 63.4%.
- **The damage grows with the Complex I blockers.** With blockers from X-ray proteins only the loss is about 2 points (X-ray folds −1.7, Complex I held out −2.1). With Complex I blockers added (about three quarters of the roughly 2,900 mined points in an X-ray fold's training set) it is 9–10. Two things change together and were not separated: the number of blockers (Complex I has twice as many per water), and the certainty of the label. A blocker is called wrong because a modelled water sits 1–2.4 Å away, and in a cryo-EM model that position may itself be off. Of the reference pipeline's placed waters 1–2.4 Å from a modelled water, 22% have a water within 1 Å in another structure, against 11% of random points beside a water.

**Why it fails** (`mine.py oracle`, `mine.py fit`, `mine.py capacity`). The oracle rows use the reference model's scores with everything else unchanged; they are not a limit on what retraining could reach.

| | X-ray, 5 folds | Complex I held out | Complex I leave-one-out |
|---|---|---|---|
| Reference pipeline | 79.9%; 70 | 63.4%; 262 | 66.1%; 254 |
| Oracle: placed blockers removed once | 88.5%; 56 | 75.3%; 245 | 77.1%; 236 |
| Oracle: removed until none is left | 94.8%; 43 | 93.0%; 214 | 92.3%; 209 |
| Rounds needed, median per protein | 3 | 24 | 18 |
| Placed waters beside a crystal water | 19.5% | 19.5% | 18.4% |
| … of them within 1.5 Å of it | 54% | 44% | 43% |
| Crystal waters with a placed water within 1.0 / 1.5 / 2.0 Å | 79.9 / 91.6 / 96.8% | 63.4 / 86.5 / 95.5% | 66.1 / 87.0 / 95.5% |
| Chance: random cavity points with a placed water within 1.5 / 2.0 Å | 23 / 33% | 38 / 55% | 37 / 54% |

- **On X-ray proteins a blocker is more often a near miss in position than a wrong site.** 54% of them sit within 1.5 Å of the water, and the pipeline puts a water within 2 Å of 96.8% of the crystal waters, against 33% of random cavity points. On Complex I the same figure (95.5%) says less: 3.3 waters are placed per crystal water, so 55% of random cavity points have one within 2 Å, and 56% of the blockers are more than 1.5 Å from the water.
- **Remove one blocker and a neighbour takes its place.** The oracle needs a median 3 rounds on X-ray proteins and 24 on Complex I before no blocker is left.
- **The retrained model does the same.** On the proteins it was trained on, the model trained on placed blockers did learn them: it scores 59% of them as water (reference 94%), and a blocker outranks the site it blocks 14% of the time (47%). Yet it loses 498 waters there that the reference recovers. In 395 of them (79%) another near-miss point that was not mined takes the site; in 33 (7%) the site falls below p 0.5. Recovery on those proteins falls from 81.0% to 75.7%. What the model learns about a mined point does not carry to the points around it.
- **With high-score near misses the sites lose score instead.** Of the 424 waters that model loses on its training proteins, 211 (50%) have their site below p 0.5.
- **A larger network is no longer worse, and still not better.** 64-32 network, Complex I held out: −0.2 points (−2.6 to +1.0) for placed blockers, with 2 of 5 structures up, and −0.7 (−2.4 to +0.1) for blockers + high-score. On its own training proteins the pattern is the same (recovery 79.8% → 73.7%; 416 of 516 lost waters go to a near-miss point that was not mined). This was run for Complex I held out and two sets only, and these models stop after 4–11 epochs, so it does not show what a 64-32 network could fit.

**What this means.** Trained point by point with these labels, Model B does not separate a site from the points 1–2 Å beside it, and harder negatives do not teach it to. The inputs do hold some positional signal (`mine.py probe`, found by the independent review and reproduced here). A separate gradient-boosting classifier on the same 75 inputs, trained to tell on-site points (≤ 1 Å from a crystal water) from beside points (1.2–2.4 Å) among those a held-out model scores p ≥ 0.5, reaches a held-out AUC of 0.74–0.75 (chance 0.5). Ordering the reference model's p ≥ 0.5 points by probe × p instead of p:

| Test set | Reference | Probe order | Difference at the reference's false count |
|---|---|---|---|
| X-ray folds f0–f1 | 80.3; 68 | 83.4; 71 | +2.8 (+0.6 to +4.7) |
| X-ray folds f2–f4 | 79.5; 71 | 81.8; 74 | +2.1 (+0.3 to +3.9) |

That is one untuned setting on X-ray proteins only, and about 2 points against the 9–15 the oracle shows. It is a lead for a next step, not a result. For Complex I the cryo-EM map is the other candidate signal for position.

**Checked.**
- `mine.py selfcheck` re-reads every training set (size, water count and waters equal the reference set; no duplicate points) and re-derives the leak rule from the folds files for all 2,375 (test fold, protein) pairs. On a sample (4 X-ray proteins per fold and arm, and every Complex I structure) it also checks that each mined point is a grid point 1.2–2.4 Å from a crystal water that its miner scores p ≥ 0.5, and places the blockers again with a second routine (39,166 of 39,186 agree).
- An independent review recomputed the result table with its own placement, tally, threshold matching and bootstrap (within 0.1 point), re-derived the leak rule from the raw files (including each of the 335 run files' stored input scaling, recomputed from the training list it claims), recomputed miner scores from the saved weights, and checked all 8,082 training-set files. It found no difference between reference and retrained models other than the negatives that could explain the result. Its caveats were about the explanations above, which now follow its findings: the two oracle figures kept apart, chance levels beside the 2 Å figures, what happens at the lost sites, the limits of the 64-32 check, and the probe.

**Limits.**
- Early stopping of a retrained model uses the mined version of the same validation proteins (best validation loss 0.34–0.41 against 0.23 for the reference), and 12 of 190 retrained runs reached the 150-epoch limit (reference: none).
- Complex I intervals come from resampling five related structures and are not calibrated.
- One round of mining only. The 64-32 network was not run on the X-ray folds or leave-one-out, and the probe not on Complex I.
- Not verified independently: the leave-one-out oracle rows, the repeated oracle on Complex I, and the changes made after the review.

### Second stage: a classifier for the exact position

**Short answer: it helps, most clearly on Complex I.** A second classifier says which of Model B's high-scoring points is on the water site, and the placement walks the points in that order. At the reference's false count, recovery rises by 6.2 points on Complex I held out and 4.7 on Complex I leave-one-out (5.5 to 7.0 and 3.8 to 5.7 over five refits), and all five structures gain in every refit. On X-ray proteins it rises by 3.9 points (3.7 to 4.5 over refits), of which about 3 need nothing beyond Model B's 75 inputs. The gain comes from waters that the reference placed 1–2 Å beside a site and that now land on it; the false waters far from any crystal water are untouched. Model B, its training set and the 2.4 Å spacing are unchanged; no network is trained.

**What it is** (`scripts/position.py`). The reference pipeline places a water at the point with the highest probability p, then at the next one at least 2.4 Å away. One placed water in five lands 1–2.4 Å beside a crystal water and blocks its site, and training Model B on those points does not help (previous section). The second stage is a gradient-boosting classifier that gives every p ≥ 0.5 point a score q for "within 1 Å of a crystal water". Placement is the same rule on the same points, in the order q × p instead of p.

- **Inputs (97):** Model B's 75 inputs; Model B's score at the point (3); and 19 numbers that describe the search grid around the point within 1.0, 1.5 and 2.4 Å: how many grid points there are, their mean and highest probability, how many score p ≥ 0.5, the share that outscore the point, the distance to the score-weighted centre, and the Dowser energy relative to the lowest nearby.
- **Training points:** the p ≥ 0.5 points of the training proteins, under a model that saw neither that protein nor the test proteins (the leak rule of the mined sets, same held-out models). Positives are points within 1 Å of a crystal water; negatives are every other p ≥ 0.5 point more than 1.2 Å from one. 33,604–36,855 positives against 34,913–41,657 negatives in the X-ray folds; 44,029 against 47,292 for Complex I.
- **Complex I is not in its training set.** For both Complex I tests the second stage is trained on the 233 X-ray proteins only.

**Chosen on X-ray folds f0–f1 only.** Twelve configurations were compared there: three input sets, two kinds of negatives, two exponents on q (grid in `results_position/position.md`). With Model B's 75 inputs, taking every other point as a negative instead of only the points beside a site moves the gain from +2.8 to +3.6; adding the grid inputs moves it from +3.6 to +4.2 and the held-out AUC for site against beside points from 0.74 to 0.80. The top rows are within noise of each other. The choice (all inputs, every other point as negative, exponent 1) was committed before any other partition was run.

**What was already known.** The first row of that grid is the probe of the previous section, which had already been scored on X-ray folds f2–f4 (+2.1) before this task started. So f2–f4 were not untouched for this idea; what is new there is the step from the probe to the chosen configuration, +1.9 (+0.2 to +3.5). Complex I had not been scored for it in any form.

**Result.** Recovered %; false per 100 with every p ≥ 0.5 water kept; then the difference in recovery at the reference's false count (paired by protein, 95% interval from resampling proteins), and the range of that difference when the second stage is refitted with five seeds. The second stage never places more false waters than the reference, so no threshold had to be moved.

| Test set | Internal crystal waters | Reference | Second stage | Difference at the reference's false count | Range over 5 refits |
|---|---|---|---|---|---|
| X-ray folds f0–f1 (used to choose) | 1,515 | 80.3; 68 | 84.5; 63 | +4.2 (+2.4 to +5.8) | +3.8 to +5.0 |
| X-ray folds f2–f4 | 2,322 | 79.5; 71 | 83.5; 67 | +3.9 (+2.3 to +5.5) | +3.7 to +4.5 |
| Complex I held out | 4,050 | 63.4; 262 | 69.7; 260 | +6.2 | +5.5 to +7.0 |
| Complex I leave-one-out | 4,050 | 66.1; 254 | 70.9; 248 | +4.7 | +3.8 to +5.7 |

For Complex I the refit range is the honest spread: resampling five related structures gives narrower intervals (+5.5 to +7.1 and +4.1 to +5.3) that leave out the fit-to-fit noise. By structure, over the five refits:

| Test set | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|
| Complex I held out | +4.9 to +7.0 | +4.8 to +6.5 | +6.9 to +7.9 | +5.7 to +8.4 | +3.4 to +8.6 |
| Complex I leave-one-out | +4.7 to +6.8 | +2.3 to +4.8 | +3.7 to +6.2 | +2.9 to +5.1 | +4.0 to +6.9 |

![Recovery against false waters for the reference order and the second stage](results_position/position_curves.png)

**Which inputs carry the gain** (`position.py extra`; difference at the reference's false count with inputs left out, same negatives):

| Test set | All 97 inputs (chosen) | Model B's 75 inputs only | Score and grid inputs only (22) | Without the 70 atom descriptors (27) | Earlier probe (75 inputs, beside negatives) |
|---|---|---|---|---|---|
| X-ray folds f2–f4 | +3.9 | +3.0 | +1.9 | +2.3 | +2.1 |
| Complex I held out | +6.2 | +3.0 | +4.0 | +5.0 | +2.7 |
| Complex I leave-one-out | +4.7 | +1.5 | +3.8 | +3.4 | +0.6 |

- **On X-ray proteins most of the gain needs no grid inputs:** +3.0 of +3.9; the grid inputs add +0.9 (−0.5 to +2.3), which is within noise.
- **On Complex I the grid inputs double it:** +3.0 → +6.2 held out (+3.2; +2.6 to +5.2) and +1.5 → +4.7 leave-one-out (+3.2; +2.1 to +4.5). The pattern of Model B's scores around a point carries over to the cryo-EM structures better than the atom descriptors do.
- Shuffling one input group at a time lowers the held-out AUC (site against beside, f0–f1, 0.804) by 0.105 for the scores within 1.0 Å, 0.102 for those within 2.4 Å, 0.051 for the 70 atom descriptors and 0.000 for Model B's score at the point. That table measures the classifier, not the placement; the table above measures the placement.

**Where the gain is.**

- **Waters land on the site instead of 1–2 Å beside it.** Judged at other match radii, the gain is +3.7 / +3.9 / +1.7 / +0.7 points at 0.75 / 1.0 / 1.5 / 2.0 Å (X-ray f2–f4), +4.6 / +6.2 / +2.6 / +0.4 (Complex I held out) and +2.9 / +4.7 / +1.6 / +0.1 (leave-one-out). Placed waters beside a crystal water fall from 19.8% to 17.4%, 19.5% to 17.6% and 18.4% to 17.0%.
- **False waters far from any crystal water do not change:** 23.8% → 23.8% of placed waters on X-ray f2–f4, 58.7% → 59.0% on Complex I held out, 58.8% → 58.7% on leave-one-out.
- **Waters are lost as well as gained:** 208 gained and 117 lost on X-ray f2–f4 (6% of the waters the reference recovers; 47 of 139 proteins unchanged), 585 and 332 on Complex I held out (13%), 514 and 323 on leave-one-out (12%).
- **The site comes first more often.** Among crystal waters with a p ≥ 0.5 point on the site and another beside it, the on-site point is ranked first for 70.9% under p and 76.5% under q × p (X-ray f2–f4; 1,874 waters; a random order gives 50.4%), 52.4% → 62.3% (Complex I held out; 3,707 waters; random 36.4%) and 58.1% → 64.7% (leave-one-out; 3,650 waters; random 39.4%).
- **Crowded sites gain most on X-ray proteins only.** Recovery for crystal waters with 0 / 1 / 2+ other waters within 3.5 Å: 92.1 / 81.4 / 59.3% → 94.0 / 85.6 / 65.6% (X-ray f2–f4). On Complex I the gain is about the same in each group: 71.5 / 65.4 / 52.1% → 78.0 / 71.1 / 58.8% (held out).
- **Along the curve, part of the gain is ranking.** Recovery at half the reference's false count:

| Test set | Reference | Reference's waters, ranked by q × p | Second stage's waters, ranked by p | Second stage |
|---|---|---|---|---|
| X-ray folds f2–f4 | 72.7 | 74.7 | 76.9 | 79.7 |
| Complex I held out | 48.4 | 52.7 | 55.0 | 58.1 |
| Complex I leave-one-out | 52.5 | 54.9 | 56.2 | 59.1 |

  The second stage reaches the reference's recovery with 35 false waters per 100 instead of 71 on X-ray f2–f4, 165 instead of 262 on Complex I held out and 176 instead of 254 on leave-one-out. As a confidence score for the reference's own placed waters, q × p separates on-site from false better than p: AUC 0.85 against 0.78 (X-ray f2–f4), 0.75 against 0.69 (Complex I held out), 0.74 against 0.70 (leave-one-out).
- **Against the fuller Complex I reference the gain is smaller.** Tallied against the waters of all five structures (6,887 internal; `position.py fuller`), recovery goes from 55.4% to 60.5% at 133 → 131 false per 100 (held out) and from 57.6% to 61.3% at 128 → 124 (leave-one-out). Of the 2,837 waters that a model lacks and another structure has, 43.9% → 47.4% and 45.4% → 47.8% are found: +3.5 and +2.4 points, against +6.2 and +4.7 on the deposited waters.
- **Complex I structures in the second stage's training set change nothing overall.** With the other four structures added (weighted equally with the X-ray proteins), leave-one-out is +4.7 again, with different structures ahead.

For scale: deleting each placed blocker once with the crystal waters known (an oracle with every other score fixed, not a limit on what a model can reach) gives +8.6 points on X-ray proteins and +11.9 on Complex I held out.

**Controls.**
- The real q permuted among a protein's p ≥ 0.5 points costs 11 to 15 points on X-ray proteins and 10 to 12 on Complex I: the order matters, and a wrong one is much worse than p alone.
- The same classifier fitted to shuffled labels costs 5 to 7.5 points. This control is narrow: its q is nearly constant, so it mostly re-orders points whose p is almost tied.
- With q = 1 the new code reproduces the reference (same totals on all three test sets; same placed waters in 241 of 243 proteins, ties in the other two).

**Checked.**
- `position.py selfcheck`: the q = 1 comparison above; the 19 grid inputs agree with a brute-force version on 240 sampled points (largest difference 7e-14); the leak rule holds for all 3,515 (test fold, training protein) pairs; the stored q of every test protein, placed again with a plain one-at-a-time greedy and tallied, gives the reported numbers.
- An independent review recomputed every table with its own code (its refit matches the stored q to 3e-8 on 813,533 points), re-derived the leak rule from the raw run files and found no leak, and confirmed from file times that the choice was frozen before the other partitions were run. Its findings are the reason for the refit ranges, the input table, the gained/lost counts and the first three limits below; each was confirmed with `position.py extra` before the text was changed.
- From the review only, not rerun here: over eight refits Complex I held out is +5.5 to +7.0 and leave-one-out +3.8 to +5.7; q alone as the order gives +3.0 / +6.2 / +4.3 (X-ray f2–f4 / held out / leave-one-out); a 0.75 Å label gives the same gain and a 1.5 Å label loses it on X-ray proteins (−0.9) and most of it on Complex I (+3.3 / +1.1); none of 15 untrained orderings built from the same grid numbers gains more than 0.8 points.

**Limits.**
- X-ray folds f2–f4 are not an untouched test of this idea (see "What was already known"); Complex I is.
- One fit is reported. Refitting moves the Complex I totals by about ±1 point and single structures by 1 to 5 points; no structure loses in any refit.
- The secondary analyses (curve, site first, inputs, radii, gained and lost, fuller reference) were written after the main result was known, and the `run` step was executed more than once (first stopped for memory, then again after output-only additions). The model, its settings and the configuration did not change after the choice was committed.
- Grid points at exactly 1.0 and 1.5 Å fall inside or outside a shell by floating-point rounding. A refit with those shells made unambiguous gives +4.3 / +6.7 / +5.0 (review), inside the refit range.
- One configuration out of twelve was chosen on f0–f1; the gradient-boosting settings were not tuned.
- It does nothing for the false waters far from any crystal water, which are most of the false waters on Complex I.
- q × p is an ordering score, not a probability; its calibration was not checked. The ranked water list in `results_waters/` comes from the reference order; `results_waters_stage2/` holds the list in the second-stage order (next section).
- The grid inputs are tied to the 0.5 Å search grid and to Model B's scores; another grid or model needs a new second stage.
- The changes made after the review have not been reviewed again.

### Water list in the second-stage order

**`results_waters_stage2/` is the Complex I water list placed in the order q × p, with q averaged over five refits of the second stage.** It recovers 71.2% of the internal modelled waters against 63.4% for the reference-order list, at 259 against 262 placed waters without a modelled water per 100. The gain is in the top 5,000 ranks; the bottom of the list gets weaker. Models (X-ray proteins only), candidate points, 2.4 Å spacing and evidence tests are those of `results_waters/`, which is kept for comparison.

The files have the same layout, with two more columns: `q` and `score` = q × p. The score ranks the waters and fills the occupancy column of the PDB files; it is not a probability. Tiers are bands of the score that hold as many waters as the probability bands of the reference-order list (3,648, 2,953 and 3,525; the rest are tier D). No Complex I water is used to set the cut-offs (0.7829, 0.5806, 0.2618).

Random order = the same p ≥ 0.5 points and the same 2.4 Å rule, walked in a random order (3 draws). It is what the first stage gives before any ordering, so it is the level an order has to beat.

| Number of waters | Random order (mean of 3) | Reference order (p) | Second-stage order (q × p) |
|---|---|---|---|
| placed | 13,539 | 13,562 | 13,781 |
| internal modelled waters recovered (of 4,050), % | 48.9–49.2 | 63.4 | 71.2 |
| placed with no modelled water within 1 Å, per 100 internal modelled waters | 279 | 262 | 259 |
| own model (a modelled water within 1 Å) | 2,247 | 2,958 | 3,273 |
| beside a modelled water (1–2.4 Å) | 3,433 | 2,646 | 2,371 |
| new: water in another structure | 1,354 | 1,642 | 1,769 |
| ... of those in tier A or B | | 975 | 1,099 |
| new: density peak only | 1,027 | 1,133 | 1,206 |
| new: no support | 5,478 | 5,183 | 5,162 |

- **The order p adds 14 points over a random order and the second stage 8 more.** The order q alone, without p, gives 70.4% at 261.
- **Waters are lost as well as gained.** 603 modelled waters are recovered by the new list only and 290 by the reference-order list only (11% of those it recovers).

**Averaging the refits** (`position.py ensemble`; difference in recovery at the reference's false count, points):

| Test set | one refit: mean of five (range of ten) | five refits averaged | five other refits averaged |
|---|---|---|---|
| Complex I, held out | +6.4 (+5.5 to +7.0) | +7.7 | +7.6 |
| Complex I, leave-one-out | +4.8 (+3.8 to +5.7) | +5.3 | +5.1 |
| X-ray folds f2–f4 | +4.1 (+3.7 to +4.5) | +4.6 | +4.6 |

- **Averaging adds 1.2 to 1.4 points on Complex I held out, where both averages are above all ten single refits.** Leave-one-out and on X-ray proteins it adds 0.3 to 0.5 and the averages are inside or at the top of the single-refit range.
- **Its clearer effect is reproducibility.** On Complex I held out two single refits place 53–54% of their waters on the same grid points; two averages of five place 73%.

**By tier**, % of the tier's waters, reference order → second-stage order:

| Tier | score | placed | own model | new: water in another structure | new: density peak only | beside a modelled water | new: no support |
|---|---|---|---|---|---|---|---|
| A | ≥ 0.7829 | 3,648 → 3,648 | 38 → 45 | 15 → 18 | 7 → 7 | 17 → 11 | 23 → 20 |
| B | 0.5806–0.7829 | 2,953 → 2,953 | 24 → 27 | 14 → 15 | 9 → 10 | 20 → 18 | 34 → 30 |
| C | 0.2618–0.5806 | 3,525 → 3,525 | 17 → 17 | 12 → 12 | 8 → 9 | 22 → 21 | 42 → 40 |
| D | < 0.2618 | 3,436 → 3,655 | 8 → 7 | 7 → 6 | 9 → 10 | 19 → 19 | 55 → 58 |
| D, its first 3,436 | | 3,436 → 3,436 | 8 → 7 | 7 → 7 | 9 → 10 | 19 → 20 | 55 → 57 |
| All | | 13,562 → 13,781 | 22 → 24 | 12 → 13 | 8 → 9 | 20 → 17 | 38 → 37 |

By pooled rank (the waters of the five structures sorted by p, or by score), %:

| Pooled rank | own model | new: no support |
|---|---|---|
| 1–1,000 | 44 → 58 | 16 → 12 |
| 1,001–3,000 | 36 → 41 | 23 → 22 |
| 3,001–5,000 | 27 → 32 | 31 → 26 |
| 5,001–8,000 | 21 → 22 | 37 → 36 |
| 8,001–11,000 | 14 → 15 | 46 → 44 |
| 11,001–13,000 | 8 → 6 | 57 → 56 |
| 13,001–end (562 → 781 waters) | 7 → 3 | 58 → 73 |

- **The score sorts better than the probability in the top 5,000.** The first 1,000 waters are 58% own model against 44%. Tier A holds 11% waters beside a modelled water against 17%.
- **From rank 5,000 to 11,000 nothing changes, and below that the list is weaker.** The last 781 waters are 73% without support. Tier D has more waters without support in every structure.

**The two flags of the new waters**, %, second-stage list (reference-order list in brackets):

| Tier | new waters | water in another structure | chance | density peak | matched chance |
|---|---|---|---|---|---|
| A | 1,634 (1,639) | 39.5 (34.2) | 5.3 | 37.7 (33.6) | 6.9 |
| B | 1,625 (1,661) | 27.9 (25.0) | 5.2 | 30.0 (27.2) | 8.3 |
| C | 2,172 (2,172) | 20.1 (19.0) | 5.1 | 21.5 (20.1) | 9.3 |
| D | 2,706 (2,486) | 8.6 (10.3) | 4.7 | 15.1 (15.8) | 11.9 |
| All | 8,137 (7,958) | 21.7 (20.6) | 5.1 | 24.3 (23.0) | 9.5 |
| Random order | 7,859 | 17.1–17.4 | | 19.3–19.5 | |

Chance = random cavity points with no modelled water within 2.4 Å. For another structure it runs from 1.4% in 8OM1 to 7.7% in 6YJ4, so it is weighted here to the structures the new waters sit in (4.3% with the structures weighted equally, as in the previous list's table).

- **Tiers A and B hold the supported new waters.** Against a random order of the first stage's points they are 22 and 11 points higher for the other-structure flag, and 18 and 11 for a density peak.
- **Tier C is barely above an unranked water of the first stage (+3, +2) and tier D is below it (−9, −4).** That is 4,878 of the 8,137 new waters.
- **Over all tiers the list is 5 points above a random order.** The second-stage order sorts the supported new waters to the top; it does not add many.
- **Strongest new candidates:** 1,099 tier A or B waters where another Complex I structure models a water (975 before); 559 of them also have a density peak (490). About 172 of the 1,099 are expected from random cavity points. 838 are in 6YJ4 and 7R44, and a site that two structures lack is listed in both.
- **Up to 40% of the flags are what random cavity points would score:** about 412 other-structure and 772 density flags of the 2,975 flagged new waters.

**By structure**, reference order → second-stage order:

| Structure | internal modelled waters recovered, % | recovered by the new list only | by the reference-order list only | placed with no modelled water within 1 Å | tier A: own model, % | tier A new waters: water in another structure, % |
|---|---|---|---|---|---|---|
| 8OM1 | 61.4 → 68.9 | 239 | 124 | 1,719 → 1,673 | 61 → 70 | 9 → 14 |
| 7O71 | 66.3 → 73.5 | 126 | 60 | 2,135 → 2,131 | 44 → 53 | 20 → 24 |
| 7R44 | 75.7 → 84.1 | 71 | 26 | 2,032 → 2,013 | 36 → 44 | 45 → 52 |
| 7ZMB | 58.0 → 66.3 | 136 | 63 | 2,053 → 2,001 | 35 → 42 | 22 → 24 |
| 6YJ4 | 55.7 → 63.8 | 31 | 17 | 2,665 → 2,690 | 9 → 10 | 45 → 52 |

- **A tier does not mean the same in every structure.** Tier A is 70% own model in 8OM1 and 10% in 6YJ4, which models few waters.
- **6YJ4 is the one structure whose false count rises** (2,665 → 2,690).

**Against the waters of all five structures** (`position.py fuller`) recovery goes from 55.4% to 61.8% at 133 → 130 false per 100 (single refits 60.3 to 61.2%). Of the 2,837 waters that a model lacks and another structure has, 43.9% → 48.3% are found (single refits 47.3 to 48.6%). That is +4.4 points, against +7.7 on the deposited waters.

**How far the list depends on the fit.** Share of the list's waters that another list places within 1 Å, %:

| Tier | waters | a single refit outside the average (range of 5) | average of five other refits | reference-order list | random order |
|---|---|---|---|---|---|
| A | 3,648 | 98.1–98.8 | 99.3 | 95.3 | 60.7–61.1 |
| B | 2,953 | 95.1–95.9 | 97.0 | 86.1 | 53.7–55.4 |
| C | 3,525 | 87.1–89.0 | 92.0 | 72.3 | 49.0–50.6 |
| D | 3,655 | 73.0–74.0 | 80.8 | 57.2 | 47.9–48.6 |
| All | 13,781 | 88.2–89.0 | 92.0 | 77.3 | 52.9–53.5 |

- **Tier A and B waters are placed again by another fit; a quarter of tier D is not.**
- **Tier D of the new list is barely closer to the reference-order list (57%) than a random placement is (48%).**
- On the same grid point: 60–62% for a single refit, 73% for the other average, 31% for the reference-order list, 12% for a random order.

**What a tier means where the reference is near complete.** X-ray folds f2–f4, % of placed waters within 1 Å of a crystal water, in rank bands of equal size:

| Tier | waters | reference order (probability band) | second-stage order (rank band of the same size) |
|---|---|---|---|
| A | 1,006 | 83.9 | 92.0 |
| B | 1,097 | 68.8 | 72.5 |
| C | 858 | 41.4 | 47.2 |
| D | 798 | 20.9 | 13.1 |
| All | 3,759 → 3,786 | 56.4 | 59.0 |

- A score value does not mean the same on the two sets: the tier A cut-off of the Complex I list takes in 43% of the placed waters on these X-ray proteins and 26% on Complex I.
- Complex I has more false waters at every score, so these are a reading of the bands, not the share to expect there.

Examples. The site next to Asp556 of chain G in 6YJ4 (no water in that model, one in 8OM1, 7O71 and 7R44, density peak 0.53) was rank 4 and is now rank 1 (q = 0.99). In 8OM1 the reference order placed two waters beside HOH653 of chain D, 1.54 Å (rank 366) and 1.18 Å (rank 1,951) from it; the second-stage order places one water 0.28 Å from it, at rank 335.

**Checked** (`waterlist2.py check`).
- With the order p the new code reproduces `results_waters/complex1_waters.csv` row for row (13,562 rows, 16 columns) and the matched chance levels of `results_map` exactly, so the evidence columns come from the reviewed code path.
- Every row of the new list carries the p, q and score of its own grid point, and the waters are those of a plain one-at-a-time placement on the stored scores. A copy of the list with scores and coordinates swapped between waters fails this check; it passed the first version of the check, which the review caught.
- The tally from the coordinates in the file equals the averaged order's numbers in `results_position/ensemble.json`. Refit 0 of the average is the single fit of the previous section.
- PDB files against the CSV, unused chain letters, 2.4 Å spacing, rank and tier; classes and nearest residues against the deposited models read by gemmi.
- An independent review recomputed the list, every table and the refits with its own code and found no wrong number and no leak. It asked for the random-order level, the refits outside the average, the equal-size comparisons, the weighted chance and the second average, which are now in and were rerun here.

**Limits.**
- The decision to average refits was taken after the single-fit results on the same structures were known. The number of refits and the plain mean were fixed before the averaged order was run, and nothing was chosen on its result.
- The score is not a probability and the tiers are rank bands. A calibrated probability for Complex I would need a complete reference.
- Tiers C and D give no more support to a new water than the first stage alone does. Use tiers A and B for new sites.
- Positions are points of the 0.5 Å search grid. "No support" is not "wrong" (previous list).
- The other-structure and density flags were not re-derived for this list; they come from the code reviewed for the previous list.
- X-ray folds f2–f4 were not an untouched test of the second stage (previous section).

### One table of water sites across the five structures

**`results_sites/complex1_sites.csv` groups the 13,781 placed waters of the second-stage list and the 7,334 deposited waters of the five structures into 11,134 sites.** The list of the previous section has one row per placed water and structure, so a place that two structures lack appears twice. Here each row says, per structure, whether the site is modelled, placed (rank, tier), has room but no water (and why), or cannot be compared.

How a site is made. Every water is carried into the other four structures with the local Cα fit of the cross-structure check. Two waters are linked when one, carried over, lies within 1 Å of the other (or a placed and a deposited water of one structure lie within 1 Å). Links are added shortest first, and a link that would put two placed waters, or two deposited waters, of one structure into one site is skipped. So a site holds at most one placed and one deposited water per structure. The rule was fixed from a pilot before any table was made: 19,949 links; joined without a rule, 83 groups (763 waters, 3.6%) would chain neighbouring sites; skipping 138 links splits them into 179 sites.

**A site is a group at the 1 Å scale, not a place.** Two waters 1–2.4 Å apart are usually two sites of one place. Every row therefore gives the distance to the nearest deposited water of any structure, and per structure the distance to its nearest placed and deposited water.

| Kind of site (column `class`) | Sites |
|---|---|
| modelled and placed in the same structure | 2,276 |
| modelled, placed only in structures that do not model it | 362 |
| modelled, not placed | 2,405 |
| ... of those, a placed water of the same structure 1–2.4 Å from the deposited water | 646 |
| beside a modelled water: no deposited water in the site, but a placed water within 2.4 Å of one in its structure | 1,445 |
| new: no deposited water in the site, every placed water more than 2.4 Å from the deposited waters of its structure | 4,646 |
| ... of those, no deposited water of any structure within 2.4 Å | 3,408 |
| all | 11,134 |

"New" is the list's definition (more than 2.4 Å from a deposited water). 6,091 sites have no deposited water in them; 1,445 of those sit beside one.

**New sites, each counted once, against random-order lists.** Random-order lists = every structure's list replaced by the first stage's p ≥ 0.5 points placed with the same 2.4 Å rule in a random order (3 draws); deposited waters unchanged. It is what the first stage gives before any ordering.

| Definition of a new site | Placed in | The lists | Random-order lists |
|---|---|---|---|
| no deposited water in the site | 1 or more structures | 6,091 | 7,207–7,229 |
| | 2 or more | 1,126 | 1,068–1,097 |
| | 3 or more | 224 | 188–207 |
| new (column `class`) | 1 or more | 4,646 | 5,005–5,018 |
| | 2 or more | 715 | 564–584 |
| | 3 or more | 120 | 70–88 |
| new, and no deposited water of any structure within 2.4 Å | 1 or more | 3,408 | 3,450–3,488 |
| | 2 or more | 556 | 424–430 |
| | 3 or more | 86 | 53–57 |
| modelled sites | placed in 2 or more | 1,763 | 1,309–1,353 |
| modelled sites | placed nowhere | 2,405 | 2,733–2,752 |

- **The order gives about a quarter more new sites that two or more structures place** (715 against 564–584; 556 against 424–430 by the strictest definition) and about half more in three or more (120 against 70–88).
- Under the loosest definition the difference nearly disappears (1,126 against about 1,090): random-order lists put more waters beside modelled ones, and those pair up across structures.
- **Candidates.** Of the 715 new sites placed in two or more structures, 386 have a tier A or B water, 282 a density peak in a structure that places them, and 183 both. By the strictest definition: 556, 314, 224 and 150.

**New sites placed in one structure (3,931).** What the other four structures have at the carried position:

| The other structure | Cells |
|---|---|
| cannot be compared (no fit) | 5,837 |
| no room (a protein atom within 2 Å) | 3,418 |
| room, no water of the site | 6,469 |
| ... a deposited water within 2.4 Å | 1,302 (20%) |
| ... a placed water within 2.4 Å | 2,191 (34%) |
| ... outside the structure's search grid | 2,105 (33%) |
| ... searched, every point within 1 Å scored below 0.5 | 828 (13%) |
| ... a point scored 0.5 or more within 1 Å, blocked by a water further away | 43 (1%) |

- **"Room without a water" is rarely a disagreement between lists.** In 54% of these cells the other structure has a water within 2.4 Å, and in 33% the place is outside its search grid. 13% are places it searched and scored below 0.5.
- 2,139 of the 3,931 sites have a water of another structure within 2.4 Å. 733 cannot be compared with any other structure.

**The earlier candidates, each site once.** The list flags 1,769 new waters as modelled in another structure, 1,099 of them in tiers A and B. They fall on 1,410 and 915 sites. Counted through the sites (which also join waters through a third structure) it is 2,161 waters on 1,574 sites, and 1,279 on 1,012 in tiers A and B.

**Do the lists agree more than chance.** A placed water is carried into the other structures; counted are waters that can be compared with at least one (the fit works, and there is room or a water at the place). Agreement is counted directly, not through the sites. Three chance levels, weighted to the structures the tested waters come from: the tested structure's points in a random order against the other lists as they are; all five lists in a random order; random cavity points away from the deposited waters.

| Waters | Tier | Comparable | Another structure places a water within 1 Å, % | Random order, this structure | Random order, all lists | Random cavity points |
|---|---|---|---|---|---|---|
| new | A | 1,489 | 71.2 | 42.8 | 40.2 | 15.6 |
| new | B | 1,454 | 59.4 | 42.7 | 40.1 | 15.5 |
| new | C | 1,981 | 51.6 | 42.6 | 39.9 | 15.4 |
| new | D | 2,477 | 34.4 | 42.1 | 39.5 | 14.8 |
| new | All | 7,401 | 51.3 | 42.5 | 39.9 | 15.3 |
| all placed | All | 12,733 | 58.6 | 47.9 | 45.4 | 14.2 |

The same for all placed waters at larger radii (the comparable waters are those of the 1 Å row):

| Another structure's placed water within | The lists, % | Random order, this structure | Random cavity points |
|---|---|---|---|
| 1.0 Å | 58.6 | 47.9 | 14.2 |
| 1.5 Å | 76.3 | 72.8 | 32.2 |
| 2.0 Å | 84.0 | 83.8 | 45.9 |
| 2.4 Å | 87.0 | 87.1 | 52.6 |

- **The lists agree on where water is; the order adds agreement on the exact position.** Within 1 Å it is 58.6% against 47.9%; within 2 Å, 84.0% against 83.8%.
- Tier D agrees less often than a random order (34.4% against 42.1% for new waters).
- Related structures agree most: 8OM1 and 7R44 (47–53%, random order 35–38%), 7O71 and 6YJ4 (48%, random order 35–36%); other pairs 30–39% (24–29%).

**What agreement adds inside a tier.** Tested where the answer is known: the structure's own deposited model (a water within 1 Å) and, for new waters, a peak in its own map.

| Tier | Other structures placing | Waters | Own model, % | New waters | Density peak, % |
|---|---|---|---|---|---|
| A | 0 | 728 | 27.6 | 429 | 25.4 |
| A | 1 | 1,195 | 45.6 | 537 | 42.3 |
| A | 2+ | 1,471 | 54.5 | 523 | 47.6 |
| B | 0 | 947 | 18.5 | 591 | 24.9 |
| B | 1 | 982 | 25.6 | 537 | 34.1 |
| B | 2+ | 781 | 42.8 | 326 | 37.4 |
| C | 0 | 1,459 | 12.3 | 958 | 19.0 |
| C | 1 | 1,166 | 17.9 | 723 | 23.7 |
| C | 2+ | 627 | 29.5 | 300 | 29.3 |
| D | 0 | 2,134 | 5.1 | 1,624 | 14.2 |
| D | 1 | 958 | 8.8 | 669 | 16.1 |
| D | 2+ | 285 | 13.7 | 184 | 19.6 |

Placed by one or more others minus placed by none, in points, compared inside one structure and one score band (95% interval from resampling sites, 2,000 draws). "And region" also holds the number of own deposited waters 2.4–8 Å away equal, because well-ordered regions have more modelled waters, more density peaks and more agreement at once.

| Tier | Own model, equal score | Equal score and region | Density peak of new waters, equal score | Equal score and region |
|---|---|---|---|---|
| A | +21.7 (+17.5, +25.7) | +17.6 (+13.7, +21.7) | +18.7 (+12.8, +24.6) | +18.8 (+12.9, +25.4) |
| B | +14.7 (+11.2, +18.0) | +13.8 (+9.9, +17.0) | +9.3 (+4.4, +14.3) | +9.0 (+3.3, +14.5) |
| C | +10.2 (+7.8, +12.8) | +7.5 (+4.5, +10.6) | +5.6 (+1.6, +9.5) | +4.2 (−0.4, +8.7) |
| D | +4.9 (+3.0, +6.8) | +4.6 (+2.6, +6.6) | +2.5 (−0.7, +5.5) | +2.4 (−0.7, +5.6) |
| All | +14.8 (+12.9, +16.7) | +12.9 (+10.9, +14.9) | +9.0 (+6.6, +11.2) | +8.4 (+6.0, +10.7) |

By structure, equal score and region:

| Structure | Own model, all tiers | Density peak of new waters, all tiers | Own model, tiers A and B | Density peak, tiers A and B |
|---|---|---|---|---|
| 8OM1 | +17.4 (+12.7, +22.1) | −0.7 (−8.1, +5.4) | +16.6 (+10.6, +23.5) | −3.4 (−17.1, +9.7) |
| 7O71 | +17.0 (+12.4, +21.1) | +7.8 (+2.6, +13.2) | +23.9 (+16.9, +30.1) | +10.1 (−0.5, +19.0) |
| 7R44 | +15.8 (+10.8, +20.5) | +6.3 (+1.3, +11.4) | +18.8 (+10.8, +26.7) | +16.6 (+8.3, +24.6) |
| 7ZMB | +12.7 (+8.0, +17.2) | +4.5 (−0.8, +9.7) | +15.7 (+7.9, +22.9) | +3.7 (−5.8, +12.4) |
| 6YJ4 | +1.6 (−0.5, +3.7) | +13.3 (+9.2, +17.3) | +2.7 (−0.8, +6.0) | +19.2 (+12.0, +26.2) |

| Variant (all tiers, equal score and region) | Own model | Density peak of new waters |
|---|---|---|
| also equal number of structures the water can be compared with | +12.6 (+9.3, +14.2) | +7.4 (+4.6, +10.3) |
| two or more others against exactly one | +7.2 (+4.8, +9.8) | +6.0 (+2.3, +9.3) |
| without 6YJ4 | +16.0 (+13.4, +18.5) | +5.6 (+2.7, +8.4) |
| without 8OM1 | +11.8 (+9.5, +13.8) | +9.2 (+6.7, +11.8) |
| agreement with the random-order lists of the other structures (3 draws) | +6.4 to +7.2 | +3.3 to +4.7 |

- **A placed water that another structure's list also places is more often real at equal score: +12.9 points on the own model and +8.4 on a density peak.** It is correlated evidence, weaker than a deposited water: the same network reads similar surroundings in related structures.
- **About half of it is there without the order.** A water that agrees with the random-order list of another structure is already +6.4 to +7.2 and +3.3 to +4.7 points more often real. That half says the first stage finds water at this place in a related structure too.
- **Each test is blind in one structure.** Own model: +12.7 to +17.4 in four structures, +1.6 in 6YJ4, which models 275 waters. Density peak: +4.5 to +13.3 in four, −0.7 in 8OM1. In tiers A and B the density result is clear in 7R44 and 6YJ4 only.
- Waters placed by another structure can be compared with all four structures in 50% of cases, the others in 21%. Holding that equal leaves +12.6 and +7.4.
- For a density peak the effect is not separable from zero in tiers C and D.

**Deposited waters: the nearest placed water of the same structure.**

| Deposited waters | All | Within 1 Å (recovered) | 1–2.4 Å | None within 2.4 Å |
|---|---|---|---|---|
| inside a cavity (the waters the model is scored on) | 4,050 | 2,882 (71.2%) | 1,087 (26.8%) | 81 (2.0%) |
| outside the cavities | 3,284 | 391 (11.9%) | 393 (12.0%) | 2,500 (76.1%) |

- **Misses are positional, not absences.** 98% of the internal deposited waters have a placed water of their structure within 2.4 Å; 81 have none.
- Read by site, the 4,050 split into 2,868 with a placed water of their structure in the site within 1 Å, 375 with one in the site further away, 290 in a site placed only in another structure and 517 in a site placed nowhere. The last two are statements about the 1 Å group: 717 of those 807 waters have a placed water of their structure 1–2.4 Å away.
- The 375 are not evidence of a near match. Of the 1,087 waters missed by 1–2.4 Å, 34.0% share a site with a placed water of their structure; with random-order lists it is 28–29%.
- On the list side: 3,273 placed waters are "own model" (within 1 Å). 469 more share a site with a deposited water of their structure 1.0–2.9 Å away (median 1.23 Å), joined through another structure; 467 of them are among the list's 2,371 "beside a modelled water". 10 own-model waters are in a neighbouring site, and 8 share their site with a different deposited water of their structure.

**Per structure.** Sites that another structure models, where this structure has room and no water of the site:

| Structure | Deposited | Placed | Placed at a site modelled in another structure | Room, modelled in another structure | ... a water within 2.4 Å | ... outside the search grid | ... searched, not placed | Placed at a new site, also placed in another | Placed at a new site, alone |
|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 2,945 | 2,888 | 122 | 637 | 345 | 249 | 43 | 232 | 538 |
| 7O71 | 1,616 | 2,873 | 380 | 1,262 | 566 | 613 | 83 | 475 | 773 |
| 7R44 | 905 | 2,546 | 698 | 1,952 | 602 | 1,232 | 118 | 257 | 729 |
| 7ZMB | 1,593 | 2,651 | 345 | 1,170 | 554 | 537 | 79 | 187 | 919 |
| 6YJ4 | 275 | 2,823 | 962 | 1,841 | 662 | 1,064 | 115 | 448 | 972 |

- **Most waters a structure could take over from another model are out of the pipeline's reach.** Of 6,862 such cells, 3,695 (54%) are outside the structure's search grid, 2,729 (40%) have a water within 2.4 Å, and 438 (6%) were searched and not placed.

**How firm the grouping is.**
- Sites are chains of 1 Å links. Of 4,016 sites with two or more waters, the two furthest waters (carried into one structure, largest over the five) are more than 1.5 Å apart in 561 sites (3,309 waters), more than 2 Å in 144 (939) and more than 2.4 Å in 39 (273); the largest is 3.28 Å. The largest site has 10 waters. Column `spread`.
- Sites by link radius: 13,126 at 0.75 Å, 11,134 at 1 Å, 9,868 at 1.25 Å, 9,110 at 1.5 Å.
- With 0.05 Å of noise on the link lengths, 104–156 of the 21,115 waters get other site-mates (3 draws). The split inside the 83 chained groups is arbitrary at that level.

Examples. Site S00164 is the water next to Asp556 of chain G in 6YJ4 (rank 1 there): modelled and placed in 8OM1, 7O71 and 7R44 (ranks 3, 7, 13; placed 0.54–0.57 Å from the deposited water), placed but not modelled in 7ZMB (rank 578) and 6YJ4. Site S00341 is new by every definition (14.5 Å from the nearest deposited water of any structure): all five lists place it in tier A (ranks 25, 56, 96, 75, 15) at the backbone of chain L residues 462–482 (chain 5 in 7O71 and 7ZMB), and one of the five maps has a peak there.

Files: `complex1_sites.csv` (one row per site: class, counts, best tier and score, nearest deposited water, spread; per structure its state, why a room cell has no water, rank, tier, score, deposited water, cavity flag, distances, coordinates, nearest protein atom; sorted by the number of structures that place the site, then model it, then the best score), `complex1_waters_sites.csv` (the list with the site and class of every water and the counts of other structures that place it, model it and can be compared), `sites.json`, `sites.md`.

**Checked** (`sites.py check --tamper`, 16 lines).
- Sites: every water is in exactly one site; the waters of a site are joined by links of 1 Å or less; every link between two sites is one the rule has to skip and was blocked at its turn in the shortest-first order; the sites equal a rebuild.
- Cells: every cell of both files is rebuilt from the site's waters and the carried positions, including the cells that have to be empty; the per-water counts are recomputed by a second route.
- Numbers that do not come from the two files (links, chance levels, random-order site tables, radius and noise runs) are run again and compared; the carried positions are compared with a fresh carry; `sites.md` with a fresh rendering.
- The list's "own model" column against the sites: 10 in the list only, 469 by site only, 8 with another deposited water in the site, none unexplained. The recovered count from the coordinates in the site table is 2,882, the list's own tally.
- 30 broken copies all fail the check, and each of the 16 lines is set off by at least one of them: a water moved to another site, a water dropped, a site split, two sites merged, the sites rebuilt longest link first with both files and all tables consistent, edited counts, scores, states, room reasons, positions, distances and classes, edited table numbers, chance levels, random-order counts, totals and radius runs, an edited `sites.md`, shifted stored positions, a changed row of the list and a changed tally of the list.
- An independent review rebuilt every table of the first version with its own code. It found one wrong number (the site count at 0.75 Å: the pilot ignored the radius for links inside a structure) and three readings that did not hold as worded: "new site" mixed two definitions (6,091 against 4,646), "placed nowhere" and "near miss" described the 1 Å group and not the place, and "not independent evidence" was too strong. It also found that the control numbers were outside the self-check. All of this is corrected above, and the review's own counts (4,646; 715; 556; 3,408; 1,087; 81; the per-structure differences; 13,126) are reproduced by the script.
- The first run of the wider check failed on the real files: a distance of 2.4003 Å was written as 2.400, which moved one site across the 2.4 Å line (3,407 against 3,408). Distances are now written so that the file gives the same answer as the coordinates.

**Limits.**
- A site is a group at the 1 Å scale (above). Use `nearest_deposited` and the per-structure distances before calling a site new or a water absent.
- Agreement between lists is correlated evidence. The +12.9 and +8.4 points hold at equal score and equal local water density; local resolution is not controlled, and each test is blind in one structure.
- The three definitions of "new", the radius table, the per-structure split and the variants were added after the review, with the first tables already seen. The linking rule itself was fixed from the pilot before any table.
- Random-order levels are from 3 draws.
- The site table is built from one list (the mean of five refits). Another five refits place 73% of the same grid points (previous section), so single-structure tier C and D sites would change; this was not re-run here.
- Positions are grid points for placed waters and deposited coordinates where a structure models the site.

### Candidate new water sites as files for a molecular viewer

**`results_candidates/` holds the 715 sites that two or more structures place and where no structure has a deposited water in the site, as one PDB file per structure (1,599 waters over the five files), two tables and a PyMOL script per structure.** Run `pymol 7O71_candidates.pml` in that folder: it fetches the entry and shows the candidates as coloured spheres. These are candidates to look at next to a map, not confirmed waters.

| | seen | same grouping with random-order lists |
|---|---|---|
| sites placed in 2 or more structures | 715 | 564–584 |
| ... in 3 or more | 120 | 70–88 |
| no deposited water of any structure within 2.4 Å, placed in 2 or more | 556 | 424–430 |
| ... in 3 or more | 86 | 53–57 |

Most of the agreement between structures comes from cavities having the same shape (previous section), so the files order the sites by the other evidence. Density: 342 of the 1,599 waters (21.4%) sit on a peak of their own map, against about 151 (9.4%) for random cavity points at the same distance from the protein.

| Chain in the PDB file | sites | waters | meaning |
|---|---|---|---|
| t | 150 | 355 | no deposited water of any structure within 2.4 Å; the site has a tier A or B water and a density peak |
| u | 164 | 376 | ... a tier A or B water, no density peak |
| v | 242 | 505 | ... tiers C and D only |
| 0 | 159 | 363 | a deposited water of another structure lies within 2.4 Å: not in the site (1 Å), but modelled close by |

Residue number = site number, occupancy = the water's own score, B-factor = number of structures that place the site. **The chain describes the site, not the water**: of the 355 chain t waters, 160 are themselves tier A or B on a peak of their own map, and in 23 of the 183 sites with a tier A or B water and a peak the two are in different structures. The water's own tier and density flag are in `candidate_waters.csv`.

**Which structures agree.** The five models are three lineages: mammal (8OM1 mouse, 7R44 bovine), *Y. lipolytica* (7O71, 6YJ4) and *C. thermophilum* (7ZMB). Two models of one lineage have nearly the same cavities, so their agreement says the least.

| Placed in | sites |
|---|---|
| one lineage only (7O71 + 6YJ4: 301; 8OM1 + 7R44: 159) | 460 |
| two lineages | 211 |
| all three lineages | 44 |

**How the candidates compare with deposited waters.**

| | waters | carbon within 3 Å | no protein N or O within 3.5 Å |
|---|---|---|---|
| deposited waters inside a cavity | 4,050 | 1.8% | 5.3% |
| candidates in the PDB files | 1,599 | 11.6% | 9.7% |
| positions carried into a structure that has room but no water there (table only) | 774 | 55.4% | 18.2% |

A candidate is more often next to a carbon and more often without a polar partner than a deposited water. Every candidate keeps the list's rules: 2.4 Å from every atom of the model and from every other water of its structure.

**Two things the first version did and this one does not** (an independent review found both):
- *Positions carried over from other structures.* The first version also wrote, for a structure that does not place a site, the position transferred from the structures that do. Of the 774 such cells with room, 229 have a carbon within 2.6 Å and 429 within 3 Å; 268 are outside the structure's search grid (it has no cavity point there). They stay in the table as places to compare and are not in the PDB files.
- *Averaged positions.* Averaging a site's waters over structures moves the median distance to the deposited water from 0.61 to 0.54 Å on the 3,117 modelled waters where it can be tested (62% closer). But where the mean comes closer than 2.4 Å to the protein it is no better (0.66 against 0.69 Å, 172 waters), it would break the list's 2.4 Å rule for 110 of 1,594 candidate waters, and on the candidates' own maps the map value is higher at the mean for 52.6% (50.2–55.1) against 61.4% on the test waters. The files keep the list's grid points, the same atoms as in `results_waters_stage2/<ID>_waters.pdb`.

**The same place twice.** 58 pairs of candidate sites (105 sites) lie within 2.4 Å of each other in some structure's frame and are probably one place seen as two sites; column `near_candidate` names the other site.

![Site S00341 in 7O71](results_candidates/example_S00341_7O71.png)

*Site S00341 in 7O71 (large sphere): tier A, on a peak of the 7O71 map, placed in all five structures, 14.5 Å from the nearest deposited water of any structure. Smaller spheres are other candidates in chain colours (t magenta, u orange, v yellow, 0 cyan); dashes are N and O atoms within 3.5 Å.*

**Checked** (`candidates.py check --tamper`, 10 lines).
- The sites and their counts against the site table; every row of both tables against the list and the site table; every placed candidate against the atom of that rank in the list's own PDB file.
- Distances and contacts recomputed with a second PDB reader; the PDB files read with two more readers and with PyMOL through the delivered scripts, next to the deposited model; chain letters against the deposited models and the list's files.
- Chance levels, the deposited-water reference, the position test (fresh carry) and the map comparison (maps read again) are run again and compared; `candidates.md` with a fresh rendering.
- 22 broken copies all fail, and each of the 10 lines is set off by at least one. One copy was not caught at first (a pair of nearby sites marked on one side only), and the line was tightened.
- The load test in PyMOL caught a real defect: the delivered script named an object `model`, a reserved word, and stopped at the first selection.
- The public mmCIF entries have the same atoms and frame as the local files (checked once by hand; the check itself does not use the network).
- The independent review recomputed every cell and number of the first version with its own code and found no disagreement in the files. Its own counts for the points above (460, 301, 159, 44; 23; 61.4% and 52.6%; 20 sites with a spread above 1.5 Å; 814 waters with a score below 0.5) are reproduced by the script. The rewritten script was not reviewed again.

**Limits.**
- No chance level exists for the chains t, u, v (random-order lists have no tiers) or by lineage.
- The contact comparison uses grid points for candidates and refined coordinates for deposited waters; part of the difference is the 0.5 Å grid.
- The map level at carried positions (that of random points) is the review's measurement and is not repeated by the script.
- Only PyMOL was tested as a viewer. Residue numbers are site numbers here and ranks in the list's files, so `resi 341` is a different water in each.
- All limits of the site table apply (previous section).

### Water wires: which candidate waters would link the hydrogen-bond network

**173 of the 1,599 candidate waters (10.8%) would link two or more parts of their structure's hydrogen-bond network that the deposited model leaves apart; 46 of 536 (8.6%) in the membrane-arm core. Random cavity points with the same surroundings do so just as often (11.1%), so this is a list of what each candidate would connect if it is a water. It is not evidence that the waters are there.** Files: `results_wires/` (`wires.md` has every table).

How it is measured. The network of a structure is its titratable side chains (Asp, Glu, His, Lys, Arg, Tyr) and its deposited waters; two are linked when their N or O atoms lie within 3.5 Å (the models have no hydrogens, so a link is a distance). A group is a connected part. Each candidate water is tested alone: it *joins* when it has links to two or more groups. Membrane-arm core = nearest protein atom in ND1–ND6 or ND4L.

| | n | joins 2+ groups | joins titratable residues | membrane-arm core: n | joins 2+ groups |
|---|---|---|---|---|---|
| **candidate waters** | 1,599 | **10.8%** | 8.0% | 536 | **8.6%** |
| random cavity points, same surroundings | 1,599 | 11.1% (10.0–12.2) | 8.1% (7.2–9.2) | 536 | 8.0% (6.2–10.3) |
| random cavity points, same number of polar atoms | 1,599 | 7.1% (5.8–8.3) | 5.0% | 536 | 4.7% (2.9–6.5) |
| random cavity points | 1,599 | 5.4% (4.6–6.4) | 3.4% | 536 | 3.3% (2.1–4.7) |
| new placed waters outside the candidate sites | 4,769 | 12.5% | 9.0% | 1,778 | 9.7% |
| real waters at the list's grid points | 3,273 | 25.8% | 14.5% | 875 | 21.4% |
| ... at the candidates' number of nearby waters | | 13.4% | 10.8% | | 10.4% |
| deposited waters, each left out | 7,334 | 28.6% | 14.4% | 1,822 | 25.9% |

Random rows: one point per candidate in the same structure and region, under the list's rules (2.4 Å from every atom, water and other point), 100 draws; brackets are the middle 95% of the draws. "Same surroundings" also matches carbon contact, the number of polar atoms, a polar atom within 3.0 Å and the number of deposited waters within 3.5 Å.

**Why the plain random points are the wrong comparison.** 74.9% of them have a carbon within 3 Å, against 11.6% of the candidates: most are places no water would sit. Matching the carbon contact alone lifts their rate from 5.4% to 9.2%; with the number of polar atoms as well it is 12.5%. The first version of this analysis compared with the plain points and reported "twice chance"; that reading is withdrawn.

**Why real waters join more often.** 58.9% of the real waters have another deposited water within 3.5 Å, against 16.8% of the candidates (the candidate sites are by definition places where no structure has a water). With the same number of waters nearby the rates are close: none 6.5% against 9.6%, one 27.5% against 26.0%, two or more 48.4% against 53.4%.

**Firm joins.** A join is called firm when it holds under four tests: links at 3.2 Å, links at 3.8 Å, the groups of the network linked at 4.0 Å, and other polar atoms (backbone, other side chains, ligands) counted as connectors between groups.

| | joins | firm | joins titratable residues | firm | membrane-arm core: joins | firm | joins titratable residues | firm |
|---|---|---|---|---|---|---|---|---|
| candidate waters | 173 | 51 (29.5%) | 128 | 38 | 46 | 12 | 33 | 8 |
| same-surroundings points | 177.4 | 57.9 (46–68) | 130.1 | 38.9 (28–48) | 43.1 | 14.8 (10–21) | 29.7 | 9.1 (4–15) |
| real waters at the list's grid points | 845 | 225 (26.6%) | 475 | 107 | 187 | 55 | 84 | 22 |

About half of the joins are lost at 3.2 Å (89 of 173 remain), and in 114 of the 173 the second joined group is a single residue or water. Of the 280 linked residues 71 are Arg and 39 Tyr; without those two, 53 of the 128 joins of titratable residues remain (11 of 33 in the core).

The eight firm joins of titratable residues in the membrane-arm core (`wires.md` lists all 33):

| Site | Structure | Subunit | Links (Å) | Tier | Density peak | Also without Arg and Tyr |
|---|---|---|---|---|---|---|
| S01993 | 7O71 | ND2 | Arg26 2.72, Asp61 (chain X) 3.06 | A | yes | no |
| S02223 | 6YJ4 | ND4 | Arg162 2.65, water 2.66, Lys581 (ND5) 2.90 | B | no | yes |
| S02352 | 6YJ4 | ND4L | Tyr78 3.05, Glu367 (chain P) 3.12, His372 (chain P) 3.41 | C | no | yes |
| S01038 | 7ZMB | ND5 | Glu397 2.91, Tyr411 3.10 | B | no | no |
| S00656 | 7ZMB | ND1 | water 2.52, Glu211 2.90 | D | no | yes |
| S02171 | 6YJ4 | ND4 | Asp82 2.87, Tyr482 3.06, water 3.50 | A | no | no |
| S02343 | 7ZMB | ND4 | Tyr467 2.44, Arg471 2.93 | B | no | no |
| S02619 | 7R44 | ND4 | Glu378 2.85, His293 2.89 | C | no | yes |

**By site.** A water joins groups in two or more structures for 38 of the 715 sites (16 in two or more lineages). Same-surroundings points give 15.5 (10–23); dealing the joins out among candidates with the same number of links gives 30.0 (24–36). In at least one structure: 131 sites, against 161.0 (145–178). The same site has the same residues around it in related structures, so this shows that the calls repeat, not that the water is there.

**Other checks on the result.**
- Grid position: a real water tested at the list's grid point keeps its class in 86.3% of cases; 83.7% of true joins are kept and 4.1% of non-joins become joins. If candidates err the same way, about 65% of their joins would be joins at the true position (55% in the core).
- Other settings (candidates against same-surroundings points): 3.2 Å 8.0% / 8.7%; 3.8 Å 11.9% / 12.5%; with Ser and Thr 16.4% / 14.9%; Asp, Glu, His, Lys only 8.0% / 7.5%; with the 1,769 placed waters that another structure models added to the network 14.1% / 15.1%.
- All candidates of a structure added together merge 214 groups; same-surroundings points 215.8 (195–237).
- Density: 23.1% of the joining candidates sit on a peak of their own map, 21.2% of the others.

![Site S01993 in 7O71](results_wires/example_S01993_7O71.png)

*Site S01993 in 7O71 (magenta): 2.7 Å from Arg26 of ND2 and 3.1 Å from Asp61 of chain X, which the deposited model leaves in separate groups. Blue spheres are deposited waters.*

**Checked** (`wires.py check --tamper`, 10 lines).
- Every row of both tables recomputed by a second route (another PDB reader, brute-force distances, a walk over an adjacency list): links, groups, classes, the four tests, the call without Arg and Tyr, surroundings, subunit and region; the ND chain letters against the sequence match between structures.
- `wires.json`: the run repeated; the candidates' numbers recounted from the table; the reference rows, tests, surroundings, position table and networks by the second route. `wires.md` against a fresh rendering.
- Random rows: the candidates and the first draw of each of the five random rows obey their rules (on the grid, 2.4 Å from atoms, waters and each other, the candidates' numbers per region, the surroundings they are matched on), and their classes are recomputed by the second route.
- Each PyMOL script is run by PyMOL as delivered; its selections and drawn links equal the table.
- 60 broken copies all fail (58 of the files, 2 of the second route itself), and each of the 10 lines is set off by at least one.
- Two defects of the first version were found by the independent review, not by the self-check. (1) The chance level was the plain random points, which gave a headline of "2.0 times chance"; it is withdrawn (above). (2) The PyMOL scripts stopped with an error at a comment line that contained semicolons; the self-check had run the scripts without their comment lines. It now runs the file as delivered, and a copy with the old comment line fails.
- The new PyMOL line gave one false alarm: PyMOL prints the title records of 7ZMB, and one holds the word "UNKNOWN". Lines that are title records of the structure file are now skipped.
- The independent review recomputed every number of the first version with its own code (0 of 1,599 rows differ). Its own numbers for the fairer comparison are reproduced here: same surroundings 10.95% (here 11.1%), real waters at the candidates' mix 13.4%, other new waters 12.5%, sites 159 and 16.1 (here 161.0 and 15.5), shuffle within the same number of links 29.9 (here 30.0). Its tests of firmness differ slightly and give nine firm joins in the core, the eight above and one more (S02420 in 7O71). The rewritten script and this text were not reviewed again.

**Limits.**
- Links are distances between heavy atoms at grid positions: no hydrogens, no angles, no energies.
- The same-surroundings points share four properties with the candidates and were not scored by the network. The comparison says that these four properties are enough to give the candidates' rate, not that nothing else matters.
- Only titratable side chains and waters are nodes; backbone and other polar side chains enter only in the fourth test.
- The membrane-arm core is the seven ND subunits by nearest protein atom, not a depth in the membrane; it includes their loops outside the membrane.
- 7ZMB has 51 titratable residues without side-chain atoms in the model (6YJ4 9, 7R44 2, 8OM1 1); they are not part of the network.
- The site table's sequence match leaves ND5 without a partner chain between the mammalian and the fungal structures (also ND4 and ND6 for some pairs), which limits agreement across lineages there.
- All limits of the candidate files apply (previous section).

### Earlier Complex I comparisons, tallied against the waters of all five structures

**Tallied against the waters of all five structures instead of each structure's own, 101 of the 105 earlier Complex I comparisons read as a gain or a loss keep that reading and 0 turn into the opposite (152 of 161 read the same, counting those unclear under both). One earlier conclusion changes for another reason: with the tied scores of the energy baseline ordered, Model B trained on X-ray proteins only is −1.8 points against Dowser's energy alone on Complex I at the same false count (0 of 5 structures with a gain); it was published as level (+0.0). The reference pipeline's false count falls by 13% (10,604 → 9,189), not by half. About 39% of its isolated false waters behave like real waters by a like-for-like yardstick on 7R44 and 6YJ4 (range 33–46%), against 35% (30–42%) with the earlier yardstick on the same structures; the two ranges overlap.** Files: `results_rescore/` (`rescore.md` has every table).

How it is measured. Every earlier pipeline is placed again from its stored scores and has to give its published numbers again (107 of 107 do). It is then tallied against three water sets: the structure's own deposited waters, those plus the related structure's waters, and those plus the waters of all four other structures (carried over where this structure has no water within 2.4 Å). Gain = recovery minus the baseline's recovery at the same number of false waters, in points of the set's internal waters. Reference pipeline = Model B with near-miss and hard negatives, waters 2.4 Å apart. A difference is called a gain or a loss when the pooled difference is at least 1 point, at least four of the five structures move that way and, where single-seed models or refits exist, at least four of the five move that way and the pooled difference is larger than twice their standard deviation (n − 1); otherwise it is called unclear.

| Comparison (same-false gain, points) | held out: deposited | all five | structures with a gain (all five) | reading (all five) | leave-one-out: deposited | all five | structures with a gain (all five) | reading (all five) |
|---|---|---|---|---|---|---|---|---|
| *against the published pipeline or its counterpart* | | | | | | | | |
| physics inputs (B against A), 4-2 | +13.4 | **+11.8** | 5 of 5 | gain | +16.3 | **+15.6** | 5 of 5 | gain |
| physics inputs (B against A), 64-32-2 | +13.2 | **+11.6** | 5 of 5 | gain | +14.0 | **+13.2** | 5 of 5 | gain |
| 30 nearest atoms against 10 (B, 4-2) | −5.9 | **−5.2** | 0 of 5 | loss | −2.6 | **−2.4** | 1 of 5 | loss |
| waters 2.4 Å apart instead of 2.8 | +6.4 | **+5.2** | 5 of 5 | gain | +4.3 | **+3.8** | 5 of 5 | gain |
| hard negatives | −1.7 | **−1.3** | 1 of 5 | unclear | +0.1 | **−0.4** | 1 of 5 | unclear |
| near-miss negatives | +4.6 | **+4.2** | 5 of 5 | gain | −0.5 | **−0.5** | 2 of 5 | unclear |
| near-miss + hard negatives, 2.4 Å (the reference pipeline) | +6.7 | **+5.9** | 5 of 5 | gain | +4.4 | **+2.9** | 5 of 5 | gain |
| *against the reference pipeline* | | | | | | | | |
| Model C (neighbouring waters), two-pass | −1.3 | **−1.1** | 2 of 5 | unclear | −0.4 | **−0.0** | 2 of 5 | unclear |
| Model C, crystal waters as context (oracle) | +7.4 | **+5.1** | 5 of 5 | gain | +8.0 | **+5.1** | 5 of 5 | gain |
| swap step | −0.6 | **−0.6** | 0 of 5 | unclear | +0.2 | **+0.1** | 2 of 5 | unclear |
| mined negatives (placed blockers) | −2.3 | **−1.4** | 1 of 5 | unclear | −8.9 | **−8.0** | 0 of 5 | loss |
| second stage, one fit | +6.4 | **+5.5** | 5 of 5 | gain | +4.9 | **+4.2** | 5 of 5 | gain |
| second stage, mean of five fits | +8.0 | **+6.9** | 5 of 5 | gain | +5.5 | **+5.1** | 5 of 5 | gain |
| second stage, shuffled labels (control) | −5.0 | **−4.7** | 0 of 5 | loss | −5.8 | **−4.9** | 0 of 5 | loss |
| *against Dowser's energy alone, ties ordered by the energy* | | | | | | | | |
| Model B, original training set, 2.8 Å (the published pipeline) | −1.8 | **−1.8** | 0 of 5 | loss | +3.4 | **+3.3** | 5 of 5 | gain |
| the reference pipeline, 2.4 Å | +2.4 | **+2.3** | 4 of 5 | gain | +5.6 | **+5.1** | 5 of 5 | gain |
| second stage, mean of five fits | +10.3 | **+9.0** | 5 of 5 | gain | +11.3 | **+10.3** | 5 of 5 | gain |

Spread over the five seeds or refits (held out, all five; mean ± sd (n − 1) of the single-seed gains): physics inputs (B against A), 4-2 +12.8 ± 0.9; physics inputs (B against A), 64-32-2 +10.9 ± 0.9; 30 nearest atoms against 10 (B, 4-2) −4.4 ± 0.4; waters 2.4 Å apart instead of 2.8 +5.4 ± 0.2; hard negatives −0.8 ± 1.7; near-miss negatives +4.5 ± 0.5; near-miss + hard negatives, 2.4 Å (the reference pipeline) +6.3 ± 0.8; Model C (neighbouring waters), two-pass −0.4 ± 1.0; Model C, crystal waters as context (oracle) +4.3 ± 1.7; mined negatives (placed blockers) −3.5 ± 1.3; second stage, one fit +5.8 ± 0.4.

Gains that are called a gain or a loss under both sets keep a median 88% of their size in points (the set they are a percentage of is larger). The pooled gain changes sign in 4 of 161 comparisons, none of them above 0.4 points on either side.

![Same-false gain of the earlier comparisons under both water sets](results_rescore/rescore_gains.png)

**What the fuller set explains** (Complex I held out). Counts, because the sets differ in size: the reference pipeline's false rate per 100 waters drops from 262 to 133, mostly because the water set grows from 4,050 to 6,887.

| | placed | false, deposited | false, all five | explained by all five | missing waters found within 1 Å |
|---|---|---|---|---|---|
| published pipeline (Model B, 2.8 Å apart) | 14,419 | 11,774 | 10,450 | 1,324 (11.2%) | 1,167 of 2,837 (41.1%) |
| reference pipeline | 13,562 | 10,604 | 9,189 | 1,415 (13.3%) | 1,245 of 2,837 (43.9%) |
| second stage, mean of five fits | 13,781 | 10,508 | 8,964 | 1,544 (14.7%) | 1,371 of 2,837 (48.3%) |
| random candidate points, the reference pipeline's count per structure | 13,562 | 12,975 | 12,623 | 352 (2.7%) | 324 of 2,837 (11.4%) |
| random points with the reference pipeline's surroundings | 13,562 | 10,604 | 10,293 | 311 (2.9%) | 288 of 2,837 (10.2%) |

Random rows: mean of 10 draws. "Same surroundings" = as many points on a deposited water (2,958), beside one (2,646) and isolated (7,958) as the reference pipeline places. The reference pipeline finds 4.3 times as many missing waters as those points. The explained share of the reference pipeline's false waters differs by structure: 8OM1 39 of 1,719 (2.3%); 7O71 161 of 2,135 (7.5%); 7R44 446 of 2,032 (21.9%); 7ZMB 155 of 2,053 (7.5%); 6YJ4 614 of 2,665 (23.0%).

**The published Dowser-energy baseline was 1.8 points too low.** The energy baseline's scores were stored in single precision, where every point with an energy below about −17 has p = 1 exactly, and tied points were placed in the order of the grid. Ordered by the energy, energy alone recovers 60.2% instead of 58.4% at 2.8 Å (15,330 against 15,413 false); with the ties in random order, 58.6–59.6% (10 draws). Network ensembles tie as well, because the mean of five single-precision probabilities takes few distinct values near 1. Model B, original training set, 2.8 Å apart (the published pipeline): 205,760 of 702,338 points with p ≥ 0.5 share their score with another point (0 in double precision); with the ensemble in double precision, recovered 2,322 → 2,313 and false 11,774 → 11,792 (−0.22 points at the same false count); reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart): 10,636 of 382,346 points with p ≥ 0.5 share their score with another point (0 in double precision); with the ensemble in double precision, recovered 2,569 → 2,569 and false 10,604 → 10,605 (+0.00 points at the same false count). Differences below 1 point are not read as gains or losses.

Against energy alone with its ties ordered, at the same false count: Model B (4-2) trained on X-ray proteins only is −1.8 points (0 of 5 structures with a gain; −1.8 against all five) and the 64-32-2 network −2.6; leave-one-out Model B is +3.4 (4 of 5). The reference pipeline is +2.4 (4 of 5; +2.3 against all five) and the second stage, mean of five fits, +10.3 (5 of 5; +9.0 against all five); leave-one-out +5.6 and +11.3. The X-ray energy row was not re-run here.

**How many isolated false waters are real.** The earlier estimate placed their rate of being found in another structure between random points and the structure's own waters, on five structures. Three yardsticks are added. *Known-missing waters*: the related structure's waters at sites where this structure has none, searched for in the remaining three structures. *Known-missing waters the pipeline recovers* (like for like): the pipeline places waters at well-conserved sites, and the known-missing waters it recovers are found in the other structures more often than the ones it misses (7R44: 74 of 220 against 33 of 173; 6YJ4: 214 of 340 against 120 of 251), so a false water it placed is compared with real waters it places. *Own waters, same targets*: the earlier yardstick with the same three target structures, because shares with different targets cannot be compared. Only 7R44 and 6YJ4 have enough known-missing waters (at least 100) to carry a share.

| Reference pipeline, held out | five structures: own waters, four targets (as published) | 7R44 and 6YJ4, three targets: own waters | known-missing waters | known-missing waters the pipeline recovers (like for like) |
|---|---|---|---|---|
| within 1.0 Å | 28% (26–30%) | 35% (30–42%) | 47% (40–55%) | **39% (33–46%)** |
| within 1.5 Å | 33% (30–35%) | 40% (35–46%) | 53% (47–61%) | **46% (41–53%)** |

Brackets: middle 95% when every rate is drawn again from its own counts (20,000 draws; waters treated as independent, so too narrow where neighbouring waters are found together). Leave-one-out, the last three columns at 1.0 Å: 35% (30–42%), 48% (41–56%), 41% (35–49%). With all four structures that have a related one the known-missing share is 48% (40–65%), but 8OM1 (2 of 14 found) and 7O71 (10 of 39 found) carry too few known-missing waters. The shares describe the isolated false waters that can be compared in at least one target structure (2,720 of 4,221 in 7R44 and 6YJ4). Direct count: 436 of 1,763 isolated false waters of 7R44 (25%) have a water of the related structure within 1 Å (random isolated points: 5%); 477 of 2,458 isolated false waters of 6YJ4 (19%) have a water of the related structure within 1 Å (random isolated points: 4%).

Every column is an estimate, not a bound: yardstick waters are modelled in one other structure, so better ordered than a typical unmodelled water (share too low); some are missing here because the site differs (share too high); random points are less water-like than wrong placements (share too high); the like-for-like column removes only the selection that can be measured.

**Limits.**
- All five is still incomplete (false count too high), and carried waters come from other species and need not exist here (false count too low): the false count under all five is an estimate.
- Seeds measure the spread of training, not of the five structures; the count of structures that agree is the more cautious guide.
- The share of isolated false waters that are real rests on two structures (7R44 and 6YJ4); 7ZMB has no related structure.
- Scores stored in single precision tie, and the order in which tied points are placed changes the result (paragraph on the energy baseline above); the published numbers keep the published order.

**Checked** (`rescore.py check --tamper`, 11 lines): every placement, tally, gain, reading, random control, tie order and calibration number by a second route (cell lookup instead of a tree, plain-distance placement, other draws for the ranges); every pipeline against its earlier result file; this section and `rescore.md` against the result file; broken copies of the result file, the write-up and the stored data have to fail.

<!-- end of the section written by scripts/rescore.py readme -->

### Caveats
- **Easy negatives.** Negatives are random internal cavity points. The point-set PR-AUC is therefore optimistic; placement over all candidates is the harder and more realistic test.
- **Unmodelled waters.** Some "false" waters are real waters missing from the model. On Complex I the false count falls by 13% (10,604 → 9,189) when the waters of all five structures are the reference, and the rate per 100 waters from 262 to 133 because the water set also grows (sections above); for the X-ray proteins this was not measured. False-water counts against deposited waters are too high by the real waters the model lacks; deposited waters that are wrong push the other way and were not measured.
- **Leave-one-out homologs.** In Complex I leave-one-out, homologous Complex I structures are in training (see Splits).
- **Energy dominates.** B's gain over A is mostly `dowser_E`. A per-feature ablation was not run.

## Reproduce

```bash
pip install -r requirements.txt
DOWSER_DIR=/path/to/DowserPy/bin/dowser CI_DIR=/path/to/DowserNN/test_data ./run_all.sh
```

`DOWSER_DIR` must contain `reform`, `placeWat`, `atomdict.db` and `atomparms.db` from DowserPy.
`CI_DIR` must contain `8OM1.pdb 7O71.pdb 7R44.pdb 7ZMB.pdb 6YJ4.pdb` from DowserNN's `test_data/`.
Every step caches per-protein output under `data/` (git-ignored), so an interrupted run resumes where it stopped.

| Step | Script | Time on 4 CPUs |
|---|---|---|
| Pick X-ray set | `scripts/select_dataset.py` | 1 min |
| Point sets (train/test) | `build_features.py --part points` | ~12 min |
| Train 220 models | `scripts/train.py` | ~51 min |
| All candidate points (placement test) | `build_features.py --part candidates` | ~2.5 h (Dowser `placeWat`, ~6 ms/point) |
| Metrics and plots | `scripts/evaluate.py` | ~12 min |

Follow-ups on Model B (hard negatives, position, B-factor flag); needs the steps above:

```bash
python scripts/build_hardneg.py                                        # -> data/features_hn
python scripts/train.py --train-features data/features_hn --runs data/runs_hn --inputs B   # 110 models, ~10 min
python scripts/followup.py score --runs data/runs --tag base
python scripts/followup.py score --runs data/runs_hn --tag hn
python scripts/followup.py refine                                      # position rules on baseline B
python scripts/followup.py report                                      # -> results_followup/
```

Near-miss negatives and the spacing rule:

```bash
python scripts/build_hardneg.py --dst data/features_shell --frac 0 --shell-frac 0.5
python scripts/build_hardneg.py --dst data/features_shellhn --frac 0.33 --shell-frac 0.33
python scripts/train.py --train-features data/features_shell --runs data/runs_shell --inputs B
python scripts/train.py --train-features data/features_shellhn --runs data/runs_shellhn --inputs B
for t in hn shell shellhn; do python scripts/followup.py score --runs data/runs_$t --tag $t; done
python scripts/followup.py score --runs data/runs --tag base
python scripts/followup.py compare                                     # -> results_followup/nearmiss.*, spacing_curves.png
python scripts/followup.py neighbours                                  # -> results_followup/neighbours.*
python scripts/evaluate.py --nms 2.4 --out results_nms24               # original A/B placement at 2.4 Å spacing
```

Neighbouring waters as an input, and the swap step (needs `data/runs_shellhn` and its scores from the block above):

```bash
python scripts/build_hardneg.py --dst data/features_gap --frac 0.33 --shell-frac 0.33 --gap-frac 0.15
python scripts/wctx.py build                                           # point sets with the 5 extra inputs -> data/wctx/
scripts/run_wctx_train.sh "h4"                                         # control + 3 Model C variants, 220 models, ~40 min
scripts/run_wctx_strict.sh                                             # strict check on Complex I held out, 30 models, ~5 min
scripts/run_wctx_eval.sh                                               # scores, diagnostics, report -> results_wctx/, ~20 min
python scripts/wctx.py selfcheck                                       # inputs, one-at-a-time placement, both swap steps
```

Cross-structure check of the Complex I false waters (needs the scores of `shellhn`; about 2 minutes):

```bash
python scripts/xstruct.py selfcheck                                    # fit, alignment, chain matching, reference tally
python scripts/xstruct.py run                                          # -> results_xstruct/xstruct.md, xstruct.json
python scripts/xstruct.py plot
python scripts/xstruct.py thresholds
python scripts/mapcheck.py fetch                                       # the five EMDB maps -> data/maps (3.5 GB)
python scripts/mapcheck.py selfcheck                                   # map reader, map-model registration, peak finder
python scripts/mapcheck.py run                                         # -> results_map/mapcheck.md, mapcheck.json (first run interpolates four maps: 6 min, 3 GB beside the maps)
python scripts/mapcheck.py plot
python scripts/waterlist.py run                                        # -> results_waters/complex1_waters.csv, <structure>_waters.pdb, waters.md
python scripts/waterlist.py check                                      # the files against results_map and the deposited models
scripts/run_mine.sh                                                    # mined near-miss negatives: 50 miner + 205 retrained models, ~1 h -> results_mine/
scripts/run_position.sh                                                # second stage for the exact position: no network training, ~25 min -> results_position/
python scripts/waterlist2.py run                                       # water list in the second-stage order -> results_waters_stage2/ (needs run_position.sh, results_map and the maps)
python scripts/waterlist2.py check                                     # reference order through the new code against results_waters; new files against scores and deposited models
python scripts/sites.py carry                                          # every water carried into the other four structures -> data/sites (1 min)
python scripts/sites.py run                                            # one table of water sites, chance levels and tables -> results_sites/ (2 min)
python scripts/sites.py check --tamper                                 # files against the list, structures, a fresh carry and fresh controls; 30 broken copies have to fail (35 min; 5 min without --tamper)
python scripts/candidates.py run                                       # candidate new sites as viewer files -> results_candidates/ (1 min; uses the maps for one comparison if they are there)
python scripts/candidates.py check --tamper                            # files against the site table, the list, the models (gemmi, Biopython, PyMOL) and a fresh carry; 22 broken copies have to fail (6 min)
python scripts/candidates.py figure                                    # the example picture (needs PyMOL: pip install pymol-open-source-whl)
python scripts/wires.py run                                            # candidate waters on the hydrogen-bond network -> results_wires/ (3 min)
python scripts/wires.py check --tamper                                 # both tables, every number of wires.json and wires.md by a second route, the PyMOL scripts run as delivered; 60 broken copies have to fail (15 min)
python scripts/wires.py figure                                         # the example picture (needs PyMOL)

python scripts/rescore.py run --pswap                                  # every earlier Complex I comparison against the waters of all five structures -> results_rescore/ (25 min)
python scripts/rescore.py check --tamper                               # every number by a second route; broken copies of results, write-up and stored data have to fail
python scripts/rescore.py figure
python scripts/rescore.py readme                                       # the README section, written from the result file
```

## Methods

### Data
- **Complex I:** the 5 structures in DowserNN `test_data/` (8OM1, 7O71, 7R44, 7ZMB, 6YJ4), cryo-EM at 2.4–2.7 Å.
- **X-ray set:** RCSB search for X-ray structures at ≤ 2.0 Å with R-free ≤ 0.25 and ≥ 100 waters.
  - Each entry has one protein chain of 150–600 residues.
  - Entries are grouped at 30% sequence identity and the best-resolution member of each group is kept.
  - Any group sharing a 30% cluster with a Complex I entity is dropped (none did).
  - From the 5,779 groups, 260 were drawn with seed 0. Proteins with fewer than 3 internal waters are dropped.
  - The final list is in `data/xray_candidates.csv` and the per-protein counts are in `results/dataset.csv`.
- **Parsing:**
  - First model only, first alternate location only.
  - Hydrogens are removed and MSE is converted to MET.
  - The "environment" is every non-water heavy atom (protein, ligands, ions). Crystal waters are never part of the environment (see Deviations).

### Internal points (mirrors AllWaters + DowserPy settings)
- A 0.5 Å grid is laid over the protein. Points where a 2.0 Å probe fits and that connect to the box edge count as solvent. A point's depth is its distance from that solvent region.
- A point is **internal** if its depth is > 3.5 Å. This matches AllWaters `-r 3.5` with the msms probe of 2.0 Å that DowserPy uses.
- A **candidate** is an internal grid point at least 2.4 Å from every heavy atom.

### Labels
| Class | Definition |
|---|---|
| Positive | Crystal water O that is internal and ≥ 2.4 Å from every heavy atom |
| Negative | Candidate grid point with no crystal water (of any kind) within 3.0 Å |
| Balance | Negatives randomly sampled per protein so that positives : negatives = 0.7 : 1 |

### Inputs
- **A (70):** the DowserPy `generate_Z_descriptors` descriptor.
  - For each of the 10 nearest environment atoms: cos and sin of the atom-type id, sin and cos of the residue-type id, then the 3 Z-matrix terms of the point-to-atom vectors divided by √10.
  - Type ids come from DowserPy's `atom_types.pkl` / `residue_types.pkl`. Unseen names are appended in sorted order (`data/features/vocab.json`).
- **B (75):** the same 70 plus:

| Feature | Definition |
|---|---|
| `dowser_E` | DowserPy `placeWat … rotate` energy of a water at the point against the `reform`-ed protein, in kcal/mol. Clipped to ±30; failed minimisations are set to +30. |
| `esp` | Coulomb potential with dielectric ε = 4r and a 12 Å cutoff, using AMBER charges from `pdb2pqr` (waters removed). Units: kcal/mol/e. |
| `n_donor`, `n_acceptor` | Number of H-bond donor / acceptor heavy atoms within 3.5 Å. Standard residues use a lookup table; other groups count N as donor and O as acceptor. |
| `buried` | Number of heavy atoms within 10 Å. |

All inputs are standardised with the training-fold mean and standard deviation (for both A and B).

### Model and training (rebuilt from DowserNN `train_model.py`)
- **Layers:** Dense layers with relu and he_normal initialisation, then Dense(2) softmax. The label [1, 0] means water.
- **Optimiser and loss:** Adam with learning rate 5e-4, binary cross-entropy, batch size 32.
- **Architectures:** `70-4-2` and `70-64-32-2` (DowserNN's `hidden_dim=64`, 3 layers). For B these are `75-4-2` and `75-64-32-2`.
- **Early stopping:** on the loss of an inner validation set made of 10% of the training X-ray proteins (split by protein). Maximum 150 epochs, patience 15, best weights restored.
- **Seeds:** 1029 (DowserNN's seed) through 1033. Seeds are pinned with `keras.utils.set_random_seed`, TF op determinism is enabled, and each run uses 1 thread.

### Splits (always by protein, never by point)
| Split | Test set | Training set |
|---|---|---|
| `xray_cv` | One fold of X-ray proteins (5 folds) | The other 4 X-ray folds + all 5 Complex I structures |
| `ci_out` | All 5 Complex I structures | X-ray proteins only (no Complex I homologs) |
| `ci_loso` | One Complex I structure | X-ray proteins + the other 4 Complex I structures |

In `ci_loso`, homologs of the test structure (the same complex from other species) are in training. This is deliberate: it is the realistic "new Complex I structure" use case. It is a weaker test of generalisation than `ci_out`.

### Metrics (held-out proteins only)
- **Point set:**
  - Precision, recall, PR-AUC, ROC-AUC, Brier score, ECE (10 bins), and the water-class confusion matrix at p ≥ 0.5.
  - Each is reported as mean ± std over the 5 seeds, with predictions pooled over the folds of a split.
  - An "always no" baseline is included.
  - A 5-seed ensemble (mean p) is used for the reliability diagrams. Its spread (std over seeds) is the uncertainty, checked by how well it predicts the ensemble's errors (AUROC).
  - A protein-level bootstrap (1,000 resamples) gives a 95% CI for the ensemble's PR-AUC difference B − A.
- **Placement:**
  - Every candidate point of every held-out protein is scored.
  - Greedy non-max suppression at 2.8 Å (`CUTOFF` in DowserPy's `nn_prune_clashes.py`) is applied, and a water is placed where p ≥ t.
  - **Recovered:** an internal crystal water with a placed water within 1 Å.
  - **False:** a placed water with no crystal water (of any kind) within 1 Å.

## Deviations from DowserNN, and why
| DowserNN / DowserPy | Here | Why |
|---|---|---|
| Crystal waters are part of the environment for positives (the 10 nearest atoms can include other waters). Negatives with a water among their 10 nearest atoms are discarded. | Environment = non-water heavy atoms only, for every point | Leakage. With waters in the environment, a crystal water among the 10 nearest atoms almost identifies a positive (see the diagnostic below). That cue isn't available when placing waters in a new structure. |
| Negatives = CavitOmiX cavity points | Negatives = AllWaters-style internal grid points (probe 2.0 Å, depth > 3.5 Å), at least 3.0 Å from every crystal water | CavitOmiX isn't available here. The grid follows the DowserPy pipeline's own candidate generator, and the same grid serves as the candidates for the placement test. |
| All HOH are positives | Positives = internal crystal waters only | X-ray structures are dominated by surface waters. Mixing them with internal-only negatives would let "buriedness" trivially separate the classes. |
| Random split by point (`generate_train_test_set`) | Split by protein; X-ray deduplicated at 30% identity | A by-point split leaks a protein's environment between train and test. |
| No feature scaling; fixed 30 epochs | Standardised inputs; early stopping on held-out proteins | As requested; applied identically to A and B. |
| `find_n_nearest_atoms` skips the closest atom even for non-atom sites (DowserNN version) | The DowserPy version is used: a site's own atom is skipped only when it coincides with the site. Checked equal to DowserPy's `generate_Z_descriptors` (max abs diff 2e-7). | — |

**Leakage diagnostic:** the share of points that would have a crystal water among their 10 nearest atoms if waters were in the environment. X-ray: 0.67 of positives vs 0.08 of negatives. Complex I: 0.74 of positives vs 0.15 of negatives. Leaving waters in would hand the network the label.
