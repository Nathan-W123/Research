# Decisions

### D-01 · Geometric neighbour-water inputs on all three splits first (2026-12-16)
- Decision: Model C's 5 extra inputs are counts and distances to already-placed waters; no Dowser energy recomputed with waters present.
- Why: testable on every split in ~2 h; shows whether neighbour information helps at all before the expensive version.
- Alternatives considered: Dowser energy recomputed with waters in the environment on a pilot subset (3-4 h; placeWat does return oriented waters, so it is feasible).
- Source: auto-picked, no answer in 15 min
- Revisit if: the upper bound (crystal waters as context) shows a large gain that the geometric inputs fail to reach.

### D-02 · Gap negatives (2.4-3.0 A from a crystal water) for X-ray proteins only (2026-12-16)
- Decision: 15% of each X-ray protein's negatives are points 2.4-3.0 A from a crystal water; Complex I gets none.
- Why: no existing negative lies in that band, so "a water at hydrogen-bond distance" would mark positives by construction once neighbouring waters are an input. In 2.4-2.7 A cryo-EM maps a point there may be an unmodelled water, so the label is trusted only in <= 2.0 A X-ray structures (same rule as hard negatives).
- Alternatives considered: widen the near-miss range to 1.2-3.0 A (halves the near-miss share); include Complex I (label noise).
- Source: assumption, unconfirmed
- Revisit if: Model C places a ring of false waters around placed waters in Complex I.

### D-03 · Context for training comes from held-out first-pass models; strict check on ci_out (2026-12-16)
- Decision: a protein's context waters are placed by first-pass models that never trained on it (X-ray: its xray_cv fold; Complex I: leave-one-structure-out, or X-ray-only models in the ci_out test). The X-ray-fold models did train with Complex I present, so the ci_out result is re-run with X-ray-only first-pass models as a check.
- Why: matches what the model sees at test time; full nested cross-validation for every split would need ~475 extra models.
- Alternatives considered: crystal waters as training context (kept as variant X and as the upper bound); full nested CV.
- Source: assumption, unconfirmed
- Revisit if: the strict ci_out re-run differs from the main result by more than the seed spread. (Run 2026-12-16: -1.0 / -1.1 against -1.1 / +0.1; agrees.)

### D-04 · Model C and its control share one point set; only inputs differ (2026-12-16)
- Decision: control = Model B (75 inputs) trained on data/features_gap; Model C = same points + 5 neighbour-water inputs; same seeds, splits, networks, stopping rule.
- Why: the user's original rule for the A/B test ("identical everything except inputs").
- Alternatives considered: compare C only with the existing best model (confounds inputs with the new negatives).
- Source: stated by user (original A/B request)
- Revisit if: never for this project.

### D-05 · Test a swap step in placement alongside the neighbour-water inputs (2026-12-16)
- Decision: after the usual highest-first placement, a placed water may be replaced by two points it alone was blocking (scripts/joint.py). Its one setting is chosen on X-ray folds f0-f1 only.
- Why: the diagnostic (results_wctx/why_missed.md) shows 96-99% of internal crystal waters already have a point scoring p >= 0.5; misses are sites blocked by an earlier placed water, which new inputs alone cannot fix.
- Alternatives considered: neighbour-water inputs only; full joint optimisation of all placed waters (over-splits: +24 false per 100 for +0.4 points on the tuning folds).
- Source: auto-picked, no answer in 15 min
- Revisit if: the user prefers to keep placement unchanged.
