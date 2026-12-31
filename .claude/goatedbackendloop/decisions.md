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

### D-06 · Next task: check whether Complex I "false" waters are real (2026-12-16)
- Decision: T-02 compares each Complex I structure's placed waters with the waters modelled in the other four structures.
- Why: the oracle breakdown showed false waters in the context cost 6-7 points on Complex I; whether they are wrong or unmodelled decides every later step.
- Alternatives considered: mined blocker negatives; 64-32 network for Model C; stop.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user prefers another next step.

### D-07 · Cross-structure test settings (2026-12-16)
- Decision: placements from the X-ray-trained models (ci_out) are the headline; a point is carried into another structure by fitting matched Calpha atoms within 12 A (at least 10 pairs, fit RMSD <= 1.5 A); "supported" = a modelled water within 1.0 A in at least one other structure (1.5 A reported beside it). Anchors: own internal crystal waters (upper) and random cavity points (lower).
- Why: X-ray-trained models have no Complex I knowledge, so support is independent; 1.0 A is the match radius used everywhere else in the project.
- Alternatives considered: whole-chain superposition (conformational differences between structures move sites by more than 1 A); leave-one-out placements as headline (the models were trained on the other four structures' waters).
- Note (after the independent check): the RMSD limit never rejects a point at 1.5 A, because pairs more than 2 A apart are dropped first; acceptance is decided by the 10-pair and 50%-coverage rules.
- Source: assumption, unconfirmed
- Revisit if: the true-water anchor is not well above the random-point anchor.

### D-08 · Complex I false waters are reported against a fuller reference (2026-12-16)
- Decision: the headline for T-02 is the standard tally against three references: deposited waters, + the related structure's waters, + all four other structures' waters (added where the structure has no water within 2.4 A; internal if a cavity grid point lies within 0.45 A). The "found elsewhere" share (28%) is reported as a floor.
- Why: the independent check showed the first reading corrected the false count but not the denominator; the same placements score 39% against the mouse water model and 19% against the bovine one.
- Alternatives considered: keep the deposited waters as the denominator (inconsistent); use only the related structure (kept as the cautious row, since waters of another species may not exist in the target).
- Source: assumption, unconfirmed
- Revisit if: the cryo-EM maps disagree with the transferred waters.

### D-09 · Next task: check the unconfirmed Complex I placed waters against the cryo-EM maps (2026-12-16)
- Decision: T-03 measures map density at placed water sites in each structure's deposited EMDB map (8OM1 EMD-16965, 7R44 EMD-14266, 7O71 EMD-12742, 6YJ4 EMD-10815, 7ZMB EMD-14794).
- Why: after T-02, 68% of placed waters match no modelled water in any of the five structures; the maps are the only further evidence, and the public archive is reachable.
- Alternatives considered: mined blocker negatives; re-scoring earlier Complex I comparisons against the fuller reference; stop.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user prefers another next step.


### D-10 · Density-check settings (2026-12-16)
- Decision: a density peak is a local maximum 2-5 A from modelled non-water atoms, above the empty-cavity level, found on a grid of 0.55 A or finer (coarser maps interpolated by cubic spline); height runs from 0 (empty cavity) to 1 (atoms within 8 A); "near a peak" = height >= 0.4 within 1 A, the height chosen on own waters vs random points only. Chance = random isolated cavity points re-weighted to the placed waters' distance to the nearest atom. Unmodelled peaks are not added to the reference.
- Why: heights relative to each map make differently processed maps comparable; the finer grid removes the voxel-size dependence the independent check found (6YJ4 own waters 75% -> 88%); the matched chance level removes the bias from random points sitting closer to the protein (6.4% -> 9.2%); unmodelled peaks are confirmed in another structure only 5-9% of the time in three maps.
- Alternatives considered: fixed sigma thresholds (not comparable across sharpened / composite / density-modified maps); unmatched chance (kept as the lower bracket); map value at the point itself (reviewer's variant: share 9%); peaks as extra reference waters (ratio falls through the denominator, 262 -> 102).
- Source: assumption, unconfirmed
- Revisit if: half maps or unsharpened maps become part of the analysis, or the 1 A radius is changed in the project's tally.

### D-11 · Next task: ranked water list for the five Complex I structures (2026-12-16)
- Decision: T-04 writes every placed water of the reference pipeline with its probability, a confidence tier and its evidence, as one CSV and one PDB file per structure. The list uses the models trained on X-ray proteins only.
- Why: T-03 showed the probability works as a confidence score (support 29% -> 66%), but the results existed only as tallies. X-ray-only models keep the cross-structure evidence independent of the training data; leave-one-structure-out models were trained on the other four structures' waters (recovery 66.1% against 63.4%, a small gain for a circular evidence column).
- Alternatives considered: mined blocker negatives; re-scoring earlier Complex I comparisons; leave-one-structure-out list (kept as a command-line option, not committed).
- Source: auto-picked, no answer in 15 min
- Revisit if: the user prefers another next step, or wants the leave-one-structure-out list.

### D-12 · Water-list format (2026-12-16)
- Decision: tiers are the four probability bands of T-03 (A >= 0.999, B 0.99-0.999, C 0.9-0.99, D 0.5-0.9); evidence is reported beside the tier, not folded into it; PDB files use chain letters w-z (unused in all five deposited models), residue number = rank, occupancy = probability, B-factor = evidence code; positions stay on the 0.5 A search grid.
- Why: keeps the list identical to what T-02 / T-03 tallied, so every number can be checked against results_map; a separate object with unused chain letters cannot be confused with a protein chain.
- Alternatives considered: a single combined confidence score (hides which evidence a water has); refined positions (the earlier refinement step is not part of the reference pipeline).
- Source: assumption, unconfirmed
- Revisit if: the user wants refined coordinates, a different tier scheme, or mmCIF output.

### D-13 · Next task: mined blocker negatives, retraining Model B (2026-12-16)
- Decision: T-05 retrains Model B with negatives picked from the model's own held-out mistakes: points beside a crystal water (1.2-2.4 A) that it scores as water. Every mined point comes from a model that saw neither that protein nor the test proteins.
- Why: 20% of placed waters sit beside a crystal water and block its site; the current near-miss negatives are drawn at random, and 18-25% of near-miss points still score as water. An oracle that removes them lifts recovery 79.9 -> 94.8% (X-ray) and 63.4 -> 93.0% (Complex I held out).
- Alternatives considered: re-scoring earlier Complex I comparisons against the fuller reference; further evidence for the unsupported new waters; stop.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user prefers another next step.

### D-14 · Mined near-miss negatives are not adopted; the reference pipeline stays (2026-12-16)
- Decision: keep the reference training set (random near-miss + hard negatives, tag shellhn). Mined sets were compared in three arms (placed blockers, high-score near misses, both) plus placed blockers mined on X-ray proteins only; the arm was to be chosen on X-ray folds f0-f1 and judged on f2-f4 and Complex I at the reference's false count. The best arm on f0-f1 is -0.4 points, so none is adopted.
- Why: at the same false count every arm is level or lower: placed blockers -9.6 (X-ray f2-f4) / -2.1 (Complex I held out) / -8.6 (leave-one-out); high-score +0.8 (-0.7 to +2.4) / -2.6 / -1.1. On its own training proteins the retrained model loses 498 waters, 79% of them to a near-miss point that was not mined.
- Alternatives considered: several rounds of mining (the oracle needs a median 3 rounds on X-ray, 24 on Complex I; one round already loses); 64-32 network (Complex I held out only: -0.2, not better); a separate on-site vs beside classifier (probe: +2 points on X-ray, untuned, not run on Complex I; kept as backlog 1).
- Source: assumption, unconfirmed
- Revisit if: a position model changes which near-miss points matter, or the user wants further mining rounds.

### D-15 · Next task: second-stage position model (2026-12-16)
- Decision: T-06 builds a second classifier that tells a water site from the points beside it and uses it to order the reference model's placements. Design choices are picked on X-ray folds f0-f1 only, then frozen and run once on f2-f4, Complex I held out and Complex I leave-one-out.
- Why: the only positive lead from T-05 (untuned probe: AUC 0.74-0.75, +2.1 points on X-ray f2-f4 at the same false count); 19.5% of placed waters sit beside a crystal water, and removing them with perfect knowledge would lift recovery 79.9 -> 94.8% (X-ray) and 63.4 -> 93.0% (Complex I held out).
- Alternatives considered: re-scoring earlier Complex I comparisons against the fuller reference (backlog 2); further evidence for the unsupported new waters (backlog 3); stop.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user prefers another next step.

### D-16 · Second-stage position model: design, and how far it is adopted (2026-12-16)
- Decision: the second stage is a gradient-boosting classifier (97 inputs: Model B's 75, its score, 19 numbers on the score and energy field within 2.4 A) trained on p >= 0.5 points of held-out-scored training proteins, label "within 1 A of a crystal water", every other p >= 0.5 point beyond 1.2 A as negative; placement order q x p. For Complex I it is trained on the X-ray proteins only. It is reported as an improvement over the reference order; the ranked water list (results_waters) and earlier comparisons still use the reference order until the list is regenerated.
- Why: at the reference's false count +3.9 on X-ray f2-f4 (refits +3.7 to +4.5), +6.2 on Complex I held out (+5.5 to +7.0), +4.7 leave-one-out (+3.8 to +5.7); all five structures gain in every refit; permuted q costs 10 to 15 points. Chosen among 12 configurations on X-ray folds f0-f1 and committed (abfa524) before the other partitions were run.
- Alternatives considered: beside points only as negatives (+3.6 on f0-f1 with the grid inputs); exponent 2 on q (+4.0); 75 inputs only (+3.0 X-ray, +3.0 / +1.5 Complex I); adding the other four Complex I structures to its training (leave-one-out +4.7 again); radii off the 0.5 A lattice (review: +4.3 / +6.7 / +5.0, inside the refit range; not changed after the test results were known).
- Source: assumption, unconfirmed
- Revisit if: the user wants the reference order kept, the search grid or Model B changes (the grid inputs depend on both), or a refit ensemble is adopted.

### D-17 · Next task: Complex I water list regenerated with the second-stage order (2026-12-16)
- Decision: T-07 rebuilds the ranked Complex I water list with the placement order q x p, q averaged over five refits of the second stage, and q x p as the confidence score. Models stay those trained on X-ray proteins only (D-11). The reference-order list in results_waters is kept beside it for comparison.
- Why: T-06 gained +6.2 points of recovery on Complex I held out at the same false count, and q x p separates on-site from false waters better than p (AUC 0.75 against 0.69); the deliverable still used the old order. Averaging refits removes the fit-to-fit noise (L-15).
- Alternatives considered: re-scoring the earlier Complex I comparisons against the fuller reference (backlog 2); refining placed positions off the grid (backlog 4); stop.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user prefers another next step or wants the reference-order list kept as the only one.

### D-18 · Second-stage water list: what it is and how to read it (2026-12-16)
- Decision: results_waters_stage2 is the list to rank Complex I waters by: order q x p with q the mean of five refits, tiers = rank bands at the reference-order list's tier sizes. Tiers A and B are the ones to use for new sites; tiers C and D are reported as no better supported than the first stage alone. The reference-order list stays in results_waters for comparison. Claims about a list are stated against a random order of the same points and against refits outside any average (L-11, L-15).
- Why: 71.2% of internal modelled waters recovered against 63.4% at 259 against 262 false per 100; the gain is in the top 5,000 ranks (first 1,000: 58% own model against 44%). New waters of tiers A and B are 22 and 11 points above a random order for the other-structure flag; tier C +3, tier D -9. Two averages of five refits agree on 73% of placed points, two single fits on 53-54%.
- Alternatives considered: the reference-order list as the only list; tiers by fixed score cut-offs (a score value does not mean the same on the two sets: the tier A cut-off takes in 43% of X-ray placed waters and 26% on Complex I); a single fit of the second stage.
- Source: assumption, unconfirmed
- Revisit if: the user wants one list only, a calibrated score or another tier definition; Model B or the search grid changes; the sites are merged across structures (backlog 10).

### D-19 · Next task: one table of water sites across the five structures (2026-12-16)
- Decision: T-08 merges the placed waters of the second-stage list and the deposited waters of the five Complex I structures into sites (one row per site), by carrying each water into the other four structures with the local fit of xstruct.py. Per site: which structures model it, which place it and in which tier, where it has room but no water. Agreement between structures is reported as a further flag, with its chance level.
- Why: the T-07 review showed the 1,099 tier A/B candidates list a site once per structure that lacks it (838 in 6YJ4 and 7R44); a reader needs each site once. Predictions on five structures by models that saw none of them are independent looks at the same site.
- Alternatives considered: refine placed positions off the grid (backlog 4); re-score the earlier Complex I comparisons against the fuller reference (backlog 2); stop.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user prefers another next step.


### D-20 · Water sites: how waters of the five structures are grouped, and what agreement means (2026-12-16, revised after the review)
- Decision: a site is a group of waters (placed waters of the second-stage list and deposited waters) linked at 1 A after a local C-alpha carry; links are added shortest first and a link that would put two placed, or two deposited, waters of one structure into a site is skipped. A site is a group at the 1 A scale, not a place: "new", "absent" and "placed nowhere" are stated with the 2.4 A distances the table carries (`nearest_deposited`, `to_placed`, `to_deposited`). "New" keeps the list's definition (class new: 4,646 sites; 3,408 of them with no deposited water of any structure within 2.4 A). "Recovered" keeps its meaning (a placed water of the same structure within 1 A). Agreement between lists is reported as correlated evidence, weaker than a deposited water, and is used to rank inside tiers A and B. Every count of agreeing sites is stated beside the same count for random-order lists, under each definition.
- Why: pilot before building: 98% of links hold both ways, plain linking chains 83 groups (3.6% of waters). New sites placed in 2+ structures: 715 against 564-584 for random-order lists (556 against 424-430 by the strictest definition; 1,126 against about 1,090 by the loosest, which hid the effect in the first draft). At equal score and equal local water density a water that another list also places is +12.9 points more often on the own deposited model and +8.4 on a density peak; about half of that remains against random-order lists of the other structures, and each test is blind in one structure (own model in 6YJ4, density in 8OM1). 98% of the internal deposited waters have a placed water within 2.4 A, so misses are positional.
- Alternatives considered: mutual-nearest links only (69 chained groups instead of 83, same problem); 0.75 A links (6 chained groups, 13,126 sites; splits real sites); 1.25 / 1.5 A links (9,868 / 9,110 sites, 682 / 1,927 links skipped); plain connected groups (a site could hold two waters of one structure); agreement counted through the sites for the within-tier test (rejected: an own deposited water can be the link); calling agreement "not independent evidence" (first draft; too strong, per the review).
- Source: assumption, unconfirmed
- Revisit if: the user wants another radius or grouping rule, only cavity waters in the table, or the site table built from another list; the list changes (D-18).

### D-21 · Next task: candidate files for a molecular viewer (2026-12-16)
- Decision: T-09 writes the new sites that two or more structures place (715; 183 with a tier A/B water and a density peak) as one PDB file per structure and one table, and tests that the files load next to the deposited models.
- Why: the site table (T-08) says where the candidates are, but only as rows of a CSV; the project's aim is to look at water positions in Complex I. Cheapest step that makes the result usable.
- Alternatives considered: water wires on the hydrogen-bond network (2-3 h; cut-offs and residue choices are the user's); splitting the 1,087 known waters still missed by 1-2.4 A by cause (about 1 h).
- Source: auto-picked, no answer in 15 min (Q-10, deadline 17:32 UTC)
- Revisit if: the user prefers another next step, another candidate definition, or another file layout.

### D-22 · Candidate files: own placed waters at the list's grid points only (2026-12-16, after the review)
- Decision: each candidate PDB file holds only the waters its own structure places (1,599 over five files), at the grid points of the second-stage list. Positions carried from other structures and positions averaged across structures are not written; the table keeps the site table's cell for structures that do not place a site. Chains t / u / v = site more than 2.4 A from every deposited water, by group (tier A/B water and a density peak; tier A/B water; tiers C/D only); chain 0 = a deposited water of another structure within 2.4 A (159 sites). Residue number = site number, occupancy = the water's own score, B-factor = number of structures placing the site.
- Why: the independent review, confirmed by my own recount: carried positions have a carbon within 3 A in 63% of cases against 2% for deposited waters and sit at random-point map levels; the averaged position is closer to modelled waters (median 0.61 -> 0.54 A) but no better on the candidates' own maps (higher for 52.6%, interval 50.2-55.1, against 61.4% on modelled waters) and not in the 2.0-2.4 A band.
- Alternatives considered: carried positions as a separate chain (first version; rejected: read as waters in a viewer, most are not water places); averaged positions with a fall-back to the grid point (first version; rejected: no gain where it would be applied); dropping the 159 sites near another structure's deposited water (rejected: they are the best-supported, kept and marked).
- Source: assumption, unconfirmed (recommended by the independent review; applied in the fix cycle)
- Revisit if: positions are refined against the maps; the user wants carried positions or another chain layout.

### D-23 · Next task: water wires on the hydrogen-bond network (2026-12-16)
- Decision: T-10 puts the water sites of each Complex I structure on its hydrogen-bond network (deposited waters, candidate waters, titratable side chains) and lists the candidate waters that join groups of waters and titratable residues the deposited model leaves apart, in the membrane arm and overall, with chance levels.
- Why: the site table and the viewer files say where candidate waters are, not which ones connect; the project's aim is the proton path. Highest open backlog item (10, P2).
- Alternatives considered: re-scoring the earlier A-vs-B comparisons on Complex I against the fuller reference (about 1 h); splitting the 1,087 known waters still missed by 1-2.4 A by cause (about 1 h); stop.
- Source: auto-picked, no answer in 15 min (Q-11, deadline 19:11 UTC)
- Revisit if: the user prefers another next step, other cut-offs or another residue set (all are script settings).

### D-24 · Water wires: definitions, and same-surroundings points as the chance level (2026-12-16, after the review)
- Decision: network of a structure = titratable side chains (Asp Glu His Lys Arg Tyr) + deposited waters, linked within 3.5 A; every candidate water tested alone (apart / one group / joins 2+ groups); membrane-arm core = nearest protein atom in ND1-ND6 or ND4L. The chance level is random cavity points matched on structure, region, carbon contact (3 A), number of polar atoms (3.5 A), a polar atom within 3.0 A and the number of deposited waters within 3.5 A ("same surroundings"). Plain random points and points matched on the polar count only stay in the tables as a ladder, not as the chance level. A join is "firm" when it holds at 3.2 and 3.8 A, with the groups linked at 4.0 A, and with other polar atoms as connectors. Headline: candidates join as often as same-surroundings points (10.8% against 11.1%, 10.0-12.2); the first version's "2.0 times a random cavity point" is withdrawn.
- Why: the independent review showed that 75% of the plain random points have a carbon within 3 A against 12% of the candidates, and that matched points join at the candidates' rate; my own sampler confirmed it (10.6%, 9.8-11.3) before the rewrite. The review's own numbers for the new rows agree with the script's (10.95 / 11.1; 13.4 / 13.4; 12.5 / 12.5; sites 16.1 / 15.5; shuffle 29.9 / 30.0).
- Alternatives considered: plain random points as chance (first version; rejected: not places a water would sit); matching on the number of links (rejected for the rates: it conditions on the outcome; used only for the site shuffle); scoring random points with the network and matching on the score (not done: the grid scores of all points would have to be loaded per structure, about 1-2 h; backlog).
- Source: assumption, unconfirmed (recommended by the independent review; applied in the fix cycle)
- Revisit if: the user wants another cut-off, residue set or definition of the membrane arm; random points are scored by the network; hydrogens or energies are added.

### D-25 · Next task: re-score the earlier Complex I comparisons against the fuller water reference (2026-12-16)
- Decision: T-11 tallies the Complex I placements of every earlier comparison (Model A against B and the Dowser energy, 10 against 30 atoms, the two spacings, the training variants, Model C and the swap step, mined negatives, the second stage) against three references: the deposited waters, + the related structure's waters, + the waters of all four other structures (D-08). It also places the "28%" share of T-02 on waters known to be missing from a model.
- Why: T-02 showed that the Complex I false-water ratio is set by the reference (262 -> 133 per 100). Every comparison before and after it was judged against the deposited waters alone; the only open P2 item of the backlog.
- Alternatives considered: refining the candidate positions against the maps (1-2 h); repairing the ND5 chain match and rebuilding the site table (about 1 h); stop.
- Source: auto-picked, no answer in 15 min (Q-12, deadline 22:01 UTC)
- Revisit if: the user prefers another next step or another reference (for example the related structure only).


### D-26 · Re-scoring: settings assumed while the user was away (2026-12-17) · rule (1) superseded by D-27
- Decision: (1) a comparison is read as a gain or a loss when at least four of the five structures move that way and, where single-seed models exist on both sides, the pooled same-false gain exceeds twice the seed standard deviation; otherwise unclear. (2) Chance rows: random candidate points with the reference pipeline's count per structure, and random points with as many on a deposited water, beside one and isolated as the reference pipeline. (3) Known-missing yardstick: the related structure's waters at sites where this structure has none, searched in the remaining three structures; shares weighted by each structure's isolated false waters, range from 20,000 binomial redraws of every rate, and a column that keeps only the structures with at least 100 such waters. (4) The published Dowser-energy rows are reproduced in the stored single precision, and rows with ties ordered by the energy are added beside them as the baseline for Models A and B. (5) The README section is generated from the result file and compared by the check. (6) The earlier headline of the cross-structure section and the Caveats bullet are corrected to count wording.
- Why: each is needed to state a reading without choosing it by eye (1), to give every rate its chance level (2, L-11), to give the estimate a range and show it does not rest on 14 and 39 waters (3, L-06), to keep the gate exact and still show the fair baseline (4), and to keep quoted numbers inside the check (5, L-16).
- Alternatives considered: a bootstrap over the five structures for the reading (five units: the count of structures says the same more plainly); a tolerance on the energy rows' gate (would have hidden the tie effect); the known-missing yardstick pooled over structures instead of weighted per structure (departs from the published estimate it is compared with).
- Source: assumption, unconfirmed
- Revisit if: the user wants another rule for the reading, another yardstick, or the published energy row replaced instead of shown beside the corrected one.

### D-27 · Re-scoring after the review: stricter reading rule, like-for-like yardstick, energy baseline for every pipeline (2026-12-17)
- Decision: (1) a comparison is read as a gain or a loss only when the pooled same-false gain is at least 1 point, at least four of the five structures move that way and, where seeds or refits exist, at least four of five move that way and the gain exceeds twice their standard deviation (n - 1); replaces rule (1) of D-26. (2) The share of isolated false waters that behave like real waters is quoted from the two structures with at least 100 known-missing waters (7R44, 6YJ4) with three yardsticks on the same three target structures: own waters (35%), all known-missing waters (47%) and the known-missing waters the pipeline itself recovers (39%, like for like, the headline). (3) The reference pipeline and the second stage are also compared with Dowser's energy alone with its ties ordered; rows with the ensemble in double precision and ten random tie orders of the energy baseline measure what tie order does.
- Why: review findings confirmed by my own script before any change (recovered known-missing waters are found elsewhere 34% and 63% of the time against 19% and 48% for the ones the pipeline misses; 2,322 -> 2,313 recovered with the ensemble in double precision); nine readings rested on gains below 1 point with no seed spread; 36% of the weight of the 48% headline rested on yardsticks of 14 and 39 waters.
- Alternatives considered: keep 48% with a caveat (rejected: selection pushes it one way and it rests on two tiny yardsticks); quote only the own-water share on the same targets (rejected: that modelled waters are better ordered is itself only an argument; all three are given and their ranges overlap); replace the published energy row by the tie-ordered one (rejected: the gate needs the published numbers; both are shown).
- Source: assumption, unconfirmed (recommended by the independent review; applied in the fix cycle)
- Revisit if: the user wants another threshold than 1 point, another headline yardstick, or the X-ray energy row re-run with ties ordered (backlog 16).

### D-28 · Next task: benchmark a published deep water predictor on Complex I (2026-12-17)
- Decision: T-12 runs HydraProt (published 3D U-Net + MLP, pretrained weights, MIT licence, public repository) on the five Complex I structures and tallies its waters with the project's rules (internal region, 1 A, deposited waters and the waters of all five structures), beside the published pipeline, the reference pipeline and the second stage at the same false count. GalaxyWater-CNN only if HydraProt cannot be run.
- Why: the user asked on 2026-12-17 whether a U-Net or GNN would do better and whether 71.2% is poor; the project holds no outside number (backlog 16, the only P2 item).
- Alternatives considered: re-run the X-ray energy baseline with ties ordered (15 min, backlog 17); refine candidate positions against the maps (backlog 12); stop.
- Source: auto-picked, no answer in 15 min (Q-13, deadline 02:28 UTC)
- Revisit if: the user prefers another next step or another outside method.


### D-29 · Train on Complex I only, four structures in, the fifth held out (2026-12-17)
- Decision: the Complex I water NN is trained on Complex I structures only. Each of the five structures is predicted by models trained on the other four (leave one structure out); no X-ray protein enters training. D-28's benchmark is set aside (backlog 16).
- Why: the user, 2026-12-17 19:00 UTC: the research is for Complex I only ("you have missed the point"); the group's manuscript trains its DNN on Complex I alone to avoid mixing hydration patterns of different protein classes. Leaving a whole structure out keeps every test unseen.
- Alternatives considered: the manuscript's split (other subunits of 8OM1 in, ND5 / ND4 / ND2 of 8OM1 out: train and test share one map and one modelling); keeping X-ray training (the original spec; strictest independence, but not the user's aim).
- Source: recommended and approved (Q-14a, 19:05 UTC)
- Revisit if: Complex-I-only training is clearly worse than the X-ray-trained models at the same evidence level, or the user wants the manuscript's split as well.

### D-30 · Accuracy is judged on evidence, not on a false count to minimise (2026-12-17)
- Decision: every Complex I result is reported per structure as three numbers: deposited internal waters found (within 1 A); placed waters with other evidence (a water another Complex I structure models there, or a cryo-EM density peak within 1 A); placed waters with no evidence. Comparisons are read on found and supported together, not on the deposited "false" count alone.
- Why: the user, 2026-12-17: the waters the NN predicts may be real waters the experiment misses, so chasing the false count down is the wrong target; the group's manuscript argues up to three times the waters may be missing in ND5.
- Alternatives considered: deposited waters only (as before; counts every missing real water as an error).
- Source: recommended and approved (Q-14b, 19:05 UTC)
- Revisit if: half maps or another independent source of evidence becomes available (backlog 3).

### D-31 · Repository cleanup: branch only, local data kept (2026-12-17)
- Decision: code, results folders and README sections off the Complex I water path are removed from the branch (git history keeps them); shared functions they hold are moved into the kept scripts first; the local data folders (12 GB, git-ignored) are not deleted.
- Why: the user, 2026-12-17 19:00 UTC: remove anything not needed for the Complex I water NN. Deleting the data folders cannot be undone without a rebuild and was not chosen.
- Alternatives considered: also delete the local data (option 2, needs an explicit yes); show the file list first (option 3).
- Source: recommended and approved (Q-14c, 19:05 UTC)
- Revisit if: the user wants the X-ray-trained comparison kept in the branch, or the data folders removed.

### D-32 · Complex-I-only training labels: empty points cleaned, waters of the other training structures added (2026-12-17)
- Decision: the Complex-I-only models train on label variant v2: an "empty" point is replaced when a water of another training structure (carried over) or a free density peak of the structure's own map lies within 1.2 A, and the internal waters of the other training structures, carried over, are added as waters (with empty points added to keep the 0.7 : 1 ratio). The held-out structure's waters and map are used nowhere. Models are compared at the same number of placed waters (the X-ray + four reference's count at p >= 0.5), on evidence recall = deposited internal waters found + map waters found over both sets.
- Why: rule fixed at 19:32 UTC before any variant was trained (current.md). v1 +0.46 points over labels as deposited (below 1 point: no change); v2 +1.44 (four of five structures up, five of five seeds up, deposited found +1.8); v3 (map waters also added as waters) +1.85 but within 1 point of v2 (+0.17 by seed mean), read as a tie under D-27, and ties go to the lower number. v2 also never uses a map peak as a water label, so "on a density peak" stays a test the labels did not shape.
- Alternatives considered: labels as deposited (v0); v1; v3; negatives dropped without replacement (changes the water share, so p >= 0.5 would mean something else).
- Source: assumption, unconfirmed (chosen by the pre-set rule)
- Revisit if: the user prefers labels exactly as deposited, or wants density peaks used as training waters (v3).

### D-33 · Complex-I-only second stage adopted; trained to tell a water from every other point (2026-12-17)
- Decision: the final placement order is q x p, with q from a gradient-boosting second stage trained on Complex I only (nested: each training structure scored by networks that saw neither it nor the held-out one). Its target is "a water against every other point". The final list is results_cionly/waters/.
- Why: rule fixed at 20:05 UTC before any result. At the same number placed (13,323), evidence recall 46.78 (first stage) -> 51.12 (+4.34, five of five structures up, deposited found +7.14 points); the primary target "beside" gave 49.01, and "rest" replaces it by the rule (2.1 points higher, share of new waters on a density peak 25.1% against 22.0%). Numbers from data/cionly/tally_stage2.json.
- Alternatives considered: first stage alone as the final list (option 2 of Q-15); target "beside".
- Source: auto-picked, no answer in 15 min (Q-15, asked 20:26 UTC, deadline 20:41 UTC). The question was asked because one condition of the rule is not met as written: the shuffled-label control was to land within 1 point of the first stage and landed 2.37 points below (rest: 2.96 below). It shows no gain without real labels; the wording was two-sided by mistake. Stated in the README under Limits.
- Revisit if: the user prefers the first stage alone, or wants the control rule kept to the letter.

### D-34 · Cleanup scope: the re-scoring script goes too; earlier X-ray write-up moves to EARLIER.md (2026-12-17)
- Decision: beyond the list of D-31, scripts/rescore.py and results_rescore/ are removed, and the README is split: README.md is the Complex-I-only work, EARLIER.md holds the kept sections of the earlier X-ray-trained work. Everything removed is in commit eb70401. A fixed type vocabulary (scripts/vocab.json) is tracked so that the features rebuild without the X-ray set; build_features.py no longer needs a manifest.
- Why: rescore.py re-scores twelve earlier pipelines, most of them the removed experiments, and cannot run without the removed scripts (wctx.py, mine.py). Nothing kept imports it. The old README was 1,400 lines of X-ray-trained work above which the Complex I result would have been one more section.
- Alternatives considered: keep rescore.py although it no longer runs; trim it to the kept pipelines (a rewrite of a 2,000-line script with gates on removed result files); keep one README.
- Source: assumption, unconfirmed (within D-31's "everything off the Complex I path"; git keeps all of it)
- Revisit if: the user wants the re-scoring tables or any removed section back in the branch.

### D-35 · Next task: a second, Dowser-independent water list (2026-12-18)
- Decision: T-14 builds a second Complex I water list from a network that never sees Dowser's energy (the 70 inputs + electrostatic potential, hydrogen-bond donors, acceptors, buriedness; final labels; its own second stage without any energy-derived input) and adds to each list a column saying whether the other list places the water. The final list stays the final list whatever the comparison shows.
- Why: the Dowser-energy analysis of T-13 showed that about half of the final list is the energy-alone list, that map peaks at sites Dowser's energy dislikes are found less often with the energy input, and that new waters placed by both an energy-free network and Dowser energy alone sit on a density peak more often (25.4%) than those placed by one alone (14.4% / 19.6%). A list that is independent of Dowser makes "confirmed by a second predictor" a statement that holds.
- Alternatives considered: a stronger first stage (gradient boosting in place of the 4-node network; backlog 23); the site table, viewer files and water wires made again from the Complex-I-only list (backlog 19); stopping.
- Source: auto-picked, no answer in 15 min (Q-16, asked 00:01 UTC, deadline 00:16 UTC)
- Revisit if: the user picks another next step; work done by then stays in the branch.

### D-36 · The no-energy list is a second list beside the final one; a partner is not sold as extra evidence for the final list (2026-12-18)
- Decision: the final list stays the one whose networks have Dowser energy among their inputs. The no-energy list is kept beside it in results_cionly/waters as a check that the result does not rest on that input. The partner columns (rank and distance of the other list's water) are described as "the other list places the same water or site"; for the final list a partner is not presented as a stronger mark of a real water than the rank.
- Why: at the same number placed the no-energy list finds 69.6% of deposited waters against 71.2% (lower in 4 of 5 structures) and the same share of map waters (33.6% against 33.9%); 95.2% of the final list's waters have a no-energy water within 2.4 A. C1, committed before the second list existed, was not met: the final list's own first M new waters sit on a density peak for 28.9%, the waters both lists place for 27.0%.
- Alternatives considered: make the no-energy list the final list (free of Dowser's energy by construction; 1.6 points less on deposited waters; 93 against 56 of 1,357 map waters found at sites Dowser's energy dislikes); merge the two lists (tried as an exploratory row: it was the final list plus about 140 waters per structure and changed no number; dropped).
- Source: assumption, unconfirmed (follows the brief's rule that nothing is adopted or dropped on P1, C1, P2)
- Revisit if: the group wants, for the manuscript's argument, a list that owes nothing to Dowser's energy; then the no-energy list is the one to cite.

### D-37 · Next task: gradient boosting as the first stage (2026-12-18)
- Decision: T-15 swaps the 4-node network of the first stage for gradient boosting, everything else identical (the same training points with the final labels, the same validation blocks and seeds, the same candidates, placement and second-stage recipe), and judges it with the evidence tally at the same number of placed waters. The final list is not replaced by this task: if the pre-registered rule is met the boosted list is proposed and the switch is the owner's decision.
- Why: on the manuscript's own test (T-13) boosting reached 90.1% from the 70 inputs where the 4-node network reached 84.8% (92.9% against 90.9% with 75 inputs), so the 4-node network leaves information in its inputs unused; whether that carries over to waters found after placement was never tested. The site table, wires and a model for a new structure (backlog 19, 20) are better built once from the best list.
- Alternatives considered: the site table, viewer files and water wires from the Complex-I-only list (backlog 19); a model for a new Complex I structure (backlog 20); stopping.
- Source: auto-picked, no answer in 15 min (Q-17, asked 01:46 UTC, deadline 02:01 UTC)
- Revisit if: the user picks another next step; work done by then stays in the branch.

### D-38 · The boosted list is kept beside the final list; the final list is not switched (2026-12-18)
- Decision: the rule committed before T-15's results is met (P2 and P3 hold as written), so the boosted list is written to results_cionly/waters (`*_boost*`) and reported as qualifying. The final list stays the 4-node network + second stage; no downstream file is switched. Recommendation to the owner: do not switch on this evidence (gate G1 stays the owner's).
- Why: pooled, the boosted pipeline finds +48 deposited waters (1.2 points; 72.8% / 71.8% against 71.2% / 71.0%). P2's by-structure clause rests on +7.5 waters in 8OM1, where two runs of either pipeline differ by 10 and 25 waters; with two runs per pipeline "both above both" alone fires one time in six with no difference; the boosted list is lower in 6YJ4 (61.2% against 64.1%). A boosted first stage is not a neural network, which is what the manuscript describes, and every later analysis would have to be redone.
- Alternatives considered: switch the final list now (the rule is met); five runs per pipeline first (about 1 h) so that the rule carries weight.
- Source: assumption, unconfirmed (the user is away; a gate on the final list is never auto-picked)
- Revisit if: the owner prefers the higher count whatever the model, or more runs show the gain in at least four structures beyond the run-to-run difference.

### D-39 · Next task: a network that reads the 70 inputs (2026-12-18)
- Decision: T-16 changes one thing in the 4-node network, the coding of the neighbours' atom and residue names: one input per name (36 protein atom names + other, 20 amino acids + other, for each of the 10 neighbours) in place of the cosine and sine of an index number. Everything else is as before (training points, validation blocks, seeds, optimiser, candidates, placement, second stage). First the 4-node network is trained on each half of the 70 inputs, to see which half it fails to read. The final list is not replaced by this task.
- Why: T-15: from the 70 inputs alone boosting finds 63.8% of the deposited waters and the 4-node network 47.2% (64-32 network 48.3%, no model 13.2%); the physics inputs add 16.8 points to the network and 2.7 to boosting. If the network cannot read the names, the physics inputs may mostly be standing in for them, which bears on whether Dowser's energy is needed as an input at all. The fix keeps the model a small neural network, which is what the manuscript describes.
- Alternatives considered: a calibrated p (backlog 26); the site table, viewer files and water wires from the Complex-I-only list (backlog 19); stopping.
- Source: auto-picked, no answer in 15 min (Q-18, asked 04:22 UTC, deadline 04:37 UTC)
- Revisit if: the user picks another next step; work done by then stays in the branch.

### D-40 · The final list stays; one input per name is the better network when no physics input is used (2026-12-18)
- Decision: P4 and P5 of T-16 do not hold, so by the rule committed in e9e8a5c the final list (present coding + 5 physics inputs + second stage) is unchanged and no new-coding list is written to results_cionly/waters; gate G1b does not arise. P2 holds: for a first stage without physics inputs (the manuscript's 70-input network) the one-input-per-name coding is reported as the better network (61.6% against 47.2% of deposited waters, one run each). With the five physics inputs it is not better.
- Why: whole pipeline, three runs each: 71.9 / 71.6 / 71.1% against 71.2 / 71.0 / 71.7% of deposited waters (the runs overlap; mean +9.7 waters, two runs of one pipeline differ by up to 32); map waters lower in all three runs (1,602 / 1,604 / 1,588 against 1,605 / 1,634 / 1,629; nearest runs 1 water apart); next to atoms whose names are not on the lists the new-coding list finds fewer deposited waters in all three runs (122 / 114 / 119 against 135 / 131 / 138 of 190).
- Alternatives considered: the new coding without Dowser's energy as the second list (71.0% against 69.6% of deposited waters, but map waters 33.0% against 33.6%; one run each: not shown to be better); a coding that keeps the cofactor and lipid names before judging (a new change: backlog 27).
- Source: assumption, unconfirmed (the rule was committed before the results; the user is away)
- Revisit if: the group wants a network without physics inputs, or a coding that keeps the names now merged into "other" is tried.

### D-41 · Next task: site table, viewer files and water wires from the Complex-I-only list (2026-12-18)
- Decision: T-17 makes the site table, the viewer files and the water wires again from the final Complex-I-only list (results_cionly/waters), into results_cionly/sites, candidates and wires. New files only: the X-ray-rooted folders (results_sites, results_candidates, results_wires, results_waters*) stay, and removing them remains the owner's decision.
- Why: three changes to the first stage in a row (second list without energy, boosting, name coding) moved the whole pipeline by 1 point or less, inside the run-to-run difference, so the model is no longer the limit. The files that answer where the waters and the water chains are still come from the X-ray-trained networks (backlog 19).
- Alternatives considered: a model for a new Complex I structure (backlog 20); a corrected p (backlog 26); stopping.
- Source: auto-picked, no answer in 15 min (Q-19, asked 07:56 UTC, deadline 08:11 UTC)
- Revisit if: the user picks another next step; work done by then stays in the branch.

### D-42 · The rebuilt site files keep the site scripts' older evidence rules (2026-12-18)
- Decision: in the list that sites.py, candidates.py and wires.py read (scripts/ci_sites.py), a deposited water's own density peak counts as a peak, and "another structure models a water here" is asked by carrying the place into that structure. The published list (results_cionly/waters) keeps its own two rules. The waters, ranks, p and scores are identical in all 17,387 rows; the density flag differs for 2,967 deposited waters and the class for 106 new waters (0.6%), each with its measured cause in results_cionly/sites_list/class_differences.csv. The brief's clause "classes agree after renaming" is therefore not met for those 106 rows; this is stated in the README.
- Why: the three scripts' chance levels (random cavity points, random-order lists, matched pools) were built on the older rules, so a list with the published rules would be compared against levels made with other rules. Neither rule has been tested against the other.
- Alternatives considered: rewrite the adapter to copy the published list's flags (levels and flags would then follow different rules); change the published list to the older rules (would move its README tables).
- Source: assumption, unconfirmed (the user was away; made during T-17 at the first adapter run, 08:26 UTC)
- Revisit if: one carry-over rule and one density rule are chosen for the whole repository (backlog 28), or the group prefers the published list's classes in the site files.

### D-43 · The wires self-check compares like with like at the two places the new list set it off (2026-12-18)
- Decision: the results stay. (1) One carbon rule in the wires page: the chemistry table counts "a carbon within 3 A" by geometry, as every other table of the page does (new list 986 -> 984; older list unchanged, 186). (2) Check line 5 compares the carbon distance itself (the table's 3-decimal number against one measured by the second route, 0.002 A) and the contact by both routes, in place of a yes/no read off the printed number. (3) Check line 8 accepts an empty place in a first draw only where the second route finds no free eligible point of its kind; a made-up case has to set the rule off. One broken copy for each new comparison.
- Why: both failing lines were measured (L-01). Line 5: 2 waters lie 3.0003 and 3.0005 A from a carbon and print as 3.000. Line 8: in 8OM1 one candidate's kind of place has a single eligible cavity point, which the 2.4 A spacing rule blocks in 14 of 100 draws; the page already prints those places. Neither is an error of the results, and the older list never met either case.
- Alternatives considered: also change the draw so scarce kinds of place are filled first (the new list's random rows would change; the older folder would have to be shown unchanged); leave both lines failing and report them as open.
- Source: auto-picked, no answer in 15 min (Q-20, asked 09:57 UTC, deadline 10:13 UTC)
- After the independent review of the change (2026-12-18 11:09 UTC): the tolerance is 0.001 A (the measured largest difference is the table's rounding, 0.0005 A); line 8 counts the empty places itself instead of taking draw()'s count, looks for a free point over the whole grid with eligibility by the second route, and does so for every draw of the three random rows, whose number of empty places must equal the page's; nine made-up cases replace the one.
- Revisit if: the user prefers the draw changed, or wants the two lines left as they were.

### D-44 · Next task: a model the group can run on a new Complex I structure (2026-12-18)
- Decision: T-18 is backlog 20: first and second stage trained on all five structures, the networks stored in the branch, one command from a PDB file to a water list.
- Why: the branch holds leave-one-out networks only (git-ignored), so nothing can be run on a sixth structure; it was the recommended option of Q-21 (P2, 1-2 h, the group can use the network on new maps).
- Alternatives considered: a corrected p (backlog 26); one evidence rule for both lists (backlog 28a); done for now.
- Source: auto-picked, no answer in 15 min (Q-21, asked 11:45 UTC, deadline 12:00 UTC)
- Revisit if: the user picks another option or ends the loop.

### D-45 · What the runnable model is, how it is stored and how it is tried (2026-12-18)
- Decision: (1) the model is the final pipeline as published (75 inputs with Dowser energy, labels v2, five networks, second stage "rest" with five refits), trained on all five structures; the second stage's training rows are scored by the leave-one-out networks. (2) It is stored in water_ab/model/ as plain arrays read with numpy alone. (3) A name outside the vocabulary gets one fixed "unknown" number and the waters it touches are flagged. (4) It is tried on two outside structures chosen by rule before any run: 9SMI (best-resolved Complex I entry outside the five; bovine) and 7Z7V (best-resolved entry of a lineage not in training; E. coli).
- Why: the published list is the one the evidence tables describe; arrays do not depend on library versions; a silent arbitrary code for an unseen name would be worse than a flag; outside structures are the only data the all-five model has not seen.
- Alternatives considered: the boosted first stage (G1 is the owner's decision, not taken); pickled scikit-learn and Keras files (version-bound); stopping with an error on unknown names (a lipid would block a whole structure); no outside test (nothing would show the command works on a sixth structure).
- Source: assumption, unconfirmed (the user was away; made at the start of T-18)
- Revisit if: the user wants the no-energy or the boosted model stored too, or another outside structure.

### D-46 · After the review: what predict.py flags, what it refuses, and how an expectation without a measure is reported (2026-12-18)
- Decision: (1) the flag "a name no training structure has" is computed from the atom and residue names of the five training structures (362 / 49), stored in model.json, not from the vocabulary file (663 / 200). (2) An input the tools would misread is stopped with a message or put right in the working copy, never read silently: an empty element column and an mmCIF file with more than 62 chains are stopped; atom numbers past 99,999 are numbered again; two-character chain names are translated back in the list. (3) P2's "by a smaller margin" named no measure before the runs: the page prints the difference and the ratio and gives a word only where both agree. (4) The settings of model.json (cut-offs, spacing, grid, training names) are part of the self-test at every start.
- Why: review findings 2, 3, 4, 5, 7 and 8 of T-18, each confirmed in the code: half the unseen names went unflagged; atoms were lost or misread without a message; a measure chosen after the runs was labelled as written before; a changed cut-off passed the self-test.
- Alternatives considered: repairing unreadable files by guessing elements (a hydrogen read as a heavy atom changes every input near it); picking one measure for P2 after the fact (not a pre-registered verdict); leaving settings outside the self-test (a changed tier cut-off would go unnoticed).
- Source: assumption, unconfirmed (the user was away; made in the fix cycle after the independent review)
- Revisit if: the group's files commonly exceed 62 chains or lack the element column, or the user wants one measure fixed for margins.

### D-47 · Next task: 7R44's new waters checked against 9SMI (2026-12-18)
- Decision: T-19 is backlog 29: the new waters of bovine 7R44's leave-one-out list are checked against 9SMI, the same enzyme at 2.01 A.
- Why: it is the most direct test the data at hand allow of whether predicted waters are waters the experiment missed, which is the question the owner put to the project; it was the recommended option of Q-22.
- Alternatives considered: a calibrated p (backlog 26); one evidence rule for both lists (backlog 28a); done for now.
- Source: auto-picked, no answer in 15 min (Q-22, asked 20:15 UTC, deadline 20:30 UTC)
- Revisit if: the user picks another option or ends the loop.

### D-48 · How 7R44's new waters are tested against 9SMI (2026-12-18)
- Decision: (1) points are carried with xstruct.py's local fit, settings unchanged; (2) a point counts only where it is comparable (surroundings fit, room for a water); (3) ceiling = 7R44's deposited internal waters, floors = random new cavity points and the new waters of random-order lists of the same p >= 0.5 points, three draws each; (4) six expectations with their measures are committed before any run; (5) no rate is called a bound, since 9SMI's water model is incomplete as well.
- Why: the fit was built and checked for exactly this in T-02; floors matched to the tested points are what L-11 asks for; a measure written with each expectation is what T-18 taught (L-22).
- Alternatives considered: a global superposition (the two structures are in different states); new fit settings (would be tuned on the result); counting all placed waters instead of the comparable ones (mixes "no water" with "cannot be compared").
- Source: assumption, unconfirmed (the user was away; made at the start of T-19)
- Revisit if: the user wants other structures as reference, or a different definition of comparable.

### D-49 · After the review: how the 9SMI page reports (2026-12-18)
- Decision: (1) the six expectations are judged as scripted, on the published classes; P4 stays "does not hold", with the note that its two classes are not pure. (2) Everything added later is labelled as not written down beforehand: the two kinds of evidence taken apart, the floors split by evidence, random points matched on room, the first stage at equal rank, the evidence itself as rows. (3) The estimate of "the share that is real" stays removed and is named on the page with its two values and the reason. (4) The check breaks the code as well as the data: a made-up room case, a floor-source test, rows by hand for a tier and two floors.
- Why: review findings 1 to 12 of T-19, each confirmed with my own counts; all but three of the new numbers equal what the review had computed with its own code.
- Alternatives considered: re-scoring P4 on the split classes (a verdict changed after the result); keeping the estimate with a caveat (a floor is not what a wrong water scores, so the number has no meaning); a second review of the fix cycle (the new numbers were already double-computed; the two planted faults were re-run against the new check and fail).
- Source: assumption, unconfirmed (the user was away; made in the fix cycle after the independent review)
- Revisit if: the user wants a single headline floor, or other reference structures.

### D-50 · Next task: where the confirmed new waters sit (2026-12-18)
- Decision: T-20 is backlog 31: the 704 confirmed new waters of 7R44 and the 1,142 cavity waters 9SMI has and 7R44's model lacks, by subunit and in the network of the membrane arm, with tables and a viewer file.
- Why: recommended at Q-23: it turns the 9SMI counts into places a structural biologist can look at, which is the project's question.
- Alternatives considered: a calibrated p (backlog 26); a rule or plain name for tier D (backlog 30a); done for now.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user picks another option.

### D-51 · How the places are described (2026-12-18)
- Decision: every definition is reused: the sets and floors of scripts/missed.py; subunit names, membrane-arm core and the network test of scripts/wires.py (titratable side chains and deposited waters, 3.5 A). No residue list from the literature is typed in; the page names the residues each water links, read from the structure. Viewer chains 1-4 (letters no other file uses): confirmed new water with evidence before, confirmed with none, 9SMI-only water found by the list, not found.
- Why: residue numbers from memory could be wrong for the bovine sequence, and a second set of definitions would not be comparable with the wire page.
- Alternatives considered: a typed list of the conserved Lys/Glu residues of ND2, ND4, ND5 (not checkable here); a new membrane-slab definition by geometry (a new rule to tune).
- Source: assumption, unconfirmed
- Revisit if: the group has its own residue list or path definition.

### D-53 · The final net stays; hide 80% is not adopted (2026-12-21)
- Decision: the final list keeps its 75-input networks. The hidden-energy variant (train.py code Bx80) is not adopted.
- Why: over three sets of seeds it finds 70.8% of the deposited waters against 71.3% (2,866 against 2,888), map waters 34.3% against 34.3%; the gain is 7 more of the 110 deposited waters at sites Dowser dislikes and a list 4.6 points less tied to Dowser's own. Not confirmed by the rule written before the second and third run (energy_soft.py --confirm).
- Alternatives considered: switch to hide 80% for its looser tie to Dowser; the capped inputs (Bc6, Bc12), which gained nothing or lost as much as leaving the energy out.
- Source: stated by user ("Keep final net"), after the three-run result. Made while the loop was paused; D-52 is left for the paused task T-20.
- Revisit if: independence from Dowser's energy becomes the main claim; the no-energy list remains the list for that.

### D-52 · How the findings of the three T-20 reviews were handled (2026-12-23)
- Decision: every finding is taken; no number of the first run changed. First review (nine findings): the analysis is extended (random points with the new waters' surroundings as the like-for-like floor of the share confirmed; the confirmed new waters and the found 9SMI-only waters shown to be mostly the same waters, with the labels at both positions; the two states of the enzyme and the C-alpha atoms moved; how far each random set shares sites with the list; a row without the nearby waters), and the self-check is replaced. Second review (six findings): the check gains a line that builds every sentence and table row with a count again from the stored counts, a carry of its own for every counted point with limits set from measured agreement (and from what a 0.25 A and a 0.5 A error give), and the surroundings columns for every row and region; the page takes back one explanation the numbers did not carry, says that the split of the ND subunits was made after the results, and states the share of points at exactly 1 A. Third review (2026-12-23, of the second fix cycle; five one-line changes of the code that pass when the changed script checks itself, six wording findings): the page gains the bases (the core holds 37% of the comparable new waters; waters with no evidence are 74% of the core's and 60% of the rest's, confirmed at 18.6% and 16.4%), the random points in the list's own sites in the short answer, a table of E1 by tier and region (the mix of tiers is 51% of E1's gap; the core is lower in 4 of 4 tiers), the five found waters for which the two directions of the carry disagree, and five definitions; the check builds the remaining sentences again, holds every row's kind of evidence against the published list's own columns, and tests the legend lines of the viewer script and every naming rule. That round was built by a subagent from a written list, verified by the full check and by my reading of every changed line of the page, and not reviewed a fourth time. The check now has 16 lines and 133 broken copies, 67 of them changes of the script's own code. The page lists every change under "Changed after the first run". E1-E5 stay reported as written; a last column reads them against the like-for-like floor, where E3 and E5 do not hold. A random point exactly 1 A from a list water counts as within 1 A.
- Why: no review found a wrong number, but the page said too little about what its rows share and gave counts without their base, and each time the check could not see a class of changed code: first the rows added after the first run, then the wording and a carry error of half an angstrom, then five sentences, labels and names no line built again. The reviews stop at three: the third found fewer and smaller gaps than the second, and each further round costs about two hours for a page whose numbers three recounts have left unchanged.
- Alternatives considered: rewriting E3 and E5 against the stronger floor (changes an expectation after its result, against L-22); dropping the matched-points floor (it is the 9SMI page's and ties the two pages together); replacing the script's states by the check's own carry (the page's counts would then no longer be the 9SMI page's).
- Source: assumption, unconfirmed
- Revisit if: the group wants the labels at 9SMI's position as the main ones, or reads the confirmed waters' links differently.

### D-54 · Next task after the map: the breaks of the membrane arm's network (2026-12-24)
- Decision: Q-24 (what next after T-20) had no answer at its deadline, 2026-12-24 00:57 UTC; option 1 is taken: where the network of titratable residues and waters of 7R44's membrane arm is in pieces, which breaks the better-resolved 9SMI closes with waters, and which of those the list's waters close (backlog 31). Task T-21.
- Why: it is the recommended option and the one nearest the project's aim (waters that could carry protons along the membrane arm); it reads only stored results and the two structures, and changes no model, list or earlier result.
- Alternatives considered: the softened-energy result into the report document (15 minutes, still open); a calibrated p (backlog 26).
- Source: auto-picked, no answer in 15 min
- Revisit if: the user picks another option or stops the loop.

### D-55 · T-21: what counts as a break and as closing it (2026-12-24)
- Decision: the network is the wire script's (side-chain N and O atoms of Asp Glu His Lys Arg Tyr and water oxygens, linked within 3.5 A). No residue list from the literature or the manuscript is typed in (D-51 stands). The target is defined without the list: pairs of 7R44's groups that 9SMI's own model connects through its waters. The list is then scored by how many of those targets its waters close when added together, beside the same number of random points with the same surroundings. A pilot that looks only at the two deposited models (no list water, no score) comes first; the expectations are written after the pilot and before any count of the list.
- Why: tested one at a time and added together, the list's waters link no more than like points (T-17, T-20), so a count of joins says little. Whether they close the breaks that a better structure closes is a question with a known answer for each break.
- Alternatives considered: a map of every break (234 groups in the core: not a short list); the manuscript's named hydration gaps (needs the owner's word, D-51).
- Source: assumption, unconfirmed
- Revisit if: the pilot shows that 9SMI's waters close too few breaks to score a list on (then the page reports that and stops).

### D-56 · T-21: the target, the measures and the rule, fixed after the pilot and before the list is counted (2026-12-24)
- Decision: (1) Reference set W9: 9SMI's waters carried into 7R44 by the pages' carry (the fit holds, 2.0 A of room from every non-water atom), more than 2.4 A from every deposited water of 7R44: 2,720 waters, 1,142 of them in a cavity of 7R44 (the 9SMI page's 9SMI-only waters). (2) A set of points is added together: each point links to the network's nodes and to the other points of the set within 3.5 A. (3) Target pair: two of 7R44's 234 core groups that lie in one group once W9 is added: 182 pairs among 96 groups. (4) Breaks closed by a set: 234 minus the groups left when the core groups are merged along the target pairs the set closes; W9 closes 68, its 1,142 cavity waters alone 33. All merges of a set: 234 minus the core groups left when the set is added. Precision: breaks closed / all merges. The count of breaks (merges) leads; pairs are given beside it, because one water can make or lose up to 27 pairs. (5) Control: random new cavity points with the region and the surroundings of the set's points, the same number, 20 fresh draws. (6) Verdict words by one function: above every draw, inside the draws' range, below every draw.
- Why: counted in 7R44's own frame the target keeps 7R44's side chains, so it asks what 9SMI's waters would do in 7R44. The pilot gave the control's level before the rule was fixed (L-22): 2,366 random points with the new waters' surroundings (the map page's 10 draws; the list's waters were not added) make 58.1 (54-64) merges, close 34.4 (31-38) of the 68 breaks and 27.9 (25-30) of the 33, precision 0.59 (0.56-0.67). So filling the cavities with that many points closes half of the breaks whichever points they are; a count of breaks closed is weak evidence and the page has to say so.
- Alternatives considered: pairs as the leading count (lumpy); 9SMI's own frame (mixes side-chain differences of the two states: 17 of 329 pairs); the 1.0 A rule for the same water (2,812 waters; the same 182 pairs and 68 breaks).
- Source: assumption, unconfirmed
- Revisit if: the review finds the control or the count unfair to the list or to the points.

### D-57 · Next task after the bridged breaks: a calibrated p, as a side comparison (2026-12-24)
- Decision: Q-25 (what next after T-21) had no answer at its deadline, 2026-12-24 09:49 UTC; option 1 is taken: measure how far the networks' p is from a probability, mend it by halving its log-odds, and show how the water list would change with the mended p (backlog 26). Task T-22. The final list, the networks and the stored model stay as they are (D-53).
- Why: the recommended option and the only P2 item left; it bears on how the group reads its own network's output (same output layer and loss), and it needs no retraining: the stored scores of every network are log-odds.
- Alternatives considered: an independent review of what the fix round added to the bridged-breaks page (backlog 31a); the softened-energy result into the report document (15 minutes, still open); done for now.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user picks another option or stops the loop.

### D-58 · T-22: what "calibrated" means here and how far the task goes (2026-12-24)
- Decision: (1) The mended p of one network is the sigmoid of half its stored margin (the margin is the log-odds of the output p). The mended p of the five-network ensemble is the mean of the five mended p, as the pipeline averages p now. (2) Side comparison only: the halved margins are written as new score files under a model tag of their own (outer and nested folds, all three sets of seeds), and the existing second stage and yardsticks run on them unchanged, with the refit seeds of the run they stand beside. No published file, list, network or stored model changes (D-53). (3) Whether halving is right is measured on the held-out structure's test points, which the networks never saw, and by the best single factor beside one half. The page says what the mended p is a probability of (a point of the training mix being labelled a water) and what it is not (the chance that a cavity grid point or a listed water is a real water). (4) No network is retrained with one sigmoid output.
- Why: the mechanism is known (T-15's review): training optimises a proper loss for half the log-odds, so halving is the theory's answer and needs no fitted number. Retraining would change the networks, against D-53, and would add seed noise to a comparison that can be made without any.
- Alternatives considered: retraining with one sigmoid output (other networks, seed noise); a factor fitted per network on its validation blocks (a fitted number where the theory gives one half; reported as a check, not used); averaging the five networks in log-odds (a second change mixed into the first; reported beside the main variant only if it costs one more second-stage run).
- Source: assumption, unconfirmed
- Revisit if: the best single factor on held-out points is far from one half, or the two raw outputs of the networks do not mirror each other; the user wants the final list switched to the mended p (an owner's decision, like G1).

### D-59 · T-22 after the pilot: the factor is not one half on held-out points; what the side lists use and what the page may say (2026-12-24)
- Decision: (1) The side lists keep the theory's factor: log-odds halved, three runs (D-58). (2) One more list is added for run 1 with the factor 0.65, the best single factor measured on the held-out test points (pooled, run 1: 0.6493; runs 2 and 3: 0.652 and 0.665). It is a sensitivity row and is labelled as fitted on those points' own labels. (3) The page does not call the halved p calibrated. It says what was measured: the output is over-confident in all 75 networks (best factor 0.55 to 0.82, never 1), halving removes most of it and over-corrects on the held-out test mix; the best factor depends on the mix of points (0.56 to 0.58 where a third of the empty points are near-misses, as in training; 0.65 to 0.68 where all are far from every water), and the average of five networks is less over-confident than one (0.70 to 0.76). (4) A measure of the side lists counts as moved only by the rule fixed in current.md before the lists exist.
- Why: D-58 said to revisit if the factor is far from one half. The pilot found the mechanism exact on made-up data (slope 2.01 and 1.88 against 1.01 and 0.94 for the two correct heads; best factor 0.50 and 0.52) and the real networks at 0.65 on held-out test points, with 19 of 75 between 0.4 and 0.6. I recounted the pooled factors and the ensemble's cross-entropies with my own code: the same.
- Alternatives considered: only the halved lists (leaves open whether the result depends on the factor); a factor fitted per structure without its own labels, from the nested folds (more machinery for a sensitivity row; one number fitted on 49,180 predictions cannot carry a structure's waters into its list); dropping the side lists and reporting the calibration alone (the question the option asked, how the list would change, would stay unanswered).
- Source: assumption, unconfirmed
- Revisit if: the halved lists and the 0.65 list disagree in the direction of a measure that moves.

### D-60 · Next task after the networks' p: a second independent review of the two newest pages' additions and self-checks (2026-12-24)
- Decision: Q-26 (what next after T-22) had no answer at its deadline, 2026-12-24 13:02 UTC; option 1 is taken: one fresh reviewer per page (the networks' p; the bridged breaks) for what the fix rounds added after the first reviews and for the self-checks, then one fix round. Task T-23. No list, network or stored model changes.
- Why: the recommended option. Both pages say their fix-round additions and self-checks were not reviewed; every first review in this project changed wording or found check lines that could not fail (T-22: four such lines after 51 of 51 broken copies were caught), so unreviewed additions are likely to hold the same kind of fault.
- Alternatives considered: the softened-energy result into the report document (15 minutes; still open, backlog 31 h); networks trained with a matching loss as a side run (half a day of training); done for now.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user picks another option or stops the loop.

### D-61 · Next task after the second review: read the source of the Keras version the group's stored model records (2026-12-24)
- Decision: Q-27 (what next after T-23) had no answer at its deadline, 2026-12-24 20:11 UTC; option 1 is taken: read the source of Keras 2.10.0, the version the stored group model records, and say on the networks' p page and in the note for the group how that version applies binary cross-entropy to a softmax output. Task T-24. No list, network or stored model changes.
- Why: the recommended option. It is the one limit the page still names on the note for the group: the pairing was measured with the installed Keras 3.16 and read from the stored file's record, and the page says that how version 2.10.0 applies the pair is not known. Whether to pass the note on stays the owner's call; this decides only what the note may say.
- Alternatives considered: the softened-energy result into the report document (15 minutes; still open, backlog 31 h); networks trained with a matching loss as a side run (half a day of training; backlog 31 f); done for now.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user picks another option or stops the loop.

### D-62 · Line 46 of the networks' p self-check: one named exemption for the bridged-breaks page's own fix round (2026-12-24)
- Decision: Q-28 had no answer at its deadline, 2026-12-24 20:38 UTC; option 1 is taken. The line stays as strict as it is for every path and gets one named exemption: bridges.json, bridges.md and bridges.py are allowed only when every commit that touched them since 57351e2 is b227168 (the bridged-breaks page's own fix round). The line's text and the page say so; the reason (this page reads none of them) is tested from the scripts' imports and paths; broken copies for a fourth file, a second commit, another hash.
- Why: the line is meant to show that the work on the networks' p did not touch earlier results or the scripts its measures are made with. It cannot tell that work from a later task on another page, so it went red at b227168 although no input of this page changed. A failing line left standing would hide a real failure of the same line later.
- Alternatives considered: leave the line failing and say so on the page and in the README (the check then never passes again at HEAD); narrow the rule to the files the page reads (guards fewer files than now).
- Source: auto-picked, no answer in 15 min
- Revisit if: the user prefers the line left as it was; or another page's later round changes a file this line guards (then the same question comes up again, and a rule by dependency may be the better one).

### D-63 · Next task after the Keras 2.10.0 round: the softened-energy experiment into the report document (2026-12-25)
- Decision: Q-29 (what next after T-24) had no answer at its deadline, 2026-12-25 00:45 UTC; option 1 is taken: the softened-energy experiment (hide or cap the Dowser-energy input; README section and results_cionly/energy_soft) gets its section in the report document (backlog 31 h). No number is counted again and no file of the repository changes but the records.
- Why: the report document had no section on an experiment the user asked for and decided on (D-53); it is the cheapest open item (15 minutes) and the loop can do it alone.
- Alternatives considered: why the stored model's last layer is so exact a mirror image (backlog 31 k, 1-2 h); networks trained with a matching loss as a side run (31 f, half a day); done for now.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user picks another option or stops the loop.

### D-64 · Next task after the report section: why the stored model's last layer is so exact a mirror image (2026-12-25)
- Decision: Q-30 (what next after T-25) had no answer at its deadline, 2026-12-25 01:04 UTC; option 1 is taken: fresh networks of the stored model's shape are trained under Keras 2.10.0 and the sums of the pairs of last-layer weights are followed against the number of training steps (backlog 31 k). The rule is in current.md and is committed before any of its runs. No change to the final list, the networks, the stored model or any earlier result.
- Why: the note for the group says of this point only that the reason is not known; a test needs nothing but the group's published arrays and the Keras 2.10.0 environment that T-24 made.
- Alternatives considered: networks trained with a matching loss as a side run (31 f, half a day); the bridged-breaks check's git lines looked at for the renamed-file hole (31 l, 20 min); done for now.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user picks another option or stops the loop.

### D-65 · After the review of the mirror-image test: the rule stays, two extra arms and a qualification stand beside it (2026-12-25)
- Decision: the committed rule (bdc73fe), its counts and its sentence are not changed. Two arms are added to the record as a described extra outside the rule: the first pairing at the rate 0.00001 from the first step, and arm A's schedule with unscaled inputs. The page says that their outcome was known from the reviewer's runs before they were run for the record. Wherever the rule's sentence stands, one code-built qualification stands beside it: the steps were at a rate of 0.0005 with scaled inputs, from how many steps on every seed passes, and what the two extra arms give.
- Why: the review showed that the same number of steps at the stored rate is not enough (confirmed by my own runs), so the sentence alone would be read as more than the test shows. Changing the rule after the results would not be honest; leaving the sentence unqualified would mislead the group's reader.
- Alternatives considered: wording only, without the extra arms in the record (the page could then only say that no such arm was run); a second rule committed for the extra arms (their outcome was already known, so it would not be a test).
- Source: assumption, unconfirmed
- Revisit if: the user wants the extra arms left out, or wants them run under a new rule with other seeds.

### D-66 · Next task after the mirror-image test: the two choices made on all five structures, made again per held-out structure (2026-12-25)
- Decision: Q-31 (what next after T-26) had no answer at its deadline, 2026-12-25 10:51 UTC; option 1 is taken: backlog 9, first half. Task T-27. No list, network or stored model changes.
- Why: the recommended option. It concerns the number quoted everywhere (71.2% of deposited internal waters found), where the README's Limits say that two choices used all five structures and that the gains are "somewhat optimistic for that reason" without a size.
- Alternatives considered: more full retrainings for the noise level (backlog 24; bears on the open decision G1); the pipeline's networks trained with a matching loss (backlog 31 f); done for now.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user picks another option or stops the loop.

### D-67 · T-27 is done from the stored results; no retraining and no new page (2026-12-25)
- Decision: both choices are made again for each held-out structure from the other four structures' stored results (results_cionly/cionly.json, same number placed), by the two rules as written on 2026-12-17, with every reasonable reading of "at least four of five structures" for four structures and of "ties". The result goes into the README's Limits and the report document, recounted by an independent reader. The strict repeat (selection from networks that never saw the held-out structure: about 150 networks for three label variants on the ten pairs, 50 for a second stage nested one level deeper, and a second stage on v3) is not run.
- Why: the pilot (no training) shows the second-stage target comes out the same for all five, and the label variant either the same (the rule read as it was applied) or v3 in four folds (a stricter reading), which moves the first stage by 8 deposited waters of 4,050. A retraining of 200 networks would test an effect whose size the pilot already bounds at the first stage. A new script or results folder would also turn line 46 of the networks' p self-check red (it lets no file under scripts/ or any results folder but that page's own change, D-62); changing that line is the owner's decision and is raised, not made.
- Alternatives considered: the strict repeat now (half a day, and it needs the decision on line 46); a page of its own with a self-check (needs the same decision); a folder outside the paths line 46 watches (keeps the check green by where files are put, which the owner should choose, not the loop).
- Source: assumption, unconfirmed
- Revisit if: the user wants the strict repeat, or a page with a self-check for this result.

### D-68 · T-27 after the independent recount: the label choice is reported as not settled; the final labels stay v2 (2026-12-25)
- Decision: the README and the report say that the second-stage target holds when chosen without the tested structure, and that the label variant is not settled: the rule as written (highest variant that passes) gives v3 on all five and for every structure; the tie reading that gave v2 was applied when the results were in (D-32); with it, one of three stored runs of the v2 first stage gives v2 and two give v3. The final labels, list, networks and stored model stay as they are (v2), as the user chose on D-53.
- Why: the reviewer's findings were confirmed by my own count (scratchpad t27/confirm.py): runs 4,107 / 4,063 / 4,091 against v3's 4,143; gains +1.44 / +0.93 / +1.25 points; fold by fold v3 in three of five for the two further runs. v3 in place of v2 moves the first stage by -16 to +18 deposited and -7 to +41 map waters; no second stage exists on v3 labels. A choice the data cannot make is reported as open, and a switch of the final labels is not the loop's to make.
- Alternatives considered: keep the first wording ("under the rule as applied, the reported numbers are what choosing without the tested structure gives"; rejected: true for one run of three and for a reading made after the results); switch the final labels to v3 (the user's call; it needs a second stage on v3 and gives up "new water on a density peak" as a test the labels did not shape).
- Source: assumption, unconfirmed (one fix round after the independent recount; the corrected text was not reviewed again)
- Revisit if: the user wants v3 as the final labels, or the strict repeat (backlog 9).

### D-69 · Next task: whatever improves the net the most; the first lever is the position of a placed water (2026-12-30)
- Decision: T-28. The user answered Q-32 with a new direction: "Keep going ... whatever improves the net the most", every architecture change and test reported in the /simple style, only the affected tests run. "Improves" is read as: more deposited internal waters and map waters found on structures the models never saw, at the same number of placed waters, with the share of new waters on a density peak of the held-out map as the independent check. The first lever is a position step after placement, because that is where the loss is.
- Why: counted from the stored final list (scratchpad t28/loss.py, no training): of 4,050 deposited internal waters 2,883 are found; of the 1,167 missed, 1,036 have a p >= 0.5 point within 1 A and a placed water 1 to 2.4 A away (median 1.32 A), 81 have no p >= 0.5 point, 36 are placed after the cut, 14 are never placed, 0 lack a candidate. A better first stage can gain 2 points at most; a perfect position step 25.6.
- Alternatives considered: a larger or different first-stage network (ceiling 81 waters); more training structures (not measured; needs new data); the strict repeat of T-27 (does not improve the net).
- Source: stated by user (the direction); assumption, unconfirmed (the reading of "improves" and the choice of the first lever)
- Revisit if: the user means another measure, or wants a different part of the net changed first.

### D-70 · The networks' p self-check is left as it is when T-28 adds files (2026-12-30)
- Decision: no question is asked and line 46 of scripts/calibration.py check is not changed. From the first commit that adds a script or a results file for T-28, that line reports the later files and the check fails on it; the README says so and names the last commit at which the full check passed (d497289; records-only commits after it). Pinning the line to that page's own period stays the owner's choice.
- Why: the line does what it was written to do; leaving it changes no check and costs no machine time, while pinning it needs the page's full check again (about 2 h on a machine T-28 needs). A 15-minute question for a default that changes nothing is noise for a user who asked for short reports.
- Alternatives considered: pin the line to 57351e2..af35317 now (the cleaner end state; a change to a check, so the owner's call); keep T-28's files out of the paths the line watches (dodging the check; rejected).
- Source: assumption, unconfirmed
- Revisit if: the user wants the check green at the head of the branch.

### D-71 · The position step goes into predict.py as an option that is off by default (2026-12-30)
- Decision: `predict.py --recentre` runs the step of recentre.py with one fixed setting (R 1.5 A, weight q x p: the best on all five structures; recentre.py stops if its results say otherwise) and writes the moved positions beside the grid ones (three CSV columns, `moved`, a second PDB file). Without the option every output file is byte for byte what it was. The final list, the stored model and the pages built on the list are not changed.
- Why: the user asked for whatever improves the net the most and to keep going; the step is the gain of T-28 (+3.7 points of deposited, +3.0 of map waters, three runs) and a gain nobody can run on a new structure is no change to the net. Off by default keeps every stored result and the model's self-test as they are, so nothing needs the owner's word.
- Alternatives considered: on by default (changes the tool's output and the pages that quote it: the owner's call, with the final list); leave it a side page only (the gain stays unusable); a module of its own for the step (more files for the same code; predict.py imports recentre.py only when the option is given, and that adds no library).
- Source: assumption, unconfirmed
- Revisit if: the owner makes the re-centred list the final list (then the option becomes the default and the pages are rebuilt), or wants the tool left untouched.

### D-72 · After the review: the step's gain is reported as a range, the yardstick is no ceiling, the first look is said (2026-12-30)
- Decision: (1) the README's bullet gives the gain over three runs (2.8 to 3.7 points of deposited, 2.3 to 3.0 of map waters) and names the reported run as the largest; (2) the comparison of experimental models is counted like for like (of the waters with a partner within 2.4 A, those within 1 A) and is called no ceiling: the same enzyme solved twice agrees on 96.7%, 7R44's list on 85.9% after the step, so "position has room left" replaces "two experimental models agree less often than the list"; (3) the README says that the nine settings were tried on all five structures before the rule and that the best there is the one the nested choice picks; (4) the size of the change is given without the 1 A cut and "no new site is found" is on the page's first lines; (5) the learned distance "carries some signal but adds nothing to the centre".
- Why: one independent review of ed34597 recounted every number (all equal) and found the wording overstated; each point was counted again by the page's own script before the text was changed (the counts agree with the reviewer's to the water).
- Alternatives considered: keep the pooled 68.4% as the yardstick with a caveat (it reads as a ceiling whatever the caveat says, and the final list is already above it); drop the section (the same-enzyme number is the useful one and belongs on the page).
- Source: assumption, unconfirmed
- Revisit if: a second review of the corrected text finds more, or the owner wants the one-run headline back.

### D-73 · Next task after T-28: crowded sites (2026-12-30)
- Decision: T-29 works on the waters still missed because two placed waters crowd one site: the placement is changed so that a water is moved to the centre of its scored region before the points around it are closed, instead of after the whole list is placed. Stored arrays only, a rule fixed before results, a side list; the final list and the stored model stay as they are.
- Why: Q-34 offered it as the recommended option (the largest class of the misses left: 527 of 1,017 counted in t29/diag.py; a single water at the pair's midpoint would be within 1 A of the site in 316); the loop can do it alone and nothing in it is irreversible.
- Alternatives considered: the re-centred list as the final list (owner's decision, not auto-picked); more Complex I training structures (about 1 point each, needs the owner's word on data scope); done for now.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user picks another option; then the work on T-29 stops where it is and goes to the backlog.

### D-74 · T-29: the placement that centres while it places is not kept; the sorting of the misses is a page of its own (2026-12-30)
- Decision: variants A and C of T-29 are not kept (the rule of 168caa2: nested A +15, +20, +13 and C -22, +12, -22 waters of both sets in three runs, 88 needed). The final list, the position step and the stored model are unchanged. Variant B was not run (no rule for joining pairs came out of the counts; joining by distance loses about nine pairs for each that gains), and the random-join control was not run (it guards a gain; there is none). The result and the sorting of the misses are in scripts/misses.py and results_cionly/misses/, not on the page of T-28.
- Why: the rule was fixed before the counts and none of ten settings comes near it; the class the variant was built for is unchanged under it (527 and 531 misses with two or more placed waters around the site). A page of its own leaves the reviewed page of T-28 untouched.
- Alternatives considered: adding a section to recentre.md (touches reviewed text and its 18-line check); running the control and variant B anyway (nothing for either to test without a rule or a gain); a learned rule on the pair's scores (open, backlog 33).
- Source: assumption, unconfirmed (outcome of the rule committed before the results)
- Revisit if: a rule that reads the scores of a pair is tried, or the placement is changed for another reason.

### D-75 · Next task after T-29: water next to water (2026-12-30)
- Decision: T-30 gives the second stage what the first pass placed around each point (a first-pass list by p alone, built with the same nesting as the stored pipeline) and places again. The first stage is retrained with waters among its atoms only if that cheap test moves the class it is built for. Stored arrays, a rule fixed before results, a side list; the final list and the stored model stay as they are.
- Why: Q-35 offered it as the recommended option. Waters with no N or O atom of the model within 3.5 A are found 27-29% of the time (deposited, 216) and 14-15% (map, 892) against 77% and 48% for the rest; they hold 153 of 1,017 deposited and 761 of 2,982 map misses; the second stage sees nothing beyond 2.4 A of a point. The loop can do it alone and nothing in it is irreversible.
- Alternatives considered: a learned rule for joining straddling pairs (backlog 33b); the position step as the final list (owner's decision, not auto-picked); done for now.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user picks another option; then T-30 stops where it is and goes to the backlog.

### D-76 · T-30: the bundle of neighbouring-water inputs is not kept in the second stage (2026-12-30)
- Decision: the second stage keeps its stored inputs. The eleven inputs about the first-pass waters and the N and O atoms around a point are not added. The first-stage retrain with first-pass waters in its descriptor (V2) and the two protein inputs alone (C3) are not run. Script, page and fits stay as a side page (`scripts/neighbours.py`, `results_cionly/neighbours/`). The final list and the stored model are unchanged.
- Why: by the rule committed at 807793d before any count. Deposited plus map waters found: -30, -23, -56 as placed and -14, -27, -45 after the step in the three runs (rule: +88). The same inputs shuffled: +43, -29, -38 and +20, -34, -22. The class it was built for: +4, +3, +1 as placed (gate for V2: 30). An independent review recounted every count; none differed. Within 0.5 A the new list finds fewer waters in every run; the largest gain at any radius is +59.
- Alternatives considered: running V2 anyway (it is a different test, of the networks' inputs; the gate was my own rule and is kept as written; it stays open in backlog 33); taking the eleven inputs apart (a new experiment after a negative result on the bundle: not started without the user's choice).
- Source: assumption, unconfirmed (the outcome of the rule of D-75's task, itself auto-picked)
- Revisit if: the first pass is made from the final list (a second stage nested in a second stage), or the user asks for V2 or for the inputs one by one.

### D-77 · Next task after T-30: more Complex I structures in training, as a side test (2026-12-30)
- Decision: T-31 adds further Complex I structures from the PDB to the training of the networks and counts the result on the same five structures by the rule of T-28 to T-30. The final list, the stored model and the stored training sets stay as they are; taking the result into the final model is the owner's decision.
- Why: Q-36 offered it as the recommended option. Inputs, placement, a second stage with neighbours and more seeds have each been tried without a gain; the one curve that still rises is the number of training structures (a first pass from networks trained on four structures against three: +40, +44, +31 deposited waters). 28 further Complex I entries at 2.6 A or better with 500 or more waters are public. It needs public structure files and the project's own code only.
- Alternatives considered: a learned rule for joining straddling pairs (backlog 33b); the re-centred list as the final list (owner's decision, not auto-picked); done for now.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user picks another option, or says that structures outside the five may not enter training even in a side test; then T-31 stops where it is and goes to the backlog.

### D-78 · T-31: more Complex I structures in training is not kept (2026-12-30)
- Decision: the networks trained on 29 further Complex I structures stay a side result. The final list, the networks and the stored model are unchanged.
- Why: the first pass gains (+154, +210, +171 deposited plus map waters in the three runs; gate 88) but the full list does not pass the rule in any run (+36, +55, +8 as placed; 0, +64, +17 after the step; +88 needed). The 8 structures of other species alone gain +61 in the first pass (gate not passed). The control with shuffled labels loses 1,725.
- Alternatives considered: giving the second stage the extras too (needs their whole cavity grids, about 5 hours of features; backlog 34); cleaned labels for the extras; both not built.
- Source: assumption, unconfirmed (the rule was fixed before the count, commit 337f592; adopting such networks would be the owner's decision in any case)
- Revisit if: the second stage is trained with the extras and the list then passes the rule.

### D-79 · Quick pilots first; the full process only for an idea that passes (2026-12-30)
- Decision: from T-31's close on, each idea gets one quick run on the reported run's stored data or seeds, counted by the same rule. Repeat runs, the self-check with broken copies, the independent review and the write-up (page, README, report document) are done only for an idea whose pilot passes. A pilot that fails gets one line in the records and the README is left alone. No 15-minute question between pilots: the user's standing request ("whatever improves the net the most") picks the next one; the user is told which in one line.
- Why: the user, 2026-12-30: "It's been 9 hours and only two tests have been done?". T-30 and T-31 each had their answer within one to two hours; the rest went to three repeat runs, a review, a fix round and a full write-up of results that were not kept, and to waiting on question deadlines.
- Alternatives considered: the full process on every test (what was done); asking the user to choose between the two (they were told the change and that they can ask for the full process back).
- Source: stated by user (2026-12-30: "Yes drop full process", after being told the change)
- Revisit if: the user asks for the full process back. What is done when a pilot passes is not settled by that answer: the result is reported as one run, and the user is asked before any long confirmation.

### D-80 · Keep piloting; the mix of pipelines is not built out or adopted (2026-12-30) · superseded by D-81
- Decision: After the mix of pipelines passed the rule (+133 and +140 on two runs for four members; +183 on one run for five), keep running quick pilots. No candidate list files, page or confirmation run are built, and the final list and stored model stay as they are.
- Why: The user asked for quick pilots and no full process (D-79); using a mix as the final list brings in the boosted first stage (G1) and structures outside the five, both the owner's decisions.
- Alternatives considered: build the mix of five as a full candidate list (about 1.5 hours); stop.
- Source: auto-picked, no answer in 15 min
- Revisit if: the user answers Q-32a, or asks for a list to hand to the group.

### D-81 · The mix of five is built as a candidate list; it is not the final list (2026-12-30)
- Decision: `scripts/mix.py` makes one list from five pipelines with list files, a page, a self-check and one independent recount. The final list, the stored model and `predict.py` are unchanged. Two runs, no third; no runnable mix for a new structure; no report-document entry.
- Why: The user asked for it ("Build the five model list properly for now then report back once done"). Using it as the final list brings in structures outside the five (three members) and the boosted first stage, which are the owner's decisions.
- Alternatives considered: the 5-hour pilot of a second stage trained with the extras (offered, not chosen for now); keep piloting (D-80).
- Source: stated by user
- Revisit if: the owner decides on structures outside the five, or wants the mix run on a new structure.

### D-82 · A second stage trained with the extra structures is not kept (2026-12-31)
- Decision: The long pilot ran once (T-34). With all 29 extras in the second stage's training the list gains +41 as placed and +20 after the position step (bar +88); as a member of the mix of five it changes nothing beyond the noise. Not kept; no repeat run, no page, no report-document entry.
- Why: The user chose the test ("let's do the five hour test"). The result is inside what other refit seeds give (about +-40), and the map waters do not rise.
- Alternatives considered: a second run with other seeds (a pass would have needed it; a fail does not); relabelling the extras with carried waters as the five are (not tried: no sign in the three readings that more or better rows help).
- Source: recommended and approved (the user chose the test; the fail follows the rule fixed before it, D-79)
- Revisit if: extras with labels of the five's kind (waters carried between structures) are wanted, or the owner allows outside structures and a larger set of high-resolution ones exists.

### D-83 · The stored mix has a smaller tree member; it stays a candidate (2026-12-31)
- Decision: `model_mix/` stores the mix of five with nothing held out (T-35). Its tree member has 40 trees a seed with 10 points a leaf, not mix.py's 200 and 3. `model/` and `predict.py` are unchanged; the mix is run by `predict_mix.py` and is not the final list.
- Why: The user asked for a runnable mix ("Make mix runnable"). mix.py's tree member would take about 100 MB as arrays, beside a 118 MB repository. The small one was the first setting tried and was counted once, leave-one-out: the mix with it +174 as placed and +119 after the step, mix.py's +183 and +125, noise about 40; it passes the rule both ways.
- Alternatives considered: storing the full forest (too large); the scikit-learn models as pickle files (needs the same library version, and a pickle runs code when read); dropping the tree member (the mix without it: +133 and +90, the largest loss of any member).
- Source: assumption, unconfirmed (the size limit and the setting are mine; the request was the user's)
- Revisit if: the owner takes the mix as the final list (then the stored mix needs a count on a structure of an unseen lineage, and a second look at the tree member's size), or repository size stops mattering.

