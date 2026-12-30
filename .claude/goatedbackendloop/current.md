# Current task
Task: T-29
Status: building
Request: (auto-picked next step, D-73) crowded sites: place the waters of one scored region together instead of one by one
## Brief
- Outcome: more of the deposited and map waters found at the same number of placed waters, by removing the case where two placed waters stand either side of one site. A side list beside the final list and the list of T-28; nothing stored is replaced.
- Where the misses are (t29/diag.py, reported run, after the step of T-28, counted before the rule; it uses the deposited waters to sort the misses and fits nothing): of 1,017 deposited internal waters missed, 527 have two placed waters within 2.4 A of the site (408 with neither of the two on a deposited water; 105 with one; 14 with both), 355 have one free placed water 1 to 2.4 A away, 38 have one placed water that is on another deposited water, 97 have none within 2.4 A. In 316 of the 408 the midpoint of the two placed waters is within 1 A of the site: one water where two were placed would find it. Upper bound for this task: about 316 waters (7.8 points of deposited waters), less what the freed places fail to find.
- Why two waters straddle a site: the placement takes the best point of a region, closes the points within 2.4 A of that point, and places the next water on what is left of the region. When the first point is at the region's edge, the far edge stays open. The step of T-28 then cannot move either water to the middle because the other is in the way.
- Variants, all read the candidate points, the scores and the atoms, no water and no map:
  - (A) place, centre, close: waters are taken in the same order (q x p, best first). Each new water is moved at once to the centre of the p >= 0.5 points within R of it (weights q x p), inside the limits of T-28 (2.4 A from every heavy atom and from every water placed before; else 3/4, 1/2, 1/4 of the move; else it stays). Then the points within r of the moved water are closed. Settings: R 1.0 or 1.5 A; r 2.4 or 2.8 A; the centre over all p >= 0.5 points or only over those still open. Eight settings.
  - (C) the plain placement with a wider spacing (2.6 or 2.8 A), then the step of T-28 (R 1.5 A, q x p). Two settings. Known direction: at grid points 2.8 A was worse than 2.4 A in the earlier X-ray work; it is here to tell the spacing from the centring.
  - (B) only if (A) fails and the diagnostics say why: joining a pair after placement by a rule on the region's shape. Not run otherwise.
- Baseline: the list after the step of T-28 (nested setting), per run. The final list without the step is shown beside it.
- Rule, written before any count of a variant against waters or maps: a structure's setting is the one with the most deposited plus map waters found on the other four (ties to the earlier setting in the order above). A variant is kept only if, at the same number of placed waters per structure (2,706 / 2,730 / 2,516 / 2,638 / 2,733), against the baseline: deposited plus map waters found rise by at least 1 point of both sets together (88 waters); at least four of five structures rise; deposited waters found do not fall by more than 1 point; map waters found do not fall; the share of new waters on a density peak does not fall by more than 1 point. Reported run decides; the other two stored runs are reported and "kept in all three" is said only if it is so. Among kept variants the highest; within 1 point the one with less machinery ((C) before (A)). If a variant's list of a structure is shorter than its number, both lists are counted at the shorter length there and the page says so.
- By chance: three runs of one pipeline differ by up to 26 deposited and 29 map waters; the nine settings of T-28 spread over 137 waters. The rule's 88 waters is above the first and inside the second, so a kept variant must also hold with one fixed setting on all five (reported, not part of the rule).
- Controls, named now: (1) random join: from the baseline list as many waters are taken out as (A) leaves out among those that have another placed water within 3 A, chosen at random among such waters, and the places are filled from the next ranks; three draws. It guards against "any thinning of crowded regions helps". (2) (A) with the centre step switched off (R = 0) at r 2.4 A must give the final list back exactly: a check of the code, not a result.
- Also reported, outside the rule and named now: the counts at match radii 0.5 to 1.5 A, the waters gained and lost at 1 A, the median distance from a deposited water to its placed water, the new waters of 7R44's list against 9SMI (expected not to fall), and, if a variant is kept, the stored model's lists of 7Z7V and 9SMI (expected to rise; if they fall the page says so first).
- Tradeoff: a region that truly holds two waters closer than the closing radius loses one of them; 411 deposited internal waters have another deposited water within 2.4 A.
- Success criteria: the rule above; a self-check with broken copies; one independent review that reads a tree I do not edit meanwhile (observation of T-28); sentences of the page checked against the numbers by the script (L-27).
## Graph
- N1 · plan · where the misses left by T-28 are; variants; rule · after: none · done · handoff: scratchpad t29/diag.py (copy as seen before the rule: diag.seen_before_rule.py); this brief
- N2 · explore · (A) eight settings, (C) two, nested; controls; three runs · after: N1 · pending · handoff:
- N3 · build · the kept variant in scripts and a results page, or the negative result on the page of T-28 · after: N2 · pending · handoff:
- N4 · verify · self-check with broken copies; one independent review on a tree that is not edited meanwhile · after: N3 · pending · handoff:
- N5 · build · write-up: README, report document, records · after: N4 · pending · handoff:
## Progress
- 2026-12-30 05:51 UTC · Q-34 not answered by its deadline; option 1 taken (D-73).
- 2026-12-30 05:52-06:00 UTC · N1: diagnostic from stored arrays (527 crowded of 1,017 misses; 316 with the pair's midpoint within 1 A); brief and rule written before any variant is counted.
## Observations
## Pending question
## Handoff
