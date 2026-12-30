# Current task
Task: T-30
Status: building
Request: (auto-picked next step, D-75) water next to water: give the stages the placed waters around a point and place in two passes
## Brief
- Outcome: more of the waters that bond to water are found, without losing elsewhere, at the same number of placed waters. A side list; nothing stored is replaced.
- The failure this is built to remove (T-29, reported run): waters with no N or O atom of the model within 3.5 A (and no atom within 2.4 A). Deposited internal: 216, of which 171 have a p >= 0.5 point within 1 A, 51 found by the final list (63 after the position step). Map waters: 892, 476 with a p >= 0.5 point within 1 A, 114 found (131 after the step). If this class were found as often among its scored sites as the rest is, that would be about +80 deposited and +150 map waters; that is the most the cheap test can reach, and it is above the rule's 88 only if most of it comes.
- Why the second stage: its inputs describe the scores within 2.4 A of a point and nothing farther. A hydrogen-bonded water sits 2.6 to 3.2 A away.
- Variant V1 (second stage with the placed waters around the point), nested as the stored pipeline is:
  - first pass of a structure = its p >= 0.5 points placed by p alone, 2.4 A apart, from scores of networks that did not see it (the held-out structure: the stored scores; a training structure: the stored scores of networks that saw neither it nor the held-out one). No second stage is in the first pass, so nothing new has to be nested.
  - new inputs of a p >= 0.5 point, all from the first pass and the model's atoms: distance to the nearest and second nearest first-pass water and their p; first-pass waters 2.4 to 3.5 A away (count, highest p, count of those with an N or O atom within 3.5 A); the same count and highest p for 3.5 to 5.0 A; the point's distance to the nearest N or O atom and the number within 3.5 A. Twelve inputs.
  - second pass = the stored second stage's fit (same code, seeds, target, settings) on the stored inputs plus these, then the list in the order q x p, 2.4 A apart.
- Controls, named now: (C1) the same code without the new inputs must give the stored q and list back exactly (a check of the code); (C2) the new inputs shuffled across the rows of each structure (same columns, no information): its change against the baseline is the level of "more columns, another fit"; (C3) only the two protein inputs of the point (nearest N or O atom, number within 3.5 A): what knowing the class alone gives. C3 is run only if V1 is kept or moves the class.
- Variant V2 (first stage retrained with first-pass waters among the atoms of its descriptor) is run only if V1 raises the class's found count (deposited plus map, without the step) by 30 or more in the reported run. The three stored runs differ by 7 there.
- Rule, written before any count of V1: at the same number of placed waters per structure (2,706 / 2,730 / 2,516 / 2,638 / 2,733), against the stored list of the same run: deposited plus map waters found rise by at least 1 point of both sets together (88 waters); at least four of five structures rise; deposited waters found do not fall by more than 1 point; map waters found do not fall; the share of new waters on a density peak does not fall by more than 1 point. The rule is applied twice, to the lists as placed and to both lists after the position step with its one fixed setting (R 1.5 A, q x p); V1 is kept only if it passes both in the reported run. The other two runs are reported, and "in all three runs" is said only if so. V1 has no setting to choose, so nothing is chosen on the tested structure.
- First table of the result (L-29): the class's found count before and after, deposited and map, each run. Then the headline.
- By chance: three runs of one pipeline differ by up to 26 deposited and 29 map waters; C2 gives the level of a refit with twelve more columns.
- Also reported, outside the rule and named now: the waters gained and lost at 1 A; the counts at match radii 0.5 to 1.5 A; the class with an N or O atom near, before and after (it must not pay for the other); 7R44's new waters against 9SMI.
- Tradeoff: the first pass by p alone is weaker than the final list (64% against 71% of deposited waters), so the context is noisier than it could be; a first pass from the final list would need a second stage inside a second stage.
- Limits known now: the thresholds of the new inputs (2.4, 3.5, 5.0 A) are set by hand from hydrogen-bond distances and are not tuned; 3.5 A is the cut the class was defined with in T-29, on these five structures.
- Success criteria: the rule above; C1 exact; a self-check with broken copies; one independent review on a tree not edited meanwhile (L-28); sentences written from the numbers (L-29).
## Graph
- N1 · plan · the class, the variant, the controls, the rule · after: none · done · handoff: this brief (numbers of T-29's page, no new count)
- N2 · explore · V1 and C2 on the reported run, then the other two runs; C1 on every fold · after: N1 · pending · handoff:
- N3 · gate (own rule) · V2 only if V1 moves the class by 30 or more · after: N2 · pending · handoff:
- N4 · build · the kept variant as a script, a page and a side list, or the negative result on a page · after: N2, N3 · pending · handoff:
- N5 · verify · self-check with broken copies; one independent review on a still tree · after: N4 · pending · handoff:
- N6 · build · write-up: README, report document, records · after: N5 · pending · handoff:
## Progress
- 2026-12-30 07:45 UTC · Q-35 not answered by its deadline; option 1 taken (D-75).
- 2026-12-30 07:46-07:58 UTC · N1: the stored second stage read (ci_only.stage2_data, stage2_fit, position.field: nothing beyond 2.4 A); brief and rule written before any count of V1.
## Observations
## Pending question
## Handoff
