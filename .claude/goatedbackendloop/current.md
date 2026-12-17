# Current task
Task: T-12
Status: blocked
Request: Benchmark a published deep water predictor (HydraProt) on the five Complex I structures with the project's tally (auto-picked next step, D-28).
## Brief
- Outcome: results_benchmark/ with HydraProt's waters for the five Complex I structures tallied by the project's rules, beside the published pipeline, the reference pipeline and the second stage; one table, one figure, a short reading of whether a larger architecture beats the second stage.
- Approach:
  - HydraProt as published: its code and pretrained weights (public repository, commit 20fa6c0), default settings, CPU; an own runner calls its functions (weights loaded without pickle code execution; its predict.py is not run). Input: the deposited structure with waters removed; it reads C, N, O and S atoms of protein and hetero groups.
  - Gate (L-16, run first): on structures of HydraProt's own test list its recall and precision have to be near the published values, or the runner is wrong.
  - Same region for both methods (L-06): HydraProt predicts everywhere, our pipelines only on the internal cavity grid. A HydraProt water counts when a cavity grid point lies within 0.45 A (the rule already used for carried waters). Recovered = internal reference water with such a water within 1 A; false = such a water with no reference water within 1 A. Sensitivity row: recovery from all of its waters.
  - Its score threshold (final cap) is varied to give a curve; comparisons at the same false count, per structure, against deposited waters and the waters of all five.
  - Second test: X-ray proteins of our set that are in none of HydraProt's lists (about 216 of 265), with the caveat that its training set may hold relatives of them; ours are split by protein at 30% identity.
- Pilot (N2, before building, L-01): gate on its test structures; time and memory for one Complex I structure.
- Tradeoff: HydraProt was trained on X-ray structures and to predict every water, surface included; the benchmark asks about buried waters in cryo-EM models only. Its positions are free, ours sit on a 0.5 A grid.
- Success criteria:
  1. the gate: HydraProt's recall on its own test structures within a few points of the published value, printed side by side
  2. the table gives counts and denominators under both water sets, the same-false gain per structure and the number of structures that agree (reading rule of D-27)
  3. the region rule is the same for both methods, and the row without it is shown
  4. self-check with a second route and broken copies (L-16); pre-review pass (L-12); independent review before README and report document (L-10)
## Graph
- N1 · plan · this brief · after: none · done · handoff: brief above
- N2 · explore · pilot: install, gate on HydraProt's own test structures, one Complex I structure timed · after: N1 · pending · handoff: code and weights cloned, PyTorch installed, runner written (scripts/hydraprot_run.py); the first run of HydraProt's code was not permitted in this session without the user, so nothing of HydraProt has been executed
- N2b · gate · the user's go-ahead to run HydraProt's downloaded code here (cannot be auto-approved) · after: N1 · pending · handoff:
- N3 · build · scripts/benchmark.py (tally / selftest; figure and check still to add); results_benchmark · after: N2 · running · handoff: tally and comparison written and tested without HydraProt: the reference pipeline written out as an outside predictor gives the numbers of rescore.json (tallies under both water sets, gain over the energy baseline pooled and per structure, gain against itself 0); two broken copies caught
- N4 · verify · self-check with broken copies, independent subagent, one fix cycle · after: N3 · pending · handoff:
- N5 · merge · README section, report document (after N4), records, push · after: N4 · pending · handoff:
## Progress
- 2026-12-17 02:28 UTC · Q-13 auto-picked (no answer by 02:28), D-28
- 2026-12-17 02:29 UTC · HydraProt cloned read-only (public, commit 20fa6c0, weights in the repository); its prediction code read before running: no network or shell calls outside predict.py (rm ./temp/*, mkdir), which the runner does not use; PyTorch 2.16 (CPU) installed
- 2026-12-17 02:31 UTC · its lists hold 4,000 PDB entries; 49 of our 265 X-ray proteins are in them (6 in its test list), none of the five Complex I structures
- 2026-12-17 02:33 UTC · runner written (calls HydraProt's functions in the order of its predict.py; weights loaded with weights_only; the last step copied so that it can be repeated per score cut-off, with a gate against the original)
- 2026-12-17 02:33 UTC · first run of the runner on a HydraProt test structure (1J98) was not permitted by the session's permission mode; not retried by another route
- 2026-12-17 02:36 UTC · published numbers read for context (SuperWater paper, Communications Chemistry 2025, full text): on X-ray structures better than 1.5 A, all waters within 4 A of the protein, at 1 A and 50% coverage SuperWater keeps more than 70% precision, HydraProt below 60%, GalaxyWater-CNN about 55%; three case structures at cap 0.05: HydraProt recall 67-71%, precision 36-45%; SuperWater 66-85% and 53-74%. No whole-set table, nothing on buried waters, cryo-EM or membrane proteins; SuperWater is stated to be impractical above 1,000 residues. HydraProt's own paper could not be fetched (publisher refuses automated reads)
- 2026-12-17 02:37 UTC · scripts/benchmark.py: `selftest` PASS (44 s)
## Observations
- 02:33 UTC · the recommended option of Q-13 needed a step that an unattended session may not take (running code downloaded from an outside repository). The deadline picked it, and the task stopped 5 minutes in. A next step offered as "recommended" has to be one the loop can carry out alone; one that needs a new permission is offered as needing the user.
- 02:36 UTC · the first reader returned numbers for the wrong paper version from a page summary (preprint, 0.851 recall) that differ from the published tables (0.848); the second read of the published full text is the one quoted. A number relayed from a summary is checked against text before it is written down.
## Pending question
## Handoff
- Where it stands: HydraProt's code and weights are at /home/user/azamanos/hydraprot (read-only clone, outside the project, lost when the container is replaced); PyTorch 2.16 (CPU) is installed in the container; scripts/hydraprot_run.py is written and compiles but has never run; scripts/benchmark.py tallies any predictor's waters in that file format and passes its self-test on the project's own placements.
- Next, once the user allows HydraProt to run here: (1) `python3 scripts/hydraprot_run.py run --hp /home/user/azamanos/hydraprot --pdb-dir data/pdb --ids 1J98 --out data/benchmark/hp` (pilot: numpy 2 compatibility, time), then `gate` on the same structure; (2) recall and precision on the six structures of its test list that are in data/pdb (1J98 1O4Y 2FBA 5HWA 5W2F 5X4R) against the published range (recall 67-71% at 1 A, cap 0.05); (3) the five Complex I structures (--pdb-dir ../../wang-py/dowsernn/test_data), one at a time; (4) `benchmark.py tally`; figure, check with broken copies, independent review, write-up.
- Alternative without running it here: the user runs HydraProt elsewhere and places <ID>.npz files (or its PDB outputs, converter still to write) in data/benchmark/hp.
- Open: whether GalaxyWater-CNN is wanted as a second outside method; SuperWater is out of reach (stated impractical above 1,000 residues, GPU).
