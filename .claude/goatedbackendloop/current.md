# Current task
Task: T-33
Status: done
Request: (user, 2026-12-30) "Build the five model list properly for now then report back once done"

## Brief
- Outcome: the mix of five pipelines (T-32's best pilot) as a proper candidate list: a script in the repository that makes it, list files, a page, a self-check with broken copies, one independent recount, a README entry. The final list, the stored model and predict.py stay as they are (owner's decisions).
- Approach: `water_ab/scripts/mix.py` (members, run, check). The two members stored nowhere else are made by `members`, whose code is the pilots' moved; their outputs are the pilots' files, and the check fits one fold of each again.
- Success: the page's numbers are the pilots' (+183 and +167 as placed, +125 and +149 after the step); the check passes; the recount agrees; every limit the recount names is on the page.
- Not in scope: a third run, a runnable mix for a new structure, the report document.

## Graph
- N1 · build · mix.py, the list files and the page · after: none · done · handoff: results_cionly/mix (mix.md, mix.json, mix_waters.csv, waters/<ID>_waters_mix.pdb); numbers equal the pilots'
- N2 · verify · self-check · after: N1 · done · handoff: 17 of 18, the failing line was the check's own (it divided by the compared length where a member's list is shorter); made exact; 18 of 18
- N3 · verify · one independent recount (fresh subagent, own code) · after: N1 · done · handoff: no error found; 13,323 of 13,323 waters rebuilt point for point; five cautions, all confirmed and put on the page or in the log
- N4 · build · the fix round, the README entry, the records, the push · after: N2, N3 · done · handoff: page and README carry the recount's cautions; final check 18 of 18 after the page changed; pushed

## Progress
- 2026-12-30 · mix.py written; the pilots' member files copied to data/cionly/mix; `run` gives the pilots' numbers.
- 2026-12-30 · check 17 of 18; the one failure confirmed as the line's own mistake by listing all 25 member lists (all identical point for point); line made exact.
- 2026-12-30 · recount back: numbers, list, order and leak rule hold. Confirmed and added to the page: the gain by match radius (at 1.5 Å +62 to +85, below the gate), thin margins, 8OM1's gain with bovine and ovine structures in training, 7Z7V no longer an outside structure. Corrected: three members saw extra structures, not four (pilots/LOG.md and the message to the user said four).
- 2026-12-30 · README entry made by the generator; final check run after the page changed.

## Observations
- The count "four of the five members" in the log and in a message to the user was wrong (three). Second count slip in two tasks (T-31: 28 for 29). L-31.
- A new check line with a guessed pass mark (99.5%) failed for the wrong reason; the exact comparison is both stricter and right. An outcome of L-16.
- The reviewer's most useful line was not an error but a reading: the gain is mostly waters placed closer, not new sites. A recount that is asked "what could make this an artefact" earns more than one asked only to recount.

## Pending question

## Handoff
- Done. The candidate list is `water_ab/results_cionly/mix/`; nothing is adopted.
- Not run (notest, and D-70): the other pages' checks; line 46 of `calibration.py check` will now also name `mix.py` and its results.
- Open with the owner: the mix as the final list; structures outside the five in training (three members); backlog 34 for what would make it usable on a new structure.
- Records: learnings.md and graph.md are past their consolidation marks.
