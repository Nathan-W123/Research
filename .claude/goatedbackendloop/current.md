# Current task
Task: T-08
Status: done
Request: One table of water sites across the five Complex I structures: each site once, which structures model it, which lists place it, best tier (auto-picked next step, D-19).
## Brief
- Outcome: results_sites/ with one row per water site (CSV), the placed waters of the second-stage list with their site id, and summary tables. A site is a group of waters (placed or deposited, any structure) that sit at the same place of the complex.
- Approach:
  - Waters = the 13,781 placed waters of results_waters_stage2 and the 7,334 deposited waters. Each is carried into the other four structures with the local C-alpha fit of xstruct.py (reviewed in T-02). Two waters of different structures are linked when one, carried over, lies within 1 A of the other; a placed and a deposited water of one structure are linked within 1 A.
  - Sites = groups of linked waters. A pilot measures how often plain linking puts two waters of one structure and kind into one group; the linking rule is fixed from that pilot before any table is made (L-01).
  - Per site and structure: deposited water, placed water (rank, tier), room but no water, or not comparable (no fit, or no room).
  - Agreement = number of structures that place the site. Its value is tested where the answer is known: does a placed water with agreement sit on a deposited water of its own structure more often, within the same tier. Chance levels from random cavity points and from random-order lists (L-11).
- Tradeoff: 1 A links through a 12 A local fit can chain two neighbouring sites or split one; the share of such cases is reported rather than hidden, and ambiguous groups are split by the stricter rule.
- Assumptions (unconfirmed): deposited waters outside cavities are included as waters of a site; the link radius is the project's 1 A; the list used is the second-stage list (D-18).
- Success criteria:
  1. every placed water and every deposited water is in exactly one site; no site holds two placed waters, or two deposited waters, of one structure (or the share that does is stated and they are split)
  2. the site table agrees with the list's existing columns: own model and other_structures of each placed water against the site's deposited members (differences counted and explained)
  3. agreement between structures is given with chance levels (random cavity points; random-order lists) and tested against deposited waters within tier; groups compared at equal size where sizes differ
  4. the count of new sites (not modelled anywhere) and of sites modelled elsewhere, each site once, beside the per-structure listing of T-07 (1,099)
  5. self-check that fails on a tampered copy (L-16); independent review before the report document changes (L-10)
## Graph
- N1 · plan · this brief · after: none · done · handoff: brief above
- N2 · explore · pilot: carry all waters, link, count groups with two waters of one structure and kind under plain and mutual-nearest linking · after: N1 · done · handoff: 21,115 waters; 32,714 directed links at 1 A, 98.0% returned the other way; plain linking: 11,038 groups, 83 hold two waters of one structure and kind (763 waters, 3.6%); mutual: 69 (3.1%); at 0.75 A: 13,120 groups, 6 chained (corrected after the review: the first pilot ignored the radius for links inside a structure). Rule fixed before any table: links at 1 A in either direction, added shortest first, a link that would put two waters of one structure and kind into a site is skipped (counted)
- N3 · build · scripts/sites.py run / check; results_sites · after: N2 · done · handoff: first version: 11,134 sites, tables, 12 check lines, 15 broken copies caught; README section drafted, WIP pushed (9dfe5af)
- N4 · verify · self-checks (with broken copies) + independent subagent, one fix cycle · after: N3 · done · handoff: review rebuilt every table with its own code: all reproduce; one wrong number (0.75 A count, pilot bug); "new site" mixed two definitions (6,091 against 4,646); "placed nowhere" / "near miss" described the 1 A group, not the place (1,087 of 1,168 misses have a placed water 1-2.4 A away); "not independent evidence" too strong; two controls named "random order"; control numbers, report file and stored carry outside the self-check. All main findings confirmed by own runs, then sites.py rewritten: three definitions of new with random-order counts beside each, plain-distance table for deposited waters, room-cell reasons, spread / radius / noise runs, both random-order controls, radius table, per-structure split and variants (2,000 draws), 16 check lines, 30 broken copies. The widened check failed on the real files at its first run (a distance of 2.4003 A written as 2.400: 3,407 against 3,408 sites) and passes after the fix
- N5 · merge · README section, report document, records, push · after: N4 · done · handoff: README section rewritten (281 numbers checked against sites.json); report document section with chart; D-20 revised; lessons consolidated
## Progress
- 2026-12-16 14:42 UTC · Q-09 auto-picked (no answer by 14:42), D-19
- 2026-12-16 14:43 UTC · brief written; pilot started
- 2026-12-16 15:29 UTC · sites.py run/check built; README section drafted; WIP pushed; independent review started
- 2026-12-16 16:10 UTC · review returned; main findings confirmed by own script; one fix cycle started
- 2026-12-16 16:23 UTC · sites.py rewritten and run: 11,134 sites, same grouping; numbers match the review's (4,646; 715; 556; 1,087; 81; 13,126)
- 2026-12-16 16:30 UTC · wider check failed on the real files (line 13: 3,407 against 3,408); distances now written so the file gives the same answer as the coordinates; rerun passes 16 lines, 28 of 28 broken copies
- 2026-12-16 16:52 UTC · two more broken copies (a changed list, a changed tally) for the three check lines that nothing had set off; README section rewritten; records updated
- 2026-12-16 17:13 UTC · final check: 16 lines pass, 30 of 30 broken copies caught, every line set off at least once; pushed (db8d573)
- 2026-12-16 17:16 UTC · report document: section with chart, lead paragraph and next-steps item (rev 46); wrap-up given; Q-10 asked
## Observations
- Pilot before building (L-01) took 3 minutes and settled the linking rule with numbers instead of a guess: chaining is rare (3.6% of waters), so a simple constrained rule is enough.
- The self-check failed on the real table (6 cases): the test of 'own model in the list but not in the site' assumed the conflict was always with the own structure; the links were legitimately skipped for a conflict in a third structure. Test corrected, table unchanged. A check with teeth also finds wrong expectations (L-16).
- Adding the random-order control to the count (not only to the rate) changed the headline: new sites placed in 2+ structures are 1,126 against about 1,090 in a random order, so the agreement count is not evidence by itself (L-11 applied before review).
- The first within-tier test used site-based agreement, where an own deposited water can be the link to the other structure; switched to direct agreement before any number was written up (L-12 question: is anything compared with a set it is part of).
- carry.npz read through NpzFile unpacked an array on every access: the check ran over 10 minutes; loading it once brought it to 21 s.
- The random-order control hid the effect in the first draft because it was applied under the loosest definition of a new site (1,126 against about 1,090); under the list's definition it is 715 against 564-584 (L-11 extended: apply the control under every definition).
- Three names carried two meanings each in the first draft (new site, random order, placed nowhere); a 1 A group was read as a place (L-04 extended).
- The self-check proved the files but not the numbers quoted from the control runs, the report file or the stored inputs; once those were inside, the check found a real rounding defect on its first run (L-16 extended).
- A formatter rewrites scripts/sites.py after each write, so the Write tool refuses a second write without a fresh read; small edits by string replacement work.
## Pending question
- Q-10 · What's next after the water-site table? · options: 1 candidate files for a molecular viewer: the 715 new sites placed in two or more structures as one PDB per structure and a table, with a load test (Recommended); 2 water wires: sites on the hydrogen-bond network, new sites that bridge gaps in the membrane arm; 3 split the 1,087 known waters still missed by 1-2.4 A by cause; 4 done for now · recommended: 1 · deadline 2026-12-16 17:32 UTC · wake-up trig_016rc6QQm2iQw5VzRJndTX18
## Handoff
