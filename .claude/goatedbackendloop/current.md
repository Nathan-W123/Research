# Current task
Task: T-08
Status: building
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
- N2 · explore · pilot: carry all waters, link, count groups with two waters of one structure and kind under plain and mutual-nearest linking · after: N1 · running · handoff:
- N3 · build · scripts/sites.py run / check; results_sites · after: N2 · pending · handoff:
- N4 · verify · self-checks (with a tampered copy) + independent subagent · after: N3 · pending · handoff:
- N5 · merge · README section, report document (after N4), records, push · after: N4 · pending · handoff:
## Progress
- 2026-12-16 14:42 UTC · Q-09 auto-picked (no answer by 14:42), D-19
- 2026-12-16 14:43 UTC · brief written; pilot started
## Observations
## Pending question
## Handoff
