# Current task
Task: T-20
Status: building
Request: Q-23 auto-picked at its deadline (2026-12-18 21:39 UTC, D-50): where the confirmed new waters of bovine 7R44 sit, by subunit and in the hydrogen-bond network of the membrane arm, with a table and viewer files (backlog 31).
## Brief
- Outcome: one page, two tables of waters and one viewer file that say where in 7R44 the waters of the 9SMI test lie: (a) the 704 new waters of 7R44's list that 9SMI shows within 1 A, the 249 of them that had no evidence before marked; (b) the 1,142 cavity waters 9SMI has where 7R44's model has none, split into found by the list (684) and not found. For each water: subunit, nearest residues, and what it would link in 7R44's network of titratable side chains and deposited waters.
- Approach: nothing new is defined. The sets are the 9SMI page's (scripts/missed.py, same carry, same floors); subunit names and the membrane-arm core (ND1-ND6, ND4L, by the chain of the nearest protein atom) and the network test (Asp Glu His Lys Arg Tyr side chains + deposited waters, linked within 3.5 A; a point tested alone is apart, in one group, or joins 2+ groups; a set added together removes groups) are the wire script's (scripts/wires.py, T-17). No list of "proton-path residues" from the literature is typed in: the page names the residues each water links, read from the structure (D-51).
- Components: scripts/where.py (run, check) -> results_cionly/where/where.json, where.md, new_waters_7R44.csv, waters_9SMI_only.csv, 7R44_where.pdb, 7R44_where.pml. Reads 7R44 and 9SMI, the published list, the stored scores; writes nothing elsewhere.
- Tradeoff: one pair of structures, and a link is a distance (no hydrogens in the models). The page says where waters are and what they could link, not that protons move there.
- Success criteria: (1) the sets are the 9SMI page's: the counts 2,366 / 2,204 / 704 / 249 / 1,142 / 684 are recomputed and equal results_cionly/missed/missed.json; (2) each water's subunit is the chain of the nearest protein atom of 7R44, named from the header; a brute-force recount agrees for every water; (3) the network classes come from the wire script's code; a second, brute-force implementation agrees for every tested point; (4) every rate stands beside the same rate of a comparison set, and what the comparison shares with the tested set is printed (room; carbon contact, polar atoms and nearby waters shown for both); (5) the files recount to the page: table rows from the CSV files, viewer coordinates equal the CSV's, the .pml loads in PyMOL without an error; (6) the self-check rebuilds from the inputs and each of (1)-(5) has at least one broken copy that fails a named line; (7) E1-E5 are judged by the script as written here, chance rates printed; (8) no earlier results folder changes.
- Expectations, written before any run (three draws of each random set; chance rate if there were no effect):
  - E1: among comparable new waters, the share with a 9SMI water within 1 A is lower in the membrane-arm core than outside it (1 in 2).
  - E2: confirmed new waters (a 9SMI water within 1 A) join 2+ groups more often than new waters with no 9SMI water within 2.4 A (1 in 2).
  - E3: confirmed new waters are "apart" less often than room-matched random new cavity points, in every draw (1 in 4).
  - E4: of the cavity waters 9SMI has and 7R44's model lacks, those the list finds are "apart" less often than those it does not find (1 in 2).
  - E5: added together, the confirmed new waters remove more groups that hold a titratable residue than the same number of room-matched random new cavity points, in every draw (1 in 4).
## Graph
- N1 · plan · brief and E1-E5 committed before any run · after: none · running · handoff:
- N2 · build · scripts/where.py: sets, subunits, network classes, tables, files · after: N1 · pending · handoff:
- N3 · verify · self-check with broken copies; independent review; one fix cycle · after: N2 · pending · handoff:
- N4 · build · README, report document, records, push · after: N3 · pending · handoff:
## Progress
- 2026-12-18 21:39 UTC · Q-23 deadline passed with no answer: option 1 taken (D-50)
- 2026-12-18 21:43 UTC · brief, E1-E5, D-50, D-51 written; inputs looked at only for names and formats (header chains, the wire script's functions, chain letters free for the viewer file); no count of where the waters lie has been made
## Observations
## Pending question
- Open with the owner, never auto-picked: G1 (switch the final list to the boosted list of T-15; recommendation: not yet, D-38); deleting the 12 GB of local data folders
## Handoff
