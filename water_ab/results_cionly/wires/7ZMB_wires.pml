# PyMOL: candidate waters of 7ZMB that would join two or more groups of the hydrogen-bond network (results_cionly/wires/wires.md).
# Run in this folder: pymol 7ZMB_wires.pml
fetch 7ZMB, deposited, async=0
# or: load /your/path/7ZMB.pdb, deposited
load ../candidates/7ZMB_candidates.pdb, cand
hide everything, cand
select joins, cand and ((chain 0 and resi 440+692+730+739+1239+1272+1346+1368+1429+2475+2485+2959+3038+3063+3302+3424) or (chain t and resi 726+1225+1260+2337+2654+2726) or (chain u and resi 429+1192+2421+2467) or (chain v and resi 748+1316+1405+1409+2869+2993+3185+3200+3578))
select joins_titr, cand and ((chain 0 and resi 440+692+739+1239+1272+1368+1429+2485+3038+3063+3302+3424) or (chain t and resi 726+1225+2337+2654+2726) or (chain u and resi 429+2421) or (chain v and resi 748+1316+1405+1409+2869+2993+3185+3200+3578))
select joins_arm, cand and ((chain 0 and resi 2959+3038+3063+3424) or (chain u and resi 2467) or (chain v and resi 3200))
select firm, cand and ((chain 0 and resi 440+692+1429+3302) or (chain u and resi 1192) or (chain v and resi 1405+1409+2993))
select titr_atoms, deposited and polymer and ((resn ASP and name OD1+OD2) or (resn GLU and name OE1+OE2) or (resn HIS and name ND1+NE2) or (resn LYS and name NZ) or (resn ARG and name NE+NH1+NH2) or (resn TYR and name OH))
select partners, (byres (titr_atoms within 3.5 of joins)) or (deposited and resn HOH within 3.5 of joins)
show spheres, joins
set sphere_scale, 0.35, cand
set sphere_scale, 0.55, firm
color magenta, cand and chain t
color orange, cand and chain u
color yellow, cand and chain v
color cyan, cand and chain 0
show sticks, partners and not resn HOH
show nb_spheres, partners and resn HOH
distance links, joins, titr_atoms or (deposited and resn HOH), 3.5
hide labels, links
set dash_color, grey40
set cartoon_transparency, 0.8, deposited
# Selections. joins: joins 2+ groups. joins_titr: at least two of the groups hold a titratable residue.
# joins_arm: membrane-arm core (ND1-ND6 and ND4L). firm: the join holds under all four tests of wires.md (larger spheres).
# Dashes go to every network atom within 3.5 A. The table lists one link per residue, to its closest atom.
# Another site: zoom cand and chain <letter> and resi <site number>, 12
zoom cand and chain u and resi 2467, 12
deselect
