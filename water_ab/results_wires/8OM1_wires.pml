# PyMOL: candidate waters of 8OM1 that would join two or more groups of the hydrogen-bond network (results_wires/wires.md).
# Run in this folder: pymol 8OM1_wires.pml
fetch 8OM1, deposited, async=0
# or: load /your/path/8OM1.pdb, deposited
load ../results_candidates/8OM1_candidates.pdb, cand
hide everything, cand
select joins, cand and ((chain 0 and resi 624+633+1019+1043+1055+2009+2215+2323+2372+2379+2443+2460+2474+2696) or (chain t and resi 351+623+634+1070+2038+2076+2131+2178+2253+2418) or (chain u and resi 616+2022+2032+2142+2293) or (chain v and resi 2461+2521+2544+2584+2637+2670+2780+2796+2827))
select joins_titr, cand and ((chain 0 and resi 633+1019+2009+2215+2323+2372+2443+2696) or (chain t and resi 623+634+1070+2038+2076+2131+2418) or (chain u and resi 616+2022+2032+2142) or (chain v and resi 2521+2584+2670+2827))
select joins_arm, cand and ((chain 0 and resi 1019+2372+2379+2443+2460) or (chain v and resi 2544+2796+2827))
select firm, cand and ((chain 0 and resi 624+2009) or (chain t and resi 623+634+1070+2178) or (chain u and resi 616+2142) or (chain v and resi 2461+2521))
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
zoom cand and chain 0 and resi 1019, 12
deselect
