# PyMOL: candidate waters of 7R44 that would join two or more groups of the hydrogen-bond network (results_wires/wires.md).
# Run in this folder: pymol 7R44_wires.pml
fetch 7R44, deposited, async=0
# or: load /your/path/7R44.pdb, deposited
load ../results_candidates/7R44_candidates.pdb, cand
hide everything, cand
select joins, cand and ((chain 0 and resi 355+997+2009+2021+2443+2619+2746) or (chain t and resi 611+1070+2038+2076+2178+2253+2418) or (chain u and resi 616+635+636+2142+2183+2274+2381) or (chain v and resi 2677+2780))
select joins_titr, cand and ((chain 0 and resi 355+997+2009+2021+2443+2619+2746) or (chain t and resi 611+1070+2038+2076+2418) or (chain u and resi 616+635+636+2142+2183+2274+2381) or (chain v and resi 2677+2780))
select joins_arm, cand and ((chain 0 and resi 2443+2619+2746) or (chain t and resi 2418))
select titr_atoms, deposited and polymer and ((resn ASP and name OD1+OD2) or (resn GLU and name OE1+OE2) or (resn HIS and name ND1+NE2) or (resn LYS and name NZ) or (resn ARG and name NE+NH1+NH2) or (resn TYR and name OH))
select partners, (byres (titr_atoms within 3.5 of joins)) or (deposited and resn HOH within 3.5 of joins)
show spheres, joins
set sphere_scale, 0.35, cand
color magenta, cand and chain t
color orange, cand and chain u
color yellow, cand and chain v
color cyan, cand and chain 0
show sticks, partners and not resn HOH
show nb_spheres, partners and resn HOH
distance links, joins, titr_atoms or (deposited and resn HOH), 3.5
hide labels, links
set dash_color, grey40
# joins = joins 2+ groups; joins_titr = the groups hold titratable residues; joins_arm = membrane-arm core (ND1-ND6, ND4L)
# one site:  zoom cand and chain <letter> and resi <site number>, 12   e.g. zoom cand and chain 0 and resi 355, 12
zoom joins_arm
