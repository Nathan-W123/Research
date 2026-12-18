# PyMOL: candidate waters of 7R44 that would join two or more groups of the hydrogen-bond network (results_cionly/wires/wires.md).
# Run in this folder: pymol 7R44_wires.pml
fetch 7R44, deposited, async=0
# or: load /your/path/7R44.pdb, deposited
load ../candidates/7R44_candidates.pdb, cand
hide everything, cand
select joins, cand and ((chain 0 and resi 730+766+1194+1399+1429+2315+2523+3620) or (chain t and resi 708+1187+1217+1252+2320+2327+2564+2719) or (chain u and resi 424+429+2743) or (chain v and resi 771+1405+1426+2857+2976+3185+3360))
select joins_titr, cand and ((chain 0 and resi 1194+1429+2315+2523) or (chain t and resi 708+1187+1217+1252+2320+2327+2719) or (chain u and resi 424+429+2743) or (chain v and resi 771+1405+1426+2857+2976+3185+3360))
select joins_arm, cand and ((chain 0 and resi 1399))
select firm, cand and ((chain 0 and resi 2315) or (chain t and resi 708+1217+1252+2719) or (chain v and resi 771+1405+1426+2857+3360))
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
zoom cand and chain 0 and resi 1399, 12
deselect
