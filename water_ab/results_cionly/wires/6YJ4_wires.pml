# PyMOL: candidate waters of 6YJ4 that would join two or more groups of the hydrogen-bond network (results_cionly/wires/wires.md).
# Run in this folder: pymol 6YJ4_wires.pml
fetch 6YJ4, deposited, async=0
# or: load /your/path/6YJ4.pdb, deposited
load ../candidates/6YJ4_candidates.pdb, cand
hide everything, cand
select joins, cand and ((chain 0 and resi 437+762+1253+1368+1429+2304+2573+2701+3072+3287+3449) or (chain t and resi 402+696+708+1217+2305+2306+2373+2484+2500+2569+2611+2726+2730+2753) or (chain u and resi 424+429+715+2345+2411+2582+2669+2735) or (chain v and resi 748+1349+2837+2887+2947+2958+3280+3378+3548))
select joins_titr, cand and ((chain 0 and resi 437+762+1253+1368+1429+2304+2573+2701+3072+3287) or (chain t and resi 696+708+1217+2305+2373+2484+2500+2569+2611+2726+2730+2753) or (chain u and resi 424+429+715+2345+2582+2669+2735) or (chain v and resi 748+1349+2837+2887+2947+2958+3280+3378+3548))
select joins_arm, cand and ((chain t and resi 402+2569) or (chain u and resi 2345) or (chain v and resi 2887+2947+3378+3548))
select firm, cand and ((chain 0 and resi 1253+3072+3287) or (chain t and resi 708+1217+2306+2484+2500) or (chain u and resi 424+429+2582+2669+2735) or (chain v and resi 2887))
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
zoom cand and chain v and resi 2887, 12
deselect
