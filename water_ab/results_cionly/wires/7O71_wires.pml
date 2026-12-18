# PyMOL: candidate waters of 7O71 that would join two or more groups of the hydrogen-bond network (results_cionly/wires/wires.md).
# Run in this folder: pymol 7O71_wires.pml
fetch 7O71, deposited, async=0
# or: load /your/path/7O71.pdb, deposited
load ../candidates/7O71_candidates.pdb, cand
hide everything, cand
select joins, cand and ((chain 0 and resi 730+743+753+762+1209+1218+1262+1361+1368+2573+2710+2772+3068+3103+3140+3244+3287+3309) or (chain t and resi 712+717+1294+2297+2305+2428+2459+2484+2500+2569+2611+2716) or (chain u and resi 429+1186+1192+2369+2386+2411+2489+2542+2576+2595+2621+2636+2651+2669+2735) or (chain v and resi 1405+1426+2887+2958+3002+3013+3040+3049+3105+3160+3180+3181+3197+3214+3225+3252+3280+3408+3488+3548+3603+3682))
select joins_titr, cand and ((chain 0 and resi 730+762+1209+1262+1368+2573+2710+3140+3244+3287+3309) or (chain t and resi 712+717+1294+2297+2305+2428+2459+2500+2569) or (chain u and resi 429+1186+2369+2386+2576+2636+2669+2735) or (chain v and resi 1405+1426+3105+3197+3225+3280+3548+3603+3682))
select joins_arm, cand and ((chain 0 and resi 1361+2710) or (chain t and resi 2569) or (chain u and resi 2369+2411+2621) or (chain v and resi 2958+3002+3013+3040+3049+3105+3160+3197+3548))
select firm, cand and ((chain 0 and resi 1209+1361+1368+2710+3103+3287) or (chain t and resi 712+2297+2305+2428+2569+2716) or (chain u and resi 429+1192+2386+2411+2489+2735) or (chain v and resi 3002+3013+3197+3214+3225+3280))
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
zoom cand and chain t and resi 2569, 12
deselect
