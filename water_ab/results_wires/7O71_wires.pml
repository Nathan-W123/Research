# PyMOL: candidate waters of 7O71 that would join two or more groups of the hydrogen-bond network (results_wires/wires.md).
# Run in this folder: pymol 7O71_wires.pml
fetch 7O71, deposited, async=0
# or: load /your/path/7O71.pdb, deposited
load ../results_candidates/7O71_candidates.pdb, cand
hide everything, cand
select joins, cand and ((chain 0 and resi 1037+1080+1088+2124+2371+2399+2407+2437+2460+2471+2531+2548+2612+2662) or (chain t and resi 1058+1989+1993+2100+2118+2134+2184+2203+2223+2276+2420) or (chain u and resi 616+636+1025+2078+2094+2098+2126+2338+2352+2419) or (chain v and resi 1087+1115+2447+2457+2459+2477+2483+2486+2499+2530+2573+2609+2628+2631+2645+2658+2755+2784+2868))
select joins_titr, cand and ((chain 0 and resi 1037+1088+2371+2399+2407+2471+2662) or (chain t and resi 1058+1989+1993+2100+2134+2203+2223+2420) or (chain u and resi 616+636+2094+2098+2126+2419) or (chain v and resi 1087+1115+2447+2457+2477+2486+2499+2573+2645+2755+2784))
select joins_arm, cand and ((chain 0 and resi 1088+2124+2407+2460+2548) or (chain t and resi 1993+2184+2223+2420) or (chain u and resi 2126) or (chain v and resi 2477+2530+2628+2631+2645+2755+2868))
select firm, cand and ((chain 0 and resi 1037+2437+2531) or (chain t and resi 1989+1993+2184+2420) or (chain u and resi 616+2094+2338) or (chain v and resi 1115+2457+2573+2628+2631))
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
zoom cand and chain t and resi 1993, 12
deselect
