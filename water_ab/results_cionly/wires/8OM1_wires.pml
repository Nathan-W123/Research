# PyMOL: candidate waters of 8OM1 that would join two or more groups of the hydrogen-bond network (results_cionly/wires/wires.md).
# Run in this folder: pymol 8OM1_wires.pml
fetch 8OM1, deposited, async=0
# or: load /your/path/8OM1.pdb, deposited
load ../candidates/8OM1_candidates.pdb, cand
hide everything, cand
select joins, cand and ((chain 0 and resi 730+1272+1307+1310+1346+2315+2658+2682+2733+2903+2931+3155+3198+3205+3518) or (chain t and resi 699+708+1217+1252+2320+2327+2398+2474+2564+2719) or (chain u and resi 424+429+715+2368+2514+2743) or (chain v and resi 771+1373+1392+1422+1426+2857+2942+2982+3296+3360+3398+3451+3542))
select joins_titr, cand and ((chain 0 and resi 730+1272+1307+2315+2733+2903+2931+3198+3205) or (chain t and resi 699+708+1217+1252+2320+2327+2398+2474+2564+2719) or (chain u and resi 424+429+715+2368+2514+2743) or (chain v and resi 771+1373+1422+1426+2857+2942+3296+3360+3451))
select joins_arm, cand and ((chain 0 and resi 1307+2658+2903+2931) or (chain u and resi 2514) or (chain v and resi 1392+1422+3398+3542))
select firm, cand and ((chain 0 and resi 1272+2315+3518) or (chain t and resi 699+708+1217+2474) or (chain v and resi 771+1426+2857+2982+3360))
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
zoom cand and chain 0 and resi 1307, 12
deselect
