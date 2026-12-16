# PyMOL: candidate waters of 6YJ4 that would join two or more groups of the hydrogen-bond network (results_wires/wires.md).
# Run in this folder: pymol 6YJ4_wires.pml
fetch 6YJ4, deposited, async=0
# or: load /your/path/6YJ4.pdb, deposited
load ../results_candidates/6YJ4_candidates.pdb, cand
hide everything, cand
select joins, cand and ((chain 0 and resi 624+633+1000+1088+1106+2021+2171+2371+2437+2474+2569+2639) or (chain t and resi 351+610+611+1002+1070+1993+2223+2414+2420) or (chain u and resi 636+1060+2094+2105+2229+2288+2352) or (chain v and resi 2454+2457+2477+2530+2558+2573+2581+2784))
select joins_titr, cand and ((chain 0 and resi 624+633+1088+1106+2021+2171+2371+2437+2474+2569+2639) or (chain t and resi 351+610+611+1002+1070+1993+2223+2414+2420) or (chain u and resi 636+1060+2094+2105+2229+2288+2352) or (chain v and resi 2454+2457+2477+2530+2558+2573+2581+2784))
select joins_arm, cand and ((chain 0 and resi 1000+1088+1106+2171) or (chain t and resi 1993+2223+2420) or (chain u and resi 2105+2352) or (chain v and resi 2457+2530))
select firm, cand and ((chain 0 and resi 2171) or (chain t and resi 1002+1070+2223+2414) or (chain u and resi 636+2094+2288+2352) or (chain v and resi 2477+2558))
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
zoom cand and chain 0 and resi 2171, 12
deselect
