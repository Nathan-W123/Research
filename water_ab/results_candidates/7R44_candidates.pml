# PyMOL: candidate new water sites of 7R44 next to the deposited model. Run in this folder: pymol 7R44_candidates.pml
fetch 7R44, deposited, async=0
# or: load /your/path/7R44.pdb, deposited
load 7R44_candidates.pdb, cand
hide everything, cand
show spheres, cand
set sphere_scale, 0.35, cand
color red, cand and chain t
color orange, cand and chain u
color yellow, cand and chain v
color grey70, cand and chain 0
# t (red) = tier A or B water and a density peak, u (orange) = tier A or B water, v (yellow) = tiers C and D, 0 (grey) = carried from other structures
# one site, e.g. S00341:  zoom cand and resi 341, 12;  show sticks, byres (deposited within 5 of (cand and resi 341))
zoom cand
