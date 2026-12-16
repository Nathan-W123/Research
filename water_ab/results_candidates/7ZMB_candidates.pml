# PyMOL: candidate new water sites of 7ZMB next to the deposited model. Run in this folder: pymol 7ZMB_candidates.pml
fetch 7ZMB, deposited, async=0
# or: load /your/path/7ZMB.pdb, deposited
load 7ZMB_candidates.pdb, cand
hide everything, cand
show spheres, cand
set sphere_scale, 0.35, cand
color magenta, cand and chain t
color orange, cand and chain u
color yellow, cand and chain v
color cyan, cand and chain 0
# no deposited water of any structure within 2.4 A: t (magenta) = the site has a tier A or B water and a density peak, u (orange) = a tier A or B water,
# v (yellow) = tiers C and D only. 0 (cyan) = a deposited water of another structure within 2.4 A. The letter describes the site, not this water.
# always select with 'cand and ...': chains T, U, V of the deposited model differ only by case
# this water's own score is the occupancy:  select own_strong, cand and q > 0.5
# one site, e.g. S00341:  zoom cand and resi 341, 12;  show sticks, byres (deposited within 5 of (cand and resi 341))
zoom cand
