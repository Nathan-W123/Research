# PyMOL: where the waters of the 9SMI test sit in 7R44, next to the deposited model. Run in this folder: pymol 7R44_where.pml
# the next line needs a network connection. Without one, comment it out and use the load line below it
fetch 7R44, deposited, async=0
# or: load /your/path/7R44.pdb, deposited
load 7R44_where.pdb, conf
hide everything, conf
show spheres, conf
set sphere_scale, 0.35, conf
color magenta, conf and chain 1
color orange, conf and chain 2
color cyan, conf and chain 3
color yellow, conf and chain 4
# 1 (magenta) = confirmed new water that had evidence before (a density peak or a water in another structure)
# 2 (orange) = confirmed new water that had no evidence before
# 3 (cyan) = water 9SMI has and 7R44's model lacks, found by the list (9SMI's position, carried into 7R44)
# 4 (yellow) = water 9SMI has and 7R44's model lacks, not found by the list (9SMI's position, carried into 7R44)
# chain 3 shows mostly the waters of chains 1 and 2 again, at 9SMI's position. To see each water once:  hide spheres, conf and chain 3
# always select with 'conf and ...'. The list's score is the occupancy of chains 1 and 2:  select strong, conf and chain 1+2 and q > 0.35
select arm_core, deposited and chain H+N+A+M+K+L+J
deselect
# one water, e.g. rank 3:  zoom conf and chain 1+2 and resi 3, 12
# and what surrounds it:  show sticks, byres (deposited within 5 of (conf and chain 1+2 and resi 3))
zoom conf
