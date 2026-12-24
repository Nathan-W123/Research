# PyMOL: the breaks that 9SMI closes in the membrane arm's network of 7R44, and the list's waters on the ways. Run in this folder: pymol bridges_7R44.pml
# the next line needs a network connection. Without one, comment it out and use the load line below it
fetch 7R44, deposited, async=0
# or: load /your/path/7R44.pdb, deposited
load bridges_7R44.pdb, bridges
hide everything, bridges
show spheres, bridges
set sphere_scale, 0.35, bridges
color magenta, bridges and chain 1
color cyan, bridges and chain 2
color orange, bridges and chain 3
color yellow, bridges and chain 4
# 1 (magenta) = 9SMI water of a cluster that is needed: without it a target pair comes apart (9SMI's position, carried into 7R44)
# 2 (cyan) = other 9SMI water in the group of a cluster (9SMI's position, carried into 7R44)
# 3 (orange) = new water of the list on a way between two core groups, confirmed in 9SMI
# 4 (yellow) = new water of the list on a way between two core groups, not confirmed
# always select with 'bridges and ...'. The B factor is the cluster number of clusters.csv (0 for a water of the list that only helps to close pairs 9SMI does not join)
select arm_core, deposited and chain H+N+A+M+K+L+J
deselect
# one cluster, e.g. number 22:  zoom bridges and b > 21.5 and b < 22.5, 12
# and what surrounds it:  show sticks, byres (deposited within 5 of (bridges and b > 21.5 and b < 22.5))
# the list's waters alone:  hide spheres, bridges and chain 1+2
zoom bridges
