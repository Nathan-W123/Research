# Current task
Task: T-34
Status: building
Request: (user, 2026-12-30) "let's do the five hour test ... check in on the run and actively cache anything important incase something drops"

## Brief
- Outcome: does a second stage trained with the extra Complex I structures too improve the final list's pipeline? One long pilot, one run (reported run's networks and refit seeds), counted by the usual rule against the final list (2,883 deposited, 1,605 map; bar +88), as placed and after the position step.
- Approach: `water_ab/pilots/p12_stage2_extras.py`. For held-out T, every cavity point of an extra is scored by T's own networks (trained on the other four of the five), its p >= 0.5 points become second-stage rows labelled against the extra's deposited waters; extras of T's family are left out (7R44: 7 extras; the others: 29). The first stage is not changed.
- Steps and cost: `grid` (cavity grids with Dowser energies: about 6 min for an E. coli structure, 13 min for a bovine one; 29 structures, about 5.5 hours), `rows`, `fit`. The eight other-species structures go first, so a first result (set S) comes after about an hour.
- What is kept where: every grid, every rows file and each structure's fitted second stage is written as soon as it is made (data/more/cand, data/pilots: on this machine only, too large for the repository); the script, this record, the progress lines and every result file (pilots/p12_results/*.json) are pushed at each check-in.
- Limits to say with the result: one run; extras' labels are waters as deposited; nothing changes the final list.

## Graph
- N1 · build · the script and the start of the grid run · after: none · done · handoff: running since 17:42 (machine clock), 28NI first; 7Z7V's grid reused from the outside run (same file)
- N2 · build · grids of the eight other-species extras · after: N1 · done · handoff: all eight there by 19:08 (5 to 15 min each)
- N3 · explore · rows and fit, set S (other species only) · after: N2 · done · handoff: +14 as placed, -36 after the step; not kept; pilots/p12_results/S_n8.json
- N4 · build · grids of the 21 bovine extras · after: N2 · done · handoff: all there at 00:20
- N5 · explore · rows and fit, set F (all) · after: N4 · running · handoff:
- N6 · verify · `fit --set 0` gives the stored list back (the directly affected check) · after: N1 · done · handoff: 7R44: 100.0% the same points as the stored list, 373,020 rows, 136 s

## Progress
- 2026-12-30 · script written; grid run started; a check-in is scheduled every 30 minutes.
- 2026-12-30 18:15 · the machine restarted when the turn ended (17:48) and stopped the run after 28NI; the files on disk survived; run started again and the turn is now kept open with foreground waits.
- 2026-12-30 18:19 · `rows` works on 28NI and 7Z7V (about 31,000 to 35,000 points of p >= 0.5 each, 4 s a structure); `fit --set 0 --only 7R44` gives the stored list back: 100.0% the same points (N6 done).

- 2026-12-30 19:31 · first result, the eight other-species extras only (set S): as placed 2,906 deposited (+23), 1,596 map (-9), both +14; after the step 3,030 (-3), 1,714 (-33), both -36. Not kept (bar +88); inside the +-40 that other refit seeds give. Grids 9 of 29; the 21 bovine ones go on.
- 2026-12-30 20:38 · interim, the eight other-species extras and the first four bovine ones (F_n12; 7R44 keeps its 7): as placed 2,937 deposited (+54), 1,617 map (+12), both +66; after the step 3,065 (+32), 1,747 (+0), both +32. Not kept (bar +88), but up from +14 and -36 with the bovine structures; 8OM1 gains most (+31 deposited). Grids 13 of 29.
- 2026-12-30 22:14 · grids 21 of 29 (about 12 to 14 min each); rows made for all 21; no drop since 18:15.
- 2026-12-31 00:21 · all 29 grids there (6.1 h after the restart, 12 to 17 min a bovine structure); rows made; the final fit (F_n29) started with the whole machine.

## Observations
- 2026-12-30 · a background job dies when the turn ends: the machine was restarted about a minute after the last message (uptime 0 min at the next check-in). Files written before that survived. A long run needs the turn kept open, and a script that goes on where it stopped.

## Pending question

## Handoff
- If the run has dropped (no `p12_stage2_extras.py grid` process and grids missing), start it again; it skips what is there:
  `cd /home/user/Research/water_ab && export DOWSER_DIR=/tmp/claude-0/s/182523823106/scratchpad/dowser_src/DowserPy-main/bin/dowser && (nohup python3 -I -u pilots/p12_stage2_extras.py grid --dowser-dir "$DOWSER_DIR" >> data/more/cand/grid.log 2>&1 &)`
  (if the scratchpad was cleared, DowserPy has to be unpacked again from the user's upload before the grid can go on)
- What is there: `python3 -I pilots/p12_stage2_extras.py status`; lines of progress: `data/more/cand/progress.log`.
- After the eight other-species grids: `nice -n 10 python3 -I -u pilots/p12_stage2_extras.py rows` then `... fit --set 0 --only 7R44` (must print 100.0% same points) and `... fit --set S`.
- After all 29: `rows` then `fit --set F`. Results: `pilots/p12_results/<set>_n<count>.json`.
- One heavy job at a time, except rows/fit of set S niced beside the grid run.
