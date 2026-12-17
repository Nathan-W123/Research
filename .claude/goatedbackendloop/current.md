# Current task
Task: T-13
Status: clarifying
Request: User, 2026-12-17 19:00 UTC: stop the HydraProt benchmark, focus on Complex I only ("you have missed the point of this research"), and clean the repository of anything not needed for the Complex I water NN.
## Brief
- Point of the research, as the user and the group's manuscript (DNN, shared 18:49 UTC) put it: find where waters sit inside Complex I, including real waters the 2.4 A cryo-EM models miss, for the proton-transfer paths. A "false" water may be a missing real one, so accuracy is judged against more than the deposited waters.
- To settle (Q-14): training data (Complex I only), how accuracy is judged, cleanup scope.
- Coupling found before cleanup: position.py (second stage) imports mine.py and wctx.py; waterlist2.py imports waterlist.py; rescore.py, sites.py, wires.py, mapcheck.py import followup.py. Cleanup has to move the shared functions, not only delete files.
## Graph
- N1 · plan · settle Q-14, then the brief · after: none · running · handoff:
## Progress
- 2026-12-17 19:00 UTC · HydraProt run stopped (the processes this session started; 8OM1 and 7O71 kept; set aside as backlog 16 with a pointer)
- 2026-12-17 19:01 UTC · Q-14 asked; wake-up trig_019uXuvMbW3NsGAVgLEFXL2i at 19:17 UTC
## Observations
- 19:00 UTC · the user said I had missed the point: the loop kept extending a general X-ray-trained pipeline and an outside benchmark while the research is about Complex I only. The group's manuscript, shared only today, states the aim and the Complex-I-only training choice; asking for the project's papers or aim at the start would have caught this
## Pending question
- Q-14 (asked 19:01 UTC, deadline 19:17 UTC, wake-up trig_019uXuvMbW3NsGAVgLEFXL2i)
  - a. Training data: 1 Complex I only, four structures in, the fifth held out, all five in turn (Recommended); 2 Complex I only as in the manuscript: train on the other subunits of 8OM1, predict ND5 / ND4 / ND2 of 8OM1
  - b. Accuracy: 1 three numbers per structure: deposited waters found; predictions supported by other evidence (a water in another Complex I structure or a cryo-EM density peak); unsupported (Recommended); 2 deposited waters only, as now
  - c. Cleanup: 1 remove from the branch the code, results and README sections off the Complex I path, git history keeps them, local data folders untouched (Recommended); 2 the same plus delete the local data folders (12 GB, not restorable without a rebuild; never auto-picked); 3 show the file list first
## Handoff
