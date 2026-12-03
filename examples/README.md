# Examples

Three scripts that show the toolkit's functions doing their jobs, one step at a time. Run each one
**section by section** (click in a section, press Ctrl+Enter / Cmd+Enter) and read the comments as
you go. First, once per MATLAB session:

```matlab
addpath('/path/to/SPTinMatlab')   % the folder holding spt_setup.m
spt_setup
```

| Script | What it shows | Needs your data? | Time |
|---|---|---|---|
| [example_1_simulate_and_track.m](example_1_simulate_and_track.m) | Simulate a movie, detect spots (single- and multi-frame), link them with LAP and with the motion model, score both against the known answer, draw the tracks. | No | ~30 s |
| [example_2_track_one_real_cell.m](example_2_track_one_real_cell.m) | Pair a movie with its masks, run the whole pipeline on one cell, save the files, read them back, draw the tracks over the ER, and test which link settings suit the cell. | Yes — set `projectFolder` at the top | ~2 min |
| [example_3_er_steps_states_sites.m](example_3_er_steps_states_sites.m) | Molecules moving along a simulated ER and binding at contact sites: steps measured along the ER, diffusive states, and contact sites found from confinement, checked against the truth. | No | ~1 min |

The ideas behind each step are explained in [../docs/HOW_TRACKING_WORKS.md](../docs/HOW_TRACKING_WORKS.md).
