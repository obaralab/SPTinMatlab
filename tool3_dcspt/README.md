# tool3_dcspt — the code of the dcSPT tool (Tool 4 for two tracked colours)

After Tool 3 builds a project's **TrackStruct**, the project goes on to one of two tools:

- **Contact Sites** (`run_contactsites`, [`../tool3_contactsites`](../tool3_contactsites)): one tracked
  colour against organelle masks.
- **dcSPT** (`run_twocolour`, this folder): two tracked colours of the same cells. Do nearby molecules of
  the two colours move together? How long does a colour-1 and a colour-2 molecule stay together, and
  how fast do they meet and part? What happened to each pair?

It also opens projects the dcSPT toolkit wrote, and writes dcSPT's two-colour TrackStruct, so a project
can go between the two toolkits.

Tool 1 tracks each colour on its own and names its files `<cell>__<colour>` (`cell7__ch1`,
`cell7__ch2`). Tool 3's build keeps each colour as an element of the TrackStruct and gives each its
distance to the other, at the same acquisition timepoint and after the colours are registered. That
part lives in [`../tool2_analyze/6_two_colour`](../tool2_analyze/6_two_colour), because the build and
the players of Tools 2–4 use it. This folder holds what only this tool runs: dcSPT's pair analyses
(from the sibling toolkit [dcSPT](https://github.com/obaralab/dcSPT), under `spt_*` names, with its
method and tests), the bridge to dcSPT's own projects and files, and the window.

The window is its own program, `app/spt_dcspt_app.m`, not a mode of Tool 3's app. It reads the
project's active build and never writes it.

New to the code? Read **[../docs/HOW_TRACKING_WORKS.md](../docs/HOW_TRACKING_WORKS.md)** first. Then
type `help <name>` for any function below. The rules behind the pairing are in
[`../docs/DUAL_COLOUR_PLAN.md`](../docs/DUAL_COLOUR_PLAN.md) §7.

```
  analysis/<name>.mat   (Tool 3's build, two colours per cell)
        │
        ▼
  1_pair_analyses   spt_pair_spots: one table of both colours' spots ──▶ steps, drift, co-motion
                    and its null, pair kinetics, the two-state pair model, pair events
        │
        ▼
  analysis/pairs/   <cell>_pairs.mat, <cell>_pair_events.csv, and for Run all
                    pair_events_all.csv, pair_events_summary.txt

  2_dcspt_files     a dcSPT project read (<cell>_c1, <cell>_c2), its clock checked against dcSPT's
                    TIMEPOINT ──▶ analysis/dual/TrackStruct_dual.mat, dcSPT's two-colour TrackStruct

  app      the window: Experiment · Pairs · dcSPT files
  tests    automatic checks; run them with  spt_run_tests('dcspt')
```

## `1_pair_analyses` — the two colours of one cell, related

| Function | What it does |
|---|---|
| `spt_pair_spots` | Puts the two colours of one built cell into one table of spots, the input of the analyses below: track ids unique across both, the timepoint, registered x and y, and the seconds per timepoint. It refuses a cell whose registration is not recorded, unless told to assume one. |
| `spt_pair_steps` | Every track's steps, keyed by the timepoint the step starts at. |
| `spt_pair_drift` | The motion the whole field shares, per timepoint, taken out of the steps. |
| `spt_comotion` | Whether nearby tracks move together: step dot products, binned by separation. |
| `spt_comotion_null` | The far-field and time-shifted nulls: how many steps before co-motion stops being noise. |
| `spt_pair_kinetics` | How fast a colour-1 and a colour-2 molecule come together and part: on and off rates with censoring. |
| `spt_pair_hmm` | Bound or free, frame by frame, from how a pair's separation moves, and the off rate from that. |
| `spt_pair_events` | Each pair's story in words (how it came together, how long, how it ended), and the same pooled over cells. |

The seven from `spt_pair_steps` to `spt_pair_events` are dcSPT's `dc_steps`, `dc_drift`, `dc_comotion`,
`dc_comotion_null`, `dc_pair_kinetics`, `dc_pair_hmm` and `dc_pair_events`. Not ported:
`dc_track_ends` and `dc_spot_intensity`, which read pixels through dcSPT's own data model. Without an
ends table a track that stops is censored with its cause "not checked".

## `2_dcspt_files` — dcSPT's own projects and files

The dcSPT toolkit writes its projects in this pipeline's layout, one cell per colour, named
`<cell>_c1` and `<cell>_c2` (one underscore). Tools 2 and 3 curate and build them as they are, and
`spt_pair_cells` pairs the two colours. A cell name with an underscore of its own (`A_2_c1`) is
read correctly, because the colour is taken from the file.

| Function | What it does |
|---|---|
| `spt_dcspt_project` | `'read'`: whether a folder is a dcSPT project, its cells and colours, which are curated, which have a registration recorded, and the active build. `'clock'`: for each two-colour cell of a build, whether this pipeline's timepoint for every tracked localization is dcSPT's TIMEPOINT less one. If not, the two toolkits would pair different frames, and it says so. |
| `spt_dcspt_trackstruct` | A build's two-colour cells as dcSPT's TrackStruct (`dc_trackstruct`): both colours of a cell in one element, colour 1's tracks first, `isCh2` marking colour 2's, on the shared timepoint, registered. `'write'` saves `analysis/dual/TrackStruct_dual.mat`. It is in a subfolder because this pipeline would take a `.mat` in `analysis/` for a build. |

dcSPT does no registration between colours. A cell with no registration recorded in
`channel_registration.json` is left out of the TrackStruct unless "assume registered" is ticked (or
`assumeRegistered` passed). The file's `about` says which cells were assumed.

## `app` — the window

| File | What it is |
|---|---|
| `spt_dcspt_app` | The dcSPT tool's window: the project, which build it reads, and three tabs. |
| `spt_pairs_tab` | The Pairs tab: runs the analyses above on one cell or on every cell, draws them, and writes `analysis/pairs/`. |
| `spt_dcspt_files_tab` | The dcSPT files tab: what a dcSPT project holds, the clock check per cell, and *Write TrackStruct_dual.mat* (it will not write while a cell's clock disagrees). |

The Experiment tab is the shared one, `../tool2_analyze/app/spt_experiment_panel.m`.

## Using these functions without the app

```matlab
addpath('/path/to/SPTinMatlab'); spt_setup          % once per MATLAB session
L = load('/data/project/analysis/TrackStruct.mat'); % a two-colour build
cells = spt_pair_cells(L.Tracks);                   % the cells with two colours
D = spt_pair_spots(L.Tracks, cells{1}, '/data/project');   % its registration is read from the project
S = spt_pair_steps(D);                              % every track's steps
[S, Dr] = spt_pair_drift(S);                        % the shared motion taken out
R = spt_comotion(S, struct('classes', "cross"));    % colour 1 against colour 2
K = spt_pair_kinetics(D, struct('dt', D.dt));       % how fast pairs meet and part
E = spt_pair_events(K, struct('cell', D.cell, 'R', R));   % each pair's story
```
The Pairs tab runs them in that order (plus `spt_comotion_null` and `spt_pair_hmm`), with the
settings on its controls.

For a dcSPT project, and to write dcSPT's TrackStruct:

```matlab
P = spt_dcspt_project('read', '/data/dcspt_project'); disp(P.text)
L = load(fullfile('/data/dcspt_project', 'analysis', P.build));   % the active build
Q = spt_dcspt_project('clock', '/data/dcspt_project', L.Tracks); disp({Q.text}')
[T, info] = spt_dcspt_trackstruct(L.Tracks, '/data/dcspt_project', struct('assumeRegistered', true));
spt_dcspt_trackstruct('write', '/data/dcspt_project', T, info);  % analysis/dual/TrackStruct_dual.mat
```
