# tool2_analyze — the code of Tool 2 (Curate) and Tool 3 (Analysis)

Two tools live in this folder, because they share one window:

- **Tool 2, Curate** (`run_curate`): look at each cell's tracks and reject the ones that are not real
  molecules.
- **Tool 3, Analysis** (`run_analysis`): turn the tracks of every cell into one **TrackStruct**, then
  measure diffusion (MSD, D), confinement and photobleaching.

The window itself is `app/spt_analyze_app.m`. It also serves **Tool 4**, whose calculations are in
[`../tool3_contactsites`](../tool3_contactsites). The folder names are older than the tool numbers:
`tool2_analyze` holds Tools 2 and 3, and `tool3_contactsites` holds Tool 4. A project tracked in two
colours goes from Tool 3 to the other Tool 4, **dcSPT** ([`../tool3_dcspt`](../tool3_dcspt),
`run_twocolour`), which has a window of its own.

New to the code? Read **[../docs/HOW_TRACKING_WORKS.md](../docs/HOW_TRACKING_WORKS.md)** first. Then
type `help <name>` for any function below: the core ones start with **IN PLAIN WORDS**, **HOW TO CALL
IT** and an **EXAMPLE**.

## The folders, in the order the work happens

```
  tracks/<cell>_tracks_filtered.xml   (from Tool 1)
        │
        ▼
  1_project_files ──▶ 2_reference_channels ──▶ 3_curate_and_build ──▶ 4_diffusion ──▶ 5_bleaching
   which cells, and     which organelles,        reject bad tracks;      D, MSD,         how many dyes;
   where every file     and each spot's          build the TrackStruct   confinement     signal decay
   goes                 distance to them         analysis/<name>.mat

  6_two_colour   two colours of one cell: one clock, the registration record, each colour's
                 distance to the other (called by the build); one colour drawn in the other's
                 movie. dcSPT's pair analyses are in ../tool3_dcspt

  app      the window (Tools 2, 3 and 4) and the track viewer used for curating
  tests    automatic checks; run them with  spt_run_tests('tool2')
```

## What is a TrackStruct?

The one data structure every analysis reads. It is a **struct array with one element per cell**, saved
as `analysis/<name>.mat` (the variable is called `Tracks`). The fields you will use most:

| Field | What it holds |
|---|---|
| `Tracks(c).file` | the cell's name |
| `Tracks(c).matrix` | `frames x tracks x 3`: for each frame and track, the frame number, x (µm) and y (µm). `NaN` where that track has no spot in that frame. |
| `Tracks(c).MSD` | `lags x tracks`: each track's mean squared displacement curve (µm²) |
| `Tracks(c).allSpots` | every detection of the cell, tracked or not: `.FRAME`, `.X`, `.Y` |
| `Tracks(c).dist.mito`, `.dist.er` | each localization's signed distance to that organelle (µm; negative = inside) |
| `Tracks(c).intens` | brightness of each localization (mean / max / total) |
| `Tracks(c).frameInterval` | seconds per frame |

```matlab
S = load(fullfile(projectDir, 'analysis', 'TrackStruct.mat'));
T = S.Tracks(1);                    % the first cell
x = T.matrix(:, 5, 2);              % x of track 5 in every frame (NaN where it was not seen)
plot(T.matrix(:, 5, 2), T.matrix(:, 5, 3), '.-'); axis equal   % draw track 5
```

The full list of fields is in [../docs/EXPORTS_field_guide.html](../docs/EXPORTS_field_guide.html).

## What is in each folder

### `1_project_files` — which cells, and where every file goes

| Function | What it does |
|---|---|
| `cs_experiment_scan` | **The list of cells** across one or more project folders, with each cell's files, progress and calibration. The Experiment tab shows it. |
| `cs_experiment_status` | How far a cell has got (lamps and counts per stage), read from the files on disk. |
| `cs_experiment_file` | Where a project's experiment details (conditions, exclusions) are saved. |
| `cs_ana_path` | **Where in `analysis/` each kind of result is saved**, and where an existing file is. |
| `cs_ana_tidy` | Moves loose files of an old project into those subfolders. |
| `cs_active_trackstruct` | Which TrackStruct build is the one in use (`active_trackstruct.txt`). |
| `cs_config` | The pipeline's constants in one place: calibration (pixel size, field of view), folder names, file-name rules. |
| `read_calibration` | Pixel size and frame interval from the files' metadata. |

### `2_reference_channels` — the organelles, and the distance to them

| Function | What it does |
|---|---|
| `cs_channel_config` | **Which organelle channels the project has** (ER, mitochondria, or its own list in `channels.json`). |
| `cs_channel_dist` | **Each localization's distance to an organelle**, lined up with its x and y. |
| `cs_channel_mask` | The organelle mask in one frame. |
| `spt_page_map` | Which page of a mask movie goes with which tracked frame. |
| `cs_channel_fields`, `cs_channel_keys`, `cs_channel_has`, `cs_channel_boxed`, `cs_channel_colour`, `cs_channel_segspec` | Small helpers: field names, which channels exist, display colours. |

### `3_curate_and_build` — reject bad tracks, build the TrackStruct

| Function | What it does |
|---|---|
| `build_trackstruct` | **Build the TrackStruct from a tracks folder** in one call. |
| `TrackImporter_direct` | Reads the track files and computes steps, MSD, intensities and distances. |
| `cs_track_exclusions` | **The tracks rejected by hand** (`analysis/curation/track_exclusions.csv`), honoured by every measurement. |
| `cs_track_slice` | Keep only some tracks of a cell, in every field at once. |
| `ChrisPrograms` | TIFF reading for the build, standing in for the advisor's original helpers. |

### `4_diffusion` — how fast molecules move, and where they are held

| Function | What it does |
|---|---|
| `spt_fit_msd` | **D of one track** from the first lags of its MSD curve. |
| `spt_msd_sweep` | D for every possible fit window: how much the choice matters. |
| `spt_track_diffusion` | **D at every localization**, and where each molecule is confined. |
| `spt_confine_flags` | The confinement rule itself (used at build time and by the Build / Analyse tab). |
| `spt_step_states` | Where along each track D changes, and which diffusive state each stretch is in. |
| `spt_track_states` | Runs `spt_step_states` on a whole TrackStruct and stores the result in it. |
| `spt_quiver_tracks` | Draws every step as an arrow. |

### `5_bleaching` — photobleaching

| Function | What it does |
|---|---|
| `spt_bleaching` | **Per track**: how many dyes, and the background. **Per movie**: how fast the signal decays. |
| `spt_pbsa_steps` | Finds the sudden drops in one brightness trace. |

### `6_two_colour` — two colours of one cell

| Function | What it does |
|---|---|
| `spt_pair_clock` | Puts both colours' frames on one integer clock, the acquisition timepoint. It says whether the two are matched, subsampled, partial or disjoint. |
| `spt_channel_registration` | The record of how the colours were registered: done upstream (read from a RingTIRF log), a translation, an affine fitted from beads, or assumed. It lives in `channel_registration.json`. |
| `spt_partner_distance` | Each localization's distance to the other colour at the same timepoint, in `dist.<other>`. "Far" (5 µm) and "not imaged" (NaN) are kept apart. |
| `spt_pair_build` | Finds the colours of each cell in a build and pairs them both ways. `TrackImporter_direct` calls it. |
| `spt_pair_cells` | Which elements of a build are colours of one cell (`<cell>__<key>`). The one rule the build, the spot table, the players and the Pairs tab use. |
| `spt_pair_keys` | The other colours a build carries a distance to: what the Engagement and QC "near" lists offer. |
| `spt_pair_overlay` | The other colour placed in this colour's movie: at this colour's frame for the same timepoint, in this colour's coordinates (registered forwards or backwards). |
| `spt_pair_partner` | The same, from a build: what the players draw. |

These stay here because the build and the players of Tools 2–4 use them. dcSPT's pair analyses, which
only the dcSPT tool runs, are in [`../tool3_dcspt`](../tool3_dcspt).

### `app` — the window

| File | What it is |
|---|---|
| `spt_analyze_app` | The app of Tools 2, 3 and 4. Its first lines are a **map of the file**: which function builds which tab. |
| `spt_curate_app` | Opens that app in Curate mode (Tool 2). |
| `track_viewer` | The curation viewer inside Tool 2: play tracks, filter them, reject them. |
| `spt_experiment_panel` | The Experiment tab, shared by all four tools. |
| `spt_ui_white` | Gives the window a white background, for screenshots. |

## Using these functions without the app

```matlab
addpath('/path/to/SPTinMatlab'); spt_setup          % once per MATLAB session
Tracks = build_trackstruct(fullfile(projectDir, 'tracks'), 'Save', false);
ex = cs_track_exclusions('load', projectDir);       % the tracks rejected in Tool 2
Tracks = cs_track_exclusions('apply', ex, Tracks);
T = spt_track_diffusion(Tracks(1));                 % D at every localization of cell 1
```

Example 3 in [`../examples`](../examples) builds a TrackStruct from simulated tracks and runs
`spt_track_states` on it.
