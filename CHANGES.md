# What changed in SPTinMatlab v3

v3 is the version on GitHub (`c647262`, "Link dcSPT now that it is published") plus:

- `1e676a5`: each tool in numbered stage folders, the motion-model linker and its tests.
- `123a22e`: two colours of one protein.
- The 2026-12-02/03 work: calibration from a file, new defaults, a faster two-colour check,
  frames per mask page and smaller fixes.

All of it is on branch `dual-color-tracking`.

---

## If you used the earlier version, read this first

### 1. The defaults changed, so a default run now gives different tracks

| Setting | Before | Now |
|---|---|---|
| Top % (detection threshold) | 6 | **20** |
| Spot diameter | 0.5 µm | 0.5 µm |
| Detector | Single frame | **Multi-frame** |
| Linker | LAP (distance) | **Motion model**, tracks end *Balanced* |
| Link distance | 0.8 µm | **0.5 µm** (a hard cap for the motion model) |
| Max gap distance | 1.4 µm | 1.4 µm (not used by the motion model) |
| Max gap | 1 frame | **4 frames** |
| Link mode | ER-penalty, λ 3 | ER-penalty, λ 3 |
| Export: min length | 50 spots | 50 spots |
| Export: crowding | (no filter) | **mean ≤ 3 other spots within 2 µm** |

All of them are in one `DEF` struct at the top of `tool1_track/app/spt_app.m`. The "Run all @ Top N%"
button follows `DEF.topPct`. To reproduce an earlier analysis, set the old values on the tabs, or
compare with the earlier run's `_settings.txt`. Every run still records every setting there.

**Why the change:** the motion model made fewer wrong links in both checks so far:

- **Simulations with known tracks:** links right 95.7 % with LAP, 96.3 % with the motion model.
  Multi-frame detection raised recall from 0.65 to 0.80, at precision 0.998.
- **One real two-colour cell** (two-colour check, below): inside the tracks long enough to export,
  15.7 % of links were wrong with LAP and 11.6 % with the motion model.

### 2. Files moved into stage folders, and `spt_setup` puts them on the path

Each tool now has numbered stage folders, an `app/` folder, a `tests/` folder and its own README:

```
tool1_track          1_read_files  2_detect  3_link  4_measure  5_run_and_save  6_simulate_and_check
tool2_analyze        1_project_files  2_reference_channels  3_curate_and_build  4_diffusion  5_bleaching
tool3_contactsites   1_find_sites … 7_landscape
```

Call `spt_setup` once instead of `addpath`-ing folders. The launchers (`run_track`, `run_curate`,
`run_analysis`, `run_contactsites`) do this themselves. `run_analyze.m` is gone; use `run_analysis`.

### 3. The fallback calibration comes from a file, never from the code

A cell whose movie carries no pixel size or frame time used to get numbers written into the code, in
several places. Now `spt_default_calib(projectDir)` reads them from the first `cs_calib.mat` it finds:

1. the project's `analysis/`
2. the project's `tracks/`
3. the project folder itself
4. the toolkit's `config/cs_calib.mat` (moved there from the top folder)

A value none of them supplies is NaN. A cell left without a calibration is skipped, with a line in
the log, instead of being tracked at a guessed scale. Tools 1–3 all use this one rule.
`spt_default_calib_smoke` fails if a calibration literal reappears in the code.

### 4. Masks imaged less often than the movie: say how many frames share a page

When the ER and mito are imaged once every 2 (or 3) SPT frames, the masks have half (a third) the
movie's pages. The run always matched them correctly: SPT frame *t* reads mask page `ceil(t/N)`.
Before this, though, the viewers and the contact-site picker read page = frame. On such a project
they showed the wrong mask, and the picker searched for sites inside the wrong ER.

Now the project says N once, and every tool reads the same page:

- **Where it lives:** `"sptFramesPerMaskPage": 2` in the project's `channels.json`.
- **Setting it:** pick the number on Tool 1's Detect tab (**organelle /** under the interleaved
  options), or call `spt_frames_per_mask_page(projectFolder, 2)`. Opening the project restores it;
  `auto` removes it.
- **Who follows it:**
  - **Tool 1:** the run, the Detect preview and the track player.
  - **Tools 2–4:** the Curate overlay, the QC and vectors panels, the track player, and the
    contact-site picker.
- **A project that declares nothing** behaves exactly as before, so no reported number moves.
  Tool 1 shows when `auto` finds more than 1 and the other tools would disagree.
- **Copying masks** up to the movie's length is no longer needed.

---

## New in Tool 1 (tracking)

**Linking**
- **Motion-model linker** (`spt_track_mc`). Each track keeps its own estimate of how far its
  molecule moves. A track may end. Gaps are decided in the same assignment as ordinary links.
  "Tracks end" sets how readily a track ends:
  - Strict = 0.999
  - Balanced = 0.9999
  - Lenient = 0.99999
- **Motion + continuity.** As above, but a track that missed a frame may not take a spot that a
  track seen in the previous frame was nearer to.

**Detection**
- **Multi-frame detector** (`spt_detect_mf` + `spt_hysteresis`): a weak spot is kept only if a
  neighbouring frame backs it up.
- **Leak subtraction** (`spt_bleed_bg`, Detect tab › "leak": subtract). On the frames picked in
  "on frames", the median of the nearby contaminated frames is subtracted before spots are found,
  and the threshold is raised where that leak was bright. It removes the round mitochondrial lobes
  the shape gates keep. On 250408_VAPB_FFAT_007, spots sitting still on the mitochondria fell from
  22.7 to 0.3 per frame; spots off them went from 145 to 138. Off by default; re-run a cell to use it.
  With it on, the preview draws the frame with the leak taken out, as the detector sees it.
- **The spots / frame trace counts as the run detects.** It applies the leak subtraction and the
  ridge, width tests on the frames picked in "on frames", and samples pairs of neighbouring frames,
  one line per parity when the tests act on one. It used to take every 66th frame of a 7860-frame
  movie with neither: an even step, so it stayed on one parity for ~1600 frames at a time and drew
  steps that were only the parity changing. On FFAT_006 it now reads 159 (odd) and 144 (even).
- **Auto threshold** (`spt_auto_threshold`, Detect tab › Threshold › "Auto (% noise)"). The lowest
  threshold at which no more than a chosen share of the spots (1% by default) are noise. The noise
  is measured in each cell's own frames: the background kept, the rest replaced by random noise of
  the spread measured in each 16 × 16 block, then detected exactly as the run detects (leak
  subtraction, ridge and width tests, raised bar). Every cell then has the same share of false
  spots, whatever its density or brightness. With it come the spots per frame, the noise per frame,
  and how often a spot is found again within 3 px in the next frame, against noise and chance.
  On simulated movies at 1%, F1 was within 0.003 of the best threshold's on ordinary, sparse,
  dense and leak movies; Top 40% on the same movies ranged 0.49–0.90. It needs about 4 s per cell;
  a new target is read off the same measurement at once. The run measures it for cells that were
  not previewed, and the settings file and `detection_summary.csv` record it. On FFAT_006 with the
  leak subtracted and ridge 2 it shows the even frames' spots at threshold 15.1 as ~21% noise
  (odd: 1.9%), which the spots-per-frame balance between the parities had hidden.
- **The Detect tab's threshold setting applies to every cell** (2026-12-05). The mode and its number
  (Top %, Quality ≥, Auto % noise) are what "Run this cell" and "Run all ticked" use for every cell;
  with two colours, each colour has its own. Each cell still gets its own threshold from its own
  frames. A previewed cell keeps its previewed threshold only if it was measured under the same mode
  and number. Before, a cell you had previewed kept its own mode and number: on 250408_VAPB_FFAT_006,
  previewed once at Top 50 %, the tab was set to Auto, but that cell still ran at Top 50 %. Opening a
  cell also switched the tab back to that cell's setting; it no longer changes the tab. The Track tab's
  `det:` readout shows the setting the next run uses. Test: `spt_app_threshold_policy_smoke`.
- **"thr from" odd or even pools those frames as the run detects them** (`spt_pool_quality`
  `parity`). It used to renumber them 1, 2, 3…, so with the tests "on frames" even and the
  threshold from odd, every other odd frame was ridge-tested: on FFAT_006 the threshold at top 40%
  came out 11.25 instead of 10.8. "All frames" was not affected.

**Movies and timing**
- **Frame times from a file** (`spt_frame_times`), for movies whose pages were not evenly spaced.
  `T_s` in the outputs is then each frame's real time.
- **ER masks imaged less often than the movie:** `spt_seg_every` maps each SPT frame to its mask
  page, even when the movie stops partway through its last cycle (4198 frames over 200 mask
  pages = 21).

**Steps along the ER**
- With ER-geodesic linking, the spots CSV gains `GEO_STEP_UM`, the step length along the ER, and
  `GEO_DIM`, which says whether the ER there behaves as a tubule (1-D) or a sheet (2-D).

**Export and running**
- **Crowding filter on export:** the mean number of other detections near each track
  (`spt_track_crowding`).
- **Parallel runs:** "Run all" runs cells on parallel workers (`spt_run_cell`).
- **`run_track(projectFolder)`** opens a project with its folders filled in and its first cell on
  the Detect tab.

**Command-line checks** (no button yet):
- `spt_simulate`: a movie with known tracks, optionally on an ER network with contact sites.
- `spt_synthetic_check`: runs the whole chain on a simulated movie and scores it against the truth.
- `spt_link_sweep`: ranks linking settings on a simulation calibrated to a real cell.
- `spt_track_score`: scores tracks against a known answer.
- `spt_motion_demo` and `spt_motion_movie`: show what the motion model does differently from LAP.

**Display only:** a noise-reduced view and video that keep each frame only where spots were found
(`spt_noise_reduction`). This never feeds the analysis.

## New: two colours of one protein

This is for one protein labelled with two dyes, each colour tracked on its own on the same cells. Two
*different* moving proteins are still [dcSPT](https://github.com/obaralab/dcSPT)'s job.

- **Layout.** `spt1/` and `spt2/` beside `er_seg/` and `mito_seg/`, with the same cell under the same
  file name in both, are two colours with nothing to declare. Any two folders also work: the Match
  tab has an SPT 2 field beside SPT 1, and Scan saves the pair in `tracked_channels.json`.
- **Masks.** Both colours use the cell's ER and mito masks.
- **Tracking.** Each colour keeps its own Detect settings, since the two dyes differ in signal to
  noise. Pick the colour on the Cell row.
  - "Run both colours" tracks every cell in each colour, into `<cell>__spt1_*` and `<cell>__spt2_*`.
    It ticks itself when a two-colour project opens.
  - The run is counted as "N cells × 2 colours".
- **The two-colour check.** A molecule keeps its dye for life. So when both colours are pooled and
  tracked together, every link that jumps colour is certainly wrong, and the check turns those
  jumps into a wrong-link rate.
  - It runs on your setting and the 8 settings that each change one thing.
  - It uses 300 frames from the middle of the movie, with the settings in parallel: about a minute.
  - It registers the colours first, then ranks the settings by wrong links inside long tracks.
  - On simulations with known tracks it lands within 2–9 % of the true number at equal colour shares.
- **Tools 2–4.** Each colour is a cell of its own, with its own movie and the cell's masks.
  `spt_movie_folder` and `spt_movie_path` are the one rule all four tools use to find a cell's movie.

### Each colour's own pages and time origin, all the way to Tool 4 (2026-12-05)

Tool 1 records, on each colour's tracks XML, which pages of the stack its frames are
(`frameStride`, `frameOffset`) and when its first frame was (`t0`). The later files and tools
dropped that. They now keep it, and **`spt_time_base`** is the one rule for reading it and for
turning a frame into a page or a time into a frame.

- **Filtered and curated files keep it.** `_tracks_filtered.xml` and `_tracks_curated.xml` (Tool 2,
  open cell and batch) carry the same root attributes as Tool 1's XML.
  - The filtered file's `frameInterval` is the raw file's. It used to be worked out as
    `median(T/FRAME)`, which is too large once `t0` > 0.
  - Each curated spot keeps the time Tool 1 wrote. Curation used to write `T = FRAME × dt`, which put
    the colour on the even pages back at t = 0.
- **The build records it.** `Tracks(k).timeBase` has `channel`, `t0_s`, `frameStride`,
  `frameOffset`, `times`, `dt_s` and `src`. Builds made before this still load: the apps read the
  cell's files in `tracks/` instead.
  - In seconds mode `allSpots.FRAME` is on the same clock as the track matrix, so "other spots this
    frame" finds the other spots of a colour that starts one page late.
  - An edited project frame interval that replaces a colour's own (a strobed colour) now warns
    (`TrackImporter_direct:editedDtColour`).
- **Every player reads the colour's own page.** Tool 1's and Tools 3–4's players, Tool 2's viewer,
  the Dwell backdrop and the spot-intensity trace read frame f from page `offset + 1 + f × stride`.
  They used to read page f + 1, which is the other colour's page in an interleaved stack. The player
  counts the colour's frames, not the stack's pages. In a seconds build the frame is
  `round((t − t0)/dt)`, or, when the frames came from a frame-times file, the frame whose own time
  it is (`timeBase.tFrame`). The build records which unit it used (`timeBase.unit`), and the apps
  believe that over the Time unit dropdown.
- **Colour 2 gets its own movie** in Tools 3–4. With `spt1/` + `spt2/`, the build's movie lookup
  handed colour 2 the colour-1 movie: the track and site players, spot intensity and the QC panel
  showed the wrong colour. With `Ch1/…_ch1.tif` + `Ch2/…_ch2.tif` they found no movie.

Test: `tool2_analyze/tests/spt_two_colour_timebase_smoke.m`.

### Each colour's distance to the other, on one clock, once registration is recorded (2026-12-05)

The build now gives each colour of a two-colour cell its distance to the other colour, in the place
every distance tool already reads. `cs_mito_engage`, `cs_track_occupancy`, `cs_zone_kinetics` and the
Tool 4 dwell machinery take it with `key` set to the other colour (`'ch2'`), unchanged. The new
functions are in `tool2_analyze/6_two_colour/`.

- **One clock for both colours** (`spt_pair_clock`). Each colour's frames are put on the
  acquisition timepoint, worked out from the pages Tool 1 records, as dcSPT does from slice labels.
  Two colours are compared at the same integer timepoint, never at "close enough" seconds.
  - An interleaved pair is *matched*: frame f of each is timepoint f, one page apart.
  - Two stacks at one rate (RingTIRF's two halves) are *matched*, with no offset recorded.
  - A colour on every 4th page beside one on every 2nd, or a 20 ms stack beside a 10 ms one, is
    *subsampled*.
  - Rates that are not a whole multiple of each other (10 ms against 15 ms) are refused, with the
    reason.
- **No registration, no distance** (`spt_channel_registration`). An uncorrected offset between two
  colours is about the size of what is measured, so a cell gets partner distances only when
  `<project>/channel_registration.json` says how its colours were registered. There is a project
  default, and a record per cell wins for that cell. Each record keeps its residual for the figure
  legend. There are four kinds:
  - `upstream`: done before tracking. `'fromLog'` reads a RingTIRF `<movie>_log.txt` (the bead model,
    its leave-one-out error and the refined shift).
  - `translation`.
  - `affine`: fitted from bead pairs with `'fit'`, with a leave-one-out error.
  - `assumed`: an explicit "taken as registered", which every output then says.
- **Three answers, kept apart** (`spt_partner_distance`). Per localization:
  - the distance to the other colour's nearest localization at the same timepoint;
  - `farUm` (5 µm) where the other colour was imaged with nothing that near. This is a finite value,
    so it counts as "not near" everywhere;
  - NaN where the other colour was not imaged at that timepoint (subsampled, or past the end of its
    movie). This is unmeasured: every consumer already leaves NaN out of both numerator and
    denominator.

  `Tracks(k).pairing.<other>` keeps the rest:
  - a status code per localization, the partner's track and TRACK_ID, and the timepoint gap used;
  - the clock's relation, the registration and one paragraph that says it all.

  `'nearest'` (an option) takes the other colour's frame up to `maxGapTp` timepoints away for a
  subsampled colour, and records the gap.
- **The build pairs the colours** (`spt_pair_build`). It does this at the end of every build:
  `<cell>__ch1` with `<cell>__ch2`, both ways.
  - A cell without a recorded registration gets no distance, a reason in `pairing`, and one
    warning (`TrackImporter_direct:noRegistration`).
  - `'Pairs', false` turns pairing off; `'PairOpts'` sets the options above.
- **Exact frames on uneven times.** A seconds build of a movie whose frames came from a frame-times
  file (RingTIRF movies skip the organelle frames) turned each time back into a frame with one
  interval. That was off by a frame after each skipped slot, so it is replaced by the lookup above.
  Tool 1's XML root also records the colour's frame count (`nFrames`), which tells "past the end of
  its movie" apart from "nothing seen".

Test: `tool2_analyze/tests/spt_two_colour_pairs_smoke.m`.

### dcSPT's pair analyses, run on a build (2026-12-05)

The pair analyses of dcSPT now run inside this pipeline, on the two colours of a built cell. They
are in `tool3_dcspt/1_pair_analyses/` (the dcSPT tool, below), with dcSPT's method, numbers and
tests, under names of their own so that both toolkits can be on one path.

- **One table for both colours** (`spt_pair_spots`). `D = spt_pair_spots(Tracks, 'cellA',
  projectDir)` puts the cell's two colours into the spot table the analyses take:
  - one row per tracked localization, with a track id unique across the two colours;
  - the acquisition timepoint from the clock above, so a subsampled colour keeps its gaps;
  - coordinates registered by the project's record, and refused without one, unless
    `assumeRegistered` is passed, which `D` then says;
  - `D.dt`, the seconds per timepoint, for the kinetics and the HMM.
- **The analyses**, each named for what it does:
  - `spt_pair_steps` and `spt_pair_drift`: the steps of every track by timepoint, with the motion
    the whole field shares taken out;
  - `spt_comotion` and `spt_comotion_null`: whether nearby tracks move together, against the
    far-field and time-shifted nulls;
  - `spt_pair_kinetics`: how fast a colour-1 and a colour-2 molecule come together and part
    (Schmitt trigger, Kaplan–Meier, censored ends);
  - `spt_pair_hmm`: bound or free, frame by frame, from how a pair's separation moves;
  - `spt_pair_events`: each pair's story in plain words, and the same pooled over cells.
- **Not here:** dcSPT's `dc_track_ends` and `dc_spot_intensity`, which read pixels through its own
  data model. Without them a track that stops is counted as censored, with why it stopped marked
  "not checked". Its viewers (`dc_comotion_view`, `dc_pair_panel`) wait for the UI.

Tests: `spt_comotion_smoke`, `spt_pair_kinetics_smoke`, `spt_pair_hmm_smoke` and
`spt_pair_events_smoke` (dcSPT's, with the same values), and section 7 of
`spt_two_colour_pairs_smoke` (from a build to events).

### The dcSPT tool: Tool 4 for two tracked colours (2026-12-05)

- **A new tool, `run_twocolour`.** After Tool 3's build, a project goes to Contact sites
  (`run_contactsites`) for one tracked colour, or to dcSPT for two tracked colours of the same cells.
  It has its own window with three tabs: Experiment, Pairs (below, moved from Tool 3) and dcSPT
  files (next entry).
- **Why `run_twocolour` and not `run_dcspt`:** dcSPT's own launcher is `run_dcspt.m`. With both
  toolkits on the path, one would hide the other.
- It reads the project's active build. Its Build list can read another build in this window
  without changing the active one; ↻ reads it again after a rebuild.
- **Its code** is in `tool3_dcspt/`: the pair analyses in `1_pair_analyses/`, the window and the
  Pairs tab in `app/`, the tests in `tests/` (`spt_run_tests('dcspt')`). What the build and the
  players of Tools 2–4 need stays in `tool2_analyze/6_two_colour/`.
- **Tool 3 no longer has a Pairs tab.** It is Experiment | Build / Analyse again.

Test: `spt_split_smoke` (the window's tabs) and section 7 of `spt_two_colour_ui_smoke` (the window
on a project, driving the Pairs tab).

### dcSPT projects open here, and dcSPT's two-colour TrackStruct is written (2026-12-05)

- **A dcSPT project pairs.** dcSPT names a cell's colours `<cell>_c1` and `<cell>_c2`, with one
  underscore. `spt_pair_cells` now reads that as well as `<cell>__<key>`, taking the key from each
  file's own colour, so a cell called `A_2` stays `A_2`. Curate finds the other colour of a dcSPT
  cell, as it does for `<cell>__<key>`.
- **A "dcSPT files" tab** in the dcSPT tool:
  - says what a dcSPT project holds: its cells, their colours, which are curated, whether a
    registration is recorded (dcSPT does none) and the active build;
  - checks, cell by cell, that this pipeline's timepoint for every tracked localization is dcSPT's
    TIMEPOINT less one. Where it is not, the cell's pairs would be on the wrong frames, and the tab
    says so and does not write;
  - writes dcSPT's two-colour TrackStruct from the build: one element per cell, colour 1's tracks
    first, `isCh2` marking colour 2's, on the shared timepoint, registered. It goes to
    `analysis/dual/TrackStruct_dual.mat`. An "assume registered" box writes cells that have no
    registration recorded, and the file says which.
- **New functions** in `tool3_dcspt/2_dcspt_files/`: `spt_dcspt_project` (read, clock) and
  `spt_dcspt_trackstruct` (the struct, and `'write'`).
- **Checked against dcSPT itself.** On one real cell, all 256 tracks matched dcSPT's own
  `dc_trackstruct` from the same files, and the clock agreed at all 9,910 tracked localizations.

Test: `tool3_dcspt/tests/spt_dcspt_files_smoke.m`. It compares with dcSPT's `dc_trackstruct` when
dcSPT is found beside the repository or at `DCSPT_ROOT`.

### Two colours on screen: Curate, the players, the channel lists and a Pairs tab (2026-12-05)

- **The other colour in Curate.** Opening one colour of a two-colour cell finds the other in the
  same folder.
  - An "Other: ch2" toggle draws its tracks on the overview in cyan.
  - In the selected-track panel, its spots at the frame on screen are ringed, with short trails.
  - The panel title says how many are there, or that the other colour was not imaged at this
    timepoint.
  - The spots are placed at this colour's frame for the same timepoint, and moved by the project's
    registration record into this colour's coordinates. Without a record they are drawn as tracked,
    and the label says "NOT registered".
- **The other colour in the players.** The QC player (Tool 3) and the Sites player (Tool 4) draw it
  as open circles, under a toggle named for it.
- **In the channel lists.** The Engagement zone and the QC "near" filter offer the other colour
  ("ch2"), next to the organelles. The distance is to its nearest spot at the same timepoint.
- **A Pairs tab** (now in the dcSPT tool, above). It runs the pair analyses on one cell, or on all
  of them, and shows:
  - co-motion against separation, with its null;
  - how long pairs stay together, against chance and the two-state model;
  - every pair's events in a table; picking a row draws that pair's separation over time.

  Export writes `analysis/pairs/`. Run all also pools the events over cells.
- **New functions** in `tool2_analyze/6_two_colour/`:
  - `spt_pair_overlay`: the other colour placed in this one's movie;
  - `spt_pair_partner`: the same, from a build;
  - `spt_pair_cells`: which elements are colours of one cell, the rule used everywhere;
  - `spt_pair_keys`: the other colours a build carries a distance to.

  `spt_channel_registration('inverse')` turns a record round.
- **The analysis window had reached the size MATLAB can parse.** It now keeps the two-colour helpers
  outside its nested functions. The limit counts nested functions (about 327), not lines.
- **The Engagement tab is in its own file**, `tool3_contactsites/app/spt_engage_tab.m`, as Compare
  is. It works as before. The analysis window has room for 18 more nested functions, up from 5
  (`docs/DUAL_COLOUR_PLAN.md` §7.3).

Test: `tool2_analyze/tests/spt_two_colour_ui_smoke.m`.

## New in Tools 2 and 3 (analysis)

- **Parallel workers** (`spt_par_map`), with the Parallel Computing Toolbox. The answers are the
  same as one cell at a time. `setpref('SPTinMatlab','parallel',false)` turns them off.
  - Tool 3's build runs one cell per worker and reads the tracks XML as text
    (`spt_read_tracks_xml`). 16 cells: 555 s before, 68 s now (103 s when the workers start).
  - Tool 2's batch filter runs one cell per worker (`spt_curate_batch_cell`). The open cell and the
    batch share `spt_curate_ops`, so they keep the same tracks.
  - Tool 4 reads the mask stacks on the workers when the picker first opens. The diffusion map
    (`cs_tessellate`) stays one cell at a time by default: its k-means already uses every core, and
    12 workers took 133 s against 111 s.
- **Diffusive states:**
  - `spt_track_states` adds a state and a confinement ratio to every localization.
  - `spt_step_states` gives D at every step and where it changes.
- **Contact sites:**
  - **A new default detector, Peaks** (2026-12-05; `cs_detect` method `'peaks'`). A site is a local
    maximum of the 60 nm density at least 6× the median density over the VISITED ER (the support
    pixels the molecules reached), one per maximum 150 nm apart, with at least 2 tracks in its
    150 nm disc (min tracks now defaults to 2). The cut-off is the spinner, 1–100.
    - **Why:** checked against an advisor's 307 hand-picked VAPB sites (24 cells). 99% sit on a
      density maximum. At 6× with 2 tracks it finds 87% of the hand sites that had 2+ tracks (78% of
      all) and reports about three sites per hand-picked one, on purpose. The old default (1.6× a
      local background) passed about 260 sites per cell there, 4% of them hand-picked.
    - **The background does not move with the mask.** `minEnrich` divides by the support median,
      so a filled outline or ER mask changes its scale (the same sites needed 25–32× there); the
      visited median does not.
    - Calibrated on whole-movie maps. A short window has fewer localizations; check the cut-off there.
    - Test: `tool3_contactsites/tests/cs_detect_peaks_smoke.m`.
  - `cs_confine_sites` finds sites from what molecules do: confined episodes, chained in space and
    time, seen in at least 2 tracks.
  - `cs_dwell_manual` keeps visits marked by hand on the distance-to-centre plot.
  - `cs_diffusion_landscape` draws one site as the published figure does.
- **Along-ER D:** `spt_track_diffusion(T, struct('steps','er'))` uses the along-ER step lengths. It
  is off by default: a tubule step is 1-D, so D comes out about twice the 2-D value.
- **Exports and tidying:**
  - `spt_export_tracks` writes one CSV per cell, one row per localization.
  - `cs_ana_tidy` sweeps loose files in an analysis folder into their places.
  - `spt_ui_white` puts the app on white, for slides.
- **Channel config:** Tool 1 now reads `channels.json`'s mask folders and name endings, as Tools 2–4
  already did.

## Fixes

- Tool 1's track player showed mask page = frame even when the run had used one page per 2
  frames; it now shows the page the run measured against (that cell's `_settings.txt`).
- The Detect preview no longer crashes on a blank page (`spt_detect` returned no rejects list).
- The Colour picker shows on the Detect tab, not only on Track.
- The run log describes the motion linker's settings, not LAP's, when the motion model is used.
- The two-colour check's worker pool grows to fit the settings, instead of staying at the size of the
  first job.
- Tool 2's batch filter failed on a cell with exactly one track ("All table variables must have the
  same number of rows").
- The track player's title no longer runs a two-colour cell's name (`cellA__ch2`) through TeX, which
  warned and drew it wrong.

## Tests, examples and docs

- **Tests:** `spt_run_tests` runs every `*_smoke.m` and prints PASS / SKIP / FAIL.
  - On 2026-12-03: **95 passed, 16 skipped, 0 failed**.
  - The skipped tests need real datasets that are not on every machine.
  - `spt_run_tests('tool1')` runs only Tool 1's tests.
- **Examples:** `examples/` has three worked scripts:
  1. simulate and track;
  2. track one real cell from the command line;
  3. steps along the ER, states and sites.
- **Docs:**
  - `docs/HOW_TRACKING_WORKS.md`: a guide to the tracking code for new users.
  - `docs/NEW_TRACKING_AND_STATES.md`: the new tracking features, with what was measured.
  - `docs/help.html`: covers the two-colour layout, the defaults and the fallback calibration.
