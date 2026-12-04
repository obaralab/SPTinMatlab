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
