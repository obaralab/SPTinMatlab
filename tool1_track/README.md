# Tool 1 — the code that finds and tracks molecules

This folder holds everything Tool 1 does: read a movie, find the spots in every frame, join them
into tracks, measure them, and save the result. The **Track app** (`run_track`) is a window on top
of these functions; you can also call them yourself (see [`../examples`](../examples)).

New to the code? Read **[../docs/HOW_TRACKING_WORKS.md](../docs/HOW_TRACKING_WORKS.md)** first. It
explains the ideas, the words, and the bits of MATLAB you need.

## The folders, in the order the work happens

```
  movie (.tif) + ER / mito masks
        │
        ▼
  1_read_files ──▶ 2_detect ──▶ 3_link ──▶ 4_measure ──▶ 5_run_and_save ──▶ tracks/<cell>_spots.csv
   which files     find the     join spots   steps along    run all of it        tracks/<cell>_tracks.xml
   go together;    spots in     into tracks  the ER;        on one cell;
   read them       each frame               crowding       write the files

  6_simulate_and_check   fake movies with a known answer, to test and tune everything above
  app                    the Track app's windows
  tests                  automatic checks; run them with  spt_run_tests('tool1')
```

**Start reading at** `5_run_and_save/spt_process_cell.m`. It runs the whole pipeline on one cell in
seven named steps, and each step calls the functions in the folders below. Every core function
starts with an **IN PLAIN WORDS** block, then **HOW TO CALL IT** and an **EXAMPLE**; the expert
notes come after a **DETAILS** line. Type `help spt_track_mc` (any name) to read that block.

## What is in each folder

### `1_read_files` — which files belong together, and reading them

| Function | What it does |
|---|---|
| `spt_match` | Pairs each SPT movie with its ER and mitochondria masks, by file name. Start here. |
| `spt_tiff_pages` | Reads pages of a big TIFF quickly (opens it once). |
| `spt_tiff_calib` | Pixel size and frame interval stored in a TIFF (ImageJ style). |
| `spt_load_seg` | Loads a mask movie as true / false images. |
| `spt_frame_times` | Reads a file giving the real time of every page (uneven frame rates). |
| `spt_project_calib` | The calibration of a whole project, from the most trustworthy source. |
| `spt_pixel_size`, `spt_tiff_labels`, `spt_seg_labels`, `spt_seg_fg_label` | Smaller readers used by the above. |
| `spt_channel_token`, `spt_channel_stem`, `spt_tracked_channels`, `spt_settings_match` | File-name rules for two-colour projects. |
| `spt_colour_path` | Where a colour's own stack is, when each colour is its own file (`spt1/cell.tif` → `spt2/cell.tif`, `Ch1/cell_ch1.tif` → `Ch2/cell_ch2.tif`). |
| `spt_movie_folder`, `spt_movie_path` | Where a project's movies are (`spt/`, or `spt1/` for two colours by folder), and the movie behind a cell name (`002__spt2` → `spt2/002.tif`). Every tool asks these. |
| `spt_seg_every` | How many SPT frames share one ER/mito mask page, from the page counts (4198 frames over 200 pages = 21). |
| `spt_interleave_check` | Warns if a movie is really two colours mixed page by page. |

### `2_detect` — finding the spots

| Function | What it does |
|---|---|
| `spt_dog` | Makes spots stand out from the background (difference of Gaussians). |
| `spt_detect` | Finds the spots in one frame: position and quality. **The single-frame detector.** |
| `spt_detect_mf` + `spt_hysteresis` | **The multi-frame detector**: weaker candidates, kept only if a neighbouring frame backs them up. |
| `spt_measure` | Mean / max / total brightness of each spot. |
| `spt_pool_quality` | Spot qualities from sample frames, used to set the threshold ("keep the top 6%"). |
| `spt_psf_fit` | Fits each spot's shape (used to split two overlapping spots). |
| `spt_ridge`, `spt_skel_align` | Optional filters against mitochondria leaking into the SPT channel. |
| `spt_spot_intensity`, `spt_count_per_frame` | Brightness with background removed; spots per frame. |

### `3_link` — joining spots into tracks

| Function | What it does |
|---|---|
| `spt_track` | **LAP tracker**: link to the nearest spot within a distance, then close gaps. |
| `spt_track_mc` | **Motion-model tracker**: each track learns how far its molecule moves; tracks may end. With `continuity` on (app: "Motion + continuity"), a track that missed a frame may not take a spot a nearer neighbour was already on a frame ago. |
| `spt_link_cost`, `spt_link_cost_geo` | The cost of each possible link (straight, or along the ER). |
| `spt_er_support`, `spt_on_er`, `spt_seg_off_fraction` | The one definition of "on the ER". |

### `4_measure` — measuring the tracks

| Function | What it does |
|---|---|
| `spt_geo_steps` | How far each step went **along the ER**, and the path. |
| `spt_track_crowding` | How many other spots were near each track (a mislinking risk). |

### `5_run_and_save` — the whole pipeline, and the files it writes

| Function | What it does |
|---|---|
| `spt_process_cell` | **Runs everything on one cell.** Read this first. |
| `spt_run_cell` | One cell from start to finish, files saved: what each parallel worker runs for "Run all ticked". |
| `spt_write_outputs` | Saves `<cell>_spots.csv` and `<cell>_tracks.xml`. |
| `spt_write_settings` | Saves `<cell>_settings.txt`: every setting the run used. |
| `spt_filter_read`, `spt_filter_write`, `spt_append_filter_settings` | The Track & filter tab: keep only some tracks. |
| `spt_append_detection_summary` | One summary row per cell in `detection_summary.csv`. |

### `6_simulate_and_check` — testing and tuning with fake movies

| Function | What it does |
|---|---|
| `spt_simulate` | A fake movie with a known answer (optionally on an ER network with contact sites). |
| `spt_track_score` | Scores detections and tracks against that answer. |
| `spt_synthetic_check` | One command: runs the whole chain on a fake movie and prints PASS / FAIL. |
| `spt_link_sweep` | Which link distance and max gap suit **your** cell. |
| `spt_two_colour_check` | **Mislink rate on real data**: one protein in two colours, pooled and tracked; links that jump colour are certain mislinks, and the total follows from them. |
| `spt_motion_demo`, `spt_motion_movie` | Figures and a video showing LAP and the motion model side by side. |
| `spt_method_compare` | Compares the three ER linking modes on one cell (used by the app). |

### `app` — the Track app's windows

`spt_app` (the app itself), `spt_compare_app` (the linking-method comparison window),
`spt_track_movie` (the embedded track player), and display helpers `spt_axes_policy`,
`spt_ij_auto`, `spt_stack_range`.

For **showing** movies: `spt_nr_frame` (one frame kept only round its detected spots, haze and
camera noise removed) and `spt_noise_reduction` (the whole movie: a noise-reduced stack, its
settings and an MP4 preview). They are the method of `RingTirfProcessing/07_visualization`,
using the tracking run's own detections. Never measure on their output.

### `tests` — automatic checks

One `*_smoke.m` file per feature. Each builds a small example, runs the code, and stops with an
error if anything is wrong. Run them all after changing code:

```matlab
spt_run_tests('tool1')      % about 2 minutes
```

Some print `SKIP`: they need a real dataset that is not on your computer.

## The path

MATLAB finds a function only if its folder is on the **path**. The launchers (`run_track` etc.)
and `spt_setup` add this folder *with all its subfolders* (`addpath(genpath(...))`). If you see
`Undefined function 'spt_...'`, run `spt_setup` from the toolkit's top folder.
