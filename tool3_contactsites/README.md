# tool3_contactsites — the code of Tool 4 (Contact Sites)

Tool 4 (`run_contactsites`) finds **contact sites**, places where the molecules gather on the ER
(often where it touches a mitochondrion), and measures how molecules behave there: how long they
stay, whether they are slowed, and how that differs between conditions.

It starts from a **TrackStruct** built by Tool 3 (see [`../tool2_analyze`](../tool2_analyze)). Its
window is the shared app `../tool2_analyze/app/spt_analyze_app.m`; this folder holds the calculations,
plus the windows and tabs that have a file of their own (`app/`). The folder name is older than the tool
numbers: `tool3_contactsites` holds **Tool 4**.

New to the code? Read **[../docs/HOW_TRACKING_WORKS.md](../docs/HOW_TRACKING_WORKS.md)** first. Then
type `help <name>` for any function below: the core ones start with **IN PLAIN WORDS**, **HOW TO CALL
IT** and an **EXAMPLE**.

## One folder per tab, in the order of the tabs

The app's tabs run left to right, and so do the folders:

```
  TrackStruct (Tool 3)
        │
        ▼
  1_find_sites ──▶ 2_refine_outlines ──▶ 3_map_sites ──▶ 4_dwell ──▶ 5_engagement ──▶ 6_compare_and_export
  Contact sites    Refine                Sites           Dwell        Engagement        Compare
  density images;  an outline round      which tracks    how long     are molecules     pool the cells
  where molecules  each site; edit it    visit each      they stay    slowed at the     by condition;
  gather                                 site; measure                organelle?        hand the data on

  7_landscape   Landscape tab: maps of D across the cell and around each site
  app           the Contact sites picker, the Compare tab, the viewer for exported folders
  tests         automatic checks; run them with  spt_run_tests('tool3')
```

## The words this tool uses

| Word | Meaning |
|---|---|
| **window** | A stretch of frames. Sites are found per window, because the ER and mitochondria move: a site in frames 1–500 may not be there in frames 2000–2500. |
| **density image** | A picture of how many localizations fell in each small square (30 nm by default) during one window, slightly blurred. |
| **site / pick** | A place where the density is higher than chance allows. Its centre is the **pick**. |
| **outline / footprint** | The edge drawn round a site (automatically at half the peak density, then editable on Refine). |
| **member track** | A track with at least one localization inside a site's outline during its window. |
| **visit / dwell** | A visit is one stay inside a site; its **dwell time** is how long it lasted. |
| **engaged** | A track that stayed at a site long enough (0.30 s by default) to count as held, not passing by. |
| **CSW** | The list of measured sites, one entry per site per window (`analysis/CSW_final.mat`). |

## What is in each folder

### `1_find_sites` — Contact sites tab: where do molecules gather?

| Function | What it does |
|---|---|
| `cs_window_density` | **The density image** of one window. |
| `cs_detect` | **Finds candidate sites** in a density image: peaks above chance, on the ER. |
| `cs_mc_threshold` | The "above chance" threshold, from many random scatters of the same number of points. |
| `cs_support_mask` | Where molecules can be (the ER), worked out from the localizations when there is no ER image. |
| `cs_mito_from_dist` | Is a site at a mitochondrion? From the localizations' distance to it. |
| `cs_confine_sites` | A different way to find sites: from where molecules are **held**, not where they are dense. |
| `cs_read_sites`, `cs_load_windows`, `cs_default_gridsf` | Read the saved picks and windows; the grid size. |

### `2_refine_outlines` — Refine tab: the edge of each site

| Function | What it does |
|---|---|
| `cs_window_footprint` | **The automatic outline** round one pick (half-maximum, or a box if that fails). |
| `cs_footprints_build` | Outlines for every pick, which the Refine tab loads and lets you edit. |
| `cs_footprints_resolve` | Every pick with its saved edits applied: the outlines in force. |
| `cs_footprints_regenerate` | Redraw every outline automatically at the project's smoothing. |
| `cs_outline_sigma`, `cs_neighbour_box` | Two project settings: the smoothing outlines are drawn at, and the size of the box round a site. |
| `cs_smooth_boundary`, `cs_close_boundary` | Tidy a hand-drawn outline. |
| `cs_radial_plot` | Localizations within a growing circle round a site. |

### `3_map_sites` — Sites tab: measure each site

| Function | What it does |
|---|---|
| `cs_window_mapper` | **Measures every site**: member tracks, localizations inside, area, enrichment. Writes `CSW_final.mat`, which the next tabs read. |
| `csDensMetricOne` | The numbers for one site (probability mass, enrichment). |
| `cs_condition_apply` | Writes each cell's condition (from the Experiment tab) onto its sites. |
| `cs_site_near`, `cs_sites_near`, `cs_site_set_near` | Is a site touching a given organelle? |

### `4_dwell` — Dwell tab: how long do molecules stay?

| Function | What it does |
|---|---|
| `cs_window_dwell` | **Every visit of every member track**, its dwell time, and each site's escape rate k_out. |
| `cs_engage_detect` | Finds the visits in one track's distance-from-the-site trace, as a person would by eye. |
| `cs_engage_classify` | **Engaged or not**, per track, and the fraction engaged per site. |
| `cs_engage_plot` | Draws a track's distance from the site over time, with its visits marked. |
| `cs_dwell_manual` | Visits a person marked by hand; they replace the detected ones. |
| `cs_dwell_histogram` | Pools dwell times and compares them between conditions. |
| `cs_dwell_primitives` | Small shared pieces: inside-the-outline tests, runs into visits. |
| `cs_step_export`, `cs_step_import`, `run_step.py` | Send member tracks to the STEP neural network (Python) and read its answer back. |

### `5_engagement` — Engagement tab: are molecules slowed at the organelle?

These work on the whole cell, not on picked sites: every step is near the organelle or not.

| Function | What it does |
|---|---|
| `cs_mito_engage` | **D near the organelle / D away from it**, per cell. Below 1 = slowed there. |
| `cs_track_occupancy` | The share of each molecule's time spent at the organelle. |
| `cs_zone_kinetics` | How fast molecules bind to the organelle (k_on) and let go (k_off). |
| `cs_engage_examples` | The tracks that actually touch the organelle, as a small TrackStruct to look at. |
| `cs_cell_summary` | One row per cell with all of the above. |

### `6_compare_and_export` — Compare tab, and handing the data on

| Function | What it does |
|---|---|
| `cs_experiment_aggregate` | **Joins the results of several folders**, labelled by condition, for the Compare tab. |
| `cs_advisor_export` | **One folder to hand to someone else**: every cell's density images and sites. |
| `cs_advisor_format` | One condition's sites in the layout of the lab's published dataset. |
| `cs_advisor_density`, `cs_advisor_export_name` | The density image in that layout; a safe folder name. |
| `export_template/` | Two scripts copied into each export so the receiver can open it. Not on the MATLAB path. |

### `7_landscape` — Landscape tab: maps of D

| Function | What it does |
|---|---|
| `cs_tessellate` | **A map of D across each cell**, in small regions that follow the data. |
| `cs_diffusion_landscape` | One site drawn as the published figure draws it: density and D around it. |

### `app` — windows with their own file

| File | What it is |
|---|---|
| `cs_window_picker` | The Contact sites tab: one density image per window; click to detect, add or remove sites. |
| `spt_engage_tab` | The Engagement tab: whether molecules slow down at the organelle, per cell. |
| `spt_compare_tab` | The Compare tab: sites and dwell grouped by condition, with statistics. |
| `cs_advisor_viewer` | Browse an exported folder, or the published VAPB dataset. |

## Using these functions without the app

The tabs save their results in the project's `analysis/` folder, so each step can be run from a script
once the one before it has been done (in the app or by its function):

```matlab
addpath('/path/to/SPTinMatlab'); spt_setup           % once per MATLAB session
ana = fullfile(projectDir, 'analysis');              % needs sites picked on the Contact sites tab
CSW = cs_window_mapper(ana);                         % Sites tab
DD  = cs_window_dwell(ana);                          % Dwell tab
G   = cs_engage_classify(ana);                       % engaged or not, per track
histogram(DD.allDwell, 30); xlabel('dwell time (s)')
```

Example 3 in [`../examples`](../examples) finds sites on a simulated movie with `cs_confine_sites` and
checks them against the true sites.
