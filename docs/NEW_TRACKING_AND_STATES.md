# New in this copy: tracking, along-ER steps, states, confinement sites

This work was added on 2026-11-16 and is part of v3. When it was added every default was unchanged.
**On 2026-12-02 the defaults changed:** Multi-frame detection, the Motion model linker, Top 20 %,
link 0.5 µm and gaps of 4 frames are now the defaults. A run with default settings no longer writes
the same files as before. [CHANGES.md](../CHANGES.md) has the old and new values.

## Tool 1 — Track app

A new row on the Track tab:

| Control | Choices | What it does |
|---|---|---|
| Linker | LAP (distance) · Motion model · Motion + continuity | Motion model = `spt_track_mc`: each track has its own speed estimate, a track may end, gaps are decided in the same assignment. Link dist is only a hard cap; Max gap dist is greyed out. Adds `LINK_MARGIN` to the spots CSV. Motion + continuity = the same, and a track that missed a frame may not take a spot that a track seen in the previous frame was nearer (see HOW_TRACKING_WORKS). |
| Detector | Single frame · Multi-frame | Multi-frame = `spt_detect_mf` + `spt_hysteresis`: weak candidates kept only if a neighbouring frame backs them up. |
| Frame times | a file, or empty | One row per stack page (times, or intervals if the header says `dt`; seconds, or ms if the header says so). Empty = look for `<movie>_times.csv` beside the movie, else one dt. `T_s` in the CSV and XML is then each frame's own time. |

With **ER-geodesic** as the link mode the spots CSV also gains:

- `GEO_STEP_UM` — length along the ER of the link into that spot.
- `GEO_DIM` — 1 where the molecules in that part of the cell run along the ER centreline (a tubule:
  `<step²> = 2·D·dt + 2σ²`), 2 elsewhere (sheets, dense ER: `4·D·dt + 4σ²`). Decided per 8 px tile
  from the motion itself, not from the mask's width. The settings file records the share of each.

Command-line tools (no button yet):

- `spt_synthetic_check` — simulate → detect → link → along-ER steps → states, scored against truth.
- `spt_link_sweep(spotsCsv, pxUm, dtS)` — tries link distance / max gap / gap distance on a
  simulation calibrated to that cell and ranks them.
- `spt_simulate(struct('er', true, 'sites', 8))` — molecules on an ER network with contact sites.

## Tool 2 — TrackStruct

`TrackImporter_direct` now adds, when Tool 1's spots CSV has them:

- `Tracks(k).geoStep`, `.geoDim` `[m × n]` — the two columns above, per localization.
- `Tracks(k).tSec` `[m × n]` — real time of each localization.

`spt_track_diffusion(T, struct('steps', 'er'))` uses the along-ER lengths. **Off by default**: a
tubule step is 1-D, so D comes out about twice the 2-D value for the same molecule. Real times are
used automatically.

`spt_track_states(T)` adds per localization: `stateD`, `state` (1 = slowest), `stateCp`,
`confRatio` (MSD(8) / (8·MSD(1)): 1 = free, 0.125 = going nowhere), and `stateInfo`.

## Tool 3 — confinement sites

`[sites, episodes] = cs_confine_sites(T)` after `spt_track_states`:

1. **Episodes**: a stretch of a track that stays too small for too long to be chance (Saxton's
   confinement probability against the cell's free D; kept at ψ ≤ 1e-3).
2. **Sites**: episodes within 0.3 µm and 10 s of each other, chained — so a site can drift, and the
   same place an hour later is a different site.
3. **Recurrence**: at least 2 different tracks.

Mito / ER distance is reported per site, never used to find one.

## What is measured, and what is not

Synthetic (`spt_synthetic_check`, `cs_confine_sites_smoke`):

- detection recall 0.65 → 0.80 (multi-frame), precision 0.998
- links right 95.7% (LAP) → 96.3% (motion); ER-geodesic adds nothing when the errors are swaps on one tubule
- free D along the ER 0.91 for a true 1.0; the straight-line 2-D formula gives 0.46
- bound steps called slow 90–97%, free ones 1–2.5%
- 8 of 8 simulated sites found, 1 false; 0 found with no binding

Real cells (Janelia 250408, four cells, curated tracks ≥ 15 localizations):

- 3–7 confinement sites per cell; 43–107 confined episodes per cell, most from a single track
- sites are **not** consistently near mitochondria (0%, 67%, 14%, 0% within 0.2 µm, against
  33%, 34%, 3%, 15% of all localizations) — on this evidence the detector is finding tightly held
  molecules, not specifically ER–mito contacts
- ER masks cover about half the field, so the geodesic rule reroutes 0.1–0.3% of links

Not done: the track viewer still draws straight lines; no button for the sweep, states or
confinement sites in the Analyze / ContactSites apps; the tubule map is one map per run (the ER is
taken as fixed); `spt_confine_flags` 'segment' mode still uses straight steps.
