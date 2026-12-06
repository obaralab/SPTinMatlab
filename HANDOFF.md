# Handoff — SPTinMatlab

**Start at §000 (2026-12-05), then §00 (2026-12-04), then §0 (2026-12-03).** Where they disagree about
git, §00 wins. Sections 1–11 (2026-09-03, Tool 1 bleedthrough / interleaved acquisition; Tool 3
Compare + Engagement) and 12–19 (2026-09-28 onward) still hold.

**Sibling toolkit:** dual colour has its own repo, `../dcSPT` → <https://github.com/obaralab/dcSPT>
(public), with its own `HANDOFF.md`. **As of 2026-12-05 the user wants dcSPT's pair analyses brought
into this pipeline** (`docs/DUAL_COLOUR_PLAN.md` §7). `dc_*` and `spt_*` stay distinct so both
toolkits can sit on one MATLAB path.

### If you are here about engagement or contact-site staleness, start at §14 and §15.

---

## 000. Two colours: stages A to E, and the dcSPT tool — 2026-12-05

- **Where:** branch `dual-colour-stage-a`, cut from `main` at `e309d1d`, checked out in the worktree
  `.claude/worktrees/dual-colour-stage-a`. It holds all five stages. **Committed on `main` as
  `788be8d` and pushed** on 2026-12-05. The same day `main`'s files were written into the
  `dual-color-tracking` checkout's working tree, which the user runs the tools from. The two branches
  share no history, so that was no merge and no commit there; see §00 for how that checkout works.
- **Stage A:** each colour keeps its own pages (`frameStride`, `frameOffset`), time origin (`t0`)
  and movie. That runs from Tool 1 through Tool 2's filtered and curated files and the build
  (`Tracks(k).timeBase`) to every player. `spt_time_base` (tool1_track/1_read_files) is the one rule.
  - Also fixed on the way: Tool 2's batch filter on a one-track cell, and the player title for
    `cell__key` names.
  - Details in `CHANGES.md` ("Each colour's own pages and time origin").
- **Stage B:** in `tool2_analyze/6_two_colour/`. The build gives each colour of a cell its distance
  to the other (`dist.<other>`, `pairing.<other>`).
  - Both colours are compared on one integer clock (`spt_pair_clock`).
  - A cell is paired only when `<project>/channel_registration.json` records how its colours were
    registered (`spt_channel_registration`; it reads RingTIRF's `<movie>_log.txt`).
  - "Far" is `farUm` = 5 (finite, so it counts as not near). "Not imaged" is NaN (unmeasured).
  - The build records `timeBase.unit`, plus `tFrame` for frame-times files. The app believes the
    recorded unit over the Time unit dropdown. Tool 1's XML root gains `nFrames`.
  - Rules in `docs/DUAL_COLOUR_PLAN.md` §7.1; summary in `CHANGES.md` ("Each colour's distance to
    the other").
- **Stage C:** dcSPT's seven pair analyses, now in `tool3_dcspt/1_pair_analyses/`, under `spt_*` names:
  `spt_pair_steps`, `spt_pair_drift`, `spt_comotion`, `spt_comotion_null`, `spt_pair_kinetics`,
  `spt_pair_hmm`, `spt_pair_events`.
  - `spt_pair_spots` feeds them from a build. It makes the one table of both colours' spots that
    dcSPT's `D.spots` is (unique `trackId`, `ch`, `tp`, registered `x`/`y`), plus `D.dt`.
  - Not ported: `dc_track_ends` and `dc_spot_intensity` (they read pixels through dcSPT's data
    model), and the viewers `dc_comotion_view` and `dc_pair_panel` (stage D). Without an ends table a
    stopped track is censored with its cause "not checked"; `opts.ends` still takes one.
  - Rules in `docs/DUAL_COLOUR_PLAN.md` §7.2; summary in `CHANGES.md` ("dcSPT's pair analyses").
- **Stage D:** the UI.
  - **Curate** (`track_viewer`) and the **QC and Sites players** (`spt_track_movie`, `R.partner`) draw
    the cell's other colour in cyan: at this colour's frame for the same timepoint, registered into
    this colour's coordinates (`spt_pair_overlay`, `spt_pair_partner`). With no registration it is
    drawn as tracked and labelled so. The Dwell animation does not show it.
  - The **Engagement** zone and the QC **"near"** filter offer the other colour (`spt_pair_keys`).
  - A **Pairs tab** (`tool3_dcspt/app/spt_pairs_tab.m`, its own file like Compare) runs stage C on
    one cell or all, and writes `analysis/pairs/`. Built in Tool 3; now in the dcSPT tool (below).
  - Rules in `docs/DUAL_COLOUR_PLAN.md` §7.3; summary in `CHANGES.md` ("Two colours on screen").
- **The dcSPT tool** (the user's decision, 2026-12-05): Tool 4 for two tracked colours, beside
  contact sites. After Tool 3's build a project goes to `run_contactsites` or to `run_twocolour`.
  - Its own window, `tool3_dcspt/app/spt_dcspt_app.m` (Experiment | Pairs | dcSPT files), not a
    mode of `spt_analyze_app`, so it is outside that file's parse limit (below).
  - The launcher is `run_twocolour`, not `run_dcspt`: dcSPT's own launcher is `run_dcspt.m`, and
    with both toolkits on the path one would hide the other.
  - It reads the project's active build and never writes it; its Build list reads another build in
    this window only.
  - `tool3_dcspt/1_pair_analyses/` holds `spt_pair_spots` and the seven analyses;
    `tool3_dcspt/tests/` their four ported tests (`spt_run_tests('dcspt')`). What the build and the
    players use stays in `tool2_analyze/6_two_colour/`. `spt_setup` adds the folder.
  - Tool 3 is Experiment | Build / Analyse again; no mode of the analysis app shows Pairs.
  - Rules in `docs/DUAL_COLOUR_PLAN.md` §7.4; summary in `CHANGES.md` ("The dcSPT tool").
- **Stage E:** dcSPT projects, in the dcSPT tool (`tool3_dcspt/2_dcspt_files/`, and the tab
  `tool3_dcspt/app/spt_dcspt_files_tab.m`).
  - `spt_pair_cells` pairs dcSPT's `<cell>_c1` / `<cell>_c2` (one underscore, key at the end of
    the name, from the file's own colour) as well as `<cell>__<key>`; `'split'` mode gives the cell
    and separator. Curate's partner lookup uses it.
  - `spt_dcspt_project('read')` says what a project holds. `('clock')` checks, per cell, that this
    pipeline's page-derived timepoint is dcSPT's TIMEPOINT less one at every tracked localization.
    The tab will not write while any cell disagrees.
  - `spt_dcspt_trackstruct` writes dcSPT's `dc_trackstruct` layout (`isCh2`, colour 1 first,
    shared timepoint, registered) to `analysis/dual/TrackStruct_dual.mat`. Without a registration
    record a cell is left out unless "assume registered" is ticked.
  - Checked on one real cell of the user's dcSPT project, copied to a scratch folder (nothing
    written to the project): clock agreed at all 9,910 localizations, and all 256 tracks matched
    dcSPT's own `dc_trackstruct` to rounding.
  - Rules in `docs/DUAL_COLOUR_PLAN.md` §7.5; summary in `CHANGES.md` ("dcSPT projects open here").
- **⚠ `spt_analyze_app.m` sits near MATLAB's parse limit.** MATLAB parses the file and all its
  nested functions as one unit, and stage D's first version broke it ("The input was too complicated
  or too big for MATLAB to parse", at an unrelated line). The limit counts NESTED FUNCTIONS, not
  lines: about 327 fit, and each one moved out buys exactly one back. Local functions after the main
  function's `end` do not count.
  - After stage D the app had 322 and room for about 5 more.
  - The **Engagement** tab then moved to `tool3_contactsites/app/spt_engage_tab.m` (13 nested
    functions, about 590 lines; state of its own, a `ctx` struct of what it reads, as Compare and
    Pairs). The app now has 309, and **18 more** fit (measured by adding dummy nested functions to
    a copy until it stops parsing).
  - The next tab to move, if more room is needed: Landscape (about 10 nested functions).
- **Tests:** `tool2_analyze/tests/spt_two_colour_timebase_smoke.m` (A) and
  `spt_two_colour_pairs_smoke.m` (B; its section 7 runs C from a build to events), both new. C adds
  dcSPT's own tests, ported (now in `tool3_dcspt/tests`): `spt_comotion_smoke`,
  `spt_pair_kinetics_smoke`, `spt_pair_hmm_smoke`, `spt_pair_events_smoke`. They give dcSPT's values; the parts that drive the unported viewers and
  the ends check are left out and say so in their headers. D adds `spt_two_colour_ui_smoke`
  (Curate, the player, the lists, and in section 7 the dcSPT window and its Pairs tab, driven
  offscreen). `spt_split_smoke` checks the dcSPT window's tabs. E adds
  `tool3_dcspt/tests/spt_dcspt_files_smoke` (it also compares with dcSPT's `dc_trackstruct` when
  dcSPT is beside the repository or at `DCSPT_ROOT`).
  - Full suite: 104 passed, 16 skipped, 0 failed before either stage on this Mac.
  - After A: 105 passed, 16 skipped, 0 failed.
  - After B: 106 passed, 16 skipped, 0 failed.
  - After C: 110 passed, 16 skipped, 0 failed (the four ported tests are the new ones).
  - After D: 110 passed, 16 skipped, 1 failed: `spt_split_smoke` pins each tool's tab list, and
    Tool 3 now has Pairs. Its list was updated and it passes on its own, so 111 passed with the new
    `spt_two_colour_ui_smoke`. The full suite was not rerun after that one-line test change.
  - After the Engagement tab moved out (and the `spt_split_smoke` change above): 111 passed,
    16 skipped, 0 failed, the full suite.
  - After the dcSPT tool (Pairs moved out of Tool 3, four tests moved to `tool3_dcspt/tests`):
    111 passed, 16 skipped, 0 failed, the full suite.
  - After E (`spt_dcspt_files_smoke` new): 112 passed, 16 skipped, 0 failed, the full suite.
  - `spt_run_tests` now skips hidden folders (`.git`, `.claude`). Run from the checkout, it used to
    find the worktrees' copies of the tests too and run them again; it now finds the 128 once.
  - `spt_build_parallel_smoke`'s field list now ends in `timeBase`, `pairing`.
  - The A test's seconds check now loads a seconds build. A frame build keeps its frames whatever the
    dropdown says.
- **Not changed, on purpose:**
  - Organelle MASK pages still follow Tool 1's frames-per-mask-page rule (`maskPageOf`,
    `spt_frames_per_mask_page`), which is in colour frames already.
  - The project-wide edited dt still replaces a colour's own; it now warns
    (`TrackImporter_direct:editedDtColour`). A per-colour edit belongs with the UI (stage D).
  - The partner colour is not added to `channels.json`. The Engagement and QC lists offer it
    (stage D) from the build's `dist.<key>`.
- **Real data:** stage E was checked on one cell of a dcSPT project (above). Stages A–D have not
  been tried on real data: 261113 (RingTIRF red/far-red) has not been tracked in two colours. When
  it is, each movie's `split_registered/<movie>_log.txt` gives its registration record.
- **Next:** all five stages of `docs/DUAL_COLOUR_PLAN.md` §7 are built and pushed. Only with the
  user's go-ahead: track 261113 in two colours to try stages A–D on real data.

### The Detect tab's threshold setting applies to every cell — 2026-12-05, after `a7931c5`

- **What the user saw:** on 250408_VAPB_FFAT_006 the Track & filter tab kept no tracks in the dense
  lower-left, though the Detect tab showed spots there with Auto (% noise).
- **Why:** that cell had been previewed once at Top 50 %. `resolveDetThr` let a previewed cell keep
  its own mode and number, so it ran at Top 50 % (thr 11.1), not Auto, and the crowding filter then
  dropped the dense corner. Opening a cell also set the tab back to that cell's setting.
- **Now** (`tool1_track/app/spt_app.m`): `resolveDetThr` always takes the tab's mode and number (per
  colour, through `uiPolicy` / `colUi`). A previewed `thrAbs` is reused only if the preview was
  measured under the same mode and number; otherwise the run measures it again. `onDetCell` no longer
  writes the cell's setting into the tab. `drawDetPreview` also stores `keepPct`. `updateTrkDet`
  shows what the next run uses.
- **Not changed:** the crowding filter and its cap. The user chose this fix alone, not an automatic
  crowding rule.
- **Test:** `tool1_track/tests/spt_app_threshold_policy_smoke.m` (two simulated cells). It fails on
  `a7931c5`'s app at its first check and passes now.
- Tool 1's suite after it: 36 passed, 6 skipped, 0 failed. Committed on `main` after `a7931c5` and
  pushed; written into the `dual-color-tracking` checkout's working tree as before.
- **Not checked on real data:** FFAT_006 has to be run again in the app, on Auto, to see the effect.

### Contact sites: the Peaks detector, calibrated on the advisor's hand-picked sites — 2026-12-05

- **Reference:** the advisor's published VAPB dataset (kept outside the repo): 24 cells, 307 sites
  clicked by hand on a 30 nm / σ 60 nm whole-movie density map, outlines drawn freehand.
- **Found:** 99% of hand sites sit on a density maximum. The best single rule is the peak over the
  cell's median density on the visited ER; the cut chosen on 23 cells was 8.7–9.3× for every held-out
  cell (F1 ~0.55). The ceiling is the hand picks: their number per cell is unrelated to the number of
  strong peaks (r ~0.1). The tool's old default (local, 1.6×) passed ~260 sites a cell; its calibrated
  gates reached F1 0.46–0.49; the outline rule matches the hand outlines (IoU 0.68). Deff does not
  mark sites; `cs_confine_sites` finds 29% of them.
- **The user's choice:** more sites than the advisor is fine, and a site needs 2+ tracks. So the
  default is Peaks at 6× with min tracks 2 (87% of the 2+-track hand sites with the tool's own code).
- **Code:** `cs_detect` method `'peaks'` (`peakSites`, `visitedSupport`); the picker's method list,
  cut-off range per method (`sensRange`), colour-bar readout and spot explanation. Tests:
  `cs_detect_peaks_smoke` (new); `cs_picker_support_smoke` and `cs_picker_background_smoke`
  updated for the fourth method and the new default. Contact-sites suite: 26 passed, 5 skipped.
- Committed on `main` after `190b2ff` and pushed; written into the `dual-color-tracking` checkout's
  working tree as before.
- Site counts rise with a cell's localizations (r 0.6 on the advisor's data): compare sites per area
  of visited ER, or subsample to equal localizations.

---

## 00. Where things stand — 2026-12-04

### Git: how work reaches GitHub now

- **`main` is the live branch** on <https://github.com/obaralab/SPTinMatlab>. `origin/main` holds
  everything listed below. The 2026-12-03 restart left it as one commit (`020b67e`); everything since sits on top.
- **The checkout stays on `dual-color-tracking`** (HEAD `75ed7d1`), and the user runs the tools from it.
  Its working tree holds main's files plus whatever is not yet committed, so `git status` there lists
  many files that are in fact identical to main. To see what is really new, compare with main:
  ```bash
  for f in $(git status --porcelain | awk '{print $2}'); do git cat-file -e main:$f 2>/dev/null && { git show main:$f | cmp -s - $f || echo "DIFF $f"; } || echo "NEW  $f"; done
  ```
- **To commit (only when the user asks):** `git worktree add <scratch>/main_wt main`, copy the changed
  files in, run the tests there (put the worktree first on the MATLAB path), commit on `main` with the
  `Co-Authored-By` line, `git push origin main`, `git worktree remove`. Never commit on
  `dual-color-tracking`, never force-push main. Before committing, check the added lines for personal
  names and full drive paths.
- `docs/img/lap_vs_motion.mp4` is untracked on purpose: ask before committing it.

### Pushed this session (2026-12-03/04), oldest first

| commit | what |
|---|---|
| `712e24d` | Tool 2 (curation) lists every track to click, and jumps to any cell |
| `7c22785` | Tools 3–4 players show every molecule in the noise-reduced view (`R.detFcn`, `cellDets`) |
| `14cb052` | `read_calibration` ignores a TIFF pixel size outside 0.005–5 µm (a 72-dpi tag read as 352.8 µm) |
| `f1f5479` | Tools 2–4 run per-cell work on parallel workers (`spt_par_map`); Tool 3's build reads the tracks XML as text (`spt_read_tracks_xml`): 16 cells 555 s → 68 s |
| `466f6e0` | Tool 1 leak subtraction (`spt_bleed_bg`, Detect tab › "leak": subtract) |
| next two | The Auto threshold and the Detect-tab fixes below; then this handoff |

Parallel notes: `setpref('SPTinMatlab','parallel',false)` turns workers off everywhere (that pref is
shared with the user's own MATLAB, so tests must not set it while anything else runs).
`cs_tessellate` stays serial by default: its k-means is multithreaded and 12 single-threaded workers
were slower (133 s vs 111 s).

### Committed and pushed 2026-12-04, after `466f6e0`

Tested before the commit on main with this work in: `spt_run_tests` **104 passed, 16 skipped (need
real datasets not on this Mac), 0 failed**; `checkcode` flags nothing of concern.

1. **Detect-tab fixes** (asked for 2026-12-04):
   - `spt_count_per_frame`: the spots/frame trace samples PAIRS of neighbouring frames and detects as
     the run does (leak subtraction, ridge/width on the "on frames"). It used to take every 66th frame
     of a 7860-frame movie, an even step, so it sat on one parity for ~1600 frames and drew steps.
     The app draws one line per parity when the gates act on one.
   - `spt_pool_quality` `opts.parity`: "thr from" odd/even used to be passed as a doubled stride,
     which renumbered the frames and ridge-tested every other clean frame. The run
     (`spt_process_cell`) had the same fault; both now pass `parity`.
   - Preview draws the leak-subtracted frame (title says "leak subtracted").
   - Tags for tests: `ridgeMax`, `thrFrom`, `bleedFrames`, `autoFalsePct` (`bleedBg` existed).
   - Test: `tool1_track/tests/spt_leak_preview_smoke.m`.
2. **Auto threshold** (asked for 2026-12-04): `tool1_track/2_detect/spt_auto_threshold.m`, Detect tab ›
   Threshold › "Auto (% noise)" with a "noise ≤ % of spots" spinner (default 1).
   - Method, in its help: per sampled frame, a noise-only copy (the frame's smooth background + random
     noise at the spread measured from neighbouring-pixel differences in 16 × 16 blocks, away from
     clear spots) is detected exactly as the run detects; the threshold is the lowest at which noise
     spots / real spots ≤ target. One detection at a low floor serves every threshold (NMS and the
     leak gate are threshold-monotone). Also reports how often a spot has a neighbour within 3 px in
     the next frame, for spots, noise and chance.
   - Two earlier versions failed and are recorded in the code's comments: shuffling pixels within
     blocks (kept the molecules' photons; predicted 1 false spot/frame where there were 0.01), and
     block MAD of the residual (10% too much noise → ~8× too many predicted false spots).
   - Validation on `spt_simulate` movies is in the function's help table: at 1%, F1 within 0.003 of
     the best on ordinary, sparse, dense and leak movies; Top 40% gave 0.49–0.90.
   - Run: `cel.thrMode = 'auto'`, `cel.autoFalsePct`; no `thrAbs` → the run measures it
     (`R.thrSrc = 'auto'`, `R.thrAuto`). Settings file and `detection_summary.csv` record it.
   - The leak cache moved into `spt_bleed_bg` ('cacheopen' / 'cacheframe' / 'cacheclose') so the trace
     and the auto threshold share the ~100-page medians.
   - Test: `tool1_track/tests/spt_auto_threshold_smoke.m`.
3. `CHANGES.md` entries for all of the above; this section.

### The finding to act on next: the leak frames are noisier than the raised bar allows

The user tracks spt12 cells (ch1 odd, ch3 even; only ch3 carries the mito leak) as ONE colour at
10 ms, with: on frames = even, leak = subtract, ridge R ≤ 2, Top 40%. On `250408_VAPB_FFAT_006`
(frames 801–1400, per frame, threshold 15.1):

| | spots | on mito | sitting still on mito |
|---|---|---|---|
| odd (clean) | 152 | 36 | 16 |
| even, raw | 255 | 135 | 125 |
| even, subtract + ridge 2 | 154 | 50 | 13 |

The counts balance, but the auto threshold's noise model says ~21% of the even-frame spots at 15.1
are noise (31/frame; odd 1.9%). So roughly 30 noise spots came in while ~30 real ones were lost
under the raised bar. `spt_bleed_bg`'s bar, `sqrt(leak / p75 of the cell)`, under-corrects. With
Auto over all frames FFAT_006 gets threshold 22.7 (even 2.2% noise, odd 0%, but odd frames drop from
150 to 113 spots); with "thr from odd" it gets 16.0 (odd 1%, even ~17%). FFAT_007: 12.9 / 11.1.
The share of spots with a neighbour in the next frame is only 62–79% on these cells (92% on
simulations) and barely moves with the threshold, so the unpartnered spots are not mostly noise.

**Proposed, not started:** give the leak frames their own threshold, or better, normalise the bar
per pixel by the measured local noise (the auto threshold already measures it per block), so each
parity reaches the same noise share. Ask the user before building it.

### Other open threads

- Tool 1's Save video still draws the raw frame with leak on (only the preview shows the subtracted).
- The spots/frame trace leaves out the alignment test (it needs every frame's skeleton).
- Static background bumps the size of a spot look like molecules to the auto threshold's noise model
  (simulated uneven background: 0.990 estimated real vs 0.964 actual). Immobile molecules are why it
  does not use a temporal median for the background.
- The validation scripts lived in a temporary scratch folder and are gone; the numbers are in the
  function's help and in `CHANGES.md`. `spt_auto_threshold_smoke` re-checks the core claims.

---

## 0. Where things stand — 2026-12-03

### The repo

- **This folder is `SPTinMatlab_v3`**; its remote is <https://github.com/obaralab/SPTinMatlab> (public).
  Older checkouts `SPTinMatlab` and `SPTinMatlab_v2` sit beside it, each with its own `run_track`
  that shadows this one if it is first on the path. `cd` into v3 (or `addpath` it first).
- **Branch `dual-color-tracking`.** On top of the last public version: `1e676a5` (each tool in
  numbered stage folders, the motion linker), `123a22e` (two colours of one protein: a folder each)
  and a 2026-12-03 commit holding the work listed next. Commit and push only when the user asks.
- **On 2026-12-03 the user recreated the GitHub repo** under the same name, empty but for GitHub's
  starter README. The old `origin/main` and `origin/dual-color-tracking` no longer exist there.
- **Committed 2026-12-03** (finished and tested on 2026-12-02/03):
  - **No calibration numbers in the code.** The fallback pixel size, frame time, field of view and
    precision come from `config/cs_calib.mat` through the new `spt_default_calib(projectDir)`. It
    looks in the project's `analysis/`, then `tracks/`, then the project's own `cs_calib.mat`, then
    `config/cs_calib.mat`. A field it cannot find is NaN, and a cell with no calibration is skipped
    with a log line instead of tracked with a guess. Used by `spt_app`, `spt_detect`,
    `spt_pool_quality`, `spt_filter_write`, `spt_analyze_app`, `cs_config`, `TrackImporter_direct`.
    `.gitignore` un-ignores `config/cs_calib.mat`. `spt_default_calib_smoke` scans the code for the
    old literals.
  - **`spt_app`:**
    - The Colour picker sits on the Cell row, so it shows on Detect.
    - A two-colour run is counted "N cells × 2 colours", not 2N cells.
    - Every default lives in one `DEF` struct: Top 20 %, 0.5 µm, multi-frame, Motion model,
      Balanced, link 0.5 µm, gap 4 frames, ER-penalty λ 3, min length 50, crowding ≤ 3 within 2 µm.
    - "Run both colours" ticks itself when a two-colour project opens.
    - The "Run all @ Top N%" label follows `DEF.topPct`.
    - The RUN log describes the motion linker's settings, not LAP's.
  - **The two-colour check takes about a minute, not hours.** `spt_two_colour_check` gained:
    - `around`: your setting plus the 8 settings that each change one thing;
    - `firstFrame 'middle'` and `maxFrames 300`;
    - running the settings in parallel (`parfeval`). `spt_app`'s `ensurePool` grows the pool to fit.
  - `spt_detect`: the first early return now sets `rej`. Blank pages used to crash the Detect preview.
  - **Frames per mask page, 2026-12-03, also uncommitted:**
    - `spt_frames_per_mask_page` reads and saves `sptFramesPerMaskPage` in `channels.json`.
    - Tool 1's "organelle /" saves it there and loads it when the project opens.
    - The track player (`spt_track_movie`, `R.segEvery`), `spt_analyze_app` (`maskK` / `maskPageOf`),
      `track_viewer` and `cs_window_picker` read mask page `ceil(t/N)`.
    - Undeclared still means page = frame in Tools 2–4.
    - `cs_channel_config` accepts a `channels.json` that holds only this field.
    - Test: `tool2_analyze/tests/spt_mask_pages_smoke.m`.
  - Tests: `spt_default_calib_smoke` is new; `spt_app_two_colour_smoke`, `spt_two_colour_smoke` and
    `spt_app_linker_smoke` are updated. Docs: `docs/help.html`.
  - `docs/img/lap_vs_motion.mp4` (18.7 MB, untracked, dated 2026-11-16) predates this work. Ask
    before committing it.
- **Tests:** `spt_run_tests` (in the top folder) runs every `*_smoke.m`. Run on 2026-12-03 with the work above in
  place: **95 passed, 16 skipped, 0 failed**. The skipped tests need real datasets that are not on this
  Mac. `spt_run_tests('tool1')` runs only Tool 1's tests.
- The user has mused about **starting a fresh repository**. Nothing is decided: not the history,
  account, visibility or name. Do not act on it without asking.

### What the four tools read

All four tools (`run_track`, `run_curate`, `run_analysis`, `run_contactsites`) read the same layout:

- **One colour:** `spt/` + `er_seg/` + `mito_seg/`.
- **Two colours of one protein:** `spt1/` + `spt2/`, holding the same file names. No json is needed.
  Older projects use `ch1/` + `ch2/` with `tracked_channels.json`. This is one protein in two dyes,
  each colour tracked on its own, and it lives in this repo. Two *different* moving proteins are
  dcSPT's job (README, "Dual-colour SPT").
- **Masks:** `channels.json` names the mask folders and suffixes when the defaults don't match.
- A two-colour run writes `<cell>__spt1_*` and `<cell>__spt2_*`. Tools 2–4 show each colour's own
  movie under the cell's (colour 1's) masks.
- `run_track(projectFolder)` opens a project straight onto the Detect tab.

### The data projects

| project | where | state |
|---|---|---|
| Janelia spt12, 4 conditions | `~/Documents/JaneliaHHMI_v3` (links into the LaCie drive's `Microscopy/JaneliaHHMI/`) | **all 301 movies tracked** — below |
| 261104 dual colour, 13 cells | LaCie `Microscopy/Debussy/261104/DualColor/split_registered` | `spt1/` (far-red) + `spt2/` (red) + `channels.json`. Files moved there 2026-12-02; `spt_move_log_2026-12-02.csv` lists every move. Cells 002 and 003 are tracked in both colours. `tracks/` also holds older single-colour outputs under the pre-move names. |
| 261028 dual colour | was `~/Documents/DualColor_RingTIRF_261028` and `_v3` | **Deleted by the user on purpose (2026-12-03).** Don't recreate or look for them. The raw data is still on the LaCie under `Microscopy/Debussy/261028`. |

**Two-colour check on 261104 cell 003**, frames 900–1199:
- The user's setting had 11.6 % wrong links in long tracks.
- Adding continuity: 11.5 %.
- Gap 2 (9.2 %) and Strict (9.7 %) lost too many long tracks.
- LAP: 15.7 %.

### The Janelia run (2026-12-02/03)

**What the project holds** (in `~/Documents/JaneliaHHMI_v3`):
- `spt/`: 301 links to `spt12/*_spt12.tif`.
- `er_seg/<cell>_er.tiff` (131) and `mito_seg/<cell>_mito.tiff` (117): links to the ilastik masks in
  `erseg/segmentation` and `Mitoseg/segmentation`, renamed to match each movie. The drive is exFAT
  and has no room, so nothing on it was moved or copied.
- `mask_links.csv`: every pairing.
- `experiment_details.mat`: the conditions. WT 67, Dimer 78, FFAT 86, FFAT_Dimer 70.
- `track_all.m`: tracks every cell on parallel workers. It skips finished cells, so it can be rerun
  after a stop. It logs to `tracks/track_all_log.txt`.
- `empty_masks_unlinked.txt`: the three empty masks, below.

**How masks were paired.** I made these choices when the user skipped the questions; revisit them if
asked:
- Only the plain masks, not the `-c2` / `-c3` variants.
- Masks dated 240419 left unpaired (likely a date typo; no movie matches).
- The 23 `_reacq` movies get no masks, because their cell's masks were made from the first
  acquisition and may not line up.
- 94 masks dated 250415 have no movie at all.
- 135 movies have neither mask.

**Settings:**
- **Detection:** Top 20 %, 0.5 µm, multi-frame. The threshold is pooled from the odd pages and the
  ridge R ≤ 2 gate runs on the even pages (§1–2). All 11962 pages are kept at 10 ms.
- **Linking:** Motion model + continuity, Balanced, step ≤ 0.6 µm, gaps ≤ 4 frames, ER-penalty λ 3.
  A cell with no ER mask is linked Euclidean, and its `_settings.txt` says so.
- **Export:** tracks of ≥ 50 spots, crowding ≤ 2 within 2 µm.
- **Calibration:** from each movie's own metadata, 0.10785 µm/px.

**Result:** 212,819 tracks kept, 131 cells with ER-penalty linking and 170 Euclidean.

| condition | cells | tracks kept | ER-penalty / Euclidean |
|---|---|---|---|
| WT | 67 | 48,376 | 42 / 25 |
| Dimer | 78 | 64,268 | 38 / 40 |
| FFAT | 86 | 54,037 | 36 / 50 |
| FFAT_Dimer | 70 | 46,138 | 15 / 55 |

**Cost:** 8.5 h on 8 workers. Each worker uses one core at full load, so CPU is the limit, not the
drive. A full-length cell takes 12–17 min per worker, against 8 min alone. Output is 134 GB in
`tracks/`, which leaves **about 32 GB free on the Mac**: not enough for another full run.

**Check these before pooling:**
1. **Three masks on the drive are empty** 8-byte TIFFs, from ilastik exports that never finished:
   250408_WT_013 mito, 250413_Dimer_014 ER, 250419_FFAT_Dimer_014 mito. I unlinked them and
   re-tracked those cells without them. `empty_masks_unlinked.txt` says how to redo a cell once its
   mask is re-exported.
2. **Eight movies are not at 10 ms per frame.** Their metadata says 5–100 ms:
   - 250408_WT_006
   - 250409_Dimer_004, 250409_Dimer_007, 250409_Dimer_022
   - 250409_FFAT_010, 250409_FFAT_017
   - 250411_FFAT_Dimer_014_reacq
   - 250418_Dimer_023

   Each was tracked at its own frame time, but the odd/even bleed-through rule assumes the 10 ms
   alternation, and nobody has checked whether it holds for them. 250418_Dimer_023 is only 48 frames
   at 100 ms, so it kept no tracks.
3. **Dim cells fall into noise at Top 20 %.** The threshold is set per movie, median 9.9 quality.
   On 20 cells, mostly 250408 and 250409, it falls to 5.5–6.5 and picks up noise. The worst,
   250408_WT_015, broke 1.6 M spots into 346,781 tracks and kept 6. The earlier Janelia analyses
   used Top 6 %; that has not been tried on this run.

**Masks are one page per 2 frames, and every tool now knows it.** Every one of the 248 linked masks
has exactly half its movie's pages, and the run read page `ceil(t/2)` (`frames.spt_per_organelle = 2`
on all 166 masked cells). Tools 2–4 used to read page = frame. On 2026-12-03 the user chose a project
setting over copying the masks, so the project's `channels.json` now holds `"sptFramesPerMaskPage": 2`
and every tool follows it (`spt_frames_per_mask_page`, `spt_mask_pages_smoke`). The tracks did not
need re-running. The 261104 project recorded 1 page per frame, so it needs nothing.

**Not done yet:** Tools 2–4 have not been opened on this project. The next step is curation and
analysis by condition, once the user decides what to do about items 2 and 3.

### Rules this user has set

- **Cluster transfers:** never start uploads, rsync or ssh to the cluster. Give the command; the user
  runs it.
- **Git:** commit or push only when asked. The repo is public, so keep personal names and drive paths
  out of committed files: write `~/Documents/...`, not the drive's full mount path.
- **spt12:** do not de-interleave it (§1).
- **Channels:** do not infer a fluorophore from a channel number.

---

## 1. Read this first: what the data actually is

The user runs a **dual-camera** setup. Two channels are exposed together in one 10 ms slot, then two
more in the next: `ch1 + ch2`, then `ch3 + ch4`. One camera's stream is therefore saved as a single
stack with **two channels alternating page by page**.

Files seen so far, and what they are:

| file | contents |
|---|---|
| `<cell>_spt12.tif` (11962 pages, 0.01003 s/page) | camera A raw: ch1 on ODD pages, ch3 on EVEN |
| `<cell>_spt1.tif` (5981 pages, 0.02006 s/frame) | ch1 alone — **byte-identical to the odd pages** |
| `<cell>.tiff` (5981 pages) | mito segmentation |
| `<cell>_ch24_spt.tif` (newer dataset) | camera B equivalent; `_ch24` is a name token, see §6 |

**ch1 and ch3 are BOTH particle channels — the same molecules 10 ms apart.** Only ch3 carries
bleedthrough, because it is exposed simultaneously with the mito channel on the other camera.

### The mistake I made, so you do not repeat it

I measured mito-mask intensity enrichment per parity (ch3 1.66×, ch1 1.05×) and concluded ch3 *was*
the organelle channel, and told the user to de-interleave. **That was wrong.** Additive bleedthrough
onto a real particle frame lifts the in-mask mean identically — the measurement cannot distinguish
"this is the organelle channel" from "this is a contaminated particle channel". The user corrected
me. `spt_interleave_check.m` now reports both readings and refuses to pick one; do not re-add an
inference that picks.

**Consequences that follow:** do NOT de-interleave this data (it throws away half the real particle
frames), and `dt = 0.0100321` is correct for tracking `spt12` at 10 ms — I wrongly called it "half
what it should be" at one point.

### Added 2026-09-24: the files say their own channel structure

`spt_tiff_labels.m` reads ImageJ's per-page slice labels (TIFF tag 50839), so the channel and
timepoint of every page can be **read instead of inferred**. What it says about this data:

| file | labels |
|---|---|
| `250408_VAPB_WT_011_spt1.tif` | `c:1/4 t:1/5981` — one channel, 5981 timepoints, one per page |
| `250408_VAPB_WT_011.tiff` (mito) | none; segmentations carry no labels |
| `HVK-...-002_ch24_spt.tif` | `c:2/4` and `c:4/4` alternating, 2500 timepoints in 5000 pages |
| `250408_VAPB_WT_011.tiff` (raw `.tiff`) | none |

This **confirms the structure in the table above** and nothing more. A channel NUMBER is not a
fluorophore, so it does not reopen the question settled in this section: `c:2`/`c:4` being two channel
numbers is exactly as consistent with two particle exposures 10 ms apart as with two fluorophores.
`spt_interleave_check` now reads the labels first and, where they name two channels, states both
readings without picking one — the rule this section established.

The one thing still worth asking the user: whether camera B's `c:2` and `c:4` are the same molecules
as ch1/ch3 are on camera A.

---

## 2. Current recommended settings for this user

Detect tab, behind the `▸ interleaved acquisition & bleedthrough options` disclosure:

```
de-interleave        off            keep all 11962 frames at 10 ms
ridge R ≤            2              tracks contamination, flat 2–5 % cost on the clean channel
width ≤              0              added nothing on this data (leak is ridge-shaped, not blob)
align °              0              OFF — see §4, morphology-dependent
thr from             odd 1,3,5…     the clean ch1 parity
on frames            even 2,4,6…    gate only the contaminated parity
organelle /          auto           resolves to 2 (11962 SPT / 5981 organelle)
```

---

## 3. What was built (Tool 1)

All new controls default to **off/auto** and are collapsed behind a disclosure that opens itself when
a cell's stacks look interleaved or mismatched. A project with equal frame counts sees none of it.

| file | what |
|---|---|
| `spt_ridge.m` *(new)* | curvature ratio `tr²/det` (SIFT edge-response elimination) + a SIZE test on the Hessian-implied peak width |
| `spt_interleave_check.m` *(new)* | structural test: `corr(f,f+2) − corr(f,f+1)` > 0.02 ⇒ alternating pages. Optional mask arg adds per-parity enrichment |
| `spt_skel_align.m` *(new)* | rejects detections lying ALONG the organelle skeleton (near + elongated + aligned) |
| `spt_bleedthrough_smoke.m` *(new)* | covers all of the above, parts (A)–(E) |
| `spt_detect.m` | `opts.ridgeMax/.sizeMax/.alignDeg/.skel/.gateMask`; 3rd output `rej` = what the gate discarded |
| `spt_dog.m` | 3rd output `scale` (one definition of the spot scale) |
| `spt_pool_quality.m` | `opts.stride/.offset/.bleedFrames` so the tuner pools the same candidates detection keeps |
| `spt_process_cell.m` | `frameStride/frameOffset` (de-interleave), `segEvery` (organelle frame map), `bleedFrames`, `thrFrames`, dt provenance guard |
| `spt_match.m` | warns `spt_match:duplicateKey` when two stacks reduce to one cell key |
| `spt_app.m` | the Detect-tab UI for all of it, frame ◀▶ stepper + frame box, magenta × rejects overlay |
| `spt_write_settings.m` | records every new setting |

### Measured numbers (real data, cell WT_011 unless noted)

- **ridge R=2**: ch1 16.6 → 15.8 dets/frame (5 % cost); ch3 106.7 → 55.6 (48 % cut). Across three
  cells the ch3 cut was 48/24/17 %, tracking contamination fractions of 84/56/37 % — it scales with
  the artefact, not with morphology.
- **size test**: point-source peak width is `1.53 × scale` px (1.53/3.06/4.58 at scales 1/2/3);
  filament never below 3.12/5.29/8.92. Default `1.6 ×` expected sits in the gap at every scale.
  **Added nothing on the real data** (55.5 vs 55.6) — this leak is ridge-shaped.
- **interleave check**: `spt12` +0.279/+0.259/+0.268, `spt1` −0.108/−0.099/−0.088.
- **de-interleave equivalence**: `spt12` + odd pages reproduced the separate `spt1` export
  **bit-for-bit** at full length (5981 frames, 229 901 detections, 14 373 tracks). Same stack
  un-de-interleaved: **411 tracks**.

---

## 4. Two things deliberately NOT enabled, with reasons

**`align °` (skeleton alignment).** Works — 56.0 → 45.6 dets/frame on ch3 at zero cost on ch1, and
scored against ch1 as ground truth it removed 425 artefacts against 5 real molecules (99 % artefact,
1.4 % of real). **But its bite depends on organelle MORPHOLOGY, not contamination**: 19 %, 8 %, 5 %
across three cells of one condition, inversely with mito density (denser network → more junctions →
ill-defined local direction). If morphology differs between conditions that is a condition-dependent
detection bias. The user raised this objection and the measurement confirmed it. Leave it at 0 for
comparative work.

**Mask-based gating (`opts.gateMask`).** Exists in `spt_detect` but has no UI. Measured effect on
real data was ~0.5 % (rejections were already 99 % inside the mask), so a control was not worth it.
More importantly: **never filter detections by the mito mask**. A molecule ON a mitochondrion is the
measurement. Applying gates only inside the mask biases enrichment and mito fraction downward,
exactly where the biology is.

---

## 5. The biggest finding, and it is not a filter

**Top % pools candidate qualities over ALL frames, so bleedthrough sets the detection threshold for
the clean frames too — by a different amount in every cell.**

| cell | thr (all frames) | thr (ch1 only) | ch1 dets/frame (all) | (ch1 only) |
|---|---|---|---|---|
| 011 | 25.1 | 6.7 | 16.8 | **82.7** |
| 012 | 32.0 | 7.4 | 35.4 | **63.7** |
| 013 | 36.6 | 16.7 | 47.6 | **65.1** |

Cross-cell spread collapses from **2.8× to 1.3×**. Most of the apparent biological variation was the
threshold moving with contamination. Fixed by the **`thr from`** control (`thrFrames`); `Quality ≥`
also removes the coupling.

---

## 6. Fiji script — `tools/duplicate_organelle_frames.py`

Pre-duplicates organelle pages so every stack matches the movie length. Jython; Script Editor →
language Python → Run. Dry run by default.

**Why it exists:** the viewers were reverted (§7), so they need matching lengths. Detection's
`organelle /` map covers detection only.

Pairing is by cell key: drop extension → drop ilastik token → drop the **strip** regex (anywhere) →
drop the channel **suffix** (at the end). Strip runs first, which is what makes `_ch24` work.

- `_VAPB` dataset: strip `_VAPB`
- `_ch24` dataset: strip **`_ch24`** ← required; without it everything falls to the prefix fallback

Verified dry run on the user's 12 files: all matched **by key**, `N = 2` throughout, 49 524 pages to
write. **Not yet executed for real, and never run under Jython by me** — logic verified in CPython
only. One bug already found and fixed this way: `getTiffFileInfo` returns a *single* `FileInfo` with
`nImages` for contiguously-written stacks, so `len(info)` reported 1 page for every SPT movie.

---

## 7. REVERTED — do not re-apply without asking

I fixed the frame→page map in **every viewer** (Tool 1 player, Tool 2 curate overlay, Tool 3 picker
and Sites/Dwell overlay), then the user asked for it reverted in favour of pre-duplicating frames.
All five files are back to committed state; `cs_seg_every.m` deleted; smoke part (F) removed.

**The user was right to ask.** `cs_channel_mask` also feeds `werMask`, the *support mask* for the
windowed mapper, where `[]` means "no restriction" — so my clamp→`[]` change was not a display change
at all, it could alter which localizations a window admits. That is analysis, and it should not have
ridden along with an overlay fix.

Known remaining behaviour, by choice: with mismatched stack lengths the viewers either clamp to the
last organelle page (Tool 2 curate, Tool 3 picker) or stop drawing (Tool 3 Sites/Dwell, Tool 1
player). Pre-duplication is the sanctioned fix.

---

## 8. Tool 3 Compare (earlier in the session, unrelated to bleedthrough)

`spt_analyze_app.m` + new `spt_compare_group_smoke.m`:

- groupings `condition x mito` / `window x mito`; a `sites` filter (all / mito only / non-mito only);
  a `dw% ≥` spurious-hit gate; a `cells…` per-comparison picker
- table gained `median` and `mode` — **mode is BINNED** (Freedman–Diaconis modal-bin centre);
  `mode()` on continuous per-site values returns the minimum, which looks like a statistic
- `Export points` writes per-datapoint CSVs for Prism (wide one-column-per-group, long with
  identity, plus pooled dwell events)
- Kruskal-Wallis omnibus for >2 groups
- **Bug fixed:** `findPerSite` matched on `siteUID` alone, which collides across experiment folders;
  a condition mapped-but-never-dwelled reported another condition's `k_out`. Now matches on identity
  (srcFolder · file · cellIndex · csID · window) and contributes NO value when unmatched.

On the user's data all four conditions reconcile exactly with their existing CSV (154/175/145/121).

---

## 9. Batch detection at a chosen Top % (settled)

`resolveDetThr` in `spt_app.m`: **Top % was not inherited by un-previewed cells.** Scan seeds
`keepPct = 6` on every cell and only *previewing* writes the tab's value, so setting Top % = 10 and
running the batch left every un-previewed cell detecting at 6 — silently. `Quality ≥` had always been
inherited; Top % now behaves the same way, using "has no stored `thrAbs`" as the test for "never
previewed" (nothing else distinguishes Scan's seeded 6 from a chosen 6).

Built on top of that, for the 93-cell run:

- **`▶▶ Run all @ Top X%`** on the Track tab — applies the tab's Top % to every matched file and
  tracks them, so the per-cell threshold is re-derived from each cell's own intensity distribution
  rather than one absolute value copied across cells. This was the actual defect behind "it keeps
  getting back to 6%".
- **`spt_process_cell` now returns the resolved threshold** (`thrUsed`, `thrSrc`). Without it a batch
  looked as though every cell shared one value and there was no way to audit which cell used what.
- **Euclidean by default when a cell has no ER segmentation**, instead of requesting an ER mode and
  being downgraded per cell.

Verify after a batch by reading `detection.top_percent` and `detection.thr_used` in a per-cell
`_settings.txt` — they should differ cell to cell at one shared Top %. Pooling on one absolute
threshold was what produced the 2.8x cross-cell spread in detections; it is ~1.3x on Top %.

**Tool 2 batch export — an absolute density cut, not only a percentile.** `track_viewer.m` gained a
typeable `max_dn` spinner beside the slider (`on_max_dn_typed` / `on_max_dn_slid`). Typing a value
that falls outside the current range **widens the range** rather than clamping the value — clamping
silently applied a different cut from the one that was typed. The value a user types is used by the
batch as-is on every cell, which is the point: a percentile is per-cell and moves with each cell's
own distribution, an absolute number does not.

---

## 9b. Tool 3 — diffusion correctness and the Engagement tab (newest work)

**Gap-closed steps were inflating D in one of the two modes.** With Tool 1's *Max gap (fr) = 1* a
step can span two frames; its displacement is `4*D*(2*dt)`, so crediting it to one interval doubles D
for that step. `lag1` already weighted by span. **`msdfit` did not** — it lagged over *localizations*
while fitting against `4*k*dt`, the same error by another route, reading ~16 % high on tracks with
25 % of localizations dropped. `spt_track_diffusion.m` now bins by **frame** lag, and every build
carries a per-track gap census: `gapSteps`, `maxGapFr`, `nSteps`.

Regression `spt_gap_diffusion_smoke` is two-sided (an over-correcting estimator fails too) and
reproduces the old localization-lagged fit alongside the new one — 0.3031 vs 0.2610, x1.16 — so the
fix is *shown* to bite. The census is asserted against ground truth recomputed from the fixture, not
against hardcoded numbers: the first version asserted "largest span == 2" and the census truthfully
reported 8, because the drop mask allowed consecutive drops. The census was right; the expectation
was wrong.

**`cs_mito_engage.m` + tab `6 · Engagement`** — the diffusion-contrast readout for the compound
plate. Steps are labelled by where they *started* (BOUND within `d` of the organelle, FREE otherwise)
and D is pooled separately: `Dratio = D_bound / D_free`, below 1 = engagement, 1 = none.

> **The correctness argument is the classification rule, and it must not be "improved".** Requiring
> *both* endpoints inside the zone looks more careful and conditions on the step being SHORT, because
> a long step starting in a narrow zone leaves it. On an **untethered** synthetic cell — one uniform
> D, no tethering at all — both-endpoints gave `Dratio` **0.66**, a convincing false hit produced
> entirely by geometry. Start-only gives 1.004. The cost of start-only is dilution toward 1, never a
> false positive, which is the conservative direction for a hit call.

Verified numbers: driver — tethered **0.206** against a planted 0.20, untethered **1.004**, gapped
**0.234**. Tab — tethered **0.363**, untethered **0.947** (diluted because the scan's middle distance
is wider than the planted zone), `D_free` **0.3548** against a planted 0.40.

The tab has data source, channel (mito/er), a distance **scan** (two bounds + a count → one row per
cell per distance), precision in **nm** (converted to µm — `spt_engage_tab_smoke` asserts this via
`D_free` plausibility, since a µm/nm slip floors every D to zero), min steps, Compute, Export CSV. A
cell that cannot meet min steps shows a **dash and its reason**, never a number. Plots: per-cell
ratio by condition with a `yline(1)` null, and ratio-vs-distance with one line per condition — a real
contrast is strongest at short distance and washes out as the zone widens.

Documented in `docs/help.html` (§ *Tool 3 · Engagement*) and `docs/PIPELINE.md` (stage 7; Compare
renumbered to 8).

**A test-hygiene note that will recur:** adding the tab broke `spt_compare_group_smoke`, which
searched the whole figure for `▶ Compute` and found 2. Compare's smoke now searches **within its own
tab** (`findobj(tab, ...)`). Do the same in any new tab smoke — a figure-wide `pick` is a trap that
springs on whoever adds the *next* tab.

---

## 9c. Calibration edits now actually apply (newest work)

**The defect.** On a dataset whose files carry no pixel size or dt, every tool falls back to the
panel's resting value — one project into a session, that is the *previous* dataset's numbers. The
Experiment tab is where the user corrects it, and it stored the correction faithfully in
`experiment_details.mat`. **Nothing read it back.** `spt_project_calib` — the one resolver Tool 1's
runs, Tool 2's builds and Tool 3's top bar all go through — ranked `_settings.txt`, then the movie,
then the XML, and never the manifest. The Experiment tab showed 0.107 while every other surface used
0.16, with nothing on screen to say they disagreed.

Fixed at the chokepoint: `spt_project_calib` gained **rank 0 = your edit**, above `_settings.txt`.
Only values the panel marked **locked** count — a hand edit sets that and nothing else does, which is
what stops Tool 1's own `setCalib(lock=false)` stamp-back from outranking the file it was read from.

Two traps worth knowing about, both hit during this work:

- **Rank 1 was written to overwrite unconditionally.** Adding rank 0 above it was not enough — the
  settings file silently reinstated the number the user had just fixed. Ranks 2 and 3 had always been
  written `if ~isfinite(...)`; rank 1 had not. Guard added.
- **`cs_experiment_scan` must NOT read the manifest** — it *fills* it. It passes `useManifest=false`,
  so a rescan reports the filesystem and the panel re-applies the edit on top. Without that an edit
  becomes its own evidence and no rescan can ever show what the files contain.

**Propagation**, all newly wired: the panel's `onChange` → `onCalAuto` updates the **top bar live**
(edited fields tinted green, tooltip "YOUR value, typed on the Experiment tab") and rewrites
`analysis/cs_calib.mat` so `cs_config` carries it downstream; the `Calib` struct sent to the build
gained an **`edited` list** so `TrackImporter_direct/cell_calib` ranks a correction above the cell's
own TIFF tags and above the XML's `frameInterval` (rank 0 there too). Tool 1's `cellCalib` already
ranked edits first at run time — that half was fine.

**Dimensions.** `spt_tiff_calib` now returns `.width`/`.height`, and `spt_project_calib` passes them
through — from the SAME `imfinfo` the calibration is read from; the first version called it twice,
which on a 5 700-page stack is not free. Shown on the Tools 2/3 top bar as `256×200 px` beside the
FOV. **The FOV is no longer read from anywhere** — it is always `(width-1) × pixUm`, recomputed from
whichever pixel size won, so a corrected pixel size moves it. Previously the width was only read
inside the "pixel size came from the movie" branch, so the common case (pixel size from
`_settings.txt`) reported no width and no FOV, leaving a stale FOV on the toolbar.

**Bulk apply** (the Experiment tab's calibration row): one `µm/px`/`dt` to the **selected rows** or
to **every row the filter shows** — the button names the count, so a stale filter is visible. 0 in a
field leaves that field alone. Applied values are `edited` + locked, identical to typing one in. Two
buttons rather than one that infers scope from an empty selection, because "nothing selected" must
not silently mean "all 93". Overwriting a *measured* value confirms first; overwriting `missing`,
`panel`, or an earlier edit does not (prompting for those trains the prompt to be clicked through).
One `notifyChange` per batch — each one saves the manifest and re-resolves the host calibration.

Regressions: `spt_calib_edit_smoke` (resolver: rank, that it bites, lock-only, per-field, no scan
loop, project scoping, dimensions + derived FOV), `spt_calib_ui_smoke` (the wiring, offscreen: top
bar follows, FOV follows, `cs_calib.mat` written, build told which fields were edited), and
`spt_calib_bulk_smoke` (scope by filter, scope by selection, edited+locked, blank-leaves-alone, one
save, resolver answers with the applied value).

**The curate overlay had the same bug one layer down.** `track_viewer` draws the raw frame and the
organelle masks across `Overlay FOV (um)`, sized from the movie's **own TIFF tags only**. No
metadata -> NaN -> assignment skipped -> the spinner keeps its shipped **27.61 µm**, the old rig's
FOV, while the tracks are in µm at the project's real scale. The image is drawn ~12 % too wide on a
256 px / 0.097 µm/px movie (tracks 24.735 µm vs image 27.61) and the emitter ring sits on background
instead of on the molecule. **This is why it looked file-specific** — a movie that carries its pixel
size was always fine.

Fixed by passing `opts.pixUmFcn` from the host (a LIVE handle, so a calibration corrected on the
Experiment tab re-sizes the overlay without re-embedding the tab). Order: movie tags -> project
pixel size -> leave alone. The source is now named in the overlay status line and an unsupported
width is tinted amber, because a silent stale 27.61 is exactly what made this read as a
segmentation or drift problem rather than a scale problem. Regression: `spt_overlay_fov_smoke`,
which asserts the BROKEN state first so the fix cannot pass for an unrelated reason.

**Tool 3 had the same exposure, and it was worse.** Tool 3 reads no movie metadata at draw time —
it uses `Tracks(k).calib`, stamped once at build. `cell_calib` resolved the pixel size from the
cell's own IMAGE metadata, then the panel, then `0.10785`, and **never read
`tracks/<base>_settings.txt`**, which is Tool 1's record of what it actually tracked with. Those
disagree exactly when the user overrode the pixel size in Tool 1 — the whole no-metadata workflow —
so the coordinates are at the override and the build stamped the rejected tag. On the user's numbers
that is 0.16 vs 0.097, a **65 %** error, not 12 %. `cell_calib` now ranks settings above the image
(below only a hand edit), and `calib.fovUm` is DERIVED as `(width-1) x` the winning pixel size
instead of being resolved separately. Regression: `spt_tool3_scale_smoke`.

Also fixed: the dwell organelle overlay stepped the mask by `fov/W` and placed 1-based column `c` at
`c*ux` — one camera pixel off (~0.1 µm) against contact sites 0.1-0.5 µm across. Now `fov/(W-1)` and
`(c-1)*ux`. Display only; ER/mito DISTANCES come from Tool 1's CSV and never went through this path.

**Verified on the user's real data** (`~/Desktop/Acquisition-15`, one cell `ROI`, 256x256, 10 000
frames, movie carries NO metadata, `_settings.txt` records `pixel_um = 0.097 / src = edited`).
Rebuilt through the app's own Build button; the stamp is now `pix 0.097 (settings-derived, reported
as edited) / FOV 24.735 (derived) / dt 0.006` — the FOV was **27.61** before. Alignment measured by
mapping each localization to a raw pixel (`col = x/pixUm + 1`) and finding the local intensity peak,
over 684 localizations on 60 frames:

| pixel size | median offset | within 1.5 px |
|---|---|---|
| 0.097 (correct) | **0.75 px (73 nm)** | 92 % |
| 0.10785 (old default) | 3.72 px (402 nm) | 7 % |

0.75 px is localization noise plus peak-pixel quantization — i.e. aligned. NB the offset metric
SATURATES at the search-window half-width, so it cannot show the linear-in-radius signature of a
scale error; the offset magnitude is the discriminating statistic, not its trend.

**The mask-extent fix is now verified against ground truth too**, on `~/Desktop/CysLig` (a
labmate's plate, 93 cells, mito_seg present, no er_seg). Its SPT movies DO carry ImageJ metadata
(0.0967821 um/px, 0.0267118 s) — it is the mito TIFFs that carry none, which does not matter since
the mask is drawn across the FOV. Both are 256x256 x 5000 pages, so mask pages match frames 1:1
(the Fiji duplication script did its job).

The test: Tool 1's `MITO_DIST_UM` is computed per localization without ever touching the display
path, so it is genuine ground truth for the overlay geometry. Sample the drawn mask at each
localization using the app's extent mapping and compare `mask says inside` with `MITO_DIST_UM <= 0`:

| cell | n | inside by Tool 1 | new convention | old convention |
|---|---|---|---|---|
| Plate1 | 3666 | 48.2 % | **100.00 %** | 95.72 % |
| Plate2-002 | 3791 | 36.6 % | **100.00 %** | 97.73 % |

100.00 % is exact pixel-for-pixel reproduction of Tool 1's own mask sampling, which is what the
`fov/(W-1)` step and the `(c-1)*ux` placement should give: `ux` then equals the pixel size exactly.
The old convention put 2-4 % of localizations on the wrong side of a mito boundary — i.e. that
fraction of every contact-site judgement made by eye off the overlay.

Use CysLig for any future overlay work; Acquisition-15 has no segmentation at all.

**The subtlety to keep in mind if this comes up again:** for overlay ALIGNMENT the correct pixel
size is the one that produced the coordinates, not the one that is physically true. If a user
corrects a calibration but does NOT re-track, `_settings.txt` and the edit disagree, and the tracks
are still at the old scale. Rank 0 (the edit) then wins and the overlay will be drawn at the new
scale while the coordinates are at the old one. That is the right call — the data is mis-scaled and
must be re-tracked — but nothing currently WARNS about the disagreement. Worth adding.

Still open there: `pick_overlay` (the manual escape hatch) reports `spans %.4g um` but never SETS
the FOV, so a manually picked overlay keeps whatever width was in force. Low priority — the auto
path is what everyone uses — but it is the same class of bug.

**Two pre-existing bugs the bulk test flushed out**, both in `spt_experiment_panel`:
- `filterRows` called a `tern()` helper the file **never defined**, so every keystroke in the
  Experiment tab's filter box threw and the box did nothing. Present in HEAD: two uses, zero
  definitions. Nothing else calls `filterRows` with a non-empty query, so it never fired.
- A `shownRows` accessor written `@() rowMap(:)'` captured `rowMap` **by value at construction** —
  the same gotcha the file already carries a note about for `getCells`. Now nested. Worth watching
  for: this file mixes nested accessors and anonymous ones, and the two look identical at the call
  site.

**Tell the user:** anything built or picked under the old behaviour was built at the *fallback*
scale, not their correction. Reopen the project, confirm the top bar shows the edited numbers, then
rebuild — and re-run the picker if sites were already placed, since those were positioned on the old
µm scale.

---

## 9d. Build & QC left column — selection, not just histograms

Two panels retired: the track-LENGTH histogram (readable but not actionable) and the pooled
stepwise-D histogram (the same measurement as the stepwise D(t) already on the right). In their
place a selection row directly under the cell table: **`len ≥`**, **`near mito ≤`** (checkbox +
threshold), a count label, and **Export D CSV**. The D distribution, the CSD and the track map all
follow the selection; the ER/mito histogram deliberately does NOT, because that is the plot you read
the mito threshold off, so filtering it by that threshold would be circular — the threshold is drawn
on it as a dashed line instead.

The distance cut is a **channel dropdown**, not a mito-only checkbox — `any distance` / `near mito ≤`
/ `near ER ≤` — and the item list is rebuilt per build from the channels that actually carry finite
distances, so a project with no ER is never offered a filter that would silently select nothing (that
reads as a broken filter rather than as absent data). The chosen channel drives the threshold line's
colour on the ER/mito histogram and appears in the export filename (`..._mito0.20_`, `..._er0.20_`).
Adding a third channel is a change in `distOf` and `refreshDistChannels` only.

The distance cut is the track's **MEDIAN** signed distance, matching how Dwell summarises a track against
a footprint. A `min()` rule would select any track that ever brushed a mitochondrion, which is a much
weaker claim; `spt_qc_select_smoke` has a fixture track whose median is +1.20 and whose minimum is
-0.90 specifically so the two rules disagree and the test can tell them apart.

Export writes `analysis/qc_trackD_<fitmode>_<filters>.{wide,long}.csv` — wide is one Prism-pasteable
column, long carries cell, track, n_loc, D, **fit_window_pct**, sigma_loc and median mito. The fit
window travels with the value because an adaptive R² fit chooses it per track, and a D exported
without it cannot be compared against a D fitted over a different span.

**Picking a cell, and exporting across cells.** Clicking a row of the Build & QC cell table now
selects that cell for QC; it sets the dropdown rather than bypassing it, so both routes lead to one
code path and the control still shows which cell is displayed. Export is two buttons — **Export
shown** (the QC cell, narrowed by the filters) and **Export ALL cells** (every cell in the build,
same filters, whichever one the dropdown shows). Both go through `qcSelectionOf`/`qcRecords`, so the
all-cells file cannot drift from what the panels would show cell by cell. The long file carries
`cell` and `condition` (from the manifest) on every row, so 93 cells come out as one pivotable file.
Verified on the CysLig subset: click row 2 -> that cell; shown = 22 tracks/1 cell; all = 64 tracks/3
cells, matching the 64-of-438 the pooled view reports.

**An export that writes a file silently reads as an export that did nothing.** The status line sits
at the top of the tab and the Export buttons at the bottom left, ~600 px apart, so the confirmation
was effectively invisible. It now lands in three places: the status line, the **Build log** (a
record you can scroll back to), and a two-second green flash on the label beside the button.

> ### exportapp MIS-RENDERS A NESTED uigridlayout — do not "fix" this layout from a screenshot
>
> A `uigridlayout` nested inside a `uigridlayout` is painted several rows low by `exportapp`, while
> its `Position` is correct. Minimal repro (12 lines, no app): a [5 1] grid of
> table / nested-grid / 3 axes reports `qs.Position = [1 551 400 32]` — row 2, directly under the
> table — and exports it drawn between axes 2 and 3, with an empty band left where it belongs.
>
> This cost most of an hour: the render was read as a layout bug, "fixed" twice (explicit
> `Layout.Row` on every child, then replacing `legend()` — see below), and neither changed the
> export because nothing was wrong. **Verify this tab by Position, not by exportapp.**
> `spt_qc_select_smoke` asserts the ordering numerically for exactly this reason.
>
> Renders remain the right tool for everything else — three real layout bugs earlier in this work
> were only visible in one — but not for a tab containing a nested grid.

Found on the way, and worth knowing generally: **`legend()` on an axes inside a uigridlayout parents
itself to the LAYOUT, not the axes, and has no `Layout` property**, so it is auto-placed into a grid
cell of its own. The ER/mito panel's legend was doing this. Replaced with `text()` in the axes.
Any new legend in a gridded tab will do the same thing.

---

## 9e. Hand curation, shared by Tool 2 and the Engagement ratio

**`cs_track_exclusions.m`** — a persisted, identity-keyed list of tracks the user rejected, written
to `analysis/track_exclusions.csv` (plain text, with a **reason** column, so a rejection can be read,
diffed, edited in a spreadsheet and defended later). A rejection is a judgement about ONE track, so
it is recorded as one and applied at the moment of measurement; rebuilding to drop a track would
discard every other decision and take minutes on 93 cells.

**Identity is (cell file, ORIGINAL track column)** — never the column of whatever struct is on
screen. A subset renumbers its tracks from 1, so track 30 of an examples file is not track 30 of the
build. `cs_track_slice` (extracted from `cs_engage_examples`, now shared) records `.srcCols` on every
slice and composes across repeated slicing; `cs_track_exclusions` resolves through it. Getting this
wrong would silently reject a different track, which is why `spt_curate_engage_smoke` asserts it
directly on a deliberately offset subset.

Wired into: **Tool 2's Build & QC** (`✖ Reject track` / `↺ Restore track` on the selected track —
the pooled panels, both D exports and the count label all stop counting it) and **Tool 3's
Engagement** (Compute re-reads the file and drops them before `cs_mito_engage` sees them, so a
rejection made in Tool 2 changes the ratio without reopening; the status line says
`N hand-rejected track(s) EXCLUDED`, because a curated ratio must not look identical to an
uncurated one). The gallery and the examples export use the same curated set.

**Rejected tracks stay VISIBLE in the map, drawn red.** The first version dropped them from the
track list, which also dropped them from the map — and a track you cannot click is a track you
cannot un-reject. The toggle was one-way until the test caught it. They are excluded in
`qcSelectionOf` instead.

Also removed here: the 2-second timer on the export confirmation. It fired into a deleted figure
after the app closed, and a confirmation that vanishes was the original complaint anyway — the ✓ now
stays until the next redraw.

---

## 9f. Three defects a real 93-cell plate found that no fixture did

**A subset was becoming the ACTIVE BUILD.** `onLoadTracks` stamps whatever you load as active, so
loading `examples_mito_110nm.mat` to inspect it made a 3044-track subset the project's build — and
the user's Engagement screenshot was computed on it. That is not merely fewer data, it is BIASED
data: the subset's tracks were pre-selected for touching mito, so `D_free` is computed only from
steps of molecules that also go near mito, the free pool is depleted of exactly the molecules that
never approach, and every ratio is dragged toward 1. Their Baseline read **1.1**. `examples_*` files
now load for inspection without touching the active build, and say so in amber.

**A trackless cell had no name.** `cs_mito_engage` skipped a cell with an empty matrix, leaving
`E(k,:)` at the default `emptyRec()` — blank file, NaN distance — so the app labelled it by index
and showed `cell 65`, `cell 72`, `cell 73` on a plate that has no such cells. They were the three
cells of the SUBSET where nothing came within 110 nm. Such a cell now reports its real file name and
`no tracks in this cell`.

**`cs_track_slice` returned early without `.srcCols`** for a trackless cell, so the caller's
`vertcat` hit "the number of fields in structure arrays being concatenated do not match" — which
surfaced as an error painted across the gallery axes, several frames from the cause.

All three needed a cell with ZERO tracks, which no fixture had. Both smokes now carry one.

**Also made honest:** the Engagement `data` dropdown offers *experiment (all folders)* and
`onEngageCompute` has only ever measured the current project's build. It now says so on the status
line when that option is chosen. Cross-folder pooling for engagement is still unimplemented — see
Open threads.

---

## 9f-bis. Two UI defects worth remembering the shape of

**The QC selection row was 516 px of fixed-width controls in a 331 px column**, so the last buttons
were not cramped — they were off the edge and invisible. It is now TWO rows with INDEPENDENT column
sets (`qsA` filters, `qsB` count + actions), because one shared column cannot be both a 50 px
spinner and an 86 px button. Verified by POSITION, not by a render: every child's right edge is
measured against the parent width. `exportapp` still mis-paints this nested grid (see 9d), so a
screenshot cannot answer the question the check answers.

**The build Name box went stale when a subset was loaded.** `setActiveTs` is what updates it, and it
is deliberately skipped for an `examples_*` file so the subset cannot become the active build — so
the box kept its previous value and named a file that was not on screen. It now snaps back to the
ACTIVE build's name. Not to the subset's: the box answers "what will Build write?", and writing a
build over the examples file is exactly the confusion the subset guard exists to prevent.
`spt_curate_engage_smoke` (6c) asserts all three: it changed, it is not the subset, it is the build.

---

## 9g. A stale active-build pointer silently biased a whole analysis

The Engagement tab reported Baseline 1.038 / Compound 314 **0.707** on the user's plate. Both wrong:
`analysis/active_trackstruct.txt` named **`examples_mito_110nm.mat`**, a 3044-track SUBSET, instead
of `CysteineLigand.mat` (7615 tracks). Recomputed on the real build the same cells give Baseline
**1.175** and 314 **1.068** — the conclusion reverses.

The bias has a direction worth remembering: an examples subset is *tracks that touch the organelle*,
so `D_free` is computed only from molecules that ALSO go near mito. That pool is depleted of exactly
the freely-diffusing molecules that make `D_free` large, so `D_free` falls, and the ratio is dragged
**down** — toward a false hit.

The write path was guarded earlier (loading a subset no longer stamps it active), but that does not
repair a pointer already on disk, and a stale pointer is silent: the tool just reports different
numbers. `cs_active_trackstruct` now **ignores** any pointer naming `examples_*` (with a warning)
and never falls back to one in its last-resort scan, so an affected project repairs itself on the
next read. `spt_curate_engage_smoke` (6e) asserts it.

**Lesson for anything similar:** a guard on the WRITE path leaves every project that was already
written. When adding one, ask what repairs the existing state — and prefer refusing the bad value on
READ, which fixes past and future in one place.

---

## 9h. uigridlayout row overflow — the recurring bug, and how to actually test for it

Three times now a control row has been given more children than columns. uigridlayout does not
complain: it **grows the grid**, wraps the extras onto a row nobody declared, splits the height you
asked for between them, and lets the last child inherit the elastic `'1x'` column. The symptom is
every control in that row rendering at half height with one stretched across the panel.

Latest: the picker's gates row `rD` was `[1 7]` holding **nine** children (split peaks, three
label+spinner pairs, explain checkbox, explain label). `min locs/site` inherited the `1x` and
`explain spot` was pushed to a second, clipped line.

**Checking `Layout.Row` cannot catch this.** Measured directly: declare `[1 3]`, add five children,
and `numel(RowHeight)` comes back **2** — MATLAB grew it, so `Layout.Row <= numel(RowHeight)` is
true by construction. My first guard asserted exactly that and passed on the broken layout.

**What works is the rendered HEIGHT**, which is also what the user sees. `cs_picker_support_smoke`
(7) walks every uibutton/uicheckbox/uispinner/uidropdown/uieditfield in the picker and fails any
under 18 px. On the broken layout it reports 5 controls at **10 px**; on the fixed one everything is
30. Copy that assertion into any smoke that builds a control-heavy tab.

Rule of thumb when editing these rows: **count the children, count the ColumnWidth entries, make
them equal**, and put the elastic `'1x'` last.

---

## 9i. The track player crashed on click — two faults, one of them a re-entrancy race

Reported from `run_curate`: clicking a track threw twice at once.

```
Error while evaluating TimerFcn for timer 'timer-4'
'Value' must be a double scalar within the range of 'Limits'
Dot indexing is not supported for variables of this type
  at spt_track_movie/composite (line 187):  imread(R.sptPath, fr)
  from spt_track_movie/load_ (line 68)
```

**Fault 1 — a queued tick.** `stop(tmr)` prevents future firings; it does NOT cancel a callback
already in flight. That last tick clamped `sld.Value` to the OLD `nfr` while `Limits` had already
been set from the new movie. `tick` now re-validates `playing`, `R`, `ax` and `sld`, and clamps to
`sld.Limits` rather than to `nfr` — during a reload the two disagree, and that disagreement is the
error. `clearView` also stops the timer now; setting `playing=false` was not enough because `tick`
never consulted it.

**Fault 2 — RE-ENTRANCY INTO `load_`, which is the real one.** Read the stack carefully: `composite`
was reached from **`load_` line 68**, not from a tick. `R` passes the `isstruct` guard at line 43 and
is a double by line 68. Setting uicontrol properties on a uifigure (the `chkER`/`chkMi`/`btnS`
`Enable` writes) **flushes the graphics queue**, so a queued click ran `drawSelected` → `load_` again
*inside* the first one, set the shared `R` to `[]` (that cell has no matched movie), and the outer
call resumed with `R` gone. A `loadGen` counter now makes the superseded load abort; `composite` is
additionally defensive.

**Note on the test.** My first smoke asserted the tick guards and PASSED with the fix reverted — it
was not reproducing the reported crash at all, because `draw()` was already guarded and the tick
path never reached `composite`. Only re-reading the stack showed the call came from `load_`. The
race itself is not deterministically reproducible, so assertion 4 checks the property that the fix
provides instead: after two loads the slider limits and the title describe the SECOND movie, which a
half-applied first load would break.

**Generalisable:** in a uifigure, any property write can flush the queue, so any nested function
holding shared state across one is re-entrant. `draw()` already carried a comment about this; `load_`
did not.

---

## 10. Open threads

1. **`_ch24` may itself be interleaved.** `_spt12` was ch1+ch3 alternating. If `_ch24` is ch2+ch4 the
   same way, the ×2 organelle duplication is right for overlays but detection would again span two
   channels. The Detect tab will open the interleaved row on its own if it tests as alternating.
2. **Linear unmixing** is the physical fix for the ch3 bleedthrough and is still unbuilt. ch4 is
   exposed simultaneously with ch3 on the other camera, so it is inherently registered. Blocked on
   whether ch4 is exported. Shape filtering only halves the excess: ch3 sits at 3.5× ch1 after R=2,
   not 1×.
3. ~~Nothing is committed.~~ **Resolved 2026-09-28** — committed and pushed on
   `dual-color-tracking`; see the header. The four-tool split and the dual-colour pointer are in the
   README.
4. **The rest of the engagement menu is unbuilt.** The user picked "add all, I will look later" and
   then asked for the diffusion contrast first. Still open: occupancy *enrichment* (needs the area
   fraction, unlike the raw `occupancy` field already exported), distance-resolved dwell / k_off,
   k_on (arrival rate at the interface), a radial profile of D against distance, and the scoring
   layer that ranks the 4 compounds. The plate is **2 active, 2 inactive** — that is the benchmark
   any scoring layer must reproduce before it is trusted.
5. **Track counts vary a lot** between cells (10 540 / 14 373 / 17 746 on similar detection counts).
   Worth understanding before pooling.

---

## 11. Working notes

- MATLAB: `/Applications/MATLAB_R2024b.app/bin/matlab -batch "<smoke>"`; lint with
  `bin/maca64/mlint -id <file>`. Tool 2/3 driver smokes need `addpath('../../tool1_track')`.
- **Assert on every string replacement.** Two edits this session silently did nothing because the
  target text did not match (`ColumnSpacing',7` vs `6`), leaving colliding UI controls. The render
  caught them, not the code.
- **Render the UI after layout edits.** `exportapp(fig, png)` offscreen. Three separate clipping /
  truncation bugs were only visible in the image.
- The user's data is on `~/Desktop` and shell access to it has lapsed at least once mid-session
  (macOS TCC). MATLAB may still read it when the shell cannot.
- Repo convention: every behaviour change gets a `*_smoke.m` with assertions that state the defect
  in the failure message. Verify a new regression test actually bites by temporarily restoring the
  old behaviour.

---

## 12. Added 2026-09-28 — frames replaced seconds, and the files say their own structure

The seconds-based matching is **gone**, in both toolkits. `spt_time_match.m` and its smoke were
deleted. The acquisition **frame / timepoint** is now the clock everywhere.

New and changed:

| file | what it does |
|---|---|
| `tool1_track/1_read_files/spt_tiff_labels.m` | **NEW.** Reads ImageJ per-page slice labels (tag 50839, magic `IJIJ`, UTF-16BE; byte counts in 50838). Port of dcSPT's `dc_tiff_labels`. |
| `tool1_track/1_read_files/spt_interleave_check.m` | Asks the **labels first**. `.source` is `'labels' \| 'correlation' \| 'conflict'`. A one-channel label does **not** clear a stack whose pixels alternate — that stays a conflict for a human. |
| `tool2_analyze/2_reference_channels/spt_page_map.m` | **NEW.** Relations `perFrame \| perTimepoint \| window \| single \| unknown`, plus `.interleaved` and `.agreesWithLegacy`. |
| `tool2_analyze/2_reference_channels/cs_channel_mask.m` | Gained a `'PageOf'` option. **Default behaviour unchanged.** |
| `docs/EXPORTS_field_guide.html`, `docs/exports_snippets.m` | 34 exports documented, 15 runnable snippet blocks. |

## 13. Two unit conventions that differ between datasets — check, do not assume

**`refboundary` is nanometres in VAPB and microns in current SPTinMatlab.** `cs_window_mapper`
line 182 takes `refb` in µm, hands `refb*1000` to the density kernel (line 260), and stores µm on the
record (line 269). The published VAPB `CS.refboundary` is nm — `polyarea` on it needs `/1000` per axis.

This matters because `inpolygon` gets `refb` directly. A nm boundary against µm coordinates makes
every site effectively 1000× too large, `LocIDs` swallows the whole window, and nothing errors. **The
one-line check:**

```matlab
median(arrayfun(@(e) polyarea(e.refboundary(:,1), e.refboundary(:,2)), W) ./ [W.areaUm2])
% == 1      -> microns, current convention
% == 1e-6   -> nanometres, the VAPB/old convention
```

The CysLig project checks out at exactly 1. It is fine.

**`segEvery` (`frames.spt_per_organelle`)**: the run uses `segEvery`, the picker uses `frame+1`, so
they disagree whenever `segEvery > 1`. All 93 CysLig settings files record `1`, so that project's
`MITO_DIST_UM` is safe — but grep the settings before trusting any mito result:

```bash
grep -h "spt_per_organelle" <project>/tracks/*settings.txt | sort | uniq -c
```

## 14. `LocIDs` — what they are, and how to audit a project

**`LocIDs = find(mnID)` are linear indices into that cell's `Tracks(i).matrix` (frames × tracks).**
They are only meaningful against a build of the *same shape*. Re-track or re-curate a cell and the
stored indices silently point at different (frame, track) cells — nothing errors, and every
downstream number quietly changes.

**The test that cannot be faked:** resolve each site's `LocIDs` against the build and check the
coordinates land **inside that site's own outline**. Stale indices scatter. Audited on CysLig
2026-09-28, all 464 sites:

| check | result |
|---|---|
| index out of bounds | 0 |
| `LocIDs` inside their own outline | **100.0%** (median 1.0000, min 1.0000) |
| `numel(LocIDs) == nMemberLocs` | 100.0% |
| `numel(refDeff) == numel(LocIDs)` | 100.0% |
| `neighborIDs == boxLocIDs \ LocIDs` | 100.0% |
| membership recomputed from today's build | **463/464 exact** |

The single mismatch is a **Sites-tab per-site track exclusion** (`mnID(:,drop) = false`, mapper
line ~222) that a naive recompute does not replay — an extra localization 24 nm inside the outline on
a track column the site does not list. Not a defect. Replay `dropCols` if you rebuild this check.

**Two mistakes I made doing this audit, both worth avoiding:**

1. Matching cells with `contains(trackFiles, base)` produced **21 false out-of-bounds** — the base
   `...-328-012` substring-matched the `-b` variant of the same cell, which has a smaller matrix. Use
   exact `==` on the full file field.
2. I grepped for callers and piped through `head`, concluded "no GUI caller", and told the user so.
   The caller was below the cut. **Count matches before truncating.**

**Also check stage ordering by timestamp** — it is invisible otherwise. On CysLig:

```
CysteineLigand.mat  (build)          2026-09-27 15:13   <- newest, but harmless (matrices preserved)
CSW_final.mat       (sites, LocIDs)  2026-09-24 13:13
cs_engage.mat       (engagement)     2026-09-23 11:28   <- STALE: predates its own input
cs_window_dwell.mat                  2026-09-23 11:29   <- same run, same staleness
```

## 15. Engagement — the metric saturates, and the fix is already in the GUI

**`fracEngaged` on the default denominator is not weak, it is saturated.** The stored CysLig result
ran with `denominator = 'members'`: 89.8% of tracks engaged, **median `fracEngaged` per site exactly
1.000**. A member track is one with ≥1 localization *inside the outline*, so membership already
implies contact. `cs_engage_classify`'s own docstring says this at line 29.

Recomputed with `denominator = 'box'`: 72.7% engaged, median 0.800, tracks 1761 → 2306.

**It is reachable from the GUI, and it saves.** `cs_window_dwell` forwards the option through
(line 136–139, `'denominator',...,'tracks',...,'save',doSave`), and the Dwell/Engagement tab's
**Compute dwell** passes `save=true` with the dropdown's value (`spt_analyze_app.m:2750`). So:

> Contact sites tab (load the build — the box option needs it in memory) → Dwell/Engagement tab → set
> the denominator dropdown to **"of tracks in the box"** → **Compute dwell**.

That rewrites `cs_engage.mat`, `cs_engage_tracks.csv`, `cs_engage_sites.csv` and
`cs_window_dwell.mat` against the current `CSW_final.mat`. **No code change needed.** The dropdown
(`ddDwDen`, `spt_analyze_app.m:2683`) defaults to `'of member tracks'` and its tooltip already records
the 90% / 73% / 41% figures.

**Two further confounds that re-running does NOT fix:**

- **Exposure.** `fracEngaged` vs `nTracks`: Spearman **ρ = −0.37, p = 9×10⁻¹⁷**. Sites that saw 1–2
  tracks are 84% at exactly 1.0; sites with 11+ are 8%. **101 of 464 CysLig sites saw ≤2 tracks.**
  Nothing in the outputs pairs the fraction with the exposure. Never quote a `fracEngaged` without
  median tracks/site beside it, and compare only at matched exposure.

| tracks/site | n | median fracEngaged | % at exactly 1.0 |
|---|---|---|---|
| 1–2 | 101 | 1.000 | 84.2 |
| 3–4 | 150 | 0.750 | 39.3 |
| 5–6 | 84 | 0.800 | 33.3 |
| 7–10 | 105 | 0.700 | 18.1 |
| 11+ | 24 | 0.679 | 8.3 |

- **The box denominator is too narrow — OPEN.** The docstring says box takes CysLig from 1,762 to
  **4,016** tracks. The current build gives **2,306** (1.31×, not 2.28×), and the mapper's own
  `nTracksNear` totals **2,253** — *fewer* than the box set built, with `boxUm = 1` µm against site
  radii ~0.17 µm. Either the docstring was written against a different build or the box track
  assignment regressed. **This is the single thing standing between CysLig's ~70% and VAPB's 41%.**
  Unresolved; reproduce the 4,016 before trusting any engaged fraction here.

**Do not "add Kaplan–Meier" — censoring is already handled.** `cs_dwell_histogram` reports
`tau = total time engaged / visits seen to END`, the censoring-aware exponential MLE, flags
`censorHeavy` above 50%, offers a survival plot, and carries `.byCell` as the unit of replication.
I told the user it was missing; it is not. The biased statistic is the **median**, which I had been
quoting. Use tau. (66% of CysLig engagements are censored.)

**The ground truth is narrower than it looks.** `VAPB_nature/BindingInfo.mat` holds 160 annotated
sites; VAPB has exactly 160 `MitoFlag` sites; **the sets are identical**, and `trackBinding` on `CS`
is empty for all 147 non-mito sites. So the annotation the 0.30 s `minEngage_s` was tuned against is
**mitochondrial sites only**, VAPB's "41% engaged" is a mito number, and the classifier has never been
checked on the class that is 81% of the CysLig sites. `MitoFlag` there is a genuine per-site call, not
a relabelling of "was annotated" — the flagged sites are scattered non-contiguously across all 24
cells.

## 16. The CysLig vs VAPB analysis, as it stands

Read-only against `~/Desktop/CysLig` and `~/Desktop/VAPB_nature`. **Nothing was written to either.**

Coverage: 93 manifest cells, 63 flagged `exclude`, **29 with sites**, 464 sites. Baseline has n=2
cells, so no cell-level test is possible there.

**Mito vs non-mito sites are the same site.** Pooled 86 mito / 378 other, Mann–Whitney: area p=0.96,
D_in p=0.38, D_out p=0.16, **D_in/D_out p=0.96** (0.895 vs 0.812), %engaged p=0.50, dwell p=0.92,
k_out p=0.73. Only occupancy differs — locs/site 100 vs 129 (**p=0.0008**), enrichment 1.60 vs 2.03
(**p=0.0001**), which is the same effect twice since enrichment is density over background.

**The confinement is real but not mitochondrial.** D_in/D_out is ~0.82 pooled (p<10⁻¹⁵ vs 1.0) and
sits below 1 in *both* classes. VAPB shows **no** slowdown at all, at either class (mito 0.996,
non-mito 1.000). Caveat: density-defined sites make D_in/D_out partly circular — a randomly-placed-site
control was offered and is not built.

**Sites avoid mitochondria, by about half.** Placing fake sites at random localizations from the same
cell and flagging them with the mapper's own rule (0.6 µm neighbourhood, median signed `MITO_DIST_UM`
≤ contact; at 200 nm this reproduces the stored `MitoFlag` on 94.2% of sites) predicts **34.9%** at
mito. Observed **18.5%** — obs/null **0.49**, signrank **p=0.0006** over 29 cells. Note the naive
area comparison points the other way (mito covers ~13.8% of the field dilated by the contact distance)
because the field includes cell-free area; the localization-based null is the right one.

VAPB reference: 24 cells, 307 sites, 52.1% mito, area 0.086 µm², D_in 0.237, D_out 0.240.

**The paper's enrichment coefficient is largely the mito fraction in disguise** — the raw coefficient
tracks %mito almost perfectly, and normalised per site every condition sits at 0.63–1.31 against
VAPB's 1.015.

**All absolute diffusion coefficients are bounded by an open question the user has not answered:**
whether `c:2` and `c:4` are the same molecules 10 ms apart or two fluorophores. Ratios are safe.

## 17. Not done, and explicitly offered

1. **The box-denominator gap (§15) is the highest-value open item.**
2. `cs_project_audit.m` — the §14 audit as a reusable driver plus smoke test (bounds, inside-outline,
   count agreement, neighbour set algebra, stage-ordering by timestamp). Recommended to the user,
   not yet authorised.
3. An exposure guard: `nTracks` beside `fracEngaged` in `cs_engage_sites.csv`, and a Dwell-tab warning
   when many sites fall below a few tracks. Same status.
4. A randomly-placed-site control for the D_in/D_out finding.
5. Writing the CysLig analysis up as a shareable page.

---

## 18. Added 2026-09-28 (later) — Build / Analyse: the squashed strip, integrated intensity, a loadable export

**The squashed "colour by / arrow ×" strip was §9h again, the fourth time.** The quiver's option row
held SEVEN children in `ColumnWidth` of six; MATLAB appended a `'1x'` row for the status label and
split the 34 px strip into two 17 px rows. The controls still REPORT 22 px — they overflow their cells
and are clipped — so a height check cannot see this one. What catches it is the structure:
`spt_vectors_tab_smoke` (5) fails any multi-column grid of controls in the tab with more than one
row. Each panel of the lower half now carries its own control row, and the half has no padding of
its own (the tab's grid already pads). The tab split is `1.7x : 1x` (was 2.1). At 2000×1135 the quiver
axes went 193 → 263 px tall.

**The per-track intensity trace plotted MAX, not mean and not integrated.** `intens(:,j,2)` is the
brightest pixel (`intens` pages are MEAN / MAX / TOTAL from Tool 1, all raw, nothing subtracted), and
the "background" in its title was just the last fitted level. It is now MEASURED FROM THE MOVIE by
`tool1_track/2_detect/spt_spot_intensity.m`: the disk sum less `nDisk × median(ring)`, with every other
detection of that page (from `allSpots`, untracked included) masked out of the ring. Radii are
spinners above the plot (spot r 3, ring 5–8 px, mask on), and the result is cached per cell, track
and radii. Measured on synthetic frames (`spt_spot_intensity_smoke`): exact to 0.5% on a flat background;
two bright neighbours in the ring move the unmasked median +5.8 counts/px (160 counts over the disk)
and the masked one +0.4; a bleaching trace with a neighbour passing reads 5802 → 2917 → −11, two steps.

Two things learned building it, worth keeping:
- **The mask radius must be spot r + 1, not spot r.** A neighbour four times as bright still puts
  ~100 counts a pixel into the ring 3 px from its centre; at 4 px it is ~9.
- **A median alone does not make masking unnecessary.** On a noise-free ring a neighbour covering less
  than half of it moves the median not at all, which is why the first version of the test passed
  without masking. On real, noisy frames it moves it to a higher quantile of the noise, and every disk
  pixel carries that shift.

Movie pages are `frame + 1` (Tool 1 detects every page of the stack it tracks); positions convert as
`x_px = X_um / px + 1`. A page the movie does not have gives NaN points and the subtitle says how many
— the sign of a wrong or trimmed movie. With no movie, it falls back to stored TOTAL and says "NO
background subtracted".

**The `mat` export now carries the tracks.** It held only `trackD` (a D vector and a table), which could
not be loaded or re-analysed. It now also saves `Tracks` — the build sliced to exactly the selected
tracks by `cs_track_slice` — and `subset` (source build, filters, cells, count). Load TrackStruct… opens
it; `isfield(L,'subset')` joins the `examples_` rule, so it never becomes the active build; the build
picker now counts `analysis/exports/*.mat` too; and a file loaded from `exports/` or `examples/` infers
its project from two levels up. `spt_qc_select_smoke` (10) pins all of that.

**dcSPT uses the same function.** `dcSPT/core/dc_spot_intensity.m` is the `spt_` → `dc_` copy (keep the
two in step), and dcSPT's Pair tab measures both bleaching traces with it. The step fit on both sides is
`spt_pbsa_steps` / `dc_pbsa_steps`, which are identical modulo the prefix. Note the two toolkits' µm
conventions differ — SPTinMatlab `X_um = (x_px − 1)·px`, dcSPT `x_um = x_px·px` — which is why the shared
function takes image pixels and each caller converts.

---

## 19. Added 2026-09-28 (later still) — which value is the organelle: chosen, stored, overlaid

The user's masks are ilastik 1 = ER on 2; a labmate's are 255 = ER on 0; and nothing in a file says
which. Every tool guessed "smallest non-zero value" — right for both of those, WRONG (silently
inverted) for background-1 / organelle-2 — and the guess was copied inline in ~10 places, most of
them reading ONE page (the per-page rule §-anything-about-inversion warns about).

`tool1_track/1_read_files/spt_seg_labels.m` — `get` / `set` / `inspect`. The choice is a sidecar,
`<seg folder>/segmentation.json` `{"foreground": 255}`, per FOLDER (a folder holds one pipeline's
exports). **Rule everywhere: an explicit choice wins; with none, each site does exactly what it did
before** — so no reported number moves unless the user chooses, which is what `cs_channel_mask`'s
header demands. Routed through it: `spt_seg_fg_label` (and so `spt_load_seg`, `spt_track_movie`,
`spt_method_compare`), `spt_interleave_check`, `track_viewer`, the four inline copies in
`spt_analyze_app`, and `cs_channel_mask` (default only when no `FgLabel` is passed).

Tool 1 Detect tab, new row 5: ER / mito overlay checkboxes and value dropdowns (values listed with the
share of the field; amber "probably inverted" when the organelle is > 90 % of it). Overlays are
translucent fills under the rings. They, the off-ER marks (`detOffEr`) and the bleedthrough skeleton
now all read the organelle page through ONE function, `orgPageFor` — `spt_process_cell`'s
`ceil(t/segEvery)` — where `detOffEr` used to read page = frame, the viewer/run mismatch in the
memory notes, now fixed for Tool 1's preview. ADVH0/ADVH1 grew by 30 and the advanced row is row 7.

Measured on the user's JaneliaCopyFirst3days WT_011 (read-only, via links): ER mask values 1 (47 %),
2 (53 %); mito 1 (11 %), 2 (89 %); auto picks 1 for both and the overlay shows the ER network —
correct. `spt_seg_labels_smoke` pins the three conventions, the choice reaching every reader, the
per-folder scope, the Detect-tab dropdown / warning / overlay, off-ER re-marking (1 -> 5 on the
fixture), and frame 3 reading ER page 2 of a 2-page stack.

Not done: choosing a value does NOT re-run tracking; spots CSVs made before keep the ER/mito
distances computed with the old reading until the cell is run again.

---

## 18. Added 2026-09-30 — the dwell detector is calibrated, and there is a hand layer

**The data moved.** `VAPB_nature`, `CysLig` and the projects are now under `~/Documents`, not
`~/Desktop`. `spt_test_data` resolves from `<repo>/..`, which does not cover them; the calibration
smoke looks at `$VAPB_DATA`, then `spt_test_data`, then `~/Documents` and `~/Desktop`.

### What the VAPB annotation actually is

`BindingInfo.mat` stores, per member track, **`EntryPts` / `ExitPts` as clicked `[t r]` pairs** on the
distance-to-centre plot — not lists of times. Read them as `EntryPts(:,1)` for time and `(:,2)` for
the radius the annotator judged at. Flattening with `(:)` interleaves the two and produces nonsense.

- **732** marked visits over 1,312 annotated tracks; 542 bound (41.3%); median hand dwell **0.790 s**.
- dt = **0.011 s** (62.9 s over 5,719 frames).
- `trackID` maps 1:1 onto `CS.tracks`, in order.
- **The annotation is internally inconsistent**: 732 Entry/Exit pairs but only **604** `DwellTimes`
  rows, differing on 102 tracks. Do not expect it to be self-consistent.
- The annotator's implied threshold: entry at **1.19 R**, exit at **1.25 R** (R = median 0.171 µm) —
  i.e. essentially **no hysteresis**, against the detector's 2.0 R / 3.5 R. But their own entry radius
  has IQR 0.139–0.290 µm (CV 0.54). There is no crisp rule in there.

### No detector reproduces it, and that is the finding

F1 against those 732 visits, everything tried: thresholds across 2.5× in `rIn` and 3.5× in `rOut`,
gap tolerance, minimum duration, Kalafut–Visscher `method:'steps'`, absolute vs radius-relative radii,
and self-scaling quantile thresholds. **The whole surface lies between 0.53 and 0.68.**

Two things matter more than the ceiling:
- `rec@any` **0.869** vs `rec@50%` **0.768** at defaults — the detector **finds** the visits and
  misplaces their **edges**. The boundary is the judgement.
- Matched-visit durations are already right (ratio 0.96–1.19). It is *which* visits, not how long.

**A failed idea, so nobody retries it:** thresholds taken from the track's own r-quantiles (or Otsu)
look principled and are terrible — 2,190–2,679 events against 732, precision 0.26. A quantile of a
track's own trace always splits that track roughly in half, so a molecule that never binds still
gets "visits".

### What changed in `cs_engage_detect`

- **`minDuration_s` 0.11 → 0.27 s.** The single largest gain found: F1 0.632 → 0.679, and the event
  count lands within 5% of the hand count (699 vs 732). 0.11 admitted a great many one- and
  two-frame touches the annotator did not count.
- **`capOut` (new, default `[0.50 0.90]`)** caps `rIn`/`rOut` at those quantiles of the track's own
  r, downward only. **This is not an accuracy win on VAPB** — their sites are small enough that
  3.5 R already sits inside the trace, so it only perturbs (±0.01 F1). It exists for the large-site
  failure: at R = 0.6 µm, `rOut` = 2.1 µm against a trace peaking near 0.95 means the molecule never
  tests as OUT and **a whole track becomes one visit of several seconds**. Silent, and it corrupts
  every dwell number downstream. A real Janelia site did exactly this (5.638 s).
- **Trap:** this file's `getf` returns the default when a field is **empty**, so `opts.capOut = []`
  could not disable the cap. It now reads the field directly. Check other `getf` options for the
  same thing before offering `[]` as an off switch.

`cs_engage_calib_smoke` pins all of it: part A is synthetic and always runs (the large-site merge);
part B scores against the annotation and skips without the dataset.

### The hand layer — `cs_dwell_manual.m`

Because the detector cannot be made to agree, the tool now **proposes and a person corrects**. The
annotator's own remark is the design input: the distance-to-centre plot is what made the job
tractable, so the marking happens on that plot.

- Store keyed on **cell + site + window + track**, backed by `analysis/cs_dwell_manual.csv`, one row
  per visit, editable like the spots CSVs. `'vapb'` exports in the published
  `EntryPts`/`ExitPts`/`DwellTimes` shape.
- **"Curated, no visits" is a different state from "not curated"**, and the distinction is load-
  bearing — pooling the two inflates every engaged fraction. `get` returns `0x2` vs `[]`.
  **`isempty(zeros(0,2))` is true in MATLAB**, so `'has'` must use the key lookup, not the payload.
- `cs_engage_classify` takes `opts.manual` and uses a curated track's edges verbatim, reporting the
  mixture on `perTrack(k).curated` and `params.nCurated`. A re-run never overrides curation.
- In the app: a context menu on the trace axes (mark / delete / seed from the detector / mark as no
  visits / clear / save), draggable edges, curated visits drawn solid and shaded against the
  detector's dotted brackets. **Seed-from-detector is the point** — the detector finds ~87% of
  visits, so correcting a proposal is far less work than marking from scratch.
- Everything is drivable from `fig.UserData` (`dwMarkAt`, `dwSeed`, `dwCurated`, `dwKey`, …) so it
  can be regression-tested. `dwKey` is a **nested function**: `@() dwManKey` would capture the empty
  build-time value by value and return it forever.

### Also in this session

- `cs_engage_plot` frames the axes on the **highlighted** track (`.focus`, default when a track is
  highlighted) instead of on the widest member, and returns that track's `.t`/`.r`. A selected 1 s
  trace was being squeezed into a 140 s axis.
- The Dwell tab's density player now drives a **playhead** on the trace (`dwellSyncCursor`), pinned
  with manual limits so it cannot rescale the framed view.
- Exclusions: see §15 — `stampCSWfromManifest` plus `excludedCellFiles()` filtering in
  `fillSitesTable` / `fillRefList`, and `cs_window_dwell` now accepts a CSW array.

New smokes: `cs_engage_calib_smoke`, `cs_dwell_manual_smoke`, `cs_dwell_curate_ui_smoke`,
`cs_engage_plot_focus_smoke`, `cs_exclude_live_smoke`. All green, with the nine adjacent suites.
