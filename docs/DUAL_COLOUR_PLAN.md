# Dual-colour tracking — what exists, what is missing, and a plan

Written against commit a5cc3f1 as a plan. **Status, 2026-12-05:** stage 1 is done.
- **Stage A of §7** is done: each colour keeps its own pages, time origin and movie from Tool 1
  through curation and the build.
- **Stage B of §7** is done: one clock for both colours, a recorded registration, and each colour's
  distance to the other. This covers the old stages 2 and 3.
- **Stage C of §7** is done: dcSPT's pair analyses run on a build, through one spot table made from
  the two colours of a cell.
- **Stage D of §7** is done: the other colour drawn in Curate and the players, offered in the
  channel lists, and a Pairs tab.
- **The dcSPT tool** is built: Tool 4 for two tracked colours, beside contact sites, in its own
  window (`run_twocolour`, `tool3_dcspt/`). It holds the pair analyses and the Pairs tab (§7.4).
- **Stage E of §7** is done: a dcSPT project opens in the dcSPT tool, its clock is checked against
  dcSPT's own timepoints, and dcSPT's two-colour TrackStruct is written from a build (§7.5).

§7 is the plan for bringing dcSPT's pair analyses in. §7.1, §7.2, §7.3 and §7.5 say how stages B, C, D
and E were built.

The target: track TWO species in the same cell, where one colour may carry **half the frames** of the
other (interleaved acquisition, or a strobed second colour), and ask what the two do to each other.

---

## 1. What already exists

More than I expected. Four of the hard parts are already built, for the single-colour case.

**De-interleaving is already per cell.** Tool 1's Detect tab has a `de-interleave` dropdown
(`off / odd pages / even pages`, `spt_app.m:401`). It resolves to a `(stride, offset)` pair
(`deintValue()`, `spt_app.m:1371`), which is stored **on the matched cell**
(`matched(dCell).frameStride / .frameOffset`, `spt_app.m:572`) and passed into the run as
`prm.frameStride / prm.frameOffset` (`spt_app.m:1364`). `spt_process_cell` then reads only those
pages and renumbers them as consecutive frames. **The frame interval is doubled**, because the real
time between kept frames is twice the time between pages — the tooltip says so and the code does it.

So: a two-colour interleaved stack can ALREADY be tracked one colour at a time, with the correct
per-colour frame interval. What it cannot do is keep the two results apart (§2.1).

**A lower-rate channel is already handled — for masks.** When the organelle channel is imaged more
slowly, `segEvery` / `segPage` hold each organelle page across N particle frames as an index map
(nothing is duplicated on disk), with an `auto` mode that reads the ratio from the page counts
(`spt_app.m:411`, `spt_process_cell.m`). This is the same arithmetic a half-rate tracked colour
needs; it is just not available for a channel that carries localizations rather than a mask.

**Interleaving is already detected and reported.** `spt_interleave_check` exists precisely because a
raw interleaved stack detects as a chain of spurious spots along every organelle.

**The whole engagement analysis consumes a channel as a per-localization distance.** This is the
lever the plan turns on. `cs_mito_engage` labels each step BOUND or FREE purely from
`cs_channel_dist(T, key, 'tracked')` (`cs_mito_engage.m:92`) — a per-localization distance array for
one channel key. The same is true of `cs_track_occupancy` and `cs_zone_kinetics`, and the dwell /
engagement-trace machinery in Tool 4 works off distances too.

> **Consequence:** if the second colour can be expressed as a per-localization distance on the first
> colour's tracks, then `Dratio = D_bound/D_free`, per-track occupancy, on/off kinetics and dwell
> times all work on it **with no change to those drivers at all**.

**And the channel system is already open at exactly that point.** A project declares its channels in
its own `channels.json` (`cs_channel_config.m`), each with a `role`:

* `support` — restricts detection and supplies the background denominator. **At most one**, and
  declaring a second is an error.
* `proximity` — "contributes a signed per-spot distance and a per-site flag. **Zero or many**"
  (`cs_channel_fields.m:16`).

Storage is keyed by channel: `Tracks(k).dist.<key>`, one value per localization. The default config
is `er` = support, `mito` = proximity — but nothing is limited to those two.

So a second tracked colour is **a proximity channel whose distance comes from a moving partner
instead of a static mask**. Same role, same storage, same consumers; only the PRODUCER is new. That
keeps the change to: accept a new source kind in the channel config, write the producer, and have
the build call it.

**Time can already be seconds.** The build's `Time unit` dropdown writes the track matrix time column
in frames or seconds, and the apps know which (`secsMode()`).

---

## 2. What is missing

### 2.1 Two runs of one cell collide — silently, and worse than plain loss
There are two identities in play. `spt_match` computes a stripped `key` for pairing a movie with its
segmentations, but everything written and read downstream uses `base` — the SPT file's own name
(`spt_process_cell.m:18`, `[~, base] = fileparts(cel.spt)`). Tracking one stack twice (odd pages,
then even) gives a byte-identical `base`, so the second run overwrites:

* `tracks/<base>_spots.csv` and `<base>_tracks.xml`
* `tracks/<base>_settings.txt` — **including the `frames.de_interleave` line, which was the only
  record of which parity produced the file**
* that cell's row in `tracks/detection_summary.csv` (an upsert keyed on base)
* the manifest's `(project, base)` calibration row

No warning fires. `spt_match`'s duplicate-key check only triggers on two SPT *files* sharing a key,
and here there is one file.

**And the failure is numerically silent if the two ever mix.** `FRAME` is re-indexed 0-based over the
*selected* pages, so odd-page frame 3 and even-page frame 3 are different physical pages carrying the
same label, and `TrackImporter_direct` pairs a CSV with an XML purely by base name. A leftover file
from one parity beside the other's produces a plausible, wrong answer rather than an error.

A token can safely go in the `tracks/` names — `spt_match` never reads that folder — but the
back-link has to learn it: `TrackImporter_direct.m` strips only `_tracks(_filtered|_curated)?$`
(L66, L87), and `matchedPaths` (`spt_analyze_app.m:4978`) does an exact `strcmpi` against the SPT
base, as does the manifest's `findCell`.

### 2.2 There is no time origin anywhere — `t0` is hard-wired to zero
Not merely absent: **built into the arithmetic**. `spt_write_outputs.m` writes `T = FRAME·dt` into
both the CSV and the XML (L31, L51), so a channel whose first kept page is page 2 claims to start at
t = 0, exactly like the channel that started at page 1. For interleaved colours that is a systematic
half-frame lie about their relative timing.

`frameOffset · dtPage` is the natural origin and is **already in hand** at that point; it is simply
never turned into seconds. Two consequences to fix with it:

* `dt` is recovered downstream as `median(Ts./FR)` (`spt_filter_write.m:23`, `spt_app.m:1773`),
  which silently corrupts the moment a non-zero origin exists — it must become a two-parameter fit,
  or read the recorded values.
* Several consumers decide "frames or seconds?" **by integer-ness** (`cs_zone_kinetics.m:83`, and
  the same trick in the apps). With two channels at different `dt` and a non-zero `t0`, integer-ness
  stops being a valid discriminator and `round(t/dt)` stops recovering a page.

### 2.3 No partner distance (a MOVING target)
Every existing distance is to a **static mask** held per organelle page. A second tracked colour is a
moving point set with its own timestamps, and when it carries half the frames, **half of colour A's
localizations have no simultaneous B frame at all**. That is the central new primitive.

### 2.4 No chromatic registration — and this one bites hardest
Nothing in the repo estimates or applies a transform between colours (no `fitgeotrans`, no `tform`,
no bead handling; the only hits for "registration" are in comments). A typical two-camera or
two-filter chromatic offset is **100–300 nm**. The engagement threshold in current use is
`dUm = 0.1` µm. An uncorrected offset is therefore the same size as the effect being measured, and it
biases every colocalization number in one direction.

### 2.5 The half-rate machinery that exists is mask-only
`segEveryFor` (`spt_process_cell.m:351`) is the existing "channel B has 1/N the frames" arithmetic,
but it (a) serves masks only, (b) accepts **integer** ratios only, (c) is a single value shared by
*all* reference channels — ER and mito cannot be at different rates — and (d) is derived from page
counts rather than timestamps. A tracked second colour needs the time-domain version.

`spt_interleave_check` detects alternation but never a ratio; nothing anywhere tests "B has half the
frames of A".

### 2.6 No UI for a second tracked colour
The Match tab scans `spt/ er_seg/ mito_seg/`. There is no place to declare a second particle channel,
and no way to draw both colours together.

---

## 3. Design

### 3.1 A tracked channel is a SOURCE, not a folder
Per cell, per colour:

```
src = struct('key','ch2', 'file','…/spt/cellA.tif', 'stride',2, 'offset',1, 'dt_s',0.0534, 't0_s',0.0267)
```

One shape covers both acquisitions:
* **interleaved in one stack** — same `file`, `stride = 2`, `offset` 0 or 1;
* **two stacks** — different `file`, `stride = 1`;
* **a strobed half-rate colour** — `stride = 2` (or 4…) within its own source.

`dt_s` is the real interval between the frames actually kept (page interval × stride — what
de-interleave already computes). `t0_s` is when that colour's first kept frame happened, relative to
the other colour's first. Both must be RECORDED, not inferred at read time.

### 3.2 Seconds are the contract between colours
Frames stay as they are (the matrix keeps frame numbers; nothing downstream changes). Each cell gains
`dt_s` and `t0_s` per tracked source, and a helper turns a frame into `t_s = t0_s + frame·dt_s`.
Colours are only ever compared through `t_s`.

### 3.3 One new field in `channels.json`
```json
{ "key": "ch2", "role": "proximity", "label": "Halo-Sec61B", "source": "tracks" }
```
`role` stays `proximity`, so every existing consumer works untouched. `source` (new, default `mask`)
says where the distance comes from. Validation belongs in `cs_channel_config`, which already
validates keys, roles and the one-support rule.

### 3.4 The new primitive: `spt_partner_distance(Ta, Tb, opts)`
For every localization of colour A, the distance to the nearest localization of colour B **at a
matching time**, written into `Ta.dist.<key>` so the existing analyses pick it up unchanged.

The half-frame case is exactly why the time rule has to be explicit and recorded:

| `opts.tMatch` | what it does | when it is right |
|---|---|---|
| `nearest` (default) | nearest B frame within `tol_s`; no partner if none | B is dense enough that the gap is small vs. the motion |
| `interpolate` | linear along B's own track between its bracketing frames | B moves smoothly and is well tracked |
| `hold` | last known B position | B is near-static (a structure) |

Also returned per localization: which B track the partner belonged to, the time gap actually used,
and a flag where no partner existed within tolerance. **A missing partner is not distance = ∞** and
must never silently become "far": it is unmeasured, and the fraction of unmeasured localizations has
to be reported beside any colocalization number.

### 3.5 Registration before any distance
`spt_channel_register`: estimate a transform (translation, or affine from beads) between colours,
store it with the project, and apply it to B's coordinates before any partner distance is computed.
Report the residual. Refuse to compute colocalization when no transform has been set, rather than
quietly returning biased numbers — with an explicit "assume perfectly registered" override that is
recorded in the output.

### 3.6 Identity and naming
One cell, two tracked sources. Tool 1 writes `tracks/<base>__<key>_tracks.xml` (and the matching
spots CSV), the build carries the key per cell, and the experiment manifest still sees ONE cell. The
alternative — two cells with different stems — was rejected: the manifest, the mapper and the QC
table would treat the two colours as unrelated cells, and every per-cell ratio would be computed
against the wrong denominator.

---

## 4. Staging

Each stage is independently useful and independently testable.

**Stage 0 — time.** *(changed)* `spt_time_match`, a seconds-with-tolerance matcher, was written and
then **removed** (9db5b56): nothing but its test called it, and seconds are derived numbers (one
nominal `finterval`, no per-page timestamps), so two colours are better related by the integers the
acquisition gives — pages and timepoints — as dcSPT does. What this stage needed is done:
`spt_time_base` gives each colour's page and time for any frame, and the build records `dt_s`,
`t0_s`, stride and offset per cell (`Tracks(k).timeBase`). The rule "a partner that was not imaged
is unmeasured, not far" still stands for stage 3.

**Stage 1 — two tracked sources per cell.** *(DONE, on this branch.)* Tool 1's Detect tab has a
**channel** dropdown and a per-channel **dt** beside the de-interleave control. A project declares
its colours in `tracked_channels.json` (`spt_tracked_channels`) — key, label, stride, offset and
its own `dt_s` — and picking one sets its pages and puts its key in the output names through the one
naming rule (`spt_channel_stem`, double underscore, because cell names here are full of single ones).

Each colour is tracked on its own and lands beside the other: `cellA__ch1_tracks.xml` next to
`cellA__ch2_tracks.xml`, with their own spots CSVs and settings files. A project that declares no
colours writes exactly the names it always did, so nothing has to be renamed.

Two things came with it. A colour's **declared dt wins over the derived one** — deriving assumes the
only reason a colour has fewer frames is that it shares pages, which is false for a strobed colour —
and a declared dt that disagrees with the stack's own arithmetic **warns**, because a typo there
scales every diffusion coefficient and dwell time by that factor silently. And the **time origin**
is no longer assumed to be zero: `t0 = frameOffset x dtPage` is computed, written into the CSV and
XML times, recorded in the settings file (`calibration.t0_s`) and on the XML root along with the
channel key and the page mapping. The even-page colour now says it starts one page interval after
the odd one, instead of both claiming t = 0.

The back-link is taught the token: `matchedPaths` strips it before looking for the movie, since the
two colours share one stack. The importer needed nothing — it pairs a CSV to an XML by the same
tokened stem.

**Stage 2 — registration.** Driver + a stored transform + residual reporting. *(Done as part of
stage B in §7: `spt_channel_registration`. Fitting is from bead pairs given to it; finding the beads
is not part of it.)*

**Stage 3 — partner distance.** *(Done as part of stage B in §7, on integer timepoints rather than
`tMatch` in seconds.)* `spt_partner_distance` writing `dist.<key>`. At this point
`cs_mito_engage`, `cs_track_occupancy`, `cs_zone_kinetics` and the Tool 4 dwell machinery all work on
colour-vs-colour with no changes.

**Stage 4 — UI.** A second particle channel in the Match tab; a colour selector in Build / Analyse;
both colours drawn in the track panel, with the partner's localizations at the matching time.

**Stage 5 — dual-colour reporting.** Colocalized fraction, encounter dwell times (the existing
Schmitt-trigger detector, run on partner distance instead of distance-to-site), and the Compare tab
grouping those by condition.

---

## 5. Pre-existing defects the survey turned up

Independent of dual colour, but each becomes a correctness bug under it. Verified in the code, not
taken on trust.

1. *(fixed 2026-12-05)* **The de-interleave mapping is passed to the player and ignored.** `spt_app.m:1336` sets
   `R.frameStride` / `R.frameOffset` with a comment saying it is so the overlay reads the right
   page — and `spt_track_movie.m` never reads either field (zero occurrences). Every viewer still
   does `page = frame + 1`, which is **wrong by the stride** on a de-interleaved run. This is the
   natural insertion point for dual-colour overlays, and it is already half-written.
2. **`detection_summary.csv` records the wrong interval.** It writes `prm.dtS`, the PAGE interval
   (`spt_append_detection_summary.m:35`), into a column named `frame_s`, while `spt_write_settings.m`
   deliberately writes the FRAME interval with a comment explaining why the page interval must not go
   there. For a stride-2 cell the two files disagree by 2×. Nothing reads the summary today, so it is
   informational — but it is the file a person would read.
3. **`spt_count_per_frame` ignores the stride**, so the Detect tab's spots/frame trace alternates
   between the two channels on an interleaved stack.
4. **The dt reconciliation only runs when `stride > 1`** (`spt_process_cell.m:50`). Two colours in
   **two separate stacks** have stride 1 each, so the "which interval did you hand me?" check never
   fires — exactly where two files with different `finterval` values are most likely to be confused.

## 6. Questions that change the design

1. **Interleaved in one stack, or two stacks?** Both are supported by the design; which comes first
   depends on the answer.
2. **Is the half-rate colour regular?** Every other frame is an index map. Irregular or dropped
   frames need the timestamps from the acquisition metadata.
3. **Is colour 2 a tracked MOLECULE or a STRUCTURE?** If it is a structure (e.g. an ER marker), the
   cheaper path is to rasterize it per frame into a mask and reuse the existing organelle machinery
   whole, rather than partner distances.
4. **Is there bead/registration data?** Without it, registration has to be estimated from the data,
   which is weaker and needs stating in any figure legend.
5. **What is the question?** "Do the two colocalize", "how long does an encounter last", and "is A
   slowed near B" need the same plumbing but different headline numbers.

---

## 7. Bringing dcSPT's pair analyses in (2026-12-05)

The decision: two different tracked species are to be related **inside** this pipeline, not only in
dcSPT. A survey of dcSPT found that almost all of its pair analyses need only a flat spot table —
track, colour, timepoint, x, y — plus each colour's dt: co-motion with its far-field and
time-shifted nulls, drift, pair kinetics (Schmitt trigger, Kaplan–Meier), the two-state pair HMM,
pair events. Only its channel registry and track-end check need dcSPT's own data model. dcSPT does
no chromatic registration; on RingTIRF data it is done before tracking (bead warp of far-red onto
red, plus a residual shift).

Each colour stays a cell of its own (`<cell>__<key>`, as Tool 1 writes it). The pair is found by the
name: same `<cell>`, different keys.

| stage | what | status |
|---|---|---|
| **A** | Tools 2–4 keep each colour's pages, origin and movie (`spt_time_base`, `Tracks(k).timeBase`, the players, `matchedPaths`) | **done** |
| **B** | the pairing core: both colours on integer timepoints (page index), a registration record (done upstream / translation / bead transform, with its residual), the partner distance into `dist.<key>` with "not imaged" kept apart from "far" | **done** (§7.1) |
| **C** | dcSPT's analyses, ported with their tests: `dc_steps`, `dc_comotion`, `dc_comotion_null`, `dc_drift`, `dc_pair_kinetics`, `dc_pair_hmm`, `dc_pair_events` | **done** (§7.2) |
| **D** | UI: both colours drawn together in Curate and the players; a Pairs tab; the partner colour in the engagement channel list | **done** (§7.3) |
| **E** | compatibility: open dcSPT projects (`<cell>_c1` / `_c2`, one underscore), write its two-colour TrackStruct (`isCh2`) | **done** (§7.5) |

### 7.1 Stage B as built

These are the rules the code follows, in `tool2_analyze/6_two_colour/`.

**The clock** (`spt_pair_clock`). Colour c's frame f is page `phase + f·unit` of the faster page
clock, where:
- `unit = stride · r` and `phase = offset · r`;
- `r` is the page-interval ratio, 1 unless the colours are separate stacks at different rates.

The timepoint is `floor((phase + f·unit) / P)`, with `P = min(unit_a, unit_b)`. This gives:
- interleaved: tp = f for both;
- two stacks at one rate: tp = f for both;
- every 4th page beside every 2nd: tp = 2f;
- 20 ms beside 10 ms: tp = 2f.

Page intervals that are not a whole multiple of each other are refused. Separate stacks are taken to
start together, because no file records an offset between them, and the clock's sentence says so.

**The registration** (`spt_channel_registration`, `<project>/channel_registration.json`). There is a
project default, and a per-cell record wins for its cell. The kinds are `upstream`, `translation`,
`affine` (fitted from bead pairs, with a leave-one-out residual) and `assumed`. A translation or
affine names the colour it moves, and it is applied before any distance is taken. Without a record
no distance is computed, unless `assumeRegistered` is set, which is then recorded.

**The distance** (`spt_partner_distance`). The partner is the other colour's nearest localization at
the same timepoint. By default that means its tracked ones, so each partner has a track. Each answer
is one of three:

| answer | value in `dist.<other>` | status |
|---|---|---|
| a partner within `farUm` (5 µm) | the distance | 1 |
| imaged, nothing that near (or nothing at all) | `farUm` | 2 |
| the other colour has no frame at that timepoint | NaN | 3 |

`farUm` is finite on purpose. The engagement, occupancy and zone-kinetics drivers keep `isfinite`
distances. So a far localization counts as "not near", and a not-imaged one leaves both numerator and
denominator. Inf would have been dropped as if unmeasured.

**The build** (`spt_pair_build`, called at the end of `TrackImporter_direct`). It finds
`<cell>__<key>` siblings by the key in `timeBase.channel` and pairs them both ways. It also records
`timeBase.unit`, and `timeBase.tFrame` when the frames came from a frame-times file. The second is
what lets a seconds build go back to exact frames on RingTIRF movies, whose frames are uneven
because the organelle frames are skipped.

**Not in B, deliberately:**
- `interpolate` / `hold` time matching (only `same` and `nearest` exist);
- finding beads (`'fit'` takes matched bead pairs);
- adding the partner colour to `channels.json` or the UI (stage D).

Until stage D, call the drivers with `key` set to the other colour.

### 7.2 Stage C as built

The seven analyses are in `tool3_dcspt/1_pair_analyses/` (with `spt_pair_spots`), under this
toolkit's names so that both toolkits can be on one path. They were built in
`tool2_analyze/6_two_colour/` and moved with the dcSPT tool (§7.4):

| dcSPT | here | what it gives |
|---|---|---|
| `dc_steps` | `spt_pair_steps` | every track's steps, keyed by the timepoint the step starts at |
| `dc_drift` | `spt_pair_drift` | the motion the whole field shares, per timepoint, taken out of the steps |
| `dc_comotion` | `spt_comotion` | step dot products of nearby tracks, binned by separation |
| `dc_comotion_null` | `spt_comotion_null` | the far-field and time-shifted nulls: how many steps before co-motion stops being noise |
| `dc_pair_kinetics` | `spt_pair_kinetics` | on and off rates of colour-1/colour-2 pairs (Schmitt trigger, Kaplan–Meier, censoring) |
| `dc_pair_hmm` | `spt_pair_hmm` | bound or free, frame by frame, from how a pair's separation moves; k_off from that |
| `dc_pair_events` | `spt_pair_events` | each pair's story in words, and the same pooled over cells |

The method and the numbers are dcSPT's. Their tests came across too (`spt_comotion_smoke`,
`spt_pair_kinetics_smoke`, `spt_pair_hmm_smoke`, `spt_pair_events_smoke`) and pass with the same
values.

**The bridge** (`spt_pair_spots`). dcSPT's analyses take one table of spots, both colours together.
`D = spt_pair_spots(Tracks, '<cell>', projectDir)` makes it from a build:
- it finds the cell's two colours by name, `<cell>__<key>`, sorted by key;
- `trackId` is unique across the cell: colour 1's tracks first, colour 2's after;
- `tp` is the acquisition timepoint from `spt_pair_clock`, so a subsampled colour has gaps;
- `x`, `y` are registered: the colour the record moves is moved, as for the partner distance;
- `frame`, `page`, `trackLocal` and `trackIdSrc` lead back to the movie and the tracks file;
- `D.dt` is the seconds per timepoint, for `opts.dt` of the kinetics and the HMM.

With no registration recorded it refuses, unless `assumeRegistered` is passed, which `D.regText`
then says. Where the frames came from a frame-times file, `D.dt` is the nominal interval, and
`D.text` says the rates are per nominal timepoint.

```matlab
D = spt_pair_spots(Tracks, 'cellA', projectDir);
S = spt_pair_drift(spt_pair_steps(D));
R = spt_comotion(S, struct('nearUm', 0.5));
K = spt_pair_kinetics(D, struct('dt', D.dt));
E = spt_pair_events(K, struct('cell', D.cell));
```

**Not ported, deliberately:**
- `dc_track_ends` and `dc_spot_intensity`: they read pixels through dcSPT's data model. Without an
  ends table a track that stops is still counted as censored, marked "not checked" for why it
  stopped. `opts.ends` still takes the table if one is made elsewhere.
- `dc_comotion_view` and `dc_pair_panel`: UI, which is stage D.
- The parts of dcSPT's tests that drive those (co-motion items 8–9, kinetics item 5).

### 7.3 Stage D as built

**Drawing one colour in the other's movie** (`spt_pair_overlay`). Curate and the players show one
colour's movie. The other colour is drawn on top after two corrections:
- **the moment**: each of its spots goes to this colour's frame at the same timepoint
  (`spt_pair_clock`). A spot at a timepoint this colour has no frame for is not drawn, and counted;
- **the place**: the registration record moves it into this colour's coordinates. That is forwards
  when the record moves the other colour, and backwards (`spt_channel_registration('inverse')`)
  when it moves this one.

Unlike the partner distance, the overlay is drawn when no registration is recorded. It then says
"drawn AS TRACKED", because looking at the two together is how one finds out whether they need
registering.

**Where it is drawn:**
- **Curate** (`track_viewer`): opening `<cell>__ch1` finds `<cell>__ch2` in the same folder, with
  the same file suffixes. An "Other: ch2" toggle draws its tracks on the overview in cyan. In the
  selected-track panel its spots at the frame on screen are ringed, with 10-frame trails. The title
  says how many are there, or that the other colour was not imaged at this timepoint. The label
  beside the toggle says "registered" or "NOT registered". It changes nothing about the curation.
- **The players** (`spt_track_movie`): `R.partner` carries the other colour, already placed and in
  the movie's pixels (`spt_pair_partner(..., struct('pxUm', px)).px`). A toggle named for the other
  colour draws it as open circles with short trails. The QC player (Tool 3) and the Sites player
  (Tool 4) pass it. The Dwell tab's animation draws its own frames and does not show it yet.

**The channel lists.** `spt_pair_keys` lists the other colours a build carries a distance to.
- The **Engagement** zone offers them after the reference channels ("ch2 (other colour)").
- The QC **"near"** filter offers them first ("ch2 ≤ (median)", "ch2 ≤ (closest)").

A cell paired without a registration has no distance, so it offers nothing.

**The Pairs tab** (built in Tool 3; since §7.4 in the dcSPT tool, `tool3_dcspt/app/spt_pairs_tab.m`).
It works like the Compare tab: its
own state, and a context struct for what it needs from the app (`tracks`, `projectDir`, `anaDir`).
- It lists the build's two-colour cells (`spt_pair_cells`) and runs them in this order:
  `spt_pair_spots` → `spt_pair_steps` → `spt_pair_drift` → `spt_comotion` → `spt_comotion_null` →
  `spt_pair_kinetics` → `spt_pair_hmm` → `spt_pair_events`.
- "moving together only" times only the pairs with co-motion z ≥ 2, as dcSPT's app does.
- It draws co-motion against separation (with the far-field null), the time-together survival
  (with chance and the two-state model), the events table, and the picked pair's separation over
  time (the stretch shaded, the frames the model calls bound marked).
- **Export** writes `analysis/pairs/<cell>_pairs.mat` and `<cell>_pair_events.csv`. **Run all** does
  every cell and pools the events: `pair_events_all.csv`, `pair_events_summary.txt`.
- Without a registration it refuses, says how to record one, and offers "assume registered".

**The app is at the size MATLAB can parse.** MATLAB parses `spt_analyze_app.m` and all its nested
functions as one unit. Stage D's first version pushed it over ("The input was too complicated or
too big for MATLAB to parse"). So:
- the two-colour helpers that need no shared state are local functions after the main function
  (`partnerPx`, `pdOfCol`, `pairDistItems`, `calSrcText`);
- the Pairs tab is in its own file (and has since left the app, §7.4).

The limit counts nested functions, not lines: about 327 fit, and local functions after the main
function's `end` do not count. After D the app had 322 (room for about 5). The Engagement tab then
moved to `tool3_contactsites/app/spt_engage_tab.m`, taking 13 with it (and `engKeyItems`, now its
`keyItems`). The app has 309, and 18 more fit.

Where stage E goes was decided next: see §7.4.

**Not in D, deliberately:**
- the Dwell tab's own animation (above);
- a picker that writes `channel_registration.json` from RingTIRF logs: record it with
  `spt_channel_registration('fromLog', ...)` for now;
- the per-colour edited dt noted under stage A.

### 7.4 The dcSPT tool (2026-12-05)

The decision: dcSPT is a tool of its own in the suite. After Tool 3's build a project goes to one
of two Tool 4s: Contact sites (`run_contactsites`), for one tracked colour against organelle masks,
or dcSPT (`run_twocolour`), for two tracked colours of the same cells.

- **Its own window,** `tool3_dcspt/app/spt_dcspt_app.m`, not a mode of `spt_analyze_app`. That
  file is near the limit of what MATLAB can parse (§7.3), and stage E's code goes here instead.
- **Tabs:** Experiment (the shared panel), Pairs (`spt_pairs_tab`, moved here from Tool 3; no
  mode of `spt_analyze_app` shows it now) and, since stage E, dcSPT files (§7.5).
- **Launcher:** `run_twocolour`, not `run_dcspt`. dcSPT's own launcher is `run_dcspt.m`, and with
  both toolkits on the path one would hide the other.
- **Which build:** opening a project reads its active build (`cs_active_trackstruct`, which Tool 3
  sets). The Build list offers the project's other builds; choosing one reads it in this window
  only. The tool reads builds and never writes them, so it does not change the active build. ↻
  reads the build again after Tool 3 rebuilds it.
- **What moved** to `tool3_dcspt/1_pair_analyses/`: `spt_pair_spots` and the seven analyses (§7.2),
  with their four ported tests (`tool3_dcspt/tests`).
- **What stayed** in `tool2_analyze/6_two_colour/`: the clock, the registration record, the partner
  distance, the build's pairing, `spt_pair_cells`, `spt_pair_keys` and the overlay in the players.
  The build and Tools 2–4 use them.
- **Tests:** `spt_split_smoke` checks that the window opens Experiment | Pairs (| dcSPT files, since
  stage E), and that no mode of
  the analysis app has Pairs. Section 7 of `spt_two_colour_ui_smoke` opens the window on a project,
  checks it read the active build, and drives the Pairs tab from there. `spt_run_tests('dcspt')`
  runs the folder's own tests.

Stage E was built in this tool next: see §7.5.

### 7.5 Stage E as built (2026-12-05)

A dcSPT project already is an SPTinMatlab project. dcSPT's `dc_sptin` writes each colour as a cell
of its own (`tracks/<cell>_c1_*`, `tracks/<cell>_c2_*`), in this pipeline's columns plus four of
its own (BACKGROUND, CELL_TRACK_ID, TIMEPOINT, PAGE), with the XML root naming the colour and its
pages. Tools 2 and 3 already curated and built such a project as it is. Stage E adds what was
missing around that, in the dcSPT tool.

- **dcSPT's names pair.** `spt_pair_cells` reads `<cell>_<key>` (one underscore, the key at the
  end of the name) as well as `<cell>__<key>`; a double underscore anywhere wins. The key is the
  colour the XML root names, so a cell called `A_2` is `A_2_c1` + `A_2_c2`, not `A` + `2_c1`.
  `spt_pair_cells('split', name, key)` gives the cell and the separator. Curate's partner lookup
  (`track_viewer`, `load_partner`) uses it. With one underscore it keeps only the files whose own
  colour splits to the same cell, so `<cell>_*` does not pick up cell `<cell>_2`.
- **Reading a project:** `spt_dcspt_project('read', proj)`. It says whether the folder is dcSPT's
  (`experiment_dc.mat`, or settings files carrying `dcspt.cell`). It lists the cells and their
  colours, which colours are curated, which cells have a registration recorded, and the active
  build. An older project's `curate/tracks/` is read too.
- **The clock check:** `spt_dcspt_project('clock', proj, Tracks)`. This pipeline works out each
  frame's acquisition timepoint from the colour's pages (`frameStride`, `frameOffset`;
  `spt_pair_clock`). dcSPT read it from the stack's slice labels and wrote it as TIMEPOINT. The check
  compares the two at every tracked localization of each cell. They must differ by one number,
  normally 1, because TIMEPOINT is 1-based. Where they do not, it says so cell by cell, and the tab
  refuses to write. That can happen because dcSPT writes one `frameInterval` for both colours, and
  the page rule needs one per colour when a colour is subsampled.
- **dcSPT's TrackStruct:** `spt_dcspt_trackstruct(Tracks, proj, opts)`. It writes dcSPT's
  `dc_trackstruct` layout from a build, with dcSPT's fields in dcSPT's order:
  - one element per two-colour cell, colour 1's tracks first;
  - `isCh2`, `channel` and `channelKeys` say which colour each track is;
  - `trackIDs` holds each track's TRACK_ID in its colour's file, and `cellTrackIDs` the ids the
    Pairs tab uses;
  - the frame column is the shared timepoint (dcSPT's TIMEPOINT − 1);
  - positions are registered when a registration is recorded.

  The kinematics are TrackImporter_direct's, as dcSPT's own are. A cell with no registration
  recorded is left out unless "assume registered" is ticked, and the file's `about` says which.
  `'write'` saves `analysis/dual/TrackStruct_dual.mat`. It goes in a subfolder because this
  pipeline takes any `.mat` in `analysis/` that holds `Tracks` for a build.
- **The dcSPT files tab** (`spt_dcspt_files_tab`), the tool's third tab, shows what the project
  holds and the clock per cell. It has the "assume registered" box and *Write TrackStruct_dual.mat*.
  Writing checks the clock again on the build in use.
- **Test:** `tool3_dcspt/tests/spt_dcspt_files_smoke`. It writes a synthetic project in dcSPT's
  layout (interleaved, stride 2), then checks that:
  - the project builds as it is, and the cells pair, including one whose name has an underscore;
  - read and clock work, and a shifted TIMEPOINT is caught at exactly the shifted spots;
  - the TrackStruct matches the CSVs and the build, field by field, with and without a registration;
  - dcSPT's own `dc_trackstruct` gives the same tracks from the same files, when dcSPT is beside
    the repository or at `DCSPT_ROOT`;
  - the window refuses to write while a clock disagrees, then writes.
- **Checked on real data (not part of the suite):** one cell of a dcSPT project, two stacks of
  4,000 frames. The clock agreed at all 9,910 tracked localizations. All 256 tracks matched dcSPT's
  `dc_trackstruct`: positions to 2e-15 µm, MSD to 7e-15 relative. allSpots held the same 218,804
  detections.
- **Not done:**
  - `experiment_dc.mat` is read only for its presence. The clock check uses the CSVs' TIMEPOINT,
    not dcSPT's channel map.
  - dcSPT reading this pipeline's `<cell>__<key>` projects is dcSPT's side.
