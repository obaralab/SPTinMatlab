# How the tracking code works — a guide for new users

This guide is for someone who will **read, run or change the code**, and who knows a little MATLAB
or none. If you only want to use the apps, [GETTING_STARTED.md](GETTING_STARTED.md) is enough.

You will learn:

1. what single-particle tracking (SPT) does, in one picture;
2. the words the code uses;
3. the parts of MATLAB you need to read it;
4. what each stage of the pipeline does, and which function does it;
5. how to check that results are right;
6. how to change the code without breaking it.

Keep MATLAB open beside this page. Everything below can be typed in and run.

---

## 1. The idea in one picture

A movie shows single fluorescent molecules as blurry spots. They move a little between frames.

```
  frame 1        frame 2        frame 3            spots found           tracks
  ·  ●     ·     ·   ●    ·     ·    ●   ·      ●  ●  ●   (molecule A)     A: ●──●──●
     ●              ●             ●         ──▶  ●  ●  ●   (molecule B) ──▶ B: ●──●──●
  ·        ●  ·  ·       ● ·    ·      ●         ●  ●  ●   (molecule C)     C: ●──●──●
```

The pipeline has four jobs:

1. **Detect** — find the spots in each frame: their positions and how bright they are.
2. **Link** — decide which spot in the next frame is the *same molecule*. Chains of links are
   **tracks**.
3. **Measure** — how far each molecule moved per frame, how fast it diffuses, whether it changed
   speed, how close it was to a mitochondrion.
4. **Save** — write the spots and tracks to files the later tools read.

Linking is the hard part. When two molecules come close, or one disappears for a frame (it
"blinks") while another appears nearby, a link can join two different molecules. That **wrong link**
makes one track out of two molecules, and every number computed from it is wrong. Much of this
code is about avoiding wrong links.

---

## 2. Words you will see

| Word | Meaning |
|---|---|
| **page** | One image in a TIFF file. A movie file is a stack of pages. |
| **frame** | One time point of the molecules. Usually one page = one frame. In a two-colour file the colours alternate, and only every second page is a frame of a given colour. |
| **spot**, **detection**, **localization** | One molecule seen in one frame: its x, y position. The three words mean the same thing. |
| **quality** | How strongly a spot stands out from the background. Spots below the **threshold** are ignored. |
| **px**, **µm** (written `um` in code) | Pixels and micrometres. Positions are often in px inside the code and in µm in files. `pxUm` = µm per pixel (about 0.1). |
| **dt**, `dtS` | Time between frames, in seconds (about 0.01–0.02). |
| **link** | A decision that a spot in one frame and a spot in a later frame are the same molecule. |
| **track** | A chain of links: one molecule followed through time. Stored as a matrix, one row per spot: `[frame x y quality]`. |
| **gap** | Frames where a molecule was not detected (blinked, or too dim) but its track continues. `maxGap` = the most missed frames allowed. |
| **linker** | The function that makes the links. There are two: **LAP** (`spt_track`) and the **motion model** (`spt_track_mc`). |
| **D** | Diffusion coefficient, in µm²/s: how fast a molecule spreads out. For 2-D diffusion the mean squared step is `4·D·dt`. |
| **mask**, **segmentation** | An image that is true on an organelle (ER or mitochondria) and false elsewhere. Made with ilastik. |
| **ER-geodesic** | A linking mode in which a link must stay on the ER, and is measured along it. |
| **along-ER step** | A step's length measured along the ER rather than as a straight line (`spt_geo_steps`). |
| **state**, **changepoint** | A stretch of a track with one D ("slow", "fast"), and the moment the D changes. |
| **confinement** | A molecule held in a small region instead of wandering off. |
| **contact site** | A place where ER and mitochondria touch; molecules like VAPB can be held there. |
| **0-based / 1-based** | MATLAB counts from 1. The CSV files count frames from 0 (as TrackMate does). The code says which it uses. |

---

## 3. The MATLAB you need

### Getting the toolkit onto the path

MATLAB can only call a function whose folder is on its **path**. Once per session:

```matlab
addpath('/path/to/SPTinMatlab')   % the folder holding spt_setup.m
spt_setup                         % adds every tool and subfolder
```

If you see **`Undefined function 'spt_something'`**, you skipped this step.

### Reading the help of any function

```matlab
help spt_track_mc      % prints the IN PLAIN WORDS / HOW TO CALL IT / EXAMPLE block
edit spt_track_mc      % opens the file
```

### Running a script one section at a time

The [examples](../examples) are scripts split into **sections** by lines starting `%%`. Click inside
a section and press **Ctrl+Enter** (**Cmd+Enter** on a Mac). The variables it makes stay in the
**Workspace** panel, where you can double-click them to look inside.

### The four kinds of variable this code uses

```matlab
% 1. A MATRIX: a table of numbers. Rows and columns are counted from 1.
xy = [10.2 20.5 31; 40.1 12.0 18];   % 2 spots, each [x y quality]
xy(2, 1)                              % row 2, column 1  -> 40.1
xy(:, 3)                              % every row, column 3 -> the qualities
size(xy)                              % [2 3]

% 2. A CELL ARRAY: a list whose elements can each hold something different. Curly braces.
dets = cell(1, 3);                    % a list of 3 empty elements
dets{1} = xy;                         % frame 1's spots
numel(dets)                           % 3
cellfun(@(d) size(d, 1), dets)        % run a function on every element: spots per frame

% 3. A STRUCT: one variable holding named fields. A dot reaches a field.
opts = struct('maxGap', 2, 'pKeep', 0.9999);
opts.maxGap                           % 2
opts.linkUm = 0.8;                    % add a field

% 4. A TABLE: columns with names, like a spreadsheet. The CSV files are read as tables.
T = readtable('cell1_spt1_spots.csv');
T.X_um(1:5)                           % the first five x positions
```

Most functions take their settings as a **struct of options**: you give only the fields you want
to change, and the rest keep their defaults. For example:

```matlab
tracks = spt_track_mc(dets, 0.108, 0.02, struct('maxGap', 2));   % every other setting: default
```

### Stopping inside a function to look around

Open a function (`edit spt_process_cell`), click the grey number beside a line to put a red
**breakpoint** there, then run something that calls it. MATLAB stops at that line, and you can
look at every variable as it is at that moment. **Step** (F10) runs one line; **Continue** (F5)
runs on; **Quit Debugging** stops.

---

## 4. Where the code is

```
SPTinMatlab/
├── spt_setup.m             put everything on the path
├── spt_run_tests.m         run the tests
├── run_track.m ...         the four apps
├── examples/               start here: three scripts you run one section at a time
├── docs/                   this guide, GETTING_STARTED, the file formats
├── tool1_track/            Tool 1: detect and track       (map: tool1_track/README.md)
│   ├── 1_read_files/
│   ├── 2_detect/
│   ├── 3_link/
│   ├── 4_measure/
│   ├── 5_run_and_save/     spt_process_cell: the whole pipeline on one cell
│   ├── 6_simulate_and_check/
│   ├── app/
│   └── tests/
├── tool2_analyze/          Tools 2 and 3: curate, build, diffusion   (map: tool2_analyze/README.md)
│   ├── 1_project_files/ ... 5_bleaching/   one folder per stage
│   ├── app/                the window of Tools 2, 3 AND 4 (spt_analyze_app)
│   └── tests/
└── tool3_contactsites/     Tool 4: contact sites, dwell times     (map: tool3_contactsites/README.md)
    ├── 1_find_sites/ ... 7_landscape/      one folder per tab of the app, in tab order
    ├── app/
    └── tests/
```

Every tool folder is built the same way: **numbered folders** hold the calculations, in the order
the work happens; **`app/`** holds the windows; **`tests/`** holds the checks. The calculations never
open a window, so you can call any of them from your own script. The folder names are older than the
tool numbers: `tool2_analyze` holds Tools 2 and 3, and `tool3_contactsites` holds Tool 4.

The best single file to read is **`tool1_track/5_run_and_save/spt_process_cell.m`**. Its main
function is ten lines long and calls seven steps, each a few dozen lines further down the same
file:

```matlab
T = step1_timing(cel, prm);                             % when
D = step2_detection_settings(cel, prm, T);              % how to detect
O = step3_organelles(cel, prm, T, prog);                % the ER / mito masks
ilCross = step4_check_two_colours(cel, T, O);           % a common mistake, caught early
S = step5_detect_all_frames(cel, prm, T, D, O, prog);   % the spots
L = step6_link(S, prm, T, D, O, prog);                  % the tracks
R = step7_result(cel, T, D, O, S, L, ilCross);          % everything, in one struct
```

---

## 5. The pipeline, stage by stage

Run [examples/example_1_simulate_and_track.m](../examples/example_1_simulate_and_track.m) while you
read this part: it does each stage on a simulated movie and prints how well it went.

### 5.1 Detect: find the spots in each frame

**Function:** `spt_detect` (one frame) — `2_detect/`

1. **Make spots stand out** (`spt_dog`). Subtract a very blurred copy of the frame (removes uneven
   background). Then blur the result a little and a bit more, and subtract the two: only features
   about the size of a spot survive. This is a **difference of Gaussians** (DoG). The height of each
   peak in the result is that spot's **quality**.
2. **Keep the peaks above the threshold.** Two peaks closer than 2 pixels count as one.
3. **Refine each position** to a fraction of a pixel: the brightness-weighted centre of the 5×5
   pixels round the peak.

```matlab
xy = spt_detect(double(imread('cell1_spt1.tif', 1)), 0.5, 0.108, 18);   % [x y quality] per spot
```

**The setting that matters: the threshold.** Too low and noise counts as molecules; too high and dim
molecules are missed. The apps set it as "keep the top N% of candidate spots" (`keepPct`).

**Multi-frame detection** (`spt_detect_mf` + `spt_hysteresis`) finds more of the dim molecules. It
takes candidates down to 0.7 × the threshold and keeps a weak one only if the frame before or after
has a spot right there, matched one to one. A real molecule is still there a frame later; a random
noise peak is not. In example 1 it finds 84% of the molecules instead of 71%, and 99.6% of its
spots are real. (It cannot reject something that is *always* there, like a speck of
out-of-focus fluorescence.)

### 5.2 Link: join spots into tracks

**Functions:** `spt_track` (LAP) and `spt_track_mc` (motion model) — `3_link/`

Both go frame by frame. For each pair of frames they give every possible link a **cost**, then pick
the set of links with the lowest total cost, using each spot at most once. MATLAB's `matchpairs`
does that choice (it solves the "linear assignment problem", hence **LAP**).

**LAP (`spt_track`)** — the classic method, as in TrackMate:

- the cost of a link is its length; links longer than `linkUm` are impossible;
- after linking, **gap closing** joins the end of one track to a track that starts up to `maxGap`
  frames later, within `gapUm`;
- *any* link within `linkUm` is preferred to ending a track. So when a molecule bleaches, its track
  jumps to whatever else is nearby. That is its main weakness.

**Motion model (`spt_track_mc`)** — each track learns how its molecule moves:

- each track keeps an estimate of its molecule's D. New tracks start from the mix of speeds in the
  whole movie, and each step updates the estimate;
- the cost of a link is how *unlikely* a step that long is **for that track**. A slow track finds a
  400 nm step very unlikely; a fast track does not;
- a track may **end**: a link is taken only if it is more likely than ending (setting `pKeep`; the
  app calls it "Tracks end": Strict / Balanced / Lenient);
- gaps are decided in the same choice as ordinary links, not afterwards;
- every link records its **margin**: how much better it was than the next-best choice. Low margins
  are the links worth checking.

**Motion + continuity** (linker choice in the app; `continuity` option) is the motion model with
one extra rule. When a track has missed a frame, it may not take a spot if another track was
seen in the previous frame **nearer** that spot and would otherwise get nothing. The spot was
already there a frame ago, so it belongs to that other track; the missing track ends or waits
instead of borrowing its neighbour's molecule.

- It only blocks a link when the other track was *nearer*. A looser version ("the other track
  could reach it") was tried and made things worse: when a still molecule blinked off for one frame
  and came back 0.1 µm from where it was, that version handed it to whichever neighbour had
  missed a detection, as a 0.4 µm jump.
- Measured 2026-11-20. On ER simulations it changed the share of right links by under 0.1 point.
  On a real 4,504-frame cell it refused 156 links (mostly gap jumps, median 0.41 µm) and left 3%
  fewer tracks of 50+ spots. So it is a small, targeted change: worth trying when you see a track
  jump to a neighbour right after a missed frame. It does not help when two molecules swap
  without a missed frame.
- The settings file says `tracking.continuity = on` and how many links it refused.

On simulated movies the motion model makes about a fifth fewer wrong links than LAP; the long
wrong jumps are the ones it avoids. Two molecules that pass within one step of each other cannot
be told apart by either method. See it: `spt_motion_demo` (figures) and `spt_motion_movie('x.mp4')`
(a side-by-side video).

**The ER modes** (`linkMode`) decide how the ER mask is used:

| Mode | What a link may do |
|---|---|
| `euclid` | ignore the ER |
| `penalty` | leave the ER, but cost more if it does |
| `geodesic` | stay on the ER only; spots off the ER are not tracked; length measured along the ER |

### 5.3 Measure: steps along the ER

**Function:** `spt_geo_steps` — `4_measure/`

A step's simplest length is the straight line between two spots. On the ER that can be wrong: round
a bend the molecule went further, and across a thin tubule the sideways jitter is measurement error,
not travel. `spt_geo_steps` moves each spot onto the ER's centre line where the molecules are seen to
run along it, finds the shortest path that stays on the ER, and measures the step along it.

**Why it matters for D:** a molecule moving along a tubule moves in **one** dimension, so its mean
squared step is `2·D·dt`, not `4·D·dt`. Straight-line steps put through the 2-D formula give about
**half** the true D for such a molecule (0.46 instead of 1.0 on a simulated network).

### 5.4 Save

**Function:** `spt_write_outputs` — `5_run_and_save/`

| File | One row per | Key columns |
|---|---|---|
| `<cell>_spots.csv` | spot (tracked or not) | `TRACK_ID` (empty if untracked), `FRAME` (from 0), `T_s`, `X_um`, `Y_um`, `QUALITY`, `MITO_DIST_UM`, `ER_DIST_UM`; with the motion model `LINK_MARGIN`; with ER-geodesic `GEO_STEP_UM`, `GEO_DIM` |
| `<cell>_tracks.xml` | track | the spots of each track |
| `<cell>_settings.txt` | — | every setting the run used |

Every column of every file is described in [EXPORTS_field_guide.html](EXPORTS_field_guide.html).

### 5.5 After tracking: states and contact sites

These run on the **TrackStruct** that Tool 3 builds: one element per cell, with every track's
positions in `.matrix` (frames x tracks x [frame, x, y]). [tool2_analyze/README.md](../tool2_analyze/README.md)
explains its fields. Run
[examples/example_3_er_steps_states_sites.m](../examples/example_3_er_steps_states_sites.m) to see them.

- **`spt_step_states`** (`tool2_analyze/4_diffusion`) — cuts each track where its step size changes
  (**changepoints**), then sorts the pieces into a few **states** (e.g. slow and fast), with the time
  spent in each.
- **`spt_track_states`** — adds the state and a **confinement** measure to every localization.
- **`cs_confine_sites`** (`tool3_contactsites/1_find_sites`) — finds candidate **contact sites** where
  molecules from at least two different tracks were each held in a small region for longer than
  chance allows. Sites are followed in time, so they can drift as the organelles move.

The rest of Tools 2–4 (curating, building, D from the MSD, photobleaching, picking and measuring
contact sites, dwell times, engagement) is mapped folder by folder in
[tool2_analyze/README.md](../tool2_analyze/README.md) and
[tool3_contactsites/README.md](../tool3_contactsites/README.md). Each core function there starts with
the same **IN PLAIN WORDS** help as the tracking functions.

---

## 6. Is it right? Checking results

You cannot see the right answer in a real movie. So the toolkit checks itself on **simulated**
movies where the answer is known, and gives you tools to look at real ones.

| Question | How to answer it |
|---|---|
| Does the whole pipeline still work? | `spt_synthetic_check` — prints PASS / FAIL for each stage. |
| How good are these tracks, on a simulation? | `S = spt_track_score(tracks, pxUm, dets, truth); disp(S.text)` |
| Which link distance and max gap suit my cell? | `spt_link_sweep('tracks/cell_spots.csv', pxUm, dt)` |
| Do my real tracks look right? | Track app → Track & filter → the track list. Sort by **margin** (least certain links first) or **crowd**, click a track to play it. |
| Are there suspicious jumps? | `S = spt_track_score(tracks, pxUm)` on real tracks: `S.jump4` = share of steps longer than diffusion allows. |

---

## 7. Changing the code safely

1. **Work on a copy** (or a git branch), never on the only copy of working code.
2. **Find the right place.** Use the folder maps in [tool1_track/README.md](../tool1_track/README.md),
   [tool2_analyze/README.md](../tool2_analyze/README.md) and
   [tool3_contactsites/README.md](../tool3_contactsites/README.md). A new detection idea goes in
   `tool1_track/2_detect/`, a new dwell-time measure in `tool3_contactsites/4_dwell/`, and so on.
3. **Keep defaults unchanged.** New behaviour should be switched on by a new option, so that a project
   run before your change gives exactly the same result after it. Most functions read options with a
   small helper, `getf(opts, 'name', default)`: copy that pattern.
4. **Start each new function with the same header** as the others: a one-line summary, then
   `IN PLAIN WORDS`, `HOW TO CALL IT`, `EXAMPLE`.
5. **Write a test.** Copy a short `*_smoke.m` file from a `tests/` folder, make a small example where
   you know the right answer, and `assert` it. Keep its first two lines, which put the toolkit on the
   path: `spt_run_tests` starts every test with the toolkit OFF the path, so a test that forgets
   them fails at once instead of passing by luck.
6. **Run the tests** before and after:

   ```matlab
   spt_run_tests('tool1')    % about 2 minutes; 'tool2' and 'tool3' run the other folders' tests
   spt_synthetic_check       % the whole chain on a simulated movie
   spt_run_tests             % everything, about 6 minutes, before you share the change
   ```

---

## 8. Common errors

| Message | What it means |
|---|---|
| `Undefined function 'spt_...'` | The toolkit is not on the path. Run `spt_setup`. |
| `Index exceeds the number of array elements` | A matrix or list was shorter than the code expected. Put a breakpoint on the line and look at the sizes (`size(x)`). |
| `ER-geodesic (strict): N of M frames have no ER mask` | Some frames have no ER mask, so their spots were not tracked. Check the ER segmentation covers the whole movie. |
| `... SPT frames have no organelle page (segEvery=...)` | The masks were imaged less often than the movie; set `segEvery` to the ratio. |
| `the frame interval given ... matches neither ...` | The frame interval you typed disagrees with the movie's own; check the calibration. |
| `Execution of script NAME as a function is not supported` | A script of yours has the same name as a MATLAB function (for example `all.m`, `test.m`, `table.m`), so MATLAB runs your script instead. Rename it. `which -all NAME` shows every file of that name. |
| A test prints `SKIP` | It needs a real dataset that is not on this computer. Not an error. |
