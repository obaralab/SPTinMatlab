function R = spt_process_cell(cel, prm)
%SPT_PROCESS_CELL  Run the whole of Tool 1 on ONE cell: find the spots, link them into tracks, measure.
%
% WHAT IT DOES
%   Takes one SPT movie (plus, if you have them, its ER and mitochondria masks) and returns every
%   spot found in every frame, which track each spot belongs to, and measurements of each spot.
%   This is what the Track app's "Run this cell" button calls. It does not write any files: give its
%   result to spt_write_outputs for that.
%
% HOW TO CALL IT
%   R = spt_process_cell(cel, prm)
%
% INPUTS
%   cel  struct describing the cell (spt_match makes these). Fields:
%          .spt       path of the SPT movie (.tif)                                  (required)
%          .erSeg     path of the ER mask stack, or ''                              (required)
%          .mitoSeg   path of the mitochondria mask stack, or ''                    (required)
%          .key       a short name for the cell                                     (required)
%          .diamUm    spot diameter in um                                           [0.5]
%          .thrAbs    detection threshold (spot quality); if missing, it is set so that the
%                     top .keepPct percent of candidate spots are kept               [keepPct 10]
%          .thrMode   'auto': if .thrAbs is missing, set it so that .autoFalsePct percent of the
%                     spots are noise (spt_auto_threshold)                         [autoFalsePct 1]
%          .timesFile file with the time of every page (see spt_frame_times)        [none]
%   prm  struct of settings. Fields:
%          .pxUm .dtS        pixel size (um) and time between pages (s)              (required)
%          .linkUm           furthest a molecule may move between frames, um        (required)
%          .gapUm .maxGap    gap closing: distance (um) and missed frames allowed    (required)
%          .linkMode         'euclid' | 'penalty' | 'geodesic' (how the ER is used)  ['penalty' if
%                            .useEr is true, else 'euclid']
%          .lambda           ER penalty weight, 'penalty' mode                        (required)
%          .linker           'lap' (distance only) | 'motion' (motion model)          ['lap']
%          .detMode          'dog' (one frame at a time) | 'spacetime' (multi-frame)  ['dog']
%          .pKeep            motion model: how readily a track ends (spt_track_mc)    [0.999]
%          .continuity       motion model: a track in a gap may not take a spot that
%                            was already there, nearer, a frame ago (spt_track_mc)  [false]
%          .maxFrames        process only the first N frames (for quick tests)        [all]
%          .progressFcn      @(fraction, message) called as the run goes along        [none]
%        Rarer settings (frameStride / frameOffset for two-colour stacks, segEvery, ridgeMax,
%        sizeMax, alignDeg, bleedFrames, bleedBg, thrFrames, blankFrames, stLowFrac, stSplit, stRadiusUm,
%        gapCost, switchP, D0, sigLocUm, wI, motionModel, chKey, dtFrame) are explained in the step
%        that uses them below.
%
% OUTPUT
%   R  struct. One row per detected spot (all spots, tracked or not) in these column vectors:
%        .frame (0-based)  .x .y (pixels, 1-based)  .q (quality)  .mean .max .total (intensity)
%        .mito .er (signed distance to the organelle, um: negative = inside)  .elong .orient (shape)
%        .spotId (0-based)  .trackId (0-based, NaN if the spot is in no track)
%      plus .xmlTracks (which spots make each track), .nTracks, .dtS, .pxUm and a record of every
%      setting actually used (.linkMode, .linker, .detMode, .thrUsed, ...). With the motion model
%      also .linkMargin; with ER-geodesic linking also .geoStepUm and .geoDim (spt_geo_steps).
%
% EXAMPLE
%   cel = struct('spt','cell1_spt1.tif', 'erSeg','er/cell1.tif', 'mitoSeg','', 'key','cell1', 'thrAbs',18);
%   prm = struct('pxUm',0.108, 'dtS',0.02, 'linkUm',0.8, 'gapUm',1.4, 'maxGap',2, 'lambda',3, ...
%                'linkMode','geodesic', 'useEr',true, 'linker','motion', 'detMode','spacetime');
%   R = spt_process_cell(cel, prm);
%   spt_write_outputs(R, 'tracks');          % writes cell1_spt1_spots.csv and _tracks.xml
%
% HOW IT WORKS
%   Seven steps, each a function further down in this file (read them in order):
%     1. step1_timing             which pages are SPT frames, and the time of each
%     2. step2_detection_settings spot size, threshold, filters
%     3. step3_organelles         load the ER / mito masks, decide the linking mode
%     4. step4_check_two_colours  warn if the movie looks like two colours mixed together
%     5. step5_detect_all_frames  find and measure spots, frame by frame
%     6. step6_link               join spots into tracks
%     7. step7_result             collect everything into R
%
% SEE ALSO  spt_write_outputs, spt_detect, spt_detect_mf, spt_track, spt_track_mc, spt_geo_steps
prog = []; if isfield(prm, 'progressFcn'), prog = prm.progressFcn; end

T = step1_timing(cel, prm);                             % when
D = step2_detection_settings(cel, prm, T);              % how to detect
O = step3_organelles(cel, prm, T, prog);                % the ER / mito masks
ilCross = step4_check_two_colours(cel, T, O);           % a common mistake, caught early
S = step5_detect_all_frames(cel, prm, T, D, O, prog);   % the spots
O = rmfield(O, {'ER', 'MI'});                           % the full mask stacks are no longer needed
L = step6_link(S, prm, T, D, O, prog);                  % the tracks
R = step7_result(cel, T, D, O, S, L, ilCross);          % everything, in one struct
end


% =================================================================================================
% STEP 1. WHICH PAGES ARE THIS CELL'S FRAMES, AND WHEN WAS EACH TAKEN
% =================================================================================================
function T = step1_timing(cel, prm)
% A TIFF movie is a stack of PAGES. Usually every page is one SPT frame. But a two-colour
% acquisition saved as one stack has the colours alternating page by page, and then only every
% second page is this colour's frame. frameStride / frameOffset choose them: stride 2 offset 0 =
% pages 1,3,5,...; offset 1 = pages 2,4,6,... The chosen pages are then numbered 0,1,2,... as
% FRAMES, because they really are consecutive in time - a tracker that saw the page numbers jump by
% two would think every frame had been missed.
[~, T.base] = fileparts(cel.spt);
info = imfinfo(cel.spt);
T.nPages = numel(info); T.imW = info(1).Width; T.imH = info(1).Height;
T.frameStride = max(1, round(getf_(cel,'frameStride', getf_(prm,'frameStride',1))));
T.frameOffset = max(0, round(getf_(cel,'frameOffset', getf_(prm,'frameOffset',0))));
T.pages = (T.frameOffset+1) : T.frameStride : T.nPages;
T.nfrFull = numel(T.pages);        % what the WHOLE stack yields, before any maxFrames truncation
if isfield(prm,'maxFrames') && ~isempty(prm.maxFrames), T.pages = T.pages(1:min(numel(T.pages), prm.maxFrames)); end
T.nfr = numel(T.pages);
assert(T.nfr > 0, 'spt_process_cell:noFrames', ...
    '%s: frame stride %d / offset %d selects no pages from a %d-page stack', ...
    cel.spt, T.frameStride, T.frameOffset, T.nPages);

% THE TIME BETWEEN FRAMES. prm.dtS is normally the time between PAGES, so taking every second page
% makes frames twice as far apart. Get this wrong and every diffusion coefficient, dwell time and
% rate downstream is off by that factor, with nothing looking wrong. Because people often type the
% FRAME interval they know from a single-colour export, the stack's own metadata is consulted to
% tell which of the two was given (measured: 0.01003 s/page against 0.02006 s/frame on the same
% acquisition), and a warning says which reading was used.
T.dtPage = prm.dtS;
if T.frameStride > 1
    dtMeta = NaN;
    try, tc = spt_tiff_calib(cel.spt); if isstruct(tc) && isfield(tc,'dt_s'), dtMeta = tc.dt_s; end, catch, end
    if isfinite(dtMeta) && dtMeta > 0
        near = @(a,b) abs(a-b) <= 0.02*abs(b);
        if near(prm.dtS, dtMeta)
            T.dtPage = prm.dtS;                                 % page interval, as expected
        elseif near(prm.dtS, dtMeta*T.frameStride)
            T.dtPage = dtMeta;                                  % a FRAME interval was supplied
            warning('spt_process_cell:dtAlreadyPerFrame', ...
                ['%s: the frame interval given (%.6g s) is the DE-INTERLEAVED one, but this stack ' ...
                 'records %.6g s per page. Taking %.6g s/page x %d = %.6g s/frame — the supplied ' ...
                 'value was NOT doubled again.'], T.base, prm.dtS, dtMeta, dtMeta, T.frameStride, dtMeta*T.frameStride);
        else
            warning('spt_process_cell:dtDisagrees', ...
                ['%s: the frame interval given (%.6g s) matches neither this stack''s own %.6g s ' ...
                 'per page nor %.6g s per de-interleaved frame. Using the given value as the PAGE ' ...
                 'interval, so frames are %.6g s apart — check the calibration.'], ...
                T.base, prm.dtS, dtMeta, dtMeta*T.frameStride, prm.dtS*T.frameStride);
        end
    end
end
T.dtFrame = T.dtPage * T.frameStride;
T.dtSrcCh = 'page x stride';
% A colour that declares its own frame interval (cel.dt_s or prm.dtFrame) wins: a colour strobed in
% its own stack has stride 1 and a dt that has nothing to do with the page interval.
dtCh = getf_(cel,'dt_s', getf_(prm,'dtFrame', NaN));
if ~isempty(dtCh) && isfinite(dtCh) && dtCh > 0
    if isfinite(T.dtFrame) && T.dtFrame > 0 && abs(dtCh - T.dtFrame) > 0.02*T.dtFrame
        warning('spt_process_cell:dtChannelOverride', ...
            ['%s: this channel declares %.6g s per frame, but the stack and stride give %.6g s. ' ...
             'Using the channel''s own value — check it is the one you meant.'], T.base, dtCh, T.dtFrame);
    end
    T.dtFrame = dtCh; T.dtSrcCh = 'channel';
end
% THE TIME ORIGIN. In a two-colour stack the colour on the even pages starts one page later than the
% one on the odd pages. Recording it lets the two colours be put on one clock later.
T.t0_s = T.frameOffset * T.dtPage;
% A FILE OF REAL FRAME TIMES (cel.timesFile, prm.timesFile, or <movie>_times.csv next to the movie)
% replaces "page number x dt": then every time written out is the page's own, the motion model
% scales each link by the time that really passed, and dt becomes the MEDIAN interval.
timesFile = char(getf_(cel, 'timesFile', getf_(prm, 'timesFile', '')));
if isempty(timesFile), timesFile = spt_frame_times('find', cel.spt); end
T.tFrame = []; T.timesInfo = [];
if ~isempty(timesFile)
    [tPage, T.timesInfo] = spt_frame_times(timesFile, T.nPages);
    T.tFrame = tPage(T.pages);                            % seconds from the stack's first page
    if T.nfr > 1
        dtNew = median(diff(T.tFrame));
        if isfinite(T.dtFrame) && abs(dtNew - T.dtFrame) > 0.05 * T.dtFrame
            warning('spt_process_cell:timesDt', ['%s: the frame-times file gives a median interval of %.6g s; the ' ...
                'settings gave %.6g s. Using the file.'], T.base, dtNew, T.dtFrame);
        end
        T.dtFrame = dtNew; T.dtSrcCh = 'times file';
    end
    T.t0_s = T.tFrame(1);
    fprintf('  %s\n', T.timesInfo.text);
end
T.chKey = char(getf_(cel,'chKey', getf_(prm,'chKey','')));
end


% =================================================================================================
% STEP 2. HOW TO DETECT: SPOT SIZE, THRESHOLD, OPTIONAL FILTERS
% =================================================================================================
function D = step2_detection_settings(cel, prm, T)
D.px = prm.pxUm;
D.diamUm = getf_(cel,'diamUm',0.5);
D.rPx = (D.diamUm/D.px)/2;                          % spot radius in pixels, for measuring intensity
% Optional filters that reject spots which are really mitochondria leaking into the SPT channel
% (bleedthrough): ridgeMax (filament-shaped), sizeMax (too big), alignDeg (lying along the
% organelle). All off unless asked for, so an existing project re-runs exactly as before.
D.dopts = struct('ridgeMax', getf_(cel,'ridgeMax', getf_(prm,'ridgeMax', [])), ...
                 'sizeMax',  getf_(cel,'sizeMax',  getf_(prm,'sizeMax',  [])), ...
                 'alignDeg', getf_(cel,'alignDeg', getf_(prm,'alignDeg', [])));
% SPOT SHAPE (ELONGATION, ORIENT_DEG in the spots file, a motion-blur indicator) is not measured
% unless prm.measureShape = true: nothing downstream reads it, and on a dense movie measuring it for
% every candidate costs real time. Off, the two columns are written empty.
D.shapeOn = logical(getf_(prm, 'measureShape', false));
D.dopts.shape = D.shapeOn;
% Which frames those filters apply to: 'all' | 'odd' (1,3,5,...) | 'even' (2,4,6,...). In a
% two-colour movie the bleedthrough is in every second frame only.
D.bleedOn = lower(char(getf_(cel,'bleedFrames', getf_(prm,'bleedFrames','all'))));
if ~any(strcmp(D.bleedOn,{'all','odd','even'})), D.bleedOn = 'all'; end
% BLEEDTHROUGH BACKGROUND (spt_bleed_bg): 'off' (default) | 'median'. On the frames above (bleedFrames),
% subtract the leak - the median of the nearby contaminated frames - and raise the threshold where
% it was bright, BEFORE the spots are found. The shape gates remove leak that is shaped like a
% filament; this removes the lobes, which are round and which the linker otherwise joins to real
% molecules beside them. Off unless asked for, so an existing project re-runs exactly as before.
D.bleedBg = lower(char(getf_(cel,'bleedBg', getf_(prm,'bleedBg','off'))));
if ~any(strcmp(D.bleedBg,{'off','median'})), D.bleedBg = 'off'; end
D.bleedBgOpts = struct('halfWin', getf_(prm,'bleedBgHalfWin',50), 'step', getf_(prm,'bleedBgStep',10));
% Which frames the threshold is computed from (same choices). Separate on purpose: you filter the
% contaminated frames but want the threshold set by the clean ones.
D.thrOn = lower(char(getf_(cel,'thrFrames', getf_(prm,'thrFrames','all'))));
if ~any(strcmp(D.thrOn,{'all','odd','even'})), D.thrOn = 'all'; end

% THE THRESHOLD. A spot is kept if its quality (how strongly it stands out of the background) is at
% least this. Either it came with the cell (cel.thrAbs, set on the Detect tab), or it is set here
% so that the top keepPct percent of candidates from 40 sample frames are kept. Pooling from
% contaminated frames lets the contamination set the threshold for the clean ones too (measured on
% three cells: a 2.8x spread in detections per frame, against 1.3x when pooled from clean frames).
D.thr = []; D.thrAuto = [];
if isfield(cel,'thrAbs') && ~isempty(cel.thrAbs), D.thr = cel.thrAbs; end
if isempty(D.thr) && strcmpi(getf_(cel,'thrMode','pct'), 'auto')
    % AUTO: the lowest threshold at which no more than autoFalsePct % of the spots are noise, the
    % noise measured in this cell's own frames and detected exactly as below (spt_auto_threshold).
    aopts = struct('stride', T.frameStride, 'offset', T.frameOffset, 'detOpts', D.dopts, ...
        'bleedFrames', D.bleedOn, 'bleedBg', D.bleedBg, 'bleedBgOpts', D.bleedBgOpts, 'parity', D.thrOn);
    [D.thr, A] = spt_auto_threshold(cel.spt, D.diamUm, D.px, getf_(cel,'autoFalsePct',1) / 100, aopts);
    D.thrAuto = struct('falsePct', getf_(cel,'autoFalsePct',1), 'realFrac', A.realFrac, ...
        'spotsPerFrame', A.realPerFrame, 'noisePerFrame', A.fpPerFrame, 'atFloor', A.atFloor, ...
        'partnerReal', A.partnerReal, 'partnerNoise', A.partnerNoise, 'partnerChance', A.partnerChance);
    D.thrSrc = 'auto';
elseif isempty(D.thr)
    qopts = D.dopts; qopts.stride = T.frameStride; qopts.offset = T.frameOffset;
    qopts.bleedFrames = D.bleedOn;
    qopts.parity = D.thrOn;                 % frames of one parity, numbered as the run numbers them
    q = spt_pool_quality(cel.spt, D.diamUm, D.px, 40, qopts);
    if ~isempty(q), D.thr = prctile(q, 100 - getf_(cel,'keepPct',10)); end
    D.thrSrc = 'pooled';                    % resolved from THIS cell's own frames
else
    D.thrSrc = 'fixed';                     % carried in on the cell (previewed, or Quality >=)
end

% WHICH DETECTOR. 'dog' (default): each frame on its own (spt_detect). 'spacetime': candidates down
% to stLowFrac x the threshold, kept only if the previous or next frame backs them up (spt_detect_mf
% + spt_hysteresis). On simulated movies: 0.68 -> 0.82 of molecules found, no added false spots.
D.detMode = lower(char(getf_(prm, 'detMode', 'dog')));
if ~ismember(D.detMode, {'dog','spacetime'})
    error('spt_process_cell:detMode', 'Unknown detMode ''%s'' (expected dog | spacetime).', D.detMode);
end
D.stOpts = struct('lowFrac', getf_(prm, 'stLowFrac', 0.7), 'split', getf_(prm, 'stSplit', [1.25 0.35 10]));
end


% =================================================================================================
% STEP 3. LOAD THE ER AND MITOCHONDRIA MASKS, AND DECIDE WHICH LINKING MODE CAN RUN
% =================================================================================================
function O = step3_organelles(cel, prm, T, prog)
O.haveEr   = ~isempty(cel.erSeg) && isfile(cel.erSeg);
O.haveMito = ~isempty(cel.mitoSeg) && isfile(cel.mitoSeg);
% The requested linking mode. prm.useEr was called prm.erAware in older code; both are accepted.
O.modeReq = ''; if isfield(prm,'linkMode') && ~isempty(prm.linkMode), O.modeReq = prm.linkMode; end
wantEr = false;
if     isfield(prm,'useEr')   && ~isempty(prm.useEr),   wantEr = logical(prm.useEr);
elseif isfield(prm,'erAware') && ~isempty(prm.erAware), wantEr = logical(prm.erAware); end
if isempty(O.modeReq), if wantEr, O.modeReq = 'penalty'; else, O.modeReq = 'euclid'; end, end
% An ER mode needs an ER mask. Without one, fall back to plain distance ('euclid') HERE, once and on
% the record (R.linkMode vs R.linkModeReq), rather than let strict geodesic linking see no ER
% anywhere and (correctly, for it) refuse every link.
O.mode = O.modeReq;
if ~wantEr || ~O.haveEr, O.mode = 'euclid'; end
O.useEr = ~strcmp(O.mode,'euclid');

% WHICH MASK PAGE GOES WITH WHICH SPT FRAME. The organelles are often imaged less often than the
% molecules: segEvery SPT frames share one mask page, so frame t uses page ceil(t/segEvery).
% 'auto' works segEvery out from the page counts, using the FULL movie length (not maxFrames). A
% frame past the end of the mask stack gets NO mask (page 0), never the last page: inventing a
% mask would be worse than admitting there is none, and such frames are counted and reported.
O.segEvery = segEveryFor(cel, prm, T.nfrFull);

O.supports = cell(1, T.nfr); O.ER = [];             % supports{t} = the ER mask the linker uses at frame t
if O.haveEr
    if ~isempty(prog), prog(0, 'loading ER masks…'); end
    O.ER = spt_load_seg(cel.erSeg, ceil(T.nfr/O.segEvery));    % raw ER masks: also used for ER distance
    if O.useEr
        for t = 1:T.nfr                                         % one support per SPT frame
            pg = seg_page(t, size(O.ER,3), O.segEvery);
            if pg == 0, continue; end                           % no page for this frame: stays []
            m = O.ER(:,:,pg);
            if strcmp(O.mode,'geodesic'), O.supports{t} = m;                              % dilated by the linker
            else,                         O.supports{t} = imdilate(m, strel('diamond',2)); end % penalty mode
        end
    end
end
O.MI = [];
if O.haveMito
    if ~isempty(prog), prog(0,'loading mito masks…'); end
    O.MI = spt_load_seg(cel.mitoSeg, ceil(T.nfr/O.segEvery));
end
end


% =================================================================================================
% STEP 4. WARN IF THE MOVIE LOOKS LIKE TWO COLOURS MIXED TOGETHER
% =================================================================================================
function ILcross = step4_check_two_colours(cel, T, O)
% A raw two-colour stack, tracked as if it were one colour, detects a chain of false spots along
% every organelle, and nothing else in the run would say so. Checked once, cheaply, with a warning.
% Also checked: when every second page IS being kept, is it the right half? Keeping the organelle
% pages would compare each "particle" with the mask drawn from its own image - a perfect, fake
% contact-site signal. The mask is used only to name which half to keep, never to reject a spot.
ILcross = NaN;
try
    segForCheck = ''; if O.haveMito, segForCheck = cel.mitoSeg; elseif O.haveEr, segForCheck = cel.erSeg; end
    IL = spt_interleave_check(cel.spt, 25, segForCheck);
    ILcross = IL.crosstalk;
    if isnan(ILcross) && isfinite(IL.enrichOdd) && isfinite(IL.enrichEven)
        ILcross = mean([IL.enrichOdd IL.enrichEven]);   % not interleaved: one population
    end
    if IL.isInterleaved && T.frameStride < 2
        warning('spt_process_cell:interleavedStack', '%s: %s', T.base, IL.why);
    end
    if T.frameStride == 2 && ~isempty(IL.organelleParity)
        chosen = 'odd'; if mod(T.frameOffset,2) == 1, chosen = 'even'; end
        if strcmp(chosen, IL.organelleParity)
            warning('spt_process_cell:keptOrganelleHeavyParity', ...
                ['%s: de-interleave kept the %s pages, which carry far more organelle signal ' ...
                 '(%.2fx inside the mask against %.2fx for the %s pages). If those pages are the ' ...
                 'ORGANELLE channel you are tracking mitochondria — switch to the %s pages. If ' ...
                 'they are a particle channel with bleedthrough, do not de-interleave at all: keep ' ...
                 'every frame and gate this parity with bleedFrames instead, or you discard half ' ...
                 'your particle data.'], ...
                T.base, chosen, max(IL.enrichOdd,IL.enrichEven), min(IL.enrichOdd,IL.enrichEven), ...
                IL.particleParity, IL.particleParity);
        end
    end
catch
end
end


% =================================================================================================
% STEP 5. FIND THE SPOTS IN EVERY FRAME, AND MEASURE EACH ONE
% =================================================================================================
function S = step5_detect_all_frames(cel, prm, T, D, O, prog)
% For each frame: read the image, find the spots, and for each spot record its position, quality,
% brightness, shape, and signed distance to the mitochondria and the ER. The per-spot results are
% gathered frame by frame in cell arrays and joined into long columns at the end.
S.dets = cell(1, T.nfr);                 % S.dets{t} = [x y quality] of frame t's spots: what the linker reads
fr = {}; xs = {}; ys = {}; qs = {}; me = {}; mx = {}; tt = {}; md = {}; er = {}; el = {}; an = {};
[readPage, closeMovie] = spt_tiff_pages(cel.spt);   % one open file handle for the whole movie
movieCleanup = onCleanup(closeMovie); %#ok<NASGU>
pageStd = nan(1, T.nfr);                            % a page with no spread at all is a blank slot
forceSt = cell(1, T.nfr);                           % multi-frame: spots that must be backed by a neighbour
% Caches: one organelle page serves segEvery frames, so its skeleton and distance map are computed
% once per page, not once per frame (that was 14% of the run time on a 5,000-frame movie).
lastSkelPg = -1; lastSkel = [];
lastDistPgM = -1; lastDistM = [];
lastDistPgE = -1; lastDistE = [];
BG = [];                                            % the bleedthrough background, when it is asked for
if strcmp(D.bleedBg, 'median')
    BG = spt_bleed_bg('init', readPage, T.pages, arrayfun(@(t) gateThisFrame(D.bleedOn, t), 1:T.nfr), D.bleedBgOpts);
end
for t = 1:T.nfr
    raw = double(readPage(T.pages(t)));
    pageStd(t) = std(raw(:));
    img = raw; mult = [];                           % the image the spots are found on
    if ~isempty(BG), [img, mult, BG] = spt_bleed_bg('frame', BG, t, raw); end
    fopts = D.dopts;
    if ~gateThisFrame(D.bleedOn, t)
        fopts.ridgeMax = []; fopts.sizeMax = []; fopts.alignDeg = [];
    elseif ~isempty(D.dopts.alignDeg) && D.dopts.alignDeg > 0 && ~isempty(O.MI)
        pgS = seg_page(t, size(O.MI,3), O.segEvery);
        if pgS > 0
            if pgS ~= lastSkelPg, lastSkel = bwmorph(O.MI(:,:,pgS),'skel',Inf); lastSkelPg = pgS; end
            fopts.skel = lastSkel;
        end
    end
    % find the spots
    if strcmp(D.detMode, 'spacetime')
        so = D.stOpts; so.detOpts = fopts;
        [xy, shp, forceSt{t}] = spt_detect_mf(img, D.diamUm, D.px, D.thr, so);
        [xy, shp, forceSt{t}] = spt_bleed_bg('gate', xy, shp, forceSt{t}, mult, D.thr, so.lowFrac);
    else
        [xy, shp] = spt_detect(img, D.diamUm, D.px, D.thr, fopts);  % shp = [sigMaj sigMin elong angle]
        [xy, shp] = spt_bleed_bg('gate', xy, shp, [], mult, D.thr, []);
    end
    S.dets{t} = xy;
    % measure them
    n = size(xy,1);
    if n > 0
        m = spt_measure(raw, xy(:,1:2), D.rPx);            % [mean max total] intensity
        dmi = nan(n,1); der = nan(n,1);
        pgM = 0; if O.haveMito && ~isempty(O.MI), pgM = seg_page(t, size(O.MI,3), O.segEvery); end
        pgE = 0; if O.haveEr   && ~isempty(O.ER), pgE = seg_page(t, size(O.ER,3), O.segEvery); end
        if pgM > 0
            if pgM ~= lastDistPgM, lastDistM = signed_dist_field(O.MI(:,:,pgM)); lastDistPgM = pgM; end
            dmi = sample_dist(lastDistM, xy(:,1:2), D.px);
        end
        if pgE > 0
            if pgE ~= lastDistPgE, lastDistE = signed_dist_field(O.ER(:,:,pgE)); lastDistPgE = pgE; end
            der = sample_dist(lastDistE, xy(:,1:2), D.px);
        end
        fr{end+1}=repmat(t-1,n,1); xs{end+1}=xy(:,1); ys{end+1}=xy(:,2); qs{end+1}=xy(:,3); %#ok<AGROW>
        me{end+1}=m(:,1); mx{end+1}=m(:,2); tt{end+1}=m(:,3);                              %#ok<AGROW>
        md{end+1}=dmi; er{end+1}=der; el{end+1}=shp(:,3); an{end+1}=shp(:,4);              %#ok<AGROW>
    end
    if ~isempty(prog) && (mod(t,100)==0 || t==T.nfr), prog(0.85*t/T.nfr, sprintf('detect %d/%d', t, T.nfr)); end
end
% Frames the organelle stack does not reach. Zero when segEvery is right; a large number usually
% means segEvery was left at 1 for a movie whose organelles were imaged less often.
nSegPages = 0;
if ~isempty(O.MI), nSegPages = size(O.MI,3); elseif ~isempty(O.ER), nSegPages = size(O.ER,3); end
S.nFramesNoSegPage = 0;
if nSegPages > 0, S.nFramesNoSegPage = sum(arrayfun(@(t) seg_page(t, nSegPages, O.segEvery)==0, 1:T.nfr)); end
if S.nFramesNoSegPage > 0
    warning('spt_process_cell:segFramesShort', ...
        ['%s: %d of %d SPT frames have no organelle page (segEvery=%d over %d pages). Those ' ...
         'detections get NO mito/ER distance and no link support. If this is an interleaved ' ...
         'acquisition, set segEvery to the frame ratio (2 for an organelle channel at half rate).'], ...
        T.base, S.nFramesNoSegPage, T.nfr, O.segEvery, nSegPages);
end
% join the frame-by-frame pieces into one column per measurement
S.frame=vc_(fr); S.x=vc_(xs); S.y=vc_(ys); S.q=vc_(qs); S.meanI=vc_(me); S.maxI=vc_(mx); S.totI=vc_(tt);
S.mito=vc_(md); S.erd=vc_(er); S.elong=vc_(el); S.orient=vc_(an);
if ~D.shapeOn, S.elong(:) = NaN; S.orient(:) = NaN; end   % not measured (see step 2)
S.shapeOn = D.shapeOn;
% BLANK PAGES: some movies keep a flat placeholder page where an organelle image was taken. They are
% found here (prm.blankFrames: 'auto' = pages with no spread at all, 'none', or a list) and skipped
% by the multi-frame detector and the motion model, which then know real time passed over them.
S.blankFr = resolve_blank_(getf_(prm, 'blankFrames', 'auto'), pageStd, T.nfr);
% MULTI-FRAME DETECTION, second half: keep a weak spot only if a neighbouring frame backs it up
S.hInfo = struct();
if strcmp(D.detMode, 'spacetime')
    [keepSt, S.hInfo] = spt_hysteresis(S.dets, D.thr, struct('blank', S.blankFr, 'pxUm', D.px, ...
        'rUm', getf_(prm, 'stRadiusUm', 0.3), 'force', {forceSt}));
    has = cellfun(@(d) size(d,1) > 0, S.dets);
    kAll = vertcat(keepSt{has});
    for f = {'frame','x','y','q','meanI','maxI','totI','mito','erd','elong','orient'}
        S.(f{1}) = S.(f{1})(kAll);
    end
    for t = find(has), S.dets{t} = S.dets{t}(keepSt{t}, :); end
end
S.N = numel(S.frame); S.spotId = (0:S.N-1)';
end


% =================================================================================================
% STEP 6. JOIN SPOTS IN NEIGHBOURING FRAMES INTO TRACKS
% =================================================================================================
function L = step6_link(S, prm, T, D, O, prog)
if ~isempty(prog), prog(0.9, 'linking…'); end
% WHICH LINKER. 'lap' (default): the nearest spot within linkUm, gaps closed afterwards (spt_track).
% 'motion': each track carries its own estimate of how fast it moves, a track may end, and gaps are
% decided in the same assignment (spt_track_mc). Both use the ER as prm.linkMode says.
L.linker = lower(char(getf_(prm, 'linker', 'lap')));
L.mInfo = struct();
if strcmp(L.linker, 'motion')
    mo = struct('blank', S.blankFr, 'linkUm', prm.linkUm, 'maxGap', prm.maxGap, ...
                'pKeep', getf_(prm, 'pKeep', []), 'gapCost', getf_(prm, 'gapCost', []), ...
                'wI', getf_(prm, 'wI', []), 'D0', getf_(prm, 'D0', []), 'sigLocUm', getf_(prm, 'sigLocUm', []), ...
                'model', getf_(prm, 'motionModel', []), 'switchP', getf_(prm, 'switchP', []), ...
                'continuity', getf_(prm, 'continuity', []));
    if strcmp(O.mode, 'penalty'), mo.supports = O.supports; mo.lambda = prm.lambda; end
    if strcmp(O.mode, 'geodesic'), mo.supports = O.supports; mo.geodesic = true; end   % raw masks, strict
    if ~isempty(T.tFrame), mo.pageTime = T.tFrame; end                               % real elapsed time per link
    [L.tracks, L.mInfo] = spt_track_mc(S.dets, D.px, T.dtFrame, mo);
    L.tinfo = struct('nFramesNoErMask', L.mInfo.nFramesNoErMask, 'nDetsOffEr', L.mInfo.nDetsOffEr);
elseif strcmp(L.linker, 'lap')
    [L.tracks, L.tinfo] = spt_track(S.dets, O.supports, prm.linkUm, prm.gapUm, prm.maxGap, D.px, O.useEr, prm.lambda, O.mode);
else
    error('spt_process_cell:linker', 'Unknown linker ''%s'' (expected lap | motion).', L.linker);
end
% The linkers return tracks as lists of [frame x y q] rows. Find each of those spots in the spot
% table (by frame and position) to give every spot its track number.
map = containers.Map('KeyType','char','ValueType','double');
for i = 1:S.N, map(kf_(S.frame(i), S.x(i), S.y(i))) = i; end
L.trackId = nan(S.N,1); L.xmlTracks = {};
L.linkMargin = nan(S.N,1);              % motion model: how sure the link INTO each spot was
% ER-geodesic runs: how far the link INTO each spot went ALONG the ER (spt_geo_steps), and whether
% that step ran along a tubule (1) or not (2).
L.geoStep = nan(S.N,1); L.geoDim = nan(S.N,1); L.G = [];
if strcmp(O.mode, 'geodesic') && ~isempty(L.tracks)
    L.G = spt_geo_steps(L.tracks, O.supports, D.px);
end
for tid = 1:numel(L.tracks)
    tr = L.tracks{tid}; ids = zeros(0,1);
    for r = 1:size(tr,1)
        k = kf_(tr(r,1)-1, tr(r,2), tr(r,3));    % linker frames are 1-based, the spot table's 0-based
        if isKey(map,k)
            row = map(k); L.trackId(row) = tid-1; ids(end+1,1) = S.spotId(row); %#ok<AGROW>
            if r > 1 && isfield(L.mInfo, 'margin'), L.linkMargin(row) = L.mInfo.margin{tid}(r-1); end
            if r > 1 && ~isempty(L.G), L.geoStep(row) = L.G.stepUm{tid}(r-1); L.geoDim(row) = L.G.dim{tid}(r-1); end
        end
    end
    L.xmlTracks{end+1} = struct('tid', tid-1, 'spotIds', ids);
end
if ~isempty(prog), prog(1, sprintf('%d spots, %d tracks', S.N, numel(L.tracks))); end
end


% =================================================================================================
% STEP 7. COLLECT EVERYTHING INTO THE RESULT STRUCT
% =================================================================================================
function R = step7_result(cel, T, D, O, S, L, ilCross)
erPath = ''; if O.haveEr, erPath = cel.erSeg; end          % kept for the movie/overlay tools
mitoPath = ''; if O.haveMito, mitoPath = cel.mitoSeg; end
R = struct('key',cel.key,'base',T.base,'sptPath',cel.spt,'erPath',erPath,'mitoPath',mitoPath, ...
    'thrUsed',D.thr,'thrSrc',D.thrSrc, ...      % the threshold this cell ACTUALLY used, and where it came from
    'nFrames',T.nfr,'segEvery',O.segEvery,'nFramesNoSegPage',S.nFramesNoSegPage, ...
    'ridgeMax',D.dopts.ridgeMax,'sizeMax',D.dopts.sizeMax,'alignDeg',D.dopts.alignDeg, ...
    'bleedFrames',D.bleedOn,'thrFrames',D.thrOn, ...
    'nTracks',numel(L.tracks), ...
    'imW',T.imW,'imH',T.imH, ...
    'frame',S.frame,'x',S.x,'y',S.y,'q',S.q,'mean',S.meanI,'max',S.maxI,'total',S.totI,'mito',S.mito,'er',S.erd, ...
    'elong',shapeOrEmpty_(S, 'elong'),'orient',shapeOrEmpty_(S, 'orient'), ...
    'spotId',S.spotId,'trackId',L.trackId,'xmlTracks',{L.xmlTracks},'dtS',T.dtFrame,'dtPage',T.dtPage, ...
    'frameStride',T.frameStride,'frameOffset',T.frameOffset,'nPages',T.nPages, ...
    'chKey',T.chKey,'t0_s',T.t0_s,'dtSrcCh',T.dtSrcCh, ...   % which colour, when it starts, whose dt won
    'mitoIntensityEnrich',ilCross,'pxUm',D.px, ...
    'haveMito',O.haveMito,'haveEr',O.haveEr,'useEr',O.useEr, ...
    'linkMode',O.mode,'linkModeReq',O.modeReq, ...               % the mode that ran vs the one asked for
    'nFramesNoErMask',L.tinfo.nFramesNoErMask,'nDetsOffEr',L.tinfo.nDetsOffEr, ...
    'linker',L.linker,'blankFrames',S.blankFr,'linkerInfo',rmfield_(L.mInfo, {'margin','blank'}), ...
    'detMode',D.detMode,'detInfo',S.hInfo);
% Fields that exist only when the option that makes them ran, so other runs' files stay unchanged
if strcmp(L.linker, 'motion'), R.linkMargin = L.linkMargin; end
if ~strcmp(D.bleedBg, 'off'), R.bleedBg = D.bleedBg; R.bleedBgOpts = D.bleedBgOpts; end
if ~isempty(D.thrAuto), R.thrAuto = D.thrAuto; end
if ~isempty(T.tFrame), R.tFrame_s = T.tFrame(:); R.timesInfo = T.timesInfo; end   % real times: T_s is written from these
if ~isempty(L.G)
    R.geoStepUm = L.geoStep; R.geoDim = L.geoDim;
    G = L.G;
    R.geoInfo = struct('nLinks', G.nLinks, 'nDetour', G.nDetour, 'nNoPath', G.nNoPath, 'nOffEr', G.nOffEr, ...
        'alongShare', G.alongShare, 'tubuleShare', G.tubuleShare);
    fprintf('  along-ER steps: %s\n', G.text);
end
end


% =================================================================================================
% SMALL HELPERS used by the steps above
% =================================================================================================
function pg = seg_page(t, nseg, segEvery)
% The organelle mask page that goes with SPT frame t, or 0 if the mask stack does not reach it.
pg = (ceil(t/segEvery) <= nseg) * ceil(t/segEvery);
end

function sd = signed_dist_field(mask)
% Distance (in pixels) of every pixel from the edge of the mask: positive outside, negative inside.
[H, W] = size(mask); big = max(H, W);
if any(mask(:)) && any(~mask(:)), sd = bwdist(mask) - bwdist(~mask);
elseif any(mask(:)),               sd = -bwdist(mask);
else,                               sd = ones(H, W) * big; end
sd(isinf(sd) & sd > 0) =  big; sd(isinf(sd) & sd < 0) = -big;
end

function d = sample_dist(sd, xy, px)
% Read the distance map at each spot's (rounded) pixel, and convert pixels to um.
[H, W] = size(sd);
xi = min(max(round(xy(:,1)),1), W); yi = min(max(round(xy(:,2)),1), H);
d = sd(sub2ind([H W], yi, xi)) * px;
end

function v = vc_(c)
% Stack a cell array of column vectors into one column (empty -> 0x1).
if isempty(c), v = zeros(0,1); else, v = vertcat(c{:}); end
end

function k = kf_(f, xx, yy)
% A text key for one spot (frame and position), to look it up in a containers.Map.
k = sprintf('%d_%.4f_%.4f', f, xx, yy);
end

function tf = gateThisFrame(which, t)
% Does the optional bleedthrough filter apply to frame t? ('all' | 'odd' | 'even', 1-based)
switch which
    case 'odd',  tf = mod(t,2) == 1;
    case 'even', tf = mod(t,2) == 0;
    otherwise,   tf = true;
end
end

function n = segEveryFor(cel, prm, nfr)
% How many SPT frames share one organelle mask page. An explicit setting wins. 'auto' (default):
% spt_seg_every on the page counts - a whole-number ratio, or a movie that stops partway through
% its last cycle (4198 frames over 200 pages = 21); otherwise 1.
v = getf_(cel,'segEvery', getf_(prm,'segEvery','auto'));
if isnumeric(v) && ~isempty(v) && v >= 1, n = round(v); return; end
n = 1;
segs = {};
if isfield(cel,'erSeg')   && ~isempty(cel.erSeg)   && isfile(cel.erSeg),   segs{end+1} = cel.erSeg; end
if isfield(cel,'mitoSeg') && ~isempty(cel.mitoSeg) && isfile(cel.mitoSeg), segs{end+1} = cel.mitoSeg; end
for i = 1:numel(segs)
    try, nseg = numel(imfinfo(segs{i})); catch, continue; end
    n = max(n, spt_seg_every(nfr, nseg));         % the coarsest channel sets the mapping
end
end

function v = shapeOrEmpty_(S, f)
% Shape columns only when shape was measured; empty makes spt_write_outputs leave them blank.
if S.shapeOn, v = S.(f); else, v = []; end
end

function v = getf_(s, f, d)
% s.f if it exists and is not empty, else the default d.
if isfield(s,f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end

function s = rmfield_(s, f)
% rmfield that ignores fields the struct does not have (the lap linker returns no linker info).
s = rmfield(s, intersect(fieldnames(s), f));
end

function b = resolve_blank_(bf, pageStd, nfr)
% Which frames are blank placeholder pages: 'auto' = no spread at all, 'none', or an explicit
% logical mask / list of frame indices.
b = false(1, nfr);
if ischar(bf) || isstring(bf)
    if strcmpi(bf, 'auto'), b = pageStd(:)' == 0; end
elseif islogical(bf), k = min(nfr, numel(bf)); b(1:k) = bf(1:k);
else, b(bf(bf >= 1 & bf <= nfr)) = true;
end
end
