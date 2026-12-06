function cs_window_picker(parent, anaDir, opts)
%CS_WINDOW_PICKER  Windowed, time-resolved contact-site picker (embeds in a panel; non-blocking).
%
%   cs_window_picker(parent, anaDir, opts)
%
% Splits each cell's movie into FRAME windows, shows one localization-density panel per window in a
% grid, and lets you click a window to open a large zoomed detail view where you add / detect / select
% contact sites FOR THAT WINDOW. Detection is manual (on demand): ER Monte-Carlo (null scatters the
% localizations uniformly inside the ER footprint of that window's start frame — no intensity weight),
% Local background, or Relative. Sites are classified mito / non-mito from per-spot MITODIST. The detail
% view has a density colorbar showing the ER-MC null band + detection cutoff, or a per-pixel significance
% (p) recolour. Save writes, per cell, <cell>_CSsites.txt (X,Y density px; Slice = window index; Counter
% = mito flag) + Density_<cell>_CSwindows.mat (per-window frame ranges) for time-resolved downstream.
%
% opts (optional): FOV_um (27.61), grid (from a saved _rho.tif or ceil(FOV/binUm)), binNm (30),
%   sig (2 px = the advisor's 60 nm at a 30 nm bin), framesPerWindow (the whole movie: his analysis
%   had no time windows), contactUm (0.15), mipDir (whole-movie ER MIP folder, fallback ER
%   support), segResolver (@(base)->struct('er',path,'mito',path) for the per-window start-frame masks).

if nargin < 3 || ~isstruct(opts), opts = struct(); end
st = struct();
st.anaDir = anaDir;
st.FOV    = getf(opts,'FOV_um',27.61);
st.binNm  = getf(opts,'binNm',30);
% THE ADVISOR'S SCALE IS THE DEFAULT. ContactSites_original/DensityVisualization.m smooths the
% 30 nm counts with imgaussfilt(...,[2 2]) - sigma 2 px, 60 nm - and that is the image his contact
% sites were picked on. This tool shipped 8 px (240 nm), which is wider than a contact site, and
% every peak position, area and enrichment downstream was measured at that wider scale.
st.sig    = getf(opts,'sig',2);
% His analysis had no time windows at all: ONE density over the whole movie. fpwAuto keeps the
% spinner showing the movie's own frame count rather than a sentinel, and any edit turns it off.
st.fpw    = getf(opts,'framesPerWindow',1e6);
st.fpwAuto = ~(isstruct(opts) && isfield(opts,'framesPerWindow') && ~isempty(opts.framesPerWindow));
st.step   = getf(opts,'stepFrames',0);        % window start stride; 0 (or >=fpw) = non-overlapping
st.minLocs= getf(opts,'minLocsPerWin',1000);  % per-window tracked-loc floor for the low-count warning
st.contactUm = getf(opts,'contactUm',0.15);
st.mipDir = getf(opts,'mipDir', fullfile(anaDir,'mips'));
st.segResolver = getf(opts,'segResolver',[]);
% PEAKS is the default detector since 2026-12-05: every local maximum of the density at least k x
% the median density over the VISITED support (where the molecules actually went), k = 6, a site per
% maximum (150 nm apart at least), and - with min tracks 2 - at least two different tracks in it.
% Checked on an advisor's 307 hand-picked VAPB sites (24 whole-movie maps): it finds 92% of the
% hand sites that had 2+ tracks, and reports more sites than were picked, which is intended. Local
% background, the default before it, passed ~260 sites per cell there (4% of them hand-picked).
% The other three use the support as the
% detection DOMAIN and differ only in the reference: 'local' compares each peak with its own
% large-scale neighbourhood (σ=40 px), so a faint site beside a bright one is judged on its own
% surroundings and nothing depends on the global shape of the support. 'ermc' is the only one with a
% false-positive rate attached, but it needs a REAL support segmentation — against a support derived
% from the localizations it is judging, its null is close to circular — and 'relative' has no
% background in it at all, so one bright site raises the bar for every other site in the window.
% All stay selectable.
st.method = 'peaks';  st.sens = 6;  st.MC = 300;  st.minArea = 3;   % more MC runs -> steadier per-window cutoff
% clip 1.0 = min-max, which is what his imshow(SF*(imG-min), turbo) does. Anything lower
% saturates the top of the range, so a moderate peak takes the colour of the brightest site.
st.clip = 1.0;  st.alpha = 1;  st.src = 'tracked';  st.scaleMode = 'density';  st.cbInfo = '';   % default: tracked-only density (excludes single-frame noise)
st.addMode = false;  st.ci = 1;  st.cw = 1;  st.MAXPANELS = 24;
% PER-CELL SITE MEMORY. Switching cells used to wipe the sites on screen and load nothing, so a saved
% cell reopened EMPTY — indistinguishable from one never picked — and unsaved picks were silently lost
% the moment another cell was opened. Now:
%   stash      unsaved picks per cell, with the window layout they were made on
%   savedInfo  what is on disk per cell (count, positions) — read once, refreshed on Save
%   sitesCell  which cell st.sites currently belongs to (st.ci has already moved on inside onCell)
st.stash = containers.Map('KeyType','char','ValueType','any');
st.savedInfo = containers.Map('KeyType','char','ValueType','any');
st.savedCount = containers.Map('KeyType','char','ValueType','double');   % cheap: just the row count, for the table
st.sitesCell = '';  st.restoreNote = '';  st.layoutNote = '';  st.nBlank = 0;
st.winFpw = NaN;  st.winStep = NaN;      % the frames/win and step that produced st.win

% ---- Tracks: use the caller's already-loaded struct when it hands one over ----
% The app holds the ACTIVE (possibly named) build in memory; re-loading it here would put a second
% full copy of the same data in RAM. Nothing below writes st.Tracks, so this shares rather than
% copies. Falling back to disk keeps the picker usable standalone.
L = getf(opts,'Tracks',[]);
if isempty(L)
    cand = {};
    tsf = getf(opts,'tsFile','');                       % the caller's active build, if it named one
    if ~isempty(tsf), cand{end+1} = tsf; end
    a = cs_active_trackstruct(anaDir); if ~isempty(a), cand{end+1} = a; end   % the folder's ACTIVE build
    for f = cand
        if isfile(f{1}), Lt = load(f{1}); if isfield(Lt,'Tracks'), L = Lt.Tracks; break; end, end
    end
end
assert(~isempty(L), 'cs_window_picker: no Tracks passed in, and no Tracks.mat / TrackStruct.mat in %s', anaDir);
st.Tracks = L;
st.gridOpt = getf(opts,'grid', []);              % an explicit grid overrides the per-cell one
st.FOVproj = st.FOV; st.binProj = st.binNm;    % the project-level fallback, kept for cells with no stamp
applyCellCalib(1);                             % st.FOV / st.binNm / st.grid / st.SF for the FIRST cell

% per-cell state
st.aX=[]; st.aY=[]; st.aF=[]; st.aMD=[]; st.haveMD=false; st.nDet=0; st.nAll=0; st.aT=[];   % st.aT = per-localization track id
st.splitPeaks=true; st.minEnrich=1.0; st.minTracks=2; st.minSiteLocs=0;   % detection-quality gates (1.0 = off; min tracks 2: one parked molecule is not a site)
st.wdbg={}; st.wgate={};   % per-window detection intermediates, so a near-miss can be explained
% st.sites{w} column map (widened to carry per-site stats through add/remove/reorder):
SC = struct('x',1,'y',2,'flag',3,'manual',4,'peak',5,'pval',6,'enr',7,'nloc',8,'ntrk',9,'stab',10,'area',11,'dwell',12);
NCOL = 12;   % ...'dwell' = median % of associated tracks' localizations inside the site (dwelling vs passing)
st.win=zeros(0,2); st.nW=0;
st.sites={}; st.wrc={}; st.wdens={}; st.wnull={};
st.thumbAx=[]; st.selList=[]; st.erMip=[];
st.supportWhy='';   % non-empty when the support was DERIVED from the localizations, not measured

% Reference channels are KEYED, not a fixed ER/mito pair: st.segPath.<key>, st.segNfr.<key> and the
% per-window mask cache st.wmask.<key>{w}. A project that declares a third channel gets a third
% entry in each, a third checkbox and a third contour, with no further code here.
st.chans = getf(opts,'channels',[]);
if isempty(st.chans), st.chans = cs_channel_config(fileparts(char(anaDir))); end
% SPT frames per ER/mito page, as the project declares it (spt_frames_per_mask_page; Tool 1's
% "organelle /" sets it). Undeclared = 1: page = frame + 1, as this picker has always read.
st.maskK = getf(opts,'framesPerMaskPage',[]);
if isempty(st.maskK), try, st.maskK = spt_frames_per_mask_page(fileparts(char(anaDir))); catch, end, end
if isempty(st.maskK), st.maskK = 1; end
st.keys = cs_channel_keys(st.chans);
sup = cs_channel_keys(st.chans,'support');
st.supportKey = ''; if ~isempty(sup), st.supportKey = sup{1}; end   % '' = no support channel
st.segPath = struct(); st.segNfr = struct(); st.wmask = struct();
% Loop indices in this file are named per scope on purpose: everything below is a NESTED function
% sharing one workspace, so a plain `kk` here is the SAME variable the callbacks use, and a callback
% firing mid-loop would corrupt whichever loop was running. checkcode flags this as FXUP.
for kInit = 1:numel(st.keys)
    st.segPath.(st.keys{kInit}) = ''; st.segNfr.(st.keys{kInit}) = 0; st.wmask.(st.keys{kInit}) = {};
end

% =====================================================================
% UI
% =====================================================================
delete(allchild(parent));
% Row 5 is the status line, on its OWN full-width row. It used to be the last cell of control row A,
% where it got whatever was left after twelve fixed-width controls — 320 px on a 1280-wide window for
% a string that needs about 1035. Two thirds of every detection result was simply cut off.
g = uigridlayout(parent,[6 1],'RowHeight',{32,30,30,30,32,'1x'},'Padding',[8 8 8 8],'RowSpacing',5);

% ---- control row A: data + detection ----
rA = uigridlayout(g,[1 13],'ColumnWidth', ...
    {34,140, 62,58, 52,140, 92,78, 74,72, 66,66, '1x'}, 'Padding',[0 0 0 0],'ColumnSpacing',5);   %#ok<*NASGU>
uilabel(rA,'Text','Cell','HorizontalAlignment','right');
% ItemsData is the cell INDEX: two cells can share a file name across folders, and looking the name
% back up would open the first of them whichever was chosen.
ddCell = uidropdown(rA,'Items',cellNames(),'ItemsData',1:numel(cellNames()),'ValueChangedFcn',@(s,e) onCellDrop(e));
% density is always built from TRACKED localizations (single-frame detections are excluded as noise)
uilabel(rA,'Text','frames/win','HorizontalAlignment','right');
eFpw = uispinner(rA,'Tag','framesPerWindow','Limits',[10 1e6],'Value',st.fpw,'Step',50,'ValueChangedFcn',@(s,e) onFpw(), ...
    'Tooltip','Window length in FRAMES → ceil(nFrames/this) windows; a tiny trailing remainder merges into the last.');
uilabel(rA,'Text','method','HorizontalAlignment','right');
% The first item is RELABELLED once the support is resolved — see refreshSupportLabels. A project
% can DECLARE an ER channel and have no ER files (an empty er_seg/), in which case supportKey is
% still 'er' and the null is scattered within a mask derived from the localizations. Deciding the
% label from supportKey alone gets that case exactly wrong, which is why it is decided later.
ddMeth = uidropdown(rA,'Tag','method','Items',{'ER Monte-Carlo','Local background','Relative','Peaks × visited ER'}, ...
    'ItemsData',{'ermc','local','relative','peaks'},'Value',st.method,'ValueChangedFcn',@(s,e) onMeth(), ...
    'Tooltip',['All four threshold the SAME smoothed density and differ only in what they compare ' ...
               'it against — the status line prints that number for whichever is selected. ' ...
               'PEAKS (the default): each local maximum at least k × the median density over the ' ...
               'VISITED support, where the molecules actually went; one site per maximum, 150 nm ' ...
               'apart at least. Calibrated on an advisor''s hand-picked sites. ' ...
               'MONTE-CARLO: the localizations re-scattered at random inside the support; the ' ...
               'threshold is the α quantile of the null''s peak densities. One number per window, ' ...
               'and the only option with a false-positive rate attached — but it needs a REAL ' ...
               'support segmentation, since a support derived from the same localizations makes the ' ...
               'null circular. LOCAL BACKGROUND: k × each pixel''s own σ=40 px neighbourhood, so a ' ...
               'faint site beside a bright one is judged on its own surroundings; no global ' ...
               'reference and no p-value. RELATIVE: a fraction of THIS window''s brightest pixel — ' ...
               'no background in it at all, so one bright site raises the bar for every other site ' ...
               'in the same window. Separately from all of these, enr× always divides by the median ' ...
               'density over the support.']);
% ONE control sets the cutoff for all three detectors, and it means something different in each.
% Labelled 'sens' it read as a Monte-Carlo knob, so on Relative — where it IS the threshold the
% picker reports a near-miss against — there appeared to be no way to move that threshold at all.
% sensLabels() names it for the method in force; see there for what each one does.
lblSens = uilabel(rA,'Tag','sensLabel','Text','cutoff α','HorizontalAlignment','right');
[sLim, sStep] = sensRange(st.method);
eSens = uispinner(rA,'Tag','sens','Limits',sLim,'Value',st.sens,'Step',sStep, ...
    'ValueChangedFcn',@(s,e) onSens());
sensLabels();                                % name it for the method in force, and fill its tooltip
uilabel(rA,'Text','contact µm','HorizontalAlignment','right');
eContact = uispinner(rA,'Tag','contactUm','Limits',[-1 2],'Value',st.contactUm,'Step',0.05,'ValueChangedFcn',@(s,e) reclassify(), ...
    'Tooltip','A site is mito-contact when nearby localizations'' median signed MITODIST ≤ this (µm).');
btnDetW = uibutton(rA,'Text','Detect win','ButtonPushedFcn',@(s,e) detectCur(), ...
    'Tooltip','Detect candidate sites in the CURRENT window (manual, on demand).');
btnDetA = uibutton(rA,'Text','Detect all','ButtonPushedFcn',@(s,e) detectAll());
uilabel(rA,'Text','');                       % spacer: the status line has its own row now

% ---- control row B: display + overlays + save ----
rB = uigridlayout(g,[1 16],'ColumnWidth', ...
    {80,70, 56,50, 40,50, 50,42,46, 40,150, 62, 34,52, '1x', 76}, 'Padding',[0 0 0 0],'ColumnSpacing',5);
btnAdd = uibutton(rB,'Text','＋ Add site','FontWeight','bold','BackgroundColor',[0.98 0.88 0.70],'FontColor',[0.55 0.32 0.05], ...
    'Tooltip','Manually add a contact site: click here to arm, then click the density map to drop a site.','ButtonPushedFcn',@(s,e) toggleAdd());
btnClr = uibutton(rB,'Text','Clear win','ButtonPushedFcn',@(s,e) clearWindow());
uilabel(rB,'Text','contrast','HorizontalAlignment','right');
eContrast = uispinner(rB,'Tag','contrast','Limits',[0.05 1],'Value',st.clip,'Step',0.05,'ValueChangedFcn',@(s,e) onContrast(), ...
    'Tooltip','Turbo saturates at contrast × per-window peak (lower = brighter faint structure). Also sets the colorbar top.');
uilabel(rB,'Text','map α','HorizontalAlignment','right');
eAlpha = uispinner(rB,'Limits',[0.1 1],'Value',st.alpha,'Step',0.1,'ValueChangedFcn',@(s,e) drawDetail(), ...
    'Tooltip','Density-map opacity — lower it (with ＋locs on) to see individual localizations.');
uilabel(rB,'Text','overlay','HorizontalAlignment','right');
% One checkbox per declared channel, generated — not two literals. The label and colour come from
% the channel, so a third one appears here the moment a project declares it.
chkChan = gobjects(1, numel(st.keys));
for kBox = 1:numel(st.keys)
    Fk = cs_channel_fields(st.chans(kBox));
    chkChan(kBox) = uicheckbox(rB,'Text',chanBoxLabel(Fk),'Value',false, ...
        'FontColor',min(chanColour(st.keys{kBox}, kBox)*0.85, 1), ...
        'ValueChangedFcn',@(s,e) drawDetail(), ...
        'Tooltip',sprintf(['%s segmentation contour at this window''s START frame ' ...
                           '(moving-organelle view).'], Fk.label));
end
uilabel(rB,'Text','scale','HorizontalAlignment','right');
ddScale = uidropdown(rB,'Items',{'density (a.u.)','locs / 30 nm bin','significance (p)'},'ItemsData',{'density','raw','sigp'}, ...
    'Value','density','ValueChangedFcn',@(s,e) onScale(), ...
    'Tooltip', ['Colorbar/display mode. density (a.u.) = σ-smoothed density + CSR null band + cutoff (what the detector uses). ' ...
                'locs / 30 nm bin = raw localization COUNT per bin (interpretable units). ' ...
                'significance (p) = recolour by per-pixel p vs the ER-MC null (needs ER-MC + a Detect).']);
chkLoc = uicheckbox(rB,'Text','＋locs','Value',false,'ValueChangedFcn',@(s,e) drawDetail(), ...
    'Tooltip',['Overlay this window''s localizations as points — the TRACKED ones, which is what ' ...
               'the density is built from. Point size and opacity scale with how many there are. ' ...
               'NOTE this is a different count from the two others on screen: explain spot counts ' ...
               'within contact µm of where you CLICKED, and a site''s "loc" column counts what is ' ...
               'inside its thresholded FOOTPRINT, which is usually smaller.']);
uilabel(rB,'Text','sims','HorizontalAlignment','right');
eSims = uispinner(rB,'Limits',[20 2000],'Value',st.MC,'Step',20, ...
    'Tooltip', ['ER-Monte-Carlo null runs. More runs = finer α resolution (the smallest resolvable α ≈ 1/sims) ' ...
                'and a steadier cutoff, but slower. Changing it re-runs the null on the next draw/Detect.'], ...
    'ValueChangedFcn',@(s,e) onSims());
uilabel(rB,'Text','');   % spacer ('1x')
btnSave = uibutton(rB,'Text','💾 Save','BackgroundColor',[0.18 0.45 0.70],'FontColor','w', ...
    'ButtonPushedFcn',@(s,e) doSave(),'Tooltip','Write per-window <cell>_CSsites.txt (Slice=window) + Density_<cell>_CSwindows.mat.');

% ---- control row C: windowing (overlap) + per-window count floor + window-length sweep ----
% TWELVE columns for ELEVEN children. uigridlayout given more children than cells GROWS a row
% instead of erroring, and every control in the strip is then drawn at half height with nothing on
% screen to say why. Keep the column count and the child count in step.
rC = uigridlayout(g,[1 12],'ColumnWidth',{84,56, 92,58, 80,54, 34,116, 150, 168, 200, '1x'}, ...
    'Padding',[0 0 0 0],'ColumnSpacing',5);
uilabel(rC,'Text','step frames','HorizontalAlignment','right');
eStep = uispinner(rC,'Tag','stepFrames','Limits',[0 1e6],'Value',st.step,'Step',50,'ValueChangedFcn',@(s,e) onStep(), ...
    'Tooltip',['Window START stride in frames. 0 (or ≥ frames/win) = non-overlapping windows. A SMALLER ' ...
               'step makes overlapping windows that track a moving contact site more smoothly (more panels, ' ...
               'up to the panel cap; overlapping windows are not statistically independent).']);
uilabel(rC,'Text','min locs/win','HorizontalAlignment','right');
eMinLocs = uispinner(rC,'Tag','minLocsPerWin','Limits',[0 1e7],'Value',st.minLocs,'Step',250,'ValueChangedFcn',@(s,e) onMinLocs(), ...
    'Tooltip','Per-window tracked-localization floor: a window with fewer localizations turns RED (⚠) — its density is under-powered for reliable peak detection.');
% --- the two settings the advisor's own density differs on -------------------------------------
% Verified against ContactSites_original/DensityVisualization.m and LocDensityFigIntUse.m, and
% confirmed bit-exact against a saved Density_<cell>.mat: 30 nm bins, imgaussfilt(counts,[2 2]),
% min-max to 0-255 through turbo, built from EVERY detection. Sites were then picked BY HAND in
% ImageJ (CSidentifier.ijm, multipoint tool) - there was no automatic detection at all.
uilabel(rC,'Text','smooth σ px','HorizontalAlignment','right');
eSig = uispinner(rC,'Tag','sigPx','Limits',[0.5 40],'Value',st.sig,'Step',1,'ValueChangedFcn',@(s,e) onSig(), ...
    'Tooltip',['Gaussian smoothing of the counts, in density pixels. THE DETECTOR USES THE SAME ' ...
               'NUMBER, so this is not only a display setting: it is the scale peaks are found at ' ...
               'and the scale the Monte-Carlo null is built at. 8 px (240 nm at a 30 nm bin) is ' ...
               'this tool''s default and is wider than a contact site. The advisor''s density used ' ...
               '2 px (60 nm) - finer than a site, picked by eye rather than by a detector.']);
uilabel(rC,'Text','locs','HorizontalAlignment','right');
ddSrc = uidropdown(rC,'Tag','densSrc','Items',{'tracked only','all detections'}, ...
    'ItemsData',{'tracked','all'},'Value',st.src,'ValueChangedFcn',@(s,e) onSrc(), ...
    'Tooltip',['Which localizations the density is built from. TRACKED ONLY uses the build''s ' ...
               'track matrix - what the advisor''s density code bins - so a build carrying a ' ...
               'minimum track length shows only the localizations that passed it. ALL DETECTIONS ' ...
               'uses every spot the detector found (allSpots), tracked or not.']);
btnAdvisor = uibutton(rC,'Text','↺ Advisor density','ButtonPushedFcn',@(s,e) onAdvisorPreset(), ...
    'Tooltip',['Set this cell up as the advisor''s DensityVisualization did: tracked ' ...
               'localizations, σ = 2 px (60 nm at a 30 nm bin), contrast 1.00, and ONE window ' ...
               'over the whole movie. Changes what you see and what Detect would find - it does ' ...
               'not touch sites already picked.']);
btnSweep = uibutton(rC,'Text','⇢ Sweep window length','ButtonPushedFcn',@(s,e) onSweep(), ...
    'Tooltip','Vary frames/window and plot the # of detected sites + median significance vs window length, to find the knee where results stabilize (uses the whole-movie ER support + a fast 80-run MC; ~15–30 s).');
lblSweep = uilabel(rC,'Text','','FontColor',[0.35 0.35 0.45]);

% ---- control row D: detection-quality gates + spot inspector (transparency) ----
% 7 columns for 7 children. This was [1 9] from when a density-CHANNEL label and dropdown sat here;
% removing those shifted every remaining control two columns left, so the explain checkbox landed in
% a 56 px slot (its own label did not fit, which is why it was awkward to hit) and the explanation
% text landed in a fixed 150 px one instead of the elastic column, cutting it off.
% NINE columns for NINE children. It was [1 7] with nine controls, so uigridlayout wrapped the last
% two onto a second row and split the 30 px between them — every control in the row squashed to half
% height, "explain spot" clipped, and "min locs/site" stretched across the elastic column because it
% had inherited the '1x'. Keep the counts equal: one column per child, and the elastic one last.
rD = uigridlayout(g,[1 9],'ColumnWidth',{88, 84,56, 74,52, 92,58, 118, '1x'}, ...
    'Padding',[0 0 0 0],'ColumnSpacing',5);
chkSplit = uicheckbox(rD,'Text','split peaks','Value',st.splitPeaks,'ValueChangedFcn',@(s,e) onSplit(), ...
    'Tooltip','Marker-controlled watershed: two touching real peaks become two sites instead of one blob centroid at the saddle. Re-run Detect to apply.');
uilabel(rD,'Text','min enrich ×','HorizontalAlignment','right');
eMinEnr = uispinner(rD,'Tag','minEnrich','Limits',[1 1e4],'Value',st.minEnrich,'Step',0.5,'ValueChangedFcn',@(s,e) onGate(), ...
    'Tooltip','Effect-size gate: keep a site only if its peak density is at least this multiple of the ER-median background. 1 = off. Re-run Detect to apply.');
uilabel(rD,'Text','min tracks','HorizontalAlignment','right');
eMinTrk = uispinner(rD,'Tag','minTracks','Limits',[1 1e4],'Value',st.minTracks,'Step',1,'ValueChangedFcn',@(s,e) onGate(), ...
    'Tooltip','Distinct-molecule gate: keep a site only if at least this many DISTINCT tracks contribute localizations to it — rejects a single parked molecule. 1 = off. Re-run Detect to apply.');
uilabel(rD,'Text','min locs/site','HorizontalAlignment','right');
eMinSLoc = uispinner(rD,'Tag','minSiteLocs','Limits',[0 1e6],'Value',st.minSiteLocs,'Step',5,'ValueChangedFcn',@(s,e) onGate(), ...
    'Tooltip',['Evidence gate: keep a site only if at least this many localizations fall inside its ' ...
               'footprint. 0 = off. DIFFERENT from "min locs/win", which is a per-WINDOW floor for ' ...
               'the low-count warning and gates nothing. Use with min tracks: localizations say how ' ...
               'much signal the site rests on, tracks say how many molecules it came from, and a ' ...
               'site can be rich in one and poor in the other.']);
% The density is always the tracked localization cloud. There used to be Confined and State-change
% channels here, driven by Tracks.confined / Tracks.stateChange. Those flags depend on a confinement
% criterion that is not currently part of the pipeline, so picking sites by diffusion STATE would
% have rested on a parameter nobody was setting. spt_confine_flags still implements it if the
% question comes back.
chkExplain = uicheckbox(rD,'Text','🔍 explain spot','Value',false, ...
    'Tooltip','When on, clicking the density map reports that location''s density, null percentile, enrichment, #tracks and p — even for non-detected spots (no site is added/selected).');
lblExplain = uilabel(rD,'Text','','FontColor',[0.30 0.30 0.45],'WordWrap','on');

% ---- main: [ thumbnails | detail+colorbar | site list ] ----
% ---- status line: full width, wraps rather than truncating ----
lbl = uilabel(g,'Text','','FontColor',[0.2 0.4 0.5],'WordWrap','on','VerticalAlignment','center');

mn = uigridlayout(g,[1 4],'ColumnWidth',{330,'1.0x','1.5x',290},'Padding',[0 0 0 0],'ColumnSpacing',8);
% ---- cell navigator: one row per cell, with whether its sites are saved ----
cpg = uigridlayout(mn,[2 1],'RowHeight',{20,'1x'},'Padding',[0 0 0 0],'RowSpacing',4);
lblCells = uilabel(cpg,'Text','Cells — click to open','FontWeight','bold');
tblCells = uitable(cpg,'Tag','cellTable','ColumnName',{'#','cell','saved','sites'}, ...
    'ColumnWidth',{30,172,70,40},'RowName',{},'SelectionType','row','Multiselect','off', ...
    'SelectionChangedFcn',@(s,e) onCellTable(e), ...
    'Tooltip',['Click a row to open that cell. saved: ✓ = the sites on disk are what you see; ' ...
               '● unsaved = you have picks that are not saved (they are kept while you look at other ' ...
               'cells — come back and 💾 Save); — = never saved. sites = how many. The cell ' ...
               'names drop the prefix and suffix every cell shares, and a name still too long is shortened ' ...
               'in the MIDDLE so both its start and its end stay readable. The open cell''s full ' ...
               'name is on the status line. Opening a saved cell switches frames/win to the value ' ...
               'its sites were picked with.']);
pnThumbs = uipanel(mn,'Title','Windows — click one to zoom','BorderType','line');
dc = uigridlayout(mn,[1 2],'ColumnWidth',{'1x',66},'Padding',[0 0 0 0],'ColumnSpacing',4);
axDet = uiaxes(dc); axDet.Tag='detailAxes'; axDet.Toolbar.Visible='on'; title(axDet,'window detail'); axDet.YDir='reverse';
spt_axes_policy(axDet);   % zoom+pan alongside the click; the hover data tip is the hazard
try, axDet.Toolbar = axtoolbar(axDet,{'zoomin','zoomout','restoreview'}); catch, end
axDet.ButtonDownFcn = @(s,e) onDetailClick(e);
axCbar = uiaxes(dc); axCbar.Toolbar.Visible='off'; spt_axes_policy(axCbar,'display'); axCbar.XTick=[];
rp = uigridlayout(mn,[3 1],'RowHeight',{20,'1x',30},'Padding',[0 0 0 0],'RowSpacing',4);
lblList = uilabel(rp,'Text','Sites in window','FontWeight','bold');
tblSites = uitable(rp,'ColumnName',{'#','mito','p','enr×','loc','trk','dw%','stab'}, ...
    'ColumnWidth',{40,46,52,44,42,34,44,'auto'},'RowName',{},'SelectionType','row', ...   % # mito p enr loc trk dw stab
    'SelectionChangedFcn',@(s,e) onTableSel(e), ...
    'Tooltip',['Per-site stats. p = significance (fraction of MC null peaks ≥ the site; smaller = stronger). ' ...
               'enr× = peak density / ER-median background. ' ...
               'loc = localizations INSIDE this site''s footprint — the thresholded blob for a detected ' ...
               'site, or the contact-µm disc for a ⁺-marked manual one. It is the count the gates ' ...
               '(min locs/site) test, and it is SMALLER than either of the other two counts on screen: ' ...
               '"explain spot" counts within contact µm of where you clicked, and ＋locs draws the ' ...
               'whole window. trk = distinct contributing tracks. ' ...
               'dw% = median % of each track''s localizations INSIDE the site (high = tracks dwell; low = just passing). ' ...
               'stab = split-half reproducibility (0–1). Click a row to overlay its tracks + highlight it.']);
btnRem = uibutton(rp,'Text','－ Remove selected','ButtonPushedFcn',@(s,e) removeSelected());

refreshCells();
% Test seam. The sites table shows the judgement columns, not coordinates, so nothing outside this
% file could otherwise ask WHERE a site was found - and "is the density coming from the source I
% chose?" is exactly a question about where. Nested handles, never @() st.something: an anonymous
% handle captures st BY VALUE at build time and would hand back the empty startup state forever.
parent.UserData = struct('sitesNow',@sitesNow, 'stateNow',@stateNow, 'densNow',@densNow);
onCell();

% =====================================================================
% Nested functions
% =====================================================================
    function P = sitesNow()
        % The current window's sites as [x_um y_um], whatever the table happens to display.
        P = zeros(0,2);
        if isempty(st.sites) || st.cw < 1 || st.cw > numel(st.sites), return, end
        S = st.sites{st.cw};
        if isempty(S), return, end
        P = [S(:,SC.x), S(:,SC.y)] * st.SF;
    end
    function s2 = stateNow()
        s2 = struct('src',st.src, 'sig',st.sig, 'clip',st.clip, 'nW',st.nW, ...
                    'SF',st.SF, 'grid',st.grid, 'nLoc',numel(st.aX), 'fpw',st.fpw);
    end
    function D = densNow()
        D = windowDensity(st.cw);
    end
    function nm = cellNames()
        nm = arrayfun(@(t) char(t.file), st.Tracks, 'uni', 0);
        if isempty(nm), nm = {'(no cells)'}; end
    end
    function applyCellCalib(ci)
        % Take THIS cell's field of view and density bin size, falling back to the project values for
        % a build made before per-cell calibration existed. The grid and the micron-per-pixel scale
        % both follow, so a cell recorded on a different camera is binned at its own scale instead of
        % the project's. Mixing them silently mis-scales every site coordinate, area and enrichment —
        % the density map is written per cell, so reading it back with the project FOV is simply wrong.
        st.FOV = st.FOVproj; st.binNm = st.binProj;
        if ci>=1 && ci<=numel(st.Tracks) && isfield(st.Tracks,'calib')
            c = st.Tracks(ci).calib;
            if isstruct(c)
                if isfield(c,'fovUm')  && isscalar(c.fovUm)  && isfinite(c.fovUm)  && c.fovUm>0,  st.FOV   = c.fovUm;  end
                % binNm (the density bin) first; precNm is the fallback for builds made before
                % the two were separated, where one number served both.
                if isfield(c,'precNm') && isscalar(c.precNm) && isfinite(c.precNm) && c.precNm>0, st.binNm = c.precNm; end
                if isfield(c,'binNm')  && isscalar(c.binNm)  && isfinite(c.binNm)  && c.binNm>0,  st.binNm = c.binNm;  end
            end
        end
        if ~isempty(st.gridOpt), st.grid = st.gridOpt; else, st.grid = pickGrid(ci); end
        st.SF = st.FOV / st.grid;
    end

    function gsz = pickGrid(ci)
        gsz = ceil(st.FOV/(st.binNm/1000));
        % The saved density map is authoritative when there is one FOR THIS CELL — its row count is
        % what SF was computed against when it was written. Taking whichever file happened to be
        % first would import another cell's grid, which is exactly the mis-scaling this guards.
        f = '';
        if nargin>=1 && ci>=1 && ci<=numel(st.Tracks)
            b = char(st.Tracks(ci).file);
            c = fullfile(anaDir,'Densities',[b '_rho.tif']);
            if isfile(c), f = c; end
        end
        if isempty(f)
            D = dir(fullfile(anaDir,'Densities','*_rho.tif'));
            if ~isempty(D) && numel(D)==1, f = fullfile(D(1).folder, D(1).name); end   % unambiguous only
        end
        if ~isempty(f), try, info = imfinfo(f); gsz = info(1).Height; catch, end, end
    end

    function onCell()
        stashCurrent();              % the cell being left, on the layout it is on
        st.ci = ddCell.Value; if isempty(st.ci) || ~isnumeric(st.ci), st.ci = 1; end
        syncCellTable();
        applyCellCalib(st.ci);      % BEFORE anything reads st.SF: this cell may be a different camera
        st.wnull = {};              % the null is per grid/scale, so a scale change invalidates it
        T = st.Tracks(st.ci);
        % The density source is a SETTING, not a constant. It was pinned to the tracked matrix, which
        % silently excluded every detection the tracker did not keep - on a build carrying a minimum
        % track length that is most of them, and the map then differs from the advisor's by far more
        % than any display setting could explain.
        [st.aX, st.aY, st.aF, st.aMD, st.haveMD, st.aT] = cellLocs(T, strcmp(st.src,'tracked'));
        st.nDet = numel(st.aX);                                          % what the density is built from
        % Tracks the caller BLANKED (hand-rejected on the QC tab: frames kept, positions NaN). Counted
        % so the status line can say they are out, rather than leaving "is my density filtered?" to trust.
        st.nBlank = 0;
        if isfield(T,'matrix') && size(T.matrix,3) >= 3
            st.nBlank = nnz(all(~isfinite(T.matrix(:,:,2)),1) & any(isfinite(T.matrix(:,:,1)),1));
        end
        st.nAll = st.nDet;                                              % total detections (full cloud) — for the total-vs-tracked readout
        if isstruct(T.allSpots) && isfield(T.allSpots,'X') && ~isempty(T.allSpots.X)
            st.nAll = nnz(isfinite(double(T.allSpots.X(:))) & isfinite(double(T.allSpots.Y(:))));
        end
        % Resolve this cell's seg stacks (for per-window start-frame masks) + the whole-movie support
        % MIP fallback. The resolver may answer with a keyed container (ov.seg.<key>, what spt_match
        % returns now) or with the flat ov.er / ov.mito it always did — both are accepted, so a
        % caller that has not been updated keeps working.
        for kRes = 1:numel(st.keys)
            st.segPath.(st.keys{kRes}) = ''; st.segNfr.(st.keys{kRes}) = 0;
        end
        st.erMip=[];
        if ~isempty(st.segResolver)
            try, ov = st.segResolver(char(T.file)); catch, ov=[]; end
            if isstruct(ov)
                for kRes = 1:numel(st.keys)
                    key = st.keys{kRes};
                    p = '';
                    if isfield(ov,'seg') && isstruct(ov.seg) && isfield(ov.seg,key), p = ov.seg.(key); end
                    if isempty(p) && isfield(ov,key), p = ov.(key); end     % flat legacy spelling
                    if ~isempty(p) && isfile(p)
                        st.segPath.(key) = p;
                        try st.segNfr.(key) = numel(imfinfo(p)); catch, st.segNfr.(key) = 0; end
                    end
                end
            end
        end
        st.erMip = erMipMask(char(T.file));     % whole-movie ER support fallback
        % On auto, frames/window follows THIS cell's movie so the spinner reads its real length
        % instead of a sentinel, and the layout is the one window his analysis used. Editing the
        % spinner (or opening a cell with saved sites) takes it off auto and is never overridden.
        if st.fpwAuto
            nFr = max(st.aF); if ~isfinite(nFr) || nFr < 1, nFr = 1; end
            st.fpw = min(max(round(nFr)+1, 10), 1e6);
            if ~isempty(eFpw) && isgraphics(eFpw), eFpw.Value = st.fpw; end
        end
        adoptSavedLayout();                     % a saved cell opens on the layout its sites were picked on
        buildWindows();                         % -> selectWindow -> drawDetail sets the full total/tracked/window readout
    end

    function [X,Y,F,MD,have,TID] = cellLocs(T, useTracked)
        % NB: this used to also return per-localization confined/state-change flags in locals named
        % CONF and SC — and SC SHADOWED the sites-table column-index struct of the same name that the
        % rest of this file uses. The flags are gone with the diffusion-state channels; the shadow
        % went with them.
        have=false; MD=[]; TID=[];
        % isfield FIRST: a TrackStruct written before allSpots existed, or one sliced by hand, has no
        % such field at all, and reading it errors out of the whole picker rather than falling back
        % to the tracked matrix — which is the branch that would have worked.
        haveCloud = isfield(T,'allSpots') && isstruct(T.allSpots) && ...
                    isfield(T.allSpots,'X') && ~isempty(T.allSpots.X);
        if ~useTracked && haveCloud
            X=double(T.allSpots.X(:)); Y=double(T.allSpots.Y(:)); F=double(T.allSpots.FRAME(:));
            TID=(1:numel(X))';                                   % cloud: each detection its own "track"
            [MD, have] = cs_channel_dist(T, 'mito', 'cloud');
        else
            M=T.matrix; [nF,nT,~]=size(M); X=reshape(M(:,:,2),[],1); Y=reshape(M(:,:,3),[],1); F=reshape(M(:,:,1),[],1);
            TID=reshape(repmat(1:nT,nF,1),[],1);                 % track id = matrix column of each localization
            [MD, have] = cs_channel_dist(T, 'mito', 'tracked');
        end
        % MD comes back NaN-filled and full length whether or not the channel exists, so it filters
        % with the same mask as X/Y and needs no have-guard here.
        ok=isfinite(X)&isfinite(Y); X=X(ok); Y=Y(ok); F=F(ok); TID=TID(ok); MD=MD(ok);
    end

    function m = erMipMask(base)
        % Whole-movie support: the ER MIP when there is one (the fallback for a window with no
        % start-frame ER mask). When the project has NO support channel AT ALL, derive the support
        % from the localizations instead of returning the whole frame — over the whole frame the
        % background median is taken mostly over empty coverslip, collapses to the eps guard in
        % cs_detect, and enrichment inflates without bound. See cs_support_mask.
        st.supportWhy = '';
        m = [];
        if isempty(st.supportKey)
            supPath = '';
        else
            supPath = st.segPath.(st.supportKey);
            % MIP name from the support channel's own pattern, not the '_er_mip.tif' literal.
            Fs = cs_channel_fields(st.chans(strcmp(st.keys, st.supportKey)));
            prefix = regexprep(base,'_spt\d+$','','ignorecase');
            p = fullfile(st.mipDir, strrep(Fs.mip, '{prefix}', prefix));
            if isfile(p)
                try, e=double(imread(p)); if ndims(e)==3, e=mean(e,3); end
                    m = imresize(e,[st.grid st.grid],'bilinear') > 0.05*max(e(:)); catch, m=[]; end
            end
        end
        if ~isempty(m) && any(m(:)), return; end
        if ~isempty(supPath)
            % A support channel EXISTS, this cell just has no MIP. Unchanged behaviour on purpose:
            % switching method for one cell of a with-ER project would make its enrichment
            % incomparable to the rest, which is a decision, not a fallback.
            m = true(st.grid, st.grid); return
        end
        f0 = min(st.aF); f1 = max(st.aF);
        if isempty(f0) || ~isfinite(f0), m = true(st.grid, st.grid); return; end
        rc = cs_window_density(st.aX, st.aY, st.aF, f0, f1, st.SF, st.grid, st.grid, st.sig);
        [m, si] = cs_support_mask(rc);
        st.supportWhy = si.why;
        refreshSupportLabels();      % the overlay and the method must stop saying "ER"
    end

    function refreshSupportLabels()
        % Say what the support IS. A project with an empty er_seg/ still declares the channel, so
        % the box read "ER" and the method read "ER Monte-Carlo" while the mask being drawn and
        % scattered in was derived from the localizations. Nothing about the analysis is wrong —
        % cs_support_mask is the right fallback — but the labels claimed a segmentation that does
        % not exist, and the green contour on the map looked like ER.
        if isempty(st.supportWhy), return; end                 % a real support channel is in use

        % The default is LOCAL BACKGROUND on every project now, so there is no longer a method to
        % switch away from here. What is still worth saying is the opposite case: the user has
        % CHOSEN the Monte-Carlo on a project whose support is derived from the same localizations
        % the null would be judging, which makes the null close to circular and its p-values
        % optimistic. The choice stands — a weak null is not a meaningless one — but it is not left
        % silent, and it is said whenever a cell is loaded with that method selected.
        if strcmp(st.method,'ermc') && ~isempty(lbl) && isgraphics(lbl)
            set(lbl,'Text',['⚠ Monte-Carlo selected on a project with NO support segmentation. The ' ...
                'null scatters localizations inside the support, and here the support is DERIVED ' ...
                'from the same localizations it would be judging — so its p-values are optimistic. ' ...
                'Local background does not depend on the support''s shape.']);
        end
        if ~isempty(ddMeth) && isgraphics(ddMeth) && ~strcmp(ddMeth.Items{1},'Support Monte-Carlo')
            v = ddMeth.Value;
            ddMeth.Items = [{'Support Monte-Carlo'}, ddMeth.Items(2:end)];
            ddMeth.Value = v;
            ddMeth.Tooltip = ['This project has NO support segmentation, so "Support Monte-Carlo" ' ...
                'would scatter its null inside a mask derived from the same localizations it is ' ...
                'judging — close to circular, and it understates enrichment. Peaks (the default) ' ...
                'and Local background do not depend on the support''s shape: Peaks divides by the ' ...
                'median over the pixels the molecules visited, Local by each pixel''s own ' ...
                'neighbourhood. Relative thresholds on a fraction of the window''s brightest peak.'];
        end
        kS = find(strcmp(st.keys, st.supportKey), 1);
        if ~isempty(kS) && numel(chkChan) >= kS && isgraphics(chkChan(kS)) ...
                && ~strcmp(char(chkChan(kS).Text),'support*')
            % Unticked and DISABLED, not merely renamed: there is no segmentation to outline, and a
            % tickable box invites drawing one. Disabled rather than removed so the answer to
            % "where did ER go?" is on the control itself.
            chkChan(kS).Text = 'support*';
            chkChan(kS).Value = false;
            chkChan(kS).Enable = 'off';
            chkChan(kS).Tooltip = ['No support segmentation in this project, so there is no outline ' ...
                'to draw. A support mask IS still derived from the localization occupancy and used ' ...
                'as the detection domain and the background denominator — see the status line for ' ...
                'its coverage — but it is not ER and is not shown as though it were.'];
        end
    end

    function m = segMaskAt(segPath, nfr, frame0)
        % binary organelle mask at a 0-based frame, resized to the density grid. Channel-agnostic —
        % the SAME reader serves the ER support mask and the mito contour; the label/clamp/resize
        % rules (and the per-page-label caveat) now live in cs_channel_mask.
        if st.maskK > 1
            m = cs_channel_mask(segPath, nfr, frame0, st.grid, 'PageOf', @(f0) ceil((f0 + 1) / st.maskK));
        else
            m = cs_channel_mask(segPath, nfr, frame0, st.grid);
        end
    end

    function m = werMask(w)
        % The SUPPORT mask for a window: the support channel's seg at the window START frame,
        % falling back to the whole-movie MIP (or, with no support channel at all, to the mask
        % derived from the localizations — see erMipMask). Total by construction: a detection domain
        % and a background denominator may never be empty.
        if isempty(st.supportKey), m = st.erMip; return; end
        m = chanMask(st.supportKey, w);
        if isempty(m) || ~any(m(:)), m = st.erMip; st.wmask.(st.supportKey){w} = m; end
    end

    function m = chanMask(key, w)
        % Per-window mask for ANY channel, cached per (channel, window). [] means "not imaged" —
        % which for a proximity contour means "do not draw", and only the SUPPORT role applies a
        % fallback (in werMask above). Keeping the cache here rather than inside cs_channel_mask is
        % deliberate: it is keyed by window index only and would go stale on a grid change, which
        % buildWindows already guards by rerunning after applyCellCalib.
        c = st.wmask.(key);
        if numel(c) >= w && ~isempty(c{w}), m = c{w}; return; end
        m = segMaskAt(st.segPath.(key), st.segNfr.(key), st.win(w,1));
        st.wmask.(key){w} = m;
    end

    function buildWindows()
        stashCurrent();          % BEFORE st.win changes: the picks belong to the layout they were made on
        n=st.fpw; f1max=max(st.aF); if ~isfinite(f1max), f1max=0; end
        T=f1max+1;                                            % total frames (0-based span → count)
        step=st.step; if ~(step>0), step=n; end; step=min(step,n);
        if step>=n                                            % non-overlapping: absorb trailing remainder (legacy)
            nW=max(1, floor(T/n)); edges=(0:nW)*n; edges(end)=T;
            st.win=[edges(1:end-1)', edges(2:end)'-1];
        else                                                  % sliding / overlapping windows of length n, stride step
            starts=(0:step:max(0,T-n))'; if isempty(starts), starts=0; end
            W=[starts, min(starts+n,T)-1];
            if W(end,2) < T-1, W=[W; max(0,T-n), T-1]; end     % make sure the movie tail is covered
            st.win=W;
        end
        st.nW=size(st.win,1);
        % The panel cap bounds the UI, but truncating here THROWS AWAY THE END OF THE MOVIE — including
        % the tail-coverage window deliberately appended just above. It used to do so silently, so a
        % short frames/win setting quietly analysed only the first stretch of the cell and every count,
        % enrichment and dwell number downstream was computed over that stretch alone. The cap stays
        % (drawing hundreds of thumbnails is not usable, and coarsening the windows would change the
        % per-window statistics the user asked for), but what it costs is now recorded and reported.
        st.nWwanted = st.nW; st.dropFrom = NaN;
        if st.nW>st.MAXPANELS
            st.dropFrom = st.win(st.MAXPANELS,2)+1;            % first frame no longer covered
            st.win=st.win(1:st.MAXPANELS,:); st.nW=st.MAXPANELS;
            warning('cs_window_picker:windowsTruncated', ...
                ['%d windows needed but only %d panels are available: frames %d-%d (%.0f%% of the movie) ' ...
                 'are NOT analysed. Raise frames/win (or step) so the movie fits in %d windows.'], ...
                st.nWwanted, st.MAXPANELS, st.dropFrom, T-1, 100*(T-st.dropFrom)/max(T,1), st.MAXPANELS);
        end
        st.winFpw = st.fpw; st.winStep = st.step;
        st.sites=repmat({zeros(0,NCOL)},1,st.nW);
        st.wrc=cell(1,st.nW); st.wdens=cell(1,st.nW); st.wnull=cell(1,st.nW);
        for kq = 1:numel(st.keys), st.wmask.(st.keys{kq}) = cell(1,st.nW); end   % one cache per channel
        st.cw=1; st.selList=[];
        st.sitesCell = curBase();
        rn = restoreSites();
        if isempty(rn), st.restoreNote = st.layoutNote; elseif isempty(st.layoutNote), st.restoreNote = rn;
        else, st.restoreNote = [st.layoutNote '  ·  ' rn]; end
        st.layoutNote = '';
        buildThumbs(); selectWindow(1);
        if ~isempty(st.restoreNote), set(lbl,'Text',[st.restoreNote '  ·  ' char(lbl.Text)]); end
    end

    % ---- per-cell site memory (see st.stash / st.savedInfo) ----
    function b = curBase()
        [~, b] = fileparts(char(st.Tracks(st.ci).file));
    end

    function stashCurrent()
        % Keep the picks on screen if they differ from what is saved; forget them if they match.
        if isempty(st.sitesCell) || ~isfield(st,'win') || isempty(st.win) || isempty(st.sites), return; end
        if sitesDirty(st.sitesCell, st.sites, st.win)
            st.stash(st.sitesCell) = struct('win', st.win, 'sites', {st.sites}, 'fpw', st.winFpw, 'step', st.winStep);
        elseif isKey(st.stash, st.sitesCell)
            remove(st.stash, st.sitesCell);
        end
    end

    function adoptSavedLayout()
        % A saved cell's own layout wins over the auto default: its sites were picked on it.

        % Open a cell on the frames/win and step its picks were made with: your unsaved picks' layout
        % first, else the saved sites'. Otherwise every saved cell opened blank until the right
        % frames/win was typed back in by hand. A cell with neither keeps whatever is set now.
        st.layoutNote = '';
        base = curBase(); fpw = NaN; stp = NaN; what = '';
        if isKey(st.stash, base)
            S = st.stash(base); fpw = S.fpw; stp = S.step; what = 'your unsaved picks';
        elseif savedN(base) > 0
            I = savedFor(base); fpw = I.fpw; stp = I.step; what = 'the saved sites';
        end
        if ~isfinite(fpw), return; end
        if ~isfinite(stp), stp = st.step; end
        st.fpwAuto = false;                 % this cell's layout is chosen, not inferred
        if fpw == st.fpw && stp == st.step, return; end
        st.fpw = fpw; st.step = stp;
        try, eFpw.Value = fpw; catch, end
        try, eStep.Value = stp; catch, end
        st.layoutNote = sprintf('frames/win set to %d (step %d) to match %s', fpw, stp, what);
    end

    function note = restoreSites()
        % What to show for the cell just opened, in order: your unsaved picks (same layout), the saved
        % sites (same layout), nothing. A layout mismatch is SAID rather than silently shown as empty.
        note = ''; base = curBase();
        if isKey(st.stash, base)
            S = st.stash(base);
            if isequal(S.win, st.win)
                st.sites = S.sites;
                note = sprintf('● %d UNSAVED site(s) restored for this cell — 💾 Save to keep them', nSitesIn(S.sites));
                return
            end
            note = sprintf(['● this cell has %d UNSAVED site(s) picked with a different frames/win (%d windows) ' ...
                            '— set it back to see them'], nSitesIn(S.sites), size(S.win,1));
        end
        I = savedFor(base);
        if I.n == 0, return; end
        if isequal(I.win, st.win)
            for w = 1:st.nW, st.sites{w} = I.P(I.w == w, :); end
            if isempty(note), note = sprintf('✓ loaded %d saved site(s)', I.n); end
        elseif isempty(I.win)
            note = sprintf(['%s%d saved site(s) on disk, but their window layout was not saved with them, ' ...
                            'so they are not shown'], sepIf(note), I.n);
        else
            note = sprintf(['%s%d saved site(s) were picked with %d frames/win (%d windows) — set frames/win ' ...
                            'to %d to load them'], sepIf(note), I.n, I.fpw, size(I.win,1), I.fpw);
        end
    end
    function s = sepIf(t), if isempty(t), s = ''; else, s = [t '  ·  ']; end, end
    function n = nSitesIn(C), n = sum(cellfun(@(x) size(x,1), C)); end

    function I = savedFor(base)
        % The sites on disk for a cell, cached. Positions and window from _CSsites.txt (the file the
        % mapper reads, so it decides what "saved" means); every other column from _CSsites_stats.csv
        % when it describes the same sites; the window layout from Density_<cell>_CSwindows.mat.
        if isKey(st.savedInfo, base), I = st.savedInfo(base); return; end
        I = struct('n',0,'P',zeros(0,NCOL),'w',zeros(0,1),'win',[],'fpw',NaN,'step',NaN);
        txt = fullfile(anaDir,'csIDs',[base '_CSsites.txt']);
        if isfile(txt)
            try
                R = cs_read_sites(txt);
                n = numel(R.Xpx); P = nan(n, NCOL);
                P(:,SC.x) = R.Xpx; P(:,SC.y) = R.Ypx; P(:,SC.manual) = 0;
                P(:,SC.flag) = 2 - double(R.mito(:));             % 1 = mito, 2 = not (cs_mito_from_dist)
                sf = fullfile(anaDir,'csIDs',[base '_CSsites_stats.csv']);
                if isfile(sf)
                    M = readmatrix(sf, 'NumHeaderLines', 1);
                    if size(M,1) == n && size(M,2) >= 14 && all(round(M(:,2)) == R.w(:)) ...
                            && max(abs(M(:,3)-R.Xpx(:))) < 1e-2 && max(abs(M(:,4)-R.Ypx(:))) < 1e-2
                        P(:,[SC.flag SC.manual SC.peak SC.pval SC.enr SC.nloc SC.ntrk SC.stab SC.dwell SC.area]) = ...
                            M(:,[5 6 7 8 9 10 11 12 13 14]);
                    end
                end
                I.n = n; I.P = P; I.w = R.w(:);
            catch
            end
            wf = cs_ana_path(anaDir, 'find', ['Density_' base '_CSwindows.mat']);
            if ~isempty(wf)
                try
                    W = load(wf);
                    if isfield(W,'windows') && isfield(W.windows,'ranges'), I.win = double(W.windows.ranges); end
                    if isfield(W,'windows') && isfield(W.windows,'framesPerWindow'), I.fpw = W.windows.framesPerWindow; end
                catch
                end
            end
            % The step is in the provenance stamp, not the windows file.
            pj = fullfile(anaDir,'csIDs',[base '_CSsites_provenance.json']);
            if isfile(pj)
                try, pv = jsondecode(fileread(pj)); if isfield(pv,'stepFrames'), I.step = double(pv.stepFrames); end, catch, end
            end
        end
        st.savedInfo(base) = I;
        st.savedCount(base) = I.n;
    end

    function n = savedN(base)
        % How many sites are on disk — all the cell table needs, so it does not parse every saved
        % file to draw itself. The full read (savedFor) happens when a cell is opened.
        if isKey(st.savedInfo, base), I = st.savedInfo(base); n = I.n; return; end
        if isKey(st.savedCount, base), n = st.savedCount(base); return; end
        n = 0;
        txt = fullfile(anaDir,'csIDs',[base '_CSsites.txt']);
        if isfile(txt)
            try
                L = strsplit(strtrim(fileread(txt)), newline);
                n = max(0, numel(L) - 1);                      % minus the header
            catch
            end
        end
        st.savedCount(base) = n;
    end

    function tf = sitesDirty(base, sites, win)
        % Do the picks on screen differ from the saved ones? Compared on what the saved file holds:
        % window, position (to its 3 decimals) and the mito flag.
        live = zeros(0,4);
        for w = 1:numel(sites)
            P = sites{w};
            if ~isempty(P), live = [live; repmat(w,size(P,1),1) P(:,[SC.x SC.y SC.flag])]; end %#ok<AGROW>
        end
        if isempty(live)
            % Nothing on screen. That is unsaved work only if saved sites exist ON THIS LAYOUT — you
            % removed them. On another layout the saved sites simply cannot be shown here, which is
            % not a change; calling it "unsaved" sent people looking for picks they never made.
            if savedN(base) == 0, tf = false; return; end
            I = savedFor(base);
            tf = isequal(I.win, win);
            return
        end
        I = savedFor(base);
        if I.n == 0, tf = true; return; end
        if ~isequal(I.win, win) || size(live,1) ~= I.n, tf = true; return; end
        disk = [I.w I.P(:,[SC.x SC.y SC.flag])];
        a = sortrows([live(:,1) round(live(:,2:3)*1000) live(:,4)]);
        b = sortrows([disk(:,1) round(disk(:,2:3)*1000) disk(:,4)]);
        tf = ~(isequal(a(:,[1 4]), b(:,[1 4])) && max(abs(a(:,2:3)-b(:,2:3)),[],'all') <= 1);
    end

    % ---- the cell table ----
    function nm = shortNames()
        % Drop the prefix and suffix every cell shares, so a 250 px column shows the part that differs.
        nm = cellNames();
        if numel(nm) < 2, nm = elideMid(nm); return; end
        pre = nm{1}; suf = nm{1};
        for q = 2:numel(nm)
            a = nm{q};
            k = 0; while k < min(numel(pre),numel(a)) && pre(k+1) == a(k+1), k = k+1; end, pre = pre(1:k);
            k = 0; while k < min(numel(suf),numel(a)) && suf(end-k) == a(end-k), k = k+1; end, suf = suf(end-k+1:end);
        end
        for q = 1:numel(nm)
            t = nm{q}(numel(pre)+1:end-numel(suf));
            if isempty(t), t = nm{q}; end
            nm{q} = t;
        end
        nm = elideMid(nm);
    end
    function nm = elideMid(nm)
        % A name that still does not fit loses its MIDDLE: the start usually carries the condition and
        % the end the plate and cell number, and cutting the end made rows read the same.
        budget = 24;
        for q = 1:numel(nm)
            if numel(nm{q}) > budget
                nm{q} = [nm{q}(1:11) '…' nm{q}(end-11:end)];
            end
        end
    end

    function refreshCells()
        n = numel(st.Tracks); D = cell(n,4); nm = shortNames();
        for q = 1:n
            D(q,:) = cellRow(q, nm{q});
        end
        tblCells.Data = D;
        styleCells();
        syncCellTable();
    end

    function refreshCellRow(q)
        if isempty(tblCells) || ~isgraphics(tblCells) || q < 1 || q > size(tblCells.Data,1), return; end
        D = tblCells.Data; D(q,:) = cellRow(q, D{q,2}); tblCells.Data = D;
        styleCells();
        syncCellTable();
    end

    function r = cellRow(q, name)
        [~, base] = fileparts(char(st.Tracks(q).file));
        nSaved = savedN(base);
        if q == st.ci && strcmp(st.sitesCell, base) && isfield(st,'win') && ~isempty(st.win)
            dirty = sitesDirty(base, st.sites, st.win); nNow = nSitesIn(st.sites);
        else
            dirty = isKey(st.stash, base); nNow = NaN;
            if dirty, Sx = st.stash(base); nNow = nSitesIn(Sx.sites); end
        end
        if dirty,          sv = '● unsaved'; ns = nNow;
        elseif nSaved > 0, sv = '✓';          ns = nSaved;
        else,            sv = '—';          ns = NaN;
        end
        nsTxt = ''; if isfinite(ns), nsTxt = sprintf('%d', ns); end
        r = {sprintf('%d', q), name, sv, nsTxt};
    end

    function styleCells()
        try
            removeStyle(tblCells);
            D = tblCells.Data; if isempty(D), return; end
            un = find(strcmp(D(:,3), '● unsaved'));
            ok = find(strcmp(D(:,3), '✓'));
            if ~isempty(ok), addStyle(tblCells, uistyle('FontColor',[0.10 0.50 0.20]), 'row', ok); end
            if ~isempty(un), addStyle(tblCells, uistyle('FontColor',[0.80 0.40 0.00],'FontWeight','bold'), 'row', un); end
        catch
        end
    end

    function syncCellTable()
        if isempty(tblCells) || ~isgraphics(tblCells), return; end
        try, tblCells.Selection = st.ci; catch, end
        try, scroll(tblCells, 'row', st.ci); catch, end
        lblCells.Text = sprintf('Cells (%d) — %d saved · click to open', numel(st.Tracks), nSavedCells());
    end

    function n = nSavedCells()
        n = 0;
        if isempty(tblCells) || ~isgraphics(tblCells) || isempty(tblCells.Data), return; end
        n = nnz(strcmp(tblCells.Data(:,3), '✓'));
    end

    function onCellDrop(e)
        prev = st.ci; try, prev = e.PreviousValue; catch, end
        onCell();
        if ~isequal(prev, st.ci), refreshCellRow(prev); end
    end

    function onCellTable(e)
        try, r = e.Selection(1); catch, return; end
        if isempty(r) || r < 1 || r > numel(st.Tracks) || r == st.ci, return; end
        prev = st.ci;
        ddCell.Value = r;
        onCell();
        refreshCellRow(prev);        % the cell just left: saved, or now stashed as unsaved
    end

    function rc = windowRaw(w)
        if numel(st.wrc)>=w && ~isempty(st.wrc{w}), rc=st.wrc{w}; return; end
        m = densMask();                                  % density channel: tracked | confined | state-change
        rc = cs_window_density(st.aX(m), st.aY(m), st.aF(m), st.win(w,1), st.win(w,2), st.SF, st.grid, st.grid, st.sig);
        st.wrc{w}=rc;
    end
    function D = windowDensity(w)
        if numel(st.wdens)>=w && ~isempty(st.wdens{w}), D=st.wdens{w}; return; end
        D = imgaussfilt(windowRaw(w), st.sig); st.wdens{w}=D;
    end
    function [Dthr, nullMax] = windowNull(w)
        % cache nullMax (fixed per window/mask/M) + recompute Dthr live from the current sens (alpha)
        if numel(st.wnull)<w || isempty(st.wnull{w})
            [~, nm] = cs_mc_threshold(windowRaw(w), werMask(w), st.sig, max(min(st.sens,1),1e-4), st.MC);
            st.wnull{w} = nm;
        end
        nullMax = st.wnull{w};
        Dthr = cs_quantile_(nullMax, 1 - max(min(st.sens,1),1e-4));
    end

    % ---- thumbnails ----
    function buildThumbs()
        delete(allchild(pnThumbs));
        nc=min(st.nW, ceil(sqrt(st.nW))); if nc<1, nc=1; end; nr=ceil(st.nW/nc);
        tg2=uigridlayout(pnThumbs,[nr nc],'Padding',[4 4 4 4],'RowSpacing',3,'ColumnSpacing',3);
        st.thumbAx=gobjects(1,st.nW);
        for w=1:st.nW
            ax=uiaxes(tg2); ax.Toolbar.Visible='off'; spt_axes_policy(ax); ax.YDir='reverse';
            ax.XTick=[]; ax.YTick=[]; ax.ButtonDownFcn=@(s,e) selectWindow(w);
            st.thumbAx(w)=ax; drawThumb(w);
        end
    end
    function drawThumb(w)
        ax=st.thumbAx(w); if ~isgraphics(ax), return; end
        cla(ax); image('Parent',ax,'CData',densRGB(windowDensity(w),st.clip),'HitTest','off');
        set(ax,'YDir','reverse'); axis(ax,'image'); xlim(ax,[1 st.grid]); ylim(ax,[1 st.grid]);
        P=st.sites{w};
        if ~isempty(P), hold(ax,'on'); scatter(ax,P(:,1),P(:,2),8,flagCol(P(:,3)),'filled','HitTest','off'); hold(ax,'off'); end
        sel=(w==st.cw); nl=winLocCount(w); low=nl<st.minLocs;
        tc=tern(sel,[0.1 0.35 0.75],[0.25 0.25 0.25]); if low, tc=[0.85 0.12 0.12]; end   % under the floor → red ⚠
        title(ax,sprintf('w%d · %d loc%s · %d site',w,nl,tern(low,' ⚠',''),size(P,1)),'FontSize',8, ...
            'Color',tc,'FontWeight',tern(sel||low,'bold','normal'));
        ec=tern(sel,[0.1 0.35 0.75],[0.6 0.6 0.6]); if low, ec=[0.85 0.12 0.12]; end
        ax.XColor=ec; ax.YColor=ec; ax.LineWidth=tern(sel,2,tern(low,1.4,0.5)); box(ax,'on');
    end

    function selectWindow(w)
        prev=st.cw; st.cw=w;
        if prev>=1 && prev<=st.nW && isgraphics(st.thumbAx(prev)), drawThumb(prev); end
        if isgraphics(st.thumbAx(w)), drawThumb(w); end
        drawDetail(); refreshList();
    end

    % ---- detail view ----
    function drawDetail()
      try
        w=st.cw; cla(axDet); D=windowDensity(w); erm=werMask(w);
        if strcmp(st.scaleMode,'sigp') && strcmp(st.method,'ermc') && numel(st.wnull)>=w && ~isempty(st.wnull{w})
            image('Parent',axDet,'CData',sigRGB(D,w,erm),'HitTest','off');           % recolour by p vs the ER-MC null
        elseif strcmp(st.scaleMode,'raw')
            image('Parent',axDet,'CData',densRGB(windowRaw(w),st.clip),'AlphaData',st.alpha,'HitTest','off');   % raw counts / 30 nm bin
        else
            image('Parent',axDet,'CData',densRGB(D,st.clip),'AlphaData',st.alpha,'HitTest','off');              % σ-smoothed density (a.u.)
        end
        set(axDet,'YDir','reverse','Color',[0 0 0]); axis(axDet,'image'); xlim(axDet,[1 st.grid]); ylim(axDet,[1 st.grid]);
        hold(axDet,'on');
        if chkLoc.Value                                                              % this window's localizations
            inw=st.aF>=st.win(w,1)&st.aF<=st.win(w,2); lx=st.aX(inw)/st.SF; ly=st.aY(inw)/st.SF;
            nLocDraw = numel(lx); nSub = 0;
            if nLocDraw>60000, s2=ceil(nLocDraw/60000); lx=lx(1:s2:end); ly=ly(1:s2:end); nSub=s2; end
            % SIZE AND OPACITY FROM THE COUNT. These were fixed at 2 px and alpha 0.15, chosen for a
            % crowded window — so a site holding 145 localizations rendered as a handful of faint
            % specks and looked like it held about ten. The overlay is how a person checks the
            % number the table reports, and at that opacity it contradicted it.
            % Sparse windows get large, near-opaque points; dense ones keep the old settings so the
            % map underneath stays readable.
            if nLocDraw < 2000,      mSz = 9; mAl = 0.85;
            elseif nLocDraw < 20000, mSz = 5; mAl = 0.45;
            else,                    mSz = 2; mAl = 0.15;
            end
            scatter(axDet,lx,ly,mSz,'w','filled','MarkerFaceAlpha',mAl,'HitTest','off');
            if nSub > 1
                % Silently plotting every s2-th point makes the overlay disagree with every count in
                % the app, with nothing on screen to say why.
                text(axDet, 0.99, 0.01, sprintf('locs shown: every %d%s of %d', nSub, ordSuffix(nSub), nLocDraw), ...
                    'Units','normalized','Color',[1 1 0.6],'FontSize',8, ...
                    'HorizontalAlignment','right','VerticalAlignment','bottom','HitTest','off');
            end
        end
        % One contour per ticked channel, start-frame. The SUPPORT channel draws its resolved mask
        % (which is total — it falls back), every other channel draws only what it actually has.
        for kDraw = 1:numel(st.keys)
            if ~isgraphics(chkChan(kDraw)) || ~chkChan(kDraw).Value, continue; end
            % NEVER draw the support outline when it was DERIVED. werMask always returns something —
            % a detection domain may not be empty — so without this the contour of a mask built from
            % the localizations was drawn in the support channel's colour, and on a project with no
            % ER that outline reads as ER. The mask is still used for detection and for the
            % background; it is simply not a segmentation to show. Belt and braces with the disabled
            % checkbox in refreshSupportLabels: this is the line that actually draws.
            isSup = strcmp(st.keys{kDraw}, st.supportKey);
            if isSup && ~isempty(st.supportWhy), continue; end
            if isSup, mk = werMask(w); else, mk = chanMask(st.keys{kDraw}, w); end
            drawMaskBnd(axDet, mk, chanColour(st.keys{kDraw}, kDraw));
        end
        P=st.sites{w};
        for i=1:size(P,1)
            selHi=ismember(i,st.selList);
            rectangle('Parent',axDet,'Position',[P(i,1)-8 P(i,2)-8 16 16],'Curvature',[1 1], ...
                'EdgeColor',flagCol(P(i,3)),'LineWidth',tern(selHi,2.4,1.2),'HitTest','off');
            if selHi, plot(axDet,P(i,1),P(i,2),'w+','MarkerSize',9,'LineWidth',1.2,'HitTest','off'); end
        end
        if numel(st.selList)==1, drawSiteTracks(st.selList); end   % one site selected → overlay its tracks by dwell
        hold(axDet,'off');
        nlw=winLocCount(w); tc=[0.1 0.1 0.1]; warnTxt='';
        if nlw<st.minLocs, tc=[0.85 0.12 0.12]; warnTxt=sprintf(' · ⚠ LOW (%d<%d locs)',nlw,st.minLocs); end
        title(axDet,sprintf('window %d/%d [frames %d-%d] · %d loc · %d site(s)%s  %s', w,st.nW,st.win(w,1),st.win(w,2), ...
            nlw, size(P,1), warnTxt, tern(st.addMode,'— CLICK to add','')),'FontSize',10,'Color',tc);
        xlabel(axDet,'density px (x)'); ylabel(axDet,'density px (y)');
        drawColorbar(w);
        nwin = winLocCount(w);                                   % tracked locs in THIS window (matches the titles)
        set(lbl,'Text', sprintf('%s · THIS window %d tracked locs%s', statusText(), nwin, ...
            tern(isempty(st.cbInfo),'',[' · ' st.cbInfo])));
      catch ME
        set(lbl,'Text',['detail draw error: ' ME.message]);
      end
    end

    function rgb = sigRGB(D, w, erm)
        p = pmapFor(D, w); p(~erm)=1;                       % outside ER → not significant
        idx = uint8(round(255*(1 - min(p/0.2,1))));         % small p (<=0.2) → hot; zoom the low-p range
        rgb = ind2rgb(idx, hot(256)); rgb(repmat(~erm,[1 1 3]))=0.05;
    end
    function p = pmapFor(D, w)
        [~, nm] = windowNull(w); M=numel(nm);
        p = zeros(size(D)); for m=1:M, p = p + double(nm(m) >= D); end; p = p/max(M,1);
    end

    function drawColorbar(w)
        % Draw the colorbar and set st.cbInfo (a short cutoff/peak readout for the status line — the
        % colorbar itself carries no title, which is what got cut off in the narrow axes).
        cla(axCbar); st.cbInfo=''; D=windowDensity(w); erm=werMask(w);
        pkobs = max(D(erm)); if isempty(pkobs)||~(pkobs>0), pkobs=max(D(:)); end; if ~(pkobs>0), pkobs=1; end
        if strcmp(st.scaleMode,'sigp') && strcmp(st.method,'ermc') && numel(st.wnull)>=w && ~isempty(st.wnull{w})
            strip=reshape(flipud(hot(256)),[256 1 3]);      % top p=0 (hot) … bottom p=0.2
            image('Parent',axCbar,'XData',[0 1],'YData',[0 0.2],'CData',strip,'HitTest','off');
            set(axCbar,'YDir','reverse','XLim',[0 1],'YLim',[0 0.2],'XTick',[]); hold(axCbar,'on');
            a=max(min(st.sens,1),1e-4); if a<=0.2, plot(axCbar,[0 1],[a a],'-','Color',[0.1 0.5 1],'LineWidth',2); end
            hold(axCbar,'off'); ylabel(axCbar,'p (vs ER-MC null)');
            st.cbInfo = sprintf('sig(p): sites where p ≤ α=%.3g', st.sens);
        elseif strcmp(st.scaleMode,'raw')
            R=windowRaw(w); rpk=max(R(erm)); if isempty(rpk)||~(rpk>0), rpk=max(R(:)); end; if ~(rpk>0), rpk=1; end
            lam = sum(R(erm)) / max(nnz(erm),1);             % ER-MC CSR background: on-ER locs / ER bin (locs per 30 nm bin)
            top=max(st.clip*rpk,eps); strip=reshape(turbo(256),[256 1 3]);
            image('Parent',axCbar,'XData',[0 1],'YData',[0 top],'CData',strip,'HitTest','off');
            set(axCbar,'YDir','normal','XLim',[0 1],'YLim',[0 top],'XTick',[]); hold(axCbar,'on');
            if lam<=top, plot(axCbar,[0 1],[lam lam],'-','Color',[0.1 0.5 1],'LineWidth',2); end   % CSR background line
            plot(axCbar,0.5,min(rpk,top),'v','MarkerFaceColor','k','MarkerEdgeColor','w','MarkerSize',7);
            hold(axCbar,'off'); ylabel(axCbar,'localizations / 30 nm bin');
            st.cbInfo = sprintf(['uniform-scatter background %.3g loc/bin (on-support locs ÷ support bins ' ...
                '— the rate a CSR null would produce) · peak %g (%.1f×)'], lam, rpk, rpk/max(lam,eps));
        else
            top=max(st.clip*pkobs,eps); strip=reshape(turbo(256),[256 1 3]);
            image('Parent',axCbar,'XData',[0 1],'YData',[0 top],'CData',strip,'HitTest','off');
            set(axCbar,'YDir','normal','XLim',[0 1],'YLim',[0 top],'XTick',[]); hold(axCbar,'on');
            % EVERY method now states its background IN NUMBERS, in localizations per bin, next to
            % the threshold it produces. Two different backgrounds are in play and saying only
            % "x bg" hid that: bgMed is the support median, which is what enr× divides by and is the
            % same whichever detector is running; the second number is what THIS detector actually
            % compares a pixel against, which for Relative is not a background at all and for Local
            % is a different value at every pixel.
            bgMed = median(D(erm)); if ~(bgMed>0), bgMed = median(D(:)); end
            if strcmp(st.method,'ermc') && numel(st.wnull)>=w && ~isempty(st.wnull{w})
                nm=st.wnull{w}; Dthr=cs_quantile_(nm, 1-max(min(st.sens,1),1e-4)); nmed=median(nm);   % cached null only
                yb0=min(nmed,top); yb1=min(Dthr,top);
                if yb1>yb0, patch(axCbar,[0 1 1 0],[yb0 yb0 yb1 yb1],[0.55 0.6 0.66],'FaceAlpha',0.55,'EdgeColor','none','HitTest','off'); end
                if Dthr<=top, plot(axCbar,[0 1],[Dthr Dthr],'-','Color',[0.9 0.1 0.1],'LineWidth',2.2);
                else, plot(axCbar,0.5,top,'^','MarkerFaceColor',[0.9 0.1 0.1],'MarkerEdgeColor','w','MarkerSize',8); end
                st.cbInfo = sprintf(['support bg %.3g loc/bin (enr× divides by this) · MC null peaks ' ...
                    'median %.3g → cutoff %.3g at α=%.3g · window peak %.3g, p=%.3g'], ...
                    bgMed, nmed, Dthr, st.sens, pkobs, mean(nm>=pkobs));
            elseif strcmp(st.method,'ermc')
                st.cbInfo = sprintf('support bg %.3g loc/bin · run Detect to scatter the MC null and get its cutoff', bgMed);
            elseif strcmp(st.method,'peaks')
                rcw=windowRaw(w); occ=imgaussfilt(double(rcw>0),60/st.binNm)>0.05; vis=occ & erm; if ~any(vis(:)), vis=occ; end
                bgV=median(D(vis)); if isempty(bgV)||~(bgV>0), bgV=eps; end; thr=max(st.sens,1)*bgV;
                if thr<=top, plot(axCbar,[0 1],[thr thr],'-','Color',[0.9 0.1 0.1],'LineWidth',2.2); end
                st.cbInfo = sprintf(['support bg %.3g loc/bin (enr× divides by this) · visited-ER median %.3g ' ...
                    '(%.0f%% of the support) → cutoff %.1f× = %.3g loc/bin · window peak %.3g'], ...
                    bgMed, bgV, 100*nnz(vis)/max(nnz(erm),1), max(st.sens,1), thr, pkobs);
            elseif strcmp(st.method,'relative')
                thr=max(min(st.sens,1),0.02)*pkobs; if thr<=top, plot(axCbar,[0 1],[thr thr],'-','Color',[0.9 0.1 0.1],'LineWidth',2.2); end
                st.cbInfo = sprintf(['support bg %.3g loc/bin (enr× divides by this) · cutoff %.2f× the ' ...
                    'window peak %.3g = %.3g loc/bin — no background in it, one bright site raises the bar'], ...
                    bgMed, st.sens, pkobs, thr);
            else
                % The local background is a MAP, so a single number cannot describe it. The median
                % and the range over the support say what it is and how much it varies, which is
                % the whole reason for preferring it to a global cutoff.
                lb = imgaussfilt(D, 40); lv = lb(erm); k = 1+4*max(min(st.sens,1),0);
                if isempty(lv), lv = lb(:); end
                st.cbInfo = sprintf(['support bg %.3g loc/bin (enr× divides by this) · cutoff %.1f× each ' ...
                    'pixel''s OWN σ=40 px background, which runs %.3g–%.3g (median %.3g) over the support'], ...
                    bgMed, k, min(lv), max(lv), median(lv));
            end
            plot(axCbar,0.5,min(pkobs,top),'v','MarkerFaceColor','k','MarkerEdgeColor','w','MarkerSize',7);
            hold(axCbar,'off'); ylabel(axCbar,'density (a.u., σ-smoothed)');
        end
    end

    function onDetailClick(e)
        try, p=e.IntersectionPoint(1:2); catch, return; end
        if ~isempty(chkExplain) && isgraphics(chkExplain) && chkExplain.Value, explainSpot(p(1),p(2)); return; end
        w=st.cw; P=st.sites{w};
        if st.addMode
            % Measure the manual site the same way the spot inspector does, instead of storing a row
            % of NaN — that row rendered as '—' in every column, which is the empty table you get
            % after picking your own site. Everything here is computable at an arbitrary point; only
            % split-half stability is not, because it is defined on a detected footprint.
            fl=classifyOne(p(1),p(2));
            m = measureAt(w, p(1), p(2));
            % stability alone stays NaN: a split-half score is defined on a DETECTED footprint.
            st.sites{w}=[P; p(1) p(2) fl 1 m.peak m.pval m.enr m.nloc m.ntrk NaN m.area m.dwell];
            drawDetail(); drawThumb(w); refreshList();
        else
            if isempty(P), return; end
            d=hypot(P(:,1)-p(1),P(:,2)-p(2)); [md,mi]=min(d);
            if md<=14
                if ismember(mi,st.selList), st.selList=setdiff(st.selList,mi); else, st.selList=union(st.selList,mi); end
                syncListFromSel(); drawDetail();
            end
        end
    end

    function m = measureAt(w, xc, yc, wantP)
        % Density, enrichment, localizations, distinct tracks, p and footprint area at an arbitrary
        % point. Shared by the spot inspector and by a manually added site so the two cannot report
        % different numbers for the same place.
        %
        % wantP=false skips the p-value. Only the COUNTS here depend on the contact radius (peak,
        % enrichment and p are read at the single centre pixel), so re-measuring after a radius change
        % must not drag an ER-Monte-Carlo run along behind a spinner callback.
        if nargin < 4, wantP = true; end
        m = struct('peak',NaN,'pval',NaN,'enr',NaN,'nloc',NaN,'ntrk',NaN,'area',NaN,'dwell',NaN);
        ci=round(xc); ri=round(yc);
        if ci<1||ci>st.grid||ri<1||ri>st.grid, return; end
        D=windowDensity(w); m.peak=D(ri,ci);
        bg=median(D(werMask(w))); if ~(bg>0), bg=eps; end
        m.enr=m.peak/bg;
        if wantP && strcmp(st.method,'ermc'), [~,nm]=windowNull(w); m.pval=mean(nm>=m.peak); end
        rpx=max(2,round(max(st.contactUm,0.15)/st.SF));
        inw=st.aF>=st.win(w,1)&st.aF<=st.win(w,2);
        lx=st.aX(inw)/st.SF; ly=st.aY(inw)/st.SF; lt=st.aT(inw);
        near=hypot(lx-xc,ly-yc)<=rpx;
        m.nloc=nnz(near); m.ntrk=numel(unique(lt(near)));
        m.area=pi*(rpx*st.SF)^2;              % the inspection disc, not a detected footprint
        % Dwell %, defined exactly as siteTrackStability defines it for a detected site: for each
        % track contributing here, the fraction of ITS window localizations that fall inside; take
        % the median. Only the footprint differs — an inspection disc rather than a detected blob.
        if any(near)
            [~,~,ic] = unique(lt);
            totPer = accumarray(ic,1);
            icIn = ic(near); uu = unique(icIn);
            insPer = accumarray(icIn, 1, [numel(totPer) 1]);
            m.dwell = median(100*insPer(uu)./totPer(uu));
        end
    end

    function explainSpot(xc, yc)
        % Report the clicked location's stats — even where no site was detected (near-miss transparency).
        w=st.cw; ci=round(xc); ri=round(yc);
        if ci<1||ci>st.grid||ri<1||ri>st.grid, set(lblExplain,'Text','(outside grid)'); return; end
        D=windowDensity(w); dv=D(ri,ci);
        bg=median(D(werMask(w))); if ~(bg>0), bg=eps; end; enr=dv/bg;
        pstr='';
        if strcmp(st.method,'ermc'), [~,nm]=windowNull(w); pstr=sprintf(' · p=%.2g (%.0f%%ile of null)', mean(nm>=dv), 100*mean(nm<dv)); end
        rpx=max(2,round(max(st.contactUm,0.15)/st.SF));
        inw=st.aF>=st.win(w,1)&st.aF<=st.win(w,2); lx=st.aX(inw)/st.SF; ly=st.aY(inw)/st.SF; lt=st.aT(inw);
        near=hypot(lx-xc,ly-yc)<=rpx; ntrk=numel(unique(lt(near)));
        % Name the RADIUS. This count is "within contact µm of where you clicked", the site table's
        % nLocs is "inside the site's thresholded footprint", and the ＋locs overlay draws every
        % localization in the window. Three different questions that all read as "localizations
        % here", so the one being answered is stated.
        % "11.4xbg" never said what bg WAS. It is the median density over the support — the same
        % denominator the enr× column uses, and a different number from whatever the selected method
        % thresholds against, which the verdict names separately.
        set(lblExplain,'Text',sprintf(['spot (%.0f,%.0f): %.3g loc/bin · %.1f× support bg %.3g · ' ...
            '%d loc / %d trk within %.3g µm%s%s'], ...
            xc,yc,dv,enr,bg,nnz(near),ntrk,rpx*st.SF,pstr, gateVerdict(w, ri, ci, ntrk)));
        drawDetail(); hold(axDet,'on'); plot(axDet,xc,yc,'x','Color',[1 1 1],'MarkerSize',13,'LineWidth',1.6,'HitTest','off'); hold(axDet,'off');
    end

    function t = gateVerdict(w, ri, ci, ntrk)
        % WHY this pixel is or is not a site, read off the detection's OWN intermediates rather than
        % recomputed. Reported in the order the gates actually apply, and naming the first one that
        % stops it — "high above background" is not sufficient on its own, and which of the five
        % reasons it failed is the thing a person actually needs in order to change a setting.
        t = '';
        if numel(st.wdbg) < w || isempty(st.wdbg{w}), t = '  ·  run Detect to see why'; return; end
        D = st.wdbg{w}; G = st.wgate{w};
        if ~D.bwThr(ri,ci)
            mk = werMask(w);                       % MATLAB cannot index a function call result
            if ~mk(ri,ci)
                t = '  ·  NOT A SITE: outside the support mask (nothing there is ever detected)';
            else
                % Say what the threshold was MADE OF, not just its value. "below 0.158" invites the
                % question the user actually has — 0.158 of what? — and on 'local' the threshold is
                % per-pixel, so D.dthr is empty there and %.3g of [] printed no number at all.
                t = sprintf('  ·  NOT A SITE: below the %s threshold %s', G.method, thrPhrase(D, ri, ci));
            end
            return
        end
        if ~D.bwOpen(ri,ci)
            t = sprintf(['  ·  NOT A SITE: its above-threshold patch is smaller than min area %d px ' ...
                '— too CONFINED to survive the speck filter, however bright'], D.minArea);
            return
        end
        lab = D.L(ri,ci);
        if lab < 1, t = '  ·  NOT A SITE: not assigned to a region by the peak split'; return; end
        pix = find(D.L == lab);
        pk  = max(st.wdens{w}(pix));
        enrR = pk / max(D.bgMed, eps);
        rcw = windowRaw(w); nlR = sum(rcw(pix));
        if enrR < G.minEnrich
            t = sprintf('  ·  NOT A SITE: region enrichment %.1fx is under min enrich %.1fx', enrR, G.minEnrich);
        elseif nlR < G.minSiteLocs
            t = sprintf('  ·  NOT A SITE: %d localizations in the footprint, under min locs/site %d', nlR, G.minSiteLocs);
        elseif ntrk < G.minTracks
            t = sprintf('  ·  NOT A SITE: %d distinct track(s), under min tracks %d', ntrk, G.minTracks);
        else
            t = sprintf('  ·  passes every gate (region %d: %.1fx bg, %d loc)', lab, enrR, nlR);
        end
    end

    function s = thrPhrase(D, ri, ci)
        % The threshold at ONE pixel, with the reference it was derived from, in the density's own
        % units (a Gaussian blur of the bin counts, so: localizations per bin).
        s = '';
        if ~isfield(D,'bgKind'), s = sprintf('%.3g', D.dthr); return; end   % a dbg from before this existed
        thr = D.thrPix; if ~isscalar(thr), thr = thr(ri,ci); end
        switch D.bgKind
            case 'peak'
                s = sprintf('%.3g = %.2f × this window''s peak %.3g', thr, st.sens, D.bgPix);
            case 'local'
                s = sprintf('%.3g = %.1f × local bg %.3g here (σ=40 px blur)', ...
                            thr, 1+4*max(min(st.sens,1),0), D.bgPix(ri,ci));
            case 'visited'
                s = sprintf('%.3g = %.1f × the median %.3g over the visited ER', thr, max(st.sens,1), D.bgPix);
            otherwise
                s = sprintf('%.3g = the α %.3g cutoff of the MC null', thr, st.sens);
        end
    end

    function drawSiteTracks(siteRow)
        % Overlay the tracks associated with the selected site, coloured by how much each DWELLS inside
        % it (blue = passing through → red = dwelling). Membership = within the site's equivalent-circle
        % radius (√(area/π)) of its centroid — a quick track-behaviour view before the boundary is refined.
        w=st.cw; P=st.sites{w}; if siteRow<1||siteRow>size(P,1)||isempty(st.aT), return; end
        cx=P(siteRow,SC.x); cy=P(siteRow,SC.y);
        aUm=P(siteRow,SC.area); if ~(aUm>0), aUm=(3*st.SF)^2; end
        rpx=max(sqrt(aUm/pi)/st.SF, 3);                       % site radius in density px
        inw=st.aF>=st.win(w,1)&st.aF<=st.win(w,2);
        lx=st.aX(inw)/st.SF; ly=st.aY(inw)/st.SF; lt=st.aT(inw);
        d=hypot(lx-cx,ly-cy); utrk=unique(lt(d<=rpx));
        if isempty(utrk), return; end
        dwp=zeros(numel(utrk),1);
        for k=1:numel(utrk)
            m=lt==utrk(k); dwp(k)=100*nnz(d(m)<=rpx)/max(nnz(m),1);
            plot(axDet, lx(m), ly(m), '-','Color',dwellColor(dwp(k)),'LineWidth',1.0,'HitTest','off');
        end
        th=linspace(0,2*pi,48); plot(axDet, cx+rpx*cos(th), cy+rpx*sin(th), '-','Color',[1 1 1 0.7],'LineWidth',0.7,'HitTest','off');
        set(lblExplain,'Text',sprintf('site %d: %d assoc track(s) · dwell%% med %.0f · %d >50%% inside  (blue passing → red dwelling)', ...
            siteRow, numel(utrk), median(dwp), nnz(dwp>50)));
    end
    function sfx = ordSuffix(n)
        sfx = 'th';
        if mod(n,100) < 11 || mod(n,100) > 13
            switch mod(n,10), case 1, sfx='st'; case 2, sfx='nd'; case 3, sfx='rd'; end
        end
    end

    function c=dwellColor(pct), t=min(max(pct/100,0),1); c=[t 0.30 1-t]; end   % 0% → blue, 100% → red

    % ---- detection ----
    function detectWindow(w)
        set(lbl,'Text',sprintf('Detecting window %d (%s)…',w,st.method)); drawnow;
        rc=windowRaw(w); erm=werMask(w); dens=imgaussfilt(rc,st.sig); st.wdens{w}=dens;
        p=detParams();
        p.splitPeaks=st.splitPeaks; p.minEnrich=st.minEnrich; p.minSiteLocs=st.minSiteLocs;
        if strcmp(st.method,'ermc'), [p.Dthr, p.nullMax]=windowNull(w); end   % one MC run, reused for detection + p-values + colorbar
        [xy,~,~,S,dbg]=cs_detect(rc, erm, st.sig, st.method, p);
        st.wdbg{w} = dbg;                 % kept so explainSpot can name the gate that rejected a spot
        st.wgate{w} = struct('minEnrich',st.minEnrich,'minSiteLocs',st.minSiteLocs, ...
                             'minTracks',st.minTracks,'method',st.method);
        % per-site: distinct contributing tracks + median dwell % + split-half stability + mito class
        [nTrk, stab, dwell] = siteTrackStability(w, S, erm, dens);
        keep = nTrk >= st.minTracks;                                          % distinct-molecule gate
        xy=xy(keep,:); S=S(keep); nTrk=nTrk(keep); stab=stab(keep); dwell=dwell(keep); nDrop=nnz(~keep);
        K=size(xy,1); rows=zeros(K,NCOL);
        for i=1:K
            fl=classifyOne(xy(i,1),xy(i,2));
            rows(i,:)=[xy(i,1) xy(i,2) fl 0 S(i).peak S(i).pval S(i).enrich S(i).nLocs nTrk(i) stab(i) S(i).areaPx*st.SF^2 dwell(i)];
        end
        keepManual=st.sites{w}(st.sites{w}(:,SC.manual)==1,:);
        st.sites{w}=[keepManual; rows]; st.selList=[];
        selectWindow(w);
        gtxt=''; if nDrop>0, gtxt=sprintf(' · %d dropped (<%d tracks)',nDrop,st.minTracks); end
        % Keep the background/cutoff readout. selectWindow -> drawDetail had just put it on the
        % status line and this line overwrote it, so the numbers that explain the result vanished at
        % the exact moment the result appeared — the only way to see them again was to click away.
        set(lbl,'Text',sprintf('Window %d: %d auto + %d manual site(s) [%s]%s  ·  %s%s', ...
            w, K, size(keepManual,1), st.method, gtxt, statusText(), ...
            tern(isempty(st.cbInfo),'',[' · ' st.cbInfo])));
    end

    function [nTrk, stab, dwell] = siteTrackStability(w, S, erm, dens)
        % Per detected site: (a) # DISTINCT tracks whose localizations fall in its footprint, (b) the
        % median DWELL % of those tracks = for each track, what fraction of ITS window localizations
        % lie inside the site (dwelling vs merely passing through), and (c) a split-half stability
        % score = fraction of seeded random half-splits where the site PEAK stays enriched in BOTH halves.
        nS=numel(S); nTrk=zeros(nS,1); stab=nan(nS,1); dwell=nan(nS,1);
        inw = st.aF>=st.win(w,1) & st.aF<=st.win(w,2);
        lx=st.aX(inw)/st.SF; ly=st.aY(inw)/st.SF; lt=st.aT(inw);
        col=round(lx); row=round(ly); ok=col>=1&col<=st.grid&row>=1&row<=st.grid;
        col=col(ok); row=row(ok); lt=lt(ok); lin=sub2ind([st.grid st.grid],row,col);
        [~,~,ic]=unique(lt); totPer=accumarray(ic,1);          % total window locs per track
        pkpix=zeros(nS,1);
        for i=1:nS
            inSite = ismember(lin, S(i).pixels);
            icIn = ic(inSite); uu=unique(icIn);
            nTrk(i) = numel(uu);                               % distinct tracks in the footprint
            if ~isempty(uu)
                insPer = accumarray(icIn, 1, [numel(totPer) 1]);
                dwell(i) = median(100*insPer(uu)./totPer(uu)); % median % of each track's locs inside the site
            end
            [~,mi]=max(dens(S(i).pixels)); pkpix(i)=S(i).pixels(mi);   % the site's peak pixel
        end
        nL=numel(lin); if nL<20 || nS<1, return; end           % too few to split-half meaningfully
        nSp=4; stab(:)=0;
        for s=1:nSp
            rng(90210+s,'twister'); h=rand(nL,1)<0.5;
            DA=imgaussfilt(accumarray([row(h) col(h)],1,[st.grid st.grid]), st.sig);
            DB=imgaussfilt(accumarray([row(~h) col(~h)],1,[st.grid st.grid]), st.sig);
            bgA=median(DA(erm)); bgB=median(DB(erm)); if ~(bgA>0),bgA=eps; end; if ~(bgB>0),bgB=eps; end
            for i=1:nS
                stab(i)=stab(i) + (DA(pkpix(i))>=1.5*bgA && DB(pkpix(i))>=1.5*bgB);
            end
        end
        stab = stab / nSp;
    end
    function detectCur(), detectWindow(st.cw); end   % nested -> reads the LIVE current window (not a captured value)
    function detectAll()
        for w=1:st.nW, detectWindow(w); end
        % "all" only if the cap did not cut the movie short — otherwise say what was left out, because
        % this total is what gets saved and carried into Refine, Sites and Dwell.
        if isfield(st,'nWwanted') && st.nWwanted > st.nW
            set(lbl,'Text',sprintf(['Detected %d of %d windows (%s): %d site(s). ⚠ frames %d+ NOT ' ...
                'analysed — raise frames/win to cover the whole movie.'], ...
                st.nW, st.nWwanted, st.method, totalSites(), st.dropFrom));
        else
            set(lbl,'Text',sprintf('Detected all %d windows (%s): %d site(s) total.',st.nW,st.method,totalSites()));
        end
    end

    % ---- window-length sweep: how # sites + significance depend on the window length ----
    function onSweep()
        if isempty(st.aF), set(lblSweep,'Text','Load a cell first.'); return; end
        T = max(st.aF)+1; if ~(T>1), return; end
        Ks   = [1 2 4 8 16]; Ks = Ks(Ks <= st.MAXPANELS);          % candidate # of (non-overlapping) windows
        fpws = unique(round(T ./ Ks)); fpws = fpws(fpws>=50);      % frames/window for each K (floor 50)
        if numel(fpws)<2, set(lblSweep,'Text','Movie too short to sweep.'); return; end
        mcS  = min(st.MC, 80);                                     % cheaper MC just for the sweep
        erm  = st.erMip; if isempty(erm) || ~any(erm(:)), erm = true(st.grid,st.grid); end
        alpha= max(min(st.sens,1),1e-4);
        nSites=nan(size(fpws)); medSig=nan(size(fpws)); locsW=nan(size(fpws)); nWins=nan(size(fpws));
        btnSweep.Enable='off'; drawnow;
        try
            for k=1:numel(fpws)
                n=fpws(k); nw=max(1,floor(T/n)); edges=(0:nw)*n; edges(end)=T; W=[edges(1:end-1)', edges(2:end)'-1];
                nWins(k)=size(W,1); tot=0; sigs=[]; lpw=[];
                for w=1:size(W,1)
                    rc = cs_window_density(st.aX,st.aY,st.aF, W(w,1),W(w,2), st.SF,st.grid,st.grid,st.sig);
                    lpw(end+1)=round(sum(rc,'all')); %#ok<AGROW>
                    [~, nm] = cs_mc_threshold(rc, erm, st.sig, alpha, mcS);
                    p=detParams(); p.M=mcS; if strcmp(st.method,'ermc'), p.Dthr=cs_quantile_(nm, 1-alpha); end
                    xy = cs_detect(rc, erm, st.sig, st.method, p);
                    tot = tot + size(xy,1);
                    if ~isempty(xy)
                        D=imgaussfilt(rc,st.sig);
                        for i=1:size(xy,1)
                            xc=round(xy(i,1)); yc=round(xy(i,2));
                            if xc>=1&&xc<=st.grid&&yc>=1&&yc<=st.grid, sigs(end+1)=mean(nm>=D(yc,xc)); end %#ok<AGROW>
                        end
                    end
                end
                nSites(k)=tot; locsW(k)=round(mean(lpw)); if ~isempty(sigs), medSig(k)=median(sigs); end
                set(lblSweep,'Text',sprintf('Sweeping… %d/%d (fpw %d → %d win, %d sites)',k,numel(fpws),n,size(W,1),tot)); drawnow;
            end
        catch ME
            btnSweep.Enable='on'; set(lblSweep,'Text',['Sweep error: ' ME.message]); return;
        end
        btnSweep.Enable='on'; set(lblSweep,'Text',sprintf('Sweep done (%d points) — see the popup.',numel(fpws)));
        sweepPlot(fpws, nWins, locsW, nSites, medSig);
    end

    function sweepPlot(fpws, nWins, locsW, nSites, medSig)
        [fs,o]=sort(fpws); nWins=nWins(o); locsW=locsW(o); nSites=nSites(o); medSig=medSig(o);
        fp=uifigure('Name','Window-length sweep','Position',[200 200 780 500]);
        gg=uigridlayout(fp,[2 1],'RowHeight',{'1x',70},'Padding',[10 10 10 10]);
        ax=uiaxes(gg);
        spt_axes_policy(ax);
        yyaxis(ax,'left');
        plot(ax,fs,nSites,'-o','LineWidth',1.7,'MarkerFaceColor',[0.13 0.40 0.66]);
        for i=1:numel(fs), text(ax,fs(i),nSites(i),sprintf('  %dwin',nWins(i)),'FontSize',7,'Color',[0.2 0.3 0.5]); end
        ylabel(ax,'# contact sites detected (all windows)');
        yyaxis(ax,'right');
        plot(ax,fs,1-medSig,'--s','LineWidth',1.4,'MarkerFaceColor',[0.80 0.30 0.20]);
        ylabel(ax,'median site significance (1 − p)'); ylim(ax,[0 1.05]);
        xlabel(ax,'frames / window  (→ shorter windows = more temporal detail, fewer locs each)');
        set(ax,'XScale','log'); grid(ax,'on');
        try, xline(ax, st.fpw, ':', sprintf('current %d',st.fpw), 'Color',[0.4 0.4 0.4], 'LabelVerticalAlignment','bottom'); catch, end
        title(ax,'Window-length sweep — pick the knee where # sites stabilizes & significance stays high');
        rows = arrayfun(@(i) sprintf('fpw %d: %d win · ~%d loc/win · %d sites · med sig %.2f', ...
            fs(i), nWins(i), locsW(i), nSites(i), 1-medSig(i)), 1:numel(fs), 'uni',0);
        uilabel(gg,'Text',['Approximate (whole-movie ER support, ' num2str(min(st.MC,80)) '-run MC).   ' strjoin(rows,'    |    ')], ...
            'WordWrap','on','FontColor',[0.3 0.3 0.4],'FontSize',11);
    end
    function clearWindow(), st.sites{st.cw}=zeros(0,NCOL); st.selList=[]; selectWindow(st.cw); end
    function toggleAdd()
        st.addMode=~st.addMode; btnAdd.Text=tern(st.addMode,'＋ Adding — click map','＋ Add site');
        btnAdd.BackgroundColor=tern(st.addMode,[0.20 0.55 0.30],[0.98 0.88 0.70]); btnAdd.FontColor=tern(st.addMode,'w',[0.55 0.32 0.05]);
        drawDetail();
    end

    function fl=classifyOne(cx,cy)
        if ~st.haveMD, fl=2; return; end
        w=st.cw; inw=st.aF>=st.win(w,1)&st.aF<=st.win(w,2);
        lx=st.aX(inw)/st.SF; ly=st.aY(inw)/st.SF; md=st.aMD(inw);
        fl=cs_mito_from_dist([cx cy], lx, ly, md, max(0.6/st.SF,3), st.contactUm, false);
    end
    function reclassify()
        % Contact µm does TWO jobs, and only one of them used to be honoured here. It decides the
        % mito flag of every site, and it IS the footprint of a manually added one — measureAt counts
        % inside a disc of exactly this radius. So a manual row's loc / trk / dw% / area are
        % re-measured at the new radius instead of keeping whatever radius was in force when it was
        % clicked; a column headed "loc" showing a count from a different footprint is worse than no
        % column at all. Detected rows are left alone on purpose: their footprint is the thresholded
        % blob, which this spinner does not move — those follow a re-run of Detect.
        st.contactUm=eContact.Value;
        nRe = 0;
        for w=1:st.nW
            P=st.sites{w}; c0=st.cw; st.cw=w;
            for i=1:size(P,1)
                P(i,SC.flag)=classifyOne(P(i,SC.x),P(i,SC.y));
                if P(i,SC.manual)==1
                    m = measureAt(w, P(i,SC.x), P(i,SC.y), false);     % counts only; no MC behind a spinner
                    P(i,[SC.nloc SC.ntrk SC.area SC.dwell]) = [m.nloc m.ntrk m.area m.dwell];
                    nRe = nRe + 1;
                end
            end
            st.cw=c0; st.sites{w}=P;
        end
        drawThumbAll(); drawDetail(); refreshList();
        if nRe>0
            set(lbl,'Text',sprintf(['contact %.2f µm: reclassified every site · re-measured %d manual ' ...
                'site(s) at the new radius  ·  %s'], st.contactUm, nRe, statusText()));
        end
    end

    function p=detParams()
        p=struct('M',st.MC,'minArea',st.minArea);
        switch st.method
            case 'ermc',     p.alpha=max(min(st.sens,1),1e-4);
            case 'relative', p.relFrac=max(min(st.sens,1),0.02);
            case 'local',    p.localK=1+4*max(min(st.sens,1),0);
            case 'peaks',    p.peakK=max(st.sens,1); p.peakSepPx=max(1,150/st.binNm); p.visitSigPx=60/st.binNm;   % 150 nm apart; visited = 60 nm blur
        end
    end

    % ---- control callbacks ----
    function onFpw()
        st.fpwAuto = false;      % the person has chosen a window length; stop following the movie
        st.fpw = round(eFpw.Value);
        buildWindows();
    end
    function onStep(), st.step=round(eStep.Value); buildWindows(); end
    function onMinLocs(), st.minLocs=round(eMinLocs.Value); drawThumbAll(); drawDetail(); end
    function onSplit(), st.splitPeaks=chkSplit.Value; set(lbl,'Text','Split-peaks changed — re-run Detect to apply.'); end
    function onGate()
        if ~isempty(eMinSLoc) && isgraphics(eMinSLoc), st.minSiteLocs = eMinSLoc.Value; end, st.minEnrich=eMinEnr.Value; st.minTracks=round(eMinTrk.Value); set(lbl,'Text','Gate changed — re-run Detect (win/all) to apply.'); end
    function m = densMask()
        m = true(numel(st.aX),1);     % every tracked localization; there are no other channels
    end
    function c = winLocCount(w)                                   % localizations of the CURRENT channel in window w
        if w<1 || w>st.nW, c=0; return; end
        m = densMask();
        c = nnz(m & st.aF>=st.win(w,1) & st.aF<=st.win(w,2));
    end
    function onMeth()
        st.method=ddMeth.Value;
        [lim, stp] = sensRange(st.method);
        switch st.method, case 'ermc', v=0.01; case 'relative', v=0.5; case 'local', v=0.15; otherwise, v=6; end
        eSens.Limits = [min(lim(1),eSens.Value) max(lim(2),eSens.Value)];   % widen first: Value must stay inside
        eSens.Value = v; eSens.Limits = lim; eSens.Step = stp;
        st.sens=eSens.Value; sensLabels();
        if strcmp(st.scaleMode,'sigp') && ~strcmp(st.method,'ermc'), ddScale.Value='density'; st.scaleMode='density'; end
        drawDetail();
    end
    function onSens(), st.sens=eSens.Value; sensLabels(); drawColorbar(st.cw); if strcmp(st.scaleMode,'sigp'), drawDetail(); end, end

    function sensLabels()
        % Name the cutoff control for the detector actually selected, and say in the tooltip what the
        % number is multiplied by — without that, 0.5 on Relative and 0.5 on Local are the same digit
        % standing for two unrelated thresholds, and neither is an α.
        if isempty(lblSens) || ~isgraphics(lblSens) || isempty(eSens) || ~isgraphics(eSens), return; end
        switch st.method
            case 'peaks'
                lblSens.Text = 'cutoff ×ER';
                tip = ['PEAKS cutoff: a local maximum of the density is a site when it is at least this ' ...
                       'many times the median density over the VISITED ER — the support pixels the ' ...
                       'molecules actually reached in this window. 6 = six times. LOWER = more sites. ' ...
                       'Calibrated on whole-movie maps of an advisor''s 307 hand-picked VAPB sites: at ' ...
                       '6, with min tracks 2, it found 92% of those with two or more tracks; at 5, 96%. ' ...
                       'A short window has fewer localizations and noisier peaks, so check it there.'];
            case 'relative'
                lblSens.Text = 'cutoff ×peak';
                tip = ['RELATIVE cutoff: a pixel is above threshold when its density exceeds this ' ...
                       'FRACTION OF THE BRIGHTEST density in the support of THIS window. 0.5 = half ' ...
                       'the window peak. HIGHER = stricter = fewer, tighter sites. This is the ' ...
                       'number "explain spot" compares against, and the status line prints the ' ...
                       'resolved threshold as "rel cutoff N×peak". It is a per-window threshold, so ' ...
                       'one very bright site raises the bar for every other site in that window.'];
            case 'local'
                lblSens.Text = 'cutoff ×local';
                tip = ['LOCAL-BACKGROUND cutoff: a pixel is above threshold when its density exceeds ' ...
                       'k × its own large-scale neighbourhood (a σ=40 px blur of the same map), with ' ...
                       'k = 1 + 4 × this value — so 0.15 means 1.6× local background. HIGHER = stricter. ' ...
                       'Unlike Relative it has no global reference, so a faint site next to a bright ' ...
                       'one is judged on its own surroundings.'];
            otherwise
                lblSens.Text = 'cutoff α';
                tip = ['MONTE-CARLO cutoff: family-wise α. Keep a peak only if at most this fraction ' ...
                       'of null runs (localizations re-scattered at random within the support) ' ...
                       'produced a peak at least as high. LOWER = stricter = fewer sites. It is the ' ...
                       'cutoff line drawn on the colorbar. The smallest α that means anything is ' ...
                       '1/sims.'];
        end
        eSens.Tooltip = tip;
    end
    function onSims(), st.MC=round(eSims.Value); st.wnull=cell(1,st.nW); drawDetail(); end   % M changed -> null cache stale
    function [lim, stp] = sensRange(m)
        % The cutoff control's range: a fraction (α, ×peak, local's 0-1) for three detectors, a
        % multiple of the visited-ER median for Peaks.
        if strcmp(m,'peaks'), lim = [1 100]; stp = 0.5; else, lim = [0 1]; stp = 0.01; end
    end
    function onContrast(), st.clip=eContrast.Value; drawThumbAll(); drawDetail(); end

    function onSig()
        % Sigma is upstream of EVERYTHING cached: the smoothed density, and the Monte-Carlo null,
        % whose peak distribution is a distribution of peaks AT THIS SIGMA. Keeping either across a
        % sigma change would test a new density against an old null, which is the kind of mismatch
        % that reads as a detection-rate change rather than as a stale cache.
        st.sig = eSig.Value;
        st.wdens = {}; st.wnull = {};
        drawThumbAll(); drawDetail();          % drawDetail writes the status line
    end

    function onSrc()
        % A different set of localizations is a different density, so every cached layer goes and the
        % cell is re-read. Sites already picked are NOT touched: they are coordinates on the grid,
        % and the grid has not moved.
        st.src = ddSrc.Value;
        st.wrc = {}; st.wdens = {}; st.wnull = {};
        onCell();
    end

    function onAdvisorPreset()
        % The advisor's own view, in one click. Read off ContactSites_original/DensityVisualization.m,
        % which is the file ContactSiteMapper loads and CSidentifier.ijm opens for picking:
        %   30 nm bins -> 921 px, imgaussfilt(counts,[2 2]) = sigma 2 px = 60 nm,
        %   min-max to 0-255 through turbo, ONE map over the whole movie, no time windows.
        % The sites were then clicked by hand in ImageJ; there was no automatic detection.
        %
        % TRACKED, because his code bins TrackStruct(i).matrix - the track matrix, not the full
        % detection cloud. (A Density_<cell>.mat found in a project may still have been built from
        % every detection; that file is not evidence of what his code does, and his code is.)
        %
        % Contrast 1.00 is not a stylistic choice: min-max IS contrast 1, and anything lower
        % saturates the top of the range, which makes a moderate peak the same colour as the
        % brightest site in the cell.
        st.src = 'tracked';  ddSrc.Value = 'tracked';
        st.sig = 2;      eSig.Value = 2;
        st.clip = 1.0;   eContrast.Value = 1.0;
        st.step = 0;     eStep.Value = 0;
        st.wrc = {}; st.wdens = {}; st.wnull = {};
        onCell();                                  % re-reads the locs, so st.aF is the new source's
        nFr = max(st.aF); if ~isfinite(nFr) || nFr < 1, nFr = 1; end
        st.fpw = min(max(round(nFr)+1, 10), 1e6);  % one window over the movie
        eFpw.Value = st.fpw;
        buildWindows();
        lblSweep.Text = sprintf(['advisor view: tracked locs, σ 2 px (%.0f nm), contrast 1.00, ' ...
                                 '1 window over %d frames — %d localizations'], ...
                                 2*st.binNm, round(nFr)+1, numel(st.aX));
        lblSweep.FontColor = [0.15 0.40 0.25];
    end
    function onScale()
        st.scaleMode=ddScale.Value;
        if strcmp(st.scaleMode,'sigp') && (~strcmp(st.method,'ermc') || numel(st.wnull)<st.cw || isempty(st.wnull{st.cw}))
            set(lbl,'Text','Significance (p) needs ER-MC + a Detect on this window first.');
        end
        drawDetail();
    end

    % ---- site table (per-site stats, transparency) ----
    function refreshList()
        % The loc column is the CROSS-CHECK column: every other number here is derived from the
        % footprint, so seeing how many localizations that footprint actually holds is what tells you
        % whether a 12×-enriched site is a real cluster or four points in a lucky corner. Manual
        % rows are marked ⁺ because their footprint is a different object (the contact-µm disc), and
        % the two counts are not comparable without knowing which you are looking at.
        P=st.sites{st.cw}; n=size(P,1); D=cell(n,8);
        for i=1:n
            tag=sprintf('%d',i); if P(i,SC.manual)==1, tag=[tag '⁺']; end
            D(i,:)={ tag, mitoTag(P(i,SC.flag)), fmtStat(P(i,SC.pval),'%.2g'), fmtStat(P(i,SC.enr),'%.1f'), ...
                     fmtStat(P(i,SC.nloc),'%d'), fmtStat(P(i,SC.ntrk),'%d'), fmtStat(P(i,SC.dwell),'%.0f'), ...
                     fmtStat(P(i,SC.stab),'%.2f') };
        end
        tblSites.Data=D;
        lblList.Text=sprintf('Sites in window %d (%d) — click a row to see its tracks',st.cw,n); syncListFromSel();
        refreshCellRow(st.ci);       % every change to the sites passes through here
    end
    function s=fmtStat(v,f), if isnan(v), s='—'; else, s=sprintf(f,v); end, end
    function s=mitoTag(fl)
        % cs_mito_from_dist: 1 = on/at mito, 2 = not (or undecidable when no MITO_DIST_UM).
        if ~isfinite(fl), s='—'; elseif fl==1, s='mito'; elseif st.haveMD, s='no'; else, s='?'; end
    end
    function onTableSel(e), try, st.selList=e.Selection(:)'; catch, st.selList=[]; end, drawDetail(); end
    function syncListFromSel()
        try, if isempty(st.selList), tblSites.Selection=[]; else, tblSites.Selection=intersect(st.selList,1:size(tblSites.Data,1)); end, catch, end
    end
    function removeSelected()
        if isempty(st.selList), return; end
        P=st.sites{st.cw}; st.sites{st.cw}=P(setdiff(1:size(P,1),st.selList),:); st.selList=[]; selectWindow(st.cw);
    end

    % ---- save ----
    function doSave()
      try
        base=curBase();
        csDir=fullfile(anaDir,'csIDs'); if ~isfolder(csDir), mkdir(csDir); end
        rows=zeros(0,3); widx=zeros(0,1);
        for w=1:st.nW, P=st.sites{w}; for i=1:size(P,1), rows(end+1,:)=[P(i,1) P(i,2) P(i,3)]; widx(end+1,1)=w; end, end %#ok<AGROW>
        fp=fullfile(csDir,[base '_CSsites.txt']);
        if isempty(rows)
            if isfile(fp), delete(fp); end
        else
            fid=fopen(fp,'w'); fprintf(fid,' \tX\tY\tXM\tYM\tSlice\tCounter\tCount\n');
            for j=1:size(rows,1)
                fprintf(fid,'%d\t%.3f\t%.3f\t%.3f\t%.3f\t%d\t%d\t%d\n', j, rows(j,1),rows(j,2),rows(j,1),rows(j,2),widx(j),rows(j,3),0);
            end
            fclose(fid);
        end
        windows=struct('framesPerWindow',st.fpw,'nWindows',st.nW,'ranges',st.win,'grid',st.grid, ...
            'SF_umPerPx',st.SF,'frameInterval',st.Tracks(st.ci).frameInterval,'source',st.src); %#ok<NASGU>
        save(cs_ana_path(anaDir,'density',['Density_' base '_CSwindows.mat']),'windows');
        % --- provenance stamp: every result traceable to exactly how it was made ---
        try
            prov=struct('date',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')),'cell',base, ...
                'densitySource','tracked (matrix)','method',st.method,'alpha_sens',st.sens,'MC_sims',st.MC, ...
                'sigma_px',st.sig,'minArea_px',st.minArea,'splitPeaks',st.splitPeaks,'minEnrich',st.minEnrich, ...
                'minTracks',st.minTracks,'minSiteLocs',st.minSiteLocs,'contactUm',st.contactUm, ...
                'framesPerWindow',st.fpw,'stepFrames',st.step,'nWindows',st.nW,'windowRanges',st.win, ...
                'grid',st.grid,'SF_umPerPx',st.SF,'FOV_um',st.FOV,'binNm',st.binNm, ...
                'totalDetections',st.nAll,'trackedLocs',st.nDet,'handRejectedTracksExcluded',st.nBlank, ...
                'nSites',size(rows,1));
            fid2=fopen(fullfile(csDir,[base '_CSsites_provenance.json']),'w');
            fprintf(fid2,'%s', jsonencode(prov,'PrettyPrint',true)); fclose(fid2);
        catch, end
        % --- per-site stats CSV (p, enrichment, #tracks, #locs, stability) for the record ---
        try
            fid3=fopen(fullfile(csDir,[base '_CSsites_stats.csv']),'w'); sidx=0;
            fprintf(fid3,'site,window,x_px,y_px,mito,manual,peak,pval,enrich,nLocs,nTracks,stability,dwell_pct,area_um2\n');
            for w=1:st.nW, P=st.sites{w};
                for i=1:size(P,1), sidx=sidx+1;
                    % %.10g, not %.4g. These columns are READ BACK: a saved cell is redisplayed
                    % from this file, so a site whose enrichment was 16.549 came back as 16.55 and
                    % then printed as 16.6 where it had read 16.5 a moment earlier. A number that
                    % changes when you save and reopen is a number nobody can check anything
                    % against, and the loss was invisible until the density got fine enough to put
                    % values near a rounding boundary.
                    fprintf(fid3,'%d,%d,%.4f,%.4f,%d,%d,%.10g,%.10g,%.10g,%g,%g,%.10g,%.10g,%.10g\n', sidx,w, ...
                        P(i,SC.x),P(i,SC.y),P(i,SC.flag),P(i,SC.manual),P(i,SC.peak),P(i,SC.pval), ...
                        P(i,SC.enr),P(i,SC.nloc),P(i,SC.ntrk),P(i,SC.stab),P(i,SC.dwell),P(i,SC.area));
                end
            end
            fclose(fid3);
        catch, end
        % What is on disk just changed: re-read it, and the picks on screen are no longer "unsaved".
        if isKey(st.savedInfo, base), remove(st.savedInfo, base); end
        if isKey(st.savedCount, base), remove(st.savedCount, base); end
        if isKey(st.stash, base), remove(st.stash, base); end
        refreshCellRow(st.ci);
        set(lbl,'Text',sprintf('✓ Saved %d site(s)/%d windows → %s_CSsites.txt + _CSsites_stats.csv + _CSsites_provenance.json + Density_%s_CSwindows.mat', size(rows,1), st.nW, base, base));
      catch ME
        set(lbl,'Text',['Save failed: ' ME.message]);
      end
    end

    % ---- helpers ----
    function s=statusText()
        pct = tern(st.nAll>0, 100*st.nDet/max(st.nAll,1), 100);
        % Say so IN the status line whenever the panel cap has cut the movie short — a warning on the
        % console is easy to miss, and every number in this window is then partial.
        wtxt = sprintf('%d windows', st.nW);
        if isfield(st,'nWwanted') && st.nWwanted > st.nW
            wtxt = sprintf('%d of %d windows ⚠ frames %d+ NOT analysed', st.nW, st.nWwanted, st.dropFrom);
        end
        rej = ''; if st.nBlank > 0, rej = sprintf(' minus %d hand-rejected track(s)', st.nBlank); end
        s=sprintf('%s · detections %d · density from tracked %d (%.0f%%)%s · %s · %s', ...
            char(st.Tracks(st.ci).file), st.nAll, st.nDet, pct, rej, wtxt, ...
            tern(st.haveMD,'mito from MITODIST','no MITODIST'));
        % A derived support is reported, never silent: the background denominator was estimated from
        % the same localizations the sites are found in, and a reader of the numbers must know.
        if ~isempty(st.supportWhy), s = sprintf('%s · ⚠ %s', s, st.supportWhy); end
    end
    function n=totalSites(), n=0; for w=1:st.nW, n=n+size(st.sites{w},1); end, end
    function drawThumbAll(), for w=1:st.nW, drawThumb(w); end, end
    function rgb=densRGB(D,clip)
        pk=max(D(:)); if ~(pk>0), pk=1; end
        idx=uint8(round(255*min(max(D,0)/(clip*pk),1))); rgb=ind2rgb(idx,turbo(256));
    end
    function col=flagCol(fl)
        col=zeros(numel(fl),3); for i=1:numel(fl), if fl(i)==1, col(i,:)=[1 0.2 0.9]; else, col(i,:)=[0.1 0.85 1]; end, end
    end
    function drawMaskBnd(ax, mask, col)
        % organelle boundary as line(s) — robust on a uiaxes (unlike contour with 'HitTest')
        if isempty(mask) || ~any(mask(:)), return; end
        try, B = bwboundaries(mask,'noholes'); catch, return; end
        for bi=1:numel(B), bb=B{bi}; plot(ax, bb(:,2), bb(:,1), '-','Color',col,'LineWidth',1.1,'HitTest','off'); end
    end
end

% -------------------------------------------------------------------------
function v=getf(s,f,d), if isstruct(s)&&isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end

function c = chanColour(key, idx)
%CHANCOLOUR  Contour colour for a channel in THIS panel. ER green and mito magenta are pinned to the
% values it has always drawn — a reader who knows the figures must not have to relearn them. Every
% other channel takes the shared rota, so the picker and the dwell overlay agree about what a new
% channel looks like even though their pinned pairs differ.
c = cs_channel_colour(key, idx, struct('er',[0.25 1.00 0.50], 'mito',[1.00 0.30 0.85]));
end

function s = chanBoxLabel(F)
%CHANBOXLABEL  Checkbox text for a channel. Short enough for the control strip: the label as
% declared, lower-cased for anything that is not an initialism, so 'ER' stays 'ER' and 'Mito'
% renders as the 'mito' this panel has always shown.
s = char(F.label);
if isempty(s), s = char(F.key); end
if ~strcmp(s, upper(s)), s = lower(s); end
end

function y=tern(c,a,b), if c, y=a; else, y=b; end, end
function q=cs_quantile_(x,p)
x=sort(x(:)); n=numel(x);
if n==0, q=Inf; return; end
if n==1, q=x(1); return; end
h=(n-1)*min(max(p,0),1)+1; lo=floor(h); q=x(lo)+(h-lo)*(x(min(lo+1,n))-x(lo));
end
