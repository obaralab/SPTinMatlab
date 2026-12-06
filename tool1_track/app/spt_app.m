function fig = spt_app(projectFolder)
%SPT_APP  Single-particle "Track" tool (Tool 1 of 4): match -> detect -> track -> filter -> export.
%
% Upstream of the existing SPT_ContactSites_Pipeline analysis app. Takes three input folders
% (single-particle TIFF, ER segmentation, mito segmentation), matches cells, and (as tabs are
% added) detects + tracks + FILTERS (by track length / displacement), then exports
% <base>_tracks_filtered.xml + <base>_spots_filtered.csv (with per-spot MITO_DIST_UM) — the exact
% contract Tool 2's build_trackstruct reads. Note this tool only FILTERS; curation proper (density,
% step-variance, per-track inspection) is Tool 2's job, so nothing here calls itself curation.
%
%   spt_app              % opens the app on the Match files tab
%   spt_app(folder)      % opens it on that project, as if picked with Project folder → Pick…: fills
%                        % the folders, scans, and opens the Detect tab on the first cell. A two-colour
%                        % project with one file per colour (ch1/ and ch2/, no spt/) works too.

% ---- shared app state (nested functions below share this workspace) ----
matched = struct('key',{},'spt',{},'erSeg',{},'mitoSeg',{},'ok',{},'use',{});  % matched cells
hasEr = false; hasMi = false;                                                   % whether ER/mito folders were given
ADVROW = 38; ADVH0 = 200; ADVH1 = 242;   % advanced row height, and the panel height with it shut / open
% THE DEFAULTS a fresh session starts from, in one place (set 2026-12-02 from the settings that worked
% on the 261104 two-colour HaloTag-VAPB cells): Top 20 %, multi-frame detection, the motion linker
% at Balanced with gaps up to 4 frames and 0.5 um reach, tracks of 50+ frames, crowding at most 3
% neighbours within 2 um. Every one is still a control you change per run.
DEF = struct('topPct',20, 'diamUm',0.5, 'detector','Multi-frame', 'linker','Motion model', 'pKeep',0.9999, ...
             'linkUm',0.5, 'gapUm',1.4, 'maxGap',4, 'mode','ER-penalty', 'lambda',3, ...
             'minLen',50, 'minDispUm',0, 'crowdMax',3, 'crowdUm',2);

% Calibration is PER CELL — see cellCalib(). These two are the FALLBACK: what a cell that can supply
% nothing of its own is run with, recorded as such in the log and in that cell's _settings.txt. They
% used to be "the calibration", one pair of numbers applied to every cell in the batch, which
% mis-scaled every µm coordinate and every diffusion coefficient for cells acquired on another rig.
% No number is written here: they come from cs_calib.mat (spt_default_calib), set once the toolkit
% is on the path below. NaN when no cs_calib.mat gives one - a cell with nothing of its own is then
% refused rather than run on a scale from another rig.
FB_PXUM_0 = NaN; FB_DTS_0 = NaN;             % the toolkit's config/cs_calib.mat
FBPXUM = NaN; FBDTS = NaN;                   % panel fallback: µm/px, s/frame (re-seeded per project)
dCal = struct('pixUm',NaN,'dt_s',NaN,'srcPx','panel','srcDt','panel');   % the DETECT cell's own
cCal = dCal;                                 % the FILTER cell's own — selected independently of it
eCalPx=[]; eCalDt=[]; ddUnits=[];            % calibration edit fields + overview-units toggle (top bar)
ovUnits='um';                                % kept/removed track-map units ('um'|'px')
% Detect-tab handles + state (the Match tab's Scan refreshes the cell list)
ddCell=[]; spnDiam=[]; spnPct=[]; sldFrame=[]; eFrameNum=[]; lblDet=[]; axPrev=[]; axHist=[]; axRate=[];
spnVidA=[]; spnVidB=[]; spnVidEvery=[]; spnVidFps=[]; lblVid=[];   % Detect-tab video export
spnTvA=[]; spnTvB=[]; spnTvEvery=[]; spnTvFps=[]; chkTvSpots=[]; lblTvid=[];   % Track-tab video export
spnRidge=[]; spnSize=[]; spnAlign=[]; ddBleed=[]; ddBleedBg=[]; dBleedBG=[]; dBleedKey=''; ddThrFrom=[]; btnAdv=[]; lblAdvWhy=[]; advG=[]; advRow=[]; advOpen=false; detSkelPg=-1; detSkelIm=[]; ddDeint=[]; ddSegEvery=[]; lblSegEvery=[];   % interleaved-acquisition controls (Detect tab)
ddChan=[]; spnChanDt=[]; trackChans=[];   % the tracked colours of this project, and which one this run is
inProjDir = '';                           % the dataset folder opened on the Match tab (its channels.json)
openProjFcn=[];                          % opens a project folder (the Match tab's Pick…, or spt_app(folder))
colKey=''; colUi=struct(); rescanFcn=[];   % the colour whose Detect settings are on the cells now; the others' Detect-tab policy
ddChanTrk=[]; cbAllCol=[]; btTwoCol=[]; lblCol=[];   % the Track tab's colour row
ddThrMode=[]; spnQual=[]; lblQual=[]; spnAuto=[]; dAuto=[];   % threshold mode: Top % (percentile) vs Quality ≥ (absolute DoG-quality gate)
dCell=0; dInfo=[]; dNfr=0; dTrunc=false; dTruncN=NaN; dPool=zeros(0,1); hRateMk=[]; dRateF=[]; dRateC=[]; dRateCache=[]; imW=0; imH=0;
sldCMin=[]; sldCMax=[]; btnPlay=[]; playTimer=[];               % contrast sliders + play button/timer
dispLo=0; dispHi=1; gMin=0; gMax=1; dLastIm=[]; dLastShow=[]; dLastLeak=false; dLastXY=zeros(0,3); dLastRej=zeros(0,3);   % display range + cached frame/detections
autoThr=[];   % ImageJ B&C auto-threshold; halves on repeated Auto, resets on frame/cell change
dLastOff=false(0,1);   % per-detection off-ER flag for the cached frame
erNfr=[];              % ER stack page count, cached per cell (imfinfo is O(pages))
chkOrgEr=[]; ddOrgEr=[]; chkOrgMi=[]; ddOrgMi=[]; lblOrg=[];   % organelle overlay, and which value IS the organelle
orgMask=[]; orgNpg=[];   % Detect-tab overlay caches: page masks (path|page|value) and page counts (path)
gStack=[];    % per-cell intensity stats + pooled sample (stack_stats) — Auto works on this, not one frame
% Track-tab handles + state
ddLinker=[]; ddEnd=[]; ddDetMode=[]; eTimes=[]; spnLink=[]; spnGap=[]; spnInt=[]; ddMode=[]; spnLam=[]; eProj=[]; lblTrk=[]; lblTrkDet=[]; txtLog=[]; trkBusy=false; spnSampN=[]; playerCtl=[];
btR=[]; btB=[]; btPct=[]; btExp=[]; btExpAll=[]; erModeTouched=false;   % the four action buttons — setBusy() drives their look
% Filter handles + state — live in the "Track & filter" tab. NOTE: Tool 1 only FILTERS (length /
% displacement); curation proper is Tool 2's job, so user-facing text here says "filter".
tblTrk=[]; tblIds=[]; spnCrowd=[]; spnCrowdR=[]; ddCur=[]; spnMinLen=[]; spnMinDisp=[]; axCur=[]; axCurTrk=[]; lblCur=[]; curC=[]; dCurCell=0;
exptCtl=[];   % shared multi-folder / condition experiment panel (spt_experiment_panel) — Experiment tab

% ---- path: the shared Experiment panel and its folder scanner are in tool2_analyze ----
here_ = fileparts(fileparts(mfilename('fullpath')));            % .../tool1_track (this file is in tool1_track/app)
addpath(fileparts(here_)); spt_setup();                         % the toolkit's top folder, then every tool
fbCal0 = spt_default_calib('');                                 % the fallback, from config/cs_calib.mat
FB_PXUM_0 = fbCal0.pixUm; FB_DTS_0 = fbCal0.dt_s;
FBPXUM = FB_PXUM_0; FBDTS = FB_DTS_0;
dCal.pixUm = FBPXUM; dCal.dt_s = FBDTS; cCal = dCal;

% ---- window + tab group ----
fig = uifigure('Name','SPT Track — match · detect · track · filter · export', ...
    'Position',[80 80 1120 720]);
fig.CloseRequestFcn = @(s,e) onClose();
gl = uigridlayout(fig,[2 1],'RowHeight',{32,'1x'},'Padding',[8 8 8 8],'RowSpacing',6);
top = uigridlayout(gl,[1 10],'ColumnWidth',{'1x',86,66,110,66,58,10,90,64,60}, ...
    'Padding',[0 0 0 0],'ColumnSpacing',6);
uilabel(top,'Text','SPT Track — Tool 1 of 4','FontWeight','bold','FontColor',[0.25 0.25 0.3]);
uilabel(top,'Text','Pixel (µm/px)','HorizontalAlignment','right');
eCalPx = uieditfield(top,'numeric','AllowEmpty','on','Value',calField(FBPXUM,[1e-4 10]),'ValueDisplayFormat','%.5g','Limits',[1e-4 10], ...
    'Tooltip','µm per pixel for the CELL selected in the Detect tab — resolved from that cell; edit to override it.', ...
    'ValueChangedFcn',@(s,e) onCalChange('px'));
uilabel(top,'Text','Frame interval (s)','HorizontalAlignment','right');
eCalDt = uieditfield(top,'numeric','AllowEmpty','on','Value',calField(FBDTS,[1e-6 3600]),'ValueDisplayFormat','%.5g','Limits',[1e-6 3600], ...
    'Tooltip',['Seconds per frame for the CELL selected in the Detect tab. Auto reads it from that ' ...
               'cell''s TIFF (ImageJ ''finterval''). The upper limit matches what the reader accepts, ' ...
               'so a slow timelapse cannot throw here.'], ...
    'ValueChangedFcn',@(s,e) onCalChange('dt'));
uibutton(top,'Text','Auto','Tooltip',['Re-read THIS CELL''s calibration from its own TIFF: pixel ' ...
    'size, frame interval, and the display range Fiji saved. Understands ImageJ/Fiji files, where ' ...
    'the scale is in XResolution and the unit is in the ImageDescription text block. It applies to ' ...
    'the selected cell only — every other cell keeps its own.'], ...
    'ButtonPushedFcn',@(s,e) onCalAuto());
uilabel(top,'Text','Map axes','HorizontalAlignment','right');
ddUnits = uidropdown(top,'Items',{'µm','px'},'ItemsData',{'um','px'},'Value',ovUnits, ...
    'Tooltip','Units for the kept/removed track map in the Track & filter tab.', ...
    'ValueChangedFcn',@(s,e) onUnits());
uibutton(top,'Text','❓ Help','Tooltip','Open the SPTinMatlab pipeline help guide in your browser.', ...
    'ButtonPushedFcn',@(s,e) onHelp());
tg = uitabgroup(gl); tg.Layout.Row = 2;

% Experiment FIRST: conditions and the cell inventory are what you set up before anything else,
% and the same panel is tab 1 in all three tools so the manifest is always in the same place.
tExpt = uitab(tg,'Title','1 · Experiment');
buildExperimentTab(tExpt);
tMatch = uitab(tg,'Title','2 · Match files');
buildMatchTab(tMatch);
tDetect = uitab(tg,'Title','3 · Detect');
buildDetectTab(tDetect);
tTrack = uitab(tg,'Title','4 · Track & filter');
buildTrackTab(tTrack);
tg.SelectedTab = tMatch;   % ...but open on Match files: that is where a fresh session starts
if nargin >= 1 && ~isempty(projectFolder)   % spt_app(folder): open that project, then its first cell
    d = char(projectFolder);
    if startsWith(d, '~'), d = [getenv('HOME') d(2:end)]; end
    if ~isfolder(d), delete(fig); error('spt_app:noFolder', 'No such folder: %s', d); end
    if isempty(regexp(d, '^([/\\]|[A-Za-z]:)', 'once')), d = fullfile(pwd, d); end   % absolute, so a relative name still finds tracks/
    openProjFcn(d);
    if ~isempty(matched), tg.SelectedTab = tDetect; end
end

% ======================= nested functions =======================
    function buildExperimentTab(parent)
        % The SHARED experiment/condition panel (same component Tools 2 + 3 embed). Placing it here
        % lets conditions be defined UP FRONT — before tracking — and its scanner enumerates cells
        % straight from the raw movies. Pick a project in the Match tab (or Add folder here) to fill it.
        if exist('spt_experiment_panel','file') ~= 2
            uilabel(parent,'Text','spt_experiment_panel.m not found (expected in tool2_analyze/app).', ...
                'Position',[20 20 600 22]); return;
        end
        opts = struct('tool','track'); opts.seedFolders = {};   % assign after (struct('f',{}) makes an empty struct)
        exptCtl = spt_experiment_panel(parent, opts);
    end
    function buildMatchTab(parent)
        rescanFcn = @() onScan();            % so declaring two colours in two files can list each cell once
        g = uigridlayout(parent,[8 3],'RowHeight',{30,30,30,30,30,30,24,'1x'}, ...
            'ColumnWidth',{170,'1x',96},'Padding',[10 10 10 10],'RowSpacing',6,'ColumnSpacing',8);

        uilabel(g,'Text','Project folder','HorizontalAlignment','right', ...
            'Tooltip','Pick a dataset folder; its spt (or spt1 + spt2) / er_seg / mito_seg subfolders auto-fill (each still overridable), and output tracks/ are written here too.');
        eProjIn = uieditfield(g,'text','Placeholder','dataset folder containing spt/ (or spt1/ + spt2/), er_seg/, mito_seg/');
        uibutton(g,'Text','Pick…','FontWeight','bold','ButtonPushedFcn',@(s,e) onPickProjectIn());

        uilabel(g,'Text','SPT 1 folder (required)','HorizontalAlignment','right');
        eSpt = uieditfield(g,'text','Placeholder','folder of single-particle .tif stacks');
        uibutton(g,'Text','Pick…','ButtonPushedFcn',@(s,e) pick(eSpt));

        uilabel(g,'Text','SPT 2 folder (2nd colour)','HorizontalAlignment','right', ...
            'Tooltip',['Optional. The same cells imaged in a second colour, each under the SAME file name ' ...
                       'as in the SPT 1 folder. Scan then offers both colours, each with its own ' ...
                       'threshold, and saves the pair with the project. Both colours use the cell''s ' ...
                       'ER and mito masks.']);
        eSpt2 = uieditfield(g,'text','Placeholder','optional: the same cells in a second colour, same file names (e.g. spt2/)');
        uibutton(g,'Text','Pick…','ButtonPushedFcn',@(s,e) pick(eSpt2));

        uilabel(g,'Text','ER seg folder (optional)','HorizontalAlignment','right');
        eEr = uieditfield(g,'text','Placeholder','ilastik ER masks — enables the ER-penalty and ER-geodesic link modes');
        uibutton(g,'Text','Pick…','ButtonPushedFcn',@(s,e) pick(eEr));

        uilabel(g,'Text','Mito seg folder (optional)','HorizontalAlignment','right');
        eMi = uieditfield(g,'text','Placeholder','ilastik mito masks — enables per-spot mito distance');
        uibutton(g,'Text','Pick…','ButtonPushedFcn',@(s,e) pick(eMi));

        uilabel(g,'Text','Strip regex','HorizontalAlignment','right', ...
            'Tooltip',['Extra token stripped from names so SPT matches the seg files. LEAVE BLANK ' ...
                       'to read it from the file names — Scan reports which token it used. Type one ' ...
                       'only to override that.']);
        eStrip = uieditfield(g,'text','Placeholder','blank = derive it from the file names');
        uibutton(g,'Text','Scan','FontWeight','bold','BackgroundColor',[0.18 0.45 0.70], ...
            'FontColor','w','ButtonPushedFcn',@(s,e) onScan());

        lbl = uilabel(g,'Text','Pick a project folder (auto-fills the 3 subfolders), or set them individually, then Scan.','FontColor',[0.45 0.45 0.45]);
        lbl.Layout.Row = 7; lbl.Layout.Column = [1 3];

        tbl = uitable(g,'ColumnName',{'use','cell','SPT','ER-seg','Mito-seg','status'}, ...
            'ColumnEditable',[true false false false false false], ...
            'ColumnWidth',{40,220,50,70,80,'auto'},'RowName',{});
        tbl.Layout.Row = 8; tbl.Layout.Column = [1 3];
        tbl.CellEditCallback = @(s,e) onUseEdit(e);

        % --- callbacks (nested: share matched/hasEr/hasMi + the handles above) ---
        function onScan()
            sptD = strtrim(eSpt.Value); erD = strtrim(eEr.Value);
            miD  = strtrim(eMi.Value);  strip = strtrim(eStrip.Value);
            if isempty(sptD) || ~isfolder(sptD)
                lbl.Text = 'Pick a valid SPT folder first.'; lbl.FontColor = [0.75 0.1 0.1];
                tbl.Data = {}; matched = matched([]); return;
            end
            sp2 = strtrim(eSpt2.Value);
            if ~isempty(sp2)                         % a second colour, in its own folder
                msg = declareFolders(sptD, sp2);
                if ~isempty(msg), lbl.Text = msg; lbl.FontColor = [0.75 0.1 0.1]; tbl.Data = {}; matched = matched([]); return; end
            end
            hasEr = ~isempty(erD); hasMi = ~isempty(miD);
            if hasEr && ~isfolder(erD), lbl.Text='ER seg folder not found.'; lbl.FontColor=[0.75 0.1 0.1]; return; end
            if hasMi && ~isfolder(miD), lbl.Text='Mito seg folder not found.'; lbl.FontColor=[0.75 0.1 0.1]; return; end

            % A BLANK field means derive the token. It used to default to '_VAPB', which silently
            % resolved no segmentations at all on any dataset named otherwise — the live data here
            % is '_C3'. Tool 2 was fixed for this; Tool 1 kept the literal and never called
            % spt_channel_token. A typed value still wins outright: the field is an override, not a
            % setting, so re-scanning a different project re-derives instead of carrying a stale one.
            if isempty(strip)
                [c, tokUsed, tokWhy, stripRe] = matchDerived(sptD, erD, miD);
            else
                c = spt_match(sptD, erD, miD, strip);
                tokUsed = strip; tokWhy = 'strip regex as typed'; stripRe = strip;
            end
            for k = 1:numel(c)
                c(k).use = true; c(k).diamUm = DEF.diamUm; c(k).keepPct = DEF.topPct; c(k).thrAbs = [];
                % Carry HOW this cell was matched onto the cell record, so spt_write_settings can
                % record it beside the detection and tracking parameters. Without it the decision
                % died with the scan: Tools 2 and 3 had to re-derive the token from the file names,
                % which only works when the segmentation names are prefixes of the SPT names. A
                % regex typed here because the naming is unusual was unrecoverable downstream.
                c(k).chanTok = tokUsed;      % human-readable, e.g. '_C3'
                c(k).sptScan = c(k).spt;     % the file the scan found; each colour's stack is derived from it
                c(k).stripRe = stripRe;      % the regex actually passed to spt_match
                % thrMode/qualThr left UNSET at init: a run gives every cell the Detect tab's threshold
                % setting (resolveDetThr), so "Auto" or "Quality ≥ X" applies to every ticked cell.
            end
            c = dropColourTwins(c);              % two colours in two files: one cell, listed once
            colKey = ''; colUi = struct();       % fresh cells carry no colour's settings yet
            matched = c;
            if isempty(c)
                lbl.Text = 'No .tif stacks found in the SPT folder.'; lbl.FontColor = [0.75 0.1 0.1];
                tbl.Data = {}; return;
            end

            D = cell(numel(c), 6);
            for k = 1:numel(c)
                erCell = markCell(hasEr, ~isempty(c(k).erSeg));
                miCell = markCell(hasMi, ~isempty(c(k).mitoSeg));
                D(k,:) = {true, c(k).key, '✓', erCell, miCell, tern(c(k).ok,'usable','no SPT')};
            end
            tbl.Data = D;
            nEr = sum(arrayfun(@(x) ~isempty(x.erSeg), c));
            nMi = sum(arrayfun(@(x) ~isempty(x.mitoSeg), c));
            % NO ER SEGMENTATION -> Euclidean linking, chosen here rather than downgraded per cell.
            % The engine already falls back (spt_process_cell forces 'euclid' when the ER mask is
            % missing), so the tracks were never wrong — but the dropdown kept saying 'ER-penalty',
            % every cell recorded a DOWNGRADED mode in its settings file, and the run log implied a
            % mode that never ran. Across a large batch that is 93 lines of provenance describing
            % something that did not happen. Only touched when the user has not already moved it.
            if nEr == 0 && ~isempty(ddMode) && isgraphics(ddMode) && ~erModeTouched
                if ~strcmp(ddMode.Value,'Euclidean')
                    ddMode.Value = 'Euclidean';
                    logLine('No ER segmentations matched — link mode set to Euclidean (the ER modes need one).');
                end
            end
            fillChanList();      % the project's tracked colours, now that we know which project
            lbl.Text = sprintf('%d cell(s): SPT %d, ER-seg %s, mito-seg %s · token %s (%s).', ...
                numel(c), numel(c), ...
                tern(hasEr, sprintf('%d/%d', nEr, numel(c)), 'off'), ...
                tern(hasMi, sprintf('%d/%d', nMi, numel(c)), 'off'), ...
                tern(isempty(tokUsed), '(none)', ['"' tokUsed '"']), tokWhy);
            % Amber, not green, when nothing resolved: with both seg folders set and zero matches the
            % naming convention is wrong, and that used to look identical to a successful scan.
            if (hasEr || hasMi) && nEr == 0 && nMi == 0
                lbl.FontColor = [0.6 0.4 0.1];
            else
                lbl.FontColor = [0.2 0.5 0.2];
            end
            seedPanelFallback();                 % seed the FALLBACK only — each cell resolves its own
            refreshDetectCells();                % populate the Detect tab's cell list (resolves cell 1's calibration)
            refreshCurateCells();                % populate the filter cell list
        end

        function [best, tok, why, re] = matchDerived(sptD, erD, miD)
            % The same ladder Tool 2 uses (spt_analyze_app onPickProject): the token READ from the
            % file names first, then the legacy '_VAPB', then nothing — each scored by how many
            % cells actually resolved a segmentation, so the winner is decided by the files rather
            % than by a default. The derived token is anchored and escaped; '_VAPB' is passed raw,
            % as it always was, because anchoring would defeat the infix case it exists for.
            % Seed with the strip-nothing case rather than []: it always succeeds when the SPT
            % folder is valid (the caller has already checked), so `best` is a STRUCT ARRAY from
            % here on. Returning a double [] would quietly change the class of `matched`.
            best = spt_match(sptD, erD, miD, '');
            tok  = ''; why = 'names match with nothing stripped';
            re   = '';                       % the REGEX that won, not just its human-readable token
            nBest = nResolved(best);
            % The project's own channels.json, when it has one, says how ITS mask names end
            % ('_ER_matched_seg', say): the same suffixes Tools 2 and 3 read, tried first.
            spec = projectSegSpec(erD, miD);
            if ~isempty(spec)
                try
                    mq = spt_match(sptD, spec, '');
                    nq = nResolved(mq);
                    if nq > nBest, nBest = nq; best = mq; why = 'mask names end as channels.json says'; end
                catch
                end
            end
            cands = {};
            try
                [t0, ti] = spt_channel_token(sptD, erD, miD);
                if ~isempty(t0), cands{end+1} = {['(?:' regexptranslate('escape',t0) ')$'], t0, ti.why}; end
            catch
            end
            cands{end+1} = {'_VAPB', '_VAPB', 'legacy _VAPB token'};
            for q = 1:numel(cands)
                try mq = spt_match(sptD, erD, miD, cands{q}{1}); catch, continue; end
                nq = nResolved(mq);
                if nq > nBest, nBest = nq; best = mq; tok = cands{q}{2}; why = cands{q}{3}; re = cands{q}{1}; end
            end
            if nBest <= 0, why = 'no ER/mito matched any naming convention'; end
        end

        function msg = declareFolders(f1, f2)
            % Colour 1 in f1, colour 2 in f2, the same cell under the same file name in each. Saved in
            % the project's tracked_channels.json - unless the project already says exactly this
            % (spt1/ + spt2/ need no file) - so every tool, and the next session, finds the pair.
            msg = '';
            d = projDir();
            if isempty(d), d = strtrim(eProjIn.Value); if ~isempty(d) && ~isempty(eProj) && isgraphics(eProj), eProj.Value = d; end, end
            if isempty(d), msg = 'Pick the project folder first: the two colours are saved with it.'; return; end
            if ~isfolder(f2), msg = 'SPT 2 folder not found.'; return; end
            if sameDir(f1, f2), msg = 'SPT 1 and SPT 2 are the same folder: put the second colour''s movies in a folder of their own.'; return; end
            if sameDir(spt_movie_folder(d, 1), f1) && sameDir(spt_movie_folder(d, 2), f2), return; end
            [~, n1] = fileparts(f1); [~, n2] = fileparts(f2);
            k1 = colourKey(n1, 'c1'); k2 = colourKey(n2, 'c2');
            if strcmp(k1, k2), k1 = 'c1'; k2 = 'c2'; end
            F1 = f1; F2 = f2;                                           % absolute, unless both are
            if sameDir(fileparts(f1), d) && sameDir(fileparts(f2), d), F1 = n1; F2 = n2; end   % project subfolders
            C = [struct('key',k1,'label',n1,'stride',1,'offset',0,'dt_s',NaN,'file','','folder',F1), ...
                 struct('key',k2,'label',n2,'stride',1,'offset',0,'dt_s',NaN,'file','','folder',F2)];
            try, spt_tracked_channels('save', d, C); catch ME, msg = ['Could not save the two colours: ' ME.message]; end
        end

        function spec = projectSegSpec(erD, miD)
            % ER and mito as the project's channels.json declares them (folder, name ending), for
            % the folders on the Match tab. [] when the project has no channels.json.
            spec = [];
            d = strtrim(eProjIn.Value); if isempty(d), d = projDir(); end
            if isempty(d) || exist('cs_channel_config', 'file') ~= 2, return; end
            try, [ch, ci] = cs_channel_config(d); catch, return; end
            if strcmp(ci.source, 'default'), return; end
            sfx = @(k, dflt) pickSuffix(ch, k, dflt);
            spec = struct('key', {'er', 'mito'}, 'dir', {erD, miD}, ...
                'suffix', {sfx('er', '_(2_TA_BC|er_mip|er)'), sfx('mito', '_(3_TA_BC|mito_mip|ch1_mito|mito)')});
        end

        function n = nResolved(m)
            % How many cells this candidate actually paired with a segmentation — the only thing
            % worth scoring a naming convention on.
            n = 0;
            if isempty(m), return; end
            n = sum(arrayfun(@(x) ~isempty(x.erSeg) || ~isempty(x.mitoSeg), m));
        end

        function onUseEdit(e)
            if isempty(e.Indices) || e.Indices(2) ~= 1, return; end   % only the 'use' checkbox column
            r = e.Indices(1);
            if r >= 1 && r <= numel(matched), matched(r).use = logical(e.NewData); end
        end

        function onPickProjectIn()
            start = pwd; if ~isempty(eProjIn.Value) && isfolder(eProjIn.Value), start = eProjIn.Value; end
            d = uigetdir(start, 'Pick the project / dataset folder');
            if isequal(d, 0), return; end
            openProject(d);
        end

        function openProject(d)
            eProjIn.Value = d; inProjDir = d;
            % auto-fill the three input subfolders (each still overridable via its Pick button)
            % A two-colour project with one file per colour keeps each colour's movies in its own
            % folder (spt1/ + spt2/, or the ch1/ named by tracked_channels.json). Scanning the first
            % colour's folder lists each cell once; the other colour's file is found from it. Only
            % without one is it spt/. spt_movie_folder is the rule every tool uses.
            [sp, Cp] = spt_movie_folder(d);
            sp2 = ''; if numel(Cp) >= 2, sp2 = spt_movie_folder(d, 2); end     % colour 2's own folder
            if strcmp(sp2, sp), sp2 = ''; end
            % The mask folders: the project's channels.json when it names them (as Tools 2 and 3
            % read it), else er_seg/ and mito_seg/.
            er = maskFolder(d, 'er', {'er_seg','erseg'}); mi = maskFolder(d, 'mito', {'mito_seg','mitoseg'});
            if ~isempty(sp), eSpt.Value = sp; end
            eSpt2.Value = sp2;                                             % '' for a one-colour project
            if ~isempty(er), eEr.Value  = er; end
            if ~isempty(mi), eMi.Value  = mi; end
            if ~isempty(eProj) && isgraphics(eProj), eProj.Value = d; end   % output project = the same folder
            % SPT frames per ER/mito page, as the project's channels.json declares it (every tool
            % reads the same field). A project that declares nothing starts on 'auto'.
            if ~isempty(ddSegEvery) && isgraphics(ddSegEvery)
                kd = spt_frames_per_mask_page(d);
                if ~isempty(kd) && ~any(strcmp(ddSegEvery.ItemsData, num2str(kd)))
                    ddSegEvery.Items{end+1} = sprintf('%d SPT frames', kd); ddSegEvery.ItemsData{end+1} = num2str(kd);
                end
                if isempty(kd), ddSegEvery.Value = 'auto'; else, ddSegEvery.Value = num2str(kd); end
            end
            % The manifest lives WITH the project: load <project>/experiment_details.mat if it is
            % there and keep saving to it, so conditions set in any tool are already here next time.
            try, if ~isempty(exptCtl) && isstruct(exptCtl) && isfield(exptCtl,'setAutoPath')
                    exptCtl.setAutoPath(d);
                 end, catch, end
            try, if ~isempty(exptCtl) && isstruct(exptCtl), exptCtl.addFolder(d); end, catch, end   % add to the Experiment manifest
            if ~isempty(sp)
                onScan();                                                  % auto-scan when SPT was found
            else
                lbl.Text = 'No spt/ subfolder found — set the SPT folder manually.'; lbl.FontColor = [0.6 0.4 0.1];
            end
        end
        openProjFcn = @(d) openProject(d);   % so spt_app(folder) can open a project at start
    end

    function pick(field)
        start = pwd; if ~isempty(field.Value) && isfolder(field.Value), start = field.Value; end
        d = uigetdir(start, 'Pick a folder');
        if isequal(d, 0), return; end
        field.Value = d;
    end

    % ---------------- Tab 2: Detect (interactive per-file threshold) ----------------
    function buildDetectTab(parent)
        % Row 5 holds a NESTED grid, whose own minimum height is larger than a plain 26-px control
        % row — give it the extra explicitly, and the panel the room for it, or its widgets are
        % clipped by the panel edge.
        % The interleaved-acquisition controls live on their own row, COLLAPSED by default. They
        % exist for one uncommon layout — two channels alternating in one stack, an organelle
        % channel at a lower rate — and most projects have one frame of each per SPT frame and need
        % none of it. Six controls in front of everyone for that is the wrong default. The row
        % opens itself when the cell actually looks like it needs them (see advAutoShow).
        g = uigridlayout(parent,[3 1],'RowHeight',{ADVH0,22,'1x'},'Padding',[8 8 8 8],'RowSpacing',6);
        % Row 7 is the collapsible advanced block (height 0 until disclosed); row 8 is the video
        % export, which sits under it and so reads as the last thing you do on this tab.
        cp = uigridlayout(g,[8 6],'RowHeight',{26,26,26,26,26,22,0,26},'ColumnWidth',{56,'1x',96,66,52,66}, ...
            'Padding',[0 0 0 0],'RowSpacing',4,'ColumnSpacing',6);
        advG = g;   % the outer grid, whose first row height follows the disclosure
        % row 1: cell / diameter / top-%
        p(uilabel(cp,'Text','Cell','HorizontalAlignment','right'),1,1);
        % The cell and, beside it, WHICH COLOUR of it is shown - in plain sight, not in the collapsed
        % interleaved row, because with two colours it is the first thing to choose.
        cr = uigridlayout(cp,[1 3],'ColumnWidth',{'1x',48,190},'Padding',[0 0 0 0],'ColumnSpacing',6); p(cr,1,2);
        ddCell = uidropdown(cr,'Items',{'(scan first)'},'ValueChangedFcn',@(s,e) onDetCell());
        uilabel(cr,'Text','Colour','HorizontalAlignment','right', ...
            'Tooltip',['Which tracked colour is shown, detected and run. Each colour keeps its own ' ...
            'Detect settings (Top %, threshold, diameter), because two dyes do not have the same ' ...
            'signal-to-noise. "(single)" is the one-colour path and writes exactly the file names it ' ...
            'always did; a colour puts its key in the output names (<cell>__spt1_*), so the two sit ' ...
            'beside each other in tracks/. The Track tab''s Colour row is the same choice.']);
        ddChan = uidropdown(cr,'Tag','trackChan','Items',{'(single)'},'ItemsData',{0}, ...
            'ValueChangedFcn',@(s,e) onChanPick());
        p(uilabel(cp,'Text','Diameter (µm)','HorizontalAlignment','right'),1,3);
        spnDiam = uispinner(cp,'Limits',[0.1 3],'Value',DEF.diamUm,'Step',0.05,'ValueChangedFcn',@(s,e) onDetParam('diam')); p(spnDiam,1,4);
        p(uilabel(cp,'Text','Top %','HorizontalAlignment','right', ...
            'Tooltip','Keep the top X% of pooled candidates by DoG quality — the per-file threshold. Lower = stricter.'),1,5);
        spnPct = uispinner(cp,'Limits',[0.1 100],'Value',DEF.topPct,'Step',1,'ValueChangedFcn',@(s,e) onDetParam('pct')); p(spnPct,1,6);
        % row 2: threshold mode = percentile vs absolute DoG-quality gate (quality = the red line on the histogram)
        p(uilabel(cp,'Text','Threshold','HorizontalAlignment','right', ...
            'Tooltip',['Top %: keep the top X% of candidates per cell. Quality ≥: a FIXED DoG-quality ' ...
            'cut applied to every cell. Auto: the lowest threshold at which no more than the chosen ' ...
            '% of the spots are noise, the noise measured in each cell''s own frames ' ...
            '(spt_auto_threshold) - so every cell has the same share of false spots, whatever its ' ...
            'density or brightness. On simulated movies its F1 was within 0.003 of the best ' ...
            'possible in 4 of 6, where Top 40% ranged 0.49-0.90.']),2,1);
        ddThrMode = uidropdown(cp,'Items',{'Top %','Quality ≥','Auto (% noise)'},'ItemsData',{'pct','qual','auto'},'Value','pct', ...
            'ValueChangedFcn',@(s,e) onDetParam('mode')); p(ddThrMode,2,2);
        lblQual = uilabel(cp,'Text','Quality ≥','HorizontalAlignment','right','Enable','off', ...
            'Tooltip','Absolute DoG-quality threshold (same units as the histogram x-axis). Keeps spots with quality ≥ this value.'); p(lblQual,2,[3 5]);
        spnQual = uispinner(cp,'Limits',[0 1e6],'Value',0,'Step',1,'Enable','off','ValueChangedFcn',@(s,e) onDetParam('qual')); p(spnQual,2,6);
        spnAuto = uispinner(cp,'Limits',[0.1 20],'Value',1,'Step',0.5,'Visible','off','Tag','autoFalsePct', ...
            'Tooltip',['Auto threshold: the share of spots allowed to be noise, in %. 1% sat at the ' ...
            'best F1 on simulated movies of ordinary brightness; raise it for dim molecules.'], ...
            'ValueChangedFcn',@(s,e) onDetParam('auto')); p(spnAuto,2,6);
        % row 5 (built before the slider rows so the tab order reads left-to-right): the two
        % interleaved-acquisition controls. Both default to the shipped behaviour.
        % row 5: the disclosure itself, always visible and one line tall
        btnAdv = uibutton(cp,'Text','▸ interleaved acquisition & bleedthrough options', ...
            'HorizontalAlignment','left','BackgroundColor',[0.94 0.94 0.96], ...
            'Tooltip',['Options for a stack holding TWO channels alternating page by page, or an ' ...
            'organelle channel imaged at a lower rate than the particle channel. If your SPT, ER ' ...
            'and mito stacks all have the same number of frames you do not need any of this — the ' ...
            'defaults leave detection exactly as it was. The row opens on its own when a cell ' ...
            'looks like it needs it.'], 'ButtonPushedFcn',@(s,e) toggleAdv()); p(btnAdv,6,[1 3]);
        lblAdvWhy = uilabel(cp,'Text','','FontColor',[0.75 0.35 0.05]); p(lblAdvWhy,6,[4 6]);

        % Its own sub-grid: the outer columns are sized for the rows above, and these two labels do
        % not fit in them — 'Reject ridges' and 'SPT frames / organelle' both truncated to '...'.
        r5 = uigridlayout(cp,[1 20],'ColumnWidth',{58,46,50,46,46,46,52,92,64,92,52,92,84,70,60,92,58,104,54,'1x'}, ...
            'Padding',[0 0 0 0],'ColumnSpacing',6); p(r5,7,[1 6]);

        % ---- VIDEO: the preview, frame by frame, exactly as it is on screen ---------------------
        % Spots and segmentation over the raw frames is what this tab already draws; the only thing
        % missing was a way to sweep a range and record it. Writes what redrawDisplay() produces, so
        % the movie cannot disagree with what you checked by eye — including the contrast, the ring
        % colours and whichever overlays are ticked.
        r6 = uigridlayout(cp,[1 7],'ColumnWidth',{56,64,64,58,52,104,'1x'}, ...
            'Padding',[0 0 0 0],'ColumnSpacing',4); p(r6,8,[1 6]);
        uilabel(r6,'Text','Video','HorizontalAlignment','right');
        spnVidA = uispinner(r6,'Limits',[1 Inf],'Value',1,'RoundFractionalValues',true,'FontSize',9, ...
            'Tooltip','First frame of the range to record (in SPT frames, the same number the slider shows).');
        spnVidB = uispinner(r6,'Limits',[1 Inf],'Value',1,'RoundFractionalValues',true,'FontSize',9, ...
            'Tooltip','Last frame of the range.');
        spnVidEvery = uispinner(r6,'Limits',[1 1000],'Value',1,'RoundFractionalValues',true,'FontSize',9, ...
            'Tooltip',['Record every Nth frame. Each frame is re-detected and re-rendered, so a ' ...
                       '3000-frame range takes a while; stepping by 5 or 10 gives a usable preview ' ...
                       'of the whole movie in a fraction of the time.']);
        spnVidFps = uispinner(r6,'Limits',[1 60],'Value',10,'RoundFractionalValues',true,'FontSize',9, ...
            'Tooltip','Playback rate of the written file.');
        uibutton(r6,'Text','🎥 Save video…','Tag','detSaveVid','FontSize',9, ...
            'ButtonPushedFcn',@(s,e) onDetSaveVideo(), ...
            'Tooltip','Render the range and write it as MP4 or AVI. Cancellable; the frame you were on is restored afterwards.');
        lblVid = uilabel(r6,'Text','','FontSize',9,'FontColor',[0.45 0.45 0.5]);
        advRow = r5; r5.Visible = 'off';        % collapsed until the disclosure opens it
        uilabel(r5,'Text','ridge R ≤','HorizontalAlignment','right', ...
            'Tooltip',['Drop candidates shaped like a FILAMENT rather than a spot — a mitochondrion ' ...
            'bleeding through is a ridge, and a DoG breaks it into a chain of spot-sized detections. ' ...
            'The number is the largest DoG curvature RATIO to accept: lower is stricter, 2 is a ' ...
            'good starting point, 0 turns it OFF (the shipped behaviour). It is shape-only — a real ' ...
            'molecule sitting ON a mitochondrion is still a point source and is kept.']);
        % Lower limit 1, not 0.5: a curvature RATIO below 1 is not a stricter setting, it is the
        % same cut as its reciprocal — 0.1 behaves like 10. 0 (off) is reached with the down arrow
        % from 1, and onDetParam snaps anything typed into (0,1) up to 1.
        spnRidge = uispinner(r5,'Limits',[0 20],'Value',0,'Step',0.5,'Tag','ridgeMax', ...
            'ValueChangedFcn',@(s,e) onDetParam('ridge'));
        uilabel(r5,'Text','width ≤','HorizontalAlignment','right', ...
            'Tooltip',['Reject candidates WIDER than this multiple of the peak a real spot of the ' ...
            'Diameter above would make — the size half of the filter, and the half that depends on ' ...
            'the expected spot size. It catches what the shape test cannot: a filament END, a ' ...
            'CROSSING, a focal blob of bleedthrough — round enough to pass a curvature ratio, but ' ...
            'far too wide to be a single molecule. 1.6 is a good value; 0 turns it OFF.']);
        spnSize = uispinner(r5,'Limits',[0 10],'Value',0,'Step',0.1, ...
            'ValueChangedFcn',@(s,e) onDetParam('ridge'));
        uilabel(r5,'Text','align °','HorizontalAlignment','right', ...
            'Tooltip',['Reject detections that lie ALONG a mitochondrion: elongated, sitting on the ' ...
            'organelle skeleton, and pointing within this many degrees of it. This is the ' ...
            'bleedthrough the curvature test cannot see, because that test is blind to ' ...
            'orientation. Needs a mito or ER segmentation. 30 is a good value; 0 turns it OFF. ' ...
            'Measured on a contaminated channel it removed a further 19%% of detections while ' ...
            'costing NOTHING on the clean channel — a real molecule on a mitochondrion is round, ' ...
            'and a motion-blurred one points where it travelled, not along the organelle.']);
        spnAlign = uispinner(r5,'Limits',[0 90],'Value',0,'Step',5, ...
            'ValueChangedFcn',@(s,e) onDetParam('ridge'));
        uilabel(r5,'Text','thr from','HorizontalAlignment','right', ...
            'Tooltip',['WHICH FRAMES SET THE Top-%% THRESHOLD. Bleedthrough contributes a flood of ' ...
            'candidates, so pooling over contaminated frames lets the contamination set the ' ...
            'sensitivity for the CLEAN frames too — and by a different amount in every cell, in ' ...
            'proportion to how contaminated it is. Point this at the clean parity and the threshold ' ...
            'is set by real molecules alone. Measured over three cells it took the clean channel ' ...
            'from 16.8/35.4/47.6 detections per frame (a 2.8x spread between cells) to ' ...
            '82.7/63.7/65.1 (1.3x) — most of that apparent variation was the threshold moving.']);
        ddThrFrom = uidropdown(r5,'Items',{'all frames','odd 1,3,5…','even 2,4,6…'}, ...
            'ItemsData',{'all','odd','even'},'Value','all','Tag','thrFrom', ...
            'ValueChangedFcn',@(s,e) onDetParam('diam'));
        uilabel(r5,'Text','on frames','HorizontalAlignment','right', ...
            'Tooltip',['WHICH FRAMES the two rejection tests above apply to. When only one of two ' ...
            'interleaved particle channels carries bleedthrough, gate that parity alone: the clean ' ...
            'channel then keeps every detection it would have had, and pays nothing for a filter ' ...
            'it does not need. Step the Frame arrows by one to see which parity is contaminated. ' ...
            'Numbering is 1-based, matching the Frame box (the spots CSV counts from 0).']);
        ddBleed = uidropdown(r5,'Items',{'all frames','odd 1,3,5…','even 2,4,6…'}, ...
            'ItemsData',{'all','odd','even'},'Value','all','Tag','bleedFrames', ...
            'ValueChangedFcn',@(s,e) onDetParam('ridge'));
        uilabel(r5,'Text','leak','HorizontalAlignment','right', ...
            'Tooltip',['REMOVE THE ORGANELLE''S LEAK before finding spots, on the frames picked in ' ...
            '"on frames". "subtract" takes away the median of the nearby contaminated frames (the ' ...
            'mitochondria barely move in a second; a molecule passes through) and raises the ' ...
            'threshold where the leak was bright, by sqrt(leak / cell level), because a bright ' ...
            'background leaves bright noise behind. This removes the round lobes the shape tests ' ...
            'cannot see, which the linker otherwise joins to real molecules beside them. On a ' ...
            'two-colour VAPB cell it cut the spots that sit still on the mitochondria from 22.7 to ' ...
            '0.3 per frame, and the spots off the mitochondria from 145 to 138. The preview then ' ...
            'shows the frame with the leak taken out, as the detector sees it. Re-run the cell to ' ...
            'apply it; "off" (the default) leaves detection exactly as before.']);
        ddBleedBg = uidropdown(r5,'Items',{'off','subtract'},'ItemsData',{'off','median'},'Value','off', ...
            'Tag','bleedBg','ValueChangedFcn',@(s,e) onDetParam('ridge'));
        uilabel(r5,'Text','de-interleave','HorizontalAlignment','right', ...
            'Tooltip',['If this stack holds TWO channels alternating page by page, pick the pages ' ...
            'that are the particle channel: "odd" = pages 1,3,5…, "even" = 2,4,6…. Detection, the ' ...
            'threshold tuner and the preview all then see only those pages, renumbered as ' ...
            'consecutive frames — and the FRAME INTERVAL IS DOUBLED, because the real time between ' ...
            'the frames you kept is twice the time between pages. Leave "off" for a normal stack.']);
        ddDeint = uidropdown(r5,'Items',{'off','odd pages','even pages'},'Value','off', ...
            'ValueChangedFcn',@(s,e) onDetParam('deint'));
        uilabel(r5,'Text','organelle /','HorizontalAlignment','right', ...
            'Tooltip',['When the ER/mito channel is imaged at a LOWER RATE than the particle ' ...
            'channel, each organelle frame is held across that many SPT frames — "2 SPT frames" ' ...
            'means SPT frames 1 and 2 both read organelle page 1, frames 3 and 4 read page 2, and ' ...
            'so on. Nothing is duplicated on disk; it is an index map. "auto" reads the ratio from ' ...
            'the page counts, and the label to the right shows what it found. Getting this wrong ' ...
            'does not misalign a few frames — it leaves every frame past the end of the organelle ' ...
            'stack with NO mask at all, and no mito/ER distance for that part of the movie.']);
        ddSegEvery = uidropdown(r5,'Items',{'auto','1 SPT frame','2 SPT frames','3 SPT frames','4 SPT frames'}, ...
            'ItemsData',{'auto','1','2','3','4'},'Value','auto', ...
            'ValueChangedFcn',@(s,e) onDetParam('segevery'));
        lblSegEvery = uilabel(r5,'Text','','FontColor',[0.2 0.4 0.5]);
        % THE COLOUR'S OWN frame interval. Which colour is shown is picked beside Cell (row 1);
        % the two placeholders keep this row's columns where they were.
        uilabel(r5,'Text','');
        uilabel(r5,'Text','colour dt','HorizontalAlignment','right', ...
            'Tooltip','The frame interval of the colour picked beside Cell.');
        spnChanDt = uispinner(r5,'Limits',[0 3600],'Value',0,'Step',0.001,'Tag','chanDt', ...
            'ValueDisplayFormat','%.5g s','Enable','off','ValueChangedFcn',@(s,e) onChanDt(), ...
            'Tooltip',['THIS COLOUR''S frame interval, in seconds. 0 = derive it as the page interval ' ...
            'times the stride, which is right for a plain interleaved pair and wrong the moment a ' ...
            'colour is strobed or the two come from separate stacks with their own timing. Getting ' ...
            'it wrong scales every diffusion coefficient, dwell time and rate by that factor, ' ...
            'silently, because seconds are what those are reported in. Saved with the project.']);
        uilabel(r5,'Text','');

        % row 3: frame slider + play
        % A slider alone cannot step: across ~12000 frames one pixel is several frames, so landing
        % on a chosen frame — or comparing frame t with t+1, which is exactly what you do to judge
        % an interleaved stack — was impossible. Nested grid so the stepper and a typed frame
        % number fit without disturbing the rows above.
        r3 = uigridlayout(cp,[1 6],'ColumnWidth',{56,'1x',32,32,64,66}, ...
            'Padding',[0 0 0 0],'ColumnSpacing',4); p(r3,3,[1 6]);
        uilabel(r3,'Text','Frame','HorizontalAlignment','right');
        sldFrame = uislider(r3,'Limits',[1 2],'Value',1,'MajorTicks',[],'ValueChangedFcn',@(s,e) onDetFrame());
        uibutton(r3,'Text','◀','Tooltip','Previous frame (one page back)','ButtonPushedFcn',@(s,e) onDetStep(-1));
        uibutton(r3,'Text','▶','Tooltip','Next frame (one page forward)','ButtonPushedFcn',@(s,e) onDetStep(+1));
        eFrameNum = uieditfield(r3,'numeric','Value',1,'Limits',[1 Inf],'RoundFractionalValues',true, ...
            'Tooltip','Jump straight to a frame number.','ValueChangedFcn',@(s,e) onDetFrameNum());
        btnPlay = uibutton(r3,'Text','▶ Play','ButtonPushedFcn',@(s,e) onPlay());
        % row 4: contrast = two display points (black + white, like Fiji B&C); Auto restretches them
        p(uilabel(cp,'Text','Black | White','HorizontalAlignment','right', ...
            'Tooltip','Display only (does NOT affect detection). Two points: the left slider is the black point, the right slider is the white point.'),4,1);
        sldCMin = uislider(cp,'Limits',[0 1],'Value',0,'MajorTicks',[],'ValueChangedFcn',@(s,e) onContrast(), ...
            'Tooltip','Black point — pixels at/below this display as black.'); p(sldCMin,4,[2 3]);
        sldCMax = uislider(cp,'Limits',[0 1],'Value',1,'MajorTicks',[],'ValueChangedFcn',@(s,e) onContrast(), ...
            'Tooltip','White point — pixels at/above this display as white.'); p(sldCMax,4,[4 5]);
        btnAuto = uibutton(cp,'Text','Auto','ButtonPushedFcn',@(s,e) onAutoContrast(), ...
            'Tooltip',['Fiji''s Brightness&Contrast Auto, over a sample of the WHOLE STACK so the ' ...
                       'brightness does not change as you scrub. Click again to stretch further ' ...
                       '(the threshold halves, exactly as ImageJ does). Right-click or use Reset ' ...
                       'for the full stack min–max, which is what Fiji shows when it opens the file.']); p(btnAuto,4,6);
        btnAuto.ContextMenu = uicontextmenu(fig);
        uimenu(btnAuto.ContextMenu,'Text','Reset to full stack min–max (Fiji Reset)', ...
            'MenuSelectedFcn',@(s,e) onResetContrast()); %#ok<NASGU>
        % row 5: the organelle masks. WHICH PIXEL VALUE IS THE ORGANELLE is a property of how the
        % masks were exported — ilastik writes ER as 1 on background 2, a thresholded binary as 255
        % on 0 — and nothing in the file says which. The pipeline guesses (the smallest non-zero
        % value); these say what it found and let it be overruled, and the overlay shows the
        % result under the detections, so an inverted mask is seen rather than trusted.
        ro = uigridlayout(cp,[1 5],'ColumnWidth',{96,168,108,168,'1x'},'Padding',[0 0 0 0], ...
            'ColumnSpacing',6); p(ro,5,[1 6]);
        chkOrgEr = uicheckbox(ro,'Text','ER overlay','Value',true,'Tag','orgErShow', ...
            'FontColor',[0.10 0.55 0.20],'ValueChangedFcn',@(s,e) redrawDisplay(), ...
            'Tooltip','Draw this frame''s ER mask under the detections (green).');
        ddOrgEr = uidropdown(ro,'Items',{'(no ER mask)'},'ItemsData',{'none'},'Tag','orgErValue', ...
            'Enable','off','ValueChangedFcn',@(s,e) onOrgValue('er'), ...
            'Tooltip',['Which pixel value in the ER mask files IS the ER. Each value is listed with the ' ...
                       'share of the field it covers — the ER is usually the smaller share. "auto" is ' ...
                       'the smallest non-zero value. A choice applies to every mask in the ER folder, is ' ...
                       'saved there (segmentation.json), and is used by every tool from then on.']);
        chkOrgMi = uicheckbox(ro,'Text','mito overlay','Value',true,'Tag','orgMiShow', ...
            'FontColor',[0.80 0.15 0.55],'ValueChangedFcn',@(s,e) redrawDisplay(), ...
            'Tooltip','Draw this frame''s mitochondria mask under the detections (magenta).');
        ddOrgMi = uidropdown(ro,'Items',{'(no mito mask)'},'ItemsData',{'none'},'Tag','orgMiValue', ...
            'Enable','off','ValueChangedFcn',@(s,e) onOrgValue('mito'), ...
            'Tooltip',['Which pixel value in the mito mask files IS the mitochondria — as for ER. Saved ' ...
                       'in the mito folder and used by every tool.']);
        lblOrg = uilabel(ro,'Text','','FontColor',[0.2 0.4 0.5],'FontSize',11);
        lblDet = uilabel(g,'Text','Scan on Tab 1, then pick a cell.','FontColor',[0.45 0.45 0.45]);
        ap = uigridlayout(g,[1 2],'ColumnWidth',{'1.4x','1x'},'Padding',[0 0 0 0],'ColumnSpacing',8);
        axPrev = uiaxes(ap); axPrev.Toolbar.Visible = 'off'; title(axPrev,'preview');
        spt_axes_policy(axPrev);   % redrawn on every frame — see the helper for why hover tips break
        rp = uigridlayout(ap,[2 1],'RowHeight',{'1x','1x'},'Padding',[0 0 0 0],'RowSpacing',8);
        axHist = uiaxes(rp); title(axHist,'pooled spot quality');
        axRate = uiaxes(rp); title(axRate,'spots / frame');
        spt_axes_policy([axHist axRate]);
    end

    function refreshDetectCells()
        if isempty(ddCell) || ~isgraphics(ddCell), return; end
        idxs = find([matched.use]);
        if isempty(idxs)
            ddCell.Items = {'(no usable cells)'}; ddCell.ItemsData = {}; dCell = 0;
            if ~isempty(axPrev) && isgraphics(axPrev), cla(axPrev); end
            if ~isempty(axHist) && isgraphics(axHist), cla(axHist); end
            return;
        end
        ddCell.Items = {matched(idxs).key}; ddCell.ItemsData = num2cell(idxs);
        ddCell.Value = ddCell.ItemsData{1};
        onDetCell();
    end

    function onDetCell()
        if isempty(ddCell) || isempty(ddCell.ItemsData), dCell = 0; return; end
        dCell = ddCell.Value;
        if dCell < 1 || dCell > numel(matched), return; end
        c = matched(dCell);
        try, dInfo = imfinfo(c.spt); dNfr = numel(dInfo); catch, dInfo = []; dNfr = 0; end
        % A TRUNCATED DIRECTORY CHAIN looks like a tiny stack, not like a broken file: imfinfo walks
        % the chain, stops where it breaks, and reports the pages it reached. A 159 MB file that
        % claims one 256x256 page is not a one-frame movie. Compare the two and say so, because the
        % alternative is detecting on frame 1 of 1213 and never noticing.
        dTrunc = false; dTruncN = NaN;
        try
            if dNfr >= 1 && ~isempty(dInfo)
                perPg = dInfo(1).Width * dInfo(1).Height * max(1, dInfo(1).BitDepth/8);
                dd = dir(c.spt);
                if perPg > 0 && dd.bytes > 4*perPg && dNfr < 0.5*(dd.bytes/perPg)
                    dTrunc = true; dTruncN = dd.bytes/perPg;
                end
            end
        catch
        end
        % Resolve and SHOW this cell's calibration before the unreadable-stack bail-out, or the top
        % bar keeps displaying the previous cell's numbers while dCell already points at this one.
        [~, dBase] = fileparts(c.spt);
        dCal = cellCalib(dBase, c.spt, projDir());
        showCal(dCal);
        if ~isfinite(dCal.pixUm)
            lblDet.Text = sprintf(['%s: no pixel size. Its movie has none and no cs_calib.mat gives one - ' ...
                'type it in the top bar (Pixel µm/px), or set it in %s.'], dBase, spt_default_calib('path'));
            lblDet.FontColor = [0.75 0.1 0.1]; return
        end
        showSegEvery();                      % this cell's SPT/organelle page ratio
        advAutoShow(c);                      % ...and open the interleaved row only if it applies
        showInterleaveWarning(c.spt, c.mitoSeg);   % ...and whether this stack is a raw two-channel one
        if dNfr < 1, lblDet.Text = 'Could not read the SPT stack.'; lblDet.FontColor = [0.75 0.1 0.1]; return; end
        % A de-interleaved view can have ZERO frames in a stack that still has pages: taking the even
        % pages of a one-page file leaves nothing. max(...,1) elsewhere papers over that and the
        % preview then asks for a page the file does not have, which is how a corrupt stack reached
        % imread as an uncaught error rather than a message.
        if detFrameCount() < 1
            [st_, of_] = deintValue();
            lblDet.Text = sprintf(['No frames to show: this stack reports %d page(s), and the ' ...
                'de-interleave (every %d, starting at page %d) selects none of them. Either the ' ...
                'stack is truncated or the de-interleave does not match it.'], dNfr, st_, of_+1);
            lblDet.FontColor = [0.75 0.1 0.1];
            return
        end
        imW = dInfo(1).Width; imH = dInfo(1).Height;   % pixel dimensions (for the status readout + track overview)
        % THIS cell's calibration, resolved once here rather than on every redraw: the preview
        % re-detects on every frame and re-reading the TIFF metadata each time would be felt. The two
        % top-bar fields follow the selection, so they always describe the cell you are looking at.
        spnDiam.Value = getf(c,'diamUm',DEF.diamUm);
        % THE THRESHOLD SETTING IS THE TAB'S, NOT THE CELL'S. Its mode and number (Top %, Quality ≥,
        % Auto's noise %) are one setting for every cell of this colour, and each cell gets its own
        % threshold from it (resolveDetThr). Opening a cell used to put the tab back to whatever that
        % cell was last previewed at, so the setting changed as you moved from cell to cell.
        syncThrModeUI(); syncPctButton();
        sldFrame.Limits = [1 max(detFrameCount(),1)]; syncVidRange();
        sldFrame.Value  = min(max(round(sldFrame.Value),1), dNfr);
        syncFrameNum();
        stopPlay();
        erNfr = []; dLastOff = false(0,1); dLastRej = zeros(0,3); detSkelPg = -1; detSkelIm = [];  % new cell -> drop the cached overlays
        fillOrgChoices();                    % what this cell's masks hold, and which value is the organelle
        gStack = spt_stack_range(c.spt, 12);                           % limits + a pooled stack sample
        % The slider limits must CONTAIN every range we might set, or applyDisplayRange silently
        % truncates it. The percentile pair alone does not: on the user's file it is 167–946, while
        % the stack really spans 138–1125 and the range Fiji saved is 131–1904. Clamping to the
        % percentiles turned "open on exactly what Fiji shows" into a 2x-too-bright preview, and made
        % Reset unable to reach the stack min–max even by dragging.
        gMin = gStack.lo; gMax = gStack.hi;
        fc0 = spt_tiff_calib(c.spt);
        gMin = min([gMin, gStack.rawLo, fc0.dispLo], [], 'omitnan');
        gMax = max([gMax, gStack.rawHi, fc0.dispHi], [], 'omitnan');
        if ~(gMax > gMin), gMax = gMin + 1; end
        setSliderLimits(sldCMin,[gMin gMax]); setSliderLimits(sldCMax,[gMin gMax]);
        % Open on the range Fiji would show. If the file carries one (a Fiji-saved stack does), use
        % exactly that; otherwise run ImageJ's Auto over the stack sample. Either way it is a
        % STACK-wide range, so scrubbing does not change the brightness — which is the part that did
        % not look like Fiji before.
        autoThr = [];
        fc = fc0;
        if isfinite(fc.dispLo) && isfinite(fc.dispHi)
            dispLo = clampv(fc.dispLo, gMin, gMax); dispHi = clampv(max(fc.dispHi,dispLo+eps), dispLo+eps, gMax);
        else
            [aLo, aHi] = spt_ij_auto(gStack.sample, 5000);
            dispLo = clampv(aLo, gMin, gMax); dispHi = clampv(max(aHi,dispLo+eps), dispLo+eps, gMax);
        end
        setSlider(sldCMin, dispLo); setSlider(sldCMax, dispHi);
        poolAndDraw();
    end

    function poolAndDraw()
        if dCell < 1 || dNfr < 1, return; end
        lblDet.Text = 'Pooling spot quality…'; lblDet.FontColor = [0.45 0.45 0.45]; drawnow;
        po = detOpts(); [po.stride, po.offset] = deintValue(); po.bleedFrames = bleedValue();
        if ~isempty(ddThrFrom) && isgraphics(ddThrFrom)
            po.parity = ddThrFrom.Value;      % pool the threshold from one parity only
        end
        dPool = spt_pool_quality(matched(dCell).spt, spnDiam.Value, dCal.pixUm, 40, po);
        measureAuto();
        drawDetHist(); drawDetRate(); drawDetPreview();
    end

    function measureAuto()
        % AUTO threshold: measure this cell's noise once per setting (spt_auto_threshold); a new
        % target % is then read off the same measurement. It shares the trace's leak cache.
        dAuto = [];
        if isempty(ddThrMode) || ~isgraphics(ddThrMode) || ~strcmp(ddThrMode.Value, 'auto') || dCell < 1, return; end
        lblDet.Text = 'Measuring the noise in this cell''s frames (Auto threshold)…'; lblDet.FontColor = [0.45 0.45 0.45]; drawnow;
        ao = struct(); [ao.stride, ao.offset] = deintValue();
        ao.detOpts = detOpts(); ao.bleedFrames = bleedValue(); ao.bleedBg = bleedBgValue();
        if ~isempty(ddThrFrom) && isgraphics(ddThrFrom), ao.parity = ddThrFrom.Value; end
        ao.cache = dRateCache;
        try
            [~, dAuto] = spt_auto_threshold(matched(dCell).spt, spnDiam.Value, dCal.pixUm, spnAuto.Value/100, ao);
            if strcmp(bleedBgValue(), 'median'), dRateCache = dAuto.cache; end
            dAuto.cache = [];
        catch ME
            dAuto = [];
            lblDet.Text = sprintf('Auto threshold failed: %s', ME.message); lblDet.FontColor = [0.75 0.1 0.1];
        end
    end

    function onDetParam(which)
        if strcmp(which,'mode')
            % switching to Quality ≥ with no value yet -> seed it from the current percentile threshold
            if strcmpi(ddThrMode.Value,'qual') && spnQual.Value <= 0
                tp = []; if ~isempty(dPool), tp = prctile(dPool, 100 - min(max(spnPct.Value,0.1),100)); end
                if ~isempty(tp) && isfinite(tp), spnQual.Value = round(tp,3); end
            end
            syncThrModeUI();   % UI enable-state is independent of whether a cell is loaded
        end
        syncPctButton();
        if strcmp(which,'segevery'), saveSegEvery(); showSegEvery(); return; end   % run setting, saved for every tool
        if dCell >= 1, matched(dCell).autoFalsePct = spnAuto.Value; end
        if strcmp(which,'mode') && dCell >= 1 && strcmp(ddThrMode.Value,'auto') && isempty(dAuto)
            matched(dCell).thrMode = 'auto';
            measureAuto(); drawDetHist(); drawDetRate(); drawDetPreview(); return
        end
        if strcmp(which,'deint') && dCell >= 1
            % The selected PAGES changed, so the frame slider's range, the pooled quality
            % distribution and the preview are all describing a different movie now.
            sldFrame.Limits = [1 max(detFrameCount(),1)]; syncVidRange();
            if sldFrame.Value > sldFrame.Limits(2), sldFrame.Value = sldFrame.Limits(2); end
            syncFrameNum();
        end
        if dCell < 1, return; end
        matched(dCell).diamUm   = spnDiam.Value;
        matched(dCell).keepPct  = spnPct.Value;
        matched(dCell).thrMode  = ddThrMode.Value;
        matched(dCell).qualThr  = spnQual.Value;
        d = detOpts(); matched(dCell).ridgeMax = d.ridgeMax; matched(dCell).sizeMax = d.sizeMax;
        matched(dCell).alignDeg = d.alignDeg;
        % Snap a meaningless ratio up to 1 where the user can SEE it happen, rather than letting a
        % value that means its own reciprocal sit in the box looking deliberate.
        if ~isempty(spnRidge) && isgraphics(spnRidge) && spnRidge.Value > 0 && spnRidge.Value < 1
            spnRidge.Value = 1;
        end
        [stD, ofD] = deintValue();
        matched(dCell).frameStride = stD; matched(dCell).frameOffset = ofD;
        if any(strcmp(which,{'diam','ridge','deint'}))
            % The ridge gate changes WHICH candidates exist, so the pooled quality distribution and
            % the percentile threshold read off it both move. Re-pool, exactly as for diameter —
            % re-thresholding alone would leave the histogram describing candidates that are no
            % longer detected.
            poolAndDraw();
        else                          % percentile / mode / quality change only the threshold -> re-threshold
            drawDetHist(); drawDetRate(); drawDetPreview();
        end
    end

    function showInterleaveWarning(sptPath, segPath)
        % Surfaced on the Detect tab rather than only at run time: this is a "you are about to
        % analyse the wrong file" problem, and it is worth catching before a batch of runs, not in
        % the log afterwards.
        if isempty(lblDet) || ~isgraphics(lblDet), return; end
        % The mask turns "this is interleaved" into "keep the odd pages", which is the difference
        % between a warning the user can act on and one they have to investigate.
        try, IL = spt_interleave_check(sptPath, 12, segPath); catch, return; end
        if ~IL.isInterleaved, return; end
        [stW, ofW] = deintValue();
        if stW > 1
            % De-interleaved — but the WRONG parity is the dangerous case, not the un-set one. The
            % segmentation comes from the organelle pages, so detecting on them compares the
            % organelle with a mask drawn from itself: everything reads as colocalised.
            if ~isempty(IL.organelleParity)
                chosen = 'odd'; if mod(ofW,2) == 1, chosen = 'even'; end
                if strcmp(chosen, IL.organelleParity)
                    lblDet.Text = sprintf(['⚠ de-interleave is on the %s pages, which are the ' ...
                        'ORGANELLE channel (%.2fx in the mask vs %.2fx). Detecting these compares ' ...
                        'the organelle with a mask made from itself — switch to the %s pages.'], ...
                        chosen, max(IL.enrichOdd,IL.enrichEven), min(IL.enrichOdd,IL.enrichEven), ...
                        IL.particleParity);
                    lblDet.FontColor = [0.75 0.1 0.1];
                end
            end
            return;
        end
        lblDet.Text = ['⚠ ' IL.why];
        lblDet.FontColor = [0.75 0.35 0.05];
    end

    function showSegEvery()
        % Report the SPT/organelle page ratio for the selected cell, so 'auto' is never a guess the
        % user has to take on trust — and so a stack that is not a clean multiple is visible.
        if isempty(lblSegEvery) || ~isgraphics(lblSegEvery), return; end
        lblSegEvery.Text = '';
        if dCell < 1 || dCell > numel(matched), return; end
        cel = matched(dCell);
        seg = ''; if ~isempty(cel.mitoSeg) && isfile(cel.mitoSeg), seg = cel.mitoSeg;
        elseif ~isempty(cel.erSeg) && isfile(cel.erSeg), seg = cel.erSeg; end
        if isempty(seg), lblSegEvery.Text = '(no organelle stack)'; return; end
        try
            nS = numel(imfinfo(seg)); nF = numel(imfinfo(cel.spt));
        catch, return; end
        [nAuto, lblSegEvery.Text] = spt_seg_every(nF, nS);
        % Tools 2 and 3 follow only a DECLARED value. 'auto' finding more than 1 is the case where
        % they would read the wrong page, so say how to make them agree.
        if strcmp(ddSegEvery.Value, 'auto') && nAuto > 1
            lblSegEvery.Text = sprintf('%s · pick %d to make Tools 2-4 use it too', lblSegEvery.Text, nAuto);
        end
        % With de-interleaving on, spell out the interval the ANALYSIS will use. The top bar shows
        % the per-page number the file reports; the frames that survive are a stride apart.
        [stL, ~] = deintValue();
        if stL > 1 && ~isempty(dCal) && isfield(dCal,'dt_s') && isfinite(dCal.dt_s)
            lblSegEvery.Text = sprintf('%s · dt %.5g s/page -> %.5g s/frame', ...
                lblSegEvery.Text, dCal.dt_s, dCal.dt_s*stL);
        end
    end

    function n = runSegEvery(settingsFile)
        % SPT frames per organelle page that the RUN used for this cell (its _settings.txt), so the
        % player shows the masks the tracking measured against. Else the Detect tab's number, else 1.
        n = 1;
        try
            t = regexp(fileread(settingsFile), 'frames\.spt_per_organelle\s*=\s*(\d+)', 'tokens', 'once');
            if ~isempty(t), n = max(1, str2double(t{1})); return; end
        catch
        end
        v = segEveryValue(); if isnumeric(v) && isfinite(v) && v >= 1, n = v; end
    end

    function saveSegEvery()
        % The choice belongs to the PROJECT: save it in the input folder's channels.json, where Tools
        % 2-4 read it (spt_frames_per_mask_page). 'auto' removes it again.
        d = inProjDir; if isempty(d), d = projDir(); end          % the dataset folder, else the output project
        if isempty(d) || ~isfolder(d), return; end
        v = ddSegEvery.Value; if ~strcmp(v, 'auto'), v = str2double(v); end
        try
            [~, f] = spt_frames_per_mask_page(d, v);
            if strcmp(v, 'auto')
                lblDet.Text = 'Frames per organelle page: auto (not saved). Tools 2-4 read one page per frame.'; lblDet.FontColor = [0.2 0.4 0.5];
            else
                lblDet.Text = sprintf('Frames per organelle page: %d, saved in %s for every tool.', v, f); lblDet.FontColor = [0.2 0.5 0.2];
            end
        catch ME
            lblDet.Text = sprintf('Could not save frames per organelle page: %s', ME.message); lblDet.FontColor = [0.75 0.1 0.1];
        end
    end

    function onLinkModePicked()
        % Once the user picks a link mode themselves, a later scan must not silently move it —
        % choosing ER-geodesic and having a re-scan quietly drop you to Euclidean is worse than
        % the mismatch the auto-set exists to avoid.
        erModeTouched = true;
    end

    function syncPctButton()
        % The label carries the number it will use. A button that says "Top 6%" while the spinner
        % says 12 is worse than no button at all.
        if isempty(btPct) || ~isgraphics(btPct) || isempty(spnPct) || ~isgraphics(spnPct), return; end
        btPct.Text = sprintf('▶▶ Run all @ Top %.3g%%', spnPct.Value);
    end

    function syncThrModeUI()   % enable the control that matches the active threshold mode
        if isempty(ddThrMode) || ~isgraphics(ddThrMode), return; end
        isQual = strcmpi(ddThrMode.Value,'qual'); isAuto = strcmp(ddThrMode.Value,'auto');
        spnQual.Enable = tern(isQual,'on','off');  lblQual.Enable = tern(isQual || isAuto,'on','off');
        spnQual.Visible = tern(isAuto,'off','on'); spnAuto.Visible = tern(isAuto,'on','off');
        lblQual.Text = tern(isAuto, 'noise ≤ % of spots', 'Quality ≥');
        spnPct.Enable  = tern(~isQual && ~isAuto,'on','off');
    end

    function onDetFrame()
        syncFrameNum(); drawDetPreview(); updateRateMarker();
    end

    function onDetStep(d)
        % One frame at a time. On an interleaved stack a single step alternates channels, which is
        % the whole point: step once to see the same field with and without the bleedthrough.
        if isempty(sldFrame) || ~isgraphics(sldFrame), return; end
        stopPlay();
        n = max(round(sldFrame.Limits(2)), 1);
        fr = min(max(round(sldFrame.Value) + d, 1), n);
        sldFrame.Value = fr; onDetFrame();
    end

    function onDetFrameNum()
        if isempty(sldFrame) || ~isgraphics(sldFrame), return; end
        stopPlay();
        n = max(round(sldFrame.Limits(2)), 1);
        fr = min(max(round(eFrameNum.Value), 1), n);
        sldFrame.Value = fr; onDetFrame();
    end

    function syncFrameNum()
        % The box mirrors the slider wherever the frame changes — dragging, stepping, playing or
        % clicking the rate plot — so it is never a stale number sitting beside a moved slider.
        if isempty(eFrameNum) || ~isgraphics(eFrameNum) || isempty(sldFrame) || ~isgraphics(sldFrame), return; end
        eFrameNum.Limits = [1 max(round(sldFrame.Limits(2)),1)];
        eFrameNum.Value  = min(max(round(sldFrame.Value),1), eFrameNum.Limits(2));
    end

    function onCalChange(which)
        % These fields EDIT THE SELECTED CELL. The edit is stamped into the experiment manifest as
        % hand-typed, which is what makes it stick: a later Rescan, and the resolver on the next run,
        % both step aside for a hand-edited value rather than replacing it with what the files say.
        % Only the field that actually changed is marked — marking both would lock a number nobody
        % typed and stop it refreshing when that cell finally gets a _settings.txt of its own.
        px = FBPXUM; dt = FBDTS;
        if ~isempty(eCalPx) && isgraphics(eCalPx), px = eCalPx.Value; end
        if ~isempty(eCalDt) && isgraphics(eCalDt), dt = eCalDt.Value; end
        if isempty(px), px = NaN; end
        if isempty(dt), dt = NaN; end                % an emptied field: no value, not a guess
        if dCell < 1 || dCell > numel(matched)
            % No cell selected: there is nothing to edit, so the fields mean what they now are —
            % the fallback a cell gets when it can supply nothing.
            FBPXUM = px; FBDTS = dt; showCalTips(); return;
        end
        [~, b] = fileparts(matched(dCell).spt);
        if strcmp(which,'px')
            blocked = ~isfinite(dCal.pixUm);                % the Detect view stopped for want of a scale
            dCal.pixUm = px; dCal.srcPx = 'edited';
            stampCalib(b, projDir(), px, NaN, 'edited', true);
            if blocked && isfinite(px), onDetCell(); return; end
        else
            dCal.dt_s = dt;  dCal.srcDt = 'edited';
            stampCalib(b, projDir(), NaN, dt, 'edited', true);
        end
        showCalTips();
        poolAndDraw();                        % pixel size changes diameter->px, so re-detect
    end

    function d = projDir()
        % The project the run writes into — also the folder spt_project_calib resolves a cell against
        % (it reads <project>/tracks/<base>_settings.txt). '' before one is picked, which every
        % caller handles.
        d = ''; if ~isempty(eProj) && isgraphics(eProj), d = strtrim(eProj.Value); end
    end

    function cal = cellCalib(base, sptPath, pdir)
        % THIS cell's calibration, most-trustworthy source first, with the panel LAST.
        %
        %   1. a HAND-EDITED value in the experiment manifest — the user's correction, and the only
        %      thing that outranks the files. This is where "the edit sticks" becomes true at RUN
        %      time rather than only in the table.
        %   2. spt_project_calib(project, base) — the existing per-cell resolver, unchanged:
        %      _settings.txt, then the movie's metadata, then the tracks XML, and NaN rather than a
        %      guess. Its order is deliberate and nothing here re-derives any of it.
        %   3. the movie itself. Needed because Tool 1's SPT folder is user-chosen and need not be
        %      <project>/spt/, which is all the resolver's findMovie looks at — so a cell can have
        %      perfectly good metadata that step 2 cannot reach.
        %   4. the panel. The fallback is applied HERE, by the caller, never inside the resolver —
        %      that boundary is stated in spt_project_calib's header and is what keeps "NaN, never a
        %      guess" meaningful. A cell that reaches this step is reported as having reached it.
        cal = struct('pixUm',NaN,'dt_s',NaN,'srcPx','missing','srcDt','missing');
        m = manifestCal(base, pdir);
        if m.pixLock && inr_(m.pixUm,0.005,5),   cal.pixUm = m.pixUm; cal.srcPx = 'edited'; end
        if m.dtLock  && inr_(m.dtS,1e-6,3600),   cal.dt_s  = m.dtS;   cal.srcDt = 'edited'; end
        if ~isempty(pdir) && isfolder(pdir) && exist('spt_project_calib','file')==2
            try
                pc = spt_project_calib(pdir, base);
                if ~isfinite(cal.pixUm) && isfinite(pc.pixUm), cal.pixUm = pc.pixUm; cal.srcPx = pc.src.pixUm; end
                if ~isfinite(cal.dt_s)  && isfinite(pc.dt_s),  cal.dt_s  = pc.dt_s;  cal.srcDt = pc.src.dt_s;  end
            catch
            end
        end
        if (~isfinite(cal.pixUm) || ~isfinite(cal.dt_s)) && ~isempty(sptPath) && isfile(sptPath)
            try
                tc = spt_tiff_calib(sptPath);
                if ~isfinite(cal.pixUm) && inr_(tc.pixUm,0.005,5),  cal.pixUm = tc.pixUm; cal.srcPx = 'movie'; end
                if ~isfinite(cal.dt_s)  && inr_(tc.dt_s,1e-6,3600), cal.dt_s  = tc.dt_s;  cal.srcDt = 'movie'; end
            catch
            end
        end
        if ~isfinite(cal.pixUm), cal.pixUm = FBPXUM; cal.srcPx = 'panel'; end
        if ~isfinite(cal.dt_s),  cal.dt_s  = FBDTS;  cal.srcDt = 'panel'; end
    end

    function m = manifestCal(base, pdir)
        % What the experiment manifest holds for this cell, and whether it was hand-typed. Read
        % defensively throughout: the panel may be absent, and a manifest saved before calibration
        % was per cell has none of these fields.
        m = struct('pixUm',NaN,'pixLock',false,'dtS',NaN,'dtLock',false);
        try
            if isempty(exptCtl) || ~isstruct(exptCtl) || ~isfield(exptCtl,'getCells'), return; end
            C = exptCtl.getCells();
            if isempty(C) || ~isfield(C,'pixLock'), return; end
            hit = strcmp({C.file}, char(base)); if ~any(hit), return; end
            % (project, cell) is the manifest key, and when a project is named the match must be
            % SCOPED to it — no falling back to the base name alone. Day1/Cell1 and Day2/Cell1 is
            % this pipeline's own layout, so that fallback bound one project's hand-edited value to
            % another project's cell and, because it arrives as a LOCK, outranked the second cell's
            % own movie metadata while still being labelled 'hand-edited'.
            if ~isempty(pdir)
                hit = hit & strcmp({C.project}, canonPath(pdir));
            end
            if nnz(hit) ~= 1, return; end
            c = C(find(hit,1));
            if ~isempty(c.pixUm), m.pixUm = c.pixUm; end
            if ~isempty(c.dtS),   m.dtS   = c.dtS;   end
            m.pixLock = ~isempty(c.pixLock) && c.pixLock;
            m.dtLock  = ~isempty(c.dtLock)  && c.dtLock;
        catch
        end
    end

    function p = canonPath(d)
        % One spelling per project. Two spellings of the same folder — a trailing separator, or an
        % unresolved symlink — compare unequal, and (project, cell) is the manifest key.
        p = char(d);
        if numel(p) > 1 && endsWith(p, filesep), p = p(1:end-1); end
        try, r = char(java.io.File(p).getCanonicalPath()); if ~isempty(r), p = r; end, catch, end
    end

    function ensureRegistered(pdir)
        % Give the project a manifest row if it has none, so a hand-edited calibration has somewhere
        % to be stored. Cheap and idempotent: addFolder is what the Match tab's picker already calls.
        if isempty(pdir), return; end
        try
            if isempty(exptCtl) || ~isstruct(exptCtl) || ~isfield(exptCtl,'addFolder'), return; end
            C = exptCtl.getCells();
            if ~isempty(C) && isfield(C,'project') && any(strcmp({C.project}, canonPath(pdir)))
                return
            end
            exptCtl.addFolder(char(pdir));
        catch
        end
    end

    function stampCalib(base, pdir, pixUm, dtS, src, lock)
        % Record what this cell is actually calibrated with, in the manifest — the store the numbers
        % live in and the one place a person can see, side by side, which cells are on their own
        % scale and which fell back. Pass NaN for the number you are not setting. lock=false is a
        % REPORT and the panel refuses to let it overwrite anything hand-typed.
        try
            if isempty(exptCtl) || ~isstruct(exptCtl) || ~isfield(exptCtl,'setCalib'), return; end
            % A hand-typed value is STORED IN THE MANIFEST, so the project must have a row there for
            % the edit to land anywhere at all. Only the Match tab's project Pick... dialog used to
            % register one, so an edit made after opening a project any other way — the Track tab's
            % picker, or a typed path — was accepted by the field, displayed back, and then silently
            % dropped at run time while the log claimed nothing had supplied a value.
            if lock, ensureRegistered(pdir); end
            exptCtl.setCalib(pdir, base, pixUm, dtS, src, lock);
        catch
        end
    end

    function showCal(cal)
        % Point the two top-bar fields at the selected cell. Setting Value programmatically does not
        % fire ValueChangedFcn, so this cannot be mistaken for a user edit.
        if ~isempty(eCalPx) && isgraphics(eCalPx), eCalPx.Value = calField(cal.pixUm, eCalPx.Limits); end
        if ~isempty(eCalDt) && isgraphics(eCalDt), eCalDt.Value = calField(cal.dt_s,  eCalDt.Limits); end
        showCalTips();
    end

    function showCalTips()
        % The provenance has to be readable without opening the manifest, so it lives on the hover.
        if ~isempty(eCalPx) && isgraphics(eCalPx)
            eCalPx.Tooltip = sprintf(['µm per pixel for the CELL selected in the Detect tab — %s. ' ...
                'Type over it to correct THIS cell; every other cell keeps its own.'], srcWord(dCal.srcPx));
        end
        if ~isempty(eCalDt) && isgraphics(eCalDt)
            eCalDt.Tooltip = sprintf(['Seconds per frame for the CELL selected in the Detect tab — %s. ' ...
                'Type over it to correct THIS cell; every other cell keeps its own.'], srcWord(dCal.srcDt));
        end
    end

    function onUnits()   % px<->µm for the kept/removed track map
        if ~isempty(ddUnits) && isgraphics(ddUnits), ovUnits = ddUnits.Value; end
        drawCurOverview();
    end

    function onHelp()
        d = fullfile(fileparts(here_),'docs','help.html');   % here_ = .../tool1_track
        if ~isfile(d), return; end
        try, web(d,'-browser'); catch, try, web(d); catch, end, end
    end

    function onCalAuto()
        % Read BOTH numbers off the movie. The pixel size used to come from the TIFF resolution tags
        % alone, which is the one thing a Fiji-saved file does not provide in a readable form: Fiji
        % puts the scale in XResolution and the UNIT in a text block, and sets ResolutionUnit to
        % None. spt_tiff_calib understands that block, so it also recovers the frame interval — which
        % this button never touched even though it sits right next to the field.
        %
        % It applies to THE SELECTED CELL ONLY. It used to read one cell's TIFF and assign the result
        % app-wide, which is how every cell in a mixed-rig batch ended up on the first cell's scale.
        if dCell < 1 || dCell > numel(matched)
            if ~isempty(lblDet) && isgraphics(lblDet)
                lblDet.Text = 'Pick a cell first — Auto reads that cell''s own TIFF.'; lblDet.FontColor = [0.6 0.4 0.1];
            end
            return
        end
        p = matched(dCell).spt;
        [~, b] = fileparts(p);
        c = spt_tiff_calib(p);
        held = manifestCal(b, projDir());   % a hand edit is not overwritten by a re-read, only reported
        got = {}; miss = {}; kept = {};
        if ~inr_(c.pixUm,0.005,5),  miss{end+1} = 'pixel size';      %#ok<AGROW>
        elseif held.pixLock,        kept{end+1} = sprintf('pixel size (your %.5g kept over the file''s %.5g)', held.pixUm, c.pixUm); %#ok<AGROW>
        else
            dCal.pixUm = c.pixUm; dCal.srcPx = 'movie';
            % Not locked: this is a MEASUREMENT re-read from the file, not a correction the user
            % typed, so a later rescan reading the same file is free to refresh it.
            stampCalib(b, projDir(), c.pixUm, NaN, 'movie', false);
            got{end+1} = sprintf('%.5g µm/px', c.pixUm); %#ok<AGROW>
        end
        if ~inr_(c.dt_s,1e-6,3600), miss{end+1} = 'frame interval';  %#ok<AGROW>
        elseif held.dtLock,         kept{end+1} = sprintf('frame interval (your %.5g kept over the file''s %.5g)', held.dtS, c.dt_s); %#ok<AGROW>
        else
            dCal.dt_s = c.dt_s; dCal.srcDt = 'movie';
            stampCalib(b, projDir(), NaN, c.dt_s, 'movie', false);
            got{end+1} = sprintf('%.5g s/frame (%.4g Hz)', c.dt_s, 1/c.dt_s); %#ok<AGROW>
        end
        showCal(dCal);
        % Fiji's own display range travels in the same block. Offer it — the user asked for contrast
        % that matches Fiji, and this is literally the range Fiji was showing when the file was saved.
        if isfinite(c.dispLo) && isfinite(c.dispHi) && ~isempty(dLastIm)
            applyDisplayRange(c.dispLo, c.dispHi);
            got{end+1} = sprintf('display %g–%g (as saved in Fiji)', c.dispLo, c.dispHi); %#ok<AGROW>
        end
        if ~isempty(lblDet) && isgraphics(lblDet)
            if isempty(got) && isempty(kept)
                lblDet.Text = sprintf('Nothing readable in %s''s TIFF — set µm/px and frame interval manually above.', matched(dCell).key);
                lblDet.FontColor = [0.6 0.4 0.1];
            else
                tail = ''; if ~isempty(miss), tail = sprintf('  ·  no %s in the file — set it manually', strjoin(miss,' or ')); end
                % A hand edit held back a file value: never silent, and never presented as if the
                % file's number is what this cell will be tracked with.
                if ~isempty(kept), tail = [tail sprintf('  ·  your edit kept for %s', strjoin(kept,' and '))]; end
                lblDet.Text = sprintf('%s — read from its own TIFF: %s%s', matched(dCell).key, strjoin(got,'  ·  '), tail);
                lblDet.FontColor = [0.2 0.5 0.2]; if ~isempty(miss) || ~isempty(kept), lblDet.FontColor = [0.6 0.4 0.1]; end
            end
        end
        poolAndDraw();
    end

    function seedPanelFallback()
        % Seed the PANEL FALLBACK from the first cell's TIFF, so a cell that can supply nothing of
        % its own gets something from this dataset rather than a literal left over from another rig.
        %
        % This call is where the old bug lived: it read one cell and made that number every cell's
        % calibration. It no longer does — the value it sets is the fallback and nothing else, every
        % cell resolves its own (cellCalib), and any cell that actually falls back to this says so in
        % the run log and in its _settings.txt.
        % Reset FIRST. These were only ever WRITTEN when a new project's first cell supplied a
        % value, and nothing reset them — so scanning a calibrated project and then one where
        % nothing resolves ran the second project's cells on the FIRST project's rig. That is the
        % same shape as the ER/mito boxes not clearing between projects: a stale value that is
        % invisible because the top-bar fields follow the SELECTED CELL, not this fallback.
        % In order: THIS project's cs_calib.mat (the dataset's calibration, as Tools 2-4 saved it),
        % then the first cell's own movie, then the toolkit's config/cs_calib.mat. Never a literal.
        [pc, ps] = spt_default_calib(projDir());
        FBPXUM = pc.pixUm; FBDTS = pc.dt_s;
        tk = spt_default_calib('path');
        projPx = ~isempty(ps.pixUm) && ~strcmp(ps.pixUm, tk);
        projDt = ~isempty(ps.dt_s)  && ~strcmp(ps.dt_s,  tk);
        if isempty(matched), return; end
        try, c = spt_tiff_calib(matched(1).spt); catch, return; end
        if ~projPx && inr_(c.pixUm,0.005,5),  FBPXUM = c.pixUm; end
        if ~projDt && inr_(c.dt_s,1e-6,3600), FBDTS  = c.dt_s;  end
    end

    function t = modeTag(R)
        % Name the mode that actually ran. This used to print ' · ER-aware', which was the old
        % two-way boolean and no longer names anything the app offers — you could not tell an
        % ER-penalty run from an ER-geodesic one in the log.
        t = '';
        m = ''; if isstruct(R) && isfield(R,'linkMode'), m = char(R.linkMode); end
        switch lower(m)
            case 'penalty',  t = ' · ER-penalty';
            case 'geodesic', t = ' · ER-geodesic (strict)';
            case 'euclid',   t = ' · Euclidean';
            otherwise, if isfield(R,'useEr') && R.useEr, t = ' · ER-aware'; end
        end
    end

    function thr = curDetThr()
        if ~isempty(ddThrMode) && isgraphics(ddThrMode) && strcmpi(ddThrMode.Value,'qual')
            thr = spnQual.Value;                                  % absolute DoG-quality gate (same units as the histogram)
            if ~(thr > 0), thr = []; end                         % 0 -> unset -> MAD fallback in spt_detect
            return;
        end
        if ~isempty(ddThrMode) && isgraphics(ddThrMode) && strcmp(ddThrMode.Value,'auto')
            thr = [];
            if isempty(dAuto), return; end
            if abs(dAuto.target - spnAuto.Value/100) > 1e-12, [~, dAuto] = spt_auto_threshold(dAuto, spnAuto.Value/100); end
            thr = dAuto.thr;
            return
        end
        if isempty(dPool), thr = []; return; end                 % [] -> MAD fallback in spt_detect
        thr = prctile(dPool, 100 - min(max(spnPct.Value,0.1),100));
    end

    function drawDetPreview()
        if dCell < 1 || dNfr < 1, return; end
        fr = round(sldFrame.Value);
        pg = detPageOf(fr);
        % A PAGE THAT WILL NOT READ IS REPORTED, NOT THROWN. imread's TIFF errors arrive raw from
        % libtiff ("TIFFAdvanceDirectory ... Error fetching directory count") and, uncaught in a
        % button callback, take the Detect tab down with a stack trace. The usual cause is a stack
        % whose directory chain is truncated — the pixel data is there but the pages after the first
        % are unreachable — and the useful response is to name the file and the page, not to crash.
        try
            dLastIm = double(imread(matched(dCell).spt, pg));
        catch ME
            [~, bn, xt] = fileparts(matched(dCell).spt);
            lblDet.Text = sprintf(['Cannot read page %d of %s%s (the stack reports %d page(s)). ' ...
                'The file is unreadable past that point — its TIFF directory chain is truncated, ' ...
                'which a re-export fixes. [%s]'], pg, bn, xt, dNfr, strtrim(ME.message));
            lblDet.FontColor = [0.75 0.1 0.1];
            return
        end
        thr = curDetThr(); matched(dCell).thrAbs = thr;
        % and the setting it was measured under: a run reuses thrAbs only under the same one
        matched(dCell).thrMode = ddThrMode.Value; matched(dCell).qualThr = spnQual.Value;
        matched(dCell).autoFalsePct = spnAuto.Value; matched(dCell).keepPct = spnPct.Value;
        oD = detOptsFrame(fr); oD.shape = false;          % spots only: no shape measurement
        [imD, multD] = bleedPrev(fr, dLastIm);              % the leak taken out, when "leak" is on
        % Show what detection sees. Drawn raw, a bright leak saturates and the rings in it sit on
        % plain white, though the spots were found in the subtracted image under a raised bar.
        dLastShow = imD; dLastLeak = ~isempty(multD);
        [dLastXY, shpD, dLastRej] = spt_detect(imD, spnDiam.Value, dCal.pixUm, thr, oD);
        dLastXY = spt_bleed_bg('gate', dLastXY, shpD, [], multD, thr, []);
        dLastOff = detOffEr(dLastXY, fr);   % once per detection; redrawDisplay reuses it
        redrawDisplay();
        if strcmpi(ddThrMode.Value,'qual'), gateStr = sprintf('quality ≥ %.4g', spnQual.Value);
        elseif strcmp(ddThrMode.Value,'auto')
            gateStr = sprintf('auto ≤ %.3g%% noise', spnAuto.Value);
            if ~isempty(dAuto)
                gateStr = sprintf(['%s (%.0f spots/frame, %.2f of them noise; a spot within 3 px in the ' ...
                    'next frame: %.0f%% of spots, %.0f%% of noise, %.0f%% by chance%s)'], gateStr, ...
                    dAuto.realPerFrame, dAuto.fpPerFrame, 100*dAuto.partnerReal, 100*dAuto.partnerNoise, ...
                    100*dAuto.partnerChance, tern(dAuto.atFloor, '; at the detection floor', ''));
            end
        else,                               gateStr = sprintf('top %.3g%%', spnPct.Value); end
        % Off-ER matters when the target is an ER protein — under ER-geodesic
        % linking these detections are DISCARDED, so seeing how many there are is how you tell a
        % registration problem or a bad segmentation from genuine off-ER signal.
        offStr = '';
        if haveErSeg()
            nOff = sum(dLastOff(:));
            offStr = sprintf(' · %d off-ER (%.0f%%, dropped by ER-geodesic linking)', ...
                nOff, 100*nOff/max(size(dLastXY,1),1));
        end
        % The µm size is this cell's own — so the readout names the SCALE and where it came from.
        % Without that, a cell running on the panel fallback prints a field of view that looks as
        % authoritative as its neighbour's and is measured with a different ruler.
        % The gate's effect belongs in the numbers as well as the picture: how many it took, and
        % what fraction of the candidates that is, is what tells you the threshold is sane.
        rejStr = '';
        if ~isempty(dLastRej)
            nR = size(dLastRej,1);
            rejStr = sprintf(' · %d rejected as ridge/too wide (%.0f%% of candidates)', ...
                nR, 100*nR/max(nR + size(dLastXY,1),1));
        end
        lblDet.Text = sprintf('%s · %d×%d px (%.1f×%.1f µm @ %.5g µm/px, %s) · diam %.2f µm · %s · thr %s · %d spots%s%s · pooled n=%d', ...
            matched(dCell).key, imW, imH, imW*dCal.pixUm, imH*dCal.pixUm, dCal.pixUm, srcWord(dCal.srcPx), ...
            spnDiam.Value, gateStr, thrStr(thr), size(dLastXY,1), rejStr, offStr, numel(dPool));
        lblDet.FontColor = [0.2 0.4 0.5];
        if strcmp(dCal.srcPx,'panel'), lblDet.FontColor = [0.6 0.4 0.1]; end   % amber: not this cell's own scale
        if dTrunc
            % Loud, because the failure is silent otherwise: you would detect on the handful of
            % pages the chain still reaches and never learn the rest of the movie was not read.
            lblDet.Text = sprintf(['⚠ THIS STACK IS TRUNCATED — it reports %d page(s) but holds ' ...
                'roughly %.0f frames of data. Everything below describes only what is readable. ' ...
                'Re-export it.   ·   %s'], dNfr, dTruncN, lblDet.Text);
            lblDet.FontColor = [0.75 0.1 0.1];
        end
        updateTrkDet();   % keep the Track-tab detection readout in sync
    end

    function redrawDisplay()   % re-display the cached frame + detections (contrast/frame change, no re-detect)
        if isempty(dLastIm) || isempty(axPrev) || ~isgraphics(axPrev), return; end
        lo = dispLo; hi = dispHi; if ~(hi>lo), hi = lo + max(1,abs(lo)*0.01); end
        cla(axPrev);
        showIm = dLastIm;
        if dLastLeak && isequal(size(dLastShow), size(dLastIm)), showIm = dLastShow; end
        imshow(mat2gray(showIm,[lo hi]), 'Parent', axPrev); hold(axPrev,'on');
        orgTxt = drawOrgOverlay(round(sldFrame.Value));   % under the rings, so the rings stay readable
        if ~isempty(dLastXY)
            r = max((spnDiam.Value/dCal.pixUm)/2, 0.75);    % spot RADIUS in image pixels (true diameter)
            th = linspace(0, 2*pi, 24);
            % Every spot a green ring; LINE STYLE is ER membership (solid on / dotted off).
            if numel(dLastOff) ~= size(dLastXY,1), dLastOff = false(size(dLastXY,1),1); end
            GRN = [0.15 1 0.3];
            drawRings(dLastXY(~dLastOff,:), r, th, GRN, '-');
            drawRings(dLastXY( dLastOff,:), r, th, GRN, ':');
        end
        % What the ridge/size gate THREW AWAY. A separate mark, because line style already means
        % ER membership: a MAGENTA CROSS, not a ring — these are
        % not spots, they are the things that were stopped from becoming spots. Magenta is the
        % app's pinned mito colour, which is what they usually are.
        if ~isempty(dLastRej)
            plot(axPrev, dLastRej(:,1), dLastRej(:,2), 'x', ...
                'Color',[1 0.3 1], 'MarkerSize',9, 'LineWidth',1.1);
        end
        hold(axPrev,'off');
        nOff = sum(dLastOff(:)); offTxt = '';
        if haveErSeg(), offTxt = sprintf(', dotted = off-ER: %d', nOff); end
        rejTxt = '';
        if ~isempty(dLastRej)
            rejTxt = sprintf(', magenta × = rejected as ridge/too wide: %d', size(dLastRej,1));
        elseif ~isempty(detOpts().ridgeMax) || ~isempty(detOpts().sizeMax)
            if ~gateFrame(round(sldFrame.Value))
                rejTxt = sprintf(', gate OFF on this frame (on frames = %s)', bleedValue());
            end
        end
        if dLastLeak && isequal(size(dLastShow), size(dLastIm))
            rejTxt = [rejTxt ', leak subtracted'];
        end
        ex = [offTxt rejTxt]; if ~isempty(ex), ex = [' (' ex(3:end) ')']; end   % both start with ', '
        title(axPrev, sprintf('frame %d/%d — %d spots%s%s', round(sldFrame.Value), dNfr, size(dLastXY,1), ex, orgTxt));
    end

    function drawRings(xy, r, th, col, sty, ax)   % one NaN-separated ring per spot, in one plot call
        if isempty(xy), return; end
        if nargin < 5 || isempty(sty), sty = '-'; end
        if nargin < 6 || isempty(ax),  ax  = axPrev; end   % default: the on-screen preview
        cx = xy(:,1) + r*cos(th); cy = xy(:,2) + r*sin(th);
        X = [cx, nan(size(cx,1),1)].'; Y = [cy, nan(size(cy,1),1)].';
        plot(ax, X(:), Y(:), sty, 'Color', col, 'LineWidth', 0.8);
    end

    function tf = haveErSeg()
        tf = dCell >= 1 && dCell <= numel(matched) && ~isempty(matched(dCell).erSeg) && isfile(matched(dCell).erSeg);
    end

    function off = detOffEr(xy, frame)
        % Which detections are NOT on this frame's ER — by the SAME definition strict geodesic
        % linking uses (spt_er_support's 1 px dilation, then spt_on_er), so what the preview marks is
        % exactly what tracking would discard. Deriving it any other way here would let the picture
        % and the tracker disagree.
        %
        % One page is read per frame rather than the whole stack: the ER stack is as long as the
        % movie, and the preview only ever shows one frame. spt_seg_fg_label caches the stack-wide
        % foreground label per file, so the page read is the only cost.
        % The page is the one the RUN reads for this frame (orgPageFor, segEvery-aware). It used to
        % be page = frame, which disagrees with tracking whenever the ER is imaged less often than
        % the particles, and past the end of a shorter ER stack clamped to its last page.
        off = false(size(xy,1),1);
        if isempty(xy) || ~haveErSeg(), return; end
        ep = matched(dCell).erSeg;
        try
            m = orgMaskAt(ep, orgPageFor(frame, ep));
            if isempty(m), return; end                % a frame with no ER page: nothing to mark
            off = ~spt_on_er(xy(:,1:2), spt_er_support(m));
        catch
            off = false(size(xy,1),1);
        end
    end

    function onContrast()
        dispLo = sldCMin.Value; dispHi = sldCMax.Value;
        if dispHi <= dispLo, dispHi = dispLo + max(1,abs(dispLo)*0.01); end
        redrawDisplay();
    end

    function onAutoContrast()
        % Fiji's Brightness&Contrast "Auto" ALGORITHM, transcribed exactly — but deliberately fed a
        % sample of the whole stack rather than the current frame. Fiji applied to one slice gives a
        % different range for every slice; holding one range across the movie is what "looks like
        % Fiji" means when you are scrubbing a 5703-frame acquisition. On this data that is the
        % difference between 167–561 held throughout and 190–819 that changes under the cursor.
        %
        % The old rule was a 1–99.8 percentile stretch, and on a single-molecule movie that is the
        % wrong shape of rule: the frame is almost entirely dark background, so the 99.8th percentile
        % lands inside the noise and every actual spot saturates. ImageJ instead thresholds on the
        % HISTOGRAM COUNT — it walks in from each end until it finds a bin holding more than
        % pixelCount/autoThreshold pixels — which steps over the sparse bright tail instead of
        % clipping it. That is why the preview never looked like Fiji.
        %
        % Repeated clicks halve autoThreshold exactly as ImageJ does, so pressing Auto again
        % stretches further; it resets when the frame or cell changes.
        if isempty(dLastIm), return; end
        if isempty(autoThr) || autoThr < 10, autoThr = 5000; else, autoThr = autoThr/2; end
        v = dLastIm;                                    % fall back to this frame if the cell sample is gone
        if isstruct(gStack) && isfield(gStack,'sample') && ~isempty(gStack.sample), v = gStack.sample; end
        [lo, hi] = spt_ij_auto(v, autoThr);
        if ~isfinite(lo) || ~isfinite(hi) || hi <= lo, lo = gMin; hi = gMax; end
        applyDisplayRange(lo, hi);
    end

    function onResetContrast()
        % Fiji's Reset: the stack's true min–max. A Fiji-saved file stores exactly this range, so
        % prefer the file's own numbers when it has them.
        if dCell < 1 || dCell > numel(matched), return; end
        lo = []; hi = [];
        fc = spt_tiff_calib(matched(dCell).spt);
        if isfinite(fc.dispLo) && isfinite(fc.dispHi), lo = fc.dispLo; hi = fc.dispHi; end
        if isempty(lo) && isstruct(gStack) && isfield(gStack,'rawLo'), lo = gStack.rawLo; hi = gStack.rawHi; end
        if isempty(lo), return; end
        autoThr = [];                                   % a Reset restarts Auto's halving, as in ImageJ
        applyDisplayRange(lo, hi);
    end

    function applyDisplayRange(lo, hi)
        dispLo = clampv(lo, gMin, gMax);
        dispHi = clampv(max(hi, dispLo+eps), dispLo+eps, gMax);
        setSlider(sldCMin, dispLo); setSlider(sldCMax, dispHi);
        redrawDisplay();
    end

    function onPlay()
        if ~isempty(playTimer) && isvalid(playTimer) && strcmp(playTimer.Running,'on'), stopPlay(); return; end
        if dCell < 1 || dNfr < 2, return; end
        if isempty(playTimer) || ~isvalid(playTimer)
            playTimer = timer('ExecutionMode','fixedRate','Period',0.08,'BusyMode','drop','TimerFcn',@(~,~) playTick());
        end
        if ~isempty(btnPlay) && isgraphics(btnPlay), btnPlay.Text = '⏸ Pause'; end
        start(playTimer);
    end

    function stopPlay()
        try, if ~isempty(playTimer) && isvalid(playTimer) && strcmp(playTimer.Running,'on'), stop(playTimer); end, catch, end
        if ~isempty(btnPlay) && isgraphics(btnPlay), btnPlay.Text = '▶ Play'; end
    end

    function playTick()
        if ~isvalid(fig) || dCell < 1 || dNfr < 1, stopPlay(); return; end
        fr = round(sldFrame.Value) + 1; if fr > dNfr, fr = 1; end
        sldFrame.Value = fr; syncFrameNum(); drawDetPreview(); updateRateMarker(); drawnow limitrate;
    end

    function onClose()
        try, if ~isempty(playTimer) && isvalid(playTimer), stop(playTimer); delete(playTimer); end, catch, end
        try, if ~isempty(playerCtl) && isstruct(playerCtl), playerCtl.stop(); end, catch, end
        delete(fig);
    end

    function drawDetHist()
        if isempty(axHist) || ~isgraphics(axHist), return; end
        cla(axHist);
        if ~isempty(dAuto) && ~isempty(ddThrMode) && isgraphics(ddThrMode) && strcmp(ddThrMode.Value,'auto')
            % Auto: the spots of this cell and of noise alone, per frame, by quality. The threshold
            % is where the grey (noise) is the chosen share of the blue (spots).
            c = find(dAuto.counted); qr = vertcat(dAuto.realQ{c});
            qn = []; for i = c, qn = [qn; vertcat(dAuto.nullQ{i}{:})]; end %#ok<AGROW>
            hiQ = max([qr; qn; 1]); ed = linspace(min([qr; qn; 0]), hiQ, 61);
            histogram(axHist, 'BinEdges', ed, 'BinCounts', histcounts(qr, ed) / numel(c), ...
                'FaceColor',[0.5 0.6 0.8], 'EdgeColor','none'); hold(axHist,'on');
            histogram(axHist, 'BinEdges', ed, 'BinCounts', histcounts(qn, ed) / (numel(c)*dAuto.nNull), ...
                'FaceColor',[0.3 0.3 0.3], 'FaceAlpha',0.5, 'EdgeColor','none'); hold(axHist,'off');
            try, set(axHist,'YScale','log'); catch, end
            thr = curDetThr();
            if ~isempty(thr), xline(axHist, thr, 'r-', 'LineWidth',1.5, 'Label','thr'); end
            xlabel(axHist,'DoG quality'); ylabel(axHist,'spots / frame');
            title(axHist, sprintf('spots (blue) and noise alone (grey) · %d frames', numel(c)));
            return
        end
        if isempty(dPool), title(axHist,'(no candidates)'); return; end
        histogram(axHist, dPool, 60, 'FaceColor',[0.5 0.6 0.8], 'EdgeColor','none');
        try, set(axHist,'YScale','log'); catch, end
        thr = curDetThr();
        if ~isempty(thr), xline(axHist, thr, 'r-', 'LineWidth',1.5, 'Label','thr'); end
        xlabel(axHist,'DoG quality'); ylabel(axHist,'count');
        title(axHist, sprintf('pooled candidates n=%d', numel(dPool)));
    end

    function drawDetRate()
        if isempty(axRate) || ~isgraphics(axRate), return; end
        cla(axRate); legend(axRate, 'off'); hRateMk = [];
        if dCell < 1 || dNfr < 1, return; end
        % Counted as the run detects: the gates and the leak subtraction on the frames they apply
        % to, the de-interleaved numbering, and neighbouring PAIRS of frames, so both parities are
        % counted throughout (see spt_count_per_frame). The leak of each sampled frame is kept in
        % dRateCache, so a threshold or gate change does not redo ~100-page medians.
        ro = struct(); [ro.stride, ro.offset] = deintValue();
        ro.detOpts = detOpts(); ro.bleedFrames = bleedValue(); ro.bleedBg = bleedBgValue();
        ro.cache = dRateCache;
        if strcmp(ro.bleedBg, 'median') && isempty(dRateCache)
            lblDet.Text = 'Taking the leak out of the sampled frames (once per cell)…'; drawnow;
        end
        [dRateF, dRateC, dRateCache] = spt_count_per_frame(matched(dCell).spt, spnDiam.Value, dCal.pixUm, curDetThr(), 120, ro);
        bv = bleedValue();
        if any(strcmp(bv, {'odd','even'}))
            % The gates act on one parity, so the two parities are different detections: one line
            % each, or the trace zigzags between them.
            isO = mod(dRateF, 2) == 1;
            plot(axRate, dRateF(isO), dRateC(isO), '-', 'Color',[0.2 0.5 0.7], 'LineWidth',1, 'HitTest','off');
            hold(axRate,'on');
            plot(axRate, dRateF(~isO), dRateC(~isO), '-', 'Color',[0.85 0.4 0.1], 'LineWidth',1, 'HitTest','off');
            lg = {'odd', 'even'}; lg{1 + strcmp(bv,'even')} = [lg{1 + strcmp(bv,'even')} ' (gated)'];
            legend(axRate, lg, 'Location','best', 'AutoUpdate','off', 'HitTest','off');
            ttl = sprintf('spots / frame · median odd %.0f, even %.0f  (click to jump)', ...
                median(dRateC(isO)), median(dRateC(~isO)));
        else
            plot(axRate, dRateF, dRateC, '-', 'Color',[0.2 0.5 0.7], 'LineWidth',1, 'HitTest','off');
            hold(axRate,'on');
            ttl = sprintf('spots / frame · median %.0f  (click to jump)', median(dRateC));
        end
        hRateMk = xline(axRate, round(sldFrame.Value), 'r-', 'HitTest','off');
        hold(axRate,'off');
        xlim(axRate,[1 max(detFrameCount(),2)]); xlabel(axRate,'frame'); ylabel(axRate,'#spots');
        title(axRate, ttl);
        spt_axes_policy(axRate);   % click-to-seek coexists with zoom/pan — see spt_axes_policy
        axRate.ButtonDownFcn = @(s,e) onRateClick();   % click the trace -> go to that frame
    end

    function updateRateMarker()
        if ~isempty(hRateMk) && isgraphics(hRateMk), hRateMk.Value = round(sldFrame.Value); end
    end

    function onRateClick()
        if isempty(axRate) || ~isgraphics(axRate) || dNfr < 1, return; end
        cp = axRate.CurrentPoint; fr = round(cp(1,1));
        fr = min(max(fr,1), max(detFrameCount(),1));   % frames, as the slider counts them
        sldFrame.Value = fr; syncFrameNum();
        drawDetPreview(); updateRateMarker();
    end

    % ---------------- Tab 3: Track (TrackMate-style params + project + batch) ----------------
    function buildTrackTab(parent)
        % FIVE rows: the three control rows, the video export, then the status label. The block
        % grew by 26 + 6 of spacing, so the pane it sits in grew with it — a row added into the old
        % 150 px squeezes every row and clips its text, which no assertion about the controls would
        % catch because they all still exist.
        % SEVEN rows since the colour row: grown by 26 + 6 again, for the same reason.
        g = uigridlayout(parent,[3 1],'RowHeight',{246,'1x',58},'Padding',[8 8 8 8],'RowSpacing',6);
        cp = uigridlayout(g,[7 1],'RowHeight',{26,26,26,26,26,26,38},'Padding',[0 0 0 0],'RowSpacing',6);

        % row 1 — tracking (linking) params
        r1 = uigridlayout(cp,[1 11],'ColumnWidth',{92,54,112,54,78,44,118,14,46,140,'1x'}, ...
            'Padding',[0 0 0 0],'ColumnSpacing',6);
        uilabel(r1,'Text','Link dist (µm)','HorizontalAlignment','right');
        spnLink = uispinner(r1,'Limits',[0.05 10],'Value',DEF.linkUm,'Step',0.1);
        uilabel(r1,'Text','Max gap dist (µm)','HorizontalAlignment','right');
        spnGap = uispinner(r1,'Limits',[0.05 20],'Value',DEF.gapUm,'Step',0.1, ...
            'Enable',matlab.lang.OnOffSwitchState(~startsWith(DEF.linker,'Motion')));   % the motion linker has no gap distance
        uilabel(r1,'Text','Max gap (fr)','HorizontalAlignment','right');
        spnInt = uispinner(r1,'Limits',[0 20],'Value',DEF.maxGap,'Step',1);
        ddMode = uidropdown(r1,'Items',{'Euclidean','ER-penalty','ER-geodesic'},'Value',DEF.mode, ...
            'ValueChangedFcn',@(s,e) onLinkModePicked(), ...
            'Tooltip',['Linking mode, softest→strictest. Euclidean = distance only. ER-penalty = SOFT: ' ...
            'distance·(1+λ·off-ER-fraction) — off-ER links cost more but are allowed. ER-geodesic = STRICT: ' ...
            'shortest path THROUGH the ER, and off-ER / unreachable links are FORBIDDEN (on-ER links only; ' ...
            '±1 px offset tolerated). In strict mode a detection off its OWN frame''s ER is excluded from ' ...
            'tracking entirely — it stays in the spots CSV with a blank TRACK_ID — so expect fewer, shorter ' ...
            'tracks; and a frame whose ER mask is missing contributes NOTHING (fails closed), counted in the ' ...
            'settings file as tracking.frames_no_er_mask. A cell with no ER segmentation at all is explicitly ' ...
            'downgraded to Euclidean, with the requested mode recorded as tracking.link_mode_req.']);
        uilabel(r1,'Text','λ','HorizontalAlignment','right');
        spnLam = uispinner(r1,'Limits',[0 20],'Value',DEF.lambda,'Step',0.5,'Tooltip','ER penalty weight (ER modes)');
        uibutton(r1,'Text','⚖ Compare methods','ButtonPushedFcn',@(s,e) onCompareModes(), ...
            'Tooltip',['Open a window comparing all 3 linking methods (Euclidean · ER-penalty · ER-geodesic) on the ' ...
            'current Detect cell: track counts per method, plus a list of the places they link a spot differently — ' ...
            'pick one and it plays as three side-by-side videos, one per method, over the real frames. Saves an MP4.']);
        uilabel(r1,'Text','');   % spacer

        % row 1b — WHICH linker, WHICH detector, and an optional file of real frame times. The
        % defaults (LAP, single frame, no file) are what every existing project was run with, so
        % nothing changes until one of these is touched.
        r1b = uigridlayout(cp,[1 10],'ColumnWidth',{46,150,72,170,58,150,84,'1x',58,54},'Padding',[0 0 0 0],'ColumnSpacing',6);
        uilabel(r1b,'Text','Linker','HorizontalAlignment','right');
        ddLinker = uidropdown(r1b,'Items',{'LAP (distance)','Motion model','Motion + continuity'},'Value',DEF.linker, ...
            'ValueChangedFcn',@(s,e) onLinkerPicked(), ...
            'Tooltip',['LAP = nearest within Link dist, gaps closed afterwards (the original). Motion model = each track ' ...
            'carries its own estimate of how fast it moves, so slow and fast molecules get different reach in one pass; a ' ...
            'track may end rather than take an unlikely link; gaps are decided in the same assignment; blank pages are ' ...
            'skipped on a real time axis. Link dist is then only a hard cap and Max gap dist is not used. Adds a ' ...
            'LINK_MARGIN column to the spots CSV. Works with all three ER modes. Motion + continuity = the motion model, ' ...
            'and a track that missed frames may not take a spot when a track seen in the previous frame was nearer it ' ...
            'and would be left with nothing: the spot was already there a frame ago, so the gap track would be borrowing ' ...
            'its neighbour. On a real cell it refused 156 of 112,608 links, mostly long gap jumps; on simulations it ' ...
            'changed the share of right links by under 0.1 point.']);
        uilabel(r1b,'Text','Tracks end','HorizontalAlignment','right');
        ddEnd = uidropdown(r1b,'Items',{'Strict (1 in 1,000)','Balanced (1 in 10,000)','Lenient (1 in 100,000)'}, ...
            'ItemsData',{0.999, 0.9999, 0.99999},'Value',DEF.pKeep,'Enable',matlab.lang.OnOffSwitchState(startsWith(DEF.linker,'Motion')), ...
            'Tooltip',['Motion model only: how unlikely a step must be before the track ends instead of taking it. ' ...
            'Strict = fewest wrong links, but it also cuts real tracks at their rare long steps. Lenient = long tracks, with ' ...
            'about as many wrong links as LAP. Measured at max gap 2 (2026-11-16): of the hand-annotated VAPB binding events ' ...
            'that a 2-frame gap can keep whole at all, Strict keeps 54%, Balanced 77%, Lenient 91%; on simulated proteins the ' ...
            'share of long tracks with no wrong link is 31-88% Strict, 24-72% Balanced, 17-56% Lenient (LAP: 17-42%).']);
        uilabel(r1b,'Text','Detector','HorizontalAlignment','right');
        ddDetMode = uidropdown(r1b,'Items',{'Single frame','Multi-frame'},'Value',DEF.detector, ...
            'Tooltip',['Single frame = each frame on its own at the cell''s threshold (the original). Multi-frame = candidates ' ...
            'down to 0.7x the threshold, kept only if the previous or next frame backs them up, and spots too wide for one ' ...
            'molecule are split in two. Finds more of the dim molecules without letting noise in.']);
        uilabel(r1b,'Text','Frame times','HorizontalAlignment','right');
        eTimes = uieditfield(r1b,'text','Placeholder','optional: a file with one time per stack page (else <movie>_times.csv beside the movie, else one dt)', ...
            'Tooltip',['A text/CSV file with one row per PAGE of the stack: when each page was taken (s, or ms if the header says so), ' ...
            'or the interval to the next page (header containing dt). Used for every ticked cell, so it only makes sense when one cell ' ...
            'is run - for a batch, put <movie stem>_times.csv next to each movie instead; it is picked up by itself.']);
        uibutton(r1b,'Text','Pick…','ButtonPushedFcn',@(s,e) onPickTimes());
        uibutton(r1b,'Text','Clear','ButtonPushedFcn',@(s,e) set(eTimes,'Value',''));

        % row 2 — project + run + detection readout
        detTip = ['Detection is not re-tuned here. Every cell is detected with the Detect tab''s threshold ' ...
            'setting (Top %, Quality ≥ or Auto, and its number) and gets its own threshold from it; the ' ...
            'spot diameter is each cell''s own.'];
        % SEVEN columns, not six: adding a child beyond a uigridlayout's declared size does not
        % error, it silently WRAPS onto a new row — which squashed this whole row to a sliver with
        % the project path unreadable. Every button added here must come with a column.
        r2 = uigridlayout(cp,[1 7],'ColumnWidth',{60,'1x',58,150,120,124,150},'Padding',[0 0 0 0],'ColumnSpacing',6);
        uilabel(r2,'Text','Project','HorizontalAlignment','right');
        eProj = uieditfield(r2,'text','Placeholder','local output folder — tracks/ written here');
        uibutton(r2,'Text','Pick…','ButtonPushedFcn',@(s,e) onPickProject());
        lblTrkDet = uilabel(r2,'Text','det: —','HorizontalAlignment','right','FontColor',[0.30 0.45 0.55], ...
            'Tooltip','Detection setting the current Detect-tab cell will be tracked with (diameter + Top% / absolute threshold).');
        btR = uibutton(r2,'Text','▶ Run this cell','FontWeight','bold','BackgroundColor',[0.18 0.45 0.70], ...
            'FontColor','w','ButtonPushedFcn',@(s,e) onTrackRun(),'Tooltip',detTip);
        btB = uibutton(r2,'Text','▶▶ Run all ticked','FontWeight','bold','ButtonPushedFcn',@(s,e) onTrackBatch(),'Tooltip',detTip);
        % Run every ticked cell at the Top % showing right now, switching the tab to Top % first. Since
        % 2026-12-05 "Run all ticked" also takes the tab's setting for every cell (resolveDetThr); this
        % one also clears every previewed threshold, so each cell re-pools its OWN frames at that
        % percentage. Same setting everywhere, a threshold per cell.
        btPct = uibutton(r2,'Text',sprintf('▶▶ Run all @ Top %.3g%%', DEF.topPct),'FontWeight','bold', ...
            'BackgroundColor',[0.20 0.55 0.35],'FontColor','w', ...
            'ButtonPushedFcn',@(s,e) onTrackBatchPct(), ...
            'Tooltip',['Run every ticked cell at the Top %% shown on the Detect tab, whatever any ' ...
            'of them was previewed at. Each cell still pools its OWN frames, so each gets its own ' ...
            'absolute threshold — the percentage is shared, the number is not. Use this for a ' ...
            'batch you have not tuned cell by cell.']);

        % row 2b — WHICH COLOUR. The same control as the Detect tab's channel picker: switching here
        % switches there, and the filter, the player and Export below act on the colour shown.
        r2b = uigridlayout(cp,[1 5],'ColumnWidth',{60,190,140,170,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',6);
        uilabel(r2b,'Text','Colour','HorizontalAlignment','right');
        ddChanTrk = uidropdown(r2b,'Items',{'(single)'},'ItemsData',{1},'Tag','trackChanTrk','Enable','off', ...
            'ValueChangedFcn',@(s,e) onChanTrkPick(), ...
            'Tooltip',['Which colour the Detect tab, the filter, the player and Export show. Each colour keeps its ' ...
            'own Detect settings (threshold, Top %, diameter, gates), because two dyes do not have the same ' ...
            'signal-to-noise. Declare two colours with the channel picker on the Detect tab.']);
        cbAllCol = uicheckbox(r2b,'Text','Run both colours','Value',false,'Enable','off','Tag','runAllColours', ...
            'Tooltip',['Run (this cell or all ticked) tracks every cell in each colour, each with its own Detect ' ...
            'settings, stack and frame interval, into its own files (<cell>__<colour>_spots.csv). The linking ' ...
            'settings above are shared. "Run all @ Top %" sets the Top % of the colour shown only; the other ' ...
            'colour keeps its own.']);
        btTwoCol = uibutton(r2b,'Text','⚖ Two-colour check…','Enable','off','Tag','twoColourCheck', ...
            'ButtonPushedFcn',@(s,e) onTwoColourCheck(), ...
            'Tooltip',['For one protein labelled in two colours: pool both colours'' spots, track them with each ' ...
            'linking setting, and count the links that jump from one colour to the other. A molecule never ' ...
            'changes colour, so each jump is a mislink, and the total follows from the jumps. Gives each ' ...
            'setting''s mislink rate on this cell (spt_two_colour_check). Run both colours first.']);
        lblCol = uilabel(r2b,'Text','One colour. To track two, declare them with the channel picker on the Detect tab.', ...
            'FontColor',[0.40 0.40 0.45]);

        % row 3 — filter tracks + export the _filtered pair
        r3 = uigridlayout(cp,[1 12],'ColumnWidth',{32,'1x',134,58,142,58,92,58,58,52,120,96},'Padding',[0 0 0 0],'ColumnSpacing',6);
        uilabel(r3,'Text','Cell','HorizontalAlignment','right');
        ddCur = uidropdown(r3,'Items',{'(scan first)'},'ValueChangedFcn',@(s,e) onCurCell());
        uilabel(r3,'Text','Min track length (fr)','HorizontalAlignment','right');
        spnMinLen = uispinner(r3,'Limits',[1 1e5],'Value',DEF.minLen,'Step',1,'ValueChangedFcn',@(s,e) onCurParam());
        uilabel(r3,'Text','Min displacement (µm)','HorizontalAlignment','right');
        spnMinDisp = uispinner(r3,'Limits',[0 100],'Value',DEF.minDispUm,'Step',0.1,'ValueChangedFcn',@(s,e) onCurParam());
        uilabel(r3,'Text','Max crowding','HorizontalAlignment','right');
        spnCrowd = uispinner(r3,'Limits',[0 99],'Value',DEF.crowdMax,'Step',0.1,'ValueChangedFcn',@(s,e) onCurParam(), ...
            'Tooltip',['Leave out tracks from crowded places. Crowding = the mean number of OTHER detections within the radius on ' ...
            'the right of the track''s localizations, in the same frame - the same "local density (mean)" as the Analyze tool''s track viewer. ' ...
            'That is where a link can jump to another molecule, so it is where checking tracks by hand takes longest. 99 = off. ' ...
            'The track list on the right shows each track''s value - sort by it to see where to set this.']);
        uilabel(r3,'Text','within µm','HorizontalAlignment','right');
        spnCrowdR = uispinner(r3,'Limits',[0.1 20],'Value',DEF.crowdUm,'Step',0.5,'ValueChangedFcn',@(s,e) onCrowdRadius(), ...
            'Tooltip','Radius of the crowding count, µm. Independent of the linking distance.');
        btExp = uibutton(r3,'Text','Export cell','FontWeight','bold','BackgroundColor',[0.18 0.45 0.70],'FontColor','w', ...
            'ButtonPushedFcn',@(s,e) onCurApply(false), ...
            'Tooltip','Write _tracks_filtered.xml + _spots_filtered.csv for this cell (only tracks are filtered; every detection is kept).');
        btExpAll = uibutton(r3,'Text','Export all','FontWeight','bold','ButtonPushedFcn',@(s,e) onCurApply(true), ...
            'Tooltip','Same, for every tracked cell.');

        % row 4 — one shared status line (bold + larger: this is the only live progress readout)
        % ---- VIDEO: the raw frames with the detected spots and the segmentation, NO tracks -----
        % Separate from "⚖ Compare methods", which records the LINKING. This records what the
        % detector and the masks say, frame by frame, which is what you look at when judging whether
        % a spot is real or whether a mask is on the right page — questions that have nothing to do
        % with how the spots were joined up.
        r4 = uigridlayout(cp,[1 8],'ColumnWidth',{44,62,62,56,50,110,120,'1x'}, ...
            'Padding',[0 0 0 0],'ColumnSpacing',6);
        uilabel(r4,'Text','Video','HorizontalAlignment','right');
        spnTvA = uispinner(r4,'Limits',[1 Inf],'Value',1,'RoundFractionalValues',true,'FontSize',9, ...
            'Tooltip','First frame to record, numbered as the Detect slider numbers them.');
        spnTvB = uispinner(r4,'Limits',[1 Inf],'Value',1,'RoundFractionalValues',true,'FontSize',9, ...
            'Tooltip','Last frame to record.');
        spnTvEvery = uispinner(r4,'Limits',[1 1000],'Value',1,'RoundFractionalValues',true,'FontSize',9, ...
            'Tooltip',['Record every Nth frame. Every frame is re-detected and re-rendered, so a ' ...
                       'few hundred ms each; stepping by 5 or 10 previews a long movie quickly.']);
        spnTvFps = uispinner(r4,'Limits',[1 60],'Value',10,'RoundFractionalValues',true,'FontSize',9, ...
            'Tooltip','Playback rate of the written file.');
        chkTvSpots = uicheckbox(r4,'Text','spots','Value',true, ...
            'Tooltip','Draw the detection rings. Untick for the raw frames and the masks alone.');
        uibutton(r4,'Text','🎥 Save video…','Tag','trkSaveVid','FontSize',9, ...
            'ButtonPushedFcn',@(s,e) onTrkSaveVideo(), ...
            'Tooltip',['Render the range for THIS tab''s cell and write it as MP4 or AVI. Rendered ' ...
                       'off-screen, so it neither disturbs the Detect preview nor needs that tab ' ...
                       'to be on the same cell.']);
        lblTvid = uilabel(r4,'Text','','FontSize',9,'FontColor',[0.45 0.45 0.5]);

        lblTrk = uilabel(cp,'Text','Set a project folder, then Run. Filter by length / displacement, then Export the _filtered pair for the Analyze tool.', ...
            'FontColor',[0.45 0.45 0.45],'FontSize',13.5,'FontWeight','bold');
        try, lblTrk.WordWrap = 'on'; catch, end   % the filter summary is long; never clip its tail
        lblCur = lblTrk;   % the filter code writes to this same status line

        % ---- main: left = filter feedback plots, right = embedded player ----
        mn = uigridlayout(g,[1 3],'ColumnWidth',{'1.05x',250,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',8);
        lp = uigridlayout(mn,[2 1],'RowHeight',{'0.85x','1.15x'},'Padding',[0 0 0 0],'RowSpacing',6);
        axCur = uiaxes(lp); title(axCur,'track length distribution');
        axCurTrk = uiaxes(lp); axCurTrk.Toolbar.Visible = 'off'; title(axCurTrk,'tracks: kept vs removed');
        spt_axes_policy([axCur axCurTrk]);
        % middle: every KEPT track, to click and play - so a setting is judged on the tracks you choose
        % (the longest, the most crowded, the least certain link), not on eight at random
        tp = uigridlayout(mn,[2 1],'RowHeight',{28,'1x'},'Padding',[0 0 0 0],'RowSpacing',4);
        uilabel(tp,'Text','Kept tracks — click to play (shift/⌘ for several); click a header to sort', ...
            'FontColor',[0.5 0.5 0.5],'WordWrap','on','FontSize',11);
        tblTrk = uitable(tp,'ColumnName',{'ID','len','disp µm','crowd','margin'},'ColumnSortable',true, ...
            'ColumnWidth',{52,40,52,46,'auto'},'RowName',{},'SelectionType','row','Multiselect','on', ...
            'SelectionChangedFcn',@(s,e) onTrackPicked(e), ...
            'Tooltip',['len = localizations. disp = start-to-end distance. crowd = mean other detections within the crowding radius in the ' ...
            'same frame (radius: the box next to Max crowding). margin = the track''s least certain link (motion linker only; near 0 = it could as well have gone elsewhere).']);
        rp = uigridlayout(mn,[2 1],'RowHeight',{28,'1x'},'Padding',[0 0 0 0],'RowSpacing',4);
        ph = uigridlayout(rp,[1 3],'ColumnWidth',{196,58,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',6);
        uibutton(ph,'Text','🎲 Play N random','ButtonPushedFcn',@(s,e) sampleVideo(), ...
            'Tooltip','Animate N random tracks that PASS the current filter, over the SPT frames in the player below.');
        spnSampN = uispinner(ph,'Limits',[1 40],'Value',8,'Step',1,'Tooltip','How many random (kept) tracks to play.');
        uilabel(ph,'Text','random KEPT tracks · play · scrub · ER/mito overlay · save video','FontColor',[0.5 0.5 0.5]);
        playerCtl = spt_track_movie(rp);     % embedded player fills rp''s second row

        txtLog = uitextarea(g,'Editable','off','Value',{'Track log:'});
    end

    function updateTrkDet()   % live readout of the detection setting the current cell will track with
        if isempty(lblTrkDet) || ~isgraphics(lblTrkDet), return; end
        if dCell < 1 || dCell > numel(matched), lblTrkDet.Text = 'det: —'; return; end
        u = uiPolicy(); c = resolveDetThr(matched(dCell), u.mode, u.qual, u.pct, u.auto);   % as a run takes it
        switch c.thrMode
            case 'qual', ds = sprintf('Q ≥ %.3g', c.qualThr); long = sprintf('quality ≥ %.4g', c.qualThr);
            case 'auto', ds = sprintf('auto %.3g%%', c.autoFalsePct); long = sprintf('auto, ≤ %.3g%% of spots noise', c.autoFalsePct);
            otherwise,   ds = sprintf('Top %.3g%%', c.keepPct); long = sprintf('Top %.3g%%', c.keepPct);
        end
        if ~strcmp(c.thrMode,'qual')
            if isfield(c,'thrAbs') && ~isempty(c.thrAbs)
                ds = sprintf('%s · thr %s', ds, thrStr(c.thrAbs)); long = sprintf('%s; threshold %s, from this cell''s preview', long, thrStr(c.thrAbs));
            else
                long = sprintf('%s; the run works out this cell''s threshold from its own frames', long);
            end
        end
        lblTrkDet.Text = ['det: ' ds];
        lblTrkDet.Tooltip = sprintf(['The next run detects %s with %s, spot diameter %.2g µm. The Detect tab''s ' ...
            'threshold setting applies to every cell; each gets its own threshold from it.'], c.key, long, getf(c,'diamUm',DEF.diamUm));
    end

    function fillTrackList()   % the KEPT tracks, longest first (at most 5000 rows)
        if isempty(tblTrk) || ~isgraphics(tblTrk), return; end
        if isempty(curC) || isempty(curC.len), tblTrk.Data = []; tblIds = []; return; end
        k = find(curKept()); [~, o] = sort(curC.len(k), 'descend'); k = k(o(1:min(end, 5000)));
        tblIds = curC.trackId(k);
        tblTrk.Data = [curC.trackId(k), curC.len(k), round(curC.dispUm(k), 2), round(curC.crowd(k), 2), round(curC.minMargin(k), 2)];
        try, tblTrk.Selection = []; catch, end
    end

    function onTrackPicked(e)   % play the clicked track(s)
        rows = []; try, rows = unique(e.Selection(:, 1))'; catch, end
        if isempty(rows) || isempty(tblIds), return; end
        rows = rows(rows >= 1 & rows <= numel(tblIds)); if isempty(rows), return; end
        sel = tblIds(rows(1:min(end, 40)));
        R = playRFromCur();
        if isempty(R), setTrk('Could not load the image for this cell.',[0.6 0.4 0.1]); return; end
        playerCtl.load(R, sel);
        setTrk(sprintf('Playing track %s.', strjoin(arrayfun(@(v) sprintf('%d', v), sel(:)', 'uni', 0), ', ')), [0.2 0.5 0.2]);
    end

    function sampleVideo()   % play N random KEPT tracks in the embedded player
        if isempty(curC) || isempty(curC.len), setTrk('Run or pick a tracked cell first.',[0.6 0.4 0.1]); return; end
        km = curKept(); keptIds = curC.trackId(km);
        if isempty(keptIds), setTrk('No tracks pass the current filter — loosen min length / displacement.',[0.6 0.4 0.1]); return; end
        K = min(round(spnSampN.Value), numel(keptIds));
        sel = keptIds(randperm(numel(keptIds), K));
        R = playRFromCur();
        if isempty(R), setTrk('Could not load the image for this cell.',[0.6 0.4 0.1]); return; end
        playerCtl.load(R, sel);
        setTrk(sprintf('Playing %d random kept tracks in the player.', K),[0.2 0.5 0.2]);
    end

    function R = playRFromCur()   % reconstruct a minimal R (for the player) from the loaded cell's CSV
        R = [];
        if isempty(curC) || dCurCell < 1 || dCurCell > numel(matched), return; end
        c = matched(dCurCell); if ~isfile(c.spt), return; end
        S = curC.spots;
        R = struct(); [~, R.base] = fileparts(c.spt); R.sptPath = c.spt;
        R.erPath   = ''; if ~isempty(c.erSeg)   && isfile(c.erSeg),   R.erPath   = c.erSeg;   end
        R.mitoPath = ''; if ~isempty(c.mitoSeg) && isfile(c.mitoSeg), R.mitoPath = c.mitoSeg; end
        R.segEvery = runSegEvery(fullfile(projDir(), 'tracks', [stemNow(R.base) '_settings.txt']));
        % THIS cell's pixel size, not the Detect tab's. The filter cell is selected independently, so
        % using the other tab's scale put every overlay in the wrong place whenever the two cells
        % came off different rigs — the same mistake already fixed for dt in drawCurHist below.
        % Hand over how this cell's frames map onto pages, so the overlay reads the right organelle
        % page and the image the right SPT page. Without it the player re-derives from page counts,
        % which is right for a plain movie and wrong for a de-interleaved one.
        R.frameStride = getf(c,'frameStride',1); R.frameOffset = getf(c,'frameOffset',0);
        R.x = colv(S,'X_um')/cCal.pixUm + 1; R.y = colv(S,'Y_um')/cCal.pixUm + 1;   % µm -> 1-based px
        R.frame = colv(S,'FRAME'); R.trackId = colv(S,'TRACK_ID');   % EVERY detection: the noise-reduced view needs them all
        R.pxUm = cCal.pixUm; R.outDir = fullfile(projDir(), 'tracks');
    end

    function onPickProject()
        start = pwd; if ~isempty(eProj.Value) && isfolder(eProj.Value), start = eProj.Value; end
        d = uigetdir(start, 'Pick a LOCAL project / output folder');
        if isequal(d, 0), return; end
        eProj.Value = d;
    end

    function onLinkerPicked()
        % the motion linker has no separate gap distance: say so by greying the spinner
        if ~isempty(spnGap) && isgraphics(spnGap)
            spnGap.Enable = matlab.lang.OnOffSwitchState(~startsWith(ddLinker.Value,'Motion'));
        end
        if ~isempty(ddEnd) && isgraphics(ddEnd)
            ddEnd.Enable = matlab.lang.OnOffSwitchState(startsWith(ddLinker.Value,'Motion'));
        end
    end

    function onPickTimes()
        start = pwd; if ~isempty(eProj.Value) && isfolder(eProj.Value), start = eProj.Value; end
        [fn, fp] = uigetfile({'*.csv;*.txt;*.tsv','Frame times (*.csv, *.txt, *.tsv)'}, 'Pick the frame-times file', start);
        if isequal(fn, 0), return; end
        eTimes.Value = fullfile(fp, fn);
    end

    function prm = gatherPrm()
        switch ddMode.Value
            case 'Euclidean',   mode = 'euclid';
            case 'ER-geodesic', mode = 'geodesic';
            otherwise,          mode = 'penalty';
        end
        % The SHARED tracking params. pxUm/dtS carry the panel FALLBACK only — runCells replaces both
        % with each cell's own before that cell is processed, and onCompareModes replaces them with
        % the compared cell's. Nothing downstream should ever be handed this pair unexamined.
        prm = struct('linkUm',spnLink.Value,'gapUm',spnGap.Value,'maxGap',round(spnInt.Value), ...
            'useEr',~strcmp(mode,'euclid'),'linkMode',mode,'lambda',spnLam.Value, ...
            'pxUm',FBPXUM,'dtS',FBDTS,'pxUmSrc','panel','dtSSrc','panel');
        d = detOpts(); prm.ridgeMax = d.ridgeMax; prm.sizeMax = d.sizeMax; prm.alignDeg = d.alignDeg;
        prm.segEvery = segEveryValue();
        [prm.frameStride, prm.frameOffset] = deintValue();
        ch = chanNow();
        prm.chKey = ch.key; prm.chLabel = ch.label; prm.dtFrame = ch.dt_s;
        prm.bleedFrames = 'all';
        if ~isempty(ddBleed) && isgraphics(ddBleed), prm.bleedFrames = ddBleed.Value; end
        % the leak subtraction: added only when on, so a default run hands over the struct it always did
        if ~strcmp(bleedBgValue(), 'off'), prm.bleedBg = bleedBgValue(); end
        prm.thrFrames = 'all';
        if ~isempty(ddThrFrom) && isgraphics(ddThrFrom), prm.thrFrames = ddThrFrom.Value; end
        % linker / detector / frame times: fields are added ONLY when changed from the defaults, so a
        % default run hands spt_process_cell exactly the struct it always did
        if ~isempty(ddLinker) && isgraphics(ddLinker) && startsWith(ddLinker.Value,'Motion')
            prm.linker = 'motion';
            if strcmp(ddLinker.Value,'Motion + continuity'), prm.continuity = true; end
            if ~isempty(ddEnd) && isgraphics(ddEnd), prm.pKeep = ddEnd.Value; end
        end
        if ~isempty(ddDetMode) && isgraphics(ddDetMode) && strcmp(ddDetMode.Value,'Multi-frame'), prm.detMode = 'spacetime'; end
        if ~isempty(eTimes) && isgraphics(eTimes) && ~isempty(strtrim(eTimes.Value)), prm.timesFile = strtrim(eTimes.Value); end
    end

    function detSay(msg, col)
        if isempty(lblDet) || ~isgraphics(lblDet), return; end
        lblDet.Text = msg;
        if nargin >= 2, lblDet.FontColor = col; end
    end

    function fillChanList()
        % The project's tracked colours. A project with no tracked_channels.json gets the
        % single-colour default plus one offer to declare an interleaved pair, which is the case
        % this exists for; declaring it writes the file and nothing else changes until a colour is
        % actually picked.
        if isempty(ddChan) || ~isgraphics(ddChan), return; end
        trackChans = spt_tracked_channels('load', projDir());
        items = {}; data = {};
        for i = 1:numel(trackChans)
            c = trackChans(i);
            if isempty(c.key), items{end+1} = '(single)'; else, items{end+1} = c.label; end %#ok<AGROW>
            data{end+1} = i; %#ok<AGROW>
        end
        if numel(trackChans) == 1 && isempty(trackChans(1).key)
            items{end+1} = 'declare two colours (odd/even)…'; data{end+1} = -1;
            items{end+1} = 'declare two colours (two files)…'; data{end+1} = -2;
        end
        ddChan.Items = items; ddChan.ItemsData = data;
        if ~any(cellfun(@(d) isequal(d, ddChan.Value), data)), ddChan.Value = data{1}; end
        onChanPick(true);
        syncChanTrk();
    end

    function onChanPick(quiet)
        if nargin < 1, quiet = false; end
        if isempty(ddChan) || ~isgraphics(ddChan), return; end
        if isequal(ddChan.Value, -1)
            % Declare the pair, once. Odd pages and even pages of the same stack, each with its own
            % dt left to be derived until someone knows better.
            C = [struct('key','ch1','label','ch1 (odd pages)','stride',2,'offset',0,'dt_s',NaN,'file',''), ...
                 struct('key','ch2','label','ch2 (even pages)','stride',2,'offset',1,'dt_s',NaN,'file','')];
            if isempty(projDir())
                detSay('Pick a project folder first — the colours are saved with it.', [0.6 0.4 0.1]);
                ddChan.Value = ddChan.ItemsData{1}; return;
            end
            try, spt_tracked_channels('save', projDir(), C);
            catch ME, detSay(['Could not save the colours: ' ME.message], [0.75 0.1 0.1]); return; end
            fillChanList();
            if numel(ddChan.ItemsData) >= 1, ddChan.Value = ddChan.ItemsData{1}; onChanPick(); end
            detSay('Two colours declared: ch1 on the odd pages, ch2 on the even. Pick one and track it, then the other.', [0.1 0.5 0.2]);
            return;
        end
        if isequal(ddChan.Value, -2)
            C = declareTwoFiles();
            if isempty(C), ddChan.Value = ddChan.ItemsData{1}; return; end
            try, spt_tracked_channels('save', projDir(), C);
            catch ME, detSay(['Could not save the colours: ' ME.message], [0.75 0.1 0.1]); ddChan.Value = ddChan.ItemsData{1}; return; end
            % Re-scan: a folder that holds both colours' files listed each as a cell of its own.
            if ~isempty(rescanFcn), rescanFcn(); else, fillChanList(); end
            detSay(sprintf(['Two colours declared, one file each: %s and %s. Each has its own Detect settings - ' ...
                'set the threshold for one, switch, set the other. Track tab: Run both colours.'], C(1).label, C(2).label), [0.1 0.5 0.2]);
            return;
        end
        i = ddChan.Value;
        if isempty(trackChans) || ~isnumeric(i) || i < 1 || i > numel(trackChans), return; end
        c = trackChans(i);
        changed = switchColour(i);           % this colour's Detect settings, and its own stack
        % Picking a colour IS picking its pages: keep the de-interleave control in step rather than
        % leaving two controls that can disagree about which pages are being read.
        if ~isempty(ddDeint) && isgraphics(ddDeint)
            if c.stride == 2 && c.offset == 0,     ddDeint.Value = 'odd pages';
            elseif c.stride == 2 && c.offset == 1, ddDeint.Value = 'even pages';
            elseif c.stride == 1,                  ddDeint.Value = 'off';
            end
        end
        if ~isempty(spnChanDt) && isgraphics(spnChanDt)
            if isempty(c.key), spnChanDt.Enable = 'off'; else, spnChanDt.Enable = 'on'; end
            v = 0; if isfinite(c.dt_s) && c.dt_s > 0, v = c.dt_s; end
            spnChanDt.Value = v;
        end
        syncChanTrk();
        if ~quiet
            % A different colour is a different movie, or different pages of it, with its own
            % settings: reload the Detect view from the cell (onDetParam would first write the
            % OLD colour's controls onto it), and show this colour's tracks on the Track tab.
            if changed && dCell >= 1, onDetCell(); else, onDetParam('deint'); end
            if changed && dCurCell >= 1, onCurCell(); end
        end
    end

    function onChanDt()
        % 0 means derive (page interval x stride). Saved with the project immediately: a dt typed in
        % and lost on the next open is worse than no control at all.
        if isempty(ddChan) || ~isgraphics(ddChan) || isempty(trackChans), return; end
        i = ddChan.Value;
        if ~isnumeric(i) || i < 1 || i > numel(trackChans), return; end
        v = spnChanDt.Value; if v <= 0, v = NaN; end
        trackChans(i).dt_s = v;
        if ~isempty(projDir())
            try, spt_tracked_channels('save', projDir(), trackChans);
            catch ME, detSay(['Could not save the frame interval: ' ME.message], [0.75 0.1 0.1]); end
        end
    end

    function changed = switchColour(i)
        % EACH COLOUR KEEPS ITS OWN DETECT SETTINGS. Two dyes do not have the same signal-to-noise, so
        % one threshold cannot serve both. The fields on each cell (diamUm, keepPct, thrMode, qualThr,
        % thrAbs, the gates) always hold the CURRENT colour's values - everything else in the app
        % reads them there - and the other colours' wait in .perColour until picked. A colour never
        % picked before starts from the current values with its threshold cleared, so it is pooled
        % from its own frames. The Detect-tab setting (mode, quality, Top %, diameter) is kept per
        % colour too, because a run gives it to every cell of that colour.
        changed = false;
        if isempty(trackChans) || i < 1 || i > numel(trackChans), return; end
        c = trackChans(i); newF = colFld(c.key); oldF = colFld(colKey);
        if ~strcmp(newF, oldF)
            colUi.(oldF) = uiPolicy();
            for k = 1:numel(matched)
                matched(k).perColour.(oldF) = detFieldsOf(matched(k));
                pc = matched(k).perColour;
                if isstruct(pc) && isfield(pc, newF), matched(k) = applyDet(matched(k), pc.(newF));
                else, matched(k).thrAbs = []; end
            end
            if isfield(colUi, newF), setUiPolicy(colUi.(newF)); end
            colKey = c.key; changed = true;
        end
        % its stack: the cell's own, or (one file per colour) the file named for this colour
        for k = 1:numel(matched)
            if ~isfield(matched, 'sptScan') || isempty(matched(k).sptScan), continue; end
            p = spt_colour_path(matched(k).sptScan, trackChans, i);
            if ~strcmp(p, matched(k).spt), matched(k).spt = p; changed = true; end
        end
    end

    function f = colFld(key)
        if isempty(key), f = 'single'; else, f = key; end
    end

    function s = detFieldsOf(m)
        s = struct();
        for f = detColFields()
            if isfield(m, f{1}), s.(f{1}) = m.(f{1}); else, s.(f{1}) = []; end
        end
    end

    function m = applyDet(m, s)
        for f = detColFields()
            if isfield(s, f{1}), m.(f{1}) = s.(f{1}); else, m.(f{1}) = []; end
        end
    end

    function f = detColFields()
        f = {'diamUm','keepPct','thrMode','qualThr','autoFalsePct','thrAbs','ridgeMax','sizeMax','alignDeg','frameStride','frameOffset'};
    end

    function u = uiPolicy()
        u = struct('mode','pct','qual',0,'pct',6,'diam',0.5,'auto',1);
        if ~isempty(ddThrMode) && isgraphics(ddThrMode), u.mode = ddThrMode.Value; end
        if ~isempty(spnAuto)   && isgraphics(spnAuto),   u.auto = spnAuto.Value;   end
        if ~isempty(spnQual)   && isgraphics(spnQual),   u.qual = spnQual.Value;   end
        if ~isempty(spnPct)    && isgraphics(spnPct),    u.pct  = spnPct.Value;    end
        if ~isempty(spnDiam)   && isgraphics(spnDiam),   u.diam = spnDiam.Value;   end
    end

    function setUiPolicy(u)
        if ~isempty(ddThrMode) && isgraphics(ddThrMode), ddThrMode.Value = u.mode; end
        if ~isempty(spnQual)   && isgraphics(spnQual),   spnQual.Value = u.qual;   end
        if ~isempty(spnAuto)   && isgraphics(spnAuto),   spnAuto.Value = getf(u,'auto',1); end
        if ~isempty(spnPct)    && isgraphics(spnPct),    spnPct.Value  = u.pct;    end
        if ~isempty(spnDiam)   && isgraphics(spnDiam),   spnDiam.Value = u.diam;   end
        syncThrModeUI(); syncPctButton();
    end

    function [cel, u] = cellForColour(k, ci)
        % Cell k as colour ci would be run: the current colour is the cell as it stands; another
        % colour gets its stored settings (or the current ones, threshold cleared), its own stack and
        % its own pages, and its own Detect-tab threshold setting, which every cell of it takes.
        cel = matched(k); u = uiPolicy();
        if ci < 1 || ci > numel(trackChans) || strcmp(colFld(trackChans(ci).key), colFld(colKey)), return; end
        F = colFld(trackChans(ci).key);
        pc = getf(cel, 'perColour', struct());
        if isstruct(pc) && isfield(pc, F), cel = applyDet(cel, pc.(F)); else, cel.thrAbs = []; end
        if isfield(colUi, F), u = colUi.(F); end
        if isfield(cel, 'sptScan') && ~isempty(cel.sptScan), cel.spt = spt_colour_path(cel.sptScan, trackChans, ci); end
        cel.frameStride = trackChans(ci).stride; cel.frameOffset = trackChans(ci).offset;
    end

    function prm = prmForColour(prm, ci)
        c = trackChans(ci);
        prm.chKey = c.key; prm.chLabel = c.label; prm.dtFrame = c.dt_s;
        prm.frameStride = c.stride; prm.frameOffset = c.offset;
    end

    function n = nKeyed()
        n = 0;
        if ~isempty(trackChans), n = nnz(~cellfun(@isempty, {trackChans.key})); end
    end

    function C = declareTwoFiles()
        % Two stacks per cell, named alike but for a colour token (cellA_ch1.tif / cellA_ch2.tif, in
        % the same folder or in Ch1/ and Ch2/). The token is read from the scanned file names, and the
        % partner file must exist before anything is saved.
        C = [];
        amber = [0.6 0.4 0.1];
        if isempty(projDir()), detSay('Pick a project folder first — the colours are saved with it.', amber); return; end
        if isempty(matched), detSay('Scan first: the colour token is read from the SPT file names.', amber); return; end
        src = matched(1).spt; if isfield(matched, 'sptScan') && ~isempty(matched(1).sptScan), src = matched(1).sptScan; end
        [~, nm] = fileparts(src);
        tok = regexp(nm, '(?<![A-Za-z0-9])(ch|c|channel)[_-]?[12](?![0-9])', 'match', 'ignorecase');
        if isempty(tok)
            detSay(sprintf(['No colour token like _ch1 / _ch2 in the SPT file names (%s). Name the two ' ...
                'files alike but for that token, or write tracked_channels.json by hand.'], nm), amber); return;
        end
        t = lower(tok{end});
        t1 = [t(1:end-1) '1']; t2 = [t(1:end-1) '2'];
        k1 = regexprep(t1, '[^a-z0-9_]', '_'); k2 = regexprep(t2, '[^a-z0-9_]', '_');
        C = [struct('key',k1,'label',sprintf('%s (%s files)',k1,t1),'stride',1,'offset',0,'dt_s',NaN,'file',t1), ...
             struct('key',k2,'label',sprintf('%s (%s files)',k2,t2),'stride',1,'offset',0,'dt_s',NaN,'file',t2)];
        for m = 1:2
            [pm, okm] = spt_colour_path(src, C, m);
            if ~okm
                detSay(sprintf('Found the colour token "%s", but %s does not exist.', tok{end}, pm), amber); C = []; return;
            end
        end
    end

    function c = dropColourTwins(c)
        % One file per colour, both in the SPT folder: cellA_ch1.tif and cellA_ch2.tif are one cell
        % seen in two colours. List it once, under the first colour's file.
        if isempty(c) || isempty(projDir()), return; end
        C = spt_tracked_channels('load', projDir());
        if numel(C) < 2 || all(cellfun(@isempty, {C.file})), return; end
        p1 = arrayfun(@(x) spt_colour_path(x.sptScan, C, 1), c, 'uni', 0);
        [~, first] = unique(p1, 'stable');
        c = c(sort(first));
    end

    function syncChanTrk()
        % The Track tab's colour row follows the Detect tab's channel picker: same colours, same pick.
        if isempty(ddChanTrk) || ~isgraphics(ddChanTrk) || isempty(ddChan) || ~isgraphics(ddChan), return; end
        keep = cellfun(@(d) isnumeric(d) && d >= 0, ddChan.ItemsData);     % -1 / -2 are the declare actions
        if ~any(keep), return; end
        ddChanTrk.Items = ddChan.Items(keep); ddChanTrk.ItemsData = ddChan.ItemsData(keep);
        if any(cellfun(@(d) isequal(d, ddChan.Value), ddChanTrk.ItemsData)), ddChanTrk.Value = ddChan.Value; end
        n = nKeyed(); on = matlab.lang.OnOffSwitchState(n >= 2);
        wasOff = ~strcmp(char(cbAllCol.Enable), 'on');
        ddChanTrk.Enable = on; cbAllCol.Enable = on; btTwoCol.Enable = on;
        if n < 2, cbAllCol.Value = false; end
        if n >= 2 && wasOff, cbAllCol.Value = true; end   % a two-colour project runs both by default; unticking it sticks
        if n >= 2
            lbls = {trackChans(~cellfun(@isempty, {trackChans.key})).label};
            lblCol.Text = sprintf('%d colours: %s. Each keeps its own Detect settings; the filter and Export act on the colour shown.', ...
                n, strjoin(lbls, ' · '));
        else
            lblCol.Text = 'One colour. To track two, declare them with the channel picker on the Detect tab.';
        end
    end

    function onChanTrkPick()
        if isempty(ddChan) || ~isgraphics(ddChan), return; end
        ddChan.Value = ddChanTrk.Value; onChanPick();
    end

    function st = stemNow(base)
        % <base> plus the current colour's key: the name the run wrote this colour's files under.
        c = chanNow(); st = spt_channel_stem(base, c.key);
    end

    function c = chanNow()
        % The tracked colour this run is, as a struct. Empty key = the single-colour path.
        c = struct('key','','label','(single)','stride',1,'offset',0,'dt_s',NaN,'file','');
        if isempty(ddChan) || ~isgraphics(ddChan) || isempty(trackChans), return; end
        i = ddChan.Value;
        if isnumeric(i) && i >= 1 && i <= numel(trackChans), c = trackChans(i); end
    end

    function [stride, offset] = deintValue()
        % 'off' is stride 1 offset 0 — the untouched path.
        stride = 1; offset = 0;
        if isempty(ddDeint) || ~isgraphics(ddDeint), return; end
        switch ddDeint.Value
            case 'odd pages',  stride = 2; offset = 0;
            case 'even pages', stride = 2; offset = 1;
        end
    end

    function pg = detPageOf(fr)
        % Slider position (an SPT FRAME) -> the page of the stack it actually is.
        [st, of] = deintValue();
        pg = of + 1 + (max(1,round(fr)) - 1)*st;
    end

    function onDetSaveVideo()
        % Write the preview over a frame range. Each frame is re-read, re-detected and re-drawn
        % through the SAME path the on-screen preview uses, so the file cannot show something the
        % tab did not — that is the whole point of recording the preview rather than re-rendering
        % the detection separately.
        if dCell < 1 || dNfr < 1
            setVidMsg('Pick a cell first.', true); return
        end
        nF = detFrameCount();
        if nF < 1, setVidMsg('This stack has no readable frames to record.', true); return; end
        a = max(1, min(round(spnVidA.Value), nF));
        b = max(1, min(round(spnVidB.Value), nF));
        if b < a, t = a; a = b; b = t; end
        stepN = max(1, round(spnVidEvery.Value));
        frames = a:stepN:b;
        if isempty(frames), setVidMsg('That range selects no frames.', true); return; end

        deflt = fullfile(pwd, sprintf('%s_detect_%d-%d.mp4', matchedBase(dCell), a, b));
        [fn, fp] = uiputfile({'*.mp4','MPEG-4';'*.avi','Motion JPEG AVI'}, 'Save detection video', deflt);
        if isequal(fn,0), return; end
        out = fullfile(fp, fn); [~,~,ext] = fileparts(out);

        was = round(sldFrame.Value);                 % put the tab back where it was afterwards
        restore = onCleanup(@() restoreFrame(was));
        dlg = []; try, dlg = uiprogressdlg(fig,'Title','Saving video','Message','Rendering…', ...
                                           'Cancelable','on','Value',0); catch, end
        closeDlg = onCleanup(@() delete(dlg));
        vw = []; tmp = [tempname '.png']; sz = []; nW = 0;
        try
            if strcmpi(ext,'.avi'), vw = VideoWriter(out,'Motion JPEG AVI');
            else,                   vw = VideoWriter(out,'MPEG-4'); end
            vw.FrameRate = max(1, round(spnVidFps.Value)); open(vw);
            vwGuard = onCleanup(@() closeVW(vw));   % moov is written in close() and only there
            for k = 1:numel(frames)
                if ~isempty(dlg) && dlg.CancelRequested, break; end
                sldFrame.Value = frames(k);
                drawDetPreview();                     % read + detect + draw, the on-screen path
                drawnow limitrate;
                exportgraphics(axPrev, tmp, 'Resolution', 150);
                im = imread(tmp);
                % Width and height a multiple of 16, the same every frame: MPEG-4 on a Mac shears
                % anything else (spt_video_fit). Even dimensions alone were not enough.
                [im, sz] = spt_video_fit(im, sz);
                writeVideo(vw, im); nW = nW + 1;
                if ~isempty(dlg), dlg.Value = k/numel(frames);
                    dlg.Message = sprintf('Frame %d of %d', k, numel(frames)); end
            end
            close(vw); vw = [];
        catch ME
            try, if ~isempty(vw), close(vw); end, catch, end
            setVidMsg(sprintf('Failed after %d frame(s): %s', nW, ME.message), true);
            if isfile(tmp), delete(tmp); end
            return
        end
        if isfile(tmp), delete(tmp); end
        if ~isempty(dlg) && dlg.CancelRequested
            setVidMsg(sprintf('Cancelled — %d frame(s) written to %s', nW, out), false);
        else
            setVidMsg(sprintf('%d frame(s) -> %s', nW, out), false);
        end
    end

    function onTrkSaveVideo()
        % The raw frames, this cell's segmentation and the detected spots — no tracks — over a
        % chosen range, rendered OFF-SCREEN. Off-screen matters twice: the Detect preview is left
        % alone, and this tab's cell does not have to be the one Detect happens to be showing.
        ci = dCurCell;
        if ci < 1 || ci > numel(matched), setTvMsg('Pick a cell on this tab first.', true); return; end
        sp = matched(ci).spt;
        nPg = 0; try, nPg = numel(imfinfo(sp)); catch, end
        if nPg < 1, setTvMsg('Could not read this cell''s SPT stack.', true); return; end
        [st_, of_] = deintValue();
        nF = numel((of_+1) : st_ : nPg);
        if nF < 1
            setTvMsg(sprintf(['No frames: the stack has %d page(s) and the de-interleave (every ' ...
                '%d from page %d) selects none.'], nPg, st_, of_+1), true); return
        end
        a = max(1, min(round(spnTvA.Value), nF));
        b = max(1, min(round(spnTvB.Value), nF));
        if b < a, t = a; a = b; b = t; end
        frames = a:max(1,round(spnTvEvery.Value)):b;

        [~, base] = fileparts(sp); base = stemNow(base);
        deflt = fullfile(pwd, sprintf('%s_spots_%d-%d.mp4', base, a, b));
        [fn, fp] = uiputfile({'*.mp4','MPEG-4';'*.avi','Motion JPEG AVI'}, 'Save spots + segmentation video', deflt);
        if isequal(fn,0), return; end
        out = fullfile(fp, fn); [~,~,ext] = fileparts(out);

        cal = dCal;
        try, cal = cellCalib(base, sp, projDir()); catch, end     % THIS cell's scale, not Detect's
        wantSpots = isempty(chkTvSpots) || ~isgraphics(chkTvSpots) || chkTvSpots.Value;
        thr = []; try, thr = matched(ci).thrAbs; catch, end        % the threshold this cell was set at

        dlg = []; try, dlg = uiprogressdlg(fig,'Title','Saving video','Message','Rendering…', ...
                                           'Cancelable','on','Value',0); catch, end
        closeDlg = onCleanup(@() delete(dlg));
        fg = figure('Visible','off','Color','w'); axv = axes(fg); %#ok<LAXES>
        closeFig = onCleanup(@() close(fg));
        vw = []; tmp = [tempname '.png']; sz = []; nW = 0;
        try
            if strcmpi(ext,'.avi'), vw = VideoWriter(out,'Motion JPEG AVI');
            else,                   vw = VideoWriter(out,'MPEG-4'); end
            vw.FrameRate = max(1, round(spnTvFps.Value)); open(vw);
            vwGuard = onCleanup(@() closeVW(vw));   % moov is written in close() and only there
            for k = 1:numel(frames)
                if ~isempty(dlg) && dlg.CancelRequested, break; end
                fr = frames(k);
                pg = of_ + 1 + (fr-1)*st_;
                im = double(imread(sp, pg));
                cla(axv); imshow(mat2gray(im), 'Parent', axv); hold(axv,'on');
                drawOrgOverlay(fr, axv, ci, im);            % the SAME overlay the preview draws
                if wantSpots
                    [imD, multD] = bleedPrev(fr, im);
                    [xy, shpD] = spt_detect(imD, spnDiam.Value, cal.pixUm, thr, detOptsFrame(fr));
                    xy = spt_bleed_bg('gate', xy, shpD, [], multD, thr, []);
                    if ~isempty(xy)
                        r = max((spnDiam.Value/cal.pixUm)/2, 0.75);
                        drawRings(xy, r, linspace(0,2*pi,24), [0.15 1 0.3], '-', axv);
                    end
                end
                hold(axv,'off'); title(axv, sprintf('%s · frame %d', base, fr), 'Interpreter','none');
                drawnow limitrate;
                exportgraphics(axv, tmp, 'Resolution', 150);
                img = imread(tmp);
                [img, sz] = spt_video_fit(img, sz);          % a multiple of 16, or MPEG-4 shears
                writeVideo(vw, img); nW = nW + 1;
                if ~isempty(dlg), dlg.Value = k/numel(frames);
                    dlg.Message = sprintf('Frame %d of %d', k, numel(frames)); end
            end
            close(vw); vw = [];
        catch ME
            try, if ~isempty(vw), close(vw); end, catch, end
            if isfile(tmp), delete(tmp); end
            setTvMsg(sprintf('Failed after %d frame(s): %s', nW, ME.message), true); return
        end
        if isfile(tmp), delete(tmp); end
        setTvMsg(sprintf('%d frame(s) -> %s', nW, out), false);
    end

    function setTvMsg(txt, isErr)
        if isempty(lblTvid) || ~isgraphics(lblTvid), return; end
        lblTvid.Text = txt;
        if isErr, lblTvid.FontColor = [0.75 0.1 0.1]; else, lblTvid.FontColor = [0.1 0.45 0.2]; end
    end

    function syncTvRange()
        % Follow this tab's cell: default to its whole readable movie.
        if isempty(spnTvA) || ~isgraphics(spnTvA), return; end
        n = 1;
        try
            nPg = numel(imfinfo(matched(dCurCell).spt));
            [st_, of_] = deintValue();
            n = max(numel((of_+1):st_:nPg), 1);
        catch
        end
        spnTvA.Limits = [1 n]; spnTvB.Limits = [1 n];
        spnTvA.Value = 1; spnTvB.Value = n;
        setTvMsg(sprintf('%d frame(s) available', n), false);
        lblTvid.FontColor = [0.45 0.45 0.5];
    end

    function syncVidRange()
        % The video range follows the cell: default to the whole readable movie, so pressing Save
        % without touching anything records what you are looking at rather than one frame.
        if isempty(spnVidA) || ~isgraphics(spnVidA), return; end
        n = max(detFrameCount(), 1);
        spnVidA.Limits = [1 n]; spnVidB.Limits = [1 n];
        spnVidA.Value = 1; spnVidB.Value = n;
        if ~isempty(lblVid) && isgraphics(lblVid)
            lblVid.Text = sprintf('%d frame(s) available', n); lblVid.FontColor = [0.45 0.45 0.5];
        end
    end

    function restoreFrame(f)
        try
            if ~isempty(sldFrame) && isgraphics(sldFrame)
                sldFrame.Value = max(sldFrame.Limits(1), min(f, sldFrame.Limits(2)));
                onDetFrame();
            end
        catch
        end
    end

    function closeVW(v)
        % Idempotent close for a VideoWriter. VideoWriter writes the MP4 index (moov) in close()
        % and nowhere else, so a save that is interrupted — Ctrl-C, or the window shut mid-write —
        % leaves a file full of frames that no player can open. Held by an onCleanup so it runs on
        % every exit path, not just the ones with a catch.
        try, if ~isempty(v) && isvalid(v), close(v); end, catch, end
    end

    function setVidMsg(txt, isErr)
        if isempty(lblVid) || ~isgraphics(lblVid), return; end
        lblVid.Text = txt;
        if isErr, lblVid.FontColor = [0.75 0.1 0.1]; else, lblVid.FontColor = [0.1 0.45 0.2]; end
    end

    function b = matchedBase(k)
        b = 'cell';
        try, [~, b] = fileparts(matched(k).spt); catch, end
    end

    function n = detFrameCount()
        [st, of] = deintValue();
        n = numel((of+1) : st : max(dNfr,0));
    end

    function o = detOpts()
        % Detector options for THIS panel state. 0 in the spinner means off, which spt_detect
        % expects as [] — the two are not the same thing to a spinner and must not be to the engine.
        rm = []; if ~isempty(spnRidge) && isgraphics(spnRidge) && spnRidge.Value > 0, rm = spnRidge.Value; end
        sz = []; if ~isempty(spnSize)  && isgraphics(spnSize)  && spnSize.Value  > 0, sz = spnSize.Value;  end
        ad = []; if ~isempty(spnAlign) && isgraphics(spnAlign) && spnAlign.Value > 0, ad = spnAlign.Value; end
        o = struct('ridgeMax', rm, 'sizeMax', sz, 'alignDeg', ad);
    end

    function toggleAdv(force)
        if nargin >= 1, advOpen = force; else, advOpen = ~advOpen; end
        if isempty(btnAdv) || ~isgraphics(btnAdv), return; end
        % Height AND visibility: a zero-height grid row squashes its children to a sliver but still
        % draws them, so the collapsed row showed a line of unreadable stubs.
        r5h = tern(advOpen, ADVROW, 0);
        cp2 = btnAdv.Parent; rh = cp2.RowHeight; rh{7} = r5h; cp2.RowHeight = rh;
        if ~isempty(advRow) && isgraphics(advRow), advRow.Visible = tern(advOpen,'on','off'); end
        if ~isempty(advG) && isgraphics(advG)
            gh = advG.RowHeight; gh{1} = tern(advOpen, ADVH1, ADVH0); advG.RowHeight = gh;
        end
        btnAdv.Text = tern(advOpen, '▾ interleaved acquisition & bleedthrough options', ...
                                    '▸ interleaved acquisition & bleedthrough options');
        if ~advOpen && ~isempty(lblAdvWhy) && isgraphics(lblAdvWhy), lblAdvWhy.Text = ''; end
    end

    function advAutoShow(c)
        % Open the row only when THIS cell looks like it needs it: an alternating stack, or an
        % organelle stack that is not one page per frame. Anything else and it stays shut, because
        % for most projects every one of these controls is a no-op.
        if isempty(btnAdv) || ~isgraphics(btnAdv), return; end
        why = '';
        try
            nSpt = numel(imfinfo(c.spt));
            seg = ''; if ~isempty(c.mitoSeg) && isfile(c.mitoSeg), seg = c.mitoSeg;
            elseif ~isempty(c.erSeg) && isfile(c.erSeg), seg = c.erSeg; end
            if ~isempty(seg)
                nS = numel(imfinfo(seg));
                if nS ~= nSpt
                    why = sprintf('%d SPT frames but %d organelle frames — check "organelle /"', nSpt, nS);
                end
            end
            if isempty(why)
                IL = spt_interleave_check(c.spt, 8);
                if IL.isInterleaved, why = 'this stack looks interleaved — see de-interleave / on frames'; end
            end
        catch, end
        if ~isempty(why)
            toggleAdv(true);
            if ~isempty(lblAdvWhy) && isgraphics(lblAdvWhy), lblAdvWhy.Text = ['⚠ ' why]; end
        elseif ~anyAdvSet()
            toggleAdv(false);         % nothing to flag and nothing set: keep it out of the way
        end
    end

    function tf = anyAdvSet()
        % Never collapse a row the user has actually configured — that would hide a setting that is
        % changing their results.
        d = detOpts();
        tf = ~isempty(d.ridgeMax) || ~isempty(d.sizeMax) || ~isempty(d.alignDeg) || ...
             ~strcmp(bleedValue(),'all') || ~strcmp(bleedBgValue(),'off') || ...
             (~isempty(ddThrFrom) && isgraphics(ddThrFrom) && ~strcmp(ddThrFrom.Value,'all')) || ...
             (~isempty(ddDeint)   && isgraphics(ddDeint)   && ~strcmp(ddDeint.Value,'off')) || ...
             (~isempty(ddSegEvery)&& isgraphics(ddSegEvery)&& ~strcmp(ddSegEvery.Value,'auto'));
    end

    function v = bleedValue()
        v = 'all';
        if ~isempty(ddBleed) && isgraphics(ddBleed), v = ddBleed.Value; end
    end

    function v = bleedBgValue()
        v = 'off';
        if ~isempty(ddBleedBg) && isgraphics(ddBleedBg), v = ddBleedBg.Value; end
    end

    function [img, mult] = bleedPrev(fr, im)
        % The preview's view of the leak subtraction, by the SAME spt_bleed_bg the run uses: the
        % image to detect on and the threshold multiplier ([] when it is off or fr is a clean frame).
        img = im; mult = [];
        if strcmp(bleedBgValue(), 'off') || dCell < 1 || ~gateFrame(fr), return; end
        sp = matched(dCell).spt; [st, of] = deintValue();
        key = sprintf('%s|%d|%d|%s|%d', sp, st, of, bleedValue(), dNfr);
        try
            if ~strcmp(key, dBleedKey) || isempty(dBleedBG)
                if ~isempty(dBleedBG) && isfield(dBleedBG, 'closeFile'), try, dBleedBG.closeFile(); catch, end, end
                dBleedBG = []; dBleedKey = '';
                n = detFrameCount();
                [rp, cf] = spt_tiff_pages(sp);                 % one open handle: ~100 pages a median
                dBleedBG = spt_bleed_bg('init', rp, arrayfun(@detPageOf, 1:n), arrayfun(@gateFrame, 1:n));
                dBleedBG.closeFile = cf;
                dBleedKey = key;
            end
            [img, mult, dBleedBG] = spt_bleed_bg('frame', dBleedBG, round(fr), im);
        catch
            img = im; mult = [];
        end
    end

    function tf = gateFrame(fr)
        % Does the gate apply to THIS frame? The run has always honoured 'on frames'; the preview
        % did not, so it drew rejections on the clean parity that the run would never make — the
        % one place the setting most needs to be visible was the one place it was ignored.
        switch bleedValue()
            case 'odd',  tf = mod(round(fr),2) == 1;
            case 'even', tf = mod(round(fr),2) == 0;
            otherwise,   tf = true;
        end
    end

    function o = detOptsFrame(fr)
        o = detOpts();
        if ~gateFrame(fr), o.ridgeMax = []; o.sizeMax = []; o.alignDeg = []; return; end
        % The alignment test needs this frame's organelle skeleton. Without it the preview would
        % silently skip a criterion the run applies — the same mismatch the parity gate had.
        if ~isempty(o.alignDeg) && o.alignDeg > 0
            sk = detSkelFor(fr);
            if ~isempty(sk), o.skel = sk; end
        end
    end

    function pg = orgPageFor(fr, seg)
        % The organelle page the RUN reads for SPT frame fr (1-based): one page per n SPT frames,
        % frame fr reading page ceil(fr/n), and none past the end of the stack — spt_process_cell's
        % segPage, with n from the Detect tab or, on 'auto', from the whole-number page ratio.
        pg = 0;
        nS = orgPages(seg); if nS < 1, return; end
        n = segEveryValue();
        if ~isnumeric(n), n = spt_seg_every(detFrameCount(), nS); end   % the run's rule, not a copy of it
        pg = ceil(max(round(fr),1)/n);
        if pg > nS, pg = 0; end
    end

    function n = orgPages(seg)
        if isempty(orgNpg), orgNpg = containers.Map('KeyType','char','ValueType','double'); end
        if ~isKey(orgNpg, seg), orgNpg(seg) = numel(imfinfo(seg)); end   % O(pages): once per file
        n = orgNpg(seg);
    end

    function m = orgMaskAt(seg, pg)
        % One page of an organelle stack as a logical mask, using the value chosen for its folder
        % (spt_seg_labels) or the stack-wide guess. Cached by path, page and value, so a new choice
        % is a new key rather than a stale mask.
        m = [];
        if isempty(seg) || pg < 1, return; end
        fg = spt_seg_fg_label(seg);
        if isempty(orgMask), orgMask = containers.Map('KeyType','char','ValueType','any'); end
        key = sprintf('%s|%d|%g', seg, pg, fg);
        if isKey(orgMask, key), m = orgMask(key); return; end
        a = imread(seg, pg); if size(a,3) == 3, a = rgb2gray(a); end
        m = (a == fg);
        if orgMask.Count > 64, remove(orgMask, keys(orgMask)); end   % a scrubbed movie, not a cache of it
        orgMask(key) = m;
    end

    function txt = drawOrgOverlay(fr, ax, ci, refIm)
        % ER green, mito magenta — the app's colours — as translucent fills UNDER the rings, from
        % the page and value the run will use. Returns a note for the title.
        %
        % Parameterised so the Track tab's video renders through THIS function rather than a second
        % copy of it. A duplicate would start identical and drift: the colours, the alphas and the
        % page mapping are the things a reader compares between a figure and the app, and two
        % implementations of them eventually disagree. Defaults are the Detect tab's own state.
        if nargin < 2 || isempty(ax),    ax    = axPrev;   end
        if nargin < 3 || isempty(ci),    ci    = dCell;    end
        if nargin < 4 || isempty(refIm), refIm = dLastIm;  end
        txt = '';
        if ci < 1 || ci > numel(matched), return; end
        L = {'er',  chkOrgEr, [0.15 0.90 0.35], 0.28; ...
             'mito', chkOrgMi, [1.00 0.25 0.75], 0.32};
        shown = {};
        for q = 1:2
            if isempty(L{q,2}) || ~isgraphics(L{q,2}) || ~L{q,2}.Value, continue; end
            seg = orgPath(L{q,1}, ci); if isempty(seg), continue; end
            pg = orgPageFor(fr, seg);
            if pg < 1, shown{end+1} = sprintf('no %s page for this frame', L{q,1}); continue; end %#ok<AGROW>
            try, m = orgMaskAt(seg, pg); catch, m = []; end
            if isempty(m) || ~isequal(size(m), size(refIm)), continue; end
            rgb = repmat(reshape(L{q,3}, 1, 1, 3), size(m,1), size(m,2));
            image(ax, rgb, 'AlphaData', L{q,4}*double(m), 'HitTest','off');
            shown{end+1} = sprintf('%s page %d', L{q,1}, pg); %#ok<AGROW>
        end
        if ~isempty(shown), txt = sprintf(' · %s', strjoin(shown, ', ')); end
    end

    function p2 = orgPath(which, ci)
        if nargin < 2 || isempty(ci), ci = dCell; end
        p2 = '';
        if ci < 1 || ci > numel(matched), return; end
        if strcmp(which,'er'), p2 = matched(ci).erSeg; else, p2 = matched(ci).mitoSeg; end
        if isempty(p2) || ~isfile(p2), p2 = ''; end
    end

    function fillOrgChoices()
        % For THIS cell's masks: the values each file holds, the share of the field each covers, and
        % which one is the organelle — automatic, or the value chosen for its folder.
        if isempty(ddOrgEr) || ~isgraphics(ddOrgEr), return; end
        t1 = fillOne(ddOrgEr, chkOrgEr, orgPath('er'), 'ER');
        t2 = fillOne(ddOrgMi, chkOrgMi, orgPath('mito'), 'mito');
        txt = strjoin([t1, t2], '   ·   ');
        lblOrg.Text = txt; lblOrg.Tooltip = txt;
        bad = contains(txt, 'inverted') || contains(txt, 'not in the file');
        lblOrg.FontColor = tern(bad, [0.75 0.35 0.05], [0.2 0.4 0.5]);
    end

    function t = fillOne(dd, chk, seg, name)
        t = {};
        if isempty(seg)
            dd.Items = {sprintf('(no %s mask)', name)}; dd.ItemsData = {'none'}; dd.Value = 'none';
            dd.Enable = 'off'; chk.Enable = 'off'; return
        end
        S = spt_seg_labels('inspect', seg);
        items = {sprintf('auto (= %g)', S.auto)}; data = {'auto'};
        for k = 1:numel(S.values)
            items{end+1} = sprintf('%s = %g  (%.0f%% of field)', name, S.values(k), 100*S.frac(k)); %#ok<AGROW>
            data{end+1} = S.values(k); %#ok<AGROW>
        end
        if ~isempty(S.chosen) && ~any(S.values == S.chosen)
            items{end+1} = sprintf('%s = %g  (not in the file)', name, S.chosen); data{end+1} = S.chosen;
        end
        dd.Items = items; dd.ItemsData = data;
        if isempty(S.chosen), dd.Value = 'auto'; else, dd.Value = S.chosen; end
        dd.Enable = 'on'; chk.Enable = 'on';
        t = {sprintf('%s: %s', name, S.text)};
    end

    function onOrgValue(which)
        seg = orgPath(which); if isempty(seg), return; end
        if strcmp(which,'er'), v = ddOrgEr.Value; else, v = ddOrgMi.Value; end
        if ischar(v) || isstring(v), v = []; end          % 'auto' clears the choice
        spt_seg_labels('set', seg, v);
        how = 'automatic (smallest non-zero value)'; if ~isempty(v), how = sprintf('%g', v); end
        logLine(sprintf('%s masks: the organelle is %s, for every stack in %s (saved as segmentation.json)', ...
            upper(which), how, fileparts(seg)));
        dLastOff = false(0,1); detSkelPg = -1; detSkelIm = []; orgMask = [];
        fillOrgChoices();
        drawDetPreview();                                   % re-marks off-ER, and redraws the overlay
    end

    function sk = detSkelFor(fr)
        % Skeleton of the organelle page this frame reads, cached by page: with one page per N
        % frames the same skeleton serves N frames, and stepping the slider must not re-skeletonise.
        sk = [];
        if dCell < 1 || dCell > numel(matched), return; end
        seg = matched(dCell).mitoSeg;
        if isempty(seg) || ~isfile(seg), seg = matched(dCell).erSeg; end
        if isempty(seg) || ~isfile(seg), return; end
        try
            pg = orgPageFor(fr, seg);
            if pg < 1, return; end
            if pg == detSkelPg && ~isempty(detSkelIm), sk = detSkelIm; return; end
            m = orgMaskAt(seg, pg);                 % the chosen value, or the stack-wide guess
            if isempty(m) || ~any(m(:)), return; end
            sk = bwmorph(m, 'skel', Inf);
            detSkelPg = pg; detSkelIm = sk;
        catch, sk = []; end
    end

    function v = segEveryValue()
        % 'auto' is passed through as the string; spt_process_cell derives the ratio per cell, which
        % is the only place that knows how many pages THAT cell's organelle stack has.
        v = 'auto';
        if ~isempty(ddSegEvery) && isgraphics(ddSegEvery) && ~strcmp(ddSegEvery.Value,'auto')
            v = str2double(ddSegEvery.Value);
        end
    end

    function onCompareModes()
        if dCell < 1 || dCell > numel(matched), setTrk('Pick a cell in the Detect tab first.',[0.75 0.1 0.1]); return; end
        cel = matched(dCell);
        if isempty(cel.erSeg) || ~isfile(cel.erSeg)
            setTrk('This cell has no ER segmentation — the ER modes need it.',[0.6 0.4 0.1]); return; end
        prm = gatherPrm();
        % spt_compare_app computes the link radius as linkUm/pxUm, so the comparison has to run on
        % THIS cell's pixel size or all three methods are compared at the wrong radius.
        [~, cb] = fileparts(cel.spt);
        ccal = cellCalib(cb, cel.spt, projDir());
        prm.pxUm = ccal.pixUm; prm.dtS = ccal.dt_s;
        prm.pxUmSrc = ccal.srcPx; prm.dtSSrc = ccal.srcDt;
        try
            copts = struct();   % open the comparison at the SAME min-length as the export filter, so counts match the pipeline
            if ~isempty(spnMinLen) && isgraphics(spnMinLen), copts.minLen = spnMinLen.Value; end
            spt_compare_app(cel, prm, copts);   % standalone 3-way (Euclidean · ER-penalty · ER-geodesic) comparison window
            setTrk('Opened the linking-method comparison window (Euclidean · ER-penalty · ER-geodesic).',[0.2 0.5 0.2]);
        catch ME
            setTrk(['Compare failed: ' ME.message], [0.75 0.1 0.1]);
        end
    end

    function onTrackRun()
        if trkBusy, return; end
        if dCell < 1 || dCell > numel(matched), setTrk('Pick a cell in the Detect tab first.',[0.75 0.1 0.1]); return; end
        if isempty(strtrim(eProj.Value)), setTrk('Set a project folder first.',[0.75 0.1 0.1]); return; end
        runCells(dCell, strtrim(eProj.Value));
    end

    function onTrackBatchPct()
        % Force the CURRENT Top % onto every ticked cell, then run. Clearing thrAbs is the part that
        % matters: spt_process_cell prefers a stored absolute threshold over pooling, so without
        % this a previously-previewed cell would ignore the percentage entirely.
        if trkBusy, return; end
        idxs = find([matched.use]);
        if isempty(idxs), setTrk('No ticked cells to run.',[0.75 0.1 0.1]); return; end
        if isempty(strtrim(eProj.Value)), setTrk('Set a project folder first.',[0.75 0.1 0.1]); return; end
        pct = DEF.topPct; if ~isempty(spnPct) && isgraphics(spnPct), pct = spnPct.Value; end
        nCleared = 0;
        for k = idxs(:)'
            if isfield(matched,'thrAbs') && ~isempty(matched(k).thrAbs), nCleared = nCleared + 1; end
            matched(k).keepPct = pct;
            matched(k).thrAbs  = [];        % re-pool from THIS cell at the new percentage
            matched(k).thrMode = 'pct';
        end
        if ~isempty(ddThrMode) && isgraphics(ddThrMode), ddThrMode.Value = 'pct'; syncThrModeUI(); end
        logLine(sprintf('▶▶ batch at Top %.3g%% — applied to %d cell(s)%s', pct, numel(idxs), ...
            tern(nCleared > 0, sprintf(', %d had a previewed threshold that was cleared', nCleared), '')));
        runCells(idxs, strtrim(eProj.Value), btPct);
    end

    function onTwoColourCheck()
        % The two-colour mislink check on the Track tab's cell: both colours' spots, pooled, tracked
        % with each linking setting; the links that jump colour are certain mislinks, and the total
        % follows from them (spt_two_colour_check). Needs both colours run into this project.
        if trkBusy, return; end
        keyed = find(~cellfun(@isempty, {trackChans.key}));
        if numel(keyed) < 2, setTrk('Declare two colours first (channel picker, Detect tab).', [0.75 0.1 0.1]); return; end
        if dCurCell < 1 || dCurCell > numel(matched), setTrk('Pick a cell in the Cell list first.', [0.75 0.1 0.1]); return; end
        pdir = projDir(); k = dCurCell;
        src = matched(k).spt; if isfield(matched, 'sptScan') && ~isempty(matched(k).sptScan), src = matched(k).sptScan; end
        csv = cell(1, 2);
        for m = 1:2
            ci = keyed(m);
            [~, b] = fileparts(spt_colour_path(src, trackChans, ci));
            csv{m} = fullfile(pdir, 'tracks', [spt_channel_stem(b, trackChans(ci).key) '_spots.csv']);
            if ~isfile(csv{m})
                setTrk(sprintf('No %s tracks for %s yet (%s). Tick Run both colours and run this cell first.', ...
                    trackChans(ci).label, matched(k).key, csv{m}), [0.75 0.1 0.1]); return;
            end
        end
        [~, b0] = fileparts(matched(k).spt);
        cal = cellCalib(b0, matched(k).spt, pdir);
        trkBusy = true; setBusy(true, btTwoCol);
        cleanupBusy = onCleanup(@() setBusy(false, btTwoCol)); %#ok<NASGU>
        cleanupFlag = onCleanup(@() setTrkIdle()); %#ok<NASGU>
        logLine(sprintf('▶ TWO-COLOUR CHECK %s: %s + %s', matched(k).key, trackChans(keyed(1)).label, trackChans(keyed(2)).label));
        tc = tic;
        usePar = parallelOK() && ~isempty(ensurePool(9));   % about 9 settings: one worker each, if the machine has them
        try
            % YOUR linker setting and its neighbours (about 9, not a fixed grid of 22), on 300 frames from
            % the middle of the movie, side by side on the parallel workers: each setting links both
            % colours pooled, which on a crowded cell is seconds per frame, so the whole movie and the
            % whole grid took hours.
            S = spt_two_colour_check(csv{1}, csv{2}, cal.pixUm, cal.dt_s, struct('quiet', true, ...
                'around', currentLinkSetting(), 'firstFrame', 'middle', 'maxFrames', 300, 'parallel', usePar, ...
                'minLen', max(2, round(spnMinLen.Value)), ...   % "long" = the Min track length you filter with
                'progressFcn', @(i, n, nm) setTrk(sprintf('⏳ Two-colour check, %s: %d of %d settings done · %s elapsed%s', ...
                matched(k).key, i, n, hms(toc(tc)), tern(isempty(nm), '', [' (last: ' nm ')'])), [0.15 0.35 0.60])));
        catch ME
            setTrk(['Two-colour check failed: ' ME.message], [0.75 0.1 0.1]); logLine(['   ERROR — ' ME.message]); return;
        end
        out = fullfile(pdir, 'tracks', [b0 '_two_colour_check.csv']);
        try, writetable(S.table, out); catch, out = ''; end
        logLine(sprintf('   %s', strrep(S.text, newline, ' ')));
        logLine(sprintf('   done in %s -> %s', hms(toc(tc)), out));
        setTrk(sprintf('✔ Two-colour check on %s: suggested %s (%.2f%% of links wrong when both colours are pooled).', ...
            matched(k).key, S.best.name, S.best.mislinkPct), [0.15 0.50 0.20]);
        showTwoColour(S, matched(k).key, out);
    end

    function setTrkIdle(), trkBusy = false; end

    function st = currentLinkSetting()
        % The linker controls as they stand, in the two-colour check's terms.
        st = struct('linker', 'motion', 'pKeep', 0.9999, 'maxGap', spnInt.Value, 'continuity', false, ...
                    'linkUm', spnLink.Value, 'gapUm', spnGap.Value);
        if startsWith(ddLinker.Value, 'LAP'), st.linker = 'lap'; end
        if strcmp(ddLinker.Value, 'Motion + continuity'), st.continuity = true; end
        if ~isempty(ddEnd) && isgraphics(ddEnd), st.pKeep = ddEnd.Value; end
    end

    function showTwoColour(S, cellKey, out)
        % The table, one row per setting, fewest estimated mislinks first; the suggested row is green.
        % "Use this setting" puts the selected row on the linker controls above.
        f = uifigure('Name', ['Two-colour check — ' cellKey], 'Position', [120 120 960 560], 'Tag', 'twoColourResults');
        gl = uigridlayout(f, [3 1], 'RowHeight', {86, '1x', 30}, 'Padding', [10 10 10 10], 'RowSpacing', 8);
        uilabel(gl, 'WordWrap', 'on', 'Text', sprintf(['%s\nLinked by distance (no ER) on the first %d frames; long = the Min track length. ' ...
            'The pooled movie holds both colours, so it is about twice as crowded as one colour: "one colour" ' ...
            'scales the rate down to one colour''s density (a guide). Saved: %s'], S.text, ...
            getf(S, 'nFrames', NaN), out));
        tb = S.table;
        D = table(tb.name, round(tb.mislinkLongPct, 1), round(tb.mislinkPct, 1), round(tb.mislinkAlonePct, 1), ...
                  tb.longTracks, round(tb.longWithJumpPct, 1), tb.links, 'VariableNames', ...
                  {'setting', 'mislinks_long_pct', 'mislinks_pooled_pct', 'mislinks_one_colour_pct', 'long_tracks', ...
                   'long_with_colour_jump_pct', 'links'});
        % not sortable: a sorted view would no longer line up with the rows "Use this setting" reads
        ut = uitable(gl, 'Data', D, 'Tag', 'twoColourTable', ...
            'ColumnName', {'Setting', 'Wrong links in long tracks (%)', 'Wrong links, all (%)', 'Same, one colour (%)', ...
                           'Long tracks', 'Long tracks with a jump (%)', 'Links'}, ...
            'ColumnWidth', {280, 170, 120, 130, 80, 160, 70});
        ib = find(tb.name == string(S.best.name), 1);
        if ~isempty(ib), addStyle(ut, uistyle('BackgroundColor', [0.85 0.95 0.85]), 'row', ib); end
        sel = ib;
        ut.SelectionChangedFcn = @(s, e) setSel(e);
        bl = uigridlayout(gl, [1 3], 'ColumnWidth', {200, '1x', 90}, 'Padding', [0 0 0 0]);
        uibutton(bl, 'Text', 'Use this setting', 'FontWeight', 'bold', 'Tag', 'twoColourUse', ...
            'ButtonPushedFcn', @(s, e) useIt());
        lu = uilabel(bl, 'Text', 'Select a row, or use the suggested one (green).', 'FontColor', [0.4 0.4 0.45]);
        uibutton(bl, 'Text', 'Close', 'ButtonPushedFcn', @(s, e) delete(f));
        function setSel(e)
            if ~isempty(e.Selection), sel = e.Selection(1); end
        end
        function useIt()
            if isempty(sel), return; end
            nm = string(ut.Data.setting(sel));
            st = S.settings(string({S.settings.name}) == nm);
            if isempty(st), return; end
            applyLinkSetting(st(1));
            lu.Text = sprintf('On the Track tab now: %s.', nm);
        end
    end

    function applyLinkSetting(st)
        % One row of the two-colour check, onto the linker controls.
        if strcmp(getf(st, 'linker', 'motion'), 'lap')
            ddLinker.Value = 'LAP (distance)';
            spnLink.Value = getf(st, 'linkUm', spnLink.Value);
            spnGap.Value = getf(st, 'gapUm', spnGap.Value);
        else
            ddLinker.Value = 'Motion model';
            if getf(st, 'continuity', false), ddLinker.Value = 'Motion + continuity'; end
            spnLink.Value = getf(st, 'linkUm', spnLink.Value);
            pk = getf(st, 'pKeep', 0.9999);
            if any(cellfun(@(d) isequal(d, pk), ddEnd.ItemsData)), ddEnd.Value = pk; end
        end
        spnInt.Value = getf(st, 'maxGap', spnInt.Value);
        onLinkerPicked();
        logLine(sprintf('   linker set from the two-colour check: %s', st.name));
    end

    function onTrackBatch()
        if trkBusy, return; end
        idxs = find([matched.use]);
        if isempty(idxs), setTrk('No ticked cells to run.',[0.75 0.1 0.1]); return; end
        if isempty(strtrim(eProj.Value)), setTrk('Set a project folder first.',[0.75 0.1 0.1]); return; end
        runCells(idxs, strtrim(eProj.Value));
    end

    function runCells(idxs, pdir, actor)
        if nargin < 3, actor = btR; end
        trkBusy = true; setBusy(true, actor);
        cleanupBusy = onCleanup(@() setBusy(false, actor));   % restore even if a cell throws
        tracksDir = fullfile(pdir,'tracks'); prm = gatherPrm(); tAll = tic;
        logLine(sprintf('▶ RUN %d cell(s) · %s -> %s', numel(idxs), runDesc(prm), tracksDir));
        % the CURRENT Detect-tab threshold setting — every ticked cell takes it (resolveDetThr)
        uiMode = 'pct'; uiQual = 0; uiPct = DEF.topPct; uiAuto = 1; nFb = 0;
        if ~isempty(spnAuto)   && isgraphics(spnAuto),   uiAuto = spnAuto.Value; end
        if ~isempty(ddThrMode) && isgraphics(ddThrMode), uiMode = ddThrMode.Value; end
        if ~isempty(spnQual)   && isgraphics(spnQual),   uiQual = spnQual.Value; end
        if ~isempty(spnPct)    && isgraphics(spnPct),    uiPct  = spnPct.Value;  end
        % EACH CELL is run on its own calibration. `prm` above holds the tracking params, which are
        % genuinely shared; the calibration is not, and hoisting it out of the loop is what put every
        % cell on the first cell's scale. So every cell gets its own copy, prepared here first.
        jobs = struct('cel', {}, 'cal', {}, 'prm', {}, 'kBase', {});
        % BOTH COLOURS, when ticked on the colour row: every cell once per colour, each colour with its
        % own Detect settings, stack, pages, frame interval and output names. Otherwise the colour
        % shown, as before.
        cols = 0;
        if ~isempty(cbAllCol) && isgraphics(cbAllCol) && cbAllCol.Value && nKeyed() >= 2
            cols = find(~cellfun(@isempty, {trackChans.key}));
            logLine(sprintf('   both colours: %s', strjoin({trackChans(cols).label}, ' + ')));
        end
        for ci = cols
            for kk = 1:numel(idxs)
                if ci == 0
                    cel = resolveDetThr(matched(idxs(kk)), uiMode, uiQual, uiPct, uiAuto); prm_k = prm;
                else
                    [cel0, u] = cellForColour(idxs(kk), ci);
                    cel = resolveDetThr(cel0, u.mode, u.qual, u.pct, getf(u,'auto',1)); prm_k = prmForColour(prm, ci);
                end
                [~, kBase] = fileparts(cel.spt);
                cal = cellCalib(kBase, cel.spt, pdir);
                if ~isfinite(cal.pixUm) || ~isfinite(cal.dt_s)
                    % Nothing gave this cell a scale - not its movie, its settings, a typed value, nor
                    % any cs_calib.mat. Running it would put a guessed number on every µm and second.
                    logLine(sprintf(['   SKIPPED %s: no %s. Its movie has none and no cs_calib.mat gives one: ' ...
                        'type it in the top bar, or set it in %s.'], kBase, ...
                        strjoin([repmat({'pixel size'}, 1, ~isfinite(cal.pixUm)), repmat({'frame interval'}, 1, ~isfinite(cal.dt_s))], ' or '), ...
                        spt_default_calib('path')));
                    continue
                end
                prm_k.pxUm = cal.pixUm; prm_k.pxUmSrc = cal.srcPx;
                prm_k.dtS  = cal.dt_s;  prm_k.dtSSrc  = cal.srcDt;
                jobs(end+1) = struct('cel', cel, 'cal', cal, 'prm', prm_k, 'kBase', kBase); %#ok<AGROW>
            end
        end
        % SEVERAL CELLS AT ONCE when the Parallel Computing Toolbox is installed: each cell runs start
        % to finish on its own worker (spt_run_cell), and this app writes the log and the project
        % summary as each one comes back. One cell, no toolbox, or workers that will not start: one
        % cell at a time, as before.
        ranParallel = false;
        if numel(jobs) > 1 && parallelOK()
            [ranParallel, nFb] = runParallel(jobs, tracksDir, pdir);
        end
        if ~ranParallel
            for kk = 1:numel(jobs)
                J = jobs(kk); tCell = tic;
                J.prm.progressFcn = @(frac,msg) setTrk(sprintf('⏳ [%d/%d: %s] %s — %s   (%s elapsed)', ...
                    kk, numel(jobs), runSize(jobs), jobName(J), msg, hms(toc(tCell))), [0.15 0.35 0.60]);
                try
                    R = spt_process_cell(J.cel, J.prm);
                    spt_write_outputs(R, tracksDir);
                    spt_write_settings(tracksDir, R.base, J.cel, J.prm, R);   % per-cell provenance: detection + tracking method + params
                    nFb = nFb + reportCell(J, R, toc(tCell), {}, tracksDir, pdir);
                catch ME
                    logLine(sprintf('   %s: ERROR — %s', jobName(J), ME.message));
                    setTrk(sprintf('%s FAILED — %s', jobName(J), ME.message), [0.75 0.1 0.1]);
                end
            end
        end
        tot = toc(tAll);
        logLine(sprintf('✔ RUN done — %s in %s -> %s', runSize(jobs), hms(tot), tracksDir));
        if nFb > 0
            % Amber, and it survives the run: a per-cell status line is overwritten by the next
            % cell, and a batch that quietly put some cells on the panel's ruler must not finish
            % looking exactly like one where every cell supplied its own.
            setTrk(sprintf(['✔ Run done — %s in %s.  ⚠ %d run(s) FELL BACK to the panel ' ...
                'calibration (%.5g µm/px, %.5g s) — their µm coordinates and D are on the panel ' ...
                'scale, not their own. See the log.'], runSize(jobs), hms(tot), nFb, FBPXUM, FBDTS), [0.6 0.4 0.1]);
        else
            setTrk(sprintf('✔ Run done — %s in %s. Now set the filter and Export.', runSize(jobs), hms(tot)), [0.15 0.50 0.20]);
        end
        % selectCurateCell -> onCurCell writes the SAME label, so it used to erase the amber warning
        % one statement after it was set — the very thing the message exists to prevent. Load the
        % cell first, then restate the run verdict over the top of it.
        keepMsg = lblTrk.Text; keepCol = lblTrk.FontColor;
        selectCurateCell(idxs(end));   % load the last run cell into the filter view (map + histogram)
        if nFb > 0, setTrk(keepMsg, keepCol); end
        trkBusy = false;
    end

    function s = runDesc(prm)
        % What a run will do, in the terms of the linker that runs it. A motion-linker run used to be
        % logged with LAP's two distances ('link 0.5 µm · gap 1.4 µm'), the second of which the motion
        % linker never uses, and with no word of the linker or the detector at all.
        switch getf(prm, 'linkMode', 'penalty')
            case 'penalty',  er = sprintf('ER-penalty λ %.3g', prm.lambda);
            case 'geodesic', er = 'ER-geodesic';
            otherwise,       er = 'Euclidean';
        end
        if strcmp(getf(prm, 'linker', 'lap'), 'motion')
            ends = {0.999, 'Strict'; 0.9999, 'Balanced'; 0.99999, 'Lenient'};
            pk = getf(prm, 'pKeep', 0.9999); e = sprintf('p %g', pk);
            hit = find(cellfun(@(v) isequal(v, pk), ends(:, 1)), 1); if ~isempty(hit), e = ends{hit, 2}; end
            lk = sprintf('Motion model%s · tracks end %s · step ≤ %.3g µm · gaps ≤ %d fr', ...
                tern(getf(prm, 'continuity', false), ' + continuity', ''), e, prm.linkUm, prm.maxGap);
        else
            lk = sprintf('LAP · link %.3g µm · gap %.3g µm / %d fr', prm.linkUm, prm.gapUm, prm.maxGap);
        end
        det = 'single-frame detection';
        if strcmp(getf(prm, 'detMode', 'dog'), 'spacetime'), det = 'multi-frame detection'; end
        s = sprintf('%s · %s · %s', lk, er, det);
    end

    function s = runSize(jobs)
        % What a run holds, in the units you think in: '2 cells', or '1 cell × 2 colours' - not the
        % job count, which with Run both colours is cells × colours and read as twice the cells.
        nC = numel(unique(arrayfun(@(J) string(J.cel.key), jobs)));
        ks = unique(arrayfun(@(J) string(getf(J.prm, 'chKey', '')), jobs));
        ks = ks(ks ~= "");
        s = sprintf('%d cell%s', nC, tern(nC == 1, '', 's'));
        if numel(ks) > 1, s = sprintf('%s × %d colours', s, numel(ks)); end
    end

    function s = jobName(J)
        % the cell, and its colour when it has one, for the log and the status line
        s = J.cel.key; k = getf(J.prm, 'chKey', '');
        if ~isempty(k), s = sprintf('%s [%s]', s, k); end
    end

    function fb = reportCell(J, R, el, warns, tracksDir, pdir)
        % After a cell has run (here or on a worker): the project summary row, the calibration stamp
        % in the manifest, and the cell's lines in the Track log. Returns 1 if the cell had to fall
        % back to the panel calibration.
        cel = J.cel; cal = J.cal; fb = 0;
        spt_append_detection_summary(tracksDir, R.base, cel, J.prm, R);  % one-row-per-cell project table
        % Show in the manifest what this cell actually ran on. Two calls because the two numbers can
        % legitimately come from different places (settings.txt for the pixel size, the XML for dt)
        % and one label must not be made to stand for both.
        stampCalib(J.kBase, pdir, cal.pixUm, NaN, cal.srcPx, false);
        stampCalib(J.kBase, pdir, NaN, cal.dt_s, cal.srcDt, false);
        if strcmpi(getf(cel,'thrMode','pct'),'qual'), ds = sprintf('quality ≥ %.4g', getf(cel,'qualThr',getf(cel,'thrAbs',0)));
        elseif strcmpi(getf(cel,'thrMode','pct'),'auto')
            ds = sprintf('auto ≤ %.3g%% noise (thr %s)', getf(cel,'autoFalsePct',1), thrStr(getf(R,'thrUsed',NaN)));
        elseif isfield(cel,'thrAbs') && ~isempty(cel.thrAbs), ds = sprintf('top %.3g%% (thr %s)', getf(cel,'keepPct',DEF.topPct), thrStr(cel.thrAbs));
        else, ds = sprintf('top %.3g%%', getf(cel,'keepPct',DEF.topPct)); end
        nSp  = numel(R.spotId);
        nTrk = nnz(~isnan(R.trackId));                       % detections that ended up in a track
        logLine(sprintf('   %s · %s · %d frames · %d spots -> %d tracked (%.0f%%) in %d tracks', ...
            jobName(J), hms(el), R.nFrames, nSp, nTrk, 100*nTrk/max(nSp,1), R.nTracks));
        % why detections were rejected — the strict ER rule is the big one, so name it
        if strcmp(getf(R,'linkMode','penalty'),'geodesic')
            logLine(sprintf('     ER-geodesic (strict): %d spots rejected as off-ER (%.1f%%)%s', ...
                getf(R,'nDetsOffEr',0), 100*getf(R,'nDetsOffEr',0)/max(nSp,1), ...
                tern(getf(R,'nFramesNoErMask',0)>0, sprintf(' · %d frames had NO ER mask (nothing tracked there)', getf(R,'nFramesNoErMask',0)), '')));
        elseif ~strcmp(getf(R,'linkMode','penalty'), getf(R,'linkModeReq','penalty'))
            logLine(sprintf('     %s requested but NOT applied (no ER segmentation) — linked %s', ...
                getf(R,'linkModeReq','?'), getf(R,'linkMode','?')));
        end
        logLine(sprintf('     detection: diam %.2g µm · %s · %s%s -> _tracks.xml + _spots.csv + _settings.txt', ...
            getf(cel,'diamUm',DEF.diamUm), ds, tern(strcmp(getf(J.prm,'detMode','dog'),'spacetime'), 'multi-frame', 'single frame'), modeTag(R)));
        % The scale this cell's numbers are on. Always logged, because two cells in one run can
        % legitimately differ and the log is where you find out which is which.
        logLine(sprintf('     calibration: %.5g µm/px (%s) · %.6g s/frame (%s)', ...
            cal.pixUm, srcWord(cal.srcPx), cal.dt_s, srcWord(cal.srcDt)));
        for w = 1:numel(warns), logLine(['     ⚠ ' warns{w}]); end   % a worker's warnings, which nobody else sees
        if strcmp(cal.srcPx,'panel') || strcmp(cal.srcDt,'panel')
            fb = 1;
            logLine(sprintf('     calibration: FELL BACK to the panel — %s.', fbWhat(cal)));
            logLine('       This cell has no _settings.txt, no readable TIFF metadata and no tracks XML to supply one.');
            logLine('       Its µm coordinates and diffusion coefficients are on the PANEL scale, not this cell''s.');
        end
    end

    function [pool, why] = ensurePool(want)
        % A parallel pool with enough workers for `want` jobs (up to maxWorkers): the one running if it
        % is big enough, else a bigger one. The pool used to be sized for the FIRST parallel job and
        % kept for the session - one cell in two colours made it 2 workers, and every larger run and
        % every two-colour check after it waited on those 2.
        pool = []; why = '';
        want = max(1, min(want, maxWorkers()));
        try
            pool = gcp('nocreate');
            if ~isempty(pool) && pool.NumWorkers >= want, return; end
            if isempty(pool)
                setTrk(sprintf('⏳ Starting %d parallel workers (about 20 s)…', want), [0.15 0.35 0.60]);
            else
                setTrk(sprintf('⏳ Growing the parallel pool from %d to %d workers (about 20 s)…', pool.NumWorkers, want), [0.15 0.35 0.60]);
                delete(pool);
            end
            drawnow;
            pool = parpool('Processes', want);
        catch ME
            why = ME.message;
            try, pool = gcp('nocreate'); catch, pool = []; end
        end
    end

    function tf = parallelOK()
        % The Parallel Computing Toolbox installed AND licensed.
        tf = false;
        try, tf = ~isempty(ver('parallel')) && license('test', 'Distrib_Computing_Toolbox'); catch, end
    end

    function n = maxWorkers()
        % How many cells to run at once: the cores less two (the app and the system keep working),
        % and no more than about one per 3 GB of memory (a long movie with its ER and mito masks
        % takes 1-2 GB in a worker), and no more than the cluster allows.
        n = max(1, feature('numcores') - 2);
        gb = NaN;
        try
            if ismac,     [~, r] = system('sysctl -n hw.memsize'); gb = str2double(r) / 2^30;
            elseif ispc,  [~, sv] = memory; gb = sv.PhysicalMemory.Total / 2^30;
            else,         [~, r] = system('awk ''/MemTotal/{print $2}'' /proc/meminfo'); gb = str2double(r) / 2^20;
            end
        catch
        end
        if isfinite(gb), n = min(n, max(1, floor(gb / 3))); end
        try, c = parcluster('Processes'); n = min(n, c.NumWorkers); catch, end
    end

    function [ok, nFb] = runParallel(jobs, tracksDir, pdir)
        % Run the cells on parallel workers. ok = false (and nothing run) if workers cannot start, so
        % the caller runs them one at a time instead.
        ok = false; nFb = 0; n = numel(jobs); nDone = 0; tPar = tic;
        [pool, why] = ensurePool(n);
        if isempty(pool)
            logLine(sprintf('   parallel workers could not start (%s) — running one cell at a time', why));
            return
        end
        nW = pool.NumWorkers;
        logLine(sprintf('   running %s on %d parallel workers', runSize(jobs), nW));
        status = repmat({''}, 1, n);
        q = parallel.pool.DataQueue;
        lis = afterEach(q, @onMsg);
        F = parallel.FevalFuture.empty;
        for j = 1:n
            pj = jobs(j).prm; if isfield(pj, 'progressFcn'), pj = rmfield(pj, 'progressFcn'); end
            F(j) = parfeval(pool, @spt_run_cell, 1, jobs(j).cel, pj, tracksDir, q, j);
        end
        ok = true;
        stopGuard = onCleanup(@() cancel(F));       % if anything below fails, do not leave cells running
        while nDone < n
            try
                [j, out] = fetchNext(F, 0.5);
            catch ME                                  % a worker itself died (spt_run_cell never throws)
                nDone = nDone + 1;
                logLine(sprintf('   a cell failed on its worker: %s', ME.message));
                continue
            end
            if isempty(j), drawnow; continue; end      % nothing finished yet: let progress messages in
            nDone = nDone + 1; status{j} = '';
            J = jobs(j);
            if out.ok
                try
                    nFb = nFb + reportCell(J, out.R, out.seconds, out.warnings, tracksDir, pdir);
                catch ME
                    logLine(sprintf('   %s: ran and saved, but logging it failed — %s', jobName(J), ME.message));
                end
            else
                logLine(sprintf('   %s: ERROR — %s', jobName(J), out.message));
                for w = 1:numel(out.warnings), logLine(['     ⚠ ' out.warnings{w}]); end
            end
            showStatus();
        end
        delete(lis); clear stopGuard

        function onMsg(m)
            if m.k >= 1 && m.k <= n && isempty(F(m.k).Error) && ~strcmp(F(m.k).State, 'finished')
                status{m.k} = sprintf('%s %s', jobName(jobs(m.k)), m.msg);
            end
            showStatus();
        end

        function showStatus()
            running = status(~cellfun(@isempty, status));
            txt = sprintf('⏳ %d of %d done (%s) · %d workers · %s elapsed', nDone, n, runSize(jobs), nW, hms(toc(tPar)));
            if ~isempty(running), txt = [txt '  ·  ' strjoin(running(1:min(3, end)), '  |  ')]; end
            setTrk(txt, [0.15 0.35 0.60]);
        end
    end

    function cel = resolveDetThr(cel, uiMode, uiQual, uiPct, uiAuto)
        % Bake the detection threshold for this run. THE SETTING IS THE TAB'S: its mode and number
        % (Top %, Quality ≥, Auto's noise %) apply to every ticked cell of the colour, whatever a cell
        % was previewed at before, and each cell gets its OWN threshold from it. A cell keeps the
        % threshold its preview measured (thrAbs, which spt_process_cell prefers) only when that was
        % measured under the same mode and number. Otherwise the run works it out from the cell's own
        % frames: Auto measures the cell's noise (spt_auto_threshold), Top % pools its spots. Quality ≥
        % is one absolute number, so every cell takes it.
        %   Until 2026-12-05 a previewed cell kept its OWN mode and number: a cell previewed at Top 50%
        %   still ran at Top 50% after the tab was switched to Auto, and nothing said so.
        if nargin < 5 || isempty(uiAuto) || ~(uiAuto > 0), uiAuto = getf(cel,'autoFalsePct',1); end
        if nargin < 4 || isempty(uiPct) || ~(uiPct > 0), uiPct = getf(cel,'keepPct',DEF.topPct); end
        was = lower(char(getf(cel,'thrMode','')));
        switch lower(char(uiMode))
            case 'qual'
                cel.thrMode = 'qual'; cel.qualThr = uiQual;
                if uiQual > 0, cel.thrAbs = uiQual; else, cel.thrAbs = []; end   % 0 -> unset -> engine MAD fallback
                return
            case 'auto'
                mode = 'auto'; same = strcmp(was, 'auto') && abs(getf(cel,'autoFalsePct',NaN) - uiAuto) < 1e-9;
            otherwise
                mode = 'pct';  same = strcmp(was, 'pct') && abs(getf(cel,'keepPct',NaN) - uiPct) < 1e-9;
        end
        if ~same, cel.thrAbs = []; end
        cel.thrMode = mode; cel.keepPct = uiPct; cel.autoFalsePct = uiAuto;
    end

    function selectCurateCell(idx)   % point the filter dropdown at a cell and load it
        if isempty(ddCur) || ~isgraphics(ddCur) || isempty(ddCur.ItemsData), return; end
        for i = 1:numel(ddCur.ItemsData)
            if isequal(ddCur.ItemsData{i}, idx), ddCur.Value = ddCur.ItemsData{i}; break; end
        end
        onCurCell();
    end

    function setTrk(msg, col)
        if ~isempty(lblTrk) && isgraphics(lblTrk), lblTrk.Text = msg; lblTrk.FontColor = col; drawnow limitrate; end
    end

    function setBusy(tf, actor)
        % Unmistakable feedback that a click landed and a long job is running: the button that
        % started it turns amber and says so, every other action button is disabled so a second run
        % cannot be launched underneath, and everything is restored when the job finishes.
        for b = [btR btB btExp btExpAll]
            if isempty(b) || ~isgraphics(b), continue; end
            b.Enable = tern(tf,'off','on');
        end
        if nargin >= 2 && ~isempty(actor) && isgraphics(actor)
            if tf
                actor.UserData = {actor.Text, actor.BackgroundColor, actor.FontColor};
                actor.Text = '⏳ working…'; actor.BackgroundColor = [0.90 0.58 0.10];
                actor.FontColor = 'w'; actor.Enable = 'on';     % kept live so the amber reads clearly
            elseif iscell(actor.UserData) && numel(actor.UserData) == 3
                actor.Text = actor.UserData{1}; actor.BackgroundColor = actor.UserData{2};
                actor.FontColor = actor.UserData{3}; actor.UserData = [];
            end
        end
        drawnow;
    end

    function s = hms(sec)   % compact elapsed time for the log
        if sec < 60, s = sprintf('%.1f s', sec);
        else, s = sprintf('%d m %02.0f s', floor(sec/60), mod(sec,60)); end
    end

    function logLine(s)
        if ~isempty(txtLog) && isgraphics(txtLog), txtLog.Value = [txtLog.Value; {s}]; drawnow limitrate; end
    end

    % ---------------- Filter logic — controls live in the Track & filter tab ----------------
    function refreshCurateCells()
        if isempty(ddCur) || ~isgraphics(ddCur), return; end
        idxs = find([matched.use]);
        if isempty(idxs), ddCur.Items = {'(no cells)'}; ddCur.ItemsData = {}; dCurCell = 0; return; end
        ddCur.Items = {matched(idxs).key}; ddCur.ItemsData = num2cell(idxs);
        ddCur.Value = ddCur.ItemsData{1}; onCurCell();
    end

    function onCurCell()
        if isempty(ddCur) || isempty(ddCur.ItemsData), dCurCell = 0; return; end
        dCurCell = ddCur.Value; curC = [];
        syncTvRange();          % the video range follows this tab's cell
        if dCurCell < 1 || dCurCell > numel(matched), return; end
        [~, base] = fileparts(matched(dCurCell).spt);
        pdir = projDir();
        cCal = cellCalib(base, matched(dCurCell).spt, pdir);   % this cell's own scale, for the map + player
        csv = fullfile(pdir, 'tracks', [stemNow(base) '_spots.csv']);
        if isempty(pdir) || ~isfile(csv)
            cla(axCur); if ~isempty(axCurTrk) && isgraphics(axCurTrk), cla(axCurTrk); title(axCurTrk,'tracks: kept vs removed'); end
            lblCur.Text = sprintf('%s: no tracks yet — run Track (Tab 3) into the project folder first.', matched(dCurCell).key);
            lblCur.FontColor = [0.6 0.4 0.1]; return;
        end
        try, curC = spt_filter_read(csv, crowdR()); catch ME, lblCur.Text = ['read failed: ' ME.message]; lblCur.FontColor=[0.75 0.1 0.1]; return; end
        drawCurHist();
    end

    function onCurParam(), drawCurHist(); end

    function dt = curDt()
        % The loaded cell's own seconds-per-frame, from the spots CSV rather than the top bar.
        dt = NaN;
        if isempty(curC) || ~istable(curC.spots), return; end
        V = curC.spots.Properties.VariableNames;
        if ~all(ismember({'FRAME','T_s'}, V)), return; end
        FR = double(curC.spots.FRAME); Ts = double(curC.spots.T_s);
        ok = isfinite(FR) & isfinite(Ts) & FR > 0;
        if any(ok), dt = median(Ts(ok)./FR(ok)); end
        if ~(isfinite(dt) && dt > 0), dt = NaN; end
    end

    function m = curKept()
        m = false(0,1);
        if isempty(curC) || isempty(curC.len), return; end
        m = curC.len >= spnMinLen.Value & curC.dispUm >= spnMinDisp.Value;
        mc = crowdMax(); if isfinite(mc) && isfield(curC, 'crowd'), m = m & curC.crowd <= mc; end
    end

    function r = crowdR()
        r = 2; if ~isempty(spnCrowdR) && isgraphics(spnCrowdR), r = spnCrowdR.Value; end
    end

    function onCrowdRadius()   % recount the neighbours at the new radius
        if isempty(curC) || isempty(curC.len), return; end
        curC.crowdUm = crowdR(); curC.crowd = spt_track_crowding(curC, curC.crowdUm);
        drawCurHist();
    end

    function mc = crowdMax()   % Inf = the crowding filter is off (the spinner at 99)
        mc = Inf;
        if ~isempty(spnCrowd) && isgraphics(spnCrowd) && spnCrowd.Value < 99, mc = spnCrowd.Value; end
    end

    function drawCurHist()
        if isempty(axCur) || ~isgraphics(axCur), return; end
        cla(axCur);
        if isempty(curC) || isempty(curC.len), title(axCur,'(no tracks)'); return; end
        km = curKept(); nk = sum(km); nAll = numel(curC.len);
        % Split the histogram at the threshold instead of drawing one colour across it. The removed
        % population has to stay visible — this histogram IS the control you set the threshold with —
        % but every NUMBER quoted from here on describes the tracks you keep. A median of 3 frames
        % under a 50-frame filter describes only what was discarded, which is not what you are
        % looking at anywhere else in the pipeline.
        nb = min(60, max(10, round(max(curC.len))));
        edges = linspace(0, max(curC.len)+1, nb+1);
        hold(axCur,'on');
        histogram(axCur, curC.len(~km), edges, 'FaceColor',[0.78 0.78 0.78], 'EdgeColor','none');
        histogram(axCur, curC.len(km),  edges, 'FaceColor',[0.13 0.6 0.25], 'EdgeColor','none');
        hold(axCur,'off');
        try, set(axCur,'YScale','log'); catch, end
        xline(axCur, spnMinLen.Value, 'r-', 'LineWidth',1.5, 'Label','min len');
        xlabel(axCur,'track length (frames)'); ylabel(axCur,'count');

        % everything below describes the KEPT set
        if nk > 0
            kl   = curC.len(km);
            medL = median(kl); maxL = max(kl);
            nDet = sum(cellfun(@numel, curC.rows(km)));
        else
            medL = NaN; maxL = NaN; nDet = 0;
        end
        % THIS cell's frame interval, recovered from its own CSV (T_s = FRAME*dt), the same way
        % spt_filter_write.m:23 does it. The app-wide DTS belongs to the Detect tab's cell, which is
        % selected independently — using it here reported 1.50 s for a 0.79 s median on the user's
        % file, a 1.9x error inside the very summary this was meant to fix.
        dtc = curDt();
        dtl = ''; if nk > 0 && isfinite(dtc) && dtc > 0, dtl = sprintf(' = %.2f s', medL*dtc); end
        if nk > 0
            title(axCur, sprintf('%d kept (green) of %d  ·  median %.0f fr%s, longest %.0f', ...
                nk, nAll, medL, dtl, maxL));
        else
            title(axCur, sprintf('0 kept of %d — the filter removes everything', nAll));
        end
        nDetAll = height(curC.spots);
        % Kept in one line and under ~150 characters: this label is shared with the track log, it is
        % not word-wrapped by default, and anything past the right edge is simply gone — which last
        % time silently ate the clause the change existed to add.
        lblCur.Text = sprintf('%s: %d/%d tracks kept (len≥%d, disp≥%.2f µm) · median %.0f fr%s, longest %.0f · %d/%d detections in kept tracks', ...
            matched(dCurCell).key, nk, nAll, round(spnMinLen.Value), spnMinDisp.Value, ...
            medL, dtl, maxL, nDet, nDetAll);
        lblCur.FontColor = [0.2 0.4 0.5];
        if nk == 0, lblCur.FontColor = [0.75 0.1 0.1]; end
        if isfinite(crowdMax()), lblCur.Text = [lblCur.Text sprintf(' · crowding ≤ %.2g', crowdMax())]; end
        fillTrackList();
        drawCurOverview();
    end

    function drawCurOverview()
        if isempty(axCurTrk) || ~isgraphics(axCurTrk), return; end
        cla(axCurTrk);
        if isempty(curC) || isempty(curC.len), title(axCurTrk,'tracks: kept vs removed'); return; end
        X = colv(curC.spots,'X_um'); Y = colv(curC.spots,'Y_um');   % CSV is in µm
        um = strcmp(ovUnits,'um');
        if ~um, X = X/cCal.pixUm + 1; Y = Y/cCal.pixUm + 1; end      % back to 1-based px, on THIS cell's scale
        km = curKept();
        [xr,yr] = pathsXY(curC.rows(~km), X, Y);      % removed (grey, drawn first)
        [xk,yk] = pathsXY(curC.rows(km),  X, Y);      % kept (green, on top)
        hold(axCurTrk,'on');
        if ~isempty(xr), plot(axCurTrk, xr, yr, '-', 'Color',[0.78 0.78 0.78], 'LineWidth',0.5); end
        if ~isempty(xk), plot(axCurTrk, xk, yk, '-', 'Color',[0.13 0.6 0.25], 'LineWidth',0.7); end
        hold(axCurTrk,'off');
        axis(axCurTrk,'equal'); set(axCurTrk,'YDir','reverse');
        title(axCurTrk, sprintf('%d kept (green) · %d removed (grey)', sum(km), sum(~km)));
        if um, xlabel(axCurTrk,'x (µm)'); ylabel(axCurTrk,'y (µm)');
        else,  xlabel(axCurTrk,'x (px)'); ylabel(axCurTrk,'y (px)'); end
    end

    function onCurApply(allCells)
        pdir = ''; if ~isempty(eProj) && isgraphics(eProj), pdir = strtrim(eProj.Value); end
        if isempty(pdir)
            lblCur.Text = 'Set a project folder in the Track tab first.'; lblCur.FontColor=[0.75 0.1 0.1];
            logLine('EXPORT: no project folder set — nothing to do.'); return;
        end
        tracksDir = fullfile(pdir,'tracks');
        % Never return silently — a click that does nothing and says nothing is indistinguishable
        % from a click that did not register.
        if allCells
            idxs = find([matched.use]);
            if isempty(idxs)
                lblCur.Text = 'Nothing to export — no cells are ticked in the Match tab.';
                lblCur.FontColor = [0.75 0.35 0.05]; logLine('EXPORT: no ticked cells — nothing to do.'); return;
            end
        else
            if dCurCell < 1
                lblCur.Text = 'Pick a cell in the Cell dropdown first (or use Export all).';
                lblCur.FontColor = [0.75 0.35 0.05]; logLine('EXPORT: no cell selected — nothing to do.'); return;
            end
            idxs = dCurCell;
        end
        actor = btExp; if allCells, actor = btExpAll; end
        setBusy(true, actor);
        cleanupBusy = onCleanup(@() setBusy(false, actor)); %#ok<NASGU>
        ml = spnMinLen.Value; mdp = spnMinDisp.Value; done = 0; tAll = tic; nMiss = 0;
        logLine(sprintf('▶ EXPORT %d cell(s) · filter: min length %d fr · min displacement %.3g µm', numel(idxs), round(ml), mdp));
        for k = idxs
            [~, base] = fileparts(matched(k).spt);
            base = stemNow(base);                % this colour's files, when there are colours
            csv = fullfile(tracksDir, [base '_spots.csv']);
            if ~isfile(csv)
                logLine(sprintf('   %s: SKIPPED — no %s_spots.csv (run the cell first)', matched(k).key, base));
                nMiss = nMiss + 1; continue;
            end
            try
                tCell = tic;
                setTrk(sprintf('⏳ exporting %s…', matched(k).key), [0.15 0.35 0.60]);
                Cc = spt_filter_read(csv, crowdR());
                km = Cc.len >= ml & Cc.dispUm >= mdp;
                if isfinite(crowdMax()), km = km & Cc.crowd <= crowdMax(); end
                st = spt_filter_write(Cc, km, tracksDir, base);
                spt_append_filter_settings(tracksDir, base, ml, mdp, st, crowdMax(), crowdR());   % stamp the filter params into _settings.txt
                nRej = st.before - st.after;
                logLine(sprintf('   %s · %s · %d -> %d tracks kept (%d rejected, %.0f%%) · %d detections written', ...
                    matched(k).key, hms(toc(tCell)), st.before, st.after, nRej, 100*nRej/max(st.before,1), st.nSpots));
                done = done + 1;
            catch ME
                logLine(sprintf('   %s: ERROR — %s', matched(k).key, ME.message));
            end
        end
        logLine(sprintf('✔ EXPORT done — %d cell(s) in %s -> _tracks_filtered.xml + _spots_filtered.csv%s', ...
            done, hms(toc(tAll)), tern(nMiss>0, sprintf(' (%d skipped)', nMiss), '')));
        lblCur.Text = sprintf('✔ Exported %d cell(s) in %s -> _tracks_filtered.xml + _spots_filtered.csv — ready for Tool 2', done, hms(toc(tAll)));
        lblCur.FontColor = [0.15 0.50 0.20];
    end
end

% ============================ local helpers ============================
function s = markCell(folderGiven, found)
% table cell for an optional channel: '–' when no folder given, else ✓/✗
if ~folderGiven, s = '–'; elseif found, s = '✓'; else, s = '✗'; end
end

function p = maskFolder(d, key, names)
% A mask channel's folder: where the project's channels.json puts it (Tools 2 and 3 read the same
% file), else the first of `names` that exists.
if exist('cs_channel_config', 'file') == 2
    try
        [ch, ci] = cs_channel_config(d);
        k = find(strcmp({ch.key}, key), 1);
        if ~strcmp(ci.source, 'default') && ~isempty(k) && ~isempty(ch(k).folder) && isfolder(fullfile(d, ch(k).folder))
            p = fullfile(d, ch(k).folder); return;
        end
    catch
    end
end
p = subfolder(d, names);
end

function tf = sameDir(a, b)
% The same folder, however it was typed (a trailing separator; case, where the disk ignores it).
a = regexprep(char(a), '[/\\]+$', ''); b = regexprep(char(b), '[/\\]+$', '');
if isempty(a) || isempty(b), tf = false; return; end
if ismac || ispc, tf = strcmpi(a, b); else, tf = strcmp(a, b); end
end

function k = colourKey(name, dflt)
% A colour's key from its folder's name: lower case, letters/digits/_, starting with a letter
% ('Ch1' -> 'ch1', 'spt2' -> 'spt2'); dflt when nothing usable is left. It goes into the output
% names (<cell>__<key>), so it is kept short.
k = lower(regexprep(char(name), '[^A-Za-z0-9]+', '_'));
k = regexprep(k, '^_+|_+$', '');
if ~isempty(k) && isempty(regexp(k, '^[a-z]', 'once')), k = ['c_' k]; end
k = k(1:min(end, 24));
if isempty(regexp(k, '^[a-z][a-z0-9_]*$', 'once')), k = dflt; end
end

function s = pickSuffix(ch, key, dflt)
% The name ending channels.json declares for this mask channel, else the built-in one.
s = dflt;
k = find(strcmp({ch.key}, key), 1);
if ~isempty(k) && ~isempty(ch(k).suffix), s = ch(k).suffix; end
end

function pth = subfolder(d, names)
% first existing subfolder of d matching one of `names` (case-insensitive), else ''. The name is
% returned as it is on disk ('Ch1', not the 'ch1' asked for): macOS answers isfolder('ch1') for Ch1,
% and a path in the asked-for case breaks on a case-sensitive disk.
pth = '';
L = dir(d); L = L([L.isdir]);
for i = 1:numel(names)
    for k = 1:numel(L)
        if strcmp(L(k).name, names{i}), pth = fullfile(d, L(k).name); return; end
    end
end
for i = 1:numel(names)
    for k = 1:numel(L)
        if strcmpi(L(k).name, names{i}), pth = fullfile(d, L(k).name); return; end
    end
end
end

function y = tern(c, a, b)
if c, y = a; else, y = b; end
end

function s = srcWord(src)
% Where a calibration number came from, in words. The labels are spt_project_calib's, plus the two
% this app adds. 'panel' is spelled out rather than named, because it is the only one that is NOT
% this cell's own data and a reader skimming a log has to notice it.
switch lower(char(src))
    case 'settings', s = 'this cell''s _settings.txt';
    case 'movie',    s = 'its movie metadata';
    case 'xml',      s = 'its tracks XML';
    case 'derived',  s = 'derived';
    case 'edited',   s = 'hand-edited';
    case 'panel',    s = 'THE PANEL FALLBACK — not this cell';
    otherwise,       s = 'unknown';
end
end

function s = fbWhat(cal)
% Name which of the two numbers fell back, so the log line is specific. A cell that resolved its own
% pixel size but not its dt is a different problem from one that resolved neither.
w = {};
if strcmp(cal.srcPx,'panel'), w{end+1} = sprintf('%.5g µm/px', cal.pixUm); end
if strcmp(cal.srcDt,'panel'), w{end+1} = sprintf('%.6g s/frame', cal.dt_s); end
s = strjoin(w, ' and ');
end

function tf = inr_(v, lo, hi)
% The same gate spt_project_calib applies (its inr), so a value this app adopts is one the resolver
% would also have accepted. Keeping the two in step is what stops the manifest holding a number no
% other part of the pipeline trusts.
tf = isscalar(v) && isnumeric(v) && isfinite(v) && v >= lo && v <= hi;
end

function [X, Y] = pathsXY(rows, xs, ys)
% Concatenate per-track paths into NaN-separated vectors so all tracks draw in one plot() call.
X = []; Y = [];
for k = 1:numel(rows)
    r = rows{k};
    X = [X; xs(r); NaN]; %#ok<AGROW>
    Y = [Y; ys(r); NaN]; %#ok<AGROW>
end
end

function v = colv(T, name)
% Numeric column from a spots table (NaN vector if the column is absent).
if ~ismember(name, T.Properties.VariableNames), v = nan(height(T),1); return; end
c = T.(name);
if isnumeric(c), v = double(c); else, v = str2double(string(c)); end
end

function v = getf(s, f, d)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end

function m = median0(x)
if isempty(x), m = NaN; else, m = median(x); end
end

function s = thrStr(t)
if isempty(t), s = 'MAD'; else, s = sprintf('%.1f', t); end
end

function p(obj, r, c)          % place a control in a uigridlayout cell / span
obj.Layout.Row = r; obj.Layout.Column = c;
end

function v = calField(x, lim)
% A calibration for a top-bar field: clamped to its limits, or EMPTY when there is none. (clampv
% would show NaN as the lower limit, because max() ignores NaN - a made-up number on screen.)
if isempty(x) || ~isfinite(x), v = []; else, v = clampv(x, lim(1), lim(2)); end
end

function v = clampv(x, lo, hi)
v = min(max(x, lo), hi);
end

function setSlider(sld, val)  % set a slider Value, clamped to its Limits
if isempty(sld) || ~isgraphics(sld), return; end
sld.Value = min(max(val, sld.Limits(1)), sld.Limits(2));
end

function setSliderLimits(sld, lim)   % set slider Limits safely (span >0), keeping Value in range
if isempty(sld) || ~isgraphics(sld), return; end
if ~(lim(2) > lim(1)), lim(2) = lim(1) + 1; end
sld.Limits = lim;
sld.Value  = min(max(sld.Value, lim(1)), lim(2));
end
