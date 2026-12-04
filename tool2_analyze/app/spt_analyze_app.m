function fig = spt_analyze_app(mode)
%SPT_ANALYZE_APP  The window of Tools 2, 3 and 4: one app that shows different tabs for each tool.
%
% IN PLAIN WORDS
%   Curate (Tool 2), Analysis (Tool 3) and Contact Sites (Tool 4) are this one program showing
%   different tabs. The launchers choose which:
%     run_curate        spt_analyze_app('curate')        Experiment | Import & Curate
%     run_analysis      spt_analyze_app('analysis')      Experiment | Build / Analyse
%     run_contactsites  spt_analyze_app('contactsites')  Experiment | Contact sites | Refine | Sites |
%                                                        Dwell | Engagement | Compare | Landscape
%   ('full' shows every tab in one window; 'analyze' is the old name of 'contactsites'.)
%   This file builds the windows, buttons and plots, and holds what the user has loaded. The
%   calculations are functions in the numbered folders of tool2_analyze and tool3_contactsites, and
%   you can call them without the app.
%
% HOW TO CALL IT
%   run_contactsites                              (or run_curate, run_analysis)
%   spt_setup; fig = spt_analyze_app('contactsites')
%
% A MAP OF THIS FILE. It is long; search (Ctrl+F / Cmd+F) for a name to jump to it.
%   shared state         the variables every tab shares: projectDir, the calibration, CSW and DD
%                        (the mapped sites and their dwell results), and more
%   buildExperimentTab   Experiment tab: the cells and their conditions (spt_experiment_panel)
%   showCurate           Tool 2, Import & Curate: embeds track_viewer.m, which does the curating
%   buildBuildTab        Tool 3, Build / Analyse: build the TrackStruct, MSD and D, quality checks
%   buildVectorsTab      Tool 3, lower half of Build / Analyse: step arrows, bleaching steps
%   buildContactTab      Tool 4, Contact sites: pick sites (embeds cs_window_picker)
%   buildRefineTab       Tool 4, Refine: edit the outlines (cs_footprints_*)
%   buildSitesTab        Tool 4, Sites: member tracks and site numbers (cs_window_mapper)
%   buildDwellTab        Tool 4, Dwell: visits and dwell times (cs_window_dwell, cs_engage_*)
%   buildEngageTab       Tool 4, Engagement: slowing at the organelle (cs_mito_engage, ...)
%   spt_compare_tab      Tool 4, Compare: in its own file, tool3_contactsites/app
%   buildLandscapeTab    Tool 4, Landscape: diffusion maps (cs_tessellate)
%   Each build...Tab creates its tab's controls. What a control DOES is in the function it names,
%   e.g. 'ButtonPushedFcn',@(s,e) onBuild() - search for "function onBuild" to read it.
%   Every function in this file sees the shared variables (they are NESTED functions), which is how
%   one tab's result reaches the next.
%
% -------------------------------------------------------------------------------------------------
% DETAILS
% -------------------------------------------------------------------------------------------------
% The Experiment tab (spt_experiment_panel) is SHARED across every mode — the multi-folder /
% condition manifest that ties the tools together. Curate is usually launched through the thin
% wrapper spt_curate_app.m.
%
% The Import & Curate tab EMBEDS track_viewer.m (local-density + displacement-
% variance metrics, jump-gate mis-link filter, live percentile histograms, per-frame mito + ER
% overlay). Input is a Tool 1 project folder: <project>/tracks/ (curated _tracks_filtered.xml +
% _spots_filtered.csv) plus <project>/er_seg/ and <project>/mito_seg/. Calibration (pixel size, FOV,
% dt, localization precision) is per-dataset and written to cs_calib.mat so cs_config drives downstream.

% ------- mode: which tabs this launcher shows (see help above) -------
if nargin<1 || isempty(mode), mode = 'contactsites'; end
mode = lower(char(mode));
if strcmp(mode,'analyze'), mode = 'contactsites'; end   % what this mode was called when there were 3 tools
mode = validatestring(mode, {'curate','analysis','contactsites','full'});
showCurate   = any(strcmp(mode,{'curate','full'}));        % Import & Curate
showAnalysis = any(strcmp(mode,{'analysis','full'}));      % Build / Analyse (one tab)
showAnalyze  = any(strcmp(mode,{'contactsites','full'}));  % Contact sites + Refine + Sites + Dwell + Engagement + Compare
switch mode
    case 'curate',       toolName = 'SPT Curate — Tool 2 of 4';
    case 'analysis',     toolName = 'SPT Analysis — Tool 3 of 4';
    case 'contactsites', toolName = 'SPT Contact Sites — Tool 4 of 4';
    otherwise,      toolName = 'SPT Curate + Analyze (full)';
end

% ============================ shared state ============================
projectDir = '';                                  % Tool 1 project folder
maskKDir = char(0); maskKVal = [];                % SPT frames per ER/mito page, cached per project (maskK)
tracksDir  = '';                                  % <project>/tracks
matched    = [];                                  % spt_match output: cell base -> er/mito seg (for the overlay)
% Path: every tool, because this one app serves Tools 2, 3 and 4 and also uses Tool 1's file
% matcher (it handles the _VAPB / _TA_BC channel tokens for the overlay).
here_ = fileparts(mfilename('fullpath'));            % .../tool2_analyze/app
addpath(fileparts(fileparts(here_))); spt_setup();   % the toolkit's top folder, then every tool
% Per-dataset calibration (localization precision in nm). Until a project supplies its own, these are
% what the toolkit's config/cs_calib.mat says - no number is written here. NaN (an empty field) when
% no cs_calib.mat gives one.
fbCal0 = spt_default_calib('');
PXUM = fbCal0.pixUm; FOVUM = fbCal0.fovUm; DTS = fbCal0.dt_s; PRECNM = fbCal0.precNm;
eProj=[]; eCalPx=[]; eCalFov=[]; eCalDt=[]; eCalPrec=[]; lblProj=[]; lblDims=[];  % top-bar handles
IMW = NaN; IMH = NaN;   % image dimensions in px, from the movie — what the FOV is computed from
CALEDIT = {};           % which top-bar numbers are HAND EDITS ('pixSizeUm','fovUm','dt_s'), so the
                        % build can rank them above the file — see TrackImporter_direct/cell_calib
tg=[]; tImport=[]; tBuild=[]; tCS=[];                                 % tabs
tRefine=[]; tSites=[]; tDwell=[]; tExpt=[]; tEngage=[]; tCompare=[]; tLand=[];   % downstream tabs
landTS=[]; landAxA=[]; landAxB=[]; landList=[]; landLbl=[]; landSig=[]; landRows=[]; landCur=[]; landShowT=[]; landLocal=[]; landPer=[];
siteAxCache = struct('uid',{},'maj',{},'min',{});
% Engagement tab handles
engExN=0; engDropC=0; bEngEx=[]; engOccT=[]; engEngF=[]; engDd=[]; engKey=[]; engD0=[]; engD1=[]; engN=[]; engSig=[]; engMin=[]; engTbl=[]; engLbl=[]; engAxEx=[]; engNEx=[];
engExTracks=[];   % the CURATED cells the example selection was made on — see engageExampleSel
engAxCell=[]; engAxScan=[]; engLast=[];
ddTimeUnit=[]; lblBuild=[]; tblBuild=[]; txtBuild=[];                 % Build handles
buildChanKeys = {};   % the channel columns tblBuild was BUILT with — onCalEdit derives its column
                      % index map from this, so adding a channel cannot silently shift calibration
chanTok=''; chanWhy='';   % SPT channel token derived per project (see spt_channel_token)
calibKnown=false;   % is the panel calibration supported by THIS project (adopted or typed)?
buildTracks=[]; ddQCcell=[]; axMSD=[]; axCov=[]; axDist=[]; axDdist=[]; lblQCm=[]; eMsdFrac=[];   % QC handles
lstVecTracks=[]; axVec=[]; ddVecColor=[]; eVecScale=[]; chkVecLines=[]; lblVec=[];   % the lower half of Build / Analyse
axTrkInt=[]; chkVecOrg=[]; orgCacheQC=[]; qcHiVec=[]; vecOrgM=[];   % per-track intensity, the organelle overlay and its cache
spnSpotR=[]; spnRingIn=[]; spnRingOut=[]; chkMaskOth=[];  % the integrated intensity's disk and background ring
intRd=[]; intCache=[];   % held movie readers (path -> spt_tiff_pages) and measured traces, for that plot
detCache = struct('path',{},'stamp',{},'M',{});   % every detection of the last few cells, for the players' noise-reduced view (cellDets)
vecSyncing=false;   % true while the LIST is driving the QC selection, so the sync does not come back
vecCellIdx=[];      % which cell the lower half is showing — the dropdown it replaced was a second
                    % selector for what the QC cell already says
axBleachK=[]; axBleachDecay=[]; lblBleach=[]; chkVecAll=[];   % (the per-cell bleaching panel is gone; see drawTrackIntensity)
tsName=''; eTsName=[]; ddBuild=[];   % the ACTIVE TrackStruct basename in analysis/ (named builds)
axDtrace=[];   % stepwise D(t) for the clicked track (the POOLED per-localization panel was retired:
              % it measured the same thing, and the left column is for per-TRACK quantities now)
axCSD=[]; csdHi=[];       % cumulative-displacement panel + the highlight of the clicked track
spnLenMin=[]; ddDistCh=[]; spnDistMax=[]; lblQcSel=[]; qcKeep=[]; spnDmin=[]; spnDmax=[]; lblDsel=[];   % QC track selection (length / near a channel)
trkEx=[]; bQcRej=[];      % hand-rejected tracks (cs_track_exclusions) + the reject/restore button
ddHi=[];                  % where the CLICKED track sits in the pooled D histogram
% Confinement / state-change is not part of the pipeline right now: the build stores only the
% rolling D, and Tool 3's picker has no diffusion-state density channels. The criterion and all four
% of its modes live on in spt_confine_flags / spt_track_diffusion, measured against a matched
% Brownian null (see that header), for when the contact-site work needs them.
ddFitMode=[]; axSweep=[];   % MSD fit-window mode (fixed % / adaptive R²) + the per-track D-vs-fit-window sweep
qcRightCol=[]; qcLeftCol=[]; chkQcDiag=[]; ddExpFmt=[];   % those grids, the diagnostics toggle, the export format
lblTrkExp=[];   % Build / Analyse: the per-cell track export's status
qcTracks={}; qcSelIdx=0; qcHi=[]; playerCtl=[];   % click-to-inspect: flat track list, selection, highlight, embedded player
densCache=struct('base',{},'occ',{});   % per-cell whole-movie occupancy cache (used by ensureMips + saveDensityFiles)
pnCS=[]; btnPickCS=[]; eCScontact=[]; lblCS=[];   % Tab 3 Contact-sites handles
% ---- downstream analysis results (in-session), read from / written to analysis/ ----
CSW=[]; DD=[];                                              % mapper (site x window) + dwell results
siteDensCache=struct('key',{},'dens',{},'raw',{});                  % per (cell,window,src) window-density cache for the inspector
% Refine tab handles (interactive footprint editing -> analysis/CS_footprints.mat)
axRef=[]; lstRefSites=[]; eRefFrac=[]; eRefMaxR=[]; ddRefWin=[]; lblRef=[]; lblRefSrc=[]; lblRefInfo=[];
axRad=[]; chkRefLocs=[]; ddRefScale=[]; sldRefContrast=[]; btnRefDelete=[]; refCbar=[]; refLockedSrc='all'; sldRefSmooth=[];
refNullCache=struct('key',{},'nullMax',{},'pmap',{}); refFoot=[]; refSelIdx=0; refRowMap=[]; nSitesHidden=0;
chkRefNbr=[]; refDirty=false; refDrawing=false; eRefView=[]; refViewSite=0; refKeepSpan=false;
eRefSigma=[]; refSigNm=cs_outline_sigma([]);   % Refine: the smoothing outlines are made (and shown) at, nm
eRefBox=[]; refBoxUm=cs_neighbour_box([]);     % Refine: the neighbourhood box around a site, um   % Refine: other-site outlines toggle; unsaved edits (the export warns)
cmpApi=[];                      % the Compare tab's own api (spt_compare_tab)
ctCache=[]; ctCacheKey='';      % buildTracks with hand-rejected tracks BLANKED — see ctTracks
btnCSexport=[]; btnRefExport=[];   % the Export button, on Contact sites and on Refine
refErCache=struct('key',{},'erGrid',{});   % per-(cell,grid) ER support mask resampled to the density grid (radial-null area)
% Sites tab handles
eMaxR=[]; eFrac=[]; ddWinFilt=[]; tblSites=[]; axSite=[]; lstMembers=[]; lblSites=[]; lblSitesSrc=[]; siteRowMap=[]; eMinPctIn=[];
sitePlayer=[]; siteSelIdx=0; btnPlaySite=[]; btnPlayOne=[]; btnDelTrack=[]; chkUseRefined=[]; siteMemberSel=0; stepRes=[];
pendExcl=struct('file',{},'csID',{},'window',{},'pickPx',{},'trackCol',{});
pendDelSite=struct('file',{},'csID',{},'window',{},'pickPx',{});   % whole-site deletions marked but not yet saved   % track removals marked but not yet applied
% Dwell tab handles
axDwHist=[]; axKout=[]; tblDwell=[]; axDwTrace=[]; axDwDens=[]; lblDwell=[]; dwellRowMap=[]; ddDwRule=[];
dwCur=struct('v',[],'p',[]);   % the playhead on the distance trace, kept in step with the density panel
dwMan=[]; dwManKey=[]; dwPend=[]; dwBrk=gobjects(0); dwDrag=struct('h',[],'i',0,'c',0); lblCurate=[]; ddDwMito=[];  % hand-marked visits
eDwEngage=[]; ddDwGroup=[]; ddDwView=[]; ddDwDen=[];
btnDwPlay=[]; sldDwFrame=[]; chkDwChan=gobjects(1,0); eDwFps=[]; lblDwAnim=[]; dwellAnim=[]; ddDwBg=[]; eDwContrast=[];
% Compare tab handles
% Experiment tab — the shared experiment/condition panel (spt_experiment_panel)
exptCtl=[];
% Compare tab handles (+ data source: current project vs experiment)
eMinDwPct=[]; % Identity keys of the sites that survived Compare's filters. The dwell CDF pools EVENTS, and an
% event has to leave with the site it belongs to.
% ...and the last computed comparison, for the per-point export
% (folder|file) keys of the cells to include; [] means every cell in the dataset

% Clean up any orphaned Dwell-animation timer from a previous session (a timer left running after an
% improper close fires its nested TimerFcn into a dead workspace -> "Unable to find function dwellTick").
try, tOrph = timerfindall('Tag','sptAnalyzeDwell'); if ~isempty(tOrph), stop(tOrph); delete(tOrph); end, catch, end

% ============================ window =================================
fig = uifigure('Name',toolName, 'Position',[60 60 1320 900], 'Color','w');
fig.CloseRequestFcn = @(s,e) onAppClose();   % deletes tabs -> track_viewer's parent.DeleteFcn stops its timer
% headless test hooks (spt_named_build_smoke); the UI itself never reads these. These must be
% NESTED functions — an anonymous @() tsName would capture the value at construction time and
% always report the empty initial state.
fig.UserData = struct('activeTs',@activeTsNow, 'tracks',@tracksNow, 'loadTracks',@onLoadTracks, ...
    'dwMarkAt',@dwellMarkAt, 'dwDeleteAt',@dwellDeleteAt, 'dwSeed',@dwellSeedFromDetected, ...
    'dwClear',@dwellClearCurated, 'dwSave',@dwellSaveCurated, 'dwCurated',@dwellCuratedNow, ...
    'dwIsCurated',@dwellIsCurated, 'dwKey',@dwKeyNow, ...
    'dwMarkPlay',@dwellMarkPlayhead, 'dwLabel',@dwellLabelEngaged, ...
    'cmpSetCells',@cmpSetCellsHook, 'cmpCellList',@cmpCellListHook, 'cmpLoad',@cmpLoadHook, ...
    'exptCtl',@exptCtlNow, 'calibForBuild',@calibForBuild, 'loadTracksFile',@loadTracksFile, ...
    'engExamples',@onEngageExamples, 'resolveOverlay',@resolveOverlay, 'maskPage',@maskPageOf, ...
    'refMoveCentre',@moveRefCentre, 'refState',@refStateNow, ...   % Refine: the move without the click
    'refSetSigma',@setRefSigma, 'refRegen',@onRefRegen, ...          % Refine: outline smoothing, regenerate (no dialog)
    'refSetBox',@setRefBox, 'runTessellation',@onTessellate, ...     % neighbourhood box; the diffusion map
    'vecSelect',@vecSelectCell, 'vecCell',@vecCellNow, ...             % Build / Analyse: the lower half
    'qcSelect',@qcSelectCol, 'qcSelectIn',@qcSelectCellCol, ...        % the click in the tracks panel
    'runDwell',@onComputeDwell, 'dwellRes',@dwellResNow, ...          % Dwell: compute, and read the result
    'dwSetEngage',@dwSetEngage, 'dwSetRule',@dwSetRule, ...           % engaged-if threshold; visit rule
    'dwSetGroup',@dwSetGroup, 'dwSetView',@dwSetView, 'dwSetDen',@dwSetDen, ...
    'csExport',@onCSExport, 'refExport',@onRefExport, ...            % export under a given name, no dialog
    'figExport',@figExportHook, ...                                  % slide figures, no dialog
    'viewAdvisor',@onViewAdvisor);                                  % open a ContactSites folder in the viewer
gl = uigridlayout(fig,[2 1],'RowHeight',{34,'1x'},'Padding',[8 8 8 8],'RowSpacing',6);

% 16 columns, 16 widths, 16 children — keep the three in step. uigridlayout WRAPS a child it has no
% column for onto a new row and then crushes the row height, which reads as a broken toolbar rather
% than as a layout error.
top = uigridlayout(gl,[1 16],'ColumnWidth', ...
    {150,'1x',60, 40,132, 74,60, 60,54,66, 54,54, 84,54, 52, 60}, ...
    'Padding',[0 0 0 0],'ColumnSpacing',6);
uilabel(top,'Text',headerName(mode),'FontWeight','bold','FontColor',[0.25 0.25 0.3]);
eProj = uieditfield(top,'text','Placeholder','Tool 1 project folder (tracks/, er_seg/, mito_seg/)', ...
    'ValueChangedFcn',@(s,e) onProjEdit());
uibutton(top,'Text','Pick…','FontWeight','bold','ButtonPushedFcn',@(s,e) onPickProject());
% Which BUILD this project is working from. Tool 3 names builds; Tool 4 needs to say which one it
% is analysing rather than only inferring it, so the choice is explicit and visible in both modes.
uilabel(top,'Text','Build','HorizontalAlignment','right');
ddBuild = uidropdown(top,'Items',{'(none)'},'ItemsData',{''},'Value','', ...
    'Tooltip',['The TrackStruct build in force for this project (analysis/<name>.mat). Tool 3 writes ' ...
    'named builds; picking one here makes it active, so Tool 4 — and a separately launched Contact ' ...
    'Sites tool — analyse exactly this file.'], ...
    'ValueChangedFcn',@(s,e) onPickBuild());
uilabel(top,'Text','Pixel µm/px','HorizontalAlignment','right');
eCalPx = uieditfield(top,'numeric','AllowEmpty','on','Value',calFieldV(PXUM,[1e-4 10]),'ValueDisplayFormat','%.5g','Limits',[1e-4 10], ...
    'Tooltip','Camera pixel size (µm/px) for THIS dataset.','ValueChangedFcn',@(s,e) onCal());
uilabel(top,'Text','FOV µm','HorizontalAlignment','right');
eCalFov = uieditfield(top,'numeric','AllowEmpty','on','Value',calFieldV(FOVUM,[0.1 1e4]),'ValueDisplayFormat','%.5g','Limits',[0.1 1e4], ...
    'Tooltip','Field of view (µm) — drives the density-map scale factor.','ValueChangedFcn',@(s,e) onCal());
% The dimensions the FOV is computed FROM. A bare FOV is unfalsifiable — 27.61 looks as reasonable as
% 55.2 — but "256x256 px" next to it makes the arithmetic checkable at a glance: width-1 times the
% pixel size. It is a label, not a field: the movie decides its size, not the user.
lblDims = uilabel(top,'Text','— px','Tag','calibDims','HorizontalAlignment','center','FontColor',[0.45 0.45 0.5], ...
    'Tooltip','Image dimensions in pixels, from the movie. FOV = (width − 1) × pixel size.');
uilabel(top,'Text','dt s','HorizontalAlignment','right');
eCalDt = uieditfield(top,'numeric','AllowEmpty','on','Value',calFieldV(DTS,[1e-6 100]),'ValueDisplayFormat','%.5g','Limits',[1e-6 100], ...
    'ValueChangedFcn',@(s,e) onCal());
uilabel(top,'Text','Loc prec nm','HorizontalAlignment','right');
eCalPrec = uieditfield(top,'numeric','AllowEmpty','on','Value',calFieldV(PRECNM,[1 500]),'ValueDisplayFormat','%.4g','Limits',[1 500], ...
    'Tooltip','Localization precision / density-bin size (nm) for THIS dataset (per-camera — not the advisor''s 30 nm).', ...
    'ValueChangedFcn',@(s,e) onCal());
uibutton(top,'Text','Auto','Tooltip','Read dt (and pixel size where present) from a tracks XML in the project.', ...
    'ButtonPushedFcn',@(s,e) onCalAuto());
uibutton(top,'Text','❓ Help','Tooltip','Open the SPTinMatlab pipeline help guide in your browser.', ...
    'ButtonPushedFcn',@(s,e) onHelp());

% Tabs are created + built conditionally per mode (numbering is dynamic so each launcher reads 1..N).
% The Experiment tab is shared by every mode; handles for tabs this mode omits stay [] (guarded below).
tg = uitabgroup(gl); tg.Layout.Row = 2;
nTab = 0;
% Experiment FIRST, in every mode and in Tool 1 too: the cell inventory and the condition
% assignment are the setup step, and keeping it at tab 1 everywhere means the manifest is always
% in the same place whichever tool you opened.
nTab=nTab+1; tExpt = uitab(tg,'Title',sprintf('%d · Experiment',nTab));   % shared across all modes
if showCurate
    nTab=nTab+1; tImport = uitab(tg,'Title',sprintf('%d · Import & Curate',nTab));
end
if showAnalysis
    % Building the TrackStruct and reading what it says are ANALYSIS, not curation: the build takes
    % its input from the tracks folder on disk, not from the curation tab's state, so the two are
    % genuinely separable and each tool is one job. Within this tool it is ONE tab — the vectors and
    % the bleaching describe the build sitting above them.
    nTab=nTab+1; tBuild  = uitab(tg,'Title',sprintf('%d · Build / Analyse',nTab));
end
if showAnalyze
    nTab=nTab+1; tCS     = uitab(tg,'Title',sprintf('%d · Contact sites',nTab));
    nTab=nTab+1; tRefine = uitab(tg,'Title',sprintf('%d · Refine',nTab));
    nTab=nTab+1; tSites  = uitab(tg,'Title',sprintf('%d · Sites',nTab));
    nTab=nTab+1; tDwell  = uitab(tg,'Title',sprintf('%d · Dwell',nTab));
    nTab=nTab+1; tEngage = uitab(tg,'Title',sprintf('%d · Engagement',nTab));
    nTab=nTab+1; tCompare = uitab(tg,'Title',sprintf('%d · Compare',nTab));
    nTab=nTab+1; tLand   = uitab(tg,'Title',sprintf('%d · Landscape',nTab));
end

if showCurate
    placeholder(tImport, 'Pick a Tool 1 project folder above — the track curation tool loads here.');
end
if showAnalysis
    buildBuildTab(tBuild);          % which builds the vectors/bleaching half into its own grid
end
if showAnalyze
    buildContactTab(tCS);
    buildRefineTab(tRefine);
    buildSitesTab(tSites);
    buildDwellTab(tDwell);
    buildEngageTab(tEngage);
end
buildExperimentTab(tExpt);   % shared
if showAnalyze
    cmpApi = spt_compare_tab(tCompare, cmpCtx());   % Tool 4's Compare tab lives in tool3_contactsites/app
    buildLandscapeTab(tLand);
end

% White chrome, applied AFTER every tab is built: setting it on the figure alone leaves each
% panel and grid on MATLAB's 0.94 grey, and a screenshot taken for a slide then carries a grey
% frame that reads as part of the figure. Containers only - see spt_ui_white for what it leaves
% alone, in particular the coloured action buttons, whose colour is state rather than decoration.
try, spt_ui_white(fig); catch, end

% ======================= nested functions =======================
    function onAppClose()
        try, if ~isempty(playerCtl)  && isstruct(playerCtl),  playerCtl.stop();  end, catch, end   % stop the embedded QC player timer
        try, closeIntReaders(); catch, end                                                        % the movies the intensity plot holds open
        try, if ~isempty(sitePlayer) && isstruct(sitePlayer), sitePlayer.stop(); end, catch, end   % stop the Sites-tab player timer
        try, dwellStopTimer(); catch, end                                                          % stop the Dwell animation timer
        delete(fig);
    end

    function onPickProject()
        start = pwd; if ~isempty(projectDir) && isfolder(projectDir), start = projectDir; end
        d = uigetdir(start, 'Pick the Tool 1 project folder (contains tracks/, er_seg/, mito_seg/)');
        if isequal(d,0), return; end
        eProj.Value = d; setProject(d);
    end

    function onProjEdit()
        d = strtrim(eProj.Value);
        if ~isempty(d) && isfolder(d), setProject(d); end
    end

    function onHelp()
        % open the pipeline help guide (SPTinMatlab/docs/help.html) in the system browser
        d = fullfile(fileparts(fileparts(here_)),'docs','help.html');   % here_ = .../tool2_analyze/app
        if ~isfile(d), return; end
        try, web(d,'-browser'); catch, try, web(d); catch, end, end
    end

    function setProject(d)
        projectDir = d;
        tracksDir = firstExisting({fullfile(d,'tracks'), d});   % tracks/ subfolder, else the folder itself
        matched = [];                                            % pair spt <-> er_seg <-> mito_seg for the overlay
        buildTracks = [];                                        % drop the previous project's tracks so the new one is reloaded
        ctCache = []; ctCacheKey = '';
        tsName = activeTsName(fullfile(d,'analysis'));            % ...and its ACTIVE BUILD NAME: carrying
        if ~isempty(eTsName) && isgraphics(eTsName)               % Day1_KO.mat into the next project would
            [~,stem] = fileparts(tsName); eTsName.Value = stem;   % open the wrong build, or none at all
        end
        densCache = struct('base',{},'occ',{});                  % occupancy cache is per-project
        resetDownstream();                                       % clear Refine/Sites/Dwell/Compare state + caches (prevents cross-project leakage)
        if ~isempty(ddQCcell)   && isgraphics(ddQCcell),   ddQCcell.Items   = {'(build first)'}; ddQCcell.Value   = '(build first)'; end
        if ~isempty(tblBuild)   && isgraphics(tblBuild),   tblBuild.Data = {}; end
        % The SPT channel token used to be HARDCODED to '_VAPB' here, with no way to change it —
        % Tool 1 at least asks for it. So the moment a dataset used another channel name ('_C3'),
        % every ER and mito overlay silently failed to resolve and this tab just showed nothing.
        % Nothing errored; the names simply never matched.
        %
        % It is not a setting worth asking for, because the answer is in the folder: a segmentation
        % is named for the cell, the SPT stack for the cell plus the token, so the token is the
        % difference. spt_channel_token derives it and reports what it found.
        % Pick the token that RESOLVES THE MOST CELLS, rather than trusting any single rule.
        %
        % Deriving it from the file names handles the common case ('_C3', '_spt1') without asking,
        % but spt_match's strip is documented as an unanchored regex precisely so it can remove an
        % INFIX — the historical 'cell_VAPB_spt1' layout, where the token sits in the middle and no
        % prefix comparison can find it. Replacing the old literal outright would have turned those
        % projects into the same silent-empty-overlay failure this is fixing. So both are candidates,
        % and the data decides.
        %
        % The derived token is anchored and escaped; '_VAPB' is passed raw, as it always was, because
        % anchoring it would defeat the infix case it exists for.
        calibKnown = false;   % a new project has not justified these numbers yet
        chanTok = ''; chanWhy = ''; matched = [];
        if exist('spt_match','file')==2
            % The movies are where Tool 1 scanned them (spt/, or spt1/ for two colours by folder),
            % and the masks where the project's channels.json puts them (er_seg/ + mito_seg/ when it
            % has none) - the same folders and name endings every tool reads.
            sptD = ''; try, sptD = spt_movie_folder(d); catch, end
            if isempty(sptD), sptD = fullfile(d,'spt'); end
            segSpec = cs_channel_segspec(cs_channel_config(d), d);
            cands = {};
            % FIRST: what Tool 1 actually used, if it recorded it. Deriving works only when a
            % segmentation name is a prefix of the SPT name; a regex typed in Tool 1 for unusual
            % naming can never be re-derived, so the recorded value has to lead. Still scored
            % against the others below, so a stale record cannot beat a convention that resolves
            % more cells.
            try
                [reRec, tokRec, srcRec] = spt_settings_match(fullfile(d,'tracks'));
                if ~isempty(srcRec)
                    cands{end+1} = {reRec, tokRec, 'recorded by Tool 1 in _settings.txt'};
                end
            catch, end
            try, [t0, ti] = spt_channel_token(sptD, segSpec);
                 if ~isempty(t0), cands{end+1} = {['(?:' regexptranslate('escape',t0) ')$'], t0, ti.why}; end
            catch, end
            cands{end+1} = {'_VAPB', '_VAPB', 'legacy _VAPB token'};
            cands{end+1} = {'',      '',      'names match with nothing stripped'};
            best = -1;
            for q = 1:numel(cands)
                try, mq = spt_match(sptD, segSpec, cands{q}{1});
                catch, continue; end
                nq = sum(arrayfun(@(x) ~isempty(x.erSeg) || ~isempty(x.mitoSeg), mq));
                if nq > best
                    best = nq; matched = mq; chanTok = cands{q}{2}; chanWhy = cands{q}{3};
                end
            end
            if best <= 0 && ~isempty(matched), chanWhy = 'no ER/mito matched any naming convention'; end
        end
        onCalAuto();          % try to read dt from a tracks XML
        embedImportCurate();
        % The manifest lives WITH the project (<project>/experiment_details.mat), so whichever tool
        % opens this folder sees the same cells and conditions without an explicit Load/Save.
        try, if ~isempty(exptCtl) && isstruct(exptCtl) && isfield(exptCtl,'setAutoPath')
                exptCtl.setAutoPath(d);
             end, catch, end
        % Add the PROJECT ROOT, the same thing Tool 1 adds. This used to add <project>/analysis,
        % which resolves to the same project — so a manifest touched by both tools named one project
        % twice and listed every cell twice.
        try, if ~isempty(exptCtl) && isstruct(exptCtl), exptCtl.addFolder(d); end, catch, end   % keep the experiment in sync
        refreshBuildList();
    end

    % -------- Tab 2: Build, QC & vectors (build, inspect it, and read what it already holds) --------
    % ONE tab, not two. Building a TrackStruct and looking at what it holds are the same sitting, and
    % the vector/bleaching panel was a tab away from the build it describes. Each half keeps its own
    % layout — buildVectorsTab drops its whole grid into the row reserved for it below — so the merge
    % is a change of host, not a rewrite of either panel.
    function buildBuildTab(parent)
        % The build half carries a cell table, a filter row and three stacked plots in its left column
        % alone, so it needs roughly twice the height of the vector/bleaching half to stay readable.
        % 1.7 : 1, not 2.1 : 1. The quiver below keeps x and y at one scale, so its size is set by
        % the height of this half, and at 2.1 it was a 200 px square in a column three times as wide.
        g = uigridlayout(parent,[5 1],'RowHeight',{30,28,'1.7x','1x',44},'Padding',[10 10 10 10],'RowSpacing',6);
        % row 1 — build controls
        r1 = uigridlayout(g,[1 6],'ColumnWidth',{200,188,206,190,'1x',0},'Padding',[0 0 0 0],'ColumnSpacing',8);
        r1a = uigridlayout(r1,[1 2],'ColumnWidth',{72,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',6);
        uilabel(r1a,'Text','Time unit','HorizontalAlignment','right');
        ddTimeUnit = uidropdown(r1a,'Items',{'frame','seconds'},'Value','frame', ...
            'Tooltip','matrix(:,:,1) = integer FRAME (default; reproduces the legacy MSD lag-binning) or T = FRAME·dt.');
        r1b = uigridlayout(r1,[1 2],'ColumnWidth',{44,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',6);
        uilabel(r1b,'Text','Name','HorizontalAlignment','right');
        eTsName = uieditfield(r1b,'text','Value','TrackStruct', ...
            'Tooltip',['Name this build, e.g. Day1_WT. It is written to analysis/<name>.mat and becomes the ' ...
                       'ACTIVE TrackStruct — the Contact-sites/Refine/Sites/Dwell tabs and a separately launched ' ...
                       'Analyze tool all follow it. Several named builds can sit side by side in analysis/.'], ...
            'ValueChangedFcn',@(s,e) onTsName());
        uibutton(r1,'Text','▶ Build + QC','FontWeight','bold','BackgroundColor',[0.18 0.45 0.70], ...
            'FontColor','w','ButtonPushedFcn',@(s,e) onBuild(), ...
            'Tooltip','Import the curated tracks, compute MSD for every track (the slow step, once), write analysis/<name>.mat, and show the QC.');
        uibutton(r1,'Text','📂 Load TrackStruct…','ButtonPushedFcn',@(s,e) onLoadTracks(), ...
            'Tooltip','Load a built TrackStruct (the active one, or browse to any named build) and show the QC WITHOUT recomputing MSD.');
        lblBuild = uilabel(r1,'Text','Curate first (Import & Curate tab), then build + QC here — or Load an existing build.','FontColor',[0.45 0.45 0.45]);
        uilabel(r1,'Text','');
        % row 2 — QC controls
        % QC controls for the ROLLING DIFFUSION readout. The confinement / state-change criterion is
        % applied at build with the measured defaults (see spt_track_diffusion) and is deliberately NOT
        % exposed here: its six tuning controls overflowed this row — a uigridlayout squeezes every
        % child when there are more of them than declared columns, which is what squashed this strip.
        % To change the criterion, pass confMode/confFrac/minSeg/penalty to spt_track_diffusion.
        r2 = uigridlayout(g,[1 8],'ColumnWidth',{56,180,58,130,60,52,92,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',6);
        uilabel(r2,'Text','QC cell','HorizontalAlignment','right');
        ddQCcell = uidropdown(r2,'Tag','qcCell','Items',{'(build first)'},'ValueChangedFcn',@(s,e) onQCcell());
        uilabel(r2,'Text','D fit','HorizontalAlignment','right');
        ddFitMode = uidropdown(r2,'Items',{'Fixed %','Adaptive R²'},'ItemsData',{'fixed','adaptive'},'Value','fixed', ...
            'Tooltip',['How each track''s D = slope/4 fit window is chosen. Fixed %: the same % of lags for every track. ' ...
                       'Adaptive R²: per track, the LARGEST window (up to the % below) that still fits with R² ≥ 0.95 — ' ...
                       'so a linear track uses more lags, a confined/curved one uses fewer (some 10%, some 25%…).'], ...
            'ValueChangedFcn',@(s,e) onMsdFrac());
        uilabel(r2,'Text','fit %','HorizontalAlignment','right');
        eMsdFrac = uispinner(r2,'Limits',[5 100],'Value',25,'Step',5, ...
            'Tooltip','Fixed mode: % of lags fit. Adaptive mode: the MAXIMUM % of lags the adaptive fit may use.', ...
            'ValueChangedFcn',@(s,e) onMsdFrac());
        chkQcDiag = uicheckbox(r2,'Text','diagnostics','Value',false,'Tag','qcDiag', ...
            'ValueChangedFcn',@(s,e) onQcDiag(), ...
            'Tooltip',['Show the D & R² vs fit window sweep — whether this track''s D sits on a ' ...
                       'plateau or on a slope as the fit window grows. It is how you CHOOSE the fit %% ' ...
                       'and the mode beside it; once those are set it has little left to say, so it ' ...
                       'is folded away and the three panels above take its height.']);
        lblQCm = uilabel(r2,'Text','Build, then click a track in the tracks panel to inspect it (it plays here).','FontColor',[0.2 0.4 0.5]);
        % row 3 — main: [ left pooled | middle clickable tracks | right: embedded player + small MSD ]
        mn = uigridlayout(g,[1 3],'ColumnWidth',{'0.78x','1.15x','1.05x'},'Padding',[0 0 0 0],'ColumnSpacing',8);
        % Five rows, not six. The track-LENGTH histogram is gone (its space is the selection row
        % below), and so is the pooled stepwise-D histogram: that is the same measurement as the
        % stepwise D(t) already on the right, and one of the two had to go. What remains gets more
        % height each, which the column badly needed.
        % Row 2 holds the QC filter block: THREE rows of 22 px plus spacing, so 72 — it was 50 for
        % two, and a third added into 50 px squeezes all three to 14 and clips their text.
        lp = uigridlayout(mn,[5 1],'RowHeight',{92,97,'1x','1x','1x'},'Padding',[0 0 0 0],'RowSpacing',6);
        qcLeftCol = lp;
        % Calibration is PER CELL, and it lives here because this is the per-cell inventory of the
        % build. Each cell is stamped at import from its own file metadata where the acquisition chain
        % kept it, and from the Calibration panel otherwise; a * marks a value inherited from the panel
        % rather than measured from that cell. The last four columns are editable, so a cell recorded
        % on a different camera or at a different frame rate can be corrected without touching the
        % others — which is what makes a comparison spanning two acquisitions come out in real units.
        % Header: three fixed columns, then ONE PRESENCE COLUMN PER DECLARED CHANNEL, then the five
        % editable calibration columns. The channel block is generated in declaration order (so it
        % agrees with the picker's checkboxes), which is why onCalEdit must not use literal column
        % numbers — see buildChanKeys.
        buildChanKeys = cs_channel_keys(cs_channel_config(projectDir));
        chanHdr = cell(1,numel(buildChanKeys));
        for kH = 1:numel(buildChanKeys), chanHdr{kH} = cs_channel_fields(buildChanKeys{kH}).label; end
        tblBuild = uitable(lp, ...
            'ColumnName',[{'cell','tracks','med len'}, chanHdr, {'µm/px','FOV µm','dt s','prec nm','bin nm'}], ...
            'ColumnFormat',[repmat({'char'},1,3+numel(chanHdr)), repmat({'char'},1,5)], ...
            'ColumnWidth',[{'auto',52,64}, repmat({44},1,numel(chanHdr)), {60,58,60,58,54}], ...
            'ColumnEditable',[false false false, false(1,numel(chanHdr)), true true true true true], ...
            'CellEditCallback',@(s2,e2) onCalEdit(e2), ...
            'SelectionType','row', 'CellSelectionCallback',@(s2,e2) onQcRowPick(e2), ...
            'Tooltip',['Per-cell calibration — edit any of the last four for one cell without disturbing ' ...
                       'the rest. * = inherited from the Calibration panel above rather than read from ' ...
                       'that cell''s own file. dt comes from each cell''s tracks XML. ' ...
                       'prec nm is this cell''s localization precision (it sets D''s noise floor); ' ...
                       'bin nm is the DENSITY BIN, which sets the grid and so the physical size of ' ...
                       'object the detector looks for. Match bin nm across cells you want to compare, ' ...
                       'even when their precisions differ.']);
        % SELECT which tracks the pooled panels describe. Length and proximity to mito are the two
        % cuts that actually decide whether a track is worth keeping, and reading them off a
        % histogram then going elsewhere to act on them is the slow way round.
        % EXPLICIT Layout.Row on every child of lp. Auto-placement put this row fourth — under the
        % D distribution, overlapping its axis — even though it is created second, and a crushed
        % control row is the kind of thing only a render catches.
        % TWO rows. One row wanted 516 px of fixed-width controls in a column that is ~331 px wide,
        % so the last buttons were simply cut off the right edge — invisible rather than cramped.
        % Every child gets an explicit Layout, because auto-placement in a nested grid has already
        % surprised this file once.
        % TWO rows with INDEPENDENT columns. One row wanted 516 px of fixed-width controls in a
        % column that is ~331 px wide, so the last buttons were cut off the right edge — invisible
        % rather than merely cramped. A single 2x4 grid does not work either: one column cannot be
        % both a 50 px spinner and an 86 px button, so each row gets its own grid.
        qs  = uigridlayout(lp,[4 1],'RowHeight',{22,22,22,22},'Padding',[0 0 0 0],'RowSpacing',3);
        qsA = uigridlayout(qs,[1 4],'ColumnWidth',{36,50,'1x',58},'Padding',[0 0 0 0],'ColumnSpacing',4);
        qsD = uigridlayout(qs,[1 6],'ColumnWidth',{32,60,18,60,116,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',4);
        qsB = uigridlayout(qs,[1 5],'ColumnWidth',{'1x',84,68,72,58},'Padding',[0 0 0 0],'ColumnSpacing',4);
        qsA.Layout.Row = 1; qsD.Layout.Row = 2; qsB.Layout.Row = 3;
        % Row 4: the TRACKS themselves, one file per cell (the exports above write one D per track).
        qsE = uigridlayout(qs,[1 2],'ColumnWidth',{'1x',150},'Padding',[0 0 0 0],'ColumnSpacing',4);
        qsE.Layout.Row = 4;
        lblTrkExp = uilabel(qsE,'Text','tracks: one CSV per cell','FontSize',9,'FontColor',[0.45 0.45 0.5]);
        uibutton(qsE,'Text','⬇ Export tracks (per cell)','FontSize',9,'FontWeight','bold','Tag','qcExpTracks', ...
            'ButtonPushedFcn',@(~,~) onExportTracks(), ...
            'Tooltip',['Write <cell>_tracks.csv for EVERY cell in the build: one row per localization ' ...
                       '(track, track_id, frame, t_s, x_um, y_um, and the per-localization D, ' ...
                       'confinement, along-ER step, organelle distances and brightness where the build ' ...
                       'has them), plus tracks_summary.csv. Only the tracks the filters above select, ' ...
                       'and never the rejected ones: the same tracks Export ALL describes. Written to ' ...
                       'analysis/exports/tracks_<filters>/.']);
        lblLen = uilabel(qsA,'Text','len ≥','HorizontalAlignment','right');
        spnLenMin = uispinner(qsA,'Limits',[0 1e5],'Value',0,'Step',5,'FontSize',9, ...
            'Tooltip','Keep tracks with at least this many localizations. 0 keeps everything.', ...
            'ValueChangedFcn',@(~,~) redrawQcPooled());
        % Which channel the distance cut is against. A dropdown rather than a mito-only checkbox:
        % the rest of the pipeline is channel-generic, and a project with ER segmentation has the
        % same question to ask of it. Items are rebuilt per build from the channels that actually
        % carry data, so a project with no ER is never offered a filter that would select nothing.
        ddDistCh = uidropdown(qsA,'Items',{'any distance'},'ItemsData',{''},'Value','','FontSize',9, ...
            'Tooltip',['Which tracks to keep, by their distance to a channel. (median) keeps tracks ' ...
                       'whose MEDIAN signed distance is under the value on the right — more than ' ...
                       'half the track sits there, so one excursion neither includes nor excludes ' ...
                       'it: RESIDENTS. (closest) keeps any track whose nearest approach is under ' ...
                       'it: VISITORS too, which on a crowded cell is nearly everything. Distance ' ...
                       'is signed and negative is inside the mask, so 0 with (median) means "more ' ...
                       'than half the track is on the organelle".'], ...
            'ValueChangedFcn',@(~,~) redrawQcPooled());
        spnDistMax = uispinner(qsA,'Limits',[-5 5],'Value',0.2,'Step',0.05,'FontSize',9, ...
            'ValueDisplayFormat','%.2f µm','ValueChangedFcn',@(~,~) redrawQcPooled());
        lblQcSel = uilabel(qsB,'Text','','FontSize',9,'FontColor',[0.2 0.4 0.5]);
        bExpShown = uibutton(qsB,'Text','Export shown','FontSize',9, ...
            'Tooltip',['Write the per-track D of the tracks currently selected — the QC cell above, ' ...
                       'narrowed by the two filters on the left. Wide for a Prism Column table, and ' ...
                       'long with the identifiers plus the fit window each track used.'], ...
            'ButtonPushedFcn',@(~,~) onExportQcD(false));
        bQcRej = uibutton(qsB,'Text','✖ Reject','FontSize',9, ...
            'Tooltip',['Reject the track selected in the map — it is dropped from the pooled panels, ' ...
                       'the exports AND the Engagement ratio, and the decision is written to ' ...
                       'analysis/track_exclusions.csv so every tool honours it. Click again to ' ...
                       'restore. Rejecting does NOT rebuild: nothing else about the build changes.'], ...
            'ButtonPushedFcn',@(~,~) onQcReject());
        bExpAll = uibutton(qsB,'Text','Export ALL','FontSize',9,'FontWeight','bold', ...
            'Tooltip',['The same export over EVERY cell in the build, whichever one the QC dropdown ' ...
                       'is showing. The length and mito filters still apply — they are the point of ' ...
                       'the export — and the long file names the cell on every row, so 93 cells come ' ...
                       'out as one file you can pivot rather than 93 you have to concatenate.'], ...
            'ButtonPushedFcn',@(~,~) onExportQcD(true));
        ddExpFmt = uidropdown(qsB,'Tag','expFmt','Items',{'csv','xlsx','mat'},'Value','csv', ...
            'Tooltip',['What the two exports are written as. csv: two files, _wide (one D per line, ' ...
                       'straight into a Prism column) and _long (every value with the cell, track and ' ...
                       'fit window behind it). xlsx: one workbook with those as two sheets. mat: the ' ...
                       'selected TRACKS as a TrackStruct that Load TrackStruct… opens like a build ' ...
                       '(player, MSD, D, intensity), plus the same two tables and the settings.']);

        % Explicit columns within each row — auto-placement in a nested grid has surprised this
        % file before, and a control silently placed in the wrong cell reads as a layout bug.
        % ---- D cut: separate fast-moving molecules from slow ones -------------------------------
        % Per TRACK, at whichever fit the D-fit dropdown is set to — the same number the histogram
        % below plots and the exports write, so what you see selected is what comes out.
        lblDmin = uilabel(qsD,'Text','D ≥','HorizontalAlignment','right');
        spnDmin = uispinner(qsD,'Limits',[0 1e4],'Value',0,'Step',0.005,'FontSize',9, ...
            'ValueDisplayFormat','%.4g','ValueChangedFcn',@(~,~) redrawQcPooled(), ...
            'Tooltip',['Keep tracks whose diffusion coefficient is at least this (µm²/s). 0 is off. ' ...
                       'Raise it to isolate the FAST population — the right-hand tail of the ' ...
                       'histogram below, which the two cut lines mark once either bound is set.']);
        lblDmax = uilabel(qsD,'Text','≤','HorizontalAlignment','right');
        spnDmax = uispinner(qsD,'Limits',[0 1e4],'Value',1e4,'Step',0.005,'FontSize',9, ...
            'ValueDisplayFormat','%.4g','ValueChangedFcn',@(~,~) redrawQcPooled(), ...
            'Tooltip',['Keep tracks whose diffusion coefficient is at most this (µm²/s). The ' ...
                       'spinner''s own maximum means off. Lower it to isolate the SLOW population. ' ...
                       'A D at or below the localization-noise floor — sigma²/dt, from the Loc prec ' ...
                       'and dt in the header — is immobile within precision rather than slowly ' ...
                       'diffusing; the label to the right prints that floor for this build.']);
        uibutton(qsD,'Text','🖼 Figures…','Tag','qcExpFigs','FontSize',9, ...
            'ButtonPushedFcn',@(~,~) onExportFigs(), ...
            'Tooltip',['Write the panels as slide-ready images: the MSD fit, the track map, the ' ...
                       'same tracks translated to a common origin, and the CSD. Over whichever ' ...
                       'tracks the filters above have selected, so the figure and the numbers you ' ...
                       'exported describe the same set.']);
        lblDsel = uilabel(qsD,'Text','','FontSize',9,'FontColor',[0.45 0.45 0.5]);

        lblLen.Layout.Column = 1; spnLenMin.Layout.Column = 2;
        ddDistCh.Layout.Column = 3; spnDistMax.Layout.Column = 4;
        lblDmin.Layout.Column = 1; spnDmin.Layout.Column = 2;
        lblDmax.Layout.Column = 3; spnDmax.Layout.Column = 4; lblDsel.Layout.Column = 6;
        lblQcSel.Layout.Column = 1; bExpShown.Layout.Column = 2;
        bQcRej.Layout.Column = 3;   bExpAll.Layout.Column = 4;
        ddExpFmt.Layout.Column = 5;

        axDist  = uiaxes(lp); title(axDist,'ER / mito distance');
        axDdist = uiaxes(lp); title(axDdist,'D distribution');
        axCSD   = uiaxes(lp); title(axCSD,'CSD — cumulative displacement');    % every track faint, clicked one bold
        tblBuild.Layout.Row = 1; qs.Layout.Row = 2;
        axDist.Layout.Row   = 3; axDdist.Layout.Row = 4; axCSD.Layout.Row = 5;
        axCov  = uiaxes(mn); axCov.Toolbar.Visible='off'; title(axCov,'tracks (click one)'); axCov.ButtonDownFcn=@(s,e) onCovClick(e);
        % The player is the panel worth the height — it is the raw data with the track on it — so the
        % two per-track plots share ONE row beside each other instead of taking one each.
        rp = uigridlayout(mn,[3 1],'RowHeight',{'2.3x','1x','1x'},'Padding',[0 0 0 0],'RowSpacing',6);
        qcRightCol = rp;
        pc = uigridlayout(rp,[1 1],'Padding',[0 0 0 0]);   % embedded selected-track player
        if exist('spt_track_movie','file')==2
            playerCtl = spt_track_movie(pc);
            % The whole-cell panel follows playback, so both views of one cell show the same frame.
            if isstruct(playerCtl) && isfield(playerCtl,'setFrameFcn')
                try, playerCtl.setFrameFcn(@vecOrgFollow); catch, end
            end
        end
        % Order matters: the MSD fit and the fit-window sweep are two views of the SAME fit — the sweep
        % is where you see whether the 25% window sits on a plateau or on a slope — so they belong
        % adjacent. The stepwise D(t) is a different measurement entirely (a rolling estimate along
        % the track, not a fit), so it goes above rather than between them.
        mid = uigridlayout(rp,[1 2],'ColumnWidth',{'1x','1x'},'Padding',[0 0 0 0],'ColumnSpacing',6);
        mid.Layout.Row = 2;
        axDtrace = uiaxes(mid,'Tag','qcDtrace'); title(axDtrace,'stepwise D(t) (click a track)');   % per-loc D over time
        axMSD = uiaxes(mid,'Tag','qcMSD'); title(axMSD,'MSD + D fit');   % its title becomes the fit, so: a Tag
        axSweep = uiaxes(rp); title(axSweep,'D & R² vs fit window (click a track)');   % the fit-fraction sweep
        axSweep.Layout.Row = 3;
        % One policy for every plot in this tab: zoom and pan stay, the hover data tip goes. It is
        % the tip that arms a linger timer against a specific object, and every one of these axes is
        % cleared and rebuilt under the pointer.
        spt_axes_policy([axDist axDdist axCSD axMSD axDtrace axSweep]);
        spt_axes_policy(axCov);   % click-to-select a track coexists with zoom/pan
        onQcDiag();               % folded away unless asked for
        buildVectorsTab(g);       % row 4: the step vectors and the bleaching read-out, same tab
        txtBuild = uitextarea(g,'Editable','off','Value',{'Build log:'});
    end

    % ---- the ACTIVE TrackStruct -------------------------------------------------------------
    % A project may hold several named builds side by side in analysis/ (Day1_WT.mat, Day1_KO.mat…).
    % analysis/active_trackstruct.txt names the one in force, so a separately launched Analyze tool
    % (run_contactsites) opens the same build the Analysis tool last wrote or loaded. Absent pointer =
    % TrackStruct.mat, which is what every previous project already has.
    function n = activeTsName(anaDir)
        n = 'TrackStruct.mat';                       % default for a project with nothing built yet
        if nargin < 1 || isempty(anaDir), return; end
        try
            [~, nm] = cs_active_trackstruct(anaDir); % SINGLE definition, shared with the picker + lamp
            if ~isempty(nm), n = nm; end
        catch
        end
    end

    function setActiveTs(anaDir, name)
        tsName = name;
        if ~isempty(eTsName) && isgraphics(eTsName), [~,stem] = fileparts(name); eTsName.Value = stem; end
        if isempty(anaDir) || ~isfolder(anaDir), refreshBuildList(); return; end
        try
            fid = fopen(fullfile(anaDir,'active_trackstruct.txt'),'w');
            if fid > 0, fprintf(fid,'%s\n',name); fclose(fid); end
        catch
        end
        refreshBuildList();   % keep the top-bar selector showing which build is in force
    end

    function names = listBuilds(anaDir)
        % Every .mat in analysis/ that actually holds a 'Tracks' variable — i.e. every build this
        % project has, named or not. whos('-file') is ~1 ms, so this is cheap enough to refresh.
        names = {};
        if isempty(anaDir) || ~isfolder(anaDir), return; end
        skip = {'cs_calib.mat','CSW_final.mat','cs_window_dwell.mat','cs_footprints.mat','experiment_details.mat','experiment_manifest.mat'};
        d = dir(fullfile(anaDir,'*.mat'));
        for k = 1:numel(d)
            if any(strcmpi(d(k).name, skip)), continue; end
            % examples_*.mat IS a valid TrackStruct — the Engagement tab's subset of tracks that
            % touch the organelle — but it is not a BUILD. Offering it here would let it be made the
            % active build, and every downstream stage would then quietly analyse a subset. It stays
            % out of this list and remains reachable from Load TrackStruct…, whose own count does
            % include it, so the picker still opens.
            if strncmpi(d(k).name, 'examples_', 9), continue; end
            try
                w = whos('-file', fullfile(anaDir,d(k).name));
                if any(strcmp({w.name},'Tracks')), names{end+1} = d(k).name; end %#ok<AGROW>
            catch
            end
        end
    end

    function refreshBuildList()
        if isempty(ddBuild) || ~isgraphics(ddBuild), return; end
        anaDir = ''; if ~isempty(projectDir), anaDir = fullfile(projectDir,'analysis'); end
        names = listBuilds(anaDir);
        if isempty(names)
            ddBuild.Items = {'(no build yet)'}; ddBuild.ItemsData = {''}; ddBuild.Value = ''; return;
        end
        act = activeTsName(anaDir);
        lbl = names;
        for k = 1:numel(names)
            if strcmp(names{k}, act), lbl{k} = [names{k} '  ●']; end   % ● marks the one in force
        end
        ddBuild.Items = lbl; ddBuild.ItemsData = names;
        if any(strcmp(names, act)), ddBuild.Value = act; else, ddBuild.Value = names{1}; end
    end

    function onPickBuild()
        % Make the chosen build the active one and load it, so every downstream tab analyses it.
        if isempty(ddBuild) || ~isgraphics(ddBuild) || isempty(ddBuild.Value), return; end
        if isempty(projectDir), return; end
        anaDir = fullfile(projectDir,'analysis');
        want = ddBuild.Value;
        if strcmp(want, tsName) && ~isempty(buildTracks), return; end   % already on it
        setActiveTs(anaDir, want);
        buildTracks = [];                  % force a reload from the newly active file
        ctCache = []; ctCacheKey = '';
        resetDownstream();                 % sites/dwell/compare belong to the old build
        if ensureTracksLoaded() && ~isempty(buildTracks)
            if ~isempty(ddQCcell) && isgraphics(ddQCcell)
                ddQCcell.Items = [{'All (pooled)'}, cellfun(@char, {buildTracks.file}, 'uni', 0)];
                ddQCcell.Value = 'All (pooled)';
                try, drawQC('All (pooled)'); catch, end
            end
            logBuild(sprintf('Active build -> %s  (%d cell(s))', want, numel(buildTracks)));
        else
            logBuild(sprintf('Could not load %s', want));
        end
        refreshBuildList();
    end

    function v = activeTsNow(), v = tsName; end    % test hooks — see fig.UserData
    function v = refStateNow(), v = struct('foot',refFoot,'sel',refSelIdx,'dirty',refDirty); end
    function v = tracksNow(),   v = buildTracks; end

    function p = activeTsPath()                    % '' when no project is set
        p = ''; if isempty(projectDir), return; end
        a = fullfile(projectDir,'analysis');
        if isempty(tsName), tsName = activeTsName(a); end
        p = fullfile(a, tsName);
    end

    function onTsName()
        v = strtrim(eTsName.Value);
        if isempty(v), v = 'TrackStruct'; eTsName.Value = v; end
        [~,stem,ext] = fileparts(v); if ~strcmpi(ext,'.mat'), ext = '.mat'; end
        tsName = [stem ext];
    end

    function ok = ensureTracksLoaded()             % use the in-session build, else load the ACTIVE build
        ok = ~isempty(buildTracks); if ok, return; end
        if isempty(projectDir), return; end
        if isempty(tsName), tsName = activeTsName(fullfile(projectDir,'analysis')); end
        f = activeTsPath();
        if isfile(f)
            try, L = load(f); if isfield(L,'Tracks') && ~isempty(L.Tracks), buildTracks = L.Tracks; ctCache = []; ctCacheKey = ''; ok = true; end, catch, end
            if ok, try, vecFillCells(); catch, end, end
        end
    end

    function T = ctTracks()
        % The track set every CONTACT-SITE density is built from: the build (tracks that passed
        % filtering and curation) with the tracks rejected by hand on the QC tab BLANKED — positions
        % NaN, columns kept. Blanked, not removed, because the mapper, the Sites tab and dwell key on
        % track column numbers, and removing a track renumbers every one after it.
        %
        % Cached on the build size and the exclusions file's stamp, so rejecting a track on the QC tab
        % takes it out of the next Refine draw without a reload. resetDownstream drops the cache when
        % a different build is loaded.
        T = buildTracks;
        if isempty(T) || isempty(projectDir), return; end
        key = sprintf('%d|%s', numel(T), cs_track_exclusions('stamp', projectDir));
        if ~isempty(ctCache) && strcmp(key, ctCacheKey), T = ctCache; return; end
        ex = []; try, ex = cs_track_exclusions('load', projectDir); catch, end
        T = cs_track_exclusions('blank', ex, T);
        ctCache = T; ctCacheKey = key;
    end

    function [X,Y,MD,ED] = densCoords(sel, src)
        % Localization coordinates (µm) for the selected cell(s) + source, with MITODIST/ERDIST kept
        % aligned 1:1 with X/Y (NaN where a distance column is absent).
        X=[]; Y=[]; MD=[]; ED=[];
        if isempty(buildTracks), return; end
        if strcmp(sel,'All (pooled)'), ks = 1:numel(buildTracks);
        else, ks = find(strcmp({buildTracks.file}, sel)); end
        useTracked = strcmp(src,'Tracked spots only');
        for k = ks(:)'
            T = buildTracks(k);
            haveCloud = isstruct(T.allSpots) && ~isempty(fieldnames(T.allSpots)) && ...
                isfield(T.allSpots,'X') && ~isempty(T.allSpots.X);
            if ~useTracked && haveCloud
                x = T.allSpots.X(:); y = T.allSpots.Y(:);
                md = cs_channel_dist(T,'mito','cloud');
                ed = cs_channel_dist(T,'er','cloud');
            else
                M = T.matrix; if size(M,3) < 3, continue; end
                x = reshape(M(:,:,2),[],1); y = reshape(M(:,:,3),[],1);
                md = cs_channel_dist(T,'mito','tracked');
                ed = cs_channel_dist(T,'er','tracked');
            end
            keep = isfinite(x) & isfinite(y);
            X=[X; x(keep)]; Y=[Y; y(keep)]; MD=[MD; md(keep)]; ED=[ED; ed(keep)]; %#ok<AGROW>
        end
    end

    function s = occupancyFor(base)
        % whole-movie ER/mito occupancy (fraction of frames inside the organelle) for a cell, cached.
        % Used by ensureMips to write the ER support MIP for the ER-Monte-Carlo null. Only the occupancy
        % arrays are cached (seg_occupancy is the expensive part).
        b = char(base);
        for i = 1:numel(densCache), if strcmp(densCache(i).base, b), s = densCache(i).occ; return; end, end
        s = struct('mito',[],'er',[]);
        ov = resolveOverlay(b);
        if ~isempty(ov.mito) && isfile(ov.mito), s.mito = seg_occupancy(ov.mito); end
        if ~isempty(ov.er)   && isfile(ov.er),   s.er   = seg_occupancy(ov.er);   end
        densCache(end+1) = struct('base', b, 'occ', s);
    end

    function saveDensityFiles(k, src, anaDir, wantExtraDens)
        if nargin < 4, wantExtraDens = true; end
        % Reproduce the advisor's density save EXACTLY (DensityVisualization + LocDensityFigIntUse) so the
        % files are a drop-in for the ContactSites pipeline. Same nm grid, σ=2 smooth, transpose:
        %   Densities/<base>_rho.tif  = full-range turbo RGB (DensityVisualization) — read by ContactSiteMapper
        %                               and cs_identify; its row count sets SF = SnapFOV_um/size(imG,1).
        %   Density_<base>.tif        = uint16(30·smoothed counts) in analysis/ root — read by cs_identify
        %                               (peaks recovered with DENS_GAIN = 30).
        %   Density_<base>.mat        = imG (same array) in analysis/ root — paper-faithful QC artifact.
        % Source: 'Tracked spots only' reproduces the paper's tracked-matrix input; 'All detections (cloud)'
        % uses the full localization cloud instead.
        base = char(buildTracks(k).file);
        % The tracked localizations of the FILTERED set (ctTracks), not the detection cloud, unless a
        % caller explicitly asks for the cloud. The picker and the Refine tab never draw the cloud,
        % so a density file built from it would not be the density the sites were picked on.
        if strcmp(src,'All detections (cloud)')
            [X,Y] = densCoords(base, src);
        else
            Tc = ctTracks(); X = Tc(k).matrix(:,:,2); Y = Tc(k).matrix(:,:,3);
        end
        sm = cs_advisor_density(X, Y, trackFov(k), trackBin(k));   % the advisor's grid, exactly
        % Densities/<base>_rho.tif — full-range turbo RGB (DensityVisualization.m)
        densDir = fullfile(anaDir,'Densities'); if ~isfolder(densDir), mkdir(densDir); end
        lo = min(sm,[],'all'); hi = max(sm,[],'all'); if ~(hi>lo), hi = lo + 1; end
        rgb = ind2rgb(uint8(round(255*(sm-lo)/(hi-lo))), turbo(256));
        imwrite(rgb, fullfile(densDir, [base '_rho.tif']));
        % Density_<base>.mat/.tif — imG = 30·smoothed counts (LocDensityFigIntUse.m). NOTHING IN THIS
        % PIPELINE READS THESE: they are a drop-in for the advisor's external ContactSites code, and
        % grep finds no reader (there is no cs_identify here). They were nonetheless written for
        % every cell on first open, which is 186 unread files on a 93-cell plate. They are now
        % written only when the checkbox actually asks for them, and into analysis/density/.
        if ~wantExtraDens, return; end
        imG = 30*sm; %#ok<NASGU>
        dOut = cs_ana_path(anaDir, 'density');
        save(fullfile(dOut, ['Density_' base '.mat']), 'imG');
        try,   ChrisPrograms.saveastiff(uint16(30*sm), fullfile(dOut, ['Density_' base '.tif']));
        catch, imwrite(uint16(30*sm), fullfile(dOut, ['Density_' base '.tif'])); end
    end

    % ========== The lower half of that tab · Vectors & bleaching (what the build already holds) ==========
    % Two things every build carries that nothing else reads: the per-step VECTORS, and the
    % per-localization INTENSITY. The vectors drawn as arrows are the view the VAPB figures used per
    % contact site (one quiver per track); the intensities, fitted for bleaching steps, say how many
    % fluorophores a spot held and what the background under it was.
    function buildVectorsTab(parent)
        % THREE columns: the list, the step vectors framed on what it picked, and that track's
        % intensity trace with its steps. The vectors need a panel of their own because their scale
        % is the track's, not the cell's — on the whole-cell map above, a true-length arrow is two
        % pixels — and the intensity trace needs the width to show a step.
        %
        % EACH PANEL CARRIES ITS OWN CONTROLS, in a row above it, rather than one strip across the
        % half. That strip had SEVEN children in six columns; uigridlayout gave the seventh a row of
        % its own and split the strip's height between two rows, which is what squashed "colour by"
        % and "arrow ×". And no padding here: the tab's grid already pads, and padding twice took 20
        % px of height from a quiver whose size its height sets.
        mn = uigridlayout(parent,[1 3],'ColumnWidth',{178,'1x','1.35x'},'Padding',[0 0 0 0],'ColumnSpacing',8);
        % No cell selector here: the QC cell above IS the selection, and two dropdowns for one thing
        % could disagree. Picking a cell up there fills this list; so does clicking a track in the
        % panel, which can come from any cell when that view is pooled.
        lc = uigridlayout(mn,[4 1],'RowHeight',{18,'1x',22,44},'Padding',[0 0 0 0],'RowSpacing',4);
        uilabel(lc,'Text','tracks','FontWeight','bold');
        lstVecTracks = uilistbox(lc,'Tag','vecTracks','Items',{'—'},'Multiselect','on','ValueChangedFcn',@(s,e) drawVectors());
        chkVecAll = uicheckbox(lc,'Text','all tracks of the cell','Value',false,'ValueChangedFcn',@(s,e) drawVectors(), ...
            'Tooltip','Draw every track at once: a flow map for the cell. Pick a few tracks to read one.');
        lblVec = uilabel(lc,'Text','Build or load above, then pick tracks.','FontColor',[0.2 0.4 0.5], ...
            'FontSize',10,'WordWrap','on','VerticalAlignment','top');

        vc = uigridlayout(mn,[2 1],'RowHeight',{24,'1x'},'Padding',[0 0 0 0],'RowSpacing',4);
        vr = uigridlayout(vc,[1 6],'ColumnWidth',{56,74,46,62,84,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',6);
        uilabel(vr,'Text','colour by','HorizontalAlignment','right');
        ddVecColor = uidropdown(vr,'Items',{'track','speed'},'Value','track','ValueChangedFcn',@(s,e) drawVectors(), ...
            'Tooltip',['track: one colour per trajectory, as the VAPB figures drew them. speed: the arrows ' ...
                       'are grouped into five speed classes and coloured, so one track''s fast and slow ' ...
                       'stretches separate.']);
        uilabel(vr,'Text','arrow ×','HorizontalAlignment','right');
        eVecScale = uispinner(vr,'Limits',[0.1 20],'Value',1,'Step',0.5,'ValueChangedFcn',@(s,e) drawVectors(), ...
            'Tooltip',['Arrow length multiplier. 1 = true length in µm, which is what makes two tracks ' ...
                       'comparable; MATLAB''s own quiver autoscaling (each track scaled by its own ' ...
                       'longest arrow) is deliberately off.']);
        chkVecLines = uicheckbox(vr,'Text','track lines','Value',true,'ValueChangedFcn',@(s,e) drawVectors());
        chkVecOrg = uicheckbox(vr,'Text','ER / mito','Value',true,'Tag','vecOrg','ValueChangedFcn',@(s,e) drawVectors(), ...
            'Tooltip',['Draw this cell''s ER and mitochondria under the tracks in the panel above, when the ' ...
                       'project has segmentations for it (green = ER, magenta = mito, first page). The ' ...
                       'distances in the table come from Tool 1''s own measurement, not from this drawing.']);
        axVec = uiaxes(vc,'Tag','vecAxes'); title(axVec,'step vectors');
        axVec.Toolbar.Visible='off'; spt_axes_policy(axVec);

        % The intensity is MEASURED here, from the movie, with these radii — see trackIntensity.
        ic = uigridlayout(mn,[2 1],'RowHeight',{24,'1x'},'Padding',[0 0 0 0],'RowSpacing',4);
        ir = uigridlayout(ic,[1 8],'ColumnWidth',{64,56,30,56,10,56,128,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',5);
        uilabel(ir,'Text','spot r (px)','HorizontalAlignment','right');
        spnSpotR = uispinner(ir,'Limits',[1 10],'Value',3,'Step',0.5,'Tag','intSpotR', ...
            'ValueChangedFcn',@(s,e) onIntRadii(), ...
            'Tooltip',['Radius of the disk summed around each localization, in camera pixels. 3 px holds ' ...
                       '~96% of a 250 nm spot on a 0.1 µm pixel; smaller loses signal, larger adds noise.']);
        uilabel(ir,'Text','ring','HorizontalAlignment','right');
        spnRingIn = uispinner(ir,'Limits',[1 30],'Value',5,'Step',0.5,'Tag','intRingIn', ...
            'ValueChangedFcn',@(s,e) onIntRadii(), ...
            'Tooltip',['Inner radius of the background ring, px. Far enough out that the spot''s own ' ...
                       'light has faded, close enough to see the same background the spot sits on.']);
        uilabel(ir,'Text','–','HorizontalAlignment','center');
        spnRingOut = uispinner(ir,'Limits',[2 40],'Value',8,'Step',0.5,'Tag','intRingOut', ...
            'ValueChangedFcn',@(s,e) onIntRadii(), 'Tooltip','Outer radius of the background ring, px.');
        chkMaskOth = uicheckbox(ir,'Text','mask other spots','Value',true,'Tag','intMask', ...
            'ValueChangedFcn',@(s,e) onIntRadii(), ...
            'Tooltip',['Remove every OTHER detection of that frame from the ring (spot r + 1 px around each), ' ...
                       'tracked or not, before its median is taken. A neighbour in the ring raises the ' ...
                       'background and the spot then seems to dim while it is near. Localizations with ' ...
                       'a neighbour close enough to put light in the disk itself are drawn as orange rings.']);
        uilabel(ir,'Text','');
        axTrkInt = uiaxes(ic,'Tag','trkIntAxes'); title(axTrkInt,'intensity of the selected track');
        axTrkInt.Toolbar.Visible='off'; spt_axes_policy(axTrkInt);
        % No per-cell bleaching run here any more. Stoichiometry is a per-molecule question and the
        % answer is in the trace beside this list; a histogram of every track in the cell was a
        % different question nobody was asking at this point. The driver (spt_bleaching) is
        % untouched for anything that wants the pooled form.
        axBleachK = []; axBleachDecay = []; lblBleach = [];
    end

    function vecFillCells()
        % A build was loaded: start the lower half on its first cell. There is no dropdown of its own
        % any more — the QC cell above names the cell, and this is just the starting point.
        if isempty(buildTracks), vecCellIdx = []; return; end
        vecSelectCell(1);
    end

    function vecSelectCell(ci)
        if nargin >= 1 && ~isempty(ci), vecCellIdx = ci; end
        if isempty(vecCellIdx), vecCellIdx = 1; end
        if ~fillVecList(vecCellIdx), return; end
        syncQcCell(vecCellIdx);          % the big panel shows the cell the list is picking from
        drawVectors();
    end

    function syncQcCell(ci)
        % Point the QC panel at this cell. Without it the two halves could be showing different
        % cells — the panel one plate's 17 tracks, the list another's — and a track picked below
        % would be drawn into a map it does not belong to, which looks like nothing happening.
        if isempty(ddQCcell) || ~isgraphics(ddQCcell) || isempty(buildTracks), return; end
        if ci < 1 || ci > numel(buildTracks), return; end
        nm = char(buildTracks(ci).file);
        if any(strcmp(ddQCcell.Items, nm)) && ~strcmp(char(ddQCcell.Value), nm)
            ddQCcell.Value = nm;
            drawQC(nm);
        end
    end

    function ok = fillVecList(ci)
        % Fill the track list for one cell. PURE: it touches the list and nothing else, because both
        % the cell dropdown and a click in the panel above land here, and a redraw from inside would
        % put the two of them in a loop.
        ok = false;
        T = buildTracks;
        if isempty(T) || ci < 1 || ci > numel(T) || isempty(lstVecTracks) || ~isgraphics(lstVecTracks), return; end
        t = T(ci);
        n = size(t.matrix, 2);
        ids = trackIdsOf(t);
        % The label is the track's OWN number, from trackIDs — what the exports, the CSVs and the
        % contact-site tables call it. The column it happens to sit in is an implementation detail,
        % and on a build that has been sliced the two are not the same number.
        lstVecTracks.Items = arrayfun(@(j) sprintf('track %d · %d locs', ids(j), t.lengths(j)), (1:n)', 'uni', 0);
        lstVecTracks.ItemsData = 1:n;
        if n > 0, lstVecTracks.Value = 1:min(5, n); end
        ok = true;
    end

    function drawVectors()
        % The picked tracks are shown where the cell is: in the big panel above. This adds them to
        % whatever drew it last (all tracks faint, or the QC selection), puts the organelle masks
        % under it, and fills the per-track intensity plot beside the list.
        T = buildTracks;
        ci = vecCellIdx;
        if isempty(T) || isempty(ci) || ci < 1 || ci > numel(T), return; end
        t = T(ci);
        cols = vecCols();
        decorateMainPanel();
        drawQuiver(ci, cols);
        drawTrackIntensity(ci, cols);
        % The MSD / stepwise D / player follow the same pick. The flag stops the return leg: without
        % it the QC selection syncs back into the list and narrows a multi-track pick to its first.
        vecSyncing = true;
        try, selectQcTrack(ci, cols); catch, end
        vecSyncing = false;
        if isempty(cols)
            lblVec.Text = 'Pick one or more tracks.'; return;
        end
        st = t.steps(:, cols); st = st(isfinite(st));
        lblVec.Text = sprintf('%d of %d tracks · arrows ×%.1f true length · median step %.0f nm', ...
            numel(cols), size(t.matrix,2), eVecScale.Value, 1000*median(st));
    end

    function cols = vecCols()
        % Which tracks the lower half is showing: the list selection, or every track of the cell.
        cols = [];
        if isempty(lstVecTracks) || ~isgraphics(lstVecTracks), return; end
        cols = lstVecTracks.Value; if ~isnumeric(cols), cols = []; end
        if ~isempty(chkVecAll) && isgraphics(chkVecAll) && chkVecAll.Value && ~isempty(buildTracks) ...
                && ~isempty(vecCellIdx) && vecCellIdx >= 1 && vecCellIdx <= numel(buildTracks)
            cols = 1:size(buildTracks(vecCellIdx).matrix, 2);
        end
    end

    function decorateMainPanel()
        % Everything that belongs ON the tracks panel rather than instead of it: the organelle masks
        % underneath, and the picked tracks' own step vectors on top. Called after anything redraws
        % the panel, so a click, a filter move and a list pick all end up showing the same thing.
        if isempty(axCov) || ~isgraphics(axCov), return; end
        ci = vecCellIdx;
        if isempty(buildTracks) || isempty(ci) || ci < 1 || ci > numel(buildTracks), return; end
        if ~isempty(qcHiVec), for h = qcHiVec(:)', if isgraphics(h), delete(h); end, end, end
        qcHiVec = gobjects(0);
        hold(axCov,'on');
        if isempty(chkVecOrg) || ~isgraphics(chkVecOrg) || chkVecOrg.Value
            M = orgMasksFor(ci, vecOrgPage(ci));
            vecOrgM = M;                                 % kept so playback can retint without rebuilding
            for q = 1:numel(M)
                h = image(axCov,'XData',M(q).xd,'YData',M(q).yd,'CData',M(q).rgb, ...
                          'AlphaData',M(q).alpha,'HitTest','off');
                uistack(h,'bottom');                     % under the tracks, not over them
                qcHiVec(end+1) = h; %#ok<AGROW>
            end
        end
        hold(axCov,'off');
        % The ARROWS are not drawn here. At true length a 60 nm step on a 24 µm field is two screen
        % pixels: on the whole-cell map they are invisible, which is why they have a panel of their
        % own below, framed on the tracks you picked. What marks the pick here is the highlight.
    end

    function vecOrgFollow(frame)
        % Follow the player: set the AlphaData of the masks already on the whole-cell panel to this
        % frame's segmentation. Deliberately NOT a redraw — the colour planes are constant, only the
        % mask changes, so this reads one TIFF page per channel and writes one property. Rebuilding
        % the images here would allocate two 256x256x3 doubles on every timer tick.
        if isempty(vecOrgM) || isempty(qcHiVec), return; end
        if numel(qcHiVec) ~= numel(vecOrgM), return; end       % panel rebuilt under us; wait for the next draw
        pg = maskPageOf(round(frame));      % frame is 1-based here
        for q = 1:numel(vecOrgM)
            h = qcHiVec(q);
            if ~isgraphics(h) || isempty(vecOrgM(q).path), continue; end
            try
                im = imread(vecOrgM(q).path, pg);
                if size(im,3) == 3, im = rgb2gray(im); end
                if ~isequal(size(im), size(vecOrgM(q).alpha)), continue; end
                set(h, 'AlphaData', double(im == vecOrgM(q).fg)*0.30);
            catch
            end
        end
    end

    function pg = vecOrgPage(ci)
        % Which mask page this panel should show: the SELECTED track's first frame, so the whole-cell
        % view and the player beside it describe the same moment. Page 1 when nothing in this cell is
        % selected — there is no frame to follow, and frame 1 is the honest default.
        pg = 1;
        if isempty(qcSelIdx) || qcSelIdx < 1 || qcSelIdx > numel(qcTracks), return; end
        s2 = qcTracks{qcSelIdx};
        if ~isfield(s2,'cellIdx') || s2.cellIdx ~= ci, return; end   % selection is on another cell
        f = s2.F(isfinite(s2.F));
        if isempty(f), return; end
        f = min(f);
        if secsMode()
            dtk = trackDt(ci); if dtk > 0, f = f/dtk; end
        end
        pg = maskPageOf(round(f) + 1);      % 0-based frame -> 1-based frame -> its mask page
    end

    function v = vecCellNow(), v = vecCellIdx; end    % which cell the lower half is on (nested: reads it live)

    function id = trackIdFor(x)
        % The build's own number for a QC record's track — the same one the list and the panels show.
        id = x.col;
        if x.cellIdx >= 1 && x.cellIdx <= numel(buildTracks)
            v = trackIdsOf(buildTracks(x.cellIdx));
            if x.col <= numel(v), id = v(x.col); end
        end
    end

    function ids = trackIdsOf(t)
        % What the build calls each track: TrackMate's TRACK_ID, carried per column by the importer
        % and sliced with everything else, so it still means something outside this tab — the column
        % does not. The importer writes NaN where the XML omits the attribute, and a build made
        % before the field has none at all, so both fall back to the column rather than print
        % "track NaN".
        n = 0; if isfield(t,'matrix') && ~isempty(t.matrix), n = size(t.matrix,2); end
        ids = 1:n;
        if isfield(t,'trackIDs') && numel(t.trackIDs) == n
            v = double(t.trackIDs(:))';
            bad = ~isfinite(v);
            v(bad) = ids(bad);
            ids = v;
        end
    end

    function drawQuiver(ci, cols)
        % The step vectors for the picked tracks, framed on THEM — the view the VAPB figures used
        % per contact site. Its own panel because the scale that makes an arrow readable is the
        % track's, not the cell's.
        if isempty(axVec) || ~isgraphics(axVec), return; end
        cla(axVec);
        if isempty(buildTracks) || ci < 1 || ci > numel(buildTracks), return; end
        if isempty(cols), title(axVec,'step vectors — pick a track'); return; end
        t = buildTracks(ci);
        o = struct('colorBy', ddVecColor.Value, 'scale', eVecScale.Value, ...
                   'tracks', chkVecLines.Value, 'nBins', 5);
        try, spt_quiver_tracks(axVec, t, cols, o);
        catch ME, title(axVec, ['could not draw: ' ME.message]); return; end
        xlabel(axVec,'x (µm)'); ylabel(axVec,'y (µm)');
        st = t.steps(:, cols); st = st(isfinite(st));
        title(axVec, sprintf('step vectors · %d track(s) · median step %.0f nm/frame', ...
            numel(cols), 1000*median(st)), 'FontSize', 9);
        spt_axes_policy(axVec);
    end

    function qcSelectCol(col)
        % Select the track in COLUMN col of the cell the lower half is showing — the same thing a
        % click in the tracks panel does, without a click.
        if isempty(qcTracks), return; end
        ci = vecCellIdx;
        for q = 1:numel(qcTracks)
            t = qcTracks{q};
            if isfield(t,'col') && t.col == col && (isempty(ci) || ~isfield(t,'cellIdx') || t.cellIdx == ci)
                drawSelected(q); return;
            end
        end
    end

    function qcSelectCellCol(ci, col)
        % The same click, but on a named cell — what a click lands on when the QC view is pooled.
        for q = 1:numel(qcTracks)
            t = qcTracks{q};
            if isfield(t,'cellIdx') && isfield(t,'col') && t.cellIdx == ci && t.col == col
                drawSelected(q); return;
            end
        end
    end

    function selectQcTrack(ci, cols)
        % Point the QC detail panels at the first picked track. They are built per QC cell, so this
        % only fires when that cell is the one the list is showing — otherwise the panels would
        % describe a different cell's track under this cell's name.
        if isempty(cols) || isempty(qcTracks), return; end
        want = cols(1);
        for q = 1:numel(qcTracks)
            t = qcTracks{q};
            if isfield(t,'cellIdx') && isfield(t,'col') && t.cellIdx == ci && t.col == want
                if q ~= qcSelIdx, drawSelected(q); end
                return;
            end
        end
    end

    function syncVecList(s)
        % A track clicked in the panel is the same track the list names. Point the list at it (and at
        % its cell) without recursing back into the click handler.
        if vecSyncing, return; end          % the list started this; it does not need telling
        if isempty(lstVecTracks) || ~isgraphics(lstVecTracks) || ~isstruct(s), return; end
        if ~isfield(s,'cellIdx') || ~isfield(s,'col'), return; end
        if ~isequal(vecCellIdx, s.cellIdx)
            % A click from the pooled view can land on any cell's track; the list follows it there.
            vecCellIdx = s.cellIdx;
            if ~fillVecList(vecCellIdx), return; end
        end
        if ~isempty(lstVecTracks.ItemsData) && any(lstVecTracks.ItemsData == s.col)
            lstVecTracks.Value = s.col;
            if ~isempty(chkVecAll) && isgraphics(chkVecAll), chkVecAll.Value = false; end
            drawTrackIntensity(s.cellIdx, s.col);
            decorateMainPanel();
        end
    end

    function drawTrackIntensity(ci, cols)
        % ONE track's intensity trace with the steps fitted to it. Bleaching is a per-molecule
        % measurement — how many fluorophores were in this spot — and a histogram over the cell
        % cannot answer that for the track in front of you. The steps are spt_pbsa_steps
        % (Kalafut-Visscher + SIC), the same fit dcSPT's pair panel runs as dc_pbsa_steps.
        if isempty(axTrkInt) || ~isgraphics(axTrkInt), return; end
        cla(axTrkInt); axTrkInt.Visible = 'on';
        if isempty(buildTracks) || ci < 1 || ci > numel(buildTracks), return; end
        t = buildTracks(ci);
        if isempty(cols), title(axTrkInt,'intensity of the selected track — pick one'); return; end
        j = cols(1);                                     % the first pick: one trace is the point
        ids = trackIdsOf(t); tid = ids(min(j, numel(ids)));   % name it as the build does
        [fr, y, how, M] = trackIntensity(ci, j);
        if nnz(isfinite(y)) < 4
            title(axTrkInt, sprintf('track %d · %s · too few points to fit (%d)', tid, how, nnz(isfinite(y))));
            return;
        end
        hold(axTrkInt,'on');
        plot(axTrkInt, fr, y, '-', 'Color',[0.55 0.60 0.70], 'LineWidth',0.8);
        plot(axTrkInt, fr, y, '.', 'Color',[0.35 0.42 0.62], 'MarkerSize',6);
        if ~isempty(M) && any(M.crowded)
            % a neighbour close enough to put light in the disk: no ring can take that out again
            plot(axTrkInt, fr(M.crowded), y(M.crowded), 'o', 'Color',[0.93 0.55 0.10], 'MarkerSize',5);
        end
        yline(axTrkInt, 0, ':', 'Color',[0.6 0.6 0.6]);
        txt = sprintf('track %d · %s', tid, how);
        try
            R = spt_pbsa_steps(y);
            if isfield(R,'fit') && ~isempty(R.fit)
                plot(axTrkInt, fr, R.fit, '-', 'Color',[0.85 0.25 0.20], 'LineWidth',1.6);
            end
            nS = 0; if isfield(R,'k'), nS = R.k; end
            hStep = NaN; if isfield(R,'heights') && ~isempty(R.heights), hStep = median(abs(R.heights)); end
            last = NaN; if isfield(R,'levels') && ~isempty(R.levels), last = R.levels(end); end
            up = false; if isfield(R,'heights') && ~isempty(R.heights), up = any(R.heights > 0); end
            % "final" is the last fitted level. Background-subtracted it should be ~0 once every
            % fluorophore has gone; well above 0 means the track ended before the spot bleached.
            bgTxt = '';
            if ~isempty(M), bgTxt = sprintf(' · bg %.0f/px', median(M.bg, 'omitnan')); end
            nCr = 0; if ~isempty(M), nCr = nnz(M.crowded); end
            crTxt = ''; if nCr > 0, crTxt = sprintf(' · %d crowded', nCr); end
            txt = sprintf('track %d · %d step(s)%s · step %.0f · final %.0f%s%s', tid, nS, ...
                tern(up, ' · MIXED (a rise: blinking or a crossing)', ''), hStep, last, bgTxt, crTxt);
            subtitle(axTrkInt, how, 'FontSize', 8, 'Color', [0.35 0.35 0.4]);
        catch ME
            txt = sprintf('track %d · could not fit: %s', tid, ME.message);
        end
        hold(axTrkInt,'off');
        xlabel(axTrkInt,'frame');
        ylabel(axTrkInt, tern(isempty(M), 'disk sum (counts)', 'integrated intensity (counts)'));
        if numel(cols) > 1, txt = sprintf('%s   (first of %d picked)', txt, numel(cols)); end
        title(axTrkInt, txt, 'FontSize', 10);
    end

    function [fr, y, how, M] = trackIntensity(ci, j)
        % The trace that is plotted and fitted: MEASURED FROM THE MOVIE with the radii above the plot
        % — the disk sum around each localization less the median of a ring around it, every other
        % detection of that frame masked out of the ring (spt_spot_intensity).
        %
        % Not what the build stores. Tool 1 keeps MEAN, MAX and TOTAL per spot, all on the raw frame
        % with no background taken off. This plot used to draw MAX — one pixel, whose drop at a
        % bleach depends on where the centre fell within it — and TOTAL carries the background of
        % every pixel in its disk, so a background that drifts reads as bleaching. When the movie
        % cannot be found, TOTAL is what there is, and the subtitle says so.
        t = buildTracks(ci);
        fr = t.matrix(:, j, 1); X = t.matrix(:, j, 2); Y = t.matrix(:, j, 3);
        ok = isfinite(fr) & isfinite(X) & isfinite(Y);
        fr = fr(ok); X = X(ok); Y = Y(ok);
        o = intOpts(); M = [];
        if isempty(intCache), intCache = containers.Map('KeyType','char','ValueType','any'); end
        key = sprintf('%d|%d|%g|%g|%g|%d', ci, j, o.rSpot, o.rIn, o.rOut, o.mask);
        if isKey(intCache, key)
            c = intCache(key); y = c.y; how = c.how; M = c.M; return;
        end
        sp = ''; try, sp = matchedPaths(char(t.file)); catch, end
        if ~isempty(sp) && isfile(sp)
            pxc = trackPx(ci); dt = trackDt(ci);
            f0 = fr; if secsMode(), f0 = fr/dt; end
            page = round(f0) + 1;                 % Tool 1 detected every page: frame f is page f+1
            M = spt_spot_intensity(intReader(sp), page, [X/pxc + 1, Y/pxc + 1], othersOf(ci), o);
            y = M.integrated;
            how = sprintf('integrated − ring %g–%g px median%s, spot r %g px', o.rIn, o.rOut, ...
                tern(o.mask, ' (other spots masked)', ''), o.rSpot);
            if any(~M.read)
                % frames the movie does not have: a different or trimmed movie, which is worth saying
                how = sprintf('%s · %d of %d frames NOT IN THE MOVIE', how, nnz(~M.read), numel(M.read));
            end
        elseif isfield(t,'intens') && size(t.intens,3) >= 3
            y = t.intens(:, j, 3); y = y(ok);
            how = 'stored disk sum, NO background subtracted — the movie was not found';
        else
            y = nan(size(fr)); how = 'no intensity in this build and no movie';
        end
        intCache(key) = struct('y',y,'how',how,'M',M);
    end

    function P = othersOf(ci)
        % Every detection of the cell as [page x y] in movie pixels, for masking the ring. From the
        % build's allSpots — untracked detections included, since a neighbour does not have to have
        % been tracked to be bright — or, for a build without them, every tracked localization.
        if isempty(intCache), intCache = containers.Map('KeyType','char','ValueType','any'); end
        key = sprintf('others|%d', ci);
        if isKey(intCache, key), P = intCache(key); return; end
        t = buildTracks(ci); pxc = trackPx(ci); dt = trackDt(ci);
        F = []; X = []; Y = [];
        if isfield(t,'allSpots') && isstruct(t.allSpots) && isfield(t.allSpots,'FRAME') && ~isempty(t.allSpots.FRAME)
            F = double(t.allSpots.FRAME(:)); X = double(t.allSpots.X(:)); Y = double(t.allSpots.Y(:));
        elseif isfield(t,'matrix') && ~isempty(t.matrix)
            F = reshape(t.matrix(:,:,1),[],1); X = reshape(t.matrix(:,:,2),[],1); Y = reshape(t.matrix(:,:,3),[],1);
        end
        if secsMode(), F = F/dt; end
        P = [round(F) + 1, X/pxc + 1, Y/pxc + 1];
        P = P(all(isfinite(P), 2), :);
        intCache(key) = P;
    end

    function rd = intReader(path)
        % One held handle per movie: imread(path,k) walks the file's directory chain on every call,
        % which on a 6,000-page stack is tens of ms a page — seconds per clicked track.
        if isempty(intRd), intRd = containers.Map('KeyType','char','ValueType','any'); end
        if ~isKey(intRd, path)
            [r, c] = spt_tiff_pages(path);
            intRd(path) = struct('read', r, 'close', c);
        end
        h = intRd(path); rd = h.read;
    end

    function closeIntReaders()
        if isempty(intRd), return; end
        v = values(intRd);
        for q = 1:numel(v), try, v{q}.close(); catch, end, end
        intRd = [];
    end

    function o = intOpts()
        o = struct('rSpot',3,'rIn',5,'rOut',8,'mask',true);
        if ~isempty(spnSpotR) && isgraphics(spnSpotR)
            o = struct('rSpot',spnSpotR.Value,'rIn',spnRingIn.Value,'rOut',spnRingOut.Value, ...
                       'mask',logical(chkMaskOth.Value));
        end
    end

    function onIntRadii()
        % Keep disk <= ring inner < ring outer by moving whichever ring edge is in the way, not by
        % refusing the edit: the value just typed is the one the user meant.
        if spnRingIn.Value < spnSpotR.Value, spnRingIn.Value = spnSpotR.Value; end
        if spnRingOut.Value <= spnRingIn.Value, spnRingOut.Value = spnRingIn.Value + 1; end
        drawTrackIntensity(vecCellIdx, vecCols());
    end

    function M = orgMasksFor(ci, page)
        % The cell's ER and mito masks AT A GIVEN PAGE, in the same µm frame as the tracks.
        %
        % This read page 1 always, and cached on the cell alone — so the whole-cell panel showed the
        % segmentation of the FIRST frame no matter which track you clicked, while the player beside
        % it (spt_track_movie) drew the mask at the track's own frame. On a moving organelle the two
        % disagree by however far it travelled: on this project 11% of pixels differ between the
        % first and last page, and the mito fraction drifts from 0.20 to 0.14.
        %
        % Cached per (cell, page), because the panel redraws on every click and each miss is two
        % TIFF page reads.
        if nargin < 2 || isempty(page) || ~isfinite(page), page = 1; end
        page = max(1, round(page));
        M = struct('xd',{},'yd',{},'rgb',{},'alpha',{},'path',{},'fg',{});
        if isempty(buildTracks) || ci < 1 || ci > numel(buildTracks), return; end
        if isempty(orgCacheQC), orgCacheQC = containers.Map('KeyType','char','ValueType','any'); end
        ck = sprintf('%d|%d', ci, page);
        if isKey(orgCacheQC, ck), M = orgCacheQC(ck); return; end
        base = ''; try, base = char(buildTracks(ci).file); catch, end
        [~, erP, miP] = matchedPaths(base);
        fovc = trackFov(ci);
        cols = {[0.25 0.75 0.35], [0.85 0.30 0.75]};      % ER green, mito magenta — the app's colours
        paths = {erP, miP};
        for q = 1:2
            p = paths{q};
            if isempty(p) || ~isfile(p), continue; end
            try
                try, im = imread(p, page); catch, im = imread(p, 1); end   % a short stack falls back
                if size(im,3) == 3, im = rgb2gray(im); end
                v = unique(im(:)); nz = v(v > 0); fg = 1; if ~isempty(nz), fg = double(min(nz)); end
                ch = spt_seg_labels('get', p); if ~isempty(ch), fg = ch; end   % a chosen value wins
                mask = (im == fg);
                if ~any(mask(:)), continue; end
                [hh, ww] = size(mask);
                ux = fovc/max(ww-1,1); uy = fovc/max(hh-1,1);
                c = cols{q};
                M(end+1) = struct('xd',[0 (ww-1)*ux], 'yd',[0 (hh-1)*uy], ...
                    'rgb', cat(3, c(1)*ones(hh,ww), c(2)*ones(hh,ww), c(3)*ones(hh,ww)), ...
                    'alpha', double(mask)*0.30, 'path', p, 'fg', fg); %#ok<AGROW>
            catch
            end
        end
        orgCacheQC(ck) = M;
    end

    % ---------------- Tab 3: Contact sites (embeds the ContactSites picker cs_identify) ----------------
    % cs_identify is the paper pipeline's interactive picker. Given 'Parent', it builds its whole UI inside
    % our panel: auto-detects density peaks against a Monte-Carlo (CSR/ER) null, windows the density in time
    % to keep moving contact sites sharp, classifies each site mito vs non-mito from the per-spot MITODIST,
    % and writes analysis/csIDs/<cell>_CSsites.txt. It reads analysis/TrackStruct.mat + the saved density
    % (Densities/<cell>_rho.tif sets the pixel↔µm scale; Density_<cell>.tif is the display density).
    function buildContactTab(parent)
        g = uigridlayout(parent,[2 1],'RowHeight',{34,'1x'},'Padding',[10 10 10 10],'RowSpacing',6);
        r = uigridlayout(g,[1 6],'ColumnWidth',{200, 74,60, 168, 196, '1x'},'Padding',[0 0 0 0],'ColumnSpacing',8);
        btnPickCS = uibutton(r,'Text','▶ Open windowed picker','FontWeight','bold', ...
            'BackgroundColor',[0.18 0.45 0.70],'FontColor','w', ...
            'Tooltip', ['Open the time-windowed contact-site picker: one density panel per frame window, ' ...
                        'click a window to zoom, manual Detect (ER Monte-Carlo / local / relative) + ＋Add, ' ...
                        'multi-select site list. Save writes per-window sites to csIDs/<cell>_CSsites.txt.'], ...
            'ButtonPushedFcn',@(s,e) onLaunchCS());
        uilabel(r,'Text','contact µm','HorizontalAlignment','right');
        eCScontact = uispinner(r,'Limits',[-1 2],'Value',0.15,'Step',0.05, ...
            'Tooltip','A site is mito-contact when nearby localizations'' median signed MITODIST ≤ this (µm). Adjustable in the picker too.');
        % The density hand-off is an explicit EXPORT now, not a side effect of opening the picker. The
        % old "(re)save density first" box wrote Density_<cell>.mat/.tif on open — from the full
        % detection cloud, not the tracks the picker shows — and wrote them without the contact
        % sites, which are the thing the files are for.
        btnCSexport = uibutton(r,'Text','📦 Export','Tag','csExport','ButtonPushedFcn',@(s,e) onCSExport(), ...
            'Tooltip',exportTip());
        btnCSexport.UserData = exportTip();
        uibutton(r,'Text','🔍 View legacy format…','Tag','csViewAdvisor','ButtonPushedFcn',@(s,e) onViewAdvisor(), ...
            'Tooltip',['Open a folder in the lab''s LEGACY ContactSites layout - an export''s advisor_format/<condition>/ ' ...
                       'or the published VAPB folder - and browse it cell by cell and site by site: ' ...
                       'outline, neighbourhood square, EllipseFit, member tracks, the localizations inside, ' ...
                       'distance vs time, and any binding annotation (cs_advisor_viewer).']);
        lblCS = uilabel(r,'Text','Build (Build & QC tab), then open the windowed contact-site picker here.','FontColor',[0.2 0.4 0.5]);
        pnCS = uipanel(g,'BorderType','none');
        placeholder(pnCS, 'The windowed contact-site picker opens here when you click ▶ Open windowed picker.');
    end

    function onLaunchCS()
        resetCSExportButton();          % sites may be re-picked and re-saved from here
        if exist('cs_window_picker','file') ~= 2, lblCS.Text = 'cs_window_picker.m is not on the path (expected in tool3_contactsites/app). Run spt_setup.'; return; end
        if ~ensureTracksLoaded() || isempty(buildTracks)
            lblCS.Text = 'Build (Build & QC tab) or open a project with analysis/TrackStruct.mat first.'; return; end
        anaDir = fullfile(projectDir,'analysis'); if ~isfolder(anaDir), try, mkdir(anaDir); catch, end, end
        if isempty(tsName), tsName = activeTsName(anaDir); end
        tsFile = fullfile(anaDir,tsName);
        if ~isfile(tsFile), Tracks = buildTracks; try, save(tsFile,'Tracks','-v7.3'); catch, end, end %#ok<NASGU>
        try, calib = struct('pixSizeUm',PXUM,'fovUm',FOVUM,'dt_s',DTS,'binNm',PRECNM,'snapFovUm',FOVUM); %#ok<NASGU>
             save(fullfile(anaDir,'cs_calib.mat'),'calib'); catch, end
        % density files for the downstream mapper (+ grid size); the picker computes its own density live.
        % Densities/<base>_rho.tif IS needed — its row count sets SF for the mapper — so it is
        % bootstrapped when the folder is empty, which is why density files appear on a project
        % nobody ran density on. The EXTRA Density_<base>.mat/.tif are export-only and follow the
        % checkbox, so a bootstrap writes 93 files rather than 279.
        wantExtra = false;             % the export copies are the advisor export's job now (onCSExport)
        needDens = isempty(dir(fullfile(anaDir,'Densities','*_rho.tif')));
        if wantExtra || needDens
            if needDens && ~wantExtra
                lblCS.Text = sprintf('First open: building the density map the mapper needs, for %d cell(s)…', numel(buildTracks));
            else
                lblCS.Text = 'Saving density maps…';
            end
            drawnow;
            for k = 1:numel(buildTracks)
                try, saveDensityFiles(k, 'Tracked spots only', anaDir, wantExtra); catch, end
            end
        end
        % ER max-occupancy MIP = the ER support the ER-Monte-Carlo null scatters within.
        lblCS.Text = 'Preparing ER support…'; drawnow;
        mdir = ensureMips(anaDir);
        try
            % Hand over the struct we already hold rather than making the picker re-load the same
            % file: it never writes st.Tracks, so copy-on-write shares it instead of duplicating a
            % second full copy. It also guarantees the picker analyses the ACTIVE named build.
            cs_window_picker(pnCS, anaDir, struct('FOV_um',FOVUM,'binNm',PRECNM, ...
                'contactUm',eCScontact.Value,'mipDir',mdir,'segResolver',@resolveOverlay, ...
                'Tracks',pickerTracks(),'tsFile',tsFile));
            lblCS.Text = 'Windowed picker ready — set frames/window, click a window to zoom, Detect win / ＋Add, then 💾 Save.';
        catch ME
            lblCS.Text = ['Picker error: ' ME.message];
            placeholder(pnCS, 'The windowed contact-site picker opens here when you click ▶ Open windowed picker.');
        end
    end

    function onCSExport(preset)
        % preset: the export folder NAME, skipping the dialog. The button passes nothing and asks;
        % the smokes pass one, because a modal dialog cannot be answered headlessly.
        if nargin < 1, preset = ''; end
        anaDir = ensureAnaDir(); if isempty(anaDir), lblCS.Text = 'Pick a project first.'; return; end
        if ~ensureTracksLoaded() || isempty(buildTracks)
            lblCS.Text = 'Build (Build & QC tab) or open a project with a TrackStruct first.'; return; end
        if isempty(dir(fullfile(anaDir,'csIDs','*_CSsites.txt')))
            lblCS.Text = 'No saved contact sites yet — open the picker, pick sites and 💾 Save first.'; return; end
        % The same cells the picker offers: EXCLUDE on the Experiment tab means out of everything.
        [keep, nDrop] = engageKeepCells(buildTracks);
        cells = arrayfun(@(t) baseOf(t.file), buildTracks(keep), 'uni', 0);
        name = cs_advisor_export_name(preset);
        if isempty(name)
            name = askExportName(anaDir);
            if isempty(name), lblCS.Text = 'Export cancelled — nothing was written.'; return; end
        end
        resetCSExportButton(); for hb = exportButtons(), hb.Text = 'Exporting…'; end, drawnow;
        try
            R = cs_advisor_export(anaDir, struct('cells',{cells},'fovUm',FOVUM,'binNm',PRECNM,'name',name, ...
                'conditions', exportConditions()));
        catch ME
            resetCSExportButton(); lblCS.Text = ['Export failed: ' ME.message]; return;
        end
        msg = sprintf('Exported %d cell(s): %d contact site(s), %d refined site(s) (%d edited) → %s', ...
            R.nCells, R.nContact, R.nSites, R.nRefinedEdited, R.outDir);
        if R.nDeleted > 0,        msg = sprintf('%s · %d deleted site(s) left out', msg, R.nDeleted); end
        if nDrop > 0,             msg = sprintf('%s · %d excluded cell(s) left out', msg, nDrop); end
        if R.nRejectedTracks > 0, msg = sprintf('%s · %d hand-rejected track(s) in no density', msg, R.nRejectedTracks); end
        % Unsaved Refine edits are NOT in the files: the export reads what is saved. Saying so is the
        % difference between sending your advisor the footprints you refined and the ones you meant to.
        if refDirty
            msg = sprintf(['%s · ⚠ the Refine tab has UNSAVED edits and they are NOT in this export — ' ...
                           '💾 Save there and export again'], msg);
        end
        lblCS.Text = msg; logBuild(msg);
        % The button keeps its verb — it is still the button that exports — and says it worked with a
        % tick and a colour. It goes back to plain the moment anything it exported changes (a Refine
        % edit or save, reopening the picker), so a green button never vouches for a stale export.
        last = sprintf('Last export: %d cell(s), %d contact / %d refined site(s) → %s', ...
            R.nCells, R.nContact, R.nSites, R.outDir);
        for hb = exportButtons()
            hb.Text = '✓ Export';
            hb.BackgroundColor = tern(refDirty, [0.98 0.88 0.70], [0.83 0.93 0.83]);
            hb.FontWeight = 'bold';
            hb.Tooltip = sprintf('%s\n\n%s', hb.UserData, last);
        end
        if ~isempty(lblRef) && isgraphics(lblRef), lblRef.Text = msg; end
    end

    function onRefExport(presetName, presetChoice)
        % Export from the Refine tab. Here unsaved edits are the LIKELY case, so the question is asked
        % before anything is written rather than warned about afterwards: the export reads what is
        % saved. presetName / presetChoice answer the two dialogs for the smokes.
        if nargin < 1, presetName = ''; end
        if nargin < 2, presetChoice = ''; end
        if refDirty
            choice = presetChoice;
            if isempty(choice)
                choice = uiconfirm(ancestor(lblRef,'figure'), ...
                    ['This tab has UNSAVED edits, and the export reads what is saved. Save them first, ' ...
                     'or export the sites as they were last saved?'], 'Export', ...
                    'Options', {'Save, then export','Export what is saved','Cancel'}, ...
                    'DefaultOption', 1, 'CancelOption', 3, 'Icon', 'warning');
            end
            switch choice
                case 'Save, then export', onRefSave();
                case 'Export what is saved' % carry on; the status line will say what was left out
                otherwise, lblRef.Text = 'Export cancelled — nothing was written.'; return
            end
        end
        onCSExport(presetName);
        if ~isempty(lblCS) && isgraphics(lblCS), lblRef.Text = lblCS.Text; end
    end

    function m = exportConditions()
        % Cell -> condition from the Experiment tab, for the advisor_format/ sets (one per condition,
        % like the lab's one-folder-per-protein layout). Only ASSIGNED conditions: a cell with none is
        % grouped with the other unassigned cells rather than becoming a condition of its own.
        m = containers.Map('KeyType','char','ValueType','char');
        if isempty(exptCtl) || ~isstruct(exptCtl), return; end
        try, ec = exptCtl.getCells(); catch, return; end
        for q = 1:numel(ec)
            if isfield(ec, 'condition') && ~isempty(ec(q).condition) && isfield(ec, 'file') && ~isempty(ec(q).file)
                m(baseOf(ec(q).file)) = char(ec(q).condition);
            end
        end
    end

    function f = onViewAdvisor(preset)
        % preset: open this folder without asking (tests). Otherwise the picker starts in the newest
        % export's advisor_format folder, where the files a user just wrote are.
        f = [];
        if nargin >= 1 && ~isempty(preset), folder = char(preset);
        else
            start = pwd;
            if ~isempty(projectDir)
                ex = fullfile(projectDir, 'analysis', 'exports');
                d = dir(fullfile(ex, '*', 'advisor_format', '*', 'CS_final*.mat'));
                if ~isempty(d), [~, i] = max([d.datenum]); start = d(i).folder;
                elseif isfolder(ex), start = ex; end
            end
            folder = uigetdir(start, 'Pick a ContactSites folder (advisor_format/<condition> or the VAPB folder)');
            if isequal(folder, 0), return; end
        end
        try
            f = cs_advisor_viewer(folder);
            lblCS.Text = ['Opened ' folder ' in the ContactSites viewer.'];
        catch ME
            lblCS.Text = ['Could not open ' folder ': ' ME.message];
        end
    end

    function hs = exportButtons()
        hs = gobjects(1,0);
        if ~isempty(btnCSexport)  && isgraphics(btnCSexport),  hs(end+1) = btnCSexport;  end
        if ~isempty(btnRefExport) && isgraphics(btnRefExport), hs(end+1) = btnRefExport; end
    end

    function t = exportTip()
        t = ['Write ONE named folder under analysis/exports/ with every cell that has saved sites: ' ...
             'the contact sites as the picker found them, the refined sites, the filtered tracks they ' ...
             'were counted from, the density (.mat + .tif, per window too), the picks, a README ' ...
             'describing every file and column, and analyse_export_one_cell.m, which reloads a cell ' ...
             'from those files alone. Built from the tracked localizations of the filtered build minus ' ...
             'hand-rejected tracks. Cells excluded on the Experiment tab are left out; Refine edits ' ...
             'count only once saved.'];
    end

    function markRefDirty()
        refDirty = true; resetCSExportButton();
    end

    function name = askExportName(anaDir)
        % Ask for the export folder's name, showing exactly the folder that will be written. A name
        % already used is refused in the dialog — exports are never written over — so the user
        % picks another rather than finding out after pressing Export.
        name = '';
        expRoot = cs_ana_path(anaDir, 'export');
        deflt = ['export_' char(datetime('now','Format','yyyyMMdd-HHmmss'))];
        dlg = uifigure('Name','Export contact sites','Position',[180 180 540 200],'WindowStyle','modal');
        dlg.UserData = false; dlg.CloseRequestFcn = @(s,e) uiresume(dlg);
        dg = uigridlayout(dlg,[4 1],'RowHeight',{22,30,44,32},'Padding',[12 12 12 12],'RowSpacing',6);
        uilabel(dg,'Text','Name this export (a folder under analysis/exports/):','FontWeight','bold');
        efName = uieditfield(dg,'Value',deflt, ...
            'ValueChangingFcn',@(s,e) expNameCheck(e.Value), 'ValueChangedFcn',@(s,e) expNameCheck(s.Value));
        lblName = uilabel(dg,'Text','','WordWrap','on');
        dbr = uigridlayout(dg,[1 3],'ColumnWidth',{'1x',90,110},'Padding',[0 0 0 0],'ColumnSpacing',6);
        uilabel(dbr,'Text','');
        uibutton(dbr,'Text','Cancel','ButtonPushedFcn',@(s,e) uiresume(dlg));
        btnGo = uibutton(dbr,'Text','Export','FontWeight','bold','ButtonPushedFcn',@(s,e) expNameGo());
        expNameCheck(deflt);
        focus(efName);
        uiwait(dlg);
        if isgraphics(dlg)
            if dlg.UserData, name = cs_advisor_export_name(efName.Value); end
            delete(dlg);
        end

        function ok = expNameCheck(v)
            nm = cs_advisor_export_name(v); ok = false;
            if isempty(nm)
                lblName.Text = 'Type a name.'; lblName.FontColor = [0.75 0.10 0.10];
            elseif isfolder(fullfile(expRoot, nm)) && numel(dir(fullfile(expRoot, nm))) > 2
                lblName.Text = sprintf(['exports/%s already exists. Exports are never written over, so ' ...
                    'what you sent stays what you sent — choose another name.'], nm);
                lblName.FontColor = [0.75 0.10 0.10];
            else
                t = sprintf('Will write analysis/exports/%s/', nm);
                if ~strcmp(nm, strtrim(char(v)))
                    t = [t '  (characters a folder name cannot hold became _)'];
                end
                lblName.Text = t; lblName.FontColor = [0.20 0.40 0.50]; ok = true;
            end
            btnGo.Enable = tern(ok, 'on', 'off');
        end
        function expNameGo()
            if expNameCheck(efName.Value), dlg.UserData = true; uiresume(dlg); end
        end
    end

    function resetCSExportButton()
        for hb = exportButtons()
            hb.Text = '📦 Export';
            hb.BackgroundColor = [0.96 0.96 0.96]; hb.FontWeight = 'normal';
        end
    end

    function b = baseOf(f)
        [~, b] = fileparts(char(f));
    end

    function setLbl(h, m)
        if ~isempty(h) && isgraphics(h), h.Text = m; drawnow limitrate; end
    end

    function prefetchOccupancy(mdir)
        % The cells whose MIPs are missing and whose occupancy is not cached yet: read their mask
        % stacks (seg_occupancy, ~1-2 s a stack) on parallel workers, all at once, and fill the
        % cache that occupancyFor reads. The same numbers as reading them one at a time.
        todo = {}; segs = {};
        cached = {densCache.base};
        for k = 1:numel(buildTracks)
            b = char(buildTracks(k).file);
            prefix = regexprep(b, '_spt\d+$', '', 'ignorecase');
            if isfile(fullfile(mdir, [prefix '_mito_mip.tif'])) && isfile(fullfile(mdir, [prefix '_er_mip.tif'])), continue; end
            if any(strcmp(cached, b)) || any(strcmp(todo, b)), continue; end
            ov = resolveOverlay(b);
            m = ''; e = '';
            if ~isempty(ov.mito) && isfile(ov.mito), m = ov.mito; end
            if ~isempty(ov.er)   && isfile(ov.er),   e = ov.er;   end
            todo{end+1} = b; segs{end+1} = {m, e}; %#ok<AGROW>
        end
        if numel(todo) < 2, return; end                          % one cell: occupancyFor reads it as before
        args = {};
        for k = 1:numel(segs), for j = 1:2, if ~isempty(segs{k}{j}), args{end+1} = {segs{k}{j}}; end, end, end %#ok<AGROW>
        if isempty(args), return; end
        lblCS.Text = sprintf('Preparing ER support: reading %d mask stack(s)…', numel(args)); drawnow;
        res = spt_par_map(@seg_occupancy, args, struct('gbPerWorker', 2, ...
            'status', @(m) setLbl(lblCS, m), ...
            'progress', @(d, n, ~) setLbl(lblCS, sprintf('Preparing ER support: %d of %d mask stacks read…', d, n))));
        q = 0;
        for k = 1:numel(todo)
            s = struct('mito',[],'er',[]); f = {'mito','er'};
            for j = 1:2
                if isempty(segs{k}{j}), continue; end
                q = q + 1; s.(f{j}) = res{q};
            end
            densCache(end+1) = struct('base', todo{k}, 'occ', s); %#ok<AGROW>
        end
    end

    function mdir = ensureMips(anaDir)
        % Write small max-occupancy MIPs (one per cell) that cs_identify loads for its mito/ER overlay,
        % so it never reads the full seg stack on open. Names follow the picker's {prefix} pattern
        % (base with the _spt<n> channel token stripped). Reuses the cached whole-movie occupancy.
        mdir = fullfile(anaDir,'mips'); if ~isfolder(mdir), try, mkdir(mdir); catch, end, end
        prefetchOccupancy(mdir);                                 % every missing cell's, on parallel workers
        for k = 1:numel(buildTracks)
            base = char(buildTracks(k).file);
            prefix = regexprep(base, '_spt\d+$', '', 'ignorecase');
            mp = fullfile(mdir, [prefix '_mito_mip.tif']); ep = fullfile(mdir, [prefix '_er_mip.tif']);
            if isfile(mp) && isfile(ep), continue; end
            s = occupancyFor(base);                              % [0,1] whole-movie occupancy, cached
            if ~isempty(s.mito) && ~isfile(mp), try, imwrite(uint8(255*mat2gray(s.mito)), mp); catch, end, end
            if ~isempty(s.er)   && ~isfile(ep), try, imwrite(uint8(255*mat2gray(s.er)),   ep); catch, end, end
        end
    end

    % ================= Tab 4 · Refine (interactive footprint editing before the mapper) =================
    % The paper's freehand refiner, folded into the modern pipeline: for each picked site it shows the
    % window density + the AUTO half-max footprint, and you adjust it (frac / maxR sliders, or Freehand
    % redraw), watching the tracked member trails update live. Save writes analysis/CS_footprints.mat,
    % which the mapper (Sites tab) reads to OVERRIDE the auto footprint per site. Optional — skip it and the
    % mapper just uses the auto footprints.
    function buildRefineTab(parent)
        g = uigridlayout(parent,[2 1],'RowHeight',{34,'1x'},'Padding',[10 10 10 10],'RowSpacing',6);
        r = uigridlayout(g,[1 7],'ColumnWidth',{216, 214, 64,150, 96, 100, '1x'},'Padding',[0 0 0 0],'ColumnSpacing',8);
        uibutton(r,'Text','▶ Load / build contact sites','FontWeight','bold','BackgroundColor',[0.18 0.45 0.70],'FontColor','w', ...
            'Tooltip','Build the auto (half-max) contact-site outline for every picked site (or resume an existing CS_footprints.mat), then adjust them here.', ...
            'ButtonPushedFcn',@(s,e) onRefLoad());
        lblRefSrc = uilabel(r,'Text','density source: (from picker)','FontColor',[0.3 0.3 0.45], ...
            'Tooltip','The density source is LOCKED to whatever you used in the Contact-sites picker (Contact-sites tab) — All localizations or Tracked only.');
        uilabel(r,'Text','window','HorizontalAlignment','right');
        ddRefWin = uidropdown(r,'Items',{'All windows'},'Value','All windows','ValueChangedFcn',@(s,e) fillRefList());
        uibutton(r,'Text','💾 Save','ButtonPushedFcn',@(s,e) onRefSave(), ...
            'Tooltip','Write analysis/CS_footprints.mat — the mapper (Sites tab) then uses THESE contact sites (and skips any you deleted).');
        % The same Export as on the Contact sites tab, here because this is where refining ends.
        btnRefExport = uibutton(r,'Text','📦 Export','Tag','refExport','ButtonPushedFcn',@(s,e) onRefExport(), ...
            'Tooltip',exportTip());
        btnRefExport.UserData = exportTip();
        lblRef = uilabel(r,'Text','Pick sites (Contact-sites tab), then Load / build contact sites to refine.','FontColor',[0.2 0.4 0.5]);
        % main: [ site list | (density editor over radial plot) | controls ]
        mn = uigridlayout(g,[1 3],'ColumnWidth',{'0.55x','1.5x',238},'Padding',[0 0 0 0],'ColumnSpacing',8);
        lstRefSites = uilistbox(mn,'Items',{'(load first)'},'ValueChangedFcn',@(s,e) onRefSelect());
        % centre: contact-site editor (top) with the radial concentration plot beneath it (full width, no cut-off)
        cnR = uigridlayout(mn,[2 1],'RowHeight',{'1.55x','1x'},'Padding',[0 0 0 0],'RowSpacing',6);
        axRef = uiaxes(cnR,'Tag','refAxes'); title(axRef,'contact-site editor (load, then pick a site)'); axRef.Toolbar.Visible='off';
        spt_axes_policy(axRef);
        axRad = uiaxes(cnR); box(axRad,'on'); axRad.FontSize = 9; spt_axes_policy(axRad);
        title(axRad,'radial concentration (load, then pick a site)');
        % right: display + auto-outline + manual-draw + delete controls
        % The info label is the LAST row and takes the elastic height. It used to sit in a 30 px row
        % with an unused '1x' row after it, so of its six lines only "area" and "tracks" were ever
        % visible — the localization count added for cross-checking was drawn and clipped away.
        cc = uigridlayout(mn,[17 1],'RowHeight',{24, 26, 16,26, 44, 16,32,26,26, 16,26,26,30,28, 40,28, '1x'}, ...
            'Padding',[0 0 0 0],'RowSpacing',4);
        ckg = uigridlayout(cc,[1 2],'ColumnWidth',{'1.25x','1x'},'Padding',[0 0 0 0],'ColumnSpacing',4);
        chkRefLocs = uicheckbox(ckg,'Text','localizations','Value',false, ...
            'Tooltip',['Overlay this window''s localizations (white dots) on the density. Every dot is ' ...
                       'on a track: the selected site''s member tracks are drawn in yellow, and every ' ...
                       'other track in the window as a faint grey line, so a dot is never left looking ' ...
                       'unlinked just because its track belongs to a different site.'], ...
            'ValueChangedFcn',@(s,e) redrawRef());
        chkRefNbr = uicheckbox(ckg,'Text','other sites','Value',true, ...
            'Tooltip',['Outline every OTHER picked site in this cell and window (dashed cyan, labelled ' ...
                       's#; red if deleted). Zoom out to see which neighbouring blobs are already sites. ' ...
                       'Click an outline to jump to that site.'], ...
            'ValueChangedFcn',@(s,e) redrawRef());
        vwg = uigridlayout(cc,[1 3],'ColumnWidth',{64,'1x',50},'Padding',[0 0 0 0],'ColumnSpacing',4);
        uilabel(vwg,'Text','view ± µm','HorizontalAlignment','right');
        eRefView = uispinner(vwg,'Tag','refView','Limits',[0 40],'Value',0,'Step',0.5, ...
            'ValueChangedFcn',@(s,e) onRefView(), ...
            'Tooltip',['Half-width of the view around the site centre, in µm, kept for every site you ' ...
                       'open. 0 = fit the site. Use it to zoom OUT to the neighbourhood without the ' ...
                       'mouse; the scroll wheel works too, and the view you scroll to is kept while you ' ...
                       'edit the same site.']);
        uibutton(vwg,'Text','fit','Tooltip','Back to fitting the site (view ± 0).', ...
            'ButtonPushedFcn',@(s,e) setRefView(0));
        uilabel(cc,'Text','colour scale','FontWeight','bold','FontColor',[0.35 0.35 0.4]);
        ddRefScale = uidropdown(cc,'Items',{'density (a.u.)','locs / bin','significance (p)'},'Value','density (a.u.)', ...
            'Tooltip',['density = smoothed detection density; locs/bin = raw localization count per 30 nm bin; ' ...
                       'significance = per-pixel Monte-Carlo CSR p-map (hot = density unlikely under a random scatter).'], ...
            'ValueChangedFcn',@(s,e) redrawRef());
        scg = uigridlayout(cc,[2 1],'RowHeight',{16,'1x'},'Padding',[0 0 0 0],'RowSpacing',0);
        uilabel(scg,'Text','contrast','FontSize',10,'FontColor',[0.35 0.35 0.4]);
        sldRefContrast = uislider(scg,'Limits',[0.1 1],'Value',1,'MajorTicks',[],'MinorTicks',[], ...
            'Tooltip','Clip the colour cap at contrast·peak. Left = brighter (reveal faint density).','ValueChangedFcn',@(s,e) onRefContrast());
        uilabel(cc,'Text','auto contact site (half-max)','FontWeight','bold','FontColor',[0.35 0.35 0.4]);
        fm = uigridlayout(cc,[1 4],'ColumnWidth',{30,'1x',40,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',4);
        uilabel(fm,'Text','frac');
        eRefFrac = uispinner(fm,'Limits',[0.1 0.95],'Value',0.5,'Step',0.05,'ValueChangedFcn',@(s,e) onRefParam(), ...
            'Tooltip',['HALF-MAX: the contact site is the connected patch of density ≥ frac·(local peak) that ' ...
                       'contains the pick, grown outward and capped at maxR. frac=0.5 = half the peak; LOWER frac = bigger site, HIGHER = tighter core.']);
        uilabel(fm,'Text','maxR');
        eRefMaxR = uispinner(fm,'Limits',[0.1 3],'Value',0.6,'Step',0.1,'ValueChangedFcn',@(s,e) onRefParam(), ...
            'Tooltip','Clip the auto contact site to this radius (µm) about the site centre.');
        % The outline's own smoothing. The picker finds sites at 240 nm, and an outline traced on that
        % blur cannot be smaller than it: the half-max outline of a single point is 0.25 µm², and the
        % outlines drawn here came out ~5x the published VAPB ones (cs_outline_sigma).
        sgm = uigridlayout(cc,[1 3],'ColumnWidth',{52,70,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',4);
        uilabel(sgm,'Text','outline σ','HorizontalAlignment','right');
        eRefSigma = uispinner(sgm,'Tag','refSigma','Limits',[20 400],'Value',refSigNm,'Step',10, ...
            'ValueDisplayFormat','%.0f nm','ValueChangedFcn',@(s,e) onRefSigma(), ...
            'Tooltip',['Smoothing of the density that contact-site OUTLINES are made on, in nm. The ' ...
                       'editor shows the density at this scale, and the auto outline (frac, maxR, ' ...
                       '↺ Reset) is its half-max. Finding sites (the Contact sites tab) stays at 240 nm. ' ...
                       '100 nm is the value at which the auto outline, run on the published VAPB ' ...
                       'data, gives its hand-drawn median area (0.090 vs 0.089 µm²). Saved with 💾 Save; ' ...
                       'existing outlines change only when edited or regenerated.']);
        bxg = uigridlayout(cc,[1 3],'ColumnWidth',{52,70,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',4);
        uilabel(bxg,'Text','near box','HorizontalAlignment','right');
        eRefBox = uispinner(bxg,'Tag','refBox','Limits',[0.1 10],'Value',refBoxUm,'Step',0.128, ...
            'ValueDisplayFormat','%.3f µm','ValueChangedFcn',@(s,e) onRefBox(), ...
            'Tooltip',['Width of the NEIGHBOURHOOD BOX drawn around the site (µm). Localizations in ' ...
                       'the box but OUTSIDE the outline are the site''s neighbours: the local control ' ...
                       'for its counts, its density and its diffusion. 1.024 µm is the published VAPB ' ...
                       'dataset''s box (±30 density pixels), so counts stay comparable with it. ' ...
                       'Saved with 💾 Save; the mapper and the export read it from there.']);
        uibutton(bxg,'Text','🔬 Diffusion map…','Tag','refTess','ButtonPushedFcn',@(s,e) onTessellate(), ...
            'Tooltip',['Compute a diffusion map for every cell (cs_tessellate): the localizations are ' ...
                       'divided into tessels that follow the cell and each tessel gets its own D. ' ...
                       'The mapper then reports D inside each site against D in its neighbourhood.']);
        uibutton(sgm,'Text','⟳ Regenerate all…','Tag','refRegen','ButtonPushedFcn',@(s,e) onRefRegen(), ...
            'Tooltip',['Redo EVERY outline as the auto half-max outline at this σ. Each site keeps its ' ...
                       'centre and window; deleted sites stay deleted. Where the centre falls outside ' ...
                       'its new outline, it moves to the outline''s peak and the site is flagged ⚠. ' ...
                       'The current CS_footprints.mat is copied first.']);
        uilabel(cc,'Text','manual refine','FontWeight','bold','FontColor',[0.35 0.35 0.4]);
        uibutton(cc,'Text','✎ Draw centre + boundary','FontWeight','bold','BackgroundColor',[0.20 0.45 0.70],'FontColor','w', ...
            'Tooltip','Click the CENTRE, then press-and-drag to trace the contact-site BOUNDARY yourself (Esc cancels). This is the paper''s manual refine.', ...
            'ButtonPushedFcn',@(s,e) onRefDrawCB());
        uibutton(cc,'Text','✥ Move centre only', ...
            'Tooltip',['Click where the centre SHOULD be. The boundary stays exactly where it is on the ' ...
                       'map — so the member tracks and localizations do not change — and only the centre ' ...
                       'moves: the radial profile and the site-relative coordinates are measured from it.'], ...
            'ButtonPushedFcn',@(s,e) onRefMoveCentre());
        uibutton(cc,'Text','↺ Reset to auto','ButtonPushedFcn',@(s,e) onRefReset());
        btnRefDelete = uibutton(cc,'Text','🗑 Delete site','FontColor',[0.75 0.1 0.1], ...
            'Tooltip','Mark this contact site for deletion (recorded in CS_footprints.mat; the mapper skips it). Click again to restore.', ...
            'ButtonPushedFcn',@(s,e) onRefDelete());
        smg = uigridlayout(cc,[2 1],'RowHeight',{16,'1x'},'Padding',[0 0 0 0],'RowSpacing',0);
        uilabel(smg,'Text','smooth boundary','FontSize',10,'FontColor',[0.35 0.35 0.4]);
        sldRefSmooth = uislider(smg,'Limits',[0 1],'Value',0.35,'MajorTicks',[],'MinorTicks',[], ...
            'Tooltip','Smoothing strength for ✨ Smooth (and auto-applied to a hand-traced boundary): 0 = keep detail, 1 = near-circular.');
        uibutton(cc,'Text','✨ Smooth boundary','FontWeight','bold', ...
            'Tooltip','Smooth this contact site''s outline into a clean closed curve (removes the jagged half-max / freehand steps). Click again to smooth more.', ...
            'ButtonPushedFcn',@(s,e) onRefSmooth());
        lblRefInfo = uilabel(cc,'Text','','WordWrap','on','FontColor',[0.35 0.35 0.42],'VerticalAlignment','top');
    end

    function setRefView(v)
        if ~isempty(eRefView) && isgraphics(eRefView), eRefView.Value = v; end
        onRefView();
    end

    function setRefBox(v)
        if ~isempty(eRefBox) && isgraphics(eRefBox), eRefBox.Value = v; end
        onRefBox();
    end

    function onRefBox()
        % A project setting, like the outline σ: the editor draws the box, the mapper counts the
        % neighbours in it, and the export records its width beside every count.
        if isempty(eRefBox) || ~isgraphics(eRefBox), return; end
        if eRefBox.Value == refBoxUm, return; end
        refBoxUm = eRefBox.Value;
        if ~isempty(refFoot), markRefDirty(); end
        redrawRef();
        lblRef.Text = sprintf(['Neighbourhood box %.3f µm: the dashed square in the editor, and what ' ...
            'the mapper counts as this site''s neighbours. 💾 Save keeps it, then re-run the mapper.'], refBoxUm);
    end

    function R = onTessellate(noAsk)
        % The diffusion map (cs_tessellate) for every cell of the project.
        R = [];
        anaDir = ensureAnaDir(); if isempty(anaDir), lblRef.Text = 'Pick a project first.'; return; end
        if nargin < 1 || ~noAsk
            c = uiconfirm(fig, sprintf(['Compute a diffusion map for every cell?\n\nThe localizations are ' ...
                'divided into tessels that follow the cell (one per 30 localizations), each tessel gets ' ...
                'its own D from the noise-corrected single-step estimator, and the result is saved as ' ...
                'analysis/CS_tessellation.mat.\n\nA few seconds per cell. Re-run the mapper afterwards ' ...
                'to attach it to the sites.']), 'Diffusion map', 'Options', {'Compute', 'Cancel'}, ...
                'DefaultOption', 1, 'CancelOption', 2, 'Icon', 'question');
            if ~strcmp(c, 'Compute'), lblRef.Text = 'Diffusion map cancelled.'; return; end
        end
        lblRef.Text = 'Computing the diffusion map…'; drawnow;
        % The dialog is how the user watches it and how they stop it - but it is not what does the
        % work, and a figure that is not on screen cannot host one (a test, or a hidden window). Run
        % either way: no dialog just means no bar and no cancel button.
        dlg = [];
        try, dlg = uiprogressdlg(fig, 'Title', 'Diffusion map', 'Message', 'Starting…', ...
                                 'Cancelable', 'on', 'Value', 0); catch, end
        closeDlg = onCleanup(@() delete(dlg));
        try
            R = cs_tessellate(anaDir, struct('verbose', false, ...
                'progress', @(frac, msg) tessProgress(dlg, frac, msg), ...
                'cancelled', @() tessCancelled(dlg)));
        catch ME
            lblRef.Text = ['Diffusion map failed: ' ME.message]; return;
        end
        if tessCancelled(dlg)
            lblRef.Text = 'Diffusion map cancelled — nothing was saved.'; return;
        end
        if isempty(R), lblRef.Text = 'Diffusion map: no cell had enough localizations.'; return; end
        CSW = []; DD = [];
        lblRef.Text = sprintf(['Diffusion map: %d cell(s), %d tessels, median D %.3f µm²/s. Re-run the ' ...
            'mapper (Sites tab) to attach it to every site.'], numel(R), sum([R.nTessels]), ...
            median(vertcat(R.D), 'omitnan'));   % vertcat: each cell has its own number of tessels
    end

    function sp = refSigPx(e)
        % the outline σ on this site's density grid, px
        sp = cs_outline_sigma('scale', refSigNm, e.SF, 0.6);
    end

    function setRefSigma(v)
        if ~isempty(eRefSigma) && isgraphics(eRefSigma), eRefSigma.Value = v; end
        onRefSigma();
    end

    function onRefSigma()
        % A project setting: the editor redraws at it and new auto outlines use it; outlines already
        % made keep theirs until edited or regenerated. Saved with 💾 Save.
        if isempty(eRefSigma) || ~isgraphics(eRefSigma), return; end
        if eRefSigma.Value == refSigNm, return; end
        refSigNm = eRefSigma.Value;
        if ~isempty(refFoot), markRefDirty(); end
        redrawRef();
        lblRef.Text = sprintf(['Outline σ = %g nm: the editor shows the density at this scale, and the ' ...
            'auto outline (frac, maxR, ↺ Reset) uses it. Outlines already made are unchanged — ' ...
            '⟳ Regenerate all redoes every one; 💾 Save keeps the setting.'], refSigNm);
    end

    function R = onRefRegen(noAsk)
        % Every outline redone at the outline σ (cs_footprints_regenerate), then reloaded.
        R = [];
        anaDir = ensureAnaDir(); if isempty(anaDir), lblRef.Text = 'Pick a project first.'; return; end
        if nargin < 1 || ~noAsk
            n = numel(refFoot); if n == 0, n = NaN; end
            msg = sprintf(['Replace every contact-site outline with the automatic half-max outline at ' ...
                '%g nm?\n\nEach site keeps its centre and window; deleted sites stay deleted. Where a ' ...
                'centre falls outside its new outline, it moves to the outline''s peak and the site is ' ...
                'flagged ⚠ for you to review.\n\nThe current CS_footprints.mat is copied to ' ...
                'CS_footprints_before_regen_<time>.mat first.%s'], refSigNm, ...
                tern(refDirty, sprintf('\n\nUnsaved edits in this tab are DISCARDED — Save first to keep them.'), ''));
            if isfinite(n), msg = strrep(msg, 'every contact-site outline', sprintf('all %d contact-site outlines', n)); end
            c = uiconfirm(fig, msg, 'Regenerate outlines', 'Options', {'Regenerate', 'Cancel'}, ...
                'DefaultOption', 2, 'CancelOption', 2, 'Icon', 'warning');
            if ~strcmp(c, 'Regenerate'), lblRef.Text = 'Regenerate cancelled — nothing changed.'; return; end
        end
        lblRef.Text = sprintf('Regenerating every outline at %g nm…', refSigNm); drawnow;
        try, R = cs_footprints_regenerate(anaDir, struct('sigmaNm', refSigNm, 'verbose', false));
        catch ME, lblRef.Text = ['Regenerate failed: ' ME.message]; return; end
        CSW = []; DD = []; resetCSExportButton();
        onRefLoad();
        [~, bn] = fileparts(R.backup); [~, rn] = fileparts(R.report);
        lblRef.Text = sprintf(['Regenerated %d outline(s) at %g nm: median %.3f → %.3f µm². %d centre(s) ' ...
            'moved to their outline''s peak (⚠ in the list). Previous outlines: %s.mat · per-site ' ...
            'report: %s.csv. Re-run the mapper (Sites tab).'], R.n, R.sigmaNm, R.areaOld, R.areaNew, ...
            R.nMoved, tern(isempty(bn), '(none)', bn), rn);
    end

    function tessProgress(dlg, frac, msg)
        if isempty(dlg) || ~isvalid(dlg), return; end
        dlg.Value = min(max(frac, 0), 1);
        dlg.Message = sprintf('%s  (%.0f%%)', msg, 100*frac);
    end

    function tf = tessCancelled(dlg)
        tf = ~isempty(dlg) && isvalid(dlg) && dlg.CancelRequested;
    end

    function s = sigmaLine(e)
        s = '';
        if ~isfield(e,'sigmaNm') || isempty(e.sigmaNm), return; end
        if isfinite(e.sigmaNm), s = sprintf('outline made at σ %g nm', e.sigmaNm);
        else, s = 'outline σ not recorded (saved before it was; 240 nm then)'; end
        if isfinite(e.sigmaNm) && abs(e.sigmaNm - refSigNm) > 0.5, s = sprintf('%s (showing %g)', s, refSigNm); end
    end

    function s = noteLine(e)
        s = ''; if isfield(e,'note') && ~isempty(e.note), s = sprintf('\n⚠ %s', e.note); end
    end

    function onRefContrast()
        if refSelIdx>=1 && refSelIdx<=numel(refFoot), drawRefSite(refSelIdx); end
    end

    function amt = refSmoothAmt()
        amt = 0.35; if ~isempty(sldRefSmooth) && isgraphics(sldRefSmooth), amt = sldRefSmooth.Value; end
    end

    function onRefSmooth()
        % Smooth the selected contact site's outline into a clean closed curve (auto half-max ring or a
        % freehand trace). Repeated clicks smooth further. Marks the site edited so Save keeps it.
        if refSelIdx<1 || refSelIdx>numel(refFoot), return; end
        rb = refFoot(refSelIdx).refboundary;
        if isempty(rb) || size(rb,1) < 4, lblRef.Text = 'No boundary to smooth (pick a site with a footprint).'; return; end
        if exist('cs_smooth_boundary','file') ~= 2, lblRef.Text = 'cs_smooth_boundary.m not on the path.'; return; end
        rb = cs_smooth_boundary(rb, refSmoothAmt());
        refFoot(refSelIdx).refboundary = rb;
        refFoot(refSelIdx).areaUm2 = polyarea(rb(:,1),rb(:,2));
        om = 'halfmax'; if isfield(refFoot,'mode') && ~isempty(refFoot(refSelIdx).mode), om = char(refFoot(refSelIdx).mode); end
        refFoot(refSelIdx).mode = [regexprep(om,'\+smooth$','') '+smooth'];
        if isfield(refFoot,'note'), refFoot(refSelIdx).note = ''; end
        refFoot(refSelIdx).edited = true; markRefDirty();
        drawRefSite(refSelIdx); updateRefRow(refSelIdx);
        lblRef.Text = sprintf('Smoothed the contact-site boundary (strength %.2f). 💾 Save when done.', refSmoothAmt());
    end

    function redrawRef()
        if refSelIdx>=1 && refSelIdx<=numel(refFoot), drawRefSite(refSelIdx); end
    end

    function [X,Y] = refWindowLocs(e)
        % this window's density-source localizations (µm) — for the scatter overlay + radial plot
        X = []; Y = [];
        if isempty(buildTracks) || e.cellIndex<1 || e.cellIndex>numel(buildTracks), return; end
        Tc = ctTracks(); T = Tc(e.cellIndex);
        if strcmp(e.densSrc,'tracked')
            sX = reshape(T.matrix(:,:,2),[],1); sY = reshape(T.matrix(:,:,3),[],1); sF = reshape(T.matrix(:,:,1),[],1);
        else
            a = T.allSpots; sX = a.X(:); sY = a.Y(:); sF = a.FRAME(:);
        end
        fin = isfinite(sX) & isfinite(sY);
        if isinf(e.winFrames(1)) && isinf(e.winFrames(2)), inw = fin;
        else, inw = sF>=e.winFrames(1) & sF<=e.winFrames(2) & fin; end
        X = sX(inw); Y = sY(inw);
    end

    function onRefLoad()
        anaDir = ensureAnaDir(); if isempty(anaDir), lblRef.Text='Pick a project + build/load TrackStruct first.'; return; end
        if isempty(dir(fullfile(anaDir,'csIDs','*_CSsites.txt')))
            lblRef.Text='No csIDs/*_CSsites.txt — pick sites in the Contact-sites tab (Save) first.'; return; end
        % ALWAYS build the full contact-site list (every picked site), then MERGE any saved edits +
        % deletions from CS_footprints.mat onto the matching sites — so resume shows ALL sites, not just
        % the few that were edited. The density SOURCE is LOCKED to whatever the picker (Contact-sites tab) used
        % (cs_footprints_build reads windows.source); no toggle here.
        lblRef.Text='Building contact sites…'; drawnow;
        refSigNm = cs_outline_sigma(anaDir);     % the project's outline smoothing (100 nm unless saved)
        if ~isempty(eRefSigma) && isgraphics(eRefSigma), eRefSigma.Value = min(max(refSigNm, 20), 400); end
        refBoxUm = cs_neighbour_box(anaDir);     % and its neighbourhood box (1.024 µm unless saved)
        if ~isempty(eRefBox) && isgraphics(eRefBox), eRefBox.Value = min(max(refBoxUm, 0.1), 10); end
        % cs_footprints_resolve = the auto footprints with every SAVED edit and deletion merged on —
        % the same function the advisor export reads, so what is refined here is what is exported.
        try, [refFoot, rinfo] = cs_footprints_resolve(anaDir);
        catch ME, lblRef.Text=['Build error: ' ME.message]; return; end
        if isempty(refFoot), lblRef.Text='No sites found for the cells in TrackStruct.'; return; end
        refDirty = false; refViewSite = 0;
        refLockedSrc = refFoot(1).densSrc;
        if ~isempty(lblRefSrc) && isgraphics(lblRefSrc)
            lblRefSrc.Text = ['density source: ' srcLabel(refLockedSrc) '  (locked from picker)'];
        end
        nMerged = rinfo.nMerged; nDel = rinfo.nDeleted;
        siteDensCache = struct('key',{},'dens',{},'raw',{}); refNullCache = struct('key',{},'nullMax',{},'pmap',{}); refErCache = struct('key',{},'erGrid',{}); refCbar = [];
        wl = unique([refFoot.window]); ddRefWin.Items = [{'All windows'}, arrayfun(@(w) sprintf('window %d',w), wl,'uni',0)];
        ddRefWin.Value = 'All windows'; refSelIdx = 0;
        fillRefList();
        extra = ''; if nMerged>0 || nDel>0, extra = sprintf(' (resumed %d edit(s), %d deletion(s))', nMerged, nDel); end
        lblRef.Text = sprintf('%d footprint(s)%s — pick a site; adjust / draw / delete; then 💾 Save.', numel(refFoot), extra);
    end

    function fillRefList()
        if isempty(refFoot), lstRefSites.Items = {'(load first)'}; lstRefSites.ItemsData = []; refRowMap = []; refSelIdx = 0; return; end
        m = true(1, numel(refFoot));
        ex = excludedCellFiles();          % a cell excluded on the Experiment tab is not refined either
        if ~isempty(ex) && isfield(refFoot,'file'), m = m & ~ismember(string({refFoot.file}), ex); end
        if ~isempty(ddRefWin) && isgraphics(ddRefWin) && ~strcmp(ddRefWin.Value,'All windows')
            w = sscanf(ddRefWin.Value,'window %d'); m = m & ([refFoot.window]==w);
        end
        keep = find(m);
        refRowMap = keep;
        items = cell(1,numel(keep));
        for r = 1:numel(keep), items{r} = refRowLabel(refFoot(keep(r))); end
        lstRefSites.Items = items; lstRefSites.ItemsData = keep;
        % A programmatic Items reassignment does NOT fire ValueChangedFcn, so sync the selection
        % ourselves — otherwise refSelIdx keeps pointing at a now-filtered-out site and edits go astray.
        if ~isempty(keep), lstRefSites.Value = keep(1); onRefSelect(); else, refSelIdx = 0; end
    end

    function s = refRowLabel(e)
        tag = '';
        if isfield(e,'edited')  && ~isempty(e.edited)  && e.edited,  tag = [tag ' ✎']; end
        if isfield(e,'deleted') && ~isempty(e.deleted) && e.deleted, tag = [tag ' ✗del']; end
        if isfield(e,'note')    && ~isempty(e.note),                  tag = [tag ' ⚠']; end
        s = sprintf('c%d · s%d · w%d · %s%s', e.cellIndex, e.csID, e.window, tern(cs_site_near(e,'mito'),'mito','—'), tag);
    end

    function s = srcLabel(sc)
        if strcmp(char(sc),'tracked'), s = 'Tracked only'; else, s = 'All localizations'; end
    end

    function onRefSelect()
        k = lstRefSites.Value; if isempty(k) || ~isnumeric(k) || k<1 || k>numel(refFoot), return; end
        refSelIdx = k; e = refFoot(k);
        if isgraphics(eRefFrac) && isfield(e,'frac')        && ~isempty(e.frac),        eRefFrac.Value = min(max(e.frac,0.1),0.95); end
        if isgraphics(eRefMaxR) && isfield(e,'maxRadiusUm') && ~isempty(e.maxRadiusUm), eRefMaxR.Value = min(max(e.maxRadiusUm,0.1),3); end
        drawRefSite(k);
    end

    function drawRefSite(k)
        if k<1 || k>numel(refFoot), return; end
        if ~ensureTracksLoaded(), lblRef.Text='TrackStruct not loaded.'; return; end
        e = refFoot(k); SF = e.SF; g = e.grid; cUm = e.center;
        % The view you zoomed to is KEPT when the same site is redrawn (any edit, a colour-scale or
        % contrast change). Before, every redraw re-framed to the site, so zooming out to find a
        % neighbour and then pressing anything snapped straight back in.
        xl0 = axRef.XLim; yl0 = axRef.YLim;
        keepView = (k == refViewSite) && ~refKeepSpan;
        keepSpan = refKeepSpan; refKeepSpan = false;
        [Dens,Raw] = windowDens(e.cellIndex, e.winFrames, SF, g, e.densSrc, refSigPx(e));   % at the OUTLINE σ
        scaleMode = 'density (a.u.)'; if ~isempty(ddRefScale) && isgraphics(ddRefScale), scaleMode = ddRefScale.Value; end
        contrast = 1; if ~isempty(sldRefContrast) && isgraphics(sldRefContrast), contrast = sldRefContrast.Value; end
        cla(axRef);
        img = Dens; cbLab = 'density (a.u.)'; isSig = false; nullMax = [];
        if strcmp(scaleMode,'locs / bin') && ~isempty(Raw)
            img = Raw; cbLab = 'localizations / bin';
        elseif strcmp(scaleMode,'significance (p)') && ~isempty(Raw) && ~isempty(Dens)
            [pmap, nullMax] = refWindowNull(e, Raw, Dens);      % per-pixel FWER p-map (cached per window)
            if ~isempty(pmap), img = 1 - pmap; cbLab = 'significance (1 − p)'; isSig = true; end
        end
        if ~isempty(img)
            imagesc(axRef, [SF g*SF], [SF g*SF], img); colormap(axRef, turbo);
            if isSig, clim(axRef,[0 1]); else, pk = max(img(:)); if pk>0, clim(axRef,[0 contrast*pk]); end, end
            try
                if isempty(refCbar) || ~isgraphics(refCbar), refCbar = colorbar(axRef); end
                refCbar.Label.String = cbLab;
                % Creating a colorbar SILENTLY disables scroll-zoom on a uiaxes: Interactions still
                % reports zoom and pan, but the wheel does nothing (spt_refine_zoom_smoke). This is
                % why the editor could not be zoomed out. Re-arming after the colorbar exists fixes it.
                spt_axes_policy(axRef);
            catch, end
        end
        axis(axRef,'image'); axRef.YDir = 'reverse';   % Fiji's orientation: y down. Set, not left to imagesc, which only sets it with hold off
        hold(axRef,'on');
        [Lx,Ly] = refWindowLocs(e);                                          % this window's localizations (µm)
        [trk,CSm] = footTrackMembers(e.cellIndex, e.winFrames, cUm, e.refboundary);
        if ~isempty(chkRefLocs) && isgraphics(chkRefLocs) && chkRefLocs.Value && ~isempty(Lx)
            % A dot with no line through it read as an UNLINKED localization. It never was — every
            % track in the build has at least the minimum length — it belonged to a track that is not
            % a member of THIS site, and only members were drawn. On a real cell, 45 of the 69 dots
            % in one view were like that. Every other track in the window is now drawn faintly.
            drawOtherTracks(e, trk);
            scatter(axRef, Lx, Ly, 5, [1 1 1], 'filled', 'MarkerFaceAlpha',0.30, 'HitTest','off');
        end
        if ~isempty(chkRefNbr) && isgraphics(chkRefNbr) && chkRefNbr.Value, drawNeighbours(k); end
        bx = e.refboundary(:,1)+cUm(1); by = e.refboundary(:,2)+cUm(2);
        del = isfield(e,'deleted') && ~isempty(e.deleted) && e.deleted;
        bclr = [1 1 1]; if del, bclr = [1 0.35 0.35]; end                    % deleted -> red, dashed
        plot(axRef, bx, by, tern(del,'--','-'),'Color',bclr,'LineWidth',1.6,'HitTest','off');
        % Member tracks, drawn over the SAME frames as the dots and the membership test — the site's
        % window. Drawing whole tracks put line segments where no dot was shown.
        for jj = 1:numel(trk)
            x = CSm(:,jj,2)+cUm(1); y = CSm(:,jj,3)+cUm(2); ok = isfinite(x)&isfinite(y)&inWin(CSm(:,jj,1), e.winFrames);
            if nnz(ok)>=2, plot(axRef, x(ok), y(ok), '-','Color',[1 0.95 0.3 0.55],'LineWidth',0.5,'HitTest','off'); end
        end
        hb = refBoxUm/2;                                   % the neighbourhood box: the local control
        plot(axRef, cUm(1)+hb*[-1 1 1 -1 -1], cUm(2)+hb*[-1 -1 1 1 -1], ':', 'Color',[1 1 1 0.75], ...
             'LineWidth',1.1,'HitTest','off');
        plot(axRef, cUm(1), cUm(2), '+','Color',[1 0 1],'MarkerSize',13,'LineWidth',1.6,'HitTest','off');
        hold(axRef,'off');
        half = 0; if ~isempty(eRefView) && isgraphics(eRefView), half = eRefView.Value; end
        if keepView
            xlim(axRef, xl0); ylim(axRef, yl0);                        % your zoom, untouched
        elseif keepSpan
            % Opened from an outline click: same zoom level, centred on the site just opened, so
            % stepping between neighbours does not throw away the zoomed-out view you found them in.
            hx = diff(xl0)/2; hy = diff(yl0)/2;
            xlim(axRef, cUm(1) + [-hx hx]); ylim(axRef, cUm(2) + [-hy hy]);
        elseif half > 0
            xlim(axRef, cUm(1) + [-half half]); ylim(axRef, cUm(2) + [-half half]);
        else
            pad = max(0.6, 1.4*sqrt(max(e.areaUm2,eps)/pi));
            xlim(axRef,[min(bx)-pad max(bx)+pad]); ylim(axRef,[min(by)-pad max(by)+pad]);
        end
        refViewSite = k;
        spt_axes_policy(axRef);        % re-armed every draw: cheap, and nothing above may undo it
        xlabel(axRef,'x (µm)'); ylabel(axRef,'y (µm)');
        delTag = ''; if del, delTag = '  [DELETED]'; end
        titleTxt = sprintf('cell %d · site %d · win %d · %s · %.4f µm² · %d trk%s', e.cellIndex, e.csID, e.window, char(e.mode), e.areaUm2, numel(trk), delTag);
        % peak localization density (raw loc/bin) inside the site + significance (site peak vs null)
        pkLoc = NaN; if ~isempty(Raw), pkLoc = localPeak(Raw, cUm, SF, g); end
        pval = NaN;
        if isSig && ~isempty(nullMax) && ~isempty(Dens)
            pval = mean(nullMax >= localPeak(Dens, cUm, SF, g));
        end
        % nIn is the ABSOLUTE localization count inside the CURRENT boundary, reported next to the
        % percentage. It is recomputed here from e.refboundary, and EVERY refine path (frac/max-R,
        % freehand, smooth, reset, delete) ends in drawRefSite — so it follows the footprint as it is
        % edited rather than standing for whatever the auto footprint held when the site was built.
        % A percentage on its own cannot be cross-checked against the picker's loc column or against
        % nLocInside in the mapper's export; a count can.
        pctIn = NaN; idx = NaN; nIn = 0; nWin = numel(Lx); nNear = 0;
        if ~isempty(Lx)
            inb = inpolygon(Lx, Ly, bx, by); nIn = nnz(inb); pctIn = 100*nIn/max(nWin,1);
            nNear = nnz(abs(Lx-cUm(1)) <= hb & abs(Ly-cUm(2)) <= hb & ~inb);   % in the box, outside the outline
            % radial concentration: how the localizations concentrate toward the centre vs a CELL-WIDE
            % ER-uniform null (density from the localizations over ER across the whole cell, not the local FOV)
            if ~isempty(axRad) && isgraphics(axRad)
                en = []; try, en = erNullForSite(e.cellIndex, SF, g, cUm, Lx, Ly, 1.2); catch, end
                try, idx = cs_radial_plot(axRad, Lx-cUm(1), Ly-cUm(2), 1.2, pctIn, true, en); catch, end
            end
        end
        title(axRef, sprintf('%s · %d loc', titleTxt, nIn));   % set here: nIn is not known any earlier
        if ~isempty(btnRefDelete) && isgraphics(btnRefDelete)
            if del, btnRefDelete.Text = '♻ Restore site'; btnRefDelete.FontColor = [0.15 0.5 0.2];
            else,   btnRefDelete.Text = '🗑 Delete site'; btnRefDelete.FontColor = [0.75 0.1 0.1]; end
        end
        if ~isempty(lblRefInfo) && isgraphics(lblRefInfo)
            pTxt = ''; if isfinite(pval), pTxt = sprintf('\nCSR peak p = %.3g', pval); end
            lblRefInfo.Text = sprintf(['area %.4f µm²\n%d tracked track(s)\npeak %.2g loc/bin\n' ...
                '%d of %d window locs inside (%.1f%%)\n%d near (%.3f µm box)\nconcentration %.2f%s%s\n%s%s'], ...
                e.areaUm2, numel(trk), pkLoc, nIn, nWin, pctIn, nNear, refBoxUm, idx, pTxt, ...
                tern(del,'  · DELETED',''), sigmaLine(e), noteLine(e));
        end
    end

    function m = inWin(fr, wf)
        if isinf(wf(1)) && isinf(wf(2)), m = true(size(fr)); else, m = fr>=wf(1) & fr<=wf(2); end
    end

    function drawOtherTracks(e, memberCols)
        % Every non-member track with a localization in this window, as ONE faint line object (NaN
        % between tracks) — a few hundred tracks cost one graphics object rather than hundreds.
        Tc = ctTracks(); M = Tc(e.cellIndex).matrix;
        A = M(:,:,2); B = M(:,:,3);
        ok = isfinite(A) & isfinite(B) & inWin(M(:,:,1), e.winFrames);
        cols = setdiff(find(any(ok,1)), memberCols);
        xs = cell(numel(cols),1); ys = xs;
        for q = 1:numel(cols)
            j = cols(q); m = ok(:,j);
            if nnz(m) < 2, continue; end
            xs{q} = [A(m,j); NaN]; ys{q} = [B(m,j); NaN];
        end
        xs = vertcat(xs{:}); ys = vertcat(ys{:});
        if ~isempty(xs)
            plot(axRef, xs, ys, '-', 'Color',[0.85 0.85 0.85 0.35], 'LineWidth',0.4, 'HitTest','off', 'Tag','refOtherTracks');
        end
    end

    function drawNeighbours(k)
        % Outline every OTHER picked site in this cell and window, so zooming out answers "is that
        % blob already a site?". Dashed cyan, labelled with its site number; red if deleted. The
        % outline and the label are clickable and select that site.
        e = refFoot(k);
        sib = find([refFoot.cellIndex] == e.cellIndex & [refFoot.window] == e.window);
        sib(sib == k) = [];
        for q = sib(:)'
            f = refFoot(q); c = f.center(:)';
            if isempty(f.refboundary), continue; end
            dq = isfield(f,'deleted') && ~isempty(f.deleted) && f.deleted;
            clr = [0.35 0.90 1.00]; if dq, clr = [1 0.35 0.35]; end
            h = plot(axRef, f.refboundary(:,1)+c(1), f.refboundary(:,2)+c(2), '--', ...
                'Color', clr, 'LineWidth', 1.1, 'Tag', 'refNeighbour');
            h.ButtonDownFcn = @(~,~) jumpToRef(q);
            t = text(axRef, c(1), c(2), sprintf('s%d', f.csID), 'Color', clr, 'FontSize', 9, ...
                'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'Tag', 'refNeighbourLabel');
            t.ButtonDownFcn = @(~,~) jumpToRef(q);
        end
    end

    function jumpToRef(q)
        if refDrawing || q < 1 || q > numel(refFoot), return; end   % a click meant for drawpoint
        if isempty(refRowMap) || ~any(refRowMap == q)                % filtered out: show every window
            if ~isempty(ddRefWin) && isgraphics(ddRefWin), ddRefWin.Value = 'All windows'; end
            fillRefList();
        end
        refKeepSpan = true;
        lstRefSites.Value = q; onRefSelect();
    end

    function onRefView()
        % A zoom that does not depend on the mouse: half-width of the view around the site centre,
        % kept for every site you open. 0 = fit the site, as before.
        refViewSite = 0; redrawRef();
    end

    function onRefMoveCentre()
        % Move ONLY the centre. The boundary stays exactly where it is on the map, so membership, the
        % localization count and the area are all unchanged; the radial profile and the site-relative
        % coordinates are measured from the new centre. refboundary is stored RELATIVE to the centre,
        % so keeping it still means shifting it by the opposite of the move.
        if refSelIdx < 1 || refSelIdx > numel(refFoot), return; end
        lblRef.Text = 'Click where the CENTRE should be (Esc cancels) — the boundary stays where it is.'; drawnow;
        r1 = [];
        refDrawing = true; cleanup = onCleanup(@() setRefDrawing(false));
        try, r1 = drawpoint(axRef, 'Color', [1 0 1]);
        catch ME, lblRef.Text = ['Drawing unavailable here: ' ME.message]; return; end
        if isempty(r1) || ~isvalid(r1) || isempty(r1.Position)
            lblRef.Text = 'Cancelled (centre unchanged).'; try, delete(r1); catch, end; return;
        end
        newC = r1.Position(:)'; try, delete(r1); catch, end
        moveRefCentre(refSelIdx, newC);
    end

    function moveRefCentre(k, newC)
        % The edit itself, separate from the click so it can be driven without a mouse.
        e = refFoot(k); oldC = e.center(:)'; newC = newC(:)';
        refFoot(k).refboundary = e.refboundary + (oldC - newC);
        refFoot(k).center = newC;
        refFoot(k).mode = [regexprep(char(e.mode), '\+centre$', '') '+centre'];
        if isfield(refFoot,'note'), refFoot(k).note = ''; end   % you have looked at it
        refFoot(k).edited = true; markRefDirty();
        rb = refFoot(k).refboundary;
        inside = inpolygon(0, 0, rb(:,1), rb(:,2));
        drawRefSite(k); updateRefRow(k);
        lblRef.Text = sprintf('Centre moved %.0f nm; boundary, members and area unchanged.%s 💾 Save when done.', ...
            1000*hypot(newC(1)-oldC(1), newC(2)-oldC(2)), ...
            tern(inside, '', ' ⚠ The new centre is OUTSIDE the boundary — the radial profile will read as off-site.'));
    end

    function setRefDrawing(v), refDrawing = v; end

    function pk = localPeak(im, cUm, SF, g)
        % peak of a density image within a small disk (0.4 µm) about the centre
        pk = NaN; if isempty(im), return; end
        rpx = max(2, round(0.4/SF)); cc = round(cUm/SF);
        x0 = max(1,cc(1)-rpx); x1 = min(g,cc(1)+rpx); y0 = max(1,cc(2)-rpx); y1 = min(g,cc(2)+rpx);
        if x1<=x0 || y1<=y0, return; end
        sub = im(y0:y1, x0:x1); pk = max(sub(:));   % im is [row=y, col=x]
    end

    function [pmap, nullMax] = refWindowNull(e, Raw, Dens)
        % Per-window CSR Monte-Carlo null recoloured as a per-pixel FWER p-map. Scatter this window's
        % localizations uniformly within the cell-occupied region M times, record each run's PEAK
        % smoothed density (family-wise null); then p(pixel) = fraction of null peaks ≥ that pixel's
        % density, so hot (1−p→1) marks density unlikely under a random scatter. Cached per (cell,window,
        % src) since the null is a window property (independent of the drawn boundary).
        pmap = []; nullMax = [];
        if isempty(Raw) || isempty(Dens), return; end
        sp = refSigPx(e);   % the null must be smoothed like the density it is compared with
        key = sprintf('%d|%g|%g|%s|%.6g', e.cellIndex, e.winFrames(1), e.winFrames(2), e.densSrc, sp);
        for i = 1:numel(refNullCache)
            if strcmp(refNullCache(i).key,key), nullMax = refNullCache(i).nullMax; pmap = refNullCache(i).pmap; return; end
        end
        if ~isempty(lblRef) && isgraphics(lblRef), lblRef.Text = 'Computing significance (CSR Monte-Carlo)…'; drawnow; end
        mask = imfill(imdilate(Raw>=1, strel('disk',4)), 'holes');           % cell-occupied region (CSR support)
        try, [~, nullMax] = cs_mc_threshold(Raw, mask, sp, 0.05, 100); catch, nullMax = []; end
        if ~isempty(nullMax)
            sn = sort(nullMax(:)); M = numel(sn);
            b = discretize(Dens(:), [sn; inf]); b(isnan(b)) = 0;             % # null peaks ≤ each pixel
            pmap = reshape(min(max((M - b)/M, 0), 1), size(Dens));          % FWER p = fraction of null peaks ≥ pixel
            refNullCache(end+1) = struct('key',key,'nullMax',nullMax,'pmap',pmap);
        end
        if ~isempty(lblRef) && isgraphics(lblRef), lblRef.Text = 'Significance ready — hot = density unlikely under a random scatter.'; end
    end

    function onRefDelete()
        if refSelIdx<1 || refSelIdx>numel(refFoot), return; end
        cur = isfield(refFoot(refSelIdx),'deleted') && ~isempty(refFoot(refSelIdx).deleted) && refFoot(refSelIdx).deleted;
        refFoot(refSelIdx).deleted = ~cur; markRefDirty();
        drawRefSite(refSelIdx); updateRefRow(refSelIdx);
        if ~cur, lblRef.Text = sprintf('Site %d marked for deletion — 💾 Save, then re-run the mapper (Sites tab) to drop it.', refFoot(refSelIdx).csID);
        else,    lblRef.Text = sprintf('Site %d restored.', refFoot(refSelIdx).csID); end
    end

    function onRefParam()
        if refSelIdx<1 || refSelIdx>numel(refFoot), return; end
        e = refFoot(refSelIdx);
        [sp, peakR] = cs_outline_sigma('scale', refSigNm, e.SF, eRefMaxR.Value);
        Dens = windowDens(e.cellIndex, e.winFrames, e.SF, e.grid, e.densSrc, sp);
        if isempty(Dens), return; end
        fpOpts = struct('mode','halfmax','frac',eRefFrac.Value,'maxRadiusUm',eRefMaxR.Value,'boxHalfWidthUm',0.5, ...
                        'peakRadiusUm',peakR);
        % Around the site's CURRENT centre, so a centre you placed or moved is kept (Reset goes back
        % to the pick). It used to be the pick always, which undid a moved centre on any frac change.
        fp = cs_window_footprint(Dens, e.center(:)'/e.SF, e.SF, fpOpts);
        refFoot(refSelIdx).refboundary = fp.refboundary; refFoot(refSelIdx).center = fp.centerUm;
        refFoot(refSelIdx).mode = fp.mode; refFoot(refSelIdx).frac = eRefFrac.Value;
        refFoot(refSelIdx).maxRadiusUm = eRefMaxR.Value; refFoot(refSelIdx).areaUm2 = fp.areaUm2;
        refFoot(refSelIdx).sigmaNm = refSigNm; refFoot(refSelIdx).note = '';
        refFoot(refSelIdx).edited = true; markRefDirty();   % only edited footprints are saved as overrides
        drawRefSite(refSelIdx); updateRefRow(refSelIdx);
    end

    function onRefDrawCB()
        % Paper-style manual refine: click the CENTRE (drawpoint), then trace the BOUNDARY
        % (drawfreehand). The clicked point becomes the site centre; the traced polygon (µm,
        % relative to that centre) becomes the footprint. Both are stored and flagged edited.
        if refSelIdx<1 || refSelIdx>numel(refFoot), return; end
        lblRef.Text='Click the CENTRE, then press-and-drag to trace the BOUNDARY (Esc cancels)…'; drawnow;
        r1 = [];
        refDrawing = true; cleanup = onCleanup(@() setRefDrawing(false));   % neighbour outlines ignore clicks meanwhile
        try, r1 = drawpoint(axRef,'Color',[1 0 1]);
        catch ME, lblRef.Text=['Drawing unavailable here: ' ME.message]; return; end
        if isempty(r1) || ~isvalid(r1) || isempty(r1.Position)
            lblRef.Text='Cancelled (no centre placed).'; try, delete(r1); catch, end; return;
        end
        ctr = r1.Position(:)';                                        % µm centre
        r2 = [];
        try, r2 = drawfreehand(axRef,'Color',[1 0 1],'LineWidth',1.2); catch, end
        if isempty(r2) || ~isvalid(r2) || size(r2.Position,1)<3
            lblRef.Text='Cancelled (no boundary drawn).'; try, delete(r1); catch, end; try, delete(r2); catch, end; return;
        end
        pos = r2.Position; try, delete(r1); catch, end; try, delete(r2); catch, end
        refb = [pos(:,1)-ctr(1), pos(:,2)-ctr(2)];                    % µm, relative to the clicked centre
        if ~isequal(refb(1,:),refb(end,:)), refb(end+1,:) = refb(1,:); end
        if exist('cs_close_boundary','file')==2, refb = cs_close_boundary(refb); end   % round ONLY the closing seam; keep the traced shape
        refFoot(refSelIdx).center = ctr; refFoot(refSelIdx).refboundary = refb;
        refFoot(refSelIdx).mode = 'freehand'; refFoot(refSelIdx).areaUm2 = polyarea(refb(:,1),refb(:,2));
        refFoot(refSelIdx).sigmaNm = refSigNm; refFoot(refSelIdx).note = '';   % drawn on the density at this σ
        refFoot(refSelIdx).edited = true; markRefDirty();
        drawRefSite(refSelIdx); updateRefRow(refSelIdx);
        lblRef.Text='Centre + boundary set by hand. 💾 Save footprints when done.';
    end

    function onRefReset()
        if refSelIdx<1 || refSelIdx>numel(refFoot), return; end
        if isgraphics(eRefFrac),  eRefFrac.Value=0.5; end
        if isgraphics(eRefMaxR),  eRefMaxR.Value=0.6; end
        refFoot(refSelIdx).center = refFoot(refSelIdx).pickPx(:)' * refFoot(refSelIdx).SF;   % back to the pick
        onRefParam();                                   % recompute the auto (half-max) contact site
        refFoot(refSelIdx).edited = false; markRefDirty();   % back to auto -> no longer an override
        drawRefSite(refSelIdx); updateRefRow(refSelIdx);
    end

    function updateRefRow(k)
        if isempty(refRowMap), return; end
        r = find(refRowMap==k,1); if isempty(r), return; end
        it = lstRefSites.Items; if r>numel(it), return; end
        it{r} = refRowLabel(refFoot(k));
        sel = lstRefSites.Value;                 % ItemsData holds refFoot indices; preserve selection
        lstRefSites.Items = it; lstRefSites.ItemsData = refRowMap; lstRefSites.Value = sel;
    end

    function onRefSave()
        if isempty(refFoot), lblRef.Text='Nothing to save — Load / build footprints first.'; return; end
        anaDir = ensureAnaDir(); if isempty(anaDir), lblRef.Text='Pick a project first.'; return; end
        % Persist the sites you EDITED (footprint overrides) + the sites you DELETED (skip list). Unedited,
        % non-deleted sites are left out, so the mapper's auto footprint + Sites-tab maxR/frac still govern them.
        edFlag  = arrayfun(@(x) isfield(x,'edited')  && ~isempty(x.edited)  && x.edited,  refFoot);
        delFlag = arrayfun(@(x) isfield(x,'deleted') && ~isempty(x.deleted) && x.deleted, refFoot);
        CSfoot = refFoot(edFlag & ~delFlag);      % a deleted site needs no footprint override
        dd = refFoot(delFlag);
        CSdeleted = struct('file',{},'csID',{},'window',{},'pickPx',{});
        for q = 1:numel(dd)
            CSdeleted(q) = struct('file',dd(q).file,'csID',dd(q).csID,'window',dd(q).window,'pickPx',dd(q).pickPx); %#ok<AGROW>
        end
        outlineSigmaNm = refSigNm; %#ok<NASGU>    % the outline smoothing is a project setting (cs_outline_sigma)
        neighbourBoxUm = refBoxUm; %#ok<NASGU>    % and so is the neighbourhood box (cs_neighbour_box)
        try, save(fullfile(anaDir,'CS_footprints.mat'),'CSfoot','CSdeleted','outlineSigmaNm','neighbourBoxUm','-v7.3'); %#ok<NASGU>
        catch ME, lblRef.Text=['Save failed: ' ME.message]; return; end
        CSW = []; DD = []; refDirty = false;      % refinement changes the mapping -> invalidate old results
        resetCSExportButton();                    % what was exported is no longer what is saved
        nE = nnz(edFlag & ~delFlag); nD = nnz(delFlag);
        if nE==0 && nD==0
            lblRef.Text = 'No edits/deletions — saved an empty override set; the mapper (Sites tab) uses AUTO footprints for every site.';
        else
            lblRef.Text = sprintf('Saved %d edited + %d deleted site(s) to CS_footprints.mat — re-run the mapper (Sites tab) to apply.', nE, nD);
        end
    end

    % ================= Tab 5 · Sites (mapper + auto-footprint + per-site-per-window results) =================
    % Runs cs_window_mapper (headless) to assign every picked site its member tracks/localizations and
    % density metrics for its OWN time window, then lets you inspect any site: the window density backdrop,
    % the auto half-max footprint polygon, the member-track trails, and the pick. Reads csIDs/*_CSsites.txt
    % (from Tab 3) + analysis/TrackStruct.mat; writes analysis/CSW_final.mat (the file Tabs 5–6 read).
    function buildSitesTab(parent)
        g = uigridlayout(parent,[2 1],'RowHeight',{34,'1x'},'Padding',[10 10 10 10],'RowSpacing',6);
        r = uigridlayout(g,[1 12],'ColumnWidth', ...
            {180, 56,46, 40,46, 150, 54,120, 90, 52,48, '1x'},'Padding',[0 0 0 0],'ColumnSpacing',6);
        uibutton(r,'Text','▶ Run mapper','FontWeight','bold','BackgroundColor',[0.18 0.45 0.70],'FontColor','w', ...
            'Tooltip','Assign every picked site its member tracks + metrics for its time window -> analysis/CSW_final.mat. Auto contact site = half-max (maxR/frac); refined sites (Refine tab) override.', ...
            'ButtonPushedFcn',@(s,e) onRunMapper());
        uilabel(r,'Text','maxR µm','HorizontalAlignment','right');
        eMaxR = uispinner(r,'Limits',[0.1 3],'Value',0.6,'Step',0.1,'Tooltip','Auto (half-max) contact-site size cap (µm). A MERC is sub-micron.');
        uilabel(r,'Text','frac','HorizontalAlignment','right');
        eFrac = uispinner(r,'Limits',[0.1 0.95],'Value',0.5,'Step',0.05,'Tooltip','Half-max fraction of the local peak for the auto contact site.');
        lblSitesSrc = uilabel(r,'Text','density: (from picker)','FontColor',[0.3 0.3 0.45], ...
            'Tooltip','Density/enrichment source is LOCKED to what the Contact-sites picker (Contact-sites tab) used. Membership + dwell always use the tracked matrix.');
        uilabel(r,'Text','window','HorizontalAlignment','right');
        ddWinFilt = uidropdown(r,'Items',{'All windows'},'Value','All windows','ValueChangedFcn',@(s,e) fillSitesTable());
        chkUseRefined = uicheckbox(r,'Text','use refined','Value',true, ...
            'Tooltip','Apply the Refine tab''s analysis/CS_footprints.mat (per-site refined outlines + deletions). Uncheck to force the auto (maxR/frac) contact site for every site.');
        uilabel(r,'Text','≥% in','HorizontalAlignment','right','Tooltip','Show/play only member tracks with at least this % of their localizations INSIDE the contact site (dwelling vs passing-through). 0 = all members.');
        eMinPctIn = uispinner(r,'Limits',[0 100],'Value',0,'Step',5,'RoundFractionalValues',true,'ValueChangedFcn',@(s,e) onMinPctIn());
        lblSites = uilabel(r,'Text','Pick sites (Contact-sites tab), then Run mapper.','FontColor',[0.2 0.4 0.5]);
        % main: [ results table | (density inspector / track player) | member list + play ]
        mn = uigridlayout(g,[1 3],'ColumnWidth',{'1.0x','1.35x','0.62x'},'Padding',[0 0 0 0],'ColumnSpacing',8);
        % 'enrich' is gone. It read like the Monte-Carlo enrichment the detector uses and is not:
        % that one is peak-inside ÷ median-over-the-ER-mask (cs_detect.m:67,77). THIS one was
        % mean-inside ÷ mean-over-bins-that-any-localization-touched (csDensMetricOne.m:37-42,
        % occBg at cs_window_mapper.m:269) — no ER anywhere in it, and the denominator pools every
        % track in the window, so it is an ensemble footprint of many different molecules over the
        % whole window rather than anything about this site's occupancy. The number is still in
        % CSW_final.mat and cs_window_metrics.csv; it is only off the screen.
        tblSites = uitable(mn,'ColumnName',{'cell','site','win','mito','area µm²','major nm','minor nm','tracks','med D in','med D out'}, ...
            'ColumnWidth',{'auto',48,44,44,72,66,66,58,68,68}, ...
            'Tooltip',['med D in / med D out — the median ROLLING diffusion coefficient of this ' ...
                       'site''s member tracks, split by whether each localization sat inside the ' ...
                       'footprint. A track slower inside than outside is one that changed how it ' ...
                       'moves while it was there. "–" means no localization fell on that side.'], ...
            'SelectionType','row','CellSelectionCallback',@(s,e) onSiteSelect(e));
        cn = uigridlayout(mn,[2 1],'RowHeight',{'1x','1x'},'Padding',[0 0 0 0],'RowSpacing',6);
        axSite = uiaxes(cn); title(axSite,'site inspector — density + footprint (Run mapper, click a row)'); axSite.Toolbar.Visible='off';
        spt_axes_policy(axSite);
        pcS = uigridlayout(cn,[1 1],'Padding',[0 0 0 0]);          % embedded member-track player
        if exist('spt_track_movie','file')==2, sitePlayer = spt_track_movie(pcS); end
        % 8 rows for 8 children. The rolling-D axes was row 3 ('1.1x'); when it went, BOTH the count
        % and RowHeight had to shrink with it — a grid with more declared rows than children leaves a
        % dead band, and one with fewer silently invents '1x' rows that are zero pixels tall here.
        rp = uigridlayout(mn,[8 1],'RowHeight',{22,'1x',28,28,28,28,28,28},'Padding',[0 0 0 0],'RowSpacing',4);
        uilabel(rp,'Text','member tracks (click to select)','FontWeight','bold','FontColor',[0.35 0.35 0.4]);
        lstMembers = uilistbox(rp,'Items',{'—'},'ValueChangedFcn',@(s,e) onMemberSelect(), ...
            'Tooltip','Member tracks of the selected site. Click one to highlight it on the density and enable single-track play / delete.');
        % The rolling-D panel was here. Removed: it was hard to read and its per-localization estimate
        % is noisy enough that the plot invited conclusions the data does not support. The QUESTION it
        % asked — does a molecule move differently while it is at a site — is still answered, by the
        % 'med D in' / 'med D out' columns of the table above, which come from the same siteTrackD
        % split and are a number rather than a shape. siteTrackD is untouched.
        btnPlaySite = uibutton(rp,'Text','▶ Play all member tracks','ButtonPushedFcn',@(s,e) onPlaySite(), ...
            'Tooltip','Play ALL of this site''s member tracks over the raw SPT movie (each a distinct colour) with per-frame ER/mito overlay.');
        btnPlayOne = uibutton(rp,'Text','▶ Play selected track','ButtonPushedFcn',@(s,e) onPlaySiteOne(), ...
            'Tooltip','Play ONLY the track selected in the list, over the raw SPT movie.');
        btnDelTrack = uibutton(rp,'Text','🗑 Mark/unmark track for removal','FontColor',[0.75 0.1 0.1],'ButtonPushedFcn',@(s,e) onDeleteTrack(), ...
            'Tooltip','Toggle removal of the selected member track from THIS site. Marked tracks turn RED and stay pending across sites (nothing is applied yet). Click 💾 Save removals to apply them all at once.');
        btnDelSite = uibutton(rp,'Text','🗑 Mark/unmark SITE for deletion','FontColor',[0.75 0.1 0.1], ...
            'ButtonPushedFcn',@(s,e) onDeleteSite(), ...
            'Tooltip',['Toggle deletion of the SELECTED site. This writes the SAME CSdeleted list the Refine ' ...
                       'tab writes, so the two tabs cannot disagree about which sites exist — it is offered here ' ...
                       'too because this is where you inspect a site''s member tracks and decide it is not real. ' ...
                       'Applied by Save below.']);
        uibutton(rp,'Text','💾 Save removals (re-run)','ButtonPushedFcn',@(s,e) onSaveRemovals(), ...
            'Tooltip','Write ALL pending edits — track removals to analysis/CS_trackedits.mat, deleted sites to analysis/CS_footprints.mat — and re-run the mapper once.');
        % The STEP export/import buttons were here. Removed: the bridge is unused and the bundled
        % models are D-only, so they were two controls leading nowhere. tool3_contactsites/4_dwell/run_step.py,
        % cs_step_export.m and cs_step_import.m are untouched — call them directly if wanted.
    end

    function onRunMapper()
        anaDir = ensureAnaDir(); if isempty(anaDir), lblSites.Text='Pick a project + build first.'; return; end
        if isempty(dir(fullfile(anaDir,'csIDs','*_CSsites.txt')))
            lblSites.Text='No csIDs/*_CSsites.txt — pick sites in the Contact-sites tab (Save) first.'; return; end
        % density source is LOCKED to the picker's (cs_window_mapper reads windows.source); the auto
        % contact site is half-max with the maxR/frac below. Refined sites (Refine tab) override per site.
        useRef = isempty(chkUseRefined) || ~isgraphics(chkUseRefined) || chkUseRefined.Value;
        opts = struct('footprintMode','halfmax','maxRadiusUm',eMaxR.Value, ...
            'fracHalfMax',eFrac.Value,'save',true,'verbose',false,'useRefined',useRef);
        lblSites.Text='Running mapper…'; drawnow;
        try, CSW = cs_window_mapper(anaDir, opts);
        catch ME, lblSites.Text=['Mapper error: ' ME.message]; return; end
        if isempty(CSW), lblSites.Text='Mapper found no sites (no cells matched TrackStruct?).'; return; end
        stampCSWfromManifest();          % a fresh map starts unstamped - see the helper
        siteDensCache = struct('key',{},'dens',{},'raw',{}); DD = [];              % results changed -> invalidate caches
        siteAxCache = struct('uid',{},'maj',{},'min',{});
        if ~isempty(lblSitesSrc) && isgraphics(lblSitesSrc)
            lblSitesSrc.Text = ['density: ' srcLabel(CSW(1).densSrc) '  (from picker)'];
        end
        wl = unique([CSW.window]); ddWinFilt.Items = [{'All windows'}, arrayfun(@(w) sprintf('window %d',w), wl,'uni',0)];
        ddWinFilt.Value = 'All windows';
        fillSitesTable();
        % Count over the sites actually SHOWN, so every number in this label describes one set.
        shown = true(1, numel(CSW));
        exNow = excludedCellFiles();
        if ~isempty(exNow), shown = ~ismember(string({CSW.file}), exNow); end
        nMito = nnz(cs_sites_near(CSW(shown),'mito'));
        nRef = nnz(cellfun(@(m) startsWith(char(m),'refined'), {CSW(shown).footprintMode}));
        refTxt = ''; if nRef>0, refTxt = sprintf(' · %d refined', nRef); end
        % Say when rows are being withheld. A table that silently drops sites is the same failure as
        % one that silently keeps excluded ones - the reader cannot tell which set they are looking at.
        exTxt = ''; if nSitesHidden > 0
            exTxt = sprintf(' · %d hidden (cell excluded on the Experiment tab)', nSitesHidden); end
        lblSites.Text = sprintf('%d site-windows over %d window(s) · %d mito%s%s — click a row to inspect / play.', ...
            numel(CSW) - nSitesHidden, numel(wl), nMito, refTxt, exTxt);
    end

    function fillSitesTable()
        if isempty(CSW), tblSites.Data = {}; siteRowMap = []; nSitesHidden = 0; return; end
        % Excluded cells first, then the window filter, as MASKS - the old code overwrote `keep`
        % with the window's absolute indices, so any earlier filter was simply lost.
        m = true(1, numel(CSW));
        ex = excludedCellFiles();
        if ~isempty(ex), m = m & ~ismember(string({CSW.file}), ex); end
        nSitesHidden = nnz(~m);
        if ~isempty(ddWinFilt) && isgraphics(ddWinFilt) && ~strcmp(ddWinFilt.Value,'All windows')
            w = sscanf(ddWinFilt.Value,'window %d'); m = m & ([CSW.window]==w);
        end
        keep = find(m);
        siteRowMap = keep;
        % strings so counts/IDs show as integers (not 9.0000) and area/D keep sensible precision
        D = cell(numel(keep),10);
        for r = 1:numel(keep)
            e = CSW(keep(r));
            [dIn, dOut] = siteTrackD(e);
            [majNm, minNm] = siteAxesOf(e);
            D(r,:) = {e.file, sprintf('%d',e.csID), sprintf('%d',e.window), tern(cs_site_near(e,'mito'),'✓','–'), ...
                      sprintf('%.3f',e.areaUm2), fmtNm_(majNm), fmtNm_(minNm), sprintf('%d',e.nTracks), ...
                      fmtD_(dIn), fmtD_(dOut)};
        end
        tblSites.Data = D;
    end

    function onSiteSelect(e)
        if isempty(siteRowMap), return; end
        try, row = e.Indices(1); catch, return; end
        if row < 1 || row > numel(siteRowMap), return; end
        siteMemberSel = 0;                          % new site row -> clear the member-track selection
        drawSiteInspector(siteRowMap(row));
    end

    function drawSiteInspector(k)
        if k < 1 || k > numel(CSW), return; end
        if ~ensureTracksLoaded(), lblSites.Text='TrackStruct not loaded.'; return; end
        siteSelIdx = k;
        e = CSW(k); SF = e.SF; g = e.grid; cUm = e.center;
        Dens = siteDensity(e);
        cla(axSite);
        if ~isempty(Dens)
            imagesc(axSite, [SF g*SF], [SF g*SF], Dens);   % µm extent; imagesc keeps YDir reverse (image convention)
            colormap(axSite, turbo);
            pk = max(Dens(:)); if pk>0, clim(axSite,[0 pk]); end
        end
        axis(axSite,'image'); axSite.YDir = 'reverse';   % Fiji's orientation: y down. Set, not left to imagesc, which only sets it with hold off
        hold(axSite,'on');
        bx = e.refboundary(:,1)+cUm(1); by = e.refboundary(:,2)+cUm(2);       % contact-site outline, abs µm
        plot(axSite, bx, by, '-','Color',[1 1 1],'LineWidth',1.6);
        % per-track %-localization-inside + the ≥% filter (dwelling vs passing-through)
        [pctv, ninv, ntotv] = siteTrackStats(e);
        minPct = 0; if ~isempty(eMinPctIn) && isgraphics(eMinPctIn), minPct = eMinPctIn.Value; end
        keepT = true(1,numel(e.tracks)); if ~isempty(pctv), keepT = pctv >= minPct; end
        for jj = 1:numel(e.tracks)                                            % member-track trails (filtered)
            if ~keepT(jj), continue; end
            x = e.CSmatrix(:,jj,2)+cUm(1); y = e.CSmatrix(:,jj,3)+cUm(2); ok = isfinite(x)&isfinite(y);
            if nnz(ok)<2, continue; end
            if isPendRemoved(e, e.tracks(jj))                                 % marked for removal -> red
                plot(axSite, x(ok), y(ok), '-','Color',[1 0.12 0.12],'LineWidth',1.6);
            elseif e.tracks(jj)==siteMemberSel                               % highlight the selected member track
                plot(axSite, x(ok), y(ok), '-','Color',[0.1 1 1],'LineWidth',2.0);
                plot(axSite, x(ok), y(ok), 'o','Color',[0.1 1 1],'MarkerSize',3,'MarkerFaceColor',[0.1 1 1]);
            else
                plot(axSite, x(ok), y(ok), '-','Color',[1 0.95 0.3 0.55],'LineWidth',0.5);
            end
        end
        plot(axSite, cUm(1), cUm(2), '+','Color',[1 0 1],'MarkerSize',13,'LineWidth',1.6);
        hold(axSite,'off');
        pad = max(0.6, 1.4*sqrt(max(e.areaUm2,eps)/pi));
        xlim(axSite,[min(bx)-pad max(bx)+pad]); ylim(axSite,[min(by)-pad max(by)+pad]);
        xlabel(axSite,'x (µm)'); ylabel(axSite,'y (µm)');
        if minPct>0, ftag = sprintf(' · %d/%d trk ≥%g%% in', nnz(keepT), e.nTracks, minPct); else, ftag = ''; end
        % A site marked for deletion must LOOK marked, or the only feedback is a status line that the
        % next click overwrites.
        delTag = ''; if isPendDeletedSite(e), delTag = '   ✗ MARKED FOR DELETION'; end
        title(axSite, sprintf(['cell %d · site %d · win %d [%g–%g] · cloud %d locs · %d tracked (%d trk)%s' delTag], ...
            e.cellIndex, e.csID, e.window, e.winFrames(1), e.winFrames(2), e.nLocInside, e.nMemberLocs, e.nTracks, ftag));
        % member list: track · locs inside / the track's window locs (% inside), filtered by ≥% threshold
        kidx = find(keepT);
        items = cell(1,numel(kidx)); tdata = zeros(1,numel(kidx));
        for m = 1:numel(kidx)
            jj = kidx(m);
            extra = '';
            sr = stepForTrack(e.file, e.csID, e.window, e.tracks(jj));   % STEP D outside->inside, if imported
            if ~isempty(sr) && isfinite(sr.Din) && isfinite(sr.Dout), extra = sprintf(' · D %.2g→%.2g', sr.Dout, sr.Din); end
            pre = ''; if isPendRemoved(e, e.tracks(jj)), pre = '🗑 '; end   % pending removal marker
            items{m} = sprintf('%strack %d · %d/%d in (%.0f%%)%s', pre, e.tracks(jj), ninv(jj), ntotv(jj), pctv(jj), extra);
            tdata(m) = e.tracks(jj);
        end
        if isempty(items)
            if e.nTracks>0 && minPct>0
                items = {sprintf('(no member tracks ≥ %g%% inside — lower the ≥%% in filter)', minPct)};
            elseif e.nLocInside > 0
                items = {sprintf('(no tracked tracks — %d untracked locs)', e.nLocInside), 'immobile/blinking spot that', 'never linked into a curated track'};
            else
                items = {'(no localizations in footprint)'};
            end
            lstMembers.Items = items; lstMembers.ItemsData = [];
        else
            lstMembers.Items = items; lstMembers.ItemsData = tdata;   % select -> track column
            if siteMemberSel>0 && any(tdata==siteMemberSel), lstMembers.Value = siteMemberSel; end
        end
    end

    function [pct, nin, ntot] = siteTrackStats(e)
        % Per member track: locs inside the contact site / the track's localizations present in the window,
        % and the % inside. Uses the mapper-stored fields if present (older CSW re-computes from CSmatrix).
        n = numel(e.tracks); pct = zeros(1,n); nin = zeros(1,n); ntot = zeros(1,n);
        if n==0, return; end
        if isfield(e,'trackPctInside') && numel(e.trackPctInside)==n && ...
           isfield(e,'trackLocsInside') && numel(e.trackLocsInside)==n && isfield(e,'trackLocsWin') && numel(e.trackLocsWin)==n
            pct = e.trackPctInside(:)'; nin = e.trackLocsInside(:)'; ntot = e.trackLocsWin(:)'; return;
        end
        for jj = 1:n
            fr = e.CSmatrix(:,jj,1); x = e.CSmatrix(:,jj,2); y = e.CSmatrix(:,jj,3);
            inw = fr>=e.winFrames(1) & fr<=e.winFrames(2); if all(isinf(e.winFrames)), inw = isfinite(fr); end
            ntot(jj) = nnz(inw & isfinite(x) & isfinite(y));
            nin(jj)  = nnz(inpolygon(x,y,e.refboundary(:,1),e.refboundary(:,2)) & inw & isfinite(x));
        end
        pct = 100 * nin ./ max(ntot,1);
    end

    function onMinPctIn()
        if siteSelIdx>=1 && siteSelIdx<=numel(CSW), drawSiteInspector(siteSelIdx); end
    end



    function e = stepForTrack(base, csID, win, col)   % find the imported STEP result for a member track, or []
        e = [];
        if isempty(stepRes), return; end
        for q = 1:numel(stepRes)
            if stepRes(q).csID==csID && stepRes(q).window==win && stepRes(q).trackCol==col && strcmp(char(stepRes(q).file),char(base))
                e = stepRes(q); return;
            end
        end
    end

    function r = spRoot()   % repo root for the run_step.py hint
        r = fileparts(fileparts(fileparts(mfilename('fullpath'))));   % .../SPTinMatlab
    end

    function onMemberSelect()
        v = lstMembers.Value;
        if isempty(v) || ~isnumeric(v), return; end
        siteMemberSel = v;                          % track column
        drawSiteInspector(siteSelIdx);              % redraw with the highlight (keeps siteMemberSel)
    end

    function onPlaySite()
        % Play the selected site's member tracks over the raw SPT movie (one colour per track).
        if isempty(sitePlayer) || ~isstruct(sitePlayer), return; end
        if siteSelIdx < 1 || siteSelIdx > numel(CSW), lblSites.Text='Click a site row first.'; return; end
        e = CSW(siteSelIdx);
        if isempty(e.tracks)
            lblSites.Text = sprintf('Site %d has no tracked trajectories (it sits on %d untracked detections) — nothing to play.', e.csID, e.nLocInside);
            try, sitePlayer.load([],[]); catch, end; return;
        end
        % apply the ≥% inside filter: play only the dwelling member tracks
        pctv = siteTrackStats(e); minPct = 0; if ~isempty(eMinPctIn) && isgraphics(eMinPctIn), minPct = eMinPctIn.Value; end
        keptCols = e.tracks; if ~isempty(pctv), keptCols = e.tracks(pctv >= minPct); end
        if isempty(keptCols)
            lblSites.Text = sprintf('No member track has ≥ %g%% of its localizations inside — lower the ≥%% in filter.', minPct); return;
        end
        R = buildSiteR(e);
        if isempty(R)
            lblSites.Text = sprintf('Raw SPT movie not found for cell %s — cannot play (set the project''s spt/ folder).', e.file); return;
        end
        try, sitePlayer.load(R, unique(keptCols(:)')); catch ME, lblSites.Text = ['Player error: ' ME.message]; return; end
        lblSites.Text = sprintf('Playing site %d: %d of %d member track(s) (≥%g%% inside) over %s.', e.csID, numel(keptCols), numel(e.tracks), minPct, e.file);
    end

    function onPlaySiteOne()
        % Play ONLY the member track selected in the list, over the raw SPT movie.
        if isempty(sitePlayer) || ~isstruct(sitePlayer), return; end
        if siteSelIdx < 1 || siteSelIdx > numel(CSW), lblSites.Text='Click a site row first.'; return; end
        if siteMemberSel < 1, lblSites.Text='Click a member track in the list first.'; return; end
        e = CSW(siteSelIdx);
        R = buildSiteR(e, siteMemberSel);
        if isempty(R), lblSites.Text = sprintf('Cannot play track %d (raw SPT movie for %s not found).', siteMemberSel, e.file); return; end
        try, sitePlayer.load(R, unique(R.trackId(:)')); catch ME, lblSites.Text = ['Player error: ' ME.message]; return; end
        lblSites.Text = sprintf('Playing track %d only, at site %d over %s.', siteMemberSel, e.csID, e.file);
    end

    function onDeleteTrack()
        % TOGGLE the selected member track's removal — kept in a pending set (across sites), marked RED
        % in the list + on the density, and NOT applied until 💾 Save removals writes them all + re-runs.
        if siteSelIdx < 1 || siteSelIdx > numel(CSW), lblSites.Text='Click a site row first.'; return; end
        if siteMemberSel < 1, lblSites.Text='Click a member track in the list to mark it.'; return; end
        e = CSW(siteSelIdx);
        ppx = e.center/e.SF; if isfield(e,'pickPx') && numel(e.pickPx)==2, ppx = e.pickPx; end   % original detection pick
        dup = arrayfun(@(x) strcmp(x.file,e.file)&&x.csID==e.csID&&x.window==e.window&&x.trackCol==siteMemberSel, pendExcl);
        if any(dup), pendExcl(dup) = []; act = 'unmarked';
        else, pendExcl(end+1) = struct('file',e.file,'csID',e.csID,'window',e.window,'pickPx',ppx,'trackCol',siteMemberSel); act = 'marked for removal'; end
        drawSiteInspector(siteSelIdx);
        lblSites.Text = sprintf('Track %d %s at site %d · %d track(s) pending. Click 💾 Save removals to apply all.', siteMemberSel, act, e.csID, numel(pendExcl));
    end

    function onDeleteSite()
        % Mark/unmark the SELECTED site for deletion. Deliberately writes the SAME CSdeleted list the
        % Refine tab writes, rather than a second mechanism — the mapper already skips those sites,
        % so one list means one truth about which sites exist.
        if isempty(CSW) || siteSelIdx < 1 || siteSelIdx > numel(CSW)
            lblSites.Text = 'Select a site first.'; return;
        end
        e = CSW(siteSelIdx);
        ppx = []; if isfield(e,'pickPx'), ppx = e.pickPx; end
        dup = arrayfun(@(x) strcmp(x.file,e.file)&&x.csID==e.csID&&x.window==e.window, pendDelSite);
        if any(dup), pendDelSite(dup) = []; act = 'unmarked';
        else, pendDelSite(end+1) = struct('file',e.file,'csID',e.csID,'window',e.window,'pickPx',ppx); act = 'marked for DELETION'; end
        drawSiteInspector(siteSelIdx);
        lblSites.Text = sprintf('Site %d %s · %d site(s) and %d track(s) pending. 💾 Save removals to apply.', ...
            e.csID, act, numel(pendDelSite), numel(pendExcl));
    end

    function [dIn, dOut, perTrk] = siteTrackD(e)
        % Each member track's ROLLING D, split by whether the localization sat inside this site.
        %
        % This is the question the tab exists for — does a molecule move differently while it is at a
        % contact site — and it is answerable from what is already stored: Tracks(k).Dt is one
        % diffusion estimate per localization, CSmatrix is those same localizations relative to the
        % site centre, and refboundary is the footprint. Same rows, same columns, so the mask lines up
        % without re-deriving anything.
        %
        % Returns the POOLED medians (for the table) and a per-track struct (for the plot). NaN where
        % a track has no localization on one side — a track fully inside has no 'out' value, and
        % inventing one would read as a measured zero.
        dIn = NaN; dOut = NaN;
        perTrk = struct('col',{},'dIn',{},'dOut',{},'nIn',{},'nOut',{},'t',{},'d',{},'in',{});
        if isempty(e) || ~isfield(e,'tracks') || isempty(e.tracks), return; end
        if isempty(buildTracks) || e.cellIndex < 1 || e.cellIndex > numel(buildTracks), return; end
        T = buildTracks(e.cellIndex);
        if ~isfield(T,'Dt') || isempty(T.Dt), return; end
        cols = e.tracks(:)';
        if max(cols) > size(T.Dt,2), return; end

        bx = e.refboundary(:,1); by = e.refboundary(:,2);      % µm, relative to the site centre
        allIn = []; allOut = [];
        for q = 1:numel(cols)
            n  = min(size(T.Dt,1), size(e.CSmatrix,1));
            d  = T.Dt(1:n, cols(q));
            x  = e.CSmatrix(1:n, q, 2); y = e.CSmatrix(1:n, q, 3);
            fr = e.CSmatrix(1:n, q, 1);
            ok = isfinite(d) & isfinite(x) & isfinite(y);
            if ~any(ok), continue; end
            in = false(size(ok));
            in(ok) = inpolygon(x(ok), y(ok), bx, by);
            di = d(ok &  in); do_ = d(ok & ~in);
            perTrk(end+1) = struct('col',cols(q), ...
                'dIn', med0(di), 'dOut', med0(do_), 'nIn', numel(di), 'nOut', numel(do_), ...
                't', fr(ok), 'd', d(ok), 'in', in(ok)); %#ok<AGROW>
            allIn = [allIn; di]; allOut = [allOut; do_]; %#ok<AGROW>
        end
        dIn = med0(allIn); dOut = med0(allOut);
    end

    function v = med0(x)
        x = x(isfinite(x)); if isempty(x), v = NaN; else, v = median(x); end
    end

    function s = fmtD_(v)
        if ~isfinite(v), s = '–'; else, s = sprintf('%.3f', v); end
    end

    function tf = isPendDeletedSite(e)
        tf = ~isempty(pendDelSite) && ...
             any(arrayfun(@(x) strcmp(x.file,e.file)&&x.csID==e.csID&&x.window==e.window, pendDelSite));
    end

    function tf = isPendRemoved(e, col)   % is this member track marked (pending) for removal?
        tf = ~isempty(pendExcl) && any(arrayfun(@(x) strcmp(x.file,e.file)&&x.csID==e.csID&&x.window==e.window&&x.trackCol==col, pendExcl));
    end

    function onSaveRemovals()
        % Write ALL pending removals into CS_trackedits.mat (merged) and re-run the mapper once to apply.
        if isempty(pendExcl) && isempty(pendDelSite)
            lblSites.Text='Nothing marked — mark a track or a site for removal first (🗑).'; return; end
        anaDir = ensureAnaDir(); if isempty(anaDir), return; end
        % whole-site deletions first, MERGED into whatever Refine already wrote
        nSite = numel(pendDelSite);
        if nSite > 0
            ff = fullfile(anaDir,'CS_footprints.mat');
            CSfoot = struct([]); CSdeleted = struct('file',{},'csID',{},'window',{},'pickPx',{});
            if isfile(ff)
                try, Lf=load(ff);
                    if isfield(Lf,'CSfoot'), CSfoot = Lf.CSfoot; end
                    if isfield(Lf,'CSdeleted') && ~isempty(Lf.CSdeleted), CSdeleted = Lf.CSdeleted; end
                catch, end
            end
            for q = 1:nSite
                r = pendDelSite(q);
                dup = arrayfun(@(x) strcmp(x.file,r.file)&&x.csID==r.csID&&x.window==r.window, CSdeleted);
                if ~any(dup), CSdeleted(end+1) = r; end %#ok<AGROW>
            end
            outlineSigmaNm = cs_outline_sigma(anaDir); %#ok<NASGU>   % keep the Refine settings when rewriting
            neighbourBoxUm = cs_neighbour_box(anaDir); %#ok<NASGU>
            try, save(ff,'CSfoot','CSdeleted','outlineSigmaNm','neighbourBoxUm','-v7.3'); %#ok<NASGU>
            catch ME, lblSites.Text=['Save failed: ' ME.message]; return; end
            pendDelSite(:) = [];
        end
        if isempty(pendExcl)
            lblSites.Text = sprintf('Deleted %d site(s) → re-running the mapper…', nSite); drawnow;
            onRunMapper(); return;
        end
        f = fullfile(anaDir,'CS_trackedits.mat');
        CSexclude = struct('file',{},'csID',{},'window',{},'pickPx',{},'trackCol',{});
        if isfile(f), try, L=load(f); if isfield(L,'CSexclude'), CSexclude=L.CSexclude; end, catch, end, end
        for q = 1:numel(pendExcl)
            r = pendExcl(q);
            dup = arrayfun(@(x) strcmp(x.file,r.file)&&x.csID==r.csID&&x.window==r.window&&x.trackCol==r.trackCol, CSexclude);
            if ~any(dup), CSexclude(end+1) = r; end %#ok<AGROW>
        end
        try, save(f,'CSexclude','-v7.3'); catch ME, lblSites.Text=['Save failed: ' ME.message]; return; end
        np = numel(pendExcl); pendExcl(:) = [];
        lblSites.Text = sprintf('Saved %d track removal(s) + %d site deletion(s) → re-running the mapper…', np, nSite); drawnow;
        onRunMapper();   % rebuild CSW_final.mat once, without every removed track
    end

    function R = buildSiteR(e, onlyCols)
        % Build a spt_track_movie R struct from a site's member tracks (all, or only onlyCols). CSmatrix
        % is µm RELATIVE to the site centre → absolute µm (+centre) → raw-movie pixels (x = X/px + 1,
        % px being THIS cell's pixel size, which need not match the rest of the project).
        if nargin<2, onlyCols = []; end
        R = [];
        [sp,er,mi] = matchedPaths(e.file);
        if isempty(sp) || ~isfile(sp), return; end
        pxc = trackPx(e.cellIndex);
        dtc = trackDt(e.cellIndex); secs = secsMode();
        cx = e.center(1); cy = e.center(2);
        xAll=[]; yAll=[]; fAll=[]; idAll=[];
        for jj = 1:numel(e.tracks)
            if ~isempty(onlyCols) && ~ismember(e.tracks(jj), onlyCols), continue; end
            fr = e.CSmatrix(:,jj,1); x = e.CSmatrix(:,jj,2)+cx; y = e.CSmatrix(:,jj,3)+cy;
            keep = isfinite(x) & isfinite(y) & isfinite(fr);
            if ~any(keep), continue; end
            if secs, f0 = round(fr(keep)/max(dtc,eps)); else, f0 = round(fr(keep)); end
            xAll = [xAll; x(keep)/pxc + 1]; yAll = [yAll; y(keep)/pxc + 1]; %#ok<AGROW>
            fAll = [fAll; f0(:)]; idAll = [idAll; e.tracks(jj)*ones(nnz(keep),1)]; %#ok<AGROW>
        end
        if isempty(xAll), return; end
        csPx = [];   % contact-site outline in raw-movie pixels (same µm->px map) — overlaid via the player's CS toggle
        if isfield(e,'refboundary') && size(e.refboundary,1)>=3
            csPx = [(e.refboundary(:,1)+cx)/pxc + 1, (e.refboundary(:,2)+cy)/pxc + 1];
        end
        base = e.file;
        R = struct('base',base,'sptPath',sp,'erPath',er,'mitoPath',mi,'segEvery',maskK(), ...
                   'x',xAll,'y',yAll,'frame',fAll,'trackId',idAll,'csPolyPx',csPx, ...
                   'detFcn',@() cellDets(base, pxc));
    end

    function Dens = siteDensity(e)
        % AT THE OUTLINE σ, like the Refine editor. Omitting it falls back to the picker's 8 px —
        % 0.24 µm of smoothing on this data — which both blurs the map and drags its peak toward the
        % centre of mass of whatever surrounds the site, so the outline stops sitting on the peak it
        % was drawn from and the same site looks different on two tabs.
        Dens = windowDens(e.cellIndex, e.winFrames, e.SF, e.grid, e.densSrc, refSigPx(e));
    end

    function [Dens, Raw] = windowDens(ci, winFrames, SF, grid, src, sigPx)
        % Smoothed density + raw counts for a window (cached per cell/window/src/grid/σ). Raw feeds the
        % locs/bin colour scale and the significance (Monte-Carlo) null. sigPx defaults to the
        % picker's 8 px; the Refine editor passes the outline σ (refSigPx).
        if nargin < 6 || isempty(sigPx), sigPx = 8; end
        Dens = []; Raw = [];
        if isempty(buildTracks) || ci < 1 || ci > numel(buildTracks), return; end
        % The key carries the exclusions stamp, so a track rejected on the QC tab changes the density.
        % ctTracks() runs FIRST: it is what refreshes the stamp, and looking up with the previous one
        % would hand back the density from before the rejection.
        Tc = ctTracks(); T = Tc(ci);
        key = sprintf('%d|%g|%g|%s|%d|%s|%.6g', ci, winFrames(1), winFrames(2), src, grid, ctCacheKey, sigPx);
        for i = 1:numel(siteDensCache)
            if strcmp(siteDensCache(i).key,key), Dens = siteDensCache(i).dens; Raw = siteDensCache(i).raw; return; end
        end
        if strcmp(src,'tracked')
            sX = reshape(T.matrix(:,:,2),[],1); sY = reshape(T.matrix(:,:,3),[],1); sF = reshape(T.matrix(:,:,1),[],1);
        else
            a = T.allSpots; sX = a.X(:); sY = a.Y(:); sF = a.FRAME(:);
        end
        try, [Raw,Dens] = cs_window_density(sX,sY,sF, winFrames(1), winFrames(2), SF, grid, grid, sigPx); catch, Dens = []; Raw = []; end
        if ~isempty(Dens), siteDensCache(end+1) = struct('key',key,'dens',Dens,'raw',Raw); end   % never cache a transient failure
    end

    function erGrid = erGridForCell(ci, g)
        % Cell ER support (occupancy>0 = ER present in ≥1 sampled frame) resampled to the g×g density
        % grid as a logical mask. Cached per (cell,g). Registration is internally consistent with the
        % density: the seg and the density grid both span the full FOV, so imresize aligns them, and
        % downstream we index it with the SAME round(µm/SF) transform the density uses.
        erGrid = [];
        if isempty(buildTracks) || ci<1 || ci>numel(buildTracks), return; end
        key = sprintf('%d|%d', ci, g);
        for i = 1:numel(refErCache), if strcmp(refErCache(i).key,key), erGrid = refErCache(i).erGrid; return; end, end
        occ = [];
        try, s = occupancyFor(char(buildTracks(ci).file)); occ = s.er; catch, end
        if isempty(occ), return; end
        try, erGrid = imresize(occ > 0, [g g], 'nearest'); catch, erGrid = []; end
        if ~isempty(erGrid), refErCache(end+1) = struct('key',key,'erGrid',erGrid); end
    end

    function en = erNullForSite(ci, SF, g, cUm, Lx, Ly, Rwin)
        % Cell-wide ER-uniform null for the radial plot (replaces the disk-uniform baseline): the
        % expected radial count IF this loc set were spread uniformly over ALL the cell's ER at the
        % cell-average density. rho = (locs over ER, cell-wide) / (total cell ER area); Acum(r) = ER
        % area within r of the site centre. Both from the cell ER mask on the density grid.
        en = [];
        erGrid = erGridForCell(ci, g);
        if isempty(erGrid) || ~any(erGrid(:)), return; end
        px2 = SF^2;
        A_ER_cell = nnz(erGrid) * px2;                       % total cell ER area (µm²)
        nOnER = 0;                                           % this loc set's localizations that land on ER
        if ~isempty(Lx)
            col = round(Lx(:)/SF); row = round(Ly(:)/SF);
            ok = isfinite(col) & isfinite(row) & col>=1 & col<=g & row>=1 & row<=g;
            if any(ok), nOnER = nnz(erGrid(sub2ind([g g], row(ok), col(ok)))); end
        end
        rho = nOnER / max(A_ER_cell, eps);                   % localizations per µm² of ER, cell-wide
        [er, ec] = find(erGrid);                             % row=Y px, col=X px of every ER pixel
        dpx = hypot(ec*SF - cUm(1), er*SF - cUm(2));         % µm distance of each ER px to the site centre
        ds  = sort(dpx(dpx <= Rwin));                        % only ER px within the window matter for A_ER(r)
        rVec = linspace(0, Rwin, 60)';
        Acum = arrayfun(@(rr) sum(ds <= rr), rVec) * px2;    % ER area (µm²) within each radius of the centre
        if rho <= 0 || Acum(end) <= 0, return; end           % no ER density / no ER near this site -> disk-null fallback
        en = struct('r', rVec, 'Acum', Acum, 'rho', rho);
    end

    function [tracks, CSmatrix] = footTrackMembers(ci, winFrames, center, refb)
        % Live tracked-membership preview for the Refine editor (same test the mapper uses).
        tracks = []; CSmatrix = [];
        if isempty(buildTracks) || ci < 1 || ci > numel(buildTracks), return; end
        Tc = ctTracks(); M = Tc(ci).matrix; Frame = M(:,:,1); A = M(:,:,2); B = M(:,:,3);
        Ar = A-center(1); Br = B-center(2); okxy = isfinite(A)&isfinite(B);
        inP = false(size(A)); inP(okxy) = inpolygon(Ar(okxy), Br(okxy), refb(:,1), refb(:,2));
        if isinf(winFrames(1))&&isinf(winFrames(2)), inW = true(size(Frame)); else, inW = Frame>=winFrames(1)&Frame<=winFrames(2); end
        mn = inP & inW & okxy; tracks = find(sum(mn,1));
        CSmatrix = cat(3, Frame(:,tracks), A(:,tracks)-center(1), B(:,tracks)-center(2));
    end

    % ================= Tab 6 · Dwell (residence times + per-window escape rate k_out(w)) =================
    function [majNm, minNm] = siteAxesOf(e)
        % THE SITE'S SHAPE, as the published figure reports it: the full lengths of a 2-sigma
        % ellipse fitted to the localizations INSIDE the outline, in nanometres. Fitted to the
        % localizations and not to the outline polygon, because the polygon is a contour of a
        % smoothed density and its shape follows the smoothing; the localizations are the
        % measurement. Cached per site — it needs the build matrix, and this table redraws often.
        majNm = NaN; minNm = NaN;
        if isempty(e) || ~isfield(e,'siteUID'), return; end
        k = e.siteUID;
        j = find([siteAxCache.uid] == k, 1);
        if ~isempty(j), majNm = siteAxCache(j).maj; minNm = siteAxCache(j).min; return; end
        if isempty(buildTracks), return; end
        try
            L = cs_diffusion_landscape(e, buildTracks, [], struct('nSigma',2));
            majNm = L.majorNm; minNm = L.minorNm;
        catch
        end
        siteAxCache(end+1) = struct('uid',k,'maj',majNm,'min',minNm); %#ok<AGROW>
    end

    function s2 = fmtNm_(v)
        if ~isfinite(v), s2 = '—'; else, s2 = sprintf('%.0f', v); end
    end

    function buildLandscapeTab(parent)
        % THE 2D DIFFUSION LANDSCAPE of one contact site — the figure Obara et al. (Nature 626:169,
        % Extended Data Fig. 9) use to show sub-domain structure: where the molecule was, the site
        % outline with an ellipse fitted to it, and the same localizations coloured by their own
        % local D. A slow core inside a faster surround is the thing this view is for.
        g = uigridlayout(parent,[2 1],'RowHeight',{34,'1x'},'Padding',[10 10 10 10],'RowSpacing',6);
        r = uigridlayout(g,[1 11],'ColumnWidth',{150, 70, 70, 96, 72, 56, 78, 136, 116, 140, '1x'}, ...
            'Padding',[0 0 0 0],'ColumnSpacing',6);
        uibutton(r,'Text','▶ Load sites','FontWeight','bold','BackgroundColor',[0.18 0.45 0.70], ...
            'FontColor','w','Tag','landLoad','ButtonPushedFcn',@(s,e) onLandLoad(), ...
            'Tooltip','Read the mapped sites and the tessellation, and list every site with a D per localization.');
        uilabel(r,'Text','ellipse σ','HorizontalAlignment','right');
        landSig = uispinner(r,'Limits',[0.5 3],'Value',2,'Step',0.5,'Tag','landSig', ...
            'ValueDisplayFormat','%.1f','ValueChangedFcn',@(s,e) drawLandscape(), ...
            'Tooltip',['Half-axes of the fitted ellipse, in standard deviations of the ' ...
                       'localizations inside the outline. 2σ covers ~86%% of a 2D Gaussian and so ' ...
                       'runs larger than a density contour; the published axis lengths are nearer ' ...
                       '1σ. The fit is to the LOCALIZATIONS, not to the outline polygon, because ' ...
                       'the polygon is a contour of a smoothed density and follows the smoothing.']);
        landLocal = uicheckbox(r,'Text','site-local','Value',true,'Tag','landLocal', ...
            'ValueChangedFcn',@(s,e) drawLandscape(), ...
            'Tooltip',['Tessellate THIS SITE''S localizations instead of reading the cell-wide ' ...
                       'diffusion map. cs_tessellate seeds one tessel per 30 localizations across ' ...
                       'the whole cell, which on this data is ~0.6 µm per tessel against contact ' ...
                       'sites of 0.2-0.4 µm — the site then sits inside ONE tessel and its D is a ' ...
                       'single flat number averaged mostly over its surroundings. Off gives that ' ...
                       'cell-wide D, which is the right one when you want it on the same footing ' ...
                       'as the neighbourhood comparison.']);
        uilabel(r,'Text','locs/tessel','HorizontalAlignment','right');
        landPer = uispinner(r,'Limits',[5 200],'Value',30,'Step',5,'Tag','landPer', ...
            'RoundFractionalValues',true,'ValueChangedFcn',@(s,e) drawLandscape(), ...
            'Tooltip',['Target localizations per site-local tessel. Fewer gives finer structure ' ...
                       'and noisier D — each tessel''s D is a mean over that many steps, so the ' ...
                       'relative error goes as 1/sqrt(n). Below about 10 the map is mostly noise.']);
        landShowT = uicheckbox(r,'Text','tessels','Value',false,'Tag','landShowT', ...
            'ValueChangedFcn',@(s,e) drawLandscape(), ...
            'Tooltip',['Outline the tessels the diffusion map is built from. Every localization in ' ...
                       'a tessel carries that tessel''s single D, so this map is piecewise constant ' ...
                       'and these are the pieces — worth showing at least once, because a smooth-' ...
                       'looking colour gradient across a site may be two tessels and nothing more.']);
        uibutton(r,'Text','🔬 Diffusion map','Tag','landTess','ButtonPushedFcn',@(s,e) onLandTess(), ...
            'Tooltip',['Compute the per-localization diffusion map for every cell, if it has not ' ...
                       'been run. This is the same action as 🔬 Diffusion map on the Refine tab — ' ...
                       'the colour axis here has nothing to show without it.']);
        uibutton(r,'Text','📐 Axes to CSV','Tag','landCsv','ButtonPushedFcn',@(s,e) onLandCsv(), ...
            'Tooltip','Major/minor axis (nm), area, n_loc and median D for EVERY site, with its condition — the input for the axis-length and D panels.');
        uibutton(r,'Text','🖼 Export this figure','Tag','landPng','ButtonPushedFcn',@(s,e) onLandPng(), ...
            'Tooltip','Write the two panels as a 300-dpi PNG, sized for a slide.');
        landLbl = uilabel(r,'Text','Run the mapper, then Load sites. Needs the tessellation (Build & QC).', ...
            'FontColor',[0.2 0.4 0.5]);
        mn = uigridlayout(g,[1 2],'ColumnWidth',{216,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',8);
        landList = uilistbox(mn,'Items',{'(load first)'},'Tag','landList', ...
            'ValueChangedFcn',@(s,e) drawLandscape());
        pn = uigridlayout(mn,[1 2],'ColumnWidth',{'1x','1x'},'Padding',[0 0 0 0],'ColumnSpacing',8);
        pa = uipanel(pn,'BorderType','none'); landAxA = uiaxes(pa); landAxA.Tag='landA';
        pb = uipanel(pn,'BorderType','none'); landAxB = uiaxes(pb); landAxB.Tag='landB';
        title(landAxA,'localization probability'); title(landAxB,'2D D_{eff} per localization');
        spt_axes_policy([landAxA landAxB]);
    end

    function onLandLoad()
        anaDir = ensureAnaDir(); if isempty(anaDir), landLbl.Text='Pick a project first.'; return; end
        if ~ensureCSWloaded(), landLbl.Text='Run the mapper (Sites tab) first.'; return; end
        if ~ensureTracksLoaded(), landLbl.Text='Load the build first.'; return; end
        landTS = [];
        try, landTS = cs_tessellate('load', anaDir); catch, end
        if isempty(landTS)
            landLbl.Text = ['No tessellation in this project — it is what gives each localization ' ...
                            'its own D. Press 🔬 Diffusion map (or the one on the Refine tab), ' ...
                            'then Load sites again.'];
            return
        end
        keep = landKeep();
        landRows = find(keep);
        it = cell(1,numel(landRows));
        for q = 1:numel(landRows)
            e = CSW(landRows(q));
            it{q} = sprintf('%s · site %d · w%d%s', shortName(e.file), e.csID, e.window, ...
                tern(cs_site_near(e,'mito'),' · mito',''));
        end
        if isempty(it), it = {'(no sites)'}; end
        landList.Items = it; landList.ItemsData = 1:numel(it);
        landLbl.Text = sprintf('%d site(s) · tessellation over %d cell(s)', numel(landRows), numel(landTS));
        drawLandscape();
    end

    function k = landKeep()
        % Cells the Experiment tab excludes are not listed here either. This was a stub that kept
        % every site, so the Landscape offered all 556 of a 16-cell project when the person had
        % selected 4 cells (95 sites) — the same defect the Sites and Dwell tabs had.
        k = true(1, numel(CSW));
        if isempty(CSW), return; end
        ex = excludedCellFiles();
        if ~isempty(ex), k = k & ~ismember(string({CSW.file}), ex); end
        if isfield(CSW,'excluded')          % and the stamped copy, when the manifest is not loaded
            k = k & ~arrayfun(@(z) ~isempty(z.excluded) && logical(z.excluded), CSW);
        end
    end

    function L = landCurrent()
        L = [];
        if isempty(CSW) || isempty(landRows) || isempty(landList) || ~isgraphics(landList), return; end
        q = landList.Value; if isempty(q) || ~isnumeric(q) || q > numel(landRows), return; end
        o = struct('nSigma', landSig.Value);
        o.local = isempty(landLocal) || ~isgraphics(landLocal) || landLocal.Value;
        if ~isempty(landPer) && isgraphics(landPer), o.locsPerTessel = landPer.Value; end
        o.sigmaUm = locPrecUm();
        eSel = CSW(landRows(q));
        try, o.dens = windowDens(eSel.cellIndex, eSel.winFrames, eSel.SF, eSel.grid, ...
                eSel.densSrc, refSigPx(eSel)); catch, end     % the outline σ, as Refine uses
        L = cs_diffusion_landscape(CSW(landRows(q)), buildTracks, landTS, o);
        landCur = L;
    end

    function drawLandscape()
        if isempty(landAxA) || ~isgraphics(landAxA), return; end
        L = landCurrent();
        cla(landAxA); cla(landAxB);
        if isempty(L) || L.nLoc < 3
            text(landAxA, 0.5, 0.5, 'select a site', 'Units','normalized','HorizontalAlignment','center');
            return
        end
        % (a) the probability map, with the outline and the ellipse over it
        % BOTH PANELS IN ABSOLUTE MICRONS, the frame the density map is already in and that every
        % other panel of this app plots on. Drawing the map in one frame and the outline in another
        % is what put the site off the density peak.
        c = L.centre;
        vAbs = L.view + [c(1) c(1) c(2) c(2)];
        hold(landAxA,'on');
        if ~isempty(L.dens) && ~isempty(L.densExtent)
            imagesc(landAxA, L.densExtent, L.densExtent, L.dens); colormap(landAxA, turbo);
            pk = max(L.dens(:)); if pk > 0, clim(landAxA, [0 0.7*pk]); end
        end
        plot(landAxA, [L.bx; L.bx(1)]+c(1), [L.by; L.by(1)]+c(2), 'w--', 'LineWidth', 1.6);
        plot(landAxA, L.ex+c(1), L.ey+c(2), 'w-', 'LineWidth', 1.1);
        hold(landAxA,'off'); landFrame(landAxA, vAbs);
        title(landAxA, sprintf('localization probability · %d locs', L.nLoc));
        % (b) the same localizations, coloured by their own D
        hold(landAxB,'on');
        d = L.D; d(~isfinite(d)) = L.clim(1);
        if ~isempty(landShowT) && isgraphics(landShowT) && landShowT.Value && ~isempty(L.tess)
            for q = 1:numel(L.tess)
                plot(landAxB, L.tess(q).xy(:,1)+c(1), L.tess(q).xy(:,2)+c(2), '-', ...
                    'Color',[0.35 0.35 0.4 0.55], 'LineWidth',0.7);
            end
        end
        scatter(landAxB, L.x+c(1), L.y+c(2), 16, d, 'filled');
        colormap(landAxB, 'parula'); caxis(landAxB, L.clim); %#ok<CAXIS>
        cb = colorbar(landAxB); cb.Label.String = 'D_{eff} (\mum^2/s)';   % a literal string: no sprintf, no escape
        plot(landAxB, [L.bx; L.bx(1)]+c(1), [L.by; L.by(1)]+c(2), 'r--', 'LineWidth', 1.6);
        hold(landAxB,'off'); landFrame(landAxB, vAbs);
        % '\mu' NOT '\mu': sprintf stops at the unknown escape \m and throws away the rest of the
        % format, leaving one placeholder — three arguments then recycle it and the title prints
        % three times over itself. Double the backslash so sprintf emits a literal \mu for TeX.
        title(landAxB, sprintf('D_{eff} · median %.3f \\mum^2/s (%d of %d with D)', ...
            L.medianD, L.nWithD, L.nLoc));
        xlabel(landAxA,'x (\mum)'); ylabel(landAxA,'y (\mum)');
        xlabel(landAxB,'x (\mum)');
        dFloor = locPrecUm()^2 / max(getf2(CSW(landRows(landList.Value)),'dt',0.02), eps);
        warn = '';
        if isfinite(L.medianD) && L.medianD <= dFloor
            warn = sprintf('  ⚠ at/below the noise floor (%.3f µm²/s) — immobile within precision', dFloor);
        end
        landLbl.Text = sprintf(['major %.0f nm · minor %.0f nm (%.1fσ) · area %.4f µm² · ' ...
            '%d locs · %s · median D %.3f µm²/s%s'], L.majorNm, L.minorNm, landSig.Value, ...
            L.areaUm2, L.nLoc, L.tessSource, L.medianD, warn);
    end

    function u = locPrecUm()
        % The localization precision the noise subtraction uses, from the header field — it sets a
        % hard floor on D (sigma^2/dt) and quoting a D below that floor is quoting noise.
        u = 0.03;
        try, if ~isempty(eCalPrec) && isgraphics(eCalPrec) && eCalPrec.Value > 0
            u = eCalPrec.Value/1000;
        end, catch, end
    end

    function landFrame(ax, v)
        % NOT axis(ax,'image') followed by axis(ax,v): 'image' is 'equal' + 'tight', and the tight
        % part re-fits the limits to the data on the next draw, so the view set a line later was
        % thrown away and the whole cell was shown instead of the site. Set the aspect and the
        % limits separately and they stay set.
        daspect(ax,[1 1 1]);
        xlim(ax, v(1:2)); ylim(ax, v(3:4));
        set(ax,'YDir','reverse');
    end

    function onLandTess()
        % Not a second implementation: the Refine tab's runner owns the dialog, the progress bar and
        % the cancel. Two copies of that would be two things to keep in step.
        onTessellate();
        try, landTS = cs_tessellate('load', ensureAnaDir()); catch, end
        if ~isempty(landTS), onLandLoad(); end
    end

    function onLandCsv()
        anaDir = ensureAnaDir(); if isempty(anaDir) || isempty(landRows), return; end
        n = numel(landRows);
        cel=cell(n,1); sid=zeros(n,1); win=zeros(n,1); cnd=cell(n,1); mit=zeros(n,1);
        maj=nan(n,1); mnr=nan(n,1); ang=nan(n,1); ar=nan(n,1); nl=zeros(n,1); dm=nan(n,1);
        for q = 1:n
            e = CSW(landRows(q));
            L = cs_diffusion_landscape(e, buildTracks, landTS, struct('nSigma',landSig.Value));
            cel{q}=e.file; sid(q)=e.csID; win(q)=e.window; cnd{q}=char(getf2(e,'condition',''));
            mit(q)=double(cs_site_near(e,'mito'));
            maj(q)=L.majorNm; mnr(q)=L.minorNm; ang(q)=L.angleDeg; ar(q)=L.areaUm2;
            nl(q)=L.nLoc; dm(q)=L.medianD;
        end
        T = table(cel,sid,win,cnd,mit,maj,mnr,ang,ar,nl,dm,'VariableNames', ...
            {'cell','cs_id','window','condition','mito','major_nm','minor_nm','angle_deg', ...
             'area_um2','n_loc','median_Deff_um2_s'});
        f = cs_ana_path(anaDir,'export','cs_site_axes_Deff.csv');
        try, writetable(T,f); landLbl.Text = ['Wrote ' f];
        catch ME, landLbl.Text = ['Export failed: ' ME.message]; end
    end

    function onLandPng()
        if isempty(landCur) || isempty(landAxA), return; end
        deflt = fullfile(tern(isempty(projectDir),pwd,projectDir), 'landscape.png');
        [fn,fp] = uiputfile({'*.png','PNG';'*.pdf','PDF'},'Export the landscape figure', deflt);
        if isequal(fn,0), return; end
        out = fullfile(fp,fn);
        try
            f2 = figure('Visible','off','Color','w','Position',[0 0 1500 650]);
            t = tiledlayout(f2,1,2,'Padding','compact');  %#ok<NASGU>
            a1 = nexttile; copyobj(allchild(landAxA), a1); applyAx(a1, landAxA);
            a2 = nexttile; copyobj(allchild(landAxB), a2); applyAx(a2, landAxB);
            colormap(a1,'jet'); colormap(a2,'parula'); caxis(a2, landCur.clim); %#ok<CAXIS>
            cb = colorbar(a2); cb.Label.String = 'D_{eff} (\mum^2/s)';
            exportgraphics(f2, out, 'Resolution', 300); close(f2);
            landLbl.Text = ['Wrote ' out];
        catch ME
            landLbl.Text = ['Export failed: ' ME.message];
        end
    end

    function applyAx(dst, src)
        dst.XLim = src.XLim; dst.YLim = src.YLim; dst.YDir = src.YDir;
        dst.DataAspectRatio = src.DataAspectRatio;
        title(dst, src.Title.String); xlabel(dst, src.XLabel.String); ylabel(dst, src.YLabel.String);
        dst.FontSize = 13;
    end

    function s = shortName(f)
        s = char(f); s = regexprep(s,'_spt\d*$',''); if numel(s)>22, s = s(max(1,end-21):end); end
    end

    function buildDwellTab(parent)
        % THREE rows: the compute strip, the curation strip, then the panels. The compute strip is a
        % [1 10] holding exactly 10 widgets — it is full, and a uigridlayout given an eleventh child
        % squeezes it into the last cell without a word (HANDOFF 9h). Curation gets its own row.
        g = uigridlayout(parent,[3 1],'RowHeight',{34,30,'1x'},'Padding',[10 10 10 10],'RowSpacing',6);
        r = uigridlayout(g,[1 10],'ColumnWidth',{162, 40, 56, 126, 64, 54, 112, 124, 128, '1x'}, ...
            'Padding',[0 0 0 0],'ColumnSpacing',6);
        uibutton(r,'Text','▶ Compute dwell','FontWeight','bold','BackgroundColor',[0.18 0.45 0.70],'FontColor','w', ...
            'Tooltip','Residence of each member track in its site''s own window (span+1 accounting) -> analysis/cs_window_dwell.csv.', ...
            'ButtonPushedFcn',@(s,e) onComputeDwell());
        % The same criterion the Sites tab filters its member list on, applied at the point where it
        % changes a NUMBER rather than a display: dwell is computed over the kept tracks only.
        uilabel(r,'Text','≥% in','HorizontalAlignment','right');
        eMinDwPct = uispinner(r,'Limits',[0 100],'Value',0,'Step',5,'RoundFractionalValues',true, ...
            'Tooltip',['Compute dwell over member tracks with at least this % of their window ' ...
            'localizations INSIDE the site — dwelling molecules rather than ones passing through. ' ...
            '0 = every member. Raising it can only raise mean dwell and lower k_out (it removes the ' ...
            'short visits), so report the threshold alongside the number. Recompute after changing it.']);
        ddDwRule = uidropdown(r,'Tag','dwRule','Items',{'inside outline','distance trace'},'Value','inside outline', ...
            'Tooltip',['What counts as ONE visit. "inside outline": a run of consecutive localizations ' ...
                       'inside the outline — it ends the first frame a molecule steps out, so one ' ...
                       'visit with a wobble counts as several. "distance trace": the visit is read ' ...
                       'off the distance-to-centre plot (two radii scaled to the site, brief ' ...
                       'excursions tolerated) — the rule the VAPB dwell times were picked by hand ' ...
                       'on; scored against those picks it finds 64% of them at 72% precision. Recompute after ' ...
                       'changing it; the table says which rule produced the numbers.']);
        % ENGAGED OR NOT. A member track is engaged if it has a visit at least this long; the rest of
        % its site's member tracks are the denominator. 0.30 s is where this rule agrees best with the
        % VAPB hand labelling (80% of 1,312 labelled tracks). Changing it reclassifies immediately -
        % it costs nothing to re-read the traces, so there is no need to recompute the dwell.
        uilabel(r,'Text','engaged ≥','HorizontalAlignment','right');
        eDwEngage = uispinner(r,'Limits',[0 30],'Value',0.30,'Step',0.05,'Tag','dwEngage','ValueDisplayFormat','%.2f s', ...
            'Tooltip',['How long a visit must last for its track to count as ENGAGED with the site. ' ...
            'In seconds, so it means the same at any frame rate. 0.30 s reproduces the VAPB hand ' ...
            'labelling best: 80% of his 1,312 labelled member tracks, at 0.81 sensitivity and 0.80 ' ...
            'specificity. 0 counts every visit the detector finds. Raising it can only un-engage ' ...
            'tracks, and it raises the mean dwell by removing the short visits — quote it with the number.'], ...
            'ValueChangedFcn',@(s,e) onDwEngage());
        ddDwGroup = uidropdown(r,'Tag','dwGroup','Items',{'pool all','by condition','by cell','mito vs non-mito'}, ...
            'Value','pool all','ValueChangedFcn',@(s,e) drawDwell(), ...
            'Tooltip',['What the dwell-time histogram is split by. "by condition" is the comparison ' ...
            'you want between treatments — it needs conditions assigned in the experiment manifest ' ...
            '(Compare tab); a single folder has none and falls back to pooling everything. Two groups ' ...
            'also get a Kolmogorov-Smirnov test, and each gets its own tau.']);
        % WHICH TRACKS ARE THE DENOMINATOR, which is what "fraction engaged" means. The mapper calls a
        % track a member once it has a localization INSIDE the outline, so membership already implies
        % it touched the site — 90% of CysLig member tracks come out engaged on that denominator. The
        % wider one adds the tracks that came into the neighbourhood box and never entered.
        ddDwDen = uidropdown(r,'Tag','dwDen','Items',{'of member tracks','of tracks in the box'}, ...
            'Value','of member tracks','ValueChangedFcn',@(s,e) onDwDen(), ...
            'Tooltip',['Which tracks count as the denominator of "fraction engaged". "member tracks" ' ...
            'are the ones the mapper assigned to the site — they already have a localization INSIDE ' ...
            'the outline, so that set is pre-selected for engaging (90% of them do, on the CysLig ' ...
            'data). "tracks in the box" adds every track that entered the site''s neighbourhood box ' ...
            'in the window without ever entering the outline, which is the set his 41%-engaged sites ' ...
            'hold; on CysLig it gives 73%. The box option needs the build in memory — load it on the ' ...
            'Contact sites tab first.']);
        ddDwView = uidropdown(r,'Tag','dwView','Items',{'k_out per window','engagements per track','fraction engaged per site'}, ...
            'Value','k_out per window','ValueChangedFcn',@(s,e) drawDwell(), ...
            'Tooltip',['What the lower-left axes shows. "engagements per track" is his trackBinding ' ...
            'distribution: how many separate visits each engaged track made. "fraction engaged per ' ...
            'site" is how many of a site''s member tracks engaged it at all.']);
        lblDwell = uilabel(r,'Text','Run the mapper (Sites tab) first, then Compute dwell.','FontColor',[0.2 0.4 0.5]);

        % CURATION. The fine work — placing and dragging an edge — happens ON the distance plot,
        % because that is where the judgement is: the VAPB dwell times were read off this very
        % figure by hand. These are the bulk actions that are awkward to express with a click.
        % TEN children, so TEN columns. A uigridlayout handed more children than cells does not
        % complain — it GROWS A ROW, splits the 30 px this strip was given between the two, and
        % every control is flattened to ~15 px with its label pushed out of sight. Count them
        % against the ColumnWidth list whenever one is added here.
        cr = uigridlayout(g,[1 10], ...
            'ColumnWidth',{118, 134, 86, 80, 96, 112, 66, 124, 104, '1x'}, ...
            'Padding',[0 0 0 0],'ColumnSpacing',6);
        ddDwMito = uidropdown(cr,'Tag','dwMito','Items',{'all sites','mito only','non-mito only'}, ...
            'Value','all sites','ValueChangedFcn',@(s,e) drawDwell(), ...
            'Tooltip',['Restrict the table, the dwell histogram and k_out to contact sites that ' ...
                       'touch mitochondria, or to those that do not. The flag is the per-frame ' ...
                       'signed mito distance the mapper recorded, so a moving mitochondrion is ' ...
                       'handled correctly.']);
        uibutton(cr,'Text','Seed from detector','Tag','dwSeedBtn','ButtonPushedFcn',@(s,e) dwellSeedFromDetected(), ...
            'Tooltip',['Copy this track''s detected visits in as a starting point, then correct them. ' ...
                       'Scored against the VAPB hand annotation the detector finds about 70% of the ' ...
                       'visits a person marks, so adding what it missed and moving its edges is ' ...
                       'much less work than marking from scratch.']);
        uibutton(cr,'Text','◀ Start','Tag','dwStartBtn','ButtonPushedFcn',@(s,e) dwellMarkPlayhead('start'), ...
            'Tooltip',['Begin a visit at the PLAYHEAD — the frame the density panel is showing. ' ...
                       'Scrub or play to the moment the molecule arrives, watch it on the movie, ' ...
                       'then press this. Exact to the frame, unlike clicking at a trace.']);
        uibutton(cr,'Text','End ▶','Tag','dwEndBtn','ButtonPushedFcn',@(s,e) dwellMarkPlayhead('end'), ...
            'Tooltip','Close the open visit at the playhead.');
        uibutton(cr,'Text','✓ Engaged','Tag','dwEngBtn','ButtonPushedFcn',@(s,e) dwellLabelEngaged(true), ...
            'Tooltip',['Call this track engaged outright, whatever its visit durations. "Did it ' ...
                       'engage?" and "exactly when?" are different judgements — this answers the ' ...
                       'first without committing to the second.']);
        uibutton(cr,'Text','✗ Not engaged','Tag','dwNoneBtn','ButtonPushedFcn',@(s,e) dwellLabelEngaged(false), ...
            'Tooltip',['Call this track NOT engaged. That is a measurement, and it stays distinct ' ...
                       'from a track nobody looked at — pooling the two inflates every engaged fraction.']);
        uibutton(cr,'Text','Clear','Tag','dwClearBtn','ButtonPushedFcn',@(s,e) dwellClearCurated(), ...
            'Tooltip','Drop this track''s hand-marked visits AND its label; back to the detector.');
        uibutton(cr,'Text','💾 Save curation','Tag','dwSaveBtn','ButtonPushedFcn',@(s,e) dwellSaveCurated(), ...
            'Tooltip','Write every curated track to analysis/cs_dwell_manual.csv — one row per visit, editable.');
        uibutton(cr,'Text','🧹 Clear ALL','Tag','dwWipeBtn','ButtonPushedFcn',@(s,e) dwellClearAll(), ...
            'Tooltip',['Discard the curation for EVERY track in this project and start over. The ' ...
                       'file is copied to a dated backup beside it first — hand curation is the ' ...
                       'one thing here that cannot be recomputed.']);
        lblCurate = uilabel(cr,'Text','Click a track row, then scrub the player and press ◀ Start / End ▶.', ...
            'FontColor',[0.35 0.35 0.4]);

        mn = uigridlayout(g,[1 2],'ColumnWidth',{'1x','1x'},'Padding',[0 0 0 0],'ColumnSpacing',8);
        lc = uigridlayout(mn,[2 1],'RowHeight',{'1.4x','1x'},'Padding',[0 0 0 0],'RowSpacing',6);
        axDwHist = uiaxes(lc); title(axDwHist,'dwell-time distribution'); axDwHist.Tag = 'dwHist';
        axKout   = uiaxes(lc); title(axKout,'escape rate k_{out}(window)'); axKout.Tag = 'dwKout';
        rc = uigridlayout(mn,[3 1],'RowHeight',{'0.9x','1x',30},'Padding',[0 0 0 0],'RowSpacing',6);
        tblDwell = uitable(rc,'ColumnName',{'cell','site','mito','win','track','class','#','longest s','total s','engaged'}, ...
            'ColumnWidth',{'auto',40,46,36,44,88,32,62,56,62},'SelectionType','row', ...
            'CellSelectionCallback',@(s,e) onDwellSelect(e));
        bc = uigridlayout(rc,[1 2],'ColumnWidth',{'1x','1x'},'Padding',[0 0 0 0],'ColumnSpacing',6);
        axDwDens = uiaxes(bc); title(axDwDens,'track on contact-site density (click a row)'); axDwDens.Toolbar.Visible='off'; axDwDens.Tag='dwDens';
        axDwTrace = uiaxes(bc); title(axDwTrace,'distance-to-centre vs frame'); axDwTrace.Tag='dwTrace';
        % CURATING ON THIS PLOT. The VAPB dwell times were read off exactly this figure by hand, and
        % the annotator said the plot is what made the job tractable - so the marking happens here,
        % on the axes, rather than in a dialog. Everything lives on a context menu so no widget is
        % added to an already-full control row (see the uigridlayout overflow note in HANDOFF 9h).
        cmDw = uicontextmenu(fig);
        uimenu(cmDw,'Text','Mark visit edge here','MenuSelectedFcn',@(~,~) dwellMarkAt(dwellAxT()));
        uimenu(cmDw,'Text','Delete the visit here','MenuSelectedFcn',@(~,~) dwellDeleteAt(dwellAxT()));
        uimenu(cmDw,'Text','Seed from the detector','Separator','on','MenuSelectedFcn',@(~,~) dwellSeedFromDetected());
        uimenu(cmDw,'Text','Mark: no visits on this track','MenuSelectedFcn',@(~,~) dwellSetCurated(zeros(0,2)));
        uimenu(cmDw,'Text','Clear curation (back to automatic)','MenuSelectedFcn',@(~,~) dwellClearCurated());
        uimenu(cmDw,'Text','Save curation','Separator','on','MenuSelectedFcn',@(~,~) dwellSaveCurated());
        axDwTrace.ContextMenu = cmDw;
        spt_axes_policy([axDwHist axKout axDwDens axDwTrace]);
        % animation controls for the density panel: play the track over the density + ER/mito overlay + save video
        ac = uigridlayout(rc,[1 11],'ColumnWidth',{58,'1x',124,30,42, 52,52, 26,46, 84,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',6);
        btnDwPlay = uibutton(ac,'Text','▶ Play','Tag','dwPlay','ButtonPushedFcn',@(s,e) onDwellPlay(), ...
            'Tooltip','Animate the selected track over the chosen backdrop (with the ER/mito overlay).');
        sldDwFrame = uislider(ac,'Limits',[0 1],'Value',0,'Tag','dwFrame','MajorTicks',[],'MinorTicks',[], ...
            'ValueChangedFcn',@(s,e) onDwellScrub(), 'Tooltip','Scrub through the track''s frames.');
        ddDwBg = uidropdown(ac,'Items',{'density (accumulated)','raw movie','noise-reduced movie'},'Value','density (accumulated)','Tag','dwBg', ...
            'Tooltip',['Backdrop: the accumulated localization density (shows the site + dwell context), the raw SPT movie frame-by-frame (the actual data), ' ...
                       'or the noise-reduced movie (Tool 1''s view: each frame kept only round the spots detected in it, every molecule of the cell, not only this track; for display, never measure on it). ' ...
                       'The contact-site outline + dwell colouring + ER/mito overlay draw on each.'], ...
            'ValueChangedFcn',@(s,e) onDwellBg());
        % One overlay checkbox per declared channel, generated. mito stays ticked by default and ER
        % unticked, as they always were; a newly declared channel starts unticked.
        dwKeys = cs_channel_keys(cs_channel_config(projectDir));
        chkDwChan = gobjects(1, numel(dwKeys));
        for kDw = 1:numel(dwKeys)
            Fd = cs_channel_fields(dwKeys{kDw});
            lab = Fd.label; if ~strcmp(lab, upper(lab)), lab = lower(lab); end
            chkDwChan(kDw) = uicheckbox(ac,'Text',lab,'Value',strcmp(Fd.key,'mito'), ...
                'Tag',['dw_' Fd.key],'ValueChangedFcn',@(s,e) dwellRedraw(), ...
                'Tooltip',sprintf('Overlay the %s segmentation at the current frame.', Fd.label));
        end
        uilabel(ac,'Text','contrast','HorizontalAlignment','right','FontSize',10);
        eDwContrast = uispinner(ac,'Limits',[0.05 1],'Value',0.7,'Step',0.05,'Tag','dwContrast', ...
            'Tooltip','Display contrast for the backdrop — clips the bright end (LOWER = brighter). Handy for dark raw movies.', ...
            'ValueChangedFcn',@(s,e) onDwellContrast());
        uilabel(ac,'Text','fps','HorizontalAlignment','right','FontSize',10);
        eDwFps = uispinner(ac,'Limits',[1 60],'Value',10,'Step',1,'Tag','dwFps','Tooltip','Playback frames per second.');
        uibutton(ac,'Text','🎥 Save video…','Tag','dwSave','ButtonPushedFcn',@(s,e) onDwellSaveVideo(), ...
            'Tooltip','Render this track''s animation (over the chosen backdrop + ER/mito overlay) to an MP4/AVI.');
        lblDwAnim = uilabel(ac,'Text','','FontColor',[0.35 0.35 0.42]);
    end

    function onComputeDwell()
        anaDir = ensureAnaDir(); if isempty(anaDir), lblDwell.Text='Pick a project first.'; return; end
        if ~ensureCSWloaded(), lblDwell.Text='Run the mapper (Sites tab) first — no CSW_final.mat.'; return; end
        lblDwell.Text='Computing dwell…'; drawnow;
        mp = 0; if ~isempty(eMinDwPct) && isgraphics(eMinDwPct), mp = eMinDwPct.Value; end
        rule = 'inside'; if ~isempty(ddDwRule) && isgraphics(ddDwRule) && startsWith(ddDwRule.Value,'distance'), rule = 'trace'; end
        me = 0.30; if ~isempty(eDwEngage) && isgraphics(eDwEngage), me = eDwEngage.Value; end
        [den, denNote] = dwDenNow();
        % CSW, not anaDir: the in-memory array has the live EXCLUDE flags stamped on it, the file on
        % disk has whatever cs_condition_apply last wrote. opts.anaDir still says where the CSVs go.
        dwellManualStore();     % so a curated track's visits are the ones measured
        try, DD = cs_window_dwell(CSW, struct('anaDir',anaDir,'save',true,'verbose',false, ...
                'minPctInside',mp,'method',rule,'minEngage_s',me,'denominator',den, ...
                'tracks',buildTracks,'manual',dwMan));
        catch ME, lblDwell.Text=['Dwell error: ' ME.message]; return; end
        drawDwell();
        % Say what was computed — the label used to be left reading "Computing dwell…" forever, and
        % with a threshold in play the reader has to be told which tracks are behind the numbers.
        nEv = numel(DD.events); nSite = numel(DD.perSite); nTr = numel(DD.perTrack);
        lblDwell.Text = sprintf('%d events · %d site-windows · %d member tracks%s%s%s', nEv, nSite, nTr, ...
            tern(mp>0, sprintf(' with ≥%g%% of their localizations inside', mp), ''), engageLine(), denNote);
    end

    function v = dwellResNow(), v = DD; end

    function dwSetEngage(v)
        if isempty(eDwEngage) || ~isgraphics(eDwEngage), return; end
        eDwEngage.Value = v; onDwEngage();
    end

    function dwSetRule(name)
        if isempty(ddDwRule) || ~isgraphics(ddDwRule), return; end
        ddDwRule.Value = pickItem(ddDwRule, name);
    end

    function dwSetDen(name)
        if isempty(ddDwDen) || ~isgraphics(ddDwDen), return; end
        ddDwDen.Value = pickItem(ddDwDen, name); onDwDen();
    end

    function dwSetGroup(name)
        if isempty(ddDwGroup) || ~isgraphics(ddDwGroup), return; end
        ddDwGroup.Value = pickItem(ddDwGroup, name); drawDwell();
    end

    function dwSetView(name)
        if isempty(ddDwView) || ~isgraphics(ddDwView), return; end
        ddDwView.Value = pickItem(ddDwView, name); drawDwell();
    end

    function tf = hasEngage()
        tf = ~isempty(DD) && isstruct(DD) && isfield(DD,'engage') && isstruct(DD.engage) ...
             && isfield(DD.engage,'dwell') && ~isempty(DD.engage.dwell);
    end

    function k = dwGroupKey()
        k = 'none';
        if isempty(ddDwGroup) || ~isgraphics(ddDwGroup), return; end
        switch ddDwGroup.Value
            case 'by condition', k = 'condition';
            case 'by cell',      k = 'file';
            case 'mito vs non-mito', k = 'mito';
        end
    end

    function k = dwViewKey()
        k = 'kout';
        if isempty(ddDwView) || ~isgraphics(ddDwView), return; end
        if startsWith(ddDwView.Value,'engagements'), k = 'perTrack';
        elseif startsWith(ddDwView.Value,'fraction'), k = 'fracEngaged'; end
    end

    function t = histTitle(H)
        % Each group's own tau, and the test when there are exactly two to compare.
        parts = cell(1,numel(H.groups));
        for q = 1:numel(H.groups)
            g = H.groups(q);
            parts{q} = sprintf('%s τ=%.2fs (n=%d%s)', g.name, g.tau, g.n, ...
                tern(g.nCensored>0, sprintf(', %d censored', g.nCensored), ''));
        end
        t = ['engagement dwell · ' strjoin(parts, '  |  ')];
        if isscalar(H.test)
            t = sprintf('%s · KS p=%.2g', t, H.test.p);
        end
        % The cell-level comparison is the one to quote, so it goes in the title rather than only in
        % the returned struct — the smallest of them, Holm-adjusted over however many were made.
        if isfield(H,'cellTest') && ~isempty(H.cellTest)
            [~, b] = min([H.cellTest.pAdj]);
            ct = H.cellTest(b);
            t = sprintf('%s · cells: %s vs %s p=%.3g%s', t, ct.a, ct.b, ct.pAdj, ...
                tern(numel(H.cellTest) > 1, sprintf(' (Holm, %d comparisons)', numel(H.cellTest)), ''));
        end
    end

    function m = engagedMap()
        m = containers.Map('KeyType','char','ValueType','double');
        if ~hasEngage(), return; end
        pt = DD.engage.perTrack;
        for q = 1:numel(pt)
            m(sprintf('%d|%d', pt(q).siteUID, pt(q).trackCol)) = pt(q).nEngage;
        end
    end

    function s = engageLine()
        % The engaged/not split, which is the one number the events table cannot show: its rows are
        % visits, and a track that never approached has none.
        s = '';
        if ~hasEngage(), return; end
        pt = DD.engage.perTrack; eng = logical([pt.engaged]); ne = [pt.nEngage];
        if isempty(pt), return; end
        s = sprintf(' · %d of %d member tracks engaged (%.0f%%), %.2f engagements each', ...
            nnz(eng), numel(pt), 100*mean(eng), mean0(ne(eng)));
    end

    function [den, note] = dwDenNow()
        % 'box' needs the build. Rather than reading a few hundred MB off disk behind a button press,
        % use what is in memory and say plainly when there is nothing there.
        den = 'members'; note = '';
        if isempty(ddDwDen) || ~isgraphics(ddDwDen) || ~contains(ddDwDen.Value,'box'), return; end
        if isempty(buildTracks)
            note = ' · the box denominator needs the build in memory — load it on the Contact sites tab, then recompute';
            return;
        end
        den = 'box';
    end

    function onDwDen()
        % Changing the denominator only changes which tracks are classified, so reclassify in place.
        onDwEngage();
    end

    function onDwEngage()
        % Reclassifying only re-reads the traces, so it does not need the dwell recomputed - but it
        % does need the sites, and it changes every number that says "engaged".
        if isempty(DD) || ~isfield(DD,'engage'), return; end
        if ~ensureCSWloaded(), return; end
        me = eDwEngage.Value;
        [den, denNote] = dwDenNow();
        try
            DD.engage = cs_engage_classify(CSW, struct('verbose',false,'minEngage_s',me, ...
                'minPctInside',DD.engage.params.minPctInside,'detect',DD.engage.params.detect, ...
                'denominator',den,'tracks',buildTracks));
        catch ME
            lblDwell.Text = ['Reclassify failed: ' ME.message]; return;
        end
        drawDwell();
        if ~isempty(denNote), lblDwell.Text = [lblDwell.Text denNote]; end
    end

    function drawDwell()
        if isempty(DD) || ~isfield(DD,'allDwell'), return; end
        d = DD.allDwell; d = d(isfinite(d)&d>0);
        cla(axDwHist);
        % The histogram of the ENGAGEMENTS when they have been classified, grouped as asked and with
        % each group's tau (which uses the censored visits for their time but not as completions);
        % otherwise every event, as before.
        if hasEngage()
            try
                % The histogram answers for the same sites the table is showing. Leaving it
                % pooled over everything while the table says "mito only" would be the two-
                % denominators-in-one-view problem again, in a different place.
                H = cs_dwell_histogram(dwEngageFiltered(), struct('group', dwGroupKey(), 'ax', axDwHist));
                title(axDwHist, histTitle(H));
                % Censoring-limited dwells, or groups watched for unequal lengths of time, make this
                % histogram say something other than what it looks like. Put it on the figure.
                try
                    if isfield(H,'warnings') && ~isempty(H.warnings)
                        % Up to two: they are different caveats (censoring, replication, unequal
                        % windows) and the second is not a footnote to the first.
                        subtitle(axDwHist, ['⚠ ' strjoin(H.warnings(1:min(2,end)), '  ·  ')], ...
                                 'FontSize', 8.5, 'Color', [0.62 0.36 0.08]);
                    else
                        subtitle(axDwHist, '');
                    end
                catch, end
            catch ME
                cla(axDwHist); title(axDwHist, ['histogram failed: ' ME.message]);
            end
        else
            if ~isempty(d)
                histogram(axDwHist, d, min(50,max(6,round(numel(d)/8))), 'FaceColor',[0.4 0.55 0.8], ...
                    'EdgeColor','none', 'Normalization','probability');
                try, set(axDwHist,'YScale','linear'); catch, end
            end
            xlabel(axDwHist,'dwell time (s)'); ylabel(axDwHist,'relative abundance');
            title(axDwHist, sprintf('dwell-time distribution (median %.3g s, n=%d)', median0_(d), numel(d)));
        end
        cla(axKout);
        switch dwViewKey()
            case 'perTrack'
                % his trackBinding distribution: how many separate visits each engaged track made
                if hasEngage()
                    ne = [DD.engage.perTrack.nEngage]; ne = ne([DD.engage.perTrack.engaged]);
                    if ~isempty(ne)
                        edges = 0.5:1:(max(ne)+0.5);
                        histogram(axKout, ne, edges, 'FaceColor',[0.35 0.55 0.45],'EdgeColor','none', ...
                            'Normalization','probability');
                        xticks(axKout, 1:max(ne));
                        title(axKout, sprintf('engagements per engaged track (mean %.2f, n=%d tracks)', mean(ne), numel(ne)));
                    end
                    xlabel(axKout,'engagements'); ylabel(axKout,'fraction of engaged tracks');
                else
                    title(axKout,'compute dwell first');
                end
            case 'fracEngaged'
                if hasEngage()
                    fe = [DD.engage.perSite.fracEngaged];
                    if ~isempty(fe)
                        histogram(axKout, fe, 0:0.1:1, 'FaceColor',[0.45 0.45 0.65],'EdgeColor','none', ...
                            'Normalization','probability');
                        title(axKout, sprintf('fraction of member tracks engaged, per site (median %.2f, n=%d sites)', ...
                            median0_(fe), numel(fe)));
                    end
                    xlabel(axKout,'fraction engaged'); ylabel(axKout,'fraction of sites');
                else
                    title(axKout,'compute dwell first');
                end
            otherwise
                pw = DD.perWindow;
                if ~isempty(pw)
                    w = [pw.window]; k = [pw.kout_w];
                    bar(axKout, w, k, 0.6, 'FaceColor',[0.7 0.4 0.3],'EdgeColor','none');
                    xlabel(axKout,'window'); ylabel(axKout,'k_{out} (1/s)');
                    title(axKout, sprintf('escape rate per window (pooled %.2f /s)', numel(d)/max(sum(d),eps)));
                    xticks(axKout, w);
                end
        end
        % per-track table (with the contact-site id, so each row is traceable to cell·site·win·track)
        % Restrict to mito / non-mito sites when asked. dwellRowMap keeps the mapping back to the
        % unfiltered perTrack, so clicking a row still finds the right track.
        ptAll = DD.perTrack;
        keepM = dwMitoKeep([ptAll.siteUID]);
        pt = ptAll(keepM); dwellRowMap = find(keepM);
        uid2cs = containers.Map('KeyType','double','ValueType','double');   % siteUID -> csID (robust to old DD w/o csID)
        if isfield(DD,'perSite') && ~isempty(DD.perSite)
            for q = 1:numel(DD.perSite), uid2cs(DD.perSite(q).siteUID) = DD.perSite(q).csID; end
        end
        T = cell(numel(pt),10);
        mtAll = dwMitoOf([pt.siteUID]);
        engMap = engagedMap();            % (siteUID,track) -> how many engagements, '' when unclassified
        for i = 1:numel(pt)
            if isfield(pt,'csID') && ~isempty(pt(i).csID), cs = pt(i).csID;
            elseif isKey(uid2cs, pt(i).siteUID),            cs = uid2cs(pt(i).siteUID);
            else,                                           cs = NaN; end
            csStr = '—'; if isfinite(cs), csStr = sprintf('%d', cs); end
            ek = sprintf('%d|%d', pt(i).siteUID, pt(i).trackCol);
            if isKey(engMap, ek)
                n = engMap(ek);
                engStr = tern(n > 0, sprintf('yes (%d)', n), 'no');
            else
                engStr = '—';
            end
            T(i,:) = {sprintf('%d',pt(i).cellIndex), csStr, tern(mtAll(i),'✓','–'), ...
                      sprintf('%d',pt(i).window), sprintf('%d',pt(i).trackCol), ...
                      pt(i).label, sprintf('%d',pt(i).numDwell), sprintf('%.3g',pt(i).longest_s), sprintf('%.3g',pt(i).total_s), engStr};
        end
        tblDwell.Data = T;
        mTxt = '';
        if ~strcmp(dwMitoMode(),'all')
            mTxt = sprintf(' · showing %s sites only (%d of %d tracks)', ...
                tern(strcmp(dwMitoMode(),'mito'),'MITO','NON-MITO'), numel(pt), numel(ptAll));
        end
        lblDwell.Text = sprintf('%d events · %d member-tracks · median dwell %.3g s · pooled k_out %.2f /s%s%s — click a row for its trace.', ...
            numel(DD.events), numel(pt), median0_(d), numel(d)/max(sum(d),eps), engageLine(), mTxt);
    end

    function onDwellSelect(e)
        if isempty(DD) || isempty(dwellRowMap), return; end
        try, row = e.Indices(1); catch, return; end
        if row < 1 || row > numel(dwellRowMap), return; end
        pt = DD.perTrack(dwellRowMap(row));
        if ~ensureCSWloaded(), return; end
        idx = find([CSW.siteUID]==pt.siteUID,1); if isempty(idx), return; end
        ee = CSW(idx); jj = find(ee.tracks==pt.trackCol,1); if isempty(jj), return; end
        cUm = ee.center;
        fr = ee.CSmatrix(:,jj,1); xr = ee.CSmatrix(:,jj,2); yr = ee.CSmatrix(:,jj,3);   % µm rel centre
        ok = isfinite(fr)&isfinite(xr)&isfinite(yr); fr=fr(ok); xr=xr(ok); yr=yr(ok);
        rdist = hypot(xr,yr);                                % distance to contact-site centre (µm)
        inside = inpolygon(xr,yr,ee.refboundary(:,1),ee.refboundary(:,2));
        inw = fr>=ee.winFrames(1) & fr<=ee.winFrames(2); if all(isinf(ee.winFrames)), inw=true(size(fr)); end
        ii = inside & inw;

        % (1) prepare + draw the ANIMATED "track on contact-site density" panel (Play/scrub/overlay/video)
        dwellStopTimer();
        dwellPrepare(ee, pt, fr, xr+cUm(1), yr+cUm(2), ii, cUm);

        % (2) distance from the site centre against time, this track in colour and its site's other
        % member tracks behind it, with every engagement bracketed and its dwell time named — the
        % plot the VAPB dwell times were read off by hand (cs_engage_plot).
        inf2 = struct('nEvents',0,'radiusUm',NaN);
        try
            % THE PLOT MUST DRAW THE VISITS THE TABLE COUNTED. It used to pass no events, so
            % cs_engage_plot re-detected them with its own hysteresis rule while the table beside
            % it came from cs_window_dwell's 'inside' rule — two definitions of a visit, shown side
            % by side, disagreeing. On a real track the table said 3 visits (0.783 / 0.301 / 0.321 s)
            % and the plot drew ONE bracket labelled 1.766 s across all of them, because an exit
            % threshold of 3.5R = 0.60 um never saw excursions that only reached 0.25. Whichever
            % rule is selected, both panels now answer with it.
            pOpt = struct('highlight', jj, 'maxLabels', 4);
            evT = dwellEventsFor(ee, pt);
            if ~isempty(evT), pOpt.events = evT; end
            inf2 = cs_engage_plot(axDwTrace, ee, pOpt);
        catch ME
            cla(axDwTrace); text(axDwTrace, 0.5, 0.5, ME.message, 'Units','normalized', 'HorizontalAlignment','center');
        end
        spt_axes_policy(axDwTrace);
        dwManKey = struct('file',ee.file,'csID',ee.csID,'window',pt.window,'trackCol',pt.trackCol, ...
                          'dt',traceDt(ee),'auto',inf2);
        dwPend = [];
        dwellMakeTraceCursor();          % and the playhead that ties it to the density panel
        dwellDrawBrackets();             % and the hand-marked visits, if this track has any
        title(axDwTrace, sprintf('cell %d track %d @ site %d (win %d) · %s · %d in / %d total · %d engagement(s) detected', ...
            pt.cellIndex, pt.trackCol, ee.csID, pt.window, pt.label, nnz(ii), numel(fr), inf2.nEvents));
    end

    % ---- Dwell density animator: play the selected track over the contact-site density + ER/mito overlay ----
    function dwellPrepare(ee, pt, fr, xa, ya, ii, cUm)
        dwellAnim = [];
        if isempty(axDwDens) || ~isgraphics(axDwDens) || numel(fr) < 1, return; end
        if ~ensureTracksLoaded(), return; end
        SF = ee.SF; g = ee.grid;
        Dens = windowDens(ee.cellIndex, ee.winFrames, SF, g, ee.densSrc, refSigPx(ee));  % outline σ
        bx = ee.refboundary(:,1)+cUm(1); by = ee.refboundary(:,2)+cUm(2);
        pad = max(0.6, 1.4*sqrt(max(ee.areaUm2,eps)/pi));
        ov = struct('er','','mito','','seg',struct()); try, ov = resolveOverlay(ee.file); catch, end
        segAll = struct(); if isfield(ov,'seg') && isstruct(ov.seg), segAll = ov.seg; end
        bg = 'density (accumulated)'; if ~isempty(ddDwBg) && isgraphics(ddDwBg), bg = ddDwBg.Value; end
        da = struct('cUm',cUm,'bx',bx,'by',by,'dens',Dens,'SF',SF,'grid',g, ...
            'xa',xa(:),'ya',ya(:),'fr',fr(:),'ii',logical(ii(:)),'n',numel(fr), ...
            'dt',traceDt(ee), ...
            'xlim',[min(bx)-pad max(bx)+pad],'ylim',[min(by)-pad max(by)+pad], ...
            'erPath',ov.er,'mitoPath',ov.mito,'seg',segAll,'sptPath',ov.spt,'cellIndex',ee.cellIndex, ...
            'backdrop',bg,'rawH',[],'rawW',[],'rawN',0,'rawLo',[],'rawHi',[], ...
            'file',ee.file,'nrOff',[],'nrWhite',[],'nrPg',[],'nrXY',[], ...   % the noise-reduced backdrop, measured on first use
            'orgCache',containers.Map('KeyType','char','ValueType','any'), ...
            'name',sprintf('cell%d_track%d_site%d_win%d', ee.cellIndex, pt.trackCol, ee.csID, pt.window), ...
            'title',sprintf('track %d on site %d', pt.trackCol, ee.csID), ...
            'i',numel(fr),'timer',[],'playing',false, ...
            'h',struct('bg',gobjects(0),'trail',[],'dwell',[],'head',[],'org',gobjects(0)));
        dwellAnim = da;
        dwellDrawStatic();
        n = da.n;
        if ~isempty(sldDwFrame) && isgraphics(sldDwFrame)
            if n>1, sldDwFrame.Limits=[1 n]; else, sldDwFrame.Limits=[1 2]; end
            sldDwFrame.Value = min(max(n,1), sldDwFrame.Limits(2));
        end
        % Enable each channel's box only if that channel actually resolved a stack for this cell.
        anySeg = false;
        for kEn = 1:numel(chkDwChan)
            h = chkDwChan(kEn); if ~isgraphics(h), continue; end
            kk_ = regexprep(char(h.Tag), '^dw_', '');
            hasIt = isfield(da.seg,kk_) && ~isempty(da.seg.(kk_)) && isfile(da.seg.(kk_));
            h.Enable = tern(hasIt,'on','off'); if ~hasIt, h.Value = false; end
            anySeg = anySeg || hasIt;
        end
        dwellRedraw(n);
        if ~isempty(lblDwAnim) && isgraphics(lblDwAnim)
            lblDwAnim.Text = sprintf('%d frames%s', n, tern(anySeg,'',' · no reference-channel seg'));
        end
    end

    function dwellDrawStatic()
        da = dwellAnim; if isempty(da) || ~isgraphics(axDwDens), return; end
        ax = axDwDens; cla(ax); da.h.bg = gobjects(0);
        rawOn = dwellOnMovie(da) && ~isempty(da.sptPath) && isfile(da.sptPath);
        if rawOn
            % per-frame SPT backdrop, raw or noise-reduced (image filled in dwellRedraw); µm extent so track/outline register
            try, info = imfinfo(da.sptPath); da.rawH = info(1).Height; da.rawW = info(1).Width; da.rawN = numel(info); catch, da.rawH = []; end
            if ~isempty(da.rawH)
                pxc = trackPx(da.cellIndex);
                da.h.bg = imagesc(ax, [0 (da.rawW-1)*pxc], [0 (da.rawH-1)*pxc], zeros(da.rawH,da.rawW)); colormap(ax,gray); da.rawLo = []; da.rawHi = [];
            end
        elseif ~isempty(da.dens)
            da.h.bg = imagesc(ax,[da.SF da.grid*da.SF],[da.SF da.grid*da.SF],da.dens); colormap(ax,turbo);
            c = dwContrastVal(); pk = max(da.dens(:)); if pk>0, clim(ax,[0 c*pk]); end
        end
        axis(ax,'image'); ax.YDir = 'reverse';   % Fiji's orientation: y down. Set, not left to imagesc, which only sets it with hold off
        hold(ax,'on');
        plot(ax, da.bx, da.by, '-','Color',[1 1 1],'LineWidth',1.4);                                  % contact-site outline
        plot(ax, da.cUm(1), da.cUm(2), '+','Color',[1 0 1],'MarkerSize',11,'LineWidth',1.4);          % centre
        plot(ax, da.xa(1), da.ya(1), '>','Color',[0.2 1 0.2],'MarkerSize',7,'LineWidth',1.4);         % start
        plot(ax, da.xa(end), da.ya(end), 's','Color',[1 1 1],'MarkerSize',7,'LineWidth',1.4);         % end
        da.h.trail = plot(ax, nan, nan, '-','Color',[0.2 1 1],'LineWidth',1.3);
        da.h.dwell = plot(ax, nan, nan, 'o','MarkerFaceColor',[0.95 0.2 0.25],'MarkerEdgeColor','none','MarkerSize',4);
        da.h.head  = plot(ax, nan, nan, 'o','MarkerFaceColor',[1 1 0.2],'MarkerEdgeColor','k','MarkerSize',9,'LineWidth',1);
        da.h.org   = gobjects(0);
        xlim(ax,da.xlim); ylim(ax,da.ylim); xlabel(ax,'x (µm)'); ylabel(ax,'y (µm)');   % keep hold ON for per-frame org lines
        dwellAnim = da;
    end

    function onDwellBg()
        if isempty(dwellAnim) || ~isgraphics(axDwDens), return; end
        dwellStopTimer();
        dwellAnim.backdrop = ddDwBg.Value; dwellAnim.rawLo = []; dwellAnim.rawHi = [];
        dwellDrawStatic(); dwellRedraw(dwellAnim.i);
    end

    function tf = dwellOnMovie(da)
        % The backdrop is a movie frame, raw or noise-reduced, rather than the density.
        tf = any(strcmp(da.backdrop, {'raw movie','noise-reduced movie'}));
    end

    function out = dwellNRFrame(im, pg)
        % Movie page pg as Tool 1's noise-reduced view shows it (spt_nr_frame): the frame kept only
        % round the spots detected in it, every detection of the cell (cellDets), so the molecules
        % around this track show too. The camera offset (0.5th percentile of the first pages) and the
        % white level (99.9th percentile of the spot pixels over 20 frames of the movie, one scale for
        % every frame, as the player uses) are measured once and kept in dwellAnim.
        pxc = trackPx(dwellAnim.cellIndex);
        if isempty(dwellAnim.nrOff)
            da = dwellAnim; v = [];
            for p = 1:4:min(40, max(da.rawN, 1)), v = [v; reshape(dwellGray(imread(da.sptPath, p)), [], 1)]; end %#ok<AGROW>
            off = prctile(v, 0.5);
            D = cellDets(da.file, pxc);
            if isempty(D)                    % no spots file: this track's own points, so it at least shows
                if secsMode(), f0 = round(da.fr/max(trackDt(da.cellIndex),eps)); else, f0 = round(da.fr); end
                D = [f0(:), da.xa(:)/pxc + 1, da.ya(:)/pxc + 1];
            end
            [pgs, o] = sort(D(:,1) + 1);
            dwellAnim.nrOff = off; dwellAnim.nrPg = pgs; dwellAnim.nrXY = D(o, 2:3);
            w = [];
            for p = unique(round(linspace(1, max(da.rawN, 1), min(20, max(da.rawN, 1)))))
                o2 = spt_nr_frame(dwellGray(imread(da.sptPath, p)) - off, dwellNRdets(p), pxc);
                w = [w; o2(o2 > 0)]; %#ok<AGROW>
            end
            dwellAnim.nrWhite = 1; if ~isempty(w), dwellAnim.nrWhite = prctile(w, 99.9); end
        end
        out = spt_nr_frame(im - dwellAnim.nrOff, dwellNRdets(pg), pxc);
    end

    function xy = dwellNRdets(pg)
        a = find(dwellAnim.nrPg >= pg, 1, 'first'); b = find(dwellAnim.nrPg <= pg, 1, 'last');
        if isempty(a) || isempty(b) || b < a, xy = zeros(0, 2); else, xy = dwellAnim.nrXY(a:b, :); end
    end

    function im = dwellGray(im)
        if size(im,3) == 3, im = rgb2gray(im); end
        im = double(im);
    end

    function c = dwContrastVal()
        c = 0.7; if ~isempty(eDwContrast) && isgraphics(eDwContrast), c = eDwContrast.Value; end
    end

    function dwellApplyContrast()
        % set the backdrop colour limits from the contrast control (raw: clip within the frame range;
        % density: clip at contrast·peak). Lower contrast = brighter.
        if isempty(dwellAnim) || ~isgraphics(axDwDens), return; end
        da = dwellAnim; c = dwContrastVal();
        if dwellOnMovie(da)                  % noise-reduced: rawLo 0, rawHi its white level
            if ~isempty(da.rawLo) && ~isempty(da.rawHi) && da.rawHi>da.rawLo
                clim(axDwDens, [da.rawLo, da.rawLo + c*(da.rawHi-da.rawLo)]);
            end
        elseif ~isempty(da.dens)
            pk = max(da.dens(:)); if pk>0, clim(axDwDens,[0 c*pk]); end
        end
    end

    function onDwellContrast()
        dwellApplyContrast();
    end

    function d = traceDt(ee)
        d = 0.02;
        if isstruct(ee) && isfield(ee,'dt') && ~isempty(ee.dt) && isfinite(ee.dt) && ee.dt > 0, d = ee.dt; end
    end

    function dwellMakeTraceCursor()
        % A PLAYHEAD ON THE DISTANCE TRACE, so the two panels read as one thing. The left panel steps
        % through the track over the density; this marks WHERE ON THE TRACE that frame is, which is
        % the question you actually ask while watching - "is it at the centre here, or on its way
        % out?" - and which you otherwise have to answer by eye against a static plot.
        %
        % Built after cs_engage_plot, because that function cla()s the axes. Limits are pinned to
        % manual first: the marker must never be allowed to rescale the view that was just framed
        % on the selected track.
        dwCur = struct('v',[],'p',[]);
        if isempty(axDwTrace) || ~isgraphics(axDwTrace), return; end
        try
            axDwTrace.XLimMode = 'manual'; axDwTrace.YLimMode = 'manual';
            hold(axDwTrace,'on');
            dwCur.v = plot(axDwTrace, [NaN NaN], axDwTrace.YLim, '-', ...
                'Color',[0.15 0.15 0.18 0.55], 'LineWidth',1.1, 'HitTest','off');
            dwCur.p = plot(axDwTrace, NaN, NaN, 'o', 'MarkerSize',7, 'LineWidth',1.3, ...
                'MarkerFaceColor',[1 1 1], 'MarkerEdgeColor',[0.1 0.1 0.12], 'HitTest','off');
            hold(axDwTrace,'off');
        catch
            dwCur = struct('v',[],'p',[]);
        end
        dwellSyncCursor();
    end

    function dwellSyncCursor(i)
        % Put the playhead at the frame the density panel is showing. Same arithmetic cs_engage_plot
        % used to draw the trace - t = frame*dt, r = distance from the site centre - so the marker
        % sits ON the curve rather than near it.
        if isempty(dwCur.v) || ~isgraphics(dwCur.v), return; end
        if isempty(dwellAnim) || ~isstruct(dwellAnim), return; end
        da = dwellAnim;
        if nargin < 1 || isempty(i), i = da.i; end
        i = max(1, min(round(i), da.n));
        t = da.fr(i) * da.dt;
        r = hypot(da.xa(i) - da.cUm(1), da.ya(i) - da.cUm(2));
        xl = axDwTrace.XLim;
        on = isfinite(t) && isfinite(r) && t >= xl(1) && t <= xl(2);   % off-axis frames hide it
        try
            set(dwCur.v, 'XData',[t t], 'YData',axDwTrace.YLim, 'Visible',tern(on,'on','off'));
            set(dwCur.p, 'XData',t, 'YData',r, 'Visible',tern(on,'on','off'));
        catch
        end
    end

    function v = dwKeyNow(), v = dwManKey; end   % NOT @() dwManKey: an anonymous handle captures
                                                 % by VALUE at build time and would hand back the
                                                 % empty key forever.

    function E = dwellEventsFor(ee, pt)
        % The dwell result's own events for this (cell, site, window, track), in the shape
        % cs_engage_plot draws — its field is dwell_s, the event record's is dwell.
        E = [];
        if isempty(DD) || ~isfield(DD,'events') || isempty(DD.events), return; end
        ev = DD.events;
        m = strcmp({ev.file}, ee.file) & [ev.csID] == ee.csID & ...
            [ev.window] == pt.window & [ev.trackCol] == pt.trackCol;
        if ~any(m), return; end
        ev = ev(m);
        E = struct('entryFrame',{ev.entryFrame}, 'exitFrame',{ev.exitFrame}, ...
                   'dwell_s',{ev.dwell});
    end

    function m = dwMitoOf(uids)
        % siteUID -> is that contact site at a mitochondrion. The flag lives on perSite (and on the
        % events); perTrack does not carry it, which is why the table had no way to show it.
        m = false(size(uids));
        if isempty(DD) || ~isfield(DD,'perSite') || isempty(DD.perSite), return; end
        ps = DD.perSite;
        if ~isfield(ps,'mito'), return; end
        map = containers.Map('KeyType','double','ValueType','logical');
        for q = 1:numel(ps), map(ps(q).siteUID) = logical(ps(q).mito); end
        for q = 1:numel(uids)
            if isKey(map, uids(q)), m(q) = map(uids(q)); end
        end
    end

    function G = dwEngageFiltered()
        % DD.engage restricted to the mito class the dropdown asks for. Its dwell rows carry .mito
        % already, so this is a selection, not a recomputation.
        G = DD.engage;
        if strcmp(dwMitoMode(),'all') || isempty(G) || ~isfield(G,'dwell') || isempty(G.dwell), return; end
        d = G.dwell;
        if ~isfield(d,'mito'), return; end
        want = strcmp(dwMitoMode(),'mito');
        G.dwell = d(logical([d.mito]) == want);
        if isfield(G,'perSite') && ~isempty(G.perSite) && isfield(G.perSite,'mito')
            G.perSite = G.perSite(logical([G.perSite.mito]) == want);
        end
        if isfield(G,'perTrack') && ~isempty(G.perTrack)
            keep = dwMitoKeep([G.perTrack.siteUID]);
            G.perTrack = G.perTrack(keep);
        end
    end

    function k = dwMitoMode()
        k = 'all';
        if ~isempty(ddDwMito) && isgraphics(ddDwMito)
            if startsWith(ddDwMito.Value,'mito'), k = 'mito';
            elseif startsWith(ddDwMito.Value,'non'), k = 'non'; end
        end
    end

    function keep = dwMitoKeep(uids)
        mode = dwMitoMode();
        if strcmp(mode,'all'), keep = true(size(uids)); return; end
        mt = dwMitoOf(uids);
        keep = tern(strcmp(mode,'mito'), mt, ~mt);
    end

    function dwellManualStore()
        if isempty(dwMan) && ~isempty(projectDir)
            try, dwMan = cs_dwell_manual('load', projectDir); catch, dwMan = []; end
        end
    end

    function ev = dwellCuratedNow()
        ev = [];
        if isempty(dwManKey), return; end
        dwellManualStore();
        try
            ev = cs_dwell_manual('get', dwMan, dwManKey.file, dwManKey.csID, dwManKey.window, ...
                                 dwManKey.trackCol);
        catch, ev = []; end
    end

    function dwellDrawBrackets()
        % HAND-MARKED VISITS, drawn over the detector's. The detector's own brackets are the dotted
        % verticals cs_engage_plot already draws; these are solid and coloured, so at a glance you
        % can see whether what you are looking at is a proposal or a judgement. Dragging an edge
        % moves it; the context menu adds and removes.
        try, delete(dwBrk(isgraphics(dwBrk))); catch, end
        dwBrk = gobjects(0);
        if isempty(axDwTrace) || ~isgraphics(axDwTrace), return; end
        ev = dwellCuratedNow();
        hold(axDwTrace,'on');
        yl = axDwTrace.YLim;
        for k = 1:size(ev,1)
            for c = 1:2
                h = plot(axDwTrace, [ev(k,c) ev(k,c)], yl, '-', 'LineWidth',2.2, ...
                    'Color', tern(c==1,[0.10 0.55 0.20],[0.75 0.20 0.10]));
                h.UserData = [k c];
                h.ButtonDownFcn = @(src,~) dwellGrab(src);
                dwBrk(end+1) = h; %#ok<AGROW>
            end
            hp = patch(axDwTrace, [ev(k,1) ev(k,2) ev(k,2) ev(k,1)], [yl(1) yl(1) yl(2) yl(2)], ...
                [0.2 0.6 0.3], 'FaceAlpha',0.08, 'EdgeColor','none', 'HitTest','off');
            uistack(hp,'bottom'); dwBrk(end+1) = hp; %#ok<AGROW>
        end
        if ~isempty(dwPend)
            h = plot(axDwTrace, [dwPend dwPend], yl, ':', 'LineWidth',2.2, 'Color',[0.10 0.55 0.20]);
            h.HitTest = 'off'; dwBrk(end+1) = h; %#ok<AGROW>
        end
        hold(axDwTrace,'off');
        dwellCurationTitle();
    end

    function dwellCurationTitle()
        if isempty(lblCurate) || ~isgraphics(lblCurate), return; end
        if isempty(dwManKey)
            lblCurate.Text = 'Click a track row first.'; lblCurate.FontColor = [0.35 0.35 0.4]; return
        end
        ev = dwellCuratedNow();
        lab = NaN;
        dwellManualStore();
        try, lab = cs_dwell_manual('labelOf', dwMan, dwManKey.file, dwManKey.csID, ...
                                   dwManKey.window, dwManKey.trackCol); catch, end
        if dwellIsCurated()
            if isnan(lab), ltxt = sprintf('%d visit(s)', size(ev,1));
            elseif lab == 1, ltxt = sprintf('ENGAGED (said so) · %d visit(s)', size(ev,1));
            else,            ltxt = sprintf('NOT engaged (said so) · %d visit(s)', size(ev,1)); end
            lblCurate.Text = sprintf('track %d · CURATED · %s · unsaved until you press Save', ...
                dwManKey.trackCol, ltxt);
            lblCurate.FontColor = [0.10 0.45 0.20];
        else
            lblCurate.Text = sprintf(['track %d · auto (detector) · right-click the plot to mark an ' ...
                'edge, drag an edge to move it'], dwManKey.trackCol);
            lblCurate.FontColor = [0.35 0.35 0.4];
        end
    end

    function tf = dwellIsCurated()
        tf = false;
        if isempty(dwManKey), return; end
        dwellManualStore();
        try
            tf = cs_dwell_manual('has', dwMan, dwManKey.file, dwManKey.csID, dwManKey.window, ...
                                 dwManKey.trackCol);
        catch, end
    end

    function dwellSetCurated(ev)
        if isempty(dwManKey), return; end
        dwellManualStore();
        dwMan = cs_dwell_manual('set', dwMan, dwManKey.file, dwManKey.csID, dwManKey.window, ...
                                dwManKey.trackCol, ev);
        dwellDrawBrackets();
    end

    function dwellMarkPlayhead(which)
        % Mark at the frame the density panel is showing. This is the reliable way to place an edge:
        % a right-click gives a position that a uifigure does not always report where you clicked,
        % while the playhead is a frame index we already hold — and you can step to it, see the
        % molecule on the movie, and only then decide.
        if isempty(dwManKey) || isempty(dwellAnim) || ~isstruct(dwellAnim)
            if ~isempty(lblCurate) && isgraphics(lblCurate)
                lblCurate.Text = 'Click a track row first.'; end
            return
        end
        da = dwellAnim; i = max(1, min(da.i, da.n));
        t = da.fr(i) * da.dt;
        if strcmpi(which, 'start')
            dwPend = t; dwellDrawBrackets();
            lblCurate.Text = sprintf('visit open at %.3f s — scrub on and press End ▶', t);
            lblCurate.FontColor = [0.75 0.45 0.05];
        else
            if isempty(dwPend)
                lblCurate.Text = 'Press ◀ Start first, at the frame the molecule arrives.'; return
            end
            dwellMarkAt(t);
        end
    end

    function dwellLabelEngaged(tf)
        if isempty(dwManKey), return; end
        dwellManualStore();
        dwMan = cs_dwell_manual('label', dwMan, dwManKey.file, dwManKey.csID, dwManKey.window, ...
                                dwManKey.trackCol, tf);
        dwellDrawBrackets();
    end

    function dwellMarkAt(t)
        % Two clicks make a visit: the first is remembered, the second closes it.
        if isempty(dwManKey), return; end
        if isempty(dwPend), dwPend = t; dwellDrawBrackets(); return; end
        a = min(dwPend, t); b = max(dwPend, t); dwPend = [];
        ev = dwellCuratedNow(); if isempty(ev), ev = zeros(0,2); end
        dwellSetCurated([ev; a b]);
    end

    function dwellDeleteAt(t)
        ev = dwellCuratedNow();
        if isempty(ev), return; end
        in = find(t >= ev(:,1) & t <= ev(:,2), 1);
        if isempty(in), [~,in] = min(min(abs(ev - t),[],2)); end
        ev(in,:) = [];
        dwellSetCurated(ev);
    end

    function dwellSeedFromDetected()
        % Start from the detector's answer rather than from nothing. It finds ~70% of the visits a
        % person marks (cs_engage_smoke), so adding the rest and moving edges is much less work than
        % marking from scratch - which is the whole reason this is assisted and not manual.
        if isempty(dwManKey) || ~isstruct(dwManKey.auto) || ~isfield(dwManKey.auto,'events'), return; end
        E = dwManKey.auto.events; dt = dwManKey.dt;
        if isempty(E), dwellSetCurated(zeros(0,2)); return; end
        dwellSetCurated([[E.entryFrame]'*dt, [E.exitFrame]'*dt]);
    end

    function dwellClearCurated()
        if isempty(dwManKey), return; end
        dwellManualStore();
        dwMan = cs_dwell_manual('clear', dwMan, dwManKey.file, dwManKey.csID, dwManKey.window, ...
                                dwManKey.trackCol);
        dwPend = [];
        dwellDrawBrackets();
    end

    function dwellClearAll()
        if isempty(projectDir)
            if ~isempty(lblCurate)&&isgraphics(lblCurate), lblCurate.Text='Pick a project first.'; end
            return
        end
        dwellManualStore();
        n = cs_dwell_manual('count', dwMan);
        c = 'Clear';
        try
            c = uiconfirm(fig, sprintf(['Discard the curation for every track in this project?' ...
                '\n\n%d curated track(s), %d visit(s).\n\nThe file is copied to a dated backup ' ...
                'beside it first, so this can be undone by renaming that copy back.'], n(1), n(2)), ...
                'Clear all curation', 'Options', {'Clear','Cancel'}, 'DefaultOption', 2, ...
                'CancelOption', 2, 'Icon', 'warning');
        catch
        end
        if ~strcmp(c,'Clear')
            if ~isempty(lblCurate)&&isgraphics(lblCurate), lblCurate.Text='Clear cancelled.'; end
            return
        end
        bak = '';
        try, bak = cs_dwell_manual('clearAll', projectDir); catch ME
            lblCurate.Text = ['Clear failed: ' ME.message]; return
        end
        dwMan = []; dwPend = [];
        dwellDrawBrackets();
        if ~isempty(lblCurate) && isgraphics(lblCurate)
            if isempty(bak), lblCurate.Text = 'Curation cleared (there was no file to back up).';
            else, lblCurate.Text = sprintf('Cleared %d track(s); backup: %s', n(1), bak); end
            lblCurate.FontColor = [0.35 0.35 0.4];
        end
    end

    function dwellSaveCurated()
        if isempty(projectDir), return; end
        dwellManualStore();
        try
            cs_dwell_manual('save', projectDir, dwMan);
            n = cs_dwell_manual('count', dwMan);
            if ~isempty(lblDwell) && isgraphics(lblDwell)
                lblDwell.Text = sprintf('Saved %d curated track(s), %d visit(s) to cs_dwell_manual.csv', n(1), n(2));
            end
        catch ME
            if ~isempty(lblDwell) && isgraphics(lblDwell), lblDwell.Text = ['Save failed: ' ME.message]; end
        end
    end

    function dwellGrab(src)
        dwDrag = struct('h',src,'i',src.UserData(1),'c',src.UserData(2));
        fig.WindowButtonMotionFcn = @(~,~) dwellDragMove();
        fig.WindowButtonUpFcn     = @(~,~) dwellDragDone();
    end

    function t = dwellAxT()
        cp = axDwTrace.CurrentPoint; t = cp(1,1);
    end

    function dwellDragMove()
        if isempty(dwDrag.h) || ~isgraphics(dwDrag.h), return; end
        t = dwellAxT();
        set(dwDrag.h, 'XData', [t t]);
    end

    function dwellDragDone()
        fig.WindowButtonMotionFcn = []; fig.WindowButtonUpFcn = [];
        if isempty(dwDrag.h) || ~isgraphics(dwDrag.h), return; end
        t = dwDrag.h.XData(1); k = dwDrag.i; c = dwDrag.c;
        ev = dwellCuratedNow();
        if ~isempty(ev) && k <= size(ev,1)
            ev(k,c) = t;
            if ev(k,2) < ev(k,1), ev(k,:) = ev(k,[2 1]); end   % dragged past the other edge
            dwellSetCurated(ev);
        end
        dwDrag = struct('h',[],'i',0,'c',0);
    end

    function dwellRedraw(i)
        if isempty(dwellAnim) || ~isgraphics(axDwDens), return; end
        da = dwellAnim; n = da.n; if n<1, return; end
        if nargin<1 || isempty(i), i = da.i; end                 % no-arg (checkbox toggle) -> redraw current frame
        i = max(1,min(round(i),n)); dwellAnim.i = i;
        % movie backdrop: swap in the actual SPT frame at this track point, raw or noise-reduced
        if dwellOnMovie(da) && ~isempty(da.h.bg) && isgraphics(da.h.bg) && ~isempty(da.sptPath)
            if secsMode(), pg = round(da.fr(i)/max(trackDt(da.cellIndex),eps)); else, pg = round(da.fr(i)); end
            pg = min(max(pg+1,1), max(da.rawN,1));
            try
                im = dwellGray(imread(da.sptPath, pg));
                nr = strcmp(da.backdrop, 'noise-reduced movie');
                if nr, im = dwellNRFrame(im, pg); end
                set(da.h.bg, 'CData', im);
                if isempty(da.rawLo)
                    if nr
                        lo = 0; hi = dwellAnim.nrWhite;   % one scale for the whole movie: a dim molecule looks dim
                    else
                        s = sort(im(:)); lo = s(1); hi = s(max(1,round(0.999*numel(s))));   % robust hi (99.9%) so hot pixels don't darken it
                    end
                    if hi<=lo, hi = lo+1; end
                    da.rawLo = lo; da.rawHi = hi; dwellAnim.rawLo = lo; dwellAnim.rawHi = hi;
                    dwellApplyContrast();
                end
            catch, end
        end
        set(da.h.trail,'XData',da.xa(1:i),'YData',da.ya(1:i));
        idIn = find(da.ii(1:i)); set(da.h.dwell,'XData',da.xa(idIn),'YData',da.ya(idIn));
        inHead = da.ii(i);
        set(da.h.head,'XData',da.xa(i),'YData',da.ya(i),'MarkerFaceColor',tern(inHead,[0.95 0.2 0.25],[1 1 0.2]));
        try, if ~isempty(da.h.org), delete(da.h.org(isgraphics(da.h.org))); end, catch, end
        oh = gobjects(0);
        hold(axDwDens,'on');
        % One filled overlay per ticked channel. The pinned pair keeps this panel's published fill
        % colours; anything newly declared takes the shared rota (cs_channel_colour).
        DWPIN = struct('er',[0.2 1 0.35], 'mito',[1 0.25 1]);
        for kSh = 1:numel(chkDwChan)
            h = chkDwChan(kSh);
            if ~isgraphics(h) || ~strcmp(h.Enable,'on') || ~h.Value, continue; end
            kk_ = regexprep(char(h.Tag), '^dw_', '');
            oh = addOrgFill(oh, dwellOrgMask(da, kk_, da.fr(i)), cs_channel_colour(kk_, kSh, DWPIN));
        end
        % filled masks sit just ABOVE the backdrop but BELOW the outline/track (drop them to the
        % bottom, then push the backdrop below them) so the trajectory stays visible through the tint
        if ~isempty(oh)
            try, uistack(oh,'bottom'); if ~isempty(da.h.bg)&&isgraphics(da.h.bg), uistack(da.h.bg,'bottom'); end, catch, end
        end
        dwellAnim.h.org = oh;
        title(axDwDens, sprintf('%s · frame %d/%d%s', da.title, i, n, tern(inHead,' · INSIDE','')));
        dwellSyncCursor(i);
    end

    function m = dwellOrgMask(da, which, frameVal)
        % Cropped mask + its µm extent for ONE channel at this track point's movie frame — for a
        % FILLED overlay (like the players' tint) rather than an outline. Cached in da.orgCache (a
        % handle Map, shared with dwellAnim). Registration: seg µm/px = FOVUM/seg width; frame→seg
        % page = frame+1 (0-based; seconds mode divides by dt first). No imfinfo here — walking all
        % IFDs of the multi-thousand-frame seg stack was the toggle/scrub hang; an out-of-range page
        % just returns [] via the catch.
        %
        % `which` is a CHANNEL KEY. It used to be a two-way test — mito took da.mitoPath and
        % EVERYTHING ELSE took da.erPath — so a third channel silently read the ER stack and cached
        % under the ER slot: the wrong mask drawn under the right label, with no error. The path now
        % comes from the keyed da.seg, and the cache key is a string, so channels cannot collide.
        m = [];
        which = char(which);
        p = '';
        if isfield(da,'seg') && isstruct(da.seg) && isfield(da.seg, which), p = da.seg.(which); end
        if isempty(p) || ~isfile(p), return; end
        if secsMode(), fIdx = round(frameVal/max(trackDt(da.cellIndex),eps)); else, fIdx = round(frameVal); end
        segIdx = maskPageOf(fIdx + 1);      % 0-based frame -> 1-based frame -> its mask page
        keyv = sprintf('%s@%d', which, segIdx);
        if isKey(da.orgCache,keyv), m = da.orgCache(keyv); return; end
        try
            im = imread(p, segIdx); if size(im,3)==3, im = rgb2gray(im); end
            v = unique(im(:)); nz = v(v>0); fg = 1; if ~isempty(nz), fg = double(min(nz)); end
            ch = spt_seg_labels('get', p); if ~isempty(ch), fg = ch; end   % a chosen value wins
            mask = (im == fg);
            % The mask spans the same field as the tracks, in the SAME coordinate convention:
            % X_um = (0-based column) * pixUm, so the step is fov/(W-1) and column c (1-based) sits
            % at (c-1)*ux. It used to divide by W and place column c at c*ux, which shifts the whole
            % overlay by one camera pixel — 0.1 µm here, against contact sites 0.1-0.5 µm across.
            % Display only: the ER/mito DISTANCES come from Tool 1's CSV and are untouched by this,
            % which is exactly why the drawn mask could disagree with the numbers beside it.
            fovc = trackFov(da.cellIndex);
            segH = size(mask,1); segW = size(mask,2);
            ux = fovc/max(segW-1,1); uy = fovc/max(segH-1,1);
            c0 = max(1,floor(da.xlim(1)/ux)+1); c1 = min(segW,ceil(da.xlim(2)/ux)+1);
            r0 = max(1,floor(da.ylim(1)/uy)+1); r1 = min(segH,ceil(da.ylim(2)/uy)+1);
            if c1>c0 && r1>r0
                m = struct('mask', mask(r0:r1, c0:c1), ...
                           'xd',[(c0-1)*ux (c1-1)*ux], 'yd',[(r0-1)*uy (r1-1)*uy]);
            end
        catch, m = []; end
        da.orgCache(keyv) = m;    % orgCache is a handle Map → persists to dwellAnim
    end

    function oh = addOrgFill(oh, M, col)   % translucent filled mask overlay (ER/mito), like the players' tint
        if isempty(M) || ~any(M.mask(:)), return; end
        [hh,ww] = size(M.mask);
        rgb = cat(3, col(1)*ones(hh,ww), col(2)*ones(hh,ww), col(3)*ones(hh,ww));
        oh(end+1) = image(axDwDens, 'XData',M.xd, 'YData',M.yd, 'CData',rgb, 'AlphaData', double(M.mask)*0.42, 'HitTest','off'); %#ok<AGROW>
    end

    function onDwellPlay()
        if isempty(dwellAnim) || dwellAnim.n < 2, if ~isempty(lblDwAnim)&&isgraphics(lblDwAnim), lblDwAnim.Text='Click a track row first.'; end, return; end
        if isstruct(dwellAnim) && dwellAnim.playing, dwellStopTimer(); return; end
        fps = 10; if ~isempty(eDwFps) && isgraphics(eDwFps), fps = eDwFps.Value; end
        dwellRedraw(1);
        t = timer('ExecutionMode','fixedRate','Period',max(0.03,round(1000/fps)/1000),'BusyMode','drop', ...
                  'Tag','sptAnalyzeDwell','TimerFcn',@(s,e) dwellTick(), 'ErrorFcn',@(s,e) delete(s));
        dwellAnim.timer = t; dwellAnim.playing = true;
        if ~isempty(btnDwPlay) && isgraphics(btnDwPlay), btnDwPlay.Text = '⏸ Stop'; end
        start(t);
    end

    function dwellTick()
        if isempty(dwellAnim) || ~isgraphics(axDwDens), dwellStopTimer(); return; end
        i = dwellAnim.i + 1; if i > dwellAnim.n, i = 1; end
        dwellRedraw(i);
        if ~isempty(sldDwFrame) && isgraphics(sldDwFrame), try, sldDwFrame.Value = i; catch, end, end
    end

    function closeVWd(v)
        % Idempotent close. VideoWriter writes the MP4 index (moov) in close() and nowhere else, so
        % a save interrupted by Ctrl-C or by the window closing leaves a file that holds every frame
        % and that no player can open. onCleanup runs it on every exit path.
        try, if ~isempty(v) && isvalid(v), close(v); end, catch, end
    end

    function dwellStopTimer()
        if isempty(dwellAnim) || ~isstruct(dwellAnim), return; end
        try, if ~isempty(dwellAnim.timer) && isa(dwellAnim.timer,'timer') && isvalid(dwellAnim.timer), stop(dwellAnim.timer); delete(dwellAnim.timer); end, catch, end
        dwellAnim.timer = []; dwellAnim.playing = false;
        if ~isempty(btnDwPlay) && isgraphics(btnDwPlay), btnDwPlay.Text = '▶ Play'; end
    end

    function onDwellScrub()
        if isempty(dwellAnim) || isempty(sldDwFrame) || ~isgraphics(sldDwFrame), return; end
        dwellStopTimer(); dwellRedraw(sldDwFrame.Value);
    end

    function onDwellSaveVideo()
        if isempty(dwellAnim) || dwellAnim.n < 2, if ~isempty(lblDwAnim)&&isgraphics(lblDwAnim), lblDwAnim.Text='Click a track row first.'; end, return; end
        dwellStopTimer();
        deflt = fullfile(tern(isempty(projectDir),pwd,projectDir), [dwellAnim.name '.mp4']);
        [fn,fp] = uiputfile({'*.mp4','MPEG-4';'*.avi','Motion JPEG AVI'},'Save track animation', deflt);
        if isequal(fn,0), return; end
        out = fullfile(fp,fn); [~,~,ext] = fileparts(out);
        fps = 10; if ~isempty(eDwFps) && isgraphics(eDwFps), fps = eDwFps.Value; end
        if ~isempty(lblDwAnim)&&isgraphics(lblDwAnim), lblDwAnim.Text='Rendering video…'; drawnow; end
        vw = []; tmp = [tempname '.png']; sz = [];
        try
            if strcmpi(ext,'.avi'), vw = VideoWriter(out,'Motion JPEG AVI'); else, vw = VideoWriter(out,'MPEG-4'); end
            vw.FrameRate = max(1,round(fps)); open(vw);
            vwGuard = onCleanup(@() closeVWd(vw));   % moov is written in close() and only there
            for i = 1:dwellAnim.n
                dwellRedraw(i); drawnow;
                exportgraphics(axDwDens, tmp, 'Resolution',120); im = imread(tmp);
                [im, sz] = spt_video_fit(im, sz);   % a multiple of 16: even alone still shears on a Mac (spt_video_fit)
                writeVideo(vw, im);
            end
            close(vw); if isfile(tmp), delete(tmp); end
            if ~isempty(lblDwAnim)&&isgraphics(lblDwAnim), lblDwAnim.Text = ['Saved ' out]; end
        catch ME
            try, if ~isempty(vw), close(vw); end, catch, end
            if ~isempty(lblDwAnim)&&isgraphics(lblDwAnim), lblDwAnim.Text = ['Video failed: ' ME.message]; end
        end
    end

    % ---- Compare tab: the services it gets, and the hooks the tests drive -------------------------
    function c = cmpCtx()
        % Everything spt_compare_tab needs from the rest of the tool, and nothing more. It reads
        % these; it never writes the shared state, because comparing must not change what is compared.
        % NESTED functions, not @() CSW: an anonymous handle captures the VALUE at construction,
        % so the tab would have read the empty CSW the app starts with for the rest of the session.
        c = struct('anaDir', @ensureAnaDir, 'ensureCSW', @ensureCSWloaded, 'ensureDD', @ensureDDloaded, ...
                   'csw', @cswNow, 'dd', @ddNow, 'exptCtl', @exptCtlLive, 'matched', @matchedLive, ...
                   'siteTrackStats', @siteTrackStats);
    end
    function v = cswNow(), v = CSW; end
    function v = ddNow(), v = DD; end
    function v = exptCtlLive(), v = exptCtl; end
    function v = matchedLive(), v = matched; end
    function varargout = cmpSetCellsHook(varargin)
        if isempty(cmpApi), return; end
        [varargout{1:nargout}] = cmpApi.setCells(varargin{:});
    end
    function varargout = cmpCellListHook(varargin)
        if isempty(cmpApi), varargout = {{}}; return; end
        [varargout{1:nargout}] = cmpApi.cellList(varargin{:});
    end
    function varargout = cmpLoadHook(varargin)
        if isempty(cmpApi), varargout = {false}; return; end
        [varargout{1:nargout}] = cmpApi.load(varargin{:});
    end

    % ================= Tab 7 · Experiment (multi-folder ingest + condition manifest) =================
    % Gather cells from several analysis folders (each day/batch), assign each a CONDITION, and save a
    % manifest that REFERENCES the folders (never merges the TrackStructs). The Compare tab can then
    % group across the whole dataset by condition. This is the scaling layer for many cells/conditions.
    function buildExperimentTab(parent)
        % The SHARED experiment panel (same component every tool embeds). Seed with the current
        % project's analysis folder if one is open; the user adds more day/batch folders here.
        seed = {}; if ~isempty(projectDir) && isfolder(fullfile(projectDir,'analysis')), seed = {fullfile(projectDir,'analysis')}; end
        opts = struct('tool',mode); opts.seedFolders = seed;   % assign after (struct('f',{}) would make an empty struct)
        % Editing a calibration here must reach the TOP BAR and the files, not just this table.
        % Without this the manifest held the corrected value, spt_project_calib now honoured it, and
        % nothing asked it again until the project was reopened — so the tool went on analysing at
        % the fallback while the Experiment tab displayed the correction. onCalAuto re-resolves and,
        % because an edited pixel size counts as supported, persists it to cs_calib.mat, which is
        % what every downstream stage reads.
        opts.onChange = @(m) onManifestChanged();
        exptCtl = spt_experiment_panel(parent, opts);
    end

    % ================= Tab 8 · Engagement (diffusion contrast at the organelle) =================
    % Per CELL, not per site: this asks whether molecules are slowed where they meet the organelle,
    % which needs no contact-site mapping at all — only the per-localization distance the build
    % already carries. That makes it usable on a plate of cells that were never picked or mapped.
    function buildEngageTab(parent)
        g = uigridlayout(parent,[3 1],'RowHeight',{34,26,'1x'},'Padding',[10 10 10 10],'RowSpacing',6);
        r = uigridlayout(g,[1 18],'ColumnWidth',{36,120, 36,64, 56,48,48,36, 62,50, 52,48, 62,50, 78, 78, 42, 112}, ...
            'Padding',[0 0 0 0],'ColumnSpacing',5);
        uilabel(r,'Text','data','HorizontalAlignment','right');
        engDd = uidropdown(r,'Items',{'current project','experiment (all folders)'},'Value','current project', ...
            'Tooltip','This project''s active build, or every folder in the Experiment tab (each folder''s own build).');
        uilabel(r,'Text','near','HorizontalAlignment','right');
        engKey = uidropdown(r,'Items',{'mito','er'},'Value','mito', ...
            'Tooltip','Which reference channel counts as the interface.');
        uilabel(r,'Text','distance µm','HorizontalAlignment','right', ...
            'Tooltip',['The engagement zone: a step counts as BOUND when it STARTS at a signed ' ...
            'distance <= this. The distance is SIGNED — negative is INSIDE the organelle mask — so ' ...
            'd = 0.1 means "inside, or within 100 nm outside", and everything inside is already ' ...
            'included. Set a NEGATIVE d to require being at least that far inside. ' ...
            'The two boxes are the ENDS of a scan and the third is how many values between them ' ...
            '(6 over 0.01-0.3 gives 0.01, 0.068, 0.126, 0.184, 0.242, 0.3). Scan rather than fixing ' ...
            'one value: the distance at which the contrast disappears is itself a result — roughly ' ...
            'the depth of the engaged layer — and one number chosen up front hides it.']);
        % NEGATIVE thresholds are allowed. The distance is SIGNED — negative is inside the mask —
        % and the zone test is `dist <= d`, so a positive d already includes everything inside plus
        % a shell of that width outside. A NEGATIVE d asks the stricter question: count only what is
        % at least |d| INSIDE the organelle. The limits used to start at 0.01, which made that
        % question unaskable and left the impression that inside-the-mask localizations were being
        % missed. They never were.
        engD0 = uispinner(r,'Limits',[-2 5],'Value',0.05,'Step',0.05,'ValueDisplayFormat','%.3g');
        engD1 = uispinner(r,'Limits',[-2 5],'Value',0.30,'Step',0.05,'ValueDisplayFormat','%.3g');
        engN  = uispinner(r,'Limits',[1 20],'Value',6,'Step',1,'Tooltip','How many distances to scan between those two.');
        uilabel(r,'Text','precision nm','HorizontalAlignment','right', ...
            'Tooltip','Localization precision, for the noise floor subtracted from every step.');
        engSig = uispinner(r,'Limits',[0 500],'Value',30,'Step',5);
        uilabel(r,'Text','min steps','HorizontalAlignment','right', ...
            'Tooltip',['A cell needs this many steps in EACH class — bound AND free — before a D ' ...
            'ratio is reported; below it the row shows a dash and says "too few steps (bound N, ' ...
            'free M)". It guards the RATIO only: a D from 12 steps is not a measurement. The ' ...
            'occupancy columns ignore it, because counting localizations needs no step statistics, ' ...
            'so a sparse cell still gets an occupancy.']);
        engMin = uispinner(r,'Limits',[5 5000],'Value',100,'Step',25);
        uilabel(r,'Text','engaged ≥','HorizontalAlignment','right', ...
            'Tooltip',['A TRACK counts as engaged when at least this fraction of its own ' ...
                       'localizations lie inside the zone. 0.5 = "spends more than half its time ' ...
                       'at the organelle". This sets the "eng %" column, which is the share of ' ...
                       'MOLECULES engaged — not the share of time, and not weighted by track length.']);
        engEngF = uispinner(r,'Limits',[0.05 1],'Value',0.5,'Step',0.05,'ValueDisplayFormat','%.2f');
        uibutton(r,'Text','▶ Compute','FontWeight','bold','BackgroundColor',[0.18 0.45 0.70],'FontColor','w', ...
            'ButtonPushedFcn',@(s,e) onEngageCompute());
        uibutton(r,'Text','Export CSV','ButtonPushedFcn',@(s,e) onEngageExport(), ...
            'Tooltip','One row per cell per distance, with the step counts — the file you would score compounds from.');
        engNEx = uispinner(r,'Limits',[1 12],'Value',5,'Step',1, ...
            'Tooltip','How many example tracks to DRAW per condition. The export writes all of them.');
        bEngEx = uibutton(r,'Text','Examples → Tool 3','ButtonPushedFcn',@(s,e) onEngageExamples(), ...
            'Tooltip',['Write a TrackStruct holding every track that touches the zone — the same ' ...
                       'population D_bound is built from — and open it in Tool 2 with Load ' ...
                       'TrackStruct… for the player, MSD, stepwise D(t), CSD and the per-track D ' ...
                       'export, on exactly these tracks.']);
        engLbl = uilabel(g,'Text','Needs a built TrackStruct with a mito/ER distance. Set the project, then Compute.', ...
            'FontColor',[0.2 0.4 0.5],'WordWrap','on');
        mn = uigridlayout(g,[1 2],'ColumnWidth',{'1.15x','0.85x'},'Padding',[0 0 0 0],'ColumnSpacing',8);
        engTbl = uitable(mn,'ColumnName',{'cell','condition','d µm','D bound','D free','ratio', ...
                                          'occ med','eng %','k_off /s','k_on /s','n bound','n free','note'}, ...
            'ColumnWidth',{'1x',80,42,54,54,48,50,44,54,50,50,50,120});
        rc = uigridlayout(mn,[3 1],'RowHeight',{'1x','1x','1.1x'},'Padding',[0 0 0 0],'RowSpacing',6);
        engAxCell = uiaxes(rc); title(engAxCell,'D ratio per cell (at the chosen distance)');
        engAxScan = uiaxes(rc); title(engAxScan,'D ratio vs engagement distance');
        % The examples. A number on a plot is a claim about trajectories; this is the trajectories.
        engAxEx = uiaxes(rc); title(engAxEx,'example tracks at the interface (Compute to fill)');
        engAxCell.Layout.Row = 1; engAxScan.Layout.Row = 2; engAxEx.Layout.Row = 3;
        spt_axes_policy([engAxCell engAxScan engAxEx]);
    end

    function onEngageCompute()
        if ~ensureTracksLoaded()
            engLbl.Text = 'No built TrackStruct for this project — build it in Tool 3 first.'; return;
        end
        % HAND-REJECTED TRACKS ARE DROPPED BEFORE THE RATIO IS COMPUTED. That is the whole point of
        % curating: look at a track, decide it is not real, and have the number change. Re-read from
        % disk each time so a rejection made in Tool 2 (a separate app on the same project) is
        % honoured here without reopening.
        try, trkEx = cs_track_exclusions('load', projectDir); catch, trkEx = []; end
        T = cs_track_exclusions('apply', trkEx, buildTracks);
        nEx = cs_track_exclusions('count', trkEx);
        % ...then whole cells the Experiment tab excluded. Order matters only for the counts: track
        % rejections inside an excluded cell are still counted as rejections, which is honest.
        [keepC, nDropC] = engageKeepCells(T);
        T = T(keepC);
        if isempty(T)
            engLbl.Text = sprintf(['Every cell is marked EXCLUDE on the Experiment tab (%d of %d), ' ...
                'so there is nothing left to measure.'], nDropC, numel(buildTracks));
            return
        end
        % The data dropdown offers 'experiment (all folders)' and this function has only ever
        % measured the CURRENT project's build. A control that silently does nothing is worse than
        % one that is absent, so it says which it used rather than letting the label imply the other.
        engScopeNote = '';
        if ~isempty(engDd) && isgraphics(engDd) && contains(string(engDd.Value),'experiment')
            engScopeNote = '  ·  NOTE: measured THIS project''s build only — cross-folder pooling is not implemented here yet.';
        end
        dl = linspace(engD0.Value, engD1.Value, round(engN.Value));
        o = struct('dUm',dl, 'key',engKey.Value, 'sigmaUm',engSig.Value/1000, 'minSteps',engMin.Value);
        try
            E = cs_mito_engage(T, o);
        catch ME
            engLbl.Text = ['Engagement failed: ' ME.message]; return;
        end
        engLast = E;
        engExN = nEx; engDropC = nDropC;
        if ~isempty(bEngEx) && isgraphics(bEngEx)
            bEngEx.Text = 'Examples → Tool 2';
            bEngEx.BackgroundColor = [0.96 0.96 0.96];
            bEngEx.FontWeight = 'normal';
        end

        % PER-TRACK OCCUPANCY, at every distance in the scan. Cheap (it is a count), and per
        % distance because the table is per cell x distance and occupancy varies with d exactly as
        % the ratio does. Computed on the SAME curated T, so the two columns of a row describe the
        % same set of molecules.
        engOccT = struct('med',nan(size(E)), 'eng',nan(size(E)), 'n',zeros(size(E)), ...
                         'kOff',nan(size(E)), 'kOn',nan(size(E)), ...
                         'nEnd',zeros(size(E)), 'nCens',zeros(size(E)), ...
                         'tB',zeros(size(E)), 'tF',zeros(size(E)), 'perTrack',{{}});
        for q = 1:numel(dl)
            [ptq, pcq] = cs_track_occupancy(T, struct('dUm',dl(q), 'key',engKey.Value, ...
                'minLoc',5, 'engFrac',engEngF.Value));
            % Kinetics at the same distance and on the same curated set, so every column of a table
            % row describes one partition of one set of molecules.
            kq = cs_zone_kinetics(T, struct('dUm',dl(q), 'key',engKey.Value, 'minLoc',5));
            for k = 1:numel(pcq)
                engOccT.med(k,q) = pcq(k).occMedian;
                engOccT.eng(k,q) = pcq(k).engagedFrac;
                engOccT.n(k,q)   = pcq(k).nScored;
                engOccT.kOff(k,q)= kq(k).kOff;   engOccT.kOn(k,q)  = kq(k).kOn;
                engOccT.nEnd(k,q)= kq(k).nEnd;   engOccT.nCens(k,q)= kq(k).nCensored;
                engOccT.tB(k,q)  = kq(k).tBound; engOccT.tF(k,q)   = kq(k).tFree;
            end
            engOccT.perTrack{q} = ptq;
        end
        cond = engageConditions({E(:,1).file});
        try
            [selEx, ~, dEx] = engageExampleSel();
            drawEngageExamples(selEx, dEx);
        catch MEx
            if isgraphics(engAxEx), cla(engAxEx); title(engAxEx, ['examples unavailable: ' MEx.message]); end
        end

        % Table: every cell at every distance, so a cell that only engages at one radius is visible
        % rather than hidden behind a single chosen number.
        D = cell(numel(E), 13); rr = 0;
        for k = 1:size(E,1)
            for q = 1:size(E,2)
                rr = rr + 1; e = E(k,q);
                D(rr,:) = {e.file, cond{k}, sprintf('%.3g',e.dUm), ...
                    numOrDash(e.Dbound), numOrDash(e.Dfree), numOrDash(e.Dratio), ...
                    numOrDash(engOccT.med(k,q)), pctOrDash(engOccT.eng(k,q)), ...
                    kOrDash(engOccT.kOff(k,q), engOccT.nEnd(k,q)), numOrDash(engOccT.kOn(k,q)), ...
                    sprintf('%d',e.nBound), sprintf('%d',e.nFree), tern(e.ok,'',e.why)};
            end
        end
        engTbl.Data = D;

        % per-cell ratio at the LAST distance in the scan that the cell could answer at
        cla(engAxCell); hold(engAxCell,'on');
        qMid = max(1, round(size(E,2)/2));
        vals = arrayfun(@(e) e.Dratio, E(:,qMid));
        okc  = arrayfun(@(e) e.ok, E(:,qMid));
        [ug,~,gi] = unique(cond(:),'stable');
        for j = 1:numel(ug)
            v = vals(gi==j & okc); if isempty(v), continue; end
            xj = j + 0.12*(rand(numel(v),1)-0.5)*2;
            plot(engAxCell, xj, v, 'o','MarkerFaceColor',[0.45 0.55 0.75],'MarkerEdgeColor','none','MarkerSize',5);
            plot(engAxCell, j, median(v), '_','Color',[0.85 0.25 0.2],'MarkerSize',26,'LineWidth',2);
        end
        yline(engAxCell, 1, ':', 'no contrast');   % the null: bound and free diffuse alike
        hold(engAxCell,'off');
        xlim(engAxCell,[0.5 numel(ug)+0.5]); xticks(engAxCell,1:numel(ug)); xticklabels(engAxCell,ug);
        xtickangle(engAxCell, tern(numel(ug)>4,30,0));
        ylabel(engAxCell,'D bound / D free');
        title(engAxCell, sprintf('D ratio per cell at d = %.3g µm', E(1,qMid).dUm));

        % the scan: one line per condition, median over its cells
        cla(engAxScan); hold(engAxScan,'on'); leg = {};
        for j = 1:numel(ug)
            m = nan(1,size(E,2));
            for q = 1:size(E,2)
                v = arrayfun(@(e) e.Dratio, E(gi==j,q));
                v = v(isfinite(v)); if ~isempty(v), m(q) = median(v); end
            end
            if all(isnan(m)), continue; end
            plot(engAxScan, dl, m, '-o','LineWidth',1.4,'MarkerSize',4); leg{end+1} = ug{j}; %#ok<AGROW>
        end
        yline(engAxScan, 1, ':');
        hold(engAxScan,'off'); xlabel(engAxScan,'engagement distance (µm)'); ylabel(engAxScan,'median D ratio');
        if ~isempty(leg), legend(engAxScan, leg, 'Location','best'); end
        title(engAxScan,'D ratio vs engagement distance');

        nOK = sum(arrayfun(@(e) e.ok, E(:)));
        % Name the curation on the status line. A ratio computed after rejecting tracks is a
        % different measurement from one computed before, and the difference must not be invisible.
        exTxt = '';
        if engExN > 0
            exTxt = sprintf('  ·  %d hand-rejected track(s) EXCLUDED (analysis/track_exclusions.csv)', engExN);
        end
        if engDropC > 0
            exTxt = sprintf('%s  ·  %d cell(s) EXCLUDED on the Experiment tab', exTxt, engDropC);
        end
        engLbl.Text = sprintf(['%d cell(s) x %d distance(s) · %d answered · %s within %.3g–%.3g µm · ' ...
            'precision %g nm · min %d steps per class. A ratio below 1 means slowed at the interface; ' ...
            '1 means no contrast.%s%s'], size(E,1), size(E,2), nOK, engKey.Value, dl(1), dl(end), ...
            engSig.Value, round(engMin.Value), exTxt, engScopeNote);
    end

    function closeIfOpen(fid)
        try, if ~isempty(fid) && fid > 2 && ~isempty(fopen(fid)), fclose(fid); end, catch, end
    end

    function writeWideCsv(fp, colNames, cols)
        % One column per group, ragged — the shape a Prism Column data table expects. Short columns
        % are padded with EMPTY fields, not zeros or NaN: Prism reads an empty cell as "no value"
        % and a 0 as a measurement of zero, which would drag every mean it computes.
        n = max([0, cellfun(@numel, cols)]);
        fid3 = fopen(fp,'w');
        if fid3 < 0, return; end
        hdr = cellfun(@(c) csvq(char(c)), colNames(:)', 'uni', 0);
        fprintf(fid3,'%s\n', strjoin(hdr,','));
        for r = 1:n
            cells_ = cell(1,numel(cols));
            for c = 1:numel(cols)
                if r <= numel(cols{c}), cells_{c} = sprintf('%.6g', cols{c}(r)); else, cells_{c} = ''; end
            end
            fprintf(fid3,'%s\n', strjoin(cells_,','));
        end
        fclose(fid3);
    end

    function t = kOrDash(v, nEnd)
        % A k_off of 0 is not a rate — it is "no episode was seen to end here", which happens when
        % every episode is still running when its track stops. Showing 0 would read as "never
        % unbinds", the opposite of "unmeasured", so it shows a dash and the export carries n_ended.
        if ~(isscalar(v) && isfinite(v)) || nEnd < 1, t = '—'; else, t = sprintf('%.3g', v); end
    end

    function t = pctOrDash(v)
        if isscalar(v) && isfinite(v), t = sprintf('%.0f%%', 100*v); else, t = '—'; end
    end

    function c = engageConditions(files)
        % Condition per cell from the experiment manifest, matched on the cell FILE name. Falls back
        % to the file itself, exactly as the Compare tab does in project mode — a label that is
        % honest about being one cell rather than a group.
        c = files(:)';
        for i = 1:numel(c), if isempty(c{i}), c{i} = sprintf('cell %d', i); end, end
        if isempty(exptCtl) || ~isstruct(exptCtl), return; end
        try, cells = exptCtl.getCells(); catch, return; end
        if isempty(cells), return; end
        for i = 1:numel(c)
            for k = 1:numel(cells)
                if strcmp(char(cells(k).file), files{i}) && ~isempty(cells(k).condition)
                    c{i} = char(cells(k).condition); break;
                end
            end
        end
    end

    function T = pickerTracks()
        % The cells the picker offers. Excluded cells are dropped here rather than greyed out in its
        % dropdown: the picker also has "Detect all", which would otherwise pick sites in a cell the
        % Experiment tab says not to analyse, and those sites go on to the mapper and to Dwell.
        % Hand-rejected tracks are blanked (ctTracks), so the picker's density — and every loc/trk
        % count it shows — is built from the same filtered set as Refine, the mapper and the export.
        T = ctTracks();
        if isempty(T), return; end
        [keep, nDrop] = engageKeepCells(T);
        if nDrop > 0
            T = T(keep);
            lblCS.Text = sprintf('%d cell(s) marked EXCLUDE on the Experiment tab are not offered here.', nDrop);
        end
    end

    function [keep, nDrop] = engageKeepCells(Tracks)
        % Cells the Experiment tab has marked EXCLUDE are dropped before anything is measured. That
        % flag is the durable, per-cell judgement — a dying cell, bad segmentation, a density far off
        % the rest — and cs_experiment_aggregate has always honoured it. Engagement did not, so the
        % same plate gave one answer in Compare and another here, with nothing on screen to say why.
        %
        % Matched on the cell FILE name, the same key engageConditions uses, so a cell cannot be
        % excluded under one identity and grouped under another.
        keep = true(1, numel(Tracks)); nDrop = 0;
        if isempty(exptCtl) || ~isstruct(exptCtl), return; end
        try, cells = exptCtl.getCells(); catch, return; end
        if isempty(cells) || ~isfield(cells,'exclude'), return; end
        for i = 1:numel(Tracks)
            f = ''; if isfield(Tracks(i),'file'), f = char(Tracks(i).file); end
            if isempty(f), continue; end
            h = find(strcmp({cells.file}, f), 1);
            if ~isempty(h) && ~isempty(cells(h).exclude) && logical(cells(h).exclude)
                keep(i) = false; nDrop = nDrop + 1;
            end
        end
    end

    function [selE, TsubE, dEx] = engageExampleSel()
        % The shared selection: every track with at least one step STARTING in the zone, at the
        % scan's middle distance — the same distance the per-cell plot reports, so the pictures and
        % the number describe the same thing.
        selE = []; TsubE = []; dEx = NaN;
        if ~ensureTracksLoaded() || isempty(buildTracks), return; end
        dl = linspace(engD0.Value, engD1.Value, round(engN.Value));
        dEx = dl(max(1, round(numel(dl)/2)));
        % The SAME curated set the ratio was computed on — otherwise the gallery would show, and the
        % export would hand to Tool 2, tracks the number no longer counts.
        try, trkEx = cs_track_exclusions('load', projectDir); catch, trkEx = []; end
        Tcur = cs_track_exclusions('apply', trkEx, buildTracks);
        Tcur = Tcur(engageKeepCells(Tcur));      % the same cells the ratio was computed on
        % KEEP IT. sel.cellIndex and sel.cols index THIS array: excluded cells shift every cell
        % index, and a rejected track shifts every column after it. Reading the gallery out of
        % buildTracks instead drew a different cell's tracks under this cell's name, and errored
        % outright whenever the column ran past the end of whichever cell it landed on.
        engExTracks = Tcur;
        [selE, TsubE] = cs_engage_examples(Tcur, struct('dUm',dEx,'key',engKey.Value));
    end

    function T = exampleCell(s)
        % The cell a selection row refers to, from the array the selection was made on. The file name
        % is the check: an index that no longer means what it did shows up here rather than as a
        % gallery of the wrong cell's tracks.
        T = [];
        if ~isempty(engExTracks) && s.cellIndex >= 1 && s.cellIndex <= numel(engExTracks)
            cand = engExTracks(s.cellIndex);
            if isempty(s.file) || strcmp(char(cand.file), char(s.file)), T = cand; return; end
        end
        src = engExTracks; if isempty(src), src = buildTracks; end
        hit = find(strcmp({src.file}, char(s.file)), 1);      % fall back on the name itself
        if ~isempty(hit), T = src(hit); end
    end

    function drawEngageExamples(selE, dEx)
        % One ROW per condition, N tracks across. Each track is drawn on its own crop of the
        % organelle mask, so "around the mitochondria" is literal rather than implied, and each
        % localization is coloured by whether it is INSIDE the zone — the same test that decides
        % which pool its step joins.
        if isempty(engAxEx) || ~isgraphics(engAxEx), return; end
        cla(engAxEx); engAxEx.Visible = 'on';
        if isempty(selE)
            title(engAxEx,'example tracks — nothing selected'); return;
        end
        nPer = 5; if ~isempty(engNEx) && isgraphics(engNEx), nPer = round(engNEx.Value); end
        cond = engageConditions({selE.file});
        [ug,~,gi] = unique(cond(:),'stable');

        PAD = 0.55;                 % µm of margin around each track, so the mask context is visible
        CELLW = 1.0;                % one grid cell of the gallery, in normalized units
        hold(engAxEx,'on');
        rng(7);                     % a fixed seed: the same examples every time you press Compute
        nDrawn = 0;
        for j = 1:numel(ug)
            rows = find(gi == j);
            % Flatten (cell, track) pairs for this condition, then take an unbiased sample of them.
            pairs = [];
            for r = rows(:)'
                for c = selE(r).cols, pairs(end+1,:) = [r c]; end %#ok<AGROW>
            end
            if isempty(pairs), continue; end
            take = pairs(randperm(size(pairs,1), min(nPer, size(pairs,1))), :);
            for m = 1:size(take,1)
                k = take(m,1); c = take(m,2);
                T = exampleCell(selE(k));
                if isempty(T) || c > size(T.matrix,2), continue; end
                X = T.matrix(:,c,2); Y = T.matrix(:,c,3);
                ok = isfinite(X) & isfinite(Y); X = X(ok); Y = Y(ok);
                if numel(X) < 2, continue; end
                [dv, have] = cs_channel_dist(T, engKey.Value, 'tracked');
                inz = false(size(X));
                if have && numel(dv) == numel(T.matrix(:,:,1))
                    Dm = reshape(dv, size(T.matrix,1), size(T.matrix,2));
                    dcol = Dm(:,c); inz = dcol(ok) <= dEx;
                end
                % place this track in the gallery grid, scaled so every panel is the same size
                x0 = min(X)-PAD; x1 = max(X)+PAD; y0 = min(Y)-PAD; y1 = max(Y)+PAD;
                sc = max(max(x1-x0, y1-y0), eps);
                gx = (m-1)*CELLW*1.06; gy = -(j-1)*CELLW*1.06;
                px = @(v) gx + (v - x0)/sc*CELLW;
                py = @(v) gy + (y1 - v)/sc*CELLW;           % larger y LOWER in the tile, as in Fiji
                drawMaskCrop(selE(k).file, [x0 x1 y0 y1], sc, gx, gy, CELLW);
                plot(engAxEx, px(X), py(Y), '-','Color',[0.45 0.5 0.62],'LineWidth',0.7);
                plot(engAxEx, px(X(~inz)), py(Y(~inz)), '.','Color',[0.55 0.6 0.7],'MarkerSize',6);
                plot(engAxEx, px(X(inz)),  py(Y(inz)),  '.','Color',[0.85 0.2 0.55],'MarkerSize',8);
                nDrawn = nDrawn + 1;
            end
            % Truncate from the LEFT: an unassigned cell falls back to its file name, and those
            % differ in their last few characters, not their first.
            lb = ug{j}; if numel(lb) > 20, lb = ['…' lb(end-18:end)]; end
            text(engAxEx, -0.06, -(j-1)*CELLW*1.06 + CELLW/2, lb, ...
                'HorizontalAlignment','right','FontSize',8.5,'FontWeight','bold','Interpreter','none');
        end
        hold(engAxEx,'off');
        axis(engAxEx,'equal'); engAxEx.XTick = []; engAxEx.YTick = [];
        engAxEx.XLim = [-1.6 max(nPer,1)*CELLW*1.06 + 0.1];
        title(engAxEx, sprintf(['example tracks at d = %.3g µm — %d shown, magenta = inside the zone ' ...
            '(grey mask = %s)'], dEx, nDrawn, engKey.Value), 'FontSize',8.5);
    end

    function drawMaskCrop(base, box, sc, gx, gy, CELLW)
        % The organelle mask under one example, cropped to that track's box. Best-effort: a project
        % whose segmentation cannot be resolved still gets the track and the colouring, which is
        % where the classification actually lives.
        try
            ov = resolveOverlay(base);
            p2 = ''; if isfield(ov,'seg') && isfield(ov.seg, engKey.Value), p2 = ov.seg.(engKey.Value); end
            if isempty(p2) || ~isfile(p2), return; end
            k = find(strcmp({buildTracks.file}, char(base)), 1);
            if isempty(k), return; end
            pxu = trackPx(k);
            im = imread(p2, 1); if size(im,3)==3, im = rgb2gray(im); end
            v = unique(im(:)); nz = v(v>0); fg = 1; if ~isempty(nz), fg = double(min(nz)); end
            ch = spt_seg_labels('get', p2); if ~isempty(ch), fg = ch; end  % a chosen value wins
            mask = (im == fg);
            % Same convention as everywhere else: X_um = (0-based col) * pixUm.
            c0 = max(1, floor(box(1)/pxu)+1); c1 = min(size(mask,2), ceil(box(2)/pxu)+1);
            r0 = max(1, floor(box(3)/pxu)+1); r1 = min(size(mask,1), ceil(box(4)/pxu)+1);
            if c1 <= c0 || r1 <= r0, return; end
            sub = mask(r0:r1, c0:c1);
            xa = gx + ([(c0-1) (c1-1)]*pxu - box(1))/sc*CELLW;
            ya = gy + (box(4) - [(r0-1) (r1-1)]*pxu)/sc*CELLW;   % first row at the TOP of the tile, as in Fiji
            rgbm = cat(3, 0.72*ones(size(sub)), 0.74*ones(size(sub)), 0.80*ones(size(sub)));
            image(engAxEx,'XData',xa,'YData',ya,'CData',rgbm,'AlphaData',double(sub)*0.75,'HitTest','off');
        catch
        end
    end

    function onEngageExamples(preset)
        % preset: write straight to this path and skip the Save dialog. The button passes nothing —
        % it asks. Callers that already know the file (the smokes) pass one, because a modal dialog
        % cannot be answered headlessly and the export would otherwise be untestable.
        if nargin < 1, preset = ''; end
        [selE, TsubE, dEx] = engageExampleSel();
        if isempty(selE), engLbl.Text = 'Build or load a TrackStruct first.'; return; end
        nTr = sum(arrayfun(@(x) numel(x.cols), selE));
        if nTr == 0
            engLbl.Text = sprintf('No track has a step starting within %.3g µm of %s — nothing to export.', ...
                dEx, engKey.Value);
            return
        end
        dst = fullfile(projectDir,'analysis'); if ~isfolder(dst), mkdir(dst); end
        % ASK where it goes. The name encodes the channel and the distance, which is what
        % distinguishes one export from the next, but a run is often better named for what it IS
        % ("baseline_only", "after_density_cut") and the tool cannot guess that.
        f = char(preset);
        if isempty(f)
            deflt = cs_ana_path(dst,'examples', sprintf('examples_%s_%.0fnm.mat', engKey.Value, dEx*1000));
            [fn, fp] = uiputfile({'*.mat','TrackStruct (*.mat)'}, 'Save the example tracks as', deflt);
            if isequal(fn,0)
                engLbl.Text = 'Export cancelled — nothing was written.'; return
            end
            f = fullfile(fp, fn);
            % The subset guard is name-based, so a file saved under a name that does not start with
            % examples_ could later be picked up as a BUILD and quietly analysed as one. Say so
            % rather than silently renaming what the user typed.
            [~, stemChk] = fileparts(f);
            if ~startsWith(stemChk,'examples_')
                uialert(ancestor(engLbl,'figure'), ...
                    sprintf(['"%s" does not start with "examples_". Subsets are recognised by that ' ...
                             'prefix and kept out of the Build selector; under this name the file ' ...
                             'can be made the active build, and every downstream stage would then ' ...
                             'measure a pre-selected subset.'], stemChk), ...
                    'Saved, but not recognised as a subset', 'Icon','warning');
            end
        end
        Tracks = TsubE; %#ok<NASGU>
        % The folder may not exist: uiputfile guarantees one, a preset path does not, and cs_ana_path
        % only creates the folder when IT builds the name.
        pdir = fileparts(f); if ~isempty(pdir) && ~isfolder(pdir), try, mkdir(pdir); catch, end, end
        try, save(f, 'Tracks', '-v7.3');
        catch ME, engLbl.Text = ['Could not write the examples: ' ME.message]; return; end
        nC = sum(arrayfun(@(x) ~isempty(x.cols), selE));
        [~, fb, fe] = fileparts(f);
        engLbl.Text = sprintf(['Wrote %d track(s) from %d cell(s) touching %s within %.3g µm -> %s   ' ...
            '·  In TOOL 2, hit "Load TrackStruct…" and pick %s%s for the interactive player over the ' ...
            'raw movie with the ER/mito overlay, plus MSD, stepwise D(t), CSD and the per-track D ' ...
            'export — on exactly these tracks. It is deliberately NOT offered in the Build selector: ' ...
            'it is a subset, not a build.'], nTr, nC, engKey.Value, dEx, f, fb, fe);
        logBuild(sprintf('Engagement examples: %d track(s), %d cell(s) -> %s', nTr, nC, f));
        % The button itself says it worked. The status line is a paragraph of text above the table
        % and a person who just clicked a button is looking at the button. Reset on the next
        % Compute, which is the natural boundary — no timer to outlive the figure.
        if ~isempty(bEngEx) && isgraphics(bEngEx)
            bEngEx.Text = '✓ Examples written';
            bEngEx.BackgroundColor = [0.83 0.93 0.83];
            bEngEx.FontWeight = 'bold';
        end
    end

    function onEngageExport()
        if isempty(engLast), engLbl.Text = 'Nothing to export — Compute first.'; return; end
        anaDir = ensureAnaDir(); if isempty(anaDir), return; end
        fn = cs_ana_path(anaDir,'export', sprintf('cs_engagement_%s.csv', regexprep(engKey.Value,'\W','_')));
        try
            fid = fopen(fn,'w');
            % Guarded: the per-cell file is closed explicitly below (before the per-track file is
            % written), so an unconditional fclose in the cleanup would close it twice.
            c = onCleanup(@() closeIfOpen(fid)); %#ok<NASGU>
            fprintf(fid,['cell,condition,d_um,D_bound,D_free,D_ratio,n_bound,n_free,n_crossing,' ...
                         'occupancy_pooled,occ_median_per_track,engaged_frac,n_tracks_scored,' ...
                         'k_off_per_s,k_on_per_s,n_ended,n_censored,t_bound_s,t_free_s,ok,note\n']);
            cond = engageConditions({engLast(:,1).file});
            for k = 1:size(engLast,1)
                for q = 1:size(engLast,2)
                    e = engLast(k,q);
                    om = NaN; ef = NaN; ns = 0; kf = NaN; kn = NaN; ne = 0; nc = 0; tb = 0; tf = 0;
                    if ~isempty(engOccT) && k <= size(engOccT.med,1) && q <= size(engOccT.med,2)
                        om = engOccT.med(k,q);  ef = engOccT.eng(k,q);  ns = engOccT.n(k,q);
                        kf = engOccT.kOff(k,q); kn = engOccT.kOn(k,q);
                        ne = engOccT.nEnd(k,q); nc = engOccT.nCens(k,q);
                        tb = engOccT.tB(k,q);   tf = engOccT.tF(k,q);
                    end
                    % n_ended and n_censored travel with the rates on purpose: a k_off from three
                    % completed episodes is not a rate, and a cell where most episodes are censored
                    % is saying its tracks are too short for the binding it contains.
                    fprintf(fid,'%s,%s,%.4g,%.6g,%.6g,%.6g,%d,%d,%d,%.4g,%.4g,%.4g,%d,%.6g,%.6g,%d,%d,%.6g,%.6g,%d,%s\n', ...
                        csvq(e.file), csvq(cond{k}), e.dUm, e.Dbound, e.Dfree, e.Dratio, ...
                        e.nBound, e.nFree, e.nStraddle, e.occupancy, om, ef, ns, ...
                        kf, kn, ne, nc, tb, tf, e.ok, csvq(e.why));
                end
            end
            fclose(fid); fid = -1;

            % PER-TRACK file as well. The per-cell rows are summaries; this is the distribution they
            % summarise — one row per molecule — which is what a Prism column plot needs and what
            % shows whether a cell is bimodal rather than merely intermediate.
            fn2 = strrep(fn,'.csv','_pertrack.csv');
            fid2 = fopen(fn2,'w');
            fprintf(fid2,'cell,condition,d_um,track_col,n_loc,n_inside,occupancy,engaged\n');
            for q = 1:numel(engOccT.perTrack)
                ptq = engOccT.perTrack{q};
                dq = engLast(1,q).dUm;
                for i = 1:numel(ptq)
                    ci = ptq(i).cellIndex;
                    cn = ''; if ci >= 1 && ci <= numel(cond), cn = cond{ci}; end
                    fprintf(fid2,'%s,%s,%.4g,%d,%d,%d,%.6g,%d\n', csvq(ptq(i).file), csvq(cn), ...
                        dq, ptq(i).srcCol, ptq(i).nLoc, ptq(i).nIn, ptq(i).occ, ptq(i).engaged);
                end
            end
            fclose(fid2);

            % POOLED BY CONDITION, wide — a Prism Column table per quantity. Prism wants one column
            % per group and one value per row, ragged, which is a different shape from the tidy
            % per-cell file above; one file per quantity rather than one wide file with blocks is
            % what lets each be pasted straight into its own graph.
            qMidX = max(1, round(size(engLast,2)/2));
            dPool = engLast(1,qMidX).dUm;
            tagP  = sprintf('%.0fnm', dPool*1000);
            perCellQ = { 'D_ratio',      arrayfun(@(e) e.Dratio, engLast(:,qMidX)) ; ...
                         'occ_median',   engOccT.med(:,qMidX) ; ...
                         'engaged_frac', engOccT.eng(:,qMidX) ; ...
                         'k_off_per_s',  engOccT.kOff(:,qMidX) ; ...
                         'k_on_per_s',   engOccT.kOn(:,qMidX) };
            [ugP,~,giP] = unique(cond(:),'stable');
            written = {};
            for qi = 1:size(perCellQ,1)
                v = perCellQ{qi,2};
                cols = cell(1,numel(ugP));
                for j = 1:numel(ugP)
                    x = v(giP==j); cols{j} = x(isfinite(x));
                end
                fp = strrep(fn,'.csv', sprintf('_pooled_%s_%s.csv', tagP, perCellQ{qi,1}));
                writeWideCsv(fp, ugP, cols); written{end+1} = perCellQ{qi,1}; %#ok<AGROW>
            end
            % ...and the per-TRACK occupancy, the distribution the per-cell medians summarise
            ptP = engOccT.perTrack{qMidX};
            if ~isempty(ptP)
                cols = cell(1,numel(ugP));
                for j = 1:numel(ugP)
                    keepJ = false(1,numel(ptP));
                    for ii = 1:numel(ptP)
                        ci = ptP(ii).cellIndex;
                        keepJ(ii) = ci >= 1 && ci <= numel(giP) && giP(ci) == j;
                    end
                    cols{j} = arrayfun(@(x) x.occ, ptP(keepJ));
                end
                fp = strrep(fn,'.csv', sprintf('_pooled_%s_track_occupancy.csv', tagP));
                writeWideCsv(fp, ugP, cols); written{end+1} = 'track_occupancy';
            end

            engLbl.Text = sprintf(['Exported %s  +  %s (one row per molecule)  +  %d pooled ' ...
                'Prism tables at d = %.3g µm (%s), one column per condition.'], ...
                fn, fn2, numel(written), dPool, strjoin(written,', '));
        catch ME
            engLbl.Text = ['Export failed: ' ME.message];
        end
    end

    function resetDownstream()
        % Clear ALL downstream (Refine/Sites/Dwell/Compare) in-memory state + caches so a project
        % switch or a Load never leaks a prior dataset's footprints/densities/results into the new one.
        try, dwellStopTimer(); catch, end   % stop any running Dwell animation before wiping results
        CSW = []; DD = []; siteDensCache = struct('key',{},'dens',{},'raw',{}); refNullCache = struct('key',{},'nullMax',{},'pmap',{});
        ctCache = []; ctCacheKey = ''; refDirty = false; refViewSite = 0;   % a different build: its blanked copy is stale
        dwellAnim = [];
        refFoot = []; refSelIdx = 0; refRowMap = []; siteSelIdx = 0; siteRowMap = []; siteMemberSel = 0;
        if ~isempty(refCbar) && isgraphics(refCbar), delete(refCbar); end; refCbar = [];
        if ~isempty(lstRefSites) && isgraphics(lstRefSites), lstRefSites.Items = {'(load first)'}; lstRefSites.ItemsData = []; end
        if ~isempty(axRef)      && isgraphics(axRef),      cla(axRef);  title(axRef,'footprint editor (load, then pick a site)'); end
        if ~isempty(axRad)      && isgraphics(axRad),      cla(axRad);  title(axRad,'radial concentration'); end
        if ~isempty(lblRefInfo) && isgraphics(lblRefInfo), lblRefInfo.Text = ''; end
        if ~isempty(ddRefWin)   && isgraphics(ddRefWin),   ddRefWin.Items = {'All windows'}; ddRefWin.Value = 'All windows'; end
        if ~isempty(tblSites)   && isgraphics(tblSites),   tblSites.Data = {}; end
        if ~isempty(axSite)     && isgraphics(axSite),     cla(axSite); title(axSite,'site inspector — density + footprint (Run mapper, click a row)'); end
        if ~isempty(lstMembers) && isgraphics(lstMembers), lstMembers.Items = {'—'}; end
        if ~isempty(ddWinFilt)  && isgraphics(ddWinFilt),  ddWinFilt.Items = {'All windows'}; ddWinFilt.Value = 'All windows'; end
        if ~isempty(sitePlayer) && isstruct(sitePlayer), try, sitePlayer.load([],[]); catch, end, end
    end

    function anaDir = ensureAnaDir()
        anaDir = '';
        if isempty(projectDir), return; end
        anaDir = fullfile(projectDir,'analysis'); if ~isfolder(anaDir), try, mkdir(anaDir); catch, anaDir=''; return; end, end
        % the mapper reads the build from disk — make sure the in-session one is persisted, under
        % the ACTIVE name so a named build is what the downstream stages pick up
        if isempty(tsName), tsName = activeTsName(anaDir); end
        if ensureTracksLoaded() && ~isfile(fullfile(anaDir,tsName))
            Tracks = buildTracks; try, save(fullfile(anaDir,tsName),'Tracks','-v7.3'); catch, end %#ok<NASGU>
        end
    end
    function ok = ensureCSWloaded()
        ok = ~isempty(CSW); if ok, return; end
        if isempty(projectDir), return; end
        f = fullfile(projectDir,'analysis','CSW_final.mat');
        if isfile(f), try, L = load(f); if isfield(L,'CSW')&&~isempty(L.CSW), CSW = L.CSW; ok = true; end, catch, end, end
        if ok, stampCSWfromManifest(); end
    end

    function ex = excludedCellFiles()
        % The Experiment tab's EXCLUDE flags, as a set of cell FILE names. Every per-cell list and
        % table filters through this, so one tick hides the cell everywhere - rather than only where
        % some record happens to carry a stamped copy of the flag. Same key engageKeepCells uses.
        ex = strings(1,0);
        if isempty(exptCtl) || ~isstruct(exptCtl), return; end
        try, cells = exptCtl.getCells(); catch, return; end
        if isempty(cells) || ~isfield(cells,'exclude') || ~isfield(cells,'file'), return; end
        m = arrayfun(@(c) ~isempty(c.exclude) && logical(c.exclude), cells);
        if any(m), ex = string({cells(m).file}); end
    end

    function stampCSWfromManifest()
        % THE EXPERIMENT TAB'S EXCLUDE FLAG IS THE TRUTH; CSW ONLY CARRIES A COPY OF IT.
        % cs_condition_apply stamps .condition/.day/.excluded onto each site record, and until now
        % nothing re-stamped them when CSW was loaded from disk or rebuilt by the mapper. So an
        % exclusion ticked a moment ago reached the Contact sites tab (it filters against the live
        % manifest through engageKeepCells) and the Engagement tab (same), while Refine, Sites and
        % Dwell went on measuring the excluded cell from a record that still said excluded = false.
        % One project, two answers, nothing on screen to say why.
        %
        % Stamping here, on every load, makes the manifest the single source of truth for every tab.
        % In memory only: opening a tab must not silently rewrite CSW_final.mat.
        if isempty(CSW) || isempty(exptCtl) || ~isstruct(exptCtl), return; end
        try, cells = exptCtl.getCells(); catch, return; end
        if isempty(cells) || ~isfield(cells,'exclude') || ~isfield(cells,'file'), return; end
        try
            R = cs_condition_apply(CSW, struct('manifest', struct('cells', cells), ...
                'save', false, 'verbose', false));
            if isfield(R,'CSW') && ~isempty(R.CSW), CSW = R.CSW; end
        catch
            % a manifest that does not match this build is not a reason to lose the sites
        end
    end
    function ok = ensureDDloaded()
        ok = ~isempty(DD) && isfield(DD,'events'); if ok, return; end
        if isempty(projectDir), return; end
        f = cs_ana_path(fullfile(projectDir,'analysis'),'find','cs_window_dwell.mat');
        if isfile(f), try, L = load(f); if isfield(L,'DD')&&~isempty(L.DD), DD = L.DD; ok = true; end, catch, end, end
    end
    function ok = ensureDDloadedSoft(), ok = ensureDDloaded(); end

    function pat = curatePattern()
        % prefer Tool 2's curated tracks, then Tool 1's filtered, then raw
        if     ~isempty(dir(fullfile(tracksDir,'*_tracks_curated.xml'))),  pat = '*_tracks_curated.xml';
        elseif ~isempty(dir(fullfile(tracksDir,'*_tracks_filtered.xml'))), pat = '*_tracks_filtered.xml';
        else,                                                              pat = '*_tracks.xml'; end
    end

    function Tracks = addDiffusion(Tracks)
        % Per-localization instantaneous D(t) + confinement/state-change for every cell — the native
        % rolling estimator, run at BUILD (after curation), stored in TrackStruct so Tool 3 can use
        % diffusion state to identify sites. No-op if the driver is missing.
        if exist('spt_track_diffusion','file')~=2, return; end
        for k = 1:numel(Tracks)
            dtk = DTS; if isfield(Tracks,'frameInterval') && ~isempty(Tracks(k).frameInterval) && Tracks(k).frameInterval>0, dtk = Tracks(k).frameInterval; end
            try
                % this cell's own localization precision where the build stamped one
                prk = PRECNM;
                if isfield(Tracks,'calib') && isstruct(Tracks(k).calib) && isfield(Tracks(k).calib,'precNm') ...
                        && isscalar(Tracks(k).calib.precNm) && Tracks(k).calib.precNm > 0
                    prk = Tracks(k).calib.precNm;
                end
                Tk = spt_track_diffusion(Tracks(k), struct('dt',dtk,'sigmaUm',prk/1000));
                % Only the rolling D is stored. confined / stateChange are NOT written: nothing reads
                % them any more (Tool 3's diffusion-state density channels are gone), and carrying
                % flags derived from a confinement criterion nobody is setting invites them being
                % trusted. spt_confine_flags still implements all four criteria — pass confMode &c to
                % spt_track_diffusion and assign Tk.confined / Tk.stateChange here to bring it back.
                % assign FIELD-BY-FIELD (a whole-struct assign fails — the result has extra fields)
                Tracks(k).Dt = Tk.Dt; Tracks(k).diffOpts = Tk.diffOpts;
            catch, end
        end
    end




    function onBuild()
        if isempty(tracksDir) || ~isfolder(tracksDir)
            setBuild('Pick a project folder first.',[0.75 0.1 0.1]); return; end
        if exist('build_trackstruct','file') ~= 2
            setBuild('build_trackstruct.m not on the path (expected in tool2_analyze/3_curate_and_build). Run spt_setup.',[0.75 0.1 0.1]); return; end
        pat = curatePattern(); tu = 'frame'; if ~isempty(ddTimeUnit) && isgraphics(ddTimeUnit), tu = ddTimeUnit.Value; end
        if strcmp(pat,'*_tracks_curated.xml'), src = 'curated';
        elseif strcmp(pat,'*_tracks_filtered.xml'), src = 'filtered (not yet curated in Tool 2)';
        else, src = 'raw (unfiltered)'; end
        setBuild(sprintf('Building from %s tracks (%s time) — computing MSD, please wait…', src, tu),[0.2 0.4 0.5]);
        try
            % Prefer='raw' is a benign placeholder so the auto-detect doesn't error; Pattern overrides it.
            Tracks = build_trackstruct(tracksDir, 'Prefer', 'raw', 'Pattern', pat, 'TimeUnit', tu, 'Save', false, ...
                'Calib', calibForBuild(), ...
                'Verbose', false, 'StatusFcn', @(m) setBuild(m,[0.2 0.4 0.5]), ...
                'ProgressFcn', @(i,n,name) setBuild(sprintf('Built %d of %d cells (last: %s)…', i, n, name),[0.2 0.4 0.5]));
        catch ME
            setBuild(['Build failed: ' ME.message],[0.75 0.1 0.1]); return;
        end
        if isempty(Tracks), setBuild('No tracks imported — check the tracks folder.',[0.6 0.4 0.1]); return; end
        setBuild('Computing per-localization diffusion D(t) + confinement…',[0.2 0.4 0.5]); drawnow;
        Tracks = addDiffusion(Tracks);                         % per-localization rolling D(t) stored in TrackStruct
        aDir = fullfile(projectDir,'analysis'); if ~isfolder(aDir), mkdir(aDir); end
        onTsName(); setActiveTs(aDir, tsName);          % write analysis/<name>.mat and make it active
        save(fullfile(aDir,tsName),'Tracks','-v7.3');
        cc = fullfile(tracksDir,'cs_calib.mat'); if isfile(cc), try, copyfile(cc, fullfile(aDir,'cs_calib.mat')); catch, end, end
        populateBuildSummary(Tracks, src, aDir);
    end

    function loadTracksFile(p2)
        % Load a NAMED file, skipping the picker. Exposed for tests, which cannot answer a dialog;
        % onLoadTracks is the interactive wrapper and both share everything after the file is known.
        onLoadTracks(p2);
    end

    function onLoadTracks(preset)
        % Load a built TrackStruct and populate the QC WITHOUT recomputing MSD. When the project
        % holds MORE THAN ONE build, always ask which — otherwise the shortcut to the active one
        % made every other named build unreachable, contradicting the button's own tooltip.
        f = '';
        if nargin >= 1 && ~isempty(preset) && isfile(preset), f = char(preset); end
        if isempty(f) && ~isempty(projectDir)
            a = fullfile(projectDir,'analysis');
            nBuilds = 0;
            % Count the examples/ subfolder too. The examples subsets moved out of the root, and
            % this count is what decides whether a PICKER opens: with one real build and the subsets
            % uncounted, the button would silently load the active build and the subsets would be
            % unreachable from the UI entirely.
            d = [dir(fullfile(a,'*.mat')); dir(fullfile(a,'examples','*.mat')); dir(fullfile(a,'exports','*.mat'))];
            skip = {'cs_calib.mat','CSW_final.mat','cs_window_dwell.mat','cs_footprints.mat','experiment_details.mat','experiment_manifest.mat'};
            for q = 1:numel(d)
                if any(strcmpi(d(q).name,skip)), continue; end
                try, w = whos('-file', fullfile(d(q).folder,d(q).name)); if any(strcmp({w.name},'Tracks')), nBuilds = nBuilds + 1; end, catch, end
            end
            if nBuilds <= 1
                c = fullfile(a, activeTsName(a)); if isfile(c), f = c; end
            end
        end
        if isempty(f)
            start = pwd; if ~isempty(projectDir) && isfolder(projectDir), start = projectDir; end
            [fn,fp] = uigetfile({'*.mat','TrackStruct (*.mat)'}, 'Pick a built TrackStruct', start);
            if isequal(fn,0), return; end
            f = fullfile(fp,fn);
        end
        setBuild(['Loading ' f ' …'],[0.2 0.4 0.5]); drawnow;
        try, L = load(f); catch ME, setBuild(['Load failed: ' ME.message],[0.75 0.1 0.1]); return; end
        if ~isfield(L,'Tracks') || isempty(L.Tracks)
            setBuild('That .mat has no non-empty ''Tracks'' variable.',[0.75 0.1 0.1]); return; end
        Tracks = L.Tracks;
        if ~isfield(Tracks,'Dt') || isempty(Tracks(1).Dt)     % older build: add per-loc diffusion now
            setBuild('Computing per-localization diffusion D(t) + confinement…',[0.2 0.4 0.5]); drawnow;
            Tracks = addDiffusion(Tracks);
        end
        % infer / set the project so the downstream tabs have an analysis/ folder to read+write
        [fdir,~] = fileparts(f);
        [up1, leaf] = fileparts(fdir);
        if any(strcmp(leaf, {'exports','examples'})), fdir = up1; end   % a subset lives one level down
        if isempty(projectDir) && endsWith(fdir, [filesep 'analysis'])
            d = fileparts(fdir);
            if isfolder(d), eProj.Value = d; setProject(d); end   % also embeds Import & Curate
        end
        aDir = '';
        if ~isempty(projectDir)
            aDir = fullfile(projectDir,'analysis'); if ~isfolder(aDir), mkdir(aDir); end
            % Keep the file's OWN name — loading Day1_KO.mat must not overwrite TrackStruct.mat.
            % A build picked from outside the project is copied in under that same name and becomes
            % active, so several named builds coexist and the one you loaded is the one in force.
            [~,stem,ext] = fileparts(f); if isempty(ext), ext = '.mat'; end
            % An examples_* file is a SUBSET — the tracks that touch the organelle — and must never
            % become the active build. It was: loading one for inspection stamped it active, and
            % every downstream stage then measured 3044 pre-selected tracks instead of 7615. That
            % is not merely fewer data, it is BIASED data: D_free is then computed only from steps
            % of tracks that also touch the organelle, so the free pool is depleted of exactly the
            % molecules that never go near it and the ratio is dragged toward 1. It still loads
            % here — inspecting it in the player is the whole point — but the project's active
            % build is left alone.
            % An exported selection carries a `subset` variable saying what it was cut from; it is
            % the same kind of thing and gets the same protection.
            isSubset = startsWith(stem, 'examples_') || isfield(L, 'subset');
            if ~isSubset
                setActiveTs(aDir, [stem ext]);
            else
                % setActiveTs is what normally updates the Name box, and it is deliberately skipped
                % here — so the box kept whatever it last held and pointed at a file that is not the
                % one on screen. It must still CHANGE, and it must not change to the subset's name:
                % the box answers "what will Build write?", and writing a build over the examples
                % file is exactly the confusion the subset guard exists to prevent. Snap it back to
                % the ACTIVE build, which is what Build would actually produce.
                if ~isempty(eTsName) && isgraphics(eTsName) && ~isempty(tsName)
                    [~, actStem] = fileparts(tsName); eTsName.Value = actStem;
                end
            end
            dst = fullfile(aDir, tsName);
            if ~isSubset
                try, save(dst,'Tracks','-v7.3'); catch, end   % persist (may have just added diffusion fields)
            end
            cc = fullfile(aDir,'cs_calib.mat'); if isfile(cc), try, calib=load(cc); if isfield(calib,'calib'), applyCalib(calib.calib); end, catch, end, end
        end
        resetDownstream();                                               % new tracks -> invalidate downstream state + caches
        populateBuildSummary(Tracks, 'loaded (no rebuild)', aDir);
        logBuild(sprintf('Loaded TrackStruct.mat (%d cell(s)) from %s — MSD rebuild skipped.', numel(Tracks), f));
        [~,ldStem] = fileparts(f);
        if isfield(L,'subset') && isstruct(L.subset)
            m = sprintf(['Loaded the SUBSET %s — %d track(s) exported from %s with filters %s. The ' ...
                'active build is unchanged (%s). Numbers read off it describe the selection, not ' ...
                'the cells.'], ldStem, L.subset.nTracks, L.subset.sourceBuild, L.subset.filters, tsName);
            setBuild(m, [0.6 0.4 0.1]); logBuild(m);
        elseif startsWith(ldStem,'examples_')
            m = sprintf(['Loaded the SUBSET %s for inspection — the active build is unchanged (%s). ' ...
                'Do not read engagement or dwell numbers off a subset: its tracks were pre-selected ' ...
                'for touching the organelle, so D_free is computed only from molecules that also go ' ...
                'near it and the ratio is pulled toward 1.'], ldStem, tsName);
            setBuild(m, [0.6 0.4 0.1]); logBuild(m);
        end
    end

    function applyCalib(c)
        % adopt calibration fields from a loaded cs_calib.mat into the top bar (best-effort)
        if isfield(c,'pixSizeUm')&&c.pixSizeUm>0, PXUM=c.pixSizeUm; if isgraphics(eCalPx), eCalPx.Value=PXUM; end, end
        if isfield(c,'fovUm')&&c.fovUm>0, FOVUM=c.fovUm; if isgraphics(eCalFov), eCalFov.Value=FOVUM; end, end
        if isfield(c,'dt_s')&&c.dt_s>0, DTS=c.dt_s; if isgraphics(eCalDt), eCalDt.Value=DTS; end, end
        if isfield(c,'binNm')&&c.binNm>0, PRECNM=c.binNm; if isgraphics(eCalPrec), eCalPrec.Value=PRECNM; end, end
    end

    function populateBuildSummary(Tracks, src, aDir)
        nCh = numel(buildChanKeys);
        n = numel(Tracks); D = cell(n, 3 + nCh + 5); tot = 0;
        anyCh = false(1, nCh);
        buildTracks = Tracks;                                    % set FIRST: the calibration accessors read it
        intCache = [];                                           % measured traces were of the previous build's tracks
        try, vecFillCells(); catch, end                          % the Vectors tab follows the active build
        if isempty(tblBuild) || ~isgraphics(tblBuild)
            % Everything below populates the Build tab and the QC panel under it, and those exist in
            % CURATE mode only. Tool 3 loads a build to USE it — the sites, the dwell denominator —
            % and has nothing to fill in; it used to walk into the QC draw and fail on a control that
            % was never created.
            return;
        end
        ctCache = []; ctCacheKey = '';
        for k = 1:n
            L = double(Tracks(k).lengths(:)); nt = numel(L); tot = tot + nt;
            marks = cell(1, nCh);
            for kC = 1:nCh
                % THREE states, not two. cs_channel_has answers "is the array there?", and the
                % importer decides that from the CSV COLUMN NAME alone — so a cell with an
                % ER_DIST_UM column and no ER segmentation gets a full-NaN matrix, which is present
                % but carries nothing. A plain ✓ then claimed ER on a cell whose own status line
                % said "(no ER)", because that line tests for finite values. 'NaN' is the honest
                % third answer: the column exists and holds no data.
                [hc, rawc] = cs_channel_has(Tracks(k), buildChanKeys{kC});
                anyCh(kC) = anyCh(kC) || hc;
                if ~hc,                            marks{kC} = '–';
                elseif ~any(isfinite(rawc(:))),    marks{kC} = 'NaN';
                else,                              marks{kC} = '✓';
                end
            end
            % '*' marks a value INHERITED from the Calibration panel. It used to be '°', which in a
            % column headed "FOV µm" reads as degrees — the marker looked like a unit.
            sc = calSrc(k); inh = @(f) tern(strcmp(gs(sc,f),'image')||strcmp(gs(sc,f),'xml'),'','*');
            D(k,:) = [{char(Tracks(k).file), nt, round(median(L))}, marks, ...
                     {sprintf('%.5g%s', trackPx(k),   inh('pixSizeUm')), ...
                      sprintf('%.5g%s', trackFov(k),  inh('fovUm')), ...
                      sprintf('%.5g%s', trackDt(k),   inh('dt_s')), ...
                      sprintf('%.4g%s', trackPrec(k), inh('precNm')), ...
                      sprintf('%.4g%s', trackBin(k),  inh('binNm'))}];
        end
        tblBuild.Data = D;
        ddQCcell.Items = [{'All (pooled)'}, cellfun(@char, {Tracks.file}, 'uni', 0)];
        ddQCcell.Value = 'All (pooled)';
        drawQC('All (pooled)');
        chanTxt = '';   % '· mito=yes er=no', one term per declared channel
        for kC = 1:nCh, chanTxt = sprintf('%s %s=%s', chanTxt, buildChanKeys{kC}, tern(anyCh(kC),'yes','no')); end
        logBuild(sprintf('Built %d cell(s), %d tracks -> %s  [%s tracks,%s]', ...
            n, tot, fullfile(aDir,tsName), src, chanTxt));
        setBuild(sprintf('Done — %d cell(s), %d tracks. %s in analysis/ (active). QC below.', n, tot, tsName),[0.2 0.5 0.2]);
    end

    function onCalEdit(ev)
        % Write one cell's calibration back into the build. Saving matters: D is re-derived from the
        % stored precision, so a correction that lived only in the table would silently not apply.
        try, r = ev.Indices(1); c = ev.Indices(2); catch, return; end
        if r < 1 || r > numel(buildTracks), return; end
        intCache = [];      % measured traces placed their disks with the old pixel size
        % The five calibration columns sit AFTER the three fixed ones and the generated per-channel
        % block, so their positions depend on how many channels the project declares. Deriving the
        % index instead of hard-coding x6..x10 is what stops a third channel from silently writing
        % the pixel size into the FOV field.
        calFields = {'pixSizeUm','fovUm','dt_s','precNm','binNm'};
        idx = c - (3 + numel(buildChanKeys));
        if idx < 1 || idx > numel(calFields), return; end
        f = calFields{idx};
        % Strip any non-numeric decoration, so a value pasted back with its inherited marker (now '*',
        % previously '°') parses rather than being rejected.
        v = str2double(regexprep(char(string(ev.NewData)), '[^0-9eE.+-]', ''));
        if ~(isscalar(v) && isfinite(v) && v > 0)
            setBuild('Calibration must be a positive number — reverting that cell.',[0.7 0.2 0.2]);
            tblBuild.Data{r,c} = ev.PreviousData; return;
        end
        if ~isfield(buildTracks,'calib'), [buildTracks.calib] = deal(struct()); end
        cal = buildTracks(r).calib; if ~isstruct(cal), cal = struct(); end
        cal.(f) = v;
        if ~isfield(cal,'src') || ~isstruct(cal.src), cal.src = struct(); end
        cal.src.(f) = 'edited';
        buildTracks(r).calib = cal;
        if strcmp(f,'dt_s'), buildTracks(r).frameInterval = v; end   % the one field read from two places
        tblBuild.Data{r,c} = sprintf('%.5g', v);
        saveActiveBuild(sprintf('%s of %s → %.5g', f, char(buildTracks(r).file), v));
    end

    function saveActiveBuild(what)
        aDir = fullfile(projectDir,'analysis');
        f = fullfile(aDir, activeTsName(aDir));
        if ~isfolder(aDir) || isempty(buildTracks)
            setBuild('Nothing to save — build or load a TrackStruct first.',[0.7 0.2 0.2]); return;
        end
        Tracks = buildTracks; %#ok<NASGU>
        try
            save(f,'Tracks','-v7.3');
            setBuild(sprintf('Saved %s → %s. Rebuild to re-derive D with it.', what, activeTsName(aDir)),[0.2 0.5 0.2]);
        catch ME
            setBuild(['Could not save: ' ME.message],[0.7 0.2 0.2]);
        end
    end

    function v = gs(s2,f), v = ''; if isstruct(s2)&&isfield(s2,f)&&(ischar(s2.(f))||isstring(s2.(f))), v = char(s2.(f)); end, end

    function onQcReject()
        % Reject (or restore) the track selected in the map. The decision is keyed on the ORIGINAL
        % build column, resolved through srcCols, so the same click means the same track whether you
        % are looking at the full build or at an examples subset.
        if qcSelIdx < 1 || qcSelIdx > numel(qcTracks)
            setBuild('Click a track in the map first, then reject it.',[0.6 0.4 0.1]); return;
        end
        s = qcTracks{qcSelIdx};
        src = s.col;
        T = buildTracks(s.cellIdx);
        if isfield(T,'srcCols') && numel(T.srcCols) >= s.col, src = T.srcCols(s.col); end
        was = cs_track_exclusions('has', trkEx, s.base, src);
        trkEx = cs_track_exclusions('toggle', trkEx, s.base, src, '');
        cs_track_exclusions('save', projectDir, trkEx);
        n = cs_track_exclusions('count', trkEx);
        if was, verb = 'restored'; else, verb = 'rejected'; end
        msg = sprintf('%s %s track %d — %d rejected in this project (analysis/track_exclusions.csv)', ...
            verb, s.base, src, n);
        setBuild(msg, [0.1 0.5 0.2]); logBuild(msg);
        drawQC(ddQCcell.Value);                       % the pooled panels must stop counting it now
        % Re-select the SAME track. drawQC rebuilds the list and clears the selection, and without
        % this the button springs back to "Reject" on a track that is already rejected — leaving no
        % way to undo it from the UI.
        for i = 1:numel(qcTracks)
            if qcTracks{i}.cellIdx == s.cellIdx && qcTracks{i}.col == s.col, drawSelected(i); break; end
        end
    end

    function refreshRejectBtn()
        % The button says what the click will DO, which is the only way a toggle is legible.
        if isempty(bQcRej) || ~isgraphics(bQcRej), return; end
        if qcSelIdx < 1 || qcSelIdx > numel(qcTracks), bQcRej.Text = '✖ Reject'; return; end
        s = qcTracks{qcSelIdx};
        src = s.col; T = buildTracks(s.cellIdx);
        if isfield(T,'srcCols') && numel(T.srcCols) >= s.col, src = T.srcCols(s.col); end
        if cs_track_exclusions('has', trkEx, s.base, src), bQcRej.Text = '↺ Restore';
        else,                                              bQcRej.Text = '✖ Reject'; end
    end

    function [recs, ER, MI, L] = qcRecords(ks)
        % One record per track over the given cells. Factored out of drawQC so the ALL-CELLS export
        % measures every track exactly the way the on-screen panels measure the shown ones — same
        % fit spec, same fields. Two loops would drift the moment the fit mode gained an option.
        recs = {}; ER = []; MI = []; L = [];
        for k = ks
            T = buildTracks(k); M = T.matrix; if size(M,3) < 3, continue; end
            dtk = trackDt(k);
            msdT = fieldOr(T,'MSD');                                                    % may be absent (old struct)
            [~, erT] = cs_channel_has(T,'er');   [~, miT] = cs_channel_has(T,'mito');   % [] when not imaged
            % Rejected tracks stay IN the list, flagged. Dropping them here removed them from the
            % map too, and a track you cannot click is a track you cannot un-reject — the toggle
            % became one-way. They are excluded from the statistics by qcSelectionOf instead, and
            % drawn in red so a rejection is visible in context rather than only as a count.
            keepK = true(1, size(M,2));
            if ~isempty(trkEx)
                km = cs_track_exclusions('mask', trkEx, T); keepK = km{1};
            end
            for c = 1:size(M,2)
                X = M(:,c,2); Y = M(:,c,3); F = M(:,c,1); ok = isfinite(X) & isfinite(Y);
                if nnz(ok) < 2, continue; end
                rr = spt_fit_msd(colOr(msdT,c), dtk, fitSpec());        % per-track D at the current fit mode/window
                s = struct('cellIdx',k,'col',c,'base',char(T.file),'rejected',~keepK(c), ...
                    'X',X(ok),'Y',Y(ok),'F',F(ok),'len',nnz(ok), ...
                    'MSD', colOr(msdT,c), 'ER', finiteCol(erT,c), 'MI', finiteCol(miT,c), 'D', rr.D, 'sigLoc', rr.sigLocUm, 'fracUsed', rr.fracUsed, ...
                    'dt', dtk, ...                                       % stepwise (per-localization) diffusion, aligned to X/Y/F:
                    'Dt',   maskCol(fieldOr(T,'Dt'),          c, ok), ...
                    'CSD',  trimCol(fieldOr(T,'CSD'), c, nnz(ok)-1));    % path length through each step (µm)
                recs{end+1} = s; L(end+1)=s.len; ER=[ER; s.ER]; MI=[MI; s.MI]; %#ok<AGROW>
            end
        end
    end

    function onQcRowPick(e)
        % Clicking a row of the cell table selects that cell for QC. The dropdown above stays and
        % stays authoritative — this only sets it — so both routes lead to one code path and the
        % control still SHOWS which cell you are looking at after you click.
        try, r = e.Indices(1); catch, return; end
        if isempty(buildTracks) || r < 1 || r > numel(buildTracks), return; end
        nm = char(buildTracks(r).file);
        if isempty(ddQCcell) || ~isgraphics(ddQCcell) || ~any(strcmp(ddQCcell.Items, nm)), return; end
        if strcmp(ddQCcell.Value, nm), return; end          % already showing it: do not rebuild
        ddQCcell.Value = nm; drawQC(nm);
    end

    function onQCcell()
        if isempty(ddQCcell) || ~isgraphics(ddQCcell), return; end
        % Naming a cell up here IS the selection for the whole tab: the panel draws it and the list
        % below fills with its tracks. 'All (pooled)' leaves the list where it was — a pooled panel
        % has no one cell to show, and a click in it will move the list to whichever cell it lands on.
        nm = char(ddQCcell.Value);
        if ~isempty(buildTracks)
            k = find(strcmp({buildTracks.file}, nm), 1);
            if ~isempty(k) && ~isequal(vecCellIdx, k)
                vecCellIdx = k;
                fillVecList(k);
            end
        end
        drawQC(ddQCcell.Value);
        drawVectors();
    end

    function drawQC(sel)
        if isempty(buildTracks), return; end
        if strcmp(sel,'All (pooled)'), ks = 1:numel(buildTracks);
        else, ks = find(strcmp({buildTracks.file}, sel)); if isempty(ks), ks = 1:numel(buildTracks); end
        end

        % ---- flat, clickable track list across the displayed cells ----
        [qcTracks, ER, MI, L] = qcRecords(ks);
        qcSelIdx = 0; qcHi = [];
        refreshDistChannels(ER, MI);

        % ---- tracks panel (click one) ----
        cla(axCov); Xa=[]; Ya=[];
        for i=1:numel(qcTracks), Xa=[Xa; qcTracks{i}.X; NaN]; Ya=[Ya; qcTracks{i}.Y; NaN]; end %#ok<AGROW>
        if ~isempty(Xa), plot(axCov, Xa, Ya, '-','Color',[0.55 0.6 0.75],'LineWidth',0.4,'HitTest','off'); end
        axis(axCov,'equal'); set(axCov,'YDir','reverse');   % interactions are set once at construction
        xlabel(axCov,'x (µm)'); ylabel(axCov,'y (µm)'); title(axCov, sprintf('tracks (click one) — %d', numel(qcTracks)));
        decorateMainPanel();     % the organelle masks, and whatever the track list has picked

        % ---- pooled ER/mito distance. Deliberately over ALL tracks, not the selected ones: this is
        % the histogram you read the "near mito ≤" threshold OFF, so filtering it by that threshold
        % would be circular. The threshold is drawn on it instead.
        L = L(:);
        if qcDiagOn()      % folded away by default; drawn (and its channels counted) only when shown
        cla(axDist); hold(axDist,'on'); leg = {};
        if ~isempty(ER), histogram(axDist, ER, 40, 'FaceColor',[0.15 0.6 0.25],'EdgeColor','none','FaceAlpha',0.6); leg{end+1}='ER'; end %#ok<AGROW>
        if ~isempty(MI), histogram(axDist, MI, 40, 'FaceColor',[0.85 0.2 0.6],'EdgeColor','none','FaceAlpha',0.6); leg{end+1}='mito'; end %#ok<AGROW>
        xline(axDist, 0, 'k-');
        kD = distSpec();
        if ~isempty(kD)
            % Draw the cut in the colour of the channel it applies to, so on a project with both
            % ER and mito it is unambiguous which histogram the line belongs to. distSpec, not
            % distKey: the raw value now carries the statistic too ('mito|min').
            cD = [0.85 0.2 0.6]; if strcmp(kD,'er'), cD = [0.15 0.6 0.25]; end
            xline(axDist, spnDistMax.Value, '--', 'Color',cD,'LineWidth',1.2);
        end
        hold(axDist,'off');
        xlabel(axDist,'signed distance (µm)  [− inside]'); ylabel(axDist,'spots'); title(axDist,'ER / mito distance');
        % A KEY DRAWN IN THE AXES, not legend(). In a uigridlayout, legend() parents itself to the
        % LAYOUT rather than to the axes, and a legend has no Layout property — so it is auto-placed
        % into a grid cell of its own and shoves every panel below it out of position. That is what
        % put the selection row under the D distribution instead of under the table. Text objects
        % belong to the axes and cannot take a cell.
        if ~isempty(leg)
            cols = struct('ER',[0.15 0.6 0.25],'mito',[0.85 0.2 0.6]);
            for kL = 1:numel(leg)
                text(axDist, 0.97, 1.02 - 0.11*kL, leg{kL}, 'Units','normalized', ...
                    'Color',cols.(leg{kL}), 'FontSize',8.5, 'FontWeight','bold', ...
                    'HorizontalAlignment','right', 'VerticalAlignment','top', 'HitTest','off');
            end
        end
        end

        redrawQcPooled();

        if ~isempty(playerCtl) && isstruct(playerCtl), playerCtl.load([], 0); end   % clear the player until a track is clicked
        cla(axMSD); title(axMSD,'MSD + D fit (click a track)');
        cla(axDtrace); title(axDtrace,'stepwise D(t) (click a track)');
        cla(axSweep); title(axSweep,'D & R² vs fit window (click a track)');
        if ~isempty(ER)
            lblQCm.Text = sprintf('%d tracks · on-ER %.1f%% (median %.3f µm) · median len %.0f fr — click a track to inspect', ...
                numel(qcTracks), 100*mean(ER<=0), median(ER), median0_(L));
        else
            lblQCm.Text = sprintf('%d tracks · median len %.0f fr · (no ER) — click a track to inspect', numel(qcTracks), median0_(L));
        end
    end

    function onCovClick(e)
        if isempty(qcTracks), return; end
        try, p = e.IntersectionPoint(1:2); catch, return; end
        best = 0; bd = inf;
        for i = 1:numel(qcTracks)
            d = min(hypot(qcTracks{i}.X - p(1), qcTracks{i}.Y - p(2)));
            if d < bd, bd = d; best = i; end
        end
        if best > 0, drawSelected(best); end
    end

    function drawSelected(i)
        if i < 1 || i > numel(qcTracks), return; end
        qcSelIdx = i; s = qcTracks{i};
        refreshRejectBtn();
        syncVecList(s);          % the list below follows the click, so there is one selection
        % highlight in the tracks panel
        if ~isempty(qcHi) && isgraphics(qcHi), delete(qcHi); end
        hold(axCov,'on'); qcHi = plot(axCov, s.X, s.Y, '-','Color',[1 0.55 0],'LineWidth',2,'HitTest','off'); hold(axCov,'off');
        % The organelle masks follow the selection too. Without this the panel kept frame 1's
        % segmentation while the player beside it drew the mask at the track's own frame, so the two
        % views of one cell disagreed about where the mitochondria were.
        decorateMainPanel();
        % play the selected track in the embedded player (over the SPT frames + per-frame ER/mito overlay)
        R = trackR(s);
        if ~isempty(playerCtl) && isstruct(playerCtl)
            if ~isempty(R), playerCtl.load(R, 0); else, playerCtl.load([], 0); end
        end
        % Say WHY the player is empty. trackR returns [] when this cell has no matched raw movie —
        % the name did not resolve, or the project was opened somewhere the spt/ folder is not — and
        % an empty player with no explanation reads as a broken click.
        if isempty(R) && ~isempty(lblQCm) && isgraphics(lblQCm)
            lblQCm.Text = sprintf(['%s: no raw movie matched for this cell, so there is nothing to ' ...
                'play. The MSD, stepwise D(t) and CSD panels below still describe the track.'], s.base);
        end
        % MSD + D = slope/4 fit over the resolved window
        dtk = trackDt(s.cellIdx);
        cla(axMSD); r = spt_fit_msd(s.MSD, dtk, fitSpec());
        if ~isempty(r.lag)
            plot(axMSD, r.lag, r.y, 'o','Color',[0.2 0.5 0.7],'MarkerSize',3); hold(axMSD,'on');
            if ~isempty(r.fitX), plot(axMSD, r.fitX, r.fitY, 'r-','LineWidth',1.5); end
            hold(axMSD,'off');
        end
        xlabel(axMSD,'lag (s)'); ylabel(axMSD,'MSD (µm²)');
        % Two lines: this axes is half a column wide now, and the one-line form clipped mid-number.
        title(axMSD, {sprintf('D = %.4g µm²/s', r.D), ...
                      sprintf('R² = %.3f · fit %d lags (%.0f%%)', r.R2, r.nPts, r.fracUsed)}, 'FontSize', 9);

        % highlight this track's cumulative displacement against the population
        if qcDiagOn() && ~isempty(axCSD) && isgraphics(axCSD)
            if ~isempty(csdHi) && isgraphics(csdHi), delete(csdHi); end
            cv = fieldOr(s,'CSD'); cv = cv(isfinite(cv));
            if numel(cv) >= 2
                hold(axCSD,'on');
                csdHi = plot(axCSD, (1:numel(cv))', cv(:), '-','Color',[1 0.55 0],'LineWidth',2,'HitTest','off');
                hold(axCSD,'off');
            end
        end

        % Where THIS track sits in the two pooled D histograms. The only vertical line on those
        % panels used to be the confinement threshold, which never moves — so clicking a track told
        % you nothing about where it fell in the population, which is what you want when hunting for
        % the fast ones.
        if ~isempty(axDdist) && isgraphics(axDdist)
            if ~isempty(ddHi) && isgraphics(ddHi), delete(ddHi); end
            if isfinite(r.D)
                hold(axDdist,'on');
                ddHi = xline(axDdist, r.D, '-', sprintf('this track %.3g', r.D), ...
                    'Color',[1 0.55 0],'LineWidth',2,'FontSize',7, ...
                    'LabelVerticalAlignment','top','LabelHorizontalAlignment','center');
                hold(axDdist,'off');
            end
        end
        % stepwise D(t) for THIS track. The MSD panel above gives one D for the whole track; this
        % shows how it varies along the track, which is the point of computing it per localization.
        cla(axDtrace);
        Dt = fieldOr(s,'Dt');
        if isempty(Dt) || ~any(isfinite(Dt))
            title(axDtrace,'stepwise D(t) — not in this TrackStruct'); xlabel(axDtrace,''); ylabel(axDtrace,'');
        else
            % Elapsed time along the track, honouring real frame gaps. matrix(:,:,1) is a FRAME
            % index under TimeUnit='frame' but already SECONDS under 'seconds' — scaling the latter
            % by dt again would compress the axis by a factor of dt. Integer-valued means frames.
            tt = (0:numel(Dt)-1)' * dtk;
            if ~isempty(s.F) && numel(s.F)==numel(Dt)
                F0 = s.F - s.F(1);
                if all(abs(F0 - round(F0)) < 1e-6), tt = F0 * dtk; else, tt = F0; end
            end
            hold(axDtrace,'on');
            plot(axDtrace, tt, Dt, '-','Color',[0.45 0.5 0.62],'LineWidth',0.9);
            plot(axDtrace, tt, Dt, '.','Color',[0.20 0.45 0.75],'MarkerSize',7);
            md = median(Dt(isfinite(Dt)));
            yline(axDtrace, md, '--','Color',[0.85 0.3 0.2],'LineWidth',1.0);   % this track's own median
            hold(axDtrace,'off');
            xlabel(axDtrace,'time along track (s)'); ylabel(axDtrace,'D (µm²/s)');
            if ~isempty(tt) && tt(end) > tt(1), xlim(axDtrace, [tt(1) tt(end)]); end
            title(axDtrace, sprintf('stepwise D(t) · med %.3g µm²/s (dashed)', md), 'FontSize',9);
        end

        % D & R² vs fit window — the sensitivity of this track's D to how many MSD lags are fit.
        % Folded away by default (the diagnostics box), and then not computed either: it is a fit per
        % window per click, for a panel nobody is looking at.
        if qcDiagOn()
            sw = spt_msd_sweep(s.MSD, dtk, 1.0);
            cla(axSweep);
            if ~isempty(sw.npts)
                yyaxis(axSweep,'left');  plot(axSweep, sw.frac, sw.D, '-o','Color',[0.20 0.45 0.75],'MarkerSize',3,'LineWidth',1); ylabel(axSweep,'D (µm²/s)');
                yyaxis(axSweep,'right'); plot(axSweep, sw.frac, sw.R2,'-','Color',[0.85 0.30 0.20],'LineWidth',1.2); ylabel(axSweep,'R²'); ylim(axSweep,[0 1.03]);
                xline(axSweep, r.fracUsed, 'k--', 'used', 'LabelVerticalAlignment','bottom','FontSize',7);
                xlabel(axSweep,'fit window (% of MSD lags)');
                title(axSweep, sprintf('D & R² vs fit window · used %.0f%% (%d lags)', r.fracUsed, r.nPts));
            else
                title(axSweep,'D & R² vs fit window (track too short)');
            end
        end
        % readout (σ_loc kept as a small trailing note — it is fit-window dependent, treat as a caveat)
        onER = NaN; if ~isempty(s.ER), onER = 100*mean(s.ER<=0); end
        if isfinite(r.sigLocUm) && r.sigLocUm>0, sTr = sprintf(' · σ_loc≈%.0f nm', 1000*r.sigLocUm); else, sTr = ''; end
        % The track's OWN number, as the list and every export name it. The column is kept beside it
        % only when the two differ — on a sliced build they do, and then neither alone is enough to
        % say which track this is.
        tidS = s.col; colTxt = '';
        if s.cellIdx >= 1 && s.cellIdx <= numel(buildTracks)
            idsS = trackIdsOf(buildTracks(s.cellIdx));
            if s.col <= numel(idsS)
                tidS = idsS(s.col);
                if tidS ~= s.col, colTxt = sprintf(' [col %d]', s.col); end
            end
        end
        lblQCm.Text = sprintf('track %d%s (%s): %d spots · D = %.4g µm²/s (R²=%.3f, %d lags) · on-ER %.0f%%%s', ...
            tidS, colTxt, s.base, s.len, r.D, r.R2, r.nPts, onER, sTr);
    end

    function m = fitModeNow()
        m = 'fixed'; if ~isempty(ddFitMode) && isgraphics(ddFitMode), m = ddFitMode.Value; end
    end

    function tf = ddHasValue(dd, v)
        % Does this dropdown offer that value? ItemsData is numeric on some and a cell on others,
        % and the two need different tests.
        tf = false;
        if isempty(dd) || ~isgraphics(dd), return; end
        ids = dd.ItemsData;
        if isempty(ids), return; end
        if iscell(ids), tf = any(cellfun(@(x) isequal(x, v), ids));
        else,           tf = any(ids == v); end
    end

    function tf = qcDiagOn()
        tf = ~isempty(chkQcDiag) && isgraphics(chkQcDiag) && chkQcDiag.Value;
    end

    function onQcDiag()
        % THREE panels fold away together, each by giving its row no height rather than leaving a gap:
        % the fit-window sweep on the right, and on the left the ER/mito distance histogram and the
        % CSD. What stays is what is read on every build — the cell table, the track filter and the D
        % distribution — and the three that remain in each column grow into the space.
        on = qcDiagOn();
        if ~isempty(axSweep) && isgraphics(axSweep), axSweep.Visible = tern(on,'on','off'); end
        if ~isempty(axDist)  && isgraphics(axDist),  axDist.Visible  = tern(on,'on','off'); end
        if ~isempty(axCSD)   && isgraphics(axCSD),   axCSD.Visible   = tern(on,'on','off'); end
        if ~isempty(qcRightCol) && isgraphics(qcRightCol)
            rh = qcRightCol.RowHeight; rh{3} = tern(on, '1x', 0); qcRightCol.RowHeight = rh;
        end
        if ~isempty(qcLeftCol) && isgraphics(qcLeftCol)
            rh = qcLeftCol.RowHeight;
            rh{3} = tern(on, '1x', 0);      % ER / mito distance
            rh{5} = tern(on, '1x', 0);      % CSD
            qcLeftCol.RowHeight = rh;
        end
        if on
            redrawQcPooled();               % they are empty while folded — fill them on the way back
            if qcSelIdx >= 1 && qcSelIdx <= numel(qcTracks), drawSelected(qcSelIdx); end
        end
    end

    function spec = fitSpec()   % the MSD-fit window spec passed to spt_fit_msd, from the mode dropdown + fit-% spinner
        frac = 25;                  % the spinner's own default, for when it does not exist (Tool 3)
        if ~isempty(eMsdFrac) && isgraphics(eMsdFrac), frac = eMsdFrac.Value; end
        if strcmp(fitModeNow(),'adaptive')
            spec = struct('mode','adaptive', 'maxFrac', min(max(frac,10),100)/100, 'r2thr',0.95, 'minPts',3);
        else
            spec = frac;            % fixed %
        end
    end

    function onMsdFrac()
        key = [];   % remember the selected track across the recompute
        if qcSelIdx > 0 && qcSelIdx <= numel(qcTracks), key = [qcTracks{qcSelIdx}.cellIdx, qcTracks{qcSelIdx}.col]; end
        drawQC(ddQCcell.Value);
        if ~isempty(key)
            for i = 1:numel(qcTracks)
                if qcTracks{i}.cellIdx==key(1) && qcTracks{i}.col==key(2), drawSelected(i); break; end
            end
        end
    end

    function R = trackR(s)
        % minimal R for spt_track_movie: this one track over its cell's SPT frames + ER/mito seg
        R = [];
        [sp,er,mi] = matchedPaths(s.base);
        if isempty(sp) || ~isfile(sp), return; end
        dt = trackDt(s.cellIdx); pxc = trackPx(s.cellIdx);
        if secsMode(), fr = round(s.F/dt); else, fr = round(s.F); end
        tid = s.col;                                   % name it as the build does, not by column
        if s.cellIdx >= 1 && s.cellIdx <= numel(buildTracks)
            idsT = trackIdsOf(buildTracks(s.cellIdx));
            if s.col <= numel(idsT), tid = idsT(s.col); end
        end
        R = struct('base',s.base,'sptPath',sp,'erPath',er,'mitoPath',mi,'segEvery',maskK(), ...
            'x', s.X/pxc + 1, 'y', s.Y/pxc + 1, 'frame', fr(:), 'trackId', zeros(numel(s.X),1), ...
            'trackLabel', sprintf('track %d', tid), 'detFcn', @() cellDets(s.base, pxc));
    end

    function D = cellDets(base, pxc)
        % EVERY detection of a cell as [frame(0-based) x y], x/y in 1-based raw-movie pixels, for the
        % noise-reduced view of the players and the Dwell backdrop. That view keeps each frame only
        % round the spots detected in it, and a build holds only the tracks, so without this every
        % molecule outside the played track went black. Tool 1's spots CSV holds every detection
        % (TRACK_ID is blank for the untracked ones): curated, else filtered, else the raw one; they
        % list the same detections. About 2 s for a cell of a million, so the last few cells are
        % kept, each until its file changes. No file: empty, and the player keeps its own spots.
        D = zeros(0, 3);
        if isempty(tracksDir) || ~isfolder(tracksDir), return; end
        p = '';
        for suf = {'_spots_curated.csv', '_spots_filtered.csv', '_spots.csv'}
            q = fullfile(tracksDir, [char(base) suf{1}]);
            if isfile(q), p = q; break; end
        end
        if isempty(p), return; end
        dd = dir(p); stamp = [dd.datenum dd.bytes];
        k = find(strcmp({detCache.path}, p) & arrayfun(@(c) isequal(c.stamp, stamp), detCache), 1);
        if isempty(k)
            try
                o = detectImportOptions(p);
                if ~all(ismember({'FRAME','X_um','Y_um'}, o.VariableNames)), return; end
                o.SelectedVariableNames = {'FRAME','X_um','Y_um'};
                o = setvartype(o, o.SelectedVariableNames, 'double');
                T = readtable(p, o);
                M = single([T.FRAME T.X_um T.Y_um]);          % single: a million rows in 12 MB
                M = M(all(isfinite(M), 2), :);
            catch
                return;
            end
            detCache = [struct('path', p, 'stamp', stamp, 'M', M), ...
                        detCache(~strcmp({detCache.path}, p))];
            detCache = detCache(1:min(end, 3));
            k = 1;
        end
        M = double(detCache(k).M);
        D = [M(:,1), M(:,2)/pxc + 1, M(:,3)/pxc + 1];
    end

    function dt = trackDt(cellIdx)
        dt = DTS;
        if cellIdx>=1 && cellIdx<=numel(buildTracks) && isfield(buildTracks,'frameInterval') ...
                && ~isempty(buildTracks(cellIdx).frameInterval) && buildTracks(cellIdx).frameInterval>0
            dt = buildTracks(cellIdx).frameInterval;
        end
    end

    % ---- per-CELL calibration -------------------------------------------------------------------
    % dt has always been per cell (above), read from each cell's own XML. These three are the rest of
    % it. A cell carries its own values when the build stamped them (Tracks(k).calib, from the cell's
    % image metadata or from the panel at build time); the panel fields below are the fallback for
    % cells built before this existed. That is what lets ONE comparison span acquisitions from
    % different cameras and frame rates — e.g. a collaborator's data as a null — without retyping the
    % calibration between cells.
    function v = trackCal(cellIdx, field, dflt)
        v = dflt;
        if cellIdx>=1 && cellIdx<=numel(buildTracks) && isfield(buildTracks,'calib')
            c = buildTracks(cellIdx).calib;
            if isstruct(c) && isfield(c,field) && isscalar(c.(field)) && isfinite(c.(field)) && c.(field)>0
                v = c.(field);
            end
        end
    end
    function v = trackPx(cellIdx),   v = trackCal(cellIdx,'pixSizeUm',PXUM);   end
    function v = trackFov(cellIdx),  v = trackCal(cellIdx,'fovUm',   FOVUM);   end
    function v = trackPrec(cellIdx), v = trackCal(cellIdx,'precNm',  PRECNM);  end
    % The density BIN, which sets the grid and hence the physical detection scale. Separate from the
    % precision above: two cameras with different precisions must still be binned the same way for
    % their density maps to be comparable. Falls back to this cell's precision, then the panel.
    function v = trackBin(cellIdx),  v = trackCal(cellIdx,'binNm', trackPrec(cellIdx)); end


    function keep = qcSelection()
        keep = qcSelectionOf(qcTracks);
    end

    function keep = qcSelectionOf(recs)
        % Which tracks the pooled panels describe. Two cuts, both per TRACK:
        %   length  — localizations, not frames spanned; a gap-closed track is not credited for the
        %             frames it was absent.
        %   mito    — the MEDIAN signed distance over the track, so one excursion neither includes
        %             nor excludes it, and negative is inside the mask. Median matches how the Dwell
        %             tab summarises a track against a footprint; a min() would select any track that
        %             ever brushed a mitochondrion, which is a different and much weaker claim.
        keep = true(1, numel(recs));
        if isempty(recs), return; end
        keep = keep & ~cellfun(@(x) isfield(x,'rejected') && x.rejected, recs);   % hand-rejected
        if ~isempty(spnLenMin) && isgraphics(spnLenMin) && spnLenMin.Value > 0
            keep = keep & cellfun(@(x) x.len >= spnLenMin.Value, recs);
        end
        [key, stat] = distSpec();
        if ~isempty(key)
            thr = spnDistMax.Value;
            keep = keep & cellfun(@(x) hasDist(x, key, stat, thr), recs);
        end
        %   D       — the per-track diffusion coefficient, at whichever fit is selected. A track
        %             whose D is NaN (too short to fit) fails a D cut rather than passing it by
        %             default: "no answer" is not "within range", and letting it through would put
        %             unfittable tracks in both the fast and the slow population.
        [dLo, dHi] = dSpec();
        if ~isempty(dLo) || ~isempty(dHi)
            lo = 0;   if ~isempty(dLo), lo = dLo; end
            hi = Inf; if ~isempty(dHi), hi = dHi; end
            keep = keep & cellfun(@(x) isfield(x,'D') && isfinite(x.D) && x.D >= lo && x.D <= hi, recs);
        end
    end

    function fl = dNoiseFloor()
        % The D a perfectly immobile molecule reads at, from localization noise alone: sigma^2/dt.
        % Below it a track is not slowly diffusing, it is stationary within precision — worth
        % knowing before calling the left-hand peak of the histogram a slow population.
        fl = NaN;
        try
            sg = 0.03; if ~isempty(eCalPrec) && isgraphics(eCalPrec) && eCalPrec.Value>0, sg = eCalPrec.Value/1000; end
            dtv = 0.02;
            if ~isempty(eCalDt) && isgraphics(eCalDt) && eCalDt.Value > 0, dtv = eCalDt.Value; end
            fl = sg^2/dtv;
        catch
        end
    end

    function onExportFigs()
        % Slide-ready versions of the panels, for the SELECTED tracks.
        %
        % Rendered into a fresh figure rather than screenshotted: a panel sized for a crowded tab
        % has 8.5 pt titles and hairline strokes, which is unreadable projected. The CONTENT is
        % copied from the live axes (copyobj) rather than replotted, so the figure cannot show
        % something the app did not — the one exception is "centred tracks", which has no panel on
        % screen and is computed here.
        anaDir = ensureAnaDir();
        if isempty(anaDir), return; end
        sel = qcTracks(qcKeep);
        if isempty(sel)
            if ~isempty(lblDsel) && isgraphics(lblDsel)
                lblDsel.Text = 'no tracks selected'; lblDsel.FontColor = [0.75 0.1 0.1];
            end
            return
        end
        [want, cenCol, cenKs, fmt] = pickFigs();
        if isempty(want), return; end
        doExportFigs(want, cenCol, cenKs, fmt);
    end

    function [made, titles] = doExportFigs(want, cenCol, cenKs, fmt)
        % The export itself, with the dialog's answers handed in. Split from onExportFigs so the
        % pooled path can be driven headlessly (fig.UserData.figExport) — uiwait blocks, so an
        % export reachable only through the dialog is an export nothing can regress-test, and the
        % pooling is the part most worth testing: it re-measures cells the tab never drew.
        made = {}; titles = {};
        if nargin < 4 || isempty(fmt), fmt = 'pdf'; end
        anaDir = ensureAnaDir();
        if isempty(anaDir), return; end
        sel = qcTracks(qcKeep);
        % No guard on `sel` being non-empty here. A POOLED centred figure does not come from the
        % on-screen selection, so refusing to draw it because the displayed cell's filters select
        % nothing would block the one export that does not need that cell. onExportFigs still
        % blocks the plain case at the front door, where there is a label to say why.
        if isempty(want), return; end

        % THE CELL CHOICE REACHES THE CENTRED FIGURE ONLY, and that is not an oversight: MSD,
        % tracks and CSD are lifted off the live axes by copyPanel, so they can only ever show what
        % the tab is showing. Centred tracks are COMPUTED here, so they can pool cells the tab is
        % not displaying. One export can therefore mix scopes, which is why every file is named
        % after ITS OWN scope rather than after the displayed cell — a pooled figure carrying one
        % cell's name would be read as that cell's figure, and nothing in the image would deny it.
        cenSel = sel; cenNote = '';
        if ~isempty(cenKs)
            if ~isempty(lblDsel) && isgraphics(lblDsel)
                lblDsel.Text = sprintf('measuring %d cell(s) at the current fit…', numel(cenKs));
                lblDsel.FontColor = [0.2 0.4 0.5]; drawnow;
            end
            crecs = qcRecords(cenKs);                   % same fit spec and fields as the panels use
            cenSel = crecs(qcSelectionOf(crecs));       % and the same length / distance / D cuts
            cenNote = sprintf(' · centred over %d cell(s), %d tracks', numel(cenKs), numel(cenSel));
        end

        outDir = cs_ana_path(anaDir, 'export', '');
        outDir = fullfile(outDir, 'figures');
        if ~isfolder(outDir), mkdir(outDir); end
        stamp = datestr(now,'yyyymmdd_HHMMSS'); %#ok<TNOW1,DATST>
        for q = 1:numel(want)
            w = want{q};
            f2 = figure('Visible','off','Color','w','Position',[0 0 900 760]);
            ax2 = axes(f2); hold(ax2,'on'); %#ok<LAXES>
            okFig = true; src = sel; kind = w;
            switch w
                case 'msd',    okFig = copyPanel(ax2, axMSD);
                case 'tracks', okFig = copyPanel(ax2, axCov);
                case 'csd',    okFig = copyPanel(ax2, axCSD);
                case 'centred'
                    src = cenSel; [okFig, usedCol] = drawCentred(ax2, src, cenCol);
                    % The colour mode is part of the NAME. Exporting the same pooled set coloured
                    % by cell and then by D produced two files differing only in their timestamp,
                    % which is not a difference anyone can read off a folder listing. The name
                    % follows what was DRAWN, not what was asked for, so a figure that fell back
                    % to a flat colour is not filed as a D map.
                    if ~isempty(usedCol) && ~strcmpi(usedCol,'uniform')
                        kind = sprintf('centred-by%s', lower(usedCol));
                    end
            end
            if okFig
                ax2.FontSize = 16; ax2.LineWidth = 1.1; ax2.Box = 'off';
                try, ax2.Title.FontSize = 17; catch, end
                fn = fullfile(outDir, sprintf('%s_%s_%s', cellTagOf(src), kind, stamp));
                % The title is reported back as TEXT. In the file it is pixels or glyphs, so
                % nothing could otherwise check that a pooled figure says it is pooled - and that
                % sentence is the only thing that still says so once the figure has been pasted
                % into a slide.
                try, titles{end+1} = char(string(ax2.Title.String)); catch, titles{end+1} = ''; end %#ok<AGROW>
                if any(strcmpi(fmt, {'png','both'}))
                    try, exportgraphics(f2, [fn '.png'], 'Resolution', 300); made{end+1} = [fn '.png']; catch, end %#ok<AGROW>
                end
                % The tracks are drawn with alpha, and the usual worry about vector output is that
                % exportgraphics rasterizes anything transparent. Measured, it does not: the stroke
                % alpha comes out as a PDF ExtGState (/CA), every track stays a selectable path and
                % the overlap darkening survives. So nothing is flattened on the way out - doing so
                % would throw away the density information for no gain. The one raster element in
                % the file is the colour bar's gradient strip, which MATLAB always embeds as an
                % image; the plot itself is vector.
                if any(strcmpi(fmt, {'pdf','both'}))
                    try
                        exportgraphics(f2, [fn '.pdf'], 'ContentType', 'vector');
                        made{end+1} = [fn '.pdf']; %#ok<AGROW>
                    catch
                    end
                end
            end
            close(f2);
        end
        if ~isempty(lblDsel) && isgraphics(lblDsel)
            if isempty(made)
                lblDsel.Text = 'nothing written — those panels are empty'; lblDsel.FontColor = [0.75 0.1 0.1];
            else
                lblDsel.Text = sprintf('%d figure(s) -> exports/figures%s', numel(made), cenNote);
                lblDsel.FontColor = [0.1 0.45 0.2];
            end
        end
    end

    function [ks, isEx] = builtCellIdx()
        % Build indices with the Experiment tab's exclusions applied, and the mask itself so a
        % caller can SAY how many it left out. One definition, so the dialog's "all cells" and the
        % headless export cannot drift into meaning different sets of cells.
        ks = []; isEx = false(1,0);
        if isempty(buildTracks), return; end
        isEx = false(1, numel(buildTracks));
        ex = excludedCellFiles();
        if ~isempty(ex), isEx = ismember(string({buildTracks.file}), ex); end
        ks = find(~isEx);
    end

    function [made, titles] = figExportHook(want, cenCol, scope, fmt)
        % Headless twin of the Figures dialog — same export code, no uiwait. `scope` is 'shown',
        % 'all', or an explicit vector of build indices.
        if nargin < 2 || isempty(cenCol), cenCol = 'uniform'; end
        if nargin < 3 || isempty(scope),  scope  = 'shown';    end
        if nargin < 4 || isempty(fmt),    fmt    = 'pdf';      end
        ks = [];
        if isnumeric(scope), ks = scope(:)';
        elseif strcmpi(scope,'all'), ks = builtCellIdx();
        end
        [made, titles] = doExportFigs(want, cenCol, ks, fmt);
    end

    function tg = cellTagOf(recs)
        % A record set's scope as a filename stem: the cell's own name when the set describes one
        % cell, pooledNcells when it describes several. The COUNT belongs in the tag because two
        % pooled exports over different cell sets would otherwise collide on the same filename
        % within the same second, and the second would overwrite the first.
        tg = 'pooled';
        try
            u = unique(cellfun(@(x) string(x.base), recs));
            if isscalar(u), tg = matlab.lang.makeValidName(char(u));
            elseif ~isempty(u), tg = sprintf('pooled%dcells', numel(u));
            end
        catch
        end
    end

    function [want, cenCol, cenKs, fmt] = pickFigs()
        % Which panels, how the centred tracks are coloured, and WHICH CELLS they pool over.
        % A dialog rather than controls on the tab: this is an occasional action and the control
        % strip is already full.
        %
        % cenKs empty means "whatever the tab is showing" — the caller then reuses the selection
        % already on screen instead of re-measuring it, so the common case costs nothing.
        want = {}; cenCol = 'uniform'; cenKs = []; fmt = 'pdf';
        names = {};
        if ~isempty(buildTracks), names = cellfun(@char, {buildTracks.file}, 'uni', 0); end
        % Cells the Experiment tab excludes are SHOWN in the list, marked, and left unticked. Hiding
        % them would make the list disagree with the Build table for no stated reason; ticking them
        % by default would put an excluded cell in a pooled figure, which is the failure the
        % exclusion flag exists to prevent. Listed-but-unticked says both things at once, and an
        % explicit tick still overrides — the person asking for that cell by name outranks the flag.
        [~, isEx] = builtCellIdx();
        if numel(isEx) ~= numel(names), isEx = false(1, numel(names)); end
        items = names;
        for ii = 1:numel(items)
            if isEx(ii), items{ii} = [items{ii} '   (excluded)']; end
        end

        % What the tab is showing right now, for the 'as shown' wording and the default ticks.
        shownName = 'as displayed';
        defSel = find(~isEx);
        if ~isempty(ddQCcell) && isgraphics(ddQCcell)
            nmv = char(ddQCcell.Value);
            if strcmp(nmv,'All (pooled)')
                shownName = 'all, pooled';
            else
                kk = find(strcmp(names, nmv), 1);
                if ~isempty(kk), defSel = kk; shownName = nmv; end
            end
        end
        if isempty(defSel), defSel = 1:numel(items); end       % every cell excluded: tick nothing special

        d = uifigure('Name','Export figures','Position',[100 100 430 530],'WindowStyle','modal');
        % TEN children, TEN rows. A uigridlayout handed more children than cells GROWS a row
        % rather than erroring, and the controls then shrink to nothing with no message anywhere.
        gl = uigridlayout(d,[10 1],'RowHeight',{26,26,26,26,26,26,'1x',26,56,32},'Padding',[12 12 12 12]);
        c1 = uicheckbox(gl,'Text','MSD + D fit','Value',true);
        c2 = uicheckbox(gl,'Text','tracks (map)','Value',true);
        c3 = uicheckbox(gl,'Text','centred tracks (common origin)','Value',true);
        c4 = uicheckbox(gl,'Text','CSD — cumulative displacement','Value',false);
        cr2 = uigridlayout(gl,[1 2],'ColumnWidth',{104,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',6);
        uilabel(cr2,'Text','colour tracks by','HorizontalAlignment','right');
        ddCen = uidropdown(cr2,'Items',{'one colour','track','cell','D (diffusion)'}, ...
            'ItemsData',{'uniform','track','cell','D'},'Value','uniform', ...
            'Tooltip',['How the centred tracks are coloured. "track" gives each its own colour — ' ...
                       'useful for following individuals. "cell" gives each CELL its own colour ' ...
                       'with a legend, which is how you see whether a pooled cloud is one cell ' ...
                       'dominating the rest. "D" colours each track by its diffusion coefficient ' ...
                       'with a colourbar, which is what separates a fast population from a slow ' ...
                       'one by eye.']);
        cr3 = uigridlayout(gl,[1 2],'ColumnWidth',{104,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',6);
        uilabel(cr3,'Text','centred over','HorizontalAlignment','right');
        ddScope = uidropdown(cr3,'Items',{'cells as shown','all cells (pooled)','pick cells…'}, ...
            'ItemsData',{'shown','all','pick'},'Value','shown', ...
            'Tooltip',['Which cells the centred-tracks figure pools. "all cells" re-measures every ' ...
                       'built cell at the current fit under the SAME filters, so the pooled figure ' ...
                       'is what you would get by stepping through the cells one at a time. Cells ' ...
                       'excluded on the Experiment tab are left out unless you tick them below.'], ...
            'ValueChangedFcn',@(~,~) scopeChanged());
        % No ValueChangedFcn in the constructor: an anonymous handle captures by VALUE, and `note`
        % does not exist yet. Wiring it here would not be a late binding, it would be an error.
        lbCells = uilistbox(gl,'Items',items,'ItemsData',1:numel(items), ...
            'Multiselect','on','Enable','off');
        if ~isempty(items), lbCells.Value = defSel; end
        cr4 = uigridlayout(gl,[1 2],'ColumnWidth',{104,'1x'},'Padding',[0 0 0 0],'ColumnSpacing',6);
        uilabel(cr4,'Text','file format','HorizontalAlignment','right');
        ddFmt = uidropdown(cr4,'Items',{'PDF (vector, editable)','PNG (300 dpi)','both'}, ...
            'ItemsData',{'pdf','png','both'},'Value','pdf', ...
            'Tooltip',['PDF keeps every track as its own stroke, so the figure can be recoloured ' ...
                       'and relabelled in Illustrator. PNG is a picture of the plot: fine on a ' ...
                       'slide, not editable. A vector file of several thousand tracks is large ' ...
                       'and slow to open — pick PNG when the figure is only going on a slide.']);
        note = uilabel(gl,'Text','','FontColor',[0.35 0.35 0.4],'WordWrap','on');
        lbCells.ValueChangedFcn = @(~,~) set(note,'Text',scopeNote());   % note exists only now
        ddFmt.ValueChangedFcn   = @(~,~) set(note,'Text',scopeNote());
        br = uigridlayout(gl,[1 2],'ColumnWidth',{'1x','1x'},'Padding',[0 0 0 0]);
        uibutton(br,'Text','Cancel','ButtonPushedFcn',@(~,~) uiresume(d));
        uibutton(br,'Text','Export','FontWeight','bold','BackgroundColor',[0.18 0.45 0.70], ...
            'FontColor','w','ButtonPushedFcn',@(~,~) takeAndGo());
        note.Text = scopeNote();
        uiwait(d);
        if isgraphics(d), delete(d); end

        function scopeChanged()
            lbCells.Enable = tern(strcmp(ddScope.Value,'pick'), 'on', 'off');
            note.Text = scopeNote();
        end

        function ks = pickedIdx()
            % uilistbox hands back ItemsData, which is numeric here, but a cell when a future
            % edit makes ItemsData a cell — read both rather than depend on which it is today.
            ks = [];
            try
                v = lbCells.Value;
                if iscell(v), ks = cell2mat(v); else, ks = v; end
            catch
            end
            ks = ks(:)';
        end

        function t = scopeNote()
            switch char(ddScope.Value)
                case 'all'
                    nIn = nnz(~isEx); nOut = nnz(isEx);
                    if nIn == 0
                        t = 'Every built cell is excluded on the Experiment tab, so there is nothing to pool — the figure will use what is on screen.';
                    else
                        t = sprintf('Centred tracks pool all %d built cell(s)%s.', nIn, ...
                            tern(nOut>0, sprintf(', leaving out %d excluded', nOut), ''));
                    end
                case 'pick'
                    np = numel(pickedIdx());
                    if np == 0
                        t = 'No cell ticked — the figure will use what is on screen.';
                    else
                        t = sprintf('Centred tracks pool the %d ticked cell(s).', np);
                    end
                otherwise
                    t = sprintf('Centred tracks use the cells on screen (%s).', shownName);
            end
            switch char(ddFmt.Value)
                case 'png',  ft = '300 dpi PNG';
                case 'both', ft = 'vector PDF and 300 dpi PNG';
                otherwise,   ft = 'vector PDF';
            end
            t = sprintf(['%s  MSD, tracks and CSD always come from what is on screen — ' ...
                         '%d track(s) there. %s into analysis/exports/figures/.'], ...
                         t, nnz(qcKeep), ft);
        end

        function takeAndGo()
            if c1.Value, want{end+1} = 'msd';     end
            if c2.Value, want{end+1} = 'tracks';  end
            if c3.Value, want{end+1} = 'centred'; end
            if c4.Value, want{end+1} = 'csd';     end
            cenCol = ddCen.Value; fmt = char(ddFmt.Value);
            switch char(ddScope.Value)
                case 'all',  cenKs = builtCellIdx();
                case 'pick', cenKs = pickedIdx();
            end
            uiresume(d);
        end
    end

    function ok = copyPanel(dst, src)
        % Lift a live panel's content onto a presentation-sized axes. Limits, direction and aspect
        % come across too, or a track map copied without them is drawn to a different shape than
        % the one that was inspected.
        ok = false;
        if isempty(src) || ~isgraphics(src), return; end
        kids = allchild(src);
        if isempty(kids), return; end
        copyobj(kids, dst);
        dst.XLim = src.XLim; dst.YLim = src.YLim;
        dst.XDir = src.XDir; dst.YDir = src.YDir;
        dst.DataAspectRatio = src.DataAspectRatio;
        dst.XScale = src.XScale; dst.YScale = src.YScale;
        title(dst, src.Title.String); xlabel(dst, src.XLabel.String); ylabel(dst, src.YLabel.String);
        ok = true;
    end

    function [ok, used] = drawCentred(dst, sel, mode)
        % Every selected track translated so its FIRST localization sits at the origin — the
        % standard way to show a population's step behaviour without the cell's geometry in the
        % way. Not a panel on the tab, so it is computed rather than copied.
        if nargin < 3 || isempty(mode), mode = 'uniform'; end
        % `used` is the mode actually drawn, which is not always the one asked for: a D colouring
        % with no fittable D, or a per-cell colouring over one cell, falls back to a flat colour.
        % The caller names the FILE from this, so a figure cannot be filed under an encoding it
        % does not carry — the title already refuses to claim one.
        ok = false; n = 0; used = lower(char(mode));
        keepIdx = []; Dv = [];
        for i = 1:numel(sel)
            X = sel{i}.X(:); Y = sel{i}.Y(:);
            g = isfinite(X) & isfinite(Y);
            if nnz(g) < 2, continue; end
            keepIdx(end+1) = i; %#ok<AGROW>
            dq = NaN; if isfield(sel{i},'D'), dq = sel{i}.D; end
            Dv(end+1) = dq; %#ok<AGROW>
        end
        if isempty(keepIdx), return; end
        baseV = strings(1, numel(keepIdx));
        for q = 1:numel(keepIdx)
            try, baseV(q) = string(sel{keepIdx(q)}.base); catch, baseV(q) = ""; end
        end

        % The colour map is built ONCE, over the whole selection, so every track is on the same
        % scale — a per-track normalisation would make a fast and a slow track look identical.
        cmapD = []; clo = NaN; chi = NaN; dLog = false;
        if strcmpi(mode,'D')
            fin = Dv(isfinite(Dv) & Dv > 0);
            if numel(fin) >= 2
                % THE SCALE COVERS EVERY TRACK DRAWN, end to end. It used to clip to the 5th-95th
                % percentile, to stop one outlier flattening the rest — but on a real selection the
                % fast molecules ARE the top few percent, so the bar topped out at 0.08 while
                % tracks at 0.4 were on the figure, drawn in the same colour as 0.08 and silently
                % misreported by a factor of five. A scale that hides the population the figure
                % exists to show is worse than a squashed one.
                %
                % The outlier problem is answered by the AXIS instead: D over a cell spans decades
                % and is roughly log-normal, so a log scale separates 0.004 from 0.04 as clearly as
                % 0.04 from 0.4, and one large value no longer crushes the rest. Linear is kept
                % when the spread is under a decade, where a log axis would only be harder to read.
                clo = min(fin); chi = max(fin);
                if ~(chi > clo), chi = clo*1.01 + eps; end
                dLog = (chi/clo) >= 10;
                cmapD = parula(256);
            else
                mode = 'uniform';   % nothing to colour by; say so in the title rather than lie
            end
        end
        % Per-cell colour is CATEGORICAL, so the map is a hue wheel rather than a sequential one:
        % parula would imply cell 4 sits between cell 3 and cell 5, which means nothing. Darkened
        % because full-saturation yellow is unreadable as a hairline on white.
        ubase = strings(1,0); cmapC = [];
        if strcmpi(mode,'cell')
            ubase = unique(baseV);
            if numel(ubase) >= 2
                cmapC = hsv(numel(ubase)) * 0.85;
            else
                mode = 'uniform';   % one cell: a legend of one is noise, and the title would lie
            end
        end
        cols = lines(7);
        legH = gobjects(1,0); legN = {};

        for q = 1:numel(keepIdx)
            i = keepIdx(q);
            X = sel{i}.X(:); Y = sel{i}.Y(:);
            g = isfinite(X) & isfinite(Y);
            X = X(g) - X(find(g,1)); Y = Y(g) - Y(find(g,1));
            switch lower(mode)
                case 'track'
                    c = cols(mod(q-1,size(cols,1))+1,:); a = 0.75; lw = 0.7;
                case 'cell'
                    ci2 = find(ubase == baseV(q), 1);
                    if isempty(ci2), ci2 = 1; end
                    c = cmapC(ci2,:); a = 0.7; lw = 0.7;
                case 'd'
                    % D == 0 is not "no answer": it is a track whose mean square displacement did
                    % not exceed the localization noise, i.e. the slowest thing on the figure, and
                    % it belongs at the bottom of the scale. Grey is kept for NaN alone — a track
                    % too short to fit, which genuinely has no value to show.
                    if isfinite(Dv(q))
                        dq2 = max(Dv(q), clo);
                        if dLog, t = (log10(dq2)-log10(clo))/(log10(chi)-log10(clo));
                        else,    t = (dq2-clo)/(chi-clo); end
                        t = min(max(t,0),1);
                        c = cmapD(1+round(t*255),:);
                    else
                        c = [0.70 0.70 0.74];
                    end
                    a = 0.8; lw = 0.7;
                otherwise
                    c = [0.35 0.42 0.62]; a = 0.45; lw = 0.6;
            end
            h = plot(dst, X, Y, '-', 'Color',[c a], 'LineWidth',lw);
            % ONE handle per cell for the legend, and only the first — a legend given every line
            % lists every track, which on a pooled figure is hundreds of identical entries.
            if strcmpi(mode,'cell') && ~any(strcmp(legN, char(baseV(q))))
                legH(end+1) = h; legN{end+1} = char(baseV(q)); %#ok<AGROW>
            end
            n = n + 1;
        end
        if n == 0, return; end
        used = lower(char(mode));          % after both fallbacks have had their say
        if strcmpi(mode,'D')
            colormap(dst, cmapD);
            if dLog
                % clim lives in log space because that is the space the colours were looked up in;
                % the TICKS are relabelled back into D, so the bar reads 0.01 / 0.1 / 1 rather than
                % -2 / -1 / 0, which nobody reading a diffusion figure should have to convert.
                clim(dst, [log10(clo) log10(chi)]);
                cb = colorbar(dst);
                tk = decadeTicks(log10(clo), log10(chi));
                cb.Ticks = tk;
                cb.TickLabels = arrayfun(@(v) sprintf('%.3g', 10^v), tk, 'uni', 0);
                cb.Label.String = 'D (\mum^2/s, log scale)';
            else
                clim(dst, [clo chi]);
                cb = colorbar(dst); cb.Label.String = 'D (\mum^2/s)';
            end
        elseif strcmpi(mode,'cell') && ~isempty(legH)
            % Above 12 cells the legend takes more of the figure than the data does, so the
            % colours stay and the key goes: the count in the title still says how many there are.
            if numel(legH) <= 12
                lg = legend(dst, legH, legN, 'Location','eastoutside','Interpreter','none');
                % 13 pt, not the 9 pt a tab panel wants. This figure is made to be projected, and
                % the caller raises the axes to 16 pt right after — a legend left at 9 is the one
                % thing on the slide nobody in the room can read.
                try, lg.FontSize = 13; lg.Box = 'off'; catch, end
            end
        end
        % Equal aspect set as a property rather than via axis(): in library code a one-word command
        % can be shadowed by any stray script of that name on the path, and it then fails with
        % "Execution of script ... as a function is not supported" from somewhere that looks nothing
        % like the cause. No grid — the point of this figure is the shape of the step cloud, and
        % ruled lines across it are the one thing competing with that.
        daspect(dst,[1 1 1]);
        dst.YDir = 'reverse';   % Fiji's orientation, like the track map it comes from: y down
        % The cell count is IN THE TITLE, not only in the filename. A pooled figure pasted into a
        % slide loses its filename, and n = 412 with nothing else reads as one very busy cell.
        nCells = 0;
        try, nCells = numel(unique(cellfun(@(x) string(x.base), sel(keepIdx)))); catch, end
        ttl = sprintf('centred tracks — n = %d', n);
        if nCells > 1, ttl = sprintf('%s over %d cells', ttl, nCells); end
        % The RANGE goes in the title. Had it been there from the start, a colour bar topping out
        % at 0.08 on a selection holding 0.4 would have been visible in the figure itself.
        if strcmpi(mode,'D')
            ttl = sprintf('%s · coloured by D %.3g–%.3g µm²/s%s', ttl, clo, chi, tern(dLog,' (log)',''));
        elseif strcmpi(mode,'track'), ttl = sprintf('%s · one colour per track', ttl);
        elseif strcmpi(mode,'cell'),  ttl = sprintf('%s · one colour per cell', ttl); end
        title(dst, ttl);
        xlabel(dst,'x − x_0 (µm)'); ylabel(dst,'y − y_0 (µm)');
        ok = true;
    end

    function [lo, hi] = dSpec()
        % The active D bounds, [] where a bound is at its off value. Off is 0 for the minimum and
        % the spinner's own maximum for the maximum, so neither needs a separate enable checkbox.
        lo = []; hi = [];
        if ~isempty(spnDmin) && isgraphics(spnDmin) && spnDmin.Value > 0, lo = spnDmin.Value; end
        if ~isempty(spnDmax) && isgraphics(spnDmax) && spnDmax.Value < spnDmax.Limits(2)
            hi = spnDmax.Value;
        end
    end

    function refreshDistChannels(ER, MI)
        % Offer only the channels that have data in what is on screen. A project with no ER
        % segmentation should not be offered an ER filter that would silently select nothing —
        % that reads as a broken filter rather than as absent data.
        if isempty(ddDistCh) || ~isgraphics(ddDistCh), return; end
        % Two statistics per channel, because they answer different questions and the answer is not
        % interchangeable. MEDIAN keeps tracks that mostly sit at the organelle — residents. CLOSEST
        % keeps any track that ever came that near — visitors included. On a crowded cell a closest
        % rule selects nearly everything, which is why median is offered first and stays the default.
        items = {'any distance'}; data = {''};
        if ~isempty(MI) && any(isfinite(MI))
            items{end+1} = 'mito ≤ (median)';  data{end+1} = 'mito|med';
            items{end+1} = 'mito ≤ (closest)'; data{end+1} = 'mito|min';
        end
        if ~isempty(ER) && any(isfinite(ER))
            items{end+1} = 'ER ≤ (median)';  data{end+1} = 'er|med';
            items{end+1} = 'ER ≤ (closest)'; data{end+1} = 'er|min';
        end
        was = ddDistCh.Value;
        ddDistCh.Items = items; ddDistCh.ItemsData = data;
        % Keep the current choice across a cell change when that channel is still available;
        % otherwise fall back to off rather than silently filtering on a different channel.
        if any(strcmp(data, was)), ddDistCh.Value = was; else, ddDistCh.Value = ''; end
    end

    function k = distKey()
        % '' = no distance filter. Otherwise 'mito' or 'er' — the record field is chosen from this,
        % never from a hardcoded channel, so adding a third channel is a change in ONE place.
        k = '';
        if ~isempty(ddDistCh) && isgraphics(ddDistCh) && ~isempty(ddDistCh.Value), k = char(ddDistCh.Value); end
    end

    function [key, stat] = distSpec()
        % '' = off. Otherwise 'mito|med', 'mito|min', 'er|med', 'er|min'. Split in ONE place so a
        % third channel or a third statistic is a change to the item list and nothing else.
        key = ''; stat = 'med';
        raw = distKey();
        if isempty(raw), return; end
        parts = strsplit(char(raw), '|');
        key = parts{1};
        if numel(parts) > 1 && ~isempty(parts{2}), stat = parts{2}; end
    end

    function v = distOf(x, key)
        switch key
            case 'mito', v = fieldOr(x,'MI');
            case 'er',   v = fieldOr(x,'ER');
            otherwise,   v = [];
        end
        v = v(isfinite(v));
    end

    function tf = hasDist(x, key, stat, thr)
        % MEDIAN: more than half the track is within thr — a resident. CLOSEST: the track's nearest
        % approach is within thr — a visitor counts. A track with no distance at all is not
        % selectable either way, rather than counting as distance zero.
        v = distOf(x, key);
        if isempty(v), tf = false; return; end
        if strcmp(stat,'min'), tf = min(v) <= thr; else, tf = median(v) <= thr; end
    end

    function redrawQcPooled()
        % The pooled per-TRACK panels, over the SELECTED tracks. Called on build and whenever a
        % selection control moves, so the histogram and the CSD always describe the same set the
        % label counts and the export writes.
        if isempty(axDdist) || ~isgraphics(axDdist), return; end
        qcKeep = qcSelection();
        sel = qcTracks(qcKeep);
        nAll = numel(qcTracks);

        if ~isempty(lblQcSel) && isgraphics(lblQcSel)
            lblQcSel.FontColor = [0.2 0.4 0.5]; lblQcSel.FontWeight = 'normal';
        end
        nRej = sum(cellfun(@(x) isfield(x,'rejected') && x.rejected, qcTracks));
        rejTxt = ''; if nRej > 0, rejTxt = sprintf('  ·  %d rejected', nRej); end
        if ~isempty(lblQcSel) && isgraphics(lblQcSel)
            if numel(sel) == nAll
                lblQcSel.Text = sprintf('all %d tracks%s', nAll, rejTxt);
            else
                lblQcSel.Text = sprintf('%d of %d tracks selected%s', numel(sel), nAll, rejTxt);
            end
        end

        % the track map: unselected faint, selected solid, so the cut is visible where the tracks are
        if ~isempty(axCov) && isgraphics(axCov)
            cla(axCov); hold(axCov,'on');
            isRej = cellfun(@(x) isfield(x,'rejected') && x.rejected, qcTracks);
            [Xo,Yo] = catXY(qcTracks(~qcKeep & ~isRej)); [Xs,Ys] = catXY(sel);
            [Xr,Yr] = catXY(qcTracks(isRej));
            if ~isempty(Xo), plot(axCov, Xo, Yo, '-','Color',[0.80 0.82 0.88],'LineWidth',0.4,'HitTest','off'); end
            if ~isempty(Xs), plot(axCov, Xs, Ys, '-','Color',[0.35 0.42 0.62],'LineWidth',0.5,'HitTest','off'); end
            if ~isempty(Xr), plot(axCov, Xr, Yr, '-','Color',[0.85 0.25 0.20],'LineWidth',0.9,'HitTest','off'); end
            hold(axCov,'off');
            axis(axCov,'equal'); set(axCov,'YDir','reverse');
            xlabel(axCov,'x (µm)'); ylabel(axCov,'y (µm)');
            if numel(sel) == nAll, title(axCov, sprintf('tracks (click one) — %d', nAll));
            else, title(axCov, sprintf('tracks (click one) — %d of %d selected', numel(sel), nAll)); end
            decorateMainPanel();
            qcHi = [];   % the old highlight was just cleared with the axes
        end

        % ---- D distribution: one D per TRACK, at whichever fit the user chose ----
        Dv  = cellfun(@(x) x.D, sel); Dv = Dv(isfinite(Dv) & Dv > 0);
        frv = cellfun(@(x) x.fracUsed, sel); frv = frv(isfinite(frv));
        if strcmp(fitModeNow(),'adaptive') && ~isempty(frv)
            fitTag = sprintf('adaptive R² fit %.0f–%.0f%% (median %.0f%%)', min(frv), max(frv), median(frv));
        else
            fitTag = sprintf('fixed fit %.0f%%', eMsdFrac.Value);
        end
        cla(axDdist); ddHi = [];
        if ~isempty(Dv)
            histogram(axDdist, Dv, min(40,max(5,round(numel(Dv)/3))), 'FaceColor',[0.4 0.55 0.75],'EdgeColor','none');
        end
        % Show WHERE the D cut falls. A filter whose effect you cannot see on the distribution it
        % cuts is one you set by trial and error.
        [dLo, dHi] = dSpec();
        hold(axDdist,'on');
        if ~isempty(dLo), xline(axDdist, dLo, '-', 'Color',[0.85 0.35 0.10],'LineWidth',1.2); end
        if ~isempty(dHi), xline(axDdist, dHi, '-', 'Color',[0.85 0.35 0.10],'LineWidth',1.2); end
        hold(axDdist,'off');
        xlabel(axDdist,'D (µm²/s)'); ylabel(axDdist,'tracks');
        title(axDdist, sprintf('D distribution — n=%d · median %.3g µm²/s  ·  %s', ...
            numel(Dv), median0_(Dv), fitTag), 'FontSize',8.5);
        if ~isempty(lblDsel) && isgraphics(lblDsel)
            fl = dNoiseFloor();
            if isempty(dLo) && isempty(dHi)
                lblDsel.Text = sprintf('noise floor %.3g', fl);
            else
                lblDsel.Text = sprintf('%d of %d · floor %.3g', numel(Dv), nAll, fl);
            end
        end

        % ---- CSD over the same set (a diagnostic: folded away unless asked for) ----
        if qcDiagOn()
        cla(axCSD); csdHi = [];
        Cx = []; Cy = []; nC = 0; Call = {};
        for i = 1:numel(sel)
            cv = fieldOr(sel{i},'CSD'); cv = cv(isfinite(cv));
            if numel(cv) < 2, continue; end
            Cx = [Cx; (1:numel(cv))'; NaN]; Cy = [Cy; cv(:); NaN]; nC = nC + 1; %#ok<AGROW>
            Call{end+1} = cv(:); %#ok<AGROW>
        end
        if nC == 0
            if isfield(buildTracks,'CSD'), msg = 'CSD — no selected track long enough to plot';
            else,                          msg = 'CSD — not in this TrackStruct'; end
            title(axCSD, msg); xlabel(axCSD,''); ylabel(axCSD,'');
        else
            plot(axCSD, Cx, Cy, '-','Color',[0.85 0.55 0.15 0.13],'LineWidth',0.5,'HitTest','off');
            hold(axCSD,'on');
            nmax = max(cellfun(@numel, Call));
            P = nan(nmax, nC);
            for i = 1:nC, P(1:numel(Call{i}), i) = Call{i}; end
            % The median at step k is over only the tracks still alive at step k, so past the bulk of
            % the length distribution it is a handful of long tracks and drifts upward. Draw it only
            % while enough tracks contribute, and say how far that is.
            nAlive = sum(isfinite(P), 2);
            kMax = find(nAlive >= max(5, 0.10*nC), 1, 'last'); if isempty(kMax), kMax = 1; end
            med = median(P(1:kMax,:), 2, 'omitnan');
            plot(axCSD, (1:kMax)', med, '-','Color',[0.55 0.30 0.05],'LineWidth',1.6,'HitTest','off');
            hold(axCSD,'off');
            tot = cellfun(@(v) v(end), Call);
            xlabel(axCSD,'step #'); ylabel(axCSD,'path length (µm)');
            title(axCSD, sprintf('CSD — %d tracks · median total %.2f µm · median to step %d', ...
                nC, median(tot), kMax), 'FontSize',8.5);
        end
        end
    end

    function [X,Y] = catXY(cs)
        X = []; Y = [];
        for i = 1:numel(cs), X = [X; cs{i}.X; NaN]; Y = [Y; cs{i}.Y; NaN]; end %#ok<AGROW>
    end

    function onExportQcD(allCells)
        % Per-track D as two files: WIDE (one column, straight into a Prism Column table) and LONG
        % (every value with the cell, track and fit window behind it, so a number can be traced
        % back). The fit window travels with the value because an adaptive fit chose it per track —
        % a D exported without it cannot be compared against a D fitted over a different span.
        %
        % allCells=false exports what is on screen; true exports every cell in the build under the
        % SAME filters. Both go through qcSelection/qcRecords, so the all-cells file cannot drift
        % from what the panels would show if you selected each cell in turn.
        if nargin < 1, allCells = false; end
        if isempty(buildTracks), setBuild('Build first — there are no tracks to export.',[0.6 0.4 0.1]); return; end

        if allCells
            setBuild(sprintf('Measuring %d cells at the current fit…', numel(buildTracks)),[0.2 0.4 0.5]); drawnow;
            recs = qcRecords(1:numel(buildTracks));
            scopeTag = sprintf('allcells%d', numel(buildTracks));
        else
            if isempty(qcTracks), setBuild('Nothing shown — pick a QC cell first.',[0.6 0.4 0.1]); return; end
            recs = qcTracks;
            scopeTag = 'shown';
        end
        sel = recs(qcSelectionOf(recs));
        if isempty(sel), setBuild('No tracks pass the filters — widen them.',[0.6 0.4 0.1]); return; end

        dst = fullfile(projectDir,'analysis'); if ~isfolder(dst), mkdir(dst); end
        tag = 'all'; if ~isempty(spnLenMin) && spnLenMin.Value > 0, tag = sprintf('len%d', round(spnLenMin.Value)); end
        [kD, statD] = distSpec();
        if ~isempty(kD), tag = sprintf('%s_%s%s%.2f', tag, kD, statD, spnDistMax.Value); end
        mode = fitModeNow();
        if strcmp(mode,'adaptive'), fitName = sprintf('adaptiveR2max%.0f', eMsdFrac.Value);
        else,                       fitName = sprintf('fixed%.0f', eMsdFrac.Value); end
        stem = fullfile(cs_ana_path(dst,'export'), sprintf('qc_trackD_%s_%s_%s', fitName, tag, scopeTag));

        D = cellfun(@(x) x.D, sel); ok = isfinite(D) & D > 0;
        nCells = numel(unique(cellfun(@(x) x.cellIdx, sel)));
        fmt = 'csv'; if ~isempty(ddExpFmt) && isgraphics(ddExpFmt), fmt = char(ddExpFmt.Value); end
        % The SAME two tables whichever format is asked for — wide (one D per row) and long (every
        % value with what it was measured on and at) — so a figure made from one can be traced in
        % another. Only the container changes.
        keep = find(ok(:)');
        % Built column by column into preallocated arrays rather than with cellfun: cellfun keeps the
        % orientation of the cell it walks, and table() rejects a mix of rows and columns with a
        % message that names none of them.
        nK = numel(keep);
        cellNm = strings(nK,1); condNm = strings(nK,1);
        tid = zeros(nK,1); tcol = zeros(nK,1); nloc = zeros(nK,1);
        Dv = zeros(nK,1); frac = zeros(nK,1); sig = zeros(nK,1);
        dMI = nan(nK,1); dER = nan(nK,1);
        for i = 1:nK
            x = sel{keep(i)};
            cellNm(i) = string(x.base); condNm(i) = string(condFor(x.base));
            tid(i) = trackIdFor(x); tcol(i) = x.col; nloc(i) = x.len;
            Dv(i) = x.D; frac(i) = x.fracUsed; sig(i) = x.sigLoc;
            dMI(i) = medOr(x,'MI'); dER(i) = medOr(x,'ER');
        end
        Long = table(cellNm, condNm, tid, tcol, nloc, Dv, frac, sig, dMI, dER, ...
            repmat(string(mode), nK, 1), ...
            'VariableNames', {'cell','condition','track_id','track_col','n_loc','D_um2_per_s', ...
                              'fit_window_pct','sigma_loc_um','median_mito_um','median_er_um','fit_mode'});
        Wide = table(reshape(D(ok), [], 1), 'VariableNames', {'D_um2_per_s'});
        try
            switch fmt
                case 'xlsx'
                    out = [stem '.xlsx'];
                    if isfile(out), delete(out); end          % writetable appends to an existing sheet
                    writetable(Wide, out, 'Sheet', 'wide');
                    if ~isempty(Long), writetable(Long, out, 'Sheet', 'long'); end
                    wrote = out;
                case 'mat'
                    % The TRACKS, not just their D. A .mat holding one number per track could not be
                    % loaded, replayed, re-fitted or taken on to the contact-site stages — the only
                    % things a .mat is for that a CSV is not. So it carries a TrackStruct of exactly
                    % the selected tracks, every per-track field sliced together (cs_track_slice),
                    % which Load TrackStruct… opens like any build. It is marked as a SUBSET, so
                    % loading it never makes it the project's active build.
                    out = [stem '.mat'];
                    trackD = struct('wide', reshape(D(ok), [], 1), 'long', Long, 'fitMode', mode, ...
                        'fitWindowPct', eMsdFrac.Value, 'filters', tag, 'scope', scopeTag, ...
                        'exported', datetime('now')); %#ok<NASGU>
                    [Tracks, subset] = selectedSubset(sel, tag, scopeTag, mode);
                    save(out, 'trackD', 'Tracks', 'subset', '-v7.3');
                    wrote = sprintf('%s (%d tracks as a TrackStruct — Load TrackStruct… opens it)', out, numel(sel));
                otherwise
                    fid = fopen([stem '_wide.csv'],'w');
                    fprintf(fid,'D_um2_per_s\n'); fprintf(fid,'%.6g\n', D(ok)); fclose(fid);
                    fid = fopen([stem '_long.csv'],'w');
                    fprintf(fid,'cell,condition,track_id,track_col,n_loc,D_um2_per_s,fit_window_pct,sigma_loc_um,median_mito_um,median_er_um,fit_mode\n');
                    for i = 1:numel(sel)
                        x = sel{i}; if ~(isfinite(x.D) && x.D > 0), continue; end
                        fprintf(fid,'%s,%s,%d,%d,%d,%.6g,%.4g,%.4g,%s,%s,%s\n', x.base, csvSafe(condFor(x.base)), ...
                            trackIdFor(x), x.col, x.len, x.D, x.fracUsed, x.sigLoc, ...
                            numOrDash(medOr(x,'MI')), numOrDash(medOr(x,'ER')), mode);
                    end
                    fclose(fid);
                    wrote = [stem '_wide.csv + _long.csv'];
            end
        catch ME
            setBuild(['Export failed: ' ME.message],[0.75 0.1 0.1]); return;
        end
        % SAY SO IN THREE PLACES. The status line alone was not enough feedback: it lives at the top
        % of the tab, the Export buttons are at the bottom left, and a message that appears 600 px
        % from the thing you clicked reads as nothing happening at all.
        msg = sprintf('Exported %d track D values from %d cell(s) -> %s', nnz(ok), nCells, wrote);
        setBuild(msg, [0.1 0.5 0.2]);       % 1. the status line
        logBuild(msg);                       % 2. the Build log, which keeps a record you can scroll
        flashQcSel(sprintf('✓ exported %d tracks · %d cell(s)', nnz(ok), nCells));   % 3. next to the button
    end

    function onExportTracks()
        % Every cell's selected tracks as a table, one CSV per cell (spt_export_tracks). The SAME
        % selection as Export ALL (qcRecords + qcSelectionOf: the length, distance and D filters, and
        % never a rejected track), so the D file and the track files describe the same tracks.
        if isempty(buildTracks), setBuild('Build first — there are no tracks to export.',[0.6 0.4 0.1]); return; end
        setBuild(sprintf('Selecting the tracks of %d cells at the current filters…', numel(buildTracks)),[0.2 0.4 0.5]); drawnow;
        recs = qcRecords(1:numel(buildTracks));
        sel = recs(qcSelectionOf(recs));
        if isempty(sel), setBuild('No tracks pass the filters — widen them.',[0.6 0.4 0.1]); return; end
        cols = repmat({zeros(1,0)}, 1, numel(buildTracks)); conds = strings(1, numel(buildTracks));
        for i = 1:numel(sel)
            x = sel{i}; cols{x.cellIdx}(end+1) = x.col; conds(x.cellIdx) = string(condFor(x.base));
        end
        tag = 'all'; if ~isempty(spnLenMin) && spnLenMin.Value > 0, tag = sprintf('len%d', round(spnLenMin.Value)); end
        [kD, statD] = distSpec();
        if ~isempty(kD), tag = sprintf('%s_%s%s%.2f', tag, kD, statD, spnDistMax.Value); end
        [dLo, dHi] = dSpec();
        if ~isempty(dLo) || ~isempty(dHi)
            lo = 0; if ~isempty(dLo), lo = dLo; end
            hi = Inf; if ~isempty(dHi), hi = dHi; end
            tag = sprintf('%s_D%.3g-%.3g', tag, lo, hi);
        end
        dst = fullfile(projectDir,'analysis'); if ~isfolder(dst), mkdir(dst); end
        outDir = fullfile(cs_ana_path(dst,'export'), ['tracks_' tag]);
        try
            info = spt_export_tracks(buildTracks, outDir, struct('cols', {cols}, 'condition', conds));
        catch ME
            setBuild(['Track export failed: ' ME.message],[0.75 0.1 0.1]); return;
        end
        msg = sprintf('Exported %d tracks (%d localizations) from %d cell(s), one CSV per cell -> %s', ...
            info.nTracks, info.nLoc, info.nCells, outDir);
        setBuild(msg, [0.1 0.5 0.2]); logBuild(msg);
        if ~isempty(lblTrkExp) && isgraphics(lblTrkExp)
            lblTrkExp.Text = sprintf('✓ %d tracks · %d cells', info.nTracks, info.nCells); lblTrkExp.FontColor = [0.1 0.5 0.2];
        end
    end

    function [Tracks, info] = selectedSubset(sel, tag, scopeTag, mode)
        % The build, cut down to the selected tracks. Each cell keeps only its selected columns, with
        % every per-track field sliced together and .srcCols naming each track's column in the
        % source build; cells with nothing selected are left out.
        ci = cellfun(@(x) x.cellIdx, sel); cc = cellfun(@(x) x.col, sel);
        u = unique(ci(:))';
        Tc = cell(1, numel(u));
        for q = 1:numel(u)
            Tc{q} = cs_track_slice(buildTracks(u(q)), unique(cc(ci == u(q))));
        end
        Tracks = [Tc{:}];
        info = struct('sourceBuild', tsName, 'filters', tag, 'scope', scopeTag, 'fitMode', mode, ...
            'cells', {arrayfun(@(k) char(buildTracks(k).file), u, 'uni', 0)}, ...
            'nTracks', numel(sel), 'exported', datetime('now'), ...
            'note', ['Tracks holds every selected track, sliced from the source build; srcCols gives ' ...
                     'each one''s column there. trackD holds the D of those whose fit succeeded.']);
    end

    function flashQcSel(txt)
        % Confirm where the user is looking — the selection label sits between the filters and the
        % Export buttons. It STAYS until the next redraw (any filter change, any reject, any
        % rebuild), rather than fading on a timer: a confirmation that vanishes after two seconds
        % can be missed, which was the original complaint, and a timer outliving the app fired
        % into a deleted figure.
        if isempty(lblQcSel) || ~isgraphics(lblQcSel), return; end
        lblQcSel.Text = txt; lblQcSel.FontColor = [0.10 0.50 0.20]; lblQcSel.FontWeight = 'bold';
    end

    function v = medOr(x, f)
        v = fieldOr(x,f); v = v(isfinite(v));
        if isempty(v), v = NaN; else, v = median(v); end
    end

    function c = condFor(base)
        % This cell's condition from the experiment manifest, so an all-cells export can be grouped
        % in Prism without joining anything by hand. '' when the manifest has no row for it.
        c = '';
        if isempty(exptCtl) || ~isstruct(exptCtl), return; end
        try, cl = exptCtl.getCells(); catch, return; end
        if isempty(cl), return; end
        hit = find(strcmp({cl.file}, char(base)), 1);
        if ~isempty(hit) && isfield(cl,'condition'), c = char(cl(hit).condition); end
    end

    function t = csvSafe(v)
        t = strrep(char(v), ',', ';');    % a condition with a comma would shift every later column
    end

    function s = calSrc(cellIdx)
        % 'measured' / 'inherited' per field, so the UI can say where a cell's numbers came from
        % rather than showing an inherited value as though it had been read off the file.
        s = struct('pixSizeUm','panel','fovUm','panel','dt_s','xml','precNm','panel');
        if cellIdx>=1 && cellIdx<=numel(buildTracks) && isfield(buildTracks,'calib')
            c = buildTracks(cellIdx).calib;
            if isstruct(c) && isfield(c,'src') && isstruct(c.src), s = c.src; end
        end
    end

    function k = maskK()
        % SPT frames per ER/mito page, as the project declares it in channels.json
        % (spt_frames_per_mask_page; Tool 1's "organelle /" sets it). 1 when it declares nothing:
        % one page per frame, as these panels have always read, so no reported number moves unasked.
        if ~strcmp(maskKDir, projectDir)
            maskKDir = projectDir; maskKVal = [];
            try, maskKVal = spt_frames_per_mask_page(projectDir); catch, end
        end
        k = 1; if ~isempty(maskKVal), k = maskKVal; end
    end

    function pg = maskPageOf(frame1)
        % The ER/mito page for a 1-based SPT frame: ceil(frame/k), the run's rule (spt_process_cell).
        pg = max(1, ceil(frame1 / maskK()));
    end

    function tf = secsMode()
        % Is the track matrix time column in SECONDS? The 'Time unit' dropdown lives in the Build & QC
        % tab, which is absent in 'analyze' mode — there the loaded TrackStruct was built frame-based
        % (the default), so default to frames (false) when the dropdown doesn't exist.
        tf = false;
        if ~isempty(ddTimeUnit) && isgraphics(ddTimeUnit), tf = strcmp(ddTimeUnit.Value,'seconds'); end
    end

    function [sp,er,mi] = matchedPaths(base)
        % A cell's movie, from the build's own name for the cell. With a second tracked colour that
        % name carries a channel token (cellA__ch2) while the MOVIE is still cellA — the two colours
        % share one stack when they are interleaved — so the token comes off before the compare.
        % Without this, every overlay, per-cell pixel size and player goes quietly missing for the
        % second colour.
        sp=''; er=''; mi='';
        if isempty(matched), return; end
        want = char(base);
        if exist('spt_channel_stem','file') == 2, want = spt_channel_stem(want); end
        for i = 1:numel(matched)
            [~,sn] = fileparts(matched(i).spt);
            if strcmpi(sn, want), sp=matched(i).spt; er=matched(i).erSeg; mi=matched(i).mitoSeg; return; end
        end
    end

    function setBuild(msg,col)
        if ~isempty(lblBuild) && isgraphics(lblBuild), lblBuild.Text = msg; lblBuild.FontColor = col; drawnow limitrate; end
    end
    function logBuild(s)
        if ~isempty(txtBuild) && isgraphics(txtBuild), txtBuild.Value = [txtBuild.Value; {s}]; drawnow limitrate; end
    end

    function embedImportCurate()
        if isempty(tImport) || ~isgraphics(tImport), return; end   % Import & Curate tab absent in 'analyze' mode
        delete(tImport.Children);
        if isempty(tracksDir) || ~isfolder(tracksDir)
            placeholder(tImport, 'No tracks/ folder found in the project. Set it and re-pick.'); return;
        end
        if exist('track_viewer','file') ~= 2
            placeholder(tImport, 'track_viewer.m is not on the path (expected next to this app).'); return;
        end
        try
            writeCalib();                                          % cs_calib.mat before curation reads it
            % read Tool 1's curated _filtered pair; write a NEW _curated set; keep the full localization cloud
            % The project's pixel size, as a LIVE handle. The viewer draws the raw frame and the
            % ER/mito overlay across (width-1)*pixUm, and could previously only read that off the
            % movie's own TIFF tags — so a movie with no metadata got a hardcoded 27.61 µm and every
            % overlay sat at the wrong scale. A handle rather than a number so a calibration
            % corrected on the Experiment tab reaches the overlay without re-embedding the tab.
            tvOpts = struct('readPrefer','filtered','exportSuffix','curated','preserveCloud',true);
            tvOpts.pixUmFcn = @() PXUM;
            track_viewer(tImport, tracksDir, @resolveOverlay, {}, tvOpts);
        catch ME
            placeholder(tImport, ['Could not embed track curation: ' ME.message]);
        end
    end

    % overlay resolver: cell base -> its raw SPT movie + per-frame ER + mito segmentation stacks.
    % Primary: spt_match (handles _VAPB / _TA_BC tokens). Fallback: loose containment on a stripped key.
    function ov = resolveOverlay(base)
        % ov.seg.<key> is the keyed answer every consumer should read; ov.er / ov.mito stay as the
        % flat mirror, because track_viewer and the older overlay paths still test those by name.
        % A project's third channel appears in ov.seg and nowhere else, which is why the picker
        % reads the container first and the flat names only as a fallback.
        ov = struct('er','','mito','','spt','','seg',struct());
        chanKeys = cs_channel_keys(cs_channel_config(projectDir));
        for q = 1:numel(chanKeys), ov.seg.(chanKeys{q}) = ''; end
        b = char(base);
        % A two-colour cell is named <cell>__<colour> (002__spt2). Its movie is in that colour's own
        % folder (spt2/002.tif), and its masks are the cell's, matched by the name colour 1 gives it.
        mov = ''; b1 = b;
        if ~isempty(projectDir)
            try, [mov, b1] = spt_movie_path(projectDir, b); catch, end
            if isempty(b1), b1 = b; end
        end
        if ~isempty(matched)
            for i = 1:numel(matched)
                [~,sn] = fileparts(matched(i).spt);
                if strcmpi(sn, b1) || strcmpi(sn, b)
                    if isfield(matched,'seg') && isstruct(matched(i).seg), ov.seg = matched(i).seg; end
                    ov.er = matched(i).erSeg; ov.mito = matched(i).mitoSeg; ov.spt = matched(i).spt;
                    if ~isempty(mov), ov.spt = mov; end        % this colour's movie, not colour 1's
                    return
                end
            end
        end
        if isempty(projectDir), return; end
        % Strip the token this project actually uses, not a hardcoded guess. The _spt\d* form stays
        % as a last resort for folders whose segmentations are missing entirely, where there is
        % nothing to derive a token from.
        key = b1;
        if ~isempty(chanTok), key = regexprep(key, [regexptranslate('escape',chanTok) '$'], '', 'ignorecase'); end
        if strcmp(key, b1),   key = regexprep(b1, '_spt\d*$', '', 'ignorecase'); end
        % Every declared channel, from its own folder — not two literals. The flat er/mito mirror is
        % filled from the container afterwards so nothing downstream has to change at once.
        chans = cs_channel_config(projectDir);
        for q = 1:numel(chans)
            Fq = cs_channel_fields(chans(q));
            ov.seg.(Fq.key) = findSeg(fullfile(projectDir, Fq.folder), key);
        end
        if isfield(ov.seg,'er'),   ov.er   = ov.seg.er;   end
        if isfield(ov.seg,'mito'), ov.mito = ov.seg.mito; end
        ov.spt  = mov;                                           % raw SPT movie (spt_movie_path)
        if isempty(ov.spt), ov.spt = findSeg(fullfile(projectDir,'spt'), b); end   % loose: name contains the base
    end

    function onCal()
        calibKnown = true;   % the user typed it, so it is supported by definition
        nanIfEmpty = @(v) tern(isempty(v), NaN, v);   % an emptied field: no value, not a guess
        if isgraphics(eCalPx),   PXUM   = nanIfEmpty(eCalPx.Value);   end
        if isgraphics(eCalFov),  FOVUM  = nanIfEmpty(eCalFov.Value);  end
        if isgraphics(eCalDt),   DTS    = nanIfEmpty(eCalDt.Value);   end
        if isgraphics(eCalPrec), PRECNM = nanIfEmpty(eCalPrec.Value); end
        % The FOV is a CONSEQUENCE of the pixel size and the image width, so when the width is known
        % a typed pixel size recomputes it. Leaving the two independent is how a corrected pixel size
        % ends up sitting beside a field of view computed from the number it replaced — arithmetic
        % that no longer holds, on screen, with nothing to flag it. The FOV field stays editable for
        % a project with no movie to measure, where there is no width and nothing to derive from.
        if isfinite(IMW) && IMW > 1 && isfinite(PXUM) && PXUM > 0
            want = (IMW-1)*PXUM;
            if abs(want-FOVUM) > 1e-9
                FOVUM = want;
                if isgraphics(eCalFov), eCalFov.Value = FOVUM; end
            end
        end
        writeCalib();
        refreshDimsLabel();
    end

    function onManifestChanged()
        % Cheap and idempotent: onCalAuto no-ops unless a number actually differs, so firing this on
        % every manifest change (a condition assignment, a note, a rescan) costs one settings-file
        % read and does nothing visible unless the calibration really moved.
        try, onCalAuto(); catch, end
    end

    function onCalAuto(quiet)
        % Adopt what TOOL 1 actually used. This read only frameInterval out of a tracks XML, so the
        % pixel size and field of view kept whatever the panel held — for a new dataset, the previous
        % dataset's numbers — even though tracks/<base>_settings.txt records the real ones.
        %
        % Localization precision and the density bin are NOT touched: nothing Tool 1 writes can
        % supply them, so they stay yours.
        if nargin < 1, quiet = false; end
        if isempty(projectDir) || ~isfolder(projectDir), return; end
        if exist('spt_project_calib','file')~=2, return; end
        try, trkEx = cs_track_exclusions('load', projectDir); catch, trkEx = []; end
        try, pc = spt_project_calib(projectDir); catch, return; end
        IMW = pc.width; IMH = pc.height;
        % 'edited' is the resolver's own label for a value read back out of the manifest, so the
        % build's ranking and the toolbar's tint are driven by one source of truth rather than two.
        % The FOV rides with the pixel size: it is derived from it, so if the pixel size is a
        % correction the FOV is one too.
        CALEDIT = {};
        if strcmp(pc.src.pixUm,'edited'), CALEDIT{end+1} = 'pixSizeUm'; CALEDIT{end+1} = 'fovUm'; end
        if strcmp(pc.src.dt_s,'edited'),  CALEDIT{end+1} = 'dt_s'; end
        changed = false;
        if isfinite(pc.pixUm) && abs(pc.pixUm-PXUM) > 1e-9
            PXUM = pc.pixUm;  if isgraphics(eCalPx),  eCalPx.Value  = PXUM;  end, changed = true;
        end
        if isfinite(pc.dt_s) && abs(pc.dt_s-DTS) > 1e-12
            DTS = pc.dt_s;    if isgraphics(eCalDt),  eCalDt.Value  = DTS;   end, changed = true;
        end
        if isfinite(pc.fovUm) && abs(pc.fovUm-FOVUM) > 1e-9
            FOVUM = pc.fovUm; if isgraphics(eCalFov), eCalFov.Value = FOVUM; end, changed = true;
        end
        % Only a supported PIXEL SIZE justifies persisting a calibration file. cs_calib.mat asserts a
        % spatial scale to everything downstream, and adopting dt from a tracks XML — which almost
        % every project can supply — must not license writing a pixel size the project never stated.
        % That is precisely how the previous project's 0.16 ended up in a folder that had no movie
        % and no settings file.
        if isfinite(pc.pixUm), calibKnown = true; end
        if changed
            % Only persist once something real was adopted. writeCalib used to run unconditionally
            % here, on project OPEN, which wrote the panel's untouched defaults into the project as
            % cs_calib.mat before the user had done anything — and the next read believed them.
            writeCalib();
        end
        if ~quiet, setCalStatus(pc); end
    end

    function setCalStatus(pc)
        % Say where each number came from, on the field itself. Not being able to see that is what
        % made this invisible: the panel showed a confident 0.10785 that nothing in the project
        % supported, and looked exactly like a value someone had chosen.
        %
        % The top bar has no room for a status line, so the provenance rides on the tooltips — the
        % one place already attached to the number in question.
        srcTxt = @(f) tern(strcmp(f,'edited'),   'YOUR value, typed on the Experiment tab — it overrides the files', ...
                    tern(strcmp(f,'settings'), 'read from Tool 1''s _settings.txt', ...
                    tern(strcmp(f,'movie'),      'read from the movie''s own metadata', ...
                    tern(strcmp(f,'xml'),        'read from the tracks XML', ...
                    tern(strcmp(f,'derived'),    'computed as (width−1) × pixel size', ...
                                                 'NOT found in this project — this is your value')))));
        % A value nothing in the project supports is TINTED, not just tooltipped. When you open a
        % second project the panel still holds the first one's numbers — it has to hold something —
        % and a confident white box is what made that invisible in the first place. Amber means "this
        % came from your previous session, not from this data".
        % An EDITED value gets its own tint. White would make a correction indistinguishable from a
        % number read out of the files, and amber would call it unsupported when it is the most
        % authoritative value there is. Green says "this is yours, and it is in force".
        UNSUP = [1 0.96 0.86]; OK = [1 1 1]; EDIT = [0.90 0.97 0.90];
        tint = @(h,f) set(h,'BackgroundColor', tern(strcmp(f,'missing'), UNSUP, ...
                                               tern(strcmp(f,'edited'), EDIT, OK)));
        if isgraphics(eCalPx)
            eCalPx.Tooltip = sprintf('Camera pixel size (µm/px). %s.', srcTxt(pc.src.pixUm));
            tint(eCalPx, pc.src.pixUm);
        end
        if isgraphics(eCalDt)
            eCalDt.Tooltip = sprintf('Seconds per frame. %s.', srcTxt(pc.src.dt_s));
            tint(eCalDt, pc.src.dt_s);
        end
        if isgraphics(eCalFov)
            eCalFov.Tooltip = sprintf(['Field of view (µm) — drives the density-map scale factor. %s. ' ...
                'Tool 1 does not record a FOV, so it can only be computed from the movie.'], srcTxt(pc.src.fovUm));
            tint(eCalFov, pc.src.fovUm);
        end
        refreshDimsLabel();
        if ~isempty(lblProj) && isgraphics(lblProj)
            if isempty(pc.why), lblProj.Text = 'No tracked cells here yet — calibration is yours to set.';
            else,               lblProj.Text = ['Calibration: ' pc.why]; end
        end
    end

    function h = exptCtlNow(), h = exptCtl; end   % live handle (an anonymous @() would capture [])

    function cb = calibForBuild()
        % The calibration the importer gets, WITH the provenance it needs. Passing only the numbers
        % is what let a build quietly prefer a stale frameInterval in the XML over the dt the user
        % had just corrected: the importer could not tell a typed value from a defaulted one.
        cb = struct('pixSizeUm',PXUM,'fovUm',FOVUM,'dt_s',DTS,'binNm',PRECNM,'densBinNm',PRECNM);
        cb.edited = CALEDIT;
    end

    function refreshDimsLabel()
        % IMW/IMH are whatever the last resolve found; the tooltip spells the arithmetic out so the
        % FOV can be checked rather than believed.
        if ~isgraphics(lblDims), return; end
        if isfinite(IMW) && isfinite(IMH)
            lblDims.Text = sprintf('%g×%g px', IMW, IMH);
            lblDims.Tooltip = sprintf(['Image is %g×%g pixels, from the movie. ' ...
                'FOV = (%g − 1) × %.5g µm/px = %.5g µm. Change the pixel size and the FOV follows; ' ...
                'if the FOV looks wrong, the pixel size is what to check.'], ...
                IMW, IMH, IMW, PXUM, (IMW-1)*PXUM);
        else
            lblDims.Text = '— px';
            lblDims.Tooltip = ['No movie found for this cell, so the image dimensions are unknown ' ...
                'and the FOV cannot be checked against them. The FOV shown is yours to set.'];
        end
    end

    function writeCalib()
        % Guard first: this is called on project OPEN, from embedImportCurate, before the user has
        % touched anything. Writing then means stamping whatever the panel happens to hold — which,
        % one project into a session, is the PREVIOUS project's calibration — into a folder that may
        % have had the right answer or no answer at all.
        %
        % So it writes only when the numbers are SUPPORTED: adopted from the project by onCalAuto, or
        % typed by the user in onCal. Otherwise it will correct a file that already exists but will
        % never create one. calibKnown is what separates those.
        if ~calibKnown && ~isfile(fullfile(tern(isempty(tracksDir)||~isfolder(tracksDir),projectDir,tracksDir),'cs_calib.mat'))
            return;
        end
        dst = tracksDir; if isempty(dst) || ~isfolder(dst), dst = projectDir; end
        if isempty(dst) || ~isfolder(dst), return; end
        calib = struct('pixSizeUm',PXUM,'fovUm',FOVUM,'dt_s',DTS,'binNm',PRECNM,'snapFovUm',FOVUM); %#ok<NASGU>
        try, save(fullfile(dst,'cs_calib.mat'),'calib'); catch, end
        % analysis/ as well, when it exists. NOTHING reads tracks/cs_calib.mat — it is staging, copied
        % into analysis/ at build time, and analysis/ is the only copy cs_config ever loads. Writing
        % just the staging file meant a calibration correction did not reach Tool 3 until the next
        % rebuild, so the tool went on using the previous numbers with nothing on screen to say so.
        ana = fullfile(projectDir,'analysis');
        if isfolder(ana)
            try, save(fullfile(ana,'cs_calib.mat'),'calib'); catch, end
        end
    end

    function placeholder(parent, msg)
        delete(parent.Children);
        g = uigridlayout(parent,[1 1],'Padding',[18 18 18 18]);
        uilabel(g,'Text',msg,'WordWrap','on','FontColor',[0.45 0.45 0.5]);
    end
end

% ============================ local helpers ============================
function p = firstExisting(cands)
p = '';
for i = 1:numel(cands)
    if isfolder(cands{i}), p = cands{i}; return; end
end
end

function v = calFieldV(x, lim)
% A calibration for a top-bar field: clamped to its limits, or EMPTY when there is none (no
% cs_calib.mat gave one) - never a number made up to fill the box.
if isempty(x) || ~isfinite(x), v = []; else, v = min(max(x, lim(1)), lim(2)); end
end

function p = findSeg(segDir, key)
% first TIFF in segDir whose name contains `key` (case-insensitive); '' if none
p = '';
if isempty(key) || ~isfolder(segDir), return; end
L = [dir(fullfile(segDir,'*.tif')); dir(fullfile(segDir,'*.tiff'))];
for i = 1:numel(L)
    [~,nm] = fileparts(L(i).name);
    if contains(lower(nm), lower(key)), p = fullfile(L(i).folder, L(i).name); return; end
end
end

function tk = decadeTicks(a, b)
% Tick positions for a log colour bar running from a to b (both log10). Whole decades, plus the
% two ENDS — a bar from 0.0014 to 0.86 holds only the decades 0.01 and 0.1, and two marks across
% three decades leaves the reader to interpolate the extremes by eye, which on a log axis they
% cannot do. An end is dropped when it would collide with a decade label.
% A range holding no decade boundary at all (0.03 to 0.2) falls back to four even marks.
d = ceil(a):floor(b);
d = d(d >= a & d <= b);
if numel(d) >= 2
    tk = d;
    if min(abs(a - tk)) > 0.15, tk = [a tk]; end
    if min(abs(b - tk)) > 0.15, tk = [tk b]; end
else
    tk = linspace(a, b, 4);
end
tk = unique(tk(tk >= a & tk <= b));
if isempty(tk), tk = [a b]; end
end

function y = tern(c, a, b)
if c, y = a; else, y = b; end
end

function n = num0(v)
% a scalar numeric for a key, whatever a missing or odd field turns up as
if isempty(v) || ~isnumeric(v), n = 0; else, n = double(v(1)); end
end

function v = fieldOr(s, f)
% struct field s.(f) if present and a struct, else [] — so QC survives structs without erDist/MSD.
if isstruct(s) && isfield(s,f), v = s.(f); else, v = []; end
end

function s = headerName(mode)
switch mode
    case 'curate',       s = 'Curate — Tool 2';
    case 'analysis',     s = 'Analysis — Tool 3';
    case 'contactsites', s = 'Contact Sites — Tool 4';
    otherwise,           s = 'Curate + Analysis + Contact Sites';
end
end

function v = pickItem(dd, name)
% The first item that contains `name`, so a hook can say 'condition' without repeating the wording.
v = dd.Value;
hit = find(contains(lower(string(dd.Items)), lower(string(name))), 1);
if ~isempty(hit), v = dd.Items{hit}; end
end

function m = median0_(v)
v = v(:); v = v(isfinite(v));
if isempty(v), m = 0; else, m = median(v); end
end

function m = mean0(v)
v = v(:); v = v(isfinite(v));
if isempty(v), m = NaN; else, m = mean(v); end
end

function s = semv(v)
v = v(:); v = v(isfinite(v));
if numel(v) < 2, s = 0; else, s = std(v)/sqrt(numel(v)); end
end

function m = med0(v)
v = v(:); v = v(isfinite(v));
if isempty(v), m = NaN; else, m = median(v); end
end

function m = modev(v)
% Modal value as the CENTRE OF THE BUSIEST HISTOGRAM BIN, not MATLAB's mode().
%
% mode() answers "which value occurs most often", which is the wrong question for a continuous
% sample: per-site enrichment, area and mean-dwell are all distinct to many decimal places, no
% value repeats, and mode() then returns the SMALLEST one — a number that looks like a statistic
% and is really just the minimum. Binning first is what makes a mode mean anything here.
%
% Bin width by Freedman-Diaconis (2*IQR/n^(1/3)) — IQR-based, so the long right tail that dwell
% times always have cannot inflate it the way a std-based rule would; Scott's rule as the fallback
% when the IQR is zero, and the median when there is nothing to bin at all.
%
% A binned mode DEPENDS ON THE BIN WIDTH. Read it as "where the bulk of the distribution sits",
% cross-checked against the CDF, and do not quote it as a precise value.
v = v(:); v = v(isfinite(v));
if isempty(v), m = NaN; return; end
if numel(v) < 3 || (max(v)-min(v)) <= 0, m = median(v); return; end
w = 2*(pct0(v,75)-pct0(v,25)) / numel(v)^(1/3);            % Freedman-Diaconis
if ~(w > 0), w = 3.49*std(v)/numel(v)^(1/3); end           % Scott
if ~(w > 0), m = median(v); return; end
edges = min(v):w:(max(v)+w);
if numel(edges) < 2, m = median(v); return; end
[cnt, e] = histcounts(v, edges);
[~, i] = max(cnt);
m = (e(i) + e(i+1))/2;
end

function q = pct0(v, p)
% p-th percentile without the Statistics toolbox — prctile's midpoint convention (order statistics
% at (i-0.5)/n, linearly interpolated), so modev's bin width matches what prctile would give.
v = sort(v(:)); n = numel(v);
if n == 0, q = NaN; return; end
if n == 1, q = v(1); return; end
x = p/100*n - 0.5;
if x <= 0,   q = v(1); return; end
if x >= n-1, q = v(n); return; end
i = floor(x); f = x - i;
q = v(i+1)*(1-f) + v(i+2)*f;
end

function writeWideCSV(path, names, cols)
% One column per group, rows padded to the longest with empty fields — a Prism Column data table.
% Prism reads ragged columns this way; a long format would need pivoting before it could be plotted
% as "scatter with mean", which is the figure these numbers are for.
fid = fopen(path,'w');
if fid < 0, error('cannot write %s', path); end
c = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%s\n', strjoin(cellfun(@csvq, names(:)', 'uni',0), ','));
nMax = max(cellfun(@numel, cols));
for r = 1:nMax
    f = cell(1,numel(cols));
    for j = 1:numel(cols)
        if r <= numel(cols{j}), f{j} = sprintf('%.6g', cols{j}(r)); else, f{j} = ''; end
    end
    fprintf(fid, '%s\n', strjoin(f, ','));
end
end

function s = numOrDash(v)
% A number, or an em dash when it could not be computed. Printing 'NaN' in a results table invites
% it being read as a value; a dash says the cell did not answer.
if isempty(v) || ~isscalar(v) || ~isfinite(v), s = '—'; else, s = sprintf('%.4g', v); end
end

function s = csvq(t)
% One CSV field, quoted — a condition named "WT, day 2" must not become two columns.
t = char(t);
if any(t == ',') || any(t == '"') || any(t == newline)
    s = ['"' strrep(t,'"','""') '"'];
else
    s = t;
end
end

function y = round4(x), if isfinite(x), y = round(x,4); else, y = x; end, end
function y = round2(x), if isfinite(x), y = round(x,2); else, y = x; end, end
function s = sci(x)
if ~isfinite(x), s = ''; elseif x==0, s = '0'; else, s = sprintf('%.2e', x); end
end

function v = colOr(M, c)
% column c of M (a matrix) as a column vector, or [] if absent
if ~isempty(M) && c <= size(M,2), v = M(:,c); else, v = []; end
end

function v = finiteCol(M, c)
v = colOr(M, c); v = v(isfinite(v));
end

function s = plural_(n), if n == 1, s = ''; else, s = 's'; end, end

function s = kfmt_(n)   % compact count for a narrow panel title: 73994 -> 74.0k
if n >= 1000, s = sprintf('%.1fk', n/1000); else, s = sprintf('%d', n); end
end

function v = trimCol(M, c, nStep)
% First nStep rows of column c — a per-STEP field ([nF-1 x nT]) has L-1 real rows for a track of
% length L; everything past that is padding.
v = colOr(M, c);
if isempty(v) || nStep < 1, v = []; return; end
v = v(1:min(nStep, numel(v)));
end

function v = maskCol(M, c, ok)
% Column c of a per-localization [nF x nT] field, restricted to this track's real localizations, so
% it lines up 1:1 with X/Y/F. [] when the field is absent (a build that predates the diffusion pass).
v = colOr(M, c);
if isempty(v), return; end
v = v(ok);
end

% fitTrackD was extracted to tool2_analyze/4_diffusion/spt_fit_msd.m (unit-testable) — the QC calls that now.

function occ = seg_occupancy(segPath)
% Whole-movie occupancy: fraction of frames each pixel is inside the organelle (fg = min nonzero
% label, the ilastik/seg convention). Returns [] on any read failure.
occ = [];
try
    info = imfinfo(segPath); nfr = numel(info);
    a1 = imread(segPath, 1); v = unique(a1(:)); nz = v(v > 0);
    fg = 1; if ~isempty(nz), fg = double(min(nz)); end
    ch = spt_seg_labels('get', segPath); if ~isempty(ch), fg = ch; end   % a chosen value wins
    step = max(1, ceil(nfr/1000));          % sample ~1000 frames — occupancy is a smooth per-pixel mean, so
    frames = 1:step:nfr;                     % striding a multi-thousand-frame stack barely changes it
    acc = zeros(size(a1));
    for t = frames, acc = acc + double(imread(segPath, t) == fg); end
    occ = acc / numel(frames);
catch
    occ = [];
end
end
