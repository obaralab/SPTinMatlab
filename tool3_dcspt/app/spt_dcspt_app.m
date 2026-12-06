function fig = spt_dcspt_app(projectDir)
%SPT_DCSPT_APP  The dcSPT tool: the two tracked colours of each cell, related to each other.
%
% IN PLAIN WORDS
%   After Tool 3 builds a project's TrackStruct, the project goes on to one of two tools: Contact
%   sites (run_contactsites), for one tracked colour against organelle masks, or this one
%   (run_twocolour), for two tracked colours of the same cells. Tool 1 tracks each colour on its own
%   and names its files <cell>__<colour>; the build keeps each colour as an element and gives each
%   its distance to the other. This window reads that build and runs dcSPT's pair analyses on it:
%   co-motion against its null, pair kinetics, the two-state pair model and pair events.
%
%   It has its own window, so it never has to fit inside spt_analyze_app (which MATLAB parses as
%   one unit, and which is near the limit of what it can parse).
%
% HOW TO CALL IT
%   run_twocolour                      the launcher: puts the toolkit on the path, then this
%   fig = spt_dcspt_app()          pick the project in the window
%   fig = spt_dcspt_app(project)   open on that Tool 1 project folder
%
% TABS
%   Experiment   the shared cell and condition table (spt_experiment_panel), the same in every tool
%   Pairs        spt_pairs_tab: one cell or all, run and drawn, written to analysis/pairs/
%   dcSPT files  spt_dcspt_files_tab: what a dcSPT project holds, whether this clock agrees with
%                dcSPT's timepoints, and dcSPT's two-colour TrackStruct written from the build
%
% A dcSPT PROJECT (written by the dcSPT toolkit) is an SPTinMatlab project with one cell per colour,
% <cell>_c1 and <cell>_c2. Build it in Tool 3 as it is, then open it here.
%
% WHICH BUILD
%   Opening a project reads its ACTIVE build (cs_active_trackstruct; Tool 3 sets it). The Build list
%   offers the project's other builds; choosing one reads it in this window only and does not change
%   the active build, because this tool only reads builds. ↻ reads the build again after Tool 3 has
%   rebuilt it.
%
% TEST HOOKS (fig.UserData; the window itself never reads them)
%   .setProject(d)       open project folder d
%   .loadTracks(path)    read that build file
%   .tracks()            the build in use ([] when none)
%   .buildName()         its file name
%   .pairs()             the Pairs tab's api (spt_pairs_tab)
%   .files()             the dcSPT files tab's api (spt_dcspt_files_tab)
%   .exptCtl()           the Experiment tab's controller
%
% EXAMPLE
%   fig = spt_dcspt_app('/data/261113_project');
%   api = fig.UserData.pairs(); api.refresh(); c = api.cells(); res = api.run(c{1});
if nargin < 1, projectDir = ''; end
projectDir = char(projectDir);

% ---- state ----------------------------------------------------------------------------------------
proj = '';            % the project folder in use
T = [];               % the build in use
tsName = '';          % its file name in analysis/
exptCtl = []; pairsApi = []; filesApi = [];
eProj = []; ddBuild = []; lblStatus = [];

% ---- window ---------------------------------------------------------------------------------------
fig = uifigure('Name', 'SPT dcSPT (two colours) — Tool 4 of 4', 'Position', [80 80 1320 880], 'Color', 'w');
fig.CloseRequestFcn = @(s, e) delete(fig);
% NESTED functions, not @() T: an anonymous handle captures the value when it is made.
fig.UserData = struct('setProject', @setProject, 'loadTracks', @loadTracks, 'tracks', @tracksNow, ...
    'buildName', @buildNameNow, 'pairs', @pairsNow, 'files', @filesNow, 'exptCtl', @exptNow);
gl = uigridlayout(fig, [3 1], 'RowHeight', {34, 22, '1x'}, 'Padding', [8 8 8 8], 'RowSpacing', 6);

% 7 columns, 7 widths, 7 children: uigridlayout wraps a child it has no column for onto a new row.
top = uigridlayout(gl, [1 7], 'ColumnWidth', {170, '1x', 60, 40, 220, 34, 60}, ...
    'Padding', [0 0 0 0], 'ColumnSpacing', 6);
uilabel(top, 'Text', 'SPT dcSPT — Tool 4 of 4', 'FontWeight', 'bold', 'FontColor', [0.25 0.25 0.3]);
eProj = uieditfield(top, 'text', 'Placeholder', 'Tool 1 project folder (tracks/, analysis/)', ...
    'ValueChangedFcn', @(s, e) onProjEdit());
uibutton(top, 'Text', 'Pick…', 'FontWeight', 'bold', 'ButtonPushedFcn', @(s, e) onPickProject());
uilabel(top, 'Text', 'Build', 'HorizontalAlignment', 'right');
ddBuild = uidropdown(top, 'Items', {'(no project)'}, 'ItemsData', {''}, 'Value', '', ...
    'Tooltip', ['The TrackStruct this window reads (analysis/<name>.mat). ● marks the active build, ' ...
    'which Tool 3 sets and which opening a project reads. Choosing another reads it here only: ' ...
    'this tool does not change the active build.'], ...
    'ValueChangedFcn', @(s, e) onPickBuild(), 'DropDownOpeningFcn', @(s, e) refreshBuildList());
uibutton(top, 'Text', '↻', 'Tooltip', 'Read the build again (after Tool 3 has rebuilt it).', ...
    'ButtonPushedFcn', @(s, e) loadTracks(buildPath()));
uibutton(top, 'Text', '❓ Help', 'Tooltip', 'Open the SPTinMatlab pipeline help guide in your browser.', ...
    'ButtonPushedFcn', @(s, e) onHelp());
lblStatus = uilabel(gl, 'Text', ['Pick a Tool 1 project whose cells were tracked in two colours ' ...
    '(<cell>__ch1, <cell>__ch2) and built in Tool 3.'], 'FontColor', [0.2 0.4 0.5]);

tg = uitabgroup(gl); tg.Layout.Row = 3;
tExpt  = uitab(tg, 'Title', '1 · Experiment');
tPairs = uitab(tg, 'Title', '2 · Pairs');
tFiles = uitab(tg, 'Title', '3 · dcSPT files');
exptCtl = spt_experiment_panel(tExpt, struct('tool', 'dcspt'));
pairsApi = spt_pairs_tab(tPairs, struct('tracks', @tracksLive, 'projectDir', @projNow, 'anaDir', @anaDir));
filesApi = spt_dcspt_files_tab(tFiles, struct('tracks', @tracksNow, 'projectDir', @projNow));
try, spt_ui_white(fig); catch, end

if ~isempty(projectDir), eProj.Value = projectDir; setProject(projectDir); end

% ======================= nested functions =======================
    function onPickProject()
        start = pwd; if ~isempty(proj) && isfolder(proj), start = proj; end
        d = uigetdir(start, 'Pick the Tool 1 project folder (contains tracks/ and analysis/)');
        if isequal(d, 0), return; end
        eProj.Value = d; setProject(d);
    end

    function onProjEdit()
        d = strtrim(eProj.Value);
        if ~isempty(d) && isfolder(d), setProject(d); end
    end

    function setProject(d)
        d = char(d);
        if ~isfolder(d), say(sprintf('No such folder: %s', d)); return; end
        proj = d; T = []; tsName = '';
        if isgraphics(eProj) && ~strcmp(eProj.Value, d), eProj.Value = d; end
        % The manifest lives with the project, so every tool that opens this folder sees the same
        % cells and conditions; the project root is added, as Tools 1 and 3 add it.
        try, exptCtl.setAutoPath(d); catch, end
        try, exptCtl.addFolder(d); catch, end
        try, pairsApi.clear(); catch, end
        a = fullfile(d, 'analysis');
        tsName = '';
        try, [~, tsName] = cs_active_trackstruct(a); catch, end
        refreshBuildList();
        if isempty(tsName)
            say('This project has no build yet: build it in Tool 3 (run_analysis) first.');
            try, filesApi.refresh(); catch, end      % what the folder holds, built or not
            return
        end
        loadTracks(fullfile(a, tsName));
    end

    function onPickBuild()
        if isempty(proj) || isempty(ddBuild.Value), return; end
        loadTracks(fullfile(proj, 'analysis', ddBuild.Value));
    end

    function loadTracks(p)
        % Read one build file. Its folder becomes the project when none is set (a test, or a build
        % opened from elsewhere), so the registration record and analysis/pairs/ are found beside it.
        p = char(p);
        if isempty(p) || ~isfile(p), say('No build to read.'); return; end
        try
            L = load(p, 'Tracks');
        catch ME
            say(sprintf('Could not read %s: %s', p, ME.message)); return
        end
        if ~isfield(L, 'Tracks') || isempty(L.Tracks), say(sprintf('%s holds no Tracks.', p)); return; end
        [a, nm, ext] = fileparts(p);
        if isempty(proj), proj = fileparts(a); if isgraphics(eProj), eProj.Value = proj; end, end
        T = L.Tracks; tsName = [nm ext];
        refreshBuildList();
        try, pairsApi.refresh(); catch, end
        try, filesApi.refresh(); catch, end
        cells = {}; try, cells = spt_pair_cells(T); catch, end
        if isempty(cells)
            say(sprintf(['%s: %d element(s), and no cell has two colours in it. A two-colour cell is ' ...
                'two elements named <cell>__<colour>, one per colour.'], tsName, numel(T)));
        else
            say(sprintf('%s: %d element(s), %d two-colour cell(s). Pick one on the Pairs tab.', ...
                tsName, numel(T), numel(cells)));
        end
    end

    function refreshBuildList()
        if ~isgraphics(ddBuild), return; end
        a = ''; if ~isempty(proj), a = fullfile(proj, 'analysis'); end
        names = listBuilds(a);
        if ~isempty(tsName) && ~any(strcmp(names, tsName)) && isfile(fullfile(a, tsName))
            names = [{tsName}, names];          % a subset read on purpose still shows what is in use
        end
        if isempty(names)
            ddBuild.Items = {'(no build yet)'}; ddBuild.ItemsData = {''}; ddBuild.Value = ''; return
        end
        act = ''; try, [~, act] = cs_active_trackstruct(a); catch, end
        lbl = names;
        for k = 1:numel(names), if strcmp(names{k}, act), lbl{k} = [names{k} '  ●']; end, end
        ddBuild.Items = lbl; ddBuild.ItemsData = names;
        if any(strcmp(names, tsName)), ddBuild.Value = tsName; else, ddBuild.Value = names{1}; end
    end

    function p = buildPath()
        p = ''; if ~isempty(proj) && ~isempty(tsName), p = fullfile(proj, 'analysis', tsName); end
    end

    function onHelp()
        d = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'docs', 'help.html');
        if ~isfile(d), return; end
        try, web(d, '-browser'); catch, try, web(d); catch, end, end
    end

    function say(s), if isgraphics(lblStatus), lblStatus.Text = s; end, end

    % ---- what the Pairs tab reads (spt_pairs_tab's ctx) ---------------------------------------------
    function v = tracksLive()
        if isempty(T) && ~isempty(proj)
            p = buildPath();
            if isempty(p)
                try, [p, nm] = cs_active_trackstruct(fullfile(proj, 'analysis')); tsName = nm; catch, p = ''; end
            end
            if ~isempty(p) && isfile(p)
                try, L = load(p, 'Tracks'); T = L.Tracks; catch, end
            end
        end
        v = T;
    end
    function v = projNow(), v = proj; end
    function a = anaDir()
        a = '';
        if isempty(proj), return; end
        a = fullfile(proj, 'analysis');
        if ~isfolder(a), mkdir(a); end
    end

    % ---- test hooks ------------------------------------------------------------------------------------
    function v = tracksNow(), v = T; end
    function v = buildNameNow(), v = tsName; end
    function v = pairsNow(), v = pairsApi; end
    function v = filesNow(), v = filesApi; end
    function v = exptNow(), v = exptCtl; end
end

% =================================================================================================
function names = listBuilds(a)
% Every .mat in analysis/ that holds a 'Tracks' variable: the project's builds, as Tool 3 lists them.
% examples_*.mat is a subset the Engagement tab writes, not a build, so it is left out.
names = {};
if isempty(a) || ~isfolder(a), return; end
skip = {'cs_calib.mat', 'CSW_final.mat', 'cs_window_dwell.mat', 'cs_footprints.mat', ...
    'experiment_details.mat', 'experiment_manifest.mat'};
d = dir(fullfile(a, '*.mat'));
for k = 1:numel(d)
    if any(strcmpi(d(k).name, skip)) || strncmpi(d(k).name, 'examples_', 9), continue; end
    try
        w = whos('-file', fullfile(a, d(k).name));
        if any(strcmp({w.name}, 'Tracks')), names{end + 1} = d(k).name; end %#ok<AGROW>
    catch
    end
end
end
