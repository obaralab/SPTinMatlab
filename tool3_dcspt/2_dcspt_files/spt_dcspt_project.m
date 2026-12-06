function out = spt_dcspt_project(mode, projectDir, Tracks)
%SPT_DCSPT_PROJECT  A dcSPT project, opened here: what it holds, and whether this clock is its clock.
%
% IN PLAIN WORDS
%   The dcSPT toolkit writes its projects in SPTinMatlab's own layout, one cell per colour, so Tools
%   2 and 3 curate and build them as they are (dcSPT's dc_sptin documents the files):
%
%     <project>/tracks/<cell>_<colour>_spots_filtered.csv    SPTinMatlab's columns, then dcSPT's
%     <project>/tracks/<cell>_<colour>_tracks_filtered.xml   BACKGROUND CELL_TRACK_ID TIMEPOINT PAGE
%     <project>/tracks/<cell>_<colour>_settings.txt          ... dcspt.cell = <cell>, dcspt.colour
%     <project>/spt/<cell>_<colour>.tif                      a link to that colour's movie
%     <project>/experiment_dc.mat                            dcSPT's manifest
%
%   The names have ONE underscore before the colour (spt_pair_cells reads them), and the XML root
%   carries the colour and its pages (channel, frameStride, frameOffset), which the build keeps as
%   each colour's time base. This says what a project folder holds, and checks the one thing that
%   could silently differ: this pipeline works out each frame's acquisition timepoint from those
%   pages (spt_pair_clock), while dcSPT read it from the microscope's own slice labels and wrote it
%   in TIMEPOINT. The two must agree, up to one offset shared by both colours, for "the other colour
%   at the same moment" to mean the same thing in both toolkits. Where they do not (dcSPT writes one
%   frame interval for both colours, which the page rule needs per colour when one is subsampled),
%   this says so, cell by cell, instead of pairing the wrong frames.
%
% HOW TO CALL IT
%   P = spt_dcspt_project('read', projectDir)
%   Q = spt_dcspt_project('clock', projectDir, Tracks)   Tracks: the project's build
%
% OUTPUT P (read)
%   .isDcspt     true when the folder was written by dcSPT (experiment_dc.mat, or a settings file
%                with dcspt.cell)
%   .colours     one row per colour file: .base (<cell>_<colour>) .cell .key .settings .tracksDir
%                .filtered .curated (the files exist) .stack (dcSPT's note of the movie)
%   .cells       the cells, and .keys{i} each one's colours
%   .registered  per cell: channel_registration.json records how its colours were registered
%                (the project's default, or the cell's own)
%   .build       the active build's file name in analysis/ ('' when none)
%   .text        one paragraph
%
% OUTPUT Q (clock), one element per two-colour cell of the build
%   .cell .keys
%   .checked     how many tracked localizations had a TIMEPOINT to compare (0: not a dcSPT file)
%   .ok          true when TIMEPOINT - tp is one number for every localization of both colours;
%                false when not; NaN when nothing could be checked
%   .offset      that number (dcSPT's TIMEPOINT is 1-based where tp is 0-based, so usually 1)
%   .nBad        how many localizations disagree with the most common offset
%   .text        one sentence
%
% EXAMPLE
%   P = spt_dcspt_project('read', proj); disp(P.text)
%   L = load(fullfile(proj, 'analysis', P.build)); Q = spt_dcspt_project('clock', proj, L.Tracks);
%   {Q.text}'
switch lower(char(mode))
    case 'read',  out = read_(char(projectDir));
    case 'clock', out = clock_(char(projectDir), Tracks);
    otherwise, error('spt_dcspt_project:mode', 'Unknown mode "%s".', mode);
end
end

% =================================================================================================
function P = read_(proj)
P = struct('isDcspt', false, 'colours', struct('base', {}, 'cell', {}, 'key', {}, 'settings', {}, ...
    'tracksDir', {}, 'filtered', {}, 'curated', {}, 'stack', {}), 'cells', {{}}, 'keys', {{}}, ...
    'registered', false(1, 0), 'build', '', 'text', '');
if isempty(proj) || ~isfolder(proj), P.text = 'No such folder.'; return; end
manifest = isfile(fullfile(proj, 'experiment_dc.mat'));
% tracks/, or an older dcSPT project's curate/tracks/ (dc_sptin 'dir')
for td = {fullfile(proj, 'tracks'), fullfile(proj, 'curate', 'tracks')}
    d = dir(fullfile(td{1}, '*_settings.txt'));
    for i = 1:numel(d)
        kv = settings_(fullfile(td{1}, d(i).name));
        if ~isfield(kv, 'dcspt_cell') || ~isfield(kv, 'dcspt_colour'), continue; end
        base = d(i).name(1:end - numel('_settings.txt'));
        if any(strcmp({P.colours.base}, base)), continue; end          % tracks/ wins over curate/
        c = struct('base', base, 'cell', kv.dcspt_cell, 'key', lower(kv.dcspt_colour), ...
            'settings', fullfile(td{1}, d(i).name), 'tracksDir', td{1}, ...
            'filtered', isfile(fullfile(td{1}, [base '_spots_filtered.csv'])), ...
            'curated', isfile(fullfile(td{1}, [base '_spots_curated.csv'])), 'stack', '');
        if isfield(kv, 'dcspt_stack'), c.stack = kv.dcspt_stack; end
        P.colours(end + 1) = c;
    end
end
P.isDcspt = manifest || ~isempty(P.colours);
if ~isempty(P.colours)
    P.cells = unique({P.colours.cell}, 'stable');
    P.keys = cellfun(@(c) sort({P.colours(strcmp({P.colours.cell}, c)).key}), P.cells, 'uni', 0);
end
P.registered = false(1, numel(P.cells));
try
    R = spt_channel_registration('load', proj);
    P.registered = cellfun(@(c) ~isempty(spt_channel_registration('get', R, c)), P.cells);
catch
end
try, [~, P.build] = cs_active_trackstruct(fullfile(proj, 'analysis')); catch, end

% ---- the paragraph ------------------------------------------------------------------------------------
if ~P.isDcspt
    P.text = 'Not a dcSPT project: no dcSPT settings files in tracks/ and no experiment_dc.mat.';
    return
end
n2 = sum(cellfun(@numel, P.keys) >= 2);
ks = unique([P.keys{:}]);
s = sprintf('A dcSPT project: %d cell(s), %d of them in two colours (%s), named <cell>_<colour>.', ...
    numel(P.cells), n2, strjoin(ks, ', '));
nc = nnz([P.colours.curated]);
s = sprintf('%s %d of %d colour files curated.', s, nc, numel(P.colours));
if isempty(P.colours) && manifest
    s = 'A dcSPT project (experiment_dc.mat), but nothing has been tracked in it yet: track it in dcSPT.';
end
if isempty(P.build)
    s = sprintf('%s No build yet: build it in Tool 3 (run_analysis), which pairs each cell''s colours.', s);
else
    s = sprintf('%s Build: %s.', s, P.build);
end
if ~isempty(P.cells) && all(P.registered)
    s = sprintf('%s A registration is recorded for every cell (channel_registration.json).', s);
elseif any(P.registered)
    s = sprintf(['%s A registration is recorded for %d of %d cells; for the others, record one ' ...
        'with spt_channel_registration or tick "assume registered".'], s, nnz(P.registered), numel(P.cells));
else
    s = sprintf(['%s No registration is recorded: dcSPT does none, so the colours are as tracked. ' ...
        'Record one with spt_channel_registration, or tick "assume registered".'], s);
end
P.text = s;
end

% =================================================================================================
function Q = clock_(proj, Tracks)
Q = struct('cell', {}, 'keys', {}, 'checked', {}, 'ok', {}, 'offset', {}, 'nBad', {}, 'text', {});
if isempty(Tracks), return; end
[cells, cellOf, keyOf] = spt_pair_cells(Tracks);
for c = 1:numel(cells)
    ks = find(strcmp(cellOf, cells{c}));
    [~, o] = sort(keyOf(ks)); ks = ks(o(1:min(2, end)));
    q = struct('cell', cells{c}, 'keys', {keyOf(ks)}, 'checked', 0, 'ok', NaN, 'offset', NaN, 'nBad', 0, 'text', '');
    try
        TB = {tb_(Tracks(ks(1))), tb_(Tracks(ks(2)))};
        C = spt_pair_clock(TB{1}, TB{2});
        if ~C.ok
            q.text = sprintf('%s: the colours share no clock here (%s).', cells{c}, C.why); Q(end + 1) = q; continue %#ok<AGROW>
        end
        dif = [];
        for i = 1:2
            f = csv_(proj, char(Tracks(ks(i)).file));
            if isempty(f), continue; end
            S = readtable(f, 'TextType', 'string');
            if ~all(ismember({'FRAME', 'TIMEPOINT', 'TRACK_ID'}, S.Properties.VariableNames)), continue; end
            on = isfinite(double(S.TRACK_ID)) & isfinite(double(S.FRAME)) & isfinite(double(S.TIMEPOINT));
            tp = spt_pair_clock('tp', C, i, double(S.FRAME(on)));
            dif = [dif; double(S.TIMEPOINT(on)) - tp]; %#ok<AGROW>
        end
        q.checked = numel(dif);
        if isempty(dif)
            q.text = sprintf('%s: no TIMEPOINT column to check against (not written by dcSPT).', cells{c});
        else
            q.offset = mode(dif); q.nBad = nnz(dif ~= q.offset); q.ok = q.nBad == 0;
            if q.ok
                q.text = sprintf(['%s: this clock agrees with dcSPT''s timepoints at all %d tracked ' ...
                    'localizations of %s and %s (TIMEPOINT = tp + %d).'], cells{c}, q.checked, ...
                    q.keys{1}, q.keys{2}, q.offset);
            else
                q.text = sprintf(['%s: this clock DISAGREES with dcSPT''s timepoints at %d of %d tracked ' ...
                    'localizations. %s. Pair results for this cell would pair the wrong frames; check ' ...
                    'each colour''s frameInterval, frameStride and frameOffset in its tracks XML.'], ...
                    cells{c}, q.nBad, q.checked, C.text);
            end
        end
    catch ME
        q.text = sprintf('%s: could not be checked (%s).', cells{c}, ME.message);
    end
    Q(end + 1) = q; %#ok<AGROW>
end
end

% =================================================================================================
function f = csv_(proj, base)
% the spots file the build was made from: curated where there is one, as the build prefers
f = '';
for td = {fullfile(proj, 'tracks'), fullfile(proj, 'curate', 'tracks')}
    for v = {'_spots_curated.csv', '_spots_filtered.csv', '_spots.csv'}
        p = fullfile(td{1}, [base v{1}]);
        if isfile(p), f = p; return; end
    end
end
end

function kv = settings_(f)
% key = value lines; keys with dots become underscores (dcspt.cell -> dcspt_cell); a trailing
% "(note)" after the value is dropped
kv = struct();
try, L = splitlines(fileread(f)); catch, return; end
for i = 1:numel(L)
    s = strtrim(L{i});
    if isempty(s) || s(1) == '#', continue; end
    e = strfind(s, '=');
    if isempty(e), continue; end
    k = matlab.lang.makeValidName(strrep(strtrim(s(1:e(1) - 1)), '.', '_'));
    v = strtrim(s(e(1) + 1:end));
    kv.(k) = v;
end
end

function TB = tb_(T)
TB = spt_time_base('from', T.timeBase);
TB.channel = lower(TB.channel);
if ~isfinite(TB.dt_s) && isfield(T, 'frameInterval') && isfinite(T.frameInterval) && T.frameInterval > 0 ...
        && T.frameInterval ~= 1
    TB.dt_s = T.frameInterval;
end
end
