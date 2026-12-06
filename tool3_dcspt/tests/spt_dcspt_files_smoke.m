function spt_dcspt_files_smoke()
%SPT_DCSPT_FILES_SMOKE  A dcSPT project opens here, and dcSPT's two-colour TrackStruct is written (stage E).
%
% WHAT IS ASSERTED
%   1. A dcSPT PROJECT BUILDS AS IT IS. A project in dcSPT's layout (tracks/<cell>_<colour>_* with ONE
%      underscore, dcSPT's four extra columns, the XML root saying channel, frameStride, frameOffset
%      and t0="0") builds with TrackImporter_direct, and spt_pair_cells pairs <cell>_c1 with
%      <cell>_c2, a cell name with an underscore of its own included; a lone colour is no pair.
%   2. THE PROJECT IS READ: spt_dcspt_project('read') says it is dcSPT's, lists each cell with its
%      colours, and says when no registration is recorded.
%   3. THE CLOCK: spt_dcspt_project('clock') finds this pipeline's timepoint and dcSPT's TIMEPOINT one
%      apart at every tracked localization (TIMEPOINT is 1-based); a cell whose TIMEPOINTs were
%      shifted is reported as disagreeing, at exactly the shifted localizations.
%   4. THE TRACKSTRUCT. With no registration recorded a cell is left out, and info says why. With
%      "assume registered": one element per two-colour cell, colour 1's tracks first, isCh2 marking
%      colour 2's; at every spot the frame column is TIMEPOINT - 1 and x, y, intensity are the CSV's;
%      the MSD is the build's (stride 2: one timepoint is one frame of each colour); allSpots holds
%      every detection of both colours. With a translation recorded, colour 2 is moved by it and
%      colour 1 is not. 'write' saves analysis/dual/TrackStruct_dual.mat, outside analysis/ proper.
%   5. dcSPT's OWN dc_trackstruct, from the same files, gives the same tracks, frames, positions and
%      MSD (run when the dcSPT toolkit is found beside this repository, or at DCSPT_ROOT).
%   6. THE WINDOW: the dcSPT tool's "dcSPT files" tab reads the project, refuses to write while a
%      cell's clock disagrees, and writes the file once it agrees.
%
% Synthetic; writes only under tempdir (and adds dcSPT to the path only for section 5).

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root);
spt_setup();
set(0, 'DefaultFigureVisible', 'off'); c0 = onCleanup(@() set(0, 'DefaultFigureVisible', 'on'));

proj = fullfile(tempdir, sprintf('spt_dcfiles_%d', feature('getpid')));
if isfolder(proj), rmdir(proj, 's'); end
td = fullfile(proj, 'tracks'); mkdir(td); mkdir(fullfile(proj, 'analysis'));
cleanup = onCleanup(@() rmdir(proj, 's'));
px = 0.1; dt = 0.02; nF = 12;

% Interleaved stack, stride 2: colour c1 on pages 1,3,5..., c2 on pages 2,4,6...; TIMEPOINT = frame + 1
% for both. Tracks as {[frame, X_um, Y_um]}; X_um already in SPTinMatlab's origin, as dc_sptin writes it.
f = (0:9)';
Q1 = {[f, 2 + 0.01 * f, 2 + 0 * f], [(2:6)', 5 + 0 * (2:6)', 5 + 0.02 * (2:6)']};
Q2 = {[(1:8)', 2.15 + 0.01 * (1:8)', 2 + 0 * (1:8)'], [(0:3)', 7 + 0 * (0:3)', 7 + 0.03 * (0:3)']};
A1 = {[(0:5)', 3 + 0.02 * (0:5)', 3 + 0 * (0:5)']};
A2 = {[(0:5)', 3.1 + 0.02 * (0:5)', 3 + 0 * (0:5)']};
writeDc(td, 'cellQ', 'c1', 0, nF, Q1, [11, 9, 9], px, dt, []);
writeDc(td, 'cellQ', 'c2', 1, nF, Q2, [4, 1, 1; 10, 8, 8], px, dt, []);
writeDc(td, 'A_2', 'c1', 0, nF, A1, zeros(0, 3), px, dt, []);
writeDc(td, 'A_2', 'c2', 1, nF, A2, zeros(0, 3), px, dt, []);
writeDc(td, 'cellR', 'c1', 0, nF, A1, zeros(0, 3), px, dt, []);
save(fullfile(proj, 'experiment_dc.mat'), 'nF');                   % dcSPT's manifest: its presence

%% (1) the build ---------------------------------------------------------------------------------------
Tracks = TrackImporter_direct(td, 'Pattern', '*_tracks_filtered.xml', 'Save', false, 'Verbose', false, ...
    'Parallel', false, 'TimeUnit', 'frame');
files = {Tracks.file};
assert(isempty(setxor(files, {'A_2_c1', 'A_2_c2', 'cellQ_c1', 'cellQ_c2', 'cellR_c1'})), ...
    '(1) one element per colour file (got %s)', strjoin(files, ', '));
[cells, cellOf, keyOf] = spt_pair_cells(Tracks);
kq1 = find(strcmp(files, 'cellQ_c1')); kq2 = find(strcmp(files, 'cellQ_c2'));
assert(isempty(setxor(cells, {'cellQ', 'A_2'})) && strcmp(cellOf{kq2}, 'cellQ') && strcmp(keyOf{kq2}, 'c2'), ...
    '(1) <cell>_c1 and <cell>_c2 pair, A_2 included, and cellR (one colour) does not (got %s)', strjoin(cells, ', '));
[cn, sep] = spt_pair_cells('split', 'A_2_c1', 'c1');
assert(strcmp(cn, 'A_2') && strcmp(sep, '_'), '(1) A_2_c1 is cell A_2, colour c1');
assert(abs(Tracks(kq1).calib.pixSizeUm - px) < 1e-12, '(1) the pixel size from dcSPT''s settings file');
save(fullfile(proj, 'analysis', 'TrackStruct.mat'), 'Tracks', '-v7.3');
fprintf('(1) a dcSPT project builds as it is: %d colour files, cells %s paired\n', numel(Tracks), strjoin(sort(cells), ' and '));

%% (2) the project, read ---------------------------------------------------------------------------------
P = spt_dcspt_project('read', proj);
assert(P.isDcspt && isempty(setxor(P.cells, {'cellQ', 'A_2', 'cellR'})) && numel(P.colours) == 5, ...
    '(2) a dcSPT project of three cells and five colour files');
iq = strcmp(P.cells, 'cellQ'); ir = strcmp(P.cells, 'cellR');
assert(isequal(P.keys{iq}, {'c1', 'c2'}) && isequal(P.keys{ir}, {'c1'}) && all([P.colours.filtered]) ...
    && ~any([P.colours.curated]), '(2) each cell''s colours, filtered and not curated');
assert(~any(P.registered) && contains(P.text, 'No registration is recorded') && contains(P.text, 'TrackStruct.mat') ...
    && contains(P.text, '2 of them in two colours'), '(2) the paragraph says what is there (%s)', P.text);
P1 = spt_dcspt_project('read', fullfile(proj, 'analysis'));
assert(~P1.isDcspt && contains(P1.text, 'Not a dcSPT project'), '(2) a folder without its files is not one');
fprintf('(2) read: %s\n', P.text);

%% (3) the clock -------------------------------------------------------------------------------------------
Q = spt_dcspt_project('clock', proj, Tracks);
assert(numel(Q) == 2 && all([Q.ok] == true) && all([Q.offset] == 1) && all([Q.nBad] == 0), ...
    '(3) the clock agrees with dcSPT''s TIMEPOINT, one apart, for both cells');
qq = Q(strcmp({Q.cell}, 'cellQ'));
nTracked = sum(cellfun(@(c) size(c, 1), [Q1, Q2]));
assert(qq.checked == nTracked && contains(qq.text, 'agrees') && isequal(qq.keys, {'c1', 'c2'}), ...
    '(3) every tracked localization of cellQ checked (%d of %d)', qq.checked, nTracked);
writeDc(td, 'A_2', 'c2', 1, nF, A2, zeros(0, 3), px, dt, [3 5]);  % frames 3..5 of A_2's c2: TIMEPOINT + 1
Q = spt_dcspt_project('clock', proj, Tracks);
qa = Q(strcmp({Q.cell}, 'A_2')); qq = Q(strcmp({Q.cell}, 'cellQ'));
assert(isequal(qa.ok, false) && qa.nBad == 3 && qa.offset == 1 && contains(qa.text, 'DISAGREES') && qq.ok, ...
    '(3) the shifted cell disagrees at exactly its 3 shifted localizations, and the other still agrees');
writeDc(td, 'A_2', 'c2', 1, nF, A2, zeros(0, 3), px, dt, []);
fprintf('(3) clock: TIMEPOINT = tp + 1 at all %d tracked localizations of cellQ; a shift is caught\n', nTracked);

%% (4) the TrackStruct ---------------------------------------------------------------------------------------
[T0, i0] = spt_dcspt_trackstruct(Tracks, proj);
assert(isempty(T0) && numel(i0.skipped) == 2 && contains(i0.skipped(1).why, 'No registration is recorded') ...
    && contains(i0.text, '0 of 2'), '(4) without a registration nothing is written, and info says why');
[T, info] = spt_dcspt_trackstruct(Tracks, proj, struct('assumeRegistered', true));
assert(numel(T) == 2 && isempty(info.skipped) && isempty(setxor({T.file}, {'cellQ', 'A_2'})), ...
    '(4) assumed registered: one element per two-colour cell');
Tq = T(strcmp({T.file}, 'cellQ'));
want = {'file', 'lengths', 'matrix', 'center', 'rawSteps', 'steps', 'MSDdata', 'MSD', 'MSDerror', 'MSDstdev', ...
    'CSD', 'CSDnorm', 'rawVector', 'vector', 'intens', 'allSpots', 'dist', 'trackIDs', 'frameInterval', 'calib', ...
    'cellTrackIDs', 'channel', 'isCh2', 'channelKeys'};
assert(isequal(fieldnames(Tq)', want), '(4) dcSPT''s fields in dcSPT''s order');
assert(isequal(Tq.isCh2, [false false true true]) && isequal(Tq.channel, [1 1 2 2]) ...
    && isequal(Tq.channelKeys, {'c1', 'c2'}) && abs(Tq.frameInterval - dt) < 1e-12, ...
    '(4) colour 1''s tracks first, isCh2 marking colour 2''s, dt per timepoint');
S = {readtable(fullfile(td, 'cellQ_c1_spots_filtered.csv')), readtable(fullfile(td, 'cellQ_c2_spots_filtered.csv'))};
checkSpots(Tq, S, [0 0], '(4)');
Bq = {Tracks(kq1), Tracks(kq2)};
for j = 1:numel(Tq.lengths)
    B = Bq{Tq.channel(j)};
    b = find(B.trackIDs == Tq.trackIDs(j));
    A = B.MSD(:, b); M = Tq.MSD(1:numel(A), j);
    assert(isequal(isnan(A), isnan(M)) && max(abs(A - M), [], 'omitnan') < 1e-12 && all(isnan(Tq.MSD(numel(A) + 1:end, j))), ...
        '(4) track %d: the MSD is the build''s', j);
end
nDet = height(S{1}) + height(S{2});
assert(numel(Tq.allSpots.FRAME) == nDet && nnz(Tq.allSpots.CH2) == height(S{2}) ...
    && isequal(sort(Tq.allSpots.FRAME), sort([S{1}.TIMEPOINT; S{2}.TIMEPOINT] - 1)), ...
    '(4) allSpots: every detection of both colours, tracked or not, on the shared timepoint');
fprintf('(4) assumed registered: cellQ %d + %d tracks, frames TIMEPOINT - 1, x, y, intensity and MSD as built\n', ...
    nnz(~Tq.isCh2), nnz(Tq.isCh2));

%% (5) dcSPT's own dc_trackstruct, from the same files -------------------------------------------------------
dc = findDcspt(root);
if isempty(dc)
    fprintf('(5) the dcSPT toolkit is not beside this repository (nor at DCSPT_ROOT): not compared\n');
else
    pp = path; restorePath = onCleanup(@() path(pp));
    addpath(fullfile(dc, 'core'), fullfile(dc, 'drivers'));
    C = dc_channels('manual', struct('key', {'c1', 'c2'}, 'pages', {(1:2:2 * nF - 1)', (2:2:2 * nF)'}, ...
        'tp', {(1:nF)', (1:nF)'}));
    Ddc = dc_sptin('import', proj, 'cellQ', C, px);
    Tdc = dc_trackstruct(Ddc, struct('file', 'cellQ', 'pxUm', px, 'dtS', dt));
    clear restorePath
    assert(isequal(fieldnames(Tdc), fieldnames(Tq)), '(5) the same fields in the same order as dcSPT''s');
    assert(numel(Tdc.lengths) == numel(Tq.lengths) && nnz(Tdc.isCh2) == nnz(Tq.isCh2), ...
        '(5) dcSPT finds the same number of tracks of each colour');
    for j = 1:numel(Tdc.lengths)
        o = find(Tq.isCh2 == Tdc.isCh2(j) & Tq.matrix(1, :, 1) == Tdc.matrix(1, j, 1) ...
            & abs(Tq.matrix(1, :, 2) - Tdc.matrix(1, j, 2)) < 1e-6);
        assert(isscalar(o), '(5) dcSPT''s track %d is one of ours', j);
        n = Tdc.lengths(j);
        assert(Tq.lengths(o) == n && isequal(Tq.matrix(1:n, o, 1), Tdc.matrix(1:n, j, 1)) ...
            && max(max(abs(Tq.matrix(1:n, o, 2:3) - Tdc.matrix(1:n, j, 2:3)))) < 1e-6, ...
            '(5) track %d: the same timepoints and positions in both toolkits', j);
        A = Tdc.MSD(:, j); M = Tq.MSD(1:numel(A), o);
        assert(isequal(isnan(A), isnan(M)) && max(abs(A - M), [], 'omitnan') < 1e-9, '(5) track %d: the same MSD', j);
    end
    fprintf('(5) dcSPT''s dc_trackstruct from the same files: the same %d tracks, timepoints, positions and MSD\n', ...
        numel(Tdc.lengths));
end

%% (4, continued) a registration recorded ---------------------------------------------------------------------
rec = spt_channel_registration('translation', -0.1, 0.02); rec.moving = 'c2'; rec.reference = 'c1';
spt_channel_registration('save', proj, spt_channel_registration('set', spt_channel_registration('empty'), rec));
[T2, info2] = spt_dcspt_trackstruct(Tracks, proj);
assert(numel(T2) == 2 && isempty(info2.skipped), '(4) with a registration recorded, both cells');
Tq2 = T2(strcmp({T2.file}, 'cellQ'));
checkSpots(Tq2, S, [-0.1 0.02], '(4, registered)');
x2 = Tq.allSpots.X(Tq.allSpots.CH2); x2r = Tq2.allSpots.X(Tq2.allSpots.CH2);
assert(max(abs(x2r - (x2 - 0.1))) < 1e-9 && isequal(Tq2.allSpots.X(~Tq2.allSpots.CH2), Tq.allSpots.X(~Tq.allSpots.CH2)), ...
    '(4) allSpots: colour 2 moved by the translation, colour 1 not');
fw = spt_dcspt_trackstruct('write', proj, T2, info2);
L = load(fw);
assert(strcmp(fw, fullfile(proj, 'analysis', 'dual', 'TrackStruct_dual.mat')) && numel(L.Tracks) == 2 ...
    && isequal(sort(L.about.cells), {'A_2', 'cellQ'}) && isstruct(L.about.skipped) && isempty(L.about.skipped), ...
    '(4) written to analysis/dual/TrackStruct_dual.mat with what made it');
assert(isempty(dir(fullfile(proj, 'analysis', '*dual*.mat'))), '(4) and nothing beside the builds in analysis/');
fprintf('(4) registered: colour 2 moved by (-0.1, 0.02) um, colour 1 not; written to analysis/dual/\n');

%% (6) the window -------------------------------------------------------------------------------------------
delete(fw);
writeDc(td, 'A_2', 'c2', 1, nF, A2, zeros(0, 3), px, dt, [3 5]);
fig = spt_dcspt_app(proj); fig.Visible = 'off'; closeX = onCleanup(@() delete(fig)); drawnow;
api = fig.UserData.files();
api.refresh();
Pw = api.project(); Qw = api.clock();
assert(Pw.isDcspt && all(Pw.registered) && numel(Qw) == 2 && contains(api.text(), 'A dcSPT project') ...
    && contains(api.text(), 'DISAGREES'), '(6) the tab reads the project and its clock (%s)', api.text());
out = api.write();
assert(isempty(out) && ~isfile(fw), '(6) a cell whose clock disagrees: nothing is written');
writeDc(td, 'A_2', 'c2', 1, nF, A2, zeros(0, 3), px, dt, []);
api.refresh();
Qw = api.clock();
assert(all([Qw.ok] == true), '(6) the clock agrees again');
out = api.write();
assert(strcmp(out, fw) && isfile(fw) && contains(api.text(), 'Last written'), '(6) and then the file is written');
clear closeX
fprintf('(6) the dcSPT files tab: project read, a disagreeing clock refused, then written\n');
fprintf('SPT-DCSPT-FILES SMOKE PASSED.\n');
end

% =================================================================================================
function checkSpots(Tq, S, d, tag)
% every column of Tq against its colour's spots CSV: TIMEPOINT - 1, X_um, Y_um (colour 2 moved by d),
% MEAN_INTENSITY, and NaN past the track's end
for j = 1:numel(Tq.lengths)
    c = Tq.channel(j);
    R = S{c}(S{c}.TRACK_ID == Tq.trackIDs(j), :);
    R = sortrows(R, 'FRAME');
    n = height(R);
    dx = 0; dy = 0; if c == 2, dx = d(1); dy = d(2); end
    assert(Tq.lengths(j) == n && isequal(Tq.matrix(1:n, j, 1), R.TIMEPOINT - 1) ...
        && all(isnan(reshape(Tq.matrix(n + 1:end, j, :), [], 1))), ...
        '%s track %d (colour %d, TRACK_ID %d): the frame column is TIMEPOINT - 1', tag, j, c, Tq.trackIDs(j));
    assert(max(abs(Tq.matrix(1:n, j, 2) - (R.X_um + dx))) < 1e-9 && max(abs(Tq.matrix(1:n, j, 3) - (R.Y_um + dy))) < 1e-9, ...
        '%s track %d: x, y the CSV''s', tag, j);
    assert(max(abs(Tq.intens(1:n, j, 1) - R.MEAN_INTENSITY)) < 1e-9, '%s track %d: the intensity the CSV''s', tag, j);
end
end

function writeDc(td, cellName, key, offset, nFrames, tracks, extra, px, dt, bump)
% One colour as dcSPT's dc_sptin writes it (the '_filtered' variant): the spots CSV with
% SPTinMatlab's fourteen columns then BACKGROUND CELL_TRACK_ID TIMEPOINT PAGE, the tracks XML with
% its root, and the settings file. Interleaved, stride 2: frame f is page offset + 2f + 1 and
% TIMEPOINT f + 1. BUMP = [first last] frames of track 1 whose TIMEPOINT is shifted by one.
base = sprintf('%s_%s', cellName, key);
cellOff = 0; if strcmp(key, 'c2'), cellOff = 10; end
rows = zeros(0, 6);                                    % trackId frame x y spotId tpShift
sid = 0;
for t = 1:numel(tracks)
    c = tracks{t};
    for i = 1:size(c, 1)
        sh = 0; if ~isempty(bump) && t == 1 && c(i, 1) >= bump(1) && c(i, 1) <= bump(2), sh = 1; end
        rows(end + 1, :) = [t - 1, c(i, 1), c(i, 2), c(i, 3), sid, sh]; %#ok<AGROW>
        sid = sid + 1;
    end
end
for i = 1:size(extra, 1)
    rows(end + 1, :) = [NaN, extra(i, 1), extra(i, 2), extra(i, 3), sid, 0]; %#ok<AGROW>
    sid = sid + 1;
end
rows = sortrows(rows, [2 5]);                          % dcSPT: frame order, then spot
fr = rows(:, 2); on = isfinite(rows(:, 1));
L = {['TRACK_ID,SPOT_ID,FRAME,T_s,X_um,Y_um,QUALITY,MEAN_INTENSITY,MAX_INTENSITY,TOTAL_INTENSITY,' ...
    'MITO_DIST_UM,ER_DIST_UM,ELONGATION,ORIENT_DEG,BACKGROUND,CELL_TRACK_ID,TIMEPOINT,PAGE']};
for i = 1:size(rows, 1)
    tid = ''; ctid = '';
    if on(i), tid = sprintf('%d', rows(i, 1)); ctid = sprintf('%d', rows(i, 1) + cellOff); end
    L{end + 1} = sprintf('%s,%d,%d,%.6f,%.6f,%.6f,%.4f,%.2f,%.2f,%.1f,,,,,%.2f,%s,%d,%d', tid, rows(i, 5), fr(i), ...
        fr(i) * dt, rows(i, 3), rows(i, 4), 5, 100 + rows(i, 5), 150 + rows(i, 5), 1000 + rows(i, 5), 12.5, ctid, ...
        fr(i) + 1 + rows(i, 6), offset + 2 * fr(i) + 1); %#ok<AGROW>
end
putText(fullfile(td, [base '_spots_filtered.csv']), [strjoin(L, newline) newline]);

X = {'<?xml version="1.0" encoding="UTF-8"?>', sprintf(['<Tracks nTracks="%d" frameInterval="%.6g" spaceUnit="um" ' ...
    'timeUnit="s" t0="0" channel="%s" frameStride="%d" frameOffset="%d">'], numel(tracks), dt, key, 2, offset)};
r = find(on); [~, o] = sort(rows(r, 1)); r = r(o);
for t = unique(rows(r, 1))'
    X{end + 1} = sprintf('  <Track TRACK_ID="%d">', t); %#ok<AGROW>
    for i = r(rows(r, 1) == t)'
        X{end + 1} = sprintf('    <Spot FRAME="%d" T="%.6f" X="%.6f" Y="%.6f" Z="0.0" SPOT_ID="%d"/>', ...
            fr(i), fr(i) * dt, rows(i, 3), rows(i, 4), rows(i, 5)); %#ok<AGROW>
    end
    X{end + 1} = '  </Track>'; %#ok<AGROW>
end
X{end + 1} = '</Tracks>';
putText(fullfile(td, [base '_tracks_filtered.xml']), [strjoin(X, newline) newline]);

St = {sprintf('# dcSPT tracks in SPTinMatlab''s layout: %s', base), ...
    'tracking.method         = dcSPT LAP (Euclidean)', ...
    sprintf('calibration.pixel_um    = %.6g', px), 'calibration.pixel_um_src= settings', ...
    sprintf('calibration.frame_s     = %.6g', dt), ...
    sprintf('dcspt.cell              = %s', cellName), sprintf('dcspt.colour            = %s', key), ...
    sprintf('dcspt.stack             = %s.tif (%d frames)', cellName, nFrames)};
putText(fullfile(td, [base '_settings.txt']), [strjoin(St, newline) newline]);
end

function putText(f, s)
h = fopen(f, 'w'); assert(h > 0, 'cannot write %s', f);
fwrite(h, s, 'char'); fclose(h);
end

function d = findDcspt(root)
% the dcSPT toolkit: DCSPT_ROOT, else a dcSPT folder beside this repository or one of its parents
d = getenv('DCSPT_ROOT');
if ~isempty(d) && isfile(fullfile(d, 'drivers', 'dc_sptin.m')), return; end
d = ''; p = root;
for i = 1:5
    q = fullfile(fileparts(p), 'dcSPT');
    if isfile(fullfile(q, 'drivers', 'dc_sptin.m')), d = q; return; end
    p = fileparts(p);
end
end
