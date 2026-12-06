function spt_two_colour_ui_smoke()
%SPT_TWO_COLOUR_UI_SMOKE  Two colours on screen: the other colour drawn in Curate and the players,
%offered in the channel lists, and the dcSPT tool's Pairs tab running the pair analyses on a build.
%
% WHAT IS ASSERTED
%   1. THE INVERSE RECORD (spt_channel_registration 'inverse'): a translation and an affine undo
%      themselves, with the two colours' roles swapped; an upstream record moves nothing either way.
%   2. THE OVERLAY (spt_pair_overlay): the other colour lands on this colour's frame for the same
%      timepoint, both ways round a subsampled pair, and the spots at timepoints this colour has no
%      frame for are counted and not placed. The registration is applied forwards when it moves the
%      other colour and backwards when it moves this one; with none, the positions are as tracked
%      and the text says so.
%   3. ON A BUILD (spt_pair_cells, spt_pair_partner): the cell is found by name; each colour gets the
%      other's tracked spots on its own frames and in its own coordinates, and past the end of the
%      other colour's movie nothing is placed.
%   4. THE PLAYER (spt_track_movie with R.partner): a toggle named for the other colour, its spots
%      drawn at the frame on screen, and gone when the toggle is off.
%   5. CURATE (track_viewer): opening one colour of a two-colour cell finds the other in the same
%      folder, registers it, and rings it in the selected-track panel, saying how many are there.
%   6. THE APP (spt_analyze_app 'full'): the engagement list and the QC "near" filter offer the
%      other colour.
%   7. THE dcSPT TOOL (spt_dcspt_app): opening the project reads its active build; the Pairs tab
%      lists the cell, runs it from the build to pair events, draws a picked pair, and writes its
%      files; Run all pools the cells.
% Synthetic; reads no dataset.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder
spt_setup();
proj = fullfile(tempdir, sprintf('spt_2cui_%d', feature('getpid')));
if isfolder(proj), rmdir(proj, 's'); end
mkdir(proj); cleanup = onCleanup(@() rmdir(proj, 's'));

%% (1) the inverse record -------------------------------------------------------------------------------
r = spt_channel_registration('translation', 0.1, -0.05); r.moving = 'ch2'; r.reference = 'ch1';
ri = spt_channel_registration('inverse', r);
[x, y] = spt_channel_registration('apply', r, [1; 2], [3; 4]);
[x2, y2] = spt_channel_registration('apply', ri, x, y);
assert(max(abs([x2 - [1; 2]; y2 - [3; 4]])) < 1e-12 && strcmp(ri.moving, 'ch1') && strcmp(ri.reference, 'ch2'), ...
    'a translation''s inverse undoes it, with the roles swapped');
ra = spt_channel_registration('translation', 0, 0); ra.kind = 'affine'; ra.moving = 'ch2';
ra.A = [1.01 0.02 0.3; -0.01 0.99 -0.2];
[x, y] = spt_channel_registration('apply', ra, [1; 5], [2; 7]);
[x2, y2] = spt_channel_registration('apply', spt_channel_registration('inverse', ra), x, y);
assert(max(abs([x2 - [1; 5]; y2 - [2; 7]])) < 1e-12, 'an affine''s inverse undoes it');
ru = spt_channel_registration('upstream', struct('method', 'bead warp', 'reference', 'ch1', 'moving', 'ch2'));
[x, y] = spt_channel_registration('apply', spt_channel_registration('inverse', ru), 3, 4);
assert(x == 3 && y == 4, 'an upstream record moves nothing either way');
fprintf('(1) inverse: translation and affine undo themselves; upstream moves nothing\n');

%% (2) the overlay --------------------------------------------------------------------------------------
tb = @(k, s, o, dt, n) spt_time_base('from', struct('channel', k, 'frameStride', s, 'frameOffset', o, 'dt_s', dt, 'nFrames', n));
TBa = tb('ch1', 2, 0, 0.02, 20); TBb = tb('ch2', 4, 1, 0.04, 10);      % ch2 at every other timepoint
Pb = struct('frame', (0:3)', 'x', ones(4, 1), 'y', 2 * ones(4, 1), 'trackId', [7; 7; 8; 8]);
O = spt_pair_overlay(TBa, TBb, Pb, r);                                 % r moves ch2 by (+0.1, -0.05)
assert(O.ok && isequal(O.frame, [0; 2; 4; 6]) && isequal(O.tp, [0; 2; 4; 6]) && O.registered ...
    && max(abs(O.x - 1.1)) < 1e-12 && max(abs(O.y - 1.95)) < 1e-12 && O.nOff == 0 && strcmp(O.key, 'ch2'), ...
    'ch2 in ch1''s movie: frame g at ch1''s frame 2g, moved forwards by the record');
Pa = struct('frame', (0:5)', 'x', ones(6, 1), 'y', ones(6, 1), 'trackId', ones(6, 1));
O = spt_pair_overlay(TBb, TBa, Pa, r);                                 % ch1 in ch2's movie: backwards
assert(isequaln(O.frame, [0; NaN; 1; NaN; 2; NaN]) && O.nOff == 3 && max(abs(O.x - 0.9)) < 1e-12 ...
    && max(abs(O.y - 1.05)) < 1e-12 && contains(O.text, '3 of its 6 spots'), ...
    'ch1 in ch2''s movie: only the timepoints ch2 has, moved back by the inverse (got frames %s)', mat2str(O.frame'));
O = spt_pair_overlay(TBa, TBb, Pb, []);
assert(~O.registered && isequal(O.x, Pb.x) && contains(O.text, 'AS TRACKED'), 'no record: as tracked, and said');
O = spt_pair_overlay(tb('a', 1, 0, 0.010, NaN), tb('b', 1, 0, 0.015, NaN), Pb, []);
assert(~O.ok && all(isnan(O.frame)), '10 ms against 15 ms: nothing is placed');
fprintf('(2) overlay: same timepoint both ways, registered forwards and back, unregistered said\n');

%% (3) on a build ---------------------------------------------------------------------------------------
% The cell of spt_two_colour_pairs_smoke: interleaved, ch2 one page after ch1, seen +0.10 um in x
% before registration and +0.05 after; ch2's movie ends at its frame 8.
pt = @(p) 0.01 * p + 0.005 * floor(p / 6);
td = fullfile(proj, 'tracks'); mkdir(td);
f1 = (0:9)';
writeColour(td, 'cellQ__ch1', 'ch1', 0, 20, pt, ...
    {[f1, 2 + 0.01 * f1, 2 + 0 * f1], [(0:3)', 9 + 0 * (0:3)', 2 + 0 * (0:3)']}, zeros(0, 3));
writeColour(td, 'cellQ__ch2', 'ch2', 1, 8, pt, ...
    {[(0:4)', 2 + 0.01 * (0:4)' + 0.15, 2 + 0 * (0:4)']}, [(5:7)', 8 + 0 * (5:7)', 8 + 0 * (5:7)']);
rec = spt_channel_registration('translation', -0.1, 0); rec.moving = 'ch2'; rec.reference = 'ch1';
spt_channel_registration('save', proj, spt_channel_registration('set', spt_channel_registration('empty'), rec));
Tracks = TrackImporter_direct(td, 'Pattern', '*_tracks.xml', 'Save', false, 'Verbose', false, ...
    'Parallel', false, 'TimeUnit', 'frame');
k1 = find(strcmp({Tracks.file}, 'cellQ__ch1')); k2 = find(strcmp({Tracks.file}, 'cellQ__ch2'));
[cells, cellOf, keyOf] = spt_pair_cells(Tracks);
assert(isequal(cells, {'cellQ'}) && strcmp(cellOf{k1}, 'cellQ') && strcmp(keyOf{k2}, 'ch2'), 'the cell is found by name');
O1 = spt_pair_partner(Tracks, k1, proj);
[~, o] = sort(O1.frame);
assert(strcmp(O1.key, 'ch2') && O1.element == k2 && isequal(O1.frame(o), (0:4)') ...
    && max(abs(O1.x(o) - (2.05 + 0.01 * (0:4)'))) < 1e-9 && O1.registered, ...
    'ch1''s partner: ch2''s tracked spots on ch1''s frames, registered (+0.05 from ch1)');
O2 = spt_pair_partner(Tracks, k2, proj);
m = O2.trackId == 1 & isfinite(O2.frame);
assert(strcmp(O2.key, 'ch1') && O2.nOff == 2 && nnz(m) == 8 && max(abs(O2.x(m) - (2.1 + 0.01 * O2.frame(m)))) < 1e-9, ...
    'ch2''s partner: ch1 moved back by the inverse (+0.10), and nothing past ch2''s movie');
Op = spt_pair_partner(Tracks, k1, proj, struct('pxUm', 0.1));
[~, o] = sort(Op.px.frame);
assert(strcmp(Op.px.key, 'ch2') && max(abs(Op.px.x(o) - ((2.05 + 0.01 * (0:4)') / 0.1 + 1))) < 1e-9, ...
    'the players get ch2 in ch1''s pixels');
[On, inf1] = spt_pair_partner(Tracks(k1), 1, proj);
assert(isempty(On) && contains(inf1.text, 'no other colour'), 'a lone colour has no partner, and says why');
fprintf('(3) build: cell by name, partner on each colour''s own frames and coordinates\n');

%% (4) the player ---------------------------------------------------------------------------------------
mv = fullfile(proj, 'movie.tif');
for k = 1:6, imwrite(uint16(100 + 10 * k * ones(24, 24)), mv, 'WriteMode', tern_(k == 1, 'overwrite', 'append')); end
R = struct('base', 'cellQ__ch1', 'sptPath', mv, 'x', [5; 6; 7], 'y', [5; 5; 5], 'frame', [0; 1; 2], ...
    'trackId', [1; 1; 1], 'frameStride', 1, 'frameOffset', 0);
R.partner = struct('x', [10; 11; 12], 'y', [9; 9; 9], 'frame', [0; 1; 2], 'trackId', [3; 3; 3], ...
    'key', 'ch2', 'text', 'ch2 at the same timepoint');
fp = uifigure('Visible', 'off'); closeP = onCleanup(@() close(fp));
ctl = spt_track_movie(uipanel(fp, 'Position', [1 1 560 420]));
ctl.load(R, 1); ctl.stop(); drawnow;
chk = findobj(fp, 'Type', 'uicheckbox', 'Text', 'ch2');
assert(~isempty(chk) && strcmp(chk.Enable, 'on') && strcmp(chk.Tooltip, R.partner.text), ...
    'the player names the other colour on its toggle');
sld = findobj(fp, 'Type', 'uislider'); sld.Value = 2; sld.ValueChangedFcn(sld, struct('Value', 2)); drawnow;
hp = findobj(ctl.axes, 'Type', 'line', 'Marker', 'o');
hp = hp(arrayfun(@(h) isnumeric(h.MarkerEdgeColor) && isequal(h.MarkerEdgeColor, [0.10 0.85 1.00]), hp));
assert(numel(hp) == 1 && isequal(hp.XData, 11) && isequal(hp.YData, 9), ...
    'at frame 2 the player rings the other colour''s spot of frame 2');
chk.Value = false; chk.ValueChangedFcn(chk, struct('Value', false)); drawnow;
assert(all(isnan(hp.XData)), 'with the toggle off the other colour is gone');
fprintf('(4) player: the other colour named, drawn at the frame on screen, and switchable\n');

%% (5) curate -------------------------------------------------------------------------------------------
fc = uifigure('Visible', 'off', 'Position', [1 1 1500 900]); closeC = onCleanup(@() close(fc));
track_viewer(uipanel(fc, 'Position', [1 1 1500 900]), td, @(b) struct(), {}, ...
    struct('readPrefer', 'raw', 'exportSuffix', 'curated', 'preserveCloud', true, 'pixUmFcn', @() 0.1));
drawnow;
tvp = getappdata(fc, 'tv_partner');
assert(~isempty(tvp.O) && strcmp(tvp.O.key, 'ch2') && tvp.O.registered && numel(tvp.O.x) == 5 ...
    && max(abs(sort(tvp.O.x) - (2.05 + 0.01 * (0:4)'))) < 1e-9, ...
    'Curate places ch2 beside ch1, registered (%s)', tvp.why);
sel = getappdata(fc, 'tv_select'); sel(1); drawnow;
axs = findobj(fc, 'Type', 'axes');
axT = axs(arrayfun(@(a) startsWith(strtrim(char(strjoin(string(a.Title.String), ' '))), 'Track 1'), axs));
assert(~isempty(axT) && contains(strjoin(string(axT(1).Title.String), ' '), 'ch2: 1 here'), ...
    'the selected-track panel says how many ch2 spots are there');
rc = findobj(axT(1), 'Type', 'rectangle');
rc = rc(arrayfun(@(h) isequal(h.EdgeColor, [0.10 0.80 0.95]), rc));
assert(numel(rc) == 1 && abs(rc.Position(1) + rc.Position(3) / 2 - 2.05) < 1e-9, ...
    'ch2''s spot is ringed in cyan where the registration puts it');
fprintf('(5) curate: the other colour found by name, registered, ringed and counted\n');

%% (6) the app ------------------------------------------------------------------------------------------
mkdir(fullfile(proj, 'analysis'));
save(fullfile(proj, 'analysis', 'TrackStruct.mat'), 'Tracks', '-v7.3');
f = spt_analyze_app('full'); f.Visible = 'off'; closeApp = onCleanup(@() close(f));
pe = findobj(f, 'Type', 'uieditfield');
for k = 1:numel(pe)
    if contains(lower(string(pe(k).Placeholder)), 'project')
        pe(k).Value = proj; cb = pe(k).ValueChangedFcn; if ~isempty(cb), cb(pe(k), struct('Value', proj)); end
    end
end
drawnow;
f.UserData.loadTracks(fullfile(proj, 'analysis', 'TrackStruct.mat')); drawnow;
dd = findobj(f, 'Type', 'uidropdown');
de = dd(arrayfun(@(x) iscell(x.ItemsData) && any(strcmp(x.ItemsData, 'mito')) && any(strcmp(x.ItemsData, 'ch2')), dd));
assert(~isempty(de) && any(strcmp(de(1).Items, 'ch2 (other colour)')), 'the engagement list offers the other colour');
dn = dd(arrayfun(@(x) iscell(x.ItemsData) && any(strcmp(x.ItemsData, 'ch2|med')), dd));
assert(~isempty(dn), 'the QC "near" filter offers the other colour');
clear closeApp
fprintf('(6) app: engagement and QC lists offer the other colour\n');

%% (7) the dcSPT tool -----------------------------------------------------------------------------------
f = spt_dcspt_app(proj); f.Visible = 'off'; closeX = onCleanup(@() close(f)); drawnow;
assert(strcmp(f.UserData.buildName(), 'TrackStruct.mat') && numel(f.UserData.tracks()) == numel(Tracks), ...
    'opening the project reads its active build');
api = f.UserData.pairs();
api.refresh();
assert(isequal(api.cells(), {'cellQ'}), 'the Pairs tab lists the two-colour cell');
api.set('nMin', 1); api.set('rInUm', 0.1); api.set('rOutUm', 0.2); api.set('minTp', 1); api.set('nearUm', 3);
res = api.run('cellQ');
assert(~isempty(res) && abs(res.D.dt - 0.02) < 1e-12 && strcmp(res.D.registration.kind, 'translation'), ...
    'the Pairs tab ran the cell on its build and registration (%s)', api.text());
E = res.E;
row = find(E.trackA == 1 & E.trackB == 3);
assert(numel(row) == 1 && E.came(row) == "already together" && E.ended(row) == "ch2 bleached", ...
    'the pair events reach the tab: ch1 1 and ch2 3 already together, ended by ch2 bleaching');
api.select(row); drawnow;
axP = findobj(f, 'Type', 'axes');
axP = axP(arrayfun(@(a) startsWith(strtrim(char(strjoin(string(a.Title.String), ' '))), 'ch1 1 and ch2 3'), axP));
assert(~isempty(axP), 'picking a row draws that pair');
api.export('cellQ');
pd = fullfile(proj, 'analysis', 'pairs');
assert(isfile(fullfile(pd, 'cellQ_pairs.mat')) && isfile(fullfile(pd, 'cellQ_pair_events.csv')), 'Export writes the cell''s files');
Sm = api.runAll();
assert(~isempty(Sm) && isfile(fullfile(pd, 'pair_events_summary.txt')) && isfile(fullfile(pd, 'pair_events_all.csv')), ...
    'Run all pools the cells and writes the summary');
fprintf('(7) dcSPT tool: build read, Pairs tab run, pair drawn, files written, cells pooled\n');
fprintf('SPT-TWO-COLOUR-UI SMOKE PASSED.\n');
end

% =================================================================================================
function writeColour(td, base, key, offset, nFrames, pt, tracks, extra)
% One colour of an interleaved stack (stride 2) as Tool 1 writes it: the tracks XML, its root saying
% which pages and when, and the spots CSV with every detection (the tracked ones and EXTRA, untracked).
xml = fopen(fullfile(td, [base '_tracks.xml']), 'w');
fprintf(xml, '<?xml version="1.0" encoding="UTF-8"?>\n');
fprintf(xml, ['<Tracks nTracks="%d" frameInterval="0.02" spaceUnit="um" timeUnit="s" t0="%.6g" ' ...
    'channel="%s" frameStride="2" frameOffset="%d" times="file" nFrames="%d">\n'], numel(tracks), pt(offset), key, offset, nFrames);
rows = []; sid = 0;
for t = 1:numel(tracks)
    c = tracks{t};
    fprintf(xml, '  <Track TRACK_ID="%d" N_SPOTS="%d">\n', t, size(c, 1));
    for i = 1:size(c, 1)
        sid = sid + 1; T = pt(offset + 2 * c(i, 1));
        fprintf(xml, '    <Spot SPOT_ID="%d" FRAME="%d" T="%.6f" X="%.6f" Y="%.6f" Z="0.0"/>\n', sid, c(i, 1), T, c(i, 2), c(i, 3));
        rows = [rows; t, sid, c(i, 1), T, c(i, 2), c(i, 3), 100, 100, 140, 1000]; %#ok<AGROW>
    end
    fprintf(xml, '  </Track>\n');
end
fprintf(xml, '</Tracks>\n'); fclose(xml);
for i = 1:size(extra, 1)
    sid = sid + 1;
    rows = [rows; NaN, sid, extra(i, 1), pt(offset + 2 * extra(i, 1)), extra(i, 2), extra(i, 3), 100, 100, 140, 1000]; %#ok<AGROW>
end
T = array2table(rows, 'VariableNames', {'TRACK_ID', 'SPOT_ID', 'FRAME', 'T_s', 'X_um', 'Y_um', 'QUALITY', ...
    'MEAN_INTENSITY', 'MAX_INTENSITY', 'TOTAL_INTENSITY'});
writetable(T, fullfile(td, [base '_spots.csv']));
end

function v = tern_(c, a, b)
if c, v = a; else, v = b; end
end
