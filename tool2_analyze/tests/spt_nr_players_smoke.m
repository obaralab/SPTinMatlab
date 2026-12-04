function spt_nr_players_smoke()
%SPT_NR_PLAYERS_SMOKE  Tools 3 and 4 show Tool 1's noise-reduced view with EVERY molecule the cell's
%detection found, not only the track being played.
%
% The noise-reduced view (spt_nr_frame) keeps each frame only round the spots detected in it. Tool 1
% hands its player every detection; Tools 3 and 4 work from a build, which holds only the tracks,
% so their players used to keep the played track and black out every other molecule. They now read
% the cell's detections from Tool 1's spots CSV (curated, else filtered, else raw).
%
% WHAT IS ASSERTED, on a synthetic cell: one tracked molecule, two detected but untracked ones, and
% one bright spot nobody detected:
%   1. TOOL 3: selecting the track and switching its player to "spots only" shows the two untracked
%      molecules as well as the track, and keeps the undetected spot and the background at 0.
%   2. TOOL 4 DWELL offers a "noise-reduced movie" backdrop beside the raw movie. It draws the same
%      frame noise-reduced: the untracked molecules kept, the undetected spot and the background 0,
%      on a black-at-0 scale that the contrast control sets.
% Synthetic; reads no dataset. Runs offscreen. About a minute.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();

proj = fullfile(tempdir, sprintf('spt_nrplay_%d', feature('getpid')));
if isfolder(proj), rmdir(proj, 's'); end
mkdir(fullfile(proj, 'spt')); mkdir(fullfile(proj, 'tracks')); mkdir(fullfile(proj, 'analysis'));
cleanup = onCleanup(@() rmdir(proj, 's'));

%% fixture -------------------------------------------------------------------------------------------
rng(7); H = 64; W = 64; nF = 40; px = 0.1; dt = 0.02; amp = 400; sig = 1.2;
calib = struct('pixSizeUm', px, 'fovUm', W * px, 'dt_s', dt, 'binNm', 30, 'snapFovUm', W * px); %#ok<NASGU>
save(fullfile(proj, 'tracks', 'cs_calib.mat'), 'calib');
[X, Y] = meshgrid(1:W, 1:H);
spot = @(cx, cy) amp * exp(-((X - cx).^2 + (Y - cy).^2) / (2 * sig^2));
trk = [20 20];                      % the tracked molecule (1-based px)
unt = [44 20; 30 46];               % detected, never tracked
hid = [50 50];                      % in the movie, never detected
mov = fullfile(proj, 'spt', 'cellA.tif');
for f = 1:nF
    I = 100 + spot(trk(1), trk(2)) + spot(unt(1,1), unt(1,2)) + spot(unt(2,1), unt(2,2)) ...
        + spot(hid(1), hid(2)) + 12 * randn(H, W);
    % the pixel size in the file, as a microscope writes it (imwrite's default 72 dpi is no pixel size)
    if f == 1, imwrite(uint16(I), mov, 'Resolution', 25400 / px);
    else,      imwrite(uint16(I), mov, 'Resolution', 25400 / px, 'WriteMode', 'append'); end
end
um = @(p) (p - 1) * px;             % 1-based px -> the CSV's µm (X_um = 0-based column x pixel size)
rows = []; sid = 0;
for f0 = 0:nF-1
    sid = sid + 1; rows(end+1, :) = [1,   sid, f0, f0 * dt, um(trk(1)) + 0.002 * mod(f0, 3), um(trk(2))]; %#ok<AGROW>
    for k = 1:2
        sid = sid + 1; rows(end+1, :) = [NaN, sid, f0, f0 * dt, um(unt(k,1)), um(unt(k,2))]; %#ok<AGROW>
    end
end
rows(:, 7:12) = repmat([100 300 450 4000 0.5 0.5], size(rows, 1), 1);
xml = fopen(fullfile(proj, 'tracks', 'cellA_tracks.xml'), 'w');
fprintf(xml, '<?xml version="1.0" encoding="UTF-8"?>\n<Tracks nTracks="1" frameInterval="%g" spaceUnit="um" timeUnit="s">\n', dt);
r = rows(rows(:, 1) == 1, :);
fprintf(xml, '  <Track TRACK_ID="1" N_SPOTS="%d">\n', size(r, 1));
for i = 1:size(r, 1)
    fprintf(xml, '    <Spot SPOT_ID="%d" FRAME="%d" T="%.6f" X="%.6f" Y="%.6f" Z="0.0"/>\n', r(i,2), r(i,3), r(i,4), r(i,5), r(i,6));
end
fprintf(xml, '  </Track>\n</Tracks>\n'); fclose(xml);
T = array2table(rows, 'VariableNames', {'TRACK_ID','SPOT_ID','FRAME','T_s','X_um','Y_um','QUALITY', ...
    'MEAN_INTENSITY','MAX_INTENSITY','TOTAL_INTENSITY','MITO_DIST_UM','ER_DIST_UM'});
T.TRACK_ID = string(T.TRACK_ID); T.TRACK_ID(ismissing(T.TRACK_ID)) = "";   % untracked: blank, as Tool 1 writes it
writetable(T, fullfile(proj, 'tracks', 'cellA_spots.csv'));
% one contact site round the tracked molecule, the track its only member
cen = um(trk); Rs = 0.15; th = linspace(0, 2*pi, 60)';
F = (0:nF-1)'; Xt = r(:, 5); Yt = r(:, 6);
CSW = struct('file', 'cellA', 'cellIndex', 1, 'csID', 1, 'window', 1, 'winFrames', [0 nF-1], 'siteUID', 1, ...
    'tracks', 1, 'CSmatrix', cat(3, F, Xt - cen(1), Yt - cen(2)), 'refboundary', Rs * [cos(th) sin(th)], ...
    'center', cen, 'refCenter', cen, 'dt', dt, 'condition', 'ctrl', 'MitoFlag', 0, 'boxUm', 1.0, ...
    'SF', 0.05, 'grid', 128, 'densSrc', 'tracked', 'areaUm2', pi * Rs^2); %#ok<NASGU>
save(fullfile(proj, 'analysis', 'CSW_final.mat'), 'CSW', '-v7.3');
far = true(H, W);
for p = [trk; unt]', far(hypot(X - p(1), Y - p(2)) <= 8) = false; end

%% (1) Tool 3: the track's player --------------------------------------------------------------------
fg = spt_analyze_app('full'); fg.Visible = 'off'; fg.Position = [1 1 1700 980];
closer = onCleanup(@() closeQuietly(fg));
setProject(fg, proj);
press(fg, 'Build + QC');
Tr = fg.UserData.tracks();
assert(~isempty(Tr) && isfield(Tr, 'calib') && abs(Tr(1).calib.pixSizeUm - px) < 1e-9, ...
    'the build should carry the project''s pixel size %.3g', px);
fg.UserData.qcSelectIn(1, 1); drawnow;
dd = findobj(fg, 'Type', 'uidropdown');
dd = dd(arrayfun(@(h) any(strcmp(string(h.Items), 'spots only (noise-reduced)')), dd));
assert(~isempty(dd), 'no player view dropdown found');
pl = []; img = [];
for q = 1:numel(dd)                 % the player whose movie is loaded is the one the click filled
    a = findobj(dd(q).Parent.Parent, 'Type', 'axes'); im = findobj(a, 'Type', 'image');
    if ~isempty(im) && size(im(1).CData, 1) == H, pl = dd(q); img = im(1); break; end
end
assert(~isempty(pl), 'selecting the track should load the Build / Analyse player');
pl.Value = 'nr'; fire(pl);
img = findobj(pl.Parent.Parent, 'Type', 'image'); C = double(img(1).CData(:, :, 1));
v = @(p) C(p(2), p(1));
assert(v(trk) > 0.3, 'the played track should show (%.2f)', v(trk));
for k = 1:2
    assert(v(unt(k, :)) > 0.3, ['untracked molecule %d should show in the noise-reduced view (%.2f): ' ...
        'the player was given only the played track''s spots'], k, v(unt(k, :)));
end
assert(v(hid) == 0 && all(C(far) == 0), 'nothing that was not detected may show');
fprintf('(1) Tool 3 player, spots only: track %.2f, untracked %.2f and %.2f, undetected 0, background 0\n', ...
    v(trk), v(unt(1, :)), v(unt(2, :)));
pl.Value = 'raw'; fire(pl);

%% (2) Tool 4 Dwell: the noise-reduced backdrop --------------------------------------------------------
selectTab(fg, 'Dwell');
fg.UserData.dwSetRule('distance');
fg.UserData.runDwell(); drawnow;
tbl = one(findobj(fg, 'Type', 'uitable'), 'dwell table', @(t) any(contains(string(t.ColumnName), 'engaged')));
assert(~isempty(tbl.Data), 'the dwell table should list the member track');
tbl.CellSelectionCallback(tbl, struct('Indices', [1 1])); drawnow;
bg = one(findobj(fg, 'Tag', 'dwBg'), 'Dwell backdrop dropdown');
assert(any(strcmp(bg.Items, 'noise-reduced movie')), 'Dwell should offer a noise-reduced movie backdrop: %s', strjoin(bg.Items, ', '));
axD = one(findobj(fg, 'Tag', 'dwDens'), 'Dwell density axes');
bg.Value = 'raw movie'; fire(bg);
Craw = backdropOf(axD, H, W);
assert(Craw(unt(1,2), unt(1,1)) > 300 && median(Craw(far)) > 50, 'the raw backdrop should be the movie frame');
bg.Value = 'noise-reduced movie'; fire(bg);
Cnr = backdropOf(axD, H, W);
for k = 1:2
    assert(Cnr(unt(k,2), unt(k,1)) > 0.5 * amp, 'untracked molecule %d should keep its brightness on the Dwell backdrop (%.0f)', ...
        k, Cnr(unt(k,2), unt(k,1)));
end
assert(Cnr(trk(2), trk(1)) > 0.5 * amp, 'and the track''s own molecule');
assert(Cnr(hid(2), hid(1)) == 0 && all(Cnr(far) == 0), 'the undetected spot and the background should be 0');
cl = clim(axD); c = one(findobj(fg, 'Tag', 'dwContrast'), 'contrast control').Value;
assert(cl(1) == 0 && cl(2) > 0 && cl(2) < 2 * amp * c, 'the noise-reduced scale should be black at 0, white near the spots: [%g %g]', cl);
bg.Value = 'density (accumulated)'; fire(bg);
fprintf('(2) Tool 4 Dwell: backdrops %s; noise-reduced keeps untracked %.0f and %.0f, undetected 0, clim [%g %.0f]\n', ...
    strjoin(bg.Items, ' / '), Cnr(unt(1,2), unt(1,1)), Cnr(unt(2,2), unt(2,1)), cl(1), cl(2));
fprintf('\nNR-PLAYERS SMOKE PASSED.\n');
end

% ================================================================================================
function C = backdropOf(ax, H, W)
im = findobj(ax, 'Type', 'image');
im = im(arrayfun(@(h) isequal(size(h.CData, [1 2]), [H W]), im));
assert(~isempty(im), 'no movie frame on the Dwell axes');
C = double(im(1).CData(:, :, 1));
end

function closeQuietly(h)
try, if ~isempty(h) && isgraphics(h), delete(h); end, catch, end
end

function selectTab(f, name)
tg = findobj(f, 'Type', 'uitabgroup'); tabs = tg(1).Children;
sel = arrayfun(@(t) contains(string(t.Title), name), tabs);
if any(sel), tg(1).SelectedTab = tabs(find(sel, 1)); end
drawnow;
end

function setProject(f, proj)
pe = findobj(f, 'Type', 'uieditfield');
for q = 1:numel(pe)
    if contains(lower(string(pe(q).Placeholder)), 'project')
        pe(q).Value = proj; cb = pe(q).ValueChangedFcn;
        if ~isempty(cb), cb(pe(q), struct('Value', proj)); end
    end
end
drawnow;
end

function press(f, txt)
b = findobj(f, 'Type', 'uibutton');
h = b(arrayfun(@(x) contains(string(x.Text), txt), b));
assert(~isempty(h), 'button "%s" not found', txt);
cb = h(1).ButtonPushedFcn; cb(h(1), struct()); drawnow;
end

function fire(h), cb = h.ValueChangedFcn; if ~isempty(cb), cb(h, struct('Value', h.Value)); end, drawnow; end

function h = one(hs, what, test)
if nargin >= 3, hs = hs(arrayfun(@(x) safe(test, x), hs)); end
assert(~isempty(hs), 'could not find the %s', what);
h = hs(1);
end
function tf = safe(test, x), try, tf = logical(test(x)); catch, tf = false; end, end
