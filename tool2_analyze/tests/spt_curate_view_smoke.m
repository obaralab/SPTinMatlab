function spt_curate_view_smoke()
%SPT_CURATE_VIEW_SMOKE  The curate viewer's selected-track panel can zoom out and show the movie
%noise-reduced.
%
% WHAT IS ASSERTED, on a synthetic cell (camera offset, haze, noise, two tracked spots and one spot
% that was NOT detected):
%   1. TRACK VIEW zooms out: "2x wider" doubles the width of the view, "whole cell" shows the whole
%      field of view, "track" goes back.
%   2. SPT VIEW noise-reduced: the detected spot stays bright, while the undetected spot, the haze
%      and the noise far from any detection go black. The raw view still shows them.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

W = 64; H = 64; px = 0.1; nF = 30; rng(5);
d = fullfile(tempdir, sprintf('spt_cview_%d', feature('getpid'))); if isfolder(d), rmdir(d, 's'); end
mkdir(d); cleanup = onCleanup(@() rmdir(d, 's'));
[X, Y] = meshgrid(1:W, 1:H);
spot = @(cx, cy) 500 * exp(-((X - cx).^2 + (Y - cy).^2) / (2 * 1.2^2));
haze = 200 * exp(-((X - 40).^2 + (Y - 20).^2) / (2 * 12^2));
trk = [20 30; 45 40];                       % two tracked spots (column, row), still
hid = [30 12];                              % a spot that was NOT detected
f = fullfile(d, 'cellA.tif');
for k = 1:nF
    I = 100 + haze + spot(trk(1,1), trk(1,2)) + spot(trk(2,1), trk(2,2)) + spot(hid(1), hid(2)) + 10 * randn(H, W);
    imwrite(uint16(I), f, 'WriteMode', tern_(k == 1, 'overwrite', 'append'));
end
rows = []; sid = 0;
for t = 1:2
    for k = 0:nF-1
        sid = sid + 1;
        rows(end+1, :) = [t, sid, k, k*0.05, (trk(t,1)-1)*px, (trk(t,2)-1)*px, 600, 300, 600, 3000, 0.1, 0.05]; %#ok<AGROW>
    end
end
xml = fopen(fullfile(d, 'cellA_tracks.xml'), 'w');
fprintf(xml, '<?xml version="1.0" encoding="UTF-8"?>\n<Tracks nTracks="2" frameInterval="0.05" spaceUnit="um" timeUnit="s">\n');
for t = 1:2
    r = rows(rows(:,1) == t, :);
    fprintf(xml, '  <Track TRACK_ID="%d" N_SPOTS="%d">\n', t, size(r, 1));
    for i = 1:size(r, 1)
        fprintf(xml, '    <Spot SPOT_ID="%d" FRAME="%d" T="%.6f" X="%.6f" Y="%.6f" Z="0.0"/>\n', r(i,2), r(i,3), r(i,4), r(i,5), r(i,6));
    end
    fprintf(xml, '  </Track>\n');
end
fprintf(xml, '</Tracks>\n'); fclose(xml);
writetable(array2table(rows, 'VariableNames', {'TRACK_ID','SPOT_ID','FRAME','T_s','X_um','Y_um','QUALITY', ...
    'MEAN_INTENSITY','MAX_INTENSITY','TOTAL_INTENSITY','MITO_DIST_UM','ER_DIST_UM'}), fullfile(d, 'cellA_spots.csv'));

fig = uifigure('Visible', 'off', 'Position', [1 1 1500 900]); closer = onCleanup(@() close(fig));
track_viewer(uipanel(fig, 'Position', [1 1 1500 900]), d, @(b) struct('spt', fullfile(d, [b '.tif'])), {}, ...
    struct('readPrefer', 'raw', 'exportSuffix', 'curated', 'preserveCloud', true, 'pixUmFcn', @() px));
drawnow;
sel = getappdata(fig, 'tv_select'); sel(1); drawnow;
axs = findobj(fig, 'Type', 'axes');
ax = axs(arrayfun(@(a) startsWith(strtrim(char(strjoin(string(a.Title.String), ' '))), 'Track 1'), axs));
assert(~isempty(ax), 'the selected-track panel did not show track 1');
ax = ax(1);
dd = findobj(fig, 'Type', 'uidropdown');
zoomDD = dd(arrayfun(@(x) any(strcmp(x.Items, 'whole cell')), dd));
viewDD = dd(arrayfun(@(x) any(strcmp(x.Items, 'noise-reduced')), dd));
assert(~isempty(zoomDD) && ~isempty(viewDD), 'the Track view / SPT view controls are missing');
setDD = @(h, v) h.ValueChangedFcn(h, struct('Value', v));

%% (1) Track view ---------------------------------------------------------------------------------
w1 = diff(ax.XLim);
zoomDD(1).Value = 2; setDD(zoomDD(1), 2); drawnow;  w2 = diff(ax.XLim);
zoomDD(1).Value = Inf; setDD(zoomDD(1), Inf); drawnow; wAll = ax.XLim;
zoomDD(1).Value = 1; setDD(zoomDD(1), 1); drawnow;  wBack = diff(ax.XLim);
fov = (W - 1) * px;
assert(abs(w2 - 2 * w1) < 1e-6, '"2x wider" should double the view (%.3g -> %.3g um)', w1, w2);
assert(abs(wAll(1)) < 1e-6 && abs(wAll(2) - fov) < 1e-6, '"whole cell" should show 0..%.3g um, shows %s', fov, mat2str(wAll, 3));
assert(abs(wBack - w1) < 1e-6, '"track" should go back to the track''s own view');
fprintf('(1) track view %.2f um wide -> 2x %.2f -> whole cell %.2f -> back %.2f\n', w1, w2, diff(wAll), wBack);

%% (2) SPT view ----------------------------------------------------------------------------------
img = @() double(findobj(ax, 'Type', 'image').CData(:, :, 1));
raw = img();
viewDD(1).Value = 'noise-reduced'; setDD(viewDD(1), 'noise-reduced'); drawnow;
nr = img();
far = true(H, W); for t = 1:2, far(hypot(X - trk(t,1), Y - trk(t,2)) <= 8) = false; end
assert(nr(trk(1,2), trk(1,1)) > 0.5, 'the detected spot should stay bright (%.2f)', nr(trk(1,2), trk(1,1)));
assert(all(nr(far) == 0), 'away from the detections the noise-reduced view should be black');
assert(nr(hid(2), hid(1)) == 0 && raw(hid(2), hid(1)) > 0.3, 'the undetected spot is in the raw view but not the noise-reduced one');
viewDD(1).Value = 'raw'; setDD(viewDD(1), 'raw'); drawnow;
assert(any(img() > 0 & far, 'all'), 'switching back should show the raw frame again');
fprintf('(2) noise-reduced: detected spot %.2f, undetected spot %.2f (raw %.2f), %d%% of far pixels black\n', ...
    nr(trk(1,2), trk(1,1)), nr(hid(2), hid(1)), raw(hid(2), hid(1)), round(100 * mean(nr(far) == 0)));
fprintf('\nCURATE VIEW SMOKE PASSED.\n');
end

function v = tern_(c, a, b), if c, v = a; else, v = b; end, end
