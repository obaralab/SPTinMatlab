function spt_app_linker_smoke()
%SPT_APP_LINKER_SMOKE  The Track tab's Linker / Detector / Frame-times controls reach the run.
%
% A synthetic ER-network project in tempdir (spt_simulate), scanned by the app; then
%   (A) DEFAULTS: the controls exist and start at the defaults (Motion model at Balanced, Multi-frame,
%       link 0.5 um, max gap 4, Top 20 %, Max crowding 3, Max gap dist greyed, no frame-times file);
%       and LAP + Single frame still writes the 14-column CSV it always did.
%   (B) Motion model + Multi-frame + ER-geodesic + a frame-times file: the run's CSV gains LINK_MARGIN,
%       GEO_STEP_UM and GEO_DIM, its T_s is the file's time, and the settings file says what ran.
%   (C) Choosing the motion linker greys Max gap dist (it is not used).
%   (D) The kept-track list fills, a click plays that track, and Max crowding filters and is exported.
%   (E) Motion + continuity: Max gap dist stays greyed, Tracks end stays on, and the run's settings
%       file says the continuity rule ran (a Motion model run's file does not).
% Reads no real dataset. About a minute.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path
proj = fullfile(tempdir, sprintf('spt_applk_%d', feature('getpid')));
if isfolder(proj), rmdir(proj, 's'); end
for d = {'spt', 'er_seg', 'mito_seg', 'tracks'}, mkdir(fullfile(proj, d{1})); end
cleanup = onCleanup(@() rmdir(proj, 's'));
[stk, ~, info] = spt_simulate(struct('er', true, 'sites', 4, 'nPages', 84, 'seed', 7, 'density', 0.15));
nP = size(stk, 3);
for p = 1:nP
    wm = 'append'; if p == 1, wm = 'overwrite'; end
    imwrite(stk(:,:,p), fullfile(proj, 'spt', 'simcell_spt1.tif'), 'WriteMode', wm);
    imwrite(uint8(info.erMask) * 255, fullfile(proj, 'er_seg', 'simcell.tif'), 'WriteMode', wm);
    imwrite(uint8(info.mitoMask) * 255, fullfile(proj, 'mito_seg', 'simcell.tif'), 'WriteMode', wm);
end
tms = 1000 * (0:nP-1)' * 0.012; tms(40:end) = tms(40:end) + 50;            % one 50 ms stall
timesFile = fullfile(proj, 'times_ms.csv'); writetable(table(tms, 'VariableNames', {'time_ms'}), timesFile);

f = spt_app(); drawnow; closeApp = onCleanup(@() delete(f));
bs = findobj(f, 'Type', 'uibutton'); ef = findobj(f, 'Type', 'uieditfield'); dd = findobj(f, 'Type', 'uidropdown');
ddWith = @(item) dd(arrayfun(@(h) any(strcmp(h.Items, item)), dd));
ddL = ddWith('Motion model'); ddD = ddWith('Multi-frame'); ddM = ddWith('ER-geodesic');
eT = ef(arrayfun(@(h) contains(string(h.Placeholder), 'one time per stack page'), ef));
assert(isscalar(ddL) && isscalar(ddD) && isscalar(eT), 'the Linker / Detector / Frame times controls are not there');
assert(strcmp(ddL.Value, 'Motion model') && strcmp(ddD.Value, 'Multi-frame') && isempty(eT.Value), 'defaults changed: linker %s, detector %s', ddL.Value, ddD.Value);
spAll = findobj(f, 'Type', 'uispinner'); spWith = @(lim) spAll(arrayfun(@(h) isequal(h.Limits, lim), spAll));
sLink = spWith([0.05 10]); sInt = spWith([0 20]); sPct = spWith([0.1 100]); sCrowd = spWith([0 99]); sGap = spWith([0.05 20]);
assert(sLink(1).Value == 0.5 && sPct(1).Value == 20 && sCrowd(1).Value == 3 && strcmp(char(sGap(1).Enable), 'off'), ...
    'defaults changed: link %g, Top %% %g, crowding %g, gap dist %s', sLink(1).Value, sPct(1).Value, sCrowd(1).Value, char(sGap(1).Enable));
assert(any(arrayfun(@(h) h.Value == 4, sInt)), 'Max gap (fr) should start at 4');
btTop = bs(arrayfun(@(b) startsWith(string(b.Text), '▶▶ Run all @ Top'), bs));
assert(isscalar(btTop) && contains(string(btTop.Text), 'Top 20%'), 'the Run all @ Top button should say the default Top %%, says %s', btTop.Text);
setF = @(pat, val) set(ef(find(arrayfun(@(h) contains(string(h.Placeholder), pat), ef), 1)), 'Value', val);
push = @(t) feval(@(b) b.ButtonPushedFcn(b, struct()), bs(find(arrayfun(@(b) strcmp(string(b.Text), t) || contains(string(b.Text), t), bs), 1)));
setF('tracks/ written here', proj);
setF('dataset folder', proj); setF('single-particle .tif', fullfile(proj, 'spt'));
setF('ilastik ER masks', fullfile(proj, 'er_seg')); setF('ilastik mito masks', fullfile(proj, 'mito_seg'));
push('Scan'); drawnow;
csv = fullfile(proj, 'tracks', 'simcell_spt1_spots.csv');

%% (A) defaults
ddL.Value = 'LAP (distance)'; ddL.ValueChangedFcn(ddL, struct()); ddD.Value = 'Single frame'; drawnow;
push('Run this cell'); drawnow;
assert(isfile(csv), 'the default run wrote no spots CSV (%s)', csv);
T = readtable(csv);
assert(width(T) == 14, 'a default run''s CSV has %d columns, not 14', width(T));
fprintf('(A) defaults: Motion model / Multi-frame / link 0.5 / gap 4 / Top 20%% / crowding 3; LAP + single frame: %d spots, 14 columns\n', height(T));

%% (C) + (B)
gapSp = findobj(f, 'Type', 'uispinner'); gapSp = gapSp(arrayfun(@(h) isequal(h.Limits, [0.05 20]), gapSp));
ddL.Value = 'Motion model'; ddL.ValueChangedFcn(ddL, struct()); drawnow;
assert(isscalar(gapSp) && strcmp(char(gapSp.Enable), 'off'), 'Max gap dist is still enabled with the motion linker');
ddD.Value = 'Multi-frame'; ddM.Value = 'ER-geodesic'; ddM.ValueChangedFcn(ddM, struct());
eT.Value = timesFile; drawnow;
push('Run this cell'); drawnow;
T = readtable(csv);
assert(all(ismember({'LINK_MARGIN', 'GEO_STEP_UM', 'GEO_DIM'}, T.Properties.VariableNames)), ...
    'the motion + geodesic run''s CSV lacks the new columns (%s)', strjoin(T.Properties.VariableNames, ','));
tt = (tms - tms(1)) / 1000;
assert(max(abs(T.T_s - tt(T.FRAME + 1))) < 1e-5, 'T_s is not the frame-times file''s time');
st = fileread(fullfile(proj, 'tracks', 'simcell_spt1_settings.txt'));
assert(contains(st, 'tracking.linker         = motion') && contains(st, 'calibration.frame_times') && contains(st, 'tracking.geo_steps'), ...
    'the settings file does not say what ran');
ddE = ddWith('Balanced (1 in 10,000)');
assert(isscalar(ddE) && strcmp(char(ddE.Enable), 'on') && ddE.Value == 0.9999, 'the Tracks end control is missing, disabled, or not Balanced by default');
assert(contains(st, 'tracking.p_keep         = 0.9999'), 'the run did not use the Tracks end setting');
assert(~contains(st, 'tracking.continuity'), 'a Motion model run should not record the continuity rule');
fprintf('(B) motion + multi-frame + geodesic + times file: %d spots, %d with an along-ER step; settings record it\n', height(T), nnz(isfinite(T.GEO_STEP_UM)));
fprintf('(C) Max gap dist greyed with the motion linker\n');

%% (D) the track list and the crowding filter
sp = findobj(f, 'Type', 'uispinner');
spLen = sp(arrayfun(@(h) isequal(h.Limits, [1 1e5]), sp)); spCr = sp(arrayfun(@(h) isequal(h.Limits, [0 99]), sp));
tb = findobj(f, 'Type', 'uitable'); tb = tb(arrayfun(@(h) numel(h.ColumnName) == 5 && strcmp(h.ColumnName{4}, 'crowd'), tb));
assert(isscalar(spLen) && isscalar(spCr) && isscalar(tb), 'track list / Max crowding control missing');
spLen.Value = 5; spLen.ValueChangedFcn(spLen, struct()); drawnow;
n0 = size(tb.Data, 1);
assert(n0 > 5 && size(tb.Data, 2) == 5, 'the track list has %d rows', n0);
assert(issorted(tb.Data(:, 2), 'descend') && all(tb.Data(:, 2) >= 5), 'the list is not the kept tracks, longest first');
assert(all(isfinite(tb.Data(:, 5))), 'motion-linker tracks should list their least certain link');
lb = findobj(f, 'Type', 'uilabel');
tb.SelectionChangedFcn(tb, struct('Selection', [2 1])); drawnow;
want = sprintf('Playing track %d.', tb.Data(2, 1));
assert(any(arrayfun(@(h) contains(string(h.Text), want), lb)), 'clicking a row did not play that track');
cr = sort(tb.Data(:, 4)); cut = cr(round(n0 / 2));
spCr.Value = cut; spCr.ValueChangedFcn(spCr, struct()); drawnow;
n1 = size(tb.Data, 1);
assert(n1 < n0 && n1 > 0 && all(tb.Data(:, 4) <= cut + 0.006), 'Max crowding %.2f kept %d of %d tracks', cut, n1, n0);
push('Export cell'); drawnow;
st = fileread(fullfile(proj, 'tracks', 'simcell_spt1_settings.txt'));
assert(contains(st, 'filter.max_crowding') && contains(st, sprintf('filter.tracks_after    = %d', n1)), 'the export did not apply / record the crowding filter');
fprintf('(D) track list: %d kept tracks, a click plays one; Max crowding %.2f keeps %d, and the export records it\n', n0, cut, n1);

%% (E) Motion + continuity
ddL.Value = 'Motion + continuity'; ddL.ValueChangedFcn(ddL, struct()); drawnow;
assert(strcmp(char(gapSp.Enable), 'off') && strcmp(char(ddE.Enable), 'on'), ...
    'Motion + continuity should grey Max gap dist and keep Tracks end on, as Motion model does');
push('Run this cell'); drawnow;
st = fileread(fullfile(proj, 'tracks', 'simcell_spt1_settings.txt'));
assert(contains(st, 'tracking.linker         = motion') && contains(st, 'tracking.continuity     = on'), ...
    'a Motion + continuity run should record the motion linker and the continuity rule');
% the log says what ran, in the motion linker's terms - not LAP's link and gap distances
logT = findobj(f, 'Type', 'uitextarea'); logT = string(logT(arrayfun(@(h) any(startsWith(string(h.Value), 'Track log')), logT)).Value);
runs = logT(startsWith(strtrim(logT), '▶ RUN'));
assert(numel(runs) >= 3 && contains(runs(1), 'LAP · link') && contains(runs(1), 'single-frame detection'), 'the LAP run should be logged as LAP: %s', runs(1));
assert(contains(runs(end), 'Motion model + continuity') && contains(runs(end), 'step ≤') && ~contains(runs(end), 'gap 1.4 µm') ...
    && contains(runs(end), 'multi-frame detection'), 'the Motion + continuity run should be logged as such: %s', runs(end));
fprintf('(E) Motion + continuity reaches the run: %s\n    and the log says so: %s\n', ...
    strtrim(regexp(st, 'tracking.continuity[^\n]*', 'match', 'once')), strtrim(runs(end)));
fprintf('\nSPT-APP-LINKER SMOKE PASSED.\n');
end
