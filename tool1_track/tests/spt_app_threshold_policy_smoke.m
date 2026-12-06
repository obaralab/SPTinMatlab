function spt_app_threshold_policy_smoke()
%SPT_APP_THRESHOLD_POLICY_SMOKE  The Detect tab's threshold setting applies to every cell of a run.
%
% Two simulated cells, A and B. Cell A is previewed at Top 50 %, then cell B is opened and the tab
% is switched to Auto at 1.5 % noise. WHAT IS ASSERTED:
%   1. OPENING A CELL KEEPS THE TAB'S SETTING: B opens at Top 50 %, and opening A again after the
%      switch leaves the tab on Auto at 1.5 % (it used to go back to what A was previewed at).
%   2. "RUN ALL TICKED" DETECTS EVERY CELL WITH IT: both settings files say auto at 1.5 %. Cell A,
%      previewed at Top 50 % and not opened since, has its threshold measured by the run (it used to
%      run at Top 50 %); cell B keeps the threshold its Auto preview measured.
%   3. The Track tab's readout says what the next run uses.
%   4. ON TOP %: a cell previewed at the tab's percentage keeps its previewed threshold; one previewed
%      at another percentage is pooled again at the tab's.
% Synthetic; writes only under tempdir. About half a minute (it may start a parallel pool).
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();
proj = fullfile(tempdir, sprintf('spt_thrpol_%d', feature('getpid')));
if isfolder(proj), rmdir(proj, 's'); end
for d = {'spt', 'er_seg', 'tracks'}, mkdir(fullfile(proj, d{1})); end
cleanup = onCleanup(@() rmdir(proj, 's'));
for c = {'cellA', 'cellB'; 7, 8}
    [stk, ~, info] = spt_simulate(struct('er', true, 'nPages', 40, 'seed', c{2}, 'density', 0.15));
    for p = 1:size(stk, 3)
        wm = 'append'; if p == 1, wm = 'overwrite'; end
        imwrite(stk(:,:,p), fullfile(proj, 'spt', [c{1} '_spt1.tif']), 'WriteMode', wm);
        imwrite(uint8(info.erMask) * 255, fullfile(proj, 'er_seg', [c{1} '.tif']), 'WriteMode', wm);
    end
end

f = spt_app(); f.Visible = 'off'; closeApp = onCleanup(@() delete(f)); drawnow;
bs = findobj(f, 'Type', 'uibutton'); ef = findobj(f, 'Type', 'uieditfield');
setF = @(pat, val) set(ef(find(arrayfun(@(h) contains(string(h.Placeholder), pat), ef), 1)), 'Value', val);
push = @(t) feval(@(b) b.ButtonPushedFcn(b, struct()), bs(find(arrayfun(@(b) strcmp(string(b.Text), t), bs), 1)));
setF('tracks/ written here', proj);
setF('dataset folder', proj); setF('single-particle .tif', fullfile(proj, 'spt'));
setF('ilastik ER masks', fullfile(proj, 'er_seg'));
push('Scan'); drawnow;

dd = findobj(f, 'Type', 'uidropdown');
ddMode = one(dd, 'Threshold mode', @(x) any(strcmp(x.ItemsData, 'auto')) && any(strcmp(x.ItemsData, 'pct')));
ddCell = one(dd, 'Detect cell list', @(x) any(contains(string(x.Items), 'cellA')) && any(contains(string(x.Items), 'cellB')) ...
    && ~any(strcmp(x.ItemsData, 'auto')));
spAll = findobj(f, 'Type', 'uispinner');
sPct = one(spAll, 'Top % spinner', @(h) isequal(h.Limits, [0.1 100]));
sAuto = one(findobj(f, 'Tag', 'autoFalsePct'), 'noise % spinner');
lblDet = one(findobj(f, 'Type', 'uilabel'), 'Track-tab detection readout', @(x) startsWith(string(x.Text), 'det:'));
openCell = @(name) pick(ddCell, name);
setv = @(h, v) feval(@(hh) hh.ValueChangedFcn(hh, struct('Value', v)), set1(h, v));

%% (1) opening a cell keeps the tab's setting
openCell('cellA');
setv(ddMode, 'pct'); setv(sPct, 50); drawnow;                          % A previewed at Top 50 %
openCell('cellB');
assert(strcmp(ddMode.Value, 'pct') && sPct.Value == 50, ...
    '(1) opening cell B should keep the tab at Top 50 %% (it shows %s %g)', ddMode.Value, sPct.Value);
setv(ddMode, 'auto'); setv(sAuto, 1.5); drawnow;                       % B previewed at Auto 1.5 %
assert(startsWith(string(lblDet.Text), 'det: auto 1.5%'), '(3) the Track tab should say Auto 1.5 %%: "%s"', lblDet.Text);
fprintf('(1) the tab stays at Top 50%% when cell B opens; then Auto 1.5%% on B\n');

%% (2) Run all ticked: every cell with Auto at 1.5 %
push('▶▶ Run all ticked'); drawnow;
sA = settingsOf(proj, 'cellA'); sB = settingsOf(proj, 'cellB');
assert(contains(sA, 'threshold_mode= auto (1.5% of spots noise)') && contains(sA, '(auto from THIS cell'), ...
    '(2) cell A, previewed at Top 50 %%, should run on Auto 1.5 %% measured by the run:\n%s', grepThr(sA));
assert(contains(sB, 'threshold_mode= auto (1.5% of spots noise)') && contains(sB, '(fixed on the cell'), ...
    '(2) cell B should run on Auto 1.5 %% with the threshold its preview measured:\n%s', grepThr(sB));
fprintf('(2) Run all ticked: both cells on Auto 1.5%% (A measured by the run, B from its preview)\n');

%% (3) opening cell A again keeps Auto
openCell('cellA');
assert(strcmp(ddMode.Value, 'auto') && abs(sAuto.Value - 1.5) < 1e-12, ...
    '(1) opening cell A again should keep Auto 1.5 %% (it shows %s)', ddMode.Value);
assert(startsWith(string(lblDet.Text), 'det: auto 1.5%') && contains(string(lblDet.Tooltip), 'every cell'), ...
    '(3) the Track tab readout should say Auto 1.5 %%: "%s"', lblDet.Text);
fprintf('(3) cell A reopens on Auto 1.5%%; the Track tab says "%s"\n', lblDet.Text);

%% (4) Top %: a previewed threshold is kept only at the same percentage
setv(ddMode, 'pct'); setv(sPct, 30); drawnow;                          % A previewed at Top 30 %
openCell('cellB'); setv(sPct, 40); drawnow;                            % B previewed at Top 40 %
push('▶▶ Run all ticked'); drawnow;
sA = settingsOf(proj, 'cellA'); sB = settingsOf(proj, 'cellB');
assert(contains(sA, 'top_percent   = 40') && contains(sA, '(pooled from THIS cell, top 40%)'), ...
    '(4) cell A, previewed at Top 30 %%, should be pooled again at Top 40 %%:\n%s', grepThr(sA));
assert(contains(sB, 'top_percent   = 40') && contains(sB, '(fixed on the cell'), ...
    '(4) cell B, previewed at Top 40 %%, should keep its previewed threshold:\n%s', grepThr(sB));
fprintf('(4) Top 40%%: A (previewed at 30%%) pooled again at 40%%, B (previewed at 40%%) kept its threshold\n');
fprintf('PASS spt_app_threshold_policy_smoke\n');
end

% =================================================================================================
function s = settingsOf(proj, cellName)
d = dir(fullfile(proj, 'tracks', '**', [cellName '*_settings.txt']));
assert(~isempty(d), 'no settings file for %s', cellName);
s = fileread(fullfile(d(1).folder, d(1).name));
end

function t = grepThr(s)
L = splitlines(s); t = strjoin(L(contains(L, {'threshold_mode', 'top_percent', 'thr_abs'})), newline);
end

function pick(dd, name)
i = find(contains(string(dd.Items), name), 1);
assert(~isempty(i), 'no cell %s in the list', name);
dd.Value = dd.ItemsData{i}; dd.ValueChangedFcn(dd, struct('Value', dd.Value)); drawnow;
end

function h = set1(h, v)
h.Value = v;
end

function h = one(hs, what, test)
if nargin >= 3, hs = hs(arrayfun(@(x) safe(test, x), hs)); end
assert(~isempty(hs), 'could not find the %s', what);
h = hs(1);
end
function tf = safe(test, x), try, tf = logical(test(x)); catch, tf = false; end, end
