function spt_auto_threshold_smoke()
%SPT_AUTO_THRESHOLD_SMOKE  The automatic threshold keeps the chosen share of noise, in the run and the app.
%
% WHAT IS ASSERTED, on simulated movies (spt_simulate), where the true molecules are known:
%   1. IT IS RIGHT. At 1% noise, at least 97% of the spots found lie on a true molecule, the
%      predicted noise spots per frame are within 3x of the false spots actually found, and its F1
%      is within 0.02 of the best threshold's - on an ordinary movie and a sparse one. Top 40% on
%      the sparse one lets in more than 10 false spots a frame.
%   2. ANOTHER TARGET FROM THE SAME MEASUREMENT gives what a fresh call gives, a lower threshold for
%      more noise, and 'perFrame' keeps the noise spots per frame under the target.
%   3. IT REPEATS: the same threshold twice, and the caller's random numbers left as they were.
%   4. THE RUN: spt_process_cell with thrMode 'auto' and no threshold measures its own, records
%      where it came from (thrSrc 'auto', R.thrAuto), and the settings file says so.
%   5. THE APP: Threshold "Auto (% noise)" shows its target spinner, draws spots against noise, says
%      the share in the readout, and a higher target lowers the threshold.
% Synthetic data in tempdir; reads no real dataset.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path
P = fullfile(tempdir, sprintf('spt_autothr_%d', feature('getpid')));
if isfolder(P), rmdir(P, 's'); end
mkdir(fullfile(P, 'spt')); mkdir(fullfile(P, 'out')); cleanup = onCleanup(@() rmdir(P, 's'));
diam = 0.5; nP = 150;

%% (1) right, on an ordinary and a sparse movie
names = {'ordinary', 'sparse'}; dens = [0.4 0.1];
for s = 1:2
    [stk, truth, info] = spt_simulate(struct('H', 128, 'W', 128, 'nPages', nP, 'cycle', [nP 0], 'seed', 5, 'density', dens(s)));
    px = info.pxUm;
    mv = fullfile(P, 'spt', sprintf('%s.tif', names{s}));
    for p = 1:nP, imwrite(stk(:,:,p), mv, 'WriteMode', tern(p == 1, 'overwrite', 'append')); end
    [thr, A] = spt_auto_threshold(mv, diam, px, 0.01);
    [q, isT, hitT, nTruth] = scoreAll(stk, truth, diam, px, 0.5 * thr);
    fpAt = @(t) nnz(q >= t & ~isT) / nP;
    f1At = @(t) 2*nnz(hitT >= t) / (2*nnz(hitT >= t) + nP*fpAt(t) + nnz(hitT < t));
    prec = nnz(q >= thr & isT) / max(nnz(q >= thr), 1);
    grid = linspace(0.5*thr, 3*thr, 150); best = max(arrayfun(f1At, grid));
    fprintf('%s: thr %.2f, %.1f spots/frame, true share %.3f; noise/frame predicted %.2f, found %.2f; F1 %.3f (best %.3f)\n', ...
        names{s}, thr, A.realPerFrame, prec, A.fpPerFrame, fpAt(thr), f1At(thr), best);
    assert(prec >= 0.97, '%s: only %.3f of the spots are on a molecule', names{s}, prec);
    assert(fpAt(thr) <= 3*A.fpPerFrame + 0.05 && fpAt(thr) >= A.fpPerFrame/3 - 0.05, ...
        '%s: predicted %.2f noise spots a frame, found %.2f false', names{s}, A.fpPerFrame, fpAt(thr));
    assert(f1At(thr) >= best - 0.02, '%s: F1 %.3f, the best threshold gets %.3f', names{s}, f1At(thr), best);
    if s == 2
        t40 = prctile(spt_pool_quality(mv, diam, px, 40), 60);
        assert(fpAt(t40) > 10, 'the sparse movie should defeat Top 40%% (%.1f false/frame)', fpAt(t40));
        fprintf('  (Top 40%% on it: thr %.2f, %.1f false spots a frame, F1 %.3f)\n', t40, fpAt(t40), f1At(t40));
    end
    if s == 1, mvO = mv; pxO = px; AO = A; thrO = thr; end
end

%% (2) another target, (3) repeats
[t5, A5] = spt_auto_threshold(AO, 0.05);
t5f = spt_auto_threshold(mvO, diam, pxO, 0.05);
assert(abs(t5 - t5f) < 1e-9 && t5 < thrO, 'a target read off the measurement (%.4f) should equal a fresh call (%.4f) and sit below 1%%''s (%.4f)', t5, t5f, thrO);
assert(abs(A5.fpPerFrame - 0.05 * A5.realPerFrame) <= 0.05 * A5.realPerFrame + 1e-9, 'the 5%% target was not kept');
[~, Apf] = spt_auto_threshold(mvO, diam, pxO, 0.5, struct('targetMode', 'perFrame'));
assert(Apf.fpPerFrame <= 0.5, 'perFrame: %.2f noise spots a frame over a target of 0.5', Apf.fpPerFrame);
rng(123); r0 = rand(1, 3); rng(123);
t1b = spt_auto_threshold(mvO, diam, pxO, 0.01);
assert(isequal(rand(1, 3), r0), 'the caller''s random numbers were changed');
assert(t1b == thrO, 'the same call gave %.6f then %.6f', thrO, t1b);
fprintf('another target from the same measurement = a fresh call; perFrame kept; repeatable\n');

%% (4) the run
cel = struct('spt', mvO, 'erSeg', '', 'mitoSeg', '', 'key', 'ordinary', 'diamUm', diam, 'thrMode', 'auto', 'autoFalsePct', 1);
prm = struct('linkUm', 0.8, 'gapUm', 1.4, 'maxGap', 1, 'lambda', 3, 'pxUm', pxO, 'dtS', 0.012, 'linkMode', 'euclid', 'useEr', false);
R = spt_process_cell(cel, prm);
assert(strcmp(R.thrSrc, 'auto') && abs(R.thrUsed - thrO) < 1e-9 && isfield(R, 'thrAuto') && R.thrAuto.falsePct == 1, ...
    'the run should measure its own threshold (%.4f, %s), the same as spt_auto_threshold (%.4f)', R.thrUsed, R.thrSrc, thrO);
spt_write_settings(fullfile(P, 'out'), 'ordinary', cel, prm, R);
st = fileread(fullfile(P, 'out', 'ordinary_settings.txt'));
assert(contains(st, 'auto (1% of spots noise)') && contains(st, 'auto from THIS cell'), 'the settings file should record the auto threshold');
fprintf('run: thr %.2f measured by the run, recorded as auto\n', R.thrUsed);

%% (5) the app
delete(fullfile(P, 'spt', 'sparse.tif'));
f = spt_app(); f.Visible = 'off'; closer = onCleanup(@() delete(f));
ef = findobj(f, 'Type', 'uieditfield');
h = ef(arrayfun(@(e) contains(string(e.Placeholder), 'single-particle .tif'), ef));
h(1).Value = fullfile(P, 'spt'); if ~isempty(h(1).ValueChangedFcn), h(1).ValueChangedFcn(h(1), struct()); end
bs = findobj(f, 'Type', 'uibutton');
b = bs(arrayfun(@(x) strcmp(string(x.Text), 'Scan'), bs)); b(1).ButtonPushedFcn(b(1), struct()); drawnow;
dd = one(findobj(f, 'Type', 'uidropdown'), 'Threshold mode', @(x) any(strcmp(x.ItemsData, 'auto')));
dd.Value = 'auto'; dd.ValueChangedFcn(dd, struct('Value', 'auto')); drawnow;
sa = one(findobj(f, 'Tag', 'autoFalsePct'), 'noise % spinner');
assert(strcmp(sa.Visible, 'on'), 'the noise %% spinner should show in Auto');
axH = one(findobj(f, 'Type', 'axes'), 'histogram', @(a) contains(string(a.Title.String), 'noise alone'));
readout = @() string(one(findobj(f, 'Type', 'uilabel'), 'detect readout', @(x) contains(string(x.Text), ' spots')).Text);
r1 = readout();
assert(contains(r1, 'auto ≤ 1% noise'), 'the readout should give the target: "%s"', r1);
thrOf = @(r) str2double(regexp(r, 'thr ([\d.]+)', 'tokens', 'once'));
sa.Value = 5; sa.ValueChangedFcn(sa, struct('Value', 5)); drawnow;
r5 = readout();
assert(thrOf(r5) < thrOf(r1), 'a higher noise share should lower the threshold (%g -> %g)', thrOf(r1), thrOf(r5));
assert(numel(findobj(axH, 'Type', 'histogram')) == 2, 'the histogram should draw spots and noise');
fprintf('app: Auto shows its spinner, spots against noise, and thr %g -> %g from 1%% to 5%%\n', thrOf(r1), thrOf(r5));
fprintf('PASS spt_auto_threshold_smoke\n');
end

function [q, isT, hitT, nTruth] = scoreAll(stk, truth, diam, px, flo)
q = []; isT = []; hitT = []; nTruth = 0;
for t = 1:size(stk, 3)
    xy = spt_detect(double(stk(:,:,t)), diam, px, flo);
    tr = truth(truth.page == t, :); nTruth = nTruth + height(tr);
    it = false(size(xy, 1), 1); ht = zeros(height(tr), 1);
    if ~isempty(tr) && ~isempty(xy)
        d = hypot(xy(:,1) - tr.x', xy(:,2) - tr.y');
        it = any(d <= 1.5, 2);
        for j = 1:height(tr), m = d(:,j) <= 1.5; if any(m), ht(j) = max(xy(m,3)); end, end
    end
    q = [q; xy(:,3)]; isT = [isT; it]; hitT = [hitT; ht]; %#ok<AGROW>
end
end

function h = one(hs, what, test)
if nargin >= 3, hs = hs(arrayfun(@(x) safe(test, x), hs)); end
assert(~isempty(hs), 'could not find the %s', what);
h = hs(1);
end
function tf = safe(test, x), try, tf = logical(test(x)); catch, tf = false; end, end
function y = tern(c, a, b), if c, y = a; else, y = b; end, end
