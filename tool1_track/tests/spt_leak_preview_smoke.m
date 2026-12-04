function spt_leak_preview_smoke()
%SPT_LEAK_PREVIEW_SMOKE  The Detect tab shows a movie with a leak as the run will detect it.
%
% WHAT IS ASSERTED, on a simulated movie with still lobes on the EVEN frames and a line (a ridge) on
% every frame:
%   1. "THR FROM" KEEPS THE FRAME NUMBERS. Pooling the threshold from the odd frames, with the
%      gates on the even ones, pools the odd frames with no gate - as the run detects them. It used
%      to renumber the odd frames 1,2,3... and so ridge-test every other one.
%   2. THE SPOTS / FRAME TRACE COUNTS BOTH PARITIES. Its frames come in neighbouring pairs, so every
%      four samples hold both parities. (Evenly spaced single frames can sit on one parity for
%      hundreds of frames: 120 of 7860 frames are 66 apart.)
%   3. THE TRACE COUNTS AS THE RUN DETECTS: on an even frame, the leak subtracted, the ridge test and
%      the raised bar; on an odd frame, plain detection. Its cache of the leak gives the same counts
%      as a fresh call, at another threshold too.
%   4. THE APP: with leak on, the preview of an even frame draws the subtracted image and says so;
%      an odd frame is drawn as it is. With the gates on one parity, the trace is one line per
%      parity, with a legend; with the gates on every frame, one line.
% Synthetic data in tempdir; reads no real dataset.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

H = 128; W = 128; nP = 200; diam = 0.5;
[stk, ~, info] = spt_simulate(struct('H', H, 'W', W, 'nPages', nP, 'cycle', [nP 0], 'seed', 7, 'density', 0.25));
px = info.pxUm;
rng(3);
lobes = [30 30; 30 95; 64 64; 95 30; 95 95];
[X, Y] = meshgrid(1:W, 1:H);
leak = zeros(H, W);
for k = 1:size(lobes, 1), leak = leak + 250 * exp(-((X - lobes(k,1)).^2 + (Y - lobes(k,2)).^2) / (2 * 2.2^2)); end
line_ = 120 * exp(-(Y - 115).^2 / (2 * 1.2^2)) .* (X > 10 & X < 118);   % a ridge, on every frame
stk = double(stk);
for p = 1:nP
    stk(:,:,p) = stk(:,:,p) + line_ + sqrt(line_) .* randn(H, W);
    if mod(p, 2) == 0, stk(:,:,p) = stk(:,:,p) + leak + sqrt(leak) .* randn(H, W); end
end
stk = uint16(max(stk, 0));
P = fullfile(tempdir, sprintf('spt_leakprev_%d', feature('getpid')));
if isfolder(P), rmdir(P, 's'); end
mkdir(fullfile(P, 'spt')); cleanup = onCleanup(@() rmdir(P, 's'));
mov = fullfile(P, 'spt', 'leakcell.tif');
for p = 1:nP, imwrite(stk(:,:,p), mov, 'WriteMode', tern(p == 1, 'overwrite', 'append')); end

%% (1) thr from keeps the frame numbers
qOddGated = spt_pool_quality(mov, diam, px, 40, struct('ridgeMax', 2, 'bleedFrames', 'even', 'parity', 'odd'));
qOdd      = spt_pool_quality(mov, diam, px, 40, struct('parity', 'odd'));
assert(isequal(qOddGated, qOdd), 'thr from odd with the gates on even should pool the odd frames ungated');
qEvenG    = spt_pool_quality(mov, diam, px, 40, struct('ridgeMax', 2, 'bleedFrames', 'even', 'parity', 'even'));
qEvenAll  = spt_pool_quality(mov, diam, px, 40, struct('ridgeMax', 2, 'bleedFrames', 'all', 'parity', 'even'));
assert(isequal(qEvenG, qEvenAll), 'thr from even with the gates on even should ridge-test every even frame');
qRenum    = spt_pool_quality(mov, diam, px, 40, struct('ridgeMax', 2, 'bleedFrames', 'even', 'stride', 2, 'offset', 0));
assert(numel(qRenum) < numel(qOdd), ['the fixture should show the old renumbering: the line on the odd ' ...
    'frames is ridge-tested on every other one of them (%d vs %d candidates)'], numel(qRenum), numel(qOdd));
fprintf('thr from odd: %d candidates, none ridge-tested (renumbered, as before: %d)\n', numel(qOdd), numel(qRenum));

%% (2) both parities, (3) as the run detects
thr = prctile(qOdd, 70);
[F0, C0] = spt_count_per_frame(mov, diam, px, thr, 40);
for k = 1:numel(F0) - 3
    assert(numel(unique(mod(F0(k:k+3), 2))) == 2, 'samples %d-%d hold one parity only', F0(k), F0(k+3));
end
o = struct('detOpts', struct('ridgeMax', 2), 'bleedFrames', 'even', 'bleedBg', 'median');
[F1, C1, cache] = spt_count_per_frame(mov, diam, px, thr, 40, o);
assert(isequal(F1, F0), 'the sampled frames should not depend on the options');
[rp, cf] = spt_tiff_pages(mov); c1 = onCleanup(cf);
isB = mod(1:nP, 2) == 0;
BG = spt_bleed_bg('init', rp, 1:nP, isB);
tE = F1(find(mod(F1, 2) == 0, 1, 'last')); tO = F1(find(mod(F1, 2) == 1, 1, 'last'));
raw = double(rp(tE));
[img, m] = spt_bleed_bg('frame', BG, tE, raw);
[xy, shp] = spt_detect(img, diam, px, thr, struct('ridgeMax', 2));
xy = spt_bleed_bg('gate', xy, shp, [], double(single(m)), thr, []);
assert(C1(F1 == tE) == size(xy, 1), 'even frame %d: the trace counts %d, detection as the run gives %d', tE, C1(F1 == tE), size(xy, 1));
nO = size(spt_detect(double(rp(tO)), diam, px, thr), 1);
assert(C1(F1 == tO) == nO, 'odd frame %d: the trace counts %d, plain detection gives %d', tO, C1(F1 == tO), nO);
isE = mod(F1, 2) == 0;
assert(all(ismember(F1(isE), cache.frames)) && ~any(ismember(F1(~isE), cache.frames)), ...
    'the cache should hold the leak of the even frames only');
assert(mean(C1(isE)) < mean(C0(isE)), 'the leak and the ridge test should lower the even frames'' count');
o.cache = cache;
[~, C2] = spt_count_per_frame(mov, diam, px, thr, 40, o);
assert(isequal(C2, C1), 'the cached leak gave different counts');
o.cache = cache; [~, C3] = spt_count_per_frame(mov, diam, px, 1.3*thr, 40, o);
o.cache = [];    [~, C4] = spt_count_per_frame(mov, diam, px, 1.3*thr, 40, o);
assert(isequal(C3, C4), 'at another threshold the cached leak gave different counts');
fprintf('trace: pairs of frames; even %.1f -> %.1f spots with the leak and ridge; cache gives the same counts\n', ...
    mean(C0(isE)), mean(C1(isE)));

%% (4) the app
f = spt_app(); f.Visible = 'off'; closer = onCleanup(@() delete(f));
ef = findobj(f, 'Type', 'uieditfield');
h = ef(arrayfun(@(e) contains(string(e.Placeholder), 'single-particle .tif'), ef));
h(1).Value = fullfile(P, 'spt'); if ~isempty(h(1).ValueChangedFcn), h(1).ValueChangedFcn(h(1), struct()); end
bs = findobj(f, 'Type', 'uibutton');
b = bs(arrayfun(@(x) strcmp(string(x.Text), 'Scan'), bs)); b(1).ButtonPushedFcn(b(1), struct()); drawnow;
setv = @(tag, v) feval(@(c) c.ValueChangedFcn(c, struct('Value', v)), setget(findobj(f, 'Tag', tag), v));
setv('ridgeMax', 2); setv('bleedFrames', 'even'); setv('bleedBg', 'median'); drawnow;
eNum = one(findobj(f, 'Type', 'uinumericeditfield'), 'frame number', @(e) contains(string(e.Tooltip), 'Jump straight'));
ax = one(findobj(f, 'Type', 'axes'), 'Detect preview', @(a) contains(string(a.Title.String), 'spots'));
axR = one(findobj(f, 'Type', 'axes'), 'spots / frame trace', @(a) contains(string(a.Title.String), 'spots / frame'));
goFrame = @(t) feval(@(e) e.ValueChangedFcn(e, struct('Value', t)), setget(eNum, t));
lobePx = sub2ind([H W], lobes(:,2), lobes(:,1));
cd_ = @() double(one(findobj(ax, 'Type', 'image'), 'frame image').CData);
goFrame(100); drawnow; ttl = char(strjoin(string(ax.Title.String), ' ')); onSub = cd_();
assert(contains(ttl, 'leak subtracted'), 'an even frame with leak on should say so: "%s"', ttl);
goFrame(101); drawnow; ttl = char(strjoin(string(ax.Title.String), ' ')); oddOn = cd_();
assert(~contains(ttl, 'leak subtracted'), 'an odd frame should not say so: "%s"', ttl);
tr = char(strjoin(string(axR.Title.String), ' '));
nLines = numel(findobj(axR, 'Type', 'line'));
assert(contains(tr, 'odd') && contains(tr, 'even') && nLines == 2 && ~isempty(axR.Legend) && ...
    any(contains(string(axR.Legend.String), 'even (gated)')), ...
    'gates on the even frames: the trace should be one line per parity with a legend ("%s", %d lines)', tr, nLines);
setv('bleedBg', 'off'); drawnow;
goFrame(100); drawnow; onRaw = cd_();
goFrame(101); drawnow; oddOff = cd_();
assert(isequal(oddOn, oddOff), 'an odd frame should be drawn the same with leak on and off');
assert(mean(onSub(lobePx)) < mean(onRaw(lobePx)) - 0.05, ...
    'the even frame''s lobes should be fainter in the subtracted view (%.2f vs %.2f)', mean(onSub(lobePx)), mean(onRaw(lobePx)));
setv('bleedFrames', 'all'); drawnow;
nLines = numel(findobj(axR, 'Type', 'line'));
assert(nLines == 1 && (isempty(axR.Legend) || strcmp(axR.Legend.Visible, 'off')), ...
    'gates on every frame: the trace should be one line, no legend (%d lines)', nLines);
fprintf('app: the preview draws the subtracted even frame; the trace is one line per parity when the gates are on one\n');
fprintf('PASS spt_leak_preview_smoke\n');
end

function h = setget(h, v)
h = h(1); h.Value = v;
end
function h = one(hs, what, test)
if nargin >= 3, hs = hs(arrayfun(@(x) safe(test, x), hs)); end
assert(~isempty(hs), 'could not find the %s', what);
h = hs(1);
end
function tf = safe(test, x), try, tf = logical(test(x)); catch, tf = false; end, end
function y = tern(c, a, b), if c, y = a; else, y = b; end, end
