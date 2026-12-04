function [thr, A] = spt_auto_threshold(sptPath, diamUm, pxUm, target, opts)
%SPT_AUTO_THRESHOLD  The detection threshold at which a chosen share of the spots are noise.
%
% IN PLAIN WORDS
%   Most candidate spots in a frame are noise, so "keep the top X%" lets in more noise where there
%   are fewer molecules, and two cells at the same Top % end up with different shares of false
%   spots. This sets the threshold from the noise instead: the lowest threshold at which no more
%   than a chosen share of the spots (1% by default) are noise. Every cell then has the same share.
%   1. NOISE ALONE, MEASURED IN EACH FRAME. The frame's smooth background is kept, and the rest is
%      replaced by random noise with the spread measured in each 16 x 16 block of that frame (from
%      neighbouring-pixel differences, away from clear spots) - so it is higher over bright regions
%      and leaks, as the real noise is - but with no molecules in it. That frame goes through the
%      same detection as the real one: the same leak subtraction, ridge and width tests, and raised
%      bar. Its spots are false by construction.
%   2. THE THRESHOLD is the lowest one at which the noise spots per frame, divided by the real spots
%      per frame, stays at or under the target.
%   3. A CHECK comes with it: neighbours. A real molecule is almost always found again within 3 px
%      in the next or previous frame; a noise spot only by chance. The share of spots with a
%      neighbour - for the real spots, for the noise spots, and by chance from the density - says
%      how far to trust it. In a two-colour stack the neighbouring frame is the other colour.
%   On simulated movies (spt_simulate, 300 frames, the truth known), at 1%:
%     movie                  share real: estimated / actual    F1: this / best / Top 40%
%     default                         0.990 / 0.993            0.964 / 0.965 / 0.902
%     sparse (0.1 per um2)            0.990 / 0.985            0.983 / 0.986 / 0.488
%     dense (1.0 per um2)             0.990 / 0.997            0.923 / 0.923 / 0.616
%     leak on alternate frames        0.990 / 0.993            0.950 / 0.950 / 0.748
%     dim (150 photons)               0.990 / 0.991            0.744 / 0.827 / 0.824
%     bright uneven background        0.990 / 0.964            0.722 / 0.783 / 0.677
%   In the last two the best F1 accepts 5-8 false spots a frame. In the last, background bumps the
%   size of a spot are taken for molecules, which the noise model cannot know.
%
% HOW TO CALL IT
%   [thr, A] = spt_auto_threshold(sptPath, diamUm, pxUm, target, opts)
%   [thr, A] = spt_auto_threshold(A, target)          % another target from the same measurement
%   target: the share of spots that may be noise (0.01 = 1%); with opts.targetMode = 'perFrame',
%   noise spots per frame instead.
%
% EXAMPLE
%   [thr, A] = spt_auto_threshold('cell1_spt12.tif', 0.5, 0.108, 0.01, ...
%       struct('detOpts', struct('ridgeMax', 2), 'bleedFrames', 'even', 'bleedBg', 'median'));
%   fprintf('thr %.1f: %.0f spots a frame, %.2f of them noise\n', thr, A.realPerFrame, A.fpPerFrame);
%
% -------------------------------------------------------------------------------------------------
% DETAILS
% -------------------------------------------------------------------------------------------------
% opts (all optional): .stride .offset (de-interleave), .detOpts (.ridgeMax .sizeMax, on the gate
% frames; the alignment test needs each frame's organelle skeleton and is left out), .bleedFrames
% ('all'|'odd'|'even'), .bleedBg ('off'|'median'), .bleedBgOpts, .parity (count false spots on these
% frames only: the Detect tab's "thr from"), .nPairs (pairs of neighbouring frames sampled, 20),
% .nSampleTrace (120: the pairs are a subset of the spots / frame trace's, so they share .cache),
% .cache (spt_bleed_bg's leak cache), .nNull (noise frames per frame, 2), .targetMode
% ('fraction' | 'perFrame').
%
% Detection keeps a peak when its DoG quality clears the threshold, after suppressing weaker peaks
% within 2 px, and the leak gate keeps it when quality / mult clears it. So one detection at a low
% floor (2 MADs of the frame's DoG) gives the exact set of spots for every higher threshold, and
% the threshold is read off the pooled noise qualities without detecting again.
%
% A: .thr .target .targetMode .fpPerFrame (noise spots per frame at thr) .realPerFrame (spots per
%    frame at thr) .realFrac (1 - noise / spots),
%    .partnerReal .partnerNoise .partnerChance (shares with a neighbour within .partnerPx, at
%    .partnerFrac x thr in the next or previous frame), .atFloor (true if the target could not be
%    reached above the detection floor), .frames, .counted, and per frame .realQ/.realXY and
%    .nullQ/.nullXY (quality / mult and position), .floor, .nNull, .size, .cache.
% What it cannot see: false spots that are not noise, such as leftover leak where the mitochondria
% moved between the frames of the median. The neighbour check is the place they would show.
if isstruct(sptPath)
    A = sptPath; thr = A.thr; if nargin >= 2, A = pick(A, diamUm); thr = A.thr; end
    return
end
if nargin < 4 || isempty(target), target = 0.01; end
if nargin < 5 || ~isstruct(opts), opts = struct(); end
stride  = max(1, round(getf(opts, 'stride', 1)));
offset  = max(0, round(getf(opts, 'offset', 0)));
dOpts   = getf(opts, 'detOpts', struct());
bleedOn = lower(char(getf(opts, 'bleedFrames', 'all')));
useLeak = strcmpi(getf(opts, 'bleedBg', 'off'), 'median');
bgOpts  = getf(opts, 'bleedBgOpts', struct());
parity  = lower(char(getf(opts, 'parity', 'all')));
nPairs  = getf(opts, 'nPairs', 20);
nTrace  = getf(opts, 'nSampleTrace', 120);
nNull   = max(1, round(getf(opts, 'nNull', 2)));
cache   = getf(opts, 'cache', []);
tMode   = lower(char(getf(opts, 'targetMode', 'fraction')));

info = imfinfo(sptPath);
pages = (offset+1) : stride : numel(info);
nfr = numel(pages);
if nfr < 2, error('spt_auto_threshold:short', 'Needs at least 2 frames (%s has %d).', sptPath, nfr); end
% the same pairs as spt_count_per_frame's trace, every few of them
base = unique(round(linspace(1, nfr - 1, max(1, floor(min(nTrace, nfr) / 2)))));
base = base(unique(round(linspace(1, numel(base), min(nPairs, numel(base))))));
frames = unique([base, base + 1]);
isGate = arrayfun(@(t) gateThis(bleedOn, t), frames);
counted = arrayfun(@(t) gateThis(parity, t), frames);
gOpts = struct('shape', false);
if isfield(dOpts, 'ridgeMax'), gOpts.ridgeMax = dOpts.ridgeMax; end
if isfield(dOpts, 'sizeMax'),  gOpts.sizeMax  = dOpts.sizeMax;  end
dPx = diamUm / pxUm;
med = 2 * round(2 * dPx) + 1;                       % background: median over ~4 spot diameters

rs = rng; rcl = onCleanup(@() rng(rs)); rng(1, 'twister');   % the same noise every time
[readPage, closeMovie] = spt_tiff_pages(sptPath);
c0 = onCleanup(closeMovie);
if useLeak
    cache = spt_bleed_bg('cacheopen', cache, readPage, pages, arrayfun(@(t) gateThis(bleedOn, t), 1:nfr), ...
        bgOpts, sprintf('%s|%d|%d|%s', sptPath, stride, offset, bleedOn));
else
    cache = [];
end
n = numel(frames);
realQ = cell(1, n); realXY = cell(1, n); nullQ = cell(1, n); nullXY = cell(1, n); flo = zeros(1, n);
for i = 1:n
    img = double(readPage(pages(frames(i))));
    mult = [];
    if useLeak && isGate(i), [img, mult, cache] = spt_bleed_bg('cacheframe', cache, frames(i), img); end
    o = struct('shape', false); if isGate(i), o = gOpts; end
    dog = spt_dog(img, diamUm, pxUm);
    md = median(dog(:)); flo(i) = md + 2 * 1.4826 * median(abs(dog(:) - md));
    [realXY{i}, realQ{i}, rawQ] = detectAt(img, diamUm, pxUm, flo(i), o, mult);
    bg = imgaussfilt(medfilt2(img, [med med], 'symmetric'), med / 4);
    qn = cell(1, nNull); xn = cell(1, nNull);
    for r = 1:nNull
        nz = noiseLike(img, 16, realXY{i}, rawQ, flo(i), max(2, round(dPx)));
        [xn{r}, qn{r}] = detectAt(bg + nz, diamUm, pxUm, flo(i), o, mult);
    end
    nullQ{i} = qn; nullXY{i} = xn;
end
cache = spt_bleed_bg('cacheclose', cache);
A = struct('frames', frames, 'counted', counted, 'realQ', {realQ}, 'realXY', {realXY}, ...
    'nullQ', {nullQ}, 'nullXY', {nullXY}, 'floor', flo, 'nNull', nNull, 'size', [info(1).Height info(1).Width], ...
    'partnerPx', 3, 'partnerFrac', 0.6, 'targetMode', tMode, 'cache', cache);
A = pick(A, target);
thr = A.thr;
end

% -------------------------------------------------------------------------------------------------
function A = pick(A, target)
c = find(A.counted);
qn = []; qr = [];
for i = c, qn = [qn; vertcat(A.nullQ{i}{:})]; qr = [qr; A.realQ{i}]; end %#ok<AGROW>
nF = numel(c) * A.nNull;                             % noise frames
nR = numel(c);                                       % real frames
fl = max(A.floor(c));
cand = sort(unique([qn(qn > fl); fl]), 'descend');   % the threshold only matters at noise values
fpAt = @(t) nnz(qn >= t) / nF;
rAt  = @(t) nnz(qr >= t) / nR;
% at a threshold just above cand(k): noise and real spots strictly above cand(k), all at once
fpK = (numel(qn) - countLE(qn, cand)) / nF;
rK  = (numel(qr) - countLE(qr, cand)) / nR;
if strcmp(A.targetMode, 'perframe'), okK = fpK <= target;
else, okK = fpK <= target * rK; end
% walking down from the top, the last threshold before the target is first broken
bad = find(~okK, 1);
atFloor = false;
if isempty(bad), thr = fl; atFloor = true;
elseif bad == 1, thr = cand(1) * (1 + 1e-9) + 1e-9;
else, thr = cand(bad - 1) * (1 + 1e-9) + 1e-9;
end
A.thr = thr; A.target = target; A.atFloor = atFloor;
A.fpPerFrame = fpAt(thr);
A.realPerFrame = rAt(thr);
A.realFrac = max(0, 1 - A.fpPerFrame / max(A.realPerFrame, eps));
% neighbours: within partnerPx in the next or previous sampled frame, at partnerFrac x thr
fr = A.frames; hit = [0 0]; tot = [0 0]; dens = 0; nd = 0;
r2 = A.partnerPx^2;
for i = 1:numel(fr)
    nb = find(abs(fr - fr(i)) == 1);
    if isempty(nb), continue; end
    P = [];
    for j = nb, P = [P; A.realXY{j}(A.realQ{j} >= A.partnerFrac * thr, :)]; end %#ok<AGROW>
    dens = dens + size(P, 1) / numel(nb); nd = nd + 1;
    sets = {A.realXY{i}(A.realQ{i} >= thr, :), vertcat(A.nullXY{i}{:})};
    qs = vertcat(A.nullQ{i}{:}); sets{2} = sets{2}(qs >= thr, :);
    for s = 1:2
        X = sets{s}; if isempty(X), continue; end
        tot(s) = tot(s) + size(X, 1);
        if isempty(P), continue; end
        d2 = (X(:,1) - P(:,1)').^2 + (X(:,2) - P(:,2)').^2;
        hit(s) = hit(s) + nnz(any(d2 <= r2, 2));
    end
end
A.partnerReal = hit(1) / max(tot(1), 1);
A.partnerNoise = hit(2) / max(tot(2), 1);
A.partnerChance = 1 - exp(-(dens / max(nd, 1)) / prod(A.size) * pi * r2);
end

function n = countLE(v, x)
% how many of v are <= each x
n = zeros(size(x));
if isempty(v), return; end
[u, ~, j] = unique(v(:));
cum = cumsum(accumarray(j, 1));
b = discretize(x, [-Inf; u; Inf]);
m = b >= 2; n(m) = cum(b(m) - 1);
end

function [xy, qe, q] = detectAt(img, diamUm, pxUm, flo, o, mult)
% every spot above the floor, with its quality divided by the leak's raised bar at its pixel
[xy, ~] = spt_detect(img, diamUm, pxUm, flo, o);
qe = zeros(0, 1); q = zeros(0, 1);
if isempty(xy), xy = zeros(0, 2); return; end
q = xy(:, 3); qe = q;
if ~isempty(mult)
    [H, W] = size(mult);
    ii = sub2ind([H W], min(H, max(1, round(xy(:,2)))), min(W, max(1, round(xy(:,1)))));
    qe = qe ./ mult(ii);
end
xy = xy(:, 1:2);
end

function out = noiseLike(img, bs, xy, q, flo, rPx)
% Noise with the frame's own local spread and no molecules. The spread is measured in bs x bs
% blocks as the robust SD (MAD) of the difference between neighbouring pixels, divided by sqrt 2:
% a background that changes smoothly cancels in the difference, and the pixels within rPx of a
% clear spot (quality above 2 x the floor) are left out. That precision matters: false spots fall
% off so steeply with the threshold that 10% too much noise predicts ~8x too many of them.
% (Shuffling the block's own pixels kept the molecules' photons in their block, which then stood
% out as a spot itself: 1 false spot a frame predicted where simulated movies had 0.01.)
[H, W] = size(img);
d = nan(H, W);
d(:, 1:W-1) = (img(:, 2:W) - img(:, 1:W-1)) / sqrt(2);
m = false(H, W);
c = xy(q >= 2 * flo, :);
if ~isempty(c)
    m(sub2ind([H W], min(H, max(1, round(c(:,2)))), min(W, max(1, round(c(:,1)))))) = true;
    m = imdilate(m, strel('disk', rPx, 0));
end
nby = ceil(H / bs); nbx = ceil(W / bs);
by = ceil((1:H)' / bs); bx = ceil((1:W) / bs);
b = (bx - 1) * nby + by;
ok = ~m & ~isnan(d);
okAll = ~isnan(d);
sdb = zeros(nby * nbx, 1);
for k = 1:nby * nbx
    v = d(b == k & ok);
    if numel(v) < 0.25 * bs^2, v = d(b == k & okAll); end   % a block full of spots: use all of it
    if isempty(v), continue; end
    sdb(k) = 1.4826 * median(abs(v - median(v)));
end
sd = imresize(reshape(sdb, nby, nbx), [H W], 'bilinear');
out = max(sd, eps) .* randn(H, W);
end

function tf = gateThis(which, t)
switch which
    case 'odd',  tf = mod(t, 2) == 1;
    case 'even', tf = mod(t, 2) == 0;
    otherwise,   tf = true;
end
end

function v = getf(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
