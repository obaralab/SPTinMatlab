function [frames, counts, cache] = spt_count_per_frame(sptPath, diamUm, pxUm, thrAbs, nSample, opts)
%SPT_COUNT_PER_FRAME  Spots per frame over frames sampled through the movie, found as the run finds them.
%
%   [frames, counts] = spt_count_per_frame(sptPath, diamUm, pxUm, thrAbs, nSample)
%   [frames, counts, cache] = spt_count_per_frame(sptPath, diamUm, pxUm, thrAbs, nSample, opts)
%
% Drives the "spots / frame" trace in the Detect tab, so the threshold's stability across the movie
% is visible at a glance. Uses the same absolute threshold (thrAbs, from the top-percentile tuner)
% as the live preview.
%
% WHICH FRAMES. nSample frames as PAIRS of neighbours (t, t+1) spread over the movie, so both
% parities of an interleaved stack are counted all the way through. Single frames spaced evenly
% could not do that: 120 of 7860 frames are 66 apart, an even step, so the samples stayed on one
% parity for ~1600 frames at a time and the trace showed steps that were only the parity changing.
%
% THE SAME DETECTION AS THE RUN. opts (all optional):
%   .stride .offset  de-interleave: frame t is page offset+1+(t-1)*stride (frames are what is
%                    returned, numbered as the Frame slider numbers them)
%   .detOpts         .ridgeMax .sizeMax, applied on the gate frames (the alignment test needs the
%                    organelle skeleton of every frame and is left out of the trace)
%   .bleedFrames     'all'|'odd'|'even': the frames the gates and the leak subtraction apply to
%   .bleedBg         'off'|'median': take the organelle's leak out first (spt_bleed_bg)
%   .bleedBgOpts     .halfWin .step, as the run
%   .cache           the third output of an earlier call on the same movie and settings (or of
%                    spt_auto_threshold: they share it). The leak of a sampled frame is a median over
%                    ~100 pages; the cache keeps it, so changing the threshold or the gates recounts
%                    in a fraction of a second.
if nargin < 5 || isempty(nSample), nSample = 120; end
if nargin < 6 || ~isstruct(opts), opts = struct(); end
stride  = max(1, round(getf(opts, 'stride', 1)));
offset  = max(0, round(getf(opts, 'offset', 0)));
dOpts   = getf(opts, 'detOpts', struct());
bleedOn = lower(char(getf(opts, 'bleedFrames', 'all')));
useLeak = strcmpi(getf(opts, 'bleedBg', 'off'), 'median');
bgOpts  = getf(opts, 'bleedBgOpts', struct());
cache   = getf(opts, 'cache', []);

info = imfinfo(sptPath);
pages = (offset+1) : stride : numel(info);
nfr = numel(pages);
if nfr == 0, frames = zeros(1,0); counts = zeros(1,0); cache = []; return; end
if nfr == 1
    frames = 1;
else
    nPairs = max(1, floor(min(nSample, nfr) / 2));
    base = unique(round(linspace(1, nfr - 1, nPairs)));
    frames = unique([base, base + 1]);
end
isGate = arrayfun(@(t) gateThis(bleedOn, t), frames);
gOpts = struct();
if isfield(dOpts, 'ridgeMax'), gOpts.ridgeMax = dOpts.ridgeMax; end
if isfield(dOpts, 'sizeMax'),  gOpts.sizeMax  = dOpts.sizeMax;  end

[readPage, closeMovie] = spt_tiff_pages(sptPath);
c0 = onCleanup(closeMovie);
if useLeak
    cache = spt_bleed_bg('cacheopen', cache, readPage, pages, arrayfun(@(t) gateThis(bleedOn, t), 1:nfr), ...
        bgOpts, sprintf('%s|%d|%d|%s', sptPath, stride, offset, bleedOn));
else
    cache = [];
end
counts = zeros(size(frames));
for i = 1:numel(frames)
    im = double(readPage(pages(frames(i))));
    mult = [];
    if useLeak && isGate(i), [im, mult, cache] = spt_bleed_bg('cacheframe', cache, frames(i), im); end
    o = struct(); if isGate(i), o = gOpts; end
    [xy, shp] = spt_detect(im, diamUm, pxUm, thrAbs, o);
    xy = spt_bleed_bg('gate', xy, shp, [], mult, thrAbs, []);
    counts(i) = size(xy, 1);
end
cache = spt_bleed_bg('cacheclose', cache);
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
