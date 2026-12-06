function [xy, dens, dthr, stats, dbg] = cs_detect(rawCounts, erMask, sig, method, p)
%CS_DETECT  Detect contact-site candidate peaks in a window's localization-count image.
%
% IN PLAIN WORDS
%   Finds candidate contact sites in one window's density image: places where molecules gather more
%   than chance would allow. It smooths the image, sets a threshold that a random scatter of the same
%   number of molecules would almost never reach (cs_mc_threshold), and makes each region above it that
%   lies on the ER a candidate. Touching peaks are split and tiny specks dropped. It returns the centre
%   of each candidate and statistics about it.
%
% HOW TO CALL IT
%   [xy, dens, threshold, stats] = cs_detect(counts, erMask, sigmaPx, method, p)
%   method: 'peaks' | 'ermc' | 'local' | 'relative'
%
% EXAMPLE
%   [xy, dens] = cs_detect(counts, erMaskOnGrid, 2, 'ermc', struct('alpha', 0.01));
%   imagesc(dens); axis image; hold on; plot(xy(:,1), xy(:,2), 'r+')   % the candidates
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   [xy, dens, dthr, stats] = cs_detect(rawCounts, erMask, sig, method, p)
%
% Confines detection to the ER footprint (erMask) and returns sub-pixel peak centroids + per-site
% stats. Used by the windowed contact-site picker.
%
% INPUT
%   rawCounts : [H x W] localization-count image (from cs_window_density; row=y, col=x).
%   erMask    : [H x W] logical ER support at the SAME grid resolution. Detection is restricted to it
%               (a site must sit on the ER). Pass [] / true(size) to detect over the whole FOV.
%   sig       : Gaussian sigma (px) for the detection-scale smoothing. The pipeline uses 2, the
%               scale the advisor's own density was built at (60 nm at a 30 nm bin); it used to
%               default to 8, which is wider than a contact site.
%   method    : 'peaks' | 'ermc' | 'local' | 'relative'.
%               'peaks' (the picker's default since 2026-12-05): every local maximum of the density
%               at least peakK x the median density over the VISITED support - the pixels the
%               molecules actually reached (the occupancy blurred at visitSigPx, above 0.05), not
%               the whole mask. The visited set does not follow the detection sigma: blurred at 8 px,
%               an isolated occupied bin falls to 0.0025 and almost nothing counts as visited.
%               Maxima closer than peakSepPx keep the higher one. A site's footprint is the disc of
%               radius peakSepPx around its maximum; that is what nLocs and the picker's distinct-
%               track gate count. Checked against an advisor's 307 hand-picked VAPB sites (24 cells,
%               the same 30 nm / sigma 60 nm map): 99% sit on such a maximum; with at least 2 tracks
%               per site, peakK = 6 finds 92% of the hand sites that have 2+ tracks, and the cut
%               chosen on 23 cells transferred to the 24th unchanged. A ratio to the VISITED median
%               does not move with the mask: a filled or ER-wide support adds unvisited pixels and
%               lowers the median, which is why minEnrich on the same sites came out 25-32x.
%   dbg       : (5th output) the intermediates — .bwThr (above threshold AND in the support),
%               .bwOpen (after the minArea speck removal), .L (labelled regions after splitting),
%               .dthr, .bgMed, .minArea. For callers that must explain why a particular pixel did
%               not become a site; deriving that from a second copy of the gate chain is how an
%               explanation comes to disagree with the detection it claims to explain.
%   p         : struct of knobs:
%       alpha (0.01), M (100), minArea (3 px), localSig (40), localK (1.6), relFrac (0.5)
%       peakK (6), peakSepPx (5 = 150 nm at a 30 nm bin), visitSigPx (2 = 60 nm) - 'peaks' only
%       Dthr        — caller-supplied cached MC cutoff (skips re-running the null)
%       nullMax     — the M Monte-Carlo peak maxima (for per-site p-values; from cs_mc_threshold)
%       splitPeaks  (true)  — marker-controlled watershed so two touching real peaks become two sites
%                             instead of one blob centroid at the saddle
%       minEnrich   (1.0)   — keep a peak only if peakDensity / ER-median-background >= this
%       minSiteLocs (0)     — keep a peak only if the localizations it encloses >= this
%       peakFrac    (0.80)  — the site centre is the weighted centroid of the pixels within this
%                             fraction of the region's own maximum, NOT of the whole region. See
%                             peakCentre: a whole-region centroid sat >half a site radius from the
%                             density peak on 22% of real sites.
%       splitProminence (0.30) — a dip must be this fraction of A REGION'S OWN height to split it.
%                             Was a single 0.15 of the whole window's range, which is set by the
%                             brightest blob and splits bright sites on trivial dips.
%       minSepPx    (sig)   — centres closer than this are one feature; the weaker is dropped. A
%                             smoothed image cannot resolve two peaks closer than its own sigma.
%
% OUTPUT
%   xy    : [K x 2] candidate centres in density pixels, [colX rowY], sub-pixel and ON THE PEAK.
%   dens  : imgaussfilt(rawCounts, sig) — the smoothed detection density.
%   dthr  : the scalar threshold used ([] for 'local', which thresholds per-pixel).
%   stats : [K x 1] struct — one per RETURNED site: .peak .pval .enrich .nLocs .areaPx .pixels
%           (.pixels = linear indices of the site footprint, so callers can map localizations to it).
%   dbg   : detection intermediates, so a caller can explain a near-miss without reimplementing any
%           of this. .bwThr .bwOpen .L .dthr .bgMed .minArea, plus the background reference:
%             .thrPix  what each pixel was compared against - scalar (ermc, relative) or MAP (local)
%             .bgPix   the reference the threshold was built from, where it differs: the window peak
%                      for relative, the sigma=40 local-background map for local, [] for ermc
%             .bgKind  'mc' | 'peak' | 'local' | 'visited'
%           .bgMed is a DIFFERENT number from all of these: the median density over the support,
%           which is the denominator of .enrich and is the same for every method.

if nargin < 3 || isempty(sig),    sig = 2;         end
if nargin < 4 || isempty(method), method = 'ermc'; end
if nargin < 5 || ~isstruct(p),    p = struct();    end
if nargin < 2 || isempty(erMask), erMask = true(size(rawCounts)); end
erMask = logical(erMask);
if ~isequal(size(erMask), size(rawCounts)), erMask = true(size(rawCounts)); end

dens = imgaussfilt(rawCounts, sig);
% WHAT EACH METHOD CALLS "BACKGROUND", recorded rather than left implicit. All three threshold the
% same smoothed density; they differ entirely in what they compare it AGAINST, and the reference is
% a scalar for two of them and a MAP for the third:
%
%   ermc     a Monte-Carlo null: the localizations re-scattered at random inside the support. The
%            reference is the (1-alpha) quantile of the null's PEAK densities — one number for the
%            whole window, and the only one of the three with a false-positive rate attached.
%   relative a fraction of THIS window's brightest pixel. Not a background at all: a bright site
%            raises the bar for every other site in the same window.
%   local    k x the pixel's OWN large-scale neighbourhood (a sigma=40 blur of the map), so the
%            threshold differs at every pixel and no single number describes it.
%
% thrPix is what each pixel was actually compared against: scalar for ermc/relative, a map for
% local. Before it existed, "below the local threshold %.3g" of an empty dthr printed nothing at
% all, which is the one method where the number is least guessable. bgPix is the reference the
% threshold was built from, where that differs from the threshold itself.
dthr = [];  thrPix = [];  bgPix = [];  bgKind = '';
switch lower(method)
    case 'ermc'
        dthr = getf(p,'Dthr',[]);   % caller may pass a precomputed (cached) cutoff to avoid re-running the MC
        if isempty(dthr), dthr = cs_mc_threshold(rawCounts, erMask, sig, getf(p,'alpha',0.01), getf(p,'M',100)); end
        bw = (dens > dthr) & erMask;
        thrPix = dthr; bgKind = 'mc';
    case 'relative'
        pk = max(dens(erMask)); if isempty(pk) || ~(pk>0), pk = max(dens(:)); end
        dthr = getf(p,'relFrac',0.5) * pk;
        bw = (dens > dthr) & erMask;
        thrPix = dthr; bgPix = pk; bgKind = 'peak';
    case 'local'
        bg = imgaussfilt(dens, getf(p,'localSig',40));      % large-scale local background
        k  = getf(p,'localK',1.6);
        bw = (dens > k * bg) & erMask;
        thrPix = k * bg; bgPix = bg; bgKind = 'local';
    case 'peaks'
        vis = visitedSupport(rawCounts, erMask, getf(p,'visitSigPx',2));
        bgV = median(dens(vis)); if ~(bgV > 0), bgV = eps; end
        dthr = getf(p,'peakK',6) * bgV;
        bw = (dens >= dthr) & vis;
        thrPix = dthr; bgPix = bgV; bgKind = 'visited';
    otherwise
        dthr = cs_mc_threshold(rawCounts, erMask, sig, getf(p,'alpha',0.01), getf(p,'M',100));
        bw = (dens > dthr) & erMask;
        thrPix = dthr; bgKind = 'mc';
end

% dbg carries the INTERMEDIATES so a caller can say WHY a given pixel is not a site without
% reimplementing any of this. Explaining a near-miss from a second copy of the gate chain is how the
% explanation and the detection drift apart, and an explanation that disagrees with the result is
% worse than none.
dbg = struct('bwThr',bw, 'bwOpen',[], 'L',[], 'dthr',dthr, 'bgMed',NaN, 'minArea',0, ...
             'thrPix',thrPix, 'bgPix',bgPix, 'bgKind',bgKind);
dbg.minArea = max(1, round(getf(p,'minArea',3)));
bw = bwareaopen(bw, dbg.minArea);                            % drop specks
dbg.bwOpen = bw;

if strcmpi(method, 'peaks')
    [xy, stats, dbg] = peakSites(dens, rawCounts, bw, erMask, p, dbg);
    return
end

% --- split touching peaks so two real maxima don't collapse into one centroid ---
if getf(p,'splitPeaks',true)
    L = cs_split_peaks(dens, bw, getf(p,'splitProminence',0.30));
else
    L = double(bwlabel(bw));
end
dbg.L = L;

% --- per-site stats + effect-size gate ---
bgMed = median(dens(erMask)); if ~(bgMed>0), bgMed = median(dens(bw)); end; if ~(bgMed>0), bgMed = eps; end
dbg.bgMed = bgMed;
nullMax   = getf(p,'nullMax',[]);
minEnrich = getf(p,'minEnrich',1.0);
minLocs   = getf(p,'minSiteLocs',0);
peakFrac = getf(p,'peakFrac',0.80);
rp = regionprops(L, dens, 'Area','MaxIntensity','PixelIdxList');
xy = zeros(0,2);
stats = struct('peak',{},'pval',{},'enrich',{},'nLocs',{},'areaPx',{},'pixels',{});
for i = 1:numel(rp)
    if isempty(rp(i).PixelIdxList) || rp(i).Area < 1, continue; end
    pk  = rp(i).MaxIntensity;
    enr = pk / bgMed;
    nl  = sum(rawCounts(rp(i).PixelIdxList));           % localizations enclosed by the footprint
    if enr < minEnrich || nl < minLocs, continue; end    % effect-size gate
    pv = NaN; if ~isempty(nullMax), pv = mean(nullMax >= pk); end
    c  = peakCentre(dens, rp(i).PixelIdxList, peakFrac);
    xy(end+1,:) = c;                                                                       %#ok<AGROW>
    stats(end+1) = struct('peak',pk,'pval',pv,'enrich',enr,'nLocs',nl, ...
                          'areaPx',rp(i).Area,'pixels',rp(i).PixelIdxList);                %#ok<AGROW>
end

% --- minimum separation: two maxima closer than the smoothing cannot be resolved ---------------
% A Gaussian-smoothed image cannot carry two independent peaks closer together than its own sigma;
% anything nearer is one feature the splitter cut in half. Keep the stronger of such a pair.
minSep = getf(p,'minSepPx', sig);
if minSep > 0 && size(xy,1) > 1
    [~, ord] = sort([stats.peak], 'descend');
    keep = false(1, numel(ord)); kept = zeros(0,2);
    for q = ord
        if isempty(kept) || all(hypot(kept(:,1)-xy(q,1), kept(:,2)-xy(q,2)) >= minSep)
            keep(q) = true; kept(end+1,:) = xy(q,:); %#ok<AGROW>
        end
    end
    xy = xy(keep,:); stats = stats(keep);
    dbg.nMerged = nnz(~keep);
end
end

% =========================================================================
function vis = visitedSupport(rawCounts, erMask, sig)
% Where the molecules actually went: the occupancy (any localization in a bin) blurred at sig
% (visitSigPx, 60 nm at the 30 nm bin, as calibrated), above 0.05, inside the support. Falls back to the occupancy alone when the two do
% not overlap (a mask from another frame or field), and to the support when nothing was seen at all.
occ = imgaussfilt(double(rawCounts > 0), sig) > 0.05;
vis = occ & erMask;
if ~any(vis(:)), vis = occ; end
if ~any(vis(:)), vis = erMask; end
end

% =========================================================================
function [xy, stats, dbg] = peakSites(dens, rawCounts, bw, erMask, p, dbg)
% 'peaks': one site per local maximum above the cut, the higher of two within peakSepPx kept, each
% with the disc of radius peakSepPx around it as its footprint. The effect-size gates (minEnrich,
% minSiteLocs) apply as for the other methods; enrich divides by the support median like theirs.
sep = max(1, getf(p,'peakSepPx',5));
% enr x divides by the support median as for every method. A support that is mostly unvisited (a
% filled cell outline over sparse ER) has a median of 0; the other methods then divide by the median
% ABOVE threshold, which puts half the sites under minEnrich 1. Here the visited median stands in.
bgMed = median(dens(erMask)); if ~(bgMed>0), bgMed = dbg.bgPix; end; if ~(bgMed>0), bgMed = eps; end
dbg.bgMed = bgMed;
nullMax = getf(p,'nullMax',[]); minEnrich = getf(p,'minEnrich',1.0); minLocs = getf(p,'minSiteLocs',0);
peakFrac = getf(p,'peakFrac',0.80);
[H, W] = size(dens);
pk = find(imregionalmax(dens) & bw);
[~, o] = sort(dens(pk), 'descend'); pk = pk(o);
[ry, rx] = ind2sub([H W], pk);
keep = true(numel(pk), 1);
for i = 1:numel(pk)
    if ~keep(i), continue; end
    near = hypot(rx - rx(i), ry - ry(i)) < sep;
    near(1:i) = false; keep(near) = false;
end
pk = pk(keep); rx = rx(keep); ry = ry(keep);
r = ceil(sep); [dx, dy] = meshgrid(-r:r, -r:r); inDisc = hypot(dx, dy) <= sep; dx = dx(inDisc); dy = dy(inDisc);
L = zeros(H, W);
xy = zeros(0,2);
stats = struct('peak',{},'pval',{},'enrich',{},'nLocs',{},'areaPx',{},'pixels',{});
for i = 1:numel(pk)
    cx = rx(i) + dx; cy = ry(i) + dy; ok = cx >= 1 & cx <= W & cy >= 1 & cy <= H;
    px = sub2ind([H W], cy(ok), cx(ok));
    v = dens(pk(i)); enr = v / bgMed; nl = sum(rawCounts(px));
    if enr < minEnrich || nl < minLocs, continue; end
    pv = NaN; if ~isempty(nullMax), pv = mean(nullMax >= v); end
    xy(end+1,:) = peakCentre(dens, px, peakFrac);                                          %#ok<AGROW>
    stats(end+1) = struct('peak',v,'pval',pv,'enrich',enr,'nLocs',nl,'areaPx',numel(px),'pixels',px); %#ok<AGROW>
    free = px(L(px) == 0); L(free) = numel(stats);
end
dbg.L = L;
end

% =========================================================================
function c = peakCentre(dens, px, frac)
%PEAKCENTRE  The site's centre, ANCHORED ON ITS PEAK.
% regionprops' WeightedCentroid is the centre of mass of the whole above-threshold region, and an
% ER contact site is rarely symmetric about its maximum — on real data that put 22% of centres more
% than half a site radius from the local density peak, which then propagates into every distance
% this pipeline measures from "the centre".
%
% Taking the single brightest pixel instead would be at the peak but would jitter by a whole pixel
% with the noise. So: the intensity-weighted centroid of the region's BRIGHT CORE, the pixels within
% frac of its own maximum. At the peak, and sub-pixel stable.
v = dens(px);
[pk, iMax] = max(v);
peakIdx = px(iMax);

% The core must be the lobe the PEAK is in. Taking every pixel above frac*pk regardless of where it
% sits puts the centroid in the saddle whenever a region holds two near-equal maxima the splitter
% did not separate — which is the very case this function exists to get right, and it measured
% WORSE than the whole-region centroid before this component step was added.
M = false(size(dens));
M(px(v >= frac*pk)) = true;
CC = bwconncomp(M, 8);
core = [];
for q = 1:CC.NumObjects
    if any(CC.PixelIdxList{q} == peakIdx), core = CC.PixelIdxList{q}; break; end
end
if isempty(core), core = peakIdx; end

[ry, rx] = ind2sub(size(dens), core);
w = double(dens(core)); w = w(:);
c = [sum(rx(:).*w)/sum(w), sum(ry(:).*w)/sum(w)];      % [colX rowY], as the caller expects
end

% =========================================================================
function L = cs_split_peaks(dens, bw, frac)
% Marker-controlled watershed: split merged above-threshold regions at their saddle points so each
% prominent local maximum becomes its own labelled region. A region with a single peak stays whole.
L = double(bwlabel(bw));
nB = max(L(:));
if nB < 1, return; end
% PROMINENCE PER REGION, not one number for the whole mask. A single h taken from the global
% density range is set by the brightest blob in the window: faint regions then never split (fine)
% while bright ones split on a dip that is trivial relative to their own height, which is how one
% site becomes two sitting on top of each other.
mk = false(size(bw));
for k = 1:nB
    reg = (L==k);
    v = dens(reg);
    hk = frac*(max(v)-min(v));                          % this region's own range
    if ~(hk>0), continue; end
    sub = dens; sub(~reg) = -Inf;
    mk = mk | (imregionalmax(imhmax(sub, hk)) & reg);
end
for k = 1:nB                                            % guarantee every blob has >= 1 marker
    reg = (L==k);
    if ~any(mk(reg))
        sub = dens; sub(~reg) = -Inf; [~,im] = max(sub(:)); mk(im) = true;
    end
end
I = -dens; I(~bw) = Inf;                                % watershed the inverted density, walled off outside bw
I = imimposemin(I, mk);                                 % basins ONLY at the markers
W = watershed(I); W(~bw) = 0;
L = double(W);
end

% -------------------------------------------------------------------------
function v = getf(s, f, d)
if isstruct(s) && isfield(s,f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
