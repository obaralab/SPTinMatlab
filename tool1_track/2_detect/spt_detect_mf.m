function [xy, shp, force, ext] = spt_detect_mf(img, diamUm, pxUm, thrHi, opts)
%SPT_DETECT_MF  Multi-frame detection, part 1: candidate spots in one frame, down to a LOWER threshold.
%
% IN PLAIN WORDS
%   The multi-frame detector works in two parts. This is part 1, run on each frame. It finds candidate
%   spots down to lowFrac (0.7) times the normal threshold, so dim molecules are not missed. Those
%   above the normal threshold are STRONG, the rest WEAK. It also fits each spot's width, and splits
%   a spot too wide to be one molecule into two. Part 2, spt_hysteresis, then looks across frames
%   and keeps a weak candidate only if the frame before or after backs it up.
%
% HOW TO CALL IT
%   [xy, shp, force] = spt_detect_mf(img, diamUm, pxUm, thr)
%
% EXAMPLE
%   for t = 1:nFrames
%       [d{t}, ~, f{t}] = spt_detect_mf(double(imread(file, t)), 0.5, 0.108, 18);
%   end
%   keep = spt_hysteresis(d, 18, struct('pxUm', 0.108, 'force', {f}));
%   d = cellfun(@(x, k) x(k, :), d, keep, 'UniformOutput', false);   % the spots that survive
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   (formerly: One frame of the multi-frame detector: low-threshold candidates, fitted positions, split.)
%
%   [xy, shp, force] = spt_detect_mf(img, diamUm, pxUm, thrHi)
%   [xy, shp, force, ext] = spt_detect_mf(img, diamUm, pxUm, thrHi, struct('lowFrac', 0.6))
%
% The single-frame half of multi-frame ('spacetime') detection. Which weak candidates survive is
% decided afterwards, across frames, by spt_hysteresis - this only proposes them:
%
%  1. CANDIDATES at lowFrac x thrHi with spt_detect (same DoG, same non-max suppression, same shape
%     gates in opts.detOpts). Anything below thrHi is WEAK and will need a partner in the next or
%     previous frame. lowFrac 0.7 by default: on the 261028 004b JF549 movie (2026-11-04) it adds 25%
%     spots, of which about 9% look like noise by the inverted-frame test (0.6: +33%, 13%; 0.8: +18%, 6%).
%  2. WIDTH from a Gaussian fit (spt_psf_fit), for the split test. Positions stay spt_detect's 5x5
%     centroid unless opts.fitPositions: on spt_simulate movies the single-Gaussian fit placed spots
%     WORSE than the centroid (34 vs 32 nm at 0.4 /um^2, 39 vs 36 nm at 0.7) - a neighbour's tail and
%     the motion smear pull a round model. A fit is used only where it is sane: moved under 1.5 px,
%     width within 0.6-2.5 x the microscope's.
%  3. SPLIT. A spot clearly wider than the microscope's width (opts.split(1) x sigmaPsf) is fitted with
%     two spots of that width on the same 9x9 window. It becomes two if the two-spot fit is better by
%     opts.split(3) in BIC, the weaker is at least opts.split(2) of the brighter, and they are at least
%     1.2 px apart; not if another candidate already sits within 1.5 px of either half. Both halves
%     are FORCED weak: kept only if the neighbouring frames back each up, one-to-one - a single molecule
%     smeared by motion cannot do that for both. Measured on synthetic spots (2026-11-04): still single
%     molecules 0% split, single molecules smeared over 3 px 9% (before the support test), pairs 2 /
%     2.5 / 3 px apart 37 / 64 / 53% split, pairs under 1.5 px unresolvable at a 1 px spot width.
%
% sigmaPsf is the microscope's spot width in px: opts.sigmaPsf, or the median fitted width of this
% frame's strong spots (at least 10 of them), else 1.0.
%
% OUTPUT
%   xy    : Nx3 [x y q], 1-based px; q = DoG quality (split halves share their parent's, scaled by
%           amplitude)
%   shp   : Nx4 [sigMaj sigMin elong angle] as spt_detect (split halves inherit their parent's)
%   force : Nx1 logical, needs neighbour support whatever q (the split halves)
%   ext   : Nx3 [width A bg] from the fit (NaN where it failed); split halves get sigmaPsf
if nargin < 5 || ~isstruct(opts), opts = struct(); end
lowFrac = getf(opts, 'lowFrac', 0.7);
doFit = getf(opts, 'fit', true); doSplit = getf(opts, 'split', [1.25 0.35 10]);
fitPos = getf(opts, 'fitPositions', false);
detOpts = getf(opts, 'detOpts', struct());
[xy, shp] = spt_detect(img, diamUm, pxUm, lowFrac * thrHi, detOpts);
n = size(xy, 1); force = false(n, 1); ext = nan(n, 3);
if n == 0 || ~doFit, return; end
F = spt_psf_fit(img, xy(:,1:2));
sig = getf(opts, 'sigmaPsf', []);
strong = xy(:,3) >= thrHi & isfinite(F(:,5));
if isempty(sig)
    if nnz(strong) >= 10, sig = median(F(strong, 5)); else, sig = 1.0; end
end
good = isfinite(F(:,1)) & hypot(F(:,1) - xy(:,1), F(:,2) - xy(:,2)) < 1.5 & F(:,5) > 0.6 * sig & F(:,5) < 2.5 * sig;
if fitPos, xy(good, 1:2) = F(good, 1:2); end
ext(good, :) = F(good, [5 3 4]);
if isempty(doSplit) || isequal(doSplit, false), return; end
cand = find(good & F(:,5) > doSplit(1) * sig);
if isempty(cand), return; end
F1 = spt_psf_fit(img, F(cand, 1:2), struct('half', 4));              % same 9x9 window as the two-spot fit
F2 = spt_psf_fit(img, F(cand, 1:2), struct('model', 2, 'sigma', sig));
np = F1(:,7);
dBIC = (np .* log(F1(:,6) ./ np) + 5 * log(np)) - (np .* log(F2(:,8) ./ np) + 7 * log(np));
amp = [F2(:,3) F2(:,6)];
ratio = min(amp, [], 2) ./ max(max(amp, [], 2), eps);
sep = hypot(F2(:,1) - F2(:,4), F2(:,2) - F2(:,5));
ok = isfinite(dBIC) & dBIC > doSplit(3) & ratio > doSplit(2) & sep >= 1.2;
newXY = zeros(0, 3); newShp = zeros(0, 4); newExt = zeros(0, 3); drop = false(n, 1);
others = xy(:, 1:2);
for r = find(ok)'
    i = cand(r);
    h = [F2(r,1) F2(r,2); F2(r,4) F2(r,5)];
    o = others; o(i, :) = NaN;
    near = min(hypot(o(:,1) - h(:,1)', o(:,2) - h(:,2)'), [], 1);    % another candidate already there?
    if any(near < 1.5), continue; end
    drop(i) = true;
    w = amp(r, :) / max(amp(r, :));
    newXY = [newXY; h(1,:) xy(i,3) * w(1); h(2,:) xy(i,3) * w(2)]; %#ok<AGROW>
    newShp = [newShp; shp(i,:); shp(i,:)]; %#ok<AGROW>
    newExt = [newExt; sig amp(r,1) F2(r,7); sig amp(r,2) F2(r,7)]; %#ok<AGROW>
end
if any(drop)
    xy = [xy(~drop, :); newXY]; shp = [shp(~drop, :); newShp]; ext = [ext(~drop, :); newExt];
    force = [force(~drop); true(size(newXY, 1), 1)];
end
end

function v = getf(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
