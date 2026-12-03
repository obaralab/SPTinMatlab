function G = spt_geo_steps(tracks, supports, pxUm, opts)
%SPT_GEO_STEPS  How far each track step went ALONG the ER, and the path it took.
%
% IN PLAIN WORDS
%   A track is stored as a list of points, and the simplest step length is the straight line between
%   two consecutive points. On the ER that can be wrong in two ways: round a bend or a junction the
%   molecule went FURTHER than the straight line, and across a thin tubule the sideways jitter is
%   measurement error, not travel. For every step this
%     1. moves both points onto the centre line of the ER, where the molecules are seen to run along it,
%     2. if the straight line leaves the ER, finds the shortest path that stays on the ER, and
%     3. returns the step's length along that path, and whether it ran along a tubule (1-D) or not.
%
% HOW TO CALL IT
%   G = spt_geo_steps(tracks, ermasks, pxUm)
%
% EXAMPLE
%   G = spt_geo_steps(tracks, erMask, 0.108);    % one mask for all frames, or a cell array, one per frame
%   G.stepUm{1}                                   % the along-ER step lengths of track 1, um
%   disp(G.text)                                  % a one-line summary
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   G = spt_geo_steps(tracks, supports, pxUm)
%   G = spt_geo_steps(tracks, supports, pxUm, struct('paths', true))
%
% WHY. Linking can already refuse a jump the ER does not allow (linkMode 'geodesic'), but a track is
% still stored as points, and every length measured from it afterwards - step sizes, D, the line the
% viewer draws - is the straight line between them. Round a bend, across a junction, or between two
% tubules that run side by side, the molecule went further than that. And on a tubule the motion is
% one-dimensional: the scatter ACROSS the tubule (its width, the localization error) is not travel.
%
% WHAT IT DOES, per link a -> b:
%   1. CENTRELINE. Each localization within opts.maxOffPx of its own page's ER centreline (bwskel of
%      the mask) is moved onto it: the foot of the perpendicular on a straight line fitted to the
%      centreline pixels around the nearest one (weighted towards it, so at a junction the branch
%      the molecule is on decides). So on a tubule only travel along it is left. Where the ER is
%      wide (a sheet, or tubules the mask has merged: opts.maxHalfWidthPx), the localization stays
%      where it is and the step counts as two-dimensional.
%   2. DETOUR. If the straight line from a to b leaves the ER (the same 1 px-dilated support the
%      linker uses, on a's page), the shortest path inside it is found (bwdistgeodesic) and the step
%      is lengthened by what the ER adds: path length minus the length of the same pixel path with
%      nothing in the way. So a straight step is exactly its Euclidean length - pixel rounding never
%      enters - and a step round a corner is the way round.
%   step = | a' - b' | + detour          (a', b' the centreline positions)
%
% This is the projection of Sun et al., Phys. Rev. Research 4, 023182 (2022), done on the mask
% itself instead of on an extracted graph. It does NOT do their 'unraveling' (undoing the choice of
% tubule at each junction to recover a walk on a line), which matters for the MSD at long lags; the
% one-step lengths used for D and for changepoints need only this.
%
% INPUT
%   tracks   : 1xM cell, each Kx4 [page x y q] (1-based px), as spt_track / spt_track_mc
%   supports : 1xT cell of RAW ER masks, one per page (a single mask = the same for every page)
%   pxUm     : um per px
%   opts     : .maxOffPx  furthest from the centreline that still counts as on a tubule, px     [3]
%              .maxHalfWidthPx  optional: no centreline position where the mask is wider than
%                         this on each side of its centreline. Off by default: ER masks are
%                         usually wider than the tubule, so width does not say 'sheet'.        [Inf]
%              .reachUm   how far round a detour is searched, um                                [1.6]
%              .project   'auto' | true | false. Whether to move localizations onto the centreline
%                         (step 1). true: wherever there is one. false: nowhere. 'auto': only
%                         WHERE THE MOLECULES SHOW IT IS A TUBULE. A mask cannot say: ER masks are
%                         wider than tubules, and the ER has sheets, where motion is 2-D. So the
%                         field is cut into tiles (opts.tilePx), and in each - pooled with its
%                         neighbours, over the whole run - the one-page steps are asked what share
%                         of their squared length lies along the centreline: 0.5 = no preferred
%                         direction (a sheet, or tubules too dense to resolve), about 0.85 on a
%                         simulated network. Tiles at or above opts.minAlong keep the centreline
%                         positions (dim 1); elsewhere, and where fewer than opts.minSteps steps
%                         were seen, a step keeps its straight length plus any detour (dim 2).
%                         The ER is taken as fixed over the run for this map.                ['auto']
%              .minAlong  [0.75]     .tilePx  [8]     .minSteps  [30]
%              .paths     true = also return the path of every step                            [false]
% OUTPUT (1xM cells, aligned with tracks)
%   G.stepUm    (K-1)x1  along-ER length of each link, um; NaN = an end is off the ER, or no path
%   G.euclidUm  (K-1)x1  the straight line between the two localizations, um
%   G.dim       (K-1)x1  1 = both ends on a tubule centreline (one-dimensional motion:
%                        <step^2> = 2*D*dt + 2*sigma^2), 2 = not (4*D*dt + 4*sigma^2)
%   G.proj      Kx2      the positions used (on the centreline where there is one), px
%   G.onTube    Kx1      logical, that position is a centreline one
%   G.halfPx    Kx1      half-width of the mask at the nearest centreline pixel, px (NaN: none near)
%   G.path      (K-1)x1 cell of Px2 [x y] px, a' ... b' along the ER (only with opts.paths)
%   G.alongShare   share of step^2 along the centreline, all candidate steps;  G.tubuleShare  share of
%                  steps finally measured as 1-D;  G.alongMap, G.tubuleMap  the tiles (G.tilePx px each)
%   G.nLinks .nDetour (lengthened by more than half a pixel) .nNoPath .nOffEr, G.text
if nargin < 4 || ~isstruct(opts), opts = struct(); end
maxOff = getf(opts, 'maxOffPx', 3); maxHalf = getf(opts, 'maxHalfWidthPx', Inf); reach = getf(opts, 'reachUm', 1.6) / pxUm;
projOpt = getf(opts, 'project', 'auto'); minAlong = getf(opts, 'minAlong', 0.75); tile = getf(opts, 'tilePx', 8); minSteps = getf(opts, 'minSteps', 30);
isAuto = ischar(projOpt) || isstring(projOpt); doProj = isAuto || isequal(projOpt, true); wantPaths = getf(opts, 'paths', false);
if ~iscell(supports), supports = {supports}; end
nS = numel(supports); M = numel(tracks);
G = struct('stepUm', {cell(1, M)}, 'euclidUm', {cell(1, M)}, 'dim', {cell(1, M)}, 'proj', {cell(1, M)}, ...
           'onTube', {cell(1, M)}, 'halfPx', {cell(1, M)}, 'detourUm', {cell(1, M)}, 'path', {cell(1, M)}, 'nLinks', 0, 'nDetour', 0, 'nNoPath', 0, 'nOffEr', 0);
if M == 0, G.text = 'no tracks'; return; end

% every localization, by page: [track row page x y]
len = cellfun(@(t) size(t, 1), tracks(:));
A = zeros(sum(len), 5); k = 0;
for m = 1:M
    n = len(m); A(k+1:k+n, :) = [repmat(m, n, 1), (1:n)', tracks{m}(:, 1:3)]; k = k + n;
end
[~, ord] = sort(A(:, 3)); A = A(ord, :);
P = A(:, 4:5); onT = false(size(A, 1), 1); onEr = false(size(A, 1), 1); hw = nan(size(A, 1), 1);
pgs = unique(A(:, 3))';
for m = 1:M
    G.proj{m} = zeros(len(m), 2); G.onTube{m} = false(len(m), 1); G.halfPx{m} = nan(len(m), 1);
    G.stepUm{m} = nan(len(m) - 1, 1); G.detourUm{m} = nan(len(m) - 1, 1); G.euclidUm{m} = nan(len(m) - 1, 1); G.dim{m} = 2 * ones(len(m) - 1, 1);
    if wantPaths, G.path{m} = cell(len(m) - 1, 1); end
end
row = zeros(size(A, 1), 1); row(ord) = 1:size(A, 1);     % where each (track, row) went in A
first = [0; cumsum(len)];
% ONE SWEEP OVER THE PAGES, TWO JOBS. Job 1 puts every localization of a page on the centreline.
% Job 2 measures the links LEAVING a page, which needs job 1 done for the pages they arrive on, at
% most `lag` pages later. So job 2 runs `lag` pages behind job 1, and the centreline of a page (the
% slow part: bwskel) is computed once and kept only while job 2 still needs it.
lag = 1;
for m = 1:M, if len(m) > 1, lag = max(lag, max(diff(tracks{m}(:, 1)))); end, end
cur = struct('raw', [], 'S', [], 'skel', [], 'dist', [], 'idx', [], 'half', []);
keepPg = zeros(1, 0); keepCur = cell(1, 0);              % the prepared masks job 2 still needs
ip = 0; next2 = 1;
while next2 <= numel(pgs)
    if ip < numel(pgs)                                   % job 1 on the next page
        ip = ip + 1; p = pgs(ip);
        cur = prep_(cur, mask_(supports, nS, p));
        keepPg(end+1) = p; keepCur{end+1} = cur; %#ok<AGROW>
        r = find(A(:, 3) == p);
        if ~isempty(cur.S)
            onEr(r) = spt_on_er(A(r, 4:5), cur.S);
            if doProj, [P(r, :), onT(r), hw(r)] = project_(A(r, 4:5), cur, maxOff, maxHalf); end
            onT(r) = onT(r) & onEr(r);
        end
        upto = p - lag;
    else
        upto = Inf;                                      % job 1 is finished: let job 2 catch up
    end
    while next2 <= ip && pgs(next2) <= upto              % job 2 on the pages that are ready
        q = pgs(next2); next2 = next2 + 1;
        src = find(A(:, 3) == q & A(:, 2) < len(A(:, 1)));
        if isempty(src), continue; end
        cq = keepCur{keepPg == q};
        for i = src'
            m = A(i, 1); r = A(i, 2); j = row(first(m) + r + 1);
            a = A(i, 4:5); b = A(j, 4:5);
            G.nLinks = G.nLinks + 1;
            G.euclidUm{m}(r) = hypot(a(1) - b(1), a(2) - b(2)) * pxUm;
            if isempty(cq.S) || ~onEr(i) || ~on_(b, cq.S), G.nOffEr = G.nOffEr + 1; continue; end
            [det, pth] = detour_(a, b, cq, reach, wantPaths, onT(i) && onT(j));
            if ~isfinite(det), G.nNoPath = G.nNoPath + 1; continue; end
            G.stepUm{m}(r) = (hypot(P(i,1) - P(j,1), P(i,2) - P(j,2)) + det) * pxUm;
            G.detourUm{m}(r) = det * pxUm;
            G.dim{m}(r) = 2 - (onT(i) && onT(j));
            G.nDetour = G.nDetour + (det > 0.5);
            if wantPaths, G.path{m}{r} = [P(i, :); pth; P(j, :)]; end
        end
    end
    if next2 <= numel(pgs)                               % forget the masks job 2 is done with
        k = keepPg >= pgs(next2); keepPg = keepPg(k); keepCur = keepCur(k);
    end
end
for i = 1:size(A, 1)
    G.proj{A(i,1)}(A(i,2), :) = P(i, :); G.onTube{A(i,1)}(A(i,2)) = onT(i); G.halfPx{A(i,1)}(A(i,2), 1) = hw(i);
end
% WHERE do the molecules run along this centreline? One-page steps between two centreline positions,
% no detour, pooled in tiles over the whole run: the share of step^2 that lies along the centreline.
sE = vertcat(G.euclidUm{:}); sG = vertcat(G.stepUm{:}); dd = vertcat(G.dim{:}); dt_ = vertcat(G.detourUm{:});
pg = cell2mat(cellfun(@(t) diff(t(:, 1)), tracks(:), 'uni', 0));
mid = cell2mat(cellfun(@(t) (t(1:end-1, 2:3) + t(2:end, 2:3)) / 2, tracks(:), 'uni', 0));
k = dd == 1 & isfinite(sG) & dt_ == 0 & pg == min(pg);
G.alongShare = NaN; G.projected = doProj; G.tubuleShare = mean(dd(isfinite(sG)) == 1);
G.tilePx = tile; G.alongMap = []; G.tubuleMap = [];
if nnz(k) >= 50, G.alongShare = mean(min(sG(k), sE(k)).^2) / mean(sE(k).^2); end
note = '';
if doProj && isAuto && ~isempty(mid)
    ix = floor((mid(:, 1) - 1) / tile) + 1; iy = floor((mid(:, 2) - 1) / tile) + 1;
    sz = [max(iy), max(ix)];
    box = ones(3);                                        % each tile judged with its neighbours
    a2 = conv2(accumarray([iy(k) ix(k)], min(sG(k), sE(k)).^2, sz), box, 'same');
    t2 = conv2(accumarray([iy(k) ix(k)], sE(k).^2, sz), box, 'same');
    nn = conv2(accumarray([iy(k) ix(k)], 1, sz), box, 'same');
    G.alongMap = a2 ./ t2; G.alongMap(nn < minSteps) = NaN;
    G.tubuleMap = G.alongMap >= minAlong;                 % NaN (too few steps to tell) -> not a tubule
    tubStep = G.tubuleMap(sub2ind(sz, iy, ix));
    c = 0;
    for m = 1:M                                           % elsewhere: undo the projection for that step
        n = numel(G.stepUm{m}); u = ~tubStep(c + (1:n)) & G.dim{m} == 1; c = c + n;
        G.stepUm{m}(u) = G.euclidUm{m}(u) + G.detourUm{m}(u); G.dim{m}(u) = 2;
    end
    dd = vertcat(G.dim{:}); G.tubuleShare = mean(dd(isfinite(sG)) == 1);
    note = sprintf(['; %.0f%% of steps are in places where the molecules run along the centreline (>= %.0f%% of step^2 along it) ' ...
        'and are measured along it as 1-D, the rest as 2-D (overall %.0f%% along)'], 100 * G.tubuleShare, 100 * minAlong, 100 * G.alongShare);
elseif doProj && isfinite(G.alongShare)
    note = sprintf('; %.0f%% of step^2 lies along the centreline', 100 * G.alongShare);
end
G.text = sprintf(['%d links: %d (%.1f%%) go round the ER by more than half a pixel, %d have no path along it, ' ...
    '%d have an end off it%s'], G.nLinks, G.nDetour, 100 * G.nDetour / max(G.nLinks, 1), G.nNoPath, G.nOffEr, note);
end

% -------------------------------------------------------------------------------------------------
function m = mask_(supports, nS, p)
if nS == 1, m = supports{1}; elseif p <= nS, m = supports{p}; else, m = []; end
end

function cur = prep_(cur, raw)
% The support, centreline and distance-to-centreline of one mask; kept while the mask does not change
% (one organelle page usually serves several SPT frames).
if ~isempty(cur.raw) && isequal(cur.raw, raw), return; end
cur.raw = raw;
if isempty(raw) || ~any(raw(:)), cur.S = []; cur.skel = []; cur.dist = []; cur.idx = []; cur.half = []; return; end
cur.S = spt_er_support(raw);
cur.skel = bwskel(logical(raw));
[cur.dist, cur.idx] = bwdist(cur.skel);
cur.half = bwdist(~logical(raw));                         % how far each ER pixel is from the edge of the mask
end

function tf = on_(xy, S)
c = round(xy(1)); r = round(xy(2));
tf = r >= 1 && c >= 1 && r <= size(S, 1) && c <= size(S, 2) && S(r, c);
end

function [P, onT, hw] = project_(xy, cur, maxOff, maxHalf)
% Onto the centreline: nearest centreline pixel, then the foot of the perpendicular on the line
% through the centreline pixels within 3 px of it - if they do lie on a line.
n = size(xy, 1); P = xy; onT = false(n, 1); hw = nan(n, 1);
[H, W] = size(cur.skel);
for i = 1:n
    c = min(max(round(xy(i,1)), 1), W); r = min(max(round(xy(i,2)), 1), H);
    if cur.dist(r, c) > maxOff, continue; end
    [ir, ic] = ind2sub([H W], cur.idx(r, c));
    hw(i) = cur.half(ir, ic);
    if hw(i) > maxHalf, continue; end                      % too wide to be a tubule here
    r0 = max(1, ir - 3); r1 = min(H, ir + 3); c0 = max(1, ic - 3); c1 = min(W, ic + 3);
    [yy, xx] = find(cur.skel(r0:r1, c0:c1)); xx = xx + c0 - 1; yy = yy + r0 - 1;
    onT(i) = true;                                         % a tubule: narrow, and close to its centreline
    if numel(xx) < 3, continue; end
    % the centreline's direction HERE: pixels weighted by nearness to the nearest one, so that at a
    % junction the branch the molecule is on decides, not the three branches together
    w = exp(-((xx - ic).^2 + (yy - ir).^2) / (2 * 1.5^2)); w = w / sum(w);
    mu = [sum(w .* xx) sum(w .* yy)]; dxy = [xx yy] - mu;
    [V, E] = eig((dxy .* w)' * dxy); [~, k] = max(diag(E));
    d = V(:, k)';
    f = mu + ((xy(i, :) - mu) * d') * d;
    if hypot(f(1) - ic, f(2) - ir) <= 2, P(i, :) = f; end   % else it stays where it was found
end
end

function [det, pth] = detour_(a, b, cur, reach, wantPath, tube)
% What the ER adds to the step a -> b: 0 if the straight line stays on the support, else geodesic
% minus the free-grid length of the same pixel path; Inf if b cannot be reached within `reach`.
% Between two tubule positions the path runs along the CENTRELINE: inside the mask it would hug the
% inside of every bend (a U with arms 4 px apart, 4 px from the bend: 0.77 um through the mask,
% 1.2 um along the tubule). Elsewhere, or if the centreline does not connect them, through the mask.
S = cur.S; pth = zeros(0, 2);
n = max(2, ceil(2 * hypot(a(1) - b(1), a(2) - b(2))) + 1);
lx = round(linspace(a(1), b(1), n)); ly = round(linspace(a(2), b(2), n));
if all(S(sub2ind(size(S), ly, lx))), det = 0; return; end
if tube
    [ar, ac] = ind2sub(size(S), cur.idx(round(a(2)), round(a(1))));
    [br, bc] = ind2sub(size(S), cur.idx(round(b(2)), round(b(1))));
    [det, pth] = geo_(cur.skel, [ac ar], [bc br], reach, wantPath);
    if isfinite(det), return; end
end
[det, pth] = geo_(S, a, b, reach, wantPath);
end

function [det, pth] = geo_(S, a, b, reach, wantPath)
pth = zeros(0, 2);
[H, W] = size(S);
sx = round(a(1)); sy = round(a(2)); rad = ceil(reach) + 2;
x0 = max(1, sx - rad); x1 = min(W, sx + rad); y0 = max(1, sy - rad); y1 = min(H, sy + rad);
crop = S(y0:y1, x0:x1);
D = bwdistgeodesic(crop, sx - x0 + 1, sy - y0 + 1, 'quasi-euclidean');
qx = round(b(1)) - x0 + 1; qy = round(b(2)) - y0 + 1;
det = Inf;
if qx < 1 || qy < 1 || qx > size(crop, 2) || qy > size(crop, 1), return; end
g = D(qy, qx);
if ~isfinite(g) || g > reach, return; end
ax = abs(round(b(1)) - sx); ay = abs(round(b(2)) - sy);
det = max(0, double(g) - (max(ax, ay) + (sqrt(2) - 1) * min(ax, ay)) - 1e-6);
if ~wantPath || det <= 0, return; end
% walk back from b down the distance map to a
D(~isfinite(D)) = Inf; x = qx; y = qy; pth = [x y];
for it = 1:4 * numel(D)
    if D(y, x) == 0, break; end
    ys = max(1, y - 1):min(size(D, 1), y + 1); xs = max(1, x - 1):min(size(D, 2), x + 1);
    w = D(ys, xs); [v, k] = min(w(:));
    if v >= D(y, x), break; end
    [iy, ix] = ind2sub(size(w), k); y = ys(iy); x = xs(ix);
    pth(end+1, :) = [x y]; %#ok<AGROW>
end
pth = flipud(pth) + [x0 - 1, y0 - 1];
pth = pth(2:end-1, :);                                    % the ends are the localizations themselves
end

function v = getf(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
