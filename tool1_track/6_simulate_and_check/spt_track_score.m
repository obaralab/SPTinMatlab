function S = spt_track_score(tracks, pxUm, dets, truth, opts)
%SPT_TRACK_SCORE  How good are the tracks? Against ground truth when there is one, from the tracks alone
%
% IN PLAIN WORDS
%   How good are some tracks? Given the simulation's truth: the share of real molecules that were
%   detected, how precisely, and the share of links that join two spots of the SAME molecule. Without
%   truth (a real movie) it can only audit: how many steps are longer than diffusion would allow.
%
% HOW TO CALL IT
%   S = spt_track_score(tracks, pxUm)               S = spt_track_score(tracks, pxUm, dets, truth)
%
% EXAMPLE
%   S = spt_track_score(tracks, info.pxUm, dets, truth);
%   disp(S.text)            % detection and linking scores in words
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
% when there is not.
%
%   S = spt_track_score(tracks, pxUm)                        audit: no ground truth needed
%   S = spt_track_score(tracks, pxUm, dets, truth)           scored against spt_simulate's truth
%   S = spt_track_score(..., struct('matchPx', 2, 'minLen', 5))
%
% tracks : 1xM cell, each Kx4 [page x y q] (spt_track / spt_track_mc output, 1-based px)
% dets   : 1xT cell, each Nx3 [x y q], the detections the tracks were built from
% truth  : table from spt_simulate (id, page, x, y, D)
%
% AUDIT (always). A wrong link is usually a jump to another molecule, so it shows up as a step far
% longer than diffusion allows. The step scale is taken from the median one-page step (robust to the
% jumps): for 2-D Brownian steps the median length is sigma*sqrt(2 ln 2). Reported:
%   .stepMedianUm, .sigmaUm             one-page steps
%   .jump4 .jump4Expected               share of one-page steps longer than 4 sigma, and what pure
%                                       diffusion at that sigma would give (exp(-8) = 0.03%)
%   .gapJumpFrac400                     share of links over more than one page longer than 400 nm
%   .gapJump4                           ... longer than 4 sigma*sqrt(pages), the diffusion-scaled test
%   .nTracks .nLinks .medianLen .p90Len .nLong (>= 50 localizations)
% These rise with mislinking but also with genuinely fast or heterogeneous motion, so compare them
% between linkers on the SAME detections, not across movies.
%
% AGAINST TRUTH (dets and truth given). Each detection is matched to a true molecule in its page
% (minimum-cost assignment, within opts.matchPx). Then:
%   .detJaccard .detPrecision .detRecall .locRmsNm   detection (Jaccard = TP / (TP + FP + FN))
%   .linkPrecision      links joining two detections of the SAME molecule / links joining two matched
%                       detections (the share of links that are right)
%   .linkRecall         true consecutive detections of one molecule (within opts.maxPageGap pages)
%                       that the tracks link
%   .switchFree         share of tracks (>= opts.minLen localizations) with no wrong link
%   .wrongLinks .rightLinks
if nargin < 5 || ~isstruct(opts), opts = struct(); end
matchPx = getf(opts, 'matchPx', 2);
minLen = getf(opts, 'minLen', 5);
maxPageGap = getf(opts, 'maxPageGap', 4);

% ---------------------------------------------------------------- audit
S = struct();
M = numel(tracks);
len = cellfun(@(t) size(t,1), tracks);
S.nTracks = M; S.nLinks = sum(max(len - 1, 0));
S.medianLen = median(len); S.p90Len = prctile(len, 90); S.nLong = nnz(len >= 50);
st = cellfun(@(t) [diff(t(:,1)), hypot(diff(t(:,2)), diff(t(:,3))) * pxUm], tracks, 'uni', 0);
st = vertcat(st{:});
if isempty(st), st = zeros(0, 2); end
one = st(st(:,1) == 1, 2); gp = st(st(:,1) > 1, :);
S.stepMedianUm = median(one);
S.sigmaUm = S.stepMedianUm / sqrt(2 * log(2));
S.jump4 = mean(one > 4 * S.sigmaUm);
S.jump4Expected = exp(-8);
S.gapLinkFrac = size(gp, 1) / max(size(st, 1), 1);
S.gapJumpFrac400 = mean(gp(:,2) > 0.4);
S.gapJump4 = mean(gp(:,2) > 4 * S.sigmaUm * sqrt(gp(:,1)));
S.text = sprintf(['%d tracks (median %g, 90th %g localizations, %d >= 50) | one-page steps: median %.0f nm, ' ...
    '%.2f%% beyond 4 sigma (diffusion: %.3f%%) | links over gaps: %.1f%%, %.1f%% beyond 4 sigma*sqrt(pages), ' ...
    '%.1f%% > 400 nm'], M, S.medianLen, S.p90Len, S.nLong, 1000 * S.stepMedianUm, 100 * S.jump4, ...
    100 * S.jump4Expected, 100 * S.gapLinkFrac, 100 * S.gapJump4, 100 * S.gapJumpFrac400);
if nargin < 4 || isempty(dets) || isempty(truth), return; end

% ---------------------------------------------------------------- detections vs truth
T = numel(dets);
idOf = cell(1, T);                    % true id of each detection (0 = false positive)
tp = 0; fp = 0; fn = 0; err2 = [];
byPage = accumarray(truth.page, (1:height(truth))', [max(T, max(truth.page)) 1], @(i) {i}, {[]});
for t = 1:T
    D = dets{t}; idOf{t} = zeros(size(D, 1), 1);
    ti = byPage{t};
    if isempty(D), fn = fn + numel(ti); continue; end
    if isempty(ti), fp = fp + size(D, 1); continue; end
    C = hypot(D(:,1) - truth.x(ti)', D(:,2) - truth.y(ti)');
    C(C > matchPx) = Inf;
    mp = matchpairs(C, matchPx);
    ok = isfinite(C(sub2ind(size(C), mp(:,1), mp(:,2))));
    mp = mp(ok, :);
    idOf{t}(mp(:,1)) = truth.id(ti(mp(:,2)));
    tp = tp + size(mp, 1); fp = fp + size(D, 1) - size(mp, 1); fn = fn + numel(ti) - size(mp, 1);
    err2 = [err2; C(sub2ind(size(C), mp(:,1), mp(:,2))).^2]; %#ok<AGROW>
end
S.detJaccard = tp / max(tp + fp + fn, 1);
S.detPrecision = tp / max(tp + fp, 1);
S.detRecall = tp / max(tp + fn, 1);
S.locRmsNm = 1000 * pxUm * sqrt(mean(err2));

% ---------------------------------------------------------------- links vs truth
% each track row is one of the detections; find which (same page, same coordinates)
key = @(t, x, y) sprintf('%d_%.4f_%.4f', t, x, y);
mapId = containers.Map('KeyType', 'char', 'ValueType', 'double');
for t = 1:T
    for i = 1:size(dets{t}, 1), mapId(key(t, dets{t}(i,1), dets{t}(i,2))) = idOf{t}(i); end
end
right = 0; wrong = 0; clean = 0; nEval = 0;
linked = containers.Map('KeyType', 'char', 'ValueType', 'logical');
for k = 1:M
    tr = tracks{k};
    ids = zeros(size(tr, 1), 1);
    for r = 1:size(tr, 1)
        kk = key(tr(r,1), tr(r,2), tr(r,3));
        if isKey(mapId, kk), ids(r) = mapId(kk); end
    end
    a = ids(1:end-1); b = ids(2:end);
    m = a > 0 & b > 0;
    right = right + nnz(m & a == b); w = nnz(m & a ~= b); wrong = wrong + w;
    for r = find(m & a == b)'
        linked(sprintf('%d_%d_%d', a(r), tr(r,1), tr(r+1,1))) = true;
    end
    if size(tr, 1) >= minLen, nEval = nEval + 1; clean = clean + (w == 0); end
end
S.rightLinks = right; S.wrongLinks = wrong;
S.linkPrecision = right / max(right + wrong, 1);
S.switchFree = clean / max(nEval, 1);
% true links: consecutive detections of one molecule, at most maxPageGap pages apart
nTrue = 0; nFound = 0;
allId = []; allPg = [];
for t = 1:T, allId = [allId; idOf{t}]; allPg = [allPg; repmat(t, numel(idOf{t}), 1)]; end %#ok<AGROW>
ok = allId > 0; allId = allId(ok); allPg = allPg(ok);
[~, o] = sortrows([allId allPg]); allId = allId(o); allPg = allPg(o);
for r = 1:numel(allId) - 1
    if allId(r) == allId(r+1) && allPg(r+1) - allPg(r) <= maxPageGap
        nTrue = nTrue + 1;
        nFound = nFound + isKey(linked, sprintf('%d_%d_%d', allId(r), allPg(r), allPg(r+1)));
    end
end
S.linkRecall = nFound / max(nTrue, 1);
S.text = sprintf(['%s\nvs truth: detection Jaccard %.3f (precision %.3f, recall %.3f, %.0f nm rms) | links: %.2f%% ' ...
    'right (%d wrong of %d), recall %.3f | tracks >= %d with no wrong link: %.1f%%'], S.text, S.detJaccard, ...
    S.detPrecision, S.detRecall, S.locRmsNm, 100 * S.linkPrecision, wrong, right + wrong, S.linkRecall, ...
    minLen, 100 * S.switchFree);
end

function v = getf(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
