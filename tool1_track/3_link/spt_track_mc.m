function [tracks, info] = spt_track_mc(dets, pxUm, dtS, opts)
%SPT_TRACK_MC  Join spots into tracks with a MOTION MODEL: each track knows how far its molecule moves.
%
% IN PLAIN WORDS
%   Like spt_track, it goes frame by frame and picks the set of links with the lowest total cost
%   (matchpairs). What is different is the cost, and that a track may end:
%     1. Each track keeps an estimate of how fast its molecule diffuses: a weight for each of 7 possible
%        diffusion coefficients (0.005 to 5 um^2/s). A new track starts from the mix of speeds seen in
%        the whole movie, and every step it takes updates its own weights.
%     2. A link costs -log(the chance that a step of THIS track is at least that long). A track that
%        has been taking small steps finds a long one very unlikely (expensive); a fast track does not.
%     3. A link is taken only if it is cheaper than ending the track: only if at least 1 true step in
%        1/(1 - pKeep) is that long or longer (1 in 1,000 by default). So a molecule that bleaches is
%        not joined to whatever happens to be near.
%     4. A track that has missed frames stays in the competition for up to maxGap frames. It pays
%        gapCost per missed frame, and its reach grows with the time that has passed.
%     5. Every link records its MARGIN: how much cheaper it was than the next-best choice. Near 0 =
%        a close call, worth checking.
%     The whole thing runs twice: the first pass's tracks give a better mix of speeds for the second.
%   To see it work, run spt_motion_demo (figures) or spt_motion_movie (a video).
%
% HOW TO CALL IT
%   [tracks, info] = spt_track_mc(dets, pxUm, dtS)        [tracks, info] = spt_track_mc(dets, pxUm, dtS, opts)
%
% EXAMPLE
%   [tracks, info] = spt_track_mc(dets, 0.108, 0.02, struct('maxGap', 2, 'pKeep', 0.9999));
%   info.margin{1}         % how sure each link of track 1 was
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   (formerly: Motion-model tracking: knows the blank frames, lets a track end, closes gaps globally.)
%
%   [tracks, info] = spt_track_mc(dets, pxUm, dtS)
%   [tracks, info] = spt_track_mc(dets, pxUm, dtS, struct('blank', blankPages, 'maxGap', 1))
%
% WHY. spt_track links frame to frame by distance alone and makes every within-range link cheaper than
% ending a track, so when a molecule bleaches or blinks its track jumps to whatever else is within
% linkUm in the next frame; its gap closing then takes, greedily, the nearest start within gapUm. On
% dense VAPB movies about 1 link in 30-50 jumps to another molecule and half the tracks contain such a
% jump (spt_track_score on spt_simulate movies). Here:
%
%   1. ONE TIME AXIS. Pages that are not SPT frames (the ER / mito slots split_register_nd2.py leaves in
%      the stack) are skipped, and a link across them is an ordinary link over that much time. maxGap
%      counts MISSED SPT frames only, so maxGap 1 means one missed detection, whatever the blanks.
%   2. A MOTION MODEL. Each track carries how likely it is to be diffusing at each of a grid of D
%      values (opts.Dgrid): it starts from the movie's own mix of speeds (fitted by EM to its steps)
%      and narrows with every step it takes. A link d away, dt later, costs
%          -log sum_c w_c exp(-d^2 / (2 s_c^2)),   s_c^2 = 2 D_c dt + 2 sigLoc^2 per axis,
%      minus the log of the chance that a step of this track is at least that long. For a true step
%      it follows Exp(1). A molecule may change speed (opts.switchP per frame, as when it binds and
%      lets go), so a track's weights never lock in completely. So a slow molecule is not given a fast one's reach, and a fast molecule is
%      not cut on its first steps for looking like a jump (a single movie-wide D did that: on
%      Janelia-like simulations it lost a third of the long tracks of D = 0.8 um^2/s molecules).
%      opts.model = 'single' keeps the earlier rule: one D per track, its steps shrunk toward the
%      movie's D by n0 steps.
%   3. A TRACK MAY END. A link is accepted only if its cost is below -log(1 - pKeep): with pKeep 0.999,
%      99.9% of true steps pass, and a step that diffusion would make once in a hundred thousand is not
%      taken just because nothing nearer exists. linkUm stays a hard cap.
%   4. GAPS IN THE SAME ASSIGNMENT. Every page, ALL live tracks - including those that missed the last
%      frames - compete for the page's detections in one minimum-cost assignment (matchpairs). A track
%      in a gap pays gapCost per missed frame and has its reach widened by the elapsed time, so
%      bridging a gap is decided against every alternative at once, not greedily afterwards.
%   5. HOW SURE. Each link records its MARGIN: the cost of the best alternative for either end (another
%      detection for the track, another track for the detection, or ending) minus its own. Near 0 =
%      ambiguous. Downstream (curation, co-motion) can cut or flag links below a margin.
%
% Two passes: the first takes the movie's mix of speeds (or, 'single', opts.D0) from mutually nearest
% neighbours in consecutive SPT frames; the second re-fits it to the first pass's one-frame links and
% relinks.
%
% INPUT
%   dets   : 1xT cell, one per stack page; Nx3 [x y q] (1-based px), q = detection quality
%   pxUm   : um per px;   dtS : s per page
%   opts   : .blank    1xT logical, pages that are not SPT frames ([] = none)
%            .linkUm   hard cap on a one-page step, um; scaled by sqrt(elapsed pages)         [0.8]
%            .maxGap   missed SPT frames a track may bridge (blank pages do not count)         [1]
%            .model    'mixture' (a D grid per track) | 'single' (one D per track)            ['mixture']
%            .Dgrid    D values of the mixture, um^2/s                [0.005 0.016 0.05 0.16 0.5 1.6 5]
%            .switchP  mixture: chance per SPT frame that a molecule changes speed (binds, lets go) [0.02]
%            .D0       'single': starting diffusion coefficient, um^2/s ([] = estimate)       []
%            .sigLocUm localization error per axis, um                                       [0.03]
%            .pKeep    share of true steps a link must accept (sets the end-of-track cost)    [0.999]
%            .gapCost  extra cost per missed SPT frame                                         [1]
%            .wI       weight of an intensity term (log q ratio, sd 0.5); 0 = off              [0]
%            .n0       'single': steps of prior weight on the movie's D in a track's estimate [5]
%            .passes   1 or 2                                                                  [2]
%            .pageTime 1xT seconds at which each page was taken (spt_frame_times); [] = page x dtS.
%                     A link's reach and cost then follow the time that really passed.      []
%            .supports .lambda   soft ER penalty as spt_track's 'penalty' mode: cost x (1 + lambda*off)
%            .geodesic true = STRICT ER rule of spt_track's 'geodesic' mode, with .supports the RAW
%                     ER mask per page (dilated here by spt_er_support, as spt_track does):
%                     a detection off its own page's ER is dropped before linking (a page with no
%                     mask keeps none - fails closed), and a link must reach its target ALONG the
%                     source page's ER within the cap. The motion cost then uses the sub-pixel
%                     straight step plus the DETOUR the ER forces (geodesic minus the free-grid
%                     distance between the same pixels), so on straight ER the cost is the
%                     Euclidean one and pixel rounding never enters the diffusion model.  [false]
%                     SPEED: the along-ER search (bwdistgeodesic) runs only for candidates whose
%                     straight grid path leaves the ER. Where that path is all on the ER, the
%                     along-ER distance equals the straight grid distance exactly, so it is used
%                     without searching. Same constraint, same answer; on a 1,636-frame movie
%                     linking went from 46 s to 16 s. Pinned by spt_geo_shortcut_smoke.
%            .geoFullSearch  true = search every candidate anyway (for checking the above)  [false]
%            .continuity true = a track in a gap may not take a spot when a track seen in the
%                     previous frame was nearer that spot and would be left with nothing this
%                     frame: the gap track would be borrowing its neighbour's molecule.      [false]
%                     Measured (2026-11-20): no change in the share of right links on ER
%                     simulations (within 0.1 point either way); on a real 4,504-frame cell it
%                     refused 156 links, mostly long gap jumps (median 0.41 um), and left 3% fewer
%                     tracks of 50+ spots.
% OUTPUT
%   tracks : 1xM cell, each Kx4 [page x y q], K >= 2 (same form as spt_track)
%   info   : .D (um^2/s, per pass; mixture: the mix's mean), .Dgrid, .piD (the mix, per pass), .cEnd, .nTracks, .nLinks, .nGapLinks, .margin (1xM cell, K-1
%            margins per track, in cost units), .blank, .mode = 'motion', .geodesic,
%            .nFramesNoErMask, .nDetsOffEr (strict geodesic: SPT pages without ER, detections dropped),
%            .continuity, .nContinuityBlocked (gap links the continuity rule refused, last pass)
if nargin < 4 || ~isstruct(opts), opts = struct(); end
T = numel(dets);
blank = getf(opts, 'blank', false(1, T)); blank = logical(blank(:)'); if numel(blank) < T, blank(T) = false; end
linkUm = getf(opts, 'linkUm', 0.8); maxGap = getf(opts, 'maxGap', 1);
sigLoc = getf(opts, 'sigLocUm', 0.03); pKeep = getf(opts, 'pKeep', 0.999);
gapCost = getf(opts, 'gapCost', 1); wI = getf(opts, 'wI', 0); n0 = getf(opts, 'n0', 5);
passes = getf(opts, 'passes', 2); D0 = getf(opts, 'D0', []);
model = lower(char(getf(opts, 'model', 'mixture')));
if ~ismember(model, {'mixture', 'single'}), error('spt_track_mc:model', 'model must be mixture | single'); end
Dc = getf(opts, 'Dgrid', [0.005 0.016 0.05 0.16 0.5 1.6 5]); Dc = Dc(:)';
sup = getf(opts, 'supports', {}); lambda = getf(opts, 'lambda', 3);
tPg = getf(opts, 'pageTime', []);
if isempty(tPg), tPg = (0:T-1) * dtS; end
tPg = tPg(:)' / dtS;                                         % in units of dtS: 'elapsed pages', not whole numbers
if numel(tPg) ~= T, error('spt_track_mc:pageTime', 'pageTime has %d entries for %d pages', numel(tPg), T); end
geo = logical(getf(opts, 'geodesic', false));
cont = logical(getf(opts, 'continuity', false));
useEr = ~isempty(sup) && ~geo;
for t = find(blank), dets{t} = zeros(0, 3); end            % a blank page has nothing to link
cEnd = -log(1 - pKeep);
info = struct('mode', 'motion', 'model', model, 'D', [], 'Dgrid', Dc, 'piD', [], 'cEnd', cEnd, ...
              'blank', blank, 'geodesic', geo, 'continuity', cont, 'nContinuityBlocked', 0, ...
              'nFramesNoErMask', 0, 'nDetsOffEr', 0);
supD = {};
if geo
    % strict: drop every detection that is not on its OWN page's (1 px dilated) ER, up front, so the
    % rule holds by construction; a page with no mask, or an empty one, keeps nothing
    supD = cell(1, T);
    for t = find(~blank)
        s = []; if t <= numel(sup), s = sup{t}; end
        supD{t} = spt_er_support(s);
        if isempty(supD{t}) || ~any(supD{t}(:)), info.nFramesNoErMask = info.nFramesNoErMask + 1; end
        if isempty(dets{t}), continue; end
        k = spt_on_er(dets{t}(:,1:2), supD{t});
        info.nDetsOffEr = info.nDetsOffEr + nnz(~k);
        dets{t} = dets{t}(k, :);
    end
    if info.nFramesNoErMask > 0
        warning('spt_track_mc:noErMask', ['ER-geodesic (strict): %d of %d SPT frames have no ER mask, ' ...
            'so their detections were excluded (strict mode fails closed).'], info.nFramesNoErMask, nnz(~blank));
    end
end
mix = strcmp(model, 'mixture');
d2nn = nn_d2(dets, blank, pxUm, linkUm);                     % one-frame steps, um^2
if mix, piD = pi_em(d2nn, Dc, dtS, sigLoc); Dg = NaN;
else, piD = 1; if isempty(D0), D0 = d_from_d2(d2nn, dtS, sigLoc); end, Dg = D0; end
for pass = 1:passes
    mx = struct('on', mix, 'Dc', Dc, 'logPi', log(piD), 'q', getf(opts, 'switchP', 0.02), ...
                'fullGeo', logical(getf(opts, 'geoFullSearch', false)), 'cont', cont);
    [tracks, margin, info.nContinuityBlocked] = link_pass(dets, blank, pxUm, dtS, linkUm, maxGap, sigLoc, cEnd, gapCost, wI, n0, Dg, sup, useEr, lambda, supD, mx, tPg);
    if mix, info.D(end+1) = sum(piD .* Dc); info.piD(end+1, :) = piD; else, info.D(end+1) = Dg; end
    if pass < passes
        d2t = tracks_d2(tracks);
        if mix
            if ~isempty(d2t), piD = pi_em(d2t * pxUm^2, Dc, dtS, sigLoc); end
        else
            Dn = d_from_d2(d2t * pxUm^2, dtS, sigLoc);
            if isfinite(Dn) && Dn > 0, Dg = Dn; end
        end
    end
end
keep = cellfun(@(t) size(t, 1) >= 2, tracks);
tracks = tracks(keep); margin = margin(keep);
info.margin = margin;
info.nTracks = numel(tracks);
info.nLinks = sum(cellfun(@(t) size(t, 1) - 1, tracks));
sptIdx = cumsum(~blank);                                     % SPT-frame number of each page
info.nGapLinks = sum(cellfun(@(t) nnz(diff(sptIdx(t(:,1))) > 1), tracks));
end

% =================================================================================================
function [tracks, margin, nBlocked] = link_pass(dets, blank, px, dtS, linkUm, maxGap, sigLoc, cEnd, gapCost, wI, n0, Dg, sup, useEr, lambda, supD, mx, tPg)
T = numel(dets); geo = ~isempty(supD);
nBlocked = 0;                                            % links the continuity rule refused
nC = numel(mx.Dc);
sptIdx = cumsum(~blank);
Dmin = 1e-4;
% live-track state (column vectors); rows{k} = its localizations, mg{k} = its link margins
L = struct('id', zeros(0,1), 'page', zeros(0,1), 'x', zeros(0,1), 'y', zeros(0,1), 'q', zeros(0,1), ...
           'n', zeros(0,1), 'sumD', zeros(0,1), 'missed', zeros(0,1), 'll', zeros(0, nC));
rows = {}; mg = {};
done = false(0,1);
for p = find(~blank)                                     % one SPT frame at a time
    % STEP A. The tracks still alive, and this frame's spots
    Q = dets{p};
    live = find(~done);
    nq = size(Q, 1); nl = numel(live);
    match = zeros(0, 2); mrg = zeros(0, 1);
    if nq > 0 && nl > 0
        % The cost of linking each live track (rows) to each spot (columns): -log of how likely the
        % step is for that track, plus gapCost per frame it has missed; Inf when beyond the hard cap
        dPg = tPg(p) - tPg(L.page(live))';                   % elapsed time, in page intervals
        dt = dPg * dtS;
        if mx.on                                             % each track's weights on the D grid
            qk = 1 - (1 - mx.q) .^ dPg;                       % chance the speed changed since
            lw = log((1 - qk) .* exp(L.ll(live, :)) + qk .* exp(mx.logPi));
            s2 = (2 * mx.Dc .* dt + 2 * sigLoc^2) / px^2;     % nl x nC per-axis step variance, px^2
        else                                                 % one D per track
            Dk = max(Dmin, (L.sumD(live) + n0 * Dg) ./ (L.n(live) + n0));
            lw = zeros(nl, 1);
            s2 = (2 * Dk .* dt + 2 * sigLoc^2) / px^2;
        end
        cap = (linkUm / px) * sqrt(dPg);                     % hard cap, widened with elapsed time
        dx = Q(:,1)' - L.x(live); dy = Q(:,2)' - L.y(live);
        d2 = dx.^2 + dy.^2;
        C = mix_cost(d2, lw, s2) + gapCost * L.missed(live);
        if wI > 0
            C = C + wI * (log(max(Q(:,3)', eps) ./ max(L.q(live), eps))).^2 / (2 * 0.5^2);
        end
        C(d2 > cap.^2) = Inf;
        if useEr
            [ii, jj] = find(isfinite(C));
            for k = 1:numel(ii)
                s = []; pg = L.page(live(ii(k))); if pg <= numel(sup), s = sup{pg}; end
                if isempty(s), continue; end
                off = spt_seg_off_fraction([L.x(live(ii(k))) L.y(live(ii(k)))], Q(jj(k), 1:2), s);
                C(ii(k), jj(k)) = C(ii(k), jj(k)) * (1 + lambda * off);
            end
        end
        C(C >= cEnd) = Inf;
        if geo
            C = geo_cost(C, L.x(live), L.y(live), Q, L.page(live), supD, cap, lw, s2, cEnd, mx.fullGeo);
        end
        % STEP B. Choose the links: the cheapest set, each track and each spot used at most once
        if any(isfinite(C(:)))
            match = assign_(C, cEnd);
            if mx.cont
                % CONTINUITY. A track in a gap may not take a spot when a track seen in the previous
                % frame was NEARER that spot and gets nothing this frame: the spot was already there
                % a frame ago, so it is that track's next step, not the missing molecule coming back.
                % Each such link is forbidden and the frame solved again, until none is left.
                act = L.missed(live) == 0;
                for it = 1:nl
                    bad = steals_(C, match, act, d2);
                    if isempty(bad), break; end
                    C(sub2ind(size(C), bad(:,1), bad(:,2))) = Inf;
                    nBlocked = nBlocked + size(bad, 1);
                    match = assign_(C, cEnd);
                end
            end
            if ~isempty(match)
                % margin: best alternative for the track (another detection), for the detection
                % (another track), or ending - minus the chosen cost (with continuity: among the
                % links the rule allows)
                mrg = zeros(size(match, 1), 1);
                for r = 1:size(match, 1)
                    i = match(r,1); j = match(r,2); c = C(i,j);
                    rowAlt = C(i, [1:j-1, j+1:end]); colAlt = C([1:i-1, i+1:end], j);
                    mrg(r) = min([rowAlt(:); colAlt(:); cEnd]) - c;
                end
            end
        end
    end
    % STEP C. Each chosen link extends its track, and updates the track's estimate of its speed
    usedT = false(nl, 1); usedQ = false(nq, 1);
    for r = 1:size(match, 1)
        i = match(r,1); j = match(r,2); k = live(i);
        usedT(i) = true; usedQ(j) = true;
        dtk = (tPg(p) - tPg(L.page(k))) * dtS;
        dd2 = ((Q(j,1) - L.x(k))^2 + (Q(j,2) - L.y(k))^2) * px^2;
        if mx.on                                             % the step's likelihood under each D
            s2k = (2 * mx.Dc * dtk + 2 * sigLoc^2);           % um^2
            qk = 1 - (1 - mx.q) ^ (dtk / dtS);
            a = log((1 - qk) * exp(L.ll(k, :)) + qk * exp(mx.logPi)) - log(2 * pi * s2k) - dd2 ./ (2 * s2k);
            L.ll(k, :) = a - lse(a);                         % the track's weights on the D grid, after this step
        else
            L.sumD(k) = L.sumD(k) + max(0, (dd2 - 4 * sigLoc^2) / (4 * dtk));
        end
        L.n(k) = L.n(k) + 1;
        L.page(k) = p; L.x(k) = Q(j,1); L.y(k) = Q(j,2); L.q(k) = Q(j,3); L.missed(k) = 0;
        rows{k}(end+1, :) = [p, Q(j,1:3)];
        mg{k}(end+1, 1) = mrg(r);
    end
    % STEP D. Tracks that found nothing have missed one more frame; beyond maxGap they end
    miss = live(~usedT);
    L.missed(miss) = L.missed(miss) + 1;
    done(miss(L.missed(miss) > maxGap)) = true;
    % STEP E. Spots that no track took start new tracks
    newQ = find(~usedQ);
    for j = newQ'
        k = numel(L.id) + 1;
        L.id(k,1) = k; L.page(k,1) = p; L.x(k,1) = Q(j,1); L.y(k,1) = Q(j,2); L.q(k,1) = Q(j,3);
        L.n(k,1) = 0; L.sumD(k,1) = 0; L.missed(k,1) = 0; L.ll(k, :) = mx.logPi; done(k,1) = false;
        rows{k} = [p, Q(j,1:3)]; mg{k} = zeros(0, 1);
    end
end
tracks = rows; margin = mg;
end

% -------------------------------------------------------------------------------------------------
function match = assign_(C, cEnd)
% The cheapest set of links, each track and each spot used at most once; a link beats ending both
% iff C < cEnd. Forbidden (Inf) pairs are never returned.
match = matchpairs(C, cEnd / 2);
if ~isempty(match)
    match = match(isfinite(C(sub2ind(size(C), match(:,1), match(:,2)))), :);
end
end

function bad = steals_(C, match, act, d2)
% The links [track spot] that break the continuity rule: a track in a gap (~act) took a spot that a
% track seen in the previous frame (act) could take (finite cost) and whose last spot was NEARER it
% (d2, squared distance), and that track got nothing this frame.
% Why "nearer": without it, a track whose own molecule was missed this frame would be handed any
% spot within its reach - typically a still molecule coming back after one dark frame, 0.1 um from
% where it was. That version made tracks worse on every simulation (2-6 points fewer right links)
% and on a real cell swapped 0.2 um gap links for 0.4 um jumps.
bad = zeros(0, 2);
if isempty(match), return; end
got = false(size(C, 1), 1); got(match(:,1)) = true;
idle = find(act & ~got);                                 % seen last frame, nothing this frame
if isempty(idle), return; end
g = find(~act(match(:,1)));                              % links made by tracks in a gap
stolen = false(numel(g), 1);
for r = 1:numel(g)
    i = match(g(r), 1); j = match(g(r), 2);
    stolen(r) = any(isfinite(C(idle, j)) & d2(idle, j) < d2(i, j));
end
bad = match(g(stolen), :);
end

% -------------------------------------------------------------------------------------------------
function C = geo_cost(C, x, y, Q, pgL, supD, cap, lw, s2, cEnd, fullGeo)
% Strict along-ER rule on the motion cost. Only pairs still cheaper than ending are looked at (the
% detour only adds cost). For each such track, bwdistgeodesic on its last page's ER, on a crop just
% large enough for any path that could still be cheaper than ending; a target the ER does not reach
% within the cap is forbidden, a reachable one pays its detour: d = straight + (geodesic - free grid).
for i = find(any(isfinite(C), 2))'
    js = find(isfinite(C(i,:)));
    S = supD{pgL(i)};
    if isempty(S), C(i,:) = Inf; continue; end
    dLim = sqrt(2 * max(s2(i,:) .* max(0, cEnd + lw(i,:) + log(numel(lw(i,:))))));  % no longer step can be kept
    rad = ceil(min(cap(i), 1.1 * dLim + 1)) + 2;
    [H, W] = size(S);
    sx = round(x(i)); sy = round(y(i));
    x0 = max(1, sx - rad); x1 = min(W, sx + rad); y0 = max(1, sy - rad); y1 = min(H, sy + rad);
    if ~S(sy, sx), C(i,:) = Inf; continue; end
    qxr = round(Q(js,1)); qyr = round(Q(js,2));
    qx = qxr - x0 + 1; qy = qyr - y0 + 1;
    in = qx >= 1 & qy >= 1 & qx <= x1 - x0 + 1 & qy <= y1 - y0 + 1;
    ax = abs(qxr - sx); ay = abs(qyr - sy);
    free = max(ax, ay) + (sqrt(2) - 1) * min(ax, ay);       % the same path with nothing in the way
    % SPEED, SAME ANSWER. Most candidates are reached by a straight run of ER pixels. The grid path
    % that steps once along the longer axis each time and once along the shorter one when due has
    % length `free` exactly, and no path can be shorter, so where that whole path is on the ER the
    % along-ER distance IS `free` and the full search is not needed. Only the rest are searched.
    g = inf(numel(js), 1);
    straight = in & ~fullGeo & line_on_(S, sx, sy, qxr, qyr);
    g(straight) = free(straight);
    need = in & ~straight;
    if any(need)
        crop = S(y0:y1, x0:x1);
        G = bwdistgeodesic(crop, sx - x0 + 1, sy - y0 + 1, 'quasi-euclidean');
        g(need) = G(sub2ind(size(crop), qy(need), qx(need)));
    end
    g(~isfinite(g) | g > cap(i)) = Inf;                   % unreachable along the ER, or too far round
    det = max(0, g - free - 1e-9);
    e = hypot(Q(js,1) - x(i), Q(js,2) - y(i));
    C(i, js) = C(i, js) + mix_cost(((e + det).^2)', lw(i,:), s2(i,:)) - mix_cost((e.^2)', lw(i,:), s2(i,:));
    C(i, js(~isfinite(g))) = Inf;
end
C(C >= cEnd) = Inf;
end

function ok = line_on_(S, sx, sy, qx, qy)
% For each target (qx, qy): is the grid path from (sx, sy) to it entirely on S? The path takes one
% step along the longer axis each time and a step along the shorter axis when due, so it uses the
% fewest diagonal steps possible and its length is the free-grid distance.
qx = qx(:); qy = qy(:);
n = max(abs(qx - sx), abs(qy - sy));
t = min(0:max([n; 0]), n);                              % rows: targets, columns: steps (clamped at the end)
nn = max(n, 1);
xs = sx + round(t .* (qx - sx) ./ nn); ys = sy + round(t .* (qy - sy) ./ nn);
ok = all(S(sub2ind(size(S), ys, xs)), 2);
end

% -------------------------------------------------------------------------------------------------
function C = mix_cost(d2, lw, s2)
% -log sum_c w_c exp(-d2 / (2 s2_c)): d2 is rows x cols, lw (log weights) and s2 are rows x nC
nC = size(lw, 2);
A = zeros([size(d2), nC]);
for c = 1:nC, A(:,:,c) = lw(:,c) - d2 ./ (2 * s2(:,c)); end
M = max(A, [], 3); M(~isfinite(M)) = 0;
C = -(M + log(sum(exp(A - M), 3)));
end

function v = lse(a)
% log-sum-exp along rows
m = max(a, [], 2); v = m + log(sum(exp(a - m), 2));
end

function p = pi_em(d2um, Dc, dt, sigLoc)
% The movie's mix of speeds: weights on the D grid that best explain these one-frame steps (EM on
% 2-D Gaussian steps, widths fixed). Each weight kept >= 1e-3, so a rare speed stays reachable.
nC = numel(Dc);
if isempty(d2um), p = ones(1, nC) / nC; return; end
s2 = 2 * Dc * dt + 2 * sigLoc^2;
lp = -log(2 * pi * s2) - d2um(:) ./ (2 * s2);
p = ones(1, nC) / nC;
for it = 1:500
    a = lp + log(p); r = exp(a - max(a, [], 2)); r = r ./ sum(r, 2);
    pn = mean(r, 1);
    if max(abs(pn - p)) < 1e-6, p = pn; break; end
    p = pn;
end
p = max(p, 1e-3); p = p / sum(p);
end

function d2 = nn_d2(dets, blank, px, linkUm)
% Mutually nearest neighbours between consecutive SPT frames (no blank between them), within linkUm:
% mostly the same molecule. Squared steps, um^2.
d2 = [];
pg = find(~blank);
for i = 1:numel(pg) - 1
    a = pg(i); b = pg(i+1);
    if b ~= a + 1 || isempty(dets{a}) || isempty(dets{b}), continue; end
    P = dets{a}(:,1:2); Q = dets{b}(:,1:2);
    DD = (P(:,1) - Q(:,1)').^2 + (P(:,2) - Q(:,2)').^2;
    [m1, j1] = min(DD, [], 2); [~, i2] = min(DD, [], 1);
    mutual = reshape(i2(j1), [], 1) == (1:size(P,1))';       % reshape: with ONE detection in the next frame i2(j1) is already a column
    d2 = [d2; m1(mutual & m1 <= (linkUm/px)^2)]; %#ok<AGROW>
    if numel(d2) > 2e5, break; end
end
d2 = d2 * px^2;
end

function d2 = tracks_d2(tracks)
% one-page squared steps of the tracks, px^2
c = cellfun(@(t) one_page_d2(t), tracks, 'uni', 0);
d2 = vertcat(c{:});
end

function d2 = one_page_d2(t)
k = diff(t(:,1)) == 1;
d2 = diff(t(:,2)).^2 + diff(t(:,3)).^2; d2 = d2(k);
end

function D = d_from_d2(d2um, dtS, sigLoc)
if isempty(d2um), D = 0.1; return; end
s2 = median(d2um) / (2 * log(2));                      % per-axis variance of a one-page step
D = max(1e-4, (s2 - 2 * sigLoc^2) / (2 * dtS));
end

function v = getf(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
