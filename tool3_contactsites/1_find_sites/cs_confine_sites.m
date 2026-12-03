function [sites, ep] = cs_confine_sites(T, opts)
%CS_CONFINE_SITES  Contact-site candidates from what the molecules DO, as objects in space AND time.
%
% IN PLAIN WORDS
%   Finds candidate contact sites from what the molecules DO, not from where localizations pile up: a
%   site is a place where molecules from at least two different tracks were each held in a small
%   region for longer than chance would allow. The episodes are linked in space AND time, so a site can
%   drift as its organelles move, and the same spot used much later counts as a new site.
%
% HOW TO CALL IT
%   [sites, episodes] = cs_confine_sites(T)
%
% EXAMPLE
%   T = spt_track_states(Tracks(1));
%   [sites, ep] = cs_confine_sites(T);
%   plot(sites.x, sites.y, 'ro')           % where they are (um)
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   [sites, episodes] = cs_confine_sites(T)            T: one cell, after spt_track_states
%   [sites, episodes] = cs_confine_sites(T, struct('rLinkUm', 0.3, 'tLinkS', 10, 'minTracks', 2))
%
% WHY NOT DENSITY. A map of localization density mixes up how long molecules stay, how many pass
% through, and how much ER there is; and it has no time axis, so a site that moves with its
% mitochondrion smears into a streak or splits in two. Here:
%   1. EPISODES. A stretch of one track in which the molecule is CONFINED: T.confRatio below
%      opts.confMax for at least opts.minLocs localizations, AND too small for too long to be chance.
%      The ratio alone is not enough - it has no scale, and on a simulated network free molecules
%      gave as many low-ratio stretches as bound ones (198 vs 154, same ratios). So each stretch is
%      scored by the chance that a FREE molecule would have stayed within its radius R for its
%      duration t (Saxton 1993; Simson et al. 1995):  log psi = 0.2048 - 2.5117 * D * t / R^2,
%      L = -log10(psi) - 1, with D the cell's free diffusion coefficient (the fastest state of
%      spt_track_states, or opts.Dfree) and R the furthest it got from the stretch's centre. Kept
%      if L >= opts.minL: by default psi <= 1e-3.
%   2. SITES. Two episodes belong to the same site if they are within opts.rLinkUm of each other AND
%      no more than opts.tLinkS apart in time (overlapping counts as 0). Sites are the connected
%      groups. So a site can drift any distance, as long as each episode is near one that is close
%      to it in time - and two places used an hour apart are two sites.
%   3. RECURRENCE. One stuck molecule is not a site: a site needs episodes from at least
%      opts.minTracks different tracks.
% Organelle distance is REPORTED per site when the TrackStruct has it (T.dist.mito / .er), never used
% to find one: a site defined by the mitochondrion cannot then be tested against it.
%
% opts: .confMax [0.3]  .minLocs [8]  .minL [2]  .Dfree (um^2/s)  .rLinkUm [0.3]  .tLinkS [10]  .minTracks [2]
%       .dt (default T.frameInterval)
% OUTPUT
%   episodes : table - track, first, last (rows of T.matrix), n, t0, t1 (s), x, y (um), rgUm (rms
%              distance from its centre), Lconf (the score above), confRatio, slowShare (share of its localizations in the
%              slowest state; NaN without T.state), mitoUm, erUm (median; NaN without), site (0 = none)
%   sites    : table - site, nEpisodes, nTracks, t0, t1, lifeS, x, y (time-weighted centre), driftUm
%              (first to last episode centre), pathUm (centre to centre, in time order), rgUm,
%              dwellS (mean episode duration), occupancy (share of its life with a molecule
%              confined in it), slowShare, mitoUm, erUm
if nargin < 2 || ~isstruct(opts), opts = struct(); end
if ~isfield(T, 'confRatio'), error('cs_confine_sites:noConf', 'Run spt_track_states on this TrackStruct first (no T.confRatio).'); end
confMax = gf(opts, 'confMax', 0.3); minLocs = gf(opts, 'minLocs', 8); rL = gf(opts, 'rLinkUm', 0.3);
minL = gf(opts, 'minL', 2); tL = gf(opts, 'tLinkS', 10); minTr = gf(opts, 'minTracks', 2); dt = gf(opts, 'dt', gf(T, 'frameInterval', 0.02));
M = T.matrix; nT = size(M, 2);
hasState = isfield(T, 'state') && ~isempty(T.state);
dm = []; de = [];
if isfield(T, 'dist') && isstruct(T.dist)
    if isfield(T.dist, 'mito'), dm = T.dist.mito; end
    if isfield(T.dist, 'er'), de = T.dist.er; end
end
Dfree = gf(opts, 'Dfree', []);
if isempty(Dfree) && isfield(T, 'stateInfo') && ~isempty(T.stateInfo.states), Dfree = max(T.stateInfo.states.D); end
if isempty(Dfree) || ~(Dfree > 0)                           % no states: from all one-frame steps, 2-D
    X = M(:, :, 2); Y = M(:, :, 3); F = M(:, :, 1);
    s2 = diff(X).^2 + diff(Y).^2; one = diff(F) == 1 | abs(diff(F) - dt) < 1e-9;
    Dfree = mean(s2(one & isfinite(s2))) / (4 * dt);
end
E = zeros(0, 15);
for j = 1:nT
    rr = find(isfinite(M(:, j, 2))); if numel(rr) < minLocs, continue; end
    c = T.confRatio(rr, j) < confMax;
    d = diff([false; c; false]); a = find(d == 1); b = find(d == -1) - 1;
    for q = 1:numel(a)
        if b(q) - a(q) + 1 < minLocs, continue; end
        ix = rr(a(q):b(q)); x = M(ix, j, 2); y = M(ix, j, 3); tc = M(ix, j, 1);
        if isfield(T, 'tSec') && ~isempty(T.tSec) && all(isfinite(T.tSec(ix, j))), ts = T.tSec(ix, j);
        elseif all(abs(tc - round(tc)) < 1e-6), ts = tc * dt; else, ts = tc; end
        ss = NaN; if hasState, ss = mean(T.state(ix, j) == 1); end
        mm = NaN; if ~isempty(dm), mm = median(dm(ix, j), 'omitnan'); end
        me = NaN; if ~isempty(de), me = median(de(ix, j), 'omitnan'); end
        R = max(hypot(x - mean(x), y - mean(y)));
        L = max(0, (2.5117 * Dfree * (ts(end) - ts(1)) / R^2 - 0.2048) / log(10) - 1);
        if L < minL, continue; end
        E(end+1, :) = [j, ix(1), ix(end), numel(ix), ts(1), ts(end), mean(x), mean(y), ...
                       sqrt(mean((x - mean(x)).^2 + (y - mean(y)).^2)), mean(T.confRatio(ix, j)), ss, mm, me, 0, L]; %#ok<AGROW>
    end
end
vnE = {'track','first','last','n','t0','t1','x','y','rgUm','confRatio','slowShare','mitoUm','erUm','site','Lconf'};
vnS = {'site','nEpisodes','nTracks','t0','t1','lifeS','x','y','driftUm','pathUm','rgUm','dwellS','occupancy','slowShare','mitoUm','erUm'};
if isempty(E), ep = array2table(E, 'VariableNames', vnE); sites = array2table(zeros(0, numel(vnS)), 'VariableNames', vnS); return; end
n = size(E, 1);
D = hypot(E(:, 7) - E(:, 7)', E(:, 8) - E(:, 8)');
gap = max(0, max(E(:, 5), E(:, 5)') - min(E(:, 6), E(:, 6)'));     % time between the two intervals
A = D <= rL & gap <= tL; A(1:n+1:end) = false;
cc = conncomp(graph(A));
S = zeros(0, numel(vnS)); id = 0;
for c = unique(cc)
    k = find(cc == c);
    if numel(unique(E(k, 1))) < minTr, continue; end
    id = id + 1; E(k, 14) = id;
    [~, o] = sort(E(k, 5)); k = k(o);
    dur = E(k, 6) - E(k, 5) + dt; w = dur / sum(dur);
    cx = sum(w .* E(k, 7)); cy = sum(w .* E(k, 8));
    life = max(E(k, 6)) - min(E(k, 5)) + dt;
    % occupied time: the union of the episodes' intervals
    iv = sortrows(E(k, 5:6)); occ = 0; s0 = iv(1, 1); e0 = iv(1, 2);
    for r = 2:size(iv, 1), if iv(r, 1) <= e0, e0 = max(e0, iv(r, 2)); else, occ = occ + e0 - s0 + dt; s0 = iv(r, 1); e0 = iv(r, 2); end, end
    occ = occ + e0 - s0 + dt;
    S(end+1, :) = [id, numel(k), numel(unique(E(k, 1))), min(E(k, 5)), max(E(k, 6)), life, cx, cy, ...
        hypot(E(k(end), 7) - E(k(1), 7), E(k(end), 8) - E(k(1), 8)), sum(hypot(diff(E(k, 7)), diff(E(k, 8)))), ...
        sqrt(sum(w .* ((E(k, 7) - cx).^2 + (E(k, 8) - cy).^2 + E(k, 9).^2))), mean(dur), min(1, occ / life), ...
        mean(E(k, 11), 'omitnan'), median(E(k, 12), 'omitnan'), median(E(k, 13), 'omitnan')]; %#ok<AGROW>
end
ep = array2table(E, 'VariableNames', vnE);
sites = array2table(S, 'VariableNames', vnS);
end

function v = gf(s, f, d), if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end, end
