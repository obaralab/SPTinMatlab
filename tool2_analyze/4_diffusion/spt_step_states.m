function R = spt_step_states(stepUm, tauS, dim, opts)
%SPT_STEP_STATES  D at every step of every track, where it changes, and which diffusive state each stretch is.
%
% IN PLAIN WORDS
%   Finds where, along each track, the molecule changes speed, and sorts the pieces into a few STATES
%   (for example "slow" and "fast"). For each track, it finds the cut points that best split its
%   steps into stretches of constant diffusion coefficient (CHANGEPOINTS). Then it fits a small number
%   of states to all the stretches of all the tracks, and gives each stretch the state it fits best.
%
% HOW TO CALL IT
%   R = spt_step_states(stepUm, dtS)             R = spt_step_states(stepUm, tauS, dim, opts)
%
% EXAMPLE
%   steps = cellfun(@(t) hypot(diff(t(:,2)), diff(t(:,3))) * 0.108, tracks, 'UniformOutput', false);
%   R = spt_step_states(steps, 0.02);
%   R.states               % D of each state, its share of the time, its mean dwell time
%   R.state{1}             % the state of each step of track 1
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   R = spt_step_states(stepUm, dtS)                       straight-line steps, 2-D
%   R = spt_step_states(G.stepUm, tauS, G.dim, opts)       along-ER steps from spt_geo_steps
%
% WHAT FOR. The output STEP gives (Requena et al., Biophys. J. 2023, arXiv:2302.00410) - a diffusion
% coefficient at every time point of a single track, changes showing up as steps in it, states read
% off the values - but from the likelihood of Brownian steps instead of a trained network, so it runs
% in MATLAB with nothing to install or train, and says how sure it is in the same units throughout.
% It assumes normal diffusion with a piecewise-constant D; it does not give STEP's anomalous exponent.
% To run the real network, export with cs_step_export and use run_step.py --weights.
%
% HOW
%   1. CHANGEPOINTS, per track. A step of length r over time tau in d dimensions has
%          r^2 / d  ~  v * chi2_d / d,     v = 2*D*tau + 2*sigma^2   (variance per axis)
%      so a stretch of constant D costs  W*(log(Q/W) + 1), Q = sum r^2*(dt/tau), W = sum d  (-2 log
%      likelihood at its best v). The track is cut where the total cost plus opts.penalty*log(n) per
%      cut is smallest - over ALL ways of cutting it at once (optimal partitioning), not one cut at a
%      time - with no stretch shorter than opts.minSeg steps. Nothing is smoothed first.
%   2. STATES, over all tracks. Every stretch is one draw from a mixture of K states, each with its own
%      v: fitted by EM with the same likelihood, so a long stretch counts for more than a short one
%      and a short noisy stretch cannot invent a state. K = opts.K, or the best BIC up to opts.maxK
%      among fits whose states differ by at least opts.minRatio in v.
%   3. Each stretch takes its most likely state; neighbours in the same state are joined. So a cut
%      that noise made between two stretches of one state disappears again.
%
% INPUT
%   stepUm : 1xM cell, each (K-1)x1 step lengths in um (NaN = unknown: it ends a stretch)
%   tauS   : seconds each step spans: a scalar (every step one frame), or a 1xM cell like stepUm
%   dim    : 1 or 2, scalar or 1xM cell: 1 = motion along a tubule (spt_geo_steps .dim)          [2]
%   opts   : .dtS      the frame interval, s (default: the smallest tau)
%            .sigmaUm  localization error per axis, um                                         [0.03]
%            .minSeg   shortest stretch, steps                                                    [4]
%            .penalty  cost of a cut, x log(steps in the track)                                   [3]
%            .K        number of states ([] = choose)                                             []
%            .maxK     most states tried when choosing                                            [3]
%            .minRatio states must differ by this factor in step variance                         [2]
%            .blur     exposure / frame interval, 0-1: positions are averages over the exposure,
%                      which shortens steps; D is corrected by 1/(1 - blur/3)                     [0]
% OUTPUT
%   R.D      1xM cell, (K-1)x1: D of the stretch each step is in, um^2/s (NaN where the step is)
%   R.state  1xM cell, (K-1)x1: its state, 1 = slowest (0 where the step is NaN)
%   R.cp     1xM cell: the steps at which a new state begins
%   R.seg    table, one row per stretch: track, first, last (steps), n, durS, D, state, complete
%            (complete = a state change at both ends, so its duration is a whole dwell)
%   R.states table, one row per state: D, share (of time), nSeg, nExit (stretches seen to END in a
%            change of state), dwellS = time in the state / nExit (not counting the last minSeg
%            steps of a track, where a change could not be seen). That is the estimate of the mean
%            dwell that allows for tracks ending first (bleaching, blinking, leaving the field):
%            averaging only the stretches seen from start to finish keeps the short ones and came
%            out 5x too short on spt_simulate movies (0.06 s for a true 0.33 s). dwellCompleteS is
%            that biased average, for comparison only. dwellS is still an UPPER estimate: a release
%            shorter than minSeg steps before rebinding is not seen, so two dwells count as one
%            (same movies: 0.33 s true; 0.56 s found at the defaults on perfectly linked tracks,
%            0.28-0.49 s after real detection and linking, where wrong links add false exits).
%   R.K, R.bic (per K tried), R.opts, R.text
if nargin < 3 || isempty(dim), dim = 2; end
if nargin < 4 || ~isstruct(opts), opts = struct(); end
M = numel(stepUm);
if ~iscell(tauS), tauS = cellfun(@(s) repmat(tauS, numel(s), 1), stepUm, 'uni', 0); end
if ~iscell(dim), dim = cellfun(@(s) repmat(dim, numel(s), 1), stepUm, 'uni', 0); end
allTau = vertcat(tauS{:}); allTau = allTau(isfinite(allTau) & allTau > 0);
dt = getf(opts, 'dtS', min([allTau; Inf]));
sig = getf(opts, 'sigmaUm', 0.03); minSeg = max(2, round(getf(opts, 'minSeg', 4)));
pen = getf(opts, 'penalty', 3); Kfix = getf(opts, 'K', []); maxK = getf(opts, 'maxK', 3);
minRatio = getf(opts, 'minRatio', 2); blur = getf(opts, 'blur', 0);
fromV = @(v) max(0, (v - 2 * sig^2) / (2 * dt * (1 - blur / 3)));

% ---- 1. changepoints: stretches [track first last Q W durS]
seg = zeros(0, 6);
for m = 1:M
    s = stepUm{m}(:); n = numel(s);
    if n == 0, continue; end
    tau = tauS{m}(:); d = dim{m}(:);
    ok = isfinite(s) & isfinite(tau) & tau > 0;
    q = s.^2 .* (dt ./ tau); q(~ok) = 0;
    b = [0; find(~ok); n + 1];                             % unknown steps split the track
    for k = 1:numel(b) - 1
        i0 = b(k) + 1; i1 = b(k+1) - 1;
        if i1 < i0, continue; end
        c = cuts_(q(i0:i1), d(i0:i1), minSeg, pen) + i0 - 1;
        e = [i0, c, i1 + 1];
        for j = 1:numel(e) - 1
            ix = e(j):e(j+1) - 1;
            seg(end+1, :) = [m, ix(1), ix(end), sum(q(ix)), sum(d(ix)), sum(tau(ix))]; %#ok<AGROW>
        end
    end
end
R = struct('D', {cell(1, M)}, 'state', {cell(1, M)}, 'cp', {cell(1, M)});
for m = 1:M, n = numel(stepUm{m}); R.D{m} = nan(n, 1); R.state{m} = zeros(n, 1); R.cp{m} = zeros(1, 0); end
R.opts = struct('dtS', dt, 'sigmaUm', sig, 'minSeg', minSeg, 'penalty', pen, 'K', Kfix, 'maxK', maxK, ...
                'minRatio', minRatio, 'blur', blur);
if isempty(seg)
    R.seg = table(); R.states = table(); R.K = 0; R.bic = []; R.text = 'no steps'; return
end

% ---- 2. states
Q = seg(:, 4); W = seg(:, 5);
Ks = Kfix; if isempty(Ks), Ks = 1:maxK; end
bic = nan(1, max(Ks)); fits = cell(1, max(Ks));
for K = Ks
    [v, pk, ll] = mix_(Q, W, K);
    fits{K} = struct('v', v, 'p', pk);
    if isscalar(Ks) || K == 1 || all(v(2:end) ./ v(1:end-1) >= minRatio)
        bic(K) = -2 * ll + (2 * K - 1) * log(sum(W));
    end
end
[~, K] = min(bic);
v = fits{K}.v; pk = fits{K}.p;
lp = log(pk) - (W / 2) .* log(v) - Q ./ (2 * v);          % segments x K
[~, st] = max(lp, [], 2);

% ---- 3. join neighbours in the same state
J = zeros(0, 8);                                           % track first last Q W dur state complete
i = 1; nSeg = size(seg, 1);
while i <= nSeg
    j = i;
    while j < nSeg && seg(j+1, 1) == seg(i, 1) && seg(j+1, 2) == seg(j, 3) + 1 && st(j+1) == st(i), j = j + 1; end
    J(end+1, :) = [seg(i, 1), seg(i, 2), seg(j, 3), sum(seg(i:j, 4)), sum(seg(i:j, 5)), sum(seg(i:j, 6)), st(i), 0]; %#ok<AGROW>
    i = j + 1;
end
for r = 1:size(J, 1)
    m = J(r, 1); ix = J(r, 2):J(r, 3);
    R.D{m}(ix) = fromV(J(r, 4) / J(r, 5)); R.state{m}(ix) = J(r, 7);
    before = r > 1 && J(r-1, 1) == m && J(r-1, 3) == J(r, 2) - 1;
    after = r < size(J, 1) && J(r+1, 1) == m && J(r+1, 2) == J(r, 3) + 1;
    J(r, 8) = before && after;
    if before, R.cp{m}(end+1) = J(r, 2); end
end
R.seg = table(J(:,1), J(:,2), J(:,3), J(:,3) - J(:,2) + 1, J(:,6), fromV(J(:,4) ./ J(:,5)), J(:,7), logical(J(:,8)), ...
    'VariableNames', {'track','first','last','n','durS','D','state','complete'});
D = fromV(v(:)); share = zeros(K, 1); nS = zeros(K, 1); dwell = nan(K, 1); nEx = zeros(K, 1); dwC = nan(K, 1);
exits = [J(1:end-1, 1) == J(2:end, 1) & J(2:end, 2) == J(1:end-1, 3) + 1; false];   % followed by another state
for k = 1:K
    is = J(:, 7) == k;
    share(k) = sum(J(is, 6)) / sum(J(:, 6)); nS(k) = nnz(is);
    nEx(k) = nnz(is & exits);
    % time at risk: a change in the last minSeg steps of a track cannot be seen (the new state would
    % be too short to be a stretch), so that time is not time in which an exit could have been counted
    risk = J(is, 6) - ~exits(is) .* min(J(is, 6), minSeg * dt);
    if nEx(k) > 0, dwell(k) = sum(risk) / nEx(k); end
    c = is & J(:, 8) == 1;
    if any(c), dwC(k) = mean(J(c, 6)); end
end
R.states = table(D, share, nS, nEx, dwell, dwC, 'VariableNames', {'D','share','nSeg','nExit','dwellS','dwellCompleteS'});
R.K = K; R.bic = bic;
R.text = sprintf('%d state(s): D = %s um^2/s, share of time %s; %d changes of state in %d tracks', K, ...
    strjoin(arrayfun(@(x) sprintf('%.3g', x), D', 'uni', 0), ' / '), ...
    strjoin(arrayfun(@(x) sprintf('%.0f%%', 100 * x), share', 'uni', 0), ' / '), ...
    sum(cellfun(@numel, R.cp)), M);
end

% -------------------------------------------------------------------------------------------------
function c = cuts_(q, d, minSeg, pen)
% Optimal partitioning: the cuts that minimise  sum over stretches of W*(log(Q/W)+1)  +  beta per cut.
% Returns the first step of each new stretch.
n = numel(q); c = zeros(1, 0);
if n < 2 * minSeg, return; end
beta = pen * log(n);
cq = [0; cumsum(q)]; cw = [0; cumsum(d)];
F = inf(n + 1, 1); F(1) = -beta; last = zeros(n + 1, 1);   % F(t+1): best cost of steps 1..t
for t = minSeg:n
    s = [0, minSeg:t - minSeg]';                           % last cut after step s (0 = none)
    Qs = cq(t + 1) - cq(s + 1); Ws = cw(t + 1) - cw(s + 1);
    cost = F(s + 1) + Ws .* (log(max(Qs, realmin) ./ Ws) + 1) + beta;
    [F(t + 1), k] = min(cost); last(t + 1) = s(k);
end
t = n;
while last(t + 1) > 0, t = last(t + 1); c = [t + 1, c]; end %#ok<AGROW>
end

function [v, p, ll] = mix_(Q, W, K)
% EM for a K-state mixture over stretches; a stretch (Q, W) under variance v has log likelihood
% -(W/2) log v - Q/(2v). States returned slowest first.
v0 = max(Q ./ W, realmin);
[sv, o] = sort(v0); cw = cumsum(W(o)) / sum(W);
v = zeros(1, K);
for k = 1:K, v(k) = sv(find(cw >= (k - 0.5) / K, 1)); end   % start at evenly spaced weighted quantiles
v = v .* (1 + 1e-6 * (1:K));
p = ones(1, K) / K; ll = -Inf;
for it = 1:500
    a = log(p) - (W / 2) .* log(v) - Q ./ (2 * v);
    mx = max(a, [], 2); r = exp(a - mx); sr = sum(r, 2);
    llNew = sum(mx + log(sr)); r = r ./ sr;
    v = max(sum(r .* Q, 1) ./ max(sum(r .* W, 1), realmin), realmin);
    p = max(mean(r, 1), 1e-6); p = p / sum(p);
    if abs(llNew - ll) < 1e-8 * abs(llNew), ll = llNew; break; end
    ll = llNew;
end
[v, o] = sort(v); p = p(o);
end

function v = getf(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
