function H = spt_pair_hmm(D, opts)
%SPT_PAIR_HMM  Bound or free, frame by frame, from how a pair's SEPARATION moves — and k_off from that.
%
% Ported from dcSPT's dc_pair_hmm (the same method and the same tests, under this toolkit's names).
% Its input comes from a build through spt_pair_spots.
%
%   H = spt_pair_hmm(D, struct('dt', 0.012))                              every pair that comes close
%   H = spt_pair_hmm(D, struct('dt', 0.012, 'pairs', [idA idB; ...]))     only these pairs
%
% THE QUESTION, AND WHY NOT A DISTANCE THRESHOLD. spt_pair_kinetics calls two molecules together
% while they are within a radius. That needs the radius, and it reads a pair that travels as one
% 200 nm apart as "apart". This asks a different question of the same tracks: does the vector from
% one molecule to the other STAY PUT, or does it WANDER?
%
%       d(t) = position of colour 2 - position of colour 1                 the separation vector
%
%   BOUND   the two are held together, so d(t) is a fixed offset plus localization noise:
%               d(t) = mu + e(t),   e ~ N(0, sigma^2) on each axis
%           It does not grow however far the pair travels.
%   FREE    each diffuses on its own, so d(t) is a random walk:
%               d(t) = d(t-1) + step,   step ~ variance vF on each axis,
%               2 vF = <|step of molecule 1|^2> + <|step of molecule 2|^2>
%           vF is not fitted: it is what the two tracks' own steps say an unrelated pair would do.
%
% A pair switches between the two from frame to frame — a two-state hidden Markov model:
%
%       P(bound -> free in one frame) = a = 1 - exp(-k_off dt)
%       P(free -> bound in one frame) = b kappa(r),   b = 1 - exp(-k_on dt)
%
% and k_off is the rate that makes the whole record most likely. Nothing is thresholded: every frame
% of every pair adds its evidence, weak or strong, and a track ending just ends the record, so there
% is no censoring to correct for.
%
% THE EVIDENCE OF ONE FRAME is a likelihood ratio, bound over free, for d(t) given what came before:
%
%       bound:  d(t) ~ N(lambda c, vB)       c = the median of the last separations seen (up to 3),
%                                                worth m of them (1, 2, or 3/1.4 for a median of 3)
%                                            lambda = tau^2 / (tau^2 + sigma^2/m)
%                                            vB = sigma^2 (1 + lambda/m)
%       free:   d(t) ~ t_nu(d(t-1), g vF)    g = frames since d was last seen
%
%       L(t) = (g vF / vB) exp(-|d(t) - lambda c|^2 / 2vB) (1 + |d(t) - d(t-1)|^2 / (nu g vF))^(nu/2 + 1)
%
% The bound line is what "a fixed offset plus noise" looks like one frame at a time. The offset mu
% is not known, so it is estimated from where the pair has just been (c — a median, so that one bad
% localization spoils one frame and not the three after it), and held to be small: mu ~ N(0, tau^2). tau, the REACH, is how far apart the two marks of one complex may sit — label
% geometry, channel registration. It is the only place distance enters, and softly:
%       lambda < 1 pulls a bound pair's expected separation a little toward zero, and
%       kappa(r) = exp(-r^2 / 2(tau^2 + sigma^2)) scales the chance of BINDING by the separation r
%       the pair had one frame earlier — and the chance that a pair first seen at r is already
%       bound, piB kappa(r).
% A pair 2 tau apart can still be bound if its separation holds still; one 5 tau apart all but
% cannot. (kappa uses the separation one frame EARLIER because that one is given. Use the one being
% explained and the model's probabilities no longer sum to one: it gets credit for a pair being
% close at no cost. For the same reason the first frame of a pair is given, not explained: being
% close earns nothing by itself — molecules gather on the same structures without being bound — and
% all the evidence comes from how the separation then moves.)
% The free line is a Student-t and not a Gaussian because vF is an estimate from the tracks' few
% steps: a Gaussian with an uncertain variance IS a t, fatter-tailed the fewer steps it rests on
% (nu = twice the number of steps the estimate is worth). With many steps it is the Gaussian.
%
% THREE GUARDS, each for a way the fit otherwise goes wrong:
%   1  A PAIR THAT HARDLY MOVES SAYS NOTHING: a frame counts only where the free step is at least
%      twice the bound jitter in rms (vF >= contrast vB, contrast 4); elsewhere L = 1. Two immobile
%      molecules side by side hold their separation as well as a complex does, and for the same
%      non-reason, so they are not called one. Only a pair that travels can be shown to travel
%      together. (It also stops the fit, where nothing is bound, from turning "bound" into a second
%      description of slow free motion.)
%   2  ONE BAD LOCALIZATION IS NOT AN UNBINDING: L' = (1 - eps) L + eps, eps = 0.05.
%   3  ONLY FRAMES STARTING WITHIN candUm COUNT. A pair is followed because it came within candUm at
%      some point, so a frame where it is further away is in the record only because the pair is on
%      its way in or out, and its next step leans inward — not a fair sample of free motion.
%
% CHANCE. Followed without a list of pairs, the same fit is run with colour 2 moved in time by a
% second each way (opts.shiftS): every molecule is where it was, moving as it did, but no pair is
% the same moment any more, so nothing in it is bound. What the model still finds there is what it
% finds in strangers passing — brief stretches of a frame or a few. The real result has to stand
% clear of it, and H.warnings says when it does not.
%
% INPUT
%   D     spt_pair_spots: .spots with trackId, ch, tp, x, y (um)
%   opts  .dt        s per timepoint (required)
%         .chA .chB  the two colours (default the first two)
%         .pairs     [n x 2] follow only these pairs (either order) — the app passes the pairs that
%                    move together (co-motion z >= 2), the ones spt_pair_kinetics times, so that the
%                    two methods answer for the same pairs. No chance run then.
%         .candUm    (0.5) without a list: a pair is followed if the two ever come this close
%         .minTp     (3)   and are tracked together at least this many timepoints
%         .reachUm   (0.15) tau. 'fit' fits it (needs many bound pairs; bounded 0.03-0.5)
%         .noiseUm   ([])   sigma, the noise of the separation = sqrt(sigma1^2 + sigma2^2) of the two
%                    colours' localization errors. Fitted when empty, up to .noiseMaxUm (0.06)
%         .shiftS    ([-1 1]) the chance run's time shifts, s (a third of the movie each way when it
%                    is shorter than that); [] skips it
%         .contrast  (4) .memory (3) .eps (0.05)  the guards above
%         .keepFrames ('bound') which pairs' frames to return: 'bound' | 'all' | 'none'
%
% OUTPUT H
%   .par       .kOff .kOffCI  95%, from the curvature of the log-likelihood at its top; where that
%                             gives none (a parameter at its limit, or NO SEPARATION SEEN) from the
%                             range of k_off within 1.92 log-likelihood units of the best. With no
%                             separation .kOff is 0 and .kOffCI(2) is the limit: k_off is below it.
%              .tauBound_s    1/kOff, the mean time bound
%              .kOn .kOnCI    per second, for a pair at contact (r = 0)
%              .piB           of pairs first seen at contact (r = 0), the share already bound
%              .noiseUm .reachUm .boundStepNm .freeStepNm (rms change of the separation in a frame,
%                             bound and free) .stepRatio (free/bound: below 2 the two are too alike)
%              .logL          log-likelihood GAINED over "no pair is ever bound": the evidence that
%                             there is binding at all
%              .nPairs .nFrames .boundFrames (expected) .boundTime_s .nPairsBound
%              .nStretch .nSeparated .nCut  the decoded stretches (below), for reading — k_off is
%                             NOT computed from them
%   .pairs     table: trackA trackB n mFum2 (2 vF: the pair's free relative step, mean square) nu
%              logLR (this pair's evidence for binding) pBound (mean posterior) boundTp nStretch
%   .frames    table: trackA trackB tp r dx dy (the separation vector, um) dStep (|d(t) - d(t-1)|)
%              L (the frame's likelihood ratio, after the guards; NaN at a pair's first frame)
%              kappa (how readily the pair binds from this separation) pBound (the probability
%              that the pair is bound at that frame, given its whole record) bound (the most
%              probable state sequence, Viterbi)
%              — with .par, enough to redo the forward pass by hand: docs/help.html does
%   .stretches table: trackA trackB tp0 tp1 nTp dur_s startType endType — the bound runs of that
%              sequence; endType "separated" or which track ended
%   .survival  Kaplan-Meier of those stretches (.t .S .n)
%   .chance    .shiftS .logL .boundTime_s .nStretch .kOff (means over the shifts) .n
%   .params .text .warnings
%
% WHAT IT ASSUMES. One k_off for every complex; Gaussian noise; frames independent given the state
% and the last few separations. The free step size is each track's average, so a molecule that
% switches between fast and slow is described by its mean. When a free pair's separation moves less
% than about twice as far a frame as a bound pair's, the two are too alike and k_off reads high
% (.stepRatio, and a warning). tests/spt_pair_hmm_smoke holds it to simulations where the truth is
% known.

if nargin < 2 || ~isstruct(opts), opts = struct(); end
assert(isfield(opts,'dt') && isfinite(opts.dt) && opts.dt > 0, 'spt_pair_hmm:dt', 'opts.dt (s per timepoint) is required');
p = struct('dt', opts.dt, 'candUm', getf(opts,'candUm',0.5), 'minTp', max(2, getf(opts,'minTp',3)), ...
    'eps', getf(opts,'eps',0.05), 'contrast', max(1, getf(opts,'contrast',4)), 'memory', max(1, round(getf(opts,'memory',3))), 'pairs', getf(opts,'pairs',[]), 'pairsOnly', isfield(opts,'pairs'), ...
    'reachUm', getf(opts,'reachUm',0.15), 'noiseUm', getf(opts,'noiseUm',[]), 'noiseMaxUm', getf(opts,'noiseMaxUm',0.06), ...
    'keepFrames', char(getf(opts,'keepFrames','bound')));
p.fitReach = ischar(p.reachUm) || isstring(p.reachUm);
p.fitNoise = isempty(p.noiseUm);
S = D.spots(isfinite(D.spots.trackId), :);
cats = categories(removecats(S.ch));
assert(numel(cats) >= 2, 'spt_pair_hmm:colours', 'two tracked colours are needed');
p.chA = char(getf(opts,'chA',cats{1})); p.chB = char(getf(opts,'chB',cats{2}));

p.shiftS = getf(opts, 'shiftS', []);
if ~isfield(opts, 'shiftS') && ~p.pairsOnly, p.shiftS = [-1 1]; end

H = analyse(S, p);
H.chance = struct('shiftS', zeros(1,0), 'logL', NaN, 'boundTime_s', NaN, 'nStretch', NaN, 'kOff', NaN, 'n', 0);
% CHANCE: the same fit on the same molecules with colour 2 moved in time by a second or so. Every
% molecule is where it was, moving as it did, but no pair is the same moment any more, so nothing in
% it is bound — what the model still finds there is what it finds in strangers passing. The real
% result has to stand clear of it. (Not run when the pairs were chosen beforehand: a shifted colour
% 2 has none of those pairs in it.)
if ~isempty(p.shiftS) && ~p.pairsOnly && H.par.nPairs > 0
    tp0 = min(S.tp); n = max(S.tp) - tp0 + 1;
    sh = unique(round(p.shiftS(:)' / p.dt)); sh = sh(sh ~= 0 & abs(sh) < n);
    if isempty(sh) && n >= 8
        % a movie shorter than the shifts asked for: a third of it each way instead
        sh = unique(round([-1 1] * n / 3)); sh = sh(sh ~= 0);
    end
    C = H.chance; C.shiftS = sh * p.dt;
    [ll, bt, ns, ko] = deal(nan(1, numel(sh)));
    for k = 1:numel(sh)
        Ss = S; m = Ss.ch == p.chB;
        t = Ss.tp(m) - tp0 + sh(k);
        Ss.tp(m) = mod(t, n) + tp0;
        Ss.trackId(m) = Ss.trackId(m) + 1e7 * (floor(t / n) - min(floor(t / n)) + 1);   % a track that wraps becomes two
        Hs = analyse(Ss, p);
        ll(k) = max(Hs.par.logL, 0); bt(k) = Hs.par.boundTime_s; ns(k) = Hs.par.nStretch; ko(k) = Hs.par.kOff;
    end
    C.logL = mean(ll, 'omitnan'); C.boundTime_s = mean(bt, 'omitnan'); C.nStretch = mean(ns, 'omitnan');
    C.kOff = median(ko, 'omitnan'); C.n = numel(sh);
    H.chance = C;
end
H.text = summaryText(H);
H.warnings = warningsOf(H);
end

% =================================================================================================
function H = analyse(S, p)
% gather the pairs, fit, decode
Q = gather(S, p);
H = struct('par', emptyPar(p), 'pairs', Q.pairs, 'frames', emptyFrames(), 'stretches', emptyStretches(), ...
    'survival', kmCurve([], false(0,1), p.dt), 'params', p, 'text', '', 'warnings', {{}});
H.par.nPairs = Q.nP; H.par.nFrames = sum(Q.len);
if Q.nP == 0, return; end

% ---- fit: the rates and the noise that make the record most likely ---------------------------
[th, ll, hess] = fitModel(Q, p);
P = unpack(th, p);
par = H.par;
par.kOff = P.kOff; par.kOn = P.kOn; par.piB = P.piB; par.noiseUm = P.sigma; par.reachUm = P.tau;
par.lambda = P.tau^2 / (P.tau^2 + P.sigma^2);
par.boundStepNm = 1000 * sqrt(2 * P.sigma^2 * (1 + par.lambda));   % with one earlier frame to go by
par.freeStepNm = 1000 * sqrt(median(Q.pairs.mFum2));
par.stepRatio = par.freeStepNm / par.boundStepNm;
par.logL = ll;
% 95% intervals from the curvature of the log-likelihood at its top, on the log of each rate
se = nan(numel(th), 1);
if all(isfinite(hess(:)))
    [Rc, flag] = chol((hess + hess')/2);
    if flag == 0, Ci = Rc \ (Rc' \ eye(numel(th))); se = sqrt(diag(Ci)); end
end
par.kOffCI = P.kOff * exp([-1.96 1.96] * se(1));
par.kOnCI  = P.kOn  * exp([-1.96 1.96] * se(2));
% Where the curvature gives no interval — a parameter against its limit, or NO SEPARATION SEEN, so
% that the likelihood only falls on one side — read it off the likelihood itself: every k_off whose
% log-likelihood is within 1.92 of the best (the other parameters held). With nothing seen to
% separate the lower end is 0 and the upper end is the limit: "k_off below this".
if any(~isfinite(par.kOffCI)) || P.kOff * par.nFrames * p.dt < 1e-3
    [par.kOffCI, zero] = sliceCI(th, ll, Q, p);
    if zero, par.kOff = 0; end
end
par.tauBound_s = 1 / par.kOff;

% ---- decode: each frame's probability of being bound, and the most probable sequence ---------
[~, post, vit, llPair, Lr, kapB] = forward(th, Q, p, true);
on = Q.mask;
par.boundFrames = sum(post(on));
par.boundTime_s = par.boundFrames * p.dt;
Tp = Q.pairs;
Tp.logLR = llPair;
Tp.pBound = sum(post .* on, 2) ./ Q.len;
Tp.boundTp = sum(vit & on, 2);
[St, nSt] = stretchesOf(vit, Q, p);
Tp.nStretch = nSt;
H.pairs = Tp; H.stretches = St;
par.nPairsBound = nnz(Tp.boundTp > 0);
par.nStretch = height(St); par.nSeparated = nnz(St.endType == "separated");
par.nCut = par.nStretch - par.nSeparated;
H.survival = kmCurve(St.nTp, St.endType == "separated", p.dt);
switch lower(p.keepFrames)
    case 'none', keep = false(Q.nP, 1);
    case 'all',  keep = true(Q.nP, 1);
    otherwise,   keep = Tp.boundTp > 0;
end
H.frames = framesOf(Q, post, vit, keep, Lr, kapB);
H.par = par;
end

function [ci, zero] = sliceCI(th, ll, Q, p)
% the range of k_off within 1.92 log-likelihood units of the best, the other parameters held
k = exp(linspace(log(1e-3), log(2 / p.dt), 80));
f = nan(size(k));
for i = 1:numel(k)
    t = th; t(1) = log(k(i)); f(i) = forward(t, Q, p, false);
end
top = max(ll, max(f));
ok = f >= top - 1.92;
ci = [NaN NaN]; zero = false;
if ~any(ok), return; end
ci = [k(find(ok, 1)), k(find(ok, 1, 'last'))];
zero = ok(1);                                % still within reach at the slowest rate tried: no lower end
if zero
    % NOTHING SEEN TO SEPARATE. The likelihood then only falls as k_off rises — exp(-k_off x the
    % time bound) — and the limit that 97.5% of such records would stay under is where it has
    % fallen to 0.025, 3.69 units down: the upper end of an exact two-sided 95% interval on zero
    % events, the one spt_pair_kinetics reports in the same case.
    ci = [0, k(find(f >= top - 3.69, 1, 'last'))];
end
end

% =================================================================================================
function Q = gather(S, p)
% Every pair that comes within candUm, as the sequence of its separation vector over the timepoints
% both tracks were seen. Padded into [pairs x position] matrices, longest pair first, so that the
% forward pass can run over all pairs at once.
A = sortrows(S(S.ch == p.chA, :), {'trackId','tp'}); B = sortrows(S(S.ch == p.chB, :), {'trackId','tp'});
[ta, tb] = deal(trackTable(A), trackTable(B));
Q = struct('nP', 0, 'len', zeros(0,1), 'mask', false(0,0), 'pairs', emptyPairs());
[pa, pb] = proximity(A, B, p.candUm);
if isempty(pa), return; end
[~, gA, gB] = findgroups(A.trackId(pa), B.trackId(pb));
cand = [gA gB];
if p.pairsOnly
    want = zeros(0,2);
    if ~isempty(p.pairs), want = sort(reshape(p.pairs, [], 2), 2); end
    cand = cand(ismember(sort(cand, 2), want, 'rows'), :);
end
[~, ia] = ismember(cand(:,1), ta.id); [~, ib] = ismember(cand(:,2), tb.id);
% each track's own mean squared step: what its motion says an unrelated partner would see
[mA, nA] = stepMs(A, ta); [mB, nB] = stepMs(B, tb);
seq = cell(size(cand,1), 1); len = zeros(size(cand,1), 1);
for c = 1:size(cand,1)
    ra = (ta.row0(ia(c)):ta.row1(ia(c)))'; rb = (tb.row0(ib(c)):tb.row1(ib(c)))';
    [tc, ja, jb] = intersect(A.tp(ra), B.tp(rb));
    len(c) = numel(tc);
    if len(c) < p.minTp, continue; end
    seq{c} = [double(tc), B.x(rb(jb)) - A.x(ra(ja)), B.y(rb(jb)) - A.y(ra(ja))];
end
ok = len >= p.minTp;
cand = cand(ok,:); seq = seq(ok); len = len(ok); ia = ia(ok); ib = ib(ok);
if isempty(len), return; end
[len, o] = sort(len, 'descend'); cand = cand(o,:); seq = seq(o); ia = ia(o); ib = ib(o);
nP = numel(len); L = len(1);
[tp, dx, dy] = deal(nan(nP, L));
for c = 1:nP
    tp(c, 1:len(c)) = seq{c}(:,1); dx(c, 1:len(c)) = seq{c}(:,2); dy(c, 1:len(c)) = seq{c}(:,3);
end
mask = ~isnan(tp);
gap = [nan(nP,1), diff(tp, 1, 2)];                       % frames since the separation was last seen
px = [nan(nP,1), dx(:,1:end-1)]; py = [nan(nP,1), dy(:,1:end-1)];
% Where a bound pair's separation is expected next: the MEDIAN of the last few it was seen at. The
% median and not the mean, so that one bad localization throws off one frame and not the three
% after it as well. cm is how many separations that centre is worth: all of them for one or two,
% and for three or more a median is worth about 1/1.4 of a mean.
sx = nan(nP, L, p.memory); sy = sx;
for k = 1:p.memory
    sx(:, k+1:end, k) = dx(:, 1:end-k); sy(:, k+1:end, k) = dy(:, 1:end-k);
end
nSeen = sum(~isnan(sx), 3);
Q.cx = median(sx, 3, 'omitnan'); Q.cy = median(sy, 3, 'omitnan');    % NaN where there is no earlier frame
Q.cm = nSeen; Q.cm(nSeen >= 3) = nSeen(nSeen >= 3) / 1.4;
mF = mA(ia) + mB(ib);
% the free step size is an ESTIMATE, good to about nu/2 steps (the two tracks' counts, combined as
% for a sum of two variances)
nu = 2 * mF.^2 ./ (mA(ia).^2 ./ nA(ia) + mB(ib).^2 ./ nB(ib));
Q.nP = nP; Q.len = len; Q.mask = mask; Q.tp = tp; Q.dx = dx; Q.dy = dy; Q.px = px; Q.py = py;
Q.gap = gap; Q.r2 = dx.^2 + dy.^2; Q.qF = (dx - px).^2 + (dy - py).^2;
Q.vF = mF / 2;                                           % per axis, per frame
Q.nu = nu;
Q.nAct = sum(mask, 1);                                   % pairs still running at each position
Q.lastA = ta.last(ia); Q.lastB = tb.last(ib); Q.tpMax = max(S.tp);
Q.pairs = table(cand(:,1), cand(:,2), len, mF, nu, nan(nP,1), nan(nP,1), zeros(nP,1), zeros(nP,1), ...
    'VariableNames', emptyPairs().Properties.VariableNames);
end

function [m, nEff] = stepMs(X, T)
% Each track's mean squared single-frame step (um^2, both axes), SHRUNK TOWARD ITS COLOUR'S TYPICAL
% VALUE in proportion to how few steps it rests on. A track of three steps gives a mean square that
% is off by a factor of two as often as not; taken at face value, a pair whose free step size was
% overestimated looks as if it were holding still — which is what "bound" looks like. On the log
% scale the estimate from n steps scatters by about 1/sqrt(n), the tracks themselves by tau0, and
% the two are combined in the usual way: weight n on the track's own value, 1/tau0^2 on the colour's.
m = nan(numel(T.id), 1); nEff = ones(numel(T.id), 1);
if isempty(X), return; end
same = [X.trackId(2:end) == X.trackId(1:end-1) & X.tp(2:end) - X.tp(1:end-1) == 1; false];
sq = [(X.x(2:end) - X.x(1:end-1)).^2 + (X.y(2:end) - X.y(1:end-1)).^2; NaN];
[~, g] = ismember(X.trackId, T.id);
n = accumarray(g(same), 1, [numel(T.id) 1]);
ssq = accumarray(g(same), sq(same), [numel(T.id) 1]);
has = n >= 1 & ssq > 0;
Lg = nan(numel(T.id), 1);
Lg(has) = log(ssq(has) ./ n(has)) + 1 ./ (2*n(has));     % the log of a mean of n squares reads low by 1/2n
long = has & n >= 5; if nnz(long) < 10, long = has; end
mu0 = median(Lg(long)); if ~isfinite(mu0), mu0 = log(0.01); end
t0 = max(var(Lg(long)) - mean(1 ./ n(long)), 0.05); if ~isfinite(t0), t0 = 0.05; end
Lg(has) = (n(has) .* Lg(has) + mu0 / t0) ./ (n(has) + 1 / t0);
Lg(~has) = mu0;
m = exp(Lg);
% how many steps the estimate is worth, its own and what the colour lent it
nEff = n .* has + 1 / t0;
end

% =================================================================================================
function [th, ll, hess] = fitModel(Q, p)
% maximum likelihood from a few starts (Nelder-Mead on the transformed parameters), then the
% curvature there
obj = @(t) -forward(t, Q, p, false);
best = Inf; th = [];
o = optimset('Display','off', 'TolX',1e-3, 'TolFun',1e-4, 'MaxFunEvals',500, 'MaxIter',500);
starts = [3 0.03; 30 0.03; 3 0.05];                      % k_off (/s), noise (um)
if ~p.fitNoise, starts = starts(1:2, :); end
for k = 1:size(starts, 1)
    t0 = pack(struct('kOff',starts(k,1), 'kOn',0.5, 'piB',0.2, 'sigma',starts(k,2), 'tau',0.15), p);
    [t, f] = fminsearch(obj, t0, o);
    if f < best, best = f; th = t; end
end
[th, best] = fminsearch(obj, th, o);                    % once more from the best: Nelder-Mead stalls
ll = -best;
n = numel(th); hess = nan(n); h = 0.02;
f0 = best;
for i = 1:n
    ei = zeros(size(th)); ei(i) = h;
    hess(i,i) = (obj(th + ei) - 2*f0 + obj(th - ei)) / h^2;
    for j = i+1:n
        ej = zeros(size(th)); ej(j) = h;
        hess(i,j) = (obj(th + ei + ej) - obj(th + ei - ej) - obj(th - ei + ej) + obj(th - ei - ej)) / (4*h^2);
        hess(j,i) = hess(i,j);
    end
end
end

function t = pack(P, p)
% [log kOff, log kOn, logit piB, sigma (bounded), tau (bounded)] — only the ones being fitted
t = [log(P.kOff), log(P.kOn), log(P.piB / (1 - P.piB))];
if p.fitNoise, t(end+1) = toBox(min(P.sigma, 0.9*p.noiseMaxUm), 0.005, p.noiseMaxUm); end
if p.fitReach, t(end+1) = toBox(P.tau, 0.03, 0.5); end
end

function P = unpack(t, p)
P.kOff = exp(t(1)); P.kOn = exp(t(2)); P.piB = 1 / (1 + exp(-t(3)));
k = 4;
if p.fitNoise, P.sigma = fromBox(t(k), 0.005, p.noiseMaxUm); k = k + 1; else, P.sigma = p.noiseUm; end
if p.fitReach, P.tau = fromBox(t(k), 0.03, 0.5); else, P.tau = p.reachUm; end
end

function t = toBox(x, lo, hi), u = (x - lo) / (hi - lo); t = log(u / (1 - u)); end
function x = fromBox(t, lo, hi), x = lo + (hi - lo) / (1 + exp(-t)); end

% =================================================================================================
function [ll, post, vit, llPair, Lr, kapB] = forward(th, Q, p, decode)
% The log-likelihood of every pair's record, as a ratio to "free throughout" — so 0 means the bound
% state explains nothing. With decode: each frame's posterior probability of bound (forward-
% backward) and the most probable state sequence (Viterbi).
P = unpack(th, p);
a = 1 - exp(-P.kOff * p.dt); b = 1 - exp(-P.kOn * p.dt);
lam = P.tau^2 ./ (P.tau^2 + P.sigma^2 ./ Q.cm);            % how far the last cm separations pin the offset down
vB = P.sigma^2 * (1 + lam ./ Q.cm);
zone = 2 * (P.tau^2 + P.sigma^2);                        % a bound pair's mean squared separation
kap = exp(-Q.r2 / zone);                                 % how readily a pair this far apart binds
% BINDING DEPENDS ON WHERE THE PAIR WAS, not on where it is now: the chance of binding in a frame
% is set by the separation one frame earlier, which is given, and never by the one being explained.
% (Let it depend on the current separation and the model can claim credit for a pair being close
% without that costing it anything — its probabilities no longer sum to one.)
kapPrev = [ones(Q.nP,1), kap(:,1:end-1)];
% ONLY FRAMES THAT START WITHIN candUm CARRY EVIDENCE. A pair is followed because it came within
% candUm at some point, so a frame where it is further away is in the record only because the pair
% is on its way in or out — its next step is not a fair sample of free motion (it leans inward).
% From within candUm the next step is unselected: the pair would be in the record whatever it did.
far = [false(Q.nP,1), Q.r2(:,1:end-1) > p.candUm^2];
kapPrev(far) = 0;
kapB = kap; kapB(Q.r2 > p.candUm^2) = 0;                % for the record: kappa as used for binding FROM each frame
vFg = Q.vF .* Q.gap;                                     % free: a random walk, so it grows with the gap
% A PAIR THAT HARDLY MOVES SAYS NOTHING. Where the free step is not at least `contrast` times the
% bound jitter in variance (twice, in rms), the frame carries no evidence, L = 1: two molecules
% sitting still side by side hold their separation as well as a complex does, and for the same
% non-reason. Only a pair that travels can be shown to travel together.
dull = vFg < p.contrast * vB;
qB = (Q.dx - lam .* Q.cx).^2 + (Q.dy - lam .* Q.cy).^2;
% FREE IS A STUDENT-t, not a Gaussian: the free step size of a pair is estimated from a handful of
% the two tracks' own steps, and a Gaussian with an uncertain variance IS a t — fatter in the tails
% the fewer steps the estimate rests on (nu). A plain Gaussian here is too sure of itself, and the
% fit then spends the "bound" state on mopping up its misfit.
logF = -(Q.nu/2 + 1) .* log1p(Q.qF ./ (Q.nu .* vFg));    % log of the t density, times 2 pi vFg
Lr = (vFg ./ vB) .* exp(min(-qB ./ (2*vB) - logF, 50));
Lr = (1 - p.eps) * Lr + p.eps;                           % one bad frame is not an unbinding
Lr(dull) = 1;
Lr(far) = p.eps;                                         % nothing is bound across more than candUm
% the transition over a gap of g frames, in closed form for two states
q = b * kapPrev; s = a + q; decay = (1 - s) .^ Q.gap;
pBF = a ./ s .* (1 - decay); pFB = q ./ s .* (1 - decay);
pFB(s == 0) = 0; pBF(s == 0) = 0;

nP = Q.nP; L = size(Q.mask, 2);
aB = zeros(nP, L); c = ones(nP, L);
% THE FIRST FRAME IS GIVEN, not explained: a pair first seen at separation r starts bound with
% probability piB kappa(r). Its being close earns nothing by itself — molecules gather on the same
% structures without being bound — so all the evidence comes from how the separation then moves.
w1 = P.piB * kap(:,1);
aB(:,1) = w1;
for j = 2:L
    i = 1:Q.nAct(j);
    prB = aB(i,j-1) .* (1 - pBF(i,j)) + (1 - aB(i,j-1)) .* pFB(i,j);
    wB = prB .* Lr(i,j); wF = 1 - prB;
    c(i,j) = wB + wF; aB(i,j) = wB ./ c(i,j);
end
llPair = sum(log(c), 2);
ll = sum(llPair);
if ~isfinite(ll), ll = -1e12; end
post = []; vit = [];
if ~decode, return; end

% backward: bB, bF scaled by the same c
bB = ones(nP, L); bF = ones(nP, L);
for j = L-1:-1:1
    i = 1:Q.nAct(j+1);
    eB = Lr(i,j+1) .* bB(i,j+1) ./ c(i,j+1); eF = bF(i,j+1) ./ c(i,j+1);
    bB(i,j) = (1 - pBF(i,j+1)) .* eB + pBF(i,j+1) .* eF;
    bF(i,j) = pFB(i,j+1) .* eB + (1 - pFB(i,j+1)) .* eF;
end
post = aB .* bB ./ max(aB .* bB + (1 - aB) .* bF, realmin);
post(~Q.mask) = 0;

% Viterbi, in logs
lg = @(x) log(max(x, realmin));
dB = lg(w1); dF = lg(1 - w1);
fromB = false(nP, L); fromF = false(nP, L);              % was the best predecessor bound?
for j = 2:L
    i = (1:Q.nAct(j))';
    toB_B = dB(i) + lg(1 - pBF(i,j)); toB_F = dF(i) + lg(pFB(i,j));
    toF_B = dB(i) + lg(pBF(i,j));     toF_F = dF(i) + lg(1 - pFB(i,j));
    fromB(i,j) = toB_B >= toB_F; fromF(i,j) = toF_B > toF_F;
    dB(i) = max(toB_B, toB_F) + lg(Lr(i,j)); dF(i) = max(toF_B, toF_F);
    % a pair whose record ends here keeps its final scores: later positions are not touched
end
vit = false(nP, L);
state = dB > dF;                                          % at each pair's own last position
for c0 = 1:nP
    z = state(c0);
    for j = Q.len(c0):-1:1
        vit(c0,j) = z;
        if j > 1
            if z, z = fromB(c0,j); else, z = fromF(c0,j); end
        end
    end
    % A bound run of ONE frame is not a stretch: being bound shows in how the separation moves from
    % one frame to the next, and a single frame has no such step behind it.
    zz = vit(c0, 1:Q.len(c0)); e = diff([false zz false]);
    i0 = find(e == 1); i1 = find(e == -1) - 1;
    for k = find(i1 == i0), vit(c0, i0(k)) = false; end
end
end

% =================================================================================================
function [St, nSt] = stretchesOf(vit, Q, p)
% the bound runs of the most probable sequence: when each began and ended, and how
rows = cell(0, 8); nSt = zeros(Q.nP, 1);
for c = 1:Q.nP
    z = vit(c, 1:Q.len(c)); tp = Q.tp(c, 1:Q.len(c));
    dz = diff([false z false]);
    i0 = find(dz == 1); i1 = find(dz == -1) - 1;
    nSt(c) = numel(i0);
    for k = 1:numel(i0)
        st = "came together"; if i0(k) == 1, st = "began together"; end
        if i1(k) < Q.len(c)
            et = "separated";
        else
            eA = Q.lastA(c) == tp(end); eB = Q.lastB(c) == tp(end);
            if tp(end) >= Q.tpMax, et = "movie end";
            elseif eA && eB, et = "both ended";
            elseif eA, et = "A ended";
            else, et = "B ended";
            end
        end
        n = tp(i1(k)) - tp(i0(k)) + 1;
        rows(end+1,:) = {Q.pairs.trackA(c), Q.pairs.trackB(c), tp(i0(k)), tp(i1(k)), n, n * p.dt, st, et}; %#ok<AGROW>
    end
end
if isempty(rows), St = emptyStretches();
else, St = cell2table(rows, 'VariableNames', emptyStretches().Properties.VariableNames);
end
end

function F = framesOf(Q, post, vit, keep, Lr, kapB)
F = emptyFrames();
if ~any(keep), return; end
m = Q.mask & keep;
idx = find(m); idx = idx(:);                 % columns, also when there is one pair and m is a row
[c, ~] = ind2sub(size(m), idx);
col = @(v) reshape(v, [], 1);
dStep = sqrt(Q.qF);
Lr(:,1) = NaN;                               % the first frame of a pair is given: it has no L
F = table(Q.pairs.trackA(c), Q.pairs.trackB(c), col(Q.tp(idx)), col(sqrt(Q.r2(idx))), col(Q.dx(idx)), col(Q.dy(idx)), ...
    col(dStep(idx)), col(Lr(idx)), col(kapB(idx)), col(post(idx)), col(vit(idx)), ...
    'VariableNames', emptyFrames().Properties.VariableNames);
F = sortrows(F, {'trackA','trackB','tp'});
end

function T = emptyPairs()
T = table(zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), ...
    'VariableNames', {'trackA','trackB','n','mFum2','nu','logLR','pBound','boundTp','nStretch'});
end
function T = emptyFrames()
T = table(zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), ...
    zeros(0,1), zeros(0,1), false(0,1), ...
    'VariableNames', {'trackA','trackB','tp','r','dx','dy','dStep','L','kappa','pBound','bound'});
end
function T = emptyStretches()
T = table(zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), strings(0,1), strings(0,1), ...
    'VariableNames', {'trackA','trackB','tp0','tp1','nTp','dur_s','startType','endType'});
end
function par = emptyPar(p)
par = struct('kOff',NaN, 'kOffCI',[NaN NaN], 'tauBound_s',NaN, 'kOn',NaN, 'kOnCI',[NaN NaN], 'piB',NaN, ...
    'noiseUm',NaN, 'reachUm',NaN, 'lambda',NaN, 'boundStepNm',NaN, 'freeStepNm',NaN, 'stepRatio',NaN, 'logL',NaN, 'nPairs',0, 'nFrames',0, ...
    'boundFrames',0, 'boundTime_s',0, 'nPairsBound',0, 'nStretch',0, 'nSeparated',0, 'nCut',0, 'eps',p.eps);
end

% =================================================================================================
function T = trackTable(X)
% per track: id, first/last timepoint and its block of rows (X sorted by track then timepoint)
T = struct('id', zeros(0,1), 'first', zeros(0,1), 'last', zeros(0,1), 'row0', zeros(0,1), 'row1', zeros(0,1));
if isempty(X), return; end
[g, id] = findgroups(X.trackId);
T.id = id;
T.first = splitapply(@min, X.tp, g); T.last = splitapply(@max, X.tp, g);
rows = (1:height(X))';
T.row0 = accumarray(g, rows, [], @min); T.row1 = accumarray(g, rows, [], @max);
end

function [ia, ib, d] = proximity(A, B, rMax)
% all (colour-1, colour-2) localization pairs at the same timepoint within rMax
ia = zeros(0,1); ib = zeros(0,1); d = zeros(0,1);
if isempty(A) || isempty(B), return; end
[tA, ~, gA] = unique(A.tp); [tB, ~, gB] = unique(B.tp);
[common, iA, iB] = intersect(tA, tB);
rowsA = accumarray(gA, (1:height(A))', [numel(tA) 1], @(v) {v});
rowsB = accumarray(gB, (1:height(B))', [numel(tB) 1], @(v) {v});
out = cell(numel(common), 3);
for k = 1:numel(common)
    ra = rowsA{iA(k)}; rb = rowsB{iB(k)};
    dd = hypot(A.x(ra) - B.x(rb)', A.y(ra) - B.y(rb)');
    [i, j] = find(dd <= rMax);
    i = i(:); j = j(:);
    out(k,:) = {ra(i), rb(j), reshape(dd(sub2ind(size(dd), i, j)), [], 1)};
end
ia = vertcat(out{:,1}); ib = vertcat(out{:,2}); d = vertcat(out{:,3});
end

function S = kmCurve(nTp, sep, dt)
% Kaplan-Meier of the decoded stretches: a stretch still bound when its record ended counts for as
% long as it was seen
S = struct('t', 0, 'S', 1, 'n', numel(nTp));
if isempty(nTp), return; end
s = 1; t = 0; v = 1;
for j = 1:max(nTp)
    atRisk = nnz(nTp >= j);
    if atRisk == 0, break; end
    s = s * (1 - nnz(sep & nTp == j) / atRisk);
    t(end+1) = j * dt; v(end+1) = s; %#ok<AGROW>
end
S.t = t; S.S = v;
end

function t = summaryText(H)
q = H.par; C = H.chance;
if q.nPairs == 0
    t = 'no pair of the two colours comes close enough, for long enough, to follow'; return
end
ch = '';
if C.n > 0
    ch = sprintf('; by chance (colour 2 shifted in time): %.3g s bound, evidence %.0f', C.boundTime_s, C.logL);
end
if ~detected(H)
    why = sprintf('evidence %.1f, in log-likelihood units', max(q.logL, 0));
    if q.logL > 10 && q.kOff * H.params.dt >= 1, why = 'nothing stays bound for longer than a frame'; end
    t = sprintf('%d pair(s) followed over %d frames: no binding detected (%s)%s', q.nPairs, q.nFrames, why, ch);
    return
end
if q.kOff == 0
    ko = sprintf('no separation: k_off < %.3g /s (95%%)', q.kOffCI(2));
else
    ko = sprintf('k_off %.3g /s [%.3g–%.3g], mean time bound %.3g s', q.kOff, q.kOffCI(1), q.kOffCI(2), q.tauBound_s);
end
t = sprintf(['%s; %d of %d pair(s) bound at some point, %.3g s bound in all (evidence %.0f); a bound pair''s ' ...
    'separation moves %.0f nm a frame (noise %.0f nm, reach %.0f nm)%s'], ...
    ko, q.nPairsBound, q.nPairs, q.boundTime_s, q.logL, q.boundStepNm, 1000*q.noiseUm, 1000*q.reachUm, ch);
end

function tf = detected(H)
% is there binding to speak of? The model must be clearly more likely with a bound state than
% without, some pair must actually be decoded as bound, and — where chance was run — the evidence
% must stand well clear of what strangers give
q = H.par; C = H.chance;
tf = q.logL > 10 && q.nStretch >= 1 && q.kOff * H.params.dt < 1;   % and a complex outlasts a frame
if tf && C.n > 0 && isfinite(C.logL), tf = q.logL > 3 * C.logL; end
end

function w = warningsOf(H)
q = H.par; C = H.chance; w = {};
if q.nPairs == 0, w{end+1} = 'no pair to follow'; return; end
if ~detected(H)
    if C.n > 0 && q.logL <= 3 * C.logL && q.logL > 10
        w{end+1} = sprintf(['no more binding than chance gives: evidence %.0f against %.0f with colour 2 ' ...
            'shifted in time. The rates describe strangers passing.'], q.logL, C.logL);
    else
        w{end+1} = 'no binding detected: the rates describe noise';
    end
    if q.stepRatio < 2
        w{end+1} = sprintf(['a free pair''s separation moves only %.1f times as far a frame as a bound pair''s: ' ...
            'too alike to tell apart'], q.stepRatio);
    end
    return
end
if C.n > 0 && C.boundTime_s > 0.25 * q.boundTime_s
    w{end+1} = sprintf(['%.0f%% of the bound time is what chance gives (%.3g of %.3g s): k_off is pulled up ' ...
        'by brief chance encounters. Time only the pairs that move together (opts.pairs) for the ' ...
        'complexes'' own rate.'], 100 * C.boundTime_s / q.boundTime_s, C.boundTime_s, q.boundTime_s);
end
if q.kOff > 0 && any(~isfinite(q.kOffCI))
    w{end+1} = 'the likelihood is flat in k_off: no interval could be made';
elseif q.kOff > 0 && q.kOffCI(2) > 20 * q.kOffCI(1)
    w{end+1} = sprintf('k_off is known only to within a factor of %.0f', q.kOffCI(2) / max(q.kOffCI(1), eps));
end
if q.boundFrames < 20
    w{end+1} = sprintf('only %.0f bound frames in all: too few for a rate', q.boundFrames);
end
if q.stepRatio < 2
    w{end+1} = sprintf(['a free pair''s separation moves only %.1f times as far a frame as a bound pair''s: ' ...
        'too alike to tell apart reliably (k_off reads high)'], q.stepRatio);
end
if isfinite(q.kOff) && q.kOff * H.params.dt > 0.7
    w{end+1} = 'complexes last about one frame: k_off is at the edge of what this frame rate can see';
end
if H.params.fitNoise && q.noiseUm > 0.98 * H.params.noiseMaxUm
    w{end+1} = sprintf(['the fitted noise is at its limit (%.0f nm): the bound state is being stretched to ' ...
        'fit something looser than two marks on one complex'], 1000 * H.params.noiseMaxUm);
end
end

function v = getf(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
