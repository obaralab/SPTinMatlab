function R = spt_comotion(S, opts, stat)
%SPT_COMOTION  Do nearby trajectories move together? Step dot products, binned by separation.
%
% Ported from dcSPT's dc_comotion (the same method and the same tests, under this toolkit's names).
% Its input comes from a build through spt_pair_spots.
%
%   R = spt_comotion(S)                                   S from spt_pair_steps (drift-corrected)
%   R = spt_comotion(S, struct('rMaxUm', 3, 'nMin', 20, 'stat', 'same'))
%   R = spt_comotion('rescore', R, 'cos')                 the same steps, scored the other way
%
% For every pair of tracks that have a step starting at the SAME timepoint, this takes the two step
% vectors u and v and records
%
%       dot  = u . v                 um^2   — co-movement with its amplitude
%       cos  = u . v / (|u| |v|)            — direction alone, blind to how fast either was going
%       same = 2 u . v / (|u|^2 + |v|^2)    — direction AND length: did they take the same step
%       r    = |A(t) - B(t)|         um     — how far apart they were when they took the step
%
% and returns them two ways: every step binned by r (the curve), and every pair pooled over its own
% shared steps (which pairs).
%
% SAME: THE STATISTIC FOR A DIMER, AND THE DEFAULT. Two marks on one complex take the same step — the
% same direction and the same length. cos sees only the first: a step of 10 nm beside one of 200 nm
% in the same direction reads cos = 1. same = 2 u.v / (|u|^2 + |v|^2) = 1 - |u - v|^2 / (|u|^2 + |v|^2)
% is +1 only for identical steps, 0 for unrelated ones and -1 for opposite ones; equal directions with
% lengths in a ratio k score 2k / (1 + k^2) (0.8 at k = 2). It also stops a short step — whose
% direction is mostly localization error — counting as much as a long one: a 5 nm step against a
% 100 nm one scores at most 0.1 whatever its angle.
%
% POOLED, NOT AVERAGED. Over several steps the score is 2 sum(u.v) / sum(|u|^2 + |v|^2), each step
% weighted by its size — not the average of the per-step scores. For a rigidly bound pair, each
% colour adds its own localization error sigma to a shared true step of variance s^2 per axis, and
% the pooled score is s^2 / (s^2 + sigma_A^2 + sigma_B^2): 0.80 for 100 nm steps with 40 and 30 nm
% errors, and the test recovers 0.799. The average of the per-step scores reads 0.63 on the same
% steps, because a step whose true motion happens to be small is mostly noise and counts in full.
% On seven of the user's cells (2026-09-30) the pooled score told episodes from chance better than
% cos did (AUC 0.64 against 0.61; 0.75 against 0.70 for episodes of 5+ steps). 'stat', 'cos'
% restores the angle.
%
% ONE FORM FOR BOTH. Each step carries a numerator and a denominator — 2 u.v and |u|^2 + |v|^2 for
% the same-step score; cos and 1 for the angle — and every pair, bin, episode and null value is
% sum(num) / sum(den), with SE sqrt(sum((num - m den)^2)) / sum(den). For cos that is the plain mean.
% R.steps.score = num/den is the per-step value, for plotting.
%
% COS OR DOT. Between these two, use cos. A dot product is dominated by whichever pair happened to take
% the biggest steps, so a single fast excursion by two unrelated molecules outweighs a hundred quiet
% steps of a genuinely coupled pair; it is also in um^2, so it cannot be compared between datasets
% with different diffusion coefficients. cos answers "did they go the same way", which is the
% question, and its null does not depend on the step-size distribution. dot is kept because
% co-movement with amplitude is the stronger claim when you can make it.
%
% THE THIRD STATISTIC. corrNorm = <u.v> / sqrt(<|u|^2><|v|^2>) is a Pearson correlation of the step
% vectors. Between cos and dot: it weights by amplitude like dot, but is dimensionless like cos. For
% a pair whose steps vary a lot in size it is less noisy than mean-cos.
%
% THE BINNED CURVE IS DILUTED BY CHANCE ENCOUNTERS, AND THE PAIRS ARE NOT. A separation bin holds
% every pair that happened to be that far apart, so a genuinely coupled pair sits in it alongside all
% the unrelated tracks that merely wandered close. On a synthetic field of 42 tracks in 8 x 8 um with
% 14 coupled pairs, the coupled pairs read cos = 0.50 individually while the r <= 0.5 um bin reads
% 0.13 — roughly three quarters of the near-field step pairs were incidental. So .bins answers "is
% there co-motion at short range in this movie", and its height is NOT the coupling strength; .pairs
% answers "which pairs, and how strongly", and that is where the 0.50 is visible. Reading a coupling
% constant off the curve underestimates it by whatever the local density happens to be.
%
% (For 2D Gaussian steps sharing a fraction rho of their variance, E[cos] ~ (pi/4)*rho for small rho:
% a per-component correlation of 0.6 gives a mean cosine near 0.50, not 0.6.)
%
% WHAT THE NUMBER IS DILUTED BY. Localization error sigma adds an independent random vector to each
% step, of variance 2*sigma^2 per axis. It is independent between tracks, so it cannot CREATE
% correlation — it only shrinks the measured value toward zero, by roughly
% var_motion / (var_motion + 2 sigma^2) for each track. A measured 0.2 with noisy localization can be
% a true 0.4. This matters for interpreting the size of an effect and not at all for whether one
% exists.
%
% PAIRS OF THE SAME COLOUR ARE NOT THE SAME EVIDENCE. Two tracks of one colour that come within about
% a PSF can have their identities swapped by the linker, which manufactures correlation at exactly the
% separations of interest. Two tracks of DIFFERENT colours cannot: neither linker ever saw the other
% channel. R splits the pairs into 'cross' and 'same' for that reason; believe the cross-colour curve
% at small r, and treat the same-colour curve there as an upper bound.
%
% OPTIONS
%   .stat     'same'   the per-step score everything is computed from: 'same' (direction and length)
%                      or 'cos' (direction only)
%   .classes  "cross"  which pair classes to keep: "cross" (default), "same", or "all". Cross-colour
%                      only is the default because it is the evidence that cannot be faked by a
%                      linker swap, and because with two species it is the question being asked.
%                      "all" restores both and fills the 'same' rows of .bins.
%   .rMaxUm   3      ignore pairs further apart than this at that step (keeps the pair count sane)
%   .nearUm   []     the cutoff that defines "nearby". Only pairs whose median separation is within
%                    it get a row in R.pairs — those are the measurement. Steps at every separation
%                    up to rMaxUm are still kept in R.steps, because the far ones are what the null
%                    is built from and what says how many steps a correlation needs. Empty keeps
%                    every pair, which is the old behaviour and rarely what you want: a list of 939
%                    pairs where 900 are metres apart is not a list of candidates.
%   .nMin     20     a pair needs this many shared steps to get a row in R.pairs
%   .edgesUm  []     separation bin edges; default 0:0.1:1, then 1.25:0.25:2, then 2.5, 3
%   .maxPairs 5e6    guard: stop and say so rather than filling memory
%
% OUTPUT R
%   .steps   table, one row per simultaneous step pair: trackA trackB chA chB tp r dot cos same score
%            num den (the score's numerator and denominator),
%            the two positions the steps started from (xa ya xb yb, um) and the two step vectors
%            (uax uay ubx uby, um) — enough to draw the pair as a quiver without another lookup
%   .bins    table, one row per separation bin: rMid n meanScore seScore meanCos seCos shared
%            meanDot corrNorm, per class
%   .pairs   table, one row per pair with >= nMin shared steps: trackA trackB class n rMedian
%            meanScore seScore z meanCos shared meanDot corrNorm — meanScore is the pooled score,
%            z = meanScore / seScore; shared is the pooled same-step score whichever stat is chosen
%   .stat    which score; .params what was used
%
% Judge a number in .bins or .pairs against spt_comotion_null, never against zero: zero is the null
% only if there is no drift, no flow and no shared confinement, and the far field measures whether
% that is true here.

if ischar(S) || isstring(S)
    assert(strcmpi(S, 'rescore'), 'spt_comotion:mode', 'unknown mode ''%s''', S);
    R = rescore(opts, stat);
    return
end
if nargin < 2 || ~isstruct(opts), opts = struct(); end
stat  = lower(char(getf(opts,'stat', 'same')));
assert(any(strcmp(stat, {'same','cos'})), 'spt_comotion:stat', 'stat is ''same'' or ''cos'', not ''%s''', stat);
rMax  = getf(opts,'rMaxUm', 3);
cls0  = string(getf(opts,'classes', "cross"));
nMin  = getf(opts,'nMin', 20);
nearUm = getf(opts,'nearUm', []);
maxP  = getf(opts,'maxPairs', 5e6);
edges = getf(opts,'edgesUm', [0:0.1:1, 1.25:0.25:2, 2.5, 3]);
edges = unique([edges(:)' rMax]);
edges = edges(edges <= rMax);

assert(~isempty(S), 'spt_comotion:noSteps', 'no steps to pair');
assert(numel(unique(S.span)) == 1, 'spt_comotion:mixedSpan', ...
    ['the step table mixes spans (%s). A step over two timepoints is not simultaneous with one over ' ...
     'a single timepoint and is on average longer; pair only steps of equal span (spt_pair_steps defaults ' ...
     'to span 1).'], mat2str(unique(S.span)'));

% ---- pair up every pair of steps that start at the same timepoint ------------------------------
[g, tps] = findgroups(S.tp0);
nPer = accumarray(g, 1);
est  = sum(nPer .* (nPer-1) / 2);
assert(est <= maxP, 'spt_comotion:tooManyPairs', ...
    ['%.3g simultaneous pairs, over the %.3g cap. Raise maxPairs, shorten the movie, or raise the ' ...
     'detection threshold — this grows as the square of the number of tracks alive at once.'], est, maxP);

% Collected per timepoint and concatenated ONCE. Growing ten arrays inside a loop over every
% timepoint copies all of them on every iteration: on a 1500-frame cell that was the difference
% between a second and a tenth of one, for arithmetic that had not changed.
cA = cell(numel(tps),1); cB = cA; cTP = cA; cRR = cA; cDT = cA; cCS = cA; cSM = cA;
cuA = cA; cuB = cA; cpA = cA; cpB = cA;
% When only cross-colour pairs are wanted, pair the two colours DIRECTLY rather than forming every
% pair at the timepoint and throwing the same-colour half away. That is nA*nB comparisons instead of
% m(m-1)/2, and it skips building an m x m logical at every one of thousands of timepoints.
chNum = double(S.ch);
crossOnly = (cls0 == "cross") && numel(unique(chNum)) == 2;
c1 = min(chNum); 
for k = 1:numel(tps)
    idx = find(g == k);
    m = numel(idx);
    if m < 2, continue; end
    if crossOnly
        ia = idx(chNum(idx) == c1); ib = idx(chNum(idx) ~= c1);
        if isempty(ia) || isempty(ib), continue; end
        a = repelem(ia, numel(ib));
        b = repmat(ib, numel(ia), 1);
    else
        [i1, i2] = find(triu(true(m), 1));
        a = idx(i1); b = idx(i2);
    end
    dx = S.x(a) - S.x(b);  dy = S.y(a) - S.y(b);
    r  = hypot(dx, dy);
    in = r <= rMax;
    if ~any(in), continue; end
    a = a(in); b = b(in); r = r(in);
    ua = [S.ux(a) S.uy(a)];  ub = [S.ux(b) S.uy(b)];
    d  = sum(ua .* ub, 2);
    la = hypot(ua(:,1),ua(:,2)); lb = hypot(ub(:,1),ub(:,2));
    c  = d ./ max(la .* lb, eps);
    c(la <= 0 | lb <= 0) = NaN;            % a zero-length step has no direction
    sm = 2 * d ./ (la.^2 + lb.^2);         % one still and one moving is 0: not the same step
    sm(la <= 0 & lb <= 0) = NaN;
    cA{k} = S.trackId(a); cB{k} = S.trackId(b);
    cTP{k} = repmat(tps(k), numel(a), 1); cRR{k} = r; cDT{k} = d; cCS{k} = c; cSM{k} = sm;
    cuA{k} = ua; cuB{k} = ub;
    cpA{k} = [S.x(a) S.y(a)]; cpB{k} = [S.x(b) S.y(b)];
end
A = vertcat(cA{:}); B = vertcat(cB{:}); TP = vertcat(cTP{:});
RR = vertcat(cRR{:}); DT = vertcat(cDT{:}); CS = vertcat(cCS{:}); SM = vertcat(cSM{:});
uA = vertcat(cuA{:}); uB = vertcat(cuB{:});
pA = vertcat(cpA{:}); pB = vertcat(cpB{:});
if isempty(A)
    A = zeros(0,1); B = A; TP = A; RR = A; DT = A; CS = A; SM = A;
    uA = zeros(0,2); uB = uA; pA = uA; pB = uA;
end

% A lookup ARRAY indexed by track id, not a containers.Map: one hash lookup per step pair adds up
% over tens of thousands of them, and track ids are small consecutive integers.
[uid, iu] = unique(S.trackId);
chNames = string(S.ch(iu));
lut = strings(max(uid)+1, 1);
lut(uid+1) = chNames;
chA = lut(A+1);
chB = lut(B+1);
cls = repmat("same", numel(A), 1);
cls(chA ~= chB) = "cross";

% Drop the classes the caller did not ask for BEFORE anything is binned or pooled, so a count in
% .bins is a count of what was actually used.
if cls0 ~= "all"
    keepC = cls == cls0;
    % the message's arguments are built before the test, so none may assume a pair exists
    other = "no"; if ~isempty(cls), other = cls(1); end
    assert(any(keepC), 'spt_comotion:noPairsOfClass', ...
        ['no %s-colour pairs: %d pairs found, all %s-colour. With classes="cross" both colours must ' ...
         'have tracks alive at the same timepoints and within rMaxUm of each other.'], ...
        cls0, numel(A), other);
    A=A(keepC); B=B(keepC); chA=chA(keepC); chB=chB(keepC); cls=cls(keepC);
    TP=TP(keepC); RR=RR(keepC); DT=DT(keepC); CS=CS(keepC); SM=SM(keepC); uA=uA(keepC,:); uB=uB(keepC,:);
    pA=pA(keepC,:); pB=pB(keepC,:);
end

% The step VECTORS are kept, not just the products: the time-shifted null in spt_comotion_null needs
% to pair A's step with B's from another moment, which cannot be recovered from a cosine.
R.steps = table(A, B, chA, chB, cls, TP, RR, DT, CS, SM, ...
    pA(:,1), pA(:,2), pB(:,1), pB(:,2), uA(:,1), uA(:,2), uB(:,1), uB(:,2), ...
    'VariableNames', {'trackA','trackB','chA','chB','class','tp','r','dot','cos','same', ...
                      'xa','ya','xb','yb','uax','uay','ubx','uby'});
R.steps = withScore(R.steps, stat);
R.stat = stat;
R.params = struct('rMaxUm',rMax, 'nMin',nMin, 'nearUm',nearUm, 'edgesUm',edges, 'classes',cls0, ...
                  'nSteps',height(S), 'nTracks',numel(unique(S.trackId)), 'nStepPairs',numel(A), ...
                  'stat',stat);
R = summarise(R);
end

% =================================================================================================
function R = rescore(R, stat)
% The same step pairs, scored the other way, without pairing them again. A result saved before the
% same-step score existed gets it here, from the step vectors it kept.
stat = lower(char(stat));
assert(any(strcmp(stat, {'same','cos'})), 'spt_comotion:stat', 'stat is ''same'' or ''cos'', not ''%s''', stat);
R.steps = withScore(R.steps, stat); R.stat = stat; R.params.stat = stat;
R = summarise(R);
end

function st = withScore(st, stat)
% the per-step same-step score, and the chosen score's numerator and denominator
aa = st.uax.^2 + st.uay.^2; bb = st.ubx.^2 + st.uby.^2; d = st.uax .* st.ubx + st.uay .* st.uby;
st.same = 2 * d ./ (aa + bb);
st.same(aa <= 0 & bb <= 0) = NaN;
if strcmp(stat, 'same'), num = 2 * d; den = aa + bb;
else, num = st.cos; den = ones(height(st), 1); end
bad = ~isfinite(num) | ~isfinite(den) | den <= 0;
num(bad) = 0; den(bad) = 0;                     % a step with nothing to score counts for nothing
st.num = num; st.den = den;
st.score = num ./ den; st.score(bad) = NaN;
end

function R = summarise(R)
% the curve and the pairs, from the step pairs and the chosen score
p = R.params; nMin = p.nMin; nearUm = p.nearUm; edges = p.edgesUm; cls0 = string(p.classes);
uA = [R.steps.uax R.steps.uay]; uB = [R.steps.ubx R.steps.uby];

% ---- the curve: every step, binned by separation ------------------------------------------------
R.bins = binUp(R.steps, uA, uB, edges, "all");
for c = ["cross","same"]
    m = R.steps.class == c;
    if any(m), R.bins = [R.bins; binUp(R.steps(m,:), uA(m,:), uB(m,:), edges, c)]; end
end
% With one class kept, the "all" rows duplicate it; say which class the analysis ran on.
R.class = cls0;

% ---- the pairs ----------------------------------------------------------------------------------
A = R.steps.trackA; B = R.steps.trackB;
if isempty(A), R.pairs = emptyPairs(); R.nearUm = nearUm; return; end
assert(max([A;B]) < 1e7, 'spt_comotion:trackIdRange', 'track ids must be below 1e7 to pack a pair key');
key = A * 1e7 + B;
[uk, ~, ic] = unique(key);
n   = accumarray(ic, 1);
sel = n >= nMin;
if ~any(sel)
    R.pairs = emptyPairs(); R.nearUm = nearUm; return
end
[mS, se] = pooled(R.steps.num, R.steps.den, ic);
mC  = accumarray(ic, R.steps.cos, [], @(v) mean(v,'omitnan'));
mD  = accumarray(ic, R.steps.dot, [], @(v) mean(v,'omitnan'));
mR  = accumarray(ic, R.steps.r,   [], @median);
sAA = accumarray(ic, sum(uA.^2,2), [], @mean);
sBB = accumarray(ic, sum(uB.^2,2), [], @mean);
cn  = mD ./ sqrt(max(sAA .* sBB, eps));
sh  = 2 * mD ./ max(sAA + sBB, eps);
first = accumarray(ic, (1:numel(ic))', [], @min);

R.pairs = table(floor(uk/1e7), mod(uk,1e7), R.steps.class(first), n, mR, mS, se, mS./max(se,eps), ...
    mC, sh, mD, cn, ...
    'VariableNames', {'trackA','trackB','class','n','rMedian','meanScore','seScore','z', ...
                      'meanCos','shared','meanDot','corrNorm'});
if ~isempty(nearUm)
    sel = sel & (mR <= nearUm);        % the measurement is the NEAR pairs; the far ones are the null
end
R.pairs = sortrows(R.pairs(sel,:), 'z', 'descend');
R.nearUm = nearUm;
end

% =================================================================================================
function T = binUp(St, uA, uB, edges, lbl)
b = discretize(St.r, edges);
ok = isfinite(b);
b = b(ok); St = St(ok,:); uA = uA(ok,:); uB = uB(ok,:);
nb = numel(edges) - 1;
n = accumarray(b, 1, [nb 1]);
[mS, sS] = pooled(St.num, St.den, b, nb);
mC = accumarray(b, St.cos, [nb 1], @(v) mean(v,'omitnan'), NaN);
sC = accumarray(b, St.cos, [nb 1], @(v) std(v,'omitnan'),  NaN);
mD = accumarray(b, St.dot, [nb 1], @(v) mean(v,'omitnan'), NaN);
aa = accumarray(b, sum(uA.^2,2), [nb 1], @mean, NaN);
bb = accumarray(b, sum(uB.^2,2), [nb 1], @mean, NaN);
T = table(repmat(lbl, nb, 1), (edges(1:end-1)+edges(2:end))'/2, edges(1:end-1)', edges(2:end)', ...
    n, mS, sS, mC, sC./sqrt(max(n,1)), 2*mD./max(aa+bb,eps), mD, mD./sqrt(max(aa.*bb,eps)), ...
    'VariableNames', {'class','rMid','rLo','rHi','n','meanScore','seScore','meanCos','seCos', ...
                      'shared','meanDot','corrNorm'});
T = T(n > 0, :);
end

function T = emptyPairs()
z = zeros(0,1);
T = table(z, z, strings(0,1), z, z, z, z, z, z, z, z, z, ...
    'VariableNames', {'trackA','trackB','class','n','rMedian','meanScore','seScore','z', ...
                      'meanCos','shared','meanDot','corrNorm'});
end

function [m, se] = pooled(num, den, g, n)
% sum(num)/sum(den) per group, and its SE by linearizing the ratio: sqrt(sum((num - m den)^2))/sum(den)
if nargin < 4, n = max([g; 0]); end
sN = accumarray(g, num, [n 1]); sD = accumarray(g, den, [n 1]);
m = sN ./ sD; m(sD <= 0) = NaN;
r = num - m(g) .* den;
se = sqrt(accumarray(g, r.^2, [n 1])) ./ sD; se(sD <= 0) = NaN;
end

function v = getf(s,f,d)
if isstruct(s) && isfield(s,f), v = s.(f); else, v = d; end
end
