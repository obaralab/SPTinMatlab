function spt_pair_hmm_smoke()
%SPT_PAIR_HMM_SMOKE  Bound or free from how a pair's separation moves: the model, held to simulations.
%
% Molecules of two colours diffuse in pairs of boxes. Within 100 nm of each other they bind; bound,
% colour 2 sits at a fixed offset from colour 1 and the two move as one; they part at k_off and
% diffuse away. Every position carries localization error, and every track is cut into pieces as
% real tracks are. The truth — which frames were bound — is kept.
%
% WHAT IS ASSERTED:
%   1. A KNOWN k_off COMES BACK, inside its 95% interval, with the localization noise that was put
%      in; and frame by frame the decoded state is the true one.
%   2. THE DISTANCE THRESHOLD ON THE SAME TRACKS READS HIGH: every pair within reach is timed, the
%      strangers passing included. The model is nearer the truth.
%   3. NOTHING BOUND, NOTHING REPORTED: independent molecules give "no binding detected", and the
%      time-shifted chance run is what says so.
%   4. NO SEPARATION SEEN is a limit, not a rate: k_off = 0 with an upper end.
%   5. A LIST OF PAIRS is followed and nothing else, with no chance run.
%   6. TWO IMMOBILE MOLECULES SIDE BY SIDE are not a complex: their separation holds still because
%      neither moves, which is no evidence.
%   7. ONE BAD LOCALIZATION DOES NOT END A STRETCH: with one position in fifty thrown 300 nm off,
%      k_off stays put; with the guard off it climbs. (The guard allows for one bad frame in twenty;
%      at one in twenty-five it is overrun and k_off reads half as high again.)
%   8. SLOW MOLECULES ARE SAID TO BE SLOW: when free and bound steps are too alike the result warns.
%
% Ported from dcSPT's tests/spt_pair_hmm_smoke (same fixtures, same thresholds).
% Synthetic; writes nothing.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder
spt_setup();
dt = 0.012; kOff = 5; sd = 0.025;

%% (1) a known rate, and the state of every frame ----------------------------------------------------
rng(104);
[D, T] = simDimers(struct('M',100, 'nT',1400, 'dt',dt, 'kOff',kOff, 'D',0.5, 'sd',sd, 'kEnd',5));
t0 = tic; H = spt_pair_hmm(D, struct('dt', dt, 'shiftS', [])); el = toc(t0);
q = H.par;
fprintf('(1) %s (%.1f s)\n', H.text, el);
assert(abs(q.kOff - kOff) < 0.3*kOff && q.kOffCI(1) <= kOff && kOff <= q.kOffCI(2), ...
    '(1) k_off should be %.1f /s, got %.3f [%.3f %.3f]', kOff, q.kOff, q.kOffCI);
sig = sqrt(2) * sd;                              % the separation's noise: both colours' errors
assert(abs(q.noiseUm - sig) < 0.2*sig, '(1) the noise should be %.0f nm, got %.0f', 1000*sig, 1000*q.noiseUm);
assert(q.stepRatio > 2 && isempty(H.warnings), '(1) a clean case should carry no warning: %s', strjoin(H.warnings, ' | '));
F = H.frames;
truth = T.bound(sub2ind(size(T.bound), T.boxOf(F.trackA), F.tp));
acc = mean(F.bound == truth);
% the model can only see a pair bound from its second bound frame: the first has no bound step yet
assert(acc > 0.9, '(1) the decoded state should be the true one in >90%% of frames (%.1f%%)', 100*acc);
assert(mean(F.pBound(truth)) > 0.8 && mean(F.pBound(~truth)) < 0.25, ...
    '(1) the probability of bound should be high where bound (%.2f) and low where not (%.2f)', ...
    mean(F.pBound(truth)), mean(F.pBound(~truth)));
St = H.stretches;
assert(height(St) == q.nStretch && q.nSeparated == nnz(St.endType == "separated") && ...
    all(ismember(St.endType, ["separated","A ended","B ended","both ended","movie end"])), '(1) the stretches table');
assert(abs(q.boundTime_s - nnz(truth)*dt) < 0.25*nnz(truth)*dt, '(1) the bound time should be near the true %.2f s (%.2f)', nnz(truth)*dt, q.boundTime_s);
fprintf('    k_off %.2f [%.2f %.2f] (truth %.1f); noise %.0f nm (truth %.0f); %.1f%% of %d frames decoded right\n', ...
    q.kOff, q.kOffCI, kOff, 1000*q.noiseUm, 1000*sig, 100*acc, height(F));

%% (2) the distance threshold on the same tracks --------------------------------------------------------
K = spt_pair_kinetics(D, struct('dt',dt, 'rInUm',0.15, 'rOutUm',0.30, 'gapTp',1, 'minTp',2, 'shiftS',[]));
assert(K.rates.kOff > 1.3*kOff && abs(q.kOff - kOff) < abs(K.rates.kOff - kOff), ...
    '(2) every pair within 150 nm, timed by distance, should read high (%.2f) and the model nearer (%.2f)', K.rates.kOff, q.kOff);
fprintf('(2) the distance threshold on every close pair: k_off %.2f; the model %.2f; truth %.1f\n', K.rates.kOff, q.kOff, kOff);

%% (3) nothing bound ---------------------------------------------------------------------------------
rng(5);
Dn = simDimers(struct('M',100, 'nT',1000, 'dt',dt, 'kOff',kOff, 'D',0.5, 'sd',sd, 'kEnd',5, 'never',true));
Hn = spt_pair_hmm(Dn, struct('dt', dt));
fprintf('(3) %s\n', Hn.text);
assert(contains(Hn.text, 'no binding detected') && ~isempty(Hn.warnings) && Hn.chance.n == 2, ...
    '(3) independent molecules should give no binding, with the chance run made: %s', Hn.text);
assert(Hn.par.logL < 15 && Hn.par.logL < 0.01 * q.logL, '(3) with next to no evidence: %.1f against %.0f where pairs did bind', Hn.par.logL, q.logL);

%% (4) no separation seen ------------------------------------------------------------------------------
rng(8);
D0 = simDimers(struct('M',25, 'nT',300, 'dt',dt, 'kOff',0, 'D',0.5, 'sd',sd, 'kEnd',5, 'startBound',true));
H0 = spt_pair_hmm(D0, struct('dt', dt, 'shiftS', []));
fprintf('(4) %s\n', H0.text);
assert(H0.par.kOff == 0 && H0.par.kOffCI(1) == 0 && H0.par.kOffCI(2) > 0 && H0.par.kOffCI(2) < 2 && ...
    H0.par.nSeparated == 0 && contains(H0.text, 'no separation'), ...
    '(4) pairs that never part: k_off 0 with an upper limit, got %.3g [%.3g %.3g]', H0.par.kOff, H0.par.kOffCI);

%% (5) only the pairs asked for ---------------------------------------------------------------------
pr = [H.pairs.trackA(1:3) H.pairs.trackB(1:3)];
Hp = spt_pair_hmm(D, struct('dt', dt, 'pairs', fliplr(pr), 'keepFrames', 'all'));
assert(Hp.par.nPairs == 3 && Hp.chance.n == 0 && isequal(sortrows([Hp.pairs.trackA Hp.pairs.trackB]), sortrows(pr)) && ...
    height(Hp.frames) == sum(Hp.pairs.n), '(5) a list of pairs: those, all their frames, and no chance run');
H1 = spt_pair_hmm(D, struct('dt', dt, 'pairs', pr(1,:), 'keepFrames', 'all'));
assert(H1.par.nPairs == 1 && height(H1.frames) == H1.pairs.n && width(H1.frames) == 11 && isnan(H1.frames.L(1)) && all(isfinite(H1.frames.L(2:end))), ...
    '(5) one pair alone: a row per frame (%d rows for %d frames)', height(H1.frames), H1.pairs.n);
He = spt_pair_hmm(D, struct('dt', dt, 'pairs', zeros(0,2)));
assert(He.par.nPairs == 0 && isnan(He.par.kOff) && ~isempty(He.warnings), '(5) an empty list follows nothing');
fprintf('(5) three pairs followed: %d frames; an empty list: "%s"\n', height(Hp.frames), He.text);

%% (6) immobile neighbours are not a complex ---------------------------------------------------------
rng(3);
Di = simDimers(struct('M',60, 'nT',400, 'dt',dt, 'kOff',kOff, 'D',0.0005, 'sd',sd, 'kEnd',5, 'never',true, 'box',0.15));
Hi = spt_pair_hmm(Di, struct('dt', dt, 'shiftS', []));
fprintf('(6) %s\n', Hi.text);
assert(contains(Hi.text, 'no binding detected'), ...
    '(6) two molecules that sit still side by side carry no evidence of being bound: %s', Hi.text);

%% (7) one bad localization is not an unbinding ------------------------------------------------------
rng(104);
Do = simDimers(struct('M',100, 'nT',1400, 'dt',dt, 'kOff',kOff, 'D',0.5, 'sd',sd, 'kEnd',5, 'outlier',0.02));
Hg = spt_pair_hmm(Do, struct('dt', dt, 'shiftS', []));
Hx = spt_pair_hmm(Do, struct('dt', dt, 'shiftS', [], 'eps', 1e-9));
fprintf('(7) one frame in 50 thrown 300 nm off: k_off %.2f [%.2f %.2f] with the guard, %.2f without (truth %.1f)\n', ...
    Hg.par.kOff, Hg.par.kOffCI, Hx.par.kOff, kOff);
assert(abs(Hg.par.kOff - kOff) < 0.35*kOff && Hx.par.kOff > 1.3*Hg.par.kOff, ...
    '(7) the guard should hold k_off near %.1f (%.2f) where without it a bad frame reads as a separation (%.2f)', ...
    kOff, Hg.par.kOff, Hx.par.kOff);

%% (8) too slow to tell ---------------------------------------------------------------------------------
rng(104);
Ds = simDimers(struct('M',100, 'nT',1400, 'dt',dt, 'kOff',kOff, 'D',0.03, 'sd',sd, 'kEnd',5));
Hs = spt_pair_hmm(Ds, struct('dt', dt, 'shiftS', []));
fprintf('(8) D = 0.03 um^2/s: free/bound step ratio %.2f; %s\n', Hs.par.stepRatio, strjoin(Hs.warnings, ' | '));
assert(Hs.par.stepRatio < 2 && any(contains(Hs.warnings, {'too alike', 'no binding'})), ...
    '(8) molecules too slow for their steps to differ from noise should be flagged (ratio %.2f)', Hs.par.stepRatio);

fprintf('\nSPT-PAIR-HMM SMOKE PASSED.\n');
end

% =================================================================================================
function [D, T] = simDimers(o)
% o.M pairs, each in its own box (side o.box, default 2 um, reflecting), o.nT timepoints.
% Free: the two diffuse independently at o.D. Within 0.1 um they bind at 20 /s (never, with
% o.never). Bound: colour 2 = colour 1 + a fixed offset (50 nm rms per axis, drawn at binding);
% they part at o.kOff, diffuse apart from where they are, and cannot rebind for 0.5 s — so a
% separation is a separation. Localization error o.sd on every position; with o.outlier, that share
% of colour-2 positions is thrown 0.3 um off. Tracks end at o.kEnd and resume under a new id after
% 2-5 unseen timepoints.
% T.bound [M x nT] the truth; T.boxOf(trackId) the box each track belongs to.
never = isfield(o,'never') && o.never; startBound = isfield(o,'startBound') && o.startBound;
L = 2; if isfield(o,'box'), L = o.box; end
pOut = 0; if isfield(o,'outlier'), pOut = o.outlier; end
pOff = 1 - exp(-o.kOff*o.dt); pBind = 1 - exp(-20*o.dt); st = sqrt(2*o.D*o.dt);
X = cell(o.M,1); T.bound = false(o.M, o.nT);
for i = 1:o.M
    c0 = [mod(i-1,15)*10, floor((i-1)/15)*10];
    pa = c0 + L*rand(1,2); pb = c0 + L*rand(1,2); bound = startBound; mu = 0.05*randn(1,2); wait = 0;
    xa = zeros(o.nT,2); xb = xa;
    for t = 1:o.nT
        pa = refl(pa + st*randn(1,2), c0, L);
        if bound && rand < pOff, bound = false; pb = pa + mu; wait = round(0.5/o.dt); end
        if ~bound
            pb = refl(pb + st*randn(1,2), c0, L); wait = wait - 1;
            if ~never && wait <= 0 && norm(pb - pa) < 0.1 && rand < pBind, bound = true; mu = 0.05*randn(1,2); end
        end
        if bound, pb = pa + mu; end
        T.bound(i,t) = bound;
        xa(t,:) = pa + o.sd*randn(1,2); xb(t,:) = pb + o.sd*randn(1,2);
        if rand < pOut, a = 2*pi*rand; xb(t,:) = xb(t,:) + 0.3*[cos(a) sin(a)]; end
    end
    X{i} = {xa, xb};
end
rows = cell(o.M,2); nextId = 0; boxOf = zeros(0,1);
pe = 1 - exp(-o.kEnd*o.dt);
for i = 1:o.M
    for c = 1:2
        ids = zeros(o.nT,1); keep = false(o.nT,1); nextId = nextId + 1; t = 1;
        while t <= o.nT
            ids(t) = nextId; keep(t) = true; boxOf(nextId,1) = i;
            if rand < pe, t = t + 1 + randi([2 5]); nextId = nextId + 1; else, t = t + 1; end
        end
        tp = (1:o.nT)'; xy = X{i}{c};
        rows{i,c} = [ids(keep), repmat(c, nnz(keep), 1), tp(keep), xy(keep,:)];
    end
end
A = vertcat(rows{:});
D = struct('spots', table(A(:,1), categorical(compose('c%d', A(:,2))), A(:,3), A(:,4), A(:,5), ...
    'VariableNames', {'trackId','ch','tp','x','y'}), 'dt', o.dt);
T.boxOf = boxOf;
end

function p = refl(p, c0, L)
% reflect into the box [c0, c0 + L]
p = abs(p - c0); p = L - abs(L - p); p = p + c0;
end
