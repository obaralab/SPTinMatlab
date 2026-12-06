function spt_pair_kinetics_smoke()
%SPT_PAIR_KINETICS_SMOKE  On and off rates between the two colours, and why a track stopped.
%
% WHAT IS ASSERTED:
%   1. KNOWN RATES COME BACK. Pairs that bind at k_on = 1 /s and part at k_off = 2 /s, their colour-1
%      tracks cut short at 3 /s — faster than they part, as on the real data. k_off and k_on are
%      recovered within 20% and inside their 95% intervals, and the mean episode duration (what a
%      naive analysis reports) is shown to be badly off, because it takes every censored episode for
%      an unbinding.
%   2. A MINIMUM DURATION IS ACCOUNTED FOR, not just applied: with minTp = 3, k_off is still the truth.
%   3. COLOUR-2 TRACKS ENDING TOO leave k_off right; the lost joins show as "appeared", not as k_on.
%   4. NO BINDING, NO RATE: independent molecules in a crowded field give episodes — coincidences —
%      and the time-shifted chance run gives as many, which is what it says.
%   (dcSPT's item 5, why a track stopped, reads pixel intensities with dc_track_ends, which is not
%   ported; spt_pair_kinetics takes its table through opts.ends when there is one.)
%   6. THE SECOND-ORDER CONSTANT: molecules binding with a true k_on in um^2/s (hazard = k_on x free
%      partner density) give it back, less chance, from both colours' sides; the M^-1 s^-1 value is
%      that times h x N_A exactly, and K_D is k_off / k_on.
%
% Ported from dcSPT's tests/spt_pair_kinetics_smoke (same fixtures, same thresholds).
% Synthetic; writes nothing.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder
spt_setup();

dt = 0.01; nT = 2000; kOff = 2; kOn = 1; kEnd = 3;

%% (1) known rates, colour 1 fragmented ---------------------------------------------------------------
rng(7);
D = simPairs(100, nT, dt, kOn, kOff, kEnd, 0);
K = spt_pair_kinetics(D, struct('dt',dt, 'rInUm',0.15, 'rOutUm',0.30, 'minTp',1, 'shiftS',[-2 -1 1 2]));
R = K.rates;
fprintf('(1) %s\n', K.text);
assert(abs(R.kOff - kOff) < 0.2*kOff && R.kOffCI(1) <= kOff && kOff <= R.kOffCI(2), ...
    '(1) k_off should be %.1f /s, got %.3f [%.3f %.3f]', kOff, R.kOff, R.kOffCI);
assert(abs(R.kOnA - kOn) < 0.2*kOn && R.kOnACI(1) <= kOn && kOn <= R.kOnACI(2), ...
    '(1) k_on per colour-1 molecule should be %.1f /s, got %.3f [%.3f %.3f]', kOn, R.kOnA, R.kOnACI);
Ek = K.episodes(K.episodes.kept, :);
naive = 1 / mean(Ek.dur_s);
assert(naive > 1.5*kOff, '(1) the naive 1/mean-duration should be far too fast (%.2f)', naive);
assert(R.nCensored > R.nOff, '(1) most episodes should be censored, as designed');
assert(K.chance.excess > 3, '(1) real episodes should far exceed chance (excess %.1f)', K.chance.excess);
assert(R.medianCos > 0.3 && (isnan(K.chance.medianCos) || K.chance.medianCos < R.medianCos), ...
    '(1) bound pairs move together (median cos %.2f)', R.medianCos);
fprintf('    k_off %.2f (truth %.1f), k_on %.2f (truth %.1f); 1/mean duration would say %.2f; %d of %d censored\n', ...
    R.kOff, kOff, R.kOnA, kOn, naive, R.nCensored, R.nEpisodes);

%% (1b) coincidences among the episodes, taken away ------------------------------------------------------
% Unbound partners now wander the same 4 um box, so they also meet by chance — brief encounters that
% inflate k_off. Binding is rare (9% of the time), as on the real data. The raw k_off is pulled up by
% them; less chance, the true k_off comes back.
rng(6);
kOn2 = 0.3; kOff2 = 3;
Dc = simPairs(100, nT, dt, kOn2, kOff2, kEnd, 0, 'free');
Kc = spt_pair_kinetics(Dc, struct('dt',dt, 'rInUm',0.15, 'rOutUm',0.30, 'minTp',1));
Rc = Kc.rates;
assert(Rc.kOff > 1.2*kOff2, '(1b) chance encounters should pull the raw k_off up (%.2f)', Rc.kOff);
assert(abs(Rc.kOffCorr - kOff2) < 0.25*kOff2, '(1b) less chance, k_off should be %.1f, got %.3f [%.3f %.3f]', ...
    kOff2, Rc.kOffCorr, Rc.kOffCorrCI);
assert(abs(Rc.kOnACorr - kOn2) < 0.35*kOn2, '(1b) and k_on %.1f, got %.3f', kOn2, Rc.kOnACorr);
fprintf('(1b) with coincidences: raw k_off %.2f, less chance %.2f (truth %.1f); k_on raw %.2f, less chance %.2f (truth %.1f)\n', ...
    Rc.kOff, Rc.kOffCorr, kOff2, Rc.kOnA, Rc.kOnACorr, kOn2);

%% (2) the minimum duration is accounted for ---------------------------------------------------------
K3 = spt_pair_kinetics(D, struct('dt',dt, 'rInUm',0.15, 'rOutUm',0.30, 'minTp',3, 'shiftS',[]));
assert(abs(K3.rates.kOff - kOff) < 0.2*kOff, '(2) with minTp 3, k_off should still be %.1f, got %.3f', ...
    kOff, K3.rates.kOff);
assert(abs(K3.rates.kOnA - kOn) < 0.2*kOn, '(2) and k_on %.1f — joins that did not last are put back: %.3f', ...
    kOn, K3.rates.kOnA);
fprintf('(2) minTp 3: k_off %.2f, k_on %.2f from %d episodes\n', K3.rates.kOff, K3.rates.kOnA, K3.rates.nEpisodes);

%% (3) colour 2 fragmented too ---------------------------------------------------------------------
rng(8);
D2 = simPairs(100, nT, dt, kOn, kOff, kEnd, kEnd);
K2 = spt_pair_kinetics(D2, struct('dt',dt, 'rInUm',0.15, 'rOutUm',0.30, 'minTp',1, 'shiftS',[]));
assert(abs(K2.rates.kOff - kOff) < 0.2*kOff, '(3) k_off should survive both colours fragmenting: %.3f', K2.rates.kOff);
assert(K2.rates.nAppeared > 0.2*K2.rates.nEpisodes, '(3) joins during a colour-2 gap should show as appeared');
fprintf('(3) both colours fragmented: k_off %.2f; %d of %d episodes appeared rather than approached\n', ...
    K2.rates.kOff, K2.rates.nAppeared, K2.rates.nEpisodes);

%% (4) no binding ------------------------------------------------------------------------------------
rng(9);
D0 = simFree(250, nT, dt, kEnd, 16);
K0 = spt_pair_kinetics(D0, struct('dt',dt, 'rInUm',0.15, 'rOutUm',0.30, 'minTp',1));
assert(K0.rates.nEpisodes > 20, '(4) a crowded field should produce chance encounters');
assert(K0.chance.excess > 0.6 && K0.chance.excess < 1.6, ...
    '(4) with no binding, chance should explain the episodes (excess %.2f)', K0.chance.excess);
assert(any(contains(K0.warnings, 'chance')), '(4) and it should say so');
assert(K0.rates.kOnACorrCI(1) <= 0.02*K0.rates.kOnA, ...
    '(4) less chance, nothing should be left of k_on: %.3g [%.3g %.3g] of %.3g', K0.rates.kOnACorr, ...
    K0.rates.kOnACorrCI, K0.rates.kOnA);
fprintf('(4) no binding: %d episodes, chance %.1f (excess %.2f); k_on %.3g, less chance %.3g [%.3g–%.3g]\n', ...
    K0.rates.nEpisodes, K0.chance.meanEpisodes, K0.chance.excess, K0.rates.kOnA, K0.rates.kOnACorr, K0.rates.kOnACorrCI);

%% (6) the second-order constant, per partner density and in M^-1 s^-1 ------------------------------------
% Molecules of both colours diffuse in a 20 x 20 um field; a free colour-1 molecule binds a free
% colour-2 one with hazard k2 x (free colour-2 density) — a true bimolecular constant k2 in um^2/s.
% Slow, as membrane proteins are (0.1 um^2/s), so coincidences are few and what is tested is the
% density and the units; (1b) is where the chance subtraction is tested. Both sides must give k2 back,
% and the unit conversion is exact.
rng(12);
k2 = 5; kOff6 = 3; L = 20;
D6 = simBimolecular(60, L, nT, dt, k2, kOff6, kEnd, 0.1);
K6 = spt_pair_kinetics(D6, struct('dt',dt, 'rInUm',0.15, 'rOutUm',0.30, 'minTp',1, ...
    'fieldUm',[0 L 0 L], 'depthNm',10));
R6 = K6.rates;
assert(abs(R6.kOnACorr_2D - k2) < 0.35*k2 && abs(R6.kOnBCorr_2D - k2) < 0.35*k2, ...
    '(6) less chance, k_on should be %g um^2/s from both sides, got %.2f and %.2f', k2, R6.kOnACorr_2D, R6.kOnBCorr_2D);
assert(R6.kOnA_2D > R6.kOnACorr_2D, '(6) coincidences should inflate the raw constant');
f = 10e-3 * 1e-15 * 6.02214076e23;
assert(abs(R6.kOnACorr_M - R6.kOnACorr_2D*f) < 1e-9*R6.kOnACorr_M, '(6) M^-1 s^-1 = um^2/s x h x N_A');
assert(abs(R6.KD_M - R6.kOffCorr/R6.kOnACorr_M) < 1e-12, '(6) K_D = k_off / k_on');
K6b = spt_pair_kinetics('convert', struct('K', K6, 'depthNm', 20));
assert(abs(K6b.rates.kOnACorr_M - 2*R6.kOnACorr_M) < 1e-9*R6.kOnACorr_M && K6b.rates.kOnACorr_2D == R6.kOnACorr_2D, ...
    '(6) doubling h doubles the M^-1 s^-1 value and nothing else');
fprintf(['(6) second order: free partners %.3g /um^2; k_on %.2f um^2/s raw, %.2f / %.2f less chance ' ...
    '(truth %g); = %.3g /M/s at h 10 nm; K_D %.3g M\n'], R6.densB, R6.kOnA_2D, R6.kOnACorr_2D, ...
    R6.kOnBCorr_2D, k2, R6.kOnACorr_M, R6.KD_M);

%% (9) only the pairs asked for, and the simple measures ---------------------------------------------
Ka = spt_pair_kinetics(D, struct('dt',dt, 'rInUm',0.15, 'rOutUm',0.30, 'minTp',1, 'shiftS',[]));
assert(isnan(Ka.rates.kOffCorr) && isnan(Ka.chance.meanEpisodes), '(9) shiftS = [] runs no chance, as it says');
ea = Ka.episodes(Ka.episodes.kept, :);
[up, ~, gp] = unique([ea.trackA ea.trackB], 'rows');
[~, big] = max(accumarray(gp, ea.nTp));                       % the pair that spent longest together
want = up(big, :);
Kp = spt_pair_kinetics(D, struct('dt',dt, 'rInUm',0.15, 'rOutUm',0.30, 'minTp',1, 'shiftS',[], 'pairs',fliplr(want)));
ep = Kp.episodes;
assert(~isempty(ep) && all(ep.trackA == want(1) & ep.trackB == want(2)), '(9) only the pair asked for is timed, in either order');
assert(isequal(ep(:, {'tp0','tp1','endType'}), ea(ea.trackA == want(1) & ea.trackB == want(2), {'tp0','tp1','endType'})), ...
    '(9) and its stretches are the ones it has among all pairs');
Kn = spt_pair_kinetics(D, struct('dt',dt, 'rInUm',0.15, 'rOutUm',0.30, 'minTp',1, 'shiftS',[], 'pairs',zeros(0,2)));
assert(Kn.rates.nEpisodes == 0 && isnan(Kn.rates.kOff), '(9) an empty list times nothing');
Ra = Ka.rates;
assert(Ra.boundFracA > 0 && Ra.boundFracA < 1 && abs(Ra.boundFracA - Ra.timeTogether_s/(Ra.timeTogether_s + Ra.timeAloneA_s)) < 1e-12, ...
    '(9) the share of tracked time together');
j = find(Ka.survival.S <= 0.5, 1);
assert(Ra.nPairs == size(up,1) && ~isempty(j) && Ra.medianDwell_s == Ka.survival.t(j), ...
    '(9) the median time together is where the survival curve crosses a half');
assert(abs(Ra.medianDwell_s - log(2)/Ra.kOff) < 0.5*log(2)/Ra.kOff, ...
    '(9) and near ln2/k_off for one rate: %.3f against %.3f s', Ra.medianDwell_s, log(2)/Ra.kOff);
fprintf('(9) one pair timed alone: %d stretch(es); all pairs: median together %.3f s (ln2/k_off %.3f), %.1f%% of c1 time together\n', ...
    height(ep), Ra.medianDwell_s, log(2)/Ra.kOff, 100*Ra.boundFracA);
end

% =================================================================================================
function D = simPairs(M, nT, dt, kOn, kOff, kEndA, kEndB, mode)
% M isolated pairs, each in its own 4 um box 10 um from the next. Bound: colour 2 sits on colour 1
% (20 nm localization error each). Unbound, 'tethered' (default): colour 2 wanders 1.2-3 um away, so
% the two never meet by chance. 'free': it wanders the whole box, meeting colour 1 by chance; it
% leaves a complex by jumping >= 1 um away and joins one by jumping onto it. Tracks of colour 1 end at
% kEndA (and of colour 2 at kEndB), resuming after a 2-5 timepoint gap under a new id.
if nargin < 8, mode = 'tethered'; end
free = strcmp(mode, 'free');
pOff = 1 - exp(-kOff*dt); pOn = 1 - exp(-kOn*dt); Dc = 0.5; sd = 0.02;
X = cell(M, 1);
for i = 1:M
    c0 = [mod(i-1,10)*10, floor((i-1)/10)*10];
    pa = c0 + 2; bound = rand < kOn/(kOn+kOff);
    ang = 2*pi*rand; ofs = 2*[cos(ang) sin(ang)]; pb = c0 + 4*rand(1,2);
    xa = zeros(nT,2); xb = xa;
    for t = 1:nT
        pa = min(max(pa + sqrt(2*Dc*dt)*randn(1,2), c0), c0 + 4);
        if bound
            if rand < pOff
                bound = false; ang = 2*pi*rand; ofs = (1.5 + rand)*[cos(ang) sin(ang)];
                pb = c0 + 4*rand(1,2);
                while norm(pb - pa) < 1, pb = c0 + 4*rand(1,2); end
            end
        else
            if rand < pOn, bound = true; end
            ofs = ofs + sqrt(2*Dc*dt)*randn(1,2);
            r = norm(ofs); ofs = ofs / r * min(max(r, 1.2), 3);
            pb = min(max(pb + sqrt(2*Dc*dt)*randn(1,2), c0), c0 + 4);
        end
        xa(t,:) = pa + sd*randn(1,2);
        if bound, xb(t,:) = pa + sd*randn(1,2);
        elseif free, xb(t,:) = pb + sd*randn(1,2);
        else, xb(t,:) = pa + ofs;
        end
    end
    X{i} = {xa, xb};
end
D = assemble(X, nT, dt, kEndA, kEndB);
end

function D = simBimolecular(M, L, nT, dt, k2, kOff, kEndA, Dc)
% M molecules per colour in an L x L box (reflecting), diffusing at Dc um^2/s. Each frame every free
% colour-1 molecule binds with probability 1 - exp(-k2 * rhoFreeB * dt), to a free colour-2 molecule
% chosen at random, which jumps onto it; a complex parts at kOff, colour 2 jumping >= 1 um away.
% Colour-1 tracks end at kEndA; colour-2 tracks do not.
sd = 0.02; step = sqrt(2*Dc*dt);
pa = rand(M,2)*L; pb = rand(M,2)*L;
partner = zeros(M,1);                        % colour-1 i is bound to colour-2 partner(i), 0 if free
bOf = zeros(M,1);                            % and colour-2 j to colour-1 bOf(j)
XA = zeros(nT, M, 2); XB = XA;
pOff = 1 - exp(-kOff*dt);
for t = 1:nT
    pa = min(max(pa + step*randn(M,2), 0), L);
    freeB = find(bOf == 0);
    pb(freeB,:) = min(max(pb(freeB,:) + step*randn(numel(freeB),2), 0), L);
    for i = find(partner > 0)'
        if rand < pOff
            j = partner(i); partner(i) = 0; bOf(j) = 0;
            q = rand(1,2)*L; while norm(q - pa(i,:)) < 1, q = rand(1,2)*L; end
            pb(j,:) = q;
        end
    end
    for i = randperm(M)
        if partner(i) > 0, continue; end
        freeB = find(bOf == 0);
        if isempty(freeB), break; end
        if rand < 1 - exp(-k2 * numel(freeB) / L^2 * dt)
            j = freeB(randi(numel(freeB))); partner(i) = j; bOf(j) = i;
        end
    end
    b = partner > 0;
    pb(partner(b),:) = pa(b,:);              % a bound colour 2 sits on its colour 1
    XA(t,:,:) = pa + sd*randn(M,2); XB(t,:,:) = pb + sd*randn(M,2);
end
X = cell(M,1);
for i = 1:M, X{i} = {squeeze(XA(:,i,:)), squeeze(XB(:,i,:))}; end
D = assemble(X, nT, dt, kEndA, 0);
end

function D = simFree(M, nT, dt, kEnd, L)
% M molecules of each colour, independent, in an L x L um box
Dc = 0.5; X = cell(M,1);
for i = 1:M
    p = rand(2,2)*L; xa = zeros(nT,2); xb = xa;
    for t = 1:nT
        p = mod(p + sqrt(2*Dc*dt)*randn(2,2), L);
        xa(t,:) = p(1,:); xb(t,:) = p(2,:);
    end
    X{i} = {xa, xb};
end
D = assemble(X, nT, dt, kEnd, kEnd);
end

function D = assemble(X, nT, dt, kEndA, kEndB)
% positions -> the spots table spt_pair_spots makes, each molecule's record cut into tracks
rows = cell(numel(X), 2); nextId = 0;
for i = 1:numel(X)
    for c = 1:2
        k = [kEndA kEndB]; [ids, keep, nextId] = fragment(nT, dt, k(c), nextId);
        xy = X{i}{c};
        tp = (1:nT)';
        rows{i,c} = [ids(keep), repmat(c, nnz(keep), 1), tp(keep), xy(keep,:)];
    end
end
A = vertcat(rows{:});
spots = table(A(:,1), categorical(compose('c%d', A(:,2))), A(:,3), A(:,4), A(:,5), ...
    'VariableNames', {'trackId','ch','tp','x','y'});
D = struct('spots', spots, 'dt', dt);
end

function [ids, keep, nextId] = fragment(nT, dt, kEnd, nextId)
% a molecule observed as a sequence of tracks: each ends at rate kEnd, then 2-5 timepoints unseen
ids = zeros(nT,1); keep = false(nT,1);
p = 1 - exp(-kEnd*dt);
nextId = nextId + 1; t = 1;
while t <= nT
    ids(t) = nextId; keep(t) = true;
    if kEnd > 0 && rand < p
        t = t + 1 + randi([2 5]); nextId = nextId + 1;
    else
        t = t + 1;
    end
end
end

