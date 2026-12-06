function K = spt_pair_kinetics(D, opts)
%SPT_PAIR_KINETICS  How fast a colour-1 and a colour-2 molecule come together, and how fast they part.
%
% Ported from dcSPT's dc_pair_kinetics (the same method and the same tests, under this toolkit's names).
% Its input comes from a build through spt_pair_spots.
%
%   K = spt_pair_kinetics(D, struct('dt', 0.012))
%   K = spt_pair_kinetics(D, struct('dt', 0.012, 'rInUm', 0.25, 'rOutUm', 0.40, 'ends', E))
%
% THE QUESTION. The same protein carries one of two dyes. A colour-1 spot sitting on a colour-2 spot is
% two copies of the protein held together; the two drifting apart is that complex coming undone. So:
%
%       k_off = (episodes seen to END by the two separating) / (time spent together)
%       k_on  = (episodes seen to START by the two approaching) / (time spent alone)
%
% EVENTS OVER EXPOSURE, because most episodes are never seen to end. A track stops when its dye bleaches,
% blinks, leaves focus or the linker loses it — on the data this was written for, a colour-1 track
% lasts 69 ms on average — and an episode that is still together when one of its two tracks stops
% lasted AT LEAST that long. It is RIGHT-CENSORED: its time counts, it is not an unbinding. Counting it
% as one is the classic error — the apparent off-rate becomes k_off + (rate tracks end), which here is
% ~15 /s whatever the biology — and averaging the durations seen has the same bias. Events over
% exposure is the maximum-likelihood rate for a constant hazard with censoring, the estimator
% SPTinMatlab's cs_zone_kinetics uses for binding to an organelle.
%
% Time is DISCRETE here, so the count is of transitions, not seconds: an episode together at N
% timepoints that then separates made N attempts to leave and succeeded once; one that was censored made
% N-1 and never did. p = events / attempts, and k = -log(1-p)/dt, which is events/exposure when p is
% small and stays right when it is not (a pair that parts after two frames is not k = 1/(2 dt)).
%
% WHAT "TOGETHER" MEANS — a Schmitt trigger on the pair's separation, the rule cs_engage_detect uses:
%   ENTER when the two come within rInUm;
%   STAY while within rOutUm, a larger radius, so a pair sitting at one threshold does not chatter;
%   TOLERATE up to gapTp timepoints beyond rOutUm (or unseen) without ending it — localization error
%     alone throws single points out;
%   END — "separated" — when they are measured further apart than that for longer, both still tracked.
% An episode must last minTp timepoints to count. The minimum is accounted for, not just applied:
% attempts are counted from the minimum on, so a cut of 2 frames does not make complexes look stable.
%
% HOW AN EPISODE STARTS — k_on counts only the ones it can vouch for:
%   approach   both tracks were seen APART first, then came together: a binding event.
%   appeared   one track began already next to the other (or both began together): the complex came
%              into view, or a dye turned on in it. Its time counts as together, but it is not a
%              binding that was seen, and k_on does not count it.
% HOW IT ENDS:
%   separated  measured apart for more than gapTp timepoints: the k_off event.
%   A ended / B ended / both ended / movie end — censored. "both ended" together is itself evidence
%              of a complex: the two left focus (or the field) as one.
% Pass opts.ends (from dcSPT's dc_track_ends) and a censored end also says WHY the track stopped — its spot
% stepped off to background (bleach or blink) or the light was still there when the tracker lost it.
%
% CHANCE. Two unrelated molecules pass within rIn by accident, and in a crowded field often. The same
% analysis is run with colour 2 shifted in TIME by a second or more (opts.shiftS): every molecule is
% where it was, on the same structures, but no pair is the same moment any more. What survives that is
% chance; the real result has to exceed it. A time shift and not a spatial one because the same protein
% in two colours sits on the same organelles — moving colour 2 off them would make chance look rarer
% than it is.
%
% INPUT
%   D     spt_pair_spots: .spots with trackId, ch, tp, x, y (um)
%   opts  .dt       s per timepoint (required)
%         .rInUm    (0.25) .rOutUm (0.40) .gapTp (1) .minTp (2)
%         .chA .chB the two colours (default the first two categories)
%         .ends     table from dcSPT's dc_track_ends (trackId, endClass) — optional
%         .shiftS   ([-2 -1 1 2]) time shifts for chance, s; [] skips it
%         .pairs    [n x 2] track ids: measure ONLY these pairs (either order). The app passes the
%                   pairs that MOVE TOGETHER — co-motion pairs with z >= 2 — so that a stretch
%                   together is a stretch of two molecules known to be travelling as one, and its
%                   end by separation is that complex coming apart, not two strangers passing. With
%                   the pairs chosen this way there is no chance run to subtract (pass shiftS = []):
%                   a time-shifted colour 2 has none of these pairs in it.
%         .minCos   (-Inf) keep only episodes whose two tracks' simultaneous steps have at least this
%                   mean cosine — "moving together", not just near. Off by default: a complex
%                   diffusing slowly takes steps no bigger than the localization error, whose
%                   directions are noise.
%         .minShared (-Inf) the same with the pooled same-step score 2 sum(u.v)/sum(|u|^2+|v|^2),
%                   which asks for the same LENGTH as well as the same direction — what two marks on
%                   one dimer do.
%                   Also off by default, and for a measured reason: on the user's cells an episode
%                   has a median of 2 shared steps, and one step's score scatters with SD ~0.5
%                   around a near-field mean of ~0.2, so no single episode can be called bound or
%                   coincident by it. Either filter also keeps long episodes preferentially (they
%                   have the steps to clear it), which pushes k_off down.
%         .histUm   (0:0.05:1.5) bin edges for the nearest-partner distance histogram
%         .localUm  (1.0) radius of the neighbourhood the partner density is read in, um
%         .fieldUm  [x0 x1 y0 y1] the imaged field, um (default: the localizations' extent) — the
%                   neighbourhood is clipped to it at the edges
%         .depthNm  (NaN) the thickness that turns um^2/s into M^-1 s^-1 (see toMolar). Not given,
%                   no M^-1 s^-1 is made: k_on stays in um^2/s and K_D in molecules per um^2, which
%                   need no assumption about how thick the layer the molecules move in is
%
%   K = spt_pair_kinetics('convert', struct('K', K, 'depthNm', h)) redoes only the M^-1 s^-1 values
%   at another h — nothing else depends on it.
%
% OUTPUT K
%   .episodes  table: trackA trackB tp0 tp1 nTp dur_s startType endType endWhy rMedUm meanCos shared
%              nCos kept — shared is the same-step score pooled over the episode's shared steps,
%              2 sum(u.v) / sum(|u|^2 + |v|^2): +1 for identical steps, 0 for unrelated
%   .rates     .kOff .kOffCI .nOff .nCensored .attemptsOff .tauBound_s (= 1/kOff, the mean time together)
%              THE SIMPLE ONES, which need no concentration:
%              .medianDwell_s  the time by which half the stretches have separated, from the survival
%                              curve — so a stretch cut short by a track ending counts for as long as
%                              it was seen; NaN when fewer than half were ever seen to separate
%              .longestDwell_s .nPairs (distinct pairs with a kept stretch)
%              .boundFracA .boundFracB  the share of each colour's TRACKED time spent together
%              .nOn  stretches seen to BEGIN by the two coming together (the rest were already
%                    together when first seen); .kOnA .kOnB  that, per second a lone molecule of
%                    each colour was watched — how often one is joined, with whatever partners the
%                    cell has
%              .kOnA .kOnACI .kOnB .kOnBCI .nOn .attemptsOnA .attemptsOnB
%              .nEpisodes .nAppeared .nBothEnded .timeTogether_s .timeAloneA_s .timeAloneB_s
%              .perTpA .perTpB (mean tracked spots of each colour per timepoint)
%              SECOND ORDER: .densB (.densA) the other colour's density around a lone colour-1
%              (colour-2) molecule, um^-2; .kOnA_2D .kOnB_2D = k_on / that, um^2/s; .kOnA_M .kOnB_M
%              in M^-1 s^-1 through opts.depthNm; the same less chance (.kOnACorr_2D .kOnACorr_M
%              .kOnACorrCI_M ...); .KD_M = kOffCorr / kOnACorr_M; .depthNm
%              .kOffCorr .kOffCorrCI .kOnACorr .kOnBCorr (+CI): LESS CHANCE — chance's separations and
%              time together (its joins, for k_on) subtracted before dividing, so the rate describes the
%              excess over coincidence. Approximate intervals.
%   .chance    the same rates from the time-shifted data, pooled over the shifts, and .nEpisodes per
%              shift; .excess = real episodes / mean chance episodes; .nOff .attemptsOff .nOn per shift
%   .survival  Kaplan-Meier of the time together (.t .S), and .chance.survival for chance
%   .nearest   .edges .real .chance: each colour-1 localization's distance to the nearest colour-2 one
%   .censor    counts of each censored end (and why, with opts.ends)
%   .params .text .warnings
%
% READ nOff. A rate from 3 separations is a guess with a wide interval, and .kOffCI says how wide.
% When nearly every episode is censored, the tracks are too short for the binding they contain: k_off
% is then an upper bound on how fast complexes come apart, not a measurement of it.

if (ischar(D) || isstring(D)) && strcmpi(D, 'convert')
    % K = spt_pair_kinetics('convert', struct('K', K, 'depthNm', h)): the same result at another h
    K = toMolar(opts.K, opts.depthNm); return
end
if nargin < 2 || ~isstruct(opts), opts = struct(); end
assert(isfield(opts,'dt') && isfinite(opts.dt) && opts.dt > 0, 'spt_pair_kinetics:dt', 'opts.dt (s per timepoint) is required');
p = struct('dt', opts.dt, 'rInUm', getf(opts,'rInUm',0.25), 'rOutUm', getf(opts,'rOutUm',0.40), ...
    'gapTp', getf(opts,'gapTp',1), 'minTp', max(1, getf(opts,'minTp',2)), ...
    'shiftS', shiftsOf(opts), 'minCos', getf(opts,'minCos',-Inf), ...
    'minShared', getf(opts,'minShared',-Inf), 'pairs', getf(opts,'pairs',[]), ...
    'pairsOnly', isfield(opts,'pairs'), ...
    'histUm', getf(opts,'histUm',0:0.05:1.5), 'localUm', getf(opts,'localUm',1.0), ...
    'depthNm', getf(opts,'depthNm',NaN), 'fieldUm', getf(opts,'fieldUm',[]));
p.rOutUm = max(p.rOutUm, p.rInUm);
S = D.spots(isfinite(D.spots.trackId), :);
if numel(p.fieldUm) ~= 4, p.fieldUm = [min(S.x) max(S.x) min(S.y) max(S.y)]; end
cats = categories(removecats(S.ch));
assert(numel(cats) >= 2, 'spt_pair_kinetics:colours', 'two tracked colours are needed');
p.chA = char(getf(opts,'chA',cats{1})); p.chB = char(getf(opts,'chB',cats{2}));
ends = getf(opts,'ends',[]);

A = S(S.ch == p.chA, :); B = S(S.ch == p.chB, :);
tpMax = max(S.tp); tpMin = min(S.tp);

K = analyse(A, B, p, ends, tpMin, tpMax);
K.params = p;

% chance: colour 2 shifted in time, wrapping round so every shift keeps every spot
shifts = unique(round(p.shiftS(:)' / p.dt));
shifts = shifts(shifts ~= 0 & abs(shifts) < (tpMax - tpMin));
p.shiftNote = '';
if isempty(shifts) && ~isempty(p.shiftS) && tpMax - tpMin >= 8
    % a movie shorter than the shifts asked for: a quarter and a half of it instead, so there is still
    % a chance estimate — said, because shifts that short may not outlast the tracks
    shifts = unique(round([-0.5 -0.25 0.25 0.5] * (tpMax - tpMin + 1)));
    shifts = shifts(shifts ~= 0 & abs(shifts) < (tpMax - tpMin));
    p.shiftNote = sprintf(['the movie (%.2g s) is shorter than the %s s shifts asked for; chance was ' ...
        'shifted by a quarter and a half of it instead'], (tpMax - tpMin + 1) * p.dt, mat2str(p.shiftS));
end
K.params = p;
C = struct('nEpisodes', zeros(1,numel(shifts)), 'shiftTp', shifts);
if ~isempty(shifts)
    agg = struct('nOff',0,'attOff',0,'nOn',0,'attA',0,'attB',0,'nEp',0,'hist',0,'cos',[],'same',[], ...
                 'nTp',[],'sep',false(0,1),'tTog',0);
    for s = 1:numel(shifts)
        Bs = timeShift(B, shifts(s), tpMin, tpMax);
        Ks = analyse(A, Bs, p, [], tpMin, tpMax);
        C.nEpisodes(s) = Ks.rates.nEpisodes;
        agg.nOff = agg.nOff + Ks.rates.nOff;  agg.attOff = agg.attOff + Ks.rates.attemptsOff;
        agg.nOn  = agg.nOn + Ks.rates.nOn;    agg.attA = agg.attA + Ks.rates.attemptsOnA;
        agg.attB = agg.attB + Ks.rates.attemptsOnB;
        agg.hist = agg.hist + Ks.nearest.real;
        agg.tTog = agg.tTog + Ks.rates.timeTogether_s;
        ek = Ks.episodes(Ks.episodes.kept, :);
        agg.cos = [agg.cos; ek.meanCos(isfinite(ek.meanCos))]; %#ok<AGROW>
        agg.same = [agg.same; ek.shared(isfinite(ek.shared))]; %#ok<AGROW>
        agg.nTp = [agg.nTp; ek.nTp]; agg.sep = [agg.sep; ek.endType == "separated"]; %#ok<AGROW>
    end
    C.survival = kmCurve(agg.nTp, agg.sep, p.minTp, p.dt);
    n = numel(shifts);
    C.durS = agg.nTp * p.dt; C.nShifts = n;     % every chance episode's duration, for a histogram
    [C.kOff, C.kOffCI] = rateOf(agg.nOff, agg.attOff, p.dt);
    [C.kOnA, C.kOnACI] = rateOf(agg.nOn,  agg.attA,   p.dt);
    [C.kOnB, C.kOnBCI] = rateOf(agg.nOn,  agg.attB,   p.dt);
    C.meanEpisodes = mean(C.nEpisodes);
    C.medianCos = median(agg.cos); C.medianShared = median(agg.same);
    K.nearest.chance = agg.hist / n;
    C.excess = K.rates.nEpisodes / max(C.meanEpisodes, eps);
    % per shift, what chance contributes: its separations and its time together, its joins
    C.nOff = agg.nOff / n; C.attemptsOff = agg.attOff / n; C.nOn = agg.nOn / n;
    C.timeTogether_s = agg.tTog / n;
    % CHANCE-CORRECTED RATES. The real episodes are complexes AND coincidences, and the time-shifted
    % run measures the coincidences: their separations and their time together are subtracted before
    % dividing, so what is left describes the excess over chance. Joins likewise, over the real time
    % alone. One adjustment: in the shifted run every molecule is free to meet another by chance,
    % while in the real movie a molecule already in a complex is not — so chance is scaled by the
    % share of each colour's tracked time NOT spent in the excess (real minus chance) time together.
    % When complexes are rare, as on the data this was built on, that share is ~1 and nothing
    % changes; when a third of the time is bound, subtracting chance unscaled takes away ~20% too
    % much. The interval is approximate (normal, both counts' Poisson error); it is not exact like the
    % raw one, and it widens as chance takes a larger share.
    R = K.rates;
    tEx = max(R.timeTogether_s - C.timeTogether_s, 0);
    C.free = (1 - min(tEx / (height(A) * p.dt), 1)) * (1 - min(tEx / (height(B) * p.dt), 1));
    w = C.free;
    [R.kOffCorr, R.kOffCorrCI] = rateCorr(R.nOff, R.attemptsOff, w*C.nOff, w*C.attemptsOff, n, p.dt);
    [R.kOnACorr, R.kOnACorrCI] = rateCorr(R.nOn, R.attemptsOnA, w*C.nOn, 0, n, p.dt);
    [R.kOnBCorr, R.kOnBCorrCI] = rateCorr(R.nOn, R.attemptsOnB, w*C.nOn, 0, n, p.dt);
    sv = survives(R.kOffCorr, p);            % as for the raw k_on, with the complexes' own k_off
    R.kOnACorr = R.kOnACorr / sv; R.kOnACorrCI = R.kOnACorrCI / sv;
    R.kOnBCorr = R.kOnBCorr / sv; R.kOnBCorrCI = R.kOnBCorrCI / sv;
    K.rates = R;
else
    C.kOff = NaN; C.kOffCI = [NaN NaN]; C.kOnA = NaN; C.kOnACI = [NaN NaN]; C.kOnB = NaN; C.kOnBCI = [NaN NaN];
    C.meanEpisodes = NaN; C.medianCos = NaN; C.medianShared = NaN; C.excess = NaN; K.nearest.chance = [];
    C.survival = kmCurve([], false(0,1), p.minTp, p.dt);
    C.durS = zeros(0,1); C.nShifts = 0;
    C.nOff = NaN; C.attemptsOff = NaN; C.nOn = NaN; C.timeTogether_s = NaN; C.free = NaN;
    [K.rates.kOffCorr, K.rates.kOnACorr, K.rates.kOnBCorr] = deal(NaN);
    [K.rates.kOffCorrCI, K.rates.kOnACorrCI, K.rates.kOnBCorrCI] = deal([NaN NaN]);
end
K.chance = C;
K = toMolar(K, p.depthNm);
K.text = summaryText(K);
K.warnings = warningsOf(K);
end

% =================================================================================================
function K = analyse(A, B, p, ends, tpMin, tpMax)
% One pass: proximity, the per-pair hysteresis, then the two rates.
A = sortrows(A, {'trackId','tp'}); B = sortrows(B, {'trackId','tp'});
[ta, tb] = deal(trackTable(A), trackTable(B));
rMax = max([p.rOutUm, p.histUm(end), p.localUm]);

% every cross-colour pair of localizations within rMax at the same timepoint
[pa, pb, d] = proximity(A, B, rMax);
% nearest colour-2 partner of each colour-1 localization, for the histogram
nearest = inf(height(A),1);
if ~isempty(pa)
    nearest = accumarray(pa, d, [height(A) 1], @min, Inf);
end
h = histcounts(nearest(isfinite(nearest)), p.histUm);
K.nearest = struct('edges', p.histUm, 'real', h, 'chance', []);

% the candidate pairs: any timepoint within rIn. Every measured separation of a pair within rMax is
% gathered by pair; a timepoint where both were seen and nothing was gathered was further than rMax.
PA = A.trackId(pa); PB = B.trackId(pb); PT = A.tp(pa);
cand = zeros(0,2); rowsOf = {};
if ~isempty(pa)
    [G, gA, gB] = findgroups(PA, PB);
    anyNear = accumarray(G, d <= p.rInUm, [], @any);
    rowsOf = accumarray(G, (1:numel(G))', [], @(v) {v});
    keepG = find(anyNear);
    cand = [gA(keepG) gB(keepG)]; rowsOf = rowsOf(keepG);
end
% only the pairs asked for, when a list was given (an empty list is none)
if p.pairsOnly && ~isempty(cand)
    want = zeros(0,2);
    if ~isempty(p.pairs), want = sort(reshape(p.pairs, [], 2), 2); end
    ok = ismember(sort(cand, 2), want, 'rows');
    cand = cand(ok, :); rowsOf = rowsOf(ok);
end

ep = {};                          % rows: trackA trackB tp0 tp1 startType endType
tpsA = ta.tps; tpsB = tb.tps;
[~, iaOf] = ismember(cand(:,1), ta.id); [~, ibOf] = ismember(cand(:,2), tb.id);
for c = 1:size(cand,1)
    ia = iaOf(c); ib = ibOf(c);
    t0 = max(ta.first(ia), tb.first(ib)); t1 = min(ta.last(ia), tb.last(ib));
    if t1 < t0, continue; end
    haveA = ismember(t0:t1, tpsA{ia}); haveB = ismember(t0:t1, tpsB{ib});
    dv = inf(1, t1 - t0 + 1);
    r = rowsOf{c}; inW = PT(r) >= t0 & PT(r) <= t1;
    dv(PT(r(inW)) - t0 + 1) = d(r(inW));
    state = 0; entry = NaN; lastIn = NaN; outRun = 0; unseen = 0; seenApart = false;
    for t = t0:t1
        j = t - t0 + 1;
        both = haveA(j) && haveB(j);
        if both, dd = dv(j); else, dd = NaN; end
        if state == 0
            if both && dd <= p.rInUm
                state = 1; entry = t; lastIn = t; outRun = 0; unseen = 0;
                st = 'approach';
                if ~seenApart
                    st = 'appeared';
                end
            elseif both
                seenApart = true;
            end
        else
            if both && dd <= p.rOutUm
                lastIn = t; outRun = 0; unseen = 0;
            elseif both
                outRun = outRun + 1;
                if outRun + unseen > p.gapTp
                    ep(end+1,:) = {cand(c,1), cand(c,2), entry, lastIn, st, 'separated'}; %#ok<AGROW>
                    state = 0; seenApart = true;
                end
            else
                unseen = unseen + 1;
            end
        end
    end
    if state == 1
        % the common window ran out while together: whichever track stopped censored it
        eA = ta.last(ia) == t1; eB = tb.last(ib) == t1;
        if t1 >= tpMax, et = 'movie end';
        elseif eA && eB, et = 'both ended';
        elseif eA, et = 'A ended';
        else, et = 'B ended';
        end
        ep(end+1,:) = {cand(c,1), cand(c,2), entry, lastIn, st, et}; %#ok<AGROW>
    end
end

vn = {'trackA','trackB','tp0','tp1','startType','endType'};
if isempty(ep)
    E = table(zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), strings(0,1), strings(0,1), 'VariableNames', vn);
else
    E = cell2table(ep, 'VariableNames', vn);
end
E.nTp = E.tp1 - E.tp0 + 1;
E.dur_s = E.nTp * p.dt;
E.startType = string(E.startType); E.endType = string(E.endType);
% which colour "appeared": the later-starting track, or both
[~, eia] = ismember(E.trackA, ta.id); [~, eib] = ismember(E.trackB, tb.id);
app = E.startType == "appeared";
if any(app)
    fa = ta.first(eia(app)); fb = tb.first(eib(app));
    s = repmat("A appeared", nnz(app), 1);
    s(fb > fa) = "B appeared";
    s(abs(fa - fb) <= p.gapTp) = "both appeared";
    E.startType(app) = s;
end
[E.rMedUm, E.meanCos, E.shared, E.nCos] = deal(nan(height(E),1), nan(height(E),1), nan(height(E),1), ...
    zeros(height(E),1));
for r = 1:height(E)
    a = A(ta.row0(eia(r)):ta.row1(eia(r)), :); b = B(tb.row0(eib(r)):tb.row1(eib(r)), :);
    [E.rMedUm(r), E.meanCos(r), E.nCos(r), E.shared(r)] = episodeMotion(a, b, E.tp0(r), E.tp1(r));
end
E.endWhy = E.endType;
if istable(ends) && ~isempty(ends) && height(E) > 0
    wA = whyOf(ends, E.trackA); wB = whyOf(ends, E.trackB);
    m = E.endType == "A ended";    E.endWhy(m) = "A " + wA(m);
    m = E.endType == "B ended";    E.endWhy(m) = "B " + wB(m);
    m = E.endType == "both ended"; E.endWhy(m) = "both: A " + wA(m) + ", B " + wB(m);
end
E.kept = E.nTp >= p.minTp;
if isfinite(p.minCos), E.kept = E.kept & E.meanCos >= p.minCos; end
if isfinite(p.minShared), E.kept = E.kept & E.shared >= p.minShared; end
K.episodes = E;

% ---- k_off: attempts to leave, from the minimum duration on ----
Ek = E(E.kept, :);
sep = Ek.endType == "separated";
att = sum(Ek.nTp(sep) - p.minTp + 1) + sum(Ek.nTp(~sep) - p.minTp);
R = struct();
R.nEpisodes = height(Ek);
R.nOff = sum(sep); R.nCensored = sum(~sep); R.attemptsOff = att;
[R.kOff, R.kOffCI] = rateOf(R.nOff, att, p.dt);
R.tauBound_s = 1 / R.kOff;
R.timeTogether_s = sum(Ek.nTp) * p.dt;
R.nAppeared = sum(Ek.startType ~= "approach");
R.nBothEnded = sum(Ek.endType == "both ended");

% ---- k_on: each molecule's attempts to join, from the timepoints it spent alone ----
isOn = Ek.startType == "approach";
R.nOn = sum(isOn);
[attA, aloneA] = aloneAttempts(ta, Ek.trackA, Ek.tp0, Ek.tp1);
[attB, aloneB] = aloneAttempts(tb, Ek.trackB, Ek.tp0, Ek.tp1);
R.attemptsOnA = attA; R.attemptsOnB = attB;
R.timeAloneA_s = aloneA * p.dt; R.timeAloneB_s = aloneB * p.dt;
[R.kOnA, R.kOnACI] = rateOf(R.nOn, attA, p.dt);
[R.kOnB, R.kOnBCI] = rateOf(R.nOn, attB, p.dt);
% A join only counts if its episode lasts minTp frames, and a complex survives that long with
% probability exp(-k_off (minTp-1) dt): divided by it, k_on is the rate of ALL joins, not of the ones
% that happened to last. (1 when minTp is 1.)
sv = survives(R.kOff, p);
R.kOnA = R.kOnA / sv; R.kOnACI = R.kOnACI / sv; R.kOnB = R.kOnB / sv; R.kOnBCI = R.kOnBCI / sv;
nTp = tpMax - tpMin + 1;
R.perTpA = height(A) / nTp; R.perTpB = height(B) / nTp;
% k_on above is PSEUDO-first-order, per second: how often a lone molecule was seen to join, which
% grows with how many partners there are to meet. The second-order constant is that divided by the
% partner density — the density AROUND the lone molecules, not over the field: the protein sits on
% organelles and the cell fills part of the image, so a field-wide density is diluted by empty space
% and would inflate k_on. So: at every localization where a molecule was alone (and still tracked
% next frame — an attempt), count the other colour's tracked spots within localUm, divide by the part
% of that disk inside the image, and average. k_on / that is the constant (um^2/s), from each side;
% the two sides estimate the same thing, so their agreement is a check. Only TRACKED partners are
% counted, as only joins with tracked partners are: unlabelled copies of the protein are missing from
% both, which is why the labelling fraction does not have to be known.
% Only FREE partners count toward the density — one already in a complex is not available to bind.
[okA, freeA] = aloneRows(ta, A, Ek.trackA, Ek.tp0, Ek.tp1);
[okB, freeB] = aloneRows(tb, B, Ek.trackB, Ek.tp0, Ek.tp1);
loc = d <= p.localUm;
nbA = accumarray(pa(loc & freeB(pb)), 1, [height(A) 1]);   % free colour-2 spots near each colour-1 spot
nbB = accumarray(pb(loc & freeA(pa)), 1, [height(B) 1]);   % and free colour-1 spots near each colour-2 spot
R.densB = mean(nbA(okA) ./ diskArea(A.x(okA), A.y(okA), p.localUm, p.fieldUm));
R.densA = mean(nbB(okB) ./ diskArea(B.x(okB), B.y(okB), p.localUm, p.fieldUm));
R.medianCos = median(Ek.meanCos(isfinite(Ek.meanCos)));
R.medianShared = median(Ek.shared(isfinite(Ek.shared)));
K.survival = kmCurve(Ek.nTp, sep, p.minTp, p.dt);
% ---- the simple measures: no density, no depth ----
% the dwell time by which half have separated, read off the survival curve (censoring respected)
R.medianDwell_s = NaN;
j = find(K.survival.S <= 0.5, 1);
if ~isempty(j), R.medianDwell_s = K.survival.t(j); end
R.longestDwell_s = max([Ek.dur_s; NaN]);
R.nPairs = size(unique([Ek.trackA Ek.trackB], 'rows'), 1);
% the share of each colour's tracked time spent together
R.boundFracA = R.timeTogether_s / max(R.timeTogether_s + R.timeAloneA_s, eps);
R.boundFracB = R.timeTogether_s / max(R.timeTogether_s + R.timeAloneB_s, eps);
K.rates = R;

% how the censored episodes ended; "both ended" as one line (the per-track detail is in endWhy)
cz = Ek(~sep, :);
key = cz.endWhy; key(startsWith(key, "both")) = "both ended together";
[g, lab] = findgroups(key);
if isempty(g), K.censor = table(strings(0,1), zeros(0,1), 'VariableNames', {'end','n'});
else, K.censor = table(lab, accumarray(g, 1), 'VariableNames', {'end','n'});
end
end

% =================================================================================================
function T = trackTable(X)
% per track: id, first/last timepoint, the timepoints it was localized at, and its block of rows
% (X is sorted by track then timepoint, so each track is one contiguous block)
T = struct('id', zeros(0,1), 'first', zeros(0,1), 'last', zeros(0,1), 'tps', {{}}, ...
           'row0', zeros(0,1), 'row1', zeros(0,1));
if isempty(X), return; end
[g, id] = findgroups(X.trackId);
T.id = id;
T.first = splitapply(@min, X.tp, g);
T.last  = splitapply(@max, X.tp, g);
T.tps   = splitapply(@(t) {sort(t)'}, X.tp, g);
rows = (1:height(X))';
T.row0 = accumarray(g, rows, [], @min);
T.row1 = accumarray(g, rows, [], @max);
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
    % a one-row matrix hands back rows — from find, and from indexing it — so force columns
    i = i(:); j = j(:);
    out(k,:) = {ra(i), rb(j), reshape(dd(sub2ind(size(dd), i, j)), [], 1)};
end
ia = vertcat(out{:,1}); ib = vertcat(out{:,2}); d = vertcat(out{:,3});
end

function [rMed, mc, n, ms] = episodeMotion(a, b, t0, t1)
% median separation over the episode, the mean cosine of the two tracks' simultaneous steps, and
% their pooled same-step score; a and b are the two tracks' own rows
a = a(a.tp >= t0 & a.tp <= t1, :);
b = b(b.tp >= t0 & b.tp <= t1, :);
[t, ia, ib] = intersect(a.tp, b.tp);
rMed = median(hypot(a.x(ia) - b.x(ib), a.y(ia) - b.y(ib)));
mc = NaN; n = 0; ms = NaN;
if numel(t) < 2, return; end
ok = diff(t) == 1;
ua = [diff(a.x(ia)) diff(a.y(ia))]; ub = [diff(b.x(ib)) diff(b.y(ib))];
ua = ua(ok,:); ub = ub(ok,:);
la = vecnorm(ua,2,2); lb = vecnorm(ub,2,2);
nn = la .* lb;
c = sum(ua .* ub, 2) ./ nn;
c = c(nn > 0);
n = numel(c);
if n > 0, mc = mean(c); end
den = sum(la.^2 + lb.^2);
if den > 0, ms = 2 * sum(sum(ua .* ub, 2)) / den; end
end

function [m, free] = aloneRows(T, X, ids, t0, t1)
% m: each localization of X that was alone (in no kept episode) with its track going on after it — the
% places a lone molecule had a chance to join, where the partner density around it is read.
% free: every localization in no kept episode — the partners available to bind.
m = false(height(X), 1); free = true(height(X), 1);
[tf, loc] = ismember(ids, T.id);
epOf = cell(numel(T.id), 1);
if any(tf), epOf = accumarray(loc(tf), find(tf), [numel(T.id) 1], @(v) {v}); end
for k = 1:numel(T.id)
    r = T.row0(k):T.row1(k);
    tp = X.tp(r);
    busy = false(size(tp));
    for q = reshape(epOf{k}, 1, [])
        busy = busy | (tp >= t0(q) & tp <= t1(q));
    end
    free(r(busy)) = false;
    busy(end) = true;                        % nothing follows a track's last localization
    m(r(~busy)) = true;
end
end

function a = diskArea(x, y, R, F)
% the part of a disk of radius R about each point that lies inside the field F = [x0 x1 y0 y1]: the
% whole disk away from the edges, sampled on a grid near them
a = pi * R^2 * ones(numel(x), 1);
edge = x - F(1) < R | F(2) - x < R | y - F(3) < R | F(4) - y < R;
if ~any(edge), return; end
[gx, gy] = meshgrid(linspace(-1, 1, 25));
in = gx.^2 + gy.^2 <= 1; ox = R * gx(in)'; oy = R * gy(in)';
idx = find(edge);
for s = 1:5000:numel(idx)                   % in blocks, so a crowded edge cannot fill memory
    k = idx(s:min(s+4999, end));
    X = x(k) + ox; Y = y(k) + oy;
    a(k) = pi * R^2 * mean(X >= F(1) & X <= F(2) & Y >= F(3) & Y <= F(4), 2);
end
end

function K = toMolar(K, depthNm)
% The second-order association constant. Per partner density it is a 2D constant, um^2/s — the natural
% unit for molecules on a membrane. To M^-1 s^-1 it needs a thickness h that turns molecules per um^2
% into molecules per litre: [B] = density / (h * N_A), so k (M^-1 s^-1) = k (um^2/s) x h x N_A, with
% h in um and 1e-15 L per um^3. For a membrane protein h is the confinement length of the binding
% partners about the membrane (a few nm; 10 nm by default); for a cytosolic protein it is the depth
% of the imaged section. The M^-1 s^-1 value is proportional to h — say which h with the number.
R = K.rates;
f = NaN;                                       % um^2/s -> M^-1 s^-1, only with an h
if isfinite(depthNm) && depthNm > 0, f = depthNm * 1e-3 * 1e-15 * 6.02214076e23; end
R.depthNm = depthNm;
dB = R.densB; if ~(dB > 0), dB = NaN; end     % no free partner ever near a lone molecule: no constant
dA = R.densA; if ~(dA > 0), dA = NaN; end
R.kOnA_2D = R.kOnA / dB;               R.kOnB_2D = R.kOnB / dA;
R.kOnACorr_2D = R.kOnACorr / dB;       R.kOnBCorr_2D = R.kOnBCorr / dA;
R.kOnA_M = R.kOnA_2D * f;              R.kOnB_M = R.kOnB_2D * f;
R.kOnACorr_M = R.kOnACorr_2D * f;      R.kOnBCorr_M = R.kOnBCorr_2D * f;
R.kOnACorrCI_M = R.kOnACorrCI / dB * f;
% the dissociation constant, both rates less chance: k_off / k_on
R.KD_M = NaN;
if R.kOnACorr_M > 0 && isfinite(R.kOffCorr), R.KD_M = R.kOffCorr / R.kOnACorr_M; end
R.KDraw_M = NaN;                               % with the coincidences in, for when there is no chance run
if R.kOnA_M > 0 && isfinite(R.kOff), R.KDraw_M = R.kOff / R.kOnA_M; end
% The same in two dimensions, with no h at all: molecules per um^2 at which half are bound.
R.KD_2D = NaN; R.KDraw_2D = NaN;
if R.kOnACorr_2D > 0 && isfinite(R.kOffCorr), R.KD_2D = R.kOffCorr / R.kOnACorr_2D; end
if R.kOnA_2D > 0 && isfinite(R.kOff), R.KDraw_2D = R.kOff / R.kOnA_2D; end
K.rates = R;
K.params.depthNm = depthNm;
end

function [att, alone] = aloneAttempts(T, ids, t0, t1)
% A molecule alone at timepoint t, and still tracked at t+1, had one chance to join. Timepoints
% inside an episode are not alone; nor is the last timepoint of a track (nothing follows it).
att = 0; alone = 0;
[tf, loc] = ismember(ids, T.id);
epOf = cell(numel(T.id), 1);                % accumarray with no subscripts returns doubles, not cells
if any(tf), epOf = accumarray(loc(tf), find(tf), [numel(T.id) 1], @(v) {v}); end
for k = 1:numel(T.id)
    n = T.last(k) - T.first(k) + 1;
    busy = false(1, n);
    for q = reshape(epOf{k}, 1, [])
        busy(max(1, t0(q) - T.first(k) + 1) : min(n, t1(q) - T.first(k) + 1)) = true;
    end
    free = ~busy;
    alone = alone + sum(free);
    att = att + sum(free(1:end-1));
end
end

function Bs = timeShift(B, s, tpMin, tpMax)
% colour 2 moved s timepoints in time, wrapping round; a track that wraps becomes two
n = tpMax - tpMin + 1;
t = B.tp - tpMin + s;
wrap = floor(t / n);
Bs = B;
Bs.tp = mod(t, n) + tpMin;
Bs.trackId = B.trackId + 1e7 * (wrap - min(wrap));
end

function S = kmCurve(nTp, sep, minTp, dt)
% Kaplan-Meier survival of the time spent together, counted from the minimum duration: the curve that
% uses a censored episode for as long as it was seen and no longer. On a log axis a single off-rate is
% a straight line of slope -k_off, so the plot tests the one-population assumption k_off rests on.
S = struct('t', (minTp - 1) * dt, 'S', 1, 'n', numel(nTp));
if isempty(nTp), return; end
a = nTp - minTp + 1;                      % the attempt at which a separated episode left
c = nTp - minTp;                          % the attempts a censored one survived
J = max([a(sep); c(~sep); 0]);
s = 1; t = S.t; v = S.S;
for j = 1:J
    atRisk = nnz(sep & a >= j) + nnz(~sep & c >= j);
    if atRisk == 0, break; end
    d = nnz(sep & a == j);
    s = s * (1 - d / atRisk);
    t(end+1) = (minTp - 1 + j) * dt; v(end+1) = s; %#ok<AGROW>
end
S.t = t; S.S = v;
end

function s = survives(kOff, p)
% the chance a complex lasts the minTp frames an episode needs to be counted
s = 1;
if isfinite(kOff) && kOff > 0, s = exp(-kOff * (p.minTp - 1) * p.dt); end
end

function [k, ci] = rateCorr(nR, aR, nC, aC, nShifts, dt)
% the rate of what is left once chance's events and attempts are taken away
k = NaN; ci = [NaN NaN];
nt = nR - nC; at = aR - aC;
if ~(at > 0) || ~isfinite(nt), return; end
nt = max(nt, 0);
se = sqrt(nR + nC / max(nShifts,1));           % the real count's error and the chance mean's
toK = @(q) -log(max(1 - min(max(q / at, 0), 1 - eps), eps)) / dt;
k = toK(nt) + 0;                               % + 0: -log(1) is -0, which prints as "-0"
ci = [toK(nt - 1.96*se), toK(nt + 1.96*se)] + 0;
end

function [k, ci] = rateOf(n, att, dt)
% events per attempt -> a rate, with a 95% Clopper-Pearson interval
k = NaN; ci = [NaN NaN];
if att <= 0, return; end
p = n / att;
k = -log(max(1 - p, eps)) / dt + 0;
lo = 0; hi = 1;
if n > 0,   lo = betaincinv(0.025, n, att - n + 1); end
if n < att, hi = betaincinv(0.975, n + 1, att - n); end
ci = -log(max(1 - [lo hi], eps)) / dt + 0;
end

function w = whyOf(ends, ids)
% each track's end class from dcSPT's dc_track_ends, "ended" where it has none
w = repmat("ended", numel(ids), 1);
[tf, k] = ismember(ids, ends.trackId);
w(tf) = string(ends.endClass(k(tf)));
end

function t = summaryText(K)
R = K.rates; C = K.chance;
t = sprintf(['%d episodes (%d seen to separate, %d censored, %d appeared together); ' ...
    'k_off %.3g /s [%.3g–%.3g], k_on %.3g /s per c1 and %.3g /s per c2 molecule'], ...
    R.nEpisodes, R.nOff, R.nCensored, R.nAppeared, R.kOff, R.kOffCI(1), R.kOffCI(2), R.kOnA, R.kOnB);
if isfinite(C.meanEpisodes)
    t = sprintf('%s; chance gives %.1f episodes (%.2gx), k_off %.3g, k_on %.3g; chance-corrected k_off %.3g /s [%.3g–%.3g], k_on %.3g /s per c1', ...
        t, C.meanEpisodes, C.excess, C.kOff, C.kOnA, R.kOffCorr, R.kOffCorrCI(1), R.kOffCorrCI(2), R.kOnACorr);
end
t = sprintf(['%s. Second order: free partners %.3g /um^2 around a lone c1, so k_on %.3g um^2/s; ' ...
    'less chance %.3g um^2/s, K_D %.3g /um^2'], t, R.densB, R.kOnA_2D, R.kOnACorr_2D, R.KD_2D);
if isfinite(R.kOnACorr_M)
    t = sprintf('%s (%.3g /M/s, K_D %.3g M at h %g nm)', t, R.kOnACorr_M, R.KD_M, R.depthNm);
end
end

function w = warningsOf(K)
R = K.rates; C = K.chance; w = {};
if isfield(K.params,'shiftNote') && ~isempty(K.params.shiftNote), w{end+1} = K.params.shiftNote; end
if R.nOff < 10
    w{end+1} = sprintf(['only %d separations were seen: k_off rests on them and its interval is ' ...
        'wide. Longer tracks (fewer lost to linking, slower bleaching) are what would narrow it.'], R.nOff);
end
if R.nEpisodes > 0 && R.nCensored > 0.8 * R.nEpisodes
    w{end+1} = sprintf(['%d of %d episodes were cut short by a track ending: the tracks are short ' ...
        'next to the binding, so read k_off as an upper bound.'], R.nCensored, R.nEpisodes);
end
if isfinite(R.kOnA_2D) && isfinite(R.kOnB_2D) && R.kOnA_2D > 0 && R.kOnB_2D > 0 && ...
        max(R.kOnA_2D, R.kOnB_2D) > 2 * min(R.kOnA_2D, R.kOnB_2D)
    w{end+1} = sprintf(['k_on per partner density reads %.3g um^2/s from the colour-1 side and %.3g ' ...
        'from the colour-2 side. They estimate one constant; a factor of two apart means the tracked ' ...
        'spots are not a fair sample of the partners (one colour detected far less completely, or ' ...
        'crowded where the other is sparse).'], R.kOnA_2D, R.kOnB_2D);
end
if isfinite(C.meanEpisodes) && C.meanEpisodes > 0.5 * R.nEpisodes
    w{end+1} = sprintf(['chance alone gives %.0f of the %d episodes: at these radii most ' ...
        'encounters are coincidences, and both rates mostly describe them. Tighten rIn.'], ...
        C.meanEpisodes, R.nEpisodes);
end
end

function v = getf(s,f,d)
if isstruct(s) && isfield(s,f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end

function v = shiftsOf(opts)
% the time shifts for the chance run: the default when none is named, and NONE when [] is passed —
% getf would read an empty value as "not given" and run the default
v = [-2 -1 1 2];
if isfield(opts, 'shiftS'), v = opts.shiftS; end
end
