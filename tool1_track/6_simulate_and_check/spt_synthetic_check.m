function S = spt_synthetic_check(opts)
%SPT_SYNTHETIC_CHECK  Run the whole chain on a movie whose answer is known, and say how close it gets.
%
% IN PLAIN WORDS
%   One command that checks the whole of Tool 1 still works. It simulates a movie on an ER network,
%   detects, links four ways, measures steps along the ER, finds diffusive states, scores each stage
%   against the truth, and prints PASS or FAIL for each check. Run it after changing any code.
%
% HOW TO CALL IT
%   spt_synthetic_check          S = spt_synthetic_check(opts)
%
% EXAMPLE
%   spt_synthetic_check
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   spt_synthetic_check                          one movie, about a minute
%   S = spt_synthetic_check(struct('density', 0.25, 'sites', 8, 'seed', 2))
%
% Simulates molecules diffusing along an ER network and binding at contact sites (spt_simulate, 'er'
% mode), then runs what a real cell goes through and scores each stage against the truth:
%   DETECTION   single-frame (spt_detect) and multi-frame (spt_detect_mf + spt_hysteresis)
%   LINKING     lap, lap + ER-geodesic, motion, motion + ER-geodesic - on the same detections
%   STEPS       along-ER step lengths (spt_geo_steps) and the D they give, against the straight line
%   STATES      changepoints and states (spt_step_states), against which molecules were really bound
% Nothing is read from or written to disk.
%
% opts: any spt_simulate option (defaults here: er true, sites 8, density 0.15, D 1, nPages 840),
%       plus .thr (detection threshold, 13), .diamUm (0.5), .sigmaUm (localization error per axis;
%       default: measured against the truth), .quiet (false).
% S: the scores, as a struct (.det, .link, .D, .states), and .pass (every check below held).
%
% CHECKS (S.pass). Loose on purpose: they catch a broken install or a regression, not a small drift.
%   multi-frame detection recall >= single-frame, precision >= 0.97
%   motion + geodesic links right >= 95%, and at least as often as lap
%   every tracked localization of the geodesic runs is on the ER
%   along-ER D of free molecules within 20% of the truth
%   at least 70% of truly bound steps called slower than the fastest state, at most 10% of free ones
if nargin < 1 || ~isstruct(opts), opts = struct(); end
if isempty(which('spt_step_states'))                                    % spt_step_states lives in Tool 3   
    addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder
    spt_setup();
end
thr = getf(opts, 'thr', 13); diamUm = getf(opts, 'diamUm', 0.5); sig = getf(opts, 'sigmaUm', []);
quiet = getf(opts, 'quiet', false);
so = struct('er', true, 'sites', 8, 'density', 0.15, 'D', 1, 'pD', 1, 'nPages', 840, 'seed', 1, 'dilute', 0.1);
for f = reshape(setdiff(fieldnames(opts), {'thr','diamUm','sigmaUm','quiet'}), 1, []), so.(f{1}) = opts.(f{1}); end
say = @(varargin) say_(quiet, varargin{:});

[stk, truth, info] = spt_simulate(so);
px = info.pxUm; dt = info.dtS; T = size(stk, 3); o = info.opts;
say('MOVIE  %d pages (%d SPT), %dx%d px, %d molecules seen, %d contact sites, D %s um^2/s along the ER, bound %.3g\n', ...
    T, nnz(~info.blank), size(stk, 1), size(stk, 2), numel(unique(truth.id)), height(info.sites), mat2str(o.D), o.Dbound);

% ---- detection
d1 = cell(1, T); dm = cell(1, T); fm = cell(1, T);
for p = 1:T
    if info.blank(p), d1{p} = zeros(0, 3); dm{p} = zeros(0, 3); fm{p} = false(0, 1); continue; end
    img = double(stk(:,:,p));
    d1{p} = spt_detect(img, diamUm, px, thr);
    [dm{p}, ~, fm{p}] = spt_detect_mf(img, diamUm, px, thr);
end
kp = spt_hysteresis(dm, thr, struct('blank', info.blank, 'pxUm', px, 'force', {fm}));
dh = cellfun(@(d, k) d(k, :), dm, kp, 'uni', 0);
a = spt_track_score({}, px, d1, truth); b = spt_track_score({}, px, dh, truth);
S.det = struct('single', pick_(a), 'multi', pick_(b));
say('\nDETECTION            recall  precision  rms nm\n');
say('  single frame        %.3f    %.3f     %.0f\n  multi-frame         %.3f    %.3f     %.0f\n', ...
    a.detRecall, a.detPrecision, a.locRmsNm, b.detRecall, b.detPrecision, b.locRmsNm);
% the localization error per axis, for the noise term of every D below: measured here, because here
% it can be (rms distance to the truth / sqrt(2)). On a real movie it has to be estimated.
if isempty(sig), sig = b.locRmsNm / 1000 / sqrt(2); end
say('  localization error used below: %.0f nm per axis\n', 1000 * sig);

% ---- linking, all on the multi-frame detections
sup = repmat({info.erMask}, 1, T);
mo = struct('blank', info.blank, 'maxGap', 1);
mg = mo; mg.supports = sup; mg.geodesic = true;
runs = {'lap',               @() spt_track(dh, {}, 0.8, 1.4, 2, px, false, 3, 'euclid');
        'lap + geodesic',    @() spt_track(dh, sup, 0.8, 1.4, 2, px, true, 3, 'geodesic');
        'motion',            @() spt_track_mc(dh, px, dt, mo);
        'motion + geodesic', @() spt_track_mc(dh, px, dt, mg)};
say('\nLINKING              links right  wrong/all     tracks  median len  clean tracks  true links found  on ER\n');
S.link = struct(); tr = cell(1, size(runs, 1)); erD = spt_er_support(info.erMask);
for r = 1:size(runs, 1)
    tr{r} = runs{r, 2}();
    sc = spt_track_score(tr{r}, px, dh, truth);
    xy = cell2mat(cellfun(@(t) t(:, 2:3), tr{r}(:), 'uni', 0));
    onEr = mean(spt_on_er(xy, erD));
    S.link.(matlab.lang.makeValidName(runs{r, 1})) = struct('linkPrecision', sc.linkPrecision, 'linkRecall', sc.linkRecall, ...
        'switchFree', sc.switchFree, 'nTracks', sc.nTracks, 'medianLen', sc.medianLen, 'wrong', sc.wrongLinks, 'onEr', onEr);
    say('  %-18s  %6.2f%%   %5d/%-6d  %6d  %9g  %10.1f%%  %15.3f  %5.1f%%\n', runs{r, 1}, 100 * sc.linkPrecision, ...
        sc.wrongLinks, sc.wrongLinks + sc.rightLinks, sc.nTracks, sc.medianLen, 100 * sc.switchFree, sc.linkRecall, 100 * onEr);
end

% ---- along-ER steps and D, on the motion + geodesic tracks
tk = tr{4}; tk = tk(cellfun(@(t) size(t, 1) >= 5, tk));
G = spt_geo_steps(tk, sup, px);
[st, tau] = truth_state_(tk, truth, dt);                 % per step: 0 free, 1 bound, NaN mixed / unmatched
sE = vertcat(G.euclidUm{:}); sG = vertcat(G.stepUm{:}); dm_ = vertcat(G.dim{:}); st = vertcat(st{:}); tu = vertcat(tau{:});
one = abs(tu - dt) < 1e-9 & isfinite(sG);                % one-frame steps only, for the plain averages
bl = 1 - 1/3;                                            % positions are averages over the exposure
Dof = @(k, s, d) (mean(s(k).^2 ./ d(k)) - 2 * sig^2) / (2 * dt * bl);
f = one & st == 0; bd = one & st == 1;
S.D = struct('trueFree', o.D(1), 'trueBound', o.Dbound, 'freeAlongEr', Dof(f, sG, dm_), ...
    'freeStraight2D', Dof(f, sE, 2 * ones(size(sE))), 'boundAlongEr', Dof(bd, sG, dm_), 'boundStraight2D', Dof(bd, sE, 2 * ones(size(sE))));
say('\nSTEPS  %s\n', G.text);
say('  D, um^2/s            truth   along the ER   straight line, 2-D formula\n');
say('  free                 %.3g     %.3f          %.3f\n  bound                %.3g    %.4f         %.4f\n', ...
    o.D(1), S.D.freeAlongEr, S.D.freeStraight2D, o.Dbound, S.D.boundAlongEr, S.D.boundStraight2D);

% ---- states
R = spt_step_states(G.stepUm, tau, G.dim, struct('sigmaUm', sig, 'blur', 1, 'dtS', dt));
es = vertcat(R.state{:});
S.states = struct('K', R.K, 'D', R.states.D', 'share', R.states.share', 'dwellS', R.states.dwellS', ...
    'boundCalledSlow', mean(es(st == 1 & es > 0) < R.K), 'freeCalledSlow', mean(es(st == 0 & es > 0) < R.K), ...
    'trueBoundShare', mean(st(isfinite(st)) == 1), 'trueDwellS', 1 / o.kOff);
say('\nSTATES  %s\n', R.text);
if R.K >= 2
    say('  truly bound steps called slower than the fastest state %.1f%%, truly free ones %.1f%% (bound share of steps: true %.1f%%, found %.1f%%)\n', ...
        100 * S.states.boundCalledSlow, 100 * S.states.freeCalledSlow, 100 * S.states.trueBoundShare, 100 * mean(es(es > 0) < R.K));
    say('  mean bound time: %.2f s (true %.2f s; an upper estimate - see spt_step_states)\n', R.states.dwellS(1), 1 / o.kOff);
end

% ---- checks
L = S.link;
c = {'multi-frame detection recall >= single-frame',   b.detRecall >= a.detRecall;
     'multi-frame detection precision >= 0.97',        b.detPrecision >= 0.97;
     'motion + geodesic links right >= 95%',           L.motion_Geodesic.linkPrecision >= 0.95;
     'motion + geodesic at least as right as lap',     L.motion_Geodesic.linkPrecision >= L.lap.linkPrecision;
     'geodesic runs: every tracked spot on the ER',    L.motion_Geodesic.onEr == 1 && L.lap_Geodesic.onEr == 1;
     'along-ER D of free molecules within 20%',        abs(S.D.freeAlongEr / o.D(1) - 1) <= 0.2;
     'bound steps called slow >= 70%, free <= 10%',    height(info.sites) == 0 || (R.K >= 2 && S.states.boundCalledSlow >= 0.7 && S.states.freeCalledSlow <= 0.1)};
S.pass = all([c{:, 2}]);
say('\nCHECKS\n');
for i = 1:size(c, 1), say('  [%s] %s\n', tern_(c{i, 2}, ' ok ', 'FAIL'), c{i, 1}); end
say('\n%s\n', tern_(S.pass, 'SYNTHETIC CHECK PASSED.', 'SYNTHETIC CHECK FAILED - see the lines marked FAIL.'));
end

% -------------------------------------------------------------------------------------------------
function [st, tau] = truth_state_(tracks, truth, dt)
% The true state of each step: both ends matched (nearest true molecule in the page, within 2 px) to
% the SAME molecule in the SAME state; NaN otherwise. tau: seconds each step spans.
byPage = accumarray(truth.page, (1:height(truth))', [], @(i) {i}, {[]});
st = cell(1, numel(tracks)); tau = cell(1, numel(tracks));
for m = 1:numel(tracks)
    t = tracks{m}; n = size(t, 1); id = zeros(n, 1); s = nan(n, 1);
    for r = 1:n
        ti = []; if t(r, 1) <= numel(byPage), ti = byPage{t(r, 1)}; end
        if isempty(ti), continue; end
        [d, k] = min(hypot(truth.x(ti) - t(r, 2), truth.y(ti) - t(r, 3)));
        if d <= 2, id(r) = truth.id(ti(k)); s(r) = truth.state(ti(k)); end
    end
    same = id(1:end-1) > 0 & id(1:end-1) == id(2:end) & s(1:end-1) == s(2:end);
    st{m} = s(1:end-1); st{m}(~same) = NaN;
    tau{m} = diff(t(:, 1)) * dt;
end
end

function p = pick_(s), p = struct('recall', s.detRecall, 'precision', s.detPrecision, 'locRmsNm', s.locRmsNm); end
function say_(quiet, varargin), if ~quiet, fprintf(varargin{:}); end, end
function y = tern_(c, a, b), if c, y = a; else, y = b; end, end
function v = getf(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
