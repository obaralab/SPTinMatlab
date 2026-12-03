function cs_engage_calib_smoke()
%CS_ENGAGE_CALIB_SMOKE  The detector's defaults are CALIBRATED against the VAPB hand annotation.
%Pin that calibration, so it cannot drift back.
%
% WHY THIS EXISTS. cs_engage_detect's thresholds are not taste: they were chosen by scoring the
% detector against the 732 visits the VAPB annotator marked by hand on the distance-to-centre plot
% (BindingInfo.mat: EntryPts / ExitPts, clicked as [t r] pairs). Anyone can change a default and see
% every smoke still pass, because no synthetic fixture knows what a person would have called a
% visit. This one does.
%
% WHAT IS ASSERTED, on a deterministic subsample of the annotated tracks:
%   1. THE DEFAULTS STILL SCORE. F1 against the hand visits stays at the calibrated level.
%   2. minDuration_s = 0.27 BEATS THE OLD 0.11. That change is the single largest gain found, and
%      the assertion names the number so a regression says what it cost.
%   3. THE rOut CAP SPLITS WHAT IT SHOULD (part A, synthetic: a site larger than the molecule's
%      excursions swallows a whole track into ONE long "visit" without it) and COSTS NOTHING on real
%      traces (part B: identical score on VAPB, whose sites are too small for the cap to bite).
%   4. THE COUNT IS IN THE RIGHT PLACE. Detected events land near the hand count, not at twice it.
%
% Part A is synthetic and always runs. Part B NEEDS THE VAPB DATASET and skips loudly without it.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

%% (A) THE rOut CAP, on the case that actually shows it --------------------------------------------
% A site whose radius exceeds the molecule's excursions. VAPB's own sites are small (R ~ 0.17 um) so
% 3.5R already sits inside the trace and the cap changes nothing there - it is a 0.6 um site, where
% 3.5R = 2.1 um against a trace that never passes ~0.95, that collapses a whole track into ONE
% multi-second "visit". Build exactly that.
dtA = 0.02; R = 0.6;
seg = @(v,n) repmat(v,1,n);
rA = [seg(0.05,70) seg(0.90,18) seg(0.05,70)]';   % in, clearly out, in again: TWO visits
rA = rA + 0.01*sin((1:numel(rA))'/3);             % a little noise, so it is not a step function
frA = (1:numel(rA))';
Enc = cs_engage_detect(rA, frA, struct('dt',dtA,'siteRadius',R));                  % capped (default)
Eun = cs_engage_detect(rA, frA, struct('dt',dtA,'siteRadius',R,'capOut',[]));      % uncapped
fprintf('large site (R=%.1f um): capped -> %d visit(s), uncapped -> %d visit(s)\n', ...
    R, numel(Enc), numel(Eun));
assert(numel(Eun) == 1, ...
    ['the uncapped detector should show the defect this cap exists for: rOut = 3.5R = %.2f um ' ...
     'against a trace that peaks at %.2f um means the molecule never tests as OUT, so the whole ' ...
     'track is one visit (got %d)'], 3.5*R, max(rA), numel(Eun));
assert(numel(Enc) == 2, ...
    ['with rOut capped at the trace''s own 90th percentile the two visits separate again (got %d) ' ...
     '- this is the 5.6 s single-visit bug a real 0.6 um site produced'], numel(Enc));
assert(max([Eun.dwell_s]) > 1.8*max([Enc.dwell_s]), ...
    'and the merged visit should be far longer than either real one (%.2f s vs %.2f s)', ...
    max([Eun.dwell_s]), max([Enc.dwell_s]));

%% (B) THE CALIBRATION, against the hand annotation -------------------------------------------------
V = vapbRoot();
if isempty(V)
    fprintf(['SKIP the calibration half of %s — the VAPB dataset is not on this machine. Point ' ...
             '$VAPB_DATA or $SPT_TEST_DATA at the folder holding BindingInfo.mat + ' ...
             'CS_final_v3.mat.\n'], mfilename);
    fprintf('\nENGAGE-CALIB SMOKE PASSED (cap half only).\n');
    return
end
% VAPB FRAME INTERVAL = 11.0 ms. The EXPOSURE was 10 ms; these are different numbers and every
% dwell depends on the second one — 10 ms of exposure plus ~1 ms of readout is an 11 ms cycle.
%
% The annotation pins it, sharply. Scoring the detector against the hand visits while sweeping dt:
%   10.0 ms -> F1 0.174     10.9 -> 0.618     11.1 -> 0.585
%   10.4    -> 0.273        11.0 -> 0.680     11.3 -> 0.407
% a clean peak at 11.0 with the score halving within 0.3 ms either side. Independently, a hand exit
% time divided by (that track's last frame x 0.010) has a median of 1.090 across 542 tracks — i.e.
% the clicked axis runs ~9% longer than 10 ms per frame would allow.
%
% So do NOT "correct" this to the 10 ms exposure. It is not a rounding question: at 0.010 the score
% collapses to F1 0.17, because every detected duration comes out 9% short of the clicked one.
dt = 0.011;
T = loadAnnotated(V, 400);                    % deterministic subsample, for a smoke that finishes
nH = sum(arrayfun(@(t) size(t.H,1), T));
assert(numel(T) > 100 && nH > 100, 'expected a usable slice of the annotation, got %d tracks / %d visits', numel(T), nH);

%% (1) the defaults still score -------------------------------------------------------------------
cur = scoreCfg(T, dt, struct());
fprintf('defaults          : %d events (hand %d) · rec@50%% %.3f · prec %.3f · F1 %.3f · dwell x%.2f\n', ...
    cur.n, nH, cur.r50, cur.prec, cur.f1, cur.dratio);
assert(cur.f1 >= 0.62, ...
    ['the calibrated defaults should score F1 >= 0.62 against the hand annotation, got %.3f — a ' ...
     'default was changed without re-scoring it'], cur.f1);

%% (2) minDuration 0.27 beats the old 0.11 ---------------------------------------------------------
old = scoreCfg(T, dt, struct('minDuration_s', 0.11));
fprintf('minDuration 0.11  : %d events · F1 %.3f   (the pre-calibration value)\n', old.n, old.f1);
assert(cur.f1 > old.f1, ...
    ['minDuration_s = 0.27 must beat the old 0.11 against the annotation (%.3f vs %.3f) — that ' ...
     'gain is why the default moved'], cur.f1, old.f1);

%% (3) and on real traces the cap does not COST anything (part A showed what it buys) ----------------
nocap = scoreCfg(T, dt, struct('capOut', []));
fprintf('capOut disabled   : %d events · F1 %.3f · dwell x%.2f\n', nocap.n, nocap.f1, nocap.dratio);
% The cap is NOT an F1 win on VAPB - their sites are too small for it to bite, so it can only
% perturb. What it must not do is cost much, because what it BUYS is part A: a large site no longer
% swallows a whole track. Assert the price, not a knife-edge improvement.
assert(cur.f1 >= nocap.f1 - 0.05, ...
    ['the rOut/rIn cap must not cost more than 0.05 F1 on traces where it does not help ' ...
     '(%.3f capped vs %.3f uncapped) — it is there for the large-site case in part A'], ...
    cur.f1, nocap.f1);
assert(abs(cur.dratio - 1) < 0.25, ...
    'matched visits should still be about the right length (ratio %.2f)', cur.dratio);

%% (3b) no visit is reported that never reaches the site ---------------------------------------------
% rIn is 2.0 R, so without the depth guard a molecule that comes within TWO site radii and loiters
% counts as a visit. Real data produced one whose closest approach was 1.95 R — bracketed on the
% plot next to a genuine visit reaching 0.29 R, with no way to tell them apart.
shallowNow = countShallow(T, dt, struct());
shallowOff = countShallow(T, dt, struct('maxDepth', Inf));
fprintf('shallow visits (never within 1 R): %d with the guard, %d without\n', shallowNow, shallowOff);
assert(shallowNow == 0, ...
    'no reported visit may fail to reach the site, got %d', shallowNow);
assert(shallowOff > 0, ...
    'and turning the guard off must bring them back, or this test proves nothing (%d)', shallowOff);

%% (4) the event count lands near the hand count ----------------------------------------------------
ratio = cur.n / nH;
fprintf('count ratio       : %.2f x hand\n', ratio);
assert(ratio > 0.6 && ratio < 1.6, ...
    'detected events should be within striking distance of the hand count (%d vs %d = %.2fx)', ...
    cur.n, nH, ratio);

fprintf(['\ncalibration: F1 %.3f on %d hand visits (was %.3f at minDuration 0.11); ' ...
         'cap holds duration ratio at %.2f\n'], cur.f1, nH, old.f1, cur.dratio);
fprintf('\nENGAGE-CALIB SMOKE PASSED.\n');
end

% =================================================================================================
function V = vapbRoot()
V = '';
c = {getenv('VAPB_DATA'), spt_test_data('VAPB_nature'), ...
     fullfile(getenv('HOME'),'Documents','VAPB_nature'), ...
     fullfile(getenv('HOME'),'Desktop','VAPB_nature')};
for k = 1:numel(c)
    if ~isempty(c{k}) && isfile(fullfile(c{k},'BindingInfo.mat')) ...
                      && isfile(fullfile(c{k},'CS_final_v3.mat'))
        V = c{k}; return
    end
end
end

function T = loadAnnotated(V, cap)
B  = load(fullfile(V,'BindingInfo.mat')).BindingInfo;
CS = load(fullfile(V,'CS_final_v3.mat')).CS;
T = struct('r',{},'fr',{},'R',{},'H',{});
for k = 1:numel(B)
    e = CS(B(k).CS_index); d = B(k).DwellTimesData;
    R = sqrt(max(polyarea(e.refboundary(:,1)/1000, e.refboundary(:,2)/1000), eps)/pi);
    for q = 1:numel(d)
        col = find(e.tracks == d(q).trackID, 1); if isempty(col), continue; end
        fr = e.CSmatrix(:,col,1); x = e.CSmatrix(:,col,2); y = e.CSmatrix(:,col,3);
        ok = isfinite(x) & isfinite(y) & isfinite(fr); if nnz(ok) < 3, continue; end
        H = zeros(0,2);
        if ~isempty(d(q).EntryPts)
            n = min(size(d(q).EntryPts,1), size(d(q).ExitPts,1));
            H = [d(q).EntryPts(1:n,1), d(q).ExitPts(1:n,1)];
        end
        T(end+1) = struct('r',hypot(x(ok),y(ok)),'fr',fr(ok),'R',R,'H',H); %#ok<AGROW>
        if numel(T) >= cap, return; end          % deterministic: the first `cap` in file order
    end
end
end

function n = countShallow(T, dt, extra)
n = 0;
for i = 1:numel(T)
    o = extra; o.dt = dt; o.siteRadius = T(i).R;
    E = cs_engage_detect(T(i).r, T(i).fr, o);
    if ~isempty(E), n = n + nnz([E.rMin] > T(i).R); end
end
end

function S = scoreCfg(T, dt, extra)
nD = 0; h50 = 0; pre = 0; nH = 0; dH = []; dD = [];
for i = 1:numel(T)
    t = T(i);
    o = extra; o.dt = dt; o.siteRadius = t.R;
    E = cs_engage_detect(t.r, t.fr, o);
    D = zeros(0,2);
    if ~isempty(E) && isfield(E,'entryFrame'), D = [[E.entryFrame]'*dt, [E.exitFrame]'*dt]; end
    nD = nD + size(D,1); nH = nH + size(t.H,1);
    for h = 1:size(t.H,1)
        hh = t.H(h,:); best = 0; bj = 0;
        for g = 1:size(D,1)
            ov = max(0, min(hh(2),D(g,2)) - max(hh(1),D(g,1)));
            f = ov / max(diff(hh), eps); if f > best, best = f; bj = g; end
        end
        if best >= 0.5, h50 = h50 + 1; dH(end+1) = diff(hh); dD(end+1) = diff(D(bj,:)); end %#ok<AGROW>
    end
    for g = 1:size(D,1)
        gg = D(g,:);
        for h = 1:size(t.H,1)
            ov = max(0, min(gg(2),t.H(h,2)) - max(gg(1),t.H(h,1)));
            if ov / max(diff(gg), eps) >= 0.5, pre = pre + 1; break; end
        end
    end
end
S.n = nD; S.r50 = h50/max(nH,1); S.prec = pre/max(nD,1);
S.f1 = 2*S.r50*S.prec / max(S.r50 + S.prec, eps);
S.dratio = median(dD) / max(median(dH), eps);
end
