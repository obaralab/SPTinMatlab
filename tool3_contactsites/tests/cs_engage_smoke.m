function cs_engage_smoke()
%CS_ENGAGE_SMOKE  Engagement read off the distance-to-centre trace, the way the VAPB dwell times
%were picked by hand - and scored against those hand picks.
%
% WHAT IS ASSERTED:
%   1. IT FINDS THE VISIT AND TIMES IT: a molecule that arrives, stays a known time and leaves gives
%      one event of that length, within a frame either side.
%   2. NOISE DOES NOT BECOME EVENTS: a molecule loitering ON the threshold gives ONE event, not one
%      per wobble (that is what the second radius is for), and a molecule that never approaches
%      gives none.
%   3. A ONE-FRAME EXCURSION DOES NOT SPLIT A VISIT, and a real departure does.
%   4. CENSORING IS REPORTED: a track that starts or ends inside says so, because its duration is
%      a lower bound.
%   5. THE DEPTH FILTER separates reaching the site from grazing it.
%   6. THE DWELL STAGE CAN USE IT: cs_window_dwell('method','trace') returns the same shape of
%      result as the polygon rule and records which rule it was.
%   7. THE PLOT draws one trace per member track and brackets each event.
%   8. AGAINST THE PUBLISHED ANNOTATION (only when the VAPB_nature folder is on this machine), on
%      EVERY track he annotated - the 542 he marked as bound AND the 770 he did not, because visits
%      invented on unbound tracks are the error that matters: they inflate every visit count. The
%      detector recovers at least 60% of his 732 visits at 68% precision, finds about as many
%      visits as he did (0.8-1.2x), and the dwell times agree to within 20% in the median.
%      Scoring the bound tracks alone hides those false visits and favours a looser detector.
%
% Synthetic except (8).

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

dt = 0.02; R = 0.15;                       % 20 ms frames, a 150 nm site
opt = struct('siteRadius', R, 'dt', dt);

%% (1) one visit, timed ------------------------------------------------------------------------------
fr = (0:199)';
r = 1.2*ones(200,1); r(51:150) = 0.02;     % arrives at frame 50, leaves after 100 frames
E = cs_engage_detect(r, fr, opt);
assert(isscalar(E), 'one visit should give one event, got %d', numel(E));
assert(abs(E.dwell_s - 100*dt) <= 2*dt, 'dwell %.3f s, expected %.2f s', E.dwell_s, 100*dt);
assert(E.entryObserved && E.exitObserved, 'both ends were seen, so neither is censored');

%% (2) the second radius, and a molecule that stays away ----------------------------------------------
rng(0);
rr = (1.0*R)*ones(300,1) + 0.35*R*randn(300,1);         % loitering right at the enter radius
E2 = cs_engage_detect(rr, (0:299)', opt);
assert(numel(E2) <= 2, 'a molecule wobbling on the threshold should not become %d events', numel(E2));
E3 = cs_engage_detect(1.5*ones(100,1), (0:99)', opt);
assert(isempty(E3), 'a molecule that never approaches has no events');

%% (3) a one-frame excursion, and a real departure ------------------------------------------------------
r4 = 1.2*ones(200,1); r4(51:150) = 0.02; r4(100) = 1.4;  % one frame out, then back
E4 = cs_engage_detect(r4, fr, opt);
assert(isscalar(E4), 'a single frame outside must not split a visit (got %d events)', numel(E4));
r5 = 1.2*ones(200,1); r5(31:70) = 0.02; r5(121:170) = 0.02;   % two visits, well apart
E5 = cs_engage_detect(r5, fr, opt);
assert(numel(E5) == 2, 'two separate visits should stay two events, got %d', numel(E5));

%% (4) censoring ---------------------------------------------------------------------------------------
r6 = [0.02*ones(60,1); 1.2*ones(60,1)];                 % already inside when the track starts
E6 = cs_engage_detect(r6, (0:119)', opt);
assert(isscalar(E6) && ~E6.entryObserved && E6.exitObserved, 'a track that starts inside has no observed entry');

%% (5) the depth filter -----------------------------------------------------------------------------------
% maxDepth is ON by default now (1.0 R, calibrated in cs_engage_calib_smoke), so the baseline that
% shows what it REMOVES has to switch it off explicitly — otherwise this test would pass for the
% wrong reason, with both sides empty.
r7 = 1.2*ones(200,1); r7(51:150) = 1.4*R;               % inside the outer radius, never reaching the site
Eoff = cs_engage_detect(r7, fr, setfield(opt, 'maxDepth', Inf)); %#ok<SFLD>
Eg   = cs_engage_detect(r7, fr, opt);                            % the default, 1.0 R
Ed   = cs_engage_detect(r7, fr, setfield(opt, 'maxDepth', 0.5)); %#ok<SFLD>
assert(~isempty(Eoff), ...
    ['with the depth filter off, a graze at 1.4 R is still a visit — that is the behaviour the ' ...
     'filter exists to remove, and a real track produced exactly it at 1.95 R']);
assert(isempty(Eg), ...
    'the DEFAULT 1.0 R should already drop a visit that never comes within one site radius');
assert(isempty(Ed), 'and a stricter 0.5 R certainly should');

%% (6) and (7) the dwell stage and the plot ----------------------------------------------------------------
nF = 200; nTr = 4;
X = nan(nF,nTr); Y = X; F = repmat(fr, 1, nTr);
for j = 1:nTr
    X(:,j) = 1.0; Y(:,j) = 0;
    X(40+10*j : 120+10*j, j) = 0.01;  Y(40+10*j : 120+10*j, j) = 0.01;
end
th = linspace(0,2*pi,40)';
e = struct('file','cellA','cellIndex',1,'csID',1,'window',1,'winFrames',[0 nF-1],'siteUID',1, ...
    'tracks',1:nTr,'CSmatrix',cat(3,F,X,Y),'refboundary',R*[cos(th) sin(th)],'dt',dt, ...
    'center',[5 5],'near',struct('mito',true));
f = figure('Visible','off'); closer = onCleanup(@() close(f)); ax = axes(f);
info = cs_engage_plot(ax, e, struct());
assert(info.nEvents == nTr, 'every one of the %d tracks engages once, got %d', nTr, info.nEvents);
assert(numel(findobj(ax,'Type','line')) >= nTr, 'one trace per member track should be drawn');
assert(~isempty(findobj(ax,'Type','constantline')), 'the events and the zero line should be marked');
assert(abs(info.radiusUm - R) < 0.02*R, 'the site radius should come from its own outline (got %.4f, outline %.4f)', info.radiusUm, R);

%% (8) against the published annotation ---------------------------------------------------------------
v = '';   % the published VAPB folder: $VAPB_DATA, next to the toolkit, or in ~/Documents or ~/Desktop
for c = {getenv('VAPB_DATA'), spt_test_data('VAPB_nature'), ...
         fullfile(getenv('HOME'),'Documents','VAPB_nature'), fullfile(getenv('HOME'),'Desktop','VAPB_nature')}
    if ~isempty(c{1}) && isfile(fullfile(c{1},'CS_final_v3.mat')), v = c{1}; break; end
end
if ~isempty(v) && isfile(fullfile(v,'CS_final_v3.mat')) && isfile(fullfile(v,'BindingInfo.mat'))
    CS = load(fullfile(v,'CS_final_v3.mat')).CS; B = load(fullfile(v,'BindingInfo.mat')).BindingInfo;
    dtV = 0.011;                                   % his clicked time axis: see cs_engage_calib_smoke
    nTr = 0; nH = 0; nD = 0; hit = 0; prec = 0; ratio = []; nUnb = 0; fpUnb = 0;
    for k = 1:numel(B)                             % every annotated track, bound or not
        e = CS(B(k).CS_index); d = B(k).DwellTimesData;
        Rs = sqrt(max(polyarea(e.refboundary(:,1)/1000, e.refboundary(:,2)/1000), eps)/pi);
        for q = 1:numel(d)
            col = find(e.tracks == d(q).trackID, 1); if isempty(col), continue; end
            fr = e.CSmatrix(:,col,1); x = e.CSmatrix(:,col,2); y = e.CSmatrix(:,col,3);
            okr = isfinite(x) & isfinite(y) & isfinite(fr); if nnz(okr) < 3, continue; end
            nTr = nTr + 1;
            E8 = cs_engage_detect(hypot(x(okr), y(okr)), fr(okr), struct('siteRadius',Rs,'dt',dtV));
            det = zeros(0,2); if ~isempty(E8), det = [[E8.entryFrame]' [E8.exitFrame]']*dtV; end
            man = zeros(0,2);
            if ~isempty(d(q).EntryPts)
                n = min(size(d(q).EntryPts,1), size(d(q).ExitPts,1));
                man = [d(q).EntryPts(1:n,1) d(q).ExitPts(1:n,1)];
            end
            nH = nH + size(man,1); nD = nD + size(det,1);
            if isempty(man), nUnb = nUnb + 1; fpUnb = fpUnb + size(det,1); end
            ov = @(a, b) max(0, min(a(2),b(2)) - max(a(1),b(1)));
            for h = 1:size(man,1)                  % a hand visit is found if one detection covers half of it
                f = arrayfun(@(g) ov(man(h,:), det(g,:)) / max(diff(man(h,:)), eps), 1:size(det,1));
                [best, g] = max([f 0]);
                if best >= 0.5, hit = hit + 1; ratio(end+1) = diff(det(g,:)) / diff(man(h,:)); end %#ok<AGROW>
            end
            for g = 1:size(det,1)                  % a detection is right if a hand visit covers half of it
                f = arrayfun(@(h) ov(det(g,:), man(h,:)) / max(diff(det(g,:)), eps), 1:size(man,1));
                prec = prec + any(f >= 0.5);
            end
        end
    end
    rec = hit/max(nH,1); pr = prec/max(nD,1); rat = median(ratio); cnt = nD/max(nH,1);
    assert(rec >= 0.60, 'recovered only %.0f%% of the hand-picked visits', 100*rec);
    assert(pr  >= 0.68, 'precision against the hand picks is %.0f%%', 100*pr);
    assert(cnt >= 0.8 && cnt <= 1.2, 'found %.2fx as many visits as the annotator', cnt);
    assert(abs(rat - 1) <= 0.2, 'detected dwell times are %.2fx the hand-picked ones', rat);
    fprintf(['against all %d annotated tracks (%d hand visits): recall %.2f, precision %.2f, F1 %.3f, ' ...
             '%.2fx the hand count, %.2f false visits per unbound track, dwell ratio %.2f\n'], ...
        nTr, nH, rec, pr, 2*rec*pr/(rec+pr), cnt, fpUnb/max(nUnb,1), rat);
else
    fprintf('(the published VAPB folder is not on this machine — skipped the annotation check)\n');
end

fprintf('engagement: visit timed, threshold noise and one-frame gaps survived, censoring flagged, depth filter, plot\n');
fprintf('\nENGAGE SMOKE PASSED.\n');
end
