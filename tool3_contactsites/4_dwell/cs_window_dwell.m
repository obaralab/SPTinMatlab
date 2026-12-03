function DD = cs_window_dwell(src, opts)
%CS_WINDOW_DWELL  Per-window residence-time analysis of mapped contact sites (headless).
%
% IN PLAIN WORDS
%   How long do molecules stay at each site? For every member track of every site it finds each VISIT:
%   by default a run of consecutive localizations inside the outline, counted only in the frames of the
%   site's own window. A visit's DWELL time is its length in frames times the frame interval. From all
%   the visits it also gives each site's escape rate, k_out = number of visits / total time inside.
%   Visits a person marked by hand (cs_dwell_manual) replace the detected ones.
%
% HOW TO CALL IT
%   DD = cs_window_dwell(anaDir)
%   DD = cs_window_dwell(anaDir, opts)
%   DD = cs_window_dwell(CSW, opts)
%
% EXAMPLE
%   DD = cs_window_dwell(fullfile(projectDir, 'analysis'), struct('save', false));
%   histogram(DD.allDwell, 30); xlabel('dwell time (s)')
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   DD = cs_window_dwell(anaDir)
%   DD = cs_window_dwell(anaDir, opts)
%   DD = cs_window_dwell(CSW, opts)     % or a mapped site array directly
%
% opts.manual  hand-marked visits from cs_dwell_manual (the struct, or a project folder to load it
%              from). A curated track's visits REPLACE the detected ones in every output of this
%              function, so the table, the plot, the histogram and k_out all show what the person
%              decided rather than what the detector found.
%
% opts.includeExcluded (false) keeps sites whose cell the experiment manifest excludes. By default
% they are dropped BEFORE anything is counted, so the events, the member tracks, the dwell
% histogram, k_out and the engagement all describe the same cells.
%
% PASSING THE ARRAY MATTERS, and is why this overload exists. CSW carries a COPY of each cell's
% EXCLUDE flag, stamped onto the record by cs_condition_apply. Reading CSW_final.mat off disk gets
% whatever was stamped the last time that ran - so a cell excluded on the Experiment tab a moment
% ago was still being analysed here, while the Contact sites tab (which filters against the live
% manifest) had already dropped it. The app now stamps its in-memory CSW on every load and hands
% THAT array in, so every tab answers from the same set of cells. Give opts.anaDir when you pass an
% array and still want the CSVs written.
%
% Reads analysis/CSW_final.mat (from cs_window_mapper) and, for each (site x window) and each of
% its member tracks, computes dwell EVENTS clipped to that site's OWN window frame range. A dwell
% event is a maximal run of CONSECUTIVE in-footprint localizations; duration = (exitF-entryF+1)*dt.
% Because a footprint is only valid in the window it was detected for, clipping to winFrames makes
% residence genuinely time-resolved and yields a per-window escape rate k_out(w) = nEvents/sum(dwell).
%
% Reuses cs_dwell_primitives (csInsideMask/runsToEvents/mergeIntervals/classifyInside) verbatim.
%
% TWO DEFINITIONS OF A VISIT, one result. opts.method:
%   'inside' (default) a visit is a run of consecutive localizations INSIDE the outline. Crisp, and
%            it ends at the first localization outside - a molecule that steps out for one frame
%            starts a new visit.
%   'trace'  the visit is read off the distance-to-centre trace instead (cs_engage_detect): a
%            Schmitt trigger with two radii and a tolerance for brief excursions - what the VAPB
%            work marked by hand on that same plot. Scored on all 1,312 annotated tracks it finds
%            64% of the 732 hand-picked visits at 72% precision, about as many visits in all as
%            were marked (0.96x), with dwell times agreeing to a median ratio of 0.99
%            (cs_engage_smoke). Thresholds scale with each site's own radius.
% Everything downstream (the table, k_out, the labels) is the same either way, so the two are
% directly comparable - and DD.method records which one produced the numbers.
%
% opts: .save (true) writes analysis/cs_window_dwell.csv + cs_window_track_labels.csv; .verbose (true);
%       .minPctInside (0) keeps only member tracks with at least this % of their window
%       localizations INSIDE the footprint — the mapper's own trackPctInside criterion, the same one
%       the Sites tab's "≥% in" filter uses. 0 keeps every member.
%
% WHAT THE THRESHOLD DOES TO THE ANSWER. It separates tracks that DWELL from tracks that merely
% cross the site, and it is a selection on the very quantity being measured: raising it can only
% raise mean dwell and lower k_out, because the short visits are what it removes. That is the point
% when the question is "how long do the dwelling molecules stay", and it is a bias when the question
% is "how long does a molecule that arrives stay". Report the threshold with the number.
%
% OUTPUT struct DD:
%   .dt            representative frame interval (s)
%   .minPctInside  the threshold this result was computed at (0 = every member track)
%   .events        table-like struct array (one per dwell event)
%   .perSite       per (site x window): numDwell,longest_s,total_s,meanDwell,medianDwell,kout
%   .perWindow     per window index: nEvents, kout_w, medianDwell, dwell (pooled values)
%   .perTrack      per (site,track): label, numDwell, longest_s, total_s
%   .perTrackWin   per (cell,window,track): merged total residence (dedup overlapping sites)
%   .allDwell      pooled event dwell durations (s)
%   .engage        cs_engage_classify: EVERY member track with .engaged / .nEngage (the tracks that
%                  never approached included, because they are the denominator), the per-site
%                  fraction engaged, and the dwell rows a histogram is built from. opts.classify
%                  (true) turns it off; opts.minEngage_s (0.30 s) is how long a visit must last for
%                  the track to count as engaged. opts.denominator ('members' | 'box') sets which
%                  tracks are counted at all; 'box' needs the build (opts.tracks, or the active one).

if nargin<2 || ~isstruct(opts), opts = struct(); end
doSave = getf(opts,'save',true);
verb   = getf(opts,'verbose',true);
minPct = getf(opts,'minPctInside',0);
method = lower(getf(opts,'method','inside'));            % 'inside' | 'trace'
engOpts = getf(opts,'engage',struct());                  % passed to cs_engage_detect for 'trace'
assert(isscalar(minPct) && isfinite(minPct) && minPct>=0 && minPct<=100, ...
    'cs_window_dwell:minPct','minPctInside must be a percentage in [0 100], got %s', mat2str(minPct));

if isempty(which('cs_ana_path'))                                    % called from a script that did not run spt_setup
    addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder
    spt_setup();
end
P = cs_dwell_primitives();

anaDir = '';
if ischar(src) || isstring(src)
    anaDir = char(src);
    f = fullfile(anaDir,'CSW_final.mat');
    assert(isfile(f),'cs_window_dwell:noCSW','Run the mapper first — missing %s', f);
    Sc = load(f); CSW = Sc.CSW;
else
    CSW = src;
end
anaDir = getf(opts,'anaDir',anaDir);      % a caller holding CSW can still say where the CSVs go
doSave = doSave && ~isempty(anaDir);      % nowhere to write is not an error, it just writes nothing
assert(~isempty(CSW),'cs_window_dwell:empty','no mapped sites to measure');

% CELLS THE EXPERIMENT TAB EXCLUDES ARE DROPPED HERE, BEFORE ANYTHING IS COUNTED.
% This used to be done only inside cs_engage_classify, which this function calls for the .engage
% half - so the two halves of one result were built from DIFFERENT sets of cells. On a 16-cell
% project with 12 excluded that printed "556 site-windows · 3004 member tracks · 387 of 529 member
% tracks engaged": 556 and 3004 counted every cell, 529 counted the four the person had actually
% selected. Two denominators in one sentence, and the dwell histogram, k_out and the event CSV all
% silently described the wrong cells.
% Filtering the array itself, once, is what makes every downstream number describe one set.
man = getf(opts,'manual',[]);
if ischar(man) || isstring(man)
    try, man = cs_dwell_manual('load', char(man)); catch, man = []; end
end
nCurT = 0;
inclEx = getf(opts,'includeExcluded',false);
nSkipEx = 0;
if ~inclEx && isfield(CSW,'excluded')
    exm = arrayfun(@(z) ~isempty(z.excluded) && logical(z.excluded), CSW);
    nSkipEx = nnz(exm);
    CSW = CSW(~exm);
    assert(~isempty(CSW), 'cs_window_dwell:allExcluded', ...
        ['every one of the %d site-window(s) belongs to a cell the Experiment tab excludes, so ' ...
         'there is nothing to measure. Un-exclude a cell, or pass includeExcluded.'], nSkipEx);
end

dtv = [CSW.dt]; dt = median(dtv(dtv>0)); if ~(dt>0), dt = 0.02; end

ev = struct('file',{},'cellIndex',{},'csID',{},'window',{},'siteUID',{}, ...
            'mito',{},'trackCol',{},'entryFrame',{},'exitFrame',{},'dwell',{});
perTrack = struct('file',{},'cellIndex',{},'csID',{},'window',{},'siteUID',{},'trackCol',{}, ...
                  'label',{},'numDwell',{},'longest_s',{},'total_s',{},'pctInside',{});
nSeen = 0; nKept = 0;    % member tracks considered vs kept, for the threshold report

for k = 1:numel(CSW)
    e = CSW(k);
    if isempty(e.CSmatrix) || isempty(e.tracks), continue; end
    f0 = e.winFrames(1); f1 = e.winFrames(2);
    bx = e.refboundary(:,1); by = e.refboundary(:,2);        % um, rel refCentre
    for jj = 1:numel(e.tracks)
        fr = e.CSmatrix(:,jj,1); xr = e.CSmatrix(:,jj,2); yr = e.CSmatrix(:,jj,3);
        if isinf(f0)&&isinf(f1), wm = isfinite(fr);
        else, wm = fr>=f0 & fr<=f1 & isfinite(fr); end
        if ~any(wm), continue; end
        inside = P.inside(xr,yr,bx,by) & wm;
        % The mapper's trackPctInside, recomputed from THIS run's footprint rather than read off the
        % record: locs inside and in-window over the track's finite positions in the window. Reading
        % the stored field would go stale the moment a footprint is refined after the mapper ran.
        nWin = nnz(wm & isfinite(xr) & isfinite(yr));
        pctIn = 100 * nnz(inside) / max(nWin,1);
        nSeen = nSeen + 1;
        if pctIn < minPct, continue; end                     % passing-through, not dwelling
        nKept = nKept + 1;
        if strcmp(method, 'trace')
            % the same visit, read off the distance trace: r(t) from the site centre, thresholds
            % scaled by the site's own equivalent radius
            Rsite = sqrt(max(polyarea(bx, by), eps)/pi);
            o = engOpts; o.dt = dt; o.siteRadius = Rsite;
            E = cs_engage_detect(hypot(xr(wm), yr(wm)), fr(wm), o);
            rev = zeros(numel(E), 3);
            for r = 1:numel(E), rev(r,:) = [E(r).entryFrame E(r).exitFrame E(r).dwell_s]; end
        else
            rev = P.runs(inside, fr, dt);                    % [entryF exitF dwell]
        end
        tcol = e.tracks(jj);
        % HAND-MARKED VISITS REPLACE THE DETECTED ONES, here and therefore everywhere: the events
        % CSV, the per-track row the table shows, the dwell histogram and k_out all read from this.
        % Curation used to reach only cs_engage_classify, so a track could read "CURATED · 2 visits"
        % beside a table row still showing the detector's 3 and a plot still bracketing them — the
        % curation had no effect on any number anyone looked at.
        if ~isempty(man)
            cur = cs_dwell_manual('get', man, e.file, e.csID, e.window, tcol);
            if ~isempty(cur) || cs_dwell_manual('has', man, e.file, e.csID, e.window, tcol)
                rev = snapVisits(cur, fr(wm), dt);   % a person's edges, snapped to real frames
                nCurT = nCurT + 1;
            end
        end
        if isempty(rev), continue; end
        for r = 1:size(rev,1)
            ev(end+1) = struct('file',e.file,'cellIndex',e.cellIndex,'csID',e.csID, ...
                'window',e.window,'siteUID',e.siteUID,'mito',cs_site_near(e,'mito'), ...
                'trackCol',tcol,'entryFrame',rev(r,1),'exitFrame',rev(r,2),'dwell',rev(r,3)); %#ok<AGROW>
        end
        % per (site,track) classification label (paper semantics: one track vs one CS)
        [cls,~,~] = P.classify(inside(wm), fr(wm));
        dv = rev(:,3);
        perTrack(end+1) = struct('file',e.file,'cellIndex',e.cellIndex,'csID',e.csID,'window',e.window, ...
            'siteUID',e.siteUID,'trackCol',tcol,'label',cls,'numDwell',size(rev,1), ...
            'longest_s',max(dv),'total_s',sum(dv),'pctInside',pctIn); %#ok<AGROW>
    end
end

allDwell = [ev.dwell]';
DD = struct();
DD.dt = dt; DD.method = method; DD.events = ev; DD.perTrack = perTrack; DD.allDwell = allDwell;
% ENGAGED OR NOT, per member track. perTrack above only holds tracks that visited at all, so it
% cannot answer "what fraction of the tracks at this site engaged it" - the tracks that stayed away
% are the denominator. cs_engage_classify keeps every member track and applies a duration threshold
% chosen against his hand labelling, which is the trackBinding the VAPB work assigned by eye.
if getf(opts,'classify',true)
    DD.engage = cs_engage_classify(CSW, struct('verbose',false,'minPctInside',minPct, ...
        'minEngage_s',getf(opts,'minEngage_s',0.30),'maxDepth',getf(opts,'maxDepth',Inf), ...
        'denominator',getf(opts,'denominator','members'),'tracks',getf(opts,'tracks',[]), ...
        'manual',man, ...
        'includeExcluded',inclEx, ...   % CSW is already filtered; keep the two in step regardless
        'detect',engOpts,'save',doSave,'anaDir',anaDir));
end
DD.minPctInside = minPct;      % travels with the result: a consumer must be able to say what it is looking at

% ---- per (site x window) aggregation ----
uids = unique([CSW.siteUID]);
perSite = struct('siteUID',{},'file',{},'cellIndex',{},'csID',{},'window',{},'mito',{}, ...
                 'numDwell',{},'longest_s',{},'total_s',{},'meanDwell',{},'medianDwell',{},'kout',{});
for u = uids
    E = ev([ev.siteUID]==u);
    base = CSW([CSW.siteUID]==u);
    d = [E.dwell]';
    perSite(end+1) = struct('siteUID',u,'file',base.file,'cellIndex',base.cellIndex, ...
        'csID',base.csID,'window',base.window,'mito',cs_site_near(base,'mito'), ...
        'numDwell',numel(d),'longest_s',safemax(d),'total_s',sum(d), ...
        'meanDwell',safemean(d),'medianDwell',safemed(d), ...
        'kout',safekout(d)); %#ok<AGROW>
end
DD.perSite = perSite;

% ---- per-window pooled (the time-resolved headline: k_out(w)) ----
wins = unique([CSW.window]);
perWindow = struct('window',{},'nEvents',{},'kout_w',{},'medianDwell',{},'meanDwell',{},'dwell',{});
for w = wins
    E = ev([ev.window]==w); d = [E.dwell]';
    perWindow(end+1) = struct('window',w,'nEvents',numel(d), ...
        'kout_w',safekout(d),'medianDwell',safemed(d), ...
        'meanDwell',safemean(d),'dwell',d); %#ok<AGROW>
end
DD.perWindow = perWindow;

% ---- per (cell,window,track) merged residence (dedup overlapping footprints in a window) ----
perTrackWin = struct('file',{},'cellIndex',{},'window',{},'trackCol',{}, ...
                     'numEpisodes',{},'total_s',{},'longest_s',{});
if ~isempty(ev)
    key = arrayfun(@(x) sprintf('%d|%d|%d', x.cellIndex, x.window, x.trackCol), ev, 'uni',0);
    uk = unique(key);
    for i = 1:numel(uk)
        E = ev(strcmp(key,uk{i}));
        iv = [[E.entryFrame]' [E.exitFrame]'];
        mg = P.merge(iv);
        spans = (mg(:,2)-mg(:,1)+1)*dt;
        perTrackWin(end+1) = struct('file',E(1).file,'cellIndex',E(1).cellIndex, ...
            'window',E(1).window,'trackCol',E(1).trackCol, ...
            'numEpisodes',size(mg,1),'total_s',sum(spans),'longest_s',max(spans)); %#ok<AGROW>
    end
end
DD.perTrackWin = perTrackWin;

if verb
    if nSkipEx > 0
        fprintf('cs_window_dwell: dropped %d site-window(s) in cells the Experiment tab excludes\n', nSkipEx);
    end
    if nCurT > 0
        fprintf('cs_window_dwell: %d track(s) used HAND-MARKED visits in place of detected ones\n', nCurT);
    end
    if minPct > 0
        fprintf('cs_window_dwell: >=%g%% inside kept %d of %d member tracks\n', minPct, nKept, nSeen);
    end
    fprintf('cs_window_dwell: %d events across %d site-windows, %d member-tracks; k_out/window:', ...
        numel(ev), numel(uids), numel(perTrack));
    for w = wins, fprintf(' w%d=%.2f', w, perWindow([perWindow.window]==w).kout_w); end
    fprintf('\n');
end

if doSave
    writeEventsCSV(cs_ana_path(anaDir,'dwell','cs_window_dwell.csv'), ev);
    writeLabelsCSV(cs_ana_path(anaDir,'dwell','cs_window_track_labels.csv'), perTrack);
    save(cs_ana_path(anaDir,'dwell','cs_window_dwell.mat'),'DD','-v7.3');
    if verb, fprintf('  wrote cs_window_dwell.csv + cs_window_track_labels.csv + cs_window_dwell.mat\n'); end
end
end

% ================================================================================================
function rev = snapVisits(cur, fw, dt)
%SNAPVISITS  Curated [tEntry tExit] seconds -> [entryFrame exitFrame dwell] on real frames.
% The edges are snapped to the nearest localization actually present, because a click lands between
% samples and every consumer indexes frames, not times.
rev = zeros(0,3);
if isempty(cur), return; end
t = fw(:)*dt;
for k = 1:size(cur,1)
    [~,i0] = min(abs(t - cur(k,1)));
    [~,i1] = min(abs(t - cur(k,2)));
    if i1 < i0, tmp = i0; i0 = i1; i1 = tmp; end
    rev(end+1,:) = [fw(i0), fw(i1), (fw(i1)-fw(i0)+1)*dt]; %#ok<AGROW>
end
end

function writeEventsCSV(path, ev)
fid=fopen(path,'w'); if fid<0, return; end
fprintf(fid,'file,cellIndex,csID,window,siteUID,mito,trackCol,entryFrame,exitFrame,dwell_s\n');
for k=1:numel(ev), e=ev(k);
    fprintf(fid,'%s,%d,%d,%d,%d,%d,%d,%g,%g,%.6g\n', e.file,e.cellIndex,e.csID,e.window, ...
        e.siteUID,e.mito,e.trackCol,e.entryFrame,e.exitFrame,e.dwell);
end
fclose(fid);
end
function writeLabelsCSV(path, pt)
fid=fopen(path,'w'); if fid<0, return; end
fprintf(fid,'file,cellIndex,csID,window,siteUID,trackCol,label,numDwell,longest_s,total_s,pct_inside\n');
for k=1:numel(pt), e=pt(k);
    fprintf(fid,'%s,%d,%d,%d,%d,%d,%s,%d,%.6g,%.6g,%.4g\n', e.file,e.cellIndex,e.csID,e.window,e.siteUID, ...
        e.trackCol,e.label,e.numDwell,e.longest_s,e.total_s,e.pctInside);
end
fclose(fid);
end
function v=safekout(d)
% No events is NO escape rate, not an escape rate of ZERO. 0/s reads as "this molecule never
% leaves" — the exact opposite of "nothing was measured here" — and the old 0/eps produced it for
% any site with no events. A >=% inside filter routinely leaves a site with no qualifying track at
% all, so those sites would otherwise pull a condition's mean k_out towards zero.
if isempty(d), v = NaN; else, v = numel(d)/max(sum(d),eps); end
end
function v=safemax(d), if isempty(d), v=NaN; else, v=max(d); end, end
function v=safemean(d), if isempty(d), v=NaN; else, v=mean(d); end, end
function v=safemed(d), if isempty(d), v=NaN; else, v=median(d); end, end
function v=getf(s,f,d), if isstruct(s)&&isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
