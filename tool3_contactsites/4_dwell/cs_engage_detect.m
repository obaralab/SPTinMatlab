function E = cs_engage_detect(r, frames, opts)
%CS_ENGAGE_DETECT  The visits in one molecule's distance-from-the-site trace, found as a person would.
%
% IN PLAIN WORDS
%   A visit starts when the molecule's distance from the site centre drops below an inner radius, goes
%   on while it stays under a larger outer radius (stepping out for up to about 2 frames is forgiven),
%   and must last long enough (0.27 s by default) to count. Two radii instead of one stop a molecule
%   sitting right at the edge from being counted as many tiny visits. The radii scale with the site's
%   size when you give it (opts.siteRadius).
%
% HOW TO CALL IT
%   E = cs_engage_detect(r, frames)
%   E = cs_engage_detect(r, frames, opts)
%   ->  one row per visit
%
% EXAMPLE
%   r = [1.0 0.8 0.15 0.10 0.12 0.40 0.10 0.09 0.90 1.20];   % distance from the site centre (um)
%   E = cs_engage_detect(r, 1:10, struct('dt', 0.02, 'minFrames', 3));
%   [E.entryFrame; E.exitFrame]                             % where each visit starts and ends
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   (formerly: Find engagement events in a molecule's distance-to-centre trace, the way a person
%   does by eye - without the person.)
%
%   E = cs_engage_detect(r, frames)
%   E = cs_engage_detect(r, frames, opts)
%
% THE TRACE IS THE MEASUREMENT. For a member track of a contact site, r(t) is its distance from the
% site centre (um) at each localization; frames is when each was seen. Engagement looks like this:
% the trace falls to near zero, stays there while the molecule is held, and leaves. That is what the
% VAPB work marked BY HAND on this plot (DwellTimeManualv2.m: click the entry, click the exit), and
% it is what this does.
%
% THE RULE IS A SCHMITT TRIGGER WITH A MEMORY, which is the signal-processing form of what the eye
% is doing:
%   ENTER when r falls below rIn - close enough to be at the site.
%   STAY while r stays below rOut, a larger radius. Two thresholds, not one, because a single one
%     chatters: a molecule sitting AT the threshold enters and leaves on the noise alone, and each
%     wobble becomes a separate "event". rOut > rIn is what stops that.
%   TOLERATE a short excursion above rOut (up to gapFrames) without ending the event - a molecule
%     that steps out for one frame and comes back was never gone, and localization error alone
%     produces such steps. This is the difference between counting visits and counting noise.
%   END when it stays out longer than that; the event ends at the last localization inside.
%   KEEP events of at least minFrames localizations, so a single close approach is not a visit.
%
% opts (all optional; the radius ones may be given as a multiple of a site radius, see 'siteRadius'):
%   .siteRadius   um: the site's equivalent radius, sqrt(area/pi). When given, rIn and rOut default
%                 to 2.0x and 3.5x it - a site's own size is the only scale that means anything
%                 here. Without it they default to 0.30 / 0.53 um.
%   .rIn .rOut    um, absolute (override the above)
%   .capOut       ([0.50 0.90]) ALSO cap rIn and rOut at these quantiles of the track's OWN r, and
%                 only ever downward. A site can be larger
%                 than the excursions the molecule ever makes - a 0.6 um site radius puts rOut at
%                 2.1 um against a trace that never passes 0.95 - and then the molecule never once
%                 tests as "out" and a whole track collapses into ONE visit of several seconds.
%                 Capping makes both thresholds reachable by construction. opts.capOut = []
%                 disables it.
%                 IT APPLIES ONLY IN THAT CASE: when no stretch of the trace stays beyond rOut for
%                 longer than the gap tolerance, so the site's own radii could never end a visit.
%                 A trace that does leave keeps the site's radii. Capping it anyway put rIn at the
%                 median of the molecule's own distances, which for a molecule held for more than
%                 half its track is the bound distance itself - and it was then never seen to enter.
%                 BE CLEAR ABOUT THE TRADE: this is not an accuracy win against the VAPB annotation.
%                 Their sites are small (R ~ 0.17 um), 3.5R already sits inside the trace, so the cap
%                 can only perturb - measured F1 moves by about +-0.01 either way depending on the
%                 slice. What it buys is the large-site failure, which VAPB has no example of and
%                 real data does: at R = 0.6 um, 3.5R = 2.1 um against a trace peaking near 0.95,
%                 the molecule never once tests as OUT and a whole track becomes ONE visit of
%                 several seconds. Silent, and catastrophic for every dwell number downstream.
%                 cs_engage_calib_smoke part A is exactly that case.
%   .dt           (NaN) seconds per frame; fills E.dwell_s and sets the two durations below
%   .minDuration_s (0.27) how long an event must last. IN SECONDS, because the thresholds that
%                 reproduce a person's picks are physical, not per-frame: the same 0.27 s is 25
%                 frames at 11 ms and 10 at 26.7 ms. .minFrames overrides it.
%                 0.27 s was CALIBRATED against the 732 visits the VAPB annotator marked by hand
%                 (cs_engage_calib_smoke): it is the best F1 of everything tried - thresholds, gap
%                 tolerance, Kalafut-Visscher steps, absolute vs radius-relative, and self-scaling
%                 quantiles - at 0.678 against 0.632 for the old 0.11, and it puts the detected
%                 event count within 5% of the hand count (0.96x). It was 0.11 before, which
%                 admitted a great many one-and-two-frame touches the annotator did not count.
%                 THE PRICE IS RECALL on the tracks he marked as bound (0.64 of his visits found,
%                 against 0.77 at 0.11). Score bound AND unbound tracks when you compare settings:
%                 the bound ones alone favour 0.11, because they cannot show the visits it invents
%                 on the tracks he did not mark (0.64 per track at 0.11, 0.23 at 0.27).
%   .gapTolerance_s (0.11) how long an excursion beyond rOut may last without ending the event.
%                 .gapFrames overrides it.
%   .maxDepth     (1.0) require the visit to REACH the site: rMin <= maxDepth x siteRadius. On by
%                 default: without it a molecule loitering at 1.95 R counted as a visit
%                 (cs_engage_calib_smoke 3b). Inf turns it off. The VAPB annotator's own picks
%                 reach 0.12 R while the approaches he did not count as binding only reach 0.42 R,
%                 so 0.4-0.6 here trades recall for precision against that stricter definition.
%   .method       'hysteresis' (default) | 'steps'. 'steps' fits r(t) with the Kalafut-Visscher
%                 piecewise-constant model (spt_pbsa_steps) and calls every segment whose level is
%                 below rIn an event - no thresholds on single points at all, which suits a noisy
%                 trace, at the cost of needing a real step in r to see the boundary.
%
% OUTPUT E, one row per event (a struct array; empty struct when there are none):
%   entryIdx exitIdx     indices into r / frames
%   entryFrame exitFrame the frames they fall on
%   nLoc                 localizations in the event
%   dwellFrames          exitFrame - entryFrame + 1 (span, as cs_window_dwell counts it)
%   dwell_s              that times dt
%   rMin rMean           how close it got, and how close it stayed
%   entryObserved        false when the track was already inside at its first localization - the
%   exitObserved         same at the end. A censored event's duration is a lower bound, which is
%                        the distinction the VAPB classifier recorded by hand as entry/exit only.

if nargin < 3 || ~isstruct(opts), opts = struct(); end
r = r(:); frames = frames(:);
ok = isfinite(r) & isfinite(frames);
r = r(ok); frames = frames(ok);
E = emptyE();
if numel(r) < 2, return; end

R      = getf(opts, 'siteRadius', NaN);
if isfinite(R) && R > 0, dIn = 2.0*R; dOut = 3.5*R; else, dIn = 0.30; dOut = 0.53; end
rIn    = getf(opts, 'rIn', dIn);
rOut   = getf(opts, 'rOut', dOut);
dt     = getf(opts, 'dt', NaN);
fps    = @(sec, floorN) max(floorN, round(sec / dt));
if isfinite(dt) && dt > 0
    minF = getf(opts, 'minFrames', fps(getf(opts,'minDuration_s',0.27), 3));
    gapF = getf(opts, 'gapFrames', fps(getf(opts,'gapTolerance_s',0.11), 2));
else
    minF = getf(opts, 'minFrames', 3);
    gapF = getf(opts, 'gapFrames', 2);
end
% Cap BOTH thresholds at the trace's own spread, so each is reachable. See .capOut.
% Only ever downward: a site smaller than the excursions keeps its own, tighter, radii.
% NOT getf: this file's getf falls back to the default when a field is EMPTY, so opts.capOut = []
% would silently re-enable the cap it was meant to switch off. Read the field directly.
capQ = [0.50 0.90];
if isstruct(opts) && isfield(opts, 'capOut'), capQ = opts.capOut; end
if ~isempty(capQ) && isnumeric(capQ) && all(isfinite(capQ)) && all(capQ > 0 & capQ < 1)
    if isscalar(capQ), capQ = [max(capQ-0.4, 0.05), capQ]; end
    % ONLY when the site's own radii cannot end a visit: no stretch of the trace stays beyond rOut
    % for longer than the gap tolerance. Capping a trace that does leave puts rIn at the median of
    % the molecule's own distances, and for a molecule held for more than half its track that median
    % IS the bound distance - so it never tests as entering, and the most engaged tracks were the
    % ones classified as not engaged (spt_dwell_engage_smoke).
    [oa, ob] = runs(r > rOut);
    if ~any(ob - oa + 1 > gapF)
        rIn  = min(rIn,  quantile(r, capQ(1)));
        rOut = min(rOut, quantile(r, capQ(2)));
    end
end
maxDepth = getf(opts, 'maxDepth', 1.0);   % a visit must reach the site — see above
method = lower(getf(opts, 'method', 'hysteresis'));
if rOut < rIn, rOut = rIn; end

switch method
    case 'steps'
        S = spt_pbsa_steps(r, 'MinStep', 0);
        lev = S.fit; lev(~isfinite(lev)) = inf;
        inside = lev < rIn;                       % a SEGMENT is inside, not a point
    otherwise
        inside = false(size(r));
        state = false;
        for i = 1:numel(r)
            if ~state && r(i) < rIn, state = true;
            elseif state && r(i) > rOut, state = false;
            end
            inside(i) = state;
        end
end

% runs of "inside", with short gaps bridged
[a, b] = runs(inside);
k = 1;
while k < numel(a)
    gapLoc = a(k+1) - b(k) - 1;                               % localizations between the runs
    gapFr  = frames(a(k+1)) - frames(b(k)) - 1;               % frames, which is what tolerance means
    if gapLoc <= gapF && gapFr <= max(gapF, 1)
        b(k) = b(k+1); a(k+1) = []; b(k+1) = [];
    else
        k = k + 1;
    end
end

for k = 1:numel(a)
    i0 = a(k); i1 = b(k);
    if (i1 - i0 + 1) < minF, continue; end
    if isfinite(maxDepth) && isfinite(R) && min(r(i0:i1)) > maxDepth*R, continue; end   % it only grazed the site
    e = struct('entryIdx', i0, 'exitIdx', i1, 'entryFrame', frames(i0), 'exitFrame', frames(i1), ...
        'nLoc', i1 - i0 + 1, 'dwellFrames', frames(i1) - frames(i0) + 1, ...
        'dwell_s', (frames(i1) - frames(i0) + 1) * dt, ...
        'rMin', min(r(i0:i1)), 'rMean', mean(r(i0:i1)), ...
        'entryObserved', i0 > 1, 'exitObserved', i1 < numel(r));
    if isempty(fieldnames(E)) || isempty(E), E = e; else, E(end+1) = e; end %#ok<AGROW>
end
end

% =================================================================================================
function [a, b] = runs(m)
m = m(:)'; d = diff([false m false]);
a = find(d == 1); b = find(d == -1) - 1;
end

function E = emptyE()
E = struct('entryIdx',{},'exitIdx',{},'entryFrame',{},'exitFrame',{},'nLoc',{},'dwellFrames',{}, ...
           'dwell_s',{},'rMin',{},'rMean',{},'entryObserved',{},'exitObserved',{});
end

function v = getf(s,f,d), if isstruct(s)&&isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
