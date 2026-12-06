function varargout = spt_pair_events(varargin)
%SPT_PAIR_EVENTS  What happened to each pair, in plain words: how it came together, how long it stayed
%together, and how that ended. And the same pooled over cells.
%
% Ported from dcSPT's dc_pair_events (the same method and the same tests, under this toolkit's names).
% Its input comes from a build through spt_pair_spots.
%
%   E = spt_pair_events(K, opts)              one cell: a row per stretch together (and per pair never
%                                            together)
%   S = spt_pair_events('summary', E)         pooled over the rows given — cells stacked with [E1; E2]
%   C = spt_pair_events('compare', E)         the same, condition by condition, side by side
%   [came, ended, atEnd] = spt_pair_events('label', episodes, chA, chB)   the words for spt_pair_kinetics rows
%
% A PAIR is one colour-1 track and one colour-2 track. It is TOGETHER while the two are within the
% "together" distance, and it stays together until they are further apart than "apart" for more
% than the frames tolerated — the stretches spt_pair_kinetics finds (its K.episodes). Each stretch is
% then told in three parts:
%
%   CAME      "came together"       both were seen apart first, then together
%             "already together"    one track began beside the other (or both began together): the
%                                   pair came into view together, so when it formed is not known
%   STAYED    together_s            the time it was seen together. It is the whole dwell time only
%                                   when it came together AND left (dwell = "complete"); otherwise the
%                                   pair was together for AT LEAST that long (dwell = "at least")
%   ENDED     "left"                 they moved apart, both still tracked
%             "<colour> bleached"    that colour's track ended: its dye bleached. A single molecule's
%                                    track ends when its dye goes dark, so a track ending IS the
%                                    bleach (the user's call, 2026-10-06)
%             "both bleached"        both tracks ended at once
%             "movie ended"          still together at the last frame
%   For reference only, INTENSITY_AT_END says what the intensity check (dcSPT's dc_track_ends) saw at that
%   end: "dropped to background", "still bright", "faded", "unclear", or "not checked" when it was
%   not run; for both colours, each one's.
%
% Pairs that were followed (opts.pairs, the pairs moving together) but never came within "together"
% get one row of their own: came "never together", with their median separation.
%
% INPUT
%   K     spt_pair_kinetics result. Run with opts.ends (dcSPT's dc_track_ends) to record what the intensity
%         looked like at each track's end (intensity_at_end); the outcome is "bleached" either way.
%   opts  .cell   name for the cell column ('')     .pairs  [n x 2] the pairs followed ([])
%         .condition  the cell's condition, for the condition column ('' -> "(no condition)")
%         .R      co-motion result, for each pair's z and median separation ([])
%
% OUTPUT E, one row per stretch
%   cell condition trackA trackB stretch (1, 2 … within the pair; 0 when never together) came ended
%   start_s end_s together_s frames dwell ("complete" | "at least" | "") separation_nm (median while
%   together, or overall when never together) same_step (pooled same-step score while together) z
%   story (one sentence) intensity_at_end (for reference, above)
%
% OUTPUT S (summary)
%   .overall   cells pairs pairsTogether stretches complete medianComplete_s meanComplete_s
%              timeTogether_s left leaveRate_per_s (left / time together)
%   .came      table: came n pct
%   .ended     table: ended n pct median_s mean_s total_s   (observed time together, by how it ended)
%   .cross     table: came x ended counts
%   .byCell    table: cell pairs stretches came_together already_together left bleached movie_ended
%              never_together time_together_s
%   .text      the summary in sentences

if nargin >= 1 && (ischar(varargin{1}) || isstring(varargin{1}))
    switch lower(char(varargin{1}))
        case 'summary', varargout{1} = summarise(varargin{2});
        case 'compare', varargout{1} = compareConditions(varargin{2});
        case 'label'
            [varargout{1}, varargout{2}, varargout{3}] = labels(varargin{2}, varargin{3}, varargin{4});
        otherwise, error('spt_pair_events:mode', 'unknown mode ''%s''', varargin{1});
    end
    return
end
K = varargin{1};
opts = struct(); if nargin >= 2 && isstruct(varargin{2}), opts = varargin{2}; end
varargout{1} = events(K, opts);
end

% =================================================================================================
function E = events(K, opts)
P = K.params; dt = P.dt; chA = char(P.chA); chB = char(P.chB);
cellName = string(getf(opts, 'cell', ''));
cond = string(getf(opts, 'condition', '')); if strlength(cond) == 0, cond = "(no condition)"; end
Ep = K.episodes;
if ismember('kept', Ep.Properties.VariableNames), Ep = Ep(Ep.kept, :); end
Ep = sortrows(Ep, {'trackA','trackB','tp0'});
[came, ended, atEnd] = labels(Ep, chA, chB);
n = height(Ep);
stretch = zeros(n, 1);
if n > 0
    [~, ~, g] = unique([Ep.trackA Ep.trackB], 'rows', 'stable');
    for q = unique(g)', m = find(g == q); stretch(m) = (1:numel(m))'; end
end
complete = came == "came together" & ended == "left";
dwell = repmat("at least", n, 1); dwell(complete) = "complete";
t0 = Ep.tp0 * dt; t1 = Ep.tp1 * dt;                  % as the pair viewer's time axis: timepoint x dt
z = nan(n, 1);
R = getf(opts, 'R', []);
if ~isempty(R) && isfield(R, 'pairs') && ~isempty(R.pairs)
    [tf, j] = ismember(sort([Ep.trackA Ep.trackB], 2), sort([R.pairs.trackA R.pairs.trackB], 2), 'rows');
    z(tf) = R.pairs.z(j(tf));
end
E = table(repmat(cellName, n, 1), repmat(cond, n, 1), Ep.trackA, Ep.trackB, stretch, came, ended, t0, t1, Ep.dur_s, Ep.nTp, ...
    dwell, 1000 * Ep.rMedUm, Ep.shared, z, strings(n, 1), atEnd, 'VariableNames', vars());
for r = 1:n
    E.story(r) = sprintf('%s at %.2f s, together %.2f s%s, then %s at %.2f s', E.came(r), E.start_s(r), ...
        E.together_s(r), tern(E.dwell(r) == "at least", ' or more', ''), E.ended(r), E.end_s(r));
end

% the pairs followed that never came within "together": one row each
pr = getf(opts, 'pairs', zeros(0, 2));
if ~isempty(pr)
    pr = reshape(pr, [], 2);
    seen = ismember(sort(pr, 2), sort([Ep.trackA Ep.trackB], 2), 'rows');
    never = pr(~seen, :);
    for r = 1:size(never, 1)
        a = never(r, 1); b = never(r, 2); sep = NaN; zz = NaN;
        if ~isempty(R) && isfield(R, 'pairs') && ~isempty(R.pairs)
            [tf, j] = ismember(sort([a b]), sort([R.pairs.trackA R.pairs.trackB], 2), 'rows');
            if tf, sep = 1000 * R.pairs.rMedian(j); zz = R.pairs.z(j); end
        end
        story = sprintf('moved together but never came within %.0f nm', 1000 * P.rInUm);
        if isfinite(sep), story = sprintf('%s (median separation %.0f nm)', story, sep); end
        E(end+1, :) = {cellName, cond, a, b, 0, "never together", "", NaN, NaN, 0, 0, "", sep, NaN, zz, string(story), ""}; %#ok<AGROW>
    end
end
E = sortrows(E, {'trackA','trackB','stretch'});
end

function v = vars()
v = {'cell','condition','trackA','trackB','stretch','came','ended','start_s','end_s','together_s','frames','dwell', ...
     'separation_nm','same_step','z','story','intensity_at_end'};
end

function [came, ended, atEnd] = labels(Ep, chA, chB)
% spt_pair_kinetics' start and end types, in words. A track ending is its dye bleaching; what the
% intensity check saw there is kept beside it, for reference.
n = height(Ep);
came = repmat("already together", n, 1);
came(string(Ep.startType) == "approach") = "came together";
ended = strings(n, 1); atEnd = strings(n, 1);
et = string(Ep.endType); why = string(Ep.endType);
if ismember('endWhy', Ep.Properties.VariableNames), why = string(Ep.endWhy); end
for r = 1:n
    switch et(r)
        case "separated",  ended(r) = "left";
        case "movie end",  ended(r) = "movie ended";
        case "A ended",    ended(r) = string(chA) + " bleached"; atEnd(r) = seen(extractAfter(why(r), "A "));
        case "B ended",    ended(r) = string(chB) + " bleached"; atEnd(r) = seen(extractAfter(why(r), "B "));
        case "both ended"
            ended(r) = "both bleached";
            wa = extractBetween(why(r), "A ", ","); wb = extractAfter(why(r), "B ");
            if isempty(wa), wa = missing; end
            atEnd(r) = sprintf('%s: %s; %s: %s', chA, seen(wa), chB, seen(wb));
        otherwise,         ended(r) = et(r);
    end
end
end

function w = seen(why)
% what dcSPT's dc_track_ends saw at a track's end, in words
if isempty(why) || ismissing(why), why = "ended"; end
switch string(why)
    case "stepped off",  w = "dropped to background";
    case "still bright", w = "still bright";
    case "faded",        w = "faded";
    case "unclear",      w = "unclear";
    case "movie end",    w = "movie end";
    otherwise,           w = "not checked";
end
end

% =================================================================================================
function S = summarise(E)
% Pooled over every row given: counts, shares, and the observed times together
T = E(E.came ~= "never together", :);
N = E(E.came == "never together", :);
pairsAll = unique(E(:, {'cell','trackA','trackB'}), 'rows');
pairsTog = unique(T(:, {'cell','trackA','trackB'}), 'rows');
n = height(T);
comp = T.dwell == "complete";
O = struct();
O.cells = numel(unique(E.cell)); O.pairs = height(pairsAll); O.pairsTogether = height(pairsTog);
O.stretches = n; O.complete = nnz(comp);
O.medianComplete_s = median(T.together_s(comp)); O.meanComplete_s = mean(T.together_s(comp));
O.timeTogether_s = sum(T.together_s); O.left = nnz(T.ended == "left");
O.leaveRate_per_s = O.left / max(O.timeTogether_s, eps);
if O.timeTogether_s == 0, O.leaveRate_per_s = NaN; end
O.neverTogether = height(N);
S.overall = O;

cameCats = ["came together"; "already together"];
S.came = table(cameCats, arrayfun(@(c) nnz(T.came == c), cameCats), 'VariableNames', {'came','n'});
S.came.pct = 100 * S.came.n / max(n, 1);

ends = endOrder(unique(T.ended));
nE = numel(ends);
[cnt, med, mn, tot] = deal(zeros(nE, 1));
for k = 1:nE
    x = T.together_s(T.ended == ends(k));
    cnt(k) = numel(x); med(k) = median(x); mn(k) = mean(x); tot(k) = sum(x);
end
S.ended = table(ends, cnt, 100 * cnt / max(n, 1), med, mn, tot, ...
    'VariableNames', {'ended','n','pct','median_s','mean_s','total_s'});

X = zeros(numel(cameCats), nE);
for i = 1:numel(cameCats)
    for k = 1:nE, X(i, k) = nnz(T.came == cameCats(i) & T.ended == ends(k)); end
end
S.cross = array2table(X, 'VariableNames', cellstr(ends), 'RowNames', cellstr(cameCats));

cs = unique(E.cell, 'stable');
B = table();
for i = 1:numel(cs)
    e = E(E.cell == cs(i), :); t = e(e.came ~= "never together", :);
    B = [B; table(cs(i), height(unique(e(:, {'trackA','trackB'}), 'rows')), height(t), ...
        nnz(t.came == "came together"), nnz(t.came == "already together"), nnz(t.ended == "left"), ...
        nnz(endsWith(t.ended, "bleached")), nnz(t.ended == "movie ended"), ...
        nnz(e.came == "never together"), sum(t.together_s), ...
        'VariableNames', {'cell','pairs','stretches','came_together','already_together','left','bleached', ...
                          'movie_ended','never_together','time_together_s'})]; %#ok<AGROW>
end
S.byCell = B;

L = {};
L{end+1} = sprintf('%d cell(s), %d pair(s) followed, %d of them together at some point: %d stretch(es) together, %.3g s in all.', ...
    O.cells, O.pairs, O.pairsTogether, n, O.timeTogether_s);
if O.neverTogether > 0
    L{end+1} = sprintf('%d pair(s) moved together but never came closer than the start distance (never together).', O.neverTogether);
end
if n > 0
    L{end+1} = sprintf('How they came together: %d came together (seen apart first), %d were already together when first seen.', ...
        S.came.n(1), S.came.n(2));
    parts = arrayfun(@(k) sprintf('%s %d (%.0f%%)', S.ended.ended(k), S.ended.n(k), S.ended.pct(k)), 1:nE, 'uni', 0);
    L{end+1} = sprintf('How it ended: %s.', strjoin(parts, ', '));
    if O.complete > 0
        L{end+1} = sprintf(['Seen from start to end (came together, then left): %d stretch(es), together for a median ' ...
            '%.3g s (mean %.3g s).'], O.complete, O.medianComplete_s, O.meanComplete_s);
    else
        L{end+1} = 'No stretch was seen from start to end (came together, then left).';
    end
    L{end+1} = sprintf(['Leaving: %d separation(s) in %.3g s together, %.3g per second — the rate at which a pair ' ...
        'comes apart, counting a stretch cut short by bleaching for as long as it was seen.'], ...
        O.left, O.timeTogether_s, O.leaveRate_per_s);
end
S.text = L;
end

function C = compareConditions(E)
% Condition by condition, side by side: a column per condition, a row per number, each "n (share)".
% C.table (for show and export), C.numbers (the same as numbers: one row per condition), C.text
if ~ismember('condition', E.Properties.VariableNames), E.condition = repmat("(no condition)", height(E), 1); end
conds = unique(E.condition, 'stable');
ends = endOrder(unique(E.ended(E.came ~= "never together")));
rowNames = ["cells"; "pairs followed"; "stretches together"; "came together"; "already together"; ...
            "ended: " + ends; "seen whole (came together, then left)"; "whole dwell, median (s)"; ...
            "time together, median (s)"; "leaving per s together"];
V = strings(numel(rowNames), numel(conds));
N = table();
L = {};
for c = 1:numel(conds)
    e = E(E.condition == conds(c), :);
    S = summarise(e); O = S.overall; n = O.stretches;
    pc = @(k) sprintf('%d (%.0f%%)', k, 100 * k / max(n, 1));
    col = [string(O.cells); string(O.pairs); string(n); pc(S.came.n(1)); pc(S.came.n(2))];
    nEnd = zeros(numel(ends), 1);
    for k = 1:numel(ends), nEnd(k) = nnz(e.ended == ends(k) & e.came ~= "never together"); col(end+1) = pc(nEnd(k)); end %#ok<AGROW>
    T = e(e.came ~= "never together", :);
    col = [col; pc(O.complete); num(O.medianComplete_s); num(median(T.together_s)); num(O.leaveRate_per_s)]; %#ok<AGROW>
    V(:, c) = col;
    row = table(conds(c), O.cells, O.pairs, n, S.came.n(1), S.came.n(2), O.complete, O.medianComplete_s, ...
        median(T.together_s), O.left, O.timeTogether_s, O.leaveRate_per_s, ...
        'VariableNames', {'condition','cells','pairs','stretches','came_together','already_together','complete', ...
                          'median_complete_s','median_together_s','left','time_together_s','leave_per_s'});
    for k = 1:numel(ends), row.(matlab.lang.makeValidName("ended_" + ends(k))) = nEnd(k); end
    N = [N; row]; %#ok<AGROW>
    parts = arrayfun(@(k) sprintf('%s %.0f%%', ends(k), 100 * nEnd(k) / max(n, 1)), 1:numel(ends), 'uni', 0);
    whole = 'none seen whole';
    if O.complete > 0, whole = sprintf('seen whole %d (median %.3g s)', O.complete, O.medianComplete_s); end
    L{end+1} = sprintf('%s — %d cell(s), %d stretch(es): came together %.0f%%; ended %s; %s; leaving %.3g per s together.', ...
        conds(c), O.cells, n, 100 * S.came.n(1) / max(n, 1), strjoin(parts, ', '), whole, O.leaveRate_per_s); %#ok<AGROW>
end
C.conditions = conds;
C.table = array2table(V, 'VariableNames', matlab.lang.makeUniqueStrings(matlab.lang.makeValidName(cellstr(conds))), ...
    'RowNames', cellstr(rowNames));
C.labels = conds;
C.rows = rowNames;
C.values = V;
C.numbers = N;
C.text = L;
end

function s = num(x)
% a number for the side-by-side table: — where there is none
if isempty(x) || ~isfinite(x), s = "—"; else, s = string(sprintf('%.3g', x)); end
end

function e = endOrder(e)
% left first, then each colour bleaching, both, then the movie ending
e = reshape(string(e), [], 1);
rank = 9 * ones(size(e));
rank(e == "left") = 1; rank(endsWith(e, "bleached")) = 2; rank(e == "both bleached") = 3; rank(e == "movie ended") = 4;
[~, o] = sortrows([rank, (1:numel(e))']); e = e(o);
end

function y = tern(c, a, b), if c, y = a; else, y = b; end, end

function v = getf(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
