function spt_pair_events_smoke()
%SPT_PAIR_EVENTS_SMOKE  Each pair's story — how it came together, how long it stayed, how it ended —
%on six pairs whose story is known, and the same pooled over two cells.
%
% WHAT IS ASSERTED:
%   1. EACH PAIR IS TOLD RIGHT: came together then left; already together, then colour 2 bleached;
%      came together, then colour 1's track ended — a bleach, whatever the intensity check saw; never within "together"; together until the
%      movie ended; both bleached at once. Start and end times, time together, and whether that time
%      is the whole dwell ("complete") or a lower bound ("at least").
%   2. WITHOUT THE INTENSITY CHECK a track ending is still a bleach, marked "not checked".
%   3. POOLED over two cells: counts, shares, the median complete dwell, the rate of leaving, a row
%      per cell, and the summary in sentences.
%   4. CONDITION BY CONDITION: each pooled over its own cells, side by side.
%
% Ported from dcSPT's tests/spt_pair_events_smoke (same fixtures, same thresholds).
% Synthetic; writes nothing.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder
spt_setup();
dt = 0.01; nT = 80;
[D, ends, pairs] = scenario(nT);
K = spt_pair_kinetics(D, struct('dt',dt, 'rInUm',0.15, 'rOutUm',0.30, 'gapTp',1, 'minTp',2, ...
    'pairs',pairs, 'shiftS',[], 'ends',ends));
E = spt_pair_events(K, struct('cell','cellA', 'condition','WT', 'pairs',pairs));
disp(E(:, {'trackA','trackB','came','ended','start_s','end_s','together_s','dwell'}))

%% (1) each pair's story ---------------------------------------------------------------------------------------
want = {1, "came together",    "left",                0.20, 0.50, 0.31, "complete"
        2, "already together", "c2 bleached",         0.01, 0.40, 0.40, "at least"
        3, "came together",    "c1 bleached",         0.10, 0.30, 0.21, "at least"
        4, "never together",   "",                    NaN,  NaN,  0,    ""
        5, "already together", "movie ended",         0.01, 0.80, 0.80, "at least"
        6, "already together", "both bleached",       0.01, 0.60, 0.60, "at least"};
assert(height(E) == 6, '(1) one row per pair here: %d', height(E));
for r = 1:size(want, 1)
    e = E(E.trackA == want{r,1}, :);
    assert(height(e) == 1 && e.came == want{r,2} && e.ended == want{r,3} && e.dwell == want{r,7}, ...
        '(1) pair %d: %s / %s / %s, got %s / %s / %s', want{r,1}, want{r,2}, want{r,3}, want{r,7}, e.came, e.ended, e.dwell);
    if isfinite(want{r,4})
        assert(abs(e.start_s - want{r,4}) < 1e-9 && abs(e.end_s - want{r,5}) < 1e-9 && abs(e.together_s - want{r,6}) < 1e-9, ...
            '(1) pair %d: %.2f–%.2f s, %.2f s together; got %.2f–%.2f, %.2f', want{r,1}, want{r,4:6}, e.start_s, e.end_s, e.together_s);
    end
end
assert(E.intensity_at_end(E.trackA == 3) == "still bright" && E.intensity_at_end(E.trackA == 2) == "dropped to background" && ...
    E.intensity_at_end(E.trackA == 1) == "", '(1) a track ending is "bleached"; what the intensity check saw is kept beside it');
e4 = E(E.trackA == 4, :);
assert(e4.stretch == 0 && abs(e4.together_s) == 0 && contains(e4.story, 'never came within 150 nm'), '(1) the pair never together says so');
e1 = E(E.trackA == 1, :);
assert(e1.story == "came together at 0.20 s, together 0.31 s, then left at 0.50 s", '(1) and each in a sentence: %s', e1.story);
fprintf('(1) six pairs told: %s\n', strjoin(E.came + " → " + E.ended, ' | '));

%% (2) without the intensity check ----------------------------------------------------------------------------
K0 = spt_pair_kinetics(D, struct('dt',dt, 'rInUm',0.15, 'rOutUm',0.30, 'pairs',pairs, 'shiftS',[]));
E0 = spt_pair_events(K0, struct('pairs', pairs));
assert(E0.ended(E0.trackA == 2) == "c2 bleached" && E0.ended(E0.trackA == 3) == "c1 bleached" && ...
    E0.ended(E0.trackA == 6) == "both bleached" && all(E0.intensity_at_end(E0.trackA == 2 | E0.trackA == 3) == "not checked"), ...
    '(2) without an ends table (dcSPT''s dc_track_ends) a track ending is still a bleach, marked as not checked');
[came, ended] = spt_pair_events('label', K.episodes(K.episodes.trackA == 1, :), 'c1', 'c2');
assert(came == "came together" && ended == "left", '(2) the words for spt_pair_kinetics rows');
fprintf('(2) without the intensity check: %s\n', strjoin(unique(E0.ended(E0.ended ~= ""))', ', '));

%% (3) pooled over two cells ---------------------------------------------------------------------------------
E2 = E; E2.cell(:) = "cellB";
S = spt_pair_events('summary', [E; E2]);
O = S.overall;
assert(O.cells == 2 && O.pairs == 12 && O.pairsTogether == 10 && O.stretches == 10 && O.neverTogether == 2, ...
    '(3) two cells: 12 pairs, 10 together, 10 stretches');
assert(O.complete == 2 && abs(O.medianComplete_s - 0.31) < 1e-9 && O.left == 2 && ...
    abs(O.leaveRate_per_s - 2 / (2 * (0.31 + 0.40 + 0.21 + 0.80 + 0.60))) < 1e-9, '(3) the complete dwell and the rate of leaving');
assert(isequal(S.came.n', [4 6]) && isequal(S.ended.ended', ["left","c1 bleached","c2 bleached","both bleached","movie ended"]) && ...
    isequal(S.ended.n', [2 2 2 2 2]), '(3) how they came together, and the five ways it ended');
assert(S.cross{'came together', 'left'} == 2 && S.cross{'already together', 'movie ended'} == 2, '(3) came x ended');
assert(height(S.byCell) == 2 && all(S.byCell.stretches == 5) && all(S.byCell.never_together == 1) && ...
    all(S.byCell.bleached == 3) && all(S.byCell.movie_ended == 1), '(3) a row per cell');
assert(any(contains(S.text, 'median 0.31 s')) && any(contains(S.text, 'came together (seen apart first)')), '(3) and in words');
fprintf('(3) pooled: %s\n', strjoin(S.text, ' '));

%% (4) condition by condition ------------------------------------------------------------------------------
E3 = E; E3.cell(:) = "cellC"; E3.condition(:) = "KO"; E3 = E3(E3.ended ~= "left", :);   % KO: nothing leaves
C = spt_pair_events('compare', [E; E2; E3]);
assert(isequal(C.conditions', ["WT","KO"]) && all(E2.condition == "WT"), '(4) a column per condition, in the order they come');
assert(C.numbers.cells(1) == 2 && C.numbers.cells(2) == 1 && C.numbers.stretches(1) == 10 && C.numbers.stretches(2) == 4 && ...
    C.numbers.left(2) == 0 && C.numbers.ended_left(1) == 2, '(4) each condition pooled over its own cells');
assert(C.table{'ended: left', 'WT'} == "2 (20%)" && C.table{'ended: left', 'KO'} == "0 (0%)" && ...
    C.table{'cells', 'KO'} == "1", '(4) side by side as "n (share)"');
assert(numel(C.text) == 2 && startsWith(C.text{2}, 'KO — 1 cell(s), 4 stretch(es)'), '(4) and a sentence each: %s', C.text{2});
fprintf('(4) by condition: %s | %s\n', C.text{:});

fprintf('\nSPT-PAIR-EVENTS SMOKE PASSED.\n');
end

% =================================================================================================
function [D, ends, pairs] = scenario(nT)
% six pairs, 10 um apart from each other; colour-1 track k (1-6) and colour-2 track 100 + k
%   1  colour 2 1 um away, then on colour 1 from 20 to 50, then away again                  -> left
%   2  together from the start; colour 2's track ends at 40, its spot stepping off          -> bleached
%   3  colour 2 away until 9, together from 10; colour 1's track ends at 30, still bright   -> lost
%   4  400 nm apart throughout                                                              -> never
%   5  together throughout                                                                  -> movie end
%   6  together from the start; both tracks end at 60, both stepping off                   -> both bleached
rng(4); sd = 0.004;
rows = zeros(0, 5);
add = @(id, ch, tps, xy) [id*ones(numel(tps),1), ch*ones(numel(tps),1), tps(:), xy + sd*randn(numel(tps),2)];
tp = (1:nT)';
for k = 1:6
    c = [10*(k-1) 0];
    switch k
        case 1
            rows = [rows; add(k,1,tp, repmat(c,nT,1))];
            b = repmat(c + [1 0], nT, 1); b(20:50,:) = repmat(c + [0.05 0], 31, 1);
            rows = [rows; add(100+k,2,tp,b)];
        case 2
            rows = [rows; add(k,1,tp, repmat(c,nT,1)); add(100+k,2,(1:40)', repmat(c + [0.05 0],40,1))];
        case 3
            rows = [rows; add(k,1,(1:30)', repmat(c,30,1))];
            b = repmat(c + [1 0], nT, 1); b(10:end,:) = repmat(c + [0.05 0], nT-9, 1);
            rows = [rows; add(100+k,2,tp,b)];
        case 4
            rows = [rows; add(k,1,tp, repmat(c,nT,1)); add(100+k,2,tp, repmat(c + [0.4 0],nT,1))];
        case 5
            rows = [rows; add(k,1,tp, repmat(c,nT,1)); add(100+k,2,tp, repmat(c + [0.05 0],nT,1))];
        case 6
            rows = [rows; add(k,1,(1:60)', repmat(c,60,1)); add(100+k,2,(1:60)', repmat(c + [0.05 0],60,1))];
    end
end
D = struct('spots', table(rows(:,1), categorical(rows(:,2), [1 2], {'c1','c2'}), rows(:,3), rows(:,4), rows(:,5), ...
    'VariableNames', {'trackId','ch','tp','x','y'}));
ids = unique(rows(:,1));
cls = repmat({'movie end'}, numel(ids), 1);
cls(ismember(ids, [102 6 106])) = {'stepped off'};
cls(ids == 3) = {'still bright'};
ends = table(ids, categorical(cls), 'VariableNames', {'trackId','endClass'});
pairs = [(1:6)' (101:106)'];
end
