function spt_two_colour_smoke()
%SPT_TWO_COLOUR_SMOKE  The two-colour mislink check counts what it says, and each colour finds its file.
%
% spt_two_colour_check pools two colours of ONE protein, tracks the pool, and estimates the mislinks
% from the links that jump colour (a molecule keeps its dye for life): mislinks ~ jumps / f, with
% f = 2 n1 n2 / (n1 + n2)^2 the share of mislinks that cross colours.
%   (A) THE ESTIMATE IS THE TRUTH. On a simulated ER movie with every molecule given one colour at
%       random, the estimate is within 20% of the true number of mislinks, for the motion linker and
%       for LAP (measured 2026-11-25: 0.98-1.07 at equal shares; up to 1.21 at 70/30, never low).
%   (B) REGISTRATION. Colour 2 drawn 1.3 px right and 0.7 px up is found to within 0.15 px and
%       corrected before pooling.
%   (C) spt_colour_path finds a colour's own stack by swapping the colour token in the folder and file
%       names, keeping their case, and never inside a longer token (ch1 is not in ch10).
% Synthetic data only. About half a minute.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path
px = 0.102; dt = 0.01;

%% (A) + (B) --------------------------------------------------------------------------------------------
so = struct('er', true, 'nPages', 300, 'cycle', [300 0], 'density', 0.75, 'D', [0.02 0.2 0.8], 'pD', [0.4 0.4 0.2], ...
            'pxUm', px, 'dtS', dt, 'pBleach', 0.005, 'seed', 5, 'H', 128, 'W', 128);
[~, truth, si] = spt_simulate(so);
rng(11);
ids = unique(truth.id); col = 1 + (rand(numel(ids), 1) > 0.5);    % each molecule ONE colour, for life
[~, w] = ismember(truth.id, ids); c = col(w);
keep = rand(height(truth), 1) < 0.8;                              % 20% of spots missed
P = [truth.x + 0.025 / px * randn(height(truth), 1), truth.y + 0.025 / px * randn(height(truth), 1)];
shiftTrue = [1.3 -0.7];
T = numel(si.blank); A = repmat({zeros(0, 3)}, 1, T); B = A;
for p = unique(truth.page(keep))'
    r = keep & truth.page == p; ra = r & c == 1; rb = r & c == 2;
    A{p} = [P(ra, :), 30 * ones(nnz(ra), 1)];
    B{p} = [P(rb, :) - shiftTrue, 30 * ones(nnz(rb), 1)];        % colour 2's image is off by shiftTrue
end
st = struct('name', {'motion Balanced gap 2', 'LAP 0.8 gap 2'}, 'linker', {'motion', 'lap'}, 'pKeep', {0.9999, []}, ...
            'maxGap', {2, 2}, 'linkUm', {0.8, 0.8}, 'gapUm', {[], 1.4});
S = spt_two_colour_check(A, B, px, dt, struct('settings', st, 'keepTracks', true, 'quiet', true));
assert(max(abs(S.shiftPx - shiftTrue)) < 0.15, 'shift found [%.2f %.2f], drawn [%.2f %.2f]', S.shiftPx, shiftTrue);
fprintf('(B) registration: colour 2 drawn off by [%.2f %.2f] px, found [%.2f %.2f] (match score %.0f)\n', shiftTrue, S.shiftPx, S.shiftScore);
for s = 1:numel(st)
    sc = spt_track_score(S.tracks{s}, px, S.pooled, truth);
    row = S.table(S.table.name == string(st(s).name), :);
    est = row.mislinkPct / 100 * row.links;
    ratio = est / max(sc.wrongLinks, 1);
    assert(sc.wrongLinks > 50 && ratio > 0.8 && ratio < 1.2, '%s: estimated %.0f mislinks, truth %d', st(s).name, est, sc.wrongLinks);
    fprintf('(A) %-22s true mislinks %5d, estimated %5.0f (x%.2f) from %d colour jumps\n', st(s).name, sc.wrongLinks, est, ratio, row.colourJumps);
end
assert(abs(S.f - 0.5) < 0.02, 'equal shares should give f = 0.5, got %.3f', S.f);
assert(isstruct(S.best) && any(S.table.name == string(S.best.name)), 'no suggested setting');
% YOUR setting and its neighbours, on a window from the middle of the movie
yours = struct('linker','motion','pKeep',0.9999,'maxGap',4,'continuity',false,'linkUm',0.5,'gapUm',1.4);
S2 = spt_two_colour_check(A, B, px, dt, struct('around', yours, 'firstFrame', 'middle', 'maxFrames', 100, 'quiet', true));
assert(S2.firstFrame == 101 && S2.nFrames == 100, 'the middle 100 of 300 frames are 101-200, got %d-%d', S2.firstFrame, S2.firstFrame + S2.nFrames - 1);
nm = string(S2.table.name);
assert(height(S2.table) == 9 && any(nm == "yours: motion, Balanced, gap 4, link 0.5 um"), 'expected your setting and 8 neighbours, got %d rows', height(S2.table));
assert(any(nm == "motion, Strict, gap 4, link 0.5 um") && any(nm == "motion, Balanced, gap 2, link 0.5 um") && ...
       any(nm == "motion, Balanced, gap 4, link 0.5 um, continuity") && any(nm == "LAP, link 0.5 um, gap 4"), ...
       'the neighbours should each change one thing: %s', strjoin(nm, '; '));
fprintf('(A2) around your setting: %d settings on frames %d-%d, each one change from yours\n', height(S2.table), S2.firstFrame, S2.firstFrame + S2.nFrames - 1);

%% (C) the colour's own stack ----------------------------------------------------------------------------
root = fullfile(tempdir, sprintf('spt_2c_%d', feature('getpid')));
if isfolder(root), rmdir(root, 's'); end
mkdir(fullfile(root, 'Ch1')); mkdir(fullfile(root, 'Ch2')); cleanup = onCleanup(@() rmdir(root, 's'));
f1 = fullfile(root, 'Ch1', 'cellA-001_ch1.tif'); f2 = fullfile(root, 'Ch2', 'cellA-001_ch2.tif');
imwrite(uint16(zeros(8)), f1); imwrite(uint16(zeros(8)), f2);
C = [struct('key','ch1','label','ch1','stride',1,'offset',0,'dt_s',NaN,'file','ch1'), ...
     struct('key','ch2','label','ch2','stride',1,'offset',0,'dt_s',NaN,'file','ch2')];
[p2, ok2] = spt_colour_path(f1, C, 2);
assert(strcmp(p2, f2) && ok2, 'colour 2 of %s should be %s, got %s', f1, f2, p2);
assert(strcmp(spt_colour_path(f2, C, 1), f1), 'colour 1 of the ch2 file should be the ch1 file');
assert(strcmp(spt_colour_path(f1, C, 1), f1), 'a colour''s own file maps to itself');
q = spt_colour_path('/x/patch10/cell_ch10.tif', C, 2);
assert(strcmp(q, '/x/patch10/cell_ch10.tif'), 'ch1 must not match inside ch10 or patch1: got %s', q);
C1 = C; C1(1).file = ''; C1(2).file = '';
assert(strcmp(spt_colour_path(f1, C1, 2), f1), 'a colour with no file lives in the cell''s own stack');
fprintf('(C) colour paths: %s -> %s (case kept; ch10 left alone; interleaved colours keep the cell''s stack)\n', ...
    'Ch1/cellA-001_ch1.tif', 'Ch2/cellA-001_ch2.tif');

%% (D) mask pages per SPT frame, when the organelles were imaged less often ------------------------------
assert(spt_seg_every(4200, 200) == 21, 'a whole ratio');
assert(spt_seg_every(4198, 200) == 21, '19 SPT + ER + mito cycles, the movie 2 frames short of its last one');
assert(spt_seg_every(100, 3) == 1, 'with 3 pages, 34 to 49 frames per page all fit: none should be assumed');
assert(spt_seg_every(500, 500) == 1 && spt_seg_every(50, 1) == 50, 'one page per frame; one page for all');
fprintf('(D) mask stride: 4198 frames over 200 pages = 21; 100 over 3 = 1 (ambiguous)\n');
fprintf('\nSPT-TWO-COLOUR SMOKE PASSED.\n');
end
