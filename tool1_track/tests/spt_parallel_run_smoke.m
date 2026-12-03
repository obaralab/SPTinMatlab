function spt_parallel_run_smoke()
%SPT_PARALLEL_RUN_SMOKE  "Run all ticked" runs several cells at once on parallel workers, logs every
%cell, writes every file, and gives the same result as running a cell on its own.
%
% WHAT IS ASSERTED, on a temporary project of three simulated cells:
%   1. THE BATCH RAN IN PARALLEL: the log says how many workers, and has a line for every cell.
%   2. EVERY FILE: spots, tracks and settings for each cell, and one row per cell in the project's
%      detection_summary.csv (written by the app, one cell at a time, never by two workers at once).
%   3. THE SAME ANSWER: cell 1 run again on its own ("Run this cell", no workers) writes a spots file
%      identical to the one its worker wrote.
% Skips when the Parallel Computing Toolbox is not installed. A pool it had to start is closed again.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path
if isempty(ver('parallel')) || ~license('test', 'Distrib_Computing_Toolbox')
    fprintf('SKIP %s — Parallel Computing Toolbox not installed\n', mfilename); return
end
hadPool = ~isempty(gcp('nocreate'));
poolGuard = onCleanup(@() closePool(hadPool));

proj = fullfile(tempdir, sprintf('spt_par_%d', feature('getpid')));
if isfolder(proj), rmdir(proj, 's'); end
for d = {'spt', 'er_seg', 'mito_seg', 'tracks'}, mkdir(fullfile(proj, d{1})); end
cleanup = onCleanup(@() rmdir(proj, 's'));
names = {'cellA', 'cellB', 'cellC'};
for c = 1:3
    [stk, ~, info] = spt_simulate(struct('er', true, 'nPages', 80, 'density', 0.4, 'seed', 10 + c));
    f = fullfile(proj, 'spt', [names{c} '_spt.tif']);
    for p = 1:size(stk, 3), imwrite(stk(:, :, p), f, 'WriteMode', tern_(p == 1, 'overwrite', 'append')); end
    imwrite(uint8(255 * info.erMask), fullfile(proj, 'er_seg', [names{c} '_er.tiff']));
end

f = spt_app(); figGuard = onCleanup(@() delete(f)); drawnow;
bs = findobj(f, 'Type', 'uibutton');
btn = @(t) bs(arrayfun(@(b) contains(string(b.Text), t), bs));
ef = findobj(f, 'Type', 'uieditfield');
setFieldIn(ef, 'tracks/ written here', proj);
setFieldIn(ef, 'dataset folder', proj);
setFieldIn(ef, 'single-particle .tif', fullfile(proj, 'spt'));
setFieldIn(ef, 'ilastik ER masks', fullfile(proj, 'er_seg'));
setFieldIn(ef, 'ilastik mito masks', fullfile(proj, 'mito_seg'));
b = btn('Scan'); b = b(strcmp(string({b.Text}), 'Scan')); cb = b(1).ButtonPushedFcn; cb(b(1), struct()); drawnow;
ta = findobj(f, 'Type', 'uitextarea'); n0 = numel(ta(1).Value);

%% (1) the batch, in parallel ----------------------------------------------------------------------
bAll = btn('Run all ticked'); cb = bAll(1).ButtonPushedFcn; tic; cb(bAll(1), struct()); tPar = toc; drawnow;
L = string(ta(1).Value(:)'); added = L(n0+1:end); joined = strjoin(added, newline);
assert(any(contains(added, 'parallel workers')), 'the batch did not run on parallel workers:\n%s', joined);
for c = 1:3
    assert(any(contains(added, names{c}) & contains(added, 'tracks')), 'no log line for %s:\n%s', names{c}, joined);
end
assert(~any(contains(added, 'ERROR')), 'a cell failed:\n%s', joined);
fprintf('(1) 3 cells on parallel workers in %.0f s (pool start included)\n', tPar);

%% (2) every file ---------------------------------------------------------------------------------
for c = 1:3
    for sfx = {'_spt_spots.csv', '_spt_tracks.xml', '_spt_settings.txt'}
        assert(isfile(fullfile(proj, 'tracks', [names{c} sfx{1}])), 'missing %s%s', names{c}, sfx{1});
    end
end
S = readtable(fullfile(proj, 'tracks', 'detection_summary.csv'), 'Delimiter', ',');
assert(height(S) == 3, 'detection_summary.csv should have one row per cell, has %d', height(S));
fprintf('(2) spots, tracks and settings for all 3 cells; 3 rows in detection_summary.csv\n');

%% (3) the same answer as running one cell on its own -----------------------------------------
sp = fullfile(proj, 'tracks', 'cellA_spt_spots.csv'); par = fileread(sp);
n1 = numel(ta(1).Value);                              % the Detect tab's cell is the first: cellA
bRun = btn('Run this cell'); cb = bRun(1).ButtonPushedFcn; cb(bRun(1), struct()); drawnow;
L1 = string(ta(1).Value(:)'); a1 = L1(n1+1:end);
assert(any(contains(a1, 'cellA') & contains(a1, 'tracks')) && ~any(contains(a1, 'parallel workers')), ...
    'Run this cell should run cellA on its own:\n%s', strjoin(a1, newline));
one = fileread(sp);
assert(strcmp(par, one), 'cellA''s spots file from its worker differs from running it on its own');
fprintf('(3) cellA on its own writes the same spots file as its worker did\n');
fprintf('\nPARALLEL RUN SMOKE PASSED.\n');
end

function closePool(hadPool)
if ~hadPool, delete(gcp('nocreate')); end
end

function setFieldIn(ef, pat, val)
for k = 1:numel(ef)
    if contains(lower(string(ef(k).Placeholder)), lower(pat)) || contains(lower(string(ef(k).Tooltip)), lower(pat))
        ef(k).Value = val; c = ef(k).ValueChangedFcn;
        if ~isempty(c), c(ef(k), struct('Value', val)); end
        return
    end
end
error('no field matching "%s"', pat);
end

function v = tern_(c, a, b), if c, v = a; else, v = b; end, end
