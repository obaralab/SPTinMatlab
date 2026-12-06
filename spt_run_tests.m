function results = spt_run_tests(which)
%SPT_RUN_TESTS  Run the toolkit's tests and say which pass. Use it after changing any code.
%
% IN PLAIN WORDS
%   Every file whose name ends in _smoke.m is a test, except in hidden folders such as .git and
%   .claude. A test builds a small example (usually simulated, so the right answer is known), runs
%   some of the code on it, and stops with an error if the result is wrong. This runs them and
%   prints one line per test:
%     PASS   the test ran and every check held
%     SKIP   the test needs a real dataset that is not on this computer, so it did nothing
%     FAIL   something is wrong; the message says what
%
% HOW TO CALL IT
%   spt_run_tests              every test of every tool (about 6 minutes)
%   spt_run_tests('tool1')     only Tool 1's tests (about 2 minutes)
%   spt_run_tests('dcspt')     only the dcSPT tool's tests (tool3_dcspt)
%   spt_run_tests('geo')       only tests whose name contains 'geo'
%   R = spt_run_tests(...)     also return a table of the results
%
% EXAMPLE
%   addpath('/path/to/SPTinMatlab'); spt_setup
%   spt_run_tests('tool1')
if nargin < 1, which = ''; end
root = fileparts(mfilename('fullpath'));
% Each test starts with NONE of the toolkit on the path, so a test that forgets to set up its own
% path fails here instead of passing only because an earlier test happened to set it up.
saved = path;                                          % put back exactly as it was at the end
restorePath = onCleanup(@() path(saved));
folders = strsplit(saved, pathsep);
bare = strjoin(folders(~startsWith(folders, root)), pathsep);   % the path without the toolkit
ff = dir(fullfile(root, '**', '*_smoke.m'));
% Not in a hidden folder under the toolkit: .git, and .claude, where Claude Code keeps worktrees,
% whole copies of the toolkit whose tests would otherwise run again (and test this copy's code).
rel = cellfun(@(f) f(numel(root) + 1:end), {ff.folder}, 'UniformOutput', false);
ff = ff(~cellfun(@(r) any(startsWith(strsplit(r, filesep), '.')), rel));
switch lower(char(which))
    case '',      keep = true(size(ff));
    case 'tool1', keep = contains({ff.folder}, 'tool1_track');
    case 'tool2', keep = contains({ff.folder}, 'tool2_analyze');
    case 'tool3', keep = contains({ff.folder}, 'tool3_contactsites');
    case 'dcspt', keep = contains({ff.folder}, 'tool3_dcspt');
    otherwise,    keep = contains({ff.name}, which);
end
ff = ff(keep);
n = numel(ff); name = strings(n, 1); secs = zeros(n, 1); result = strings(n, 1); message = strings(n, 1);
fprintf('Running %d tests...\n', n);
for i = 1:n
    name(i) = erase(ff(i).name, '.m');
    t0 = tic;
    path(bare); addpath(ff(i).folder);                     % only the test itself is reachable
    try
        out = evalc(char(name(i)));                       % run the test, keep what it prints
        if contains(out, 'SKIP'), result(i) = "SKIP"; else, result(i) = "PASS"; end
    catch err
        result(i) = "FAIL"; message(i) = string(strtok(err.message, newline));
    end
    secs(i) = toc(t0);
    fprintf('  %-4s %-40s %5.0f s  %s\n', result(i), name(i), secs(i), message(i));
    close all force                                        % tests may leave figures or app windows
    delete(findall(groot, 'Type', 'figure'));
end
fprintf('%d passed, %d skipped, %d failed\n', nnz(result == "PASS"), nnz(result == "SKIP"), nnz(result == "FAIL"));
if nargout > 0, results = table(name, result, secs, message); end
end
