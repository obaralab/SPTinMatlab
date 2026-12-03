function out = spt_run_cell(cel, prm, tracksDir, q, k)
%SPT_RUN_CELL  Run one cell from start to finish and save its files; built to run on a parallel worker.
%
% IN PLAIN WORDS
%   Does for one cell what the Track app does for each ticked cell: spt_process_cell (detect and
%   link), then spt_write_outputs (<cell>_spots.csv, <cell>_tracks.xml) and spt_write_settings
%   (<cell>_settings.txt). The Track app's "Run all ticked" hands each cell to this on its own
%   worker when the Parallel Computing Toolbox is installed, so several cells run at once.
%   It never throws: a failure comes back as out.ok = false with the message, so one bad cell
%   cannot stop the others. Warnings are collected in out.warnings, because a worker's command
%   window is not one anybody sees. It returns a SMALL result (out.R, without the per-spot columns),
%   because sending every spot back from the worker would cost time for nothing.
%
% HOW TO CALL IT
%   out = spt_run_cell(cel, prm, tracksDir)
%   out = spt_run_cell(cel, prm, tracksDir, q, k)    progress goes to DataQueue q as struct(k, frac, msg)
%
% EXAMPLE
%   F = parfeval(@spt_run_cell, 1, cel, prm, fullfile(projectDir, 'tracks'));
%   out = fetchOutputs(F);
%   if out.ok, fprintf('%s: %d tracks in %.0f s\n', out.R.base, out.R.nTracks, out.seconds); end
if nargin < 4, q = []; end
if nargin < 5, k = 1; end
t0 = tic;
out = struct('ok', false, 'k', k, 'message', '', 'warnings', {{}}, 'seconds', NaN, 'R', []);
if isfield(prm, 'progressFcn'), prm = rmfield(prm, 'progressFcn'); end
if ~isempty(q), prm.progressFcn = @(frac, msg) send(q, struct('k', k, 'frac', frac, 'msg', msg)); end
R = [];
try
    txt = evalc('R = spt_process_cell(cel, prm); spt_write_outputs(R, tracksDir); spt_write_settings(tracksDir, R.base, cel, prm, R);');
    out.warnings = warningsIn_(txt);
    out.ok = true;
catch ME
    out.message = ME.message;
end
out.seconds = toc(t0);
if ~isempty(R), out.R = slim_(R); end
end

function w = warningsIn_(txt)
% The "Warning: ..." lines of what the run printed.
L = strsplit(txt, newline);
w = strtrim(L(startsWith(strtrim(L), 'Warning:')));
w = regexprep(w, '^Warning:\s*', '');
end

function R = slim_(R)
% Everything the app logs and summarises, without the per-spot columns (spot and track ids stay,
% for the counts) and without the per-track link margins.
N = numel(R.spotId);
f = fieldnames(R);
for i = 1:numel(f)
    v = R.(f{i});
    if ismember(f{i}, {'spotId', 'trackId'}), continue; end
    if strcmp(f{i}, 'xmlTracks') || ((isnumeric(v) || islogical(v)) && numel(v) == N && N > 1)
        R = rmfield(R, f{i});
    end
end
if isfield(R, 'linkerInfo') && isstruct(R.linkerInfo) && isfield(R.linkerInfo, 'margin')
    R.linkerInfo = rmfield(R.linkerInfo, 'margin');
end
end
