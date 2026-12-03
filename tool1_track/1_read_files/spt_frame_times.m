function [t, info] = spt_frame_times(file, nPages)
%SPT_FRAME_TIMES  When each page of a movie was really taken, from a file - instead of page x one dt.
%
% IN PLAIN WORDS
%   Reads a text file giving the time at which each page of a movie was taken, for movies whose
%   frames are not evenly spaced (dropped frames, stalls).
%
% HOW TO CALL IT
%   [t, info] = spt_frame_times(file, nPages)
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   [t, info] = spt_frame_times('cell1_spt_times.csv', nPages)
%   file = spt_frame_times('find', '/data/cell1_spt.tif')        the sidecar next to a movie, or ''
%
% A camera does not take every frame exactly dt after the last: frames are dropped, a stream stalls,
% an interleaved organelle slot takes a different time from an SPT frame. With one dt for the whole
% movie, a step that really took twice as long is read as a molecule moving twice as fast.
%
% THE FILE. Text (.csv / .txt / .tsv), ONE ROW PER PAGE of the stack, in page order (for an
% interleaved stack: every page, not only this channel's). One column of numbers is enough; with
% several, the one whose header contains 'time', 't_s', 't_ms' or 'dt' is used (else the last).
%   - TIMES: when each page was taken. Any origin: the first page becomes 0.
%   - or INTERVALS: the time from each page to the next, if the header contains 'dt' or 'interval'
%     (then a file with nPages-1 rows is accepted too).
%   - UNITS: seconds, or milliseconds if the header says 'ms' - or, with no header, if the typical
%     interval comes out above 5 (no SPT movie has 5 s frames; milliseconds are assumed, and said).
% NIS-Elements: export the 'Recorded data' table (Time [s] column); Micro-Manager: ElapsedTime-ms
% from the metadata; Fiji: any results table with one row per frame.
%
% It refuses, with the reason, a file whose row count is not the movie's page count, whose times do
% not strictly increase, or that has no numeric column: a wrong clock is worse than none.
%
% SIDECAR. A file named <movie stem>_times.csv (or .txt / .tsv) next to the movie is picked up by
% spt_process_cell without being asked; prm.timesFile / cel.timesFile name any other file.
%
% OUTPUT
%   t    : nPages x 1, seconds from the first page
%   info : .file .column .units .kind ('times' | 'intervals'), .dtMedian .dtMin .dtMax (s),
%          .cv (sd of the intervals / their median), .nLong (intervals over 1.5 x the median:
%          dropped frames, stalls, or slower slots), .text (one line saying all that)
if strcmp(file, 'find')
    [d, stem] = fileparts(nPages); t = '';
    for e = {'.csv', '.txt', '.tsv'}
        c = fullfile(d, [stem '_times' e{1}]);
        if isfile(c), t = c; return; end
    end
    return
end
if ~isfile(file), error('spt_frame_times:missing', 'Frame-times file not found: %s', file); end
opts = detectImportOptions(file, 'FileType', 'text');
T = readtable(file, opts);
isNum = varfun(@(v) isnumeric(v) && any(isfinite(double(v))), T, 'OutputFormat', 'uniform');
if ~any(isNum), error('spt_frame_times:noNumbers', '%s: no numeric column to read times from.', file); end
names = T.Properties.VariableNames;
desc = T.Properties.VariableDescriptions; if isempty(desc), desc = names; end   % the header as written
lab = lower(strcat(names, {' '}, desc));
cand = find(isNum);
hit = cand(contains(lab(cand), {'time', 't_s', 't_ms', 'dt', 'interval', 'elapsed'}));
if isempty(hit), col = cand(end); else, col = hit(end); end
v = double(T.(names{col})); v = v(:);
if any(~isfinite(v)), error('spt_frame_times:nan', '%s: column %s has %d rows that are not numbers.', file, names{col}, nnz(~isfinite(v))); end
isDt = contains(lab{col}, {'dt', 'interval'}) && ~contains(lab{col}, 'time');
ms = contains(lab{col}, 'ms') || contains(lab{col}, 'millisec');
if isDt
    if numel(v) == nPages - 1, v = [v; v(end)]; end
    if numel(v) ~= nPages
        error('spt_frame_times:count', '%s: %d intervals for a movie of %d pages (need one per page, or one fewer).', file, numel(v), nPages);
    end
    if any(v <= 0), error('spt_frame_times:order', '%s: %d intervals are zero or negative.', file, nnz(v <= 0)); end
    t = [0; cumsum(v(1:end-1))];
else
    if numel(v) ~= nPages
        error('spt_frame_times:count', ['%s: %d times for a movie of %d pages. The file needs one row per PAGE of the ' ...
            'stack (for an interleaved stack, every page).'], file, numel(v), nPages);
    end
    if any(diff(v) <= 0)
        k = find(diff(v) <= 0, 1);
        error('spt_frame_times:order', '%s: times do not increase at row %d (%.6g then %.6g).', file, k + 1, v(k), v(k + 1));
    end
    t = v - v(1);
end
units = 's';
if ms, t = t / 1000; units = 'ms (header)';
elseif nPages > 1 && median(diff(t)) > 5, t = t / 1000; units = 'ms (assumed: intervals above 5)';
end
d = diff(t); if isempty(d), d = NaN; end
kind = 'times'; if isDt, kind = 'intervals'; end
info = struct('file', file, 'column', names{col}, 'units', units, 'kind', kind, 'dtMedian', median(d), ...
    'dtMin', min(d), 'dtMax', max(d), 'cv', std(d) / median(d), 'nLong', nnz(d > 1.5 * median(d)));
info.text = sprintf(['frame times from %s (column %s, %s, %s): median interval %.4g ms, range %.4g-%.4g ms, ' ...
    '%d of %d intervals over 1.5x the median'], file, names{col}, kind, units, 1000 * info.dtMedian, ...
    1000 * info.dtMin, 1000 * info.dtMax, info.nLong, numel(d));
end
