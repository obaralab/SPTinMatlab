function [res, err] = spt_par_call(fn, nOut, a)
%SPT_PAR_CALL  Run fn(a{:}) and hand back its outputs, or the error message instead of throwing.
%
% The worker-side half of spt_par_map. It never throws, so one failed cell is reported as that cell's
% failure rather than ending the whole run, and the message says which function failed and where.
res = []; err = '';
try
    if nOut == 0
        fn(a{:});
    elseif nOut == 1
        res = fn(a{:});
    else
        res = cell(1, nOut);
        [res{:}] = fn(a{:});
    end
catch ME
    where = '';
    if ~isempty(ME.stack), where = sprintf(' (%s, line %d)', ME.stack(1).name, ME.stack(1).line); end
    err = [ME.message where];
end
end
