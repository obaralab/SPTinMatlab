function [out, info] = spt_par_map(fn, args, opts)
%SPT_PAR_MAP  Run one function once per item (per cell), on parallel workers when that is possible.
%
% IN PLAIN WORDS
%   out{k} = fn(args{k}{:}) for every k. With the Parallel Computing Toolbox, the items run at the
%   same time on a pool of worker processes, as many at once as the machine can hold. Without it, or
%   if the workers cannot start, they run one after another, exactly as before. The answers are the
%   same either way, in the same order. Tools 2-4 use it for the steps that loop over cells (Tool 3's
%   build, Tool 2's batch filter, Tool 4's per-cell maps), the way Tool 1 runs its cells.
%
% HOW TO CALL IT
%   out = spt_par_map(@fn, args)                 args = {{a1, b1}, {a2, b2}, ...}, one cell per item
%   [out, info] = spt_par_map(@fn, args, opts)
%
% EXAMPLE
%   args = cellfun(@(f) {f}, {'a.tif', 'b.tif'}, 'uni', 0);
%   out = spt_par_map(@imfinfo, args, struct('progress', @(d, n, k) fprintf('%d/%d\n', d, n)));
%
% -------------------------------------------------------------------------------------------------
% DETAILS
% -------------------------------------------------------------------------------------------------
% fn must be a plain function (a file on the path), NOT a nested function or a handle that captures
% an app's workspace: a worker would receive a copy of everything that handle can reach, figures
% included.
%
% opts (all optional):
%   .nOut      outputs of fn to keep (default 1); out{k} is then a 1 x nOut cell when nOut > 1
%   .progress  @(nDone, n, k) called on THIS MATLAB after item k finishes (in finishing order). The
%              app stays responsive meanwhile: the wait polls, and drawnow runs between polls. Give
%              it a 4th input, @(nDone, n, k, res), to receive out{k} too.
%   .cancel    @() true to stop: checked between items; queued items are cancelled, finished ones
%              kept, and info.cancelled is set
%   .status    @(msg) for "Starting 6 parallel workers…" and the like
%   .parallel  'auto' (default) | true | false. 'auto' and true use workers when the toolbox is
%              there and there are at least .minItems items. setpref('SPTinMatlab','parallel',false)
%              turns workers off everywhere; Tool 1 has its own switch.
%   .minItems  fewest items worth workers for (default 2)
%   .gbPerWorker  memory one item takes in a worker, GB (default 3): caps the pool size
%   .onError   'collect' (default): a failed item gives out{k} = [] and its message in
%              info.errors{k}, and the rest carry on | 'throw': rethrow the first failure
%
% info: .parallel (true if workers ran), .nWorkers, .errors {1 x n} ('' where fine), .seconds,
%       .cancelled, .done (1 x n logical: the items that finished)
%
% A pool, once started, is left running for the next call (starting one takes ~20 s; reusing it is
% free). An existing pool is never deleted while it has work queued, since Tool 1 may be using it.
if nargin < 3 || ~isstruct(opts), opts = struct(); end
n = numel(args);
nOut = getf_(opts, 'nOut', 1);
progress = getf_(opts, 'progress', []);
cancelFn = getf_(opts, 'cancel', []);
status = getf_(opts, 'status', []);
onError = lower(char(getf_(opts, 'onError', 'collect')));
out = cell(1, n);
info = struct('parallel', false, 'nWorkers', 0, 'errors', {repmat({''}, 1, n)}, 'seconds', 0, ...
              'cancelled', false, 'done', false(1, n));
t0 = tic;
if n == 0, return; end

pool = [];
if wantParallel(opts, n)
    [pool, why] = ensurePool(n, getf_(opts, 'gbPerWorker', 3), status);
    if isempty(pool) && ~isempty(status) && ~isempty(why)
        say(status, sprintf('Parallel workers could not start (%s) — running one at a time.', why));
    end
end

if isempty(pool)
    for k = 1:n
        if stopNow(cancelFn), info.cancelled = true; break; end
        [out{k}, info.errors{k}] = callOne(fn, nOut, args{k});
        info.done(k) = true;
        if ~isempty(info.errors{k}) && strcmp(onError, 'throw'), error('spt_par_map:item', '%s', info.errors{k}); end
        report(progress, k, n, k, out{k});
    end
    info.seconds = toc(t0);
    return
end

info.parallel = true; info.nWorkers = pool.NumWorkers;
F = parallel.FevalFuture.empty;
for k = 1:n
    F(k) = parfeval(pool, @spt_par_call, 2, fn, nOut, args{k});
end
stopGuard = onCleanup(@() cancel(F));        % an error or Ctrl-C here must not leave items running
nDone = 0;
while nDone < n
    if stopNow(cancelFn), info.cancelled = true; break; end
    try
        [k, res, err] = fetchNext(F, 0.5);
    catch ME                                  % the worker itself died (spt_par_call never throws)
        k = find(arrayfun(@(f) strcmp(f.State, 'finished') && ~isempty(f.Error) && ~f.Read, F), 1);
        if isempty(k), k = find(arrayfun(@(f) ~isempty(f.Error), F), 1); end
        res = []; err = ME.message;
        if ~isempty(k), try, F(k).Read = true; catch, end, end
    end
    if isempty(k), drawnow; continue; end
    nDone = nDone + 1;
    out{k} = res; info.errors{k} = err; info.done(k) = true;
    if ~isempty(err) && strcmp(onError, 'throw'), error('spt_par_map:item', '%s', err); end
    report(progress, nDone, n, k, res);
    drawnow limitrate;
end
clear stopGuard
info.seconds = toc(t0);
end

% -------------------------------------------------------------------------------------------------
function [res, err] = callOne(fn, nOut, a)
[res, err] = spt_par_call(fn, nOut, a);
end

function report(progress, d, n, k, res)
if isempty(progress), return; end
try
    if nargin(progress) >= 4 || nargin(progress) < 0, progress(d, n, k, res); else, progress(d, n, k); end
catch
end
end

function tf = stopNow(cancelFn)
tf = false;
if isempty(cancelFn), return; end
try, tf = logical(cancelFn()); catch, tf = false; end
end

function tf = wantParallel(opts, n)
mode = getf_(opts, 'parallel', 'auto');
if islogical(mode) && ~mode, tf = false; return; end
if ischar(mode) && strcmpi(mode, 'off'), tf = false; return; end
try
    if ispref('SPTinMatlab', 'parallel') && isequal(getpref('SPTinMatlab', 'parallel'), false), tf = false; return; end
catch
end
tf = n >= getf_(opts, 'minItems', 2) && parallelOK();
end

function tf = parallelOK()
% The Parallel Computing Toolbox installed AND licensed, and this is not already a worker.
tf = false;
try
    if ~isempty(getCurrentTask()), return; end
    tf = ~isempty(ver('parallel')) && license('test', 'Distrib_Computing_Toolbox');
catch
end
end

function [pool, why] = ensurePool(want, gbPer, status)
% Reuse the running pool; start one sized for the job when there is none; grow an IDLE one that is
% too small. Never delete a pool with work queued — Tool 1 may be mid-run on it.
pool = []; why = '';
want = max(1, min(want, maxWorkers(gbPer)));
try
    pool = gcp('nocreate');
    if ~isempty(pool)
        if pool.NumWorkers >= want || pool.NumWorkers >= maxWorkers(gbPer), return; end
        busy = ~isempty(pool.FevalQueue.QueuedFutures) || ~isempty(pool.FevalQueue.RunningFutures);
        if busy, return; end                                  % use it as it is
        say(status, sprintf('⏳ Growing the parallel pool from %d to %d workers (about 20 s)…', pool.NumWorkers, want));
        delete(pool);
    else
        say(status, sprintf('⏳ Starting %d parallel workers (about 20 s; later runs reuse them)…', want));
    end
    pool = parpool('Processes', want);
catch ME
    why = ME.message;
    try, pool = gcp('nocreate'); catch, pool = []; end
end
end

function n = maxWorkers(gbPer)
% The cores less two (the app and the system keep working), no more than one per gbPer GB of
% memory, and no more than the cluster profile allows. The same rule as Tool 1.
n = max(1, feature('numcores') - 2);
gb = NaN;
try
    if ismac,    [~, r] = system('sysctl -n hw.memsize'); gb = str2double(r) / 2^30;
    elseif ispc, [~, sv] = memory; gb = sv.PhysicalMemory.Total / 2^30;
    else,        [~, r] = system('awk ''/MemTotal/{print $2}'' /proc/meminfo'); gb = str2double(r) / 2^20;
    end
catch
end
if isfinite(gb), n = min(n, max(1, floor(gb / gbPer))); end
try, c = parcluster('Processes'); n = min(n, c.NumWorkers); catch, end
end

function say(status, msg)
if isempty(status), return; end
try, status(msg); drawnow; catch, end
end

function v = getf_(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
