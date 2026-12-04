function spt_par_map_smoke()
%SPT_PAR_MAP_SMOKE  Tools 2-4 run their per-cell loops through spt_par_map: same answers, in order.
%
% WHAT IS ASSERTED
%   1. SAME ANSWERS, SAME ORDER: one item at a time and on parallel workers give identical outputs,
%      out{k} for item k, whatever order the workers finish in. Several outputs come back as a cell.
%   2. A FAILED ITEM IS REPORTED, NOT FATAL: with onError 'collect' it gives out{k} = [] and its
%      message (with where it failed) in info.errors{k}; the rest carry on. With 'throw' the call
%      fails, naming the error.
%   3. PROGRESS AND CANCEL: progress is called once per item, and with a 4th input it receives that
%      item's result; a cancel that turns true stops the run and says so.
%   4. THE SWITCH: setpref('SPTinMatlab','parallel',false) runs everything on this MATLAB.
% The parallel half runs only where the Parallel Computing Toolbox is installed and licensed.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

args = arrayfun(@(k) {k, 10*k}, 1:6, 'uni', 0);
fn = @(a, b) deal(a + b, sprintf('item %d', a));

% (1) serial: same answers, in order, two outputs as a cell
[o1, i1] = spt_par_map(fn, args, struct('nOut', 2, 'parallel', false));
assert(~i1.parallel && all(i1.done) && ~i1.cancelled, 'serial run flags wrong');
for k = 1:6, assert(isequal(o1{k}, {11*k, sprintf('item %d', k)}), 'serial item %d wrong', k); end
fprintf('serial: 6 items, in order\n');

% (2) a failing item
bad = @(a, b) errorIf(a == 3, a + b);
[o2, i2] = spt_par_map(bad, args, struct('parallel', false));
assert(isempty(o2{3}) && contains(i2.errors{3}, 'item three failed') && isequal(o2{4}, 44), ...
    'a failed item did not come back as [] plus its message, with the rest carrying on');
threw = false;
try, spt_par_map(bad, args, struct('parallel', false, 'onError', 'throw')); catch ME, threw = contains(ME.message, 'item three failed'); end
assert(threw, 'onError ''throw'' did not rethrow the item''s error');
fprintf('a failed item is reported; ''throw'' rethrows it\n');

% (3) progress with the result, and cancel
got = {};
spt_par_map(fn, args, struct('nOut', 2, 'parallel', false, 'progress', @(d, n, k, r) addGot(k, r)));
assert(numel(got) == 6 && isequal(got{2}, {2, {22, 'item 2'}}), 'progress did not receive each item''s result');
nCalls = 0;
[~, i3] = spt_par_map(fn, args, struct('nOut', 2, 'parallel', false, 'cancel', @() stopAfter(2)));
assert(i3.cancelled && nnz(i3.done) == 2, 'cancel did not stop the run after 2 items (%d done)', nnz(i3.done));
fprintf('progress receives the result; cancel stops the run\n');

% (4) the switch
setpref('SPTinMatlab', 'parallel', false); c0 = onCleanup(@() rmpref('SPTinMatlab', 'parallel'));
[~, i4] = spt_par_map(fn, args, struct('nOut', 2, 'parallel', true));
assert(~i4.parallel, 'setpref(''SPTinMatlab'',''parallel'',false) did not keep the run on this MATLAB');
clear c0
fprintf('setpref turns the workers off\n');

% (1) again, on workers
if isempty(ver('parallel')) || ~license('test', 'Distrib_Computing_Toolbox')
    fprintf('Parallel Computing Toolbox not available: the worker half is skipped\n');
else
    slow = @(a, b) pauseThen(0.3*mod(7 - a, 3), a + b);      % finish out of order
    [o5, i5] = spt_par_map(slow, args, struct('parallel', true));
    assert(i5.parallel && i5.nWorkers >= 1, 'the parallel run did not use workers');
    assert(isequal(o5, num2cell(11*(1:6))), 'parallel answers are not the serial ones in item order');
    [o6, i6] = spt_par_map(bad, args, struct('parallel', true));
    assert(isempty(o6{3}) && contains(i6.errors{3}, 'item three failed') && isequal(o6{6}, 66), ...
        'a failed item on a worker was not reported as such');
    fprintf('parallel (%d workers): same answers in item order, a failure reported\n', i5.nWorkers);
end
fprintf('PASS spt_par_map_smoke\n');

    function addGot(k, r), got{k} = {k, r}; end
    function tf = stopAfter(n), tf = nCalls >= n; nCalls = nCalls + 1; end
end

function y = errorIf(c, y)
if c, error('test:item', 'item three failed'); end
end

function y = pauseThen(s, y)
pause(s);
end
