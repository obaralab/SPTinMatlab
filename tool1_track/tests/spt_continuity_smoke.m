function spt_continuity_smoke()
%SPT_CONTINUITY_SMOKE  The motion linker's continuity rule: a track in a gap may not borrow its neighbour.
%
% spt_track_mc with opts.continuity = true (the app's "Motion + continuity"): a track that missed a
% frame may not take a spot when a track seen in the previous frame was NEARER that spot and would be
% left with nothing - the spot was already there a frame ago.
%   (A) THE STEAL IT STOPS. A fast molecule is missed for one frame; a still neighbour, nearer the
%       spot, takes an unusually long step. The motion model alone hands the neighbour's spot to the
%       fast track (cheap for a fast molecule, dear for a still one) and the neighbour's track ends;
%       with the rule the neighbour keeps its whole track and the fast track ends.
%   (B) THE CASE IT MUST LEAVE ALONE. A still molecule blinks off for one frame and comes back 0.1 um
%       from where it was, while a neighbour 0.4 um away is missed. The neighbour could reach the
%       spot, but was not nearer it: the still molecule keeps its spot across the gap. (A looser
%       rule, "the neighbour could reach it", got this wrong and made tracking worse everywhere.)
%   (C) NO HARM ON SIMULATIONS. On an ER-network movie with known tracks the share of right links
%       moves by under 0.5 point (measured 2026-11-20: within 0.1 point at 0.15-0.6 molecules/um^2).
%   (D) THE HOOK. spt_process_cell passes prm.continuity on, the settings file says so and how many
%       links were refused; without it the settings file has no such line.
% Synthetic data only. About half a minute.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path
px = 0.16; dt = 0.0665788;
o = struct('maxGap', 2, 'pKeep', 0.9999, 'linkUm', 0.8);
oc = o; oc.continuity = true;

%% (A) the steal it stops ----------------------------------------------------------------------------
% B sits still at (30,30) for frames 1-7, steps 1.5 px left at frame 8 and stays there to frame 12.
% A runs in from the right with 3 px steps, its last spot (frame 6) 3.5 px from B's frame-8 spot.
rng(1);
dets = cell(1, 12);
ax = 48 - 3 * (0:5); ax(end) = 33.5;                       % A: frames 1-6, ending at x = 33.5
for f = 1:12
    bx = 30; if f >= 8, bx = 28.5; end
    d = [bx + 0.1 * randn, 30 + 0.1 * randn, 30];
    if f <= 6, d = [ax(f), 30 + 0.3 * randn, 30; d]; end %#ok<AGROW>
    dets{f} = d;
end
[t0, i0] = spt_track_mc(dets, px, dt, o);
[t1, i1] = spt_track_mc(dets, px, dt, oc);
isB = @(t) any(t(:,1) == 1 & abs(t(:,2) - 30) < 1);       % the track that starts on B
B0 = t0{cellfun(isB, t0)}; B1 = t1{cellfun(isB, t1)};
assert(i0.nContinuityBlocked == 0 && ~i0.continuity, 'the rule ran while switched off');
assert(max(B0(:,1)) == 7, ['setup: without the rule the fast track should take B''s frame-8 spot ' ...
    '(B''s track ends at frame %d)'], max(B0(:,1)));
assert(isequal(B1(:,1)', 1:12) && i1.nContinuityBlocked >= 1, ...
    'with the rule B should keep frames 1-12 (it has %s; %d links refused)', mat2str(B1(:,1)'), i1.nContinuityBlocked);
A1 = t1{cellfun(@(t) any(t(:,1) == 1 & t(:,2) > 40), t1)};
assert(max(A1(:,1)) == 6, 'with the rule the fast track should end at frame 6 (it reaches %d)', max(A1(:,1)));
fprintf('(A) steal: without the rule B''s track stops at frame 7; with it B keeps 1-12 and the fast track ends (%d refused)\n', ...
    i1.nContinuityBlocked);

%% (B) the case it must leave alone -------------------------------------------------------------------
% A still at (20,20), missed at frame 6, back at frame 7 0.6 px (0.1 um) away. B walks along y = 20
% from x = 26 to 23 and is missed at frame 7 - so at frame 7 it is idle and 2.4 px from A's spot.
dets = cell(1, 10);
bx = [26 25.5 25 24.5 24 23.5 NaN 23 22.5 22];
for f = 1:10
    d = zeros(0, 3);
    if f ~= 6, a = [20 + 0.05 * randn, 20 + 0.05 * randn, 30]; if f == 7, a(1) = 20.6; end, d = a; end
    if ~isnan(bx(f)), d = [d; bx(f), 20 + 0.05 * randn, 30]; end %#ok<AGROW>
    dets{f} = d;
end
[t1, i1] = spt_track_mc(dets, px, dt, oc);
A1 = t1{cellfun(@(t) any(t(:,1) == 1 & abs(t(:,2) - 20) < 1), t1)};
assert(isequal(A1(:,1)', [1:5 7:10]), 'the still molecule should keep its spot across the gap (it has frames %s)', mat2str(A1(:,1)'));
assert(i1.nContinuityBlocked == 0, 'the rule refused %d links where the gap track was nearer', i1.nContinuityBlocked);
fprintf('(B) blink and return: the still molecule keeps frames 1-5 and 7-10; nothing refused\n');

%% (C) no harm on a simulated ER movie ----------------------------------------------------------------
so = struct('er', true, 'nPages', 250, 'cycle', [250 0], 'density', 0.3 / 0.85, 'D', [0.005 0.05 0.16 0.5], ...
            'pD', [0.49 0.33 0.16 0.02], 'pxUm', px, 'dtS', dt, 'pBleach', 0.01, 'seed', 3);
[~, truth, si] = spt_simulate(so);
rng(7);
keep = rand(height(truth), 1) < 0.85;                      % 15% of spots missed
P = [truth.x + 0.03 / px * randn(height(truth), 1), truth.y + 0.03 / px * randn(height(truth), 1)];
d = repmat({zeros(0, 3)}, 1, numel(si.blank));
for p = unique(truth.page(keep))'
    r = keep & truth.page == p; d{p} = [P(r, :), 30 * ones(nnz(r), 1)];
end
og = struct('maxGap', 2, 'pKeep', 0.9999, 'linkUm', 0.8, 'supports', {repmat({si.erMask}, 1, numel(d))}, 'geodesic', true);
s0 = spt_track_score(spt_track_mc(d, px, dt, og), px, d, truth);
og.continuity = true;
[tc, ic] = spt_track_mc(d, px, dt, og);
s1 = spt_track_score(tc, px, d, truth);
assert(abs(s1.linkPrecision - s0.linkPrecision) < 0.005 && abs(s1.linkRecall - s0.linkRecall) < 0.005, ...
    'right links %.2f%% -> %.2f%%, found %.2f%% -> %.2f%%: the rule should change either by under 0.5 point', ...
    100 * s0.linkPrecision, 100 * s1.linkPrecision, 100 * s0.linkRecall, 100 * s1.linkRecall);
fprintf('(C) ER simulation: right links %.2f%% -> %.2f%%, found %.2f%% -> %.2f%% (%d refused)\n', ...
    100 * s0.linkPrecision, 100 * s1.linkPrecision, 100 * s0.linkRecall, 100 * s1.linkRecall, ic.nContinuityBlocked);

%% (D) the hook in spt_process_cell -------------------------------------------------------------------
root = fullfile(tempdir, sprintf('spt_cont_%d', feature('getpid')));
if isfolder(root), rmdir(root, 's'); end
mkdir(root); cleanup = onCleanup(@() rmdir(root, 's'));
[stk, ~, info] = spt_simulate(struct('nPages', 84, 'seed', 4, 'density', 0.6));
sptPath = fullfile(root, 'sim_spt.tif');
for p = 1:size(stk, 3)
    wm = 'append'; if p == 1, wm = 'overwrite'; end
    imwrite(stk(:,:,p), sptPath, 'WriteMode', wm);
end
cel = struct('spt', sptPath, 'erSeg', '', 'mitoSeg', '', 'key', 'sim', 'diamUm', 0.5, 'thrAbs', 13);
prm = struct('linkUm', 0.8, 'gapUm', 1.4, 'maxGap', 2, 'lambda', 3, 'pxUm', info.pxUm, 'dtS', info.dtS, ...
             'linkMode', 'euclid', 'useEr', false, 'linker', 'motion');
RM = spt_process_cell(cel, prm);
pC = prm; pC.continuity = true; RC = spt_process_cell(cel, pC);
assert(~RM.linkerInfo.continuity && RC.linkerInfo.continuity, 'prm.continuity did not reach the linker');
tdM = fullfile(root, 'motion'); tdC = fullfile(root, 'cont'); mkdir(tdM); mkdir(tdC);
spt_write_settings(tdM, 'sim', cel, prm, RM); spt_write_settings(tdC, 'sim', cel, pC, RC);
stM = fileread(fullfile(tdM, 'sim_settings.txt')); stC = fileread(fullfile(tdC, 'sim_settings.txt'));
want = sprintf('tracking.continuity     = on   (%d gap links refused', RC.linkerInfo.nContinuityBlocked);
assert(contains(stC, want) && ~contains(stM, 'tracking.continuity'), 'the settings file does not say whether the rule ran');
fprintf('(D) hook: the run passes it on and the settings file says "%s"\n', want);
fprintf('\nSPT-CONTINUITY SMOKE PASSED.\n');
end
