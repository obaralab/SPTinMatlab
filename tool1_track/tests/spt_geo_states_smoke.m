function spt_geo_states_smoke()
%SPT_GEO_STATES_SMOKE  ER-network simulation, along-ER step lengths, changepoint states - and the hook.
%
% (A) THE SIMULATOR'S NETWORK MODE gives back what it was told: every true position on the ER mask,
%     bound molecules at Dbound, and the free mode's movie unchanged by the new options.
% (B) ALONG-ER STEPS. On a straight tubule the step is the travel ALONG it (scatter across the tubule
%     removed); round a U-bend whose arms the straight line jumps between, it is the way round, and
%     the returned path stays on the ER; with no ER between the two ends there is no length.
% (C) STATES. Brownian tracks: one state, no changes. Tracks that switch 1 -> 0.05 um^2/s: two states
%     at about those values, the change within a few steps of where it is.
% (D) THE HOOK. spt_process_cell in geodesic mode writes GEO_STEP_UM / GEO_DIM; other modes do not.
% (E) spt_synthetic_check passes.
% (F) FRAME TIMES. A <movie>_times.csv beside the movie is picked up, T_s in the CSV is the file's
%     time for each frame, and a file with the wrong number of rows is refused.
%
% Synthetic data only; writes to tempdir. About a minute.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

%% (A) simulator ----------------------------------------------------------------------------------
[~, tr, info] = spt_simulate(struct('er', true, 'sites', 6, 'D', 1, 'pD', 1, 'nPages', 420, 'seed', 3));
assert(all(spt_on_er([tr.x tr.y], spt_er_support(info.erMask))), 'true positions off the ER mask');
tr = sortrows(tr, {'id', 'page'});
bb = diff(tr.id) == 0 & diff(tr.page) == 1 & tr.state(1:end-1) == 1 & tr.state(2:end) == 1;
du = diff(tr.u) * info.pxUm;                              % along the tubule, at the end of each page
Db = mean(du(bb).^2) / (2 * info.dtS);
assert(nnz(bb) > 200 && abs(Db / 0.02 - 1) < 0.35, 'bound molecules move at D = %.4f, not 0.02', Db);
[~, t0] = spt_simulate(struct('nPages', 42));
assert(all(t0.state == 0) && height(t0) > 100, 'free mode: states should all be 0');
fprintf('(A) network simulation: all on ER, bound D %.4f (0.02 set)\n', Db);

%% (B) along-ER steps -----------------------------------------------------------------------------
px = 0.1;
M = false(60, 60); M(30, 5:55) = true; M = imdilate(M, strel('disk', 1));          % a straight tubule
rng(1); x = (10:2:40)'; y = 30 + 0.8 * randn(numel(x), 1);                          % 2 px steps, scatter across
G = spt_geo_steps({[(1:numel(x))' x y ones(numel(x), 1)]}, M, px, struct('project', true));   % one track cannot vote
assert(all(G.dim{1} == 1) && all(G.onTube{1}), 'a straight tubule was not seen as one');
assert(max(abs(G.stepUm{1} - 0.2)) < 0.02, 'steps along a straight tubule: %.3f-%.3f um, not 0.2', min(G.stepUm{1}), max(G.stepUm{1}));
assert(mean(G.euclidUm{1}) > 0.22, 'the test has no scatter across the tubule to remove');
U = false(60, 60); U(20, 10:40) = true; U(24, 10:40) = true; U(20:24, 40) = true;   % a U, arms 4 px apart
a = [36 20]; b = [36 24];                                                           % opposite arms, 4 px from the bend
G = spt_geo_steps({[1 a 1; 2 b 1]}, U, px, struct('paths', true, 'project', true));
want = (4 + 4 + 4) * px;                                                         % round the bend
assert(abs(G.stepUm{1} - want) < 0.3, 'round the U: %.2f um, expected about %.1f', G.stepUm{1}, want);
assert(G.euclidUm{1} < 0.41 && G.nDetour == 1, 'the detour was not counted');
P = G.path{1}{1};
assert(size(P, 1) > 8 && all(spt_on_er(P, spt_er_support(U))), 'the path leaves the ER');
V = U; V(:, 38:40) = false;                                  % the bend removed
G = spt_geo_steps({[1 a 1; 2 b 1]}, V, px, struct('project', true));
assert(isnan(G.stepUm{1}) && G.nNoPath == 1, 'a step with no ER between its ends was given a length');
fprintf('(B) along-ER steps: straight = travel along, U-bend = the way round (about %.1f um vs %.1f straight), no path = NaN\n', want, 0.4);

%% (C) states -------------------------------------------------------------------------------------
dt = 0.012; sig = 0.02; rng(2);
mk = @(D) hypot(sqrt(2 * D * dt) .* randn(numel(D), 1) + sig * diff(randn(numel(D) + 1, 1)), ...
                sqrt(2 * D * dt) .* randn(numel(D), 1) + sig * diff(randn(numel(D) + 1, 1)));
null = arrayfun(@(k) mk(ones(80, 1)), 1:300, 'uni', 0);
R0 = spt_step_states(null, dt, 2, struct('sigmaUm', sig));
frac0 = mean(cellfun(@(c) ~isempty(c), R0.cp));
assert(R0.K == 1 && frac0 == 0, 'Brownian tracks: %d states, %.1f%% of tracks with a change', R0.K, 100 * frac0);
sw = arrayfun(@(k) mk([ones(40, 1); 0.05 * ones(40, 1)]), 1:300, 'uni', 0);
R1 = spt_step_states([null(1:100), sw], dt, 2, struct('sigmaUm', sig));
assert(R1.K == 2, 'switching tracks: %d states', R1.K);
assert(abs(R1.states.D(1) / 0.05 - 1) < 0.4 && abs(R1.states.D(2) - 1) < 0.15, 'states at D = %.3f / %.2f', R1.states.D);
cp = R1.cp(101:end); found = cellfun(@(c) isscalar(c) && abs(c - 41) <= 3, cp);
assert(mean(found) > 0.85, 'the change at step 41 was found (alone, within 3 steps) in %.0f%% of tracks', 100 * mean(found));
assert(mean(cellfun(@(c) ~isempty(c), R1.cp(1:100))) < 0.03, 'Brownian tracks among switching ones were given changes');
fprintf('(C) states: Brownian -> 1 state, no changes; 1 -> 0.05 found as %.2f -> %.3f, change located in %.0f%%\n', ...
    R1.states.D(2), R1.states.D(1), 100 * mean(found));

%% (D) the hook -----------------------------------------------------------------------------------
root = fullfile(tempdir, sprintf('spt_geost_%d', feature('getpid')));
if isfolder(root), rmdir(root, 's'); end
mkdir(root); cleanup = onCleanup(@() rmdir(root, 's'));
[stk, ~, info] = spt_simulate(struct('er', true, 'nPages', 105, 'seed', 4, 'density', 0.15));
sptPath = fullfile(root, 'sim_spt.tif'); erPath = fullfile(root, 'sim_er.tif');
for p = 1:size(stk, 3)
    wm = 'append'; if p == 1, wm = 'overwrite'; end
    imwrite(stk(:,:,p), sptPath, 'WriteMode', wm); imwrite(uint8(info.erMask) * 255, erPath, 'WriteMode', wm);
end
cel = struct('spt', sptPath, 'erSeg', erPath, 'mitoSeg', '', 'key', 'sim', 'diamUm', 0.5, 'thrAbs', 13);
prm = struct('linkUm', 0.8, 'gapUm', 1.4, 'maxGap', 1, 'lambda', 3, 'pxUm', info.pxUm, 'dtS', info.dtS, ...
             'linkMode', 'geodesic', 'useEr', true, 'linker', 'motion');
R = spt_process_cell(cel, prm);
assert(isfield(R, 'geoStepUm') && nnz(isfinite(R.geoStepUm)) > 100, 'geodesic run: no along-ER steps');
k = isfinite(R.geoStepUm);
assert(all(ismember(R.geoDim(k), [1 2])) && mean(R.geoDim(k) == 1) > 0.7, 'a tubular network was not seen as tubules (%.0f%% of steps 1-D)', 100 * mean(R.geoDim(k) == 1));
csv = spt_write_outputs(R, fullfile(root, 'tracks'));
Tt = readtable(csv);
assert(all(ismember({'GEO_STEP_UM', 'GEO_DIM'}, Tt.Properties.VariableNames)), 'the CSV has no GEO columns');
assert(nnz(isfinite(Tt.GEO_STEP_UM)) == nnz(k), 'the CSV lost along-ER steps');
prm.linkMode = 'euclid'; prm.useEr = false;
R2 = spt_process_cell(cel, prm);
assert(~isfield(R2, 'geoStepUm'), 'a Euclidean run gained GEO columns: its CSV would change');
fprintf('(D) process_cell geodesic: %d along-ER steps written, %.0f%% along tubules; Euclidean run unchanged\n', nnz(k), 100 * mean(R.geoDim(k) == 1));

%% (F) real frame times -------------------------------------------------------------------------
% a sidecar <movie>_times.csv: 12 ms frames, every 20th interval 3x as long (a stall), in ms
nP = size(stk, 3); iv = 12 * ones(nP, 1); iv(20:20:end) = 36; tms = 5000 + [0; cumsum(iv(1:end-1))];
writetable(table((1:nP)', tms, 'VariableNames', {'page', 'time_ms'}), fullfile(root, 'sim_spt_times.csv'));
[tt, ti] = spt_frame_times(fullfile(root, 'sim_spt_times.csv'), nP);
assert(abs(tt(2) - 0.012) < 1e-9 && tt(1) == 0 && ti.nLong == nnz(iv(1:end-1) == 36), 'times file misread: %s', ti.text);
R3 = spt_process_cell(cel, prm);                           % picks the sidecar up by itself
assert(isfield(R3, 'tFrame_s') && abs(R3.dtS - 0.012) < 1e-9, 'the sidecar was not used (dt %.4g)', R3.dtS);
T3 = readtable(spt_write_outputs(R3, fullfile(root, 'tracks_t')));
assert(max(abs(T3.T_s - tt(T3.FRAME + 1))) < 1e-5, 'T_s is not the file''s time');
assert(max(abs(T3.T_s - T3.FRAME * 0.012)) > 0.02, 'the test''s stalls did not show in T_s');
try, spt_frame_times(fullfile(root, 'sim_spt_times.csv'), nP + 1); error('smoke:noErr', 'a wrong page count was accepted');
catch e, assert(strcmp(e.identifier, 'spt_frame_times:count'), e.message); end
delete(fullfile(root, 'sim_spt_times.csv'));
fprintf('(F) frame-times sidecar: read (%d stalls seen), T_s written from it, wrong row count refused\n', ti.nLong);

%% (E) the whole chain ----------------------------------------------------------------------------
S = spt_synthetic_check(struct('quiet', true));
assert(S.pass, 'spt_synthetic_check failed - run it without ''quiet'' to see which line');
fprintf('(E) spt_synthetic_check passed (links %.1f%% right, free D %.2f for 1, bound steps found %.0f%%)\n', ...
    100 * S.link.motion_Geodesic.linkPrecision, S.D.freeAlongEr, 100 * S.states.boundCalledSlow);
fprintf('\nSPT-GEO-STATES SMOKE PASSED.\n');
end
