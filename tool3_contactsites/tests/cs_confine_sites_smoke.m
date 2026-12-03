function cs_confine_sites_smoke()
%CS_CONFINE_SITES_SMOKE  Confinement sites found from simulated binding, and kept apart in time.
%
% (A) FOUND. Molecules on a simulated ER network bind at 8 known sites (spt_simulate). From the true
%     tracks with localization error: most true sites are found, within 0.3 um, and few sites are
%     found where there is none. No network, no sites -> (almost) none found.
% (B) TIME. The same episodes replayed 60 s later are separate sites with tLinkS 10, one with 1000.
% (C) DRIFT. Episodes stepping 0.2 um every 2 s chain into ONE site that reports its drift; the same
%     places with no time order close enough (tLinkS 1) do not.
% (D) spt_track_states: 'er' steps are used when the TrackStruct has them, and D doubles on a tubule.
% Synthetic only. About half a minute.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

%% (A)
[T, info] = sim_T_(struct('er', true, 'sites', 8, 'D', 1, 'pD', 1, 'nPages', 2520, 'seed', 5, 'density', 0.2, 'kOff', 3));
T = spt_track_states(T, struct('sigmaUm', 0.03));
[S, E] = cs_confine_sites(T);
true_ = [info.sites.x info.sites.y] * info.pxUm;
d = hypot(S.x - true_(:, 1)', S.y - true_(:, 2)');
hit = min(d, [], 1) <= 0.3; falseS = min(d, [], 2) > 0.3;
fprintf('(A) %d true sites: %d found within 0.3 um; %d sites found in all, %d not at a true site; %d episodes\n', ...
    size(true_, 1), nnz(hit), height(S), nnz(falseS), height(E));
assert(nnz(hit) >= 6, 'only %d of %d true sites found', nnz(hit), size(true_, 1));
assert(nnz(falseS) <= 2, '%d sites found where there is none', nnz(falseS));
T0 = spt_track_states(sim_T_(struct('er', true, 'sites', 0, 'D', 1, 'pD', 1, 'nPages', 1260, 'seed', 6, 'density', 0.2)), struct('sigmaUm', 0.03));
S0 = cs_confine_sites(T0);
assert(height(S0) <= 1, 'no binding anywhere, yet %d sites', height(S0));
fprintf('    no binding: %d sites\n', height(S0));

%% (B) (C) on hand-made episodes
mk = @(x, y, t0) struct('x', x, 'y', y, 't0', t0);
Tb = fake_T_([mk(5, 5, 0), mk(5.05, 5, 1), mk(5, 5.05, 60), mk(5.05, 5.05, 61)]);
assert(height(cs_confine_sites(Tb, struct('tLinkS', 10))) == 2, 'the same place 60 s apart was not two sites');
assert(height(cs_confine_sites(Tb, struct('tLinkS', 1000))) == 1, 'with a long time link it should be one site');
Tc = fake_T_(arrayfun(@(i) mk(5 + 0.2 * i, 5, 2 * i), 0:6));
Sc = cs_confine_sites(Tc, struct('tLinkS', 3));
assert(height(Sc) == 1 && abs(Sc.driftUm - 1.2) < 0.1, 'a drifting site was not followed (%d sites)', height(Sc));
assert(height(cs_confine_sites(Tc, struct('tLinkS', 0.2))) == 0, 'episodes too far apart in time were chained');
fprintf('(B) same place, 60 s apart: two sites   (C) a site drifting 1.2 um: one site, drift %.2f um\n', Sc.driftUm);

%% (D)
rng(3); n = 400; dt = 0.012; x = cumsum(sqrt(2 * 1 * dt) * randn(n, 1)); y = 0.02 * randn(n, 1);     % 1-D, D = 1
Td = struct('matrix', cat(3, (0:n-1)', x, y), 'frameInterval', dt);
Td.geoStep = [NaN; abs(diff(x))]; Td.geoDim = [NaN; ones(n - 1, 1)];
a = spt_track_states(Td, struct('sigmaUm', 0.001, 'K', 1)); b = spt_track_states(Td, struct('sigmaUm', 0.001, 'K', 1, 'steps', 'er'));
assert(abs(b.stateInfo.states.D - 1) < 0.2 && abs(a.stateInfo.states.D - 0.5) < 0.12, '1-D track: D %.2f straight, %.2f along ER', a.stateInfo.states.D, b.stateInfo.states.D);
D1 = spt_track_diffusion(Td, struct('sigmaUm', 0.001, 'dt', dt, 'confMode', 'absolute')); D2 = spt_track_diffusion(Td, struct('sigmaUm', 0.001, 'dt', dt, 'steps', 'er', 'confMode', 'absolute'));
assert(abs(mean(D2.Dt, 'omitnan') / mean(D1.Dt, 'omitnan') - 2) < 0.15 && strcmp(D2.diffOpts.steps, 'er'), 'spt_track_diffusion did not use the along-ER steps');
fprintf('(D) a 1-D track with D = 1: %.2f from straight steps, %.2f along the ER\n', a.stateInfo.states.D, b.stateInfo.states.D);
fprintf('\nCS-CONFINE-SITES SMOKE PASSED.\n');
end

function [T, info] = sim_T_(so)
[~, tr, info] = spt_simulate(so); px = info.pxUm; rng(1); tr = sortrows(tr, {'id', 'page'});
tr.x = tr.x + 0.03 / px * randn(height(tr), 1); tr.y = tr.y + 0.03 / px * randn(height(tr), 1);
g = cumsum([true; diff(tr.id) ~= 0 | diff(tr.page) > 3]);                 % a molecule, across blank pages
n = accumarray(g, 1); keep = find(n >= 15); m = max(n);
M = nan(m, numel(keep), 3);
for q = 1:numel(keep), i = find(g == keep(q)); M(1:numel(i), q, :) = reshape([tr.page(i) - 1, tr.x(i) * px, tr.y(i) * px], [], 1, 3); end
T = struct('matrix', M, 'frameInterval', info.dtS);
end

function T = fake_T_(e)
% one track per episode: 40 localizations jittering 20 nm round (x, y), from t0, 50 frames/s
rng(9); n = 40; dt = 0.02; M = nan(n, numel(e), 3);
for q = 1:numel(e), M(:, q, :) = reshape([round(e(q).t0 / dt) + (0:n-1)', e(q).x + 0.02 * randn(n, 1), e(q).y + 0.02 * randn(n, 1)], [], 1, 3); end
T = spt_track_states(struct('matrix', M, 'frameInterval', dt), struct('K', 1));
end
