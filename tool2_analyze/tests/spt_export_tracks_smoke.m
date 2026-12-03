function spt_export_tracks_smoke()
%SPT_EXPORT_TRACKS_SMOKE  Tool 3 exports every cell's tracks, one CSV per cell, one row per localization.
%
% WHAT IS ASSERTED, on a synthetic build of two cells:
%   1. THE FUNCTION: spt_export_tracks writes <cell>_tracks.csv per cell with exactly the
%      localizations of the chosen tracks, their positions and times, the per-localization D and
%      organelle distance and brightness when the build has them, and tracks_summary.csv.
%   2. REJECTED TRACKS are left out when an exclusion list is given.
%   3. THE BUTTON on Build / Analyse writes the same files for the whole build into
%      analysis/exports/tracks_all/.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

proj = fullfile(tempdir, sprintf('spt_exptr_%d', feature('getpid')));
if isfolder(proj), rmdir(proj, 's'); end
ana = fullfile(proj, 'analysis'); mkdir(ana); cleanup = onCleanup(@() rmdir(proj, 's'));

% two cells, 6 tracks each, 30 frames, gaps in some tracks
rng(3); nF = 30; nT = 6; dt = 0.05;
Tracks = struct([]);
for c = 1:2
    F = repmat((0:nF-1)', 1, nT); X = 2 + cumsum(0.05 * randn(nF, nT)) + (1:nT); Y = 3 + cumsum(0.05 * randn(nF, nT));
    X(1:5, 2) = NaN; Y(1:5, 2) = NaN; F(1:5, 2) = NaN;                  % track 2 starts late
    X(20:end, 4) = NaN; Y(20:end, 4) = NaN; F(20:end, 4) = NaN;         % track 4 ends early
    T = struct('file', sprintf('cell%c_spt', 'A' + c - 1), 'matrix', cat(3, F, X, Y), 'frameInterval', dt, ...
               'trackIDs', (100 * c + (0:nT-1))', 'lengths', sum(isfinite(X), 1)');
    T.Dt = 0.1 * ones(nF, nT); T.Dt(~isfinite(X)) = NaN;
    T.dist = struct('mito', -0.2 + zeros(nF, nT)); T.dist.mito(~isfinite(X)) = NaN;
    T.intens = cat(3, 10 * ones(nF, nT), 20 * ones(nF, nT), 30 * ones(nF, nT));
    T.MSD = nan(nF - 1, nT);
    for j = 1:nT
        x = X(isfinite(X(:, j)), j); y = Y(isfinite(Y(:, j)), j);
        for L = 1:numel(x) - 1, T.MSD(L, j) = mean((x(1+L:end) - x(1:end-L)).^2 + (y(1+L:end) - y(1:end-L)).^2); end
    end
    T.calib = struct('pixSizeUm', 0.16, 'fovUm', 16, 'dt_s', dt, 'binNm', 30, 'precNm', 30);
    if isempty(Tracks), Tracks = T; else, Tracks(end+1) = T; end %#ok<AGROW>
end

%% (1) the function -----------------------------------------------------------------------------
out = fullfile(proj, 'x');
info = spt_export_tracks(Tracks, out, struct('cols', {{[1 2 4], 1:nT}}, 'condition', ["WT" "KO"]));
assert(info.nCells == 2 && info.nTracks == 3 + nT, 'should export 3 + %d tracks, got %d', nT, info.nTracks);
A = readtable(fullfile(out, 'cellA_spt_tracks.csv'), 'TextType', 'string');
X = Tracks(1).matrix(:, :, 2);
assert(height(A) == nnz(isfinite(X(:, [1 2 4]))), 'cell A: one row per localization of tracks 1, 2, 4');
assert(isequal(unique(A.track)', [1 2 4]), 'cell A: only the chosen tracks');
r = A(A.track == 2, :);
assert(r.frame(1) == 5 && abs(r.t_s(1) - 5 * dt) < 1e-12 && abs(r.x_um(1) - X(6, 2)) < 1e-4, 'positions and times must match the build');
assert(all(r.track_id == 101) && all(A.condition == "WT"), 'track ids and the condition should be written');
for v = {'D_um2_s', 'mito_dist_um', 'mean_int', 'max_int', 'total_int'}
    assert(ismember(v{1}, A.Properties.VariableNames), 'column %s missing', v{1});
end
assert(all(A.max_int == 20) && all(abs(A.mito_dist_um + 0.2) < 1e-12), 'per-localization values should come through');
Sm = readtable(info.summary, 'TextType', 'string');
assert(height(Sm) == 2 && Sm.n_tracks(1) == 3 && Sm.n_localizations(2) == nnz(isfinite(Tracks(2).matrix(:, :, 2))), 'summary per cell');
fprintf('(1) %d tracks, %d localizations, 2 cells, with D, distance and brightness\n', info.nTracks, info.nLoc);

%% (2) rejected tracks --------------------------------------------------------------------------
ex = cs_track_exclusions('load', proj);
ex = cs_track_exclusions('toggle', ex, 'cellB_spt', 3, 'test');
info2 = spt_export_tracks(Tracks, fullfile(proj, 'y'), struct('exclusions', ex));
B = readtable(fullfile(proj, 'y', 'cellB_spt_tracks.csv'));
assert(~any(B.track == 3) && info2.nTracks == 2 * nT - 1, 'a rejected track must be left out');
fprintf('(2) a rejected track is left out\n');

%% (3) the button in Tool 3 -----------------------------------------------------------------------
save(fullfile(ana, 'TrackStruct.mat'), 'Tracks', '-v7.3');
f = spt_analyze_app('analysis'); f.Visible = 'off'; figGuard = onCleanup(@() delete(f));
pe = findobj(f, 'Type', 'uieditfield');
for q = 1:numel(pe)
    if contains(lower(string(pe(q).Placeholder)), 'project')
        pe(q).Value = proj; cb = pe(q).ValueChangedFcn; if ~isempty(cb), cb(pe(q), struct('Value', proj)); end
    end
end
drawnow; f.UserData.loadTracksFile(fullfile(ana, 'TrackStruct.mat')); drawnow;
b = findobj(f, 'Tag', 'qcExpTracks'); assert(~isempty(b), 'the Export tracks button is missing');
cb = b(1).ButtonPushedFcn; cb(b(1), struct()); drawnow;
dd = dir(fullfile(ana, '**', 'tracks_all', '*_tracks.csv'));
assert(numel(dd) == 2, 'the button should write one CSV per cell into exports/tracks_all, found %d', numel(dd));
C = readtable(fullfile(dd(1).folder, 'cellA_spt_tracks.csv'));
assert(height(C) == nnz(isfinite(Tracks(1).matrix(:, :, 2))), 'the button should export every track with no filters set');
fprintf('(3) Build / Analyse button wrote %s and %s\n', dd(1).name, dd(2).name);
fprintf('\nEXPORT TRACKS SMOKE PASSED.\n');
end
