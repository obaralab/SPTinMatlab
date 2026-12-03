function info = spt_export_tracks(Tracks, outDir, opts)
%SPT_EXPORT_TRACKS  Write each cell's tracks as a table: one CSV per cell, one row per localization.
%
% IN PLAIN WORDS
%   Takes a built TrackStruct (one element per cell) and writes <cell>_tracks.csv for every cell:
%   every localization of every track, in track order and then time order, with where it was, when,
%   and what the build measured there. A spreadsheet, Python or R can read it with no MATLAB. Tool 3's
%   Build / Analyse tab calls this for the tracks its filters select ("Export tracks").
%   Columns, the ones after y_um only when the build has them:
%     cell, condition, track (its column in the build), track_id (Tool 1's TRACK_ID),
%     frame, t_s, x_um, y_um,
%     D_um2_s, confined      the per-localization D and confinement flag (spt_track_diffusion)
%     er_step_um             the step INTO this localization measured along the ER (geodesic runs)
%     mito_dist_um, er_dist_um   signed distance to the organelle (negative = inside)
%     mean_int, max_int, total_int   the spot's brightness (camera counts)
%   It also writes tracks_summary.csv: one row per cell with its numbers of tracks and localizations.
%
% HOW TO CALL IT
%   info = spt_export_tracks(Tracks, outDir)
%   info = spt_export_tracks(Tracks, outDir, opts)
%
% EXAMPLE
%   S = load(fullfile(projectDir, 'analysis', 'TrackStruct.mat'));
%   info = spt_export_tracks(S.Tracks, fullfile(projectDir, 'analysis', 'exports', 'tracks_all'));
%   T = readtable(info.files{1});              % the first cell's tracks
%   plot(T.x_um(T.track == 5), T.y_um(T.track == 5), '.-')
%
% -------------------------------------------------------------------------------------------------
% DETAILS
% -------------------------------------------------------------------------------------------------
% opts (all optional):
%   .cols        {1 x nCells} the track columns to write for each cell (default: every track). A cell
%                given no columns is skipped.
%   .exclusions  a cs_track_exclusions list: tracks rejected by hand are left out
%   .condition   {1 x nCells} or string array: each cell's condition, written on every row
% info: .files (cellstr), .nCells, .nTracks, .nLoc, .summary (the summary file)
% Time: t_s is the real time of each localization when the build has it (T.tSec: a frame-times file,
% or frame x dt from Tool 1), otherwise frame x T.frameInterval.
if nargin < 3 || ~isstruct(opts), opts = struct(); end
if ~isfolder(outDir), mkdir(outDir); end
n = numel(Tracks);
cols = getf_(opts, 'cols', []); cond = getf_(opts, 'condition', []);
ex = getf_(opts, 'exclusions', []);
info = struct('files', {{}}, 'nCells', 0, 'nTracks', 0, 'nLoc', 0, 'summary', '');
sumCell = strings(0, 1); sumCond = strings(0, 1); sumTr = zeros(0, 1); sumLoc = zeros(0, 1);
for k = 1:n
    T = Tracks(k); M = T.matrix;
    if size(M, 3) < 3 || isempty(M), continue; end
    nT = size(M, 2);
    if iscell(cols), c = cols{k}; else, c = 1:nT; end
    c = c(:)'; c = c(c >= 1 & c <= nT);
    if ~isempty(ex) && exist('cs_track_exclusions', 'file')
        c = c(~arrayfun(@(j) cs_track_exclusions('has', ex, T.file, srcCol_(T, j)), c));
    end
    if isempty(c), continue; end
    [~, base] = fileparts(char(T.file));
    cn = ""; if ~isempty(cond), cn = string(cond(k)); end
    X = M(:, c, 2); ok = isfinite(X);
    [r, j] = find(ok);                                   % column by column: track order, then time
    full = sub2ind([size(M, 1) nT], r, c(j)');           % into the whole cell
    F = M(:, :, 1); Xa = M(:, :, 2); Ya = M(:, :, 3);
    tbl = table(repmat(string(base), numel(r), 1), repmat(cn, numel(r), 1), c(j)', ...
        'VariableNames', {'cell', 'condition', 'track'});
    tid = nan(1, nT); if isfield(T, 'trackIDs') && numel(T.trackIDs) == nT, tid = T.trackIDs(:)'; end
    tbl.track_id = tid(c(j))';
    tbl.frame = F(full); tbl.x_um = Xa(full); tbl.y_um = Ya(full);
    dt = 1; if isfield(T, 'frameInterval') && ~isempty(T.frameInterval), dt = T.frameInterval; end
    if isfield(T, 'tSec') && isequal(size(T.tSec), size(F)), tbl.t_s = T.tSec(full);
    else, tbl.t_s = tbl.frame * dt; end
    tbl = movevars(tbl, 't_s', 'After', 'frame');
    if isfield(T, 'Dt') && isequal(size(T.Dt), size(F)), tbl.D_um2_s = T.Dt(full); end
    if isfield(T, 'confined') && isequal(size(T.confined), size(F)), tbl.confined = double(T.confined(full)); end
    if isfield(T, 'geoStep') && isequal(size(T.geoStep), size(F)), tbl.er_step_um = T.geoStep(full); end
    for key = {'mito', 'er'}
        try
            [d, have] = cs_channel_dist(T, key{1}, 'tracked');
            if have && numel(d) == numel(F), tbl.([key{1} '_dist_um']) = d(full); end
        catch
        end
    end
    if isfield(T, 'intens') && size(T.intens, 1) == size(F, 1) && size(T.intens, 2) == nT && size(T.intens, 3) >= 3
        I = T.intens;
        tbl.mean_int = I(full); tbl.max_int = I(full + numel(F)); tbl.total_int = I(full + 2 * numel(F));
    end
    f = fullfile(outDir, [base '_tracks.csv']);
    writetable(tbl, f);
    info.files{end+1} = f; info.nCells = info.nCells + 1;
    info.nTracks = info.nTracks + numel(c); info.nLoc = info.nLoc + height(tbl);
    sumCell(end+1, 1) = base; sumCond(end+1, 1) = cn; sumTr(end+1, 1) = numel(c); sumLoc(end+1, 1) = height(tbl); %#ok<AGROW>
end
info.summary = fullfile(outDir, 'tracks_summary.csv');
writetable(table(sumCell, sumCond, sumTr, sumLoc, 'VariableNames', {'cell', 'condition', 'n_tracks', 'n_localizations'}), info.summary);
end

function s = srcCol_(T, j)
% The track's column in the ORIGINAL build (a subset numbers its tracks from 1; .srcCols maps back).
s = j; if isfield(T, 'srcCols') && numel(T.srcCols) >= j, s = T.srcCols(j); end
end

function v = getf_(s, f, d)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
