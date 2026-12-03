%% EXAMPLE 2 - Track one real cell from the command line, and look at the result
%
% This does what the Track app's "Run this cell" button does, one step at a time, so you can see
% and change each part. Run it ONE SECTION AT A TIME (Ctrl+Enter / Cmd+Enter in a section).
%
% You need a project folder laid out the way the apps expect (see docs/GETTING_STARTED.md):
%     MyExperiment/spt/        the movies
%     MyExperiment/er_seg/     the ER masks
%     MyExperiment/mito_seg/   the mitochondria masks
%
% Before the first run in a MATLAB session:
%     addpath('/path/to/SPTinMatlab'); spt_setup

%% 0. Where your data is - CHANGE THIS LINE
projectFolder = '/path/to/MyExperiment';
if ~isfolder(projectFolder)
    error('Change projectFolder at the top of this script to your own project folder.');
end

%% 1. Pair each movie with its masks
% spt_match pairs files by name: everything except the channel ending must be the same.
cells = spt_match(fullfile(projectFolder, 'spt'), fullfile(projectFolder, 'er_seg'), ...
                  fullfile(projectFolder, 'mito_seg'), '');
fprintf('%d cells found:\n', numel(cells));
disp({cells.key}')                         % the name of every cell
c = cells(1);                              % work on the first one
fprintf('\nthis cell:\n  movie %s\n  ER    %s\n  mito  %s\n', c.spt, c.erSeg, c.mitoSeg);

%% 2. The settings
% The pixel size and frame interval are read from the movie's own file when it has them.
cal = spt_tiff_calib(c.spt);
pxUm = cal.pixUm; dtS = cal.dt_s;
if ~isfinite(pxUm), pxUm = 0.1079; warning('no pixel size in the file: using %.4f um', pxUm); end
if ~isfinite(dtS),  dtS  = 0.0201; warning('no frame interval in the file: using %.4f s', dtS); end
fprintf('pixel %.4f um, frame interval %.4f s\n', pxUm, dtS);

prm = struct( ...
    'pxUm',      pxUm, ...
    'dtS',       dtS, ...
    'linkUm',    0.8, ...           % furthest a molecule may move between frames (um)
    'gapUm',     1.4, ...           % LAP only: furthest across a gap (um)
    'maxGap',    2, ...             % missed frames a track may bridge
    'lambda',    3, ...             % 'penalty' mode only
    'useEr',     true, ...
    'linkMode',  'geodesic', ...    % links must stay on the ER
    'linker',    'motion', ...      % the motion model (spt_track_mc)
    'pKeep',     0.9999, ...        % how readily a track ends: 'Balanced' in the app
    'detMode',   'spacetime', ...   % multi-frame detection
    'maxFrames', 300);              % ONLY the first 300 frames, to be quick. Remove for the real run.
c.diamUm  = 0.5;                    % spot diameter (um)
c.keepPct = 6;                      % threshold: keep the strongest 6% of candidate spots

%% 3. Run it (about a minute for 300 frames)
R = spt_process_cell(c, prm);
fprintf('%d spots, %d tracks, threshold %.1f\n', numel(R.x), R.nTracks, R.thrUsed);
% R is a struct. Every spot is one row of R.x, R.y, R.frame, R.trackId, ... Try:  R.trackId(1:20)

%% 4. Save it in the standard format - to a NEW folder, so nothing you already have is replaced
outFolder = fullfile(projectFolder, 'tracks_example');
[csvFile, xmlFile] = spt_write_outputs(R, outFolder);
fprintf('wrote\n  %s\n  %s\n', csvFile, xmlFile);

%% 5. Read it back as a table, and look at it
T = readtable(csvFile);
disp(head(T))                            % one row per spot; TRACK_ID is empty (NaN) if untracked
tracked = ~isnan(T.TRACK_ID);
fprintf('%.0f%% of spots are in a track\n', 100 * mean(tracked));
% How long are the tracks? groupcounts counts the rows of each track.
len = groupcounts(T.TRACK_ID(tracked));
figure; histogram(len, 0:5:max(len) + 5); set(gca, 'YScale', 'log')
xlabel('track length (spots)'); ylabel('number of tracks')

%% 6. Draw the long tracks over the first frame and the ER
img = double(imread(c.spt, 1));
er  = spt_load_seg(c.erSeg, 1);
figure; imagesc(img); axis image; colormap gray; hold on
visboundaries(er(:, :, 1), 'Color', 'c', 'LineWidth', 0.5);      % the ER outline
ids = unique(T.TRACK_ID(tracked));
for k = 1:numel(ids)
    r = T.TRACK_ID == ids(k);
    if nnz(r) < 30, continue; end                                  % only tracks of 30+ spots
    plot(T.X_um(r) / pxUm + 1, T.Y_um(r) / pxUm + 1, '-', 'LineWidth', 1)   % um -> pixels
end
hold off; title('tracks of 30+ spots, over frame 1 and the ER outline')

%% 7. Are the linking settings right for this cell?
% spt_link_sweep tries several link distances and max gaps on a simulation made to look like this
% cell, where the right answer is known, and ranks them. About a minute.
S = spt_link_sweep(csvFile, pxUm, dtS, struct('linkUm', [0.5 0.8 1.2], 'maxGap', [1 2]));
disp(S.best)
