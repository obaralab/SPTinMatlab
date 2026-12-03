function spt_orientation_smoke()
%SPT_ORIENTATION_SMOKE  Positions and maps are oriented as Fiji shows the raw movie: x = column to the
%right, y = row DOWNWARD, origin at the top-left.
%
% WHAT IS ASSERTED, on a movie that is wider than it is tall (so a swapped x and y cannot pass):
%   1. TOOL 1's POSITIONS: a spot at column 20, row 45 of the image is written at X_um/px + 1 = 20,
%      Y_um/px + 1 = 45; a molecule moving DOWN the image (row increasing) has Y increasing.
%   2. TOOL 3's TRACK MAP shows y downward (YDir reverse), with that molecule's track running down.
% The Refine editor's orientation is checked in spt_refine_tools_smoke.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

H = 64; W = 96; nF = 30; px = 0.1; [X, Y] = meshgrid(1:W, 1:H); rng(1);
spot = @(cx, cy) 600 * exp(-((X - cx).^2 + (Y - cy).^2) / (2 * 1.3^2));
proj = fullfile(tempdir, sprintf('spt_orient_%d', feature('getpid')));
if isfolder(proj), rmdir(proj, 's'); end
mkdir(fullfile(proj, 'spt')); mkdir(fullfile(proj, 'tracks')); mkdir(fullfile(proj, 'analysis'));
cleanup = onCleanup(@() rmdir(proj, 's'));
mov = fullfile(proj, 'spt', 'cellA_spt.tif');
for f = 1:nF
    I = 100 + spot(20, 45) + spot(70, 10 + (f - 1) * 40 / (nF - 1)) + 8 * randn(H, W);   % still spot; one moving DOWN
    imwrite(uint16(I), mov, 'WriteMode', tern_(f == 1, 'overwrite', 'append'));
end

%% (1) Tool 1's positions ------------------------------------------------------------------------
cel = struct('spt', mov, 'erSeg', '', 'mitoSeg', '', 'key', 'cellA', 'diamUm', 0.5, 'thrAbs', 100);
prm = struct('pxUm', px, 'dtS', 0.05, 'linkUm', 0.8, 'gapUm', 1.4, 'maxGap', 1, 'lambda', 3, 'useEr', false);
R = spt_process_cell(cel, prm);
spt_write_outputs(R, fullfile(proj, 'tracks'));
S = readtable(fullfile(proj, 'tracks', 'cellA_spt_spots.csv'));
col = S.X_um / px + 1; row = S.Y_um / px + 1;
still = hypot(col - 20, row - 45) < 2;
assert(nnz(still) >= nF - 2, 'the still spot at column 20, row 45 should be found there in every frame (found %d)', nnz(still));
fprintf('(1) still spot: column %.2f, row %.2f (true 20, 45)\n', median(col(still)), median(row(still)));
mv = abs(col - 70) < 2;
fr = S.FRAME(mv); rw = row(mv);
assert(corr(fr, rw) > 0.95, 'the molecule moving DOWN the image should have Y increasing with time');
fprintf('    moving spot: row %.0f at frame 0 -> %.0f at the end (true 10 -> 50)\n', min(rw), max(rw));

%% (2) Tool 3's track map --------------------------------------------------------------------------
Tracks = TrackImporter_direct(fullfile(proj, 'tracks'), 'Save', false, 'Verbose', false);
save(fullfile(proj, 'analysis', 'TrackStruct.mat'), 'Tracks', '-v7.3');
fA = spt_analyze_app('analysis'); fA.Visible = 'off'; figGuard = onCleanup(@() delete(fA));
pe = findobj(fA, 'Type', 'uieditfield');
for q = 1:numel(pe)
    if contains(lower(string(pe(q).Placeholder)), 'project')
        pe(q).Value = proj; cb = pe(q).ValueChangedFcn; if ~isempty(cb), cb(pe(q), struct('Value', proj)); end
    end
end
drawnow; fA.UserData.loadTracksFile(fullfile(proj, 'analysis', 'TrackStruct.mat')); drawnow;
axs = findobj(fA, 'Type', 'axes');
map = axs(arrayfun(@(a) contains(lower(char(strjoin(string(a.Title.String), ' '))), 'tracks (click'), axs));
assert(~isempty(map), 'Tool 3''s track map not found');
assert(strcmp(map(1).YDir, 'reverse'), 'Tool 3''s track map must show y downward like Fiji, is %s', map(1).YDir);
fprintf('(2) Tool 3 track map: YDir %s\n', map(1).YDir);
fprintf('\nORIENTATION SMOKE PASSED.\n');
end

function v = tern_(c, a, b), if c, v = a; else, v = b; end, end
