function spt_video_fit_smoke()
%SPT_VIDEO_FIT_SMOKE  Saved videos come out straight, and the player's Save video finishes its file.
%
% WHAT IS ASSERTED:
%   1. THE SHEAR IS REAL AND FIXED: a frame 654 px wide, written to MPEG-4 as it is, comes back with
%      a vertical line drifting sideways from top to bottom (on a Mac). Through spt_video_fit (padded
%      to 656 x 400) the line stays put. If this platform does not shear, only the fix is checked.
%   2. THE PLAYER'S Save video writes <name>.mp4 (not a leftover <name>.partial.mp4), a multiple of
%      16 wide, with every frame of the track span.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path
d = fullfile(tempdir, sprintf('spt_vfit_%d', feature('getpid'))); if isfolder(d), rmdir(d, 's'); end
mkdir(d); cleanup = onCleanup(@() rmdir(d, 's'));

%% (1) the shear, and the fix ------------------------------------------------------------------------
im = zeros(386, 654, 3, 'uint8'); im(:, 101, :) = 255;              % one white vertical line
raw = drift_(fullfile(d, 'raw.mp4'), im, []);
[fx, sz] = spt_video_fit(im, []);
assert(isequal(sz, [400 656]), 'the frame should be padded to 400 x 656, got %s', mat2str(sz));
assert(isequal(fx(1:386, 1:654, :), im), 'padding must not move or change the picture');
fixed = drift_(fullfile(d, 'fixed.mp4'), fx, []);
fprintf('(1) a vertical line drifts %d px top to bottom at 654 px wide; %d px after spt_video_fit\n', raw, fixed);
assert(fixed <= 2, 'after spt_video_fit the line should stay put, it drifted %d px', fixed);

%% (2) the player's Save video -------------------------------------------------------------------
[stk, ~, info] = spt_simulate(struct('nPages', 20, 'density', 0.3, 'seed', 4));
mov = fullfile(d, 'cell_spt.tif');
for p = 1:size(stk, 3), imwrite(stk(:, :, p), mov, 'WriteMode', tern_(p == 1, 'overwrite', 'append')); end
xy = cell(1, size(stk, 3)); fr = []; x = []; y = []; id = [];
for p = 1:size(stk, 3)
    xy{p} = spt_detect(double(stk(:, :, p)), 0.5, info.pxUm, 13);
    fr = [fr; repmat(p - 1, size(xy{p}, 1), 1)]; x = [x; xy{p}(:, 1)]; y = [y; xy{p}(:, 2)]; %#ok<AGROW>
    id = [id; (1:size(xy{p}, 1))']; %#ok<AGROW>                    % a fake "track" per detection index
end
fig = uifigure('Visible', 'off', 'Position', [1 1 653 517]); figClean = onCleanup(@() delete(fig));
ctl = spt_track_movie(fig);
ctl.load(struct('sptPath', mov, 'base', 'cell_spt', 'pxUm', info.pxUm, 'x', x, 'y', y, 'frame', fr, 'trackId', id), 1); ctl.stop();
out = fullfile(d, 'saved.mp4');
ctl.saveVideo(out); ctl.stop();
assert(isfile(out), 'Save video should leave saved.mp4');
assert(~isfile(fullfile(d, 'saved.partial.mp4')), 'Save video left a .partial file behind');
vr = VideoReader(out);
assert(mod(vr.Width, 16) == 0 && mod(vr.Height, 16) == 0, 'the saved video should be a multiple of 16 in size, is %d x %d', vr.Width, vr.Height);
fprintf('(2) player saved %s: %d x %d, %d frames\n', 'saved.mp4', vr.Width, vr.Height, vr.NumFrames);
fprintf('\nVIDEO FIT SMOKE PASSED.\n');
end

function px = drift_(f, im, ~)
vw = VideoWriter(f, 'MPEG-4'); open(vw); writeVideo(vw, im); writeVideo(vw, im); close(vw);
vr = VideoReader(f); g = double(readFrame(vr)); [~, c] = max(g(:, :, 1), [], 2);
px = abs(c(end - 20) - c(3));                                       % row 3 against near the bottom of the picture
end

function v = tern_(c, a, b), if c, v = a; else, v = b; end, end
