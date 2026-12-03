function spt_noise_reduction_smoke()
%SPT_NOISE_REDUCTION_SMOKE  The noise-reduced view keeps detected spots, removes everything else, and
%the player's contrast and view controls work.
%
% WHAT IS ASSERTED, on a synthetic movie (offset 100, a broad haze, camera noise, three detected
% spots and one spot that is NOT in the detections):
%   1. ONE FRAME: the detected spots keep most of their brightness; the undetected spot, the haze
%      and the noise far from any detection become exactly 0.
%   2. THE WHOLE MOVIE: spt_noise_reduction writes a float stack with the same page count, a
%      settings file and a playable preview, from a detections struct or from a spots table alike.
%   3. THE PLAYER: Auto gives a usable range, typed levels are kept, the spots-only view shows zero
%      away from the spots, and Save noise-reduced writes the files.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

rng(3); H = 64; W = 64; nF = 30; px = 0.1; amp = 400; sig = 1.2;
[X, Y] = meshgrid(1:W, 1:H);
spot = @(cx, cy) amp * exp(-((X - cx).^2 + (Y - cy).^2) / (2 * sig^2));
haze = 300 * exp(-((X - 20).^2 + (Y - 40).^2) / (2 * 15^2));              % a broad out-of-focus glow
det = [16 16; 40 20; 30 45];                                             % detected, every frame
hidden = [50 50];                                                        % a real spot NOT detected
d = fullfile(tempdir, sprintf('spt_nr_%d', feature('getpid'))); if isfolder(d), rmdir(d, 's'); end
mkdir(d); cleanup = onCleanup(@() rmdir(d, 's'));
mov = fullfile(d, 'cell_spt.tif');
for f = 1:nF
    I = 100 + haze + spot(det(1,1), det(1,2)) + spot(det(2,1), det(2,2)) + spot(det(3,1), det(3,2)) ...
        + spot(hidden(1), hidden(2)) + 12 * randn(H, W);
    if f == 1, imwrite(uint16(I), mov); else, imwrite(uint16(I), mov, 'WriteMode', 'append'); end
end

%% (1) one frame -----------------------------------------------------------------------------------
I = double(imread(mov, 5)) - 100;
out = spt_nr_frame(I, det, px);
for k = 1:3
    peak = out(det(k,2), det(k,1));
    assert(peak > 0.6 * amp, 'detected spot %d should keep its brightness, got %.0f of %.0f', k, peak, amp);
end
assert(out(hidden(2), hidden(1)) == 0, 'a spot that was not detected must not be shown');
far = true(H, W);
for k = 1:3, far(hypot(X - det(k,1), Y - det(k,2)) <= 8) = false; end   % the window is cut at 3 sigma = 5 px square
assert(all(out(far) == 0), 'everything more than 8 px from a detection must be 0 (haze and noise removed)');
fprintf('(1) detected spots kept (%.0f-%.0f of %d), undetected spot and background are 0\n', ...
    min(out(sub2ind([H W], det(:,2), det(:,1)))), max(out(sub2ind([H W], det(:,2), det(:,1)))), amp);

%% (2) the whole movie ---------------------------------------------------------------------------
sp = struct('frame', repelem((0:nF-1)', 3), 'x', repmat(det(:,1), nF, 1), 'y', repmat(det(:,2), nF, 1));
o1 = fullfile(d, 'a'); info = spt_noise_reduction(mov, sp, struct('pxUm', px, 'outDir', o1, 'preview', true));
assert(isfile(info.outTif) && isfile(info.settingsFile) && isfile(info.previewFile), 'all three files should be written');
assert(numel(imfinfo(info.outTif)) == nF, 'the stack should keep every page');
p5 = imread(info.outTif, 5);
assert(isa(p5, 'single') && p5(hidden(2), hidden(1)) == 0 && p5(det(1,2), det(1,1)) > 0.6 * amp, ...
    'the written page should be the noise-reduced frame');
assert(abs(info.offset - 100) < 30, 'the camera offset should be found near 100, got %.1f', info.offset);
vr = VideoReader(info.previewFile); assert(vr.NumFrames == nF, 'the preview should have every frame'); clear vr
T = table(repelem((0:nF-1)', 3), (repmat(det(:,1), nF, 1) - 1) * px, (repmat(det(:,2), nF, 1) - 1) * px, ...
          'VariableNames', {'FRAME', 'X_um', 'Y_um'});
info2 = spt_noise_reduction(mov, T, struct('pxUm', px, 'outDir', fullfile(d, 'b')));
assert(isequal(imread(info2.outTif, 5), p5), 'a spots table should give the same result as the struct');
fprintf('(2) stack (%d pages), settings and preview written; white level %.0f; offset %.0f\n', nF, info.white, info.offset);

%% (3) the player -------------------------------------------------------------------------------
fig = uifigure('Visible', 'off'); figClean = onCleanup(@() delete(fig));
ctl = spt_track_movie(fig);
R = struct('sptPath', mov, 'base', 'cell_spt', 'pxUm', px, 'outDir', d, ...
           'x', sp.x, 'y', sp.y, 'frame', sp.frame, 'trackId', repmat((1:3)', nF, 1));
ctl.load(R, 1:3); ctl.stop();
L = ctl.levels(); assert(all(isfinite(L)) && L(2) > L(1), 'Auto should give a usable black/white range');
ctl.setLevels([150 900]); assert(isequal(ctl.levels(), [150 900]), 'typed levels should be kept');
im = findobj(ctl.axes, 'Type', 'image'); raw = double(im.CData(:,:,1));
ctl.setView('nr'); ctl.stop();
L2 = ctl.levels(); assert(L2(1) == 0 && L2(2) > 0, 'the spots-only view should be black at 0');
nr = double(im.CData(:,:,1));
assert(all(nr(far) == 0) && any(raw(far) > 0), 'the spots-only view should be black away from the spots');
assert(nr(det(1,2), det(1,1)) > 0.5, 'and show the detected spots');
ok = ctl.saveNR(fullfile(d, 'c'));
assert(ok && isfile(fullfile(d, 'c', 'cell_spt_nr.tif')), 'Save noise-reduced should write the stack');
ctl.stop();
fprintf('(3) player: Auto [%.0f %.0f], typed levels kept, spots-only view black off the spots, save works\n', L(1), L(2));
fprintf('\nNOISE-REDUCTION SMOKE PASSED.\n');
end
