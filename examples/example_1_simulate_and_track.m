%% EXAMPLE 1 - Simulate a movie, find the spots, link them two ways, and check the result
%
% Run this ONE SECTION AT A TIME. A section starts with a line beginning %%. Click inside a section
% and press Ctrl+Enter (Cmd+Enter on a Mac), or use "Run Section" in the Editor tab. Read the
% comments of each section before you run it, and look at what it prints or draws.
%
% You need no data of your own: the movie is simulated, so the right answer is known and every
% step can be checked against it.
%
% Before the first run in a MATLAB session, tell MATLAB where the toolkit is:
%     addpath('/path/to/SPTinMatlab')    % the folder holding spt_setup.m
%     spt_setup
%
% Takes about half a minute in all.

%% 1. Make a movie whose answer is known
% spt_simulate makes a fake SPT movie. Its options go in a STRUCT: one variable holding named
% fields, written struct('name', value, 'name', value, ...). Options you leave out keep defaults.
opts = struct('nPages',  200, ...       % 200 frames
              'cycle',   [200 0], ...   % no placeholder pages (see spt_simulate if you have them)
              'density', 0.3, ...       % 0.3 molecules per um^2 visible in each frame
              'D',       [0.05 1.0], ...% two kinds of molecule, slow and fast (um^2/s)
              'pD',      [0.5 0.5], ... % half of each
              'seed',    1);            % the same random numbers every run, so results repeat
[movie, truth, info] = spt_simulate(opts);
% movie : a 3-D array of numbers, height x width x frames - the same as a TIFF movie read in
% truth : a TABLE, one row per molecule per frame: where that molecule really was
% info  : a struct; info.pxUm is the pixel size (um), info.dtS the time between frames (s)
disp(size(movie))
disp(head(truth))           % the first 8 rows. Columns: id, page (= frame), x, y (pixels), D, ...

%% 2. Look at one frame
figure; imagesc(movie(:, :, 1)); axis image; colormap gray; colorbar
title('Frame 1 of the simulated movie')
% The bright blobs are molecules: blurred, noisy, on an uneven background, as a real camera sees them.

%% 3. Find the spots in that frame
% spt_detect returns one ROW per spot: [x y quality]. x is the image column and y the row, in pixels,
% to a fraction of a pixel. quality = how strongly the spot stands out of the background.
frame1 = double(movie(:, :, 1));            % double(): calculations need decimals, not integers
spots  = spt_detect(frame1, 0.5, info.pxUm, 13);   % spots 0.5 um across; keep quality >= 13
fprintf('found %d spots in frame 1\n', size(spots, 1));
hold on; plot(spots(:, 1), spots(:, 2), 'ro', 'MarkerSize', 10); hold off
% Try it: change the threshold 13 to 8, then to 25, and run this section again. Which spots appear
% or disappear? A threshold too low finds noise; too high misses dim molecules.

%% 4. Find the spots in every frame
% The trackers want a CELL ARRAY: a list whose elements can each hold something different. Here
% element t holds frame t's spots. dets{t} (curly braces) gets that matrix out.
nFrames = size(movie, 3);
dets = cell(1, nFrames);
for t = 1:nFrames
    dets{t} = spt_detect(double(movie(:, :, t)), 0.5, info.pxUm, 13);
end
spotsPerFrame = cellfun(@(d) size(d, 1), dets);     % cellfun applies a function to every element
fprintf('%d spots in all, %.0f per frame\n', sum(spotsPerFrame), mean(spotsPerFrame));

%% 5. How well did detection do?
% Because the movie is simulated we can check: spt_track_score matches each spot to the nearest real
% molecule (within 2 pixels). recall = share of the real molecules that were found; precision =
% share of the spots that are real molecules.
S = spt_track_score({}, info.pxUm, dets, truth);
fprintf('single-frame detection: found %.0f%% of molecules, %.1f%% of spots real, %.0f nm off on average\n', ...
    100 * S.detRecall, 100 * S.detPrecision, S.locRmsNm);

%% 6. Multi-frame detection finds more of the dim molecules
% Part 1 (spt_detect_mf) takes candidates down to 0.7 x the threshold; part 2 (spt_hysteresis) keeps
% a weak one only if the frame before or after has a spot right there. Noise does not repeat.
detsMF = cell(1, nFrames); force = cell(1, nFrames);
for t = 1:nFrames
    [detsMF{t}, ~, force{t}] = spt_detect_mf(double(movie(:, :, t)), 0.5, info.pxUm, 13);
end
keep = spt_hysteresis(detsMF, 13, struct('pxUm', info.pxUm, 'force', {force}));
for t = 1:nFrames
    detsMF{t} = detsMF{t}(keep{t}, :);       % keep only the rows (spots) marked true
end
S2 = spt_track_score({}, info.pxUm, detsMF, truth);
fprintf('multi-frame detection:  found %.0f%% of molecules, %.1f%% of spots real\n', ...
    100 * S2.detRecall, 100 * S2.detPrecision);

%% 7. Link the spots into tracks, two ways
% (a) LAP: link each spot to the nearest one in the next frame, up to 0.8 um away; then join a track
%     to one that starts up to 1 missed frame later, within 1.4 um. There is no ER in this movie,
%     so the ER inputs are {} (nothing), false, and 'euclid' (plain distance).
tracksLAP = spt_track(detsMF, {}, 0.8, 1.4, 1, info.pxUm, false, 3, 'euclid');
% (b) the motion model: each track learns how fast its molecule moves, and a track may end
tracksMM = spt_track_mc(detsMF, info.pxUm, info.dtS, struct('linkUm', 0.8, 'maxGap', 1));
fprintf('LAP made %d tracks, the motion model %d\n', numel(tracksLAP), numel(tracksMM));
% Each track is a matrix with one row per spot: [frame x y quality]. The first one:
disp(tracksMM{1})

%% 8. Which tracks are right?
% A link is WRONG when it joins two different real molecules. The simulation knows which is which.
sL = spt_track_score(tracksLAP, info.pxUm, detsMF, truth);
sM = spt_track_score(tracksMM,  info.pxUm, detsMF, truth);
fprintf('wrong links:  LAP %d of %d (%.1f%%)    motion model %d of %d (%.1f%%)\n', ...
    sL.wrongLinks, sL.wrongLinks + sL.rightLinks, 100 * (1 - sL.linkPrecision), ...
    sM.wrongLinks, sM.wrongLinks + sM.rightLinks, 100 * (1 - sM.linkPrecision));
fprintf('tracks of 5+ spots with no wrong link:  LAP %.0f%%    motion model %.0f%%\n', ...
    100 * sL.switchFree, 100 * sM.switchFree);

%% 9. Draw the tracks
figure
for k = 1:2
    subplot(1, 2, k)
    imagesc(max(movie, [], 3)); axis image; colormap gray; hold on   % each pixel's brightest value
    if k == 1, tr = tracksLAP; name = 'LAP'; else, tr = tracksMM; name = 'motion model'; end
    for i = 1:numel(tr)
        plot(tr{i}(:, 2), tr{i}(:, 3), '-', 'LineWidth', 1)          % column 2 = x, column 3 = y
    end
    hold off; title(sprintf('%s: %d tracks', name, numel(tr)))
end

%% 10. Watch the difference
% A side-by-side video of the two trackers on a busier simulated movie, with wrong links in red:
%     spt_motion_movie('lap_vs_motion.mp4')
% And four figures explaining how the motion model decides:
%     spt_motion_demo
