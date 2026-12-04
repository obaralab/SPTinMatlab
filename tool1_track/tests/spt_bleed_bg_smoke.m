function spt_bleed_bg_smoke()
%SPT_BLEED_BG_SMOKE  The leak subtraction removes an organelle's lobes from the contaminated frames,
%keeps the molecules, and leaves the clean frames and a default run exactly as they were.
%
% THE PROBLEM. In a two-colour movie the mitochondria leak into every second frame of one particle
% channel. Their lobes are ROUND at the spot scale, so the shape and size gates keep them, and they
% are bright, so every threshold keeps them. The linker then joins real molecules passing by to the
% lobes, and tracks near the mitochondria break or wander onto them.
%
% WHAT IS ASSERTED, on a simulated movie (spt_simulate) with static lobes added to the EVEN frames:
%   1. THE FIXTURE: without the subtraction the lobes are detected on most even frames.
%   2. THE LOBES GO: with 'median', detections on the lobes (and on no molecule) fall to under a
%      tenth of that.
%   3. THE MOLECULES STAY: molecules away from the lobes are found on the even frames as often as
%      without it (at least 95% as many hits).
%   4. CLEAN FRAMES UNTOUCHED: the odd frames come back as they went in, with no multiplier.
%   5. MULTI-FRAME GATE: a candidate that clears the threshold but not the raised one is marked as
%      needing a partner in the next or previous frame.
%   6. THE RUN: spt_process_cell with prm.bleedBg = 'median' finds fewer spots on the lobes; without
%      it the result has no bleedBg field and the detections are the ones an explicit 'off' gives;
%      the settings file records the option only when it ran.
% Synthetic data in tempdir; reads no real dataset.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

H = 128; W = 128; nP = 300; thr = 13; diam = 0.5;
[stk, truth, info] = spt_simulate(struct('H', H, 'W', W, 'nPages', nP, 'cycle', [nP 0], ...
    'seed', 4, 'density', 0.25));
px = info.pxUm;
% the leak: round lobes, still, on the even frames, with their own shot noise
rng(11);
lobes = [30 30; 30 95; 64 64; 95 30; 95 95; 64 20];
[X, Y] = meshgrid(1:W, 1:H);
leak = zeros(H, W);
for k = 1:size(lobes, 1), leak = leak + 250 * exp(-((X - lobes(k,1)).^2 + (Y - lobes(k,2)).^2) / (2 * 2.2^2)); end
stk = double(stk);
for p = 2:2:nP, stk(:,:,p) = stk(:,:,p) + leak + sqrt(leak) .* randn(H, W); end
stk = uint16(max(stk, 0));

readPage = @(p) stk(:,:,p);
isB = mod(1:nP, 2) == 0;
BG = spt_bleed_bg('init', readPage, 1:nP, isB);

nearLobe = @(xy) min(hypot(xy(:,1) - lobes(:,1)', xy(:,2) - lobes(:,2)'), [], 2);
lobeHits = [0 0]; molHits = [0 0]; nEven = 0;
for t = 2:2:nP
    raw = double(stk(:,:,t)); nEven = nEven + 1;
    tr = truth(truth.page == t, :);
    far = tr(min(hypot(tr.x - lobes(:,1)', tr.y - lobes(:,2)'), [], 2) > 7, :);
    for v = 1:2
        img = raw; mult = [];
        if v == 2, [img, mult, BG] = spt_bleed_bg('frame', BG, t, raw); end
        [xy, shp] = spt_detect(img, diam, px, thr);
        xy = spt_bleed_bg('gate', xy, shp, [], mult, thr, []);
        if isempty(xy), continue; end
        dMol = inf(size(xy, 1), 1);
        if ~isempty(tr), dMol = min(hypot(xy(:,1) - tr.x', xy(:,2) - tr.y'), [], 2); end
        lobeHits(v) = lobeHits(v) + nnz(nearLobe(xy) < 2.5 & dMol > 2);
        if ~isempty(far)
            molHits(v) = molHits(v) + nnz(min(hypot(far.x - xy(:,1)', far.y - xy(:,2)'), [], 2) < 1.5);
        end
    end
end
fprintf('even frames: lobe detections per frame %.2f -> %.2f; molecules away from lobes found %d -> %d\n', ...
    lobeHits(1)/nEven, lobeHits(2)/nEven, molHits(1), molHits(2));
assert(lobeHits(1)/nEven >= 0.5*size(lobes,1), ...
    'the fixture does not exercise the problem: only %.2f lobe detections per even frame', lobeHits(1)/nEven);
assert(lobeHits(2) <= 0.1*lobeHits(1), 'the lobes survived: %d of %d detections left', lobeHits(2), lobeHits(1));
assert(molHits(2) >= 0.95*molHits(1), 'molecules away from the lobes were lost: %d -> %d', molHits(1), molHits(2));
fprintf('the lobes go, the molecules away from them stay\n');

% (4) clean frames
raw = double(stk(:,:,7));
[img, mult] = spt_bleed_bg('frame', BG, 7, raw);
assert(isequal(img, raw) && isempty(mult), 'a clean frame was changed');
[xy, shp] = spt_detect(raw, diam, px, thr);
[xy2, shp2] = spt_bleed_bg('gate', xy, shp, [], [], thr, []);
assert(isequal(xy, xy2) && isequal(shp, shp2), 'the gate changed a frame with no multiplier');
fprintf('clean frames come back unchanged\n');

% (5) the multi-frame gate
mult = ones(H, W); mult(60:68, 60:68) = 2;
xy = [64 64 1.5*thr; 64 64 0.8*thr*2; 20 20 0.8*thr; 64 64 0.5*thr];
[xyG, ~, fG] = spt_bleed_bg('gate', xy, zeros(4, 4), false(4, 1), mult, thr, 0.7);
assert(size(xyG, 1) == 3 && isequal(fG(:)', [true true true]), ...
    'multi-frame gate: expected 3 kept, all needing a partner (q below thr x mult)');
fprintf('multi-frame gate: candidates under the raised threshold need a partner\n');

% (6) the run
root = fullfile(tempdir, sprintf('spt_bleedbg_%d', feature('getpid')));
if isfolder(root), rmdir(root, 's'); end
mkdir(root); cleanup = onCleanup(@() rmdir(root, 's'));
sptPath = fullfile(root, 'sim_spt.tif');
for p = 1:nP, imwrite(stk(:,:,p), sptPath, 'WriteMode', tern_(p == 1, 'overwrite', 'append')); end
cel = struct('spt', sptPath, 'erSeg', '', 'mitoSeg', '', 'key', 'sim', 'diamUm', diam, 'thrAbs', thr);
prm = struct('linkUm', 0.8, 'gapUm', 1.4, 'maxGap', 1, 'lambda', 3, 'pxUm', px, 'dtS', info.dtS, ...
             'linkMode', 'euclid', 'useEr', false, 'bleedFrames', 'even');
R0 = spt_process_cell(cel, prm);
pOff = prm; pOff.bleedBg = 'off'; ROff = spt_process_cell(cel, pOff);
pOn = prm; pOn.bleedBg = 'median'; ROn = spt_process_cell(cel, pOn);
assert(~isfield(R0, 'bleedBg') && ~isfield(ROff, 'bleedBg'), 'a run without the option records it');
assert(isequal(R0.x, ROff.x) && isequal(R0.y, ROff.y) && isequaln(R0.trackId, ROff.trackId), ...
    'bleedBg ''off'' is not the default detection');
assert(isfield(ROn, 'bleedBg') && strcmp(ROn.bleedBg, 'median'), 'the run did not record bleedBg');
onLobe = @(R) nnz(mod(R.frame, 2) == 1 & nearLobe([R.x R.y]) < 2.5);   % px; FRAME 0-based, so odd = even t
fprintf('run: spots on the lobes (even frames) %d -> %d\n', onLobe(R0), onLobe(ROn));
assert(onLobe(ROn) <= 0.25*onLobe(R0), 'the run kept the lobes: %d -> %d', onLobe(R0), onLobe(ROn));
spt_write_settings(root, 'off', cel, prm, R0);
spt_write_settings(root, 'on', cel, pOn, ROn);
sOff = fileread(fullfile(root, 'off_settings.txt')); sOn = fileread(fullfile(root, 'on_settings.txt'));
assert(~contains(sOff, 'bleed_bg') && contains(sOn, 'detection.bleed_bg      = median'), ...
    'the settings file does not record bleed_bg only when it ran');
fprintf('PASS spt_bleed_bg_smoke\n');
end

function y = tern_(c, a, b), if c, y = a; else, y = b; end, end
