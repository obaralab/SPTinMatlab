function S = spt_motion_movie(outPath, opts)
%SPT_MOTION_MOVIE  Simulated molecules, tracked two ways, side by side - as a video you can watch.
%
% IN PLAIN WORDS
%   A video of simulated molecules tracked two ways, side by side: the distance-only tracker on the
%   left, the motion model on the right. Links that join two different molecules are drawn in red.
%
% HOW TO CALL IT
%   spt_motion_movie('out.mp4')
%
% EXAMPLE
%   spt_motion_movie('lap_vs_motion.mp4')
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   spt_motion_movie('lap_vs_motion.mp4')
%   spt_motion_movie('x.mp4', struct('density', 0.6, 'D', [0.02 0.3 1.5], 'seed', 3))
%
% A simulated SPT movie (spt_simulate: molecules of several speeds, blinking, bleaching, camera
% noise) is detected once and linked twice: LAP on the left, the motion model on the right. The same
% frames, the same detections. On each side:
%   coloured trails   the tracks, one colour per track, last opts.tail frames
%   RED link + cross  a link that joins two DIFFERENT true molecules (known, because it is simulated);
%                     the cross stays for a second so it can be seen
%   title             wrong links so far, of links so far
% The view is the part of the field and the stretch of the movie where the two linkers differ most.
%
% opts: any spt_simulate option (defaults: density 0.5, D [0.02 0.3 1.5], pD [0.4 0.3 0.3], 630 pages),
%       .linkUm [0.8] .maxGap [1] .gapUm [1.4]  .nFrames [160]  .viewPx [56]  .tail [12]  .fps [12]
% S: counts in the view and in the whole movie, and the path written (also a PNG of the busiest frame).
if nargin < 2 || ~isstruct(opts), opts = struct(); end
here = fileparts(fileparts(mfilename('fullpath')));   % here = tool1_track (this file sits one level down)
addpath(genpath(here));
so = struct('nPages', 630, 'seed', 21, 'density', 0.5, 'D', [0.02 0.3 1.5], 'pD', [0.4 0.3 0.3]);
own = {'linkUm', 'maxGap', 'gapUm', 'nFrames', 'viewPx', 'tail', 'fps'};
for f = reshape(setdiff(fieldnames(opts), own), 1, []), so.(f{1}) = opts.(f{1}); end
linkUm = gf(opts, 'linkUm', 0.8); maxGap = gf(opts, 'maxGap', 1); gapUm = gf(opts, 'gapUm', 1.4);
nShow = gf(opts, 'nFrames', 160); V = gf(opts, 'viewPx', 56); tail = gf(opts, 'tail', 12); fps = gf(opts, 'fps', 12);

[stk, truth, info] = spt_simulate(so); px = info.pxUm; T = size(stk, 3);
dd = cell(1, T);
for p = 1:T, if info.blank(p), dd{p} = zeros(0, 3); else, dd{p} = spt_detect(double(stk(:,:,p)), 0.5, px, 13); end, end
tr = {spt_track(dd, {}, linkUm, gapUm, maxGap, px, false, 3, 'euclid'), ...
      spt_track_mc(dd, px, info.dtS, struct('blank', info.blank, 'linkUm', linkUm, 'maxGap', maxGap))};
nm = {'LAP (distance only)', 'Motion model'};
Lk = cell(1, 2);                                          % links: [track page0 x0 y0 page1 x1 y1 wrong]
for s = 1:2, Lk{s} = links_(tr{s}, truth); end
S.whole = struct('lapLinks', size(Lk{1}, 1), 'lapWrong', nnz(Lk{1}(:, 8)), 'motionLinks', size(Lk{2}, 1), 'motionWrong', nnz(Lk{2}(:, 8)));

% the view: where and when LAP is wrong and the motion model is not, most often
[H, W, ~] = size(stk); best = -Inf;
wl = Lk{1}(Lk{1}(:, 8) == 1, :); wm = Lk{2}(Lk{2}(:, 8) == 1, :);
for p0 = 1:20:T - nShow
    for x0 = 1:8:W - V
        for y0 = 1:8:H - V
            in = @(L) nnz(L(:, 5) >= p0 & L(:, 5) < p0 + nShow & L(:, 6) >= x0 & L(:, 6) < x0 + V & L(:, 7) >= y0 & L(:, 7) < y0 + V);
            sc = in(wl) - in(wm);
            if sc > best, best = sc; vw = [p0 x0 y0]; end
        end
    end
end
p0 = vw(1); x0 = vw(2); y0 = vw(3); pages = p0:p0 + nShow - 1;
inV = @(L) L(L(:, 5) >= p0 & L(:, 5) <= pages(end) & L(:, 6) >= x0 & L(:, 6) < x0 + V & L(:, 7) >= y0 & L(:, 7) < y0 + V, :);
S.view = struct('pages', [p0 pages(end)], 'xPx', [x0 x0 + V], 'yPx', [y0 y0 + V], ...
    'lapWrong', size(inV(wl), 1), 'motionWrong', size(inV(wm), 1));

lo = double(prctile(stk(:), 5)); hi = double(prctile(stk(:), 99.9));
fig = figure('Visible', 'off', 'Position', [50 50 1280 700], 'Color', 'k');
ax = gobjects(1, 2);
for s = 1:2, ax(s) = axes(fig, 'Position', [0.02 + 0.49 * (s - 1), 0.03, 0.47, 0.87]); end %#ok<LAXES>
vw_ = VideoWriter(outPath, 'MPEG-4'); vw_.FrameRate = fps; vw_.Quality = 92; open(vw_);
szV = [];                                   % frame size, a multiple of 16 (spt_video_fit)
busiest = 0; cm = hsv(24); cm = cm(randperm(24, 24), :);
for p = pages
    if info.blank(p), continue; end
    img = double(stk(y0:y0 + V - 1, x0:x0 + V - 1, p));
    for s = 1:2
        cla(ax(s)); imagesc(ax(s), [x0 x0 + V - 1], [y0 y0 + V - 1], img, [lo hi]); colormap(ax(s), gray);
        axis(ax(s), 'image', 'off'); hold(ax(s), 'on');
        L = Lk{s}; k = L(:, 5) <= p & L(:, 5) > p - tail & L(:, 6) >= x0 - 2 & L(:, 6) < x0 + V + 2 & L(:, 7) >= y0 - 2 & L(:, 7) < y0 + V + 2;
        for r = find(k & L(:, 8) == 0)'
            plot(ax(s), L(r, [3 6]), L(r, [4 7]), '-', 'Color', cm(mod(L(r, 1), 24) + 1, :), 'LineWidth', 1.6);
        end
        kw = L(:, 5) <= p & L(:, 5) > p - 2 * tail & L(:, 8) == 1 & L(:, 6) >= x0 & L(:, 6) < x0 + V & L(:, 7) >= y0 & L(:, 7) < y0 + V;
        for r = find(kw)'
            plot(ax(s), L(r, [3 6]), L(r, [4 7]), '-', 'Color', [1 0.1 0.1], 'LineWidth', 3);
            plot(ax(s), mean(L(r, [3 6])), mean(L(r, [4 7])), 'x', 'Color', [1 0.1 0.1], 'MarkerSize', 16, 'LineWidth', 2.5);
        end
        d = dd{p}; if ~isempty(d), plot(ax(s), d(:, 1), d(:, 2), 'o', 'Color', [1 1 1] * 0.85, 'MarkerSize', 7, 'LineWidth', 0.6); end
        xlim(ax(s), [x0 - 0.5, x0 + V - 0.5]); ylim(ax(s), [y0 - 0.5, y0 + V - 0.5]);
        Lv = inV(L); soFar = Lv(Lv(:, 5) <= p, :);
        title(ax(s), sprintf('%s   -   wrong links so far: %d of %d', nm{s}, nnz(soFar(:, 8)), size(soFar, 1)), ...
            'Color', 'w', 'FontSize', 15, 'FontWeight', 'bold');
        if s == 1, nRed = nnz(kw); end
    end
    annotation_(fig, sprintf('frame %d   |   circles = detections   |   coloured trails = tracks   |   red + cross = a link joining two different molecules', p));
    drawnow; fr = getframe(fig); [im_, szV] = spt_video_fit(fr.cdata, szV); writeVideo(vw_, im_);
    if nRed >= busiest, busiest = nRed; snap = fr.cdata; end
end
close(vw_); close(fig);
[d_, n_] = fileparts(outPath); S.video = outPath; S.png = fullfile(d_, [n_ '.png']);
if exist('snap', 'var'), imwrite(snap, S.png); end
fprintf('%s\n  whole movie: LAP %d wrong of %d links (%.1f%%); motion model %d wrong of %d (%.1f%%)\n  in the view (frames %d-%d, %dx%d px): LAP %d wrong, motion model %d wrong\n', ...
    outPath, S.whole.lapWrong, S.whole.lapLinks, 100 * S.whole.lapWrong / S.whole.lapLinks, S.whole.motionWrong, S.whole.motionLinks, ...
    100 * S.whole.motionWrong / S.whole.motionLinks, p0, pages(end), V, V, S.view.lapWrong, S.view.motionWrong);
end

% -------------------------------------------------------------------------------------------------
function annotation_(fig, txt)
h = findall(fig, 'Tag', 'cap');
if isempty(h), annotation(fig, 'textbox', [0 0.945 1 0.05], 'String', txt, 'Color', [0.8 0.8 0.8], 'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', 'FontSize', 12, 'Tag', 'cap');
else, h.String = txt; end
end

function L = links_(tracks, truth)
% every link of every track: [track page0 x0 y0 page1 x1 y1 wrong]; wrong = both ends match a true
% molecule (nearest within 2 px) and they are different molecules
byPage = accumarray(truth.page, (1:height(truth))', [], @(i) {i}, {[]});
L = zeros(0, 8);
for k = 1:numel(tracks)
    t = tracks{k}; n = size(t, 1); id = zeros(n, 1);
    for r = 1:n
        ti = []; if t(r, 1) <= numel(byPage), ti = byPage{t(r, 1)}; end
        if isempty(ti), continue; end
        [dmin, j] = min(hypot(truth.x(ti) - t(r, 2), truth.y(ti) - t(r, 3)));
        if dmin <= 2, id(r) = truth.id(ti(j)); end
    end
    w = id(1:end-1) > 0 & id(2:end) > 0 & id(1:end-1) ~= id(2:end);
    L = [L; repmat(k, n - 1, 1), t(1:end-1, 1:3), t(2:end, 1:3), w]; %#ok<AGROW>
end
end

function v = gf(s, f, d), if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end, end
