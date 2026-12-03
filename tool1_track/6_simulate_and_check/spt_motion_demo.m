function S = spt_motion_demo(pngPath)
%SPT_MOTION_DEMO  What the motion-model linker does differently from LAP, shown on simulated data.
%
% IN PLAIN WORDS
%   Four figures that show, on simulated data, what the motion model (spt_track_mc) does differently
%   from the distance-only tracker (spt_track), and how often each makes a wrong link.
%
% HOW TO CALL IT
%   spt_motion_demo
%
% EXAMPLE
%   spt_motion_demo
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   spt_motion_demo                     prints the numbers, draws a figure
%   S = spt_motion_demo('demo.png')     also saves the figure
%
% Four panels, each made by running the real linkers (spt_track = LAP, spt_track_mc = motion model):
%
%  1. THE COST OF A LINK. LAP: any detection within Link dist can be taken, nearest first. Motion
%     model: a link costs -log of how likely a step that long is FOR THIS TRACK. A track that has been
%     taking 30 nm steps finds a 400 nm step wildly unlikely; a track taking 200 nm steps does not.
%     Above the dashed line ending the track is cheaper than linking.
%  2. ONE SCENE, BOTH LINKERS. A slow molecule bleaches; in the next frame another molecule appears
%     0.45 um away. LAP joins them into one track. The motion model ends one track and starts another.
%  3. A WHOLE MOVIE. Slow, medium and fast molecules together (D = 0.02 / 0.3 / 1.5 um^2/s). Wrong
%     links per speed class, for both linkers - on the same detections.
%  4. HOW LONG THE WRONG LINKS ARE. LAP's wrong links are long jumps; those are what the motion model
%     refuses.
here = fileparts(fileparts(mfilename('fullpath')));   % here = tool1_track (this file sits one level down)
addpath(genpath(here));
dt = 0.012; px = 0.1019; sig = 0.03;
f = figure('Visible', tern_(nargin >= 1, 'off', 'on'), 'Position', [50 50 1250 900], 'Color', 'w');

%% the movie used in panels 1, 3 and 4: slow, medium and fast molecules together
Dm = [0.02 0.3 1.5];
[stk, truth, info] = spt_simulate(struct('nPages', 630, 'seed', 21, 'density', 0.5, 'D', Dm, 'pD', [0.4 0.3 0.3]));
T = size(stk, 3); dd = cell(1, T);
for p = 1:T, if info.blank(p), dd{p} = zeros(0, 3); else, dd{p} = spt_detect(double(stk(:,:,p)), 0.5, info.pxUm, 13); end, end
trL = spt_track(dd, {}, 0.8, 1.4, 1, info.pxUm, false, 3, 'euclid');
[trM, mi] = spt_track_mc(dd, info.pxUm, info.dtS, struct('blank', info.blank, 'linkUm', 0.8, 'maxGap', 1));

%% 1. the cost of a link ---------------------------------------------------------------------------
% prior = the mix of speeds the linker fitted to THIS movie's steps; a new track starts from it, and
% every track keeps a little of it (q per frame) because a molecule can change speed
Dg = mi.Dgrid; prior = mi.piD(end, :); q = 0.02;
fprintf('   the movie''s mix of speeds, as the linker fitted it: D = %s um^2/s, shares %s\n', mat2str(Dg), mat2str(round(prior, 2)));
s2 = 2 * Dg * dt + 2 * sig^2;                                                  % step variance per axis, per D
post = @(D, n) weights_(D, n, Dg, s2, prior, q, dt, sig);
d = linspace(0, 0.8, 400);
cost = @(w) -log(sum(w .* exp(-d(:).^2 ./ (2 * s2)), 2));
cEnd = -log(1 - 0.999);
ax = subplot(2, 2, 1); hold(ax, 'on');
wS = post(0.02, 10); wF = post(1.5, 10);
plot(ax, d, cost(wS), 'LineWidth', 2, 'Color', [0.1 0.35 0.8]);
plot(ax, d, cost(wF), 'LineWidth', 2, 'Color', [0.85 0.3 0.1]);
plot(ax, d, cost(prior), '-', 'LineWidth', 1.2, 'Color', [0.5 0.5 0.5]);
yline(ax, cEnd, 'k--', 'ending the track is cheaper above this', 'LabelHorizontalAlignment', 'left');
xline(ax, 0.8, 'k:', 'LAP: Link dist');
ylim(ax, [0 14]); xlabel(ax, 'distance to the candidate detection (\mum)'); ylabel(ax, 'cost of the link');
legend(ax, {'track that has been SLOW (D 0.02), 10 steps', 'track that has been FAST (D 1.5), 10 steps', 'new track, speed unknown'}, 'Location', 'southeast', 'Box', 'off');
title(ax, '1. Motion model: what a link costs depends on the track');
reach = @(w) d(find(cost(w) < cEnd, 1, 'last'));
S.reachUm = struct('slow', reach(wS), 'fast', reach(wF), 'new', reach(prior), 'lap', 0.8);
fprintf('1. REACH (furthest link still cheaper than ending): slow track %.2f um, fast track %.2f um, new track %.2f um; LAP: 0.80 um for all\n', ...
    S.reachUm.slow, S.reachUm.fast, S.reachUm.new);

%% 2. one scene ------------------------------------------------------------------------------------
rng(4); nA = 12; nB = 10;
A = [50 50] + cumsum(sqrt(2 * 0.02 * dt) / px * randn(nA, 2));                 % slow molecule, frames 1..12, then gone
B = A(end, :) + [0.45 / px 0] + cumsum(sqrt(2 * 0.5 * dt) / px * randn(nB, 2));  % another, from frame 13, 0.45 um away
dets = [arrayfun(@(i) [A(i, :) 30], 1:nA, 'uni', 0), arrayfun(@(i) [B(i, :) 30], 1:nB, 'uni', 0)];
tL = spt_track(dets, {}, 0.8, 1.4, 1, px, false, 3, 'euclid');
tM = spt_track_mc(dets, px, dt, struct('linkUm', 0.8, 'maxGap', 1));
ax = subplot(2, 2, 2); hold(ax, 'on'); axis(ax, 'equal');
um = @(p) (p - 50) * px;
plot(ax, um(A(:, 1)), um(A(:, 2)), 'o', 'Color', [0.1 0.35 0.8], 'MarkerFaceColor', [0.1 0.35 0.8], 'MarkerSize', 4);
plot(ax, um(B(:, 1)), um(B(:, 2)), 'o', 'Color', [0.85 0.3 0.1], 'MarkerFaceColor', [0.85 0.3 0.1], 'MarkerSize', 4);
for k = 1:numel(tL), plot(ax, um(tL{k}(:, 2)), um(tL{k}(:, 3)) + 0.12, '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 1.5); end
cm = lines(numel(tM));
for k = 1:numel(tM), plot(ax, um(tM{k}(:, 2)), um(tM{k}(:, 3)) - 0.12, '-', 'Color', cm(k, :), 'LineWidth', 1.5); end
text(ax, -0.05, 0.19, sprintf('LAP: %d track', numel(tL)), 'FontWeight', 'bold');
text(ax, -0.05, -0.2, sprintf('motion model: %d tracks', numel(tM)), 'FontWeight', 'bold');
xlabel(ax, '\mum'); ylabel(ax, '\mum'); ylim(ax, [-0.3 0.3]);
title(ax, '2. A slow molecule bleaches; another appears 0.45 \mum away');
S.scene = struct('lapTracks', numel(tL), 'motionTracks', numel(tM));
fprintf('2. SCENE: slow molecule (blue) frames 1-%d, another (red) from frame %d, 0.45 um away. LAP: %d track(s). Motion model: %d track(s).\n', nA, nA + 1, numel(tL), numel(tM));

%% 3 + 4. a whole movie ------------------------------------------------------------------------------
[wL, cL, lenL] = links_(trL, truth, info.pxUm); [wM, cM, lenM] = links_(trM, truth, info.pxUm);
fprintf('3. MOVIE: %d SPT frames, D = %s um^2/s. Links wrong, by the speed of the molecule the link starts from:\n', nnz(~info.blank), mat2str(Dm));
fprintf('     %-14s %10s %18s %18s\n', 'molecule', 'links', 'LAP wrong', 'motion wrong');
tab = zeros(3, 4);
for c = 1:3
    tab(c, :) = [nnz(cL == c), nnz(wL & cL == c), nnz(cM == c), nnz(wM & cM == c)];
    fprintf('     D = %-10g %10d %10d (%4.1f%%) %10d (%4.1f%%)\n', Dm(c), tab(c, 1), tab(c, 2), 100 * tab(c, 2) / tab(c, 1), tab(c, 4), 100 * tab(c, 4) / max(tab(c, 3), 1));
end
fprintf('     %-14s %10d %10d (%4.1f%%) %10d (%4.1f%%)   [motion made %d links in all]\n', 'all', numel(wL), nnz(wL), 100 * mean(wL), nnz(wM), 100 * mean(wM), numel(wM));
S.movie = struct('D', Dm, 'links', tab(:, 1)', 'lapWrong', tab(:, 2)', 'motionLinks', tab(:, 3)', 'motionWrong', tab(:, 4)', ...
    'lapWrongShare', mean(wL), 'motionWrongShare', mean(wM));
ax = subplot(2, 2, 3);
b = bar(ax, 100 * [tab(:, 2) ./ tab(:, 1), tab(:, 4) ./ max(tab(:, 3), 1)]); b(1).FaceColor = [0.35 0.35 0.35]; b(2).FaceColor = [0.15 0.6 0.3];
set(ax, 'XTickLabel', arrayfun(@(x) sprintf('D = %g', x), Dm, 'uni', 0)); ylabel(ax, 'links that are wrong (%)');
legend(ax, {'LAP', 'motion model'}, 'Location', 'northwest', 'Box', 'off'); title(ax, '3. Wrong links, by how fast the molecule is');
ax = subplot(2, 2, 4); hold(ax, 'on'); ed = 0:0.05:0.85;
histogram(ax, lenL(wL), ed, 'FaceColor', [0.35 0.35 0.35], 'EdgeColor', 'none', 'FaceAlpha', 0.8);
histogram(ax, lenM(wM), ed, 'FaceColor', [0.15 0.6 0.3], 'EdgeColor', 'none', 'FaceAlpha', 0.8);
xlabel(ax, 'length of the wrong link (\mum)'); ylabel(ax, 'wrong links'); legend(ax, {'LAP', 'motion model'}, 'Box', 'off');
title(ax, '4. The wrong links LAP makes are long jumps');
S.wrongLen = struct('lapMedianUm', median(lenL(wL)), 'motionMedianUm', median(lenM(wM)), 'lapOver300nm', nnz(lenL(wL) > 0.3), 'motionOver300nm', nnz(lenM(wM) > 0.3));
fprintf('4. WRONG LINKS: LAP median length %.0f nm, %d longer than 300 nm; motion model median %.0f nm, %d longer than 300 nm\n', ...
    1000 * S.wrongLen.lapMedianUm, S.wrongLen.lapOver300nm, 1000 * S.wrongLen.motionMedianUm, S.wrongLen.motionOver300nm);
if nargin >= 1, exportgraphics(f, pngPath, 'Resolution', 85); close(f); end
end

% -------------------------------------------------------------------------------------------------
function w = weights_(D, n, Dg, s2, prior, q, dt, sig)
% A track's weights on the D grid after n typical steps of a molecule with diffusion coefficient D:
% the same update spt_track_mc applies after every link.
rng(1); ll = log(prior);
for i = 1:n
    d2 = sum((sqrt(2 * D * dt + 2 * sig^2) * randn(1, 2)).^2);
    a = log((1 - q) * exp(ll) + q * prior) - log(2 * pi * s2) - d2 ./ (2 * s2);
    ll = a - (max(a) + log(sum(exp(a - max(a)))));
end
w = (1 - q) * exp(ll) + q * prior;                         % as seen by the NEXT link
end

function [wrong, cls, lenUm] = links_(tracks, truth, px)
% every link between two detections that match a true molecule (nearest within 2 px): is it wrong
% (two different molecules), which speed class the first molecule is, how long the link is
byPage = accumarray(truth.page, (1:height(truth))', [], @(i) {i}, {[]});
Du = unique(truth.D); wrong = false(0, 1); cls = zeros(0, 1); lenUm = zeros(0, 1);
for k = 1:numel(tracks)
    t = tracks{k}; n = size(t, 1); id = zeros(n, 1); Dk = nan(n, 1);
    for r = 1:n
        ti = []; if t(r, 1) <= numel(byPage), ti = byPage{t(r, 1)}; end
        if isempty(ti), continue; end
        [dmin, j] = min(hypot(truth.x(ti) - t(r, 2), truth.y(ti) - t(r, 3)));
        if dmin <= 2, id(r) = truth.id(ti(j)); Dk(r) = truth.D(ti(j)); end
    end
    m = id(1:end-1) > 0 & id(2:end) > 0;
    a = id(1:end-1); b = id(2:end); L = hypot(diff(t(:, 2)), diff(t(:, 3))) * px;
    [~, c] = ismember(Dk(1:end-1), Du);
    wrong = [wrong; a(m) ~= b(m)]; cls = [cls; c(m)]; lenUm = [lenUm; L(m)]; %#ok<AGROW>
end
end

function y = tern_(c, a, b), if c, y = a; else, y = b; end, end
