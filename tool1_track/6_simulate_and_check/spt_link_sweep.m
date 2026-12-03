function S = spt_link_sweep(dets, pxUm, dtS, opts)
%SPT_LINK_SWEEP  Try the linking settings on a grid and say which is best - against a known answer.
%
% IN PLAIN WORDS
%   Which link distance and max gap should I use? This tries every combination on a simulation made to
%   look like your cell (same density of molecules, same speeds, same frame rate), where the right
%   links are known, and ranks the settings. It also runs each one on your real spots, so you can see
%   your movie responds the same way.
%
% HOW TO CALL IT
%   S = spt_link_sweep(spotsCsv, pxUm, dtS)
%
% EXAMPLE
%   S = spt_link_sweep('tracks/cell1_spt1_spots.csv', 0.108, 0.02);
%   S.best                  % the winning setting
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   S = spt_link_sweep('cell1_spots.csv', pxUm, dtS)              a real cell: tuned on a matched simulation
%   S = spt_link_sweep(dets, pxUm, dtS, struct('truth', truth))   detections with ground truth (spt_simulate)
%   S = spt_link_sweep(dets, pxUm, dtS, struct('linkUm', [0.4 0.8 1.2], 'maxGap', 0:2))
%
% WHY. Link distance, max gap and gap distance trade two errors against each other: too tight and
% fast molecules are cut into pieces, too loose and tracks jump to a neighbour. Which is worse cannot
% be read off a real movie, because nobody knows which links are right. So:
%   1. WITH TRUTH (opts.truth), every setting is scored directly.
%   2. WITHOUT, a simulation is made to match the movie - the same density of molecules, the mix of
%      speeds the movie's own steps show (the motion linker's fit), the same page interval, pixel
%      size and blank pages, a share of missed detections - and every setting is scored on THAT,
%      where the right links are known. The same settings are also run on the real detections and
%      audited without truth (track count and length, share of steps beyond 4 sigma), so you can see
%      the real movie responds as the simulation does. The match is rough (see .sim): treat a
%      clear winner as real and near-ties as ties.
%
% WHAT IS SCORED, per setting
%   right       share of links that join two detections of the same molecule
%   found       share of a molecule's consecutive detections that the tracks do link
%   F           2*right*found/(right+found): the number the best setting maximises
%   clean       share of tracks (>= 5 localizations) with no wrong link
%   foundSlow, foundFast   'found' for the slower and the faster half of the molecules: a link
%               distance that suits one and starves the other shows here
%
% INPUT
%   dets  : 1xT cell of Nx3 [x y q] (1-based px), or the path of a <cell>_spots.csv from Tool 1
%   opts  : .truth     table from spt_simulate, for these detections
%           .blank     1xT logical, pages that are not SPT frames                      [none]
%           .linkers   which linkers                                        [{'lap','motion'}]
%           .linkUm    link distances to try, um                             [0.3 0.5 0.8 1.2]
%           .maxGap    missed frames to try                                            [0 1 2]
%           .gapFactor lap only: gap distance = this x link distance                [1 1.75]
%           .maxFrames real detections: use the first this many pages                   [1500]
%           matched simulation: .recall (detected share per frame: values to calibrate over, or
%           one value to fix it), .sigmaUm (localization error per axis, 0.03), .nPages (630), .seed (1)
% OUTPUT
%   S.table  one row per setting (sorted, best first); with a real movie also nTracksReal,
%            medianLenReal, jump4Real (share of one-page steps beyond 4 sigma there)
%   S.best   the winning row as a struct;  S.sim  what the simulation was matched to;  S.text
if nargin < 4 || ~isstruct(opts), opts = struct(); end
here = fileparts(fileparts(mfilename('fullpath')));   % here = tool1_track (this file sits one level down)
addpath(genpath(here));
if ischar(dets) || isstring(dets), dets = read_spots_(char(dets), pxUm); end
T = numel(dets);
blank = getf(opts, 'blank', false(1, T)); blank = logical(blank(:)');
truth = getf(opts, 'truth', []);
linkers = cellstr(getf(opts, 'linkers', {'lap', 'motion'}));
Ls = getf(opts, 'linkUm', [0.3 0.5 0.8 1.2]); Gs = getf(opts, 'maxGap', [0 1 2]); Fs = getf(opts, 'gapFactor', [1 1.75]);
real = {}; realBlank = [];
S.sim = [];
if isempty(truth)
    nUse = min(T, getf(opts, 'maxFrames', 1500));
    real = dets(1:nUse); realBlank = blank(1:nUse);
    [dets, truth, blank, S.sim] = matched_(real, realBlank, pxUm, dtS, opts);
    fprintf('MATCHED SIMULATION  %s\n', S.sim.text);
end
% the slower and the faster half of the molecules
[Du, ~, ic] = unique(truth.D); w = accumarray(ic, 1); cw = cumsum(w) / sum(w);
Dsplit = Du(find(cw >= 0.5, 1)); slow = truth.D <= Dsplit;
if all(slow) || ~any(slow), slow = []; end

rows = {};
for li = 1:numel(linkers)
    for L = Ls
        for g = Gs
            fs = 1; if strcmp(linkers{li}, 'lap') && g > 0, fs = Fs; end
            for f = fs
                run = @(d, b) link_(linkers{li}, d, b, L, g, f * L, pxUm, dtS);
                tr = run(dets, blank);
                sc = spt_track_score(tr, pxUm, dets, truth);
                r = {linkers{li}, L, g, f * L, sc.linkPrecision, sc.linkRecall, ...
                     2 * sc.linkPrecision * sc.linkRecall / max(sc.linkPrecision + sc.linkRecall, eps), sc.switchFree, NaN, NaN, sc.medianLen};
                if ~isempty(slow)
                    a = spt_track_score(tr, pxUm, dets, truth(slow, :)); b = spt_track_score(tr, pxUm, dets, truth(~slow, :));
                    r{9} = a.linkRecall; r{10} = b.linkRecall;
                end
                if ~isempty(real)
                    au = spt_track_score(run(real, realBlank), pxUm);
                    r = [r, {au.nTracks, au.medianLen, au.jump4}]; %#ok<AGROW>
                end
                rows(end+1, :) = r; %#ok<AGROW>
            end
        end
    end
end
vn = {'linker', 'linkUm', 'maxGap', 'gapUm', 'right', 'found', 'F', 'clean', 'foundSlow', 'foundFast', 'medianLen'};
if ~isempty(real), vn = [vn, {'nTracksReal', 'medianLenReal', 'jump4Real'}]; end
tb = cell2table(rows, 'VariableNames', vn);
tb.gapUm(strcmp(tb.linker, 'motion')) = NaN;               % the motion linker has no separate gap distance
tb = sortrows(tb, {'F', 'clean'}, 'descend');
S.table = tb; S.best = table2struct(tb(1, :)); S.Dsplit = Dsplit;
b = S.best;
S.text = sprintf('best: %s, link %.2g um, max gap %d%s -> %.1f%% of links right, %.1f%% found (slow %.1f%%, fast %.1f%%), %.0f%% clean tracks', ...
    b.linker, b.linkUm, b.maxGap, tern_(isnan(b.gapUm), '', sprintf(', gap distance %.2g um', b.gapUm)), ...
    100 * b.right, 100 * b.found, 100 * b.foundSlow, 100 * b.foundFast, 100 * b.clean);
disp(tb); fprintf('%s\n(slow / fast: molecules with D <= / > %.3g um^2/s)\n', S.text, Dsplit);
end

% -------------------------------------------------------------------------------------------------
function tr = link_(linker, dets, blank, linkUm, maxGap, gapUm, px, dt)
if strcmp(linker, 'motion')
    tr = spt_track_mc(dets, px, dt, struct('blank', blank, 'linkUm', linkUm, 'maxGap', maxGap));
else
    tr = spt_track(dets, {}, linkUm, gapUm, maxGap, px, false, 3, 'euclid');
end
end

function [d, truth, blank, sim] = matched_(real, rb, px, dt, o)
% A simulation shaped like the real detections; its 'detections' are the true positions with
% localization error, a share of them missed. Density, speeds, pixel, interval and blank pages come
% from the movie. How often a molecule is missed in a frame and how fast it bleaches cannot be read
% off directly, so both are CALIBRATED: the pair is taken whose simulated tracks (motion linker,
% defaults) have the real tracks' mean length and share of links over a missed frame.
sig = getf(o, 'sigmaUm', 0.03);
[tr, inf] = spt_track_mc(real, px, dt, struct('blank', rb));
xy = cell2mat(real(:)); nSpt = nnz(~rb);
% the area the molecules occupy: 8x8 px tiles that hold detections (a cell does not fill the frame)
tile = unique(floor((xy(:, 1:2) - 1) / 8), 'rows');
areaUm2 = size(tile, 1) * (8 * px)^2;
perFrame = size(xy, 1) / nSpt / areaUm2;                  % detections per um^2 per frame
mLen = mean(cellfun(@(t) size(t, 1), tr)); gf = inf.nGapLinks / max(inf.nLinks, 1);
Dg = inf.Dgrid; pD = inf.piD(end, :); k = pD > 0.01;
nP = getf(o, 'nPages', 630);
cyc = [19 2]; if ~any(rb), cyc = [nP 0]; end
so = struct('nPages', 252, 'density', NaN, 'D', Dg(k), 'pD', pD(k) / sum(pD(k)), 'pxUm', px, ...
            'dtS', dt, 'cycle', cyc, 'pBleach', NaN, 'seed', getf(o, 'seed', 1));
rc = getf(o, 'recall', [0.35 0.5 0.65 0.8 0.92]); pb = [0.01 0.03 0.08 0.2];
best = Inf;
for r = rc
    for b = pb
        so.density = perFrame / r; so.pBleach = b;
        [dd, ~, bl] = simdets_(so, r, sig);
        [ts, is] = spt_track_mc(dd, px, dt, struct('blank', bl));
        if isempty(ts), continue; end
        loss = log(mean(cellfun(@(t) size(t, 1), ts)) / mLen)^2 + log(max(is.nGapLinks / max(is.nLinks, 1), 1e-3) / max(gf, 1e-3))^2;
        if loss < best, best = loss; recall = r; pBleach = b; simLen = mean(cellfun(@(t) size(t, 1), ts)); simGf = is.nGapLinks / max(is.nLinks, 1); end
    end
end
so.density = perFrame / recall; so.pBleach = pBleach; so.nPages = nP; if ~any(rb), so.cycle = [nP 0]; end
[d, truth, blank] = simdets_(so, recall, sig);
sim = struct('densityPerUm2', so.density, 'areaUm2', areaUm2, 'D', Dg(k), 'pD', so.pD, 'pBleach', pBleach, 'recall', recall, ...
    'sigmaUm', sig, 'meanLenReal', mLen, 'meanLenSim', simLen, 'gapShareReal', gf, 'gapShareSim', simGf);
sim.text = sprintf(['%.2f molecules/um^2 over %.0f um^2 of occupied field, D = %s um^2/s in shares %s, %.0f nm error.\n' ...
    '  calibrated: %.0f%% detected per frame, bleaching %.2g per frame -> mean track length %.1f (real %.1f), ' ...
    'links over a missed frame %.0f%% (real %.0f%%)'], so.density, areaUm2, mat2str(Dg(k), 2), mat2str(round(so.pD, 2)), ...
    1000 * sig, 100 * recall, pBleach, simLen, mLen, 100 * simGf, 100 * gf);
end

function [d, truth, blank] = simdets_(so, recall, sig)
[~, truth, si] = spt_simulate(so);
blank = si.blank; px = so.pxUm;
rng(so.seed + 1);
keep = rand(height(truth), 1) < recall;
P = [truth.x + sig / px * randn(height(truth), 1), truth.y + sig / px * randn(height(truth), 1)];
d = repmat({zeros(0, 3)}, 1, numel(blank));
for p = unique(truth.page(keep))'
    r = keep & truth.page == p; d{p} = [P(r, :), 30 * ones(nnz(r), 1)];
end
end

function dets = read_spots_(csv, px)
Tb = readtable(csv, 'TextType', 'string');
f = double(Tb.FRAME) + 1; n = max(f);
q = ones(height(Tb), 1); if ismember('QUALITY', Tb.Properties.VariableNames), q = double(Tb.QUALITY); end
A = [double(Tb.X_um) / px + 1, double(Tb.Y_um) / px + 1, q];
dets = accumarray(f, (1:height(Tb))', [n 1], @(i) {A(i, :)}, {zeros(0, 3)})';
end

function y = tern_(c, a, b), if c, y = a; else, y = b; end, end
function v = getf(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
