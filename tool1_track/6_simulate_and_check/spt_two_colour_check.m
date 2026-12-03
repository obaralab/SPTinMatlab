function S = spt_two_colour_check(A, B, pxUm, dtS, opts)
%SPT_TWO_COLOUR_CHECK  How often does linking join two different molecules? Measured on a real movie.
%
% IN PLAIN WORDS
%   When one protein is labelled with two dyes, each molecule carries ONE colour for its whole life.
%   So put both colours' spots into one movie and track it: every link that goes from a colour-1
%   spot to a colour-2 spot is certainly a mislink. Links within a colour can be wrong too, and those
%   cannot be seen - but a wrong partner is picked from the spots nearby, whatever their colour, so
%   the share of mislinks that cross colours is known from how many spots each colour has. With equal
%   numbers it is one half: the real number of mislinks is about twice the colour jumps.
%   Doing that for each linking setting gives each setting's mislink rate on YOUR data, which is
%   otherwise only known for simulations.
%
% HOW TO CALL IT
%   S = spt_two_colour_check(spotsCsv1, spotsCsv2, pxUm, dtS)
%   S = spt_two_colour_check(dets1, dets2, pxUm, dtS, opts)
%
% EXAMPLE
%   S = spt_two_colour_check('tracks/cellA__ch1_spots.csv', 'tracks/cellA__ch2_spots.csv', 0.102, 0.01);
%   disp(S.text); disp(S.table)
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
% THE ESTIMATE. If colour 1 has n1 spots per frame and colour 2 n2, a mislink that picks a partner
% from the spots around it crosses colours with probability f = 2 n1 n2 / (n1 + n2)^2 (0.5 for equal
% numbers, less for unequal ones). So mislinks ~ colour jumps / f. This assumes the two colours are
% the same molecule, spread the same way, which is what a protein labelled with two dyes is.
% Checked on simulations with known tracks in spt_two_colour_smoke.
%
% THE CATCH: DENSITY. The pooled movie has both colours' spots, so it is about twice as crowded as
% either colour alone, and mislinks rise with crowding. The rates here are for the pooled movie: a
% stress test. A setting that does well here does at least as well on one colour. mislinkAlonePct
% scales the rate down by one colour's share of the spots, which is about right when mislinks are
% rare (they then grow in proportion to density); treat it as a guide.
%
% REGISTRATION. A shift between the two colours' images moves every colour-2 spot relative to
% colour 1, which changes how often a track can jump between them. Both colours label the same
% protein, so their spots, summed over the movie, draw the same structure: the shift is where the
% two maps of all localizations line up best (cross-correlation, sub-pixel). It is estimated and
% applied to colour 2 unless opts.shift says otherwise, and reported either way.
%
% INPUT
%   A, B   the two colours: a Tool 1 <cell>_spots.csv path, or a 1xT cell of Nx3 [x y q] (1-based px).
%          Frame k of one must be the same moment as frame k of the other (simultaneous colours, or
%          one interleaved pair already split into frames that belong together).
%   opts   .settings  struct array, one per setting to try: any spt_track_mc option, plus .linker
%                     ('motion' | 'lap', with .linkUm .gapUm .maxGap for 'lap') and .name.
%                     [] = the default grid (motion: Tracks end x max gap x continuity; LAP: 4)
%          .around    YOUR setting, as a struct like one of .settings: tries it and its neighbours,
%                     one change at a time (the other two Tracks-end choices, max gap -2 and +2,
%                     continuity flipped, a shorter and a longer reach, and the other linker) - about
%                     9 settings instead of the grid's 22, all about what you would actually run
%          .parallel  run the settings side by side on the parallel pool (started if needed)  [false]
%          .shift     'auto' (estimate, apply when the match is clear) | [dx dy] px added to colour 2
%                     | 'none'                                                          ['auto']
%          .supports .geodesic .lambda .blank .pageTime   passed to the linker, as spt_track_mc
%          .maxFrames use this many frames                                              [2000]
%          .firstFrame  starting here (1-based); later frames are less crowded once dyes bleach  [1]
%                     'middle' = the maxFrames frames in the middle of the movie
%          .keepTop   also try thresholds: each colour keeps only this share of its spots,
%                     the best by QUALITY, each colour cut at its own level (e.g. [1 0.5 0.25])  [1]
%          .minLen    a "long" track has at least this many spots                          [10]
%          .quiet     no printing                                                        [false]
%          .keepTracks  also return S.tracks{s} (each setting's pooled tracks) and S.pooled  [false]
%          .progressFcn @(i, n, name) called with i = 0 before the first, then as each setting
%                     finishes (i of n done, name = the one that just did)               [none]
% OUTPUT
%   S.table    one row per setting (x threshold), fewest estimated mislinks first: name, setting
%              (index into S.settings), keepTop, qualMin1/qualMin2 (the quality each colour was cut at),
%              n1/n2 (spots per frame kept), links, colourJumps,
%              mislinkPct (estimated, of all links, pooled density), mislinkAlonePct (the same at one
%              colour's density, approximate), mislinkLongPct (the same, over the links inside long
%              tracks only - the tracks an analysis keeps), longTracks, longWithJumpPct (long pooled tracks with
%              at least one colour jump), meanLen, and the setting's values
%   S.best     the suggested row: fewest estimated mislinks inside long tracks, among the settings
%              that keep at least 80% of the most long tracks any setting kept
%   S.nFrames  frames used;  S.n1 S.n2  spots per frame of each colour;  S.f  the share of mislinks that cross colours
%   S.shiftPx  the shift applied to colour 2 [dx dy];  S.shiftScore  how clear the match was
%   S.text     the result in two lines
if nargin < 5 || ~isstruct(opts), opts = struct(); end
quiet = getf(opts, 'quiet', false);
if ischar(A) || isstring(A), A = read_spots_(char(A), pxUm); end
if ischar(B) || isstring(B), B = read_spots_(char(B), pxUm); end
f0 = getf(opts, 'firstFrame', 1); mx = getf(opts, 'maxFrames', 2000);
if ischar(f0) || isstring(f0)                            % 'middle': the window at the centre of the movie
    f0 = floor((min(numel(A), numel(B)) - min(mx, min(numel(A), numel(B)))) / 2) + 1;
end
f0 = max(1, round(f0));
T = min(numel(A), numel(B)) - f0 + 1;
T = max(0, min(T, mx));
A = A(f0:f0+T-1); B = B(f0:f0+T-1);
S.nFrames = T; S.firstFrame = f0;
minLen = getf(opts, 'minLen', 10);

% ---- line the two colours up
sh = getf(opts, 'shift', 'auto');
S.shiftScore = NaN;
if ischar(sh) && strcmpi(sh, 'auto')
    [est, S.shiftScore] = estimate_shift_(A, B);
    S.shiftPx = [0 0];
    if S.shiftScore >= 5, S.shiftPx = est; end          % a clear peak; otherwise leave the colours as they are
    S.shiftEstimate = est;
elseif ischar(sh)
    S.shiftPx = [0 0]; S.shiftEstimate = [NaN NaN];
else
    S.shiftPx = double(sh(:)'); S.shiftEstimate = [NaN NaN];
end
B = cellfun(@(d) [d(:,1) + S.shiftPx(1), d(:,2) + S.shiftPx(2), d(:,3)], B, 'uni', 0);

% ---- the thresholds to try: each colour keeps its own best share of its spots, by quality
keeps = getf(opts, 'keepTop', 1); keeps = keeps(:)';
set0 = getf(opts, 'settings', []);
if isempty(set0) && isstruct(getf(opts, 'around', [])), set0 = grid_around_(opts.around); end
if isempty(set0), set0 = default_grid_(); end
base = struct();
for f = {'supports', 'geodesic', 'lambda', 'blank', 'pageTime'}
    if isfield(opts, f{1}), base.(f{1}) = opts.(f{1}); end
end
pf = getf(opts, 'progressFcn', []);
nAll = numel(keeps) * numel(set0);
rows = cell(nAll, 1); nDone = 0;
keepTr = getf(opts, 'keepTracks', false);
% SIDE BY SIDE on the parallel pool when asked: each setting links the same pooled movie on its own
% worker. Linking is the whole cost (seconds per frame on a crowded cell), so this divides the wait
% by the number of workers. Not with keepTracks, which needs every setting's tracks back here.
pool = [];
if getf(opts, 'parallel', false) && nAll > 1 && ~keepTr
    try, pool = gcp('nocreate'); if isempty(pool), pool = parpool; end, catch, pool = []; end
end
if ~isempty(pf), pf(0, nAll, ''); end
for kk = 1:numel(keeps)
    [Ak, q1] = keep_best_(A, keeps(kk)); [Bk, q2] = keep_best_(B, keeps(kk));
    % pool them, remembering each spot's colour
    [P, key] = pool_(Ak, Bk);
    nA = sum(cellfun(@(d) size(d, 1), Ak)); nB = sum(cellfun(@(d) size(d, 1), Bk));
    n1 = nA / T; n2 = nB / T; fk = 2 * nA * nB / max(nA + nB, 1)^2;
    if fk <= 0, error('spt_two_colour_check:oneColour', 'one of the colours has no spots'); end
    if kk == 1
        S.n1 = n1; S.n2 = n2; S.f = fk;
        if keepTr, S.pooled = P; end
    end
    nms = arrayfun(@(st) string(st.name), set0);
    if numel(keeps) > 1, nms = arrayfun(@(nm) string(sprintf('best %g%% of spots, %s', 100 * keeps(kk), nm)), nms); end
    one = @(s, L, jump, el) row_(nms(s), s, keeps(kk), q1, q2, n1, n2, fk, L, jump, el, minLen);
    if ~isempty(pool)
        F = parallel.FevalFuture.empty;
        for s = 1:numel(set0), F(s) = parfeval(pool, @link_count_, 3, P, key, pxUm, dtS, set0(s), base); end
        stopF = onCleanup(@() cancel(F));            % an error or Ctrl-C here leaves nothing running
        got = 0;
        while got < numel(set0)
            [s, L, jump, el] = fetchNext(F, 0.5);
            if isempty(s), drawnow; continue; end      % none finished yet: keep the window alive
            got = got + 1; nDone = nDone + 1;
            rows{(kk - 1) * numel(set0) + s} = one(s, L, jump, el);
            report_(rows{(kk - 1) * numel(set0) + s}, quiet);
            if ~isempty(pf), pf(nDone, nAll, char(nms(s))); end
        end
        clear stopF
    else
        for s = 1:numel(set0)
            [L, jump, el, tr] = link_count_(P, key, pxUm, dtS, set0(s), base);
            nDone = nDone + 1;
            rows{(kk - 1) * numel(set0) + s} = one(s, L, jump, el);
            if keepTr, S.tracks{(kk - 1) * numel(set0) + s} = tr; end
            report_(rows{(kk - 1) * numel(set0) + s}, quiet);
            if ~isempty(pf), pf(nDone, nAll, char(nms(s))); end
        end
    end
end
tb = struct2table(vertcat(rows{:}));
tb = sortrows(tb, {'mislinkPct', 'longTracks'}, {'ascend', 'descend'});
S.table = tb;
% the suggestion: among the settings that keep at least 80% of the most long tracks, the fewest
% mislinks INSIDE long tracks (the ones an analysis keeps); all links when no setting has any
ok = tb.longTracks >= 0.8 * max(tb.longTracks) & tb.longTracks > 0;
if any(ok)
    v = tb.mislinkLongPct; v(~ok) = Inf; [~, ib] = min(v);
else
    ib = 1;
end
S.best = table2struct(tb(ib, :));
S.settings = set0;
S.text = sprintf(['%d frames (%d-%d), %.1f + %.1f spots per frame (colour 2 shifted by [%.2f %.2f] px); %.0f%% of ' ...
    'mislinks cross colours.\nSuggested: %s - about %.1f%% of the links inside its %d long tracks wrong, ' ...
    '%.1f%% of all links (pooled density; %.1f%% at one colour''s).'], T, f0, f0 + T - 1, S.n1, S.n2, S.shiftPx, 100 * S.f, ...
    S.best.name, S.best.mislinkLongPct, S.best.longTracks, S.best.mislinkPct, S.best.mislinkAlonePct);
if ~quiet, fprintf('%s\n', S.text); end
end

% -------------------------------------------------------------------------------------------------
function [L, jump, el, tr] = link_count_(P, key, px, dt, st, base)
% One setting: link the pooled movie, then count each track's links and colour jumps. Runs on a
% parallel worker as readily as here.
t0 = tic;
tr = link_(P, px, dt, st, base);
[L, jump] = colour_jumps_(tr, key);
el = toc(t0);
end

function r = row_(nm, s, keep, q1, q2, n1, n2, fk, L, jump, el, minLen)
% One row of the table, from one setting's links and colour jumps per track.
nL = sum(L); nJ = sum(jump);
long = (L + 1) >= minLen;
r = struct('name', string(nm), 'setting', s, 'keepTop', keep, 'qualMin1', q1, 'qualMin2', q2, ...
    'n1', n1, 'n2', n2, 'links', nL, 'colourJumps', nJ, ...
    'mislinkPct', 100 * nJ / fk / max(nL, 1), ...
    'mislinkAlonePct', 100 * nJ / fk / max(nL, 1) * max(n1, n2) / (n1 + n2), ...
    'mislinkLongPct', 100 * sum(jump(long)) / fk / sum(L(long)), ...   % NaN with no long track
    'longTracks', nnz(long), 'longWithJumpPct', 100 * nnz(long & jump > 0) / max(nnz(long), 1), ...
    'meanLen', mean(L + 1), 'seconds', el);
end

function report_(r, quiet)
if quiet, return; end
fprintf('  %-48s %7d links  %6d colour jumps  -> %5.2f%% mislinks  (%d long tracks, %.0f s)\n', ...
    r.name, r.links, r.colourJumps, r.mislinkPct, r.longTracks, r.seconds);
end

function G = grid_around_(a)
% YOUR setting first, then its neighbours one change at a time: the other two Tracks-end choices,
% max gap 2 shorter and 2 longer, continuity flipped, a shorter and a longer reach, and the other
% linker at the same reach and gap. Every row is something you could switch to in one step.
lk = lower(char(getf(a, 'linker', 'motion'))); if ~strcmp(lk, 'lap'), lk = 'motion'; end
pk = getf(a, 'pKeep', 0.9999); g = round(getf(a, 'maxGap', 2)); L = getf(a, 'linkUm', 0.8);
gu = getf(a, 'gapUm', []); if isempty(gu), gu = 1.75 * L; end
co = logical(getf(a, 'continuity', false));
G = struct('name', {}, 'linker', {}, 'pKeep', {}, 'maxGap', {}, 'continuity', {}, 'linkUm', {}, 'gapUm', {});
add = @(G, lk_, pk_, g_, co_, L_, gu_, tag) [G, struct('name', [tag name_(lk_, pk_, g_, co_, L_)], 'linker', lk_, ...
    'pKeep', pk_, 'maxGap', g_, 'continuity', co_, 'linkUm', L_, 'gapUm', tern_(strcmp(lk_, 'lap'), gu_, []))];
G = add(G, lk, pk, g, co, L, gu, 'yours: ');
if strcmp(lk, 'motion')
    for p = setdiff([0.999 0.9999 0.99999], pk), G = add(G, lk, p, g, co, L, gu, ''); end
    G = add(G, lk, pk, g, ~co, L, gu, '');
end
for gg = unique([max(0, g - 2), g + 2]), if gg ~= g, G = add(G, lk, pk, gg, co, L, gu, ''); end, end
for LL = unique(round([0.7 1.4] * L / 0.05) * 0.05), if abs(LL - L) > 1e-9, G = add(G, lk, pk, g, co, LL, gu * LL / L, ''); end, end
if strcmp(lk, 'motion'), G = add(G, 'lap', pk, g, false, L, gu, '');
else, G = add(G, 'motion', 0.9999, g, false, L, gu, ''); end
end

function nm = name_(lk, pk, g, co, L)
if strcmp(lk, 'lap')
    nm = sprintf('LAP, link %.2g um, gap %d', L, g);
else
    ends = containers.Map({0.999, 0.9999, 0.99999}, {'Strict', 'Balanced', 'Lenient'});
    e = sprintf('end %g', pk); if isKey(ends, pk), e = ends(pk); end
    nm = sprintf('motion, %s, gap %d, link %.2g um%s', e, g, L, tern_(co, ', continuity', ''));
end
end

function [P, key] = pool_(A, B)
% both colours in one movie; key = [frame, x*1e4, y*1e4, colour] for every pooled spot
T = numel(A); P = cell(1, T); key = cell(T, 1);
for t = 1:T
    P{t} = [A{t}(:, 1:3); B{t}(:, 1:3)];
    key{t} = [repmat(t, size(P{t}, 1), 1), round(P{t}(:, 1:2) * 1e4), ...
              [ones(size(A{t}, 1), 1); 2 * ones(size(B{t}, 1), 1)]];
end
key = vertcat(key{:});
end

function [L, jump] = colour_jumps_(tr, key)
% links per track, and colour jumps per track - every spot's colour looked up ONCE, together (one
% lookup per track against the whole movie took hours on a dense cell)
L = cellfun(@(t) size(t, 1) - 1, tr); L = L(:);
jump = zeros(numel(tr), 1);
if isempty(tr), return; end
R = vertcat(tr{:});
id = repelem((1:numel(tr))', L + 1);
[~, i] = ismember([R(:, 1), round(R(:, 2:3) * 1e4)], key(:, 1:3), 'rows');
c = nan(size(i)); c(i > 0) = key(i(i > 0), 4);
j = id(2:end) == id(1:end-1) & c(2:end) ~= c(1:end-1) & isfinite(c(2:end)) & isfinite(c(1:end-1));
jump = accumarray(id(find(j)), 1, [numel(tr) 1]); %#ok<FNDSB>
end

function [D, qmin] = keep_best_(D, keep)
% each frame's spots of this colour, keeping only the colour's best share by quality (column 3)
qmin = -Inf;
if keep >= 1, return; end
q = cell2mat(cellfun(@(d) d(:, 3), D(:), 'uni', 0));
if isempty(q), return; end
qmin = quantile(q, 1 - keep);
D = cellfun(@(d) d(d(:, 3) >= qmin, :), D, 'uni', 0);
end

function tr = link_(P, px, dt, st, base)
o = base;
for f = fieldnames(st)'
    if ~ismember(f{1}, {'name', 'linker'}), o.(f{1}) = st.(f{1}); end
end
if strcmp(getf(st, 'linker', 'motion'), 'lap')
    sup = getf(o, 'supports', {}); geo = logical(getf(o, 'geodesic', false));
    mode = 'euclid'; if geo, mode = 'geodesic'; elseif ~isempty(sup), mode = 'penalty'; end
    tr = spt_track(P, sup, getf(o, 'linkUm', 0.8), getf(o, 'gapUm', 1.4), getf(o, 'maxGap', 2), px, ...
                   ~strcmp(mode, 'euclid'), getf(o, 'lambda', 3), mode);
else
    tr = spt_track_mc(P, px, dt, o);
end
end

function G = default_grid_()
G = struct('name', {}, 'linker', {}, 'pKeep', {}, 'maxGap', {}, 'continuity', {}, 'linkUm', {}, 'gapUm', {});
ends = {'Strict', 0.999; 'Balanced', 0.9999; 'Lenient', 0.99999};
for e = 1:3
    for g = 0:2
        for c = [false true]
            nm = sprintf('motion, %s, gap %d%s', ends{e, 1}, g, tern_(c, ', continuity', ''));
            G(end+1) = struct('name', nm, 'linker', 'motion', 'pKeep', ends{e, 2}, 'maxGap', g, ...
                              'continuity', c, 'linkUm', 0.8, 'gapUm', []); %#ok<AGROW>
        end
    end
end
for L = [0.5 0.8]
    for g = 1:2
        G(end+1) = struct('name', sprintf('LAP, link %.1f um, gap %d', L, g), 'linker', 'lap', 'pKeep', [], ...
                          'maxGap', g, 'continuity', false, 'linkUm', L, 'gapUm', 1.75 * L); %#ok<AGROW>
    end
end
end

function [d, score] = estimate_shift_(A, B)
% Where colour 2's map of all localizations best matches colour 1's: the cross-correlation peak of
% the two maps (0.25 px bins, lightly smoothed), refined to sub-pixel by a parabola. score = how far
% the peak stands above the correlation's spread elsewhere (in SDs); under 5 = no clear match.
xyA = cell2mat(cellfun(@(x) x(:, 1:2), A(:), 'uni', 0));
xyB = cell2mat(cellfun(@(x) x(:, 1:2), B(:), 'uni', 0));
d = [0 0]; score = 0;
if size(xyA, 1) < 100 || size(xyB, 1) < 100, return; end
bin = 0.25;
lo = floor(min([xyA; xyB], [], 1)) - 2; hi = ceil(max([xyA; xyB], [], 1)) + 2;
nb = ceil((hi - lo) / bin) + 1;                            % [x bins, y bins]
toMap = @(xy) accumarray(min(max(round((xy - lo) / bin) + 1, 1), nb), 1, nb);   % rows = x bin, cols = y bin
MA = imgaussfilt(toMap(xyA)', 2); MB = imgaussfilt(toMap(xyB)', 2);           % rows = y, cols = x
MA = MA - mean(MA(:)); MB = MB - mean(MB(:));
% X(lag) = sum over r of A(r + lag) B(r): if a feature at p in colour 2 is at p + s in colour 1, the
% peak is at lag s, and s is what colour 2 needs adding. Zero-padded, so nothing wraps round.
sz = 2 * size(MA);
X = fftshift(real(ifft2(fft2(MA, sz(1), sz(2)) .* conj(fft2(MB, sz(1), sz(2))))));
c0 = floor(sz / 2) + 1;                                    % [row col] of zero lag
r = round(10 / bin);                                       % look within 10 px
r0 = max(1, c0(1) - r); r1 = min(sz(1), c0(1) + r); q0 = max(1, c0(2) - r); q1 = min(sz(2), c0(2) + r);
win = X(r0:r1, q0:q1);
[~, i] = max(win(:)); [iy, ix] = ind2sub(size(win), i);
score = (win(iy, ix) - median(win(:))) / max(std(win(:)), eps);
py = parabola_(win(:, ix), iy) + r0 - 1;
px = parabola_(win(iy, :)', ix) + q0 - 1;
d = [px - c0(2), py - c0(1)] * bin;
end

function p = parabola_(v, i)
p = i;
if i > 1 && i < numel(v)
    den = v(i-1) - 2 * v(i) + v(i+1);
    if den < 0, p = i + 0.5 * (v(i-1) - v(i+1)) / den; end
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
