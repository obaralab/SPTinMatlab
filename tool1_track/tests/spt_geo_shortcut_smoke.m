function spt_geo_shortcut_smoke()
%SPT_GEO_SHORTCUT_SMOKE  ER-geodesic linking with the straight-path shortcut gives the same tracks as
%searching along the ER for every candidate, and is faster.
%
% THE SHORTCUT (spt_track_mc, geo_cost). The along-ER distance from a track to a candidate is found
% with bwdistgeodesic. Where the straight grid path between them lies entirely on the ER, that
% distance IS the straight grid distance (no path is shorter, and this one is allowed), so the search
% is skipped for those candidates. This test pins both halves of that:
%   1. THE PRINCIPLE: on a simulated ER, for every pair whose straight grid path is on the ER,
%      bwdistgeodesic gives the straight grid distance (to its single precision).
%   2. THE RESULT: linking a simulated ER movie with and without the shortcut (opts.geoFullSearch)
%      gives the same tracks. bwdistgeodesic works in single precision, which used to add detours of
%      about 1e-7 px to straight steps; on 1,636 real frames that tipped 6 of 14,554 tracks. The
%      test therefore asks for at least 99% identical tracks, not 100%.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

[movie, ~, info] = spt_simulate(struct('er', true, 'sites', 6, 'kOff', 3, 'Dbound', 0.02, 'D', 1.0, 'pD', 1, ...
    'density', 0.3, 'nPages', 300, 'cycle', [300 0], 'seed', 7));
px = info.pxUm; dt = info.dtS; nF = size(movie, 3); S = info.erMask;

%% (1) the principle ------------------------------------------------------------------------------
[yy, xx] = find(S); rng(2); nPair = 0; worst = 0;
for t = 1:400
    a = randi(numel(xx)); sx = xx(a); sy = yy(a);
    nb = find(abs(xx - sx) <= 8 & abs(yy - sy) <= 8); b = nb(randi(numel(nb))); qx = xx(b); qy = yy(b);
    n = max(abs(qx - sx), abs(qy - sy)); if n == 0 || n > 8, continue; end
    k = 0:n; lx = sx + round(k * (qx - sx) / n); ly = sy + round(k * (qy - sy) / n);
    if ~all(S(sub2ind(size(S), ly, lx))), continue; end            % only pairs joined by a straight ER path
    G = bwdistgeodesic(S, sx, sy, 'quasi-euclidean');
    free = max(abs(qx - sx), abs(qy - sy)) + (sqrt(2) - 1) * min(abs(qx - sx), abs(qy - sy));
    worst = max(worst, abs(double(G(qy, qx)) - free)); nPair = nPair + 1;
end
assert(nPair > 50, 'too few straight on-ER pairs sampled (%d)', nPair);
assert(worst < 1e-5, 'a straight on-ER path should have along-ER distance = straight grid distance (worst %.2g px)', worst);
fprintf('(1) %d straight on-ER pairs: along-ER distance = straight grid distance (worst %.1g px, single precision)\n', nPair, worst);

%% (2) the result -------------------------------------------------------------------------------
dets = cell(1, nF);
for t = 1:nF, dets{t} = spt_detect(double(movie(:, :, t)), 0.5, px, 13); end
sup = repmat({S}, 1, nF);
o = struct('linkUm', 0.8, 'maxGap', 1, 'geodesic', true, 'supports', {sup});
tic; A = spt_track_mc(dets, px, dt, o); tA = toc;
o.geoFullSearch = true;
tic; B = spt_track_mc(dets, px, dt, o); tB = toc;
key = @(T) cellfun(@(t) mat2str(round(t(:, 1:3) * 1e6)), T, 'uni', 0);
same = numel(intersect(key(A), key(B)));
fprintf('(2) %d vs %d tracks, %d identical (%.2f%%); shortcut %.1f s, full search %.1f s\n', ...
    numel(A), numel(B), same, 100 * same / max(numel(B), 1), tA, tB);
assert(numel(B) > 50, 'the simulation should give a usable number of tracks (%d)', numel(B));
assert(same >= 0.99 * numel(B) && abs(numel(A) - numel(B)) <= 0.01 * numel(B), ...
    'the shortcut changed the tracks: %d of %d identical', same, numel(B));
assert(tA < tB, 'the shortcut should be faster than searching every candidate (%.1f s vs %.1f s)', tA, tB);
fprintf('\nGEO SHORTCUT SMOKE PASSED.\n');
end
