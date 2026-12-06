function cs_detect_peaks_smoke()
%CS_DETECT_PEAKS_SMOKE  The 'peaks' detector, the picker's default: what it finds and what it does not.
%
% A site is a local maximum of the density at least k x the median density over the VISITED support
% (where the molecules went), one per maximum at least 150 nm apart, and in the picker it needs at
% least two different tracks. A simulated ER of straight tubules, molecules wandering along them,
% and planted spots. WHAT IS ASSERTED:
%   1. THE CUT IS WHAT IT SAYS: k x the median over the visited pixels, recomputed here from the
%      occupancy blurred at 60 nm.
%   2. A STRONG SPOT IS FOUND, A WEAK ONE IS NOT.
%   3. ONE SITE PER MAXIMUM: two spots 90 nm apart are one site, 300 nm apart are two.
%   4. THE FOOTPRINT is the disc of radius 150 nm around the maximum, and nLocs counts it.
%   5. THE RESULT DOES NOT MOVE WITH THE MASK: a support hugging the tubules and one filling the whole
%      cell give the same sites, while the support-median enrichment (enr x) changes several-fold.
%   6. IN THE PICKER, ONE PARKED MOLECULE IS NOT A SITE (min tracks 2 by default); a spot visited by
%      three tracks is. With min tracks 1 the parked molecule becomes one.
% Synthetic; writes only under tempdir.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();
rng(3); bin = 0.03; G = ceil(27.61/bin); sig = 2;

% ---- the ER: tubules from 3 to 11 um, molecules wandering along them ----------------------------
hz = [4 6 8 10]; vt = [4 7 10]; nF = 360;
X = nan(nF, 0); Y = nan(nF, 0);
for j = 1:160                                         % background: 40 frames each, along a tubule
    t0 = randi(nF - 40); r = t0:t0 + 39;
    if rand < 4/7, yl = hz(randi(4)); x = 3 + 8*rand + cumsum(0.05*randn(40,1)); y = yl + 0.02*randn(40,1);
    else, xl = vt(randi(3)); y = 3 + 8*rand + cumsum(0.05*randn(40,1)); x = xl + 0.02*randn(40,1); end
    X(r, end+1) = x; Y(r, end+1) = y; %#ok<AGROW>
end
spot = @(c, nTr, nPer) deal(c(1) + 0.03*randn(nPer, nTr), c(2) + 0.03*randn(nPer, nTr));
add = @(X, xs) [X, [xs; nan(nF - size(xs,1), size(xs,2))]];
[sx, sy] = spot([7 6], 3, 120);   X = add(X, sx); Y = add(Y, sy);      % strong, three tracks
[sx, sy] = spot([4 8], 2, 6);     X = add(X, sx); Y = add(Y, sy);      % weak, two tracks
[sx, sy] = spot([5.00 10], 2, 120); X = add(X, sx); Y = add(Y, sy);    % a pair 90 nm apart ...
[sx, sy] = spot([5.09 10], 2, 120); X = add(X, sx); Y = add(Y, sy);
[sx, sy] = spot([8.00 4], 2, 120); X = add(X, sx); Y = add(Y, sy);     % ... and one 300 nm apart
[sx, sy] = spot([8.30 4], 2, 120); X = add(X, sx); Y = add(Y, sy);
[sx, sy] = spot([5.5 8.25], 1, 360); X = add(X, sx); Y = add(Y, sy);  % one parked molecule 250 nm beside a tubule: on the support, no other track within 150 nm
F = repmat((1:nF)', 1, size(X, 2)); ok = isfinite(X);

rc = cs_window_density(X(ok), Y(ok), F(ok), -Inf, Inf, bin, G, G, sig);
dens = imgaussfilt(rc, sig);
occ = imgaussfilt(double(rc > 0), 2) > 0.05;
tight = imdilate(rc > 0, strel('disk', 6));                         % hugs the tubules
filled = false(G); filled(round(2.5/bin):round(13/bin), round(2.5/bin):round(13/bin)) = true;   % the whole cell
p = struct('peakK', 6, 'peakSepPx', 5, 'visitSigPx', 2, 'minArea', 3);

%% (1) the cut
[xy, ~, thr, S, dbg] = cs_detect(rc, tight, sig, 'peaks', p);
want = 6 * median(dens(occ & tight));
assert(abs(thr - want) < 1e-9 * want, '(1) the cut is %.4g, but 6 x the visited median is %.4g', thr, want);
assert(strcmp(dbg.bgKind, 'visited') && abs(dbg.bgPix - want/6) < 1e-12, '(1) dbg should name the visited median as the reference');
um = xy * bin;
near = @(c, tol) any(hypot(um(:,1) - c(1), um(:,2) - c(2)) < tol);
fprintf('(1) cut %.3g = 6 x visited median %.3g; %d sites\n', thr, want/6, size(um, 1));

%% (2) strong found, weak not
assert(near([7 6], 0.06), '(2) the strong three-track spot at (7, 6) was not found');
assert(~near([4 8], 0.15), '(2) the weak spot at (4, 8) is under the cut and should not be a site');
fprintf('(2) strong spot found, weak spot not\n');

%% (3) one site per maximum
% Counted within 0.1 um of the pair: a weaker maximum 150 nm or more away (a molecule passing along
% the same tubule) is a separate maximum by the rule, and the 0.1 um keeps it out of this count.
nPair = @(c) nnz(hypot(um(:,1) - c(1), um(:,2) - c(2)) < 0.1);
assert(nPair([5.045 10]) == 1, '(3) two spots 90 nm apart gave %d sites; they are one maximum', nPair([5.045 10]));
assert(near([8 4], 0.08) && near([8.3 4], 0.08), '(3) two spots 300 nm apart should be two sites');
fprintf('(3) 90 nm apart: one site; 300 nm apart: two\n');

%% (4) the footprint
[~, k] = min(hypot(um(:,1) - 7, um(:,2) - 6)); s = S(k);
[r, c] = ind2sub([G G], s.pixels); [~, im] = max(dens(s.pixels));
assert(all(hypot(r - r(im), c - c(im)) <= 5 + 1e-9) && numel(s.pixels) == 81, ...
    '(4) the footprint should be the 81-pixel disc of radius 5 px (150 nm) around the maximum; it has %d', numel(s.pixels));
assert(s.nLocs == sum(rc(s.pixels)), '(4) nLocs should count the localizations in the footprint');
fprintf('(4) footprint: the 150 nm disc, %d localizations\n', s.nLocs);

%% (5) the mask does not move it
[xy2, ~, thr2, S2] = cs_detect(rc, filled, sig, 'peaks', p);
assert(abs(thr2 - thr) < 1e-9 * thr && isequal(size(xy2), size(xy)) && max(abs(xy2(:) - xy(:))) < 1e-9, ...
    '(5) a filled support changed the sites (%d vs %d) or the cut (%.4g vs %.4g)', size(xy2,1), size(xy,1), thr2, thr);
e1 = median([S.enrich]); e2 = median([S2.enrich]);
assert(max(e1, e2) / min(e1, e2) > 2, '(5) the support-median enrichment should change with the mask (%.3g vs %.3g)', e1, e2);
fprintf('(5) filled support: same %d sites and cut; enr x went from %.3g to %.3g\n', size(xy2,1), e1, e2);

%% (6) the picker: one parked molecule is not a site
proj = fullfile(tempdir, sprintf('spt_cspeaks_%d', feature('getpid')));
if isfolder(proj), rmdir(proj, 's'); end
mkdir(fullfile(proj, 'analysis')); cleanup = onCleanup(@() rmdir(proj, 's'));
T = struct('matrix', cat(3, F, X, Y), 'frameInterval', 0.02, 'file', 'cellA', ...
    'lengths', sum(ok, 1)', 'trackIDs', (1:size(X,2))', 'allSpots', struct('X', X(ok), 'Y', Y(ok), 'FRAME', F(ok)));
fig = uifigure('Visible', 'off', 'Position', [1 1 1700 950]); closer = onCleanup(@() close(fig));
pn = uipanel(fig);
cs_window_picker(pn, fullfile(proj, 'analysis'), struct('FOV_um', 27.61, 'binNm', 30, 'contactUm', 0.15, 'Tracks', T));
drawnow; hooks = pn.UserData;
meth = findobj(fig, 'Type', 'uidropdown', 'Tag', 'method');
assert(strcmp(meth(1).Value, 'peaks'), '(6) the picker should start on Peaks, not %s', meth(1).Value);
trk = findobj(fig, 'Type', 'uispinner', 'Tag', 'minTracks');
assert(trk(1).Value == 2, '(6) min tracks should start at 2, not %g', trk(1).Value);
press(fig, 'Detect win');
P = hooks.sitesNow(); at = @(c) ~isempty(P) && any(hypot(P(:,1) - c(1), P(:,2) - c(2)) < 0.1);
assert(at([7 6]), '(6) the picker did not find the three-track spot at (7, 6)');
assert(~at([5.5 8.25]), '(6) one parked molecule at (5.5, 8.25) became a site with min tracks 2');
trk(1).Value = 1; trk(1).ValueChangedFcn(trk(1), struct('Value', 1)); press(fig, 'Detect win');
P = hooks.sitesNow(); at = @(c) ~isempty(P) && any(hypot(P(:,1) - c(1), P(:,2) - c(2)) < 0.1);
assert(at([5.5 8.25]), '(6) with min tracks 1 the parked molecule should be a site (the gate, not the cut, removed it)');
fprintf('(6) picker: Peaks and min tracks 2 by default; the parked molecule is a site only at min tracks 1\n');
fprintf('PASS cs_detect_peaks_smoke\n');
end

function press(fig, txt)
b = findobj(fig, 'Type', 'uibutton');
for q = 1:numel(b)
    if contains(string(b(q).Text), txt)
        cb = b(q).ButtonPushedFcn; if ~isempty(cb), cb(b(q), []); end, drawnow; return
    end
end
error('no button matching "%s"', txt);
end
