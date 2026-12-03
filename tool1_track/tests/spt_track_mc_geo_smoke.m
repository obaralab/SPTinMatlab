function spt_track_mc_geo_smoke()
%SPT_TRACK_MC_GEO_SMOKE  The motion linker's strict ER-geodesic mode.
%
% (A) NOTHING IN THE WAY = EUCLIDEAN. With the ER covering the whole field the along-ER rule must
%     change nothing: the tracks are identical to the Euclidean motion linker's.
% (B) NO JUMP ACROSS AN ER GAP. Two parallel ER strips 5 px apart, not joined nearby. A track on one
%     strip, with a nearer detection on the other strip and a farther one on its own: Euclidean takes
%     the nearer, geodesic the one along its own strip; with only the other-strip detection, geodesic
%     ends the track rather than jump.
% (C) A DETOUR COSTS. Join the strips by a short bridge: the other strip is now reachable, but round
%     the bridge, so the farther detection on the track's own strip still wins; alone, the other-strip
%     detection is now linked.
% (D) FAILS CLOSED. A page with no ER mask keeps no detections; off-ER detections are dropped and
%     counted.
% (E) THE HOOK. spt_process_cell with linker 'motion' and linkMode 'geodesic' runs (it used to
%     refuse), and every tracked spot sits on its frame's ER.
%
% Synthetic data only. Under a minute.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

%% (A) full mask ----------------------------------------------------------------------------------
[stk, ~, info] = spt_simulate(struct('nPages', 105, 'seed', 8, 'density', 0.4));
T = size(stk, 3); d = cell(1, T);
for p = 1:T
    if info.blank(p), d{p} = zeros(0, 3); else, d{p} = spt_detect(double(stk(:,:,p)), 0.5, info.pxUm, 13); end
end
full = repmat({true(size(stk, 1), size(stk, 2))}, 1, T);
o = struct('blank', info.blank);
tE = spt_track_mc(d, info.pxUm, info.dtS, o);
og = o; og.supports = full; og.geodesic = true;
[tG, iG] = spt_track_mc(d, info.pxUm, info.dtS, og);
assert(isequal(tE, tG), 'geodesic on an ER covering everything changed the tracks (%d vs %d)', numel(tG), numel(tE));
assert(iG.nDetsOffEr == 0 && iG.nFramesNoErMask == 0, 'a full mask dropped detections');
fprintf('(A) full ER: %d tracks, identical to Euclidean\n', numel(tG));

%% (B)/(C) two strips -----------------------------------------------------------------------------
px = 0.1; dt = 0.012;
M = false(60, 60); M(18:19, 5:55) = true; M(23:24, 5:55) = true;     % dilated: rows 17-20 and 22-25
Mb = M; Mb(18:24, 24:25) = true;                                     % a short bridge, 3 px to the right
trk = [20 18.5 30; 21 18.6 30];
A = [26.5 18.5 30]; B = [21 23.0 30];                                % own strip 5.5 px, other strip 4.4 px
mk = @(f3) {trk(1,:), trk(2,:), f3};
base = struct('D0', 1.5, 'passes', 1);
nxt = @(tr) tr{cellfun(@(t) t(1,1) == 1, tr)}(:, 2:3);               % the track that starts on page 1
geo = @(m) setfield(setfield(base, 'geodesic', true), 'supports', {m, m, m}); %#ok<SFLD>

r = nxt(spt_track_mc(mk([A; B]), px, dt, base));
assert(size(r, 1) == 3 && isequal(r(3,:), B(1:2)), 'Euclidean did not take the nearer detection');
r = nxt(spt_track_mc(mk([A; B]), px, dt, geo(M)));
assert(size(r, 1) == 3 && isequal(r(3,:), A(1:2)), 'geodesic jumped the ER gap');
r = nxt(spt_track_mc(mk(B), px, dt, geo(M)));
assert(size(r, 1) == 2, 'geodesic linked to a detection the ER does not reach');
fprintf('(B) ER gap: Euclidean jumps it, geodesic keeps to its strip or ends\n');

r = nxt(spt_track_mc(mk([A; B]), px, dt, geo(Mb)));
assert(size(r, 1) == 3 && isequal(r(3,:), A(1:2)), 'the detour round the bridge was not charged');
r = nxt(spt_track_mc(mk(B), px, dt, geo(Mb)));
assert(size(r, 1) == 3 && isequal(r(3,:), B(1:2)), 'a detection reachable round a short bridge was not linked');
fprintf('(C) bridge: reachable, but the detour costs\n');

%% (D) fail closed --------------------------------------------------------------------------------
dd = {[20 18.5 30; 40 40 30], [21 18.6 30], [22 18.5 30]};
[~, iD] = spt_track_mc(dd, px, dt, struct('geodesic', true, 'supports', {{M, [], M}}, 'D0', 1.5));
assert(iD.nFramesNoErMask == 1 && iD.nDetsOffEr == 2, 'fail-closed counts: %d frames, %d dets', iD.nFramesNoErMask, iD.nDetsOffEr);
fprintf('(D) no mask -> no detections; off-ER dropped\n');

%% (E) the hook -----------------------------------------------------------------------------------
root = fullfile(tempdir, sprintf('spt_mcgeo_%d', feature('getpid')));
if isfolder(root), rmdir(root, 's'); end
mkdir(root); cleanup = onCleanup(@() rmdir(root, 's'));
sptPath = fullfile(root, 'sim_spt.tif'); erPath = fullfile(root, 'sim_er.tif');
er = false(size(stk, 1), size(stk, 2)); er(:, 1:64) = true; er(40:44, :) = true;
for p = 1:T
    imwrite(stk(:,:,p), sptPath, 'WriteMode', tern_(p == 1, 'overwrite', 'append'));
    imwrite(uint8(er) * 255, erPath, 'WriteMode', tern_(p == 1, 'overwrite', 'append'));
end
cel = struct('spt', sptPath, 'erSeg', erPath, 'mitoSeg', '', 'key', 'sim', 'diamUm', 0.5, 'thrAbs', 13);
prm = struct('linkUm', 0.8, 'gapUm', 1.4, 'maxGap', 1, 'lambda', 3, 'pxUm', info.pxUm, 'dtS', info.dtS, ...
             'linkMode', 'geodesic', 'useEr', true, 'linker', 'motion');
R = spt_process_cell(cel, prm);
assert(strcmp(R.linkMode, 'geodesic'), 'the run did not stay geodesic (%s)', R.linkMode);
on = spt_on_er([R.x(:) R.y(:)], spt_er_support(er));                 % R.x, R.y are 1-based px
tr = isfinite(R.trackId);
assert(any(tr) && all(on(tr)), '%d tracked spots are off the ER', nnz(tr & ~on));
assert(R.nDetsOffEr > 0, 'no off-ER detections were counted');
fprintf('(E) process_cell motion+geodesic: %d tracked spots, all on ER; %d off-ER dropped\n', nnz(tr), R.nDetsOffEr);
fprintf('\nSPT-TRACK-MC-GEO SMOKE PASSED.\n');
end

function y = tern_(c, a, b), if c, y = a; else, y = b; end, end
