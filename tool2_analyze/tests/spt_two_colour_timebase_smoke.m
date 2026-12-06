function spt_two_colour_timebase_smoke()
%SPT_TWO_COLOUR_TIMEBASE_SMOKE  Each colour of a two-colour cell keeps its own pages and time origin
%from Tool 1 through filtering, curation and the build, and Tools 2-4 show it its own movie page.
%
% Tool 1 tracks one colour of an interleaved stack on every other page and records, on the tracks
% XML root, which pages those are (frameStride, frameOffset) and when its first frame was (t0). Every
% later file and viewer used to drop that: the filtered and curated XMLs wrote neither, recovered dt
% as median(T/FRAME) (too large once t0 > 0) and wrote T = FRAME x dt (t0 gone); the build kept no
% record of it; every player read page = frame + 1, which is the OTHER colour's page; and in the
% spt1/ + spt2/ layout the build's movie lookup handed colour 2 the colour-1 movie.
%
% WHAT IS ASSERTED:
%   1. spt_time_base reads a colour's pages, origin and key off Tool 1's XML, maps frame <-> page
%      <-> time, and falls back to the settings file for an XML written before the root carried them.
%   2. THE FILTERED FILE keeps them, with the raw file's exact dt and each spot's own time.
%   3. BATCH CURATION keeps them too, and the spot times (not FRAME x dt).
%   4. THE BUILD records them per cell (Tracks(k).timeBase), and in seconds mode allSpots is on the
%      same clock as the track matrix, so every tracked localization is found among the detections.
%   5. TOOLS 2-4 (spt_analyze_app): colour 2 of the spt1/ + spt2/ layout gets ITS movie; one colour
%      of an interleaved stack gets ITS page, and in a seconds build its frame with t0 taken off (the
%      build records its unit, which wins over the Time unit dropdown).
%   6. THE PLAYER (spt_track_movie) counts the colour's frames, not the stack's pages.
%   7. A SINGLE-COLOUR cell is unchanged: page = frame + 1, t0 = 0.
% Synthetic; reads no dataset. About 30 seconds.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();
proj = fullfile(tempdir, sprintf('spt_2ctb_%d', feature('getpid')));
if isfolder(proj), rmdir(proj, 's'); end
mkdir(fullfile(proj, 'spt')); mkdir(fullfile(proj, 'tracks')); mkdir(fullfile(proj, 'analysis'));
cleanup = onCleanup(@() rmdir(proj, 's'));
td = fullfile(proj, 'tracks');

%% an interleaved stack: colour 1 on the odd pages, colour 2 on the even -----------------------------
S = 64; nPg = 40; dtPage = 0.01; dt = 2 * dtPage;
mv = fullfile(proj, 'spt', 'cellA.tif');
rng(3);
for pg = 1:nPg
    im = uint16(200 + 8 * randn(S, S));
    if mod(pg, 2) == 1, x = 16 + round(pg / 3); y = 20;
    else,               x = 44 - round(pg / 4); y = 42;
    end
    im(y-1:y+1, x-1:x+1) = im(y-1:y+1, x-1:x+1) + uint16(4000);
    if pg == 1, imwrite(im, mv); else, imwrite(im, mv, 'WriteMode', 'append'); end
end
spt_tracked_channels('save', proj, [ ...
    struct('key','ch1','label','ch1 (odd pages)','stride',2,'offset',0,'dt_s',NaN,'file',''), ...
    struct('key','ch2','label','ch2 (even pages)','stride',2,'offset',1,'dt_s',NaN,'file','')]);
cel = struct('spt', mv, 'erSeg', '', 'mitoSeg', '', 'key', 'cellA', 'diamUm', 0.4, 'thrAbs', 60);
base = struct('linkUm', 1.2, 'gapUm', 1.2, 'maxGap', 1, 'useEr', false, 'lambda', 3, 'pxUm', 0.1, 'dtS', dtPage);
p1 = base; p1.frameStride = 2; p1.frameOffset = 0; p1.chKey = 'ch1';
p2 = base; p2.frameStride = 2; p2.frameOffset = 1; p2.chKey = 'ch2';
for pp = {p1, p2}
    R = spt_process_cell(cel, pp{1});
    spt_write_outputs(R, td); spt_write_settings(td, R.base, cel, pp{1}, R);
end
% and a one-colour cell, tracked on every page: the control that must not change
mv0 = fullfile(proj, 'spt', 'cellB.tif');
for pg = 1:nPg
    im = uint16(200 + 8 * randn(S, S)); x = 16 + round(pg / 6); y = 20;
    im(y-1:y+1, x-1:x+1) = im(y-1:y+1, x-1:x+1) + uint16(4000);
    if pg == 1, imwrite(im, mv0); else, imwrite(im, mv0, 'WriteMode', 'append'); end
end
cel0 = cel; cel0.spt = mv0; cel0.key = 'cellB';
R0 = spt_process_cell(cel0, base); spt_write_outputs(R0, td); spt_write_settings(td, R0.base, cel0, base, R0);

%% (1) spt_time_base ----------------------------------------------------------------------------------
TB1 = spt_time_base('cell', td, 'cellA__ch1');
TB2 = spt_time_base('cell', td, 'cellA__ch2');
assert(TB2.frameStride == 2 && TB2.frameOffset == 1 && strcmp(TB2.channel, 'ch2') && strcmp(TB2.src, 'xml'), ...
    'ch2 should read stride 2, offset 1, key ch2 from its XML (got %d, %d, "%s", %s)', ...
    TB2.frameStride, TB2.frameOffset, TB2.channel, TB2.src);
assert(abs(TB2.t0_s - dtPage) < 1e-12 && abs(TB2.dt_s - dt) < 1e-12 && TB1.t0_s == 0, ...
    'ch2 starts one page interval in (t0 %.4g) and has the frame interval page x stride (dt %.4g)', TB2.t0_s, TB2.dt_s);
assert(isequal(spt_time_base('page', TB1, [0 3]), [1 7]) && isequal(spt_time_base('page', TB2, [0 3]), [2 8]), ...
    'frame 0 and 3 should be pages 1, 7 (ch1) and 2, 8 (ch2)');
assert(spt_time_base('frame', TB2, dtPage + 3 * dt) == 3 && abs(spt_time_base('time', TB2, 3) - (dtPage + 3 * dt)) < 1e-12, ...
    'ch2''s frame 3 happened at t0 + 3 dt, and that time is frame 3 again');
% An XML from before the root carried pages and t0: the settings file still says them.
old = fullfile(proj, 'old'); mkdir(old);
copyfile(fullfile(td, 'cellA__ch2_settings.txt'), old);
x = fileread(fullfile(td, 'cellA__ch2_tracks.xml'));
x = regexprep(x, '(<Tracks[^>]*?timeUnit="s")[^>]*>', '$1>', 'once');
fid = fopen(fullfile(old, 'cellA__ch2_tracks.xml'), 'w'); fwrite(fid, x); fclose(fid);
TBo = spt_time_base('cell', old, 'cellA__ch2');
assert(TBo.frameStride == 2 && TBo.frameOffset == 1 && abs(TBo.t0_s - dtPage) < 1e-12 && strcmp(TBo.channel, 'ch2') ...
    && strcmp(TBo.src, 'settings'), 'an older XML should take its pages and origin from the settings file (src %s)', TBo.src);
fprintf('(1) spt_time_base: ch2 = pages 2,4,6..., t0 %.3g s, dt %.3g s; older files read from settings\n', TB2.t0_s, TB2.dt_s);

%% (2) the filtered file -----------------------------------------------------------------------------
for k = {'cellA__ch1', 'cellA__ch2', 'cellB'}
    C = spt_filter_read(fullfile(td, [k{1} '_spots.csv']));
    assert(~isempty(C.trackId), '%s should have tracks to filter', k{1});
    spt_filter_write(C, true(size(C.len)), td, k{1});
end
TBf = spt_time_base('read', fullfile(td, 'cellA__ch2_tracks_filtered.xml'));
assert(TBf.frameStride == 2 && TBf.frameOffset == 1 && abs(TBf.t0_s - dtPage) < 1e-12 && strcmp(TBf.channel, 'ch2'), ...
    'the filtered XML should keep ch2''s pages, origin and key');
assert(abs(TBf.dt_s - TB2.dt_s) < 1e-12, ...
    'the filtered XML''s dt should be the raw file''s %.6g, not median(T/FRAME) (got %.6g)', TB2.dt_s, TBf.dt_s);
[tRaw, sRaw] = spotTimes(fullfile(td, 'cellA__ch2_tracks.xml'));
[tFil, sFil] = spotTimes(fullfile(td, 'cellA__ch2_tracks_filtered.xml'));
[~, ia, ib] = intersect(sRaw, sFil);
assert(~isempty(ia) && max(abs(tRaw(ia) - tFil(ib))) < 1e-9, 'each filtered spot should keep the time Tool 1 wrote');
fprintf('(2) filtered: pages, origin and the raw dt (%.6g s) kept\n', TBf.dt_s);

%% (3) batch curation ------------------------------------------------------------------------------
P = struct('outDir', td, 'exportSuffix', 'curated', 'preserveCloud', true, 'maxDv', Inf, 'maxDn', Inf, ...
    'jumpOn', false, 'jumpUm', Inf, 'R', 2, 'stat', 'mean', 'manualKeep', [], 'manualReject', [], 'cuts', []);
info = {fullfile(td, 'cellA__ch2_tracks_filtered.xml'), fullfile(td, 'cellA__ch2_spots_filtered.csv'), 'cellA__ch2', ''};
[~, logs, err] = spt_curate_batch_cell(info, P);
assert(isempty(err), 'batch curation failed: %s (%s)', err, strjoin(logs, ' | '));
cur = fullfile(td, 'cellA__ch2_tracks_curated.xml');
TBc = spt_time_base('read', cur);
assert(TBc.frameStride == 2 && TBc.frameOffset == 1 && abs(TBc.t0_s - dtPage) < 1e-12 && strcmp(TBc.channel, 'ch2'), ...
    'the curated XML should keep ch2''s pages, origin and key');
[tCur, sCur] = spotTimes(cur);
[~, ia, ib] = intersect(sRaw, sCur);
assert(~isempty(ia) && max(abs(tRaw(ia) - tCur(ib))) < 1e-9, ...
    'each curated spot should keep its time, t0 included (FRAME x dt put ch2 back at t = 0)');
fprintf('(3) curated: pages, origin and spot times kept\n');
delete(cur); delete(fullfile(td, 'cellA__ch2_*curated*'));

%% (4) the build -------------------------------------------------------------------------------------
w = warning('off', 'all'); restoreW = onCleanup(@() warning(w));
Tf = TrackImporter_direct(td, 'Pattern', '*_tracks_filtered.xml', 'TimeUnit', 'frame', 'Save', false, ...
    'Verbose', false, 'Parallel', false);
Ts = TrackImporter_direct(td, 'Pattern', '*_tracks_filtered.xml', 'TimeUnit', 'seconds', 'Save', false, ...
    'Verbose', false, 'Parallel', false);
clear restoreW
names = {Tf.file};
i0 = find(strcmp(names, 'cellB'), 1); i1 = find(strcmp(names, 'cellA__ch1'), 1); i2 = find(strcmp(names, 'cellA__ch2'), 1);
assert(~isempty(i0) && ~isempty(i1) && ~isempty(i2), 'the build should hold cellB, cellA__ch1 and cellA__ch2 (got %s)', strjoin(names, ', '));
tb = Tf(i2).timeBase;
assert(strcmp(tb.channel, 'ch2') && tb.frameStride == 2 && tb.frameOffset == 1 && abs(tb.t0_s - dtPage) < 1e-12, ...
    'Tracks(ch2).timeBase should say key ch2, stride 2, offset 1, t0 %.3g', dtPage);
assert(Tf(i0).timeBase.frameStride == 1 && Tf(i0).timeBase.t0_s == 0 && isempty(Tf(i0).timeBase.channel), ...
    'a single-colour cell should be stride 1, t0 0, no key');
T2 = Ts(strcmp({Ts.file}, 'cellA__ch2'));
tm = T2.matrix(:, :, 1); tm = tm(isfinite(tm));
d = arrayfun(@(t) min(abs(T2.allSpots.FRAME - t)), tm);
assert(max(d) < 1e-6, ['in seconds mode every tracked time should be one of the detections'' times ' ...
    '(allSpots on the matrix''s clock); the worst is %.3g s off'], max(d));
fprintf('(4) build: Tracks(k).timeBase per cell; seconds-mode allSpots on the matrix clock\n');
Tracks = Tf; save(fullfile(proj, 'analysis', 'TrackStruct.mat'), 'Tracks');

%% (5) Tools 2-4: movie and page per colour -------------------------------------------------------
f = spt_analyze_app('analysis'); f.Visible = 'off'; closeF = onCleanup(@() delete(f));
setProject(f, proj);
f.UserData.loadTracksFile(fullfile(proj, 'analysis', 'TrackStruct.mat')); drawnow;
L = f.UserData.tracks(); n = {L.file};
c1 = find(strcmp(n, 'cellA__ch1'), 1); c2 = find(strcmp(n, 'cellA__ch2'), 1); c0 = find(strcmp(n, 'cellB'), 1);
P2 = f.UserData.matchedPaths('cellA__ch2');
assert(strcmp(P2.spt, mv), 'an interleaved colour''s movie is the shared stack (got "%s")', P2.spt);
assert(isequal(f.UserData.trackPage(c2, [0 3]), [2 8]) && isequal(f.UserData.trackPage(c1, [0 3]), [1 7]) ...
    && isequal(f.UserData.trackPage(c0, [0 3]), [1 4]), ...
    'the app should read ch2''s frame 0 from page 2, ch1''s from page 1, and the one-colour cell''s frame 3 from page 4');
dd = findobj(f, 'Type', 'uidropdown'); dd = dd(arrayfun(@(h) isequal(h.Items, {'frame', 'seconds'}), dd));
assert(~isempty(dd), 'the Time unit dropdown should exist on the analysis window');
dd(1).Value = 'seconds';
assert(f.UserData.trackFrame(c2, 3) == 3, ...
    'a build made in frames records it (timeBase.unit), and keeps its frames when the dropdown says seconds');
Tracks = Ts; save(fullfile(proj, 'analysis', 'TrackStruct_s.mat'), 'Tracks');
f.UserData.loadTracksFile(fullfile(proj, 'analysis', 'TrackStruct_s.mat')); drawnow;
L = f.UserData.tracks(); c2s = find(strcmp({L.file}, 'cellA__ch2'), 1);
dd(1).Value = 'frame';
assert(f.UserData.trackFrame(c2s, dtPage + 3 * dt) == 3, ...
    'a build made in seconds: ch2''s time t0 + 3 dt is frame 3 (round(t/dt) gave 4), whatever the dropdown says');
delete(f); clear closeF

% the spt1/ + spt2/ layout: colour 2's own movie
q = fullfile(proj, 'byFolder');
for dname = {'spt1', 'spt2', fullfile('er_seg', 'seg'), fullfile('mito_seg', 'seg'), 'tracks'}, mkdir(fullfile(q, dname{1})); end
img = uint16(100 + 10 * rand(32));
for fn = {'spt1', 'spt2'}
    imwrite(img, fullfile(q, fn{1}, '001.tif')); imwrite(img, fullfile(q, fn{1}, '001.tif'), 'WriteMode', 'append');
end
imwrite(zeros(32, 'uint8'), fullfile(q, 'er_seg', 'seg', '001_ER_matched_seg.tiff'));
imwrite(zeros(32, 'uint8'), fullfile(q, 'mito_seg', 'seg', '001_mito_matched_seg.tiff'));
fid = fopen(fullfile(q, 'channels.json'), 'w');
fprintf(fid, ['{"channels":[{"key":"er","role":"support","folder":"er_seg/seg","suffix":"_ER_matched(_seg)?"},' ...
              '{"key":"mito","role":"proximity","folder":"mito_seg/seg","suffix":"_mito_matched(_seg)?"}]}']);
fclose(fid);
f = spt_analyze_app('analysis'); f.Visible = 'off'; closeF = onCleanup(@() delete(f));
setProject(f, q);
Pq2 = f.UserData.matchedPaths('001__spt2'); Pq1 = f.UserData.matchedPaths('001__spt1');
assert(strcmp(Pq2.spt, fullfile(q, 'spt2', '001.tif')), 'colour 2 should get spt2/001.tif, not colour 1''s movie (got "%s")', Pq2.spt);
assert(strcmp(Pq1.spt, fullfile(q, 'spt1', '001.tif')), 'colour 1 should get spt1/001.tif (got "%s")', Pq1.spt);
assert(contains(Pq2.er, '001_ER_matched_seg') && contains(Pq2.mito, '001_mito_matched_seg'), 'and colour 2 the cell''s masks');
delete(f); clear closeF
fprintf('(5) app: ch2 reads pages 2, 8; t0 + 3 dt is frame 3; spt2 colour gets spt2/001.tif\n');

%% (6) the player ----------------------------------------------------------------------------------
uf = uifigure('Visible', 'off'); closeU = onCleanup(@() delete(uf));
ctl = spt_track_movie(uipanel(uf));
Rp = struct('sptPath', mv, 'base', 'cellA__ch2', 'x', [44; 43; 43], 'y', [42; 42; 42], 'frame', [0; 1; 2], ...
    'trackId', [1; 1; 1], 'frameStride', 2, 'frameOffset', 1, 'pxUm', 0.1);
ctl.load(Rp, 1); drawnow;
ax = findobj(uf, 'Type', 'axes');
ttl = strjoin(arrayfun(@(a) string(a.Title.String), ax), ' ');
assert(contains(ttl, sprintf('of %d frames', nPg / 2)), 'the player should count ch2''s %d frames, not %d pages (title "%s")', nPg / 2, nPg, ttl);
ctl.stop(); delete(uf); clear closeU
fprintf('(6) player: %d frames for one colour of a %d-page stack\n', nPg / 2, nPg);

%% (7) single colour unchanged -----------------------------------------------------------------------
TB0 = spt_time_base('cell', td, 'cellB');
assert(TB0.frameStride == 1 && TB0.frameOffset == 0 && TB0.t0_s == 0 && isequal(spt_time_base('page', TB0, [0 5]), [1 6]), ...
    'a single-colour cell should read page = frame + 1');
fprintf('(7) single colour: page = frame + 1, t0 = 0\n');
fprintf('\nSPT-TWO-COLOUR-TIMEBASE SMOKE PASSED.\n');
end

function setProject(f, d)
pe = findobj(f, 'Type', 'uieditfield');
for k = 1:numel(pe)
    if contains(lower(string(pe(k).Placeholder)), 'project')
        pe(k).Value = d; cb = pe(k).ValueChangedFcn; if ~isempty(cb), cb(pe(k), struct('Value', d)); end
    end
end
drawnow;
end

function [t, sid] = spotTimes(xmlPath)
% Each <Spot>'s T and SPOT_ID, in file order.
x = fileread(xmlPath);
tok = regexp(x, '<Spot [^>]*?SPOT_ID="(\d+)"[^>]*?>', 'tokens');
tt  = regexp(x, '<Spot [^>]*?\sT="([^"]+)"[^>]*?>', 'tokens');
sid = cellfun(@(c) str2double(c{1}), tok(:)); t = cellfun(@(c) str2double(c{1}), tt(:));
end
