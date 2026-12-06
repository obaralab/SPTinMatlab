function spt_two_colour_pairs_smoke()
%SPT_TWO_COLOUR_PAIRS_SMOKE  Two colours of one cell: one clock, a recorded registration, and each
%colour's distance to the other — kept apart as measured, far and not imaged.
%
% WHAT IS ASSERTED
%   1. THE CLOCK (spt_pair_clock): an interleaved pair is matched with the exposures one page apart;
%      two stacks at one rate are matched with no recorded offset; a colour on every 4th page beside
%      one on every 2nd, and a 20 ms stack beside a 10 ms one, are subsampled with the right
%      timepoints; 10 ms against 15 ms is refused; past the end of a movie is not imaged.
%   2. THE REGISTRATION RECORD (spt_channel_registration): a translation moves the moving colour; a
%      translation and an affine fitted from bead pairs recover the transform, with a leave-one-out
%      residual of the size of the bead error; a RingTIRF split log becomes an 'upstream' record
%      with its bead error and refined shift in nm; a project default and a per-cell record survive
%      a save and load; a kind that is not one of the four is refused.
%   3. THE PARTNER DISTANCE, through the build (TrackImporter_direct -> spt_pair_build): with the
%      registration recorded, ch1 gets dist.ch2 and ch2 gets dist.ch1 — the corrected distance where
%      the partner is there, farUm where the partner colour was imaged with nothing near, NaN where
%      it was not imaged (past the end of its movie) — with the partner's TRACK_ID, the status codes,
%      and the same for every detection (allSpots.DIST). With no registration there is no distance,
%      a reason, and a warning; assumeRegistered computes it and says so.
%   4. A SECONDS BUILD whose frames came from a frame-times file (unevenly spaced) gives exactly the
%      frame build's distances: each time goes back to its own frame (timeBase.tFrame).
%   5. SUBSAMPLED: half of ch1's timepoints have no ch2 frame and are not imaged; 'nearest' takes
%      ch2's frame one timepoint away and records the gap.
%   6. THE CONSUMERS work on it unchanged: cs_track_occupancy on key 'ch2' counts the far
%      localizations as outside and leaves the not-imaged ones out.
%   7. THE SPOTS TABLE (spt_pair_spots): the two colours of a built cell as one list on one clock,
%      ids unique across colours, the moving colour registered, the same from a seconds build; the
%      ported pair analyses (steps, co-motion, kinetics, events) run on it; no registration, no table.
% Synthetic; reads no dataset. A few seconds.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder
spt_setup();
proj = fullfile(tempdir, sprintf('spt_2cpair_%d', feature('getpid')));
if isfolder(proj), rmdir(proj, 's'); end
mkdir(proj); cleanup = onCleanup(@() rmdir(proj, 's'));

%% (1) the clock ---------------------------------------------------------------------------------------
tb = @(k, s, o, dt, n) spt_time_base('from', struct('channel', k, 'frameStride', s, 'frameOffset', o, 'dt_s', dt, 'nFrames', n));
C = spt_pair_clock(tb('ch1', 2, 0, 0.02, 20), tb('ch2', 2, 1, 0.02, 20));
assert(C.ok && strcmp(C.relation, 'matched') && C.pageGap == 1 && C.nShared == 20 && contains(C.text, 'consecutive'), ...
    'an interleaved pair is matched, one page apart (got %s, gap %g)', C.relation, C.pageGap);
assert(isequal(spt_pair_clock('tp', C, 1, 0:3), 0:3) && isequal(spt_pair_clock('tp', C, 2, 0:3), 0:3), ...
    'frame f of each colour of an interleaved pair is timepoint f');
C = spt_pair_clock(tb('spt1', 1, 0, 0.01, NaN), tb('spt2', 1, 0, 0.01, NaN));
assert(strcmp(C.relation, 'matched') && C.pageGap == 0 && contains(C.text, 'Nothing here records'), ...
    'two stacks at one rate are matched, with no offset recorded');
C = spt_pair_clock(tb('a', 2, 0, 0.02, 20), tb('b', 4, 1, 0.04, 10));
[im, fb] = spt_pair_clock('imaged', C, 2, 0:4);
[tq, fq] = spt_pair_clock('nearest', C, 2, [1 3], 1);
assert(strcmp(C.relation, 'subsampled') && isequal(spt_pair_clock('tp', C, 2, 0:2), [0 2 4]) ...
    && isequal(im, logical([1 0 1 0 1])) && isequaln(fb, [0 NaN 1 NaN 2]) && isequal(tq, [0 2]) && isequal(fq, [0 1]), ...
    'every 4th page beside every 2nd: b is at timepoints 0, 2, 4, ...; the nearest to 1 is 0 (the earlier)');
C = spt_pair_clock(tb('fast', 1, 0, 0.01, NaN), tb('slow', 1, 0, 0.02, NaN));
assert(strcmp(C.relation, 'subsampled') && spt_pair_clock('tp', C, 2, 3) == 6, ...
    'a 20 ms stack beside a 10 ms one: its frame 3 is timepoint 6');
C = spt_pair_clock(tb('a', 1, 0, 0.010, NaN), tb('b', 1, 0, 0.015, NaN));
assert(~C.ok && contains(C.why, 'not a whole multiple'), '10 ms against 15 ms share no clock');
C = spt_pair_clock(tb('ch1', 2, 0, 0.02, 20), tb('ch2', 2, 1, 0.02, 8));
assert(~spt_pair_clock('imaged', C, 2, 8) && spt_pair_clock('imaged', C, 2, 7), ...
    'past the end of a colour''s movie it was not imaged');
fprintf('(1) clock: matched (1 page apart / no offset), subsampled x2, unrelated refused, movie end\n');

%% (2) the registration record ---------------------------------------------------------------------------
r = spt_channel_registration('translation', 0.1, -0.05); r.moving = 'ch2';
[x, y] = spt_channel_registration('apply', r, 1, 1);
assert(abs(x - 1.1) < 1e-12 && abs(y - 0.95) < 1e-12, 'a translation moves the moving colour');
rng(7);
F = 20 * rand(30, 2);
M = F - [0.12 0.03] + 0.005 * randn(30, 2);                            % 5 nm per axis bead error
[rt, ft] = spt_channel_registration('fit', F, M, 'translation');
assert(all(abs(rt.A(:, 3)' - [0.12 0.03]) < 0.003) && rt.residualNm > 4 && rt.residualNm < 12 ...
    && ft.rawNm > 100, 'a translation fit recovers (120, 30) nm with a residual of the bead error (got %.1f nm)', rt.residualNm);
th = 0.002; A0 = [cos(th) -sin(th); sin(th) cos(th)] * 1.001;
M = (F - 10) / A0' + 10 - [0.2 -0.1];
ra = spt_channel_registration('fit', F, M, 'affine');
[x, y] = spt_channel_registration('apply', ra, M(:, 1), M(:, 2));
assert(max(hypot(x - F(:, 1), y - F(:, 2))) < 1e-9 && ra.residualNm < 1e-6, 'an affine fit recovers an exact affine');
lg = fullfile(proj, '001_log.txt');
fid = fopen(lg, 'w');
fprintf(fid, ['split_register_nd2.py v3\nFILE   /data/001.nd2\nmeta   pixel_um: 0.10188555704707\n' ...
    'model  poly2 (bead LOO error 12.9 nm RMS, 84 beads); interpolation cubic\n' ...
    'refine shift: far-red moved by an extra (-0.01, +0.34) px measured from 400 SPT frames (correlation 0.61)\n']);
fclose(fid);
ru = spt_channel_registration('fromLog', lg);
assert(strcmp(ru.kind, 'upstream') && ru.residualNm == 12.9 && ru.nPoints == 84 && strcmp(ru.source, '001_log.txt') ...
    && contains(ru.method, 'refined shift (-1, +35) nm'), 'a RingTIRF log becomes an upstream record (got "%s")', ru.method);
[x, y] = spt_channel_registration('apply', ru, 3, 4);
assert(x == 3 && y == 4, 'an upstream record moves nothing: it was done before tracking');
R = spt_channel_registration('empty');
R = spt_channel_registration('set', R, r);
R = spt_channel_registration('set', R, ru, '001');
spt_channel_registration('save', proj, R);
R2 = spt_channel_registration('load', fullfile(proj, 'tracks'));        % from a folder inside it
g1 = spt_channel_registration('get', R2, '001'); g2 = spt_channel_registration('get', R2, '002');
assert(strcmp(g1.kind, 'upstream') && g1.residualNm == 12.9 && strcmp(g2.kind, 'translation') ...
    && isequal(size(g2.A), [2 3]) && abs(g2.A(1, 3) - 0.1) < 1e-12 && strcmp(g2.moving, 'ch2'), ...
    'a per-cell record wins for its cell, the default for the rest, and A survives the file');
fid = fopen(fullfile(proj, 'channel_registration.json'), 'w'); fprintf(fid, '{"default": {"kind": "guess"}}'); fclose(fid);
try
    spt_channel_registration('load', proj); error('test:noThrow', 'should have thrown');
catch ME
    assert(strcmp(ME.identifier, 'spt_channel_registration:badKind'), 'a kind not among the four is refused (%s)', ME.identifier);
end
delete(fullfile(proj, 'channel_registration.json'));
fprintf('(2) registration: translation, fits with leave-one-out error, RingTIRF log, save/load, bad kind\n');

%% (3) the partner distance, through the build --------------------------------------------------------
% An interleaved pair, ch2 imaged one page after ch1 and seen +0.10 um in x before registration. The
% pages are unevenly spaced (an organelle slot every 6 pages), so the times come from a file.
pt = @(p) 0.01 * p + 0.005 * floor(p / 6);                             % page p (0-based) -> s
td = fullfile(proj, 'tracks'); mkdir(td);
f1 = (0:9)';
writeColour(td, 'cellQ__ch1', 'ch1', 0, 20, pt, ...
    {[f1, 2 + 0.01 * f1, 2 + 0 * f1], [(0:3)', 9 + 0 * (0:3)', 2 + 0 * (0:3)']}, zeros(0, 3));
writeColour(td, 'cellQ__ch2', 'ch2', 1, 8, pt, ...
    {[(0:4)', 2 + 0.01 * (0:4)' + 0.15, 2 + 0 * (0:4)']}, [(5:7)', 8 + 0 * (5:7)', 8 + 0 * (5:7)']);
rec = spt_channel_registration('translation', -0.1, 0); rec.moving = 'ch2'; rec.reference = 'ch1';
spt_channel_registration('save', proj, spt_channel_registration('set', spt_channel_registration('empty'), rec));
bopt = {'Pattern', '*_tracks.xml', 'Save', false, 'Verbose', false, 'Parallel', false};
Tf = TrackImporter_direct(td, bopt{:}, 'TimeUnit', 'frame');
k1 = strcmp({Tf.file}, 'cellQ__ch1'); k2 = strcmp({Tf.file}, 'cellQ__ch2');
T1 = Tf(k1); P = T1.pairing.ch2;
d = T1.dist.ch2(:, 1)';
assert(P.ok && all(abs(d(1:5) - 0.05) < 1e-9) && all(d(6:8) == 5) && all(isnan(d(9:10))), ...
    'ch1 to ch2: 0.05 um where ch2 is there (after registration), 5 (far) where ch2 was imaged with nothing near, NaN past ch2''s movie; got %s', mat2str(d, 3));
assert(isequal(double(P.status(:, 1)'), [1 1 1 1 1 2 2 2 3 3]) && all(P.partnerTrackId(1:5, 1) == 1) ...
    && all(isnan(P.partnerTrackId(6:10, 1))) && all(P.gapTp(1:8, 1) == 0) && all(isnan(P.gapTp(9:10, 1))), ...
    'status, partner TRACK_ID and the timepoint gap per localization');
assert(all(T1.dist.ch2(1:4, 2) == 5) && all(P.status(1:4, 2) == 2), 'a partner 6.85 um away is far: capped at 5');
assert(strcmp(P.clock.relation, 'matched') && contains(P.regText, 'translation') && contains(P.text, 'not imaged'), ...
    'the record says how the colours line up and how they were registered');
assert(numel(T1.allSpots.DIST.ch2) == numel(T1.allSpots.X) && isequaln(T1.allSpots.DIST.ch2, reshape(T1.dist.ch2(isfinite(T1.matrix(:, :, 2))), [], 1)), ...
    'every detection of ch1 has its distance too (here every detection is tracked)');
d2 = Tf(k2).dist.ch1(:, 1)';
assert(all(abs(d2 - 0.05) < 1e-9), 'and ch2 gets dist.ch1, the same distances the other way');
[dd, have] = cs_channel_dist(T1, 'ch2', 'tracked');
assert(have && isequaln(dd, T1.dist.ch2(:)), 'cs_channel_dist reads it like any other channel');

delete(fullfile(proj, 'channel_registration.json'));
lastwarn('');
w = warning('off', 'TrackImporter_direct:noRegistration');
Tn = TrackImporter_direct(td, bopt{:});
warning(w);
[~, wid] = lastwarn();
Tn1 = Tn(strcmp({Tn.file}, 'cellQ__ch1'));
assert(~isfield(Tn1.dist, 'ch2') && ~Tn1.pairing.ch2.ok && contains(Tn1.pairing.ch2.why, 'no registration') ...
    && strcmp(wid, 'TrackImporter_direct:noRegistration'), 'no registration: no distance, a reason, and a warning');
Ta = TrackImporter_direct(td, bopt{:}, 'PairOpts', struct('assumeRegistered', true));
Ta1 = Ta(strcmp({Ta.file}, 'cellQ__ch1'));
assert(abs(Ta1.dist.ch2(1, 1) - 0.15) < 1e-9 && strcmp(Ta1.pairing.ch2.registration.kind, 'assumed'), ...
    'assumeRegistered computes the uncorrected distance and records that it was assumed');
fprintf('(3) build: dist.ch2 / dist.ch1 = 0.05 measured, 5 far, NaN not imaged; none without a registration\n');

%% (4) a seconds build on uneven frame times gives the same distances --------------------------------
spt_channel_registration('save', proj, spt_channel_registration('set', spt_channel_registration('empty'), rec));
Ts = TrackImporter_direct(td, bopt{:}, 'TimeUnit', 'seconds');
S1 = Ts(strcmp({Ts.file}, 'cellQ__ch1'));
assert(strcmp(S1.timeBase.unit, 's') && strcmp(S1.timeBase.times, 'file') && numel(S1.timeBase.tFrame) == 10, ...
    'a seconds build records its unit and each frame''s own time');
assert(isequaln(S1.dist.ch2, T1.dist.ch2) && isequal(S1.pairing.ch2.status, P.status), ...
    'the seconds build''s distances are the frame build''s: each time went back to its own frame');
fprintf('(4) seconds build on a frame-times file: the same distances, frame for frame\n');

%% (5) subsampled: ch2 at every other timepoint --------------------------------------------------------
T2s = Tf(k2); T2s.timeBase.frameStride = 4; T2s.timeBase.frameOffset = 1; T2s.timeBase.nFrames = 8; T2s.timeBase.dt_s = 0.04;
T1c = T1; T1c.pairing = struct(); T1c.dist = rmfield(T1c.dist, 'ch2');
[~, Ps] = spt_partner_distance(T1c, T2s, rec);
stt = double(Ps.status(1:6, 1)');
assert(strcmp(Ps.clock.relation, 'subsampled') && isequal(stt([2 4 6]), [3 3 3]) && all(stt([1 3 5]) > 0 & stt([1 3 5]) < 3), ...
    'at ch1''s odd timepoints ch2 has no frame: not imaged (got %s)', mat2str(stt));
[~, Pn] = spt_partner_distance(T1c, T2s, rec, struct('tMatch', 'nearest', 'maxGapTp', 1));
assert(all(Pn.status(1:6, 1) ~= 3) && isequal(Pn.gapTp([2 4 6], 1)', [-1 -1 -1]), ...
    '''nearest'' takes ch2''s frame one timepoint earlier and records the gap');
fprintf('(5) subsampled: odd timepoints not imaged; ''nearest'' fills them with gap -1\n');

%% (6) the consumers work on it unchanged ------------------------------------------------------------
[pt_, pc] = cs_track_occupancy(T1, struct('key', 'ch2', 'dUm', 0.1, 'minLoc', 3));
r1 = pt_([pt_.col] == 1);
assert(~isempty(r1) && r1.nLoc == 8 && r1.nIn == 5 && abs(r1.occ - 5/8) < 1e-12 && isempty(pc(1).why), ...
    'occupancy near ch2: 5 of the 8 measured localizations, the 2 not imaged left out (got %d of %d)', r1.nIn, r1.nLoc);
fprintf('(6) cs_track_occupancy on key ch2: 5 of 8 near, the not-imaged left out\n');

%% (7) the build as one list of spots, and the pair analyses on it --------------------------------------
D = spt_pair_spots(Tf, 'cellQ', proj);
S = D.spots;
assert(isequal(D.keys, {'ch1', 'ch2'}) && isequal(categories(S.ch), {'ch1'; 'ch2'}) && abs(D.dt - 0.02) < 1e-12 ...
    && strcmp(D.clock.relation, 'matched'), 'two colours, one clock, a timepoint of 0.02 s');
assert(isequal(unique(S.trackId(S.ch == 'ch1'))', [1 2]) && isequal(unique(S.trackId(S.ch == 'ch2'))', 3), ...
    'track ids are unique across the colours: ch1''s 1 and 2, then ch2''s 3');
b = S(S.ch == 'ch2', :); a = S(S.ch == 'ch1' & S.trackLocal == 1, :);
assert(isequal(b.tp', 0:4) && isequal(b.page', 2:2:10) && max(abs(b.x - (a.x(1:5) + 0.05))) < 1e-9, ...
    'ch2''s frame f is timepoint f on page 2f+2, and its x is registered (0.05 um from ch1, not 0.15)');
Ds = spt_pair_spots(Ts, 'cellQ', rec);
assert(isequal(sortrows(Ds.spots(:, {'trackId', 'tp', 'frame'})), sortrows(S(:, {'trackId', 'tp', 'frame'}))), ...
    'the seconds build gives the same timepoints');
St = spt_pair_steps(D);
R = spt_comotion(St, struct('rMaxUm', 3, 'nMin', 1));
assert(height(St) == 9 + 3 + 4 && all(R.steps.chA ~= R.steps.chB) && height(R.pairs) >= 1, ...
    'the steps of all three tracks, and cross-colour step pairs from them');
K = spt_pair_kinetics(D, struct('dt', D.dt, 'rInUm', 0.1, 'rOutUm', 0.2, 'minTp', 1, 'shiftS', []));
E = spt_pair_events(K, struct('cell', D.cell));
e = E(E.trackA == 1 & E.trackB == 3, :);
assert(height(e) == 1 && e.came == "already together" && e.ended == "ch2 bleached" && e.frames == 5, ...
    'ch1 track 1 and ch2''s track: together from the start for 5 timepoints, until ch2''s track ended');
bare = [proj '_bare']; mkdir(bare); cleanBare = onCleanup(@() rmdir(bare, 's'));   % not inside proj: the
try                                                     % lookup also reads the folder above
    spt_pair_spots(Tf, 'cellQ', bare); error('test:noThrow', 'should have thrown');
catch ME
    assert(strcmp(ME.identifier, 'spt_pair_spots:noRegistration'), 'no registration, no spots table (%s)', ME.identifier);
end
Da = spt_pair_spots(Tf, 'cellQ', bare, struct('assumeRegistered', true));
assert(strcmp(Da.registration.kind, 'assumed') && contains(Da.text, 'assumed'), 'assumeRegistered is said in D');
fprintf('(7) spt_pair_spots: one clock, unique ids, registered; steps, co-motion, kinetics and events run on it\n');
fprintf('SPT-TWO-COLOUR-PAIRS SMOKE PASSED.\n');
end

% =====================================================================================================
function writeColour(td, base, key, offset, nFrames, pt, tracks, extra)
% One colour of an interleaved stack (stride 2) as Tool 1 writes it: the tracks XML, its root saying
% which pages and when, and the spots CSV with every detection (the tracked ones and EXTRA, untracked).
xml = fopen(fullfile(td, [base '_tracks.xml']), 'w');
fprintf(xml, '<?xml version="1.0" encoding="UTF-8"?>\n');
fprintf(xml, ['<Tracks nTracks="%d" frameInterval="0.02" spaceUnit="um" timeUnit="s" t0="%.6g" ' ...
    'channel="%s" frameStride="2" frameOffset="%d" times="file" nFrames="%d">\n'], numel(tracks), pt(offset), key, offset, nFrames);
rows = []; sid = 0;
for t = 1:numel(tracks)
    c = tracks{t};
    fprintf(xml, '  <Track TRACK_ID="%d" N_SPOTS="%d">\n', t, size(c, 1));
    for i = 1:size(c, 1)
        sid = sid + 1; T = pt(offset + 2 * c(i, 1));
        fprintf(xml, '    <Spot SPOT_ID="%d" FRAME="%d" T="%.6f" X="%.6f" Y="%.6f" Z="0.0"/>\n', sid, c(i, 1), T, c(i, 2), c(i, 3));
        rows = [rows; t, sid, c(i, 1), T, c(i, 2), c(i, 3), 100, 100, 140, 1000]; %#ok<AGROW>
    end
    fprintf(xml, '  </Track>\n');
end
fprintf(xml, '</Tracks>\n'); fclose(xml);
for i = 1:size(extra, 1)
    sid = sid + 1;
    rows = [rows; NaN, sid, extra(i, 1), pt(offset + 2 * extra(i, 1)), extra(i, 2), extra(i, 3), 100, 100, 140, 1000]; %#ok<AGROW>
end
T = array2table(rows, 'VariableNames', {'TRACK_ID', 'SPOT_ID', 'FRAME', 'T_s', 'X_um', 'Y_um', 'QUALITY', ...
    'MEAN_INTENSITY', 'MAX_INTENSITY', 'TOTAL_INTENSITY'});
writetable(T, fullfile(td, [base '_spots.csv']));
end
