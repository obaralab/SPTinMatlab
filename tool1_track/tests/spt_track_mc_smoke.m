function spt_track_mc_smoke()
%SPT_TRACK_MC_SMOKE  The motion linker against the default one, on movies with known tracks.
%
% spt_simulate makes movies shaped like the RingTIRF split stacks (diffusion mix, blinking, bleaching,
% motion blur, uneven background, two blank pages every 21) with every molecule's true position, and
% spt_track_score says how many links join the same molecule. Both linkers get the SAME detections.
%
% (A) ACCURACY. On these movies spt_track makes 5-9% of its links to a different molecule and about
%     half its tracks contain such a jump (2026-11-04: 94.9% / 56% at 0.4 molecules per um^2). The
%     motion linker must make clearly fewer wrong links, many more clean tracks, and must not buy that
%     by losing true links. Asserted as margins on the measured gap, two-sided where it matters.
% (B) BLANK FRAMES. With maxGap 1 the motion linker must carry tracks across the blank slots (a link
%     over 3 pages exists) and never bridge more than maxGap MISSED SPT frames.
% (C) THE AUDIT. Steps beyond 4 sigma - the no-truth sign of a mislink on real data - must at least
%     halve, on a movie of ONE speed (with a mix, a fast molecule's true steps are beyond the movie's
%     4 sigma too, and following it is right).
% (E) FAST MOLECULES ARE NOT CUT. On a Janelia-like movie (20 ms, D 0.2 / 0.8 / 2 um^2/s) the motion
%     linker must keep about as many long tracks of the faster molecules as spt_track. A single D per
%     track did not: it read their first steps as jumps (2026-11-04: 151 vs 197 long D = 0.8 tracks).
% (D) THE HOOK in spt_process_cell: no 'linker' and linker 'lap' give identical tracks (existing
%     projects re-run bit for bit, and their CSV keeps 14 columns); linker 'motion' finds the blank
%     pages itself, and its CSV gains LINK_MARGIN and its settings file says what ran.
%
% Synthetic data in tempdir; reads no real dataset. About a minute.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

%% (A)-(C) accuracy, blanks, audit -----------------------------------------------------------------
for dens = [0.4 0.7]
    [stk, truth, info] = spt_simulate(struct('nPages', 420, 'seed', 11, 'density', dens));
    px = info.pxUm; dets = cell(1, size(stk, 3));
    for p = 1:size(stk, 3)
        if info.blank(p), dets{p} = zeros(0, 3); else, dets{p} = spt_detect(double(stk(:,:,p)), 0.5, px, 13); end
    end
    old = spt_track_score(spt_track(dets, {}, 0.8, 1.4, 2, px, false, 3, 'euclid'), px, dets, truth);
    [trN, inf] = spt_track_mc(dets, px, info.dtS, struct('blank', info.blank, 'maxGap', 1));
    new = spt_track_score(trN, px, dets, truth);
    fprintf('density %.1f  old: %s\n             new: %s\n', dens, strrep(old.text, newline, ' | '), strrep(new.text, newline, ' | '));
    assert(new.linkPrecision >= old.linkPrecision + 0.015, ...
        'density %.1f: links right %.2f%% (motion) vs %.2f%% (lap) - the motion linker should be well ahead', ...
        dens, 100 * new.linkPrecision, 100 * old.linkPrecision);
    assert(new.switchFree >= old.switchFree + 0.15, ...
        'density %.1f: clean tracks %.1f%% (motion) vs %.1f%% (lap)', dens, 100 * new.switchFree, 100 * old.switchFree);
    assert(new.linkRecall >= old.linkRecall - 0.02, ...
        'density %.1f: the motion linker found %.3f of true links against %.3f - it must not buy accuracy by dropping them', ...
        dens, new.linkRecall, old.linkRecall);
    % (B) blanks: links across a blank slot exist; no link misses more than maxGap SPT frames
    sptIdx = cumsum(~info.blank);
    pgStep = cell2mat(cellfun(@(t) diff(t(:,1)), trN(:), 'uni', 0));
    frStep = cell2mat(cellfun(@(t) diff(sptIdx(t(:,1)))', trN(:), 'uni', 0));
    assert(any(pgStep == 3), 'no track crosses a blank slot with maxGap 1');
    assert(max(frStep) <= 2, 'a link bridges %d SPT frames with maxGap 1 (max 2 = one missed)', max(frStep));
    assert(inf.nGapLinks == nnz(frStep > 1), 'info.nGapLinks (%d) does not count the missed-frame links (%d)', ...
        inf.nGapLinks, nnz(frStep > 1));
end

%% (C) audit, one speed ------------------------------------------------------------------------------
[stk, ~, info] = spt_simulate(struct('nPages', 420, 'seed', 12, 'density', 0.7, 'D', 0.5, 'pD', 1));
px = info.pxUm; dets = cell(1, size(stk, 3));
for p = 1:size(stk, 3)
    if info.blank(p), dets{p} = zeros(0, 3); else, dets{p} = spt_detect(double(stk(:,:,p)), 0.5, px, 13); end
end
old = spt_track_score(spt_track(dets, {}, 0.8, 1.4, 2, px, false, 3, 'euclid'), px);
new = spt_track_score(spt_track_mc(dets, px, info.dtS, struct('blank', info.blank, 'maxGap', 1)), px);
fprintf('(C) one speed: steps beyond 4 sigma %.2f%% (lap) -> %.2f%% (motion)\n', 100 * old.jump4, 100 * new.jump4);
assert(new.jump4 < old.jump4 / 2, 'steps beyond 4 sigma %.3f%% (motion) vs %.3f%% (lap)', 100 * new.jump4, 100 * old.jump4);

%% (E) fast molecules -------------------------------------------------------------------------------
px = 0.1079; dt = 0.0200642;
[stk, truth] = spt_simulate(struct('nPages', 600, 'cycle', [600 0], 'pxUm', px, 'dtS', dt, ...
    'density', 0.7, 'D', [0.2 0.8 2.0], 'pD', [0.3 0.5 0.2], 'seed', 17));
dets = cell(1, size(stk, 3));
for p = 1:size(stk, 3), dets{p} = spt_detect(double(stk(:,:,p)), 0.5, px, 13); end
nOld = n_fast(spt_track(dets, {}, 0.8, 1.4, 1, px, false, 3, 'euclid'), truth);
nNew = n_fast(spt_track_mc(dets, px, dt, struct('maxGap', 1)), truth);
nSin = n_fast(spt_track_mc(dets, px, dt, struct('maxGap', 1, 'model', 'single')), truth);
fprintf('(E) long tracks (>= 30) of molecules with D >= 0.8: lap %d, motion %d (single D per track: %d)\n', nOld, nNew, nSin);
assert(nNew >= 0.85 * nOld, 'the motion linker kept %d long tracks of fast molecules against %d', nNew, nOld);

%% (D) the hook in spt_process_cell -------------------------------------------------------------------
root = fullfile(tempdir, sprintf('spt_mc_%d', feature('getpid')));
if isfolder(root), rmdir(root, 's'); end
mkdir(root); cleanup = onCleanup(@() rmdir(root, 's'));
[stk, ~, info] = spt_simulate(struct('nPages', 147, 'seed', 4, 'density', 0.4));
sptPath = fullfile(root, 'sim_spt.tif');
for p = 1:size(stk, 3), imwrite(stk(:,:,p), sptPath, 'WriteMode', tern_(p == 1, 'overwrite', 'append')); end
cel = struct('spt', sptPath, 'erSeg', '', 'mitoSeg', '', 'key', 'sim', 'diamUm', 0.5, 'thrAbs', 13);
prm = struct('linkUm', 0.8, 'gapUm', 1.4, 'maxGap', 1, 'lambda', 3, 'pxUm', info.pxUm, 'dtS', info.dtS, ...
             'linkMode', 'euclid', 'useEr', false);
R0 = spt_process_cell(cel, prm);
pL = prm; pL.linker = 'lap'; RL = spt_process_cell(cel, pL);
assert(isequaln(R0.trackId, RL.trackId) && R0.nTracks == RL.nTracks, 'linker ''lap'' is not the default linker');
pM = prm; pM.linker = 'motion'; RM = spt_process_cell(cel, pM);
assert(isequal(RM.blankFrames, info.blank), 'the motion linker did not find the blank pages (%d found, %d planted)', ...
    nnz(RM.blankFrames), nnz(info.blank));
assert(isfield(RM, 'linkMargin') && any(isfinite(RM.linkMargin)) && ~isfield(R0, 'linkMargin'), ...
    'link margins should be recorded for the motion linker only');
td0 = fullfile(root, 'lap'); tdM = fullfile(root, 'motion');
c0 = spt_write_outputs(R0, td0); cM = spt_write_outputs(RM, tdM);
h0 = strsplit(fgetl_(c0), ','); hM = strsplit(fgetl_(cM), ',');
assert(numel(h0) == 14 && ~any(strcmp(h0, 'LINK_MARGIN')), 'the default CSV changed its columns');
assert(numel(hM) == 15 && strcmp(hM{end}, 'LINK_MARGIN'), 'the motion CSV should end in LINK_MARGIN');
spt_write_settings(tdM, 'sim', cel, pM, RM);
st = fileread(fullfile(tdM, 'sim_settings.txt'));
assert(contains(st, 'tracking.linker         = motion') && contains(st, sprintf('tracking.blank_frames   = %d', nnz(info.blank))), ...
    'the settings file does not record the motion linker');
spt_write_settings(td0, 'sim', cel, prm, R0);
assert(~contains(fileread(fullfile(td0, 'sim_settings.txt')), 'tracking.linker'), 'the default settings file changed');
fprintf('\nSPT-TRACK-MC SMOKE PASSED.\n');
end

function s = fgetl_(p)
fid = fopen(p, 'r'); c = onCleanup(@() fclose(fid)); s = fgetl(fid);
end

function n = n_fast(tr, truth)
% long tracks whose detections are mostly of a molecule with D >= 0.8
tr = tr(cellfun(@(t) size(t, 1), tr) >= 30); n = 0;
for k = 1:numel(tr)
    t = tr{k}; Ds = nan(size(t, 1), 1);
    for r = 1:size(t, 1)
        b = truth(truth.page == t(r,1), :);
        [dm, j] = min(hypot(b.x - t(r,2), b.y - t(r,3)));
        if ~isempty(dm) && dm < 1.5, Ds(r) = b.D(j); end
    end
    n = n + (mode(Ds(isfinite(Ds))) >= 0.8);
end
end

function y = tern_(c, a, b), if c, y = a; else, y = b; end, end
