function spt_detect_mf_smoke()
%SPT_DETECT_MF_SMOKE  Multi-frame ('spacetime') detection: hysteresis in time and splitting of close pairs.
%
% (A) RECALL WITHOUT FALSE SPOTS. On spt_simulate movies single-frame detection at the usual threshold
%     finds about two thirds of the molecules that are on; most of the rest are dim, and a lower
%     threshold alone would let noise in. Keeping a weak candidate only when the previous or next
%     frame backs it up must raise recall clearly while precision stays at the single-frame level,
%     and must lengthen the motion linker's tracks without making its links worse.
% (B) ONE-TO-ONE SUPPORT. A kept spot vouches for ONE candidate in the next frame: two weak candidates
%     beside one strong spot - the molecule's continuation and a noise peak - must not both survive.
% (C) SPLITTING. Two molecules 2.5 px apart are one detection; the two-spot fit must split a good share
%     of them, and must split no still single molecule.
% (D) THE HOOK. spt_process_cell with no detMode is unchanged ('dog'); detMode 'spacetime' finds more
%     spots on the same stack, and its settings file says so.
%
% Synthetic data in tempdir; reads no real dataset. About a minute.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path
px = 0.1019;

%% (A) recall, precision, tracks ------------------------------------------------------------------
[stk, truth, info] = spt_simulate(struct('nPages', 315, 'seed', 51, 'density', 0.5));
T = size(stk, 3); d1 = cell(1, T); dm = cell(1, T); fm = cell(1, T);
for p = 1:T
    if info.blank(p), d1{p} = zeros(0, 3); dm{p} = zeros(0, 3); fm{p} = false(0, 1); continue; end
    img = double(stk(:,:,p));
    d1{p} = spt_detect(img, 0.5, px, 13);
    [dm{p}, ~, fm{p}] = spt_detect_mf(img, 0.5, px, 13);
end
[kp, hi] = spt_hysteresis(dm, 13, struct('blank', info.blank, 'pxUm', px, 'force', {fm}));
dh = cellfun(@(d, k) d(k, :), dm, kp, 'uni', 0);
S1 = spt_track_score(spt_track_mc(d1, px, info.dtS, struct('blank', info.blank)), px, d1, truth);
Sh = spt_track_score(spt_track_mc(dh, px, info.dtS, struct('blank', info.blank)), px, dh, truth);
fprintf('single frame: %s\nspacetime   : %s\n(weak kept %d of %d; split halves kept %d of %d)\n', ...
    strrep(S1.text, newline, ' | '), strrep(Sh.text, newline, ' | '), hi.nRescued, hi.nWeak, hi.nForcedKept, hi.nForced);
assert(Sh.detRecall >= S1.detRecall + 0.08, 'recall %.3f (spacetime) vs %.3f (single frame)', Sh.detRecall, S1.detRecall);
assert(Sh.detPrecision >= 0.99, 'spacetime precision %.4f - weak candidates are letting noise in', Sh.detPrecision);
assert(Sh.medianLen > S1.medianLen, 'tracks did not get longer (median %g vs %g)', Sh.medianLen, S1.medianLen);
assert(Sh.linkPrecision >= S1.linkPrecision - 0.005, 'links right %.2f%% vs %.2f%%', 100 * Sh.linkPrecision, 100 * S1.linkPrecision);

%% (B) one-to-one ---------------------------------------------------------------------------------
dd = {[50 50 30], [50.8 50 8; 49.2 50.4 8], zeros(0, 3)};      % one strong spot, two weak candidates next frame
k = spt_hysteresis(dd, 13, struct('pxUm', px));
assert(nnz(k{2}) == 1, 'a single kept spot backed %d candidates in the next frame', nnz(k{2}));
dd2 = {[50 50 30], [50.8 50 8], [51.5 50.2 9]};                 % a chain of weak detections hangs on
k2 = spt_hysteresis(dd2, 13, struct('pxUm', px));
assert(k2{2} && k2{3}, 'a chain of weak detections off a strong one was not kept');
k3 = spt_hysteresis({[50 50 8], zeros(0, 3), [80 80 8]}, 13, struct('pxUm', px));
assert(~k3{1} && ~k3{3}, 'an unsupported weak candidate was kept');

%% (C) splitting ----------------------------------------------------------------------------------
rng(3); H = 32; [cc, rr] = meshgrid(1:H, 1:H); g = @(q) exp(-((cc - q(1)).^2 + (rr - q(2)).^2) / 2);
nPair = 0; nSingle = 0; nRep = 40;
for rep = 1:nRep
    th = pi * rand; c = [16 16] + rand(1, 2); e = [cos(th) sin(th)];
    lam = 50 + 400 / (2*pi) * (g(c + 1.25*e) + g(c - 1.25*e));
    [~, ~, f] = spt_detect_mf(100 + lam + sqrt(lam) .* randn(H), 0.5, px, 13, struct('sigmaPsf', 1.0));
    nPair = nPair + (nnz(f) == 2);
    lam = 50 + 400 / (2*pi) * g(c);
    [~, ~, f] = spt_detect_mf(100 + lam + sqrt(lam) .* randn(H), 0.5, px, 13, struct('sigmaPsf', 1.0));
    nSingle = nSingle + any(f);
end
fprintf('split: pairs 2.5 px apart %d of %d, still single molecules %d of %d\n', nPair, nRep, nSingle, nRep);
assert(nPair >= 0.4 * nRep, 'only %d of %d pairs 2.5 px apart were split', nPair, nRep);
assert(nSingle == 0, '%d still single molecules were split', nSingle);

%% (D) the hook -----------------------------------------------------------------------------------
root = fullfile(tempdir, sprintf('spt_mf_%d', feature('getpid')));
if isfolder(root), rmdir(root, 's'); end
mkdir(root); cleanup = onCleanup(@() rmdir(root, 's'));
[stk, ~, info] = spt_simulate(struct('nPages', 105, 'seed', 6, 'density', 0.4));
sptPath = fullfile(root, 'sim_spt.tif');
for p = 1:size(stk, 3), imwrite(stk(:,:,p), sptPath, 'WriteMode', tern_(p == 1, 'overwrite', 'append')); end
cel = struct('spt', sptPath, 'erSeg', '', 'mitoSeg', '', 'key', 'sim', 'diamUm', 0.5, 'thrAbs', 13);
prm = struct('linkUm', 0.8, 'gapUm', 1.4, 'maxGap', 1, 'lambda', 3, 'pxUm', info.pxUm, 'dtS', info.dtS, ...
             'linkMode', 'euclid', 'useEr', false);
R0 = spt_process_cell(cel, prm);
pD = prm; pD.detMode = 'dog'; RD = spt_process_cell(cel, pD);
assert(isequal(R0.x, RD.x) && isequaln(R0.trackId, RD.trackId), 'detMode ''dog'' is not the default detector');
pS = prm; pS.detMode = 'spacetime'; pS.linker = 'motion'; RS = spt_process_cell(cel, pS);
assert(numel(RS.x) > 1.08 * numel(R0.x), 'spacetime found %d spots against %d - expected clearly more', numel(RS.x), numel(R0.x));
assert(numel(RS.x) == numel(RS.spotId) && numel(RS.mean) == numel(RS.x) && numel(RS.mito) == numel(RS.x), ...
    'per-spot arrays out of step after filtering');
td = fullfile(root, 'st'); spt_write_outputs(RS, td); spt_write_settings(td, 'sim', cel, pS, RS);
st = fileread(fullfile(td, 'sim_settings.txt'));
assert(contains(st, 'detection.mode          = spacetime') && contains(st, 'detection.weak_kept'), ...
    'the settings file does not record spacetime detection');
td0 = fullfile(root, 'dog'); spt_write_outputs(R0, td0); spt_write_settings(td0, 'sim', cel, prm, R0);
assert(~contains(fileread(fullfile(td0, 'sim_settings.txt')), 'detection.mode'), 'the default settings file changed');
fprintf('\nSPT-DETECT-MF SMOKE PASSED.\n');
end

function y = tern_(c, a, b), if c, y = a; else, y = b; end, end
