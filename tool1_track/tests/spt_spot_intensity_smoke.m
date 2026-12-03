function spt_spot_intensity_smoke()
%SPT_SPOT_INTENSITY_SMOKE  Integrated intensity less a ring background, other spots masked out.
%
% WHAT IS ASSERTED, on frames where the right answer is known exactly:
%   1. THE INTEGRATED INTENSITY IS THE SPOT'S OWN LIGHT: on a flat background it equals the spot's
%      counts inside the disk, to 0.5%, at a sub-pixel position.
%   2. NEIGHBOURS IN THE RING ARE MASKED OUT: on a noisy background with two bright spots in the
%      ring, the masked background is the true one and the unmasked one sits above it.
%   3. A NEIGHBOUR TOO CLOSE TO MASK IS FLAGGED: its light is in the disk, and .crowded says so.
%   4. TOO FEW RING PIXELS GIVE NaN, not a background read off a handful of pixels.
%   5. A BLEACHING TRACE READS AS ITS STEPS: two fluorophores bleaching one after the other, with a
%      neighbour drifting through the ring half-way, read as exactly two drops by spt_pbsa_steps
%      from the masked trace, and the background under it stays true while the neighbour passes.
%
% Synthetic; nothing on disk.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

S = 64; bg0 = 200; sig = 1.2;
[X, Y] = meshgrid(1:S, 1:S);
spot = @(x, y, n) n/(2*pi*sig^2) * exp(-((X-x).^2 + (Y-y).^2)/(2*sig^2));
o = struct('rSpot',3,'rIn',5,'rOut',8);

%% (1) the spot's own light ------------------------------------------------------------------------
x0 = 30.3; y0 = 31.7; n0 = 5000;
S0 = spot(x0, y0, n0);
img = bg0 + S0;
M = spt_spot_intensity(@(p) img, 1, [x0 y0], [1 x0 y0], o);
want = sum(S0(hypot(X - x0, Y - y0) <= o.rSpot));
assert(abs(M.integrated - want)/want < 0.005, '(1) integrated %.1f, the spot has %.1f in the disk', ...
    M.integrated, want);
assert(abs(M.bg - bg0) < 1, '(1) background %.2f on a flat %d', M.bg, bg0);
assert(abs(M.sum - (want + M.nDisk*bg0)) < 1e-6*M.sum, '(1) the raw sum carries the background');
fprintf('(1) integrated %.0f of %.0f in the disk (%d px), background %.1f\n', M.integrated, want, ...
    M.nDisk, M.bg);

%% (2) neighbours in the ring ----------------------------------------------------------------------
% On real frames the background is noisy, and that is where a neighbour bites: a median of a flat
% ring ignores anything under half of it, but on noise it moves to a higher quantile of the noise,
% and every pixel of the disk carries that shift. Averaged over noise draws so the test measures
% the bias rather than one draw of it.
rng(7); sd = 6; nRep = 40;
list = [1 x0 y0; 1 x0+6.5 y0; 1 x0-6.2 y0+1];       % two neighbours, both inside the 5-8 px ring
bm = zeros(nRep,1); bu = bm; nMask = 0;
for r = 1:nRep
    im = bg0 + sd*randn(S) + S0 + spot(x0+6.5, y0, 20000) + spot(x0-6.2, y0+1, 15000);
    Mm = spt_spot_intensity(@(p) im, 1, [x0 y0], list, o);
    Mu = spt_spot_intensity(@(p) im, 1, [x0 y0], list, setf(o,'mask',false));
    bm(r) = Mm.bg; bu(r) = Mu.bg; nMask = Mm.nMasked;
end
assert(abs(mean(bm) - bg0) < 0.6, '(2) masked background %.2f should be the true %d', mean(bm), bg0);
assert(mean(bu) - bg0 > 0.5*sd, '(2) unmasked %.2f should sit well above the true %d', mean(bu), bg0);
fprintf(['(2) two neighbours in the ring: background %.2f masked, %.2f unmasked (true %d); ' ...
    'the difference is %.0f counts over the disk\n'], mean(bm), mean(bu), bg0, ...
    (mean(bu) - mean(bm))*M.nDisk);
assert(nMask > 0, '(2) ring pixels should have been masked, got %d', nMask);

%% (3) too close to mask ---------------------------------------------------------------------------
Mc = spt_spot_intensity(@(p) img, 1, [x0 y0], [1 x0 y0; 1 x0+4 y0], o);
assert(Mc.crowded, '(3) a detection 4 px away puts light in a 3 px disk; it should be flagged');
Mf = spt_spot_intensity(@(p) img, 1, [x0 y0], [1 x0 y0; 1 x0+7.5 y0], o);
assert(~Mf.crowded, '(3) and one 7.5 px away does not');

% a page the reader cannot supply is a NaN row, not an error that loses the rest of the trace
Mp = spt_spot_intensity(@(p) readOrFail(p, img), [1; 2], [x0 y0; x0 y0], [1 x0 y0], o);
assert(isequal(Mp.read, [true; false]) && isfinite(Mp.integrated(1)) && isnan(Mp.integrated(2)), ...
    '(3) page 2 cannot be read: row 2 should be NaN and flagged, row 1 measured');

%% (4) too few ring pixels ---------------------------------------------------------------------------
M4 = spt_spot_intensity(@(p) img, 1, [x0 y0], [1 x0 y0], setf(o,'minRing',1e4));
assert(isnan(M4.integrated) && isnan(M4.bg) && isfinite(M4.sum), ...
    '(4) a ring that is too small must give NaN, with the raw sum still reported');

%% (5) a bleaching trace -----------------------------------------------------------------------------
rng(3); nT = 90; F = 3000;
emit = 2*ones(nT,1); emit(31:end) = 1; emit(61:end) = 0;        % two drops, at 30 and 60
pages = cell(1,nT); others = zeros(0,3);
for t = 1:nT
    xn = x0 - 12 + 24*t/nT;                          % a bright neighbour drifting across the ring
    im = bg0 + 6*randn(S) + spot(x0, y0, emit(t)*F) + spot(xn, y0 + 5.8, 9000);
    pages{t} = im;
    others = [others; t x0 y0; t xn y0+5.8]; %#ok<AGROW>
end
rd = @(p) pages{p};
xy = repmat([x0 y0], nT, 1);
Tm = spt_spot_intensity(rd, (1:nT)', xy, others, o);
Tu = spt_spot_intensity(rd, (1:nT)', xy, others, setf(o,'mask',false));
R = spt_pbsa_steps(Tm.integrated);
assert(R.k == 2 && all(R.heights < 0), '(5) masked: two drops expected, got %d (%s)', R.k, mat2str(round(R.heights)));
lv = R.levels;
assert(abs(lv(1) - 2*F*0.956) < 0.08*F && abs(lv(end)) < 0.08*F, ...
    '(5) levels should be ~2 fluorophores down to ~0, got %s', mat2str(round(lv)));
% where the neighbour is in the ring, the masked background stays true and the unmasked does not
dn = hypot(x0 - 12 + 24*(1:nT)'/nT - x0, 5.8);
inR = dn > o.rIn & dn <= o.rOut;
assert(abs(mean(Tm.bg(inR)) - bg0) < 1 && mean(Tu.bg(inR)) - mean(Tm.bg(inR)) > 1.2, ...
    '(5) with the neighbour in the ring: background %.2f masked, %.2f unmasked (true %d)', ...
    mean(Tm.bg(inR)), mean(Tu.bg(inR)), bg0);
fprintf('(5) masked trace: %d drops, levels %s; background while the neighbour passes %.1f masked, %.1f unmasked\n', ...
    R.k, mat2str(round(lv)), mean(Tm.bg(inR)), mean(Tu.bg(inR)));

fprintf('\nSPOT-INTENSITY SMOKE PASSED.\n');
end

function s = setf(s, f, v), s.(f) = v; end
function im = readOrFail(p, img)
assert(p == 1, 'no such page'); im = img;
end
