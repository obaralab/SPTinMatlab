function [Ta, P] = spt_partner_distance(Ta, Tb, reg, opts)
%SPT_PARTNER_DISTANCE  For every localization of one colour, how far the other colour's nearest one was
%at the same moment.
%
% IN PLAIN WORDS
%   Colour A and colour B of one cell were tracked separately. For each of A's localizations this
%   finds B's nearest localization at the SAME acquisition timepoint (spt_pair_clock) and records the
%   distance in micrometres, where every distance consumer already looks — so the engagement,
%   occupancy, zone-kinetics and dwell tools work on "near the other colour" exactly as they work on
%   "near the mitochondria", with no change to them.
%
% HOW TO CALL IT
%   [Ta, P] = spt_partner_distance(Ta, Tb, reg)
%   [Ta, P] = spt_partner_distance(Ta, Tb, reg, opts)
%   Ta, Tb  two elements of a TrackStruct: two colours of one cell (Tracks(k).timeBase.channel)
%   reg     the registration record (spt_channel_registration). REQUIRED: [] is refused unless
%           opts.assumeRegistered is true, which is then recorded in P.registration
%
% WHAT IT WRITES ON Ta (keyB is colour B's key, e.g. 'ch2')
%   Ta.dist.<keyB>            [nFrames x nTracks] um, aligned with Ta.matrix: cs_channel_dist(Ta,
%                             keyB, 'tracked') reads it
%   Ta.allSpots.DIST.<keyB>   [nDetections x 1] um, every detection of A: cs_channel_dist(Ta, keyB)
%   Ta.pairing.<keyB>         P, below
%
% THREE KINDS OF ANSWER, KEPT APART — because "B was not there" and "B was not looked at" are
% different facts, and a colocalization number that mixes them is wrong in a known direction.
%   measured          B had a localization within farUm: the distance to it
%   far               B was imaged at that timepoint and had nothing within farUm (or nothing at
%                     all): farUm. A real, finite value — it counts as "not near" everywhere,
%                     which is what it is. Distances are capped there, so the separation histogram
%                     ends in a pile at farUm by design.
%   not imaged        B has no frame at that timepoint (a subsampled colour, or past the end of B's
%                     movie): NaN. Unmeasured, never "far" — every consumer already drops a NaN
%                     distance (they keep isfinite), so it leaves numerators and denominators alike.
%   P.status says which, per localization.
%
% OPTIONS
%   .tMatch    'same' (default) only B's own frame at A's timepoint counts. 'nearest' also takes B's
%              nearest frame within .maxGapTp timepoints when B has none at A's — for a subsampled B
%              that moves little between its frames; the gap used is kept in P.gapTp
%   .maxGapTp  1     for 'nearest'
%   .farUm     5     the cap above
%   .pool      'tracked' (default) B's tracked localizations, so each partner has a track
%              (P.partnerCol, P.partnerTrackId); 'all' every detection of B
%   .assumeRegistered  false
%
% OUTPUT P (also stored as Ta.pairing.<keyB>)
%   .ok .self .partner .partnerFile     the two keys, and B's cell name
%   .clock                              spt_pair_clock: the relation and its sentence
%   .registration .regText              what made the coordinates comparable
%   .tMatch .maxGapTp .farUm .pool
%   .status         [nFrames x nTracks] int8: 0 no localization, 1 measured, 2 far, 3 not imaged
%   .partnerCol     [nFrames x nTracks] B's track (column of Tb.matrix) for a measured one, else NaN
%   .partnerTrackId [nFrames x nTracks] that track's TRACK_ID
%   .gapTp          [nFrames x nTracks] B's timepoint minus A's (0 for 'same'), NaN if not imaged
%   .cloudStatus    [nDetections x 1] int8, the same codes for Ta.allSpots
%   .nMeasured .nFar .nNotImaged .fracNotImaged   over the tracked localizations
%   .notes          anything assumed on the way; .text one paragraph saying all of it
%
% EXAMPLE
%   R = spt_channel_registration('load', projectDir);
%   [T1, P] = spt_partner_distance(Tracks(1), Tracks(2), spt_channel_registration('get', R, 'cellA'));
%   disp(P.text)
%   occ = cs_track_occupancy(T1, struct('key', 'ch2', 'dUm', 0.1));
%
% Registration is applied to whichever colour reg.moving names before any distance is taken.
if nargin < 3, reg = []; end
if nargin < 4 || ~isstruct(opts), opts = struct(); end
tMatch = lower(char(getf_(opts, 'tMatch', 'same')));
maxGap = getf_(opts, 'maxGapTp', 1);
farUm  = getf_(opts, 'farUm', 5);
pool   = lower(char(getf_(opts, 'pool', 'tracked')));
if ~any(strcmp(tMatch, {'same', 'nearest'}))
    error('spt_partner_distance:tMatch', 'tMatch must be ''same'' or ''nearest'', not ''%s''.', tMatch);
end
if ~any(strcmp(pool, {'tracked', 'all'}))
    error('spt_partner_distance:pool', 'pool must be ''tracked'' or ''all'', not ''%s''.', pool);
end

TBa = tb_(Ta); TBb = tb_(Tb);
keyA = TBa.channel; keyB = TBb.channel;
if isempty(keyB) || isempty(regexp(keyB, '^[a-z][a-z0-9_]*$', 'once'))
    error('spt_partner_distance:noKey', ['%s has no usable colour key (Tracks(k).timeBase.channel ' ...
        '''%s''), so there is no name to file its distance under.'], file_(Tb), keyB);
end
if strcmp(keyA, keyB)
    error('spt_partner_distance:sameColour', '%s and %s are both colour ''%s''.', file_(Ta), file_(Tb), keyB);
end
if any(strcmp(keyB, {'er', 'mito'}))
    error('spt_partner_distance:keyTaken', ['A tracked colour called ''%s'' would overwrite the ' ...
        'organelle distance of the same name.'], keyB);
end
if ~isfield(Ta, 'dist') || ~isstruct(Ta.dist), Ta.dist = struct(); end
if ~isfield(Ta, 'pairing') || ~isstruct(Ta.pairing), Ta.pairing = struct(); end
if isfield(Ta.dist, keyB) && ~isfield(Ta.pairing, keyB)
    error('spt_partner_distance:keyTaken', ['%s already has a distance called ''%s'' that is not a ' ...
        'partner distance; it is left alone.'], file_(Ta), keyB);
end

notes = {};
if isempty(reg)
    if ~getf_(opts, 'assumeRegistered', false)
        error('spt_partner_distance:noRegistration', ['No registration is recorded between %s and ' ...
            '%s. An uncorrected offset between two colours is typically 100-300 nm, the size of the ' ...
            'distances measured here, so none is computed. Record what was done with ' ...
            'spt_channel_registration, or pass assumeRegistered = true to proceed without (it is ' ...
            'then written into every output).'], keyA, keyB);
    end
    reg = spt_channel_registration('assumed', 'assumeRegistered was passed: no correction applied');
end
moved = any(strcmp(reg.kind, {'translation', 'affine'}));
if moved && ~any(strcmp(reg.moving, {keyA, keyB}))
    error('spt_partner_distance:movingUnknown', ['The registration moves colour ''%s'', but this ' ...
        'pair is %s and %s.'], reg.moving, keyA, keyB);
end

C = spt_pair_clock(TBa, TBb);
if ~C.ok, error('spt_partner_distance:noClock', '%s', C.why); end
if ~isfinite(C.nFrames(2))
    % Past the end of B's movie, B was not imaged. When nothing recorded how long that was, the last
    % frame B was seen on stands in for it.
    C.nFrames(2) = lastFrame_(Tb, TBb) + 1;
    notes{end+1} = sprintf(['%s''s frame count is not recorded; its last frame with a localization ' ...
        '(%d) is taken as the end of its movie.'], keyB, C.nFrames(2) - 1);
end

% ---- colour B: where it was, at which timepoint, on which track ----------------------------------
if strcmp(pool, 'tracked')
    M = Tb.matrix; [mB, nB, ~] = size(M);
    fb = frames_(TBb, reshape(M(:, :, 1), [], 1), file_(Tb));
    xb = reshape(M(:, :, 2), [], 1); yb = reshape(M(:, :, 3), [], 1);
    cb = reshape(repmat(1:nB, mB, 1), [], 1);
else
    as = spots_(Tb);
    fb = frames_(TBb, as.FRAME(:), file_(Tb)); xb = as.X(:); yb = as.Y(:); cb = NaN(size(xb));
end
ok = isfinite(fb) & isfinite(xb) & isfinite(yb);
fb = fb(ok); xb = xb(ok); yb = yb(ok); cb = cb(ok);
if moved && strcmp(reg.moving, keyB), [xb, yb] = spt_channel_registration('apply', reg, xb, yb); end
tpb = spt_pair_clock('tp', C, 2, fb);

% ---- colour A: its tracked localizations, and every detection -----------------------------------
M = Ta.matrix; [mA, nA, ~] = size(M);
fa = frames_(TBa, reshape(M(:, :, 1), [], 1), file_(Ta));
xa = reshape(M(:, :, 2), [], 1); ya = reshape(M(:, :, 3), [], 1);
if moved && strcmp(reg.moving, keyA), [xa, ya] = spt_channel_registration('apply', reg, xa, ya); end
[d, st, col, gap] = match_(xa, ya, spt_pair_clock('tp', C, 1, fa), xb, yb, tpb, cb, C, tMatch, maxGap, farUm);

as = spots_(Ta);
haveCloud = ~isempty(as.X);
if haveCloud
    fc = frames_(TBa, as.FRAME(:), file_(Ta)); xc = as.X(:); yc = as.Y(:);
    if moved && strcmp(reg.moving, keyA), [xc, yc] = spt_channel_registration('apply', reg, xc, yc); end
    [dc, stc] = match_(xc, yc, spt_pair_clock('tp', C, 1, fc), xb, yb, tpb, cb, C, tMatch, maxGap, farUm);
end

% ---- write ---------------------------------------------------------------------------------------
Ta.dist.(keyB) = reshape(d, mA, nA);
if haveCloud
    if ~isfield(Ta.allSpots, 'DIST') || ~isstruct(Ta.allSpots.DIST), Ta.allSpots.DIST = struct(); end
    Ta.allSpots.DIST.(keyB) = dc;
else
    stc = zeros(0, 1, 'int8');
end
tid = NaN(size(col));
if isfield(Tb, 'trackIDs') && ~isempty(Tb.trackIDs)
    hit = isfinite(col); tid(hit) = Tb.trackIDs(col(hit));
end
P = struct('ok', true, 'why', '', 'self', keyA, 'partner', keyB, 'partnerFile', file_(Tb), ...
    'clock', C, 'registration', reg, 'regText', spt_channel_registration('text', reg), ...
    'tMatch', tMatch, 'maxGapTp', maxGap, 'farUm', farUm, 'pool', pool, ...
    'status', reshape(st, mA, nA), 'partnerCol', reshape(col, mA, nA), ...
    'partnerTrackId', reshape(tid, mA, nA), 'gapTp', reshape(gap, mA, nA), 'cloudStatus', stc, ...
    'nMeasured', nnz(st == 1), 'nFar', nnz(st == 2), 'nNotImaged', nnz(st == 3), ...
    'fracNotImaged', nnz(st == 3) / max(nnz(st > 0), 1), 'notes', {notes}, 'text', '');
P.text = text_(P);
Ta.pairing.(keyB) = P;
end

% =================================================================================================
function [d, st, col, gap] = match_(xa, ya, tpa, xb, yb, tpb, cb, C, tMatch, maxGap, farUm)
% Nearest B at A's timepoint (or, for 'nearest', at B's nearest imaged one), one timepoint at a time.
n = numel(xa);
d = NaN(n, 1); st = zeros(n, 1, 'int8'); col = NaN(n, 1); gap = NaN(n, 1);
has = isfinite(xa) & isfinite(ya) & isfinite(tpa);
st(has) = 3;                                           % not imaged, unless B's frame is found below
if strcmp(tMatch, 'same')
    tq = tpa; im = spt_pair_clock('imaged', C, 2, tpa); tq(~im) = NaN;
else
    tq = spt_pair_clock('nearest', C, 2, tpa, maxGap);
end
q = find(has & isfinite(tq));
if isempty(q), return; end
gap(q) = tq(q) - tpa(q);
st(q) = 2; d(q) = farUm;                               % B was imaged: far, unless one is near

[tqs, o] = sort(tq(q)); q = q(o);
runEnd = [find(diff(tqs) ~= 0); numel(tqs)]; runStart = [1; runEnd(1:end-1) + 1];
[tbs, ob] = sort(tpb); xb = xb(ob); yb = yb(ob); cb = cb(ob);
[ub, firstB] = unique(tbs, 'first'); [~, lastB] = unique(tbs, 'last');
[inB, kB] = ismember(tqs(runStart), ub);
for u = 1:numel(runStart)
    if ~inB(u), continue; end                         % imaged, and B had nothing there at all
    ia = q(runStart(u):runEnd(u));
    ib = firstB(kB(u)):lastB(kB(u));
    D2 = (xa(ia) - xb(ib)') .^ 2 + (ya(ia) - yb(ib)') .^ 2;
    [m2, j] = min(D2, [], 2);
    dm = sqrt(m2); near = dm <= farUm;
    d(ia(near)) = dm(near); st(ia(near)) = 1; col(ia(near)) = cb(ib(j(near)));
end
end

function f = frames_(TB, c, nm)
% A TrackStruct time column back to 0-based frames. A build that does not record its unit is taken
% to be in frames (the default) — and refused if its numbers are not whole, since then they are
% seconds and which frame each one was cannot be known here.
if isempty(TB.unit)
    v = c(isfinite(c));
    if any(abs(v - round(v)) > 1e-6)
        error('spt_partner_distance:unitUnknown', ['%s was built with times in seconds by a version ' ...
            'that did not record it; rebuild it so each time can go back to its frame.'], nm);
    end
end
f = spt_time_base('frames', TB, c);
end

function TB = tb_(T)
if isfield(T, 'timeBase') && isstruct(T.timeBase) && ~isempty(T.timeBase)
    TB = spt_time_base('from', T.timeBase);
    TB.channel = lower(TB.channel);
else
    TB = spt_time_base('default');
end
if ~isfinite(TB.dt_s) && isfield(T, 'frameInterval') && isfinite(T.frameInterval) && T.frameInterval > 0 ...
        && T.frameInterval ~= 1
    TB.dt_s = T.frameInterval;
end
end

function as = spots_(T)
as = struct('FRAME', [], 'X', [], 'Y', []);
if isfield(T, 'allSpots') && isstruct(T.allSpots) && all(isfield(T.allSpots, {'FRAME', 'X', 'Y'}))
    as = T.allSpots;
end
end

function n = lastFrame_(T, TB)
n = -1;
if isfield(T, 'matrix') && ~isempty(T.matrix)
    n = max([n; frames_(TB, reshape(T.matrix(:, :, 1), [], 1), file_(T))], [], 'omitnan');
end
as = spots_(T);
if ~isempty(as.FRAME), n = max([n; frames_(TB, as.FRAME(:), file_(T))], [], 'omitnan'); end
end

function s = text_(P)
tot = P.nMeasured + P.nFar + P.nNotImaged;
s = sprintf(['%s to %s: of %d tracked localizations, %d had a %s localization within %g um ' ...
    '(the distance to it), %d had none that near (%g um), and %d (%.0f%%) were not measured ' ...
    'because %s was not imaged at that timepoint (NaN).'], P.self, P.partner, tot, P.nMeasured, ...
    P.partner, P.farUm, P.nFar, P.farUm, P.nNotImaged, 100 * P.fracNotImaged, P.partner);
if strcmp(P.tMatch, 'nearest')
    s = sprintf('%s Where %s had no frame at the same timepoint, its nearest within %d timepoint(s) was used.', ...
        s, P.partner, P.maxGapTp);
end
s = sprintf('%s %s Registration: %s.', s, P.clock.text, P.regText);
for i = 1:numel(P.notes), s = sprintf('%s %s', s, P.notes{i}); end
end

function s = file_(T)
s = ''; if isfield(T, 'file'), s = char(T.file); end
end

function v = getf_(s, f, d)
v = d; if isfield(s, f) && ~isempty(s.(f)), v = s.(f); end
end
