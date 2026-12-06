function varargout = spt_dcspt_trackstruct(varargin)
%SPT_DCSPT_TRACKSTRUCT  A build's two-colour cells as dcSPT's TrackStruct: both colours in one element.
%
% IN PLAIN WORDS
%   This pipeline builds one element per colour (<cell>__ch1 and <cell>__ch2, or a dcSPT project's
%   <cell>_c1 and <cell>_c2), each on its own frames. dcSPT's two-colour TrackStruct (its
%   dc_trackstruct) holds both colours of a cell in ONE element: colour 1's tracks first, colour 2's
%   after, with a flag per track saying which colour it is, and the frame column the acquisition
%   timepoint the two colours share. This writes that struct from a build, with dcSPT's fields in
%   dcSPT's order, so a file written here and one written by dcSPT are read the same way.
%
% HOW TO CALL IT
%   [T, info] = spt_dcspt_trackstruct(Tracks, projectDir)     every two-colour cell of the build; the
%                                                             registration from the project's record
%   [T, info] = spt_dcspt_trackstruct(Tracks, reg)            with a registration record instead
%   [T, info] = spt_dcspt_trackstruct(..., opts)              opts.cells: which cells (default all)
%                                                             opts.assumeRegistered: go on where none
%                                                             is recorded (said in info)
%   f = spt_dcspt_trackstruct('write', projectDir, T, info)   writes <project>/analysis/dual/
%                                                             TrackStruct_dual.mat (Tracks, about)
%
% ONE ELEMENT (dcSPT's fields; see dc_trackstruct there)
%   file             the cell
%   lengths matrix center rawSteps steps MSD MSDerror MSDstdev CSD CSDnorm rawVector vector
%                    as this pipeline's build computes them, on the SHARED clock:
%   matrix           [nF x nT x 3] = timepoint, x, y. The timepoint is spt_pair_clock's (0-based;
%                    dcSPT's "TIMEPOINT less one"), so a colour-1 row and a colour-2 row with the same
%                    value are the same moment. x, y um in this pipeline's origin, REGISTERED: the
%                    moving colour of the registration record is moved, as in spt_pair_spots
%   intens           [nF x nT x 3] mean, max, integrated intensity, from the build (NaN where the
%                    build has none)
%   allSpots         .FRAME (timepoint) .X .Y of every detection, tracked or not, and .CH2
%   dist             struct(): per-localization distances stay with the one-colour build
%   trackIDs         each track's TRACK_ID in its colour's tracks file
%   cellTrackIDs     its trackId in spt_pair_spots, which the Pairs tab's events (trackA, trackB) use
%   channel isCh2    1 or 2 per track, and the same as a logical: Tracks(k).matrix(:, Tracks(k).isCh2, :)
%                    is colour 2
%   channelKeys      the two colour keys, in that order (sorted)
%   frameInterval    seconds per timepoint (spt_pair_spots' D.dt)
%   calib            colour 1's, with dt_s per timepoint
%
% Saved, as dcSPT saves it, under analysis/dual/ rather than analysis/: this pipeline takes any .mat
% in analysis/ that holds a Tracks variable for a build, and would analyse both colours as one.
%
% EXAMPLE
%   [T, info] = spt_dcspt_trackstruct(Tracks, proj);
%   spt_dcspt_trackstruct('write', proj, T, info);
%   c2 = T(1).matrix(:, T(1).isCh2, :);           % the first cell's colour-2 tracks
if ischar(varargin{1}) || isstring(varargin{1})
    assert(strcmpi(varargin{1}, 'write'), 'spt_dcspt_trackstruct:mode', 'Unknown mode "%s".', varargin{1});
    varargout{1} = write_(varargin{2:end});
    return
end
Tracks = varargin{1};
regSrc = ''; if nargin >= 2, regSrc = varargin{2}; end
opts = struct(); if nargin >= 3 && isstruct(varargin{3}), opts = varargin{3}; end
cells = spt_pair_cells(Tracks);
if isfield(opts, 'cells') && ~isempty(opts.cells), cells = intersect(cells, cellstr(opts.cells), 'stable'); end
po = struct('assumeRegistered', isfield(opts, 'assumeRegistered') && isequal(opts.assumeRegistered, true));

T = repmat(emptyT_(), 1, 0);
info = struct('cells', {{}}, 'skipped', struct('cell', {}, 'why', {}), 'notes', {{}}, 'text', '');
for c = 1:numel(cells)
    try
        D = spt_pair_spots(Tracks, cells{c}, regSrc, po);
        T(end + 1) = one_(D, Tracks); %#ok<AGROW>
        info.cells{end + 1} = cells{c};
        info.notes{end + 1} = sprintf('%s: %d %s and %d %s tracks. %s Registration: %s.', cells{c}, ...
            nnz(~T(end).isCh2), D.keys{1}, nnz(T(end).isCh2), D.keys{2}, D.clock.text, D.regText);
    catch ME
        info.skipped(end + 1) = struct('cell', cells{c}, 'why', ME.message);
    end
end
if isempty(cells)
    info.text = 'The build has no two-colour cell: nothing to write.';
else
    info.text = sprintf('%d of %d two-colour cell(s) in dcSPT''s TrackStruct.', numel(info.cells), numel(cells));
    for i = 1:numel(info.skipped)
        info.text = sprintf('%s Not %s: %s', info.text, info.skipped(i).cell, info.skipped(i).why);
    end
end
varargout = {T, info};
end

% =================================================================================================
function T = one_(D, Tracks)
% dc_trackstruct's assembly, from spt_pair_spots' table instead of dcSPT's dataset
S = D.spots;
[~, o] = sortrows([double(S.ch), S.trackId, S.tp]);        % colour 1 first; within a track, in time
A = S(o, :);
[g, id] = findgroups(A.trackId);
n = numel(id);
T = emptyT_();
T.file = char(D.cell);
T.frameInterval = D.dt;
T.channelKeys = D.keys;
if n == 0
    T.lengths = zeros(0, 1); T.matrix = nan(0, 0, 3); T.trackIDs = zeros(0, 1); T.cellTrackIDs = zeros(0, 1);
    T.channel = zeros(1, 0); T.isCh2 = false(1, 0);
else
    first = accumarray(g, (1:numel(g))', [n 1], @min);
    len = accumarray(g, 1, [n 1]);
    r = (1:numel(g))' - first(g) + 1;
    m = max(len);
    lin = sub2ind([m n], r, g);
    F = nan(m, n); X = F; Y = F;
    F(lin) = A.tp; X(lin) = A.x; Y(lin) = A.y;
    matrix = cat(3, F, X, Y);

    % ==== kinematics: the build's (TrackImporter_direct), as dc_trackstruct computes them ====
    center = matrix - matrix(1, :, :);
    dT1 = F(2:m, :) - F(1:m - 1, :);
    dS1 = sqrt((X(2:m, :) - X(1:m - 1, :)).^2 + (Y(2:m, :) - Y(1:m - 1, :)).^2);
    rawSteps = nan(m - 1, n, 2); rawSteps(:, :, 1) = dT1; rawSteps(:, :, 2) = dS1;
    steps = dS1 ./ dT1;
    CSD = cumsum(dS1, 1);
    if any(dT1(isfinite(dT1)) == 0)
        error('spt_dcspt_trackstruct:doubleLag', 'a timepoint registered twice within a track of %s', T.file);
    end
    sumSD = zeros(m - 1, n); sumSD2 = zeros(m - 1, n); cntSD = zeros(m - 1, n);
    for q = 1:m - 1
        df  = F(1 + q:m, :) - F(1:m - q, :);
        dsq = (X(1 + q:m, :) - X(1:m - q, :)).^2 + (Y(1 + q:m, :) - Y(1:m - q, :)).^2;
        valid = isfinite(df) & isfinite(dsq) & df >= 1 & df <= (m - 1) & abs(df - round(df)) < 1e-6 & dsq > 0;
        if ~any(valid(:)), continue; end
        [rr, cc] = find(valid); rr = rr(:); cc = cc(:);
        l2 = sub2ind(size(df), rr, cc);
        lagv = round(df(l2)); lagv = lagv(:); dv = dsq(l2); dv = dv(:);
        sumSD  = sumSD  + accumarray([lagv, cc], dv,    [m - 1, n], @sum, 0);
        sumSD2 = sumSD2 + accumarray([lagv, cc], dv.^2, [m - 1, n], @sum, 0);
        cntSD  = cntSD  + accumarray([lagv, cc], 1,     [m - 1, n], @sum, 0);
    end
    MSD = sumSD ./ cntSD;
    MSDvar = sumSD2 ./ cntSD - MSD.^2; MSDvar(MSDvar < 0) = 0;
    MSDstdev = sqrt(MSDvar);
    noPair = cntSD == 0;
    MSD(noPair) = NaN; MSDstdev(noPair) = NaN;
    MSDerror = MSDstdev ./ sqrt(cntSD); MSDerror(noPair) = NaN;
    Totals = nan(1, n);
    ok = len >= 2;
    if m >= 2, Totals(ok) = CSD(sub2ind([m - 1 n], len(ok) - 1, find(ok))); end
    CSDnorm = CSD ./ Totals;
    rawVector = nan(m - 1, n, 2);
    rawVector(:, :, 1) = diff(X, 1, 1); rawVector(:, :, 2) = diff(Y, 1, 1);
    vector = rawVector ./ rawSteps(:, :, 1);

    % intensities, from each colour's element of the build
    I = nan(m, n, 3);
    for i = 1:2
        Tk = Tracks(D.elements(i));
        if ~isfield(Tk, 'intens') || isempty(Tk.intens) || size(Tk.intens, 3) < 3, continue; end
        w = find(double(A.ch) == i);
        okI = A.row(w) <= size(Tk.intens, 1) & A.trackLocal(w) <= size(Tk.intens, 2);
        w = w(okI);
        for z = 1:3
            src = sub2ind(size(Tk.intens), A.row(w), A.trackLocal(w), repmat(z, numel(w), 1));
            dst = sub2ind([m n 3], r(w), g(w), repmat(z, numel(w), 1));
            I(dst) = Tk.intens(src);
        end
    end

    T.lengths = len; T.matrix = matrix; T.center = center; T.rawSteps = rawSteps; T.steps = steps;
    T.MSD = MSD; T.MSDerror = MSDerror; T.MSDstdev = MSDstdev; T.CSD = CSD; T.CSDnorm = CSDnorm;
    T.rawVector = rawVector; T.vector = vector; T.intens = I;
    T.trackIDs = A.trackIdSrc(first); T.cellTrackIDs = id;
    T.channel = reshape(double(A.ch(first)), 1, []);
    T.isCh2 = T.channel == 2;
end
T.allSpots = allSpots_(D, Tracks);
T.dist = struct();
T.calib = calib_(Tracks(D.elements(1)), D.dt);
end

function a = allSpots_(D, Tracks)
% every detection of both colours on the shared clock, the moving colour registered
a = struct('FRAME', zeros(0, 1), 'X', zeros(0, 1), 'Y', zeros(0, 1), 'CH2', false(0, 1));
C = D.clock; reg = D.registration;
moved = any(strcmp(reg.kind, {'translation', 'affine'}));
for i = 1:2
    Tk = Tracks(D.elements(i));
    if ~isfield(Tk, 'allSpots') || ~isstruct(Tk.allSpots) || ~isfield(Tk.allSpots, 'FRAME'), continue; end
    TB = tb_(Tk);
    f = spt_time_base('frames', TB, double(Tk.allSpots.FRAME(:)));
    x = double(Tk.allSpots.X(:)); y = double(Tk.allSpots.Y(:));
    ok = isfinite(f) & isfinite(x) & isfinite(y);
    f = f(ok); x = x(ok); y = y(ok);
    if moved && strcmp(reg.moving, D.keys{i}), [x, y] = spt_channel_registration('apply', reg, x, y); end
    a.FRAME = [a.FRAME; spt_pair_clock('tp', C, i, f)];
    a.X = [a.X; x]; a.Y = [a.Y; y];
    a.CH2 = [a.CH2; repmat(i == 2, numel(f), 1)];
end
end

function TB = tb_(T)
% the colour's time base, with the build's frame interval where the time base has none (as
% spt_pair_spots reads it)
TB = spt_time_base('from', T.timeBase);
TB.channel = lower(TB.channel);
if ~isfinite(TB.dt_s) && isfield(T, 'frameInterval') && isfinite(T.frameInterval) && T.frameInterval > 0 ...
        && T.frameInterval ~= 1
    TB.dt_s = T.frameInterval;
end
end

function c = calib_(Tk, dt)
c = struct('pixSizeUm', NaN, 'fovUm', NaN, 'dt_s', dt, 'precNm', 30, 'binNm', 30, ...
    'src', struct('pixSizeUm', 'unknown', 'fovUm', 'unknown', 'dt_s', 'per timepoint', 'precNm', 'default', 'binNm', 'default'));
if isfield(Tk, 'calib') && isstruct(Tk.calib)
    for f = {'pixSizeUm', 'fovUm', 'precNm', 'binNm'}
        if isfield(Tk.calib, f{1}) && ~isempty(Tk.calib.(f{1})), c.(f{1}) = Tk.calib.(f{1}); end
        if isfield(Tk.calib, 'src') && isstruct(Tk.calib.src) && isfield(Tk.calib.src, f{1})
            c.src.(f{1}) = Tk.calib.src.(f{1});
        end
    end
end
end

function T = emptyT_()
% dcSPT's fields, in dcSPT's order (dc_trackstruct's emptyT)
T = struct('file', '', 'lengths', [], 'matrix', [], 'center', [], 'rawSteps', [], 'steps', [], 'MSDdata', [], ...
    'MSD', [], 'MSDerror', [], 'MSDstdev', [], 'CSD', [], 'CSDnorm', [], 'rawVector', [], 'vector', [], ...
    'intens', [], 'allSpots', [], 'dist', struct(), 'trackIDs', [], 'frameInterval', NaN, 'calib', [], ...
    'cellTrackIDs', [], 'channel', [], 'isCh2', [], 'channelKeys', {{}});
end

% =================================================================================================
function f = write_(proj, T, info)
% <project>/analysis/dual/TrackStruct_dual.mat: the variable Tracks, as dcSPT writes it, and about,
% what made it (which cells, the clock and registration of each, which were left out and why)
assert(~isempty(proj) && isfolder(proj), 'spt_dcspt_trackstruct:project', 'No project folder to write into.');
d = fullfile(proj, 'analysis', 'dual');
if ~isfolder(d), mkdir(d); end
f = fullfile(d, 'TrackStruct_dual.mat');
Tracks = T;
about = struct('madeBy', 'SPTinMatlab spt_dcspt_trackstruct', 'made', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), ...
    'cells', {info.cells}, 'notes', {info.notes}, 'skipped', {info.skipped}, 'text', info.text);
save(f, 'Tracks', 'about', '-v7.3');
end
