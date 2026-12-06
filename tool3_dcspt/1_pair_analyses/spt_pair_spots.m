function [D, info] = spt_pair_spots(Tracks, which, regSrc, opts)
%SPT_PAIR_SPOTS  The two colours of one cell as ONE list of spots on one clock — what the pair
%analyses take.
%
% IN PLAIN WORDS
%   A build keeps each colour of a cell as an element of its own (<cell>__ch1, <cell>__ch2), each on
%   its own frame numbers. The pair analyses ported from dcSPT — spt_pair_steps, spt_pair_drift,
%   spt_comotion, spt_comotion_null, spt_pair_kinetics, spt_pair_hmm, spt_pair_events — want both
%   colours in one table, where the moment is a column (the acquisition timepoint) and the
%   coordinates are registered. This makes that table from a build, and nothing else.
%
% HOW TO CALL IT
%   D = spt_pair_spots(Tracks, 'cellA', projectDir)      the two colours of cell 'cellA'; the
%                                                        registration from the project's record
%   D = spt_pair_spots(Tracks, [k1 k2], reg)             two elements by index, and a registration
%                                                        record (spt_channel_registration)
%   D = spt_pair_spots(..., opts)                        opts.assumeRegistered = true to go on
%                                                        without one (then recorded in D)
%   [D, info] = ...
%
% THE TABLE  D.spots, one row per tracked localization of either colour:
%   trackId      unique across the cell: colour 1's columns are 1..n1, colour 2's follow
%   ch           categorical, the colour key, categories in the order of D.keys
%   tp           the acquisition timepoint (spt_pair_clock): what "the same moment" means
%   frame page   the colour's own 0-based frame and the page of its movie
%   x y          um, REGISTERED: the moving colour of the registration record is moved
%   trackLocal   the column of that colour's Tracks(k).matrix
%   row          and the row of that column (for its intensity, Tracks(k).intens)
%   trackIdSrc   that track's TRACK_ID in the colour's tracks file
%
% OUTPUT D
%   .cell .keys .files .elements     which cell, its two colour keys, their Tracks(k).file and k
%   .spots                           the table above
%   .dt          seconds per timepoint — opts.dt for spt_pair_kinetics and spt_pair_hmm. It is the
%                faster colour's page interval times the pages in one timepoint, from the colours'
%                own frame intervals. Where the frames came from a frame-times file (unevenly spaced)
%                it is the nominal (median) interval, and info.text says so.
%   .clock       spt_pair_clock: matched / subsampled / partial / disjoint, and its sentence
%   .registration .regText           what made the coordinates comparable
%   .text        one paragraph
%
% EXAMPLE
%   D  = spt_pair_spots(Tracks, 'cellA', projectDir);
%   S  = spt_pair_drift(spt_pair_steps(D));
%   R  = spt_comotion(S, struct('nearUm', 0.5));
%   K  = spt_pair_kinetics(D, struct('dt', D.dt));
%   E  = spt_pair_events(K, struct('cell', D.cell));
if nargin < 3, regSrc = ''; end
if nargin < 4 || ~isstruct(opts), opts = struct(); end
info = struct('text', '', 'notes', {{}});

% ---- which two elements --------------------------------------------------------------------------
[~, cellOf, keyOf] = spt_pair_cells(Tracks);
if ischar(which) || isstring(which)
    cellName = char(which);
    ks = find(strcmp(cellOf, cellName));
    if numel(ks) < 2
        error('spt_pair_spots:notTwo', ['The build has %d colour(s) of cell ''%s''; two are needed. ' ...
            '(Two-colour cells are named <cell>__<colour>, with the colour in timeBase.channel.)'], numel(ks), cellName);
    end
    [~, o] = sort(keyOf(ks)); ks = ks(o);
    if numel(ks) > 2
        info.notes{end+1} = sprintf('%s has %d colours; the first two, %s and %s, are used.', ...
            cellName, numel(ks), keyOf{ks(1)}, keyOf{ks(2)});
        ks = ks(1:2);
    end
else
    ks = double(which(:)');
    assert(numel(ks) == 2 && all(ks >= 1 & ks <= numel(Tracks)), 'spt_pair_spots:which', ...
        'which must be a cell name or two indices into Tracks.');
    cellName = cellOf{ks(1)};
    if isempty(cellName), cellName = char(Tracks(ks(1)).file); end
end
keys = keyOf(ks);
if any(cellfun(@isempty, keys)) || strcmp(keys{1}, keys{2})
    error('spt_pair_spots:keys', 'Tracks(%d) and Tracks(%d) are not two different colours (keys ''%s'', ''%s'').', ...
        ks(1), ks(2), keys{1}, keys{2});
end

% ---- the registration ----------------------------------------------------------------------------
if isstruct(regSrc)
    reg = regSrc;
else
    R = spt_channel_registration('load', char(regSrc));
    reg = spt_channel_registration('get', R, cellName);
end
if isempty(reg)
    if ~(isfield(opts, 'assumeRegistered') && isequal(opts.assumeRegistered, true))
        error('spt_pair_spots:noRegistration', ['No registration is recorded for %s, so its two ' ...
            'colours'' coordinates are not comparable. Record one with spt_channel_registration, ' ...
            'or pass assumeRegistered = true (then said in D.regText).'], cellName);
    end
    reg = spt_channel_registration('assumed', 'assumeRegistered was passed: no correction applied');
end
moved = any(strcmp(reg.kind, {'translation', 'affine'}));
if moved && ~any(strcmp(reg.moving, keys))
    error('spt_pair_spots:movingUnknown', 'The registration moves colour ''%s'', but this cell is %s and %s.', ...
        reg.moving, keys{1}, keys{2});
end

% ---- one clock -----------------------------------------------------------------------------------
TB = {tb_(Tracks(ks(1))), tb_(Tracks(ks(2)))};
C = spt_pair_clock(TB{1}, TB{2});
if ~C.ok, error('spt_pair_spots:noClock', '%s', C.why); end
pgI = [TB{1}.dt_s TB{2}.dt_s] ./ [TB{1}.frameStride TB{2}.frameStride];
dtTp = C.P * min(pgI(isfinite(pgI)));
if isempty(dtTp) || ~isfinite(dtTp), dtTp = NaN; info.notes{end+1} = 'No frame interval is recorded, so D.dt is NaN.'; end
if any(strcmp(TB{1}.times, 'file')) || any(strcmp(TB{2}.times, 'file'))
    info.notes{end+1} = sprintf(['The frames came from a frame-times file and are not evenly spaced; ' ...
        'D.dt (%.4g s) is the nominal interval, so rates are per nominal timepoint.'], dtTp);
end

% ---- the table -----------------------------------------------------------------------------------
parts = cell(1, 2); off = 0;
for i = 1:2
    T = Tracks(ks(i));
    M = T.matrix; [m, n, ~] = size(M);
    if isempty(M), m = 0; n = 0; end
    f = spt_time_base('frames', TB{i}, reshape(M(:, :, 1), [], 1));
    if isempty(TB{i}.unit)
        v = M(:, :, 1); v = v(isfinite(v));
        if any(abs(v - round(v)) > 1e-6)
            error('spt_pair_spots:unitUnknown', ['%s was built with times in seconds by a version that ' ...
                'did not record it; rebuild it so each time can go back to its frame.'], T.file);
        end
    end
    x = reshape(M(:, :, 2), [], 1); y = reshape(M(:, :, 3), [], 1);
    col = reshape(repmat(1:n, m, 1), [], 1); row = reshape(repmat((1:m)', 1, n), [], 1);
    ok = isfinite(f) & isfinite(x) & isfinite(y);
    f = f(ok); x = x(ok); y = y(ok); col = col(ok); row = row(ok);
    if moved && strcmp(reg.moving, keys{i}), [x, y] = spt_channel_registration('apply', reg, x, y); end
    src = NaN(size(col));
    if isfield(T, 'trackIDs') && numel(T.trackIDs) >= n, src = double(T.trackIDs(col)); src = src(:); end
    parts{i} = table(col + off, repmat(i, numel(col), 1), spt_pair_clock('tp', C, i, f), f, ...
        spt_time_base('page', TB{i}, f), x, y, col, row, src, ...
        'VariableNames', {'trackId', 'chIdx', 'tp', 'frame', 'page', 'x', 'y', 'trackLocal', 'row', 'trackIdSrc'});
    off = off + n;
end
S = [parts{1}; parts{2}];
S.ch = categorical(S.chIdx, [1 2], keys);
S = movevars(removevars(S, 'chIdx'), 'ch', 'After', 'trackId');
S = sortrows(S, {'trackId', 'tp'});

D = struct('cell', cellName, 'keys', {keys}, 'files', {{char(Tracks(ks(1)).file), char(Tracks(ks(2)).file)}}, ...
    'elements', ks, 'spots', S, 'dt', dtTp, 'clock', C, 'registration', reg, ...
    'regText', spt_channel_registration('text', reg), 'text', '');
D.text = sprintf(['%s: %d %s and %d %s localizations on %d tracks, one timepoint = %.4g s. %s ' ...
    'Registration: %s.'], cellName, nnz(S.ch == keys{1}), keys{1}, nnz(S.ch == keys{2}), keys{2}, ...
    off, dtTp, C.text, D.regText);
for i = 1:numel(info.notes), D.text = sprintf('%s %s', D.text, info.notes{i}); end
info.text = D.text;
end

% =================================================================================================
function TB = tb_(T)
TB = spt_time_base('from', T.timeBase);
TB.channel = lower(TB.channel);
if ~isfinite(TB.dt_s) && isfield(T, 'frameInterval') && isfinite(T.frameInterval) && T.frameInterval > 0 ...
        && T.frameInterval ~= 1
    TB.dt_s = T.frameInterval;
end
end
