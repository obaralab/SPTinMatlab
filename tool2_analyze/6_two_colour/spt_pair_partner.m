function [O, info] = spt_pair_partner(Tracks, k, regSrc, opts)
%SPT_PAIR_PARTNER  For one colour of a built cell: the other colour, placed in this one's movie.
%
% IN PLAIN WORDS
%   The players of Tools 3 and 4 show one element of a build: one colour of one cell. This finds the
%   same cell's other colour in the build (<cell>__<key>, by the key in timeBase.channel) and hands
%   its tracked spots to spt_pair_overlay. That moves them to this colour's frame at the same
%   timepoint and into this colour's coordinates.
%
% HOW TO CALL IT
%   O = spt_pair_partner(Tracks, k, projectDir)     the other colour of Tracks(k)'s cell; the
%                                                   registration from the project's record
%   O = spt_pair_partner(Tracks, k, reg)            with a registration record instead
%   O = spt_pair_partner(..., struct('key', 'ch3')) which other colour, when the cell has more than
%                                                   two (default: the first other key, sorted)
%   O = spt_pair_partner(..., struct('pxUm', px))   also O.px, what the players take (R.partner of
%                                                   spt_track_movie): .x .y in 1-based pixels of
%                                                   this colour's movie (um / px + 1), .frame
%                                                   .trackId .key .text
%   [O, info] = ...                                 O is [] when there is nothing to draw, and
%                                                   info.text says why
%
% OUTPUT
%   O     spt_pair_overlay's output, plus .element (the other colour's index in Tracks) and .cell
%   info  .text  why O is empty, or O.text
%         .keys  every other colour this cell has in the build
%
% A missing or unreadable registration record does not stop it: the other colour is then drawn as
% tracked, and O.text says so.
%
% EXAMPLE
%   O = spt_pair_partner(Tracks, 3, projectDir);
%   if ~isempty(O), now = O.frame == 12; plot(O.x(now), O.y(now), 'co'); end
if nargin < 3, regSrc = ''; end
if nargin < 4 || ~isstruct(opts), opts = struct(); end
O = []; info = struct('text', '', 'keys', {{}});
if isempty(Tracks) || k < 1 || k > numel(Tracks), info.text = 'no such element'; return; end

[~, cellOf, keyOf] = spt_pair_cells(Tracks);
if isempty(cellOf{k})
    info.text = 'this element is not one colour of a two-colour cell (<cell>__<key>)'; return
end
sib = find(strcmp(cellOf, cellOf{k}) & ~strcmp(keyOf, keyOf{k}));
if isempty(sib), info.text = sprintf('the build has no other colour of %s', cellOf{k}); return; end
[info.keys, o] = sort(keyOf(sib)); sib = sib(o);
j = sib(1);
if isfield(opts, 'key') && ~isempty(opts.key)
    j = sib(strcmpi(keyOf(sib), char(opts.key)));
    if isempty(j), info.text = sprintf('%s has no colour ''%s'' in the build', cellOf{k}, opts.key); return; end
    j = j(1);
end

% ---- the registration: a record, or the project's (never fatal here) ----------------------------
reg = []; regNote = '';
if isstruct(regSrc)
    reg = regSrc;
elseif ~isempty(regSrc)
    try
        R = spt_channel_registration('load', char(regSrc));
        reg = spt_channel_registration('get', R, cellOf{k});
    catch ME
        regNote = sprintf(' (The registration record could not be read: %s)', ME.message);
    end
end

% ---- the other colour's tracked spots, on its own frames -----------------------------------------
TBk = tb_(Tracks(k)); TBj = tb_(Tracks(j));
M = Tracks(j).matrix;
if isempty(M), info.text = sprintf('%s has no tracks', Tracks(j).file); return; end
[m, n, ~] = size(M);
t = reshape(M(:, :, 1), [], 1);
if isempty(TBj.unit)
    v = t(isfinite(t));
    if any(abs(v - round(v)) > 1e-6)
        info.text = sprintf(['%s was built with times in seconds by a version that did not record it; ' ...
            'rebuild it to draw it beside %s.'], Tracks(j).file, keyOf{k});
        return
    end
end
f = spt_time_base('frames', TBj, t);
x = reshape(M(:, :, 2), [], 1); y = reshape(M(:, :, 3), [], 1);
c = reshape(repmat(1:n, m, 1), [], 1);
ok = isfinite(f) & isfinite(x) & isfinite(y);
id = c;
if isfield(Tracks, 'trackIDs') && numel(Tracks(j).trackIDs) >= n, id = double(Tracks(j).trackIDs(c)); id = id(:); end
P = struct('frame', f(ok), 'x', x(ok), 'y', y(ok), 'trackId', id(ok));

O = spt_pair_overlay(TBk, TBj, P, reg);
O.element = j; O.cell = cellOf{k};
O.text = [O.text regNote];
if isfield(opts, 'pxUm') && isfinite(opts.pxUm) && opts.pxUm > 0
    O.px = struct('x', O.x / opts.pxUm + 1, 'y', O.y / opts.pxUm + 1, 'frame', O.frame, ...
        'trackId', O.trackId, 'key', O.key, 'text', O.text);
end
info.text = O.text;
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
