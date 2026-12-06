function O = spt_pair_overlay(TBhere, TBother, P, reg)
%SPT_PAIR_OVERLAY  The other colour, placed in this colour's movie: its spots at the same moment, in
%this colour's coordinates.
%
% IN PLAIN WORDS
%   To look at two colours together you watch ONE movie (the one being curated or played) and draw
%   the other colour on top. Two things have to be put right first.
%   - The moment. The other colour's frame g is not this colour's frame g when the two are
%     interleaved, subsampled or strobed. Each of its spots goes to this colour's frame at the same
%     acquisition timepoint (spt_pair_clock). A spot at a timepoint this colour has no frame for is
%     left out.
%   - The place. The two colours are not in register on the camera. The spots are moved by the
%     project's registration record (spt_channel_registration) into THIS colour's coordinates:
%     forwards when the record moves the other colour, backwards when it moves this one.
%
%   This is for looking only. Unlike the partner distance, it still draws the other colour when no
%   registration is recorded, and says so (O.registered is false, and O.text says it). Seeing the
%   two together is how one finds out whether they need registering.
%
% HOW TO CALL IT
%   O = spt_pair_overlay(TBhere, TBother, P, reg)
%     TBhere, TBother  the two colours' time bases (spt_time_base; Tracks(k).timeBase)
%     P                the other colour's spots: .frame (its own 0-based frames), .x .y (um, as it
%                      was tracked), .trackId. A struct of columns, or a table.
%     reg              a registration record (spt_channel_registration 'get'), or [] for none
%
% OUTPUT O
%   .ok .why         false, and why, when the two colours share no clock (then nothing is placed)
%   .key .keyHere    the other colour's key, and this one's
%   .frame           this colour's 0-based frame at each spot's timepoint; NaN where this colour has
%                    no frame then
%   .tp              the timepoint
%   .x .y            um, in this colour's coordinates
%   .trackId         as given
%   .registered      false when no record applies (positions as tracked)
%   .regText         the record in words
%   .nOff            spots at a timepoint with no frame of this colour (not drawn)
%   .clock           spt_pair_clock
%   .text            one line for a tooltip or a title
%
% EXAMPLE
%   P = struct('frame', f, 'x', x, 'y', y, 'trackId', id);      % colour b's spots
%   O = spt_pair_overlay(Ta.timeBase, Tb.timeBase, P, rec);
%   now = O.frame == 12;
%   plot(O.x(now), O.y(now), 'co')                              % colour b at colour a's frame 12
if nargin < 4, reg = []; end
if istable(P), P = table2struct(P, 'ToScalar', true); end
f = col_(P.frame); x = col_(P.x); y = col_(P.y);
id = NaN(size(f)); if isfield(P, 'trackId'), id = col_(P.trackId); end

TBh = spt_time_base('from', TBhere); TBo = spt_time_base('from', TBother);
kh = lower(char(TBh.channel)); ko = lower(char(TBo.channel));
if isempty(kh), kh = 'this colour'; end
if isempty(ko), ko = 'the other colour'; end
O = struct('ok', true, 'why', '', 'key', ko, 'keyHere', kh, 'frame', NaN(size(f)), ...
    'tp', NaN(size(f)), 'x', x, 'y', y, 'trackId', id, 'registered', false, ...
    'regText', 'no registration recorded', 'nOff', 0, 'clock', [], 'text', '');

% ---- the moment ----------------------------------------------------------------------------------
C = spt_pair_clock(TBh, TBo); O.clock = C;
if ~C.ok
    O.ok = false; O.why = C.why;
    O.text = sprintf('%s is not drawn: %s', ko, C.why);
    return
end
O.tp = spt_pair_clock('tp', C, 2, f);
[has, fh] = spt_pair_clock('imaged', C, 1, O.tp);
fh(~has) = NaN;
O.frame = fh;
O.nOff = nnz(~has & isfinite(f));

% ---- the place -----------------------------------------------------------------------------------
if ~isempty(reg)
    if any(strcmp(reg.kind, {'translation', 'affine'}))
        if strcmpi(reg.moving, ko)
            [O.x, O.y] = spt_channel_registration('apply', reg, x, y); O.registered = true;
        elseif strcmpi(reg.moving, kh)
            back = spt_channel_registration('inverse', reg);
            [O.x, O.y] = spt_channel_registration('apply', back, x, y); O.registered = true;
        else
            O.regText = sprintf('the record moves ''%s'', which is neither %s nor %s', reg.moving, kh, ko);
        end
    else
        O.registered = true;                          % upstream: the files are already in register
    end
    if O.registered, O.regText = spt_channel_registration('text', reg); end
end

% ---- in words ------------------------------------------------------------------------------------
if O.registered
    s = sprintf('%s at the same timepoint, registered (%s).', ko, O.regText);
else
    s = sprintf(['%s at the same timepoint, drawn AS TRACKED: %s, so it can sit 100-300 nm off ' ...
        'where the colours are not in register.'], ko, O.regText);
end
if O.nOff > 0
    s = sprintf('%s %d of its %d spots fall at timepoints with no %s frame and are not drawn.', ...
        s, O.nOff, nnz(isfinite(f)), kh);
end
O.text = s;
end

function v = col_(v)
v = double(v(:));
end
