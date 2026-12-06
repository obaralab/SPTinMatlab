function varargout = spt_pair_clock(varargin)
%SPT_PAIR_CLOCK  Two colours of one cell on one integer clock: the acquisition timepoint.
%
% IN PLAIN WORDS
%   Each colour numbers its own frames 0, 1, 2, ... and those numbers mean different moments when
%   the colours are interleaved, subsampled or strobed. This puts both on one clock, the
%   ACQUISITION TIMEPOINT, so that "the other colour at the same moment" is a comparison of two
%   integers rather than of two times in seconds with a tolerance. It is dcSPT's rule (its
%   dc_channels / dc_align), worked out from the page numbers Tool 1 records for each colour
%   (spt_time_base) instead of from ImageJ slice labels.
%
% HOW TO CALL IT
%   C       = spt_pair_clock(TBa, TBb)               how colour a's and colour b's frames line up
%   tp      = spt_pair_clock('tp', C, i, frames)     the timepoint of colour i's 0-based frame(s)
%   [ok, f] = spt_pair_clock('imaged', C, i, tp)     does colour i have a frame at timepoint(s) tp,
%                                                    and which one (NaN where not)
%   [tq, f] = spt_pair_clock('nearest', C, i, tp, maxGap)
%                                                    colour i's nearest timepoint to tp at which it
%                                                    has a frame, within maxGap timepoints (NaN if
%                                                    none), and that frame
%   TBa, TBb are timeBase records (spt_time_base; Tracks(k).timeBase); i is 1 for a, 2 for b.
%
% THE RULE. Frame f of a colour is page offset + 1 + f x stride of its stack. Measured in pages of
% the FASTER page clock (r = this colour's page interval / the faster one's, which is 1 unless the
% colours come from separate stacks at different rates), it is page  phase + f x unit  with
% unit = stride x r and phase = offset x r. One timepoint is P = min(unit_a, unit_b) of those pages:
%
%       tp = floor((phase + f x unit) / P)
%
%   interleaved in one stack (stride 2, offsets 0 and 1)   tp = f for both: frame f of each colour
%                                                          is one moment, imaged on two pages
%   two stacks, every page each (RingTIRF's two halves)   tp = f for both
%   one colour on every 4th page beside one on every 2nd  tp = f and 2f: subsampled
%   two stacks at 10 ms and 20 ms                         tp = f and 2f: subsampled
%
% Page intervals come from each colour's dt (dt / stride). When they are not a whole multiple of
% each other (10 ms against 15 ms) the colours share no clock, and C.ok is false with the reason:
% comparing them needs times, and times here are a nominal interval multiplied out, which is what
% this replaces. Separate stacks are assumed to start together: nothing in the files records an
% offset between two stacks, and C.text says so.
%
% OUTPUT C
%   .ok .why          false, and why, when the two colours cannot be put on one clock
%   .keys             {key_a, key_b}
%   .unit .phase .P   the rule above; .r the page-interval ratio of each colour
%   .nFrames          [n_a n_b] from the time bases (NaN where not recorded)
%   .relation         'matched' | 'subsampled' | 'partial' | 'disjoint' — dcSPT's four:
%                     matched     both have a frame at every timepoint the other has
%                     subsampled  one has a frame at every k-th of the other's
%                     partial     they share some timepoints but neither contains the other
%                     disjoint    they share none
%   .step             [k_a k_b] timepoints between a colour's successive frames
%   .nShared          timepoints with a frame of both (NaN unless both frame counts are known)
%   .pageGap          for a shared timepoint, how many pages apart the two exposures were (0 when
%                     nothing records an offset — two stacks, or the same page in each)
%   .text             one sentence for a panel or a figure legend
%
% EXAMPLE
%   C = spt_pair_clock(Tracks(1).timeBase, Tracks(2).timeBase);
%   disp(C.text)
%   tpA = spt_pair_clock('tp', C, 1, 0:9);          % the first ten frames of colour a
%   [has, fB] = spt_pair_clock('imaged', C, 2, tpA) % colour b's frame at each, where it has one
if ischar(varargin{1}) || isstring(varargin{1})
    C = varargin{2}; i = varargin{3};
    switch lower(char(varargin{1}))
        case 'tp'
            varargout{1} = tp_(C, i, varargin{4});
        case 'imaged'
            [varargout{1}, varargout{2}] = imaged_(C, i, varargin{4});
        case 'nearest'
            [varargout{1}, varargout{2}] = nearest_(C, i, varargin{4}, varargin{5});
        otherwise
            error('spt_pair_clock:mode', 'Unknown mode "%s".', varargin{1});
    end
    return
end
varargout{1} = clock_(varargin{1}, varargin{2});
end

% =================================================================================================
function C = clock_(A, B)
C = struct('ok', true, 'why', '', 'keys', {{key_(A, 'a'), key_(B, 'b')}}, ...
    'unit', [1 1], 'phase', [0 0], 'P', 1, 'r', [1 1], 'nFrames', [nf_(A) nf_(B)], ...
    'relation', '', 'step', [1 1], 'nShared', NaN, 'pageGap', NaN, 'text', '', 'dtKnown', true);
S = [A.frameStride B.frameStride]; O = [A.frameOffset B.frameOffset];
pg = [A.dt_s B.dt_s] ./ S;                            % each colour's page interval, s
if all(isfinite(pg) & pg > 0)
    r = pg / min(pg);
    rr = round(r);
    if any(abs(r - rr) > 0.02 * rr)
        C.ok = false; C.relation = 'unrelated';
        C.why = sprintf(['%s and %s are on page clocks of %.4g and %.4g ms, which are not a whole ' ...
            'multiple of each other, so their frames share no timepoint. Comparing them would ' ...
            'need times in seconds with a tolerance, which this does not do.'], ...
            C.keys{1}, C.keys{2}, 1e3*pg(1), 1e3*pg(2));
        C.text = C.why;
        return
    end
    C.r = rr;
else
    C.dtKnown = false;                                % unknown: assume one page clock
end
C.unit  = S .* C.r;
C.phase = O .* C.r;
C.P     = min(C.unit);
C.step  = C.unit / C.P;

% The relation, from the arithmetic over a long window (it repeats with period lcm of the units).
W  = 1000 * max(C.step) + 10;                         % timepoints
sa = tps_window_(C, 1, W); sb = tps_window_(C, 2, W);
sh = intersect(sa, sb);
if isempty(sh)
    C.relation = 'disjoint';
elseif isequal(sa, sb)
    C.relation = 'matched';
elseif all(ismember(sb, sa)) || all(ismember(sa, sb))
    big = numel(sa); small = numel(sb);
    if small > big, [big, small] = deal(small, big); end
    k = big / max(small, 1);
    if abs(k - round(k)) < 0.01 * k, C.relation = 'subsampled'; else, C.relation = 'partial'; end
else
    C.relation = 'partial';
end
if ~isempty(sh)
    Cw = C; Cw.nFrames = [NaN NaN];                   % the arithmetic, not where a movie ends
    [~, fa] = imaged_(Cw, 1, sh); [~, fb] = imaged_(Cw, 2, sh);
    C.pageGap = median(abs((C.phase(2) + fb * C.unit(2)) - (C.phase(1) + fa * C.unit(1))));
end
if all(isfinite(C.nFrames))
    ta = tp_(C, 1, 0:C.nFrames(1)-1); tb = tp_(C, 2, 0:C.nFrames(2)-1);
    C.nShared = numel(intersect(ta, tb));
end
C.text = sentence_(C);
end

function s = tps_window_(C, i, W)
f = 0:ceil((W * C.P) / C.unit(i)) + 1;
s = unique(tp_(C, i, f)); s = s(s >= 0 & s < W);
end

function tp = tp_(C, i, f)
tp = floor((C.phase(i) + double(f) .* C.unit(i)) ./ C.P);
end

function [ok, f] = imaged_(C, i, tp)
% Colour i's frame at timepoint tp: the smallest f with phase + f x unit >= tp x P, if that page is
% still inside the timepoint and inside the movie.
tp = double(tp);
f = ceil((tp .* C.P - C.phase(i)) ./ C.unit(i));
f(f < 0) = 0;
ok = isfinite(tp) & (C.phase(i) + f .* C.unit(i)) < (tp + 1) .* C.P & tp_(C, i, f) == tp;
if isfinite(C.nFrames(i)), ok = ok & f < C.nFrames(i); end
f(~ok) = NaN;
end

function [tq, fq] = nearest_(C, i, tp, maxGap)
% The frame of colour i whose timepoint is nearest tp, within maxGap timepoints; an exact one first,
% then the earlier of two equally near.
tp = double(tp);
tq = NaN(size(tp)); fq = NaN(size(tp));
f0 = floor((tp .* C.P - C.phase(i)) ./ C.unit(i));
best = inf(size(tp));
for df = [0 1 -1 2]                                   % a frame on either side covers every case
    f = f0 + df;
    ok = isfinite(f) & f >= 0;
    if isfinite(C.nFrames(i)), ok = ok & f < C.nFrames(i); end
    t = tp_(C, i, f);
    g = abs(t - tp);
    better = ok & (g < best | (g == best & t < tq));
    best(better) = g(better); tq(better) = t(better); fq(better) = f(better);
end
far = ~(best <= maxGap);
tq(far) = NaN; fq(far) = NaN;
end

function s = sentence_(C)
a = C.keys{1}; b = C.keys{2};
switch C.relation
    case 'matched'
        s = sprintf('%s and %s have a frame at every one of the same timepoints, so their frame numbers correspond exactly.', a, b);
        if isfinite(C.pageGap) && C.pageGap > 0
            s = sprintf(['%s The two exposures of a timepoint are %g page(s) apart: consecutive, ' ...
                'not simultaneous.'], s, C.pageGap);
        else
            s = sprintf(['%s Nothing here records an offset between the two exposures, so it does ' ...
                'not say whether they were simultaneous (two halves of one camera, two cameras) or ' ...
                'sequential.'], s);
        end
    case 'subsampled'
        [~, slow] = max(C.step); fast = 3 - slow; k = C.step(slow) / C.step(fast);
        s = sprintf(['%s has a frame at only 1 in %g of %s''s timepoints. Frame numbers do not ' ...
            'correspond: frame k of %s falls at timepoint %gk of %s''s clock; at the others %s was ' ...
            'not imaged, which is unmeasured, not far.'], C.keys{slow}, k, C.keys{fast}, ...
            C.keys{slow}, k, C.keys{fast}, C.keys{slow});
    case 'partial'
        s = sprintf(['%s and %s share some timepoints but neither covers the other. Frame numbers ' ...
            'do not correspond; only the shared timepoints can be compared.'], a, b);
    otherwise
        s = sprintf('%s and %s share no timepoint at all. Nothing can be compared moment to moment.', a, b);
end
if ~C.dtKnown
    s = sprintf('%s (A frame interval was not recorded, so both colours are taken to share one page clock.)', s);
elseif any(C.r > 1)
    s = sprintf('%s (Separate stacks at different rates are taken to start together.)', s);
end
end

function k = key_(TB, d)
k = d; if isfield(TB, 'channel') && ~isempty(TB.channel), k = char(TB.channel); end
end

function n = nf_(TB)
n = NaN; if isfield(TB, 'nFrames') && isfinite(TB.nFrames), n = double(TB.nFrames); end
end
