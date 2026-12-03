function [keep, info] = spt_hysteresis(dets, thrHi, opts)
%SPT_HYSTERESIS  Keep weak detections only when the neighbouring frames back them up.
%
% IN PLAIN WORDS
%   Multi-frame detection, part 2 (part 1 is spt_detect_mf). A strong candidate is always kept. A weak
%   one is kept only if a kept spot sits within rUm (0.3 um) of it in the frame before or after,
%   matched one to one. A real molecule is still there one frame later, close to where it was; a
%   random noise peak is not. It sweeps forward and backward, so a run of weak frames attached to a
%   strong one is kept - the stretch where a dimming molecule would otherwise drop out of its track.
%
% HOW TO CALL IT
%   keep = spt_hysteresis(dets, thr)                       keep{t}(i) is true if spot i of frame t is kept
%
% EXAMPLE
%   keep = spt_hysteresis(d, 18, struct('pxUm', 0.108));
%   d = cellfun(@(x, k) x(k, :), d, keep, 'UniformOutput', false);
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   keep = spt_hysteresis(dets, thrHi)
%   [keep, info] = spt_hysteresis(dets, thrHi, struct('blank', blankPages, 'rUm', 0.3, 'pxUm', 0.1019))
%
% A single frame cannot tell a dim molecule from a noise peak of the same height; a few frames can.
% A molecule is still there one frame later, within a step of where it was. Noise is not. So
% candidates are detected at a LOW threshold, and:
%   - a STRONG candidate (q >= thrHi) is kept, as single-frame detection would;
%   - a WEAK one is kept only if it is the one-to-one partner (minimum-cost assignment within r) of a
%     kept candidate in the previous or the next SPT frame. Forward then backward, so a run of weak
%     detections hanging off a strong one survives - the stretch where a dimming molecule would
%     otherwise drop out of its track.
% One-to-one matters: a kept spot vouches for ONE candidate in the next frame. If the molecule's
% continuation is there, a noise peak beside it gets nothing, so a strong spot cannot drag noise in.
%
% Blank pages (the ER / mito slots in the split stacks) are skipped: the neighbour of an SPT frame is
% the previous or next SPT frame, and r grows with the square root of the pages between them.
%
% INPUT
%   dets   : 1xT cell, Nx3 [x y q] candidates per page (1-based px), detected at the LOW threshold
%   thrHi  : the ordinary (single-frame) threshold
%   opts   : .blank   1xT logical, pages that are not SPT frames                        [none]
%            .rUm     support radius for one page, um (about 3 steps of a typical VAPB)   [0.3]
%            .pxUm    um per px                                                          [0.1019]
%            .force   1xT cell of logical, candidates that need support whatever their q (the two
%                     halves of a split spot - a blurred single molecule must not stay as two)
%            .passes  forward+backward sweeps                                           [2]
% OUTPUT
%   keep : 1xT cell of logical, one per candidate
%   info : .nStrong .nWeak .nRescued (weak kept) .nForced .nForcedKept
if nargin < 3 || ~isstruct(opts), opts = struct(); end
T = numel(dets);
blank = getf(opts, 'blank', false(1, T)); blank = logical(blank(:)'); if numel(blank) < T, blank(T) = false; end
rUm = getf(opts, 'rUm', 0.3); px = getf(opts, 'pxUm', 0.1019); passes = getf(opts, 'passes', 2);
force = getf(opts, 'force', {});
keep = cell(1, T); weak = cell(1, T);
for t = 1:T
    n = size(dets{t}, 1);
    f = false(n, 1); if t <= numel(force) && numel(force{t}) == n, f = logical(force{t}(:)); end
    weak{t} = dets{t}(:,3) < thrHi | f;
    keep{t} = ~weak{t} & ~blank(t);
    if blank(t), weak{t}(:) = false; end
end
spt = find(~blank);
for pass = 1:passes
    order = 2:numel(spt);                               % forward: frame i backed by frame i-1
    nb = -1;
    if mod(pass, 2) == 0, order = numel(spt)-1:-1:1; nb = 1; end   % backward: by frame i+1
    for i = order
        t = spt(i); s = spt(i + nb);
        if ~any(weak{t} & ~keep{t}) || ~any(keep{s}), continue; end
        A = dets{s}(keep{s}, 1:2);
        B = dets{t}(:, 1:2);
        r = (rUm / px) * sqrt(abs(t - s));
        C = hypot(A(:,1) - B(:,1)', A(:,2) - B(:,2)');
        C(C > r) = Inf;
        if ~any(isfinite(C(:))), continue; end
        m = matchpairs(C, r);                           % each kept spot backs at most one candidate
        m = m(isfinite(C(sub2ind(size(C), m(:,1), m(:,2)))), :);
        keep{t}(m(:,2)) = true;
    end
end
nW = 0; nR = 0; nS = 0; nF = 0; nFK = 0;
for t = 1:T
    if isempty(dets{t}), continue; end
    w = weak{t}; nW = nW + nnz(w); nR = nR + nnz(w & keep{t}); nS = nS + nnz(~w & ~blank(t));
    if t <= numel(force) && numel(force{t}) == numel(w)
        f = logical(force{t}(:)); nF = nF + nnz(f); nFK = nFK + nnz(f & keep{t});
    end
end
info = struct('nStrong', nS, 'nWeak', nW, 'nRescued', nR, 'nForced', nF, 'nForcedKept', nFK);
end

function v = getf(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
