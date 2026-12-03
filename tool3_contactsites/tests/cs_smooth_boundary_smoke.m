function cs_smooth_boundary_smoke()
%CS_SMOOTH_BOUNDARY_SMOKE  Smoothing a boundary must not throw, whatever the trace looks like.
%
% THE REPORTED CRASH. Pressing Smooth on the Refine tab threw
%     Error using matlab.internal.math.interp1 — Sample points must be unique
% from cs_smooth_boundary line 33, out through the button callback. The cause is a REPEATED
% VERTEX: a freehand trace samples faster than the pointer moves, so the same coordinate is
% recorded twice. That is a zero-length segment; cumsum turns it into two identical arc lengths,
% and interp1 refuses the whole call. Nothing is wrong with the boundary — only with the way it
% was parameterised — and the error names interp1, which is three levels below anything the
% person did.
%
% WHAT IS ASSERTED:
%   1. A boundary with consecutive duplicate vertices smooths instead of throwing.
%   2. So does one with duplicates in several places, including at the wrap.
%   3. A fully degenerate trace (every point the same) comes back UNCHANGED rather than throwing —
%      there is no loop there to smooth, and a callback must not die on one.
%   4. A NaN vertex does not poison it.
%   5. The ordinary case is untouched: still a closed loop, still nOut+1 points, still smoother
%      than it went in. A crash fix that quietly changed the geometry would be worse than the crash.
%
% Synthetic; writes nothing.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

th = linspace(0, 2*pi, 61)'; th(end) = [];
circ = [1 + 0.3*cos(th) + 0.02*randn(size(th)), 2 + 0.3*sin(th) + 0.02*randn(size(th))];

%% (5) the ordinary case, first — so a later pass cannot be a pass on nothing -----------------------
sb = cs_smooth_boundary(circ, 0.35, 120);
assert(size(sb,1) == 121, 'expected 120 samples plus the closing point, got %d', size(sb,1));
assert(isequal(sb(1,:), sb(end,:)), 'the returned polygon must be closed');
rough = sum(hypot(diff(circ(:,1)), diff(circ(:,2))));
smoothLen = sum(hypot(diff(sb(:,1)), diff(sb(:,2))));
assert(smoothLen < rough, ...
    'smoothing a noisy ring should shorten its perimeter (%.4f -> %.4f)', rough, smoothLen);

%% (1) consecutive duplicates — the reported crash --------------------------------------------------
dup = circ([1 1 2 3 3 3 4:size(circ,1)], :);
sb1 = cs_smooth_boundary(dup, 0.35, 120);
assert(size(sb1,1) == 121 && isequal(sb1(1,:), sb1(end,:)), ...
    'a trace with repeated vertices should smooth to a closed loop');
assert(max(abs(sb1(:) - sb(:))) < 0.05, ...
    ['the deduplicated trace smoothed to a different curve than the clean one. Dropping a ' ...
     'zero-length segment must not move the boundary — it removes a repeat, not a point.']);

%% (2) duplicates at the wrap too --------------------------------------------------------------------
wrapDup = [circ; circ(1,:); circ(1,:)];            % closes, then repeats the closing point
sb2 = cs_smooth_boundary(wrapDup, 0.35, 120);
assert(size(sb2,1) == 121, 'a doubled closing vertex should still smooth, got %d rows', size(sb2,1));

%% (3) fully degenerate: every point identical ------------------------------------------------------
flat = repmat([5 5], 40, 1);
sbF = cs_smooth_boundary(flat, 0.35, 120);
assert(isequal(sbF, flat), ...
    'a trace with no extent should come back unchanged, not throw and not invent a loop');

%% (4) a NaN vertex ------------------------------------------------------------------------------------
withNaN = circ; withNaN(7,:) = NaN;
sbN = cs_smooth_boundary(withNaN, 0.35, 120);
assert(size(sbN,1) == 121 && all(isfinite(sbN(:))), ...
    'a NaN vertex should be dropped, not propagated into every arc length after it');

%% and the amount still does something ---------------------------------------------------------------
sbLo = cs_smooth_boundary(circ, 0.05, 120);
sbHi = cs_smooth_boundary(circ, 0.95, 120);
lenLo = sum(hypot(diff(sbLo(:,1)), diff(sbLo(:,2))));
lenHi = sum(hypot(diff(sbHi(:,1)), diff(sbHi(:,2))));
assert(lenHi < lenLo, 'more smoothing should give a shorter perimeter (%.4f vs %.4f)', lenHi, lenLo);

fprintf('cs_smooth_boundary_smoke: OK\n');
end
