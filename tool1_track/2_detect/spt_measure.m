function m = spt_measure(raw, xy, rPx)
%SPT_MEASURE  MEAN/MAX/TOTAL intensity over a disk on the raw frame. Port of ERAware measure_spots().
%
% IN PLAIN WORDS
%   For each spot: the mean, the maximum and the total brightness of the raw image's pixels within
%   rPx of its centre. Pixels outside the image are left out, not repeated.
%
% HOW TO CALL IT
%   m = spt_measure(raw, xy, rPx)          m(:,1) mean   m(:,2) max   m(:,3) total
%
% EXAMPLE
%   m = spt_measure(img, xy, 2.3);     % 2.3 px = half of a 0.5 um spot at 0.108 um/px
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   m = spt_measure(raw, xy, rPx)   ->  m = Nx3 = [MEAN, MAX, TOTAL(sum)]
%
% Disk of radius rPx around each spot (rounded centre), measured on the RAW (non-background-
% subtracted) frame. Partial disk at the borders — out-of-frame offsets are dropped (NOT clamped),
% so edge spots are not inflated.
[H, W] = size(raw);
raw = double(raw);
rr = ceil(rPx);
[ox, oy] = meshgrid(-rr:rr, -rr:rr);
in = (ox.^2 + oy.^2) <= rPx^2;               % disk offsets
ox = ox(in); oy = oy(in);
N = size(xy,1); m = zeros(N,3);
if N == 0, return; end
% All spots at once: one row per spot, one column per disk pixel. Pixels off the image count as 0
% in the sum and -Inf in the max, and are left out of the pixel count, exactly as the per-spot loop
% this replaced left them out.
cc = round(xy(:,1)) + ox'; rrr = round(xy(:,2)) + oy';          % N x K
ok = cc >= 1 & cc <= W & rrr >= 1 & rrr <= H;
v = zeros(size(cc)); v(ok) = raw(sub2ind([H W], rrr(ok), cc(ok)));
n = sum(ok, 2); s = sum(v, 2);
vm = v; vm(~ok) = -Inf;
m = [s ./ max(n, 1), max(vm, [], 2), s];
m(n == 0, :) = 0;
end
