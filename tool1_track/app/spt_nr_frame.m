function out = spt_nr_frame(frame, xy, pxUm, opts)
%SPT_NR_FRAME  One SPT frame with the noise removed, FOR DISPLAY: kept only where a spot was detected.
%
% IN PLAIN WORDS
%   Makes single molecules easy to see by keeping the frame only around the spots that were detected
%   in it, and setting everything else to zero:
%     1. HAZE: subtract a strongly blurred copy of the frame (1 um), which removes the glow of
%        out-of-focus and crowded molecules without moving or reshaping the spots, then smooth very
%        lightly (50 nm) to remove pixel-to-pixel speckle.
%     2. WINDOW: around every detection, a soft window that is 1 at the spot centre and falls off as
%        a Gaussian (sigma 150 nm, cut at 3 sigma). Where two windows overlap the larger value wins.
%     3. GATE: multiply 1 by 2. Pixels at a spot keep their measured brightness and shape; anything
%        more than about 0.4 um from a detection becomes 0.
%   This is the method of RingTirfProcessing/07_visualization/spt_noise_reduction.py, with the
%   detections taken from the tracking run instead of found again. It is a DISPLAY method: measure
%   intensities, bleaching steps, densities or tracks on the original frames, never on its output.
%
% HOW TO CALL IT
%   out = spt_nr_frame(frame, xy, pxUm)
%   out = spt_nr_frame(frame, xy, pxUm, opts)
%   frame : one frame with the camera offset already subtracted (double)
%   xy    : N x 2 spot positions in 1-based pixels, [x y], the detections in THIS frame
%   pxUm  : microns per pixel
%
% EXAMPLE
%   I   = double(imread('cell_spt.tif', 100)) - 100;          % frame 100, camera offset 100 removed
%   S   = readtable('tracks/cell_spt_spots.csv');
%   in  = S.FRAME == 99;                                      % FRAME is 0-based
%   xy  = [S.X_um(in) S.Y_um(in)] / 0.16 + 1;                 % um -> 1-based pixels
%   out = spt_nr_frame(I, xy, 0.16);
%   imshow(out, [0 prctile(out(out > 0), 99.9)])
%
% -------------------------------------------------------------------------------------------------
% DETAILS
% -------------------------------------------------------------------------------------------------
% opts (all optional), in MICRONS so the same values work at any pixel size. At 0.1 um/px they are
% the Python script's defaults (--bg-um 1.0, --smooth-px 0.5, --window-px 1.5):
%   .bgUm      (1.0)   sigma of the haze blur
%   .smoothUm  (0.05)  sigma of the light smoothing; 0 = none
%   .windowUm  (0.15)  sigma of the window round each detection
% Gaussian filters have radius ceil(4 sigma) and mirrored edges, as scipy's gaussian_filter does.
% The spot window is centred on the sub-pixel position, as in the Python version.
if nargin < 4 || ~isstruct(opts), opts = struct(); end
bgUm = getf_(opts, 'bgUm', 1.0); smUm = getf_(opts, 'smoothUm', 0.05); wUm = getf_(opts, 'windowUm', 0.15);
f = double(frame);
x = f - gauss_(f, bgUm / pxUm);                         % 1. haze
if smUm > 0, x = gauss_(x, smUm / pxUm); end
[H, W] = size(x);
g = zeros(H, W);                                        % 2. the window
s = wUm / pxUm; r = ceil(3 * s);
for k = 1:size(xy, 1)
    cx = xy(k, 1); cy = xy(k, 2);
    if ~isfinite(cx) || ~isfinite(cy), continue; end
    xi = round(cx); yi = round(cy);
    ya = max(yi - r, 1); yb = min(yi + r, H); xa = max(xi - r, 1); xb = min(xi + r, W);
    if yb < ya || xb < xa, continue; end
    [xx, yy] = meshgrid(xa:xb, ya:yb);
    g(ya:yb, xa:xb) = max(g(ya:yb, xa:xb), exp(-((xx - cx).^2 + (yy - cy).^2) / (2 * s^2)));
end
out = x .* g;                                           % 3. the gate
end

function y = gauss_(x, s)
if s <= 0, y = x; return; end
y = imgaussfilt(x, s, 'FilterSize', 2 * ceil(4 * s) + 1, 'Padding', 'symmetric');
end

function v = getf_(s, f, d)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
