function M = spt_spot_intensity(readFn, page, xy, others, opts)
%SPT_SPOT_INTENSITY  Integrated intensity of each localization, less a local background read from a
%ring around it with every other spot masked out of the ring.
%
%   M = spt_spot_intensity(readFn, page, xy, others)
%   M = spt_spot_intensity(readFn, page, xy, others, struct('rSpot',3,'rIn',5,'rOut',8))
%
%   readFn  @(page) -> image, 1-based page. Called once per distinct page, so hand it a held handle
%           (spt_tiff_pages): imread(path,k) walks the file's directory chain on every call.
%   page    N x 1, the page each localization is on
%   xy      N x 2, its position in IMAGE PIXELS: 1-based, pixel k centred on k. Callers convert —
%           SPTinMatlab stores X_um = (x-1)*px, dcSPT stores x*px, and neither is assumed here.
%   others  K x 3 [page x y], every detection in the movie (tracked or not, in pixels). The spot being
%           measured is in it too; anything within 0.5 px of the spot is taken to be the spot itself.
%   opts    .rSpot  (3)      px, the disk summed
%           .rIn    (5)      px, the background ring's inner radius
%           .rOut   (8)      px, and its outer radius
%           .rMask  (rSpot+1) px, removed from the ring around each OTHER detection. One pixel
%                    beyond the disk, because a neighbour four times as bright as the spot still
%                    puts ~100 counts a pixel into the ring 3 px from its centre, and ~9 at 4 px
%           .mask   (true)   false reads the ring as it is, neighbours and all
%           .minRing (8)     fewest ring pixels a background may be read from; fewer gives NaN
%
% OUTPUT M, one row per localization (N x 1 each):
%   integrated  disk sum - nDisk*bg: the spot's own light, in counts
%   bg          background per pixel: the MEDIAN of the ring pixels left after masking
%   sum         the raw disk sum, background included — what TOTAL_INTENSITY has always been
%   nDisk nRing nMasked   pixels in the disk, in the ring as used, and removed from it
%   crowded     another detection within rSpot + rMask: its light is in the disk, and no ring can
%               take it out again
%   read        false where the page could not be read (past the end of the movie, a wrong
%               movie): those rows stay NaN rather than stopping the rest of the trace
%   opts        the radii used, so a trace can say what it was measured with
%
% WHY INTEGRATED, AND WHY THIS BACKGROUND. A fluorophore that bleaches takes its whole emission
% with it, so the photon count over the spot drops by one fluorophore's worth; the brightest pixel
% drops by a fraction that also depends on where the centre fell within it and on defocus, which is
% noise to a step fit. The disk sum carries the background of every pixel in the disk, though —
% 29 pixels at r = 3 — so a trace of raw sums is the background with the spot on top, and a slow
% drift of the background reads as bleaching. Hence a LOCAL background, from a ring close enough
% to see the same illumination and far enough out to hold little of the spot's own light.
%
% OTHER SPOTS ARE MASKED OUT OF THE RING, not averaged into it. A neighbour sitting in the ring
% raises its mean by its whole brightness spread over the ring, and the spot being measured then
% appears to DIM for as long as the neighbour stays near — which a step fit reports as a
% bleaching step, or a rise when it leaves. The median already resists a few bright pixels; removing
% them resists a neighbour that fills a quarter of the ring, which a median does not. Detections
% come from the movie's own spot list, untracked ones included, because a neighbour does not have
% to have been tracked to be bright.
%
% The disk and ring are drawn on pixel CENTRES at the sub-pixel position, not on a rounded centre,
% so a spot is not measured half a pixel off its own peak. Pixels off the frame are dropped, and
% nDisk/nRing say how many were left.

if nargin < 5 || ~isstruct(opts), opts = struct(); end
rSpot = getf(opts,'rSpot',3); rIn = getf(opts,'rIn',5); rOut = getf(opts,'rOut',8);
rMask = getf(opts,'rMask',rSpot + 1); doMask = logical(getf(opts,'mask',true));
minRing = getf(opts,'minRing',8);
assert(rSpot > 0 && rIn >= rSpot && rOut > rIn, 'spt_spot_intensity:radii', ...
    'need 0 < spot radius <= ring inner < ring outer, got %g, %g, %g', rSpot, rIn, rOut);

page = double(page(:)); N = numel(page);
nan1 = nan(N,1);
M = struct('integrated',nan1, 'bg',nan1, 'sum',nan1, 'nDisk',zeros(N,1), 'nRing',zeros(N,1), ...
           'nMasked',zeros(N,1), 'crowded',false(N,1), 'read',false(N,1), ...
           'opts',struct('rSpot',rSpot,'rIn',rIn,'rOut',rOut,'rMask',rMask,'mask',doMask,'minRing',minRing));
if N == 0, return; end
if isempty(others), others = zeros(0,3); end

R = ceil(rOut) + 1;
[ox, oy] = meshgrid(-R:R, -R:R);          % a window of pixel offsets around the rounded centre
ok = isfinite(page) & all(isfinite(xy), 2);
for pg = unique(page(ok))'
    try, img = double(readFn(pg)); catch, continue; end
    [H, W] = size(img);
    here = find(ok & page == pg);
    M.read(here) = true;
    oth = others(others(:,1) == pg, 2:3);
    for k = here'
        x = xy(k,1); y = xy(k,2);
        cx = round(x) + ox; cy = round(y) + oy;
        in = cx >= 1 & cx <= W & cy >= 1 & cy <= H;
        px = cx(in); py = cy(in);
        d2 = (px - x).^2 + (py - y).^2;
        v = img(sub2ind([H W], py, px));
        disk = d2 <= rSpot^2;
        ring = d2 > rIn^2 & d2 <= rOut^2;
        nRing0 = nnz(ring);
        if ~isempty(oth)
            e2 = (oth(:,1) - x).^2 + (oth(:,2) - y).^2;
            nb = oth(e2 > 0.25 & e2 <= (rOut + rMask)^2, :);      % neighbours, not the spot itself
            M.crowded(k) = any((nb(:,1) - x).^2 + (nb(:,2) - y).^2 <= (rSpot + rMask)^2);
            if doMask
                for q = 1:size(nb,1)
                    ring = ring & ((px - nb(q,1)).^2 + (py - nb(q,2)).^2 > rMask^2);
                end
            end
        end
        M.nDisk(k) = nnz(disk); M.nRing(k) = nnz(ring); M.nMasked(k) = nRing0 - nnz(ring);
        M.sum(k) = sum(v(disk));
        if M.nRing(k) >= minRing
            M.bg(k) = median(v(ring));
            M.integrated(k) = M.sum(k) - M.nDisk(k) * M.bg(k);
        end
    end
end
end

function v = getf(s, f, d)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
