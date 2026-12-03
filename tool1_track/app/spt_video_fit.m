function [im, sz] = spt_video_fit(im, sz, fill)
%SPT_VIDEO_FIT  Make a frame safe for an MPEG-4 video: width and height a multiple of 16, the same every frame.
%
% IN PLAIN WORDS
%   MATLAB's MPEG-4 writer on a Mac SHEARS a video whose width is not a multiple of 16: each row is
%   shifted a little more than the one above, so the picture comes out in diagonal bands. Measured
%   on even widths 600-720: every width with width mod 16 = 8, 10, 12 or 14 came out sheared, and no
%   multiple of 16 did. Making the width merely EVEN, as the writers here used to, is not enough.
%   So the first frame sets the size (its own, rounded UP to a multiple of 16), and every frame is
%   then padded with `fill` (white, the figure background, by default) or cropped to exactly that
%   size. Never stretched: a resized frame blurs, and the frames would not line up.
%
% HOW TO CALL IT
%   sz = [];                                   % before the first frame
%   [im, sz] = spt_video_fit(im, sz);          % for every frame, before writeVideo(vw, im)
%   [im, sz] = spt_video_fit(im, sz, 0);       % pad with black instead
%
% EXAMPLE
%   vw = VideoWriter('out.mp4', 'MPEG-4'); open(vw); sz = [];
%   for k = 1:10, im = getframe(gcf).cdata; [im, sz] = spt_video_fit(im, sz); writeVideo(vw, im); end
%   close(vw);
if nargin < 2, sz = []; end
if nargin < 3 || isempty(fill)
    if isinteger(im), fill = double(intmax(class(im))); else, fill = 1; end
end
if isempty(sz), sz = 16 * ceil([size(im, 1) size(im, 2)] / 16); end
if size(im, 1) == sz(1) && size(im, 2) == sz(2), return; end
h = min(size(im, 1), sz(1)); w = min(size(im, 2), sz(2));
out = repmat(cast(fill, 'like', im), [sz(1) sz(2) size(im, 3)]);
out(1:h, 1:w, :) = im(1:h, 1:w, :);
im = out;
end
