function [n, how] = spt_seg_every(nFrames, nPages)
%SPT_SEG_EVERY  How many SPT frames share one organelle mask page, from the two page counts.
%
% IN PLAIN WORDS
%   When the ER and mito were imaged less often than the particles (say one ER and one mito frame
%   after every 19 SPT frames), their mask stacks have fewer pages than the movie, and frame t
%   reads mask page ceil(t/n). This works n out from the page counts.
%
% HOW TO CALL IT
%   [n, how] = spt_seg_every(nFrames, nPages)      how = one line saying what was decided and why
%
% EXAMPLES
%   spt_seg_every(4200, 200)    % 21: a whole-number ratio
%   spt_seg_every(4198, 200)    % 21: the movie stops 2 frames into its last 21-frame cycle
%   spt_seg_every(100, 3)       % 1: 34 to 49 frames per page would all fit, so none is assumed
%
% THE RULE
%   - nFrames / nPages a whole number n: n.
%   - Otherwise the movie may have stopped partway through its last cycle (a stack cut a frame or
%     two short of the acquisition's end). n = ceil(nFrames/nPages) is taken only when it is the
%     ONE whole number for which every mask page is used and the last frame reads the last page
%     ((nPages-1)*n < nFrames <= nPages*n). With few pages several n fit, and none is assumed.
%   - Anything else: 1 (a mask page per frame), and the run reports the frames left without one.
n = 1;
how = sprintf('%d SPT / %d organelle pages: one page per frame', nFrames, nPages);
if nPages < 1 || nFrames < 1, return; end
r = nFrames / nPages;
if abs(r - round(r)) < 1e-9 && round(r) >= 1
    n = round(r);
    how = sprintf('%d SPT / %d organelle pages = 1 per %d', nFrames, nPages, n);
    return
end
k = ceil(r);
if k >= 2 && (nPages - 1) * k < nFrames && (nPages - 1) * (k + 1) >= nFrames
    n = k;
    how = sprintf('%d SPT / %d organelle pages = 1 per %d (the last cycle %d frame(s) short)', ...
        nFrames, nPages, n, nPages * n - nFrames);
    return
end
how = sprintf('%d SPT / %d organelle pages = %.2f, not a whole ratio: one page per frame', nFrames, nPages, r);
end
