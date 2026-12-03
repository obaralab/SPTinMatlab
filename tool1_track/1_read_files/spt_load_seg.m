function M = spt_load_seg(segPath, nFrames)
%SPT_LOAD_SEG  Load a per-frame segmentation stack as a logical foreground mask (HxWxT).
%
% IN PLAIN WORDS
%   Loads a mask movie (for example the ER segmentation from ilastik) as true / false images:
%   M(:,:,t) is true on the organelle in frame t.
%
% HOW TO CALL IT
%   M = spt_load_seg(maskFile, nFrames)
%
% EXAMPLE
%   M = spt_load_seg('er_seg/cell1.tiff', 100);
%   imagesc(M(:,:,1)); axis image
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   M = spt_load_seg(segPath, nFrames)
%
% Handles ilastik Simple-Segmentation label maps (label 1 = foreground, 2 = background) and plain
% binary masks (0 / 255). The foreground is the value chosen for the folder in Tool 1 (spt_seg_labels)
% or, with none chosen, the MINIMUM non-zero value in the stack. Returns M(:,:,t) = true where foreground.
info = imfinfo(segPath);
T = numel(info);
if nargin >= 2 && ~isempty(nFrames), T = min(T, nFrames); end
a1 = imread(segPath, 1); [H, W] = size(a1);
% Take the foreground label from a SAMPLE SPREAD THROUGH THE STACK, not from page 1 alone: an
% ilastik page that happens to contain no ER is entirely label 2, and reading the label off that
% page would silently INVERT every frame — which strict geodesic linking would then enforce against
% the complement of the ER, keeping exactly the off-ER detections.
% The value chosen for this folder when there is one (spt_seg_labels), the same sampled guess when not.
fg = spt_seg_fg_label(segPath);
M = false(H, W, T);
for t = 1:T
    M(:,:,t) = imread(segPath, t) == fg;
end
frac = mean(M(:));
if frac > 0.9
    warning('spt_load_seg:suspectInversion', ...
        ['%s: foreground covers %.0f%% of the field — the label map may be INVERTED (foreground ' ...
         'read as %g). Check the segmentation before trusting ER-penalty or ER-geodesic linking.'], ...
        segPath, 100*frac, double(fg));
end
end
