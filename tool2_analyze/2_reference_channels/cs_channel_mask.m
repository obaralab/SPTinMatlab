function [m, fg] = cs_channel_mask(segPath, nFrames, frame0, gridSize, varargin)
%CS_CHANNEL_MASK  Binary organelle footprint from a segmentation stack at one frame.
%
%   [m, fg] = cs_channel_mask(segPath, nFrames, frame0, gridSize, ...)
%
% Channel-agnostic: the SAME reader serves the ER support mask and the mito contour, so neither
% organelle needs its own copy of the label/resize/clamp rules.
%
% INPUT
%   segPath  : path to the segmentation stack; '' -> m = [] (channel not imaged).
%   nFrames  : number of pages in the stack; < 1 -> m = [].
%   frame0   : ZERO-based frame index. Rounded, then clamped into [1, nFrames] as a page number —
%              a window that starts past the end of a shorter seg stack gets the last page, which is
%              what the callers relied on rather than an error.
%   gridSize : [H W] (or a scalar for square) to resize to. Empty -> native stack size, no resize.
%
% OPTIONS
%   'FgLabel' : foreground label to use instead of the per-page rule below.
%   'PageOf'  : function handle mapping the 0-based frame to a 1-based page, from spt_page_map. The
%               default frame0+1 is right only when the tracked stack and the segmentation are on the
%               same footing; where the movie is channel-interleaved, or the organelle is averaged
%               several frames to a page, it is wrong by that factor and clamps to the last page for
%               the rest of the movie. It stays the default because changing it would move masks that
%               are already in published figures — the caller that knows passes the mapping in.
%
% OUTPUT
%   m  : [H x W] logical, true on the organelle. [] when unavailable OR unreadable — callers must
%        handle [], which for a support mask means "no restriction" and for a contour means "skip".
%   fg : the foreground label actually used (NaN when m is []).
%
% FOREGROUND LABEL. Default is the minimum non-zero value ON THAT PAGE — 1 for an ilastik label map,
% 255 for a 0/255 binary. Note this is the per-page rule the picker has always used, NOT the
% stack-wide sample that spt_load_seg takes; a page containing none of the organelle is entirely
% label 2, so the per-page rule reads fg = 2 there and INVERTS that one frame. Pass 'FgLabel' (e.g.
% from spt_seg_fg_label) to get the stack-wide behaviour. Kept as the default only because changing
% it would move published masks — a silent fix would change numbers already reported, so the
% inversion is surfaced to the user rather than corrected behind their back. A value CHOSEN for the
% folder in Tool 1 (spt_seg_labels) is used before either rule: that is a decision, not a guess.
p = inputParser; p.addParameter('FgLabel', []); p.addParameter('PageOf', []);
p.parse(varargin{:});
fgOpt = p.Results.FgLabel; pageOf = p.Results.PageOf;

m = []; fg = NaN;
if ~(ischar(segPath) || isstring(segPath)) || isempty(char(segPath)), return; end
if isempty(nFrames) || ~isscalar(nFrames) || nFrames < 1, return; end
if isempty(pageOf)
    page = round(frame0) + 1;
else
    page = round(pageOf(round(frame0)));
end
page = min(max(page, 1), nFrames);
try
    a = imread(char(segPath), page);
    if isempty(fgOpt)
        fg = spt_seg_labels('get', char(segPath));   % a value CHOSEN for the folder wins; that is
        if isempty(fg)                              % the user's decision, not a silent change
            v = unique(a(:)); nz = v(v > 0);
            fg = 1; if ~isempty(nz), fg = double(min(nz)); end
        end
    else
        fg = double(fgOpt);
    end
    b = (a == fg);
    if isempty(gridSize)
        m = b;
    else
        if isscalar(gridSize), gridSize = [gridSize gridSize]; end
        m = imresize(double(b), gridSize, 'nearest') > 0.5;   % nearest: a label map must not blur
    end
catch
    m = []; fg = NaN;
end
end
