function varargout = spt_bleed_bg(op, varargin)
%SPT_BLEED_BG  Take an organelle's bleedthrough out of the frames that carry it, before detection.
%
% IN PLAIN WORDS
%   In a two-colour movie, the mitochondria can leak into one of the particle channels: every second
%   frame then shows the mitochondria faintly, and the detector calls their bright lobes spots. The
%   linker then joins real molecules to those lobes, so tracks near the mitochondria break or wander.
%   This removes the leak before the spots are found, on the contaminated frames only:
%     1. SUBTRACT the leak. The mitochondria barely move over a second or two, while a molecule
%        passes through, so the median of the nearby contaminated frames (+-50 of them by default) is
%        the leak alone. Each frame has that median subtracted (less its own overall level).
%     2. RAISE THE BAR where the leak was bright. Subtracting a bright background leaves its noise:
%        shot noise grows as the square root of the light, so on a bright lobe the pixels scatter
%        about 3x as much as on dark cytoplasm and that scatter still passes the threshold. The
%        threshold is therefore multiplied, pixel by pixel, by sqrt(leak / a typical cell level),
%        never by less than 1. Off the mitochondria nothing changes.
%   Measured on 250408_VAPB_FFAT_007 (frames 701-1300, the contaminated parity): detections that
%   stay put over many frames on the mitochondria (the lobes) fell from 22.7 to 0.3 per frame,
%   while detections off the mitochondria went from 145 to 138 per frame.
%
% HOW TO CALL IT
%   BG = spt_bleed_bg('init', readPage, pages, isBleed)          % once per movie
%   [img, mult, BG] = spt_bleed_bg('frame', BG, t, raw)          % frame t: the image to detect on
%   [xy, shp, force] = spt_bleed_bg('gate', xy, shp, force, mult, thr, lowFrac)
%
%   FOR TOOLS THAT SAMPLE A FEW FRAMES (the spots / frame trace, the automatic threshold): the leak
%   of each sampled frame costs a ~100-page median, so it is kept between calls.
%   C = spt_bleed_bg('cacheopen', C, readPage, pages, isBleed, opts, key)   % C = [] the first time
%   [img, mult, C] = spt_bleed_bg('cacheframe', C, t, raw)
%   C = spt_bleed_bg('cacheclose', C)                             % drops the open file; keep C
%
% EXAMPLE (single-frame detector)
%   [readPage, closeMovie] = spt_tiff_pages(moviePath);
%   isBleed = mod(1:nFrames, 2) == 0;                            % the leak is on the even frames
%   BG = spt_bleed_bg('init', readPage, 1:nFrames, isBleed);
%   for t = 1:nFrames
%       raw = double(readPage(t));
%       [img, mult, BG] = spt_bleed_bg('frame', BG, t, raw);
%       [xy, shp] = spt_detect(img, 0.5, 0.108, thr);
%       [xy, shp] = spt_bleed_bg('gate', xy, shp, [], mult, thr, []);
%   end
%
% -------------------------------------------------------------------------------------------------
% DETAILS
% -------------------------------------------------------------------------------------------------
% 'init'   readPage: @(p) page p of the movie; pages(t): the page of frame t; isBleed(t): frame t
%          carries the leak. opts (5th input, optional): .halfWin contaminated frames on either side
%          in the median (50); .step how many contaminated frames share one median (10; the leak
%          moves slowly, and a median of 101 pages costs ~50 ms); .offset the camera's dark level
%          (default: the 0.5th percentile of 30 frames spread over the movie).
% 'frame'  frames that do not carry the leak come back unchanged with mult = []. The median is
%          computed in a sliding window, so a run through the movie in order reads each page once.
% 'gate'   mult(y,x) = max(1, sqrt(Bs / ref)), Bs = the leak smoothed by 1 px less the camera's dark
%          level, ref = the 75th percentile of Bs over the brightest 70% of the field (the cell).
%          Single-frame detector (lowFrac = []): a spot is kept if q >= thr * mult at its pixel.
%          Multi-frame detector: a candidate is kept if q >= lowFrac * thr * mult, and is marked as
%          needing a partner in the next or previous frame (force) unless q >= thr * mult. In a
%          two-colour movie those partners are on the clean frames, where the leak is absent.
% What was tried and not used (same frames): the shape and size gates (ridge, width, alignment)
% alone; subtracting the mitochondria channel scaled by its fitted leak (R^2 0.95) without raising
% the bar; the rolling median without raising the bar; raising the bar against the field median
% (it cost 20% of the off-mitochondria spots) or against the 2 um around each spot.
switch lower(op)
    case 'init',  varargout{1} = init(varargin{:});
    case 'frame', [varargout{1}, varargout{2}, varargout{3}] = frame(varargin{:});
    case 'gate',  [varargout{1}, varargout{2}, varargout{3}] = gate(varargin{:});
    case 'cacheopen',  varargout{1} = cacheOpen(varargin{:});
    case 'cacheframe', [varargout{1}, varargout{2}, varargout{3}] = cacheFrame(varargin{:});
    case 'cacheclose', C = varargin{1}; if isstruct(C), C.BG = []; C.init = []; end, varargout{1} = C;
    otherwise, error('spt_bleed_bg:op', 'Unknown op "%s"', op);
end
end

% -------------------------------------------------------------------------------------------------
function BG = init(readPage, pages, isBleed, opts)
if nargin < 4 || ~isstruct(opts), opts = struct(); end
isBleed = logical(isBleed(:)');
BG = struct('readPage', readPage, 'pages', pages(:)', 'isBleed', isBleed, ...
    'bleedT', find(isBleed), 'rank', cumsum(isBleed), ...
    'half', getf(opts, 'halfWin', 50), 'step', max(1, getf(opts, 'step', 10)), ...
    'offset', getf(opts, 'offset', []), 'curC', 0, 'buf', [], 'bufT', [], 'shift', [], 'mult', []);
BG.nB = numel(BG.bleedT);
if isempty(BG.offset)
    nfr = numel(BG.pages);
    s = unique(round(linspace(1, nfr, min(30, nfr))));
    v = cell(1, numel(s));
    for q = 1:numel(s), p = double(readPage(BG.pages(s(q)))); v{q} = p(:); end
    BG.offset = prctile(vertcat(v{:}), 0.5);
end
end

% -------------------------------------------------------------------------------------------------
function [img, mult, BG] = frame(BG, t, raw)
mult = [];
if t > numel(BG.isBleed) || ~BG.isBleed(t) || BG.nB == 0, img = raw; return; end
k = BG.rank(t);                                       % t is the k-th contaminated frame
c = min(BG.nB, BG.step * round((k - 1) / BG.step) + 1);   % the block's centre (a rank)
if c ~= BG.curC
    lo = max(1, c - BG.half); hi = min(BG.nB, c + BG.half);
    want = BG.bleedT(lo:hi);
    stack = zeros(size(raw, 1), size(raw, 2), numel(want), 'single');
    [have, loc] = ismember(want, BG.bufT);
    if any(have), stack(:,:,have) = BG.buf(:,:,loc(have)); end
    for q = find(~have), stack(:,:,q) = single(BG.readPage(BG.pages(want(q)))); end
    BG.buf = stack; BG.bufT = want;
    B = double(median(stack, 3));                     % the leak (exact: uint16 values in single)
    BG.shift = B - median(B(:));
    Bs = max(imgaussfilt(B, 1) - BG.offset, 1);
    inC = Bs > prctile(Bs(:), 30);
    ref = prctile(Bs(inC), 75);
    if ~(isfinite(ref) && ref > 0), ref = max(median(Bs(:)), 1); end
    BG.mult = max(1, sqrt(Bs / ref));
    BG.curC = c;
end
img = raw - BG.shift; mult = BG.mult;
end

% -------------------------------------------------------------------------------------------------
function [xy, shp, force] = gate(xy, shp, force, mult, thr, lowFrac)
if isempty(mult) || isempty(xy) || isempty(thr), return; end
[H, W] = size(mult);
ii = sub2ind([H W], min(H, max(1, round(xy(:,2)))), min(W, max(1, round(xy(:,1)))));
m = mult(ii); q = xy(:,3);
if isempty(lowFrac)
    keep = q >= thr .* m;
else
    keep = q >= lowFrac .* thr .* m;
    weak = q < thr .* m;
    if isempty(force), force = false(size(q)); end
    force = logical(force(:)) | weak;
end
xy = xy(keep, :);
if ~isempty(shp), shp = shp(keep, :); end
if ~isempty(force), force = force(keep); end
end

% -------------------------------------------------------------------------------------------------
function C = cacheOpen(C, readPage, pages, isBleed, opts, key)
% A cache is valid for one movie, frame map, parity and window (key); any other key starts afresh.
% Frames are looked up one by one, so callers sampling different frames share it.
if nargin < 5 || ~isstruct(opts), opts = struct(); end
key = sprintf('%s|%d|%g|%g', key, numel(pages), getf(opts, 'halfWin', 50), getf(opts, 'step', 10));
if ~(isstruct(C) && isfield(C, 'key') && strcmp(C.key, key))
    C = struct('key', key, 'frames', zeros(1, 0), 'shift', {{}}, 'mult', {{}}, 'BG', [], 'init', []);
end
C.BG = [];
C.init = @() init(readPage, pages, isBleed, opts);
end

function [img, mult, C] = cacheFrame(C, t, raw)
j = find(C.frames == t, 1);
if isempty(j)
    if isempty(C.BG), C.BG = C.init(); end
    [img, m, C.BG] = frame(C.BG, t, raw);
    if isempty(m), mult = []; return; end                % not a contaminated frame: nothing to keep
    C.frames(end+1) = t;
    C.shift{end+1} = single(raw - img);                  % exact: uint16 medians and their halves
    C.mult{end+1} = single(m);
    j = numel(C.frames);
end
img = raw - double(C.shift{j});
mult = double(C.mult{j});
end

function v = getf(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
