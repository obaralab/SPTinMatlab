function out = spt_time_base(mode, varargin)
%SPT_TIME_BASE  When each frame of a tracked colour happened, and which page of its stack it is.
%
% IN PLAIN WORDS
%   Tool 1 numbers the frames it keeps 0, 1, 2, ... For a colour on every other page of a two-colour
%   stack, frame f is page offset + 1 + f x stride of the stack, and it happened at t0 + f x dt,
%   where t0 is how long after the stack's first page that colour's first frame was taken. Tool 1
%   writes these numbers on the <Tracks> root of its XML (frameInterval, t0, channel, frameStride,
%   frameOffset, times). This is the one place that reads them back, puts them on a new file, and
%   turns a frame into a page or a time into a frame, so every writer and viewer uses one rule.
%
%   A single-colour cell has stride 1, offset 0 and t0 0, so page = frame + 1 and t = frame x dt,
%   exactly what the viewers always assumed.
%
% HOW TO CALL IT
%   TB = spt_time_base('read', xmlPath)          the <Tracks> root of one tracks XML, as it is
%   TB = spt_time_base('resolve', xmlPath)       the same, with anything the file does not record
%                                                taken from the cell's raw <stem>_tracks.xml, then
%                                                from its <stem>_settings.txt (older files)
%   TB = spt_time_base('cell', tracksDir, stem)  'resolve' on the cell's raw <stem>_tracks.xml
%   TB = spt_time_base('default')                a single-colour cell with nothing recorded
%   TB = spt_time_base('from', S)                from any struct carrying frameStride, frameOffset,
%                                                t0_s / t0, dt_s / frameInterval, channel / chKey
%   s  = spt_time_base('attrs', TB)              the extra root attributes, as a writer puts them
%                                                after timeUnit: ' t0=".." channel=".." ...'
%                                                (nFrames=".." too, when it is known)
%   p  = spt_time_base('page', TB, frame)        the stack page (1-based) of 0-based frame(s)
%   f  = spt_time_base('frame', TB, t)           the frame (0-based) of time(s) t in seconds
%   f  = spt_time_base('frames', TB, col)        the frame of a TrackStruct time column, whichever
%                                                unit it holds (TB.unit; '' is taken as frames)
%   t  = spt_time_base('time', TB, frame)        the time in seconds of 0-based frame(s)
%
%   TB  .dt_s         seconds per frame (NaN when nothing recorded it)
%       .t0_s         seconds from the stack's first page to this colour's first frame (0)
%       .channel      the colour's key ('' for a single-colour cell)
%       .frameStride  pages per frame (1)
%       .frameOffset  pages before the first frame (0)
%       .times        'uniform' (t = t0 + f x dt) or 'file' (each frame's own time came from a
%                     frame-times file; 'frame' and 'time' then use .tFrame where it is known)
%       .src          where the page numbers came from: 'xml', 'raw xml', 'settings' or 'default'
%       .unit         what a TrackStruct's time column holds: 'frame', 's', or '' (not recorded)
%       .tFrame       [] or, for times = 'file', the time of frame f at tFrame(f+1) (NaN where no
%                     localization showed it): the build fills it from the spots CSV, so a time in
%                     seconds goes back to its frame exactly even when frames are unevenly spaced
%       .nFrames      how many frames the colour has (NaN when nothing recorded it)
%
% EXAMPLE
%   TB = spt_time_base('cell', fullfile(proj, 'tracks'), 'cellA__ch2');
%   spt_time_base('page', TB, 0)                 % 2: the even-page colour's first frame
%   spt_time_base('frame', TB, 0.03)             % 1, when the page interval is 0.01 s
%
% WHY IT EXISTS. The filtered and curated files used to drop these attributes and write
% T = FRAME x dt, and every viewer read page = frame + 1. For an interleaved colour that drew the
% other colour's page behind every track, and the even-page colour lost the record that it started
% one page later than the odd one.
switch lower(char(mode))
    case 'default'
        out = default_();
    case 'read'
        out = rmfield(read_(char(varargin{1})), {'hasPages', 'hasDt'});
    case 'resolve'
        out = resolve_(char(varargin{1}));
    case 'cell'
        out = resolve_(fullfile(char(varargin{1}), [char(varargin{2}) '_tracks.xml']));
    case 'from'
        out = from_(varargin{1});
    case 'attrs'
        TB = varargin{1};
        out = sprintf(' t0="%.6g" channel="%s" frameStride="%d" frameOffset="%d" times="%s"', ...
            TB.t0_s, TB.channel, TB.frameStride, TB.frameOffset, TB.times);
        if isfield(TB, 'nFrames') && isfinite(TB.nFrames), out = sprintf('%s nFrames="%d"', out, TB.nFrames); end
    case 'page'
        TB = varargin{1}; f = varargin{2};
        out = TB.frameOffset + 1 + round(f) * TB.frameStride;
    case 'time'
        TB = varargin{1}; f = varargin{2};
        out = TB.t0_s + f * dtOr1_(TB);
        tf = tFrame_(TB);
        if ~isempty(tf)                                  % a frame-times file: each frame's own time
            k = round(f) + 1; ok = isfinite(k) & k >= 1 & k <= numel(tf);
            ok(ok) = isfinite(tf(k(ok)));
            out(ok) = tf(k(ok));
        end
    case 'frame'
        out = frame_(varargin{1}, varargin{2});
    case 'frames'
        TB = varargin{1}; c = varargin{2};
        if isfield(TB, 'unit') && strcmp(TB.unit, 's'), out = frame_(TB, c); else, out = round(c); end
    otherwise
        error('spt_time_base:mode', 'Unknown mode "%s".', mode);
end
end

% -------------------------------------------------------------------------------------------------
function TB = default_()
TB = struct('dt_s', NaN, 't0_s', 0, 'channel', '', 'frameStride', 1, 'frameOffset', 0, ...
    'times', 'uniform', 'src', 'default', 'unit', '', 'tFrame', [], 'nFrames', NaN);
end

function f = frame_(TB, t)
% Uniform frames: t = t0 + f x dt, so f = (t - t0) / dt. A frame-times file breaks that (RingTIRF
% movies skip the organelle frames, a camera drops one): there each time is looked up among the
% frames' own times, which is exact because the times came from the same file.
tf = tFrame_(TB);
if isempty(tf)
    f = round((t - TB.t0_s) / dtOr1_(TB)); return
end
k = find(isfinite(tf));
f = NaN(size(t)); ok = isfinite(t);
if isscalar(k), f(ok) = k - 1; return; end
f(ok) = interp1(tf(k), k - 1, t(ok), 'nearest', 'extrap');
end

function tf = tFrame_(TB)
tf = [];
if isfield(TB, 'tFrame') && isfield(TB, 'times') && strcmp(TB.times, 'file') && any(isfinite(TB.tFrame))
    tf = TB.tFrame(:);
end
end

function TB = read_(xmlPath)
% Only the root is needed, so read the head of the file, not all of it: a large cell's XML is
% hundreds of MB.
TB = default_(); TB.hasPages = false; TB.hasDt = false;
if isempty(xmlPath) || ~isfile(xmlPath), return; end
fid = fopen(xmlPath, 'r');
if fid < 0, return; end
head = fread(fid, [1 8192], '*char'); fclose(fid);
r = regexp(head, '<Tracks(?=[\s/>])[^>]*>', 'match', 'once');
if isempty(r), return; end
dt = num_(r, 'frameInterval');
if isfinite(dt) && dt > 0, TB.dt_s = dt; TB.hasDt = true; end
st = num_(r, 'frameStride'); of = num_(r, 'frameOffset'); t0 = num_(r, 't0');
if isfinite(st) && st >= 1
    TB.frameStride = round(st); TB.hasPages = true; TB.src = 'xml';
    if isfinite(of) && of >= 0, TB.frameOffset = round(of); end
end
if isfinite(t0), TB.t0_s = t0; end
ch = str_(r, 'channel'); if ~isempty(ch), TB.channel = ch; end
tm = str_(r, 'times');   if ~isempty(tm), TB.times = tm; end
nf = num_(r, 'nFrames'); if isfinite(nf) && nf >= 0, TB.nFrames = round(nf); end
end

function TB = resolve_(xmlPath)
TB = read_(xmlPath);
[d, nm] = fileparts(xmlPath);
stem = regexprep(nm, '_tracks(_[A-Za-z]+)?$', '');
if ~TB.hasPages || ~TB.hasDt || ~isfinite(TB.nFrames)
    raw = fullfile(d, [stem '_tracks.xml']);
    if ~strcmp(raw, xmlPath)
        R = read_(raw);
        if ~TB.hasDt && R.hasDt, TB.dt_s = R.dt_s; TB.hasDt = true; end
        if ~TB.hasPages && R.hasPages
            TB.frameStride = R.frameStride; TB.frameOffset = R.frameOffset; TB.t0_s = R.t0_s;
            TB.channel = R.channel; TB.times = R.times; TB.hasPages = true; TB.src = 'raw xml';
        end
        if ~isfinite(TB.nFrames), TB.nFrames = R.nFrames; end
    end
end
if ~TB.hasPages || ~TB.hasDt || ~isfinite(TB.nFrames)
    TB = from_settings_(TB, fullfile(d, [stem '_settings.txt']));
end
% A cell named <cell>__<colour> is that colour even where no file recorded the key.
if isempty(TB.channel) && exist('spt_channel_stem', 'file') == 2
    [~, k] = spt_channel_stem(stem); TB.channel = k;
end
TB = rmfield(TB, {'hasPages', 'hasDt'});
end

function TB = from_settings_(TB, f)
% Tool 1's settings file, for tracks written before the XML root carried these: the de-interleave
% line (pages and stride), calibration.t0_s, channel.key and calibration.frame_s.
if ~isfile(f), return; end
txt = fileread(f);
if ~TB.hasPages
    m = regexp(txt, 'frames\.de_interleave\s*=\s*every\s+(\d+)\s+pages\s+from\s+page\s+(\d+)', 'tokens', 'once');
    t0 = regexp(txt, 'calibration\.t0_s\s*=\s*([-+0-9.eE]+)', 'tokens', 'once');
    ch = regexp(txt, 'channel\.key\s*=[ \t]*([A-Za-z][A-Za-z0-9_]*)?[ \t]*(\r?\n|$)', 'tokens', 'once');
    if ~isempty(m)
        TB.frameStride = str2double(m{1}); TB.frameOffset = str2double(m{2}) - 1;
    end
    if ~isempty(t0), TB.t0_s = str2double(t0{1}); end
    if ~isempty(ch) && ~isempty(ch{1}), TB.channel = ch{1}; end
    if ~isempty(m) || ~isempty(t0) || ~isempty(ch), TB.hasPages = true; TB.src = 'settings'; end
end
if ~isfinite(TB.nFrames)
    nf = regexp(txt, 'frames\.de_interleave\s*=.*?->\s*(\d+)\s+frames', 'tokens', 'once');
    if ~isempty(nf), TB.nFrames = str2double(nf{1}); end
end
if ~TB.hasDt
    dt = regexp(txt, 'calibration\.frame_s\s*=\s*([-+0-9.eE]+)', 'tokens', 'once');
    if ~isempty(dt)
        v = str2double(dt{1});
        if isfinite(v) && v > 0, TB.dt_s = v; TB.hasDt = true; end
    end
end
end

function TB = from_(S)
% Whatever a run, a viewer or a TrackStruct element carries, under the names they use.
TB = default_();
if isempty(S) || ~isstruct(S), return; end
if isfield(S, 'timeBase') && isstruct(S.timeBase) && ~isempty(S.timeBase), S = S.timeBase; end
st = pick_(S, {'frameStride'}, 1);  of = pick_(S, {'frameOffset'}, 0);
if isfinite(st) && st >= 1, TB.frameStride = round(st); end
if isfinite(of) && of >= 0, TB.frameOffset = round(of); end
t0 = pick_(S, {'t0_s', 't0'}, 0);   if isfinite(t0), TB.t0_s = t0; end
dt = pick_(S, {'dt_s', 'frameInterval', 'dtS'}, NaN); if isfinite(dt) && dt > 0, TB.dt_s = dt; end
for f = {'channel', 'chKey'}
    if isfield(S, f{1}) && ~isempty(S.(f{1})) && (ischar(S.(f{1})) || isstring(S.(f{1})))
        TB.channel = char(S.(f{1})); break
    end
end
if isfield(S, 'times') && ~isempty(S.times) && (ischar(S.times) || isstring(S.times)), TB.times = char(S.times); end
if isfield(S, 'src') && ~isempty(S.src) && ischar(S.src), TB.src = S.src; end
if isfield(S, 'unit') && any(strcmp(S.unit, {'frame', 's'})), TB.unit = char(S.unit); end
if isfield(S, 'tFrame') && isnumeric(S.tFrame), TB.tFrame = double(S.tFrame(:)); end
nf = pick_(S, {'nFrames'}, NaN); if isfinite(nf) && nf >= 0, TB.nFrames = round(nf); end
end

function v = pick_(S, names, d)
v = d;
for i = 1:numel(names)
    if isfield(S, names{i}) && ~isempty(S.(names{i})) && isnumeric(S.(names{i}))
        v = double(S.(names{i})(1)); return
    end
end
end

function dt = dtOr1_(TB)
dt = TB.dt_s; if ~(isfinite(dt) && dt > 0), dt = 1; end
end

function v = num_(tag, name)
t = regexp(tag, ['\s' name '="([^"]*)"'], 'tokens', 'once');
if isempty(t), v = NaN; else, v = str2double(t{1}); end
end

function s = str_(tag, name)
t = regexp(tag, ['\s' name '="([^"]*)"'], 'tokens', 'once');
if isempty(t), s = ''; else, s = t{1}; end
end
