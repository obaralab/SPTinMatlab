function [k, src] = spt_frames_per_mask_page(projectDir, newValue)
%SPT_FRAMES_PER_MASK_PAGE  How many movie frames share one ER/mito mask page, as the project says.
%
% IN PLAIN WORDS
%   Some acquisitions image the ER and mitochondria less often than the molecules: one organelle
%   image for every 2 (or 3) SPT frames. The masks then have half (or a third) as many pages as the
%   movie, and SPT frames 1 and 2 both belong to mask page 1, frames 3 and 4 to page 2, and so on.
%   A project says so once, in its channels.json, and every tool reads the same answer:
%     Tool 1  the run and the Detect / track previews
%     Tool 2  the overlays, the QC and vectors panels, the track player
%     Tool 3  the contact-site picker (its support mask and mito contour)
%
% HOW TO CALL IT
%   k = spt_frames_per_mask_page(projectDir)        read: 1, 2, 3 ... or [] when the project says nothing
%   spt_frames_per_mask_page(projectDir, 2)         save "sptFramesPerMaskPage": 2 into channels.json
%   spt_frames_per_mask_page(projectDir, [])        remove it again
%
% EXAMPLE
%   spt_frames_per_mask_page('~/Documents/MyProject', 2);
%   k = spt_frames_per_mask_page('~/Documents/MyProject');   % 2
%   page = ceil(frame / k);                                  % frame is 1-based
%
% -------------------------------------------------------------------------------------------------
% DETAILS
% -------------------------------------------------------------------------------------------------
% THE RULE. SPT frame t (1-based) reads mask page ceil(t / k). It is the rule the run has always
% used for segEvery (spt_process_cell), so a project that declares k gets the same pages everywhere.
%
% A PROJECT THAT SAYS NOTHING. Returns [], and each tool keeps the behaviour it had before this
% setting existed: Tool 1 works the ratio out from the page counts ('auto', spt_seg_every), Tools 2
% and 3 read page = frame. That difference is why a project whose masks are not one page per frame
% should declare k: reading page = frame there would change numbers already reported, so it is not
% changed behind anyone's back.
%
% THE FILE. channels.json in the project folder (or its parent, when handed analysis/), as an extra
% top-level field beside "channels":
%     { "sptFramesPerMaskPage": 2, "channels": [ ... ] }
% A file holding only this field is fine: the channels are then the built-in ER and mito. Saving
% keeps everything else in the file. src is the file read or written ('' when there is none).

if nargin < 1 || isempty(projectDir), k = []; src = ''; return; end
d = char(projectDir);
if startsWith(d, '~'), d = fullfile(char(java.lang.System.getProperty('user.home')), d(2:end)); end
f = fullfile(d, 'channels.json');
if ~isfile(f)
    f2 = fullfile(fileparts(d), 'channels.json');      % tolerate being handed analysis/
    if isfile(f2), f = f2; end
end

if nargin < 2                                           % ---- read
    k = []; src = '';
    if ~isfile(f), return; end
    src = f;
    try, raw = jsondecode(fileread(f)); catch, return; end
    if isstruct(raw) && isscalar(raw) && isfield(raw, 'sptFramesPerMaskPage')
        k = valid_(raw.sptFramesPerMaskPage);
    end
    return
end

% ---- write
v = newValue;
if ischar(v) || isstring(v)
    if strcmpi(strtrim(char(v)), 'auto'), v = []; else, v = str2double(v); end
end
if ~isempty(v)
    v = valid_(v);
    if isempty(v)
        error('spt_frames_per_mask_page:bad', 'Frames per mask page must be a whole number of 1 or more.');
    end
end
if isempty(v) && ~isfile(f), k = []; src = ''; return; end   % nothing to remove: write no file
s = struct();
if isfile(f)
    raw = jsondecode(fileread(f));
    if isstruct(raw) && isscalar(raw) && ~isfield(raw, 'key')
        s = raw;
    elseif ~isempty(raw)
        s.channels = raw;                               % an old file that is just the channel list
    end
elseif ~isfolder(d)
    error('spt_frames_per_mask_page:noFolder', 'No project folder %s.', d);
end
if isfield(s, 'channels') && isstruct(s.channels)
    s.channels = num2cell(s.channels(:)');               % stays a JSON array, even with one channel
end
if isempty(v)
    if isfield(s, 'sptFramesPerMaskPage'), s = rmfield(s, 'sptFramesPerMaskPage'); end
else
    s.sptFramesPerMaskPage = v;
    s = orderfields(s, [{'sptFramesPerMaskPage'}, setdiff(fieldnames(s)', {'sptFramesPerMaskPage'}, 'stable')]);
end
txt = jsonencode(s, 'PrettyPrint', true);
fid = fopen(f, 'w');
if fid < 0, error('spt_frames_per_mask_page:write', 'Could not write %s.', f); end
fprintf(fid, '%s\n', txt); fclose(fid);
k = v; src = f;
end

function v = valid_(x)
v = [];
if isnumeric(x) && isscalar(x) && isfinite(x) && x >= 1 && x == round(x), v = double(x); end
end
