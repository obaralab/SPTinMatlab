function out = spt_seg_labels(mode, segPath, value)
%SPT_SEG_LABELS  Which pixel value of a segmentation IS the organelle — chosen, recorded, inspected.
%
%   v = spt_seg_labels('get', segPath)          the value chosen for this stack's folder; [] if none
%       spt_seg_labels('set', segPath, v)       choose it for every stack in that folder; [] = automatic
%   S = spt_seg_labels('inspect', segPath)      what the stack holds, and what automatic would pick
%
% WHY A CHOICE. Masks arrive in more than one convention and nothing in the file says which: ilastik's
% Simple Segmentation writes the organelle as 1 and the background as 2; a thresholded binary writes it
% as 255 on 0; another export may have background 1 and organelle 2. The pipeline has always guessed —
% the organelle is the SMALLEST non-zero value — which is right for the first two and silently
% INVERTS the third, and an inverted ER mask under ER-geodesic linking keeps exactly the detections
% that are off the ER. The guess stays as the default; this is how to overrule it.
%
% THE CHOICE LIVES WITH THE DATA: <segmentation folder>/segmentation.json, {"foreground": 255}. Every
% tool that reads a mask through spt_seg_fg_label, and the viewers that read one page at a time, check
% it first, so one choice made in Tool 1 holds for tracking, curation, contact sites and dwell alike.
% With no file, every tool does exactly what it did before — no reported number moves unless a value
% is chosen. It is per FOLDER because a folder holds one pipeline's exports; a folder mixing two
% conventions needs splitting.
%
% S (inspect):
%   .values   distinct pixel values found, ascending
%   .frac     fraction of sampled pixels holding each
%   .auto     what the automatic rule picks (smallest non-zero value)
%   .chosen   the recorded choice, [] if none
%   .fg       what is in force: .chosen if set, else .auto
%   .fgFrac   fraction of the field that value covers — near 1 means the mask is probably inverted
%   .nPages   pages in the stack; .sampled the pages read
%   .text     one line for a status label

switch lower(char(mode))
    case 'get',     out = getChoice(segPath);
    case 'set',     setChoice(segPath, value); out = [];
    case 'inspect', out = inspect(segPath);
    otherwise, error('spt_seg_labels:mode', 'unknown mode ''%s''', mode);
end
end

% =================================================================================================
function f = sidecar(segPath)
f = fullfile(fileparts(char(segPath)), 'segmentation.json');
end

function v = getChoice(segPath)
% Cached on the sidecar's own timestamp: cs_channel_mask asks once per frame, inside loops.
persistent cache
if isempty(cache), cache = containers.Map('KeyType','char','ValueType','any'); end
v = [];
if isempty(segPath), return; end
f = sidecar(segPath);
d = dir(f);
if isempty(d)
    if isKey(cache, f), remove(cache, f); end
    return
end
if isKey(cache, f)
    c = cache(f);
    if c.datenum == d.datenum && c.bytes == d.bytes, v = c.v; return; end
end
try
    J = jsondecode(fileread(f));
    if isfield(J, 'foreground') && isnumeric(J.foreground) && isscalar(J.foreground)
        v = double(J.foreground);
    end
catch
    warning('spt_seg_labels:badFile', '%s is not readable; the automatic rule is used instead', f);
end
cache(f) = struct('v', v, 'datenum', d.datenum, 'bytes', d.bytes);
end

function setChoice(segPath, v)
f = sidecar(segPath);
if isempty(v)
    if isfile(f), delete(f); end
    return
end
assert(isnumeric(v) && isscalar(v) && isfinite(v), 'spt_seg_labels:value', ...
    'the organelle value must be one number, got %s', mat2str(v));
J = struct('foreground', double(v), ...
    'set', char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
    'note', ['The pixel value that IS the organelle in every segmentation stack in this folder. ' ...
             'Written by SPTinMatlab; delete this file to go back to the automatic rule ' ...
             '(the smallest non-zero value).']);
fid = fopen(f, 'w');
assert(fid > 0, 'spt_seg_labels:write', 'cannot write %s', f);
c = onCleanup(@() fclose(fid));
fprintf(fid, '%s', jsonencode(J, 'PrettyPrint', true));
end

function S = inspect(segPath)
S = struct('values',[], 'frac',[], 'auto',NaN, 'chosen',[], 'fg',NaN, 'fgFrac',NaN, ...
           'nPages',0, 'sampled',[], 'text','no segmentation');
if isempty(segPath) || ~isfile(segPath), return; end
S.nPages = numel(imfinfo(segPath));
S.sampled = unique(round(linspace(1, S.nPages, min(S.nPages, 16))));
U = []; N = [];
for t = S.sampled
    a = imread(segPath, t);
    if size(a,3) == 3, a = rgb2gray(a); end
    [u, ~, j] = unique(double(a(:)));
    U = [U; u]; N = [N; accumarray(j, 1)]; %#ok<AGROW>
end
[vals, ~, j] = unique(U);
cnt = accumarray(j, N);
S.values = vals(:)';
S.frac = cnt(:)' / sum(cnt);
nz = S.values(S.values > 0);
if ~isempty(nz), S.auto = min(nz); else, S.auto = 1; end
S.chosen = getChoice(segPath);
S.fg = S.auto; if ~isempty(S.chosen), S.fg = S.chosen; end
k = find(S.values == S.fg, 1);
S.fgFrac = 0; if ~isempty(k), S.fgFrac = S.frac(k); end
parts = arrayfun(@(v, f) sprintf('%g (%.0f%%)', v, 100*f), S.values, S.frac, 'uni', 0);
how = 'automatic'; if ~isempty(S.chosen), how = 'chosen'; end
S.text = sprintf('values %s; organelle = %g, %s, %.0f%% of the field', strjoin(parts, ', '), ...
    S.fg, how, 100*S.fgFrac);
if S.fgFrac > 0.9
    S.text = [S.text ' — MOST OF THE FIELD: probably inverted'];
elseif isempty(k)
    S.text = [S.text ' — that value is not in the file'];
end
end
