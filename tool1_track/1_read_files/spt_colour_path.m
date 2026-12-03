function [p, ok] = spt_colour_path(sptPath, C, i)
%SPT_COLOUR_PATH  The stack a tracked colour lives in, when each colour is its own file.
%
% IN PLAIN WORDS
%   Two-colour data often come as two stacks per cell, named alike except for a colour token:
%     Ch1/cellA_ch1.tif   and   Ch2/cellA_ch2.tif
%   A tracked colour whose .file is a token ('ch2') lives in the cell's path with the OTHER colours'
%   tokens swapped for its own - in the folder names and the file name alike, keeping their case
%   (Ch1 -> Ch2, _ch1 -> _ch2). A colour with a .folder (the Match tab's SPT 1 / SPT 2 folders)
%   lives in that folder under the same file name. A colour with neither lives in the cell's own
%   stack (an interleaved pair, told apart by stride and offset), so its path is the cell's path.
%
% HOW TO CALL IT
%   [p, ok] = spt_colour_path(sptPath, C, i)     C from spt_tracked_channels, i = which colour
%   ok = the file exists.
%
% EXAMPLE
%   C = spt_tracked_channels('load', proj);
%   p2 = spt_colour_path('/data/Ch1/cellA_ch1.tif', C, 2)      % '/data/Ch2/cellA_ch2.tif'
%
% A token matches only as a whole word: not preceded by a letter or digit, not followed by a digit,
% so 'ch1' never matches inside 'ch10' or 'patch1'.
p = char(sptPath);
F = '';
if i >= 1 && i <= numel(C) && isfield(C, 'folder'), F = char(C(i).folder); end
if i < 1 || i > numel(C) || (isempty(C(i).file) && isempty(F))
    ok = isfile(p); return;
end
if ~isempty(F)
    % Its own folder, the same file name. A relative folder is a subfolder of the project, which is
    % the folder holding this file's own colour folder.
    [fd, nm, ext] = fileparts(p);
    if isempty(regexp(F, '^([/\\]|[A-Za-z]:)', 'once')), F = fullfile(fileparts(fd), F); end
    p = fullfile(F, swap_([nm ext], C, i));
    ok = isfile(p); return;
end
% The swap is tried on the file and its own folder first (spt1/cell.tif -> spt2/cell.tif), so the
% same token higher up the path, above the project, is left alone; then on the whole path, for a
% colour folder further up (Ch1/run3/cell_ch1.tif -> Ch2/run3/cell_ch2.tif).
up = fileparts(fileparts(p));
near = [up swap_(p(numel(up)+1:end), C, i)];
if isfile(near), p = near; ok = true; return; end
p = swap_(p, C, i);
ok = isfile(p);
end

function p = swap_(p, C, i)
% Every other colour's token in p replaced by colour i's, whole words only, keeping their case.
mine = char(C(i).file);
for j = [1:i-1, i+1:numel(C)]
    other = char(C(j).file);
    if isempty(other) || strcmpi(other, mine), continue; end
    pat = ['(?<![A-Za-z0-9])' regexptranslate('escape', other) '(?![0-9])'];
    [s, e] = regexpi(p, pat, 'start', 'end');
    for m = numel(s):-1:1                                 % from the end, so earlier indices stay valid
        p = [p(1:s(m)-1) case_like_(mine, p(s(m):e(m))) p(e(m)+1:end)];
    end
end
end

function out = case_like_(tok, seen)
% tok written in the case pattern of what was found: 'Ch1' -> 'Ch2', 'CH1' -> 'CH2', 'ch1' -> 'ch2'.
out = lower(tok);
if numel(seen) ~= numel(tok), if all(isstrprop(seen(isletter(seen)), 'upper')), out = upper(tok); end, return; end
up = isstrprop(seen, 'upper');
out(up) = upper(out(up));
end
