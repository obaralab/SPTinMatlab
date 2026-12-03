function [d, C] = spt_movie_folder(projectDir, i)
%SPT_MOVIE_FOLDER  The folder of a project's SPT movies: the one that lists its cells, or colour i's.
%
% IN PLAIN WORDS
%   Where to look for a project's movies, one file per cell:
%     spt1/ (+ spt2/)     two colours, a folder each: colour 1's folder lists the cells
%     ch1/ (+ ch2/)       the same, with folders named by tracked_channels.json
%     any two folders     the Match tab's SPT 1 / SPT 2 folders, saved in tracked_channels.json
%     spt/                everything else
%   The other colour's file is found from colour 1's with spt_colour_path.
%
% HOW TO CALL IT
%   [d, C] = spt_movie_folder(projectDir)       colour 1's folder (or spt/); C = the tracked colours
%   d = spt_movie_folder(projectDir, 2)         colour 2's own folder, '' when it has none
%
% EXAMPLE
%   spt_movie_folder('/data/261104')            % '/data/261104/spt1'
%   spt_movie_folder('/data/261104', 2)         % '/data/261104/spt2'
%
% Every tool asks this one function, so Tool 1's scan, the Experiment tab and Tools 2-4 list the
% same cells from the same folder.
if nargin < 2, i = 1; end
d = '';
C = spt_tracked_channels('load', projectDir);
if isempty(projectDir) || ~isfolder(projectDir), return; end
if numel(C) >= 2 && i <= numel(C)
    F = char(C(i).folder);
    if ~isempty(F)
        if isempty(regexp(F, '^([/\\]|[A-Za-z]:)', 'once')), F = fullfile(projectDir, F); end
        if isfolder(F), d = F; end
    elseif ~isempty(C(i).file)
        d = subdir_(projectDir, C(i).file);
    end
end
if isempty(d) && i == 1, d = subdir_(projectDir, 'spt'); end
end

function p = subdir_(d, name)
% d/name as it is on disk (exact case first, then any case), or ''.
p = '';
L = dir(d); L = L([L.isdir]);
k = find(strcmp({L.name}, name), 1);
if isempty(k), k = find(strcmpi({L.name}, name), 1); end
if ~isempty(k), p = fullfile(d, L(k).name); end
end
