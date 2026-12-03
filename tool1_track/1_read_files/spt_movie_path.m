function [p, cell1] = spt_movie_path(projectDir, base)
%SPT_MOVIE_PATH  The raw SPT movie behind a cell name, and the name colour 1 gives that cell.
%
% IN PLAIN WORDS
%   Tool 1 names a two-colour cell's outputs <cell>__<colour> (spt_channel_stem). This goes back
%   from such a name to the movie it was tracked on, in that colour's own folder:
%     '002'                -> <project>/spt/002.tif
%     '002__spt2'          -> <project>/spt2/002.tif               cell1 = '002'
%     'cellA_ch2__ch2'     -> <project>/Ch2/cellA_ch2.tif          cell1 = 'cellA_ch1'
%     'cellA__ch2'         -> <project>/spt/cellA.tif  (one interleaved stack holds both colours)
%   cell1 is the name the cell's movie has in colour 1 - the one its ER and mito masks are
%   matched against, since both colours of a cell share them.
%
% HOW TO CALL IT
%   [p, cell1] = spt_movie_path(projectDir, base)        p = '' when no movie is found
%
% Looked for, in order: the colour's own folder, spt/, the project folder, raw/, images/ - as
% .tif, .tiff or .ome.tif.
p = ''; base = char(base); projectDir = char(projectDir);
[cb, key] = spt_channel_stem(base);
cell1 = cb;
if isempty(projectDir) || ~isfolder(projectDir), return; end
C = spt_tracked_channels('load', projectDir);
k = [];
if ~isempty(key), k = find(strcmp({C.key}, key), 1); end
names = {cb};
if isempty(k) && ~strcmp(cb, base), names = {base, cb}; cell1 = base; end   % '__x' that is no colour
dirs = {};
if ~isempty(k), dirs{end+1} = spt_movie_folder(projectDir, k); end      % the colour's own folder
dirs = [dirs, {subdir_(projectDir, 'spt')}];
if isempty(k) && numel(C) >= 2, dirs{end+1} = spt_movie_folder(projectDir, 1); end
dirs = [dirs, {projectDir, subdir_(projectDir, 'raw'), subdir_(projectDir, 'images')}];
for i = 1:numel(dirs)
    if isempty(dirs{i}), continue; end
    for n = 1:numel(names)
        for e = {'.tif', '.tiff', '.ome.tif'}
            f = fullfile(dirs{i}, [names{n} e{1}]);
            if isfile(f), p = f; break; end
        end
        if ~isempty(p), break; end
    end
    if ~isempty(p), break; end
end
if ~isempty(p) && ~isempty(k) && k ~= 1
    [~, cell1] = fileparts(spt_colour_path(p, C, 1));
    if endsWith(cell1, '.ome'), cell1 = cell1(1:end-4); end
end
end

function p = subdir_(d, name)
% d/name as it is on disk (exact case first, then any case), or ''.
p = '';
L = dir(d); L = L([L.isdir]);
k = find(strcmp({L.name}, name), 1);
if isempty(k), k = find(strcmpi({L.name}, name), 1); end
if ~isempty(k), p = fullfile(d, L(k).name); end
end
