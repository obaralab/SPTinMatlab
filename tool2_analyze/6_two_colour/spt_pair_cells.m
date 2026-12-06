function [cells, cellOf, keyOf] = spt_pair_cells(Tracks, name, key)
%SPT_PAIR_CELLS  Which elements of a build are colours of one cell: the rule, in one place.
%
% IN PLAIN WORDS
%   Tool 1 tracks each colour on its own and names its files <cell>__<colour>. A build keeps each as
%   an element, and the colour's key is in Tracks(k).timeBase.channel. An element belongs to cell
%   <cell> when its name ends in __<key> for its own key; anything else is a one-colour cell. The
%   build (spt_pair_build), the spot table (spt_pair_spots), the players (spt_pair_partner), Curate
%   and the Pairs tab all find a cell's colours by this.
%
%   A dcSPT project names them <cell>_<colour>, with ONE underscore (SPTinMatlab would read a double
%   one as its own channel token and look for a movie called <cell>), and writes the colour on its
%   XML root, so the build has it as the key. Such a name counts too, but only when it ENDS in
%   _<key> for the element's own key: cell7_c2 with key c2 is colour c2 of cell7, and A_2_c1 with key
%   c1 is colour c1 of A_2 (not of A).
%
% HOW TO CALL IT
%   [cells, cellOf, keyOf] = spt_pair_cells(Tracks)
%     cells    the cells with TWO OR MORE colours in the build, in build order
%     cellOf   per element, its cell name ('' for an element that is not one colour of a cell)
%     keyOf    per element, its colour key, lower case ('' likewise)
%   [cellName, sep] = spt_pair_cells('split', name, key)
%     one name: the cell it is a colour of and the separator ('__', or '_' for dcSPT's naming);
%     '' and '' when it is not <cell>__<key> or <cell>_<key>
%
% EXAMPLE
%   [cells, cellOf, keyOf] = spt_pair_cells(Tracks);
%   k = find(strcmp(cellOf, cells{1}));    % that cell's colours
%   keyOf(k)                               % e.g. {'ch1', 'ch2'}
%   spt_pair_cells('split', 'cell7_c2', 'c2')   % 'cell7' (a dcSPT project's colour 2)
if ischar(Tracks) || isstring(Tracks)
    [cells, cellOf] = split_(char(name), char(key)); return
end
n = numel(Tracks); cellOf = repmat({''}, 1, n); keyOf = repmat({''}, 1, n);
for k = 1:n
    if ~isfield(Tracks, 'timeBase') || ~isstruct(Tracks(k).timeBase) || ~isfield(Tracks(k).timeBase, 'channel')
        continue
    end
    key = lower(char(Tracks(k).timeBase.channel));
    c = split_(char(Tracks(k).file), key);
    if isempty(c), continue; end
    cellOf{k} = c; keyOf{k} = key;
end
named = cellOf(~cellfun(@isempty, cellOf));
cells = unique(named, 'stable');
cells = cells(cellfun(@(c) numel(unique(keyOf(strcmp(cellOf, c)))) >= 2, cells));
cells = reshape(cells, 1, []);
end

% =================================================================================================
function [c, sep] = split_(f, key)
% <cell>__<key> anywhere in the name (Tool 1's, as before), else <cell>_<key> at its end (dcSPT's)
c = ''; sep = ''; key = lower(key);
if isempty(key) || isempty(f), return; end
i = strfind(lower(f), ['__' key]);
if ~isempty(i), c = f(1:i(end) - 1); sep = '__'; return; end
n = numel(key) + 1;
if numel(f) > n && strcmpi(f(end - n + 1:end), ['_' key])
    c = f(1:end - n); sep = '_';
end
end
