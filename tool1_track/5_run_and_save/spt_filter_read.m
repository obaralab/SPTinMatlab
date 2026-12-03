function C = spt_filter_read(csvPath, crowdUm)
%SPT_FILTER_READ  Read a <base>_spots.csv into the all-spots table + per-track metrics for curation.
%
% IN PLAIN WORDS
%   Reads a <name>_spots.csv and works out, for every track: its length, how far it got from start to
%   end, its mean quality, how crowded it was, and its least certain link. The Track & filter tab
%   uses these to decide which tracks to keep.
%
% HOW TO CALL IT
%   C = spt_filter_read(csvPath)           C = spt_filter_read(csvPath, crowdingRadiusUm)
%
% EXAMPLE
%   C = spt_filter_read('tracks/cell1_spt1_spots.csv');
%   keep = C.len >= 50 & C.crowd <= 1;         % long tracks from uncrowded places
%   spt_filter_write(C, keep, 'tracks', 'cell1_spt1');
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   C = spt_filter_read(csvPath)
%
% C.spots : the full spots table (every detection — the localization cloud stays intact).
% C.trackId/len/dispUm/meanQ : per-track metrics (net displacement in µm, mean DoG quality).
% C.crowd : per track, how CROWDED it was: the mean number of OTHER detections within C.crowdUm
%           (2 um unless given as the second argument) of its localizations, in the same frame -
%           the curation viewer's "local density", mean (spt_track_crowding).
% C.minMargin : per track, its least certain link (LINK_MARGIN; NaN without the motion linker).
% C.firstFrame : the frame it starts in.
% C.rows  : cell array; C.rows{k} = the spot rows (frame-sorted) belonging to track k.
% Curation filters TRACKS by these metrics; the spots table is passed through unchanged.
S = readtable(csvPath, 'Delimiter', ',');
C.spots = S;
tid = colnum(S, 'TRACK_ID');
F = colnum(S,'FRAME'); X = colnum(S,'X_um'); Y = colnum(S,'Y_um'); Q = colnum(S,'QUALITY');
ids = unique(tid(~isnan(tid)));
n = numel(ids);
C.trackId = zeros(n,1); C.len = zeros(n,1); C.dispUm = zeros(n,1); C.meanQ = zeros(n,1); C.rows = cell(n,1);
C.crowd = zeros(n,1); C.minMargin = nan(n,1); C.firstFrame = zeros(n,1);
if nargin < 2 || isempty(crowdUm), crowdUm = 2; end
C.crowdUm = crowdUm;
LM = colnum(S, 'LINK_MARGIN');
% rows of each track in one pass (find() per track is quadratic on a 30,000-track cell)
tr = find(~isnan(tid)); [~, o] = sortrows([tid(tr) F(tr)]); tr = tr(o);
[~, g] = ismember(tid(tr), ids); st = [0; find(diff(g) ~= 0); numel(g)];
for k = 1:n
    r = tr(st(k) + 1:st(k + 1));
    C.minMargin(k) = min(LM(r), [], 'omitnan'); C.firstFrame(k) = F(r(1));
    C.trackId(k) = ids(k);
    C.len(k)     = numel(r);
    C.dispUm(k)  = hypot(X(r(end))-X(r(1)), Y(r(end))-Y(r(1)));
    C.meanQ(k)   = mean(Q(r));
    C.rows{k}    = r;
end
C.crowd = spt_track_crowding(C, C.crowdUm);
end

function v = colnum(S, name)
if ~ismember(name, S.Properties.VariableNames)   % older CSVs may lack ER_DIST_UM (or MITO_DIST_UM)
    v = nan(height(S), 1); return;
end
c = S.(name);
if isnumeric(c), v = double(c); else, v = str2double(string(c)); end   % blank cells -> NaN
end
