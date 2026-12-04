function [trkCols, frameInt, spotIDs, trackIDs] = spt_read_tracks_xml(xmlPath, useFrame)
%SPT_READ_TRACKS_XML  Read a tracks XML (<Tracks><Track><Spot/>) fast, as text.
%
% IN PLAIN WORDS
%   The same answer as reading the file with xmlread and walking every <Spot>, about 30 times faster.
%   xmlread builds a Java object for every element and the walk then asks Java for each attribute
%   one at a time: on a 345,000-spot cell that was 47 of the 83 seconds Tool 3's build spent on it.
%   These files are simple and regular, so a few regular expressions over the text read them whole.
%
% HOW TO CALL IT
%   [trkCols, frameInt, spotIDs, trackIDs] = spt_read_tracks_xml(xmlPath, useFrame)
%
%   trkCols{t}  [k x 3] = [time x y] of track t, sorted by FRAME; time = FRAME if useFrame, else T (s)
%   frameInt    the root's frameInterval (s), 1 if absent or 0
%   spotIDs{t}  [k x 1] SPOT_ID of each row (NaN where a Spot has none)
%   trackIDs    [1 x nTracks] TRACK_ID of each track (NaN where absent)
%
% (MATLAB's regexp has no \b word boundary; (?=[\s/>]) keeps <Track from matching <Tracks.)
% Attribute ORDER does not matter and missing attributes read as NaN, as with xmlread. It throws if
% the text does not look like this format, so a caller can fall back to xmlread (TrackImporter_direct
% does).
if nargin < 2, useFrame = true; end
txt = fileread(xmlPath);

r = regexp(txt, '<Tracks(?=[\s/>])[^>]*>', 'match', 'once');
if isempty(r), error('spt_read_tracks_xml:format', 'No <Tracks> root in %s', xmlPath); end
frameInt = attrNum({r}, 'frameInterval');
if isnan(frameInt) || frameInt == 0, frameInt = 1; end

[tTags, tPos] = regexp(txt, '<Track(?=[\s/>])[^>]*>', 'match', 'start');
nT = numel(tTags);
trackIDs = reshape(attrNum(tTags, 'TRACK_ID'), 1, []);
[sTags, sPos] = regexp(txt, '<Spot(?=[\s/>])[^>]*>', 'match', 'start');
nAll = numel(strfind(txt, '<Spot'));
if numel(sTags) ~= nAll
    error('spt_read_tracks_xml:format', 'Could not read every <Spot> of %s', xmlPath);
end
trkCols = cell(1, nT); spotIDs = cell(1, nT);
if nT == 0, return; end
if ~isempty(sPos) && sPos(1) < tPos(1)
    error('spt_read_tracks_xml:format', 'A <Spot> outside any <Track> in %s', xmlPath);
end

% The spot attributes. The writers in this toolkit put them in one order; read that order with one
% pass, and fall back to one pass per attribute for any other.
[fr, T, X, Y, ID] = spotAttrs(sTags);

% Which track each spot belongs to: the last <Track> that opened before it. The spots come in file
% order, so each track's spots are one contiguous block.
owner = discretize(sPos(:), [tPos, Inf]);
idx = (1:numel(owner))';
st = accumarray(owner, idx, [nT 1], @min, 0);
en = accumarray(owner, idx, [nT 1], @max, -1);
for t = 1:nT
    k = (st(t):en(t))';
    f = fr(k); [f, o] = sort(f); k = k(o);
    if useFrame, tc = f; else, tc = T(k); end
    trkCols{t} = [tc(:), X(k), Y(k)];
    spotIDs{t} = ID(k);
end
end

% -------------------------------------------------------------------------------------------------
function [fr, T, X, Y, ID] = spotAttrs(sTags)
n = numel(sTags);
pat = '^<Spot\s+SPOT_ID="([^"]*)"\s+FRAME="([^"]*)"\s+T="([^"]*)"\s+X="([^"]*)"\s+Y="([^"]*)"';
tok = regexp(sTags, pat, 'tokens', 'once');
if n > 0 && all(~cellfun(@isempty, tok))
    v = str2double(vertcat(tok{:}));            % n x 5
    ID = v(:,1); fr = v(:,2); T = v(:,3); X = v(:,4); Y = v(:,5);
    return
end
ID = attrNum(sTags, 'SPOT_ID'); fr = attrNum(sTags, 'FRAME'); T = attrNum(sTags, 'T');
X  = attrNum(sTags, 'X');       Y  = attrNum(sTags, 'Y');
end

function v = attrNum(tags, name)
% The numeric value of attribute `name` in each tag, NaN where it is absent.
tok = regexp(tags, ['\s' name '="([^"]*)"'], 'tokens', 'once');
v = nan(numel(tags), 1);
has = ~cellfun(@isempty, tok);
if any(has), s = cellfun(@(c) c{1}, tok(has), 'uni', 0); v(has) = str2double(s); end
end
