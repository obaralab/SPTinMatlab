function spt_build_parallel_smoke()
%SPT_BUILD_PARALLEL_SMOKE  Tool 3's build reads the tracks XML as text and runs its cells in parallel,
%and neither changes the TrackStruct.
%
% WHAT IS ASSERTED
%   1. THE TEXT READER (spt_read_tracks_xml) gives what xmlread gives: per-track [frame x y] sorted by
%      frame, SPOT_IDs and TRACK_IDs, and the root's frameInterval - for the canonical attribute
%      order, for shuffled attributes, for missing ones (NaN, as xmlread gives), for a <Track> with
%      no spots, and with T (seconds) in place of FRAME. A file that is not this format makes it
%      throw, so the importer falls back to xmlread.
%   2. THE BUILD: TrackImporter_direct with 'Parallel' false and true gives the identical struct,
%      cells in file order, fields in the order the TrackStruct has always had them; a cell with no
%      tracks is skipped either way; ProgressFcn is called once per cell.
% Synthetic data in tempdir.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

d = fullfile(tempdir, sprintf('spt_buildpar_%d', feature('getpid')));
if isfolder(d), rmdir(d, 's'); end
mkdir(d); cleanup = onCleanup(@() rmdir(d, 's'));

%% (1) the text reader against xmlread ------------------------------------------------------------
f1 = fullfile(d, 'canon.xml'); write_xml(f1, 'canon');
f2 = fullfile(d, 'shuffled.xml'); write_xml(f2, 'shuffled');
for f = {f1, f2}
    for useFrame = [true false]
        [a1, b1, c1, d1] = spt_read_tracks_xml(f{1}, useFrame);
        [a2, b2, c2, d2] = dom_read(f{1}, useFrame);
        assert(isequaln(a1, a2) && isequaln(b1, b2) && isequaln(c1, c2) && isequaln(d1, d2), ...
            'text reader differs from xmlread on %s (useFrame %d)', f{1}, useFrame);
    end
end
[a1, ~, c1, d1] = spt_read_tracks_xml(f2, true);
assert(isnan(d1(3)) && any(isnan(c1{2})) && isempty(a1{4}), ...
    'missing TRACK_ID / SPOT_ID or an empty track was not read as xmlread reads it');
fprintf('text reader == xmlread: canonical and shuffled attributes, missing ones, an empty track\n');
f3 = fullfile(d, 'other.xml'); fid = fopen(f3, 'w'); fprintf(fid, '<Other><Spot X="1"/></Other>\n'); fclose(fid);
threw = false; try, spt_read_tracks_xml(f3, true); catch, threw = true; end
assert(threw, 'a file without a <Tracks> root did not throw');
fprintf('a different format throws (the importer then uses xmlread)\n');

%% (2) the build, one at a time and in parallel ----------------------------------------------------
td = fullfile(d, 'tracks'); mkdir(td);
make_cell(td, 'cellA', 9); make_cell(td, 'cellB', 4); make_cell(td, 'cellC', 12);
fid = fopen(fullfile(td, 'cellD_tracks.xml'), 'w');                      % a cell with no tracks
fprintf(fid, '<?xml version="1.0"?>\n<Tracks nTracks="0" frameInterval="0.02">\n</Tracks>\n'); fclose(fid);
a = {'Save', false, 'Verbose', false};
n = 0;
TS = TrackImporter_direct(td, a{:}, 'Parallel', false, 'ProgressFcn', @(i, nn, name) bump());
assert(n == 4, 'ProgressFcn was called %d times for 4 cells', n);
assert(numel(TS) == 3 && isequal({TS.file}, {'cellA', 'cellB', 'cellC'}), 'serial build: wrong cells or order');
assert(isequal(fieldnames(TS)', {'file','lengths','matrix','center','rawSteps','steps','MSDdata','MSD', ...
    'MSDerror','MSDstdev','CSD','CSDnorm','rawVector','vector','intens','allSpots','dist','trackIDs', ...
    'geoStep','geoDim','tSec','frameInterval','calib','timeBase','pairing'}), 'the TrackStruct''s fields moved');
TP = TrackImporter_direct(td, a{:}, 'Parallel', true);
assert(isequaln(TS, TP), 'the parallel build differs from the one-at-a-time build');
fprintf('build: parallel == one at a time (3 cells, the empty one skipped), fields in their usual order\n');
fprintf('PASS spt_build_parallel_smoke\n');

    function bump(), n = n + 1; end
end

% -------------------------------------------------------------------------------------------------
function write_xml(f, kind)
fid = fopen(f, 'w');
fprintf(fid, '<?xml version="1.0" encoding="UTF-8"?>\n<Tracks nTracks="4" frameInterval="0.0125" spaceUnit="um">\n');
rng(2); sid = 0;
for t = 1:4
    if strcmp(kind, 'shuffled') && t == 3, fprintf(fid, '  <Track N_SPOTS="5">\n');
    else, fprintf(fid, '  <Track TRACK_ID="%d" N_SPOTS="5">\n', 10*t); end
    if t == 4, fprintf(fid, '  </Track>\n'); continue; end          % a track with no spots
    fr = randperm(9, 5) - 1;                                         % frames out of order in the file
    for i = 1:5
        sid = sid + 1; x = 3 + rand; y = 4 + rand;
        if strcmp(kind, 'canon')
            fprintf(fid, '    <Spot SPOT_ID="%d" FRAME="%d" T="%.6f" X="%.6f" Y="%.6f" Z="0.0"/>\n', sid, fr(i), fr(i)*0.0125, x, y);
        elseif t == 2 && i == 3
            fprintf(fid, '    <Spot FRAME="%d" X="%.6f" T="%.6f" Y="%.6f"/>\n', fr(i), x, fr(i)*0.0125, y);  % no SPOT_ID
        else
            fprintf(fid, '    <Spot Y="%.6f" X="%.6f" FRAME="%d" SPOT_ID="%d" T="%.6f" Z="0.0"/>\n', y, x, fr(i), sid, fr(i)*0.0125);
        end
    end
    fprintf(fid, '  </Track>\n');
end
fprintf(fid, '</Tracks>\n'); fclose(fid);
end

function [trkCols, frameInt, spotIDs, trackIDs] = dom_read(xmlPath, useFrame)
% the importer's xmlread path, as it was
xdoc = xmlread(xmlPath); root = xdoc.getDocumentElement();
frameInt = str2double(root.getAttribute('frameInterval')); if isnan(frameInt) || frameInt == 0, frameInt = 1; end
tn = xdoc.getElementsByTagName('Track'); nT = tn.getLength();
trkCols = cell(1, nT); spotIDs = cell(1, nT); trackIDs = nan(1, nT);
for ti = 0:nT-1
    t = tn.item(ti); trackIDs(ti+1) = str2double(t.getAttribute('TRACK_ID'));
    sn = t.getElementsByTagName('Spot'); k = sn.getLength();
    v = nan(k, 5);
    for si = 0:k-1
        s = sn.item(si);
        v(si+1, :) = [str2double(s.getAttribute('FRAME')), str2double(s.getAttribute('T')), ...
            str2double(s.getAttribute('X')), str2double(s.getAttribute('Y')), str2double(s.getAttribute('SPOT_ID'))];
    end
    [~, o] = sort(v(:,1)); v = v(o, :);
    if useFrame, tc = v(:,1); else, tc = v(:,2); end
    trkCols{ti+1} = [tc, v(:,3), v(:,4)]; spotIDs{ti+1} = v(:,5);
end
end

function make_cell(dir_, base, nTracks)
rng(sum(double(base)));
SPOT = 0; rows = [];
xml = fopen(fullfile(dir_, [base '_tracks.xml']), 'w');
fprintf(xml, '<?xml version="1.0" encoding="UTF-8"?>\n');
fprintf(xml, '<Tracks nTracks="%d" frameInterval="0.02" spaceUnit="um" timeUnit="s">\n', nTracks);
for t = 1:nTracks
    n = 8 + mod(7*t, 13); x = 5 + 2*rand; y = 5 + 2*rand; fr0 = randi(30);
    fprintf(xml, '  <Track TRACK_ID="%d" N_SPOTS="%d">\n', t, n);
    for i = 1:n
        th = 2*pi*rand; x = x + 0.05*cos(th); y = y + 0.05*sin(th);
        SPOT = SPOT + 1; fr = fr0 + i - 1 + (i > n/2);                 % one gap per track
        fprintf(xml, '    <Spot SPOT_ID="%d" FRAME="%d" T="%.6f" X="%.6f" Y="%.6f" Z="0.0"/>\n', SPOT, fr, fr*0.02, x, y);
        q = 100 + 10*rand;
        rows = [rows; t, SPOT, fr, fr*0.02, x, y, q, q, q*1.4, q*n, 0.3*rand, 0.05*rand]; %#ok<AGROW>
    end
    fprintf(xml, '  </Track>\n');
end
fprintf(xml, '</Tracks>\n'); fclose(xml);
T = array2table(rows, 'VariableNames', {'TRACK_ID','SPOT_ID','FRAME','T_s','X_um','Y_um','QUALITY', ...
    'MEAN_INTENSITY','MAX_INTENSITY','TOTAL_INTENSITY','MITO_DIST_UM','ER_DIST_UM'});
writetable(T, fullfile(dir_, [base '_spots.csv']));
end
