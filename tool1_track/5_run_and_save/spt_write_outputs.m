function [csvPath, xmlPath] = spt_write_outputs(R, tracksDir)
%SPT_WRITE_OUTPUTS  Write <base>_spots.csv (ALL detections) + <base>_tracks.xml (tracks).
%
% IN PLAIN WORDS
%   Saves the result of spt_process_cell as the two files every later tool reads:
%     <name>_spots.csv   one row per spot (tracked or not): track, frame, time, position (um), ...
%     <name>_tracks.xml  which spots make up each track
%   Positions are converted from pixels (1-based) to um measured from the image corner.
%
% HOW TO CALL IT
%   [csvPath, xmlPath] = spt_write_outputs(R, tracksFolder)
%
% EXAMPLE
%   R = spt_process_cell(cel, prm);
%   spt_write_outputs(R, 'myproject/tracks');
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   [csvPath, xmlPath] = spt_write_outputs(R, tracksDir)
%
% R = output of spt_process_cell. The schema matches ERAware / TrackImporter_direct exactly, so the
% analysis app reads these unchanged:
%   _spots.csv : TRACK_ID,SPOT_ID,FRAME,T_s,X_um,Y_um,QUALITY,MEAN_INTENSITY,MAX_INTENSITY,
%                TOTAL_INTENSITY,MITO_DIST_UM  — one row PER DETECTION (TRACK_ID blank when untracked).
%   _tracks.xml: <Tracks nTracks= frameInterval= spaceUnit="um" timeUnit="s"><Track TRACK_ID>
%                <Spot FRAME T X Y Z SPOT_ID/> ...  — X/Y in µm, SPOT_ID shared with the CSV.
% X_um/Y_um use a 0-based pixel origin ((x-1)*px) to match ERAware's coordinate convention.
if ~isfolder(tracksDir), mkdir(tracksDir); end
% The channel token, and the time ORIGIN. A second tracked colour writes beside the first instead of
% over it (spt_channel_stem), and t0 is written into the times rather than assumed to be zero: an
% interleaved colour on the even pages begins one page interval after the odd one, and T = FRAME*dt
% said otherwise. A single-colour cell has key '' and t0 0, so its files are byte-for-byte what they
% were before this existed.
px = R.pxUm; dt = R.dtS;
base = spt_channel_stem(R.base, getf_(R,'chKey',''));
t0 = getf_(R,'t0_s', 0); if ~isfinite(t0), t0 = 0; end
% Real frame times, when the run had a frame-times file (spt_frame_times): T is then each frame's own
% time, not FRAME x dt. FRAME stays the frame number, and frameInterval the median interval.
tOf = @(f) t0 + f * dt;
if isfield(R, 'tFrame_s') && ~isempty(R.tFrame_s), tF = R.tFrame_s(:); tOf = @(f) tF(f + 1); end

% ---- spots CSV (every detection) ----
csvPath = fullfile(tracksDir, [base '_spots.csv']);
fid = fopen(csvPath, 'w');
if fid < 0, error('spt_write_outputs:csv','cannot write %s', csvPath); end
c = onCleanup(@() fclose(fid));
% LINK_MARGIN only from the motion linker (spt_track_mc): how much better the link INTO this spot was
% than its best alternative, in the linker's cost units (0 = ambiguous; blank for a track's first
% spot). Files from the default linker keep the 14 columns above, byte for byte.
hasMargin = isfield(R,'linkMargin') && numel(R.linkMargin) == numel(R.spotId);
% GEO_STEP_UM, GEO_DIM only from an ER-geodesic run (spt_geo_steps): the length ALONG the ER of the
% link into this spot, um, and 1 if that step ran along a tubule (use <step^2> = 2*D*dt + 2*sigma^2)
% or 2 if not (4*D*dt + 4*sigma^2). Blank for a track's first spot and where no ER path was found.
hasGeo = isfield(R,'geoStepUm') && numel(R.geoStepUm) == numel(R.spotId);
fprintf(fid, ['TRACK_ID,SPOT_ID,FRAME,T_s,X_um,Y_um,QUALITY,' ...
    'MEAN_INTENSITY,MAX_INTENSITY,TOTAL_INTENSITY,MITO_DIST_UM,ER_DIST_UM,ELONGATION,ORIENT_DEG%s%s\n'], ...
    tern_(hasMargin, ',LINK_MARGIN', ''), tern_(hasGeo, ',GEO_STEP_UM,GEO_DIM', ''));
hasEr    = isfield(R,'er')    && numel(R.er)    == numel(R.spotId);
hasShape = isfield(R,'elong') && numel(R.elong) == numel(R.spotId);
for i = 1:numel(R.spotId)
    if isnan(R.trackId(i)), tidStr = ''; else, tidStr = sprintf('%d', R.trackId(i)); end
    if isnan(R.mito(i)),    mdStr  = ''; else, mdStr  = sprintf('%.4f', R.mito(i)); end
    if ~hasEr || isnan(R.er(i)), erStr = ''; else, erStr = sprintf('%.4f', R.er(i)); end
    if hasShape, elStr = sprintf('%.3f', R.elong(i)); orStr = sprintf('%.1f', R.orient(i)); else, elStr = ''; orStr = ''; end
    mgStr = '';
    if hasMargin
        if isnan(R.linkMargin(i)), mgStr = ','; else, mgStr = sprintf(',%.3f', R.linkMargin(i)); end
    end
    if hasGeo
        if isnan(R.geoStepUm(i)), mgStr = [mgStr ',,']; else, mgStr = sprintf('%s,%.4f,%d', mgStr, R.geoStepUm(i), R.geoDim(i)); end %#ok<AGROW>
    end
    fprintf(fid, '%s,%d,%d,%.6f,%.4f,%.4f,%.4f,%.2f,%.2f,%.1f,%s,%s,%s,%s%s\n', ...
        tidStr, R.spotId(i), R.frame(i), tOf(R.frame(i)), ...
        (R.x(i)-1)*px, (R.y(i)-1)*px, R.q(i), R.mean(i), R.max(i), R.total(i), mdStr, erStr, elStr, orStr, mgStr);
end
clear c   % close CSV

% ---- tracks XML (shared SPOT_IDs) ----
xmlPath = fullfile(tracksDir, [base '_tracks.xml']);
rowOf = containers.Map('KeyType','double','ValueType','double');
for i = 1:numel(R.spotId), rowOf(R.spotId(i)) = i; end
fid = fopen(xmlPath, 'w');
if fid < 0, error('spt_write_outputs:xml','cannot write %s', xmlPath); end
c2 = onCleanup(@() fclose(fid));
fprintf(fid, '<?xml version="1.0" encoding="UTF-8"?>\n');
% The root says which pages this colour is and when it started. spt_time_base reads it back and the
% filtered and curated files copy it, so every later file can still say which page a frame was.
TB = spt_time_base('from', struct('t0_s', t0, 'chKey', getf_(R,'chKey',''), ...
    'frameStride', getf_(R,'frameStride',1), 'frameOffset', getf_(R,'frameOffset',0), 'nFrames', getf_(R,'nFrames',NaN)));
TB.times = tern_(isfield(R, 'tFrame_s') && ~isempty(R.tFrame_s), 'file', 'uniform');
fprintf(fid, '<Tracks nTracks="%d" frameInterval="%.6g" spaceUnit="um" timeUnit="s"%s>\n', ...
    numel(R.xmlTracks), dt, spt_time_base('attrs', TB));
for k = 1:numel(R.xmlTracks)
    T = R.xmlTracks{k};
    fprintf(fid, '  <Track TRACK_ID="%d">\n', T.tid);
    for s = 1:numel(T.spotIds)
        i = rowOf(T.spotIds(s));
        fprintf(fid, '    <Spot FRAME="%d" T="%.6f" X="%.6f" Y="%.6f" Z="0.0" SPOT_ID="%d"/>\n', ...
            R.frame(i), tOf(R.frame(i)), (R.x(i)-1)*px, (R.y(i)-1)*px, R.spotId(i));
    end
    fprintf(fid, '  </Track>\n');
end
fprintf(fid, '</Tracks>\n');
end

function v = getf_(s,f,d), if isstruct(s)&&isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
function y = tern_(c, a, b), if c, y = a; else, y = b; end, end
