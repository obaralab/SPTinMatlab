function [rec, logs, err] = spt_curate_batch_cell(info, P)
%SPT_CURATE_BATCH_CELL  Tool 2's batch filter for ONE cell: read, measure, keep/reject, write.
%
% IN PLAIN WORDS
%   What "Run batch filter" does to each cell, as a plain function so the cells can run on parallel
%   workers. It reads the cell's tracks XML and spots CSV, re-applies the link cuts and the manual
%   keep/reject you made on that cell, measures every track and applies the thresholds (the same
%   spt_curate_ops steps the open cell uses), then writes the curated tracks XML, the spots CSV, the
%   track metrics and the filter log into the output folder. It never writes over the file it read.
%
% HOW TO CALL IT
%   [rec, logs, err] = spt_curate_batch_cell(info, P)
%
%   info  {xmlPath, csvPath, base, builtinXmlPath}   one row of track_viewer's file list
%   P     .outDir .exportSuffix .preserveCloud        where and how to write
%         .maxDv .maxDn .jumpOn .jumpUm               the absolute thresholds
%         .R .stat                                    crowding radius (um) and 'mean' | 'max'
%         .manualKeep .manualReject                   this cell's hand decisions (track ids)
%         .cuts                                       this cell's link cuts (struct, may be empty)
%
%   rec   the row for the HTML report ([] when the cell was skipped or failed)
%   logs  lines for the curation log, in order
%   err   '' or the error message (the cell failed; the others carry on)
rec = []; logs = {}; err = '';
xml_path = info{1}; csv_path = info{2}; base_nm = info{3}; blt_path = info{4};
out_dir = P.outDir; sfx = P.exportSuffix;
try
    % Load spots
    spots = readtable(csv_path,'TextType','string');
    spots = spots(~isnan(spots.SPOT_ID) & ~isnan(spots.FRAME),:);
    if ismember('TRACK_ID',spots.Properties.VariableNames)
        spots_j = removevars(spots,'TRACK_ID');
    else
        spots_j = spots;
    end
    spots_j.SPOT_ID = double(spots_j.SPOT_ID);
    spots_j.FRAME   = double(spots_j.FRAME);
    spots_j.X_um    = double(spots_j.X_um);
    spots_j.Y_um    = double(spots_j.Y_um);

    % The XML's tracks: which spot belongs to which track, and the root's attributes.
    [tids_b, sids_b, fi_val, rootAttr] = read_track_spots(xml_path);
    if isempty(tids_b) && rootAttr.nTracks == 0, return, end
    tdf_b = table(tids_b,sids_b,'VariableNames',{'TRACK_ID','SPOT_ID'});
    spots_t_b = outerjoin(tdf_b,spots_j,'Keys','SPOT_ID','MergeKeys',true,'Type','left');
    spots_t_b = spots_t_b(~isnan(spots_t_b.FRAME),:);
    spots_t_b = sortrows(spots_t_b,{'TRACK_ID','FRAME'});

    % Re-apply this cell's link cuts BEFORE the metrics, so the batch measures the repaired chains —
    % not the mislinked ones the tracker wrote. Without this a cut made by hand would be silently
    % undone by any batch run, the way manual keeps once were.
    cuts = P.cuts; ncut_b = numel(cuts);
    if ncut_b > 0
        spots_t_b = spt_curate_ops('cuts', spots_t_b, cuts);
        spots_t_b = sortrows(spots_t_b,{'TRACK_ID','FRAME'});
    end

    % Crowding + motion metrics — SAME function as the interactive filter, at the same radius and
    % statistic. The cloud is THIS cell's, built from the CSV just read: the crowding measure counts
    % every detection in the field, not only the tracked ones.
    okb_ = isfinite(spots_j.FRAME) & isfinite(spots_j.X_um) & isfinite(spots_j.Y_um);
    cloud_b = [spots_j.FRAME(okb_), spots_j.X_um(okb_), spots_j.Y_um(okb_)];
    tm_b        = spt_curate_ops('metrics', spots_t_b, cloud_b, P.R, P.stat);
    track_ids_b = tm_b.TRACK_ID;
    n_tb        = height(tm_b);
    mean_dn_b   = tm_b.mean_local_density;
    disp_var_b  = tm_b.disp_variance;

    % The SAME absolute thresholds the interactive Curate filter uses, so batch == what you saw on
    % the tuning cell...
    keep_mask  = spt_curate_ops('keep', tm_b, P.maxDv, P.maxDn, P.jumpOn, P.jumpUm);
    good_ids_b = track_ids_b(keep_mask);
    % ...then THIS cell's manual keep/reject on top. A batch run must never silently overrule a
    % decision the user made by hand.
    mk = P.manualKeep(:); mr = P.manualReject(:);
    nman_b = numel(mk) + numel(mr);
    if nman_b > 0
        good_ids_b = union(setdiff(good_ids_b, mr), intersect(mk, track_ids_b));
        good_ids_b = good_ids_b(:);
    end
    removed_ids_b = setdiff(track_ids_b, good_ids_b);

    % The filtered custom XML, under the SAME suffix the interactive export uses. Never over the
    % input: in Tool 2 the batch reads Tool 1's _tracks_filtered.xml, and with the out-dir box at its
    % default (that same tracks/ folder) a hardcoded name once wrote straight back over it.
    xmlOut = fullfile(out_dir,[base_nm '_tracks_' sfx '.xml']);
    if spt_curate_ops('samefile', xmlOut, xml_path)
        logs{end+1} = sprintf('   %s: SKIPPED — output would overwrite the input (%s).', base_nm, xmlOut);
        return
    end
    fid_x = fopen(xmlOut,'w');
    fprintf(fid_x,'<?xml version="1.0" encoding="UTF-8"?>\n');
    % The input's pages and time origin go on the curated root too, and each spot keeps the time
    % Tool 1 wrote for it (T_s): FRAME x dt put a colour that started one page late back at t = 0.
    TB = spt_time_base('resolve', xml_path); TB.dt_s = fi_val;
    fprintf(fid_x,'<Tracks nTracks="%d" frameInterval="%.6f" spaceUnit="%s" timeUnit="%s"%s>\n',...
        numel(good_ids_b), fi_val, rootAttr.spaceUnit, rootAttr.timeUnit, spt_time_base('attrs', TB));
    % Emitted from the (cut-aware) spot table, not from the input file: after a link cut the kept
    % ids include minted fragment ids that match no <Track> there, so copying tracks across would
    % drop every repaired track without a word. One sort, then contiguous blocks per track.
    kt = spots_t_b(ismember(spots_t_b.TRACK_ID, good_ids_b), {'TRACK_ID','SPOT_ID','FRAME','X_um','Y_um'});
    kt.T = spt_time_base('time', TB, double(kt.FRAME));
    if ismember('T_s', spots_t_b.Properties.VariableNames)
        ts = double(spots_t_b.T_s(ismember(spots_t_b.TRACK_ID, good_ids_b)));
        kt.T(isfinite(ts)) = ts(isfinite(ts));
    end
    kt = sortrows(kt, {'TRACK_ID','FRAME'});
    [ut, ia] = unique(kt.TRACK_ID, 'stable'); ib = [ia(2:end)-1; height(kt)];
    pos = containers.Map('KeyType','double','ValueType','double');
    for q = 1:numel(ut), pos(ut(q)) = q; end
    for gi = 1:numel(good_ids_b)
        if ~isKey(pos, good_ids_b(gi)), continue, end
        q = pos(good_ids_b(gi)); r = ia(q):ib(q);
        fprintf(fid_x,'  <Track TRACK_ID="%d" N_SPOTS="%d">\n', good_ids_b(gi), numel(r));
        fprintf(fid_x,'    <Spot SPOT_ID="%d" FRAME="%d" T="%.6f" X="%.6f" Y="%.6f" Z="0.0"/>\n',...
            [kt.SPOT_ID(r), kt.FRAME(r), kt.T(r), kt.X_um(r), kt.Y_um(r)].');
        fprintf(fid_x,'  </Track>\n');
    end
    fprintf(fid_x,'</Tracks>\n'); fclose(fid_x);

    % Builtin XML if available. Its <particle> nodes are matched to tracks BY POSITION, so a link
    % cut (which changes the track count) invalidates the mapping — skip rather than write a
    % mis-assigned file.
    if ncut_b > 0 && ~isempty(blt_path) && isfile(blt_path)
        logs{end+1} = sprintf('   %s: builtin XML skipped — %d link cut(s) change the particle order.', base_nm, ncut_b);
    elseif ~isempty(blt_path) && isfile(blt_path)
        logs = [logs, write_builtin(blt_path, track_ids_b, good_ids_b, ...
            fullfile(out_dir,[base_nm '_tracks_builtin_' sfx '.xml']), base_nm)];
    end

    % Spots CSV + track metrics — the same set the interactive export writes, so TrackImporter_direct
    % finds the _spots_<suffix>.csv it pairs with the XML (intensities, MITO_DIST_UM, ER_DIST_UM).
    spotsOut_b = fullfile(out_dir,[base_nm '_spots_' sfx '.csv']);
    if spt_curate_ops('samefile', spotsOut_b, csv_path)
        logs{end+1} = sprintf('   %s: spots CSV skipped — would overwrite the input.', base_nm);
    elseif P.preserveCloud
        spt_curate_ops('cloud', csv_path, good_ids_b, spotsOut_b);   % every detection, TRACK_ID blanked
    else
        sk = spots_t_b(ismember(spots_t_b.TRACK_ID, good_ids_b),:);
        sk = removevars(sk, intersect({'LOCAL_DENSITY'}, sk.Properties.VariableNames));
        writetable(sk, spotsOut_b);
    end
    tmk = tm_b; tmk.KEEP = ismember(tmk.TRACK_ID, good_ids_b);
    writetable(tmk, fullfile(out_dir,[base_nm '_track_metrics.csv']));

    % Filter log CSV (the thresholds are the absolute cutoffs applied to all files)
    st_b = repmat({'kept'}, n_tb, 1); st_b(~ismember(track_ids_b, good_ids_b)) = {'removed'};
    fid_l = fopen(fullfile(out_dir,[base_nm '_filter_log.csv']),'w');
    fprintf(fid_l,'track_id,status,max_disp_var,max_density,disp_variance,local_density\n');
    for ti2 = 1:n_tb
        fprintf(fid_l,'%d,%s,%.4f,%.1f,%.4f,%.1f\n', track_ids_b(ti2), st_b{ti2}, P.maxDv, P.maxDn, ...
            disp_var_b(ti2), mean_dn_b(ti2));
    end
    fclose(fid_l);

    % The row for the HTML report
    rec = struct('base', base_nm, 'n_total', n_tb, 'n_kept', numel(good_ids_b), ...
        'n_removed', numel(removed_ids_b), ...
        'med_dv_all', median(disp_var_b,'omitnan'), 'med_dv_kept', median(disp_var_b(keep_mask),'omitnan'), ...
        'med_dn_all', median(mean_dn_b,'omitnan'), 'med_dn_kept', median(mean_dn_b(keep_mask),'omitnan'), ...
        'removed_ids', removed_ids_b');
    logs{end+1} = sprintf('   %s · %d -> %d kept (%d rejected)%s%s', base_nm, n_tb, numel(good_ids_b), ...
        numel(removed_ids_b), tern(nman_b>0, sprintf(' · %d manual', nman_b), ''), ...
        tern(ncut_b>0, sprintf(' · %d cut', ncut_b), ''));
catch ME
    rec = []; err = ME.message;
    logs{end+1} = sprintf('   %s: ERROR — %s', base_nm, ME.message);
end
end

% -------------------------------------------------------------------------------------------------
function [tids, sids, fi, A] = read_track_spots(xmlPath)
% One row per <Spot>: its track's TRACK_ID and its SPOT_ID. Read as text (spt_read_tracks_xml,
% ~30x faster than xmlread on a large cell); xmlread if the text reader does not recognise the file.
A = struct('spaceUnit', '', 'timeUnit', '', 'nTracks', 0);
try
    [trk, fi, spotIDs, trackIDs] = spt_read_tracks_xml(xmlPath, true);
    n = cellfun(@numel, spotIDs);
    % (:) because repelem of ONE id is a row: a cell with a single track then failed to make the
    % TRACK_ID/SPOT_ID table ("All table variables must have the same number of rows").
    tids = reshape(repelem(trackIDs(:), n(:)), [], 1); sids = vertcat(spotIDs{:});
    if isempty(sids), sids = zeros(0,1); tids = zeros(0,1); end
    A.nTracks = numel(trk);
    fid = fopen(xmlPath, 'r'); head = fread(fid, [1 8192], '*char'); fclose(fid);
    root = regexp(head, '<Tracks(?=[\s/>])[^>]*>', 'match', 'once');
    A.spaceUnit = attr(root, 'spaceUnit'); A.timeUnit = attr(root, 'timeUnit');
    return
catch
end
xdoc = xmlread(xmlPath); root = xdoc.getDocumentElement();
fi = str2double(root.getAttribute('frameInterval')); if isnan(fi) || fi == 0, fi = 1; end
A.spaceUnit = char(root.getAttribute('spaceUnit')); A.timeUnit = char(root.getAttribute('timeUnit'));
tn = xdoc.getElementsByTagName('Track'); A.nTracks = tn.getLength();
tids = []; sids = [];
for ti = 0:tn.getLength()-1
    t = tn.item(ti); tid = str2double(t.getAttribute('TRACK_ID'));
    sn = t.getElementsByTagName('Spot'); k = sn.getLength();
    s = zeros(k, 1);
    for si = 0:k-1, s(si+1) = str2double(sn.item(si).getAttribute('SPOT_ID')); end
    tids = [tids; repmat(tid, k, 1)]; sids = [sids; s]; %#ok<AGROW>
end
end

function v = attr(tag, name)
v = '';
t = regexp(tag, ['\s' name '="([^"]*)"'], 'tokens', 'once');
if ~isempty(t), v = t{1}; end
end

function logs = write_builtin(blt_path, track_ids_b, good_ids_b, bltOut, base_nm)
logs = {};
if spt_curate_ops('samefile', bltOut, blt_path)
    logs{end+1} = sprintf('   %s: builtin XML skipped — would overwrite the input.', base_nm);
    return
end
blt_doc  = xmlread(blt_path);
blt_root = blt_doc.getDocumentElement();
parts_b  = blt_doc.getElementsByTagName('particle');
sorted_all_b = sort(track_ids_b);
fid_b2 = fopen(bltOut,'w');
fprintf(fid_b2,'<?xml version="1.0" encoding="UTF-8"?>\n');
fprintf(fid_b2,'<Tracks nTracks="%d" spaceUnits="%s" frameInterval="%s" timeUnits="%s">\n',...
    numel(good_ids_b), char(blt_root.getAttribute('spaceUnits')), ...
    char(blt_root.getAttribute('frameInterval')), char(blt_root.getAttribute('timeUnits')));
for pi = 0:parts_b.getLength()-1
    if pi >= numel(sorted_all_b), break, end
    if ~ismember(sorted_all_b(pi+1), good_ids_b), continue, end
    part_b = parts_b.item(pi);
    dets_b = part_b.getElementsByTagName('detection');
    fprintf(fid_b2,'  <particle nSpots="%d">\n', dets_b.getLength());
    for di = 0:dets_b.getLength()-1
        det_b = dets_b.item(di);
        fprintf(fid_b2,'    <detection t="%s" x="%s" y="%s" z="%s"/>\n',...
            char(det_b.getAttribute('t')), char(det_b.getAttribute('x')),...
            char(det_b.getAttribute('y')), char(det_b.getAttribute('z')));
    end
    fprintf(fid_b2,'  </particle>\n');
end
fprintf(fid_b2,'</Tracks>\n'); fclose(fid_b2);
end

function y = tern(c, a, b), if c, y = a; else, y = b; end, end
