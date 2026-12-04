function varargout = spt_curate_ops(op, varargin)
%SPT_CURATE_OPS  Tool 2's per-cell curation steps, as plain functions both the app and the batch call.
%
% IN PLAIN WORDS
%   The steps that decide which tracks of a cell Tool 2 keeps: measure every track (crowding,
%   step spread, largest jump), re-apply the cell's link cuts, apply the thresholds, and write the
%   spots CSV with the whole localization cloud kept. track_viewer calls these for the cell you have
%   open, and spt_curate_batch_cell calls the SAME ones for every cell in a batch, on parallel workers.
%   One copy of each step means a batch keeps exactly the tracks you saw kept on the tuning cell.
%
% HOW TO CALL IT
%   tm   = spt_curate_ops('metrics', spots_t, cloud, R, stat)    % one row per track
%   T    = spt_curate_ops('cuts', T, cuts)                       % TRACK_ID with the link cuts made
%   keep = spt_curate_ops('keep', tm, maxDv, maxDn, jumpOn, jumpUm)
%          spt_curate_ops('cloud', inCsv, keptIds, outCsv)       % every detection, TRACK_ID blank if dropped
%   tf   = spt_curate_ops('samefile', a, b)                      % would writing a destroy b?
%
% -------------------------------------------------------------------------------------------------
% DETAILS
% -------------------------------------------------------------------------------------------------
% 'metrics'  spots_t: a table with TRACK_ID, FRAME, X_um, Y_um, QUALITY (one row per tracked spot).
%            cloud: [frame x y] of EVERY detection in the cell (the crowding is counted against it;
%            [] counts the tracked spots only). R: crowding radius, um. stat: 'mean' (time-averaged
%            crowding over the track) or 'max' (its worst frame).
%            tm columns: TRACK_ID n_spots x_mean y_mean frame_start frame_end mean_quality
%            mean_local_density disp_variance max_step_um confinement.
% 'cuts'     cuts: struct array with .afterSpotId (the link LEAVING that spot is cut) and .newId
%            (the id the rest of the chain takes). An uncut track keeps its original id.
% 'keep'     the absolute thresholds: disp_variance <= maxDv, mean_local_density <= maxDn, and,
%            when jumpOn, max_step_um <= jumpUm. NaN passes (a one-spot track has no steps).
switch lower(op)
    case 'metrics',  varargout{1} = track_metrics(varargin{:});
    case 'cuts',     varargout{1} = apply_cuts(varargin{:});
    case 'keep',     varargout{1} = keep_mask(varargin{:});
    case 'cloud',    export_cloud(varargin{:});
    case 'samefile', varargout{1} = same_file(varargin{:});
    otherwise, error('spt_curate_ops:op', 'Unknown op "%s"', op);
end
end

% -------------------------------------------------------------------------------------------------
function tm = track_metrics(spots_t, cloud, R, stat)
% Per-spot local density: how many OTHER detections share this spot's frame within radius R.
%
% Two things used to make this metric nearly useless, both measured on the WithER cell:
%   · R was the LINKING radius (0.8 µm). At that radius 73% of tracks had a max density of 0
%     and the largest value in the whole cell was 2 — the filter could only ever say 0, 1 or 2,
%     which is why one slider position kept 838 tracks and the next kept 835. R is now its own
%     spinner, defaulting to 2 µm, where the same cell spreads over 0-8.
%   · Only TRACKED spots were counted. The cell holds 220,401 detections but only 73,994 in
%     surviving tracks, so two thirds of what you can see in the field of view — every blink,
%     every spot too short-lived to track — was invisible to the crowding measure. It now
%     counts the whole localization cloud.
%
% Per track the statistic is selectable, because MAX and MEAN answer different questions:
%   max  — the worst single frame. "Did this track ever risk a mislinkage?" Saturates: on the
%          reference cell the median max is 2 for every track-length class, so it separates
%          poorly.
%   mean — time-averaged over the track's own lifetime. "Is this track sitting in a crowded
%          REGION?" This is the one that discriminates (median 0.62 / 0.54 / 0.36 across
%          short / mid / long tracks) and the one to use to avoid crowded regions.
% Plus displacement variance, the max single-step jump, and confinement.
%
% The cloud is passed in, never read from the app: the batch measures cells that are NOT the one
% open, and reading the open cell's cloud would score every cell in the run against its field.
if ~isempty(cloud)
    CF = cloud(:,1); CX = cloud(:,2); CY = cloud(:,3);
else
    CF = spots_t.FRAME; CX = spots_t.X_um; CY = spots_t.Y_um;
end
spots_t.LOCAL_DENSITY = local_density(spots_t.FRAME, spots_t.X_um, spots_t.Y_um, CF, CX, CY, R);

% ONE sort, then walk contiguous per-track blocks of plain numeric arrays. (A per-track
% sortrows(spots_t(spots_t.TRACK_ID==id,:)) costs 9.9 s on a 12,556-track cell; this ~0.05 s.)
spots_t = sortrows(spots_t, {'TRACK_ID','FRAME'});
tidv = spots_t.TRACK_ID;
[track_ids, ia] = unique(tidv, 'stable');           % sorted, so ia are the block starts
n_t = numel(track_ids);
st_ = ia(:); en_ = [st_(2:end)-1; numel(tidv)];
X = spots_t.X_um; Y = spots_t.Y_um; F = spots_t.FRAME;
Q = spots_t.QUALITY; LD = spots_t.LOCAL_DENSITY;
useMax = strcmp(stat, 'max');
TRACK_ID=track_ids; n_spots=zeros(n_t,1); x_mean=zeros(n_t,1); y_mean=zeros(n_t,1);
frame_start=zeros(n_t,1); frame_end=zeros(n_t,1); mean_quality=zeros(n_t,1);
mean_local_density=zeros(n_t,1);
disp_variance=nan(n_t,1); max_step_um=nan(n_t,1); confinement=nan(n_t,1);
for ti=1:n_t
    r = st_(ti):en_(ti);
    xs = X(r); ys = Y(r); fs = F(r);
    n_spots(ti)=numel(r); x_mean(ti)=mean(xs); y_mean(ti)=mean(ys);
    frame_start(ti)=min(fs); frame_end(ti)=max(fs);
    mean_quality(ti)=mean(Q(r),'omitnan');
    if useMax
        mean_local_density(ti) = max(LD(r),[],'omitnan');   % worst single frame
    else
        mean_local_density(ti) = mean(LD(r),'omitnan');     % time-averaged crowding
    end
    if numel(r)>=2
        dx=diff(xs); dy=diff(ys); d=sqrt(dx.^2+dy.^2);
        disp_variance(ti)=var(d); max_step_um(ti)=max(d);
        e2e=sqrt((xs(end)-xs(1))^2+(ys(end)-ys(1))^2); pl=sum(d);
        if pl>0, confinement(ti)=e2e/pl; end
    end
end
tm = table(TRACK_ID,n_spots,x_mean,y_mean,frame_start,frame_end,mean_quality, ...
    mean_local_density,disp_variance,max_step_um,confinement);
end

function d = local_density(tf, tx, ty, cf, cx, cy, R)
% Neighbours within R, in the same frame, for every spot in (tf,tx,ty), counted against the
% cloud (cf,cx,cy). Both sides are bucketed by frame once and walked together — the previous
% version ran find(FRAME==f) inside a loop over frames, which is O(frames x spots) and on this
% cell alone was 5,981 x 73,994 element comparisons before any distance was computed.
d = zeros(numel(tf),1);
if isempty(tf) || isempty(cf), return; end
[cfs, oc] = sort(cf(:)); cxs = cx(oc); cys = cy(oc);
cs = [1; find(diff(cfs))+1]; ce = [cs(2:end)-1; numel(cfs)]; cfr = cfs(cs);
[tfs, ot] = sort(tf(:)); txs = tx(ot); tys = ty(ot);
ts = [1; find(diff(tfs))+1]; te = [ts(2:end)-1; numel(tfs)]; tfr = tfs(ts);
[hit, loc] = ismember(tfr, cfr);
ds = zeros(numel(tfs),1);
for g = 1:numel(tfr)
    if ~hit(g), continue; end
    ti = ts(g):te(g); ci = cs(loc(g)):ce(loc(g));
    if numel(ci) < 2, continue; end
    D = pdist2([txs(ti) tys(ti)], [cxs(ci) cys(ci)]);
    % every tracked spot is itself in the cloud, so one of those distances is its own zero
    ds(ti) = max(sum(D <= R, 2) - 1, 0);
end
d(ot) = ds;
end

% -------------------------------------------------------------------------------------------------
function T = apply_cuts(T, cuts)
% Rebuild TRACK_ID from the ORIGINAL ids plus a cut list. Walk each original chain in frame
% order and switch to the minted id every time we leave a cut spot; a fragment that is itself
% cut again simply switches twice, so nested cuts need no special case. An uncut track keeps
% its original id exactly, which is what lets a manual override on it survive a cut made
% elsewhere in the cell.
if ~ismember('ORIG_TRACK_ID', T.Properties.VariableNames)
    T.ORIG_TRACK_ID = T.TRACK_ID;         % batch tables arrive with only the tracker's ids
end
if isempty(cuts), T.TRACK_ID = T.ORIG_TRACK_ID; return; end
T = sortrows(T, {'ORIG_TRACK_ID','FRAME'});
cutAfter = [cuts.afterSpotId]; cutNew = [cuts.newId];
% Read the chain boundary from ORIG (untouched) and write into a SEPARATE vector. Testing
% out(i)~=out(i-1) instead would compare against a value this loop had already overwritten:
% one spot past a cut the two look equal, and one spot after that the original id reappears
% and resets cur — so exactly one localization moved to the new fragment.
orig = T.ORIG_TRACK_ID; sid = T.SPOT_ID;
out = orig; cur = orig(1);
for i = 1:numel(orig)
    if i > 1 && orig(i) ~= orig(i-1), cur = orig(i); end  % new original chain
    out(i) = cur;
    j = find(cutAfter == sid(i), 1);
    if ~isempty(j), cur = cutNew(j); end                  % the link LEAVING this spot is cut
end
T.TRACK_ID = out;
end

% -------------------------------------------------------------------------------------------------
function keep = keep_mask(tm, maxDv, maxDn, jumpOn, jumpUm)
% The single source of truth for the keep/reject decision from the absolute thresholds.
keep = true(height(tm),1);
keep = keep & (isnan(tm.disp_variance)      | tm.disp_variance      <= maxDv);
keep = keep & (isnan(tm.mean_local_density) | tm.mean_local_density <= maxDn);
if jumpOn && ismember('max_step_um', tm.Properties.VariableNames)
    keep = keep & (isnan(tm.max_step_um) | tm.max_step_um <= jumpUm);
end
end

% -------------------------------------------------------------------------------------------------
function export_cloud(inCsv, good_ids, outCsv)
% Write EVERY detection from inCsv, keeping TRACK_ID only for tracks in good_ids (blank for
% dropped / untracked) — preserves the localization cloud (Tool 1's "all detections" rule).
T = readtable(inCsv);
if ~ismember('TRACK_ID', T.Properties.VariableNames)
    copyfile(inCsv, outCsv); return;
end
tid = T.TRACK_ID; if ~isnumeric(tid), tid = str2double(string(tid)); end
keep = ismember(tid, good_ids);
s = strings(height(T),1); s(keep) = string(tid(keep));   % kept -> id; others -> "" (blank)
T.TRACK_ID = s;
writetable(T, outCsv);
end

% -------------------------------------------------------------------------------------------------
function tf = same_file(a, b)
% Would writing to `a` destroy `b`? Compares the two paths as the filesystem sees them, so a
% relative out-dir, a trailing slash or a symlinked tracks/ folder cannot slip a write past
% the check. Used to refuse any export that would land on the file it just read.
tf = false;
if isempty(a) || isempty(b), return; end
tf = strcmp(canon(a), canon(b));
end

function p = canon(p)
% Resolve to an absolute, symlink-free path. The file need not exist yet (the output usually
% does not), so resolve the FOLDER — which does — and re-attach the name.
[d,n,e] = fileparts(char(p));
if isempty(d), d = pwd; end
try
    r = char(java.io.File(d).getCanonicalPath());
    if ~isempty(r), d = r; end
catch
    % no JVM (-nojvm / headless): fall back to the un-resolved absolute path
    if ~(startsWith(d, filesep) || ~isempty(regexp(d, '^[A-Za-z]:[\\/]', 'once'))), d = fullfile(pwd, d); end
end
p = fullfile(d, [n e]);
end
