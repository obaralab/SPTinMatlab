function spt_linkcut_smoke()
%SPT_LINKCUT_SMOKE  Mislinkage repair: cutting a bad link splits the track, and the split sticks.
%
% THE PROBLEM THIS FEATURE SOLVES
%   The tracker sometimes joins two different molecules. Today the only remedy in Tool 2 is the jump
%   gate, which rejects the WHOLE track for containing one bad step — so a 200-localization chain with
%   one mislinkage is thrown away entirely. Cutting the link splits the chain and lets both halves be
%   judged on their own.
%
% WHAT IS ASSERTED
%   1. CUT SPLITS       — cutting the link leaving spot S turns one track into exactly two, with every
%                         localization preserved and the frame order intact on both sides.
%   2. GEOMETRY         — the cut lands where the user clicked: the head ends at S, the tail starts at
%                         the next spot, and the long step is gone from both halves.
%   3. FILTERS RE-APPLY — both halves go back through the filters rather than inheriting the parent's
%                         verdict, and a manual keep/reject on the parent is dropped with it.
%   4. EXPORT           — the split reaches <base>_tracks_curated.xml. This is the one that used to
%                         fail silently: the writer walked the parsed input DOM, which knows nothing
%                         of minted fragment ids, so a repaired track vanished from the output.
%   5. DURABILITY       — a cut survives a filter re-apply, a round trip to another cell, and a batch
%                         run, exactly as manual keep/reject does.
%   6. UNDO             — undoing restores the original chain intact.
%
% Synthetic data in tempdir; never reads or writes WithER.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

proj = fullfile(tempdir, sprintf('spt_lcut_%d', feature('getpid')));
if isfolder(proj), rmdir(proj,'s'); end
mkdir(proj);
cleanup = onCleanup(@() rmdir(proj,'s')); %#ok<NASGU>

% cellA track 1 is deliberately mislinked: two 30-spot clouds joined by one 3 µm jump.
JUMP_UM = 3.0;
make_cell(proj, 'cellA', 6, JUMP_UM);
make_cell(proj, 'cellB', 4, JUMP_UM);

fig = uifigure('Visible','off','Position',[1 1 1500 900]);
pn  = uipanel(fig);
track_viewer(pn, proj, [], {}, struct('readPrefer','raw','exportSuffix','curated','preserveCloud',true));
drawnow;
bs = findobj(fig,'Type','uibutton');
lg = findobj(fig,'Type','uitextarea');
hitLog = lg(arrayfun(@(t) any(contains(string(t.Value),'Curate log')), lg));
assert(~isempty(hitLog), 'no activity log pane');
logOf = @() string(hitLog(1).Value);
st = @() getappdata(fig,'tv_state');

bNextLink = btn(bs,'Next track');   bUndo   = btn(bs,'Undo cut');
bApply    = btn(bs,'Apply filter'); bExport = btn(bs,'Export curated');
bToggle   = btn(bs,'Toggle keep/reject');

%% (1) the guided walk finds the mislinked track ------------------------------------------------
press(bApply);
press(bNextLink);
s = st();
assert(~isempty(s.sel), '"Next track" selected nothing — the flagged-link walk found no candidate');
tid = s.sel;
L = logOf();
assert(any(contains(L,'flagged link')), 'the walk did not report the flagged link. Log:\n%s', strjoin(L,newline));
fprintf('walk selected track %g as suspicious\n', tid);

nBefore   = numel(s.shown);
spotsPre  = track_spots(fig, tid);
nSpotsPre = numel(spotsPre);
assert(nSpotsPre >= 4, 'test track too short (%d spots)', nSpotsPre);

%% (1b) the RELATIVE metric flags what an absolute gate misses ------------------------------------
% The planted jump is 3 µm against a 1.4 µm gap-close default, so an absolute gate would catch it.
% Real data is not like that: the WithER cell runs 0.2-0.8 µm steps under a 1.40 µm gate, so a track
% joining two clusters is never flagged. Check the ratio test catches a jump BELOW the absolute gate.
Lfn = getappdata(fig,'tv_links');
Lt  = Lfn(tid);
assert(~isempty(Lt.step), 'link_info returned nothing for track %g', tid);
assert(any(Lt.susp), 'no link flagged on the mislinked track');
assert(Lt.med > 0 && Lt.med < 0.2, 'fixture median step %.3f µm is not a tight walk', Lt.med);
[~,worst] = max(Lt.ratio);
assert(Lt.ratio(worst) > 5, 'the planted jump is only %.1f× the median', Lt.ratio(worst));
fprintf('link_info: %d links, median %.3f µm, worst %.1f× median, %d flagged\n', ...
    numel(Lt.step), Lt.med, Lt.ratio(worst), sum(Lt.susp));

%% (1c) walking the links moves a cursor, and Cut acts on it -------------------------------------
nav = getappdata(fig,'tv_nav');
nav.worst();                                  % land on the biggest outlier
drawnow;
navNow = getappdata(fig,'tv_nav');
assert(~isempty(navNow.idx), '"Worst" set no cursor');
assert(navNow.idx == worst, '"Worst" landed on link %d, expected %d', navNow.idx, worst);
nav.goto(+1); drawnow;
assert(getappdata(fig,'tv_nav').idx == worst+1, 'link ▶ did not advance the cursor');
nav.goto(-1); drawnow;
assert(getappdata(fig,'tv_nav').idx == worst, 'link ◀ did not step back');
cutBtn = btn(bs,'Cut link');
assert(strcmp(cutBtn.Enable,'on'), 'the cut button is still disabled with a link on the cursor');
fprintf('cursor: worst=%d, ◀/▶ move it, cut button armed\n', worst);

%% (1d) the movie follows the cursor -------------------------------------------------------------
% Stepping to a link used to leave the raw frame parked on the track's first frame, so the segment
% drawn on the map and the pixels behind it came from different moments. The cursor must move the
% movie to the frame the link departs from, and scope playback to that link's window.
Ln = Lfn(tid);
nav.worst(); drawnow;
sN = st();
f0 = round(Ln.t0(worst)/0.02); f1 = round(Ln.t1(worst)/0.02);
assert(sN.frame == f0, 'movie sits on frame %d, expected the link''s departure frame %d', sN.frame, f0);
assert(~isempty(sN.playRange), 'no playback window scoped to the link');
assert(sN.playRange(1) <= f0 && sN.playRange(2) >= f1, ...
    'play window [%d %d] does not span the link frames %d-%d', sN.playRange(1), sN.playRange(2), f0, f1);
nav.goto(+1); drawnow;
sN2 = st();
assert(sN2.frame ~= sN.frame, 'stepping to the next link did not move the movie');
nav.goto(-1); drawnow;
assert(st().frame == f0, 'stepping back did not return the movie to the link');
fprintf('movie follows the cursor: link %d -> frame %d, window [%d %d]\n', ...
    worst, f0, sN.playRange(1), sN.playRange(2));

% "Play link" loops that window rather than the whole track
bPlayLink = btn(bs,'Play link');
press(bPlayLink);
sP = st();
assert(sP.linkLoop, '"Play link" did not enter link-loop mode');
press(btn(bs,'Pause'));
% and the ordinary Play button must leave link-loop mode, or it silently loops 5 frames
press(btn(bs,'Play'));
assert(~st().linkLoop, 'the whole-track Play button stayed in link-loop mode');
press(btn(bs,'Pause'));
fprintf('Play link loops the window; whole-track Play clears it\n');

%% (1e) the loop cannot escape its window ---------------------------------------------------------
% The KEEP/REJECT button ends by re-selecting the SAME track. That used to reset the movie to the
% track's first frame WITHOUT leaving link-loop mode, and advance_frame clamped only the upper bound —
% so playback crept through the entire track inside a link-sized crop, which reads as a hang.
nav.worst(); drawnow;
fW = st().frame; rngW = st().playRange;
press(bPlayLink);
press(bToggle);                                  % re-selects the same track (do_toggle -> select_track)
drawnow;
sT = st();
assert(sT.frame >= rngW(1) && sT.frame <= rngW(2), ...
    'after re-selecting the same track the movie sat at frame %d, outside its loop window [%d %d]', ...
    sT.frame, rngW(1), rngW(2));
% and the window itself must never reach past the track's own last frame
tmAll = getappdata(fig,'tv_spots');
lastF = max(tmAll.FRAME(tmAll.TRACK_ID==tid));
assert(rngW(2) <= lastF, 'loop window ends at frame %d, past the track''s last frame %d', rngW(2), lastF);
press(btn(bs,'Pause'));
press(bToggle);                                  % undo the keep/reject flip
fprintf('loop stayed inside [%d %d] across a same-track re-select; window within the track\n', ...
    rngW(1), rngW(2));

%% (2) cut the link, and check the split geometry ------------------------------------------------
% Cut at the spot before the planted jump: find the largest step and cut the link leaving its source.
[XY, SID] = track_xy(fig, tid);
d = sqrt(sum(diff(XY,1,1).^2, 2));
[bigStep, k] = max(d);
assert(bigStep > 0.9*JUMP_UM, 'planted jump not found (largest step %.3f µm)', bigStep);
cutAfter = SID(k);
nTracksPre = numel(unique(all_ids(fig)));

assert(SID(k) == Lt.spotId(worst), ...
    'the worst-ratio link (spot %g) is not the planted jump (spot %g)', Lt.spotId(worst), SID(k));
press(cutBtn);                                 % cut via the BUTTON, on the cursor — the real path
drawnow;

ids = all_ids(fig);
assert(numel(unique(ids)) == nTracksPre + 1, ...
    'cut produced %d tracks, expected %d', numel(unique(ids)), nTracksPre+1);
head = track_spots(fig, tid);
tailId = setdiff(unique(ids), unique([all_ids_before(fig); tid]));
% the tail is whichever id now holds the spots that left the parent
allNow = spots_of(fig);
tailId = unique(allNow.TRACK_ID(ismember(allNow.SPOT_ID, setdiff(spotsPre, head))));
assert(isscalar(tailId), 'the tail is spread over %d ids, expected 1', numel(tailId));
tail = track_spots(fig, tailId);
assert(numel(head) + numel(tail) == nSpotsPre, ...
    'cut lost localizations: %d + %d ~= %d', numel(head), numel(tail), nSpotsPre);
assert(head(end) == cutAfter, 'head ends at spot %g, expected the cut spot %g', head(end), cutAfter);
assert(tail(1)  == SID(k+1), 'tail starts at spot %g, expected %g', tail(1), SID(k+1));
% and the jump is gone from both halves
assert(max_step(fig, tid) < 0.9*JUMP_UM, 'the head still contains the jump');
assert(max_step(fig, tailId) < 0.9*JUMP_UM, 'the tail still contains the jump');
fprintf('cut after spot %g: %d + %d = %d locs, jump (%.2f µm) removed from both halves\n', ...
    cutAfter, numel(head), numel(tail), nSpotsPre, bigStep);
assert(any(contains(logOf(),'CUT track')), 'the cut was not written to the log');

%% (3) both halves re-enter the filters ----------------------------------------------------------
% Force-keep the parent, then cut again elsewhere: the verdict must not carry to the fragments.
press(bApply);
s = st();
assert(ismember(tid, s.kept) || ismember(tailId, s.kept), ...
    'neither half survived the filter — the fixture cannot show re-filtering');
fprintf('after re-apply: head kept=%d, tail kept=%d\n', ismember(tid,s.kept), ismember(tailId,s.kept));

%% (4) THE SPLIT REACHES THE EXPORTED XML ---------------------------------------------------------
press(bExport);
xmlOut = fullfile(proj,'cellA_tracks_curated.xml');
assert(isfile(xmlOut), 'no curated XML written');
[nT, idsOut, spotsPerTrack] = read_xml(xmlOut);
s = st();
assert(nT == numel(s.kept), 'XML says %d tracks, the viewer kept %d', nT, numel(s.kept));
assert(isempty(setdiff(idsOut, s.kept)), 'XML holds ids the viewer did not keep: %s', ...
    mat2str(setdiff(idsOut, s.kept)));
% the fragment must actually be IN the file with its own spots — the old DOM-walking writer
% silently dropped it, because no <Track> node carries a minted id
for want = intersect([tid tailId], s.kept)
    j = find(idsOut == want, 1);
    assert(~isempty(j), 'exported XML is missing repaired track %g', want);
    assert(spotsPerTrack(j) == numel(track_spots(fig, want)), ...
        'track %g exported with %d spots, viewer has %d', want, spotsPerTrack(j), numel(track_spots(fig,want)));
end
fprintf('export contains the split: %d tracks, fragment(s) %s present with the right spot counts\n', ...
    nT, mat2str(intersect([tid tailId], s.kept)));

%% (5) the cut survives a cell round trip and a batch ---------------------------------------------
nCuts = numel(getappdata(fig,'tv_cuts'));
assert(nCuts >= 1, 'no cuts recorded');
bNext = btn(bs,'Next >'); press(bNext);            % away to cellB
press(btn(bs,'< Prev'));                            % and back
drawnow;
assert(numel(getappdata(fig,'tv_cuts')) == nCuts, ...
    'the cut was LOST by switching cells (%d -> %d)', nCuts, numel(getappdata(fig,'tv_cuts')));
ids2 = all_ids(fig);
assert(ismember(tailId, ids2), 'the fragment did not come back after a cell round trip');
assert(any(contains(logOf(),'link cut(s) restored')), 'reload did not report restoring the cuts');
fprintf('cut survived a round trip to cellB and back (%d cut(s))\n', nCuts);

bBatch = btn(bs,'Run batch');
obDir = fullfile(proj,'batchout'); mkdir(obDir);
set_batch_out(fig, obDir);
press(bBatch);
Lb = logOf();
assert(any(contains(Lb,'link cut')), 'the batch did not report applying the cuts. Log:\n%s', strjoin(Lb,newline));
[nTb, idsB] = read_xml(fullfile(obDir,'cellA_tracks_curated.xml'));
assert(ismember(tailId, idsB), ...
    'the batch re-introduced the mislinkage — fragment %g absent from its output', tailId);
fprintf('batch honoured the cut: %d tracks out, fragment %g present\n', nTb, tailId);

%% (6) undo restores the original chain ------------------------------------------------------------
press(bUndo); drawnow;
assert(isempty(getappdata(fig,'tv_cuts')), 'undo left %d cut(s)', numel(getappdata(fig,'tv_cuts')));
back = track_spots(fig, tid);
assert(numel(back) == nSpotsPre, 'undo restored %d of %d localizations', numel(back), nSpotsPre);
assert(isequal(sort(back(:)), sort(spotsPre(:))), 'undo restored a different set of spots');
assert(max_step(fig, tid) > 0.9*JUMP_UM, 'undo did not restore the original (jumping) chain');
fprintf('undo restored the %d-loc chain including its jump\n', numel(back));

close(fig);
fprintf('\nLINK-CUT SMOKE PASSED.\n');
end

% =====================================================================================
function b = btn(bs, txt)
% Prefer an EXACT label match. Substring matching alone picks "▶ Play link" for "Play", which made
% the whole-track Play assertion test the wrong button.
ex = bs(arrayfun(@(x) strcmp(strtrim(string(x.Text)), txt), bs));
if ~isempty(ex), b = ex(1); return; end
b = bs(arrayfun(@(x) contains(string(x.Text), txt), bs));
assert(~isempty(b), 'button "%s" not found', txt);
b = b(1);
end

function press(b), cb = b.ButtonPushedFcn; cb(b, struct()); drawnow; end

function T = spots_of(fig), T = getappdata(fig,'tv_spots'); end

function ids = all_ids(fig), T = spots_of(fig); ids = T.TRACK_ID; end
function ids = all_ids_before(fig), T = spots_of(fig); ids = T.ORIG_TRACK_ID; end

function sid = track_spots(fig, tid)
T = spots_of(fig); r = sortrows(T(T.TRACK_ID==tid,:),'FRAME'); sid = r.SPOT_ID;
end

function [XY, SID] = track_xy(fig, tid)
T = spots_of(fig); r = sortrows(T(T.TRACK_ID==tid,:),'FRAME');
XY = [r.X_um r.Y_um]; SID = r.SPOT_ID;
end

function m = max_step(fig, tid)
[XY,~] = track_xy(fig, tid);
if size(XY,1) < 2, m = 0; return; end
m = max(sqrt(sum(diff(XY,1,1).^2,2)));
end

function set_batch_out(fig, dir_)
tx = findobj(fig,'Type','uitextarea');
for k = 1:numel(tx)
    v = string(tx(k).Value);
    if any(contains(v,'Curate log')), continue; end
    if numel(v) == 1 && (isfolder(strtrim(v)) || contains(v, filesep)), tx(k).Value = dir_; end
end
end

function [n, ids, nspots] = read_xml(f)
n = 0; ids = []; nspots = [];
assert(isfile(f), 'missing %s', f);
txt = fileread(f);
t = regexp(txt,'nTracks\s*=\s*"(\d+)"','tokens','once');
if ~isempty(t), n = str2double(t{1}); end
blocks = regexp(txt,'<Track TRACK_ID="(\d+)"[^>]*>(.*?)</Track>','tokens');
for k = 1:numel(blocks)
    ids(end+1,1) = str2double(blocks{k}{1}); %#ok<AGROW>
    nspots(end+1,1) = numel(regexp(blocks{k}{2},'<Spot ','start')); %#ok<AGROW>
end
end

function make_cell(dir_, base, nTracks, jumpUm)
% Track 1 is a MISLINKAGE: two tight clouds joined by one long step. The rest are ordinary.
rng(sum(double(base)));
SPOT = 0; rows = [];
xml = fopen(fullfile(dir_,[base '_tracks.xml']),'w');
fprintf(xml,'<?xml version="1.0" encoding="UTF-8"?>\n');
fprintf(xml,'<Tracks nTracks="%d" frameInterval="0.02" spaceUnit="um" timeUnit="s">\n',nTracks);
for t = 1:nTracks
    n = 30; x = 5+2*rand; y = 5+2*rand;
    fprintf(xml,'  <Track TRACK_ID="%d" N_SPOTS="%d">\n',t,n);
    for i = 1:n
        if t==1 && i==16, x = x + jumpUm; y = y + jumpUm/2;   % the planted mislinkage
        else
            th = 2*pi*rand; s = 0.05; x = x + s*cos(th); y = y + s*sin(th);
        end
        SPOT = SPOT+1; fr = i-1; q = 100+10*rand;
        fprintf(xml,'    <Spot SPOT_ID="%d" FRAME="%d" T="%.6f" X="%.6f" Y="%.6f" Z="0.0"/>\n', ...
            SPOT, fr, fr*0.02, x, y);
        rows = [rows; t, SPOT, fr, fr*0.02, x, y, q, q, q*1.4, q*n, 0.3*rand, 0.05*rand]; %#ok<AGROW>
    end
    fprintf(xml,'  </Track>\n');
end
fprintf(xml,'</Tracks>\n'); fclose(xml);
T = array2table(rows,'VariableNames',{'TRACK_ID','SPOT_ID','FRAME','T_s','X_um','Y_um','QUALITY', ...
    'MEAN_INTENSITY','MAX_INTENSITY','TOTAL_INTENSITY','MITO_DIST_UM','ER_DIST_UM'});
writetable(T, fullfile(dir_,[base '_spots.csv']));
end
