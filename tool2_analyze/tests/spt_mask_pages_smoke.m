function spt_mask_pages_smoke()
%SPT_MASK_PAGES_SMOKE  One "frames per mask page" for the project, and every tool reads the same page.
%
% Some acquisitions image the ER and mito once every 2 (or 3) SPT frames, so the masks have half (a
% third) the movie's pages. The project says so once, "sptFramesPerMaskPage" in channels.json, and:
%   (A) spt_frames_per_mask_page reads, saves and removes it, keeping the rest of channels.json
%       (a one-channel list stays a list) and writing no file to remove a value that is not there.
%       cs_channel_config reads a file holding only this field as the built-in ER and mito.
%   (B) THE CONTACT-SITE PICKER's page rule: cs_channel_mask with the picker's mapping reads page
%       ceil((frame0+1)/k) of a 2:1 stack: 0-based frames 0,1 -> page 1; 2,3 -> 2; 4,5 -> 3.
%   (C) TOOL 2's overlays and panels (spt_analyze_app's maskPageOf): page = ceil(frame/2) on the
%       declared project, page = frame on a project that declares nothing (as before).
%   (D) TOOL 1: opening the project sets "organelle /" to the declared 2; picking 3 saves 3 in
%       channels.json; picking auto removes it.
%   (E) TOOL 2's curate viewer draws the RAW MOVIE a page per frame on a 2:1 project: only the masks
%       share pages. It used to read the movie at the mask page too, so the frame behind a track
%       was from a moment half its frame number earlier.
% Synthetic folders only. About 30 seconds.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();
root = fullfile(tempdir, sprintf('spt_maskpg_%d', feature('getpid')));
if isfolder(root), rmdir(root, 's'); end
mkdir(root); cleanup = onCleanup(@() rmdir(root, 's'));

%% (A) the declaration
p = fullfile(root, 'proj'); mkdir(p);
assert(isempty(spt_frames_per_mask_page(p)), 'a project with no channels.json declares nothing');
spt_frames_per_mask_page(p, 'auto');
assert(~isfile(fullfile(p, 'channels.json')), 'removing a value that is not there should write no file');
spt_frames_per_mask_page(p, 2);
assert(isequal(spt_frames_per_mask_page(p), 2), 'should read back 2');
assert(isequal(spt_frames_per_mask_page(fullfile(p, 'analysis')), 2), 'handed analysis/, it should read the project''s file');
[ch, ci] = cs_channel_config(p);
assert(isequal({ch.key}, {'er', 'mito'}) && strcmp(ci.source, 'default') && isempty(ci.warnings), ...
    'a channels.json with only sptFramesPerMaskPage should give the built-in channels, silently');
q = fullfile(root, 'oneChannel'); mkdir(q);
fid = fopen(fullfile(q, 'channels.json'), 'w');
fprintf(fid, '{"channels":[{"key":"er","role":"support","folder":"er_seg/seg","suffix":"_ER(_seg)?"}]}'); fclose(fid);
spt_frames_per_mask_page(q, 3);
raw = jsondecode(fileread(fullfile(q, 'channels.json')));
assert(raw.sptFramesPerMaskPage == 3 && contains(fileread(fullfile(q, 'channels.json')), '"channels": ['), ...
    'saving should keep the channel list as a list');
cq = cs_channel_config(q);
assert(numel(cq) == 1 && strcmp(cq.folder, 'er_seg/seg') && strcmp(cq.suffix, '_ER(_seg)?'), 'the declared channel should survive the save');
spt_frames_per_mask_page(q, []);
assert(isempty(spt_frames_per_mask_page(q)) && numel(cs_channel_config(q)) == 1, 'removing should leave the channels');
try, spt_frames_per_mask_page(q, 1.5); ok = false; catch, ok = true; end
assert(ok, 'a fraction of a frame should be refused');
fprintf('(A) channels.json: 2 saved and read back; a one-channel list kept; auto writes nothing; 1.5 refused\n');

%% (B) the picker's page rule on a 2:1 stack
mk = fullfile(root, 'mask21.tiff');
for pg = 1:3
    a = 2 * ones(8, 8, 'uint8'); a(:, pg) = 1;                       % page pg: organelle in column pg
    if pg == 1, imwrite(a, mk); else, imwrite(a, mk, 'WriteMode', 'append'); end
end
k = 2; got = zeros(1, 6);
for f0 = 0:5
    m = cs_channel_mask(mk, 3, f0, [], 'PageOf', @(x) ceil((x + 1) / k));
    got(f0 + 1) = find(any(m, 1), 1);
end
assert(isequal(got, [1 1 2 2 3 3]), 'frames 0-5 should read pages 1 1 2 2 3 3, got %s', mat2str(got));
m0 = cs_channel_mask(mk, 3, 1, []);
assert(find(any(m0, 1), 1) == 2, 'with no mapping the reader keeps page = frame + 1');
fprintf('(B) picker: frames 0-5 read mask pages %s on a 2:1 stack; undeclared keeps frame+1\n', mat2str(got));

%% (C) Tool 2's pages
mkdir(fullfile(p, 'spt')); mkdir(fullfile(p, 'tracks'));
mv = fullfile(p, 'spt', 'cellA.tif');                             % 6 frames: Tool 1's slider needs more than one
for t = 1:6, if t == 1, imwrite(uint16(100 + rand(64) * 50), mv); else, imwrite(uint16(100 + rand(64) * 50), mv, 'WriteMode', 'append'); end, end
n = fullfile(root, 'plain'); mkdir(fullfile(n, 'spt')); mkdir(fullfile(n, 'tracks'));
imwrite(uint16(100 * ones(8)), fullfile(n, 'spt', 'cellA.tif'));
f = spt_analyze_app('curate'); drawnow; closeF = onCleanup(@() delete(f));
ep = findobj(f, 'Type', 'uieditfield'); ep = ep(arrayfun(@(h) contains(string(h.Placeholder), 'Tool 1 project folder'), ep));
ep(1).Value = p; ep(1).ValueChangedFcn(ep(1), struct()); drawnow;
pgs = arrayfun(f.UserData.maskPage, 1:6);
assert(isequal(pgs, [1 1 2 2 3 3]), 'Tool 2 on the declared project: frames 1-6 should read pages 1 1 2 2 3 3, got %s', mat2str(pgs));
ep(1).Value = n; ep(1).ValueChangedFcn(ep(1), struct()); drawnow;
pgn = arrayfun(f.UserData.maskPage, 1:6);
assert(isequal(pgn, 1:6), 'Tool 2 on a project that declares nothing should keep page = frame, got %s', mat2str(pgn));
delete(f);
fprintf('(C) Tool 2: frames 1-6 -> pages %s when declared, %s when not\n', mat2str(pgs), mat2str(pgn));

%% (D) Tool 1's "organelle /"
spt_frames_per_mask_page(p, 2);
g = spt_app(p); drawnow; closeG = onCleanup(@() delete(g));
dd = findobj(g, 'Type', 'uidropdown'); dd = dd(arrayfun(@(h) any(strcmp(string(h.Items), '2 SPT frames')), dd));
assert(numel(dd) == 1, 'could not find the "organelle /" dropdown');
assert(strcmp(dd.Value, '2'), 'opening the project should set "organelle /" to the declared 2, got %s', dd.Value);
dd.Value = '3'; dd.ValueChangedFcn(dd, struct()); drawnow;
assert(isequal(spt_frames_per_mask_page(p), 3), 'picking 3 SPT frames should save 3 for every tool');
dd.Value = 'auto'; dd.ValueChangedFcn(dd, struct()); drawnow;
assert(isempty(spt_frames_per_mask_page(p)), 'picking auto should remove the declaration');
fprintf('(D) Tool 1: opened on 2; picking 3 saved 3; auto removed it\n');

%% (E) Tool 2's curate viewer: the RAW MOVIE has a page per frame whatever the masks do
% The movie's page pg has a bright column at 2*pg, so the column the viewer draws names the page it
% read. One short track starts on each of 0-based frames 0, 5 and 9; selecting it parks the movie on
% its first frame, which must be page frame+1. The mask rule, ceil((frame+1)/2), gave 1 3 5.
e = fullfile(root, 'curate'); mkdir(fullfile(e, 'spt')); mkdir(fullfile(e, 'tracks'));
spt_frames_per_mask_page(e, 2);
W = 32; H = 32; nF = 12; px = 0.1;
mvE = fullfile(e, 'spt', 'cellE.tif');
for pg = 1:nF
    a = uint16(100 * ones(H, W)); a(:, 2 * pg) = 4000;
    if pg == 1, imwrite(a, mvE); else, imwrite(a, mvE, 'WriteMode', 'append'); end
end
starts = [0 5 9]; rows = []; sid = 0;
for t = 1:numel(starts)
    for f0 = starts(t) + (0:2)
        sid = sid + 1;
        rows(end+1, :) = [t, sid, f0, f0 * 0.01, 1.0 + 0.5 * t, 1.5, 600, 300, 600, 3000, 0.1, 0.05]; %#ok<AGROW>
    end
end
xml = fopen(fullfile(e, 'tracks', 'cellE_tracks.xml'), 'w');
fprintf(xml, '<?xml version="1.0" encoding="UTF-8"?>\n<Tracks nTracks="%d" frameInterval="0.01" spaceUnit="um" timeUnit="s">\n', numel(starts));
for t = 1:numel(starts)
    r = rows(rows(:, 1) == t, :);
    fprintf(xml, '  <Track TRACK_ID="%d" N_SPOTS="%d">\n', t, size(r, 1));
    for i = 1:size(r, 1)
        fprintf(xml, '    <Spot SPOT_ID="%d" FRAME="%d" T="%.6f" X="%.6f" Y="%.6f" Z="0.0"/>\n', r(i,2), r(i,3), r(i,4), r(i,5), r(i,6));
    end
    fprintf(xml, '  </Track>\n');
end
fprintf(xml, '</Tracks>\n'); fclose(xml);
writetable(array2table(rows, 'VariableNames', {'TRACK_ID','SPOT_ID','FRAME','T_s','X_um','Y_um','QUALITY', ...
    'MEAN_INTENSITY','MAX_INTENSITY','TOTAL_INTENSITY','MITO_DIST_UM','ER_DIST_UM'}), fullfile(e, 'tracks', 'cellE_spots.csv'));
fv = uifigure('Visible', 'off', 'Position', [1 1 1500 900]); closeV = onCleanup(@() close(fv));
track_viewer(uipanel(fv, 'Position', [1 1 1500 900]), fullfile(e, 'tracks'), @(b) struct('spt', mvE), {}, ...
    struct('readPrefer', 'raw', 'exportSuffix', 'curated', 'preserveCloud', true, 'pixUmFcn', @() px));
drawnow;
sel = getappdata(fv, 'tv_select');
got = nan(1, numel(starts));
for t = 1:numel(starts)
    sel(t); drawnow;
    axs = findobj(fv, 'Type', 'axes');
    ax = axs(arrayfun(@(h) startsWith(strtrim(char(strjoin(string(h.Title.String), ' '))), sprintf('Track %d ', t)), axs));
    assert(~isempty(ax), 'the selected-track panel did not show track %d', t);
    im = findobj(ax(1), 'Type', 'image');
    assert(~isempty(im), 'no raw movie frame behind track %d', t);
    [~, col] = max(mean(double(im(1).CData(:, :, 1)), 1));
    got(t) = col / 2;
end
assert(isequal(got, starts + 1), ['on a 2:1 project the raw movie behind frames %s should be pages %s, ' ...
    'got %s: the mask rule was applied to the movie'], mat2str(starts), mat2str(starts + 1), mat2str(got));
fprintf('(E) Tool 2 curate: frames %s drew movie pages %s on a 2:1 project\n', mat2str(starts), mat2str(got));
fprintf('\nSPT-MASK-PAGES SMOKE PASSED.\n');
end
