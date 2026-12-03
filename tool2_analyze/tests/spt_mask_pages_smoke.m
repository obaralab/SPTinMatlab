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
fprintf('\nSPT-MASK-PAGES SMOKE PASSED.\n');
end
