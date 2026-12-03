function spt_two_colour_folders_smoke()
%SPT_TWO_COLOUR_FOLDERS_SMOKE  Tools 2-4 find a two-colour cell's movie and masks, colour by colour.
%
% Tool 1 names a two-colour cell's outputs <cell>__<colour>. Everything downstream has to go back
% from that name to the colour's own movie and the cell's masks.
%   (A) spt1/ + spt2/: spt_movie_folder lists the cells from spt1/; '001__spt2' is spt2/001.tif,
%       and the name its masks are matched by is '001'.
%   (B) Ch1/cellA_ch1.tif + Ch2/cellA_ch2.tif (tracked_channels.json): 'cellA_ch2__ch2' is
%       Ch2/cellA_ch2.tif, its masks matched as 'cellA_ch1'. A single-colour cell is spt/<cell>.tif.
%   (C) THE EXPERIMENT TAB lists 001__spt1 and 001__spt2 (the names the tracks carry), each with
%       its colour's own movie and the cell's ER and mito masks from where channels.json puts them.
%   (D) CALIBRATION reads each colour's own movie.
%   (E) TOOLS 2-4's OVERLAY: spt_analyze_app's resolver gives 001__spt2 the spt2 movie and the
%       cell's masks, and 001__spt1 the spt1 movie.
% Synthetic folders only. About 20 seconds.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();
root = fullfile(tempdir, sprintf('spt_2cf_%d', feature('getpid')));
if isfolder(root), rmdir(root, 's'); end
cleanup = onCleanup(@() rmdir(root, 's'));
img = uint16(100 + 10 * rand(32));

%% (A) two colours by folder
p = fullfile(root, 'byFolder');
for d = {'spt1', 'spt2', fullfile('er_seg', 'seg'), fullfile('mito_seg', 'seg'), 'tracks'}, mkdir(fullfile(p, d{1})); end
for c = {'001', '002'}
    imwrite(img, fullfile(p, 'spt1', [c{1} '.tif'])); imwrite(img, fullfile(p, 'spt1', [c{1} '.tif']), 'WriteMode', 'append');
    imwrite(img, fullfile(p, 'spt2', [c{1} '.tif'])); imwrite(img, fullfile(p, 'spt2', [c{1} '.tif']), 'WriteMode', 'append');
    imwrite(zeros(32, 'uint8'), fullfile(p, 'er_seg', 'seg', [c{1} '_ER_matched_seg.tiff']));
    imwrite(zeros(32, 'uint8'), fullfile(p, 'mito_seg', 'seg', [c{1} '_mito_matched_seg.tiff']));
end
fid = fopen(fullfile(p, 'channels.json'), 'w');
fprintf(fid, ['{"channels":[{"key":"er","role":"support","folder":"er_seg/seg","suffix":"_ER_matched(_seg)?"},' ...
              '{"key":"mito","role":"proximity","folder":"mito_seg/seg","suffix":"_mito_matched(_seg)?"}]}']);
fclose(fid);
assert(strcmp(spt_movie_folder(p), fullfile(p, 'spt1')), 'spt1/ should list the cells');
[m2, c1] = spt_movie_path(p, '001__spt2');
assert(strcmp(m2, fullfile(p, 'spt2', '001.tif')) && strcmp(c1, '001'), '001__spt2 should be spt2/001.tif (got %s, %s)', m2, c1);
assert(strcmp(spt_movie_path(p, '001__spt1'), fullfile(p, 'spt1', '001.tif')), '001__spt1 should be spt1/001.tif');
fprintf('(A) spt1/ + spt2/: 001__spt2 -> spt2/001.tif, masks matched as 001\n');

%% (B) colour folders named by tracked_channels.json; and single colour
q = fullfile(root, 'byToken');
mkdir(fullfile(q, 'Ch1')); mkdir(fullfile(q, 'Ch2'));
imwrite(img, fullfile(q, 'Ch1', 'cellA_ch1.tif')); imwrite(img, fullfile(q, 'Ch2', 'cellA_ch2.tif'));
spt_tracked_channels('save', q, [struct('key','ch1','label','ch1','stride',1,'offset',0,'dt_s',NaN,'file','ch1'), ...
                                 struct('key','ch2','label','ch2','stride',1,'offset',0,'dt_s',NaN,'file','ch2')]);
[mq, cq] = spt_movie_path(q, 'cellA_ch2__ch2');
assert(strcmp(mq, fullfile(q, 'Ch2', 'cellA_ch2.tif')) && strcmp(cq, 'cellA_ch1'), 'cellA_ch2__ch2: got %s, %s', mq, cq);
s = fullfile(root, 'single'); mkdir(fullfile(s, 'spt')); imwrite(img, fullfile(s, 'spt', 'x.tif'));
assert(strcmp(spt_movie_path(s, 'x'), fullfile(s, 'spt', 'x.tif')) && isempty(spt_movie_path(s, 'y')), 'single colour: spt/x.tif, and nothing for y');
fprintf('(B) Ch2/cellA_ch2.tif found for cellA_ch2__ch2 (masks as cellA_ch1); single colour unchanged\n');

%% (C) the Experiment tab's cells
E = cs_experiment_scan(p);
files = sort({E.file});
assert(isequal(files, {'001__spt1', '001__spt2', '002__spt1', '002__spt2'}), 'the Experiment tab should list each cell per colour, got %s', strjoin(files, ', '));
e2 = E(strcmp({E.file}, '001__spt2'));
assert(strcmp(e2.spt, fullfile(p, 'spt2', '001.tif')), 'the spt2 cell should carry the spt2 movie, got %s', e2.spt);
assert(contains(e2.erSeg, '001_ER_matched_seg') && contains(e2.mitoSeg, '001_mito_matched_seg'), 'the spt2 cell should carry the cell''s masks');
fprintf('(C) Experiment tab: %s, each with its own movie and the cell''s masks\n', strjoin(files, ', '));

%% (D) calibration from the colour's own movie
cc = spt_project_calib(p, '001__spt2', false);
assert(cc.width == 32 && strcmp(cc.src.dims, 'movie'), 'the spt2 cell''s calibration should come from its movie (dims %s)', cc.src.dims);
fprintf('(D) calibration of 001__spt2 read from its own movie (%dx%d px)\n', cc.width, cc.height);

%% (E) the overlay Tools 2-4 draw behind the tracks
f = spt_analyze_app('curate'); drawnow; closeF = onCleanup(@() delete(f));
ep = findobj(f, 'Type', 'uieditfield'); ep = ep(arrayfun(@(h) contains(string(h.Placeholder), 'Tool 1 project folder'), ep));
ep(1).Value = p; ep(1).ValueChangedFcn(ep(1), struct()); drawnow;
ov2 = f.UserData.resolveOverlay('001__spt2');
ov1 = f.UserData.resolveOverlay('001__spt1');
assert(strcmp(ov2.spt, fullfile(p, 'spt2', '001.tif')) && strcmp(ov1.spt, fullfile(p, 'spt1', '001.tif')), ...
    'the overlay should show each colour''s own movie (got %s and %s)', ov1.spt, ov2.spt);
assert(contains(ov2.er, '001_ER_matched_seg') && contains(ov2.mito, '001_mito_matched_seg'), 'the overlay should find the cell''s masks for spt2');
fprintf('(E) overlay: 001__spt1 -> spt1/001.tif, 001__spt2 -> spt2/001.tif, both with the cell''s ER and mito\n');
fprintf('\nSPT-TWO-COLOUR-FOLDERS SMOKE PASSED.\n');
end
