function spt_seg_labels_smoke()
%SPT_SEG_LABELS_SMOKE  Which pixel value is the organelle: read, chosen, and seen under the spots.
%
% WHAT IS ASSERTED:
%   1. THE THREE CONVENTIONS ARE READ FOR WHAT THEY ARE. ilastik's 1-on-2 and a binary's 255-on-0
%      are what the automatic rule gets right; a file with background 1 and organelle 2 is what it
%      gets wrong, and the inspection SAYS so — the "organelle" it picked covers most of the field.
%   2. A CHOICE OVERRULES THE GUESS, EVERYWHERE THE MASK IS READ: spt_seg_fg_label, the tracking
%      loader spt_load_seg, and cs_channel_mask (the contact-site reader, whose own default is left
%      alone because changing it would move published masks). It holds for every stack in the
%      folder, is stored beside them as segmentation.json, and clearing it restores the guess.
%   3. TOOL 1 SHOWS IT: the Detect tab lists the values each mask holds with the share of the field
%      each covers, warns when the organelle is most of the field, draws the masks under the
%      detections, and a choice made there is written to the folder and re-marks which detections
%      are off the ER.
%   4. THE PAGE UNDER A FRAME IS THE ONE THE RUN READS: with the organelle imaged every second
%      frame, frame 3 shows page 2 — the preview used to read page = frame.
%
% Synthetic; writes only under tempdir.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

W = fullfile(tempdir, sprintf('spt_seglab_%d', feature('getpid')));
if isfolder(W), rmdir(W,'s'); end
mkdir(W); cleanup = onCleanup(@() rmdir(W,'s'));

S = 64; band = false(S); band(10:14, :) = true;          % the organelle: 5 rows of 64, 7.8% of the field
conv = struct('name',{'ilastik','binary','inverted'}, 'fg',{1, 255, 2}, 'bg',{2, 0, 1});
for c = conv
    d = fullfile(W, c.name); mkdir(d);
    writeMask(fullfile(d, 'cellA_er.tif'), band, c.fg, c.bg, 3);
end

%% (1) the three conventions ------------------------------------------------------------------------
I = spt_seg_labels('inspect', fullfile(W,'ilastik','cellA_er.tif'));
B = spt_seg_labels('inspect', fullfile(W,'binary','cellA_er.tif'));
V = spt_seg_labels('inspect', fullfile(W,'inverted','cellA_er.tif'));
assert(isequal(I.values, [1 2]) && I.auto == 1 && abs(I.fgFrac - mean(band(:))) < 1e-9, '(1) ilastik 1-on-2');
assert(isequal(B.values, [0 255]) && B.auto == 255 && abs(B.fgFrac - mean(band(:))) < 1e-9, '(1) binary 255-on-0');
assert(V.auto == 1 && V.fgFrac > 0.9 && contains(V.text, 'inverted'), ...
    '(1) background-1 / organelle-2 is what the guess gets wrong, and it must say so: "%s"', V.text);
fprintf('(1) ilastik: %s\n    binary: %s\n    inverted: %s\n', I.text, B.text, V.text);

%% (2) a choice overrules the guess, everywhere ----------------------------------------------------------
fv = fullfile(W,'inverted','cellA_er.tif');
spt_seg_labels('set', fv, 2);
assert(isfile(fullfile(W,'inverted','segmentation.json')), '(2) the choice should be stored beside the masks');
assert(spt_seg_fg_label(fv) == 2, '(2) spt_seg_fg_label should return the chosen value');
M = spt_load_seg(fv);
assert(isequal(M(:,:,1), band), '(2) the tracking loader should read the band as the organelle');
m = cs_channel_mask(fv, 3, 0, []);
assert(isequal(m, band), '(2) and so should the contact-site reader');
writeMask(fullfile(W,'inverted','cellB_er.tif'), band, 2, 1, 3);   % another cell, same folder
assert(spt_seg_fg_label(fullfile(W,'inverted','cellB_er.tif')) == 2, '(2) the choice holds for the folder');
assert(spt_seg_fg_label(fullfile(W,'ilastik','cellA_er.tif')) == 1, '(2) and only for that folder');
spt_seg_labels('set', fv, []);
assert(~isfile(fullfile(W,'inverted','segmentation.json')) && spt_seg_fg_label(fv) == 1, ...
    '(2) clearing the choice should restore the automatic rule');
fprintf('(2) chosen 2 -> fg_label, spt_load_seg and cs_channel_mask all read the band; cleared -> auto again\n');

%% (3)(4) Tool 1 ------------------------------------------------------------------------------------------
% A small project: the ER in the inverted convention, imaged every SECOND frame (2 pages for 4
% frames), its band moving between the pages; the mito as a 0/255 binary. Six bright spots, five of
% them off the ER.
P = fullfile(W, 'proj'); for d = {'spt','er_seg','mito_seg','tracks'}, mkdir(fullfile(P, d{1})); end
xy = [8 12; 20 30; 32 45; 44 50; 56 30; 30 20];     % [x y]: only the first is inside rows 10-14
[X, Y] = meshgrid(1:S, 1:S); rng(2);
for t = 1:4
    im = 100 + 3*randn(S);
    for k = 1:size(xy,1), im = im + 3000*exp(-((X-xy(k,1)).^2 + (Y-xy(k,2)).^2)/(2*1.2^2)); end
    wr(fullfile(P,'spt','cellA.tif'), uint16(im), t);
end
band2 = false(S); band2(40:44, :) = true;          % page 2's ER is elsewhere
wr(fullfile(P,'er_seg','cellA_er.tif'), uint8(1 + band), 1);
wr(fullfile(P,'er_seg','cellA_er.tif'), uint8(1 + band2), 2);
mi = uint8(255*(X > 50)); wr(fullfile(P,'mito_seg','cellA_mito.tif'), mi, 1); wr(fullfile(P,'mito_seg','cellA_mito.tif'), mi, 2);

f = spt_app(); f.Visible = 'off'; closer = onCleanup(@() delete(f));
ef = findobj(f,'Type','uieditfield');
setFieldIn(ef, 'single-particle .tif', fullfile(P,'spt'));
setFieldIn(ef, 'ilastik ER masks', fullfile(P,'er_seg'));
setFieldIn(ef, 'ilastik mito masks', fullfile(P,'mito_seg'));
bs = findobj(f,'Type','uibutton');
for k = 1:numel(bs)
    if strcmp(string(bs(k).Text),'Scan'), c = bs(k).ButtonPushedFcn; c(bs(k), struct()); break; end
end
drawnow;
ddEr = one(findobj(f,'Tag','orgErValue'), 'ER value dropdown');
ddMi = one(findobj(f,'Tag','orgMiValue'), 'mito value dropdown');
assert(strcmp(ddEr.Enable,'on') && numel(ddEr.ItemsData) == 3 && strcmp(ddEr.Value,'auto'), ...
    '(3) the ER dropdown should offer auto and the two values in the file');
assert(any(contains(ddEr.Items, 'ER = 2')) && any(contains(ddMi.Items, 'mito = 255')), ...
    '(3) each value listed: %s | %s', strjoin(ddEr.Items, ', '), strjoin(ddMi.Items, ', '));
lb = findobj(f,'Type','uilabel');
orgLbl = one(lb, 'organelle status', @(x) contains(string(x.Text), 'ER:'));
assert(contains(orgLbl.Text, 'inverted'), '(3) the inverted ER should be flagged: "%s"', orgLbl.Text);

% the overlay, under the detections
ax = one(findobj(f,'Type','axes'), 'Detect preview', @(a) contains(string(a.Title.String), 'spots'));
nImg = numel(findobj(ax,'Type','image'));
assert(nImg == 3, '(3) the frame, the ER and the mito should be drawn: %d images', nImg);
chkEr = one(findobj(f,'Tag','orgErShow'), 'ER overlay checkbox');
chkEr.Value = false; chkEr.ValueChangedFcn(chkEr, struct()); drawnow;
assert(numel(findobj(ax,'Type','image')) == 2, '(3) unticking ER should take its overlay away');
chkEr.Value = true; chkEr.ValueChangedFcn(chkEr, struct()); drawnow;

% choosing the right value re-marks the detections: the inverted guess calls the band "off", the choice
% calls the other five "off"
% the percentile is over candidates pooled from all four frames, which hold the same six spots, so
% keeping all six per frame means keeping nearly every candidate
pc = one(findobj(f,'Type','uispinner'), 'Top % spinner', @(x) isequal(x.Limits, [0.1 100]));
pc.Value = 95; pc.ValueChangedFcn(pc, struct('Value',95)); drawnow;
detLbl = @() string(one(findobj(f,'Type','uilabel'), 'detect readout', @(x) contains(string(x.Text), 'off-ER')).Text);
nSpots = str2double(regexp(detLbl(), '(\d+) spots', 'tokens', 'once'));
assert(nSpots >= 6, '(3) the fixture needs its six spots detected, got %d', nSpots);
nOff = @() str2double(regexp(detLbl(), '(\d+) off-ER', 'tokens', 'once'));
off0 = nOff();
ddEr.Value = 2; ddEr.ValueChangedFcn(ddEr, struct()); drawnow;
off1 = nOff();
assert(isfile(fullfile(P,'er_seg','segmentation.json')), '(3) the choice should be written beside the ER masks');
assert(off0 <= 1 && off1 >= 5, ['(3) read inverted, only the spot ON the band is "off-ER"; read as 2, ' ...
    'the five off the band are (%d -> %d)'], off0, off1);
assert(~contains(orgLbl.Text, 'inverted'), '(3) and the warning should go: "%s"', orgLbl.Text);
fprintf('(3) values listed, inverted flagged, overlays drawn; ER = 2 chosen: off-ER %d -> %d\n', off0, off1);

% (4) frame 3 reads page 2 of a 2-page ER stack under 4 frames
eNum = one(findobj(f,'Type','uinumericeditfield'), 'frame number', @(e) contains(string(e.Tooltip), 'Jump straight'));
eNum.Value = 3; eNum.ValueChangedFcn(eNum, struct('Value',3)); drawnow;
tt = char(strjoin(string(ax.Title.String), ' '));
assert(contains(tt, 'er page 2'), '(4) frame 3 should show ER page 2 (one page per two frames): "%s"', tt);
fprintf('(4) %s\n', tt);

fprintf('\nSEG-LABELS SMOKE PASSED.\n');
end

% =================================================================================================
function writeMask(p, band, fg, bg, n)
for t = 1:n
    a = uint8(bg*ones(size(band))); a(band) = fg;
    wr(p, a, t);
end
end

function wr(p, a, t)
if t == 1, imwrite(a, p); else, imwrite(a, p, 'WriteMode','append'); end
end

function setFieldIn(ef, pat, val)
h = ef(arrayfun(@(e) contains(string(e.Placeholder), pat), ef));
assert(~isempty(h), 'no edit field with placeholder matching "%s"', pat);
h(1).Value = val; c = h(1).ValueChangedFcn;
if ~isempty(c), c(h(1), struct('Value',val)); end
end

function h = one(hs, what, test)
if nargin >= 3, hs = hs(arrayfun(@(x) safe(test,x), hs)); end
assert(~isempty(hs), 'could not find the %s', what);
h = hs(1);
end
function tf = safe(test, x), try, tf = logical(test(x)); catch, tf = false; end, end
