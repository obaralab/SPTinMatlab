function spt_app_two_colour_smoke()
%SPT_APP_TWO_COLOUR_SMOKE  Tool 1 with one protein in two colours, one file per colour.
%
% A project of two simulated cells, each as Ch1/<cell>_ch1.tif and Ch2/<cell>_ch2.tif, colour 2 dimmer.
%   (A) DECLARE. Scanning Ch1 and picking "declare two colours (two files)" reads the token from the
%       names, finds each partner file, saves tracked_channels.json, and lists each cell once.
%   (B) A THRESHOLD PER COLOUR. Top % 3 on ch1 and 9 on ch2 are both kept: switching colour brings each
%       back, and the Detect tab shows that colour's own movie.
%   (C) RUN BOTH COLOURS. One Run makes <cell>_ch1__ch1_* and <cell>_ch2__ch2_*, each settings file with
%       its own colour's Top % and its own stack.
%   (D) THE TRACK TAB'S COLOUR ROW follows the Detect tab's picker, and its filter reads the colour shown.
%   (E) TWO-COLOUR CHECK. The button writes <cell>_two_colour_check.csv and opens the table; "Use this
%       setting" puts the selected row on the linker controls.
%   (F) BOTH FILES IN ONE FOLDER (spt/<cell>_ch1.tif + spt/<cell>_ch2.tif) still list each cell once.
% Reads no real dataset. About a minute.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path
proj = fullfile(tempdir, sprintf('spt_app2c_%d', feature('getpid')));
if isfolder(proj), rmdir(proj, 's'); end
for d = {'Ch1', 'Ch2', 'tracks', 'both'}, mkdir(fullfile(proj, d{1})); end
cleanup = onCleanup(@() rmdir(proj, 's'));
for k = 1:2
    nm = sprintf('simcell-00%d', k);
    s1 = spt_simulate(struct('nPages', 50, 'cycle', [50 0], 'seed', 10 + k, 'density', 0.3, 'photons', 600));
    s2 = spt_simulate(struct('nPages', 50, 'cycle', [50 0], 'seed', 20 + k, 'density', 0.3, 'photons', 250));
    for p = 1:size(s1, 3)
        wm = 'append'; if p == 1, wm = 'overwrite'; end
        imwrite(s1(:,:,p), fullfile(proj, 'Ch1', [nm '_ch1.tif']), 'WriteMode', wm);
        imwrite(s2(:,:,p), fullfile(proj, 'Ch2', [nm '_ch2.tif']), 'WriteMode', wm);
    end
end
copyfile(fullfile(proj, 'Ch1', 'simcell-001_ch1.tif'), fullfile(proj, 'both'));
copyfile(fullfile(proj, 'Ch2', 'simcell-001_ch2.tif'), fullfile(proj, 'both'));

f = spt_app(); drawnow; closeApp = onCleanup(@() delete(f));
closeRes = onCleanup(@() delete(findall(groot, 'Type', 'figure', 'Tag', 'twoColourResults')));
bs = findobj(f, 'Type', 'uibutton'); ef = findobj(f, 'Type', 'uieditfield');
setF = @(pat, val) set(ef(find(arrayfun(@(h) contains(string(h.Placeholder), pat), ef), 1)), 'Value', val);
push = @(t) feval(@(b) b.ButtonPushedFcn(b, struct()), bs(find(arrayfun(@(b) strcmp(string(b.Text), t) || contains(string(b.Text), t), bs), 1)));
call = @(h) h.ValueChangedFcn(h, struct());
setF('tracks/ written here', proj);
setF('single-particle .tif', fullfile(proj, 'Ch1'));
push('Scan'); drawnow;

%% (A) declare two colours, one file each
ddChan = findobj(f, 'Tag', 'trackChan');
assert(any(cellfun(@(d) isequal(d, -2), ddChan.ItemsData)), 'the channel picker does not offer two colours in two files');
ddChan.Value = -2; call(ddChan); drawnow;
C = spt_tracked_channels('load', proj);
assert(numel(C) == 2 && strcmp(C(1).file, 'ch1') && strcmp(C(2).file, 'ch2'), 'tracked_channels.json should name ch1 and ch2 files');
ddCell = findobj(f, 'Type', 'uidropdown'); ddCell = ddCell(arrayfun(@(h) any(contains(string(h.Items), 'simcell-001')), ddCell));
ddCell = ddCell(1);
assert(numel(ddCell.Items) == 2, 'expected 2 cells, the Detect tab lists %d', numel(ddCell.Items));
fprintf('(A) declared ch1 + ch2 from the file names; %d cells listed\n', numel(ddCell.Items));

%% (B) a threshold per colour
sp = findobj(f, 'Type', 'uispinner'); spnPct = sp(arrayfun(@(h) isequal(h.Limits, [0.1 100]), sp)); spnPct = spnPct(1);
pick = @(i) feval(@(~) drawnow, set(ddChan, 'Value', i)); %#ok<NASGU>
ddChan.Value = 1; call(ddChan); drawnow;
spnPct.Value = 3; call(spnPct); drawnow;
ddChan.Value = 2; call(ddChan); drawnow;
assert(spnPct.Value == 3, 'a colour never set should start from the other''s Top %% (shows %g)', spnPct.Value);
spnPct.Value = 9; call(spnPct); drawnow;
ddChan.Value = 1; call(ddChan); drawnow;
assert(spnPct.Value == 3, 'ch1 should come back at Top 3%% (shows %g)', spnPct.Value);
ddChan.Value = 2; call(ddChan); drawnow;
assert(spnPct.Value == 9, 'ch2 should come back at Top 9%% (shows %g)', spnPct.Value);
btTop = findobj(f, 'Type', 'uibutton'); btTop = btTop(arrayfun(@(b) startsWith(string(b.Text), '▶▶ Run all @ Top'), btTop));
assert(contains(string(btTop.Text), 'Top 9%'), 'the Run all @ Top button should follow ch2''s Top %%, says %s', btTop.Text);
ddChan.Value = 1; call(ddChan); drawnow;
assert(contains(string(btTop.Text), 'Top 3%'), 'the Run all @ Top button should follow ch1''s Top %%, says %s', btTop.Text);
ddChan.Value = 2; call(ddChan); drawnow;
lb = findobj(f, 'Type', 'uilabel');
fprintf('(B) Top %% 3 on ch1 and 9 on ch2, each restored when its colour is picked\n');

%% (C) run both colours
cbAll = findobj(f, 'Tag', 'runAllColours');
assert(strcmp(char(cbAll.Enable), 'on'), 'Run both colours should be enabled with two colours');
cbAll.Value = true;
push('Run this cell'); drawnow;
td = fullfile(proj, 'tracks');
s1 = fullfile(td, 'simcell-001_ch1__ch1_settings.txt'); s2 = fullfile(td, 'simcell-001_ch2__ch2_settings.txt');
assert(isfile(fullfile(td, 'simcell-001_ch1__ch1_spots.csv')) && isfile(fullfile(td, 'simcell-001_ch2__ch2_spots.csv')), ...
    'one run should write both colours'' spots (%s)', strjoin({dir(td).name}, ', '));
t1 = fileread(s1); t2 = fileread(s2);
p1 = str2double(regexp(t1, 'detection.top_percent\s*=\s*([\d.]+)', 'tokens', 'once'));
p2 = str2double(regexp(t2, 'detection.top_percent\s*=\s*([\d.]+)', 'tokens', 'once'));
assert(p1 == 3 && p2 == 9, 'each colour should run at its own Top %% (ch1 %g, ch2 %g)', p1, p2);
assert(contains(t2, 'simcell-001_ch2') && ~contains(t1, 'simcell-001_ch2'), 'each colour should be detected on its own stack');
lbT = findobj(f, 'Type', 'uilabel'); done = lbT(arrayfun(@(h) contains(string(h.Text), 'Run done'), lbT));
assert(~isempty(done) && contains(string(done(1).Text), '1 cell × 2 colours'), ...
    'two colours of one cell should be reported as 1 cell × 2 colours, not 2 cells');
fprintf('(C) one run: ch1 at Top %g%%, ch2 at Top %g%%, each on its own stack; reported as "%s"\n', p1, p2, ...
    regexp(char(done(1).Text), '\d+ cells? × \d+ colours', 'match', 'once'));

%% (D) the Track tab's colour row
ddT = findobj(f, 'Tag', 'trackChanTrk');
assert(isequal(ddT.Value, ddChan.Value) && strcmp(char(ddT.Enable), 'on'), 'the Track tab''s colour should follow the Detect tab''s');
ddT.Value = 1; call(ddT); drawnow;
assert(isequal(ddChan.Value, 1) && spnPct.Value == 3, 'picking ch1 on the Track tab should switch the Detect tab to ch1');
lb = findobj(f, 'Type', 'uilabel');
assert(~any(arrayfun(@(h) contains(string(h.Text), 'no tracks yet'), lb)), 'the Track tab did not find this colour''s tracks');
fprintf('(D) the Track tab''s colour row switches both tabs, and its filter reads the colour shown\n');

%% (E) the two-colour check
btC = findobj(f, 'Tag', 'twoColourCheck');
btC.ButtonPushedFcn(btC, struct()); drawnow;
out = fullfile(td, 'simcell-001_ch1_two_colour_check.csv');
assert(isfile(out), 'the check should save its table as %s', out);
rf = findall(groot, 'Type', 'figure', 'Tag', 'twoColourResults');
assert(isscalar(rf), 'the results window did not open');
ut = findobj(rf, 'Tag', 'twoColourTable');
assert(height(ut.Data) >= 7 && height(ut.Data) <= 10, 'expected your setting and its neighbours (7-10 rows), got %d', height(ut.Data));
assert(any(startsWith(string(ut.Data.setting), 'yours: ')), 'the table should include your own setting, marked "yours"');
ddLinker = findobj(f, 'Type', 'uidropdown'); ddLinker = ddLinker(arrayfun(@(h) any(strcmp(h.Items, 'Motion + continuity')), ddLinker));
ddLinker.Value = 'LAP (distance)';
ut.SelectionChangedFcn(ut, struct('Selection', [1 1]));
bu = findobj(rf, 'Tag', 'twoColourUse'); bu.ButtonPushedFcn(bu, struct()); drawnow;
first = erase(string(ut.Data.setting(1)), 'yours: ');
wantLinker = 'LAP (distance)';
if startsWith(first, 'motion'), wantLinker = 'Motion model'; if contains(first, 'continuity'), wantLinker = 'Motion + continuity'; end, end
assert(strcmp(ddLinker.Value, wantLinker), '"Use this setting" on "%s" left the linker at %s', first, ddLinker.Value);
fprintf('(E) two-colour check: your setting and %d neighbours, table saved; "Use this setting" put "%s" on the linker\n', height(ut.Data) - 1, first);
delete(rf);

%% (F) both colours' files in one folder
setF('single-particle .tif', fullfile(proj, 'both'));
push('Scan'); drawnow;
ddCell = findobj(f, 'Type', 'uidropdown'); ddCell = ddCell(arrayfun(@(h) any(contains(string(h.Items), 'simcell-001')), ddCell));
assert(numel(ddCell(1).Items) == 1, 'a folder holding both colours'' files should list the cell once, not %d times', numel(ddCell(1).Items));
fprintf('(F) both colours in one folder: the cell is listed once\n');

%% (G) spt_app(folder) opens the project: no spt/, so the first colour's folder is scanned
g = spt_app(proj); drawnow; closeG = onCleanup(@() delete(g));
tg = findobj(g, 'Type', 'uitabgroup'); tg = tg(1);
assert(contains(string(tg.SelectedTab.Title), 'Detect'), 'spt_app(folder) should open on the Detect tab, not %s', tg.SelectedTab.Title);
dd = findobj(g, 'Type', 'uidropdown'); dd = dd(arrayfun(@(h) any(contains(string(h.Items), 'simcell-001')), dd));
assert(~isempty(dd) && numel(dd(1).Items) == 2, 'spt_app(folder) should list the 2 cells');
dc = findobj(g, 'Tag', 'trackChan');
assert(numel(dc.Items) == 2 && all(contains(string(dc.Items), 'ch')), 'spt_app(folder) should offer both colours');
eS = findobj(g, 'Type', 'uieditfield'); eS = eS(arrayfun(@(h) contains(string(h.Placeholder), 'single-particle .tif'), eS));
assert(strcmp(eS(1).Value, fullfile(proj, 'Ch1')), 'the SPT folder should be the first colour''s, got %s', eS(1).Value);
fprintf('(G) spt_app(project) scans Ch1/, lists %d cells, offers both colours, opens on Detect\n', numel(dd(1).Items));
delete(g);

%% (H) two colours BY FOLDER: spt1/ + spt2/, same file names, masks where channels.json says
p2 = fullfile(tempdir, sprintf('spt_app2f_%d', feature('getpid')));
if isfolder(p2), rmdir(p2, 's'); end
for d = {'spt1', 'spt2', fullfile('er_seg', 'seg'), fullfile('mito_seg', 'seg'), 'tracks'}, mkdir(fullfile(p2, d{1})); end
cleanup2 = onCleanup(@() rmdir(p2, 's'));
for k = 1:2
    nm = sprintf('00%d', k);
    copyfile(fullfile(proj, 'Ch1', sprintf('simcell-00%d_ch1.tif', k)), fullfile(p2, 'spt1', [nm '.tif']));
    copyfile(fullfile(proj, 'Ch2', sprintf('simcell-00%d_ch2.tif', k)), fullfile(p2, 'spt2', [nm '.tif']));
    imwrite(zeros(64, 'uint8'), fullfile(p2, 'er_seg', 'seg', [nm '_ER_matched_seg.tiff']));
    imwrite(zeros(64, 'uint8'), fullfile(p2, 'mito_seg', 'seg', [nm '_mito_matched_seg.tiff']));
end
fid = fopen(fullfile(p2, 'channels.json'), 'w');
fprintf(fid, ['{"channels":[{"key":"er","role":"support","folder":"er_seg/seg","suffix":"_ER_matched(_seg)?"},' ...
              '{"key":"mito","role":"proximity","folder":"mito_seg/seg","suffix":"_mito_matched(_seg)?"}]}']);
fclose(fid);
C2 = spt_tracked_channels('load', p2);
assert(numel(C2) == 2 && strcmp(C2(1).key, 'spt1') && strcmp(C2(2).file, 'spt2'), 'spt1/ + spt2/ should be two colours with no tracked_channels.json');
assert(strcmp(spt_colour_path(fullfile(p2, 'spt1', '001.tif'), C2, 2), fullfile(p2, 'spt2', '001.tif')), 'spt1/001.tif should pair with spt2/001.tif');
h = spt_app(p2); drawnow; closeH = onCleanup(@() delete(h));
dd = findobj(h, 'Type', 'uidropdown'); dd = dd(arrayfun(@(x) any(strcmp(string(x.Items), '001')), dd));
assert(~isempty(dd) && numel(dd(1).Items) == 2, 'spt1/ + spt2/ should list 2 cells, once each');
dc = findobj(h, 'Tag', 'trackChan');
assert(isequal(string(dc.Items), ["spt1" "spt2"]), 'the colours should be spt1 and spt2, got %s', strjoin(dc.Items, ', '));
tbl = findobj(h, 'Type', 'uitable'); tbl = tbl(arrayfun(@(t) any(strcmp(t.ColumnName, 'ER-seg')), tbl));
assert(all(strcmp(tbl(1).Data(:, 4), '✓')) && all(strcmp(tbl(1).Data(:, 5), '✓')), 'every cell should find its ER and mito mask in */seg via channels.json');
eH = findobj(h, 'Type', 'uieditfield'); e2H = eH(arrayfun(@(x) contains(string(x.Placeholder), 'second colour'), eH));
e1H = eH(arrayfun(@(x) contains(string(x.Placeholder), 'single-particle .tif'), eH));
assert(strcmp(e1H(1).Value, fullfile(p2, 'spt1')) && strcmp(e2H(1).Value, fullfile(p2, 'spt2')), ...
    'the Match tab should show SPT 1 = spt1/ and SPT 2 = spt2/ (got %s, %s)', e1H(1).Value, e2H(1).Value);
assert(~isfile(fullfile(p2, 'tracked_channels.json')), 'spt1/ + spt2/ need no tracked_channels.json, and Scan should not write one');
fprintf('(H) spt1/ + spt2/: SPT 1 and SPT 2 filled, 2 cells, colours spt1 and spt2, masks where channels.json says\n');
delete(h);

%% (I) ANY TWO FOLDERS, picked on the Match tab: saved with the project, both colours offered
p3 = fullfile(tempdir, sprintf('spt_app2p_%d', feature('getpid')));
far = fullfile(tempdir, sprintf('spt_app2p_%d_elsewhere', feature('getpid')));
for d = {fullfile(p3, 'farred'), fullfile(p3, 'red'), fullfile(p3, 'tracks'), fullfile(far, 'red')}
    if isfolder(d{1}), rmdir(d{1}, 's'); end, mkdir(d{1});
end
cleanup3 = onCleanup(@() cellfun(@(x) rmdir(x, 's'), {p3, far}));
for k = 1:2
    nm = sprintf('00%d.tif', k);
    copyfile(fullfile(p2, 'spt1', nm), fullfile(p3, 'farred', nm));
    copyfile(fullfile(p2, 'spt2', nm), fullfile(p3, 'red', nm));
    copyfile(fullfile(p2, 'spt2', nm), fullfile(far, 'red', nm));
end
q = spt_app(p3); drawnow; closeQ = onCleanup(@() delete(q));
eQ = findobj(q, 'Type', 'uieditfield');
e1 = eQ(arrayfun(@(x) contains(string(x.Placeholder), 'single-particle .tif'), eQ)); e1 = e1(1);
e2 = eQ(arrayfun(@(x) contains(string(x.Placeholder), 'second colour'), eQ)); e2 = e2(1);
bQ = findobj(q, 'Type', 'uibutton'); scanQ = bQ(arrayfun(@(b) strcmp(string(b.Text), 'Scan'), bQ));
e1.Value = fullfile(p3, 'farred'); e2.Value = fullfile(p3, 'red');
scanQ.ButtonPushedFcn(scanQ, struct()); drawnow;
C3 = spt_tracked_channels('load', p3);
assert(numel(C3) == 2 && strcmp(C3(1).key, 'farred') && strcmp(C3(2).folder, 'red'), 'Scan should save farred/ and red/ as the two colours');
dQ = findobj(q, 'Tag', 'trackChan');
assert(isequal(string(dQ.Items), ["farred" "red"]), 'the colours should be farred and red, got %s', strjoin(dQ.Items, ', '));
assert(strcmp(spt_movie_path(p3, '001__red'), fullfile(p3, 'red', '001.tif')), '001__red should be red/001.tif');
e2.Value = fullfile(far, 'red'); scanQ.ButtonPushedFcn(scanQ, struct()); drawnow;   % a folder outside the project
C3 = spt_tracked_channels('load', p3);
assert(strcmp(C3(2).folder, fullfile(far, 'red')), 'a folder outside the project should be saved whole, got %s', C3(2).folder);
assert(strcmp(spt_colour_path(fullfile(p3, 'farred', '002.tif'), C3, 2), fullfile(far, 'red', '002.tif')), 'colour 2 should come from the outside folder');
fprintf('(I) any two folders: farred/ + red/ saved with the project and offered as colours; an outside folder works too\n');
fprintf('\nSPT-APP-TWO-COLOUR SMOKE PASSED.\n');
end
