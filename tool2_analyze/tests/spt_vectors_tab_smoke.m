function spt_vectors_tab_smoke()
%SPT_VECTORS_TAB_SMOKE  The Analysis tool must be able to show what a build already holds: the step
%vectors as arrows, and what the intensity traces say about bleaching.
%
% WHAT IS ASSERTED:
%   1. IT SHARES THE BUILD'S TAB: the vectors and the bleaching read-out sit under the build they
%      describe, in the Analysis tool's one tab — not in the curation tool or the contact-site tool,
%      each of which has its own window.
%   2. LOADING A BUILD FILLS IT: picking a cell lists its tracks, and the tracks you pick get their
%      own vector panel - one quiver each, at true length so two tracks can be compared - framed on
%      them rather than lost on the whole-cell map, where a true-length arrow is two pixels.
%  2b. THE ORGANELLE MASKS go under the tracks in the big panel when the project has segmentations
%      for that cell, and the checkbox takes them away again.
%  2c. THE SELECTION IS ONE SELECTION: clicking a track in the panel points the list at it, across
%      cells when the QC view is pooled, and there is no second cell dropdown to disagree with.
%  2d. THREE PANELS ARE DIAGNOSTICS: the fit-window sweep, the ER/mito distance histogram and the
%      CSD. Off by default, each row folded to NO HEIGHT so the panels beside them take the space,
%      and not computed while off. Ticking the box brings them back, filled for the track and the
%      selection already in force rather than blank until the next click.
%   3. BLEACHING IS READ PER TRACK, and only per track: the picked track's own trace is fitted and
%      reported on its own - how many fluorophores were in THAT spot. There is no per-cell run.
%  3b. THE TRACE IS INTEGRATED INTENSITY MEASURED FROM THE MOVIE: the disk sum less a ring median,
%      other spots masked (spt_spot_intensity), so a track that has bleached fully ends near 0.
%      The radii are controls above the plot and re-measure when changed; a ring edge moved inside
%      the disk is pushed out rather than refused. A cell whose movie cannot be found falls back to
%      the stored disk sum and SAYS it has no background taken off.
%   5. EVERY CONTROL STRIP IN THE TAB IS ONE ROW, and the controls are drawn at full height. The
%      quiver's strip had seven children in six columns: MATLAB appended a row for the seventh and
%      halved them all. The quiver takes its column's height, not a strip's worth less.
%   4. A TRACK IS NAMED AS THE BUILD NAMES IT: the list, the per-track panel, the QC readout and the
%      player over the raw movie all say the track's own trackID, not the column it happens to sit
%      in - on a sliced build those differ, and the ID is what the exports and the contact-site
%      tables use.
%
% Synthetic; reads no dataset.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

proj = fullfile(tempdir, sprintf('spt_vectab_%d', feature('getpid')));
if isfolder(proj), rmdir(proj,'s'); end
ana = fullfile(proj,'analysis'); mkdir(ana);
cleanup = onCleanup(@() rmdir(proj,'s'));

rng(4); nF = 60; nTr = 12; bgTrue = 400; stepTrue = 150;
oneStepTrack = 2; twoStepTrack = 5;          % built to hold one and two emitters
trackId0 = 101;                              % the build numbers its tracks from here, not from 1
pxUm = 0.16; SS = 64; photons = 1500; sig = 1.2;   % one emitter's counts, spread over a 1.2 px PSF
% Twelve tracks on a 4 x 3 grid, 14-19 px apart, so no spot sits in another's disk or ring and the
% measured traces are each one track's own.
[gx, gy] = meshgrid(8 + 14*(0:3), 10 + 19*(0:2));
X = nan(nF,nTr); Y = X; I = nan(nF,nTr); Fr = repmat((0:nF-1)',1,nTr); nEm = zeros(nF,nTr);
for j = 1:nTr
    X(:,j) = (gx(j) - 1)*pxUm + 0.02*cumsum(randn(nF,1));   % X_um = (x_px - 1)*px, as Tool 1 writes it
    Y(:,j) = (gy(j) - 1)*pxUm + 0.02*cumsum(randn(nF,1));
    nEmit = 1 + (j == twoStepTrack);
    e = nEmit*ones(nF,1);
    ts = sort(randperm(nF-30, nEmit) + 15);
    for q = 1:nEmit, e(ts(q)+1:end) = e(ts(q)+1:end) - 1; end
    nEm(:,j) = e;
    I(:,j) = bgTrue + stepTrue*e + (stepTrue/12)*randn(nF,1);   % the STORED value: what a build carries
end
% A movie holding those spots and their bleaching, and two segmentations, so the tab can draw the
% organelle masks under the tracks and measure each track's intensity from the frames.
mkdir(fullfile(proj,'spt')); mkdir(fullfile(proj,'er_seg')); mkdir(fullfile(proj,'mito_seg'));
mvp = fullfile(proj,'spt','cellA.tif');
[PX, PY] = meshgrid(1:SS, 1:SS);
for k = 1:nF
    fm = bgTrue + 8*randn(SS);
    for j = 1:nTr
        cx = X(k,j)/pxUm + 1; cy = Y(k,j)/pxUm + 1;
        fm = fm + nEm(k,j)*photons/(2*pi*sig^2)*exp(-((PX-cx).^2 + (PY-cy).^2)/(2*sig^2));
    end
    if k == 1, imwrite(uint16(fm), mvp); else, imwrite(uint16(fm), mvp, 'WriteMode','append'); end
end
erM = false(SS); erM(10:50, 12:18) = true;
miM = false(SS); miM(34:48, 30:50) = true;
imwrite(uint8(erM)*255, fullfile(proj,'er_seg','cellA.tif'));
imwrite(uint8(miM)*255, fullfile(proj,'mito_seg','cellA.tif'));
T = struct('file','cellA','matrix',cat(3,Fr,X,Y),'frameInterval',0.02,'lengths',repmat(nF,nTr,1), ...
    'steps',hypot(diff(X,1,1),diff(Y,1,1)),'vector',cat(3,diff(X,1,1),diff(Y,1,1)), ...
    'intens',cat(3,I,I,I),'trackIDs',(trackId0:trackId0+nTr-1)', ...
    'calib',struct('pixSizeUm',pxUm,'fovUm',SS*pxUm,'dt_s',0.02,'binNm',30,'precNm',30));
% A SECOND cell, so a click can land on a track that belongs to a different cell from the one the
% list is showing — which is every click made from the pooled QC view, and the only path on which
% the list has to switch cells.
T2 = T; T2.file = 'cellB';
T2.matrix(:,:,2) = T.matrix(:,:,2) + 30;      % well away from cellA, so a click cannot be ambiguous
Tracks = [T T2]; %#ok<NASGU>
save(fullfile(ana,'TrackStruct.mat'),'Tracks','-v7.3');

%% (1) the tab belongs to Tool 2 ---------------------------------------------------------------------
f = spt_analyze_app('analysis'); f.Visible = 'off'; f.Position = [1 1 1600 950];
closer = onCleanup(@() closeQuietly(f));
titles = tabTitles(f);
assert(any(contains(titles, 'Build / Analyse')), ...
    'the build and what is read off it should share ONE tab, got: %s', strjoin(titles, ' | '));
g = spt_analyze_app('contactsites'); g.Visible = 'off';
assert(~any(contains(tabTitles(g), 'Build / Analyse')), 'the contact-site tool should not carry it');
closeQuietly(g);
h = spt_analyze_app('curate'); h.Visible = 'off';
assert(~any(contains(tabTitles(h), 'Build / Analyse')), 'nor should the curation tool');
closeQuietly(h);

%% (2) a build fills it, in the same tab as the build controls ------------------------------------------------------------------------------
selectTab(f, 'Build / Analyse');
pe = findobj(f,'Type','uieditfield');                  % the project, so the segmentations resolve
for q = 1:numel(pe)
    if contains(lower(string(pe(q).Placeholder)),'project')
        pe(q).Value = proj; cb = pe(q).ValueChangedFcn;
        if ~isempty(cb), cb(pe(q), struct('Value',proj)); end
    end
end
drawnow;
f.UserData.loadTracksFile(fullfile(ana,'TrackStruct.mat')); drawnow;
assert(isempty(findobj(f,'Tag','vecCell')), ...
    'there should be no second cell dropdown down here — the QC cell above is the selection');
qcDd = one(findobj(f,'Tag','qcCell'), 'QC cell dropdown');
assert(isequal(qcDd.Items, {'All (pooled)','cellA','cellB'}), ...
    'the build''s cells should be listed once, got %s', strjoin(qcDd.Items,', '));
f.UserData.vecSelect(1); drawnow;
lst = one(findobj(f,'Tag','vecTracks'), 'track list');
assert(numel(lst.Items) == nTr, 'the cell''s %d tracks should be listed, got %d', nTr, numel(lst.Items));
% the fixture numbers its tracks from 101, so a column index would be visibly the wrong number
assert(contains(lst.Items{1}, sprintf('track %d', trackId0)), ...
    'the list should name a track by its build ID, says "%s"', lst.Items{1});
assert(contains(lst.Items{3}, sprintf('track %d', trackId0+2)), ...
    'and each row its own ID, says "%s"', lst.Items{3});
% TrackMate leaves TRACK_ID out of some XML, and the importer writes NaN for it — those rows fall
% back to the column rather than reading "track NaN"
Tnan = T; Tnan.trackIDs(4) = NaN; Tracks = [Tnan T2]; %#ok<NASGU>
save(fullfile(ana,'NanIds.mat'),'Tracks','-v7.3');
f.UserData.loadTracksFile(fullfile(ana,'NanIds.mat')); drawnow;
f.UserData.vecSelect(1); drawnow;
assert(contains(lst.Items{4}, 'track 4') && ~contains(lower(lst.Items{4}),'nan'), ...
    'a track with no TRACK_ID should fall back to its column, says "%s"', lst.Items{4});
assert(contains(lst.Items{5}, sprintf('track %d', trackId0+4)), 'and its neighbours keep their IDs');
f.UserData.loadTracksFile(fullfile(ana,'TrackStruct.mat')); drawnow;
f.UserData.vecSelect(1); drawnow;
axMain = one(findobj(f,'Type','axes'), 'main tracks panel', ...
    @(a) contains(lower(char(strjoin(string(a.Title.String),' '))), 'tracks (click one)'));
axQ = one(findobj(f,'Tag','vecAxes'), 'step-vector panel');
q = findobj(axQ, 'Type', 'quiver');
assert(numel(q) == numel(lst.Value), ...
    'one quiver per picked track in the vector panel: %d picked, %d drawn', numel(lst.Value), numel(q));
assert(isempty(findobj(axMain,'Type','quiver')), ...
    ['the whole-cell map should NOT carry the arrows: at true length they are a couple of pixels ' ...
     'there, which is why they have a panel framed on the picked tracks']);
assert(numel(q(1).UData) == nF-1, 'a %d-localization track has %d steps, got %d arrows', nF, nF-1, numel(q(1).UData));
j = lst.Value(end);                                   % findobj returns newest first
assert(max(abs(q(1).UData(:) - T.vector(:,j,1))) < 1e-12, 'the arrows are not the track''s own vectors');

%% (2b) the organelle masks, and the checkbox that removes them ---------------------------------------
nImg = numel(findobj(axMain,'Type','image'));
assert(nImg == 2, 'the ER and mito masks should be drawn under the tracks (got %d images)', nImg);
chk = one(findobj(f,'Tag','vecOrg'), 'ER/mito checkbox');
chk.Value = false; chk.ValueChangedFcn(chk, struct()); drawnow;
assert(isempty(findobj(axMain,'Type','image')), 'unticking ER/mito should take the masks away');
chk.Value = true;  chk.ValueChangedFcn(chk, struct()); drawnow;
assert(numel(findobj(axMain,'Type','image')) == 2, 'and ticking it should bring them back');

%% (2c) one selection: a click in the panel moves the list ---------------------------------------------
want = 7;
f.UserData.qcSelect(want); drawnow;
assert(isequal(lst.Value, want), 'clicking track %d in the panel should select it in the list (list says %s)', ...
    want, mat2str(lst.Value));
% ACROSS CELLS. Picking a cell below points the big panel at it, so the two halves always show the
% same cell — but the QC panel can also be put back on ALL (pooled), and then a click can land on a
% track of a cell the list is not showing. The list has to follow it there, cell dropdown included.
f.UserData.vecSelect(1); drawnow;
assert(isequal(f.UserData.vecCell(), 1), 'the list should be showing cellA to start');
assert(strcmp(char(qcDd.Value), 'cellA'), ...
    'and the big panel should have followed it to cellA (it shows %s)', char(qcDd.Value));
% naming a cell UP THERE is the selection for the whole tab, list included
qcDd.Value = 'cellB'; qcDd.ValueChangedFcn(qcDd, struct()); drawnow;
assert(isequal(f.UserData.vecCell(), 2), 'picking cellB above should fill the list from cellB');
% and from the pooled view a click can land on any cell's track; the list follows it there.
% Order matters: vecSelect points the QC cell back at that cell, which would undo the pooling.
qcDd.Value = 'cellA'; qcDd.ValueChangedFcn(qcDd, struct()); drawnow;
assert(isequal(f.UserData.vecCell(), 1), 'back on cellA before the pooled click');
qcDd.Value = 'All (pooled)'; qcDd.ValueChangedFcn(qcDd, struct()); drawnow;
assert(isequal(f.UserData.vecCell(), 1), 'pooling the panel should leave the list where it was');
f.UserData.qcSelectIn(2, 4); drawnow;
assert(isequal(f.UserData.vecCell(), 2), 'a click on a cellB track should move the list to cellB');
assert(isequal(lst.Value, 4), 'and select that track in it (list says %s)', mat2str(lst.Value));
qcDd.Value = 'cellA'; qcDd.ValueChangedFcn(qcDd, struct()); drawnow;

%% (2d) the sweep is folded away until asked for --------------------------------------------------------
dg = one(findobj(f,'Tag','qcDiag'), 'diagnostics checkbox');
assert(~dg.Value, 'the diagnostics should be off by default');
axSw = one(findobj(f,'Type','axes'), 'sweep axes', ...
    @(a) contains(lower(char(strjoin(string(a.Title.String),' '))), 'fit window'));
axEr = one(findobj(f,'Type','axes'), 'ER/mito distance axes', ...
    @(a) contains(lower(char(strjoin(string(a.Title.String),' '))), 'er / mito distance'));
axCs = one(findobj(f,'Type','axes'), 'CSD axes', ...
    @(a) contains(lower(char(strjoin(string(a.Title.String),' '))), 'csd'));
for hh = [axSw axEr axCs]
    assert(strcmp(hh.Visible,'off'), '"%s" should be hidden, not just empty', ...
        char(strjoin(string(hh.Title.String),' ')));
end
rp = axSw.Parent; lp = axEr.Parent;
axDt = one(findobj(f,'Tag','qcDtrace'), 'stepwise D(t) axes');
axMs = one(findobj(f,'Tag','qcMSD'), 'MSD axes');
assert(isequal(axDt.Parent, axMs.Parent) && ~isequal(axDt.Parent, rp), ...
    'the stepwise D(t) and the MSD fit should share one row, side by side');
assert(numel(axDt.Parent.ColumnWidth) == 2, 'two columns in that row, got %d', numel(axDt.Parent.ColumnWidth));
assert(isequal(axCs.Parent, lp), 'the ER/mito and CSD panels share the left column');
assert(isequal(rp.RowHeight{3}, 0), 'the sweep row should take no height');
assert(numel(rp.RowHeight) == 3, ...
    ['the right column should be three rows — the player, the two per-track plots sharing one, ' ...
     'and the folded sweep — got %d'], numel(rp.RowHeight));
assert(isequal(lp.RowHeight{3}, 0) && isequal(lp.RowHeight{5}, 0), ...
    'the ER/mito and CSD rows should take no height, so the D distribution gets it');
assert(isequal(lp.RowHeight{4}, '1x'), 'the D distribution stays — it is not a diagnostic');
f.UserData.qcSelect(3); drawnow;
% The title is the witness: it says "(click a track)" until the sweep is actually computed, and this
% fixture's build carries no MSD, so whether lines appear says nothing either way.
swTitle = @() char(strjoin(string(axSw.Title.String),' '));
assert(contains(swTitle(),'click a track'), ...
    'a hidden sweep should not be computed — its title moved to "%s"', swTitle());
dg.Value = true; dg.ValueChangedFcn(dg, struct()); drawnow;
for hh = [axSw axEr axCs]
    assert(strcmp(hh.Visible,'on'), '"%s" should come back', char(strjoin(string(hh.Title.String),' ')));
end
assert(isequal(rp.RowHeight{3},'1x') && isequal(lp.RowHeight{3},'1x') && isequal(lp.RowHeight{5},'1x'), ...
    'and their rows should take height again');
assert(~contains(swTitle(),'click a track'), ...
    'the sweep should be computed for the track already selected, not left blank until the next click');
assert(~isempty(findobj(axCs,'Type','line')) || contains(lower(char(strjoin(string(axCs.Title.String),' '))),'not in this'), ...
    'the CSD should be filled (or say the build has none), not left blank');
dg.Value = false; dg.ValueChangedFcn(dg, struct()); drawnow;
for hh = [axSw axEr axCs]
    assert(strcmp(hh.Visible,'off'), 'unticking should fold them away again');
end

%% (2e) the QC readout names the track too --------------------------------------------------------------
f.UserData.qcSelect(3); drawnow;
qcTxt = '';
for q = 1:numel(findobj(f,'Type','uilabel'))
    hs = findobj(f,'Type','uilabel'); tq = char(strjoin(string(hs(q).Text),' '));
    if contains(tq,'spots ·') && contains(tq,'D ='), qcTxt = tq; break; end
end
assert(contains(qcTxt, sprintf('track %d', trackId0+2)), ...
    'the QC readout should name the track by its build ID: "%s"', qcTxt);

%% (3) the per-track read-out — the only bleaching there is now -------------------------------------------------------------------------
axT = one(findobj(f,'Tag','trkIntAxes'), 'per-track intensity axes');
lst.Value = twoStepTrack; lst.ValueChangedFcn(lst, struct()); drawnow;
tt = char(strjoin(string(axT.Title.String), ' '));
assert(contains(tt, sprintf('track %d', trackId0 + twoStepTrack - 1)), ...
    'the per-track plot should name the track by its build ID: "%s"', tt);
assert(contains(tt, '2 step'), ...
    'track %d was built with two bleaching steps and the per-track fit should say so: "%s"', twoStepTrack, tt);
assert(~isempty(findobj(axT,'Type','line')), 'the track''s trace and its fitted steps should be drawn');
lst.Value = oneStepTrack; lst.ValueChangedFcn(lst, struct()); drawnow;
tt1 = char(strjoin(string(axT.Title.String), ' '));
assert(contains(tt1, '1 step'), 'a one-emitter track should read one step: "%s"', tt1);

%% (3b) integrated, measured from the movie, with radii the user sets ------------------------------------
sub = @() char(strjoin(string(axT.Subtitle.String), ' '));
assert(contains(sub(), 'integrated') && contains(sub(), 'ring 5–8 px') && contains(sub(), 'masked'), ...
    'the trace should be the integrated intensity less a masked 5-8 px ring: "%s"', sub());
fin = str2double(regexp(tt1, 'final (-?\d+)', 'tokens', 'once'));
assert(abs(fin) < 0.15*photons, ...
    'background taken off, a fully bleached spot should end near 0, not at the background: final %g', fin);
spR = one(findobj(f,'Tag','intSpotR'), 'spot radius spinner');
rIn = one(findobj(f,'Tag','intRingIn'), 'ring inner spinner');
rOut = one(findobj(f,'Tag','intRingOut'), 'ring outer spinner');
spR.Value = 2.5; spR.ValueChangedFcn(spR, struct()); drawnow;
assert(contains(sub(), 'spot r 2.5 px'), 'changing the spot radius should re-measure: "%s"', sub());
rOut.Value = 4; rOut.ValueChangedFcn(rOut, struct()); drawnow;     % inside the inner edge
assert(rOut.Value > rIn.Value, 'a ring whose outer edge is inside its inner one should be pushed out');
spR.Value = 3; rIn.Value = 5; rOut.Value = 8; rOut.ValueChangedFcn(rOut, struct()); drawnow;
% cellB has no movie: the stored disk sum, and a subtitle that says what it is
qcDd.Value = 'cellB'; qcDd.ValueChangedFcn(qcDd, struct()); drawnow;
lst.Value = oneStepTrack; lst.ValueChangedFcn(lst, struct()); drawnow;
assert(contains(sub(), 'NO background'), ...
    'with no movie the trace is the stored sum and must say so: "%s"', sub());
qcDd.Value = 'cellA'; qcDd.ValueChangedFcn(qcDd, struct()); drawnow;
fprintf('(3b) "%s"; final level %g; radii re-measure; no movie -> stored sum, said so\n', sub(), fin);

%% (5) control strips are one row, and the quiver has its column's height ------------------------------
tab = axQ; while ~isa(tab,'matlab.ui.container.Tab'), tab = tab.Parent; end
ctl = {'matlab.ui.control.Button','matlab.ui.control.StateButton','matlab.ui.control.NumericEditField', ...
       'matlab.ui.control.EditField','matlab.ui.control.Label','matlab.ui.control.DropDown', ...
       'matlab.ui.control.CheckBox','matlab.ui.control.Spinner'};
for gl = findall(tab,'Type','uigridlayout')'
    if numel(gl.ColumnWidth) > 1 && any(ismember(arrayfun(@class, gl.Children, 'uni', 0), ctl))
        assert(numel(gl.RowHeight) == 1, ['a control strip wrapped onto %d rows: %d children, ' ...
            '%d ColumnWidth entries'], numel(gl.RowHeight), numel(gl.Children), numel(gl.ColumnWidth));
    end
end
low = [findall(axQ.Parent,'Type','uidropdown'); findall(axQ.Parent,'Type','uispinner'); ...
       findall(axQ.Parent,'Type','uicheckbox'); findall(axT.Parent,'Type','uispinner')];
hgt = arrayfun(@(h) h.Position(4), low);
assert(all(hgt >= 18), 'every control above the quiver and the trace should be drawn at full height, got %s', ...
    mat2str(round(hgt')));
colH = axQ.Parent.Position(4);
assert(axQ.Position(4) >= colH - 32, 'the quiver should take its column''s height less one control row (%g of %g)', ...
    axQ.Position(4), colH);
fprintf('(5) control strips one row, controls %d-%d px tall; quiver %d x %d px\n', ...
    round(min(hgt)), round(max(hgt)), round(axQ.Position(3)), round(axQ.Position(4)));

fprintf('Build / Analyse: %d listed as "%s"…, %d quivers at true length; per-track fit read "%s"\n', ...
    nTr, lst.Items{1}, numel(q), tt1);
fprintf('\nVECTORS-TAB SMOKE PASSED.\n');
end

% ================================================================================================
function closeQuietly(h)
try, if ~isempty(h) && isgraphics(h), close(h); end, catch, end
end

function t = tabTitles(f)
tg = findobj(f,'Type','uitabgroup');
t = string({tg(1).Children.Title});
end

function selectTab(f, name)
tg = findobj(f,'Type','uitabgroup'); tabs = tg(1).Children;
sel = arrayfun(@(t) contains(string(t.Title), name), tabs);
if any(sel), tg(1).SelectedTab = tabs(find(sel,1)); end
drawnow;
end

function h = one(hs, what, test)
if nargin >= 3, hs = hs(arrayfun(@(x) safe(test,x), hs)); end
assert(~isempty(hs), 'could not find the %s', what);
h = hs(1);
end
function tf = safe(test, x), try, tf = logical(test(x)); catch, tf = false; end, end
