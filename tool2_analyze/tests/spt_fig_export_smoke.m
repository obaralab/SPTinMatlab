function spt_fig_export_smoke()
%SPT_FIG_EXPORT_SMOKE  The slide-figure export can POOL CELLS, and every file says which cells it
%describes.
%
% WHAT IS ASSERTED:
%   1. THE EXPORT IS DRIVABLE WITHOUT THE DIALOG (fig.UserData.figExport). pickFigs blocks in
%      uiwait, so an export reachable only through the dialog is an export nothing can regress-test
%      — and the pooling is the part most worth testing, because it re-measures cells the tab has
%      never drawn.
%   2. THREE SCOPES REACH THREE DIFFERENT SETS: the cell on screen, every built cell, and an
%      explicit list. 'all' over a two-cell build must not quietly export one cell's tracks.
%   3. EVERY FILE IS NAMED AFTER ITS OWN SCOPE. A pooled figure carrying a single cell's name in
%      its filename is a mislabelled figure and would be read as that cell's result — nothing in
%      the image itself would contradict it. One cell -> that cell's name; several -> pooledNcells,
%      count included, or two pooled exports over different cell sets would collide on one name.
%   4. THE POOLED FIGURE SAYS SO IN THE TITLE. A filename is lost the moment the PNG is pasted into
%      a slide; "n = 24 over 2 cells" survives.
%   5. THE DIALOG IS NINE ROWS. A uigridlayout handed more children than cells does not error and
%      does not squeeze them into the last cell — it GROWS A ROW, and the controls are then flattened
%      with nothing on screen to say why. Counting children against rows x cols can never catch it:
%      by the time anything is measurable MATLAB has already added the row. The row count is the
%      signature, and this dialog is declared [9 1].
%   6. THE CELL LIST IS IN THE DIALOG, multi-select, and lists the built cells by name.
%
% Synthetic; writes into tempdir only.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

proj = fullfile(tempdir, sprintf('spt_figexp_%d', feature('getpid')));
if isfolder(proj), rmdir(proj,'s'); end
ana = fullfile(proj,'analysis'); mkdir(ana);
cleanup = onCleanup(@() rmdir(proj,'s')); %#ok<NASGU>

% ---- two cells, and inside each a FAST and a SLOW group, so a D-coloured figure has something to
% separate and a pooled figure has two populations to show.
% A HEAVY TAIL, deliberately: ONE fast track in forty, two decades above the rest. That shape is
% what exposed the colour-scale defect — under a 5th-95th percentile clip the bar stopped inside
% the slow bulk and the fast track was painted as though it were ~60x slower, with nothing in the
% image to say so.
%
% The tail is one track in forty ON PURPOSE. With two in twenty a 95th percentile still lands
% among the fast tracks and the clipped code would pass (7) — the test has to be able to fail.
rng(11); nF = 40; pxUm = 0.16; dt = 0.02;
D_SLOW = 0.005; D_FAST = 0.30;
Tracks = [];
for c = 1:2
    nTr = 20; X = nan(nF,nTr); Y = X; Fr = repmat((0:nF-1)',1,nTr);
    for j = 1:nTr
        Dj = D_SLOW; if c == 1 && j == nTr, Dj = D_FAST; end
        sj = sqrt(2*Dj*dt);                            % per-axis step sd for that D
        X(:,j) = 2 + 0.6*j + sj*cumsum(randn(nF,1));
        Y(:,j) = 2 + 0.6*c + sj*cumsum(randn(nF,1));
    end
    % MSD as the importer stores it, [lag x track] in um^2 — without it every D is NaN and the
    % D-colour path would never be exercised at all.
    nL = nF-1; MSD = nan(nL,nTr);
    for j = 1:nTr
        for L = 1:nL
            dx = X(1+L:end,j)-X(1:end-L,j); dy = Y(1+L:end,j)-Y(1:end-L,j);
            MSD(L,j) = mean(dx.^2 + dy.^2);
        end
    end
    T = struct('file',sprintf('cell%c', 'A'+c-1), 'matrix',cat(3,Fr,X,Y), ...
        'frameInterval',dt, 'lengths',repmat(nF,nTr,1), 'MSD',MSD, ...
        'steps',hypot(diff(X,1,1),diff(Y,1,1)), 'trackIDs',(100*c:100*c+nTr-1)', ...
        'calib',struct('pixSizeUm',pxUm,'fovUm',64*pxUm,'dt_s',dt,'binNm',30,'precNm',30));
    if isempty(Tracks), Tracks = T; else, Tracks(end+1) = T; end %#ok<AGROW>
end
save(fullfile(ana,'TrackStruct.mat'),'Tracks','-v7.3');

f = spt_analyze_app('analysis'); f.Visible = 'off'; f.Position = [1 1 1600 950];
closer = onCleanup(@() closeQuietly(f)); %#ok<NASGU>
selectTab(f, 'Build / Analyse');
pe = findobj(f,'Type','uieditfield');
for q = 1:numel(pe)
    if contains(lower(string(pe(q).Placeholder)),'project')
        pe(q).Value = proj; cb = pe(q).ValueChangedFcn;
        if ~isempty(cb), cb(pe(q), struct('Value',proj)); end
    end
end
drawnow;
f.UserData.loadTracksFile(fullfile(ana,'TrackStruct.mat')); drawnow;

outDir = fullfile(ana,'exports','figures');

%% (1) the button is there, and the headless twin works -------------------------------------------
assert(~isempty(findobj(f,'Tag','qcExpFigs')), ...
    'the Figures export should still be a button on the tab, not only a hook');
assert(isfield(f.UserData,'figExport'), ...
    'the export must be drivable without the dialog or the pooled path cannot be tested');

%% (2+3) three scopes, three names ----------------------------------------------------------------
% 'all' over both cells
made = f.UserData.figExport({'centred'}, 'cell', 'all');
assert(numel(made) == 1, 'pooled export should write exactly one file, wrote %d', numel(made));
[~, nm] = fileparts(made{1});
assert(startsWith(nm, 'pooled2cells_centred-bycell_'), ...
    ['a figure pooling two cells must be NAMED as pooling two cells; got "%s". A pooled figure ' ...
     'under one cell''s name is read as that cell''s figure.'], nm);

% an explicit list of one cell: named after that cell, not "pooled"
made2 = f.UserData.figExport({'centred'}, 'uniform', 2);
[~, nm2] = fileparts(made2{1});
assert(startsWith(nm2, 'cellB_centred_'), ...
    'an export of cell 2 alone should carry cellB''s name; got "%s"', nm2);

% the SAME pooled set under a different colour mode must not land on the same name: a folder
% listing has to distinguish them, and a timestamp one second apart does not.
madeD = f.UserData.figExport({'centred'}, 'D', 'all');
[~, nmD] = fileparts(madeD{1});
assert(~strcmp(extractBefore(nmD,'_20'), extractBefore(nm,'_20')), ...
    'two colour modes over one cell set produced the same filename stem: "%s"', nmD);

% the cell on screen
qcDd = one(findobj(f,'Tag','qcCell'), 'QC cell dropdown');
qcDd.Value = 'cellA'; cb = qcDd.ValueChangedFcn; if ~isempty(cb), cb(qcDd,[]); end
drawnow;
made3 = f.UserData.figExport({'centred'}, 'uniform', 'shown');
[~, nm3] = fileparts(made3{1});
assert(startsWith(nm3, 'cellA_centred_'), ...
    '"as shown" should export the displayed cell under its own name; got "%s"', nm3);

% and the three are distinct sets, not the same tracks three times
assert(numel(unique({nm, nm2, nm3})) == 3, 'the three scopes collapsed onto one name');
assert(isfolder(outDir), 'figures should land in analysis/exports/figures/');

%% (4) the pooled figure states its own scope in the title ----------------------------------------
% Read as TEXT, from what the export reports. In the PNG the title is pixels, so this is the only
% way to check the one sentence that still identifies a pooled figure after it leaves the folder.
[~, tAll] = f.UserData.figExport({'centred'}, 'cell', 'all');
assert(contains(tAll{1},'over 2 cells'), ...
    ['a pooled centred figure must say so in the TITLE — the filename is gone the moment the PNG ' ...
     'is pasted into a slide. Title was: "%s"'], tAll{1});
assert(contains(tAll{1},'one colour per cell'), ...
    'and it should say how it is coloured; got "%s"', tAll{1});
[~, tOne] = f.UserData.figExport({'centred'}, 'uniform', 2);
assert(~contains(tOne{1},'over '), ...
    'a single-cell figure must not claim to pool cells; got "%s"', tOne{1});
% colouring by cell on a ONE-cell set is a legend of one: it should fall back and say nothing
[~, tFb] = f.UserData.figExport({'centred'}, 'cell', 2);
assert(~contains(tFb{1},'per cell'), ...
    ['with one cell there is nothing to colour by, so the title should not claim a per-cell ' ...
     'encoding; got "%s"'], tFb{1});

%% (5+6) the dialog: nine rows, and the cell list is in it ----------------------------------------
info = inspectFigDialog(f);
assert(info.opened, 'pressing Figures… should open the export dialog');
assert(isequal(info.rows, 10), ...
    ['the export dialog is declared [10 1]; it reports %d rows, so a child has no cell of its own ' ...
     'and MATLAB has grown a row — every control in it is now flattened.'], info.rows);
assert(info.hasList, 'the dialog should carry the cell list');
assert(strcmp(info.multi,'on'), 'the cell list must be multi-select — picking cells is the point');
for want = ["cellA","cellB"]
    assert(any(contains(info.items, want)), ...
        'the cell list should offer %s; it offers: %s', want, strjoin(info.items,' | '));
end
assert(any(strcmp(info.scopeData,'all')) && any(strcmp(info.scopeData,'pick')), ...
    'the scope dropdown should offer pooling all cells AND picking them; got: %s', ...
    strjoin(string(info.scopeData),' | '));
assert(any(strcmp(info.colourData,'cell')), ...
    'colouring by cell is what shows whether a pooled cloud is one cell dominating; got: %s', ...
    strjoin(string(info.colourData),' | '));
assert(any(strcmp(info.fmtData,'pdf')) && any(strcmp(info.fmtData,'png')), ...
    'the dialog should offer an editable vector file as well as a raster one; got: %s', ...
    strjoin(string(info.fmtData),' | '));

%% (9) PDF is actually VECTOR, not a picture of a plot ---------------------------------------------
% A rasterized "vector" export does not announce itself: the PDF opens, it is the right size, and
% not one stroke in it can be selected. Two checks, because one alone would miss it.
%
% Measured on R2024b: exportgraphics emits the tracks' alpha as a PDF ExtGState (/CA) and keeps
% every stroke a path. The ONE raster element it always embeds is the colour bar's gradient strip,
% so the no-image check is made on a figure that has no colour bar.
pdfs = f.UserData.figExport({'centred'}, 'uniform', 'all', 'pdf');
assert(endsWith(pdfs{1}, '.pdf'), 'asking for pdf should write a .pdf; got %s', pdfs{1});
raw = fileread(pdfs{1});
assert(~contains(raw, '/Subtype /Image') && ~contains(raw, '/Subtype/Image'), ...
    ['the PDF holds an embedded raster image, so the figure was rasterized on the way out and ' ...
     'nothing in it is editable — which is the one thing the PDF option is for.']);
assert(contains(raw, '/ExtGState') && contains(raw, '/CA '), ...
    ['the tracks'' transparency is missing from the PDF, so the strokes were either flattened or ' ...
     'drawn opaque — either way the density that the overlap shows is gone from the figure.']);
% and the D figure, colour bar and all, still writes
pdfD = f.UserData.figExport({'centred'}, 'D', 'all', 'pdf');
assert(endsWith(pdfD{1}, '.pdf') && isfile(pdfD{1}), 'the D-coloured PDF should be written too');
% and the raster option still writes a raster
pngs = f.UserData.figExport({'centred'}, 'uniform', 'all', 'png');
assert(endsWith(pngs{1}, '.png'), 'asking for png should write a .png; got %s', pngs{1});
both = f.UserData.figExport({'centred'}, 'uniform', 'all', 'both');
assert(numel(both) == 2 && any(endsWith(both,'.pdf')) && any(endsWith(both,'.png')), ...
    '"both" should write one of each; wrote %d file(s)', numel(both));

%% (7) the D colour scale REACHES the fast tracks --------------------------------------------------
% The reported defect: a selection holding tracks at 0.4 um^2/s whose colour bar stopped at 0.08.
% The cause was a 5th-95th percentile clip; the fast molecules are exactly the top few percent, so
% the clip removed the population the figure exists to show and drew those tracks in the colour of
% a value sixty times smaller, with nothing in the image to say so.
[~, tD] = f.UserData.figExport({'centred'}, 'D', 'all');
head = extractAfter(string(tD{1}), 'coloured by D ');
assert(strlength(head) > 0, ...
    ['a D-coloured figure must STATE the range its colours cover, or a scale that silently ' ...
     'excludes the fast population looks exactly like one that does not. Title: "%s"'], tD{1});
parts = split(head, char(8211));                      % en dash between the two bounds
assert(numel(parts) >= 2, 'the title should state both bounds; got "%s"', tD{1});
loD = sscanf(char(parts(1)), '%g', 1);
hiD = sscanf(char(parts(2)), '%g', 1);
assert(hiD >= 0.5*D_FAST, ...
    ['the colour scale must reach the FASTEST track drawn. The fast tracks are at ~%.3g um^2/s ' ...
     'and the bar stops at %.3g — tracks above the top of a scale are not left out of the figure, ' ...
     'they are drawn in the top colour and read as that value.'], D_FAST, hiD);
assert(loD <= 2*D_SLOW, ...
    'and down to the slowest: the bulk is at ~%.3g um^2/s, the bar starts at %.3g', D_SLOW, loD);
assert(contains(tD{1},'(log)'), ...
    ['across two decades the scale should be logarithmic — on a linear scale the whole slow bulk ' ...
     'collapses into the bottom colour. Title: "%s"'], tD{1});

%% (8) a figure is never FILED under an encoding it does not carry ---------------------------------
% Colouring by cell over a single cell falls back to a flat colour. The title says so; the filename
% must agree, or the folder claims a per-cell map that the image does not contain.
madeFb = f.UserData.figExport({'centred'}, 'cell', 2);
[~, nmFb] = fileparts(madeFb{1});
assert(~contains(nmFb,'bycell'), ...
    'a figure that fell back to one colour should not be filed as a per-cell map; got "%s"', nmFb);

fprintf('spt_fig_export_smoke: OK\n');
end

% ================================ helpers ================================

function info = inspectFigDialog(f)
% Press Figures… and read the modal dialog while it is up, then Cancel it. The callback blocks in
% uiwait, so the inspection has to happen from a timer — uiwait runs the event loop, which is what
% makes a timer callback the only thing that can reach the dialog at all.
info = struct('opened',false,'rows',NaN,'hasList',false,'multi','', ...
              'items',strings(1,0),'scopeData',{{}},'colourData',{{}},'fmtData',{{}});
btn = one(findobj(f,'Tag','qcExpFigs'), 'Figures button');
st = struct('info',info,'ticks',0);
t = timer('Period',0.4,'ExecutionMode','fixedSpacing','TasksToExecute',25,'TimerFcn',@tick);
start(t);
cbb = btn.ButtonPushedFcn;
try, cbb(btn,[]); catch ME, stop(t); delete(t); rethrow(ME); end
stop(t); delete(t);
info = st.info;

    function tick(~,~)
        st.ticks = st.ticks + 1;
        d = findall(groot,'Type','figure','Name','Export figures');
        if isempty(d)
            if st.ticks >= 25
                % Never appeared: release anything waiting so the smoke fails on an assert rather
                % than hanging forever with no output.
                delete(findall(groot,'Type','figure','Name','Export figures'));
            end
            return
        end
        d = d(1);
        % The window can exist before its controls do. Read it only once the Cancel button is there,
        % i.e. once it is fully built: deleting a half-built dialog makes the code still building it
        % fail ("'Parent' cannot be set to a deleted object"), which is what happened under load.
        if isempty(findobj(d,'Type','uibutton','Text','Cancel'))
            if st.ticks >= 25, delete(d); end      % never finished: release it so an assert fails
            return
        end
        i2 = st.info; i2.opened = true;
        gls = findobj(d,'Type','uigridlayout');
        % the OUTER layout is the one whose parent is the figure
        for q = 1:numel(gls)
            if isequal(gls(q).Parent, d), i2.rows = numel(gls(q).RowHeight); break; end
        end
        lb = findobj(d,'Type','uilistbox');
        if ~isempty(lb)
            i2.hasList = true; i2.multi = char(lb(1).Multiselect);
            i2.items = string(lb(1).Items);
        end
        dds = findobj(d,'Type','uidropdown');
        for q = 1:numel(dds)
            dq = dds(q).ItemsData;
            if iscell(dq) && any(strcmp(dq,'all')),     i2.scopeData  = dq; end
            if iscell(dq) && any(strcmp(dq,'uniform')), i2.colourData = dq; end
            if iscell(dq) && any(strcmp(dq,'pdf')),     i2.fmtData    = dq; end
        end
        st.info = i2;
        bs = findobj(d,'Type','uibutton');
        for q = 1:numel(bs)
            if strcmp(bs(q).Text,'Cancel'), bs(q).ButtonPushedFcn(bs(q),[]); return; end
        end
        delete(d);
    end
end

function h = one(h, what)
assert(~isempty(h), 'expected to find the %s', what);
h = h(1);
end

function selectTab(f, name)
tg = findobj(f,'Type','uitabgroup');
for q = 1:numel(tg)
    for k = 1:numel(tg(q).Children)
        if contains(string(tg(q).Children(k).Title), name)
            tg(q).SelectedTab = tg(q).Children(k); drawnow; return
        end
    end
end
error('no tab named %s', name);
end

function closeQuietly(f)
try, if isgraphics(f), delete(f); end, catch, end
end
