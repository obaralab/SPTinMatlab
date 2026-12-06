function api = spt_engage_tab(parent, ctx)
%SPT_ENGAGE_TAB  Tool 4's Engagement tab: are molecules slowed where they meet the organelle?
%
%   api = spt_engage_tab(parent, ctx)
%
% Per CELL, not per site: it asks whether molecules are slowed where they meet the organelle, which
% needs no contact-site mapping at all, only the per-localization distance the build already
% carries. That makes it usable on a plate of cells that were never picked or mapped. The drivers
% are cs_mito_engage (the D ratio), cs_track_occupancy, cs_zone_kinetics and cs_engage_examples.
%
% Built into `parent` (the tab), and it keeps its own state: the controls, the last result and the
% example selection. Everything it needs from the rest of the tool arrives in CTX, so this file can
% be read, changed and tested on its own:
%
%   ctx.tracks()            the active build, loaded if it is not yet; [] when there is none
%   ctx.projectDir()        the project folder ('' when none is set)
%   ctx.anaDir()            the project's analysis folder (creating it); '' when there is no project
%   ctx.exptCtl()           the Experiment tab's controller (conditions per cell), or []
%   ctx.keepCells(T)        [keep, nDrop]: the cells of T the Experiment tab has not marked EXCLUDE
%                           (the app's own rule, so the picker, the export and this tab agree)
%   ctx.resolveOverlay(b)   the overlay paths of cell b (its .seg.<key> is the organelle mask)
%   ctx.trackPx(k)          the pixel size, um, of build cell k
%   ctx.log(s)              a line in the build log
%
% api: .refreshKeys(T)     re-read which channels can be the zone, from build T (the app calls it
%                          when the build changes)
%      .examples(path)     write the example tracks to PATH without the Save dialog (the smokes)
%
% It reads the app's state and never changes it, except that asking for the build loads the active
% one when none is loaded yet, as every tab does.

% ---- the tab's own state --------------------------------------------------------------------
engExN=0; engDropC=0; bEngEx=[]; engOccT=[]; engEngF=[]; engDd=[]; engKey=[]; engD0=[]; engD1=[];
engN=[]; engSig=[]; engMin=[]; engTbl=[]; engLbl=[]; engAxEx=[]; engNEx=[];
engExTracks=[];   % the CURATED cells the example selection was made on — see engageExampleSel
engAxCell=[]; engAxScan=[]; engLast=[];

buildEngageTab(parent);
api = struct('refreshKeys', @refreshKeys, 'examples', @onEngageExamples);

    function buildEngageTab(parent)
        g = uigridlayout(parent,[3 1],'RowHeight',{34,26,'1x'},'Padding',[10 10 10 10],'RowSpacing',6);
        r = uigridlayout(g,[1 18],'ColumnWidth',{36,120, 36,64, 56,48,48,36, 62,50, 52,48, 62,50, 78, 78, 42, 112}, ...
            'Padding',[0 0 0 0],'ColumnSpacing',5);
        uilabel(r,'Text','data','HorizontalAlignment','right');
        engDd = uidropdown(r,'Items',{'current project','experiment (all folders)'},'Value','current project', ...
            'Tooltip','This project''s active build, or every folder in the Experiment tab (each folder''s own build).');
        uilabel(r,'Text','near','HorizontalAlignment','right');
        engKey = uidropdown(r,'Items',{'mito','er'},'ItemsData',{'mito','er'},'Value','mito', ...
            'Tooltip',['Which channel counts as the interface: a reference channel (an organelle ' ...
            'mask, signed distance), or in a two-colour build the cell''s other colour (the ' ...
            'distance to its nearest spot at the same timepoint; 5 um where none is near, left ' ...
            'out where that colour was not imaged).'], ...
            'DropDownOpeningFcn',@(s,e) refreshKeys(ctx.tracks()));
        uilabel(r,'Text','distance µm','HorizontalAlignment','right', ...
            'Tooltip',['The engagement zone: a step counts as BOUND when it STARTS at a signed ' ...
            'distance <= this. The distance is SIGNED — negative is INSIDE the organelle mask — so ' ...
            'd = 0.1 means "inside, or within 100 nm outside", and everything inside is already ' ...
            'included. Set a NEGATIVE d to require being at least that far inside. ' ...
            'The two boxes are the ENDS of a scan and the third is how many values between them ' ...
            '(6 over 0.01-0.3 gives 0.01, 0.068, 0.126, 0.184, 0.242, 0.3). Scan rather than fixing ' ...
            'one value: the distance at which the contrast disappears is itself a result — roughly ' ...
            'the depth of the engaged layer — and one number chosen up front hides it.']);
        % NEGATIVE thresholds are allowed. The distance is SIGNED — negative is inside the mask —
        % and the zone test is `dist <= d`, so a positive d already includes everything inside plus
        % a shell of that width outside. A NEGATIVE d asks the stricter question: count only what is
        % at least |d| INSIDE the organelle. The limits used to start at 0.01, which made that
        % question unaskable and left the impression that inside-the-mask localizations were being
        % missed. They never were.
        engD0 = uispinner(r,'Limits',[-2 5],'Value',0.05,'Step',0.05,'ValueDisplayFormat','%.3g');
        engD1 = uispinner(r,'Limits',[-2 5],'Value',0.30,'Step',0.05,'ValueDisplayFormat','%.3g');
        engN  = uispinner(r,'Limits',[1 20],'Value',6,'Step',1,'Tooltip','How many distances to scan between those two.');
        uilabel(r,'Text','precision nm','HorizontalAlignment','right', ...
            'Tooltip','Localization precision, for the noise floor subtracted from every step.');
        engSig = uispinner(r,'Limits',[0 500],'Value',30,'Step',5);
        uilabel(r,'Text','min steps','HorizontalAlignment','right', ...
            'Tooltip',['A cell needs this many steps in EACH class — bound AND free — before a D ' ...
            'ratio is reported; below it the row shows a dash and says "too few steps (bound N, ' ...
            'free M)". It guards the RATIO only: a D from 12 steps is not a measurement. The ' ...
            'occupancy columns ignore it, because counting localizations needs no step statistics, ' ...
            'so a sparse cell still gets an occupancy.']);
        engMin = uispinner(r,'Limits',[5 5000],'Value',100,'Step',25);
        uilabel(r,'Text','engaged ≥','HorizontalAlignment','right', ...
            'Tooltip',['A TRACK counts as engaged when at least this fraction of its own ' ...
                       'localizations lie inside the zone. 0.5 = "spends more than half its time ' ...
                       'at the organelle". This sets the "eng %" column, which is the share of ' ...
                       'MOLECULES engaged — not the share of time, and not weighted by track length.']);
        engEngF = uispinner(r,'Limits',[0.05 1],'Value',0.5,'Step',0.05,'ValueDisplayFormat','%.2f');
        uibutton(r,'Text','▶ Compute','FontWeight','bold','BackgroundColor',[0.18 0.45 0.70],'FontColor','w', ...
            'ButtonPushedFcn',@(s,e) onEngageCompute());
        uibutton(r,'Text','Export CSV','ButtonPushedFcn',@(s,e) onEngageExport(), ...
            'Tooltip','One row per cell per distance, with the step counts — the file you would score compounds from.');
        engNEx = uispinner(r,'Limits',[1 12],'Value',5,'Step',1, ...
            'Tooltip','How many example tracks to DRAW per condition. The export writes all of them.');
        bEngEx = uibutton(r,'Text','Examples → Tool 3','ButtonPushedFcn',@(s,e) onEngageExamples(), ...
            'Tooltip',['Write a TrackStruct holding every track that touches the zone — the same ' ...
                       'population D_bound is built from — and open it in Tool 2 with Load ' ...
                       'TrackStruct… for the player, MSD, stepwise D(t), CSD and the per-track D ' ...
                       'export, on exactly these tracks.']);
        engLbl = uilabel(g,'Text','Needs a built TrackStruct with a mito/ER distance. Set the project, then Compute.', ...
            'FontColor',[0.2 0.4 0.5],'WordWrap','on');
        mn = uigridlayout(g,[1 2],'ColumnWidth',{'1.15x','0.85x'},'Padding',[0 0 0 0],'ColumnSpacing',8);
        engTbl = uitable(mn,'ColumnName',{'cell','condition','d µm','D bound','D free','ratio', ...
                                          'occ med','eng %','k_off /s','k_on /s','n bound','n free','note'}, ...
            'ColumnWidth',{'1x',80,42,54,54,48,50,44,54,50,50,50,120});
        rc = uigridlayout(mn,[3 1],'RowHeight',{'1x','1x','1.1x'},'Padding',[0 0 0 0],'RowSpacing',6);
        engAxCell = uiaxes(rc); title(engAxCell,'D ratio per cell (at the chosen distance)');
        engAxScan = uiaxes(rc); title(engAxScan,'D ratio vs engagement distance');
        % The examples. A number on a plot is a claim about trajectories; this is the trajectories.
        engAxEx = uiaxes(rc); title(engAxEx,'example tracks at the interface (Compute to fill)');
        engAxCell.Layout.Row = 1; engAxScan.Layout.Row = 2; engAxEx.Layout.Row = 3;
        spt_axes_policy([engAxCell engAxScan engAxEx]);
    end

    function onEngageCompute()
        buildTracks = ctx.tracks();
        if isempty(buildTracks)
            engLbl.Text = 'No built TrackStruct for this project — build it in Tool 3 first.'; return;
        end
        % HAND-REJECTED TRACKS ARE DROPPED BEFORE THE RATIO IS COMPUTED. That is the whole point of
        % curating: look at a track, decide it is not real, and have the number change. Re-read from
        % disk each time so a rejection made in Tool 2 (a separate app on the same project) is
        % honoured here without reopening.
        try, trkEx = cs_track_exclusions('load', ctx.projectDir()); catch, trkEx = []; end
        T = cs_track_exclusions('apply', trkEx, buildTracks);
        nEx = cs_track_exclusions('count', trkEx);
        % ...then whole cells the Experiment tab excluded. Order matters only for the counts: track
        % rejections inside an excluded cell are still counted as rejections, which is honest.
        [keepC, nDropC] = ctx.keepCells(T);
        T = T(keepC);
        if isempty(T)
            engLbl.Text = sprintf(['Every cell is marked EXCLUDE on the Experiment tab (%d of %d), ' ...
                'so there is nothing left to measure.'], nDropC, numel(buildTracks));
            return
        end
        % The data dropdown offers 'experiment (all folders)' and this function has only ever
        % measured the CURRENT project's build. A control that silently does nothing is worse than
        % one that is absent, so it says which it used rather than letting the label imply the other.
        engScopeNote = '';
        if ~isempty(engDd) && isgraphics(engDd) && contains(string(engDd.Value),'experiment')
            engScopeNote = '  ·  NOTE: measured THIS project''s build only — cross-folder pooling is not implemented here yet.';
        end
        dl = linspace(engD0.Value, engD1.Value, round(engN.Value));
        o = struct('dUm',dl, 'key',engKey.Value, 'sigmaUm',engSig.Value/1000, 'minSteps',engMin.Value);
        try
            E = cs_mito_engage(T, o);
        catch ME
            engLbl.Text = ['Engagement failed: ' ME.message]; return;
        end
        engLast = E;
        engExN = nEx; engDropC = nDropC;
        if ~isempty(bEngEx) && isgraphics(bEngEx)
            bEngEx.Text = 'Examples → Tool 2';
            bEngEx.BackgroundColor = [0.96 0.96 0.96];
            bEngEx.FontWeight = 'normal';
        end

        % PER-TRACK OCCUPANCY, at every distance in the scan. Cheap (it is a count), and per
        % distance because the table is per cell x distance and occupancy varies with d exactly as
        % the ratio does. Computed on the SAME curated T, so the two columns of a row describe the
        % same set of molecules.
        engOccT = struct('med',nan(size(E)), 'eng',nan(size(E)), 'n',zeros(size(E)), ...
                         'kOff',nan(size(E)), 'kOn',nan(size(E)), ...
                         'nEnd',zeros(size(E)), 'nCens',zeros(size(E)), ...
                         'tB',zeros(size(E)), 'tF',zeros(size(E)), 'perTrack',{{}});
        for q = 1:numel(dl)
            [ptq, pcq] = cs_track_occupancy(T, struct('dUm',dl(q), 'key',engKey.Value, ...
                'minLoc',5, 'engFrac',engEngF.Value));
            % Kinetics at the same distance and on the same curated set, so every column of a table
            % row describes one partition of one set of molecules.
            kq = cs_zone_kinetics(T, struct('dUm',dl(q), 'key',engKey.Value, 'minLoc',5));
            for k = 1:numel(pcq)
                engOccT.med(k,q) = pcq(k).occMedian;
                engOccT.eng(k,q) = pcq(k).engagedFrac;
                engOccT.n(k,q)   = pcq(k).nScored;
                engOccT.kOff(k,q)= kq(k).kOff;   engOccT.kOn(k,q)  = kq(k).kOn;
                engOccT.nEnd(k,q)= kq(k).nEnd;   engOccT.nCens(k,q)= kq(k).nCensored;
                engOccT.tB(k,q)  = kq(k).tBound; engOccT.tF(k,q)   = kq(k).tFree;
            end
            engOccT.perTrack{q} = ptq;
        end
        cond = engageConditions({E(:,1).file});
        try
            [selEx, ~, dEx] = engageExampleSel();
            drawEngageExamples(selEx, dEx);
        catch MEx
            if isgraphics(engAxEx), cla(engAxEx); title(engAxEx, ['examples unavailable: ' MEx.message]); end
        end

        % Table: every cell at every distance, so a cell that only engages at one radius is visible
        % rather than hidden behind a single chosen number.
        D = cell(numel(E), 13); rr = 0;
        for k = 1:size(E,1)
            for q = 1:size(E,2)
                rr = rr + 1; e = E(k,q);
                D(rr,:) = {e.file, cond{k}, sprintf('%.3g',e.dUm), ...
                    numOrDash(e.Dbound), numOrDash(e.Dfree), numOrDash(e.Dratio), ...
                    numOrDash(engOccT.med(k,q)), pctOrDash(engOccT.eng(k,q)), ...
                    kOrDash(engOccT.kOff(k,q), engOccT.nEnd(k,q)), numOrDash(engOccT.kOn(k,q)), ...
                    sprintf('%d',e.nBound), sprintf('%d',e.nFree), tern(e.ok,'',e.why)};
            end
        end
        engTbl.Data = D;

        % per-cell ratio at the LAST distance in the scan that the cell could answer at
        cla(engAxCell); hold(engAxCell,'on');
        qMid = max(1, round(size(E,2)/2));
        vals = arrayfun(@(e) e.Dratio, E(:,qMid));
        okc  = arrayfun(@(e) e.ok, E(:,qMid));
        [ug,~,gi] = unique(cond(:),'stable');
        for j = 1:numel(ug)
            v = vals(gi==j & okc); if isempty(v), continue; end
            xj = j + 0.12*(rand(numel(v),1)-0.5)*2;
            plot(engAxCell, xj, v, 'o','MarkerFaceColor',[0.45 0.55 0.75],'MarkerEdgeColor','none','MarkerSize',5);
            plot(engAxCell, j, median(v), '_','Color',[0.85 0.25 0.2],'MarkerSize',26,'LineWidth',2);
        end
        yline(engAxCell, 1, ':', 'no contrast');   % the null: bound and free diffuse alike
        hold(engAxCell,'off');
        xlim(engAxCell,[0.5 numel(ug)+0.5]); xticks(engAxCell,1:numel(ug)); xticklabels(engAxCell,ug);
        xtickangle(engAxCell, tern(numel(ug)>4,30,0));
        ylabel(engAxCell,'D bound / D free');
        title(engAxCell, sprintf('D ratio per cell at d = %.3g µm', E(1,qMid).dUm));

        % the scan: one line per condition, median over its cells
        cla(engAxScan); hold(engAxScan,'on'); leg = {};
        for j = 1:numel(ug)
            m = nan(1,size(E,2));
            for q = 1:size(E,2)
                v = arrayfun(@(e) e.Dratio, E(gi==j,q));
                v = v(isfinite(v)); if ~isempty(v), m(q) = median(v); end
            end
            if all(isnan(m)), continue; end
            plot(engAxScan, dl, m, '-o','LineWidth',1.4,'MarkerSize',4); leg{end+1} = ug{j}; %#ok<AGROW>
        end
        yline(engAxScan, 1, ':');
        hold(engAxScan,'off'); xlabel(engAxScan,'engagement distance (µm)'); ylabel(engAxScan,'median D ratio');
        if ~isempty(leg), legend(engAxScan, leg, 'Location','best'); end
        title(engAxScan,'D ratio vs engagement distance');

        nOK = sum(arrayfun(@(e) e.ok, E(:)));
        % Name the curation on the status line. A ratio computed after rejecting tracks is a
        % different measurement from one computed before, and the difference must not be invisible.
        exTxt = '';
        if engExN > 0
            exTxt = sprintf('  ·  %d hand-rejected track(s) EXCLUDED (analysis/track_exclusions.csv)', engExN);
        end
        if engDropC > 0
            exTxt = sprintf('%s  ·  %d cell(s) EXCLUDED on the Experiment tab', exTxt, engDropC);
        end
        engLbl.Text = sprintf(['%d cell(s) x %d distance(s) · %d answered · %s within %.3g–%.3g µm · ' ...
            'precision %g nm · min %d steps per class. A ratio below 1 means slowed at the interface; ' ...
            '1 means no contrast.%s%s'], size(E,1), size(E,2), nOK, engKey.Value, dl(1), dl(end), ...
            engSig.Value, round(engMin.Value), exTxt, engScopeNote);
    end

    function c = engageConditions(files)
        % Condition per cell from the experiment manifest, matched on the cell FILE name. Falls back
        % to the file itself, exactly as the Compare tab does in project mode — a label that is
        % honest about being one cell rather than a group.
        c = files(:)';
        for i = 1:numel(c), if isempty(c{i}), c{i} = sprintf('cell %d', i); end, end
        ec = ctx.exptCtl();
        if isempty(ec) || ~isstruct(ec), return; end
        try, cells = ec.getCells(); catch, return; end
        if isempty(cells), return; end
        for i = 1:numel(c)
            for k = 1:numel(cells)
                if strcmp(char(cells(k).file), files{i}) && ~isempty(cells(k).condition)
                    c{i} = char(cells(k).condition); break;
                end
            end
        end
    end

    function [selE, TsubE, dEx] = engageExampleSel()
        % The shared selection: every track with at least one step STARTING in the zone, at the
        % scan's middle distance — the same distance the per-cell plot reports, so the pictures and
        % the number describe the same thing.
        selE = []; TsubE = []; dEx = NaN;
        buildTracks = ctx.tracks(); if isempty(buildTracks), return; end
        dl = linspace(engD0.Value, engD1.Value, round(engN.Value));
        dEx = dl(max(1, round(numel(dl)/2)));
        % The SAME curated set the ratio was computed on — otherwise the gallery would show, and the
        % export would hand to Tool 2, tracks the number no longer counts.
        try, trkEx = cs_track_exclusions('load', ctx.projectDir()); catch, trkEx = []; end
        Tcur = cs_track_exclusions('apply', trkEx, buildTracks);
        Tcur = Tcur(ctx.keepCells(Tcur));      % the same cells the ratio was computed on
        % KEEP IT. sel.cellIndex and sel.cols index THIS array: excluded cells shift every cell
        % index, and a rejected track shifts every column after it. Reading the gallery out of
        % buildTracks instead drew a different cell's tracks under this cell's name, and errored
        % outright whenever the column ran past the end of whichever cell it landed on.
        engExTracks = Tcur;
        [selE, TsubE] = cs_engage_examples(Tcur, struct('dUm',dEx,'key',engKey.Value));
    end

    function T = exampleCell(s)
        % The cell a selection row refers to, from the array the selection was made on. The file name
        % is the check: an index that no longer means what it did shows up here rather than as a
        % gallery of the wrong cell's tracks.
        T = [];
        if ~isempty(engExTracks) && s.cellIndex >= 1 && s.cellIndex <= numel(engExTracks)
            cand = engExTracks(s.cellIndex);
            if isempty(s.file) || strcmp(char(cand.file), char(s.file)), T = cand; return; end
        end
        src = engExTracks; if isempty(src), src = ctx.tracks(); end
        hit = find(strcmp({src.file}, char(s.file)), 1);      % fall back on the name itself
        if ~isempty(hit), T = src(hit); end
    end

    function drawEngageExamples(selE, dEx)
        % One ROW per condition, N tracks across. Each track is drawn on its own crop of the
        % organelle mask, so "around the mitochondria" is literal rather than implied, and each
        % localization is coloured by whether it is INSIDE the zone — the same test that decides
        % which pool its step joins.
        if isempty(engAxEx) || ~isgraphics(engAxEx), return; end
        cla(engAxEx); engAxEx.Visible = 'on';
        if isempty(selE)
            title(engAxEx,'example tracks — nothing selected'); return;
        end
        nPer = 5; if ~isempty(engNEx) && isgraphics(engNEx), nPer = round(engNEx.Value); end
        cond = engageConditions({selE.file});
        [ug,~,gi] = unique(cond(:),'stable');

        PAD = 0.55;                 % µm of margin around each track, so the mask context is visible
        CELLW = 1.0;                % one grid cell of the gallery, in normalized units
        hold(engAxEx,'on');
        rng(7);                     % a fixed seed: the same examples every time you press Compute
        nDrawn = 0;
        for j = 1:numel(ug)
            rows = find(gi == j);
            % Flatten (cell, track) pairs for this condition, then take an unbiased sample of them.
            pairs = [];
            for r = rows(:)'
                for c = selE(r).cols, pairs(end+1,:) = [r c]; end %#ok<AGROW>
            end
            if isempty(pairs), continue; end
            take = pairs(randperm(size(pairs,1), min(nPer, size(pairs,1))), :);
            for m = 1:size(take,1)
                k = take(m,1); c = take(m,2);
                T = exampleCell(selE(k));
                if isempty(T) || c > size(T.matrix,2), continue; end
                X = T.matrix(:,c,2); Y = T.matrix(:,c,3);
                ok = isfinite(X) & isfinite(Y); X = X(ok); Y = Y(ok);
                if numel(X) < 2, continue; end
                [dv, have] = cs_channel_dist(T, engKey.Value, 'tracked');
                inz = false(size(X));
                if have && numel(dv) == numel(T.matrix(:,:,1))
                    Dm = reshape(dv, size(T.matrix,1), size(T.matrix,2));
                    dcol = Dm(:,c); inz = dcol(ok) <= dEx;
                end
                % place this track in the gallery grid, scaled so every panel is the same size
                x0 = min(X)-PAD; x1 = max(X)+PAD; y0 = min(Y)-PAD; y1 = max(Y)+PAD;
                sc = max(max(x1-x0, y1-y0), eps);
                gx = (m-1)*CELLW*1.06; gy = -(j-1)*CELLW*1.06;
                px = @(v) gx + (v - x0)/sc*CELLW;
                py = @(v) gy + (y1 - v)/sc*CELLW;           % larger y LOWER in the tile, as in Fiji
                drawMaskCrop(selE(k).file, [x0 x1 y0 y1], sc, gx, gy, CELLW);
                plot(engAxEx, px(X), py(Y), '-','Color',[0.45 0.5 0.62],'LineWidth',0.7);
                plot(engAxEx, px(X(~inz)), py(Y(~inz)), '.','Color',[0.55 0.6 0.7],'MarkerSize',6);
                plot(engAxEx, px(X(inz)),  py(Y(inz)),  '.','Color',[0.85 0.2 0.55],'MarkerSize',8);
                nDrawn = nDrawn + 1;
            end
            % Truncate from the LEFT: an unassigned cell falls back to its file name, and those
            % differ in their last few characters, not their first.
            lb = ug{j}; if numel(lb) > 20, lb = ['…' lb(end-18:end)]; end
            text(engAxEx, -0.06, -(j-1)*CELLW*1.06 + CELLW/2, lb, ...
                'HorizontalAlignment','right','FontSize',8.5,'FontWeight','bold','Interpreter','none');
        end
        hold(engAxEx,'off');
        axis(engAxEx,'equal'); engAxEx.XTick = []; engAxEx.YTick = [];
        engAxEx.XLim = [-1.6 max(nPer,1)*CELLW*1.06 + 0.1];
        title(engAxEx, sprintf(['example tracks at d = %.3g µm — %d shown, magenta = inside the zone ' ...
            '(grey mask = %s)'], dEx, nDrawn, engKey.Value), 'FontSize',8.5);
    end

    function drawMaskCrop(base, box, sc, gx, gy, CELLW)
        % The organelle mask under one example, cropped to that track's box. Best-effort: a project
        % whose segmentation cannot be resolved still gets the track and the colouring, which is
        % where the classification actually lives.
        try
            ov = ctx.resolveOverlay(base);
            p2 = ''; if isfield(ov,'seg') && isfield(ov.seg, engKey.Value), p2 = ov.seg.(engKey.Value); end
            if isempty(p2) || ~isfile(p2), return; end
            buildTracks = ctx.tracks(); if isempty(buildTracks), return; end
            k = find(strcmp({buildTracks.file}, char(base)), 1);
            if isempty(k), return; end
            pxu = ctx.trackPx(k);
            im = imread(p2, 1); if size(im,3)==3, im = rgb2gray(im); end
            v = unique(im(:)); nz = v(v>0); fg = 1; if ~isempty(nz), fg = double(min(nz)); end
            ch = spt_seg_labels('get', p2); if ~isempty(ch), fg = ch; end  % a chosen value wins
            mask = (im == fg);
            % Same convention as everywhere else: X_um = (0-based col) * pixUm.
            c0 = max(1, floor(box(1)/pxu)+1); c1 = min(size(mask,2), ceil(box(2)/pxu)+1);
            r0 = max(1, floor(box(3)/pxu)+1); r1 = min(size(mask,1), ceil(box(4)/pxu)+1);
            if c1 <= c0 || r1 <= r0, return; end
            sub = mask(r0:r1, c0:c1);
            xa = gx + ([(c0-1) (c1-1)]*pxu - box(1))/sc*CELLW;
            ya = gy + (box(4) - [(r0-1) (r1-1)]*pxu)/sc*CELLW;   % first row at the TOP of the tile, as in Fiji
            rgbm = cat(3, 0.72*ones(size(sub)), 0.74*ones(size(sub)), 0.80*ones(size(sub)));
            image(engAxEx,'XData',xa,'YData',ya,'CData',rgbm,'AlphaData',double(sub)*0.75,'HitTest','off');
        catch
        end
    end

    function onEngageExamples(preset)
        % preset: write straight to this path and skip the Save dialog. The button passes nothing —
        % it asks. Callers that already know the file (the smokes) pass one, because a modal dialog
        % cannot be answered headlessly and the export would otherwise be untestable.
        if nargin < 1, preset = ''; end
        [selE, TsubE, dEx] = engageExampleSel();
        if isempty(selE), engLbl.Text = 'Build or load a TrackStruct first.'; return; end
        nTr = sum(arrayfun(@(x) numel(x.cols), selE));
        if nTr == 0
            engLbl.Text = sprintf('No track has a step starting within %.3g µm of %s — nothing to export.', ...
                dEx, engKey.Value);
            return
        end
        dst = fullfile(ctx.projectDir(),'analysis'); if ~isfolder(dst), mkdir(dst); end
        % ASK where it goes. The name encodes the channel and the distance, which is what
        % distinguishes one export from the next, but a run is often better named for what it IS
        % ("baseline_only", "after_density_cut") and the tool cannot guess that.
        f = char(preset);
        if isempty(f)
            deflt = cs_ana_path(dst,'examples', sprintf('examples_%s_%.0fnm.mat', engKey.Value, dEx*1000));
            [fn, fp] = uiputfile({'*.mat','TrackStruct (*.mat)'}, 'Save the example tracks as', deflt);
            if isequal(fn,0)
                engLbl.Text = 'Export cancelled — nothing was written.'; return
            end
            f = fullfile(fp, fn);
            % The subset guard is name-based, so a file saved under a name that does not start with
            % examples_ could later be picked up as a BUILD and quietly analysed as one. Say so
            % rather than silently renaming what the user typed.
            [~, stemChk] = fileparts(f);
            if ~startsWith(stemChk,'examples_')
                uialert(ancestor(engLbl,'figure'), ...
                    sprintf(['"%s" does not start with "examples_". Subsets are recognised by that ' ...
                             'prefix and kept out of the Build selector; under this name the file ' ...
                             'can be made the active build, and every downstream stage would then ' ...
                             'measure a pre-selected subset.'], stemChk), ...
                    'Saved, but not recognised as a subset', 'Icon','warning');
            end
        end
        Tracks = TsubE;
        % The folder may not exist: uiputfile guarantees one, a preset path does not, and cs_ana_path
        % only creates the folder when IT builds the name.
        pdir = fileparts(f); if ~isempty(pdir) && ~isfolder(pdir), try, mkdir(pdir); catch, end, end
        try, save(f, 'Tracks', '-v7.3');
        catch ME, engLbl.Text = ['Could not write the examples: ' ME.message]; return; end
        nC = sum(arrayfun(@(x) ~isempty(x.cols), selE));
        [~, fb, fe] = fileparts(f);
        engLbl.Text = sprintf(['Wrote %d track(s) from %d cell(s) touching %s within %.3g µm -> %s   ' ...
            '·  In TOOL 2, hit "Load TrackStruct…" and pick %s%s for the interactive player over the ' ...
            'raw movie with the ER/mito overlay, plus MSD, stepwise D(t), CSD and the per-track D ' ...
            'export — on exactly these tracks. It is deliberately NOT offered in the Build selector: ' ...
            'it is a subset, not a build.'], nTr, nC, engKey.Value, dEx, f, fb, fe);
        ctx.log(sprintf('Engagement examples: %d track(s), %d cell(s) -> %s', nTr, nC, f));
        % The button itself says it worked. The status line is a paragraph of text above the table
        % and a person who just clicked a button is looking at the button. Reset on the next
        % Compute, which is the natural boundary — no timer to outlive the figure.
        if ~isempty(bEngEx) && isgraphics(bEngEx)
            bEngEx.Text = '✓ Examples written';
            bEngEx.BackgroundColor = [0.83 0.93 0.83];
            bEngEx.FontWeight = 'bold';
        end
    end

    function onEngageExport()
        if isempty(engLast), engLbl.Text = 'Nothing to export — Compute first.'; return; end
        anaDir = ctx.anaDir(); if isempty(anaDir), return; end
        fn = cs_ana_path(anaDir,'export', sprintf('cs_engagement_%s.csv', regexprep(engKey.Value,'\W','_')));
        try
            fid = fopen(fn,'w');
            % Guarded: the per-cell file is closed explicitly below (before the per-track file is
            % written), so an unconditional fclose in the cleanup would close it twice.
            c = onCleanup(@() closeIfOpen(fid));
            fprintf(fid,['cell,condition,d_um,D_bound,D_free,D_ratio,n_bound,n_free,n_crossing,' ...
                         'occupancy_pooled,occ_median_per_track,engaged_frac,n_tracks_scored,' ...
                         'k_off_per_s,k_on_per_s,n_ended,n_censored,t_bound_s,t_free_s,ok,note\n']);
            cond = engageConditions({engLast(:,1).file});
            for k = 1:size(engLast,1)
                for q = 1:size(engLast,2)
                    e = engLast(k,q);
                    om = NaN; ef = NaN; ns = 0; kf = NaN; kn = NaN; ne = 0; nc = 0; tb = 0; tf = 0;
                    if ~isempty(engOccT) && k <= size(engOccT.med,1) && q <= size(engOccT.med,2)
                        om = engOccT.med(k,q);  ef = engOccT.eng(k,q);  ns = engOccT.n(k,q);
                        kf = engOccT.kOff(k,q); kn = engOccT.kOn(k,q);
                        ne = engOccT.nEnd(k,q); nc = engOccT.nCens(k,q);
                        tb = engOccT.tB(k,q);   tf = engOccT.tF(k,q);
                    end
                    % n_ended and n_censored travel with the rates on purpose: a k_off from three
                    % completed episodes is not a rate, and a cell where most episodes are censored
                    % is saying its tracks are too short for the binding it contains.
                    fprintf(fid,'%s,%s,%.4g,%.6g,%.6g,%.6g,%d,%d,%d,%.4g,%.4g,%.4g,%d,%.6g,%.6g,%d,%d,%.6g,%.6g,%d,%s\n', ...
                        csvq(e.file), csvq(cond{k}), e.dUm, e.Dbound, e.Dfree, e.Dratio, ...
                        e.nBound, e.nFree, e.nStraddle, e.occupancy, om, ef, ns, ...
                        kf, kn, ne, nc, tb, tf, e.ok, csvq(e.why));
                end
            end
            fclose(fid); fid = -1; %#ok<NASGU>

            % PER-TRACK file as well. The per-cell rows are summaries; this is the distribution they
            % summarise — one row per molecule — which is what a Prism column plot needs and what
            % shows whether a cell is bimodal rather than merely intermediate.
            fn2 = strrep(fn,'.csv','_pertrack.csv');
            fid2 = fopen(fn2,'w');
            fprintf(fid2,'cell,condition,d_um,track_col,n_loc,n_inside,occupancy,engaged\n');
            for q = 1:numel(engOccT.perTrack)
                ptq = engOccT.perTrack{q};
                dq = engLast(1,q).dUm;
                for i = 1:numel(ptq)
                    ci = ptq(i).cellIndex;
                    cn = ''; if ci >= 1 && ci <= numel(cond), cn = cond{ci}; end
                    fprintf(fid2,'%s,%s,%.4g,%d,%d,%d,%.6g,%d\n', csvq(ptq(i).file), csvq(cn), ...
                        dq, ptq(i).srcCol, ptq(i).nLoc, ptq(i).nIn, ptq(i).occ, ptq(i).engaged);
                end
            end
            fclose(fid2);

            % POOLED BY CONDITION, wide — a Prism Column table per quantity. Prism wants one column
            % per group and one value per row, ragged, which is a different shape from the tidy
            % per-cell file above; one file per quantity rather than one wide file with blocks is
            % what lets each be pasted straight into its own graph.
            qMidX = max(1, round(size(engLast,2)/2));
            dPool = engLast(1,qMidX).dUm;
            tagP  = sprintf('%.0fnm', dPool*1000);
            perCellQ = { 'D_ratio',      arrayfun(@(e) e.Dratio, engLast(:,qMidX)) ; ...
                         'occ_median',   engOccT.med(:,qMidX) ; ...
                         'engaged_frac', engOccT.eng(:,qMidX) ; ...
                         'k_off_per_s',  engOccT.kOff(:,qMidX) ; ...
                         'k_on_per_s',   engOccT.kOn(:,qMidX) };
            [ugP,~,giP] = unique(cond(:),'stable');
            written = {};
            for qi = 1:size(perCellQ,1)
                v = perCellQ{qi,2};
                cols = cell(1,numel(ugP));
                for j = 1:numel(ugP)
                    x = v(giP==j); cols{j} = x(isfinite(x));
                end
                fp = strrep(fn,'.csv', sprintf('_pooled_%s_%s.csv', tagP, perCellQ{qi,1}));
                writeWideCsv(fp, ugP, cols); written{end+1} = perCellQ{qi,1}; %#ok<AGROW>
            end
            % ...and the per-TRACK occupancy, the distribution the per-cell medians summarise
            ptP = engOccT.perTrack{qMidX};
            if ~isempty(ptP)
                cols = cell(1,numel(ugP));
                for j = 1:numel(ugP)
                    keepJ = false(1,numel(ptP));
                    for ii = 1:numel(ptP)
                        ci = ptP(ii).cellIndex;
                        keepJ(ii) = ci >= 1 && ci <= numel(giP) && giP(ci) == j;
                    end
                    cols{j} = arrayfun(@(x) x.occ, ptP(keepJ));
                end
                fp = strrep(fn,'.csv', sprintf('_pooled_%s_track_occupancy.csv', tagP));
                writeWideCsv(fp, ugP, cols); written{end+1} = 'track_occupancy';
            end

            engLbl.Text = sprintf(['Exported %s  +  %s (one row per molecule)  +  %d pooled ' ...
                'Prism tables at d = %.3g µm (%s), one column per condition.'], ...
                fn, fn2, numel(written), dPool, strjoin(written,', '));
        catch ME
            engLbl.Text = ['Export failed: ' ME.message];
        end
    end

    function refreshKeys(T)
        % The engagement zone can be any channel whose distance the build carries (keyItems). The app
        % calls this with its build whenever the build changes; opening the list loads the build
        % first, so a two-colour build offers its other colour before anything is computed.
        try
            if isempty(engKey) || ~isgraphics(engKey), return; end
            [items, data] = keyItems(ctx.projectDir(), T);
            was = engKey.Value; engKey.Items = items; engKey.ItemsData = data;
            if any(strcmp(data, was)), engKey.Value = was; elseif ~isempty(data), engKey.Value = data{1}; end
        catch
        end
    end
end

% =================================================================================================
% local helpers: no state
function closeIfOpen(fid)
    try, if ~isempty(fid) && fid > 2 && ~isempty(fopen(fid)), fclose(fid); end, catch, end
end

function writeWideCsv(fp, colNames, cols)
    % One column per group, ragged — the shape a Prism Column data table expects. Short columns
    % are padded with EMPTY fields, not zeros or NaN: Prism reads an empty cell as "no value"
    % and a 0 as a measurement of zero, which would drag every mean it computes.
    n = max([0, cellfun(@numel, cols)]);
    fid3 = fopen(fp,'w');
    if fid3 < 0, return; end
    hdr = cellfun(@(c) csvq(char(c)), colNames(:)', 'uni', 0);
    fprintf(fid3,'%s\n', strjoin(hdr,','));
    for r = 1:n
        cells_ = cell(1,numel(cols));
        for c = 1:numel(cols)
            if r <= numel(cols{c}), cells_{c} = sprintf('%.6g', cols{c}(r)); else, cells_{c} = ''; end
        end
        fprintf(fid3,'%s\n', strjoin(cells_,','));
    end
    fclose(fid3);
end

function t = kOrDash(v, nEnd)
    % A k_off of 0 is not a rate — it is "no episode was seen to end here", which happens when
    % every episode is still running when its track stops. Showing 0 would read as "never
    % unbinds", the opposite of "unmeasured", so it shows a dash and the export carries n_ended.
    if ~(isscalar(v) && isfinite(v)) || nEnd < 1, t = '—'; else, t = sprintf('%.3g', v); end
end

function t = pctOrDash(v)
    if isscalar(v) && isfinite(v), t = sprintf('%.0f%%', 100*v); else, t = '—'; end
end

function [items, data] = keyItems(projectDir, T)
% The engagement zone's channels: the project's reference channels (organelle masks), mito first,
% and for a two-colour build each cell's other colour (dist.<key>, spt_pair_keys).
ref = {'mito', 'er'};
try, ref = cs_channel_keys(cs_channel_config(projectDir)); catch, end
ref = [ref(strcmp(ref, 'mito')), ref(~strcmp(ref, 'mito'))];
pk = setdiff(spt_pair_keys(T), ref, 'stable');
items = [ref, cellfun(@(q) sprintf('%s (other colour)', q), pk, 'uni', 0)];
data = [ref, pk];
end

function s = numOrDash(v)
% A number, or an em dash when it could not be computed. Printing 'NaN' in a results table invites
% it being read as a value; a dash says the cell did not answer.
if isempty(v) || ~isscalar(v) || ~isfinite(v), s = '—'; else, s = sprintf('%.4g', v); end
end

function s = csvq(t)
% One CSV field, quoted — a condition named "WT, day 2" must not become two columns.
t = char(t);
if any(t == ',') || any(t == '"') || any(t == newline)
    s = ['"' strrep(t,'"','""') '"'];
else
    s = t;
end
end

function y = tern(c, a, b)
if c, y = a; else, y = b; end
end
