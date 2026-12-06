function api = spt_pairs_tab(parent, ctx)
%SPT_PAIRS_TAB  The dcSPT tool's Pairs tab: the two colours of each cell, related to each other.
%
% IN PLAIN WORDS
%   For a build of two-colour cells (<cell>__ch1 and <cell>__ch2), this runs dcSPT's pair analyses
%   on one cell, or on every cell, and shows what they say:
%   - whether nearby molecules of the two colours move together (co-motion, against its null);
%   - how long a colour-1 and a colour-2 molecule stay together, and how fast they meet and part
%     (pair kinetics, and the two-state model);
%   - what happened to each pair, in words (pair events).
%   The analyses are functions in tool3_dcspt/1_pair_analyses and run without the app. This tab
%   collects their settings, runs them in order and draws the results.
%
% HOW TO CALL IT (spt_dcspt_app does)
%   api = spt_pairs_tab(parent, ctx)
%     ctx.tracks()      the active build, loaded if needed ([] when there is none)
%     ctx.projectDir()  the project folder; its channel_registration.json says how the colours
%                       were registered
%     ctx.anaDir()      the analysis folder, made if needed
%
%   api.refresh()       read the build's two-colour cells into the cell list
%   api.clear()         forget the cells and results (a new project); the list is read again when
%                       it is next opened
%   api.cells()         those cells
%   api.run(cell)       run one cell and show it; returns the result (below), [] when it cannot run
%   api.runAll()        run every cell and export each; returns the pooled summary
%   api.export(cell)    write that cell's last result to analysis/pairs/
%   api.result()        the result on screen
%   api.set(name, v)    set a control: 'nearUm' 'nMin' 'rInUm' 'rOutUm' 'minTp' 'drift' 'moving'
%                       'assume'
%   api.select(row)     pick a row of the events table (draws that pair)
%   api.text()          what the text box says
%
% A RESULT
%   .cell .D (spt_pair_spots) .S (steps) .drift (spt_pair_drift's, [] when off) .R (spt_comotion)
%   .N (spt_comotion_null, [] when it could not be built) .K (spt_pair_kinetics) .H (spt_pair_hmm,
%   [] when it could not be fitted) .E (spt_pair_events) .opts (the settings it ran at) .notes
%
% WHAT IT WRITES (Export, Run all), in analysis/pairs/
%   <cell>_pairs.mat          the result
%   <cell>_pair_events.csv    E, one row per stretch together
%   pair_events_all.csv       Run all: every cell's E
%   pair_events_summary.txt   Run all: spt_pair_events('summary') over them
%
% The tab reads the build and never writes it.

% ---- the tab's own state --------------------------------------------------------------------
ddCell = []; spnNear = []; spnNMin = []; spnRin = []; spnRout = []; spnMinTp = [];
chkDrift = []; chkMoving = []; chkAssume = []; txt = []; axCo = []; axSurv = []; tblEv = []; axPair = [];
res = []; cache = containers.Map('KeyType', 'char', 'ValueType', 'any'); cellsNow = {};
evRows = [];   % the E rows behind the table, in table order

buildTab(parent);
% NESTED handles, not @() cellsNow: an anonymous function captures the value it was made with, and
% the api would report the empty list and result the tab starts with for the rest of the session.
api = struct('refresh', @refresh, 'clear', @clearAll, 'cells', @cellsNowFn, 'run', @runCell, 'runAll', @runAll, ...
    'export', @exportCell, 'result', @resNow, 'set', @setCtl, 'select', @selectRow, 'text', @textNow);

    function v = cellsNowFn(), v = cellsNow; end
    function v = resNow(), v = res; end
    function v = textNow(), v = strjoin(cellstr(txt.Value), newline); end

    % ================= layout =================
    function buildTab(parent)
        g = uigridlayout(parent, [3 1], 'RowHeight', {34, 110, '1x'}, 'Padding', [10 10 10 10], 'RowSpacing', 6);
        % 19 columns, 19 widths, 19 children: keep the three in step (a grid wraps a child it has
        % no column for onto a new row).
        r = uigridlayout(g, [1 19], 'ColumnWidth', {30, 190, 54, 56, 64, 52, 74, 58, 64, 58, 44, 48, ...
            56, 150, 128, 64, 70, 70, '1x'}, 'Padding', [0 0 0 0], 'ColumnSpacing', 5);
        uilabel(r, 'Text', 'cell', 'HorizontalAlignment', 'right');
        ddCell = uidropdown(r, 'Items', {'(load a build)'}, 'ItemsData', {''}, 'Value', '', ...
            'ValueChangedFcn', @(s, e) showCell(s.Value), 'DropDownOpeningFcn', @(s, e) onOpening(), ...
            'Tooltip', 'The two-colour cells of the active build (<cell>__<key>, two keys or more).');
        uilabel(r, 'Text', 'near µm', 'HorizontalAlignment', 'right');
        spnNear = uispinner(r, 'Limits', [0.05 5], 'Value', 0.5, 'Step', 0.05, ...
            'Tooltip', ['Co-motion: a pair counts as NEARBY when its median separation is within this. ' ...
            'Pairs further out are still measured: they are the null.']);
        uilabel(r, 'Text', 'min steps', 'HorizontalAlignment', 'right');
        spnNMin = uispinner(r, 'Limits', [1 1000], 'Value', 20, 'Step', 1, ...
            'Tooltip', 'Co-motion: a pair needs this many simultaneous steps to get a row of its own.');
        uilabel(r, 'Text', 'together µm', 'HorizontalAlignment', 'right');
        spnRin = uispinner(r, 'Limits', [0.02 3], 'Value', 0.25, 'Step', 0.05, ...
            'Tooltip', 'Pair kinetics: two molecules come TOGETHER when they are within this.');
        uilabel(r, 'Text', 'apart µm', 'HorizontalAlignment', 'right');
        spnRout = uispinner(r, 'Limits', [0.02 5], 'Value', 0.40, 'Step', 0.05, ...
            'Tooltip', ['Pair kinetics: they stay together while within this larger radius (a ' ...
            'Schmitt trigger), so a pair sitting at one threshold does not flicker.']);
        uilabel(r, 'Text', 'min tp', 'HorizontalAlignment', 'right');
        spnMinTp = uispinner(r, 'Limits', [1 100], 'Value', 2, 'Step', 1, ...
            'Tooltip', 'Pair kinetics: a stretch together must last this many timepoints to count.');
        chkDrift = uicheckbox(r, 'Text', 'drift', 'Value', true, ...
            'Tooltip', 'Take the motion the whole field shares out of every step before co-motion (spt_pair_drift).');
        chkMoving = uicheckbox(r, 'Text', 'moving together only', 'Value', false, ...
            'Tooltip', ['Time only the pairs that MOVE together (co-motion z >= 2): a stretch together is ' ...
            'then two molecules known to travel as one. There is no chance run to subtract then.']);
        chkAssume = uicheckbox(r, 'Text', 'assume registered', 'Value', false, ...
            'Tooltip', ['Run although the project records no registration for this cell. The ' ...
            'coordinates are then used as tracked, and every output says so.']);
        uibutton(r, 'Text', 'Run', 'ButtonPushedFcn', @(s, e) runCell(ddCell.Value), ...
            'Tooltip', 'Run every pair analysis on the chosen cell.');
        uibutton(r, 'Text', 'Run all', 'ButtonPushedFcn', @(s, e) runAll(), ...
            'Tooltip', 'Run every two-colour cell and write each one''s results, then pool the pair events.');
        uibutton(r, 'Text', 'Export', 'ButtonPushedFcn', @(s, e) exportCell(ddCell.Value), ...
            'Tooltip', 'Write this cell''s result to analysis/pairs/ (<cell>_pairs.mat, <cell>_pair_events.csv).');
        uilabel(r, 'Text', '');
        txt = uitextarea(g, 'Editable', 'off', 'FontSize', 10, 'Value', ...
            {'Load or build a TrackStruct of two-colour cells (Build / Analyse), then pick a cell and Run.'});
        lo = uigridlayout(g, [2 2], 'RowHeight', {'1x', '1x'}, 'ColumnWidth', {'1x', '1x'}, ...
            'Padding', [0 0 0 0], 'RowSpacing', 6, 'ColumnSpacing', 8);
        axCo = uiaxes(lo); axSurv = uiaxes(lo);
        tblEv = uitable(lo, 'ColumnName', {'A', 'B', 'came', 'ended', 'together s', 'frames', 'nm'}, ...
            'RowName', {}, 'ColumnWidth', {44, 44, 'auto', 'auto', 70, 54, 54}, ...
            'CellSelectionCallback', @(s, e) onRow(e));
        axPair = uiaxes(lo);
        for a = [axCo, axSurv, axPair], spt_axes_policy(a); end
        title(axCo, 'co-motion'); title(axSurv, 'time together'); title(axPair, 'the pair picked below');
    end

    % ================= the cell list =================
    function refresh()
        T = []; try, T = ctx.tracks(); catch, end
        cache = containers.Map('KeyType', 'char', 'ValueType', 'any'); res = [];
        cellsNow = {};
        if ~isempty(T), cellsNow = spt_pair_cells(T); end
        if isempty(cellsNow)
            ddCell.Items = {'(no two-colour cells in this build)'}; ddCell.ItemsData = {''}; ddCell.Value = '';
        else
            ddCell.Items = cellsNow; ddCell.ItemsData = cellsNow; ddCell.Value = cellsNow{1};
        end
        clearPlots();
    end

    function clearAll()
        cache = containers.Map('KeyType', 'char', 'ValueType', 'any'); res = []; cellsNow = {};
        ddCell.Items = {'(load a build)'}; ddCell.ItemsData = {''}; ddCell.Value = '';
        clearPlots();
        say({'Load or build a TrackStruct of two-colour cells (Build / Analyse), then pick a cell and Run.'});
    end

    function onOpening()
        % The build may not have been loaded when the project was picked: read it on the first look.
        if isempty(cellsNow), refresh(); end
    end

    function showCell(name)
        % Picking a cell shows its last result if it has one; it does not run anything.
        if isempty(name), return; end
        if isKey(cache, name), draw(cache(name)); else, res = []; clearPlots(); say({sprintf('%s: not run yet. Press Run.', name)}); end
    end

    % ================= running =================
    function out = runCell(name, quiet)
        if nargin < 2, quiet = false; end
        out = [];
        if isempty(name), say({'Pick a two-colour cell first.'}); return; end
        T = ctx.tracks();
        if isempty(T), say({'No build is loaded.'}); return; end
        o = optsNow();
        if ~quiet, say({sprintf('%s: running…', name)}); drawnow; end
        notes = {};
        try
            D = spt_pair_spots(T, name, ctx.projectDir(), struct('assumeRegistered', o.assume));
        catch ME
            msg = ME.message;
            if strcmp(ME.identifier, 'spt_pair_spots:noRegistration')
                msg = sprintf(['%s\n\nTo record one: spt_channel_registration (''fromLog'' reads a RingTIRF ' ...
                    '<movie>_log.txt), saved as channel_registration.json in the project. Or tick ' ...
                    '"assume registered".'], msg);
            end
            say({sprintf('%s could not be run.', name), '', msg}); return
        end
        if ~(isfinite(D.dt) && D.dt > 0)
            say({sprintf('%s: no frame interval is recorded, so no rate can be given. Set dt on the ', name), ...
                'top bar and rebuild.'}); return
        end
        [S, si] = spt_pair_steps(D);
        notes{end+1} = si.text;
        Dr = [];
        if o.drift, [S, Dr] = spt_pair_drift(S); notes{end+1} = Dr.text; end
        R = spt_comotion(S, struct('nearUm', o.nearUm, 'nMin', o.nMin, 'classes', "cross"));
        N = [];
        try
            N = spt_comotion_null(R, struct('rNearUm', o.nearUm));
        catch ME
            notes{end+1} = ['No co-motion null: ' ME.message];
        end
        ko = struct('dt', D.dt, 'rInUm', o.rInUm, 'rOutUm', o.rOutUm, 'minTp', o.minTp, ...
            'chA', D.keys{1}, 'chB', D.keys{2});
        ho = struct('dt', D.dt, 'chA', D.keys{1}, 'chB', D.keys{2}, 'reachUm', o.rInUm, 'keepFrames', 'all');
        eo = struct('cell', D.cell, 'R', R);
        if o.moving
            pr = zeros(0, 2);
            if ~isempty(R.pairs) && ismember('z', R.pairs.Properties.VariableNames)
                m = R.pairs.z >= 2; pr = [R.pairs.trackA(m) R.pairs.trackB(m)];
            end
            ko.pairs = pr; ko.shiftS = []; ho.pairs = pr; eo.pairs = pr;
            notes{end+1} = sprintf('%d pair(s) move together (z >= 2) of %d near pairs; only those are timed.', ...
                size(pr, 1), height(R.pairs));
        end
        K = spt_pair_kinetics(D, ko);
        H = [];
        try
            H = spt_pair_hmm(D, ho);
        catch ME
            notes{end+1} = ['The two-state model could not be fitted: ' ME.message];
        end
        E = spt_pair_events(K, eo);
        out = struct('cell', D.cell, 'D', D, 'S', S, 'drift', Dr, 'R', R, 'N', N, 'K', K, 'H', H, ...
            'E', E, 'opts', o, 'notes', {notes}, ...
            'when', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
        cache(D.cell) = out;
        if ~quiet || strcmp(ddCell.Value, D.cell), draw(out); end
    end

    function Sm = runAll()
        Sm = [];
        if isempty(cellsNow), refresh(); end
        if isempty(cellsNow), say({'No two-colour cells in this build.'}); return; end
        Es = {}; failed = {};
        for i = 1:numel(cellsNow)
            say({sprintf('Running %d of %d: %s…', i, numel(cellsNow), cellsNow{i})}); drawnow;
            r = runCell(cellsNow{i}, true);
            if isempty(r), failed{end+1} = cellsNow{i}; continue; end %#ok<AGROW>
            exportCell(cellsNow{i}, true);
            if ~isempty(r.E), Es{end+1} = r.E; end %#ok<AGROW>
        end
        lines = {sprintf('Ran %d of %d two-colour cells.', numel(cellsNow) - numel(failed), numel(cellsNow))};
        if ~isempty(failed), lines{end+1} = ['Could not run: ' strjoin(failed, ', ') ' (pick one and Run to see why).']; end
        if ~isempty(Es)
            Eall = vertcat(Es{:});
            Sm = spt_pair_events('summary', Eall);
            try, d = outDir(); catch ME, say([lines, {'', ME.message}]); return; end
            writetable(Eall, fullfile(d, 'pair_events_all.csv'));
            fid = fopen(fullfile(d, 'pair_events_summary.txt'), 'w');
            if fid > 0, fprintf(fid, '%s\n', strjoin(cellstr(Sm.text), newline)); fclose(fid); end
            lines = [lines, {'', Sm.text, '', ['Written to ' d]}];
        end
        if any(strcmp(cellsNow, ddCell.Value)) && isKey(cache, ddCell.Value), draw(cache(ddCell.Value)); end
        say(lines);
    end

    function exportCell(name, quiet)
        if nargin < 2, quiet = false; end
        if isempty(name) || ~isKey(cache, name)
            if ~quiet, say({'Run this cell first: there is nothing to export.'}); end
            return
        end
        r = cache(name);
        try, d = outDir(); catch ME, say({ME.message}); return; end
        stem = regexprep(name, '[^\w\-]', '_');
        save(fullfile(d, [stem '_pairs.mat']), 'r', '-v7.3');
        E = cache(name).E;
        if ~isempty(E), writetable(E, fullfile(d, [stem '_pair_events.csv'])); end
        if ~quiet
            v = cellstr(txt.Value); v{end+1} = ''; v{end+1} = sprintf('Written to %s (%s_pairs.mat, %s_pair_events.csv).', d, stem, stem);
            txt.Value = v;
        end
    end

    function d = outDir()
        a = ctx.anaDir();
        if isempty(a), error('spt_pairs_tab:noProject', 'Pick a project first: results are written to its analysis/ folder.'); end
        d = fullfile(a, 'pairs');
        if ~isfolder(d), mkdir(d); end
    end

    % ================= drawing =================
    function draw(r)
        res = r;
        if ~strcmp(ddCell.Value, r.cell) && any(strcmp(cellsNow, r.cell)), ddCell.Value = r.cell; end
        lines = {r.D.text, ''};
        for i = 1:numel(r.notes), lines{end+1} = r.notes{i}; end %#ok<AGROW>
        if ~isempty(r.N), lines = [lines, {'', r.N.text}]; end
        lines = [lines, {'', r.K.text}];
        if ~isempty(r.H), lines = [lines, {'', r.H.text}]; end
        if ~isempty(r.E)
            Sm = spt_pair_events('summary', r.E);
            lines = [lines, {'', Sm.text}];
        end
        if ~isequal(r.opts, optsNow())
            lines = [{'(The settings have changed since this was run: Run again to apply them.)', ''}, lines];
        end
        say(lines);
        drawComotion(r); drawSurvival(r); fillEvents(r);
        cla(axPair); title(axPair, 'pick a row of the table');
    end

    function drawComotion(r)
        cla(axCo); hold(axCo, 'on');
        B = r.R.bins;
        if ~isempty(B) && ismember('class', B.Properties.VariableNames), B = B(B.class == "cross", :); end
        if ~isempty(B)
            ok = B.n > 0;
            errorbar(axCo, B.rMid(ok), B.meanScore(ok), B.seScore(ok), 'o-', 'Color', [0.2 0.35 0.7], ...
                'MarkerFaceColor', [0.2 0.35 0.7], 'MarkerSize', 4);
        end
        if ~isempty(r.N) && isfield(r.N, 'far') && isfinite(r.N.far.mean)
            yline(axCo, r.N.far.mean, '--', 'far field', 'Color', [0.5 0.5 0.5], 'LabelHorizontalAlignment', 'left');
        end
        xline(axCo, r.opts.nearUm, ':', 'near', 'Color', [0.6 0.3 0.1]);
        hold(axCo, 'off');
        xlabel(axCo, 'separation (µm)'); ylabel(axCo, sprintf('mean %s score', r.R.stat));
        title(axCo, sprintf('co-motion of %s and %s steps', r.D.keys{1}, r.D.keys{2}));
    end

    function drawSurvival(r)
        cla(axSurv); hold(axSurv, 'on');
        lg = {};
        sv = r.K.survival;
        if ~isempty(sv.t)
            stairs(axSurv, sv.t, sv.S, '-', 'Color', [0.15 0.45 0.25], 'LineWidth', 1.4); lg{end+1} = 'together (Schmitt trigger)';
        end
        if isfield(r.K, 'chance') && isstruct(r.K.chance) && isfield(r.K.chance, 'survival') && ~isempty(r.K.chance.survival.t)
            stairs(axSurv, r.K.chance.survival.t, r.K.chance.survival.S, '--', 'Color', [0.55 0.55 0.55]); lg{end+1} = 'chance (time-shifted)';
        end
        if ~isempty(r.H) && isfield(r.H, 'survival') && ~isempty(r.H.survival.t)
            stairs(axSurv, r.H.survival.t, r.H.survival.S, ':', 'Color', [0.2 0.35 0.7], 'LineWidth', 1.2); lg{end+1} = 'bound (two-state model)';
        end
        hold(axSurv, 'off');
        if ~isempty(lg), legend(axSurv, lg, 'Location', 'northeast', 'Box', 'off'); else, legend(axSurv, 'off'); end
        xlabel(axSurv, 'time together (s)'); ylabel(axSurv, 'still together'); ylim(axSurv, [0 1.02]);
        title(axSurv, sprintf('%d stretches together, %d seen to separate', r.K.rates.nEpisodes, r.K.rates.nOff));
    end

    function fillEvents(r)
        E = r.E; evRows = E;
        if isempty(E), tblEv.Data = {}; return; end
        tblEv.Data = [num2cell(E.trackA), num2cell(E.trackB), cellstr(string(E.came)), cellstr(string(E.ended)), ...
            num2cell(round(E.together_s, 3)), num2cell(E.frames), num2cell(round(E.separation_nm))];
    end

    function onRow(e)
        if isempty(e.Indices), return; end
        selectRow(e.Indices(1, 1));
    end

    function selectRow(i)
        % One pair: its separation over time, the two radii, the stretch this row describes, and the
        % frames the two-state model calls bound.
        if isempty(res) || isempty(evRows) || i < 1 || i > height(evRows), return; end
        e = evRows(i, :); a = e.trackA; b = e.trackB;
        P = res.D.spots;
        A = P(P.trackId == a, :); B = P(P.trackId == b, :);
        [tp, ia, ib] = intersect(A.tp, B.tp);
        cla(axPair); hold(axPair, 'on');
        t = tp * res.D.dt;
        if isfinite(e.start_s) && isfinite(e.end_s)
            yl = [0 max([res.opts.rOutUm*2; hypot(A.x(ia)-B.x(ib), A.y(ia)-B.y(ib))]) * 1.05];
            patch(axPair, [e.start_s e.end_s e.end_s e.start_s], [yl(1) yl(1) yl(2) yl(2)], ...
                [0.85 0.93 0.85], 'EdgeColor', 'none', 'FaceAlpha', 0.7);
        end
        r = hypot(A.x(ia) - B.x(ib), A.y(ia) - B.y(ib));
        plot(axPair, t, r, '.-', 'Color', [0.2 0.2 0.25]);
        yline(axPair, res.opts.rInUm, '--', 'together', 'Color', [0.15 0.45 0.25]);
        yline(axPair, res.opts.rOutUm, ':', 'apart', 'Color', [0.6 0.3 0.1]);
        if ~isempty(res.H) && isfield(res.H, 'frames') && ~isempty(res.H.frames)
            F = res.H.frames;
            m = (F.trackA == a & F.trackB == b) | (F.trackA == b & F.trackB == a);
            m = m & F.bound;
            if any(m), plot(axPair, F.tp(m) * res.D.dt, zeros(nnz(m), 1), 's', 'Color', [0.2 0.35 0.7], ...
                    'MarkerFaceColor', [0.2 0.35 0.7], 'MarkerSize', 4); end
        end
        hold(axPair, 'off');
        xlabel(axPair, 'time (s)'); ylabel(axPair, 'separation (µm)');
        title(axPair, sprintf('%s %d and %s %d: %s, %s', res.D.keys{1}, a, res.D.keys{2}, b, ...
            char(string(e.came)), char(string(e.ended))), 'Interpreter', 'none');
    end

    function clearPlots()
        for a = [axCo, axSurv, axPair], cla(a); legend(a, 'off'); end
        tblEv.Data = {}; evRows = [];
    end

    % ================= controls =================
    function o = optsNow()
        o = struct('nearUm', spnNear.Value, 'nMin', spnNMin.Value, 'rInUm', spnRin.Value, ...
            'rOutUm', spnRout.Value, 'minTp', spnMinTp.Value, 'drift', chkDrift.Value, ...
            'moving', chkMoving.Value, 'assume', chkAssume.Value);
    end

    function setCtl(name, v)
        switch name
            case 'nearUm', spnNear.Value = v;
            case 'nMin',   spnNMin.Value = v;
            case 'rInUm',  spnRin.Value = v;
            case 'rOutUm', spnRout.Value = v;
            case 'minTp',  spnMinTp.Value = v;
            case 'drift',  chkDrift.Value = logical(v);
            case 'moving', chkMoving.Value = logical(v);
            case 'assume', chkAssume.Value = logical(v);
            otherwise, error('spt_pairs_tab:set', 'No control "%s".', name);
        end
    end

    function say(lines)
        % The analyses' texts come as char, string or a list of lines: one column of char lines.
        if ischar(lines) || isstring(lines), lines = cellstr(lines); end
        out = cell(0, 1);
        for i = 1:numel(lines)
            v = lines{i};
            if isstring(v) || iscell(v), v = cellstr(v); out = [out; v(:)]; %#ok<AGROW>
            else, out{end+1, 1} = char(v); end %#ok<AGROW>
        end
        txt.Value = out;
    end
end
