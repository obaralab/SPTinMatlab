function api = spt_dcspt_files_tab(parent, ctx)
%SPT_DCSPT_FILES_TAB  The dcSPT tool's "dcSPT files" tab: a dcSPT project opened here, and dcSPT's
%two-colour TrackStruct written from the build.
%
% IN PLAIN WORDS
%   Two things pass between this pipeline and the dcSPT toolkit, and this tab does both:
%   - IN. A dcSPT project is an SPTinMatlab project (one cell per colour, <cell>_c1 and <cell>_c2),
%     so Tool 3 builds it as it is. This says what the project holds, whether a registration is
%     recorded (dcSPT does none), and whether this pipeline's clock gives every frame the same
%     acquisition timepoint dcSPT wrote for it (spt_dcspt_project).
%   - OUT. dcSPT's own two-colour TrackStruct, both colours of a cell in one element with a flag per
%     track (isCh2), written to analysis/dual/TrackStruct_dual.mat (spt_dcspt_trackstruct).
%
% HOW TO CALL IT (spt_dcspt_app does)
%   api = spt_dcspt_files_tab(parent, ctx)
%     ctx.tracks()      the build in use ([] when there is none)
%     ctx.projectDir()  the project folder
%
%   api.refresh()       read the project again and check the clock against the build
%   api.write()         write analysis/dual/TrackStruct_dual.mat; returns its path ('' when nothing
%                       was written)
%   api.set('assume', tf)   the "assume registered" box
%   api.project()       spt_dcspt_project('read', ...) as last read
%   api.clock()         spt_dcspt_project('clock', ...) as last checked
%   api.text()          what the text box says
%
% It reads the build and never writes it.

P = []; Q = []; lastFile = '';
g = uigridlayout(parent, [2 1], 'RowHeight', {30, '1x'}, 'Padding', [10 10 10 10], 'RowSpacing', 6);
r = uigridlayout(g, [1 5], 'ColumnWidth', {90, 150, 220, '1x', 1}, 'Padding', [0 0 0 0], 'ColumnSpacing', 8);
uibutton(r, 'Text', 'Check again', 'ButtonPushedFcn', @(s, e) refresh(), ...
    'Tooltip', 'Read the project again and check this clock against dcSPT''s timepoints.');
chkAssume = uicheckbox(r, 'Text', 'assume registered', 'Value', false, ...
    'Tooltip', ['Write cells that have no registration record, with the colours as tracked. dcSPT ' ...
    'itself does no registration; the file says, cell by cell, which were assumed.']);
uibutton(r, 'Text', 'Write TrackStruct_dual.mat', 'FontWeight', 'bold', 'BackgroundColor', [0.18 0.45 0.70], ...
    'FontColor', 'w', 'ButtonPushedFcn', @(s, e) write(), ...
    'Tooltip', ['dcSPT''s two-colour TrackStruct: both colours of each cell in one element, colour 1''s ' ...
    'tracks first, isCh2 marking colour 2''s, on the shared timepoint. Written to analysis/dual/.']);
lbl = uilabel(r, 'Text', '', 'FontColor', [0.2 0.4 0.5]);
uilabel(r, 'Text', '');
txt = uitextarea(g, 'Editable', 'off', 'FontName', 'Menlo', 'Value', {'Open a project.'});

api = struct('refresh', @refresh, 'write', @write, 'set', @setCtl, 'project', @projectNow, ...
    'clock', @clockNow, 'text', @textNow);

    function refresh()
        proj = ''; try, proj = ctx.projectDir(); catch, end
        if isempty(proj), P = []; Q = []; say({'Open a project.'}); return; end
        P = spt_dcspt_project('read', proj);
        T = []; try, T = ctx.tracks(); catch, end
        Q = spt_dcspt_project('clock', proj, T);
        L = {P.text, ''};
        if isempty(T)
            L{end + 1} = 'No build is open, so there is nothing to check or write.';
        elseif isempty(Q)
            L{end + 1} = 'The build has no two-colour cell (<cell>__<colour>, or <cell>_<colour> in a dcSPT project).';
        else
            L{end + 1} = 'THE CLOCK, cell by cell:';
            for i = 1:numel(Q), L{end + 1} = ['  ' Q(i).text]; end %#ok<AGROW>
        end
        if ~isempty(lastFile), L = [L, {'', ['Last written: ' lastFile]}]; end
        say(L);
        bad = ~isempty(Q) && any([Q.ok] == false);
        lbl.Text = tern_(bad, 'The clock disagrees with dcSPT for some cells: see below.', '');
        lbl.FontColor = tern_(bad, [0.75 0.2 0.1], [0.2 0.4 0.5]);
    end

    function f = write()
        f = '';
        proj = ''; try, proj = ctx.projectDir(); catch, end
        T = []; try, T = ctx.tracks(); catch, end
        if isempty(proj) || isempty(T), lbl.Text = 'Open a project with a build first.'; return; end
        Q = spt_dcspt_project('clock', proj, T);    % on the build in use now, not the last one checked
        if ~isempty(Q) && any([Q.ok] == false)
            bad = {Q([Q.ok] == false).cell};
            lbl.Text = sprintf('Not written: the clock disagrees with dcSPT for %s.', strjoin(bad, ', '));
            return
        end
        try
            [D, info] = spt_dcspt_trackstruct(T, proj, struct('assumeRegistered', chkAssume.Value));
        catch ME
            lbl.Text = ['Not written: ' ME.message]; return
        end
        if isempty(D), lbl.Text = ['Not written. ' info.text]; say([{info.text}, txt.Value(:)']); return; end
        f = spt_dcspt_trackstruct('write', proj, D, info);
        lastFile = f;
        lbl.Text = sprintf('Wrote %d cell(s) to analysis/dual/TrackStruct_dual.mat.', numel(D));
        say([{info.text, ''}, info.notes, {'', ['Last written: ' f]}]);
    end

    function setCtl(name, v)
        switch lower(char(name))
            case 'assume', chkAssume.Value = logical(v);
            otherwise, error('spt_dcspt_files_tab:set', 'No control "%s".', name);
        end
    end

    function say(L)
        L = cellfun(@char, cellstr(L), 'uni', 0);
        txt.Value = L(:);
    end

    function v = projectNow(), v = P; end
    function v = clockNow(), v = Q; end
    function v = textNow(), v = strjoin(cellstr(txt.Value), newline); end
end

function y = tern_(c, a, b)
if c, y = a; else, y = b; end
end
