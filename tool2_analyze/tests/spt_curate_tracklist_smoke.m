function spt_curate_tracklist_smoke()
%SPT_CURATE_TRACKLIST_SMOKE  Tool 2's track list and cell dropdown (track_viewer).
%
%   (A) THE TRACK LIST holds every track of the cell, longest first, not the Overview's random
%       sample. Clicking a row selects that track and draws it in the Overview.
%   (B) A track selected elsewhere (an Overview click) gets its row highlighted.
%   (C) Keep/reject shows in the list at once: ✖* for a manual reject. "Rejected only" lists just
%       the rejects.
%   (D) THE CELL DROPDOWN jumps straight to any cell ("3/3  cellC"), and Prev / Next keep it in step.
%       After Export it marks the cell ✓.
% Synthetic folder in tempdir. About 20 seconds.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();
proj = fullfile(tempdir, sprintf('spt_curlist_%d', feature('getpid')));
if isfolder(proj), rmdir(proj, 's'); end
mkdir(proj); cleanup = onCleanup(@() rmdir(proj, 's'));

lens = {[3 8 5 6], [4 7], [5 5 9]};          % localizations per track, one row per cell
names = {'cellA', 'cellB', 'cellC'};
for k = 1:3, make_cell(proj, names{k}, lens{k}); end

fig = uifigure('Visible', 'off', 'Position', [1 1 1600 900]); closeF = onCleanup(@() delete(fig));
track_viewer(uipanel(fig, 'Position', [1 1 1600 900]), proj, [], {}, ...
    struct('readPrefer', 'raw', 'exportSuffix', 'curated', 'preserveCloud', true));
drawnow;

tb = findobj(fig, 'Type', 'uitable');
tb = tb(arrayfun(@(h) any(strcmp(string(h.ColumnName), 'jump')) && any(strcmp(string(h.ColumnName), 'crowd')), tb));
assert(numel(tb) == 1, 'could not find the track list');
dd = findobj(fig, 'Type', 'uidropdown');
dd = dd(arrayfun(@(h) any(startsWith(string(h.Items), '1/3')), dd));
assert(numel(dd) == 1, 'could not find the cell dropdown');
st = @() getappdata(fig, 'tv_state');
ids = @() cell2mat(tb.Data(:, 1))'; mark = @(id) string(tb.Data{cell2mat(tb.Data(:, 1)) == id, 2});

%% (A) every track, longest first; a click selects
D = tb.Data;
assert(size(D, 1) == 4 && isequal(cell2mat(D(:, 3))', [8 6 5 3]) && isequal(ids(), [2 4 3 1]), ...
    'cellA should list tracks 2 4 3 1 (8 6 5 3 localizations), got IDs %s', mat2str(ids()));
assert(all(string(D(:, 2)) == "✔"), 'nothing is rejected yet');
assert(isequal(tb.ColumnFormat(4:5), {'bank', 'bank'}), 'crowd and jump should show two decimals');
tb.SelectionChangedFcn(tb, struct('Selection', 3)); drawnow;
s = st();
assert(isequal(s.sel, 3) && ismember(3, s.shown), 'clicking row 3 should select track 3 and draw it, got sel %s', mat2str(s.sel));
fprintf('(A) list: IDs %s, longest first; row 3 selected track %d\n', mat2str(ids()), s.sel);

%% (B) selected elsewhere -> its row is highlighted
sel = getappdata(fig, 'tv_select'); sel(1); drawnow;
assert(isequal(tb.Selection, 4), 'selecting track 1 elsewhere should highlight row 4, got %s', mat2str(tb.Selection));
fprintf('(B) track 1 selected in the Overview: row %d highlighted\n', tb.Selection);

%% (C) a manual reject shows at once; Rejected only lists just it
bs = findobj(fig, 'Type', 'uibutton');
bToggle = bs(arrayfun(@(b) contains(string(b.Text), 'REJECT track 1'), bs));
assert(~isempty(bToggle), 'the decision button should offer to reject track 1');
bToggle(1).ButtonPushedFcn(bToggle(1), struct()); drawnow;
assert(mark(1) == "✖*" && all(arrayfun(@(i) mark(i) == "✔", [2 3 4])), 'track 1 should read ✖* (manual reject), the rest ✔');
sm = findobj(fig, 'Type', 'uidropdown'); sm = sm(arrayfun(@(h) any(strcmp(string(h.Items), 'Rejected only')), sm));
sm.Value = 'rej'; sm.ValueChangedFcn(sm, struct()); drawnow;
assert(isequal(ids(), 1), '"Rejected only" should list just track 1, got %s', mat2str(ids()));
sm.Value = 'all'; sm.ValueChangedFcn(sm, struct()); drawnow;
fprintf('(C) reject: track 1 reads %s; Rejected only lists %s\n', mark(1), mat2str(1));

%% (D) the cell dropdown
assert(isequal(string(dd.Items), ["1/3  cellA" "2/3  cellB" "3/3  cellC"]), 'items: %s', strjoin(string(dd.Items), ' | '));
dd.Value = 3; dd.ValueChangedFcn(dd, struct('Value', 3)); drawnow;
assert(strcmp(st().base, 'cellC') && isequal(ids(), [3 1 2]), ...
    'jumping to 3/3 should open cellC (tracks 3 1 2), got %s with %s', st().base, mat2str(ids()));
bPrev = bs(arrayfun(@(b) strcmp(string(b.Text), '< Prev'), bs));
bPrev.ButtonPushedFcn(bPrev, struct()); drawnow;
assert(strcmp(st().base, 'cellB') && dd.Value == 2, 'Prev should open cellB and the dropdown follow');
bExport = bs(arrayfun(@(b) strcmp(string(b.Text), 'Export curated'), bs));
bExport.ButtonPushedFcn(bExport, struct()); drawnow;
assert(strcmp(dd.Items{2}, '2/3  ✓ cellB') && strcmp(dd.Items{1}, '1/3  cellA'), ...
    'after Export, cellB should read ✓, got %s', strjoin(string(dd.Items), ' | '));
dd.Value = 1; dd.ValueChangedFcn(dd, struct('Value', 1)); drawnow;
assert(strcmp(st().base, 'cellA') && mark(1) == "✖*", 'back on cellA, the manual reject of track 1 should still show');
fprintf('(D) dropdown: 3/3 opened cellC; Prev -> cellB; Export -> "%s"; back on cellA the reject is kept\n', dd.Items{2});
fprintf('\nCURATE TRACK-LIST SMOKE PASSED.\n');
end

function make_cell(proj, base, lens)
% One cell: track t has lens(t) localizations, a small step apart, in its own corner of the field.
rows = []; sid = 0;
for t = 1:numel(lens)
    for i = 0:lens(t) - 1
        sid = sid + 1;
        rows(end+1, :) = [t, sid, i, i * 0.01, 1 + t + 0.05 * i, 1 + t, 600, 300, 600, 3000, 0.1, 0.05]; %#ok<AGROW>
    end
end
writetable(array2table(rows, 'VariableNames', {'TRACK_ID','SPOT_ID','FRAME','T_s','X_um','Y_um','QUALITY', ...
    'MEAN_INTENSITY','MAX_INTENSITY','TOTAL_INTENSITY','MITO_DIST_UM','ER_DIST_UM'}), fullfile(proj, [base '_spots.csv']));
fid = fopen(fullfile(proj, [base '_tracks.xml']), 'w');
fprintf(fid, '<?xml version="1.0" encoding="UTF-8"?>\n<Tracks nTracks="%d" frameInterval="0.01" spaceUnit="um" timeUnit="s">\n', numel(lens));
for t = 1:numel(lens)
    r = rows(rows(:, 1) == t, :);
    fprintf(fid, '  <Track TRACK_ID="%d" N_SPOTS="%d">\n', t, size(r, 1));
    for i = 1:size(r, 1)
        fprintf(fid, '    <Spot SPOT_ID="%d" FRAME="%d" T="%.6f" X="%.6f" Y="%.6f" Z="0.0"/>\n', r(i,2), r(i,3), r(i,4), r(i,5), r(i,6));
    end
    fprintf(fid, '  </Track>\n');
end
fprintf(fid, '</Tracks>\n'); fclose(fid);
end
