function cs_dwell_curate_ui_smoke()
%CS_DWELL_CURATE_UI_SMOKE  The curation actions are REACHABLE from the plot, and safe before a
%track is selected.
%
% WHAT IS ASSERTED:
%   1. THE ACTIONS EXIST ON THE AXES. Curation lives on the distance-to-centre plot's context menu
%      - that is the plot the VAPB dwell times were read off by hand, and the annotator said it is
%      what made the job tractable. If the menu is not on that axes, the feature does not exist for
%      the person using it, however well the store works.
%   2. EVERY ACTION IS DRIVABLE HEADLESSLY through fig.UserData, so the behaviour can be tested at
%      all. An action reachable only by mouse is an action nothing can regress-test.
%   3. NOTHING CRASHES BEFORE A TRACK IS SELECTED. Right-clicking the empty plot is the first thing
%      a person does, and every one of these actions reads a key that is empty until a Dwell row is
%      clicked. This app has produced exactly this class of crash before (HANDOFF 9i).
%   4. THE KEY ACCESSOR IS A NESTED FUNCTION, not an anonymous handle. @() dwManKey would capture
%      the empty build-time value by VALUE and hand it back forever - a trap this codebase has hit
%      before, and one that fails silently rather than loudly.
%
% Opens the app; writes nothing.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

fig = spt_analyze_app('contactsites');
cleanup = onCleanup(@() close(fig));
drawnow;

%% (1) the actions are on the trace axes ------------------------------------------------------------
ax = findobj(fig, 'Tag', 'dwTrace');
assert(~isempty(ax), 'the distance-to-centre axes should be tagged dwTrace');
cm = ax(1).ContextMenu;
assert(~isempty(cm), ...
    'curation must hang off the distance-to-centre plot itself — that is where the judgement is made');
items = string({findobj(cm,'Type','uimenu').Text});
for want = ["Mark visit edge here", "Delete the visit here", "Seed from the detector", ...
            "Clear curation (back to automatic)", "Save curation"]
    assert(any(contains(items, want)), 'the menu should offer "%s"; it offers: %s', ...
        want, strjoin(items, ' | '));
end

%% (1b) and as buttons, not only buried in a context menu ---------------------------------------
for tg = ["dwMito","dwSeedBtn","dwStartBtn","dwEndBtn","dwEngBtn","dwNoneBtn","dwClearBtn","dwSaveBtn"]
    assert(~isempty(findobj(fig,'Tag',char(tg))), ...
        ['the Dwell tab should carry %s as a visible control — a curation step reachable only by ' ...
         'right-click is one most people never find'], tg);
end

%% (1c) the control strip is still ONE row ---------------------------------------------------------
% A uigridlayout handed more children than cells does not error and does not squeeze them into the
% last cell either — it GROWS A ROW. The strip's fixed height is then split between the two, every
% control is flattened to about half its height and the trailing label is pushed out of sight.
%
% This is invisible to the obvious check. Counting children against rows x cols passes, because by
% the time anything can be measured MATLAB has already added the row and the cells outnumber the
% children. The signature to test is the row count itself: these strips are declared [1 N] and must
% stay [1 N].
for tg = ["dwSeedBtn","dwStartBtn","dwEngBtn","dwSaveBtn","dwWipeBtn"]
    h = findobj(fig,'Tag',char(tg));
    if isempty(h), continue; end
    gp = h(1).Parent;
    assert(numel(gp.RowHeight) == 1, ...
        ['the curation strip holding %s has grown to %d rows — it was declared with one, so it ' ...
         'has more children than ColumnWidth entries and every control in it is now half height'], ...
        tg, numel(gp.RowHeight));
    assert(numel(gp.Children) <= numel(gp.ColumnWidth), ...
        'and %d children against %d columns', numel(gp.Children), numel(gp.ColumnWidth));
end

%% (2) every action is drivable headlessly -----------------------------------------------------------
u = fig.UserData;
want = {'dwMarkAt','dwDeleteAt','dwSeed','dwClear','dwSave','dwCurated','dwIsCurated','dwKey'};
missing = want(~ismember(want, fieldnames(u)));
assert(isempty(missing), ...
    'these curation actions are not drivable from fig.UserData, so nothing can test them: %s', ...
    strjoin(missing, ', '));

%% (2b) the mito class is visible and filterable --------------------------------------------------
tb = findobj(fig,'Type','uitable');
hasMito = false;
for q = 1:numel(tb)
    if iscell(tb(q).ColumnName) && any(strcmp(tb(q).ColumnName,'mito')), hasMito = true; end
end
assert(hasMito, ...
    ['the dwell table must say whether each site is at a mitochondrion — it is on the record ' ...
     '(perSite.mito) and was simply never shown, so there was no way to tell from the table']);
md = findobj(fig,'Tag','dwMito');
assert(~isempty(md) && numel(md(1).Items) == 3, ...
    'and the mito filter should offer all / mito only / non-mito only');

%% (3) safe before a track is selected ---------------------------------------------------------------
assert(isempty(u.dwKey()), 'no track is selected yet, so the key should be empty');
assert(~u.dwIsCurated(), 'and nothing should report as curated');
assert(isempty(u.dwCurated()), 'and there should be no visits to return');
acts = {'dwMarkAt', @() u.dwMarkAt(1.0); 'dwDeleteAt', @() u.dwDeleteAt(1.0); ...
        'dwSeed', @() u.dwSeed(); 'dwClear', @() u.dwClear(); 'dwSave', @() u.dwSave()};
% the playhead and label actions too — pressing them before picking a row is the obvious slip
if isfield(u,'dwMarkPlay'), acts(end+1,:) = {'dwMarkPlay', @() u.dwMarkPlay('start')}; end
if isfield(u,'dwLabel'),    acts(end+1,:) = {'dwLabel',    @() u.dwLabel(true)}; end
for k = 1:size(acts,1)
    try
        acts{k,2}();
    catch ME
        error('cs_dwell_curate_ui_smoke:crash', ...
            ['%s threw before any track was selected (%s) — right-clicking the empty plot is the ' ...
             'first thing a person does'], acts{k,1}, ME.message);
    end
end
assert(~u.dwIsCurated(), 'and after all that, still nothing curated — the no-ops stayed no-ops');

%% (4) the key accessor is live, not captured --------------------------------------------------------
info = functions(u.dwKey);
assert(~strcmp(info.type, 'anonymous'), ...
    ['dwKey must be a nested function: an anonymous @() dwManKey captures the empty build-time ' ...
     'value and returns it forever, which fails silently']);

fprintf('curation UI: %d menu items on the trace axes, %d actions drivable, all safe with no selection\n', ...
    numel(items), numel(want));
fprintf('\nDWELL-CURATE-UI SMOKE PASSED.\n');
end
