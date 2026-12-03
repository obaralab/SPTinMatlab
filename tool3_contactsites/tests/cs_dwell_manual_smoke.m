function cs_dwell_manual_smoke()
%CS_DWELL_MANUAL_SMOKE  Hand-marked visits survive the round trip, and stay distinguishable from
%the ones nobody looked at.
%
% WHAT IS ASSERTED:
%   1. A ROUND TRIP THROUGH THE CSV IS LOSSLESS, to the precision a person could possibly care
%      about. The file is the artefact; if it cannot come back, curating into it is not real work.
%   2. "CURATED, NO VISITS" IS NOT "NOT CURATED". A person who looked at a track and judged that it
%      never engages has produced a measurement, and pooling that with the tracks nobody opened
%      would quietly inflate every engaged fraction. get() returns 0x2 for one and [] for the other.
%   3. IT IS KEYED ON THE WHOLE IDENTITY - cell, site, window, track. The same track column at two
%      sites, or one site in two windows, are different judgements.
%   4. SETTING TWICE REPLACES, so correcting an edge does not leave the old one behind.
%   5. A MALFORMED VISIT IS REFUSED, not stored: an exit before its entry would produce a negative
%      dwell that flows into tau as a negative time.
%   6. THE VAPB EXPORT MATCHES THE PUBLISHED SHAPE, so a curated set can be compared with
%      BindingInfo.mat directly.
%
% Synthetic; writes only under tempdir.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

proj = fullfile(tempdir, sprintf('cs_dwman_%d', feature('getpid')));
if isfolder(proj), rmdir(proj,'s'); end
mkdir(fullfile(proj,'analysis'));
cleanup = onCleanup(@() rmdir(proj,'s'));

f1 = '250408_VAPB_WT_013_spt1'; f2 = 'other_cell_spt1';

%% (1) round trip -----------------------------------------------------------------------------------
M = cs_dwell_manual('load', proj);
assert(isempty(M), 'a project with no file should load empty, not error');
M = cs_dwell_manual('set', M, f1, 43, 3, 612, [7.042 8.117; 10.5 11.25]);
M = cs_dwell_manual('set', M, f1, 43, 3, 623, zeros(0,2));         % looked at, no visits
M = cs_dwell_manual('set', M, f2, 7, 1, 5, [1.0 2.0]);
cs_dwell_manual('save', proj, M);
curFile = fullfile(proj,'analysis','curation','cs_dwell_manual.csv');
assert(isfile(curFile), ...
    ['the CSV belongs in analysis/curation/, beside the track exclusions — it is the same kind of ' ...
     'thing, a human judgement the pipeline must not overwrite']);

M2 = cs_dwell_manual('load', proj);
assert(numel(M2) == 3, 'three curated tracks should come back, got %d', numel(M2));
ev = cs_dwell_manual('get', M2, f1, 43, 3, 612);
assert(isequal(size(ev), [2 2]) && max(abs(ev(:) - [7.042;10.5;8.117;11.25])) < 1e-6, ...
    'the visits must survive the CSV exactly; got %s', mat2str(ev,6));

%% (2) curated-with-no-visits is its own state ---------------------------------------------------
evNone = cs_dwell_manual('get', M2, f1, 43, 3, 623);
evNever = cs_dwell_manual('get', M2, f1, 43, 3, 999);
assert(~isempty(evNone) || isequal(size(evNone),[0 2]), 'curated-empty should come back as 0x2');
assert(isequal(size(evNone), [0 2]), 'curated with no visits is a 0x2, got %s', mat2str(size(evNone)));
assert(isempty(evNever) && ~isequal(size(evNever), [0 2]), ...
    ['a track nobody curated must be [] and NOT a 0x2 — otherwise "looked at, never engages" and ' ...
     '"never looked at" pool together and every engaged fraction is wrong']);
assert(cs_dwell_manual('has', M2, f1, 43, 3, 623), 'the curated-empty track still counts as curated');
assert(~cs_dwell_manual('has', M2, f1, 43, 3, 999), 'the untouched one does not');

%% (3) keyed on the whole identity -----------------------------------------------------------------
assert(isempty(cs_dwell_manual('get', M2, f1, 44, 3, 612)), 'a different SITE is a different key');
assert(isempty(cs_dwell_manual('get', M2, f1, 43, 4, 612)), 'a different WINDOW is a different key');
assert(isempty(cs_dwell_manual('get', M2, f2, 43, 3, 612)), 'a different CELL is a different key');
assert(~isempty(cs_dwell_manual('get', M2, f2, 7, 1, 5)),   'and the second cell is still there');

%% (4) setting twice replaces ------------------------------------------------------------------------
M3 = cs_dwell_manual('set', M2, f1, 43, 3, 612, [7.20 8.05]);
ev3 = cs_dwell_manual('get', M3, f1, 43, 3, 612);
assert(isequal(size(ev3), [1 2]) && abs(ev3(1) - 7.20) < 1e-9, ...
    'correcting an edge must REPLACE the visits, not append (got %s)', mat2str(ev3,4));
n = cs_dwell_manual('count', M3);
assert(isequal(n, [3 2]), 'count should be [tracks visits] = [3 2], got %s', mat2str(n));

%% (5) a malformed visit is refused ------------------------------------------------------------------
bad = false;
try, cs_dwell_manual('set', M3, f1, 43, 3, 700, [5.0 4.0]); catch, bad = true; end
assert(bad, 'an exit before its entry must be refused — it becomes a negative dwell downstream');

%% (6) the VAPB shape ----------------------------------------------------------------------------
D = cs_dwell_manual('vapb', M3);
assert(numel(D) == 3 && all(isfield(D, {'EntryPts','ExitPts','DwellTimes'})), ...
    'the export should carry the published field names');
j = find(arrayfun(@(d) d.trackID == 5, D), 1);
assert(~isempty(j) && abs(D(j).DwellTimes - 1.0) < 1e-9, ...
    'DwellTimes must be exit minus entry, as BindingInfo stores it');

%% (7) clearing goes back to automatic ---------------------------------------------------------------
M4 = cs_dwell_manual('clear', M3, f1, 43, 3, 623);
assert(~cs_dwell_manual('has', M4, f1, 43, 3, 623), 'clearing should return the track to automatic');
cs_dwell_manual('save', proj, M4);
M5 = cs_dwell_manual('load', proj);
assert(numel(M5) == 2, 'and that should survive the save (%d)', numel(M5));

%% (8) END TO END: a curated track's edges are what the classifier measures --------------------------
% The point of the store. Build one site whose member track makes TWO clear visits, let the
% detector have it, then curate a deliberately different answer and check the numbers move to the
% person's - and that the provenance says so.
rng(21); dtE = 0.02; nF = 400; R = 0.15; th = linspace(0,2*pi,40)';
nTr = 3; X = ones(nF,nTr); Y = zeros(nF,nTr); F = repmat((0:nF-1)',1,nTr);
X(60:120,1) = 0.01; Y(60:120,1) = 0.01;         % track 1, visit 1
X(240:300,1) = 0.01; Y(240:300,1) = 0.01;       % track 1, visit 2
X(80:150,2) = 0.01;  Y(80:150,2) = 0.01;        % track 2 visits too, and is NEVER curated
CSW = struct('file','cellZ','cellIndex',1,'csID',9,'window',1,'winFrames',[0 nF-1], ...
    'siteUID',1,'tracks',1:nTr,'CSmatrix',cat(3,F,X,Y),'refboundary',R*[cos(th) sin(th)], ...
    'dt',dtE,'MitoFlag',0,'refCenter',[5 5],'SF',30,'condition','ctrl','day','d1','excluded',false);

Gauto = cs_engage_classify(CSW, struct('verbose',false));
ja = find([Gauto.perTrack.trackCol] == 1, 1);
assert(~isempty(ja), 'track 1 should be a member');
assert(~Gauto.perTrack(ja).curated, 'with no store, nothing is curated');
autoN = Gauto.perTrack(ja).nEngage;

% a person says: actually ONE visit, and a shorter one
Mz = cs_dwell_manual('set', cs_dwell_manual('load', proj), 'cellZ', 9, 1, 1, [1.40 1.80]);
Gman = cs_engage_classify(CSW, struct('verbose',false,'manual',Mz));
jm = find([Gman.perTrack.trackCol] == 1, 1);
assert(Gman.perTrack(jm).curated, 'the curated track must be flagged as such');
assert(Gman.perTrack(jm).nEngage == 1, ...
    ['the classifier must measure the PERSON''s visits, not the detector''s (got %d, detector ' ...
     'found %d) — a re-run that silently overrode hand curation would make curating pointless'], ...
    Gman.perTrack(jm).nEngage, autoN);
assert(abs(Gman.perTrack(jm).longest_s - 0.42) < 0.05, ...
    'and their duration, snapped to real localizations (got %.3f s, marked 0.40 s)', ...
    Gman.perTrack(jm).longest_s);
assert(Gman.params.nCurated == 1, 'the mixture must be reported: nCurated = %d', Gman.params.nCurated);
others = [Gman.perTrack([Gman.perTrack.trackCol] ~= 1).curated];
assert(~any(others), 'and the tracks nobody curated must still be detected, not blanked');

%% (9) CURATION REPLACES THE DETECTED VISITS IN THE DWELL RESULT TOO ---------------------------------
% The defect: curation reached cs_engage_classify but NOT cs_window_dwell's own event loop, so a
% track could read "CURATED · 2 visits" in the status line while the table beside it still showed
% the detector's 3, the plot still bracketed them, and the histogram and k_out still counted them.
% The curation changed nothing anyone was looking at.
DDauto = cs_window_dwell(CSW, struct('save',false,'verbose',false));
ja2 = find([DDauto.perTrack.trackCol] == 1, 1);
nAuto = DDauto.perTrack(ja2).numDwell;
assert(nAuto >= 2, 'the fixture should give the detector at least 2 visits to disagree with (%d)', nAuto);

DDman = cs_window_dwell(CSW, struct('save',false,'verbose',false,'manual',Mz));
jm2 = find([DDman.perTrack.trackCol] == 1, 1);
assert(DDman.perTrack(jm2).numDwell == 1, ...
    ['the per-track row the TABLE shows must follow the curation (%d, detector said %d) — a row ' ...
     'reading "CURATED" beside the detector''s own counts is the bug this pins'], ...
    DDman.perTrack(jm2).numDwell, nAuto);
evm = [DDman.events.trackCol] == 1;
assert(nnz(evm) == 1, ...
    'and the event list behind k_out and the dwell histogram too (%d events)', nnz(evm));
assert(abs(DDman.perTrack(jm2).longest_s - 0.42) < 0.05, ...
    'with the person''s duration, snapped to real frames (%.3f s)', DDman.perTrack(jm2).longest_s);
% Uncurated tracks must come through IDENTICAL — the store replaces one track's visits, not the run.
ka = [DDauto.perTrack.trackCol] ~= 1; km = [DDman.perTrack.trackCol] ~= 1;
assert(isequal([DDauto.perTrack(ka).numDwell], [DDman.perTrack(km).numDwell]), ...
    'tracks nobody curated must be detected exactly as before: %s vs %s', ...
    mat2str([DDauto.perTrack(ka).numDwell]), mat2str([DDman.perTrack(km).numDwell]));
assert(any([DDman.perTrack(km).numDwell] > 0), ...
    'and the fixture must contain an uncurated track that DOES visit, or that proves nothing');

%% (9b) A PROJECT WRITTEN BEFORE THE MOVE STILL LOADS ------------------------------------------------
% Curation written when this file lived at analysis/ must keep being found. A reader that only
% looked in the new folder would report "nobody has curated anything" rather than "the file moved",
% which is the kind of silence that loses work.
legacy = fullfile(proj,'analysis','cs_dwell_manual.csv');
copyfile(curFile, legacy);
delete(curFile);
Mlegacy = cs_dwell_manual('load', proj);
assert(~isempty(Mlegacy), 'a curation file at the OLD root location must still be read');
assert(cs_dwell_manual('has', Mlegacy, f1, 43, 3, 612), 'and its rows must come back intact');
delete(legacy);
cs_dwell_manual('save', proj, M3);      % put it back in the new home for the rest of the test

%% (10) CLEARING EVERYTHING KEEPS A COPY ------------------------------------------------------------
% Hand curation is the one thing in a project that cannot be recomputed. "Start over" must therefore
% never be a plain delete.
cs_dwell_manual('save', proj, M3);
assert(isfile(curFile), 'something to clear');
bak = cs_dwell_manual('clearAll', proj);
assert(~isfile(curFile), 'clearAll should remove the file');
assert(~isempty(bak) && isfile(bak), ...
    'and it must leave a dated backup beside it — this is unrecomputable work (%s)', bak);
Tb = readtable(bak, 'VariableNamingRule','preserve');
assert(height(Tb) >= 2, 'the backup must hold the rows that were cleared (%d)', height(Tb));
assert(isempty(cs_dwell_manual('load', proj)), 'and the project loads empty afterwards');
assert(isempty(cs_dwell_manual('clearAll', proj)), ...
    'clearing an already-clear project is a no-op, not an error');

fprintf(['manual dwell: %d tracks / %d visits round-trip through CSV; curated-empty distinct from ' ...
         'uncurated; keyed on cell+site+window+track; bad visit refused. Curation drives BOTH ' ...
         'halves: classifier %d vs detector %d engagements, dwell table %d vs %d visits\n'], ...
         n(1), n(2), Gman.perTrack(jm).nEngage, autoN, DDman.perTrack(jm2).numDwell, nAuto);
fprintf('\nDWELL-MANUAL SMOKE PASSED.\n');
end
