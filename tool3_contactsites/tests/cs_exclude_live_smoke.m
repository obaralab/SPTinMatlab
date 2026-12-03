function cs_exclude_live_smoke()
%CS_EXCLUDE_LIVE_SMOKE  A cell excluded on the Experiment tab must be gone from EVERY tab, not just
%the one that reads the manifest directly.
%
% THE DEFECT THIS PINS. The EXCLUDE flag lives in the manifest, and CSW carries only a COPY of it
% that cs_condition_apply stamps onto each site. Nothing re-stamped that copy when CSW was loaded
% from disk or rebuilt by the mapper, and the Dwell tab handed the driver a FOLDER - so the driver
% re-read the stale file. The Contact sites tab filters against the live manifest and dropped the
% cell; Refine, Sites and Dwell kept measuring it. One project, two answers, nothing on screen to
% say why.
%
% WHAT IS ASSERTED:
%   1. A STALE RECORD KEEPS THE CELL. This is the mechanism, and it must stay true - the classifier
%      is right to trust the record; the bug was that nobody kept the record current.
%   2. STAMPING FROM THE LIVE MANIFEST DROPS IT, in memory, without rewriting the file.
%   3. cs_window_dwell TAKES THE ARRAY, so the app can hand it the stamped one.
%   4. FOLDER vs ARRAY DISAGREE when the file is stale - which is precisely the user-visible bug,
%      and the reason the app now passes the array.
%
% Synthetic; writes only under tempdir.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

proj = fullfile(tempdir, sprintf('cs_exclive_%d', feature('getpid')));
if isfolder(proj), rmdir(proj,'s'); end
ana = fullfile(proj,'analysis'); mkdir(ana);
cleanup = onCleanup(@() rmdir(proj,'s'));

%% fixture: three cells, one of which the manifest excludes ----------------------------------------
rng(11); dt = 0.02; nF = 300; R = 0.15; th = linspace(0,2*pi,40)';
files = {'keepA','keepB','dropC'};
CSW = struct([]);
for c = 1:numel(files)
    nTr = 10; X = ones(nF,nTr); Y = zeros(nF,nTr); F = repmat((0:nF-1)',1,nTr);
    for j = 1:6
        t0 = 20 + randi(100); t1 = min(nF-10, t0 + 40);
        X(t0:t1,j) = 0.01; Y(t0:t1,j) = 0.01;
    end
    CSW(end+1).file = files{c}; %#ok<AGROW>
    CSW(end).cellIndex = c; CSW(end).csID = 1; CSW(end).window = 1;
    CSW(end).winFrames = [0 nF-1]; CSW(end).siteUID = c; CSW(end).tracks = 1:nTr;
    CSW(end).CSmatrix = cat(3,F,X,Y); CSW(end).refboundary = R*[cos(th) sin(th)];
    CSW(end).dt = dt; CSW(end).MitoFlag = 0; CSW(end).refCenter = [5 5]; CSW(end).SF = 30;
    CSW(end).condition = 'ctrl'; CSW(end).day = 'd1';
    CSW(end).excluded = false;                    % STALE: written before dropC was excluded
end
save(fullfile(ana,'CSW_final.mat'),'CSW','-v7.3');      % the stale file on disk

live = struct('cells', struct('file',{'keepA','keepB','dropC'}, 'folder',{ana,ana,ana}, ...
                              'day',{'d1','d1','d1'}, 'condition',{'ctrl','ctrl','ctrl'}, ...
                              'exclude',{false,false,true}));    % the user just ticked dropC

hasC = @(G) any(string({G.perSite.file}) == "dropC");

%% (1) the stale record keeps the cell ---------------------------------------------------------------
Gstale = cs_engage_classify(CSW, struct('verbose',false));
assert(hasC(Gstale), ...
    ['a record that still says excluded=false MUST keep the cell - the classifier trusts the ' ...
     'record, which is why the record has to be kept current']);

%% (2) stamping from the live manifest drops it, without touching the file ----------------------------
before = dir(fullfile(ana,'CSW_final.mat'));
Rc = cs_condition_apply(CSW, struct('manifest', live, 'save', false, 'verbose', false));
CSWlive = Rc.CSW;
after = dir(fullfile(ana,'CSW_final.mat'));
assert(isequal(before.bytes, after.bytes) && isequal(before.datenum, after.datenum), ...
    'stamping in memory must not rewrite CSW_final.mat - opening a tab is not a save');
assert(CSWlive(3).excluded && ~CSWlive(1).excluded, 'the stamp should flag exactly the excluded cell');
Glive = cs_engage_classify(CSWlive, struct('verbose',false));
assert(~hasC(Glive), 'once stamped, the excluded cell must be gone from the classifier');
assert(numel(Glive.perSite) == numel(Gstale.perSite) - 1, ...
    'and it must be the ONLY difference (%d -> %d sites)', numel(Gstale.perSite), numel(Glive.perSite));

%% (3)(4) the dwell driver takes the array, and folder vs array disagree on a stale file --------------
DDarr = cs_window_dwell(CSWlive, struct('anaDir',ana,'save',false,'verbose',false));
assert(isstruct(DDarr) && isfield(DDarr,'engage'), 'cs_window_dwell should accept a CSW array');
assert(~hasC(DDarr.engage), 'the array it was handed is the stamped one, so dropC must be absent');

DDdir = cs_window_dwell(ana, struct('save',false,'verbose',false));
assert(hasC(DDdir.engage), ...
    ['reading the FOLDER re-reads the stale file, so the excluded cell comes back - this is the ' ...
     'user-visible bug, and the reason the app now hands over the array']);

nA = numel(DDarr.engage.perSite); nD = numel(DDdir.engage.perSite);
assert(nD == nA + 1, 'folder and array should differ by exactly the excluded cell (%d vs %d)', nD, nA);

%% (5) ONE RESULT, ONE SET OF CELLS ------------------------------------------------------------------
% The halves of a dwell result used to disagree: cs_window_dwell counted every cell for its events,
% member tracks and k_out, while the .engage half it calls dropped the excluded ones. On a real
% 16-cell project with 12 excluded that printed "556 site-windows · 3004 member tracks · 387 of 529
% member tracks engaged" — two denominators in one sentence, and an escape rate built from cells the
% person had deselected (5.10 /s against a true 9.7). Assert the halves agree.
cellsOf = @(S) unique(string({S.file}));
cE = cellsOf(DDarr.engage.perTrack); cT = cellsOf(DDarr.perTrack); cS = cellsOf(DDarr.perSite);
assert(isequal(sort(cE), sort(cT)) && isequal(sort(cT), sort(cS)), ...
    ['every half of one dwell result must describe the SAME cells — events/perTrack %s vs ' ...
     'engage %s'], strjoin(cT,','), strjoin(cE,','));
assert(~any(cT == "dropC"), 'and the excluded cell must be in none of them');
if ~isempty(DDarr.events)
    assert(~any(cellsOf(DDarr.events) == "dropC"), 'including the raw event list behind k_out');
end
% NOT asserted: numel(perTrack) == numel(engage.perTrack). Those are different populations on
% purpose — perTrack holds only the tracks that visited at all, engage.perTrack holds every member
% track, because the ones that stayed away are the denominator of "what fraction engaged". They
% happen to match on some data and must not be made to.

fprintf(['exclusion: stale record keeps dropC (%d sites), live stamp removes it (%d), file untouched; ' ...
         'cs_window_dwell takes the array and agrees; all halves cover the same %d cell(s)\n'], ...
         nD, nA, numel(cT));
fprintf('\nEXCLUDE-LIVE SMOKE PASSED.\n');
end
