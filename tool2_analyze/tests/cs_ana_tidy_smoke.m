function cs_ana_tidy_smoke()
%CS_ANA_TIDY_SMOKE  The tidy pass moves what it is allowed to, and nothing else.
%
% WHAT IS ASSERTED:
%   1. IT IS A DRY RUN BY DEFAULT. A function that rearranges someone's project on the first call
%      is one nobody can safely try. The default reports and moves nothing.
%   2. THE SPINE IS NEVER MOVED. The build, its pointer, the calibration, the manifest, CSW_final,
%      CS_footprints and CS_tessellation are looked up at the root BY NAME. A project whose
%      CSW_final.mat moved reads as one that was never mapped — worse than an untidy folder.
%   3. WHAT IT MOVES IS STILL FOUND. Every moved file resolves through cs_ana_path('find',...)
%      afterwards, which is the only reason moving it is safe at all.
%   4. IT DOES NOT DELETE. With a copy already in the destination, both are left and the collision
%      is reported — "the root one is stale" is an inference, and a deletion is not reversible.
%   5. UNKNOWN FILES ARE LEFT ALONE, so the default outcome for anything this function has not been
%      taught about is that nothing happens to it.
%
% Synthetic; writes into tempdir only.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path
ana = fullfile(tempdir, sprintf('spt_tidy_%d', feature('getpid')), 'analysis');
if isfolder(ana), rmdir(ana,'s'); end
mkdir(ana);
cleanup = onCleanup(@() rmdir(fileparts(ana),'s')); %#ok<NASGU>

spine = {'MyBuild.mat','active_trackstruct.txt','cs_calib.mat','experiment_details.mat', ...
         'CSW_final.mat','CS_footprints.mat','CS_tessellation.mat'};
movable = {'Density_cellA.mat','Density_cellA.tif','Density_cellA_CSwindows.mat', ...
           'cs_window_dwell.mat','cs_window_track_labels.csv','cs_engage.mat', ...
           'track_exclusions.csv','cs_dwell_manual.csv','examples_mito_150nm.mat'};
stranger = {'notes_to_self.txt','SomeoneElses_v2.mat'};
for f = [spine movable stranger], touch(fullfile(ana, f{1})); end

%% (1) dry run by default -------------------------------------------------------------------------
R = cs_ana_tidy(ana);
assert(R.dryRun, 'the default must be a dry run');
assert(R.nMoved == numel(movable), ...
    'dry run reports %d movable file(s); %d were planted', R.nMoved, numel(movable));
for f = movable
    assert(isfile(fullfile(ana, f{1})), ...
        'the dry run MOVED %s — it is supposed to report and change nothing', f{1});
end

%% (2+3) apply: the spine stays, the rest moves and is still found ---------------------------------
R = cs_ana_tidy(ana, struct('apply',true));
assert(~R.dryRun && R.nMoved == numel(movable), 'apply moved %d of %d', R.nMoved, numel(movable));
for f = spine
    assert(isfile(fullfile(ana, f{1})), ...
        ['%s left the analysis root. Every tool looks for it there by name, so a project missing ' ...
         'it reads as one that was never built or never mapped.'], f{1});
end
for f = movable
    assert(~isfile(fullfile(ana, f{1})), '%s is still loose at the root after apply', f{1});
    found = cs_ana_path(ana, 'find', f{1});
    assert(~isempty(found) && isfile(found), ...
        ['%s cannot be found after the move. Moving a file is only safe because every reader goes ' ...
         'through cs_ana_path; one that cannot be resolved has been lost, not tidied.'], f{1});
end

%% (5) strangers are untouched ---------------------------------------------------------------------
for f = stranger
    assert(isfile(fullfile(ana, f{1})), ...
        '%s was moved; a file the tidy has not been taught about must be left exactly where it is', f{1});
end

%% (4) a collision is reported, not resolved by deleting --------------------------------------------
touch(fullfile(ana,'cs_engage.mat'));                 % a second, newer copy back at the root
R2 = cs_ana_tidy(ana, struct('apply',true));
assert(isfile(fullfile(ana,'cs_engage.mat')), 'the root copy was deleted on a collision');
assert(isfile(cs_ana_path(ana,'engage','cs_engage.mat')), 'the folder copy was destroyed on a collision');
assert(any(contains(R2.skipped, 'cs_engage.mat')), ...
    'a collision must be reported; skipped said: %s', strjoin(R2.skipped, ' | '));

fprintf('cs_ana_tidy_smoke: OK\n');
end

function touch(p)
d = fileparts(p); if ~isfolder(d), mkdir(d); end
fid = fopen(p,'w'); fprintf(fid,'x'); fclose(fid);
end
