function R = cs_ana_tidy(anaDir, opts)
%CS_ANA_TIDY  Sweep an analysis folder's loose artifacts into the folders cs_ana_path defines.
%
%   R = cs_ana_tidy(anaDir)                  DRY RUN — reports what it would move, moves nothing
%   R = cs_ana_tidy(anaDir, struct('apply',true))   actually moves them
%
%   R  .moved (n x 2 cellstr: from, to) .skipped (cellstr with reasons) .nMoved .nSkipped .dryRun
%
% WHY. A project that has been through more than one version of this pipeline ends up with density
% files at the analysis root, in density/ and in Densities/ at the same time — three places, two of
% them differing only by a plural. Nothing is broken by that (every reader goes through
% cs_ana_path('find',...), which checks the subfolders and then the root), but a person looking for
% "the density for this cell" has to know all three, and a stale copy at the root is indistinguishable
% from a current one.
%
% WHAT IT WILL NOT TOUCH. Only files whose READERS have been checked to resolve the new location are
% on the list. The project's spine stays at the root because tools look for it there by name:
%   <build>.mat, active_trackstruct.txt, cs_calib.mat, experiment_details.mat,
%   CSW_final.mat, CS_footprints.mat, CS_tessellation.mat
% Moving any of those would make a project read as though it had never been mapped — the one failure
% mode worth more than the tidiness. Anything unrecognised is left alone and listed in .skipped, so
% the default outcome for a file this function has not been taught about is that nothing happens.
%
% Densities/<base>_rho.tif is NOT consolidated into density/: the advisor's external ContactSites
% code opens that exact path, and so do cs_window_picker's grid probe and cs_default_gridsf.

if nargin < 2, opts = struct(); end
doIt = isstruct(opts) && isfield(opts,'apply') && ~isempty(opts.apply) && logical(opts.apply);
R = struct('moved',{cell(0,2)},'skipped',{{}},'nMoved',0,'nSkipped',0,'dryRun',~doIt);
anaDir = char(anaDir);
if isempty(anaDir) || ~isfolder(anaDir), R.skipped{end+1} = 'no analysis folder'; R.nSkipped = 1; return; end

% pattern -> cs_ana_path kind. Order matters: the first match wins, so the more specific
% Density_*_CSwindows.mat pattern would be redundant here only because both go to 'density'.
rules = { ...
    'Density_*_CSwindows.mat',    'density'; ...
    'Density_*.mat',              'density'; ...
    'Density_*.tif',              'density'; ...
    'cs_window_dwell.mat',        'dwell'; ...
    'cs_window_dwell.csv',        'dwell'; ...
    'cs_window_track_labels.csv', 'dwell'; ...
    'cs_engage.mat',              'engage'; ...
    'cs_engage_tracks.csv',       'engage'; ...
    'cs_engage_sites.csv',        'engage'; ...
    'track_exclusions.csv',       'curation'; ...
    'cs_dwell_manual.csv',        'curation'; ...
    'cs_dwell_manual_*.csv',      'curation'; ...
    'examples_*.mat',             'examples'};

% FIRST MATCH WINS, and that needs enforcing rather than assuming: Density_cellA_CSwindows.mat
% matches both Density_*_CSwindows.mat and Density_*.mat, so without this it is planned twice -
% reported as two files on a dry run, and on apply the second pass finds it already gone.
seen = containers.Map('KeyType','char','ValueType','logical');
for r = 1:size(rules,1)
    D = dir(fullfile(anaDir, rules{r,1}));
    for i = 1:numel(D)
        if D(i).isdir, continue; end
        if isKey(seen, D(i).name), continue; end
        seen(D(i).name) = true; %#ok<NASGU>
        src = fullfile(anaDir, D(i).name);
        dst = cs_ana_path(anaDir, rules{r,2}, D(i).name);
        if strcmp(src, dst), continue; end
        if isfile(dst)
            % Both copies exist. The one in the folder is the one every reader already resolves to
            % (findExisting checks subfolders first), so the root copy is the stale one - but this
            % function does not delete, because "stale" is an inference and a deletion is not
            % reversible. Say so and leave both.
            % Name the FOLDER, not the kind. 'engage' is a routing key; the directory on disk is
            % engagement/, and a message pointing at a path that does not exist sends the reader
            % looking for a folder they will not find.
            dparts = strsplit(fileparts(dst), filesep);
            R.skipped{end+1} = sprintf('%s: a copy is already in %s/ — left both, the folder one is what readers use', ...
                D(i).name, dparts{end}); %#ok<AGROW>
            continue
        end
        if doIt
            [ok, msg] = movefile(src, dst);
            if ~ok
                R.skipped{end+1} = sprintf('%s: %s', D(i).name, msg); %#ok<AGROW>
                continue
            end
        end
        R.moved(end+1,:) = {src, dst}; %#ok<AGROW>
    end
end
R.nMoved = size(R.moved,1); R.nSkipped = numel(R.skipped);
end
