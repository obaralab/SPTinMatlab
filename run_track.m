function run_track(projectFolder)
%RUN_TRACK  Launch Tool 1 — SPT "Track & filter".
%   Tabs: Match files | Detect | Track & filter | Experiment.
%   Needs a dataset folder holding spt/, er_seg/, mito_seg/; writes tracks/<base>_tracks_filtered.xml
%   + _spots_filtered.csv + _settings.txt — the project folder Tool 2 imports.
%
%   run_track                 % opens on the Match files tab: pick the project there
%   run_track('~/data/proj')  % opens that project: fills the folders, scans, shows its first cell
%                             % on the Detect tab. Two colours in ch1/ + ch2/ (no spt/) work too.
spt_setup();          % every tool on the MATLAB path (spt_setup.m sits next to this file)
if nargin < 1, spt_app(); else, spt_app(projectFolder); end
end
