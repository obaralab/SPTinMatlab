function run_analysis()
%RUN_ANALYSIS  Launch Tool 3 — "Analysis".
%   Tabs: Experiment | Build / Analyse.
%   Builds analysis/<name>.mat from the project's tracks/ folder (preferring Tool 2's curated XML
%   when it is there), computes per-track MSD/D and per-localization rolling D, and points
%   analysis/active_trackstruct.txt at it — the build Tool 4 then analyses. The lower half of that
%   same tab reads the build back: the picked track's step vectors, and its intensity trace with
%   the bleaching steps fitted to it. Tracks can also be removed from the build there.
%   A two-colour build (each cell tracked in two colours, <cell>__ch1 and <cell>__ch2) then goes to
%   the dcSPT tool, run_twocolour; a one-colour build to Contact sites, run_contactsites.
%   Input is a Tool 1 project folder. The build reads the tracks folder on disk, so this tool does
%   not need Tool 2 open — curate first only if you intend to.
%   Shares its implementation with the other launchers; this opens spt_analyze_app in 'analysis'
%   mode.
spt_setup();          % every tool on the MATLAB path (spt_setup.m sits next to this file)
spt_analyze_app('analysis');
end
