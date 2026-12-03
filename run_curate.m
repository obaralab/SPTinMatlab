function run_curate()
%RUN_CURATE  Launch Tool 2 — "Curate".
%   Tabs: Experiment | Import & Curate.
%   Takes a Tool 1 project folder and writes curated tracks back to tracks/ as
%   *_tracks_curated.xml. Building the TrackStruct from those is Tool 3 (run_analysis), which reads
%   the folder rather than this tool's state — so curation and building are separate jobs.
%   Shares its implementation with the other launchers; this opens spt_analyze_app in 'curate' mode.
spt_setup();          % every tool on the MATLAB path (spt_setup.m sits next to this file)
spt_curate_app();
end
