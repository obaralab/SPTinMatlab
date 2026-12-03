function run_contactsites()
%RUN_CONTACTSITES  Launch Tool 4 — "Contact Sites".
%   Tabs: Experiment | Contact sites | Refine | Sites | Dwell | Engagement | Compare.
%   Starts from the project's ACTIVE build in analysis/ — the named .mat that
%   active_trackstruct.txt points at, else TrackStruct.mat — so build with Tool 3 first.
%   This was Tool 3 when the toolkit had three parts.
spt_setup();          % every tool on the MATLAB path (spt_setup.m sits next to this file)
spt_analyze_app('contactsites');
end
