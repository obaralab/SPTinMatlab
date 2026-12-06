function run_twocolour(projectDir)
%RUN_TWOCOLOUR  Launch the dcSPT tool: two tracked colours of each cell, related to each other.
%   Tool 4 of 4, the two-colour branch. After Tool 3 (run_analysis) builds a project, the project
%   goes on to Contact sites (run_contactsites) or to this tool.
%   Tabs: Experiment | Pairs | dcSPT files.
%   It reads the project's ACTIVE build in analysis/ (the named .mat that active_trackstruct.txt
%   points at, else TrackStruct.mat), so build with Tool 3 first. A dcSPT project (cells named
%   <cell>_c1, <cell>_c2) is an SPTinMatlab project too: build it in Tool 3 and open it here.
%
%   Not called run_dcspt: that is the launcher of the dcSPT toolkit itself, and the two toolkits
%   are meant to sit on one MATLAB path.
%
%   run_twocolour               pick the project in the window
%   run_twocolour(projectDir)   open on that project
if nargin < 1, projectDir = ''; end
spt_setup();          % every tool on the MATLAB path (spt_setup.m sits next to this file)
spt_dcspt_app(projectDir);
end
