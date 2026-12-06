function spt_setup()
%SPT_SETUP  Put every part of the toolkit on the MATLAB path, so any function can be called.
%
% Run this once per MATLAB session before using the functions from your own scripts:
%
%     addpath('/path/to/SPTinMatlab')    % the folder this file is in
%     spt_setup
%
% The launchers (run_track, run_curate, run_analysis, run_contactsites, run_twocolour) and every test call it for
% you, so you only need it when you call functions directly, as in the examples/ folder.
%
% What it adds: this folder, then tool1_track, tool2_analyze, tool3_contactsites, tool3_dcspt and
% examples, each WITH all its subfolders. MATLAB searches the folders on its "path" for a function when you call it
% by name; a function in a folder that is not on the path is "Undefined" even though the file exists.
%
% One kind of folder is left off on purpose: export_template/ holds scripts that are copied next to
% exported data for someone else to run there. They are not functions for you to call.
root = fileparts(mfilename('fullpath'));
addpath(root);
for d = {'tool1_track', 'tool2_analyze', 'tool3_contactsites', 'tool3_dcspt', 'examples'}
    p = fullfile(root, d{1});
    if ~isfolder(p), continue; end
    folders = strsplit(genpath(p), pathsep);           % this folder and every folder inside it
    folders = folders(~cellfun(@isempty, folders) & ~contains(folders, 'export_template'));
    addpath(folders{:});
end
end
