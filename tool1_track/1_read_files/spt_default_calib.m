function [cal, src] = spt_default_calib(projectDir)
%SPT_DEFAULT_CALIB  The calibration a cell gets when it can supply none of its own - from cs_calib.mat.
%
% IN PLAIN WORDS
%   Every cell is run on its own pixel size and frame interval, read from its movie, its
%   _settings.txt or a value you typed. Only a cell with NONE of those falls back, and the fallback
%   is read from a cs_calib.mat file - never from a number written in the code. Looked for in this
%   order, each value from the first file that has it:
%     <project>/analysis/cs_calib.mat   the dataset's calibration (Tools 2-4 write it; cs_config reads it)
%     <project>/tracks/cs_calib.mat     Tools 2-4's staging copy
%     <project>/cs_calib.mat
%     <toolkit>/config/cs_calib.mat     this installation's default: edit it for your microscope
%   A value no file gives is NaN: a cell with nothing of its own is then refused, not run on a
%   scale from someone else's rig.
%
% HOW TO CALL IT
%   [cal, src] = spt_default_calib(projectDir)     projectDir '' = the toolkit's file only
%   cal : .pixUm (um/px)  .dt_s (s/frame)  .fovUm (um)  .precNm (localization precision, nm)
%   src : the same fields, each the path of the cs_calib.mat it came from ('' when none)
%
% EXAMPLE
%   cal = spt_default_calib('');          % what config/cs_calib.mat says
%   cal.pixUm                             % 0.10785 as shipped
%
% THE FILE holds a struct named 'calib' with any of pixSizeUm, dt_s, fovUm, binNm (the precision),
% snapFovUm - the file Tools 2-4 write. To change the default for your microscope:
%   calib = load(f).calib; calib.pixSizeUm = 0.1019; calib.dt_s = 0.010; save(f, 'calib')
% with f = spt_default_calib('path').
here = fileparts(fileparts(fileparts(mfilename('fullpath'))));     % the toolkit (this is tool1_track/1_read_files)
toolkitFile = fullfile(here, 'config', 'cs_calib.mat');
if nargin >= 1 && (ischar(projectDir) || isstring(projectDir)) && strcmp(char(projectDir), 'path')
    cal = toolkitFile; src = ''; return
end
files = {};
if nargin >= 1 && ~isempty(projectDir) && isfolder(projectDir)
    d = char(projectDir);
    files = {fullfile(d, 'analysis', 'cs_calib.mat'), fullfile(d, 'tracks', 'cs_calib.mat'), fullfile(d, 'cs_calib.mat')};
end
files{end+1} = toolkitFile;
want = {'pixUm', 'pixSizeUm'; 'dt_s', 'dt_s'; 'fovUm', 'fovUm'; 'precNm', 'binNm'};
cal = struct('pixUm', NaN, 'dt_s', NaN, 'fovUm', NaN, 'precNm', NaN);
src = struct('pixUm', '', 'dt_s', '', 'fovUm', '', 'precNm', '');
for i = 1:numel(files)
    c = read_(files{i});
    if isempty(c), continue; end
    for w = 1:size(want, 1)
        f = want{w, 1}; g = want{w, 2};
        if ~isfinite(cal.(f)) && isfield(c, g) && isnumeric(c.(g)) && isscalar(c.(g)) && isfinite(c.(g)) && c.(g) > 0
            cal.(f) = double(c.(g)); src.(f) = files{i};
        end
    end
end
end

function c = read_(f)
% The 'calib' struct in f, or [] (a missing or unreadable file is simply not a source).
c = [];
if ~isfile(f), return; end
try
    S = load(f);
    if isfield(S, 'calib') && isstruct(S.calib), c = S.calib; end
catch
end
end
