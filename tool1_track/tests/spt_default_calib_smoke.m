function spt_default_calib_smoke()
%SPT_DEFAULT_CALIB_SMOKE  The fallback calibration comes from cs_calib.mat, never from the code.
%
%   (A) THE TOOLKIT'S FILE. spt_default_calib('') returns what config/cs_calib.mat holds.
%   (B) A PROJECT'S OWN FILE WINS, field by field: analysis/ over tracks/ over the project folder over
%       the toolkit's - a field the project's file lacks still comes from the next one.
%   (C) NO NUMBER IN THE CODE. No line of code in the tools sets a calibration to the reference rig's
%       0.10785 um/px or 0.020064 s (the detector's tuning scale in spt_dog is a constant, not a
%       fallback, and is the one exception).
%   (D) cs_config's defaults are the toolkit file's, and it says where they came from.
%   (E) TOOL 1: a cell whose movie has no calibration of its own is shown, and would be run, at the
%       value in its project's analysis/cs_calib.mat.
%   (F) THE COLOUR PICKER is on the Detect tab's Cell row, not in the collapsed interleaved row.
% Synthetic folders only. About 20 seconds.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();
top = fileparts(fileparts(fileparts(mfilename('fullpath'))));

%% (A) the toolkit's file
f = spt_default_calib('path');
assert(strcmp(f, fullfile(top, 'config', 'cs_calib.mat')) && isfile(f), 'the toolkit''s calibration should be config/cs_calib.mat (%s)', f);
k = load(f).calib;
[c, s] = spt_default_calib('');
assert(c.pixUm == k.pixSizeUm && c.dt_s == k.dt_s && c.fovUm == k.fovUm && strcmp(s.pixUm, f), 'spt_default_calib('''') should return the file''s values');
fprintf('(A) config/cs_calib.mat: %.5g um/px, %.5g s/frame, %.4g um FOV\n', c.pixUm, c.dt_s, c.fovUm);

%% (B) a project's own file, field by field
p = fullfile(tempdir, sprintf('spt_defcal_%d', feature('getpid')));
if isfolder(p), rmdir(p, 's'); end
mkdir(fullfile(p, 'analysis')); mkdir(fullfile(p, 'tracks')); mkdir(fullfile(p, 'spt'));
cleanup = onCleanup(@() rmdir(p, 's'));
calib = struct('pixSizeUm', 0.2); save(fullfile(p, 'analysis', 'cs_calib.mat'), 'calib');
calib = struct('pixSizeUm', 0.3, 'dt_s', 0.05); save(fullfile(p, 'tracks', 'cs_calib.mat'), 'calib');
[c, s] = spt_default_calib(p);
assert(c.pixUm == 0.2 && contains(s.pixUm, fullfile('analysis', 'cs_calib.mat')), 'analysis/ should give the pixel size');
assert(c.dt_s == 0.05 && contains(s.dt_s, fullfile('tracks', 'cs_calib.mat')), 'tracks/ should give the frame interval analysis/ lacks');
assert(c.fovUm == k.fovUm && strcmp(s.fovUm, f), 'the FOV neither project file has should come from the toolkit''s');
fprintf('(B) project files win field by field: 0.2 um/px from analysis/, 0.05 s from tracks/, FOV from the toolkit\n');

%% (C) no fallback number in the code
L = dir(fullfile(top, 'tool*', '**', '*.m'));
L = L(~contains({L.folder}, [filesep 'tests']));
hits = {};
for i = 1:numel(L)
    if strcmp(L(i).name, 'spt_dog.m'), continue; end            % the detector's tuning scale: not a fallback
    t = splitlines(fileread(fullfile(L(i).folder, L(i).name)));
    for j = 1:numel(t)
        code = regexprep(t{j}, '%.*$', '');                      % the line without its comment
        if ~isempty(regexp(code, '0\.10785|0\.020064', 'once')), hits{end+1} = sprintf('%s:%d', L(i).name, j); end %#ok<AGROW>
    end
end
assert(isempty(hits), 'a calibration is written in the code: %s', strjoin(hits, ', '));
fprintf('(C) no line of code in %d files sets 0.10785 um/px or 0.020064 s\n', numel(L));

%% (D) cs_config
w = warning('off', 'cs_config:defaultCalibration'); restoreW = onCleanup(@() warning(w));
cfg = cs_config(fullfile(p, 'nowhere'));
assert(cfg.PixSize_um == k.pixSizeUm && cfg.FrameInt_s == k.dt_s && strcmp(cfg.DefaultSource, f), 'cs_config''s defaults should be config/cs_calib.mat''s');
assert(cs_config(fullfile(p, 'analysis')).PixSize_um == 0.2, 'cs_config(analysis folder) should still read its cs_calib.mat');
fprintf('(D) cs_config: defaults from config/cs_calib.mat; a folder''s own file still overrides them\n');

%% (E) Tool 1 falls back to the project's file
img = uint16(100 + 10 * rand(32));
imwrite(img, fullfile(p, 'spt', 'cellA.tif')); imwrite(img, fullfile(p, 'spt', 'cellA.tif'), 'WriteMode', 'append');
assert(~isfinite(spt_tiff_calib(fullfile(p, 'spt', 'cellA.tif')).pixUm), 'the test movie should carry no pixel size of its own');
g = spt_app(p); drawnow; closeG = onCleanup(@() delete(g));
ef = findobj(g, 'Type', 'uinumericeditfield'); ef = ef(arrayfun(@(h) isequal(h.Limits, [1e-4 10]), ef));
assert(~isempty(ef), 'the top bar''s pixel-size field was not found');
assert(abs(ef(1).Value - 0.2) < 1e-12, 'a movie with no calibration should be shown at the project''s 0.2 um/px, got %g', ef(1).Value);
fprintf('(E) Tool 1: a movie with no calibration of its own is shown at its project''s cs_calib.mat value (0.2 um/px)\n');

%% (F) the colour picker is in plain sight
dc = findobj(g, 'Tag', 'trackChan');
cellDd = findobj(g, 'Type', 'uidropdown'); cellDd = cellDd(arrayfun(@(h) any(strcmp(h.Items, 'cellA')), cellDd));
assert(isequal(dc.Parent, cellDd(1).Parent), 'the colour picker should sit beside the Cell dropdown');
assert(dc.Parent.Layout.Row == 1, 'the colour picker should be on the Detect tab''s first row');
fprintf('(F) the colour picker sits beside Cell on the Detect tab''s first row\n');
fprintf('\nSPT-DEFAULT-CALIB SMOKE PASSED.\n');
end
