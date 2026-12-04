function spt_calib_range_smoke()
%SPT_CALIB_RANGE_SMOKE  A TIFF's resolution tag is believed only when it is a plausible pixel size.
%
% A movie nobody calibrated still carries a resolution tag: imwrite and many exporters write 72 dpi,
% which is 25400/72 = 352.8 µm per pixel. The build ranks a cell's own movie above the project's
% calibration, so that number used to be stamped on the cell and silently rescaled every distance,
% area and diffusion coefficient. read_calibration now applies the 0.005-5 µm gate spt_tiff_calib
% and Tool 1's settings already use.
%
% WHAT IS ASSERTED:
%   1. read_calibration: a 72-dpi TIFF gives no pixel size (NaN, 'missing') but keeps its width; a
%      TIFF tagged in pixels per inch and an ImageJ one (pixels per µm, unit None) read correctly.
%   2. THE BUILD (TrackImporter_direct, movies in <project>/spt/ beside tracks/): the 72-dpi cell
%      takes the project's pixel size and says so in .src; the properly tagged cell keeps its own,
%      and its FOV is derived from it.
% Synthetic; reads no dataset. A few seconds.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();
proj = fullfile(tempdir, sprintf('spt_calrange_%d', feature('getpid')));
if isfolder(proj), rmdir(proj, 's'); end
mkdir(fullfile(proj, 'spt')); mkdir(fullfile(proj, 'tracks'));
cleanup = onCleanup(@() rmdir(proj, 's'));
I = uint16(100 + 10 * rand(48, 64));

%% (1) read_calibration on three tags ----------------------------------------------------------------
f72 = fullfile(proj, 'spt', 'cell72.tif');  imwrite(I, f72);                               % 72 dpi, inches
fIn = fullfile(proj, 'spt', 'cellIn.tif');  imwrite(I, fIn, 'Resolution', 25400 / 0.16);   % 0.16 µm, inches
fIJ = fullfile(proj, 'spt', 'cellIJ.tif');  writeImageJ(fIJ, I, 0.13);                     % 0.13 µm, ImageJ
c72 = read_calibration('Image', f72);
assert(isnan(c72.pixSizeUm) && strcmp(c72.pixSize_src, 'missing') && isnan(c72.fovUm), ...
    'a 72-dpi tag must not be read as a pixel size, got %g µm', c72.pixSizeUm);
assert(c72.nPix == 64, 'the width is still known without a pixel size');
cIn = read_calibration('Image', fIn);
assert(abs(cIn.pixSizeUm - 0.16) < 1e-6 && strcmp(cIn.pixSize_src, 'metadata'), 'pixels per inch: 0.16, got %g', cIn.pixSizeUm);
cIJ = read_calibration('Image', fIJ);
assert(abs(cIJ.pixSizeUm - 0.13) < 1e-6, 'ImageJ pixels per µm: 0.13, got %g', cIJ.pixSizeUm);
fprintf('(1) read_calibration: 72 dpi -> NaN (width %d kept); per inch %.3g; ImageJ %.3g\n', c72.nPix, cIn.pixSizeUm, cIJ.pixSizeUm);

%% (2) the build -------------------------------------------------------------------------------------
writeXml(fullfile(proj, 'tracks', 'cell72_tracks.xml'));
writeXml(fullfile(proj, 'tracks', 'cellIn_tracks.xml'));
Tr = TrackImporter_direct(fullfile(proj, 'tracks'), 'AttachCSV', false, 'Save', false, 'Verbose', false, ...
    'Calib', struct('pixSizeUm', 0.1, 'fovUm', 6.3, 'binNm', 30));
names = string({Tr.file});
c = Tr(contains(names, 'cell72')).calib;
assert(abs(c.pixSizeUm - 0.1) < 1e-12, ['the 72-dpi cell should take the project''s 0.1 µm, got %g ' ...
    '(352.8 is the 72-dpi tag read as a pixel size)'], c.pixSizeUm);
assert(~strcmp(c.src.pixSizeUm, 'image'), 'and must not say it came from the image (src %s)', c.src.pixSizeUm);
b = Tr(contains(names, 'cellIn')).calib;
assert(abs(b.pixSizeUm - 0.16) < 1e-6 && strcmp(b.src.pixSizeUm, 'image'), 'a tagged cell keeps its own 0.16 µm, got %g (%s)', ...
    b.pixSizeUm, b.src.pixSizeUm);
assert(abs(b.fovUm - 63 * 0.16) < 1e-6, 'its FOV is derived from its width and pixel size, got %g', b.fovUm);
fprintf('(2) build: 72-dpi cell %.3g µm (%s); tagged cell %.3g µm (%s), FOV %.4g µm\n', ...
    c.pixSizeUm, c.src.pixSizeUm, b.pixSizeUm, b.src.pixSizeUm, b.fovUm);
fprintf('\nCALIB-RANGE SMOKE PASSED.\n');
end

% ================================================================================================
function writeImageJ(f, I, pxUm)
% ImageJ's form: XResolution in pixels per micron, ResolutionUnit None, unit=micron in the text.
t = Tiff(f, 'w'); c = onCleanup(@() t.close());
t.setTag(struct('ImageLength', size(I, 1), 'ImageWidth', size(I, 2), 'BitsPerSample', 16, ...
    'SamplesPerPixel', 1, 'SampleFormat', Tiff.SampleFormat.UInt, 'Photometric', Tiff.Photometric.MinIsBlack, ...
    'PlanarConfiguration', Tiff.PlanarConfiguration.Chunky, 'Compression', Tiff.Compression.None, ...
    'XResolution', 1 / pxUm, 'YResolution', 1 / pxUm, 'ResolutionUnit', Tiff.ResolutionUnit.None, ...
    'ImageDescription', sprintf('ImageJ=1.54f\nunit=micron\n')));
t.write(I);
end

function writeXml(f)
x = fopen(f, 'w');
fprintf(x, '<?xml version="1.0" encoding="UTF-8"?>\n<Tracks nTracks="1" frameInterval="0.02" spaceUnit="um" timeUnit="s">\n');
fprintf(x, '  <Track TRACK_ID="1" N_SPOTS="12">\n');
for j = 0:11
    fprintf(x, '    <Spot SPOT_ID="%d" FRAME="%d" T="%.6f" X="%.6f" Y="%.6f" Z="0.0"/>\n', j + 1, j, j * 0.02, 2 + 0.03 * j, 2 + 0.02 * j);
end
fprintf(x, '  </Track>\n</Tracks>\n'); fclose(x);
end
