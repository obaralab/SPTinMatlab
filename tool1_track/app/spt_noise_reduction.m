function info = spt_noise_reduction(moviePath, spots, opts)
%SPT_NOISE_REDUCTION  Write a noise-reduced copy of an SPT movie, FOR DISPLAY: each frame kept only at its spots.
%
% IN PLAIN WORDS
%   Runs spt_nr_frame on every page of a movie and saves the result, so a movie can be shown with
%   the haze, the uneven background and the camera noise between molecules removed. Each frame keeps
%   its pixels only round the spots the tracking run detected IN THAT FRAME, with their measured
%   brightness and shape; everything else is 0. First the camera offset (the 0.5th percentile of the
%   first pages) is subtracted. It writes, next to the spots file:
%     <movie>_nr.tif            the noise-reduced movie, same size and page order (32-bit float)
%     <movie>_nr_settings.txt   every setting, the offset and the display white level
%     <movie>_nr_preview.mp4    with opts.preview: the movie on ONE brightness scale for all frames
%   The method is RingTirfProcessing/07_visualization/spt_noise_reduction.py (see its
%   SPT_NOISE_REDUCTION.md). Measure on the ORIGINAL movie, never on this one.
%
% HOW TO CALL IT
%   info = spt_noise_reduction(moviePath, spotsCsv)
%   info = spt_noise_reduction(moviePath, spots, opts)
%   spots : the run's <cell>_spots.csv (or that table already read), or a struct with .frame (0-based),
%           .x and .y (1-based pixels)
%
% EXAMPLE
%   info = spt_noise_reduction('MyExperiment/spt/cell1_spt.tif', ...
%                              'MyExperiment/tracks/cell1_spt_spots.csv', struct('preview', true));
%   info.outTif                                   % the noise-reduced movie
%
% -------------------------------------------------------------------------------------------------
% DETAILS
% -------------------------------------------------------------------------------------------------
% opts (all optional):
%   .pxUm         microns per pixel (default: the movie's own calibration)
%   .outDir       where to write (default: the spots file's folder, else the movie's)
%   .first .last  page range, 1-based (default: all pages)
%   .minQuality   with a spots table: keep detections of at least this QUALITY (default: all)
%   .hold         (0) detections from this many frames before and after also open the window, so a
%                 molecule that dips below the threshold for one frame does not vanish for that frame
%   .frameStride .frameOffset   for a two-colour stack read every second page: page = frame x stride
%                 + offset + 1 (default 1 and 0)
%   .bgUm .smoothUm .windowUm   passed to spt_nr_frame (1.0, 0.05, 0.15 um)
%   .preview      (false) also write the MP4;  .previewScale (2) pixel replication;  .fps (25)
%   .color        ([0.15 0.62 1], the JFX650 blue of the Python script) preview colour, RGB 0-1
%   .progressFcn  @(i, n) called as pages are written
% Blank pages (a constant frame, e.g. an organelle slot left in an SPT stack) are written as zeros.
% The display white level is the 99.9th percentile of the spot pixels over up to 30 frames: one
% scale for the whole movie, so a dim molecule looks dim and a bleaching one visibly fades.
if nargin < 3 || ~isstruct(opts), opts = struct(); end
moviePath = char(moviePath);
pinfo = imfinfo(moviePath); nP = numel(pinfo); H = pinfo(1).Height; W = pinfo(1).Width;
pxUm = getf_(opts, 'pxUm', NaN);
if ~(isfinite(pxUm) && pxUm > 0)
    c = spt_tiff_calib(moviePath); pxUm = getf_(c, 'pixUm', NaN);
end
assert(isfinite(pxUm) && pxUm > 0, 'spt_noise_reduction:px', 'no pixel size: pass opts.pxUm');
p1 = max(1, getf_(opts, 'first', 1)); p2 = min(nP, getf_(opts, 'last', nP)); pages = p1:p2;
stride = getf_(opts, 'frameStride', 1); off0 = getf_(opts, 'frameOffset', 0); holdN = getf_(opts, 'hold', 0);

% ---- the detections, as 1-based pages and pixels
outDir = getf_(opts, 'outDir', '');
if ischar(spots) || isstring(spots)
    if isempty(outDir), outDir = fileparts(char(spots)); end
    spots = readtable(char(spots), 'VariableNamingRule', 'preserve');
end
if istable(spots)
    q = true(height(spots), 1);
    if isfield(opts, 'minQuality') && ismember('QUALITY', spots.Properties.VariableNames)
        q = spots.QUALITY >= opts.minQuality;
    end
    fr = spots.FRAME(q); x = spots.X_um(q) / pxUm + 1; y = spots.Y_um(q) / pxUm + 1;
else
    fr = spots.frame(:); x = spots.x(:); y = spots.y(:);
end
pg = fr * stride + off0 + 1;
ok = isfinite(pg) & isfinite(x) & isfinite(y); pg = pg(ok); x = x(ok); y = y(ok);
[pg, o] = sort(pg); x = x(o); y = y(o);
if isempty(outDir), outDir = fileparts(moviePath); end
if ~isfolder(outDir), mkdir(outDir); end
[~, stem] = fileparts(moviePath);

% ---- the camera offset, and which pages are blank
early = pages(1:4:min(40, numel(pages)));
v = [];
for p = early, I = imread(moviePath, p, 'Info', pinfo); v = [v; double(I(:))]; end %#ok<AGROW>
offset = prctile(v, 0.5);
nrOpts = struct('bgUm', getf_(opts, 'bgUm', 1.0), 'smoothUm', getf_(opts, 'smoothUm', 0.05), ...
                'windowUm', getf_(opts, 'windowUm', 0.15));
    function xyP = detsAt(p)                     % the detections of page p (and +-hold frames)
        a = find(pg >= p - holdN * stride, 1, 'first'); b = find(pg <= p + holdN * stride, 1, 'last');
        if isempty(a) || isempty(b) || b < a, xyP = zeros(0, 2); return; end
        xyP = [x(a:b) y(a:b)];
    end

% ---- the noise-reduced stack
outTif = fullfile(outDir, [stem '_nr.tif']);
t = Tiff(outTif, 'w8');                          % BigTIFF: a long movie in float32 passes 4 GB
tc = onCleanup(@() close(t));
tag = struct('ImageLength', H, 'ImageWidth', W, 'Photometric', Tiff.Photometric.MinIsBlack, ...
    'BitsPerSample', 32, 'SamplesPerPixel', 1, 'SampleFormat', Tiff.SampleFormat.IEEEFP, ...
    'PlanarConfiguration', Tiff.PlanarConfiguration.Chunky, 'Compression', Tiff.Compression.None, ...
    'XResolution', 1 / pxUm, 'YResolution', 1 / pxUm, 'ResolutionUnit', Tiff.ResolutionUnit.None);
sampleAt = pages(unique(round(linspace(1, numel(pages), min(30, numel(pages))))));
samp = []; nBlank = 0; prog = getf_(opts, 'progressFcn', []);
for i = 1:numel(pages)
    p = pages(i);
    I = double(imread(moviePath, p, 'Info', pinfo));
    if max(I(:)) == min(I(:))
        img = zeros(H, W, 'single'); nBlank = nBlank + 1;
    else
        img = single(spt_nr_frame(I - offset, detsAt(p), pxUm, nrOpts));
        if ismember(p, sampleAt), samp = [samp; double(img(img > 0))]; end %#ok<AGROW>
    end
    if i > 1, writeDirectory(t); end
    setTag(t, tag); write(t, img);
    if ~isempty(prog) && (mod(i, 50) == 0 || i == numel(pages)), prog(i, numel(pages)); end
end
clear tc
white = 1; if ~isempty(samp), white = prctile(samp, 99.9); end

% ---- the preview
previewFile = '';
if getf_(opts, 'preview', false)
    previewFile = fullfile(outDir, [stem '_nr_preview.mp4']);
    col = reshape(getf_(opts, 'color', [0.15 0.62 1]), 1, 1, 3); sc = getf_(opts, 'previewScale', 2);
    vw = VideoWriter(previewFile, 'MPEG-4'); vw.FrameRate = getf_(opts, 'fps', 25); open(vw);
    vc = onCleanup(@() close(vw));
    szV = [];
    for i = 1:numel(pages)
        img = double(imread(outTif, i));
        if ~any(img(:)), continue; end                          % SPT frames only
        big = repelem(min(max(img / white, 0), 1), sc, sc);     % camera pixels, never interpolated
        [fr, szV] = spt_video_fit(uint8(255 * big .* col), szV, 0);   % black border to a multiple of 16
        writeVideo(vw, fr);
    end
    clear vc
end

% ---- the settings, so the file says how it was made
settingsFile = fullfile(outDir, [stem '_nr_settings.txt']);
fid = fopen(settingsFile, 'w'); fc = onCleanup(@() fclose(fid));
fprintf(fid, ['# noise-reduced for DISPLAY (spt_noise_reduction): each frame kept only round its ' ...
              'detections. Do not measure on it.\n']);
fprintf(fid, 'input          = %s\n', moviePath);
fprintf(fid, 'pages          = %d-%d\n', p1, p2);
fprintf(fid, 'pixel_um       = %.6g\n', pxUm);
fprintf(fid, 'detections     = %d (from the tracking run; hold %d frame(s))\n', numel(pg), holdN);
fprintf(fid, 'offset         = %.6g (0.5th percentile of the first pages)\n', offset);
fprintf(fid, 'bg_um          = %.6g\nsmooth_um      = %.6g\nwindow_um      = %.6g\n', nrOpts.bgUm, nrOpts.smoothUm, nrOpts.windowUm);
fprintf(fid, 'blank_pages    = %d\n', nBlank);
fprintf(fid, 'display_white  = %.6g (99.9th percentile of the spot pixels; black = 0)\n', white);
clear fc
info = struct('outTif', outTif, 'settingsFile', settingsFile, 'previewFile', previewFile, ...
    'offset', offset, 'white', white, 'nDetections', numel(pg), 'nPages', numel(pages), 'blankPages', nBlank);
end

function v = getf_(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
