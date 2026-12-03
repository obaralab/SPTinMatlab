function spt_tiff_pages_quiet_smoke()
%SPT_TIFF_PAGES_QUIET_SMOKE  Reading an ImageJ stack does not bury the console in libtiff chatter,
%and does not leave the caller's warning state switched off.
%
% THE DEFECT. ImageJ writes its metadata in private TIFF tags 50838 and 50839 — the very tags
% spt_tiff_labels reads on purpose — and a ColorMap count libtiff dislikes. libtiff warns about each
% one, on every open AND every setDirectory. Loading one build printed four warnings per page read,
% thousands of lines, with every real message lost in them.
%
% WHAT IS ASSERTED:
%   1. NOTHING IS PRINTED when a stack with those tags is read through the handle.
%   2. THE CALLER'S WARNING STATE COMES BACK. Suppression that leaks is worse than the noise: it
%      silences warnings in code that has nothing to do with this file. The first fix I wrote leaked
%      exactly this way, because nested functions SHARE the parent workspace, so an onCleanup
%      assigned inside readOne is the same variable as one outside it and never fires per call.
%   3. UNRELATED WARNINGS STILL GET THROUGH — the suppression names one identifier, not 'all'.
%   4. THE PIXELS ARE UNCHANGED, which is this file's standing contract: a page read through the
%      handle must equal imread's.
%   5. IT STAYS FAST. The suppression must be set ONCE for the handles' lifetime, not per call:
%      warning() plus an onCleanup allocation per page cost more than the open handle saves, which
%      measured as a collapse from 3.7x faster than imread to 0.9x — slower, defeating the file.
%      Asserted loosely, as a floor, because absolute timings are machine- and cache-dependent.
%
% Synthetic; writes only under tempdir.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path
WID = 'imageio:tiffutils:libtiffWarning';

d = fullfile(tempdir, sprintf('spt_tiffquiet_%d', feature('getpid')));
if isfolder(d), rmdir(d,'s'); end
mkdir(d); cleanup = onCleanup(@() rmdir(d,'s'));
f = fullfile(d, 'ij_stack.tif');

n = 12;
labels = arrayfun(@(k) sprintf('c:1/1 t:%d/%d - stack #1', k, n), 1:n, 'uni', 0);
pages  = arrayfun(@(k) uint8(mod((1:64)' + (1:64) + k, 251)), 1:n, 'uni', 0);
ijwrite(f, labels, pages);

w0 = warning('query', WID);
cleanW = onCleanup(@() warning(w0));
warning('on', WID);                                  % the state a person actually has

%% (1) nothing is printed --------------------------------------------------------------------------
out = evalc(sprintf('[rp,cf] = spt_tiff_pages(''%s''); for k=1:%d, rp(k); end; cf();', f, n));
nw = numel(strfind(out, 'TIFF library warning'));
assert(nw == 0, ...
    ['reading %d pages printed %d libtiff warnings — ImageJ''s own tags (50838/50839) are not an ' ...
     'anomaly in this pipeline, they are what spt_tiff_labels reads'], n, nw);
assert(isempty(strtrim(out)), 'and nothing else should be printed either, got: %s', strtrim(out));

%% (2) the caller's state comes back ------------------------------------------------------------
q = warning('query', WID);
assert(strcmp(q.state, 'on'), ...
    ['the caller had this warning ON and must get it back (it is %s) — a suppression that leaks ' ...
     'silences warnings in code that has nothing to do with TIFFs'], q.state);

%% (3) unrelated warnings still get through ----------------------------------------------------------
out2 = evalc(sprintf(['[rp,cf] = spt_tiff_pages(''%s''); ' ...
    'warning(''spt:quietTest'',''SENTINEL''); rp(1); cf();'], f));
assert(contains(out2, 'SENTINEL'), ...
    'one identifier is suppressed, not ''all'' — an unrelated warning must still reach the console');

%% (4) the pixels are unchanged -----------------------------------------------------------------
[rp, cf] = spt_tiff_pages(f);
for k = [1 n 5 2]
    assert(isequal(rp(k), imread(f, k)), ...
        'page %d read through the handle must equal imread''s — this file''s standing contract', k);
end

%% (5) it stays fast --------------------------------------------------------------------------------
for k = 1:n, rp(k); end                                   % warm
t = tic; for rep = 1:20, for k = 1:n, rp(k); end, end; th = toc(t);
t = tic; for rep = 1:20, for k = 1:n, imread(f, k); end, end; ti = toc(t);
cf();
assert(th < 1.5*ti, ...
    ['the open handle must not be SLOWER than imread (%.3f vs %.3f ms/page) — suppressing per ' ...
     'call instead of once for the handles'' lifetime does exactly that'], ...
    1000*th/(20*n), 1000*ti/(20*n));

qEnd = warning('query', WID);
assert(strcmp(qEnd.state, 'on'), 'and the state is still the caller''s after closeFile');

fprintf('tiff pages: %d-page ImageJ stack read silently, state restored, unrelated warning survives, %.2f ms/page vs imread %.2f\n', ...
    n, 1000*th/(20*n), 1000*ti/(20*n));
fprintf('\nTIFF-PAGES-QUIET SMOKE PASSED.\n');
end

% =================================================================================================
function ijwrite(path, labels, pages)
% A TIFF carrying ImageJ slice labels. imwrite cannot write unknown tags, so the file is assembled
% byte by byte and handed to imfinfo like any other — a test that fed the reader a buffer it had also
% built would prove nothing about reading a FILE.
%
% pages : optional 1xN cell of uint8 images, one per label. Omitted, each page is a single pixel,
%         which is all the label reader needs; supplied, the pages carry real content so the pixel
%         correlation has something to measure and can be set AGAINST the labels.
n = numel(labels);
if nargin < 3 || isempty(pages)
    pages = arrayfun(@(k) uint8(mod(k*40,250)), 1:n, 'uni', 0);
end
assert(numel(pages) == n, 'one page per label');

hdr = uint8([uint8('IJIJ'), uint8('labl'), be32(n)]);
cnt = numel(hdr); body = uint8([]);
for k = 1:n
    b = utf16be(labels{k}); body = [body, b]; cnt(end+1) = numel(b); %#ok<AGROW>
end
ijm = [hdr, body];

out = uint8([uint8('II'), lo16(42), lo32(8)]);
pxOff = zeros(1,n); H = zeros(1,n); W = zeros(1,n);
for k = 1:n
    im = uint8(pages{k}); [H(k), W(k)] = size(im);
    pxOff(k) = numel(out);
    out = [out, reshape(im', 1, [])];                 % TIFF rows are contiguous %#ok<AGROW>
    if mod(numel(out),2), out = [out, uint8(0)]; end  %#ok<AGROW>
end
ijmOff = numel(out); out = [out, ijm];
if mod(numel(out),2), out = [out, uint8(0)]; end
cntOff = numel(out);
for i = 1:numel(cnt), out = [out, lo32(cnt(i))]; end  %#ok<AGROW>

ifdOff = zeros(1,n);
for k = 1:n
    ifdOff(k) = numel(out);
    E = [256 3 1 W(k); 257 3 1 H(k); 258 3 1 8; 259 3 1 1; 262 3 1 1; 273 4 1 pxOff(k); ...
         277 3 1 1; 278 3 1 H(k); 279 4 1 H(k)*W(k)];
    if k == 1
        E = sortrows([E; 50838 4 numel(cnt) cntOff; 50839 1 numel(ijm) ijmOff], 1);
    end
    e = uint8([]);
    for r = 1:size(E,1)
        e = [e, lo16(E(r,1)), lo16(E(r,2)), lo32(E(r,3)), lo32(E(r,4))]; %#ok<AGROW>
    end
    out = [out, lo16(size(E,1)), e, lo32(0)];         %#ok<AGROW>
end
for k = 1:n
    nxt = 0; if k < n, nxt = ifdOff(k+1); end
    nE = 9; if k == 1, nE = 11; end
    q = ifdOff(k) + 2 + 12*nE;                        % 0-based offset of the next-IFD pointer
    out(q+1 : q+4) = lo32(nxt);
end
out(5:8) = lo32(ifdOff(1));
fid = fopen(path,'w'); assert(fid > 0, 'cannot write %s', path);
fwrite(fid, out, 'uint8'); fclose(fid);
end

function b = lo16(v), b = uint8([mod(v,256), floor(v/256)]); end
function b = lo32(v)
v = double(v);
b = uint8([mod(v,256), mod(floor(v/256),256), mod(floor(v/65536),256), mod(floor(v/16777216),256)]);
end
function b = be32(v)
v = double(v);
b = uint8([floor(v/16777216), mod(floor(v/65536),256), mod(floor(v/256),256), mod(v,256)]);
end
function b = utf16be(s)
u = double(s); b = uint8(zeros(1, 2*numel(u)));
b(1:2:end) = floor(u/256); b(2:2:end) = mod(u,256);
end
