function [readPage, closeFile] = spt_tiff_pages(path)
%SPT_TIFF_PAGES  Read pages of a multi-page TIFF through ONE open file handle.
%
% IN PLAIN WORDS
%   Reads the pages of a big TIFF movie quickly: it opens the file once and gives back a function that
%   reads page k, instead of reopening the file for every page.
%
% HOW TO CALL IT
%   [readPage, closeFile] = spt_tiff_pages(file)
%
% EXAMPLE
%   [readPage, closeFile] = spt_tiff_pages('cell1_spt1.tif');
%   img = readPage(10);    % page 10
%   closeFile();
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   [readPage, closeFile] = spt_tiff_pages(path)
%   im = readPage(k);       % page k, 1-based, in any order
%   closeFile();            % when done (an onCleanup in the caller is the safe way)
%
% imread(path, k) opens the file, walks its directory chain to page k, reads, and closes — for every
% page. On a 2,000-page stack that is 1.06 ms a frame against 0.28 ms through a handle that is
% already open and already positioned: 3.7x, and reading the movie is about a third of the time it
% takes to process a cell.
%
% IT SILENCES libtiff's "unknown field" CHATTER, narrowly. ImageJ writes its metadata in private
% tags 50838 and 50839 - which this toolkit reads ON PURPOSE (spt_tiff_labels) - and ships a
% ColorMap count libtiff dislikes. libtiff warns about each, per page, per open. Left on, loading one
% build printed the same four warnings for every page read and buried anything real; the identifier
% is imageio:tiffutils:libtiffWarning for all of them.
%
% THE LIFETIME IS THE HANDLES', and MATLAB gives us that for free: readPage and closeFile are NESTED
% function handles, so this workspace stays alive exactly as long as the caller holds them. An
% onCleanup living here is therefore released when the caller drops the handles, which is precisely
% when the suppression should end. closeFile() releases it sooner.
%
% DO NOT make this per-call instead. Two things go wrong, both measured:
%   - nested functions SHARE this workspace, so a `wc = onCleanup(...)` inside readOne assigns the
%     SAME variable as one out here. The restore then never fires per call, and the warning state
%     leaks out 'off' after the reads are done.
%   - warning() plus an onCleanup allocation per page costs more than the open handle saves: the
%     3.7x above collapsed to 0.9x, i.e. slower than imread, which is the whole point of this file.
%
% IT CHECKS ITSELF. Page 1 is read both ways on open, and if the two differ in class, size or any
% value, this returns imread-backed handles instead. A TIFF the Tiff class reads differently — an
% unusual photometric interpretation, a compression it handles another way — then costs the old
% speed rather than producing different pixels, and detection cannot change because of how the file
% was opened. Any error opening or reading falls back the same way.

WID = 'imageio:tiffutils:libtiffWarning';
wState = warning('off', WID);
wQuiet = onCleanup(@() warning(wState));   % released with this workspace — see above
readPage  = @(k) imread(path, k);       % the fallback, and what the checks below must reproduce
closeFile = @() [];
T = [];
try
    ref = imread(path, 1);
    T = Tiff(path, 'r');
    T.setDirectory(1);
    if ~isequal(class(T.read()), class(ref)) || ~isequal(size(T.read()), size(ref)) || ~isequal(T.read(), ref)
        T.close(); return;              % reads differently — keep imread
    end
catch
    if ~isempty(T), try, T.close(); catch, end, end
    return;
end
readPage  = @readOne;
closeFile = @closeOne;

    function im = readOne(k)
        try
            T.setDirectory(k);
            im = T.read();
        catch
            im = imread(path, k);        % a page this cannot reach still gets read
        end
    end

    function closeOne()
        try, T.close(); catch, end
        T = [];
        clear wQuiet        % hand the caller's warning state back now rather than at GC time
    end
end
