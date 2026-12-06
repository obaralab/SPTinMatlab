function ctl = spt_track_movie(parent)
%SPT_TRACK_MOVIE  Embeddable player: animate tracks over the SPT frames with ER/mito overlays.
%
%   ctl = spt_track_movie(parent)   builds the player UI into container `parent`
%   ctl.load(R, sel)                point it at tracks (sel = TRACK_IDs to draw); R = [] clears
%   ctl.stop()                      stop + delete the playback timer (call this on app close)
%   ctl.setFrameFcn(@(frame) ...)   called with the 1-based movie frame on every redraw, so another
%                                   panel can follow playback. [] removes it. Keep it CHEAP — it runs
%                                   on every timer tick; set properties, do not rebuild graphics.
%
%   ctl.setView('raw' | 'nr')       raw frames, or spots only (noise-reduced: spt_nr_frame)
%   ctl.setLevels([black white])    the display range; ctl.levels() reads it; ctl.autoLevels() resets it
%   ctl.saveNR(outDir)              write the noise-reduced stack (spt_noise_reduction) without a dialog
%
% R needs: sptPath, base, x/y (1-based px), frame (0-based), trackId; optional erPath/mitoPath,
% pxUm (else read from the movie) and outDir (where Save noise-reduced writes; else the movie's folder).
% Optional segEvery: how many SPT frames share one ER/mito page (spt_frames_per_mask_page); frame t
% then shows mask page ceil(t/segEvery). Absent = 1, one page per frame, as before.
% Optional partner: the cell's OTHER colour, already placed in this movie (spt_pair_partner /
% spt_pair_overlay): .x .y (1-based px of this movie), .frame (THIS colour's 0-based frame at the same
% timepoint, NaN where it has none), .trackId, .key (its name, for the checkbox) and .text (what was
% done to place it, for the tooltip). Drawn as open circles with short trails, under its own toggle.
% x/y/frame should hold EVERY detection of the cell, not only the played tracks: the noise-reduced
% view keeps each frame only round that frame's detections. A caller whose R holds only the played
% tracks (Tools 3 and 4 do: they work from a build) can add R.detFcn, a function returning every
% detection as an n-by-3 [frame(0-based) x(1-based px) y(1-based px)]. It is called once, the first
% time the noise-reduced view or Save noise-reduced needs it; if it fails, R's own spots are used.
%
% CONTRAST. Auto sets black and white from the pixels you are looking at (the zoomed region when
% zoom is on) over a few frames of the played tracks: black at the median (the typical background,
% so half the camera noise goes black and the spots stand out), white at the 99.9th percentile. Type your own values to override; they are kept until Auto or a new track. In the
% noise-reduced view black is 0 and white the 99.9th percentile of the spot pixels over the whole
% movie, one scale for every frame, so a dim molecule looks dim and a bleaching one fades.
% Controls: play/pause, a frame scrubber, a "trails" toggle, ER + mito overlay toggles (enabled
% only when that segmentation exists for the cell), and "Save video…" (MPEG-4, AVI fallback). The
% playback timer is owned here and torn down via ctl.stop().

% ---- state (persists across the nested callbacks) ----
R = []; sel = []; S = struct('x',{},'y',{},'f',{}); K = 0;
loadGen = 0;   % a load that is superseded mid-flight aborts rather than half-applying — see load_
f0 = 1; f1 = 1; cur = 1; nfr = 1; lo = 0; hi = 1; cols = lines(8);   % nfr = true movie length (promoted from load_ so draw()/seek() can see it)
TBm = spt_time_base('default');   % which pages are this colour's frames (R.frameStride / R.frameOffset)
haveEr = false; haveMi = false; erFg = 1; miFg = 1; erNfr = 0; miNfr = 0;
erCol = [0.15 0.9 0.35]; erA = 0.28; miCol = [1 0.25 0.75]; miA = 0.42;
PT = struct('x',[],'y',[],'f',[],'id',[]); havePt = false; ptCol = [0.10 0.85 1.00]; PT_TRAIL = 10;   % the other colour
hPt = gobjects(0); hPtTrail = gobjects(0);
tmr = []; playing = false; inDraw = false; frameFcn = [];   % inDraw: see draw() — its own drawnow can re-enter it
hImg = []; hTrail = gobjects(0); hHead = gobjects(0); hCS = gobjects(0);
zoomBox = []; imgH = 1; imgW = 1;   % zoomBox = [xlo xhi ylo yhi] px framing the CS + played tracks
viewNR = false; levelsAuto = true; offs = 0; nrWhite = 1; pxUmP = 0.1;   % view + contrast state
detPg = zeros(0,1); detX = zeros(0,1); detY = zeros(0,1);                % every detection, sorted by page
detsPending = false;                                                     % R.detFcn not called yet (see ensureDets)
infoP = [];                                                              % the movie's page index (fast page reads)

% ---- UI ----
g  = uigridlayout(parent, [3 1], 'RowHeight', {'1x', 34, 30}, 'Padding', [0 0 0 0], 'RowSpacing', 4);
ax = uiaxes(g); ax.Toolbar.Visible = 'on'; title(ax, 'run or pick a cell, then Play random tracks');   % toolbar on → pan/zoom/home for manual zoom-out
spt_axes_policy(ax);   % timer-driven redraw + hover data tip = a listener holding a deleted handle
cr = uigridlayout(g, [1 11], 'ColumnWidth', {84, '1x', 86, 48, 52, 40, 46, 40, 60, 92, 'fit'}, 'Padding', [0 0 0 0], 'ColumnSpacing', 6);
btnP  = uibutton(cr, 'Text', '▶ Play', 'ButtonPushedFcn', @(s,e) toggle());
sld   = uislider(cr, 'Limits', [1 2], 'Value', 1, 'MajorTicks', [], 'ValueChangedFcn', @(s,e) seek(round(s.Value)));
lblF  = uilabel(cr, 'Text', '', 'HorizontalAlignment', 'center');
chkT  = uicheckbox(cr, 'Text', 'trails', 'Value', true, 'ValueChangedFcn', @(s,e) draw());
chkZ  = uicheckbox(cr, 'Text', 'zoom', 'Value', true, 'ValueChangedFcn', @(s,e) onZoomToggled(), 'FontColor', [0.20 0.40 0.72], ...
                   'Tooltip', 'Zoom to the contact site + played tracks. Uncheck for the full frame; the axes toolbar (top-right on hover) pans/zooms further.');
chkER = uicheckbox(cr, 'Text', 'ER',   'Value', false, 'Enable', 'off', 'ValueChangedFcn', @(s,e) draw(), 'FontColor', [0.10 0.55 0.20]);
chkMi = uicheckbox(cr, 'Text', 'mito', 'Value', false, 'Enable', 'off', 'ValueChangedFcn', @(s,e) draw(), 'FontColor', [0.80 0.15 0.55]);
chkCS = uicheckbox(cr, 'Text', 'CS',   'Value', false, 'Enable', 'off', 'ValueChangedFcn', @(s,e) draw(), 'FontColor', [0.80 0.62 0.05]);
chkPt = uicheckbox(cr, 'Text', 'other', 'Value', true, 'Enable', 'off', 'ValueChangedFcn', @(s,e) draw(), 'FontColor', [0.05 0.55 0.70], ...
                   'Tooltip', 'The cell''s other colour, at the same timepoint and in this movie''s coordinates. Off: this cell has one colour.');
btnS  = uibutton(cr, 'Text', 'Save video…', 'Enable', 'off', 'ButtonPushedFcn', @(s,e) saveVid());
uilabel(cr, 'Text', '');   % spacer
cr2 = uigridlayout(g, [1 9], 'ColumnWidth', {'fit', 200, 'fit', 84, 'fit', 84, 56, '1x', 'fit'}, ...
                   'Padding', [0 0 0 0], 'ColumnSpacing', 6);
uilabel(cr2, 'Text', 'view');
ddView = uidropdown(cr2, 'Items', {'raw frames', 'spots only (noise-reduced)'}, 'ItemsData', {'raw', 'nr'}, ...
    'Value', 'raw', 'ValueChangedFcn', @(s,e) setView(s.Value), ...
    'Tooltip', ['Spots only: each frame kept only round the spots detected in it, haze and camera ' ...
                'noise removed (the 07_visualization method). For LOOKING; measure on raw frames.']);
uilabel(cr2, 'Text', 'black');
efLo = uieditfield(cr2, 'numeric', 'Value', 0, 'ValueChangedFcn', @(s,e) onLevelsTyped(), ...
    'Tooltip', 'Pixel value shown as black. Type a value, or press Auto.');
uilabel(cr2, 'Text', 'white');
efHi = uieditfield(cr2, 'numeric', 'Value', 1, 'ValueChangedFcn', @(s,e) onLevelsTyped(), ...
    'Tooltip', 'Pixel value shown as white. Lower it to make dim spots brighter.');
btnAuto = uibutton(cr2, 'Text', 'Auto', 'ButtonPushedFcn', @(s,e) onAuto(), ...
    'Tooltip', 'Set black and white from the pixels in view (the zoomed region when zoom is on).');
uilabel(cr2, 'Text', '');   % spacer
btnNR = uibutton(cr2, 'Text', 'Save noise-reduced…', 'Enable', 'off', 'ButtonPushedFcn', @(s,e) saveNR(), ...
    'Tooltip', ['Write <movie>_nr.tif (every frame, spots only), its settings and an MP4 preview on one ' ...
                'brightness scale, next to the tracks. For figures and talks; never measure on it.']);

ctl = struct('load', @load_, 'stop', @stopAll, 'axes', ax, 'saveVideo', @saveVid, ...
             'setFrameFcn', @setFrameFcn, 'setView', @setView, 'setLevels', @setLevels, ...
             'levels', @getLevels, 'autoLevels', @onAuto, 'saveNR', @saveNR);

    function load_(Rin, selIn)
        % RE-ENTRANCY. Setting uicontrol properties on a uifigure (the chkER/chkMi/btnS Enable writes
        % below) can flush the graphics queue, which lets a queued click run drawSelected -> load_
        % again INSIDE this one. The inner call then sets the shared R — to [] when that cell has no
        % matched movie — and this one resumes with R gone, reaching composite() at the imshow line
        % with a double. That is the reported
        %   "Dot indexing is not supported for variables of this type" at imread(R.sptPath, fr).
        % A generation counter makes the SUPERSEDED load abort: the newest click is the one the user
        % meant, and a half-applied older one would leave the title, limits and overlays describing a
        % different track from the image.
        loadGen = loadGen + 1; myGen = loadGen;
        % playing=false BEFORE anything that can bail: every early return below leaves the timer
        % stopped but the flag set, and a queued tick reads the flag.
        stopT(); playing = false;
        R = Rin; infoP = [];
        if isempty(R) || ~isstruct(R) || ~isfield(R,'sptPath') || ~isfile(R.sptPath), clearView(); return; end
        sel = selIn(:).'; K = numel(sel);
        tid = R.trackId; S = struct('x',{},'y',{},'f',{}); f0 = inf; f1 = -inf;
        for j = 1:K
            r = find(tid == sel(j)); [~, o] = sort(R.frame(r)); r = r(o);
            S(j).x = R.x(r); S(j).y = R.y(r); S(j).f = R.frame(r) + 1;   % 0-based frame -> 1-based
            if ~isempty(r), f0 = min(f0, S(j).f(1)); f1 = max(f1, S(j).f(end)); end
        end
        if ~isfinite(f0), clearView(); return; end
        % The frames are this colour's: for one colour of an interleaved stack (R.frameStride,
        % R.frameOffset) frame f is page offset + 1 + (f-1) x stride, and the movie holds fewer frames
        % than pages. Reading page f drew the other colour behind every track.
        TBm = spt_time_base('from', R);
        info = imfinfo(R.sptPath);
        nfr = max(1, numel((TBm.frameOffset + 1) : TBm.frameStride : numel(info)));
        f0 = max(1, f0); f1 = min(nfr, f1);
        imgH = info(1).Height; imgW = info(1).Width;
        prepareNR(info);                    % every detection by page, the pixel size, the camera offset
        computeZoomBox();                   % before the levels: Auto looks at what is in view
        levelsAuto = true; autoLevels();
        cols = lines(max(K, 1));
        haveEr = isfield(R,'erPath')   && ~isempty(R.erPath)   && isfile(R.erPath);
        haveMi = isfield(R,'mitoPath') && ~isempty(R.mitoPath) && isfile(R.mitoPath);
        erNfr = 0; miNfr = 0;
        if haveEr, ei = imfinfo(R.erPath);   erNfr = numel(ei); erFg = segFg_(R.erPath);   end
        if haveMi, mi = imfinfo(R.mitoPath); miNfr = numel(mi); miFg = segFg_(R.mitoPath); end
        chkER.Enable = onoff_(haveEr); if ~haveEr, chkER.Value = false; end
        chkMi.Enable = onoff_(haveMi); if ~haveMi, chkMi.Value = false; end
        btnS.Enable = 'on'; btnNR.Enable = 'on';
        % Everything above can flush; re-check before the first read of R and before touching the
        % axes, which is where the crash landed.
        if myGen ~= loadGen || isempty(R) || ~isstruct(R), return; end
        sld.Limits = [1 max(nfr, 2)]; sld.Value = f0; cur = f0;   % scrub the WHOLE movie; start at the tracks' first frame
        cla(ax);
        hImg = imshow(composite(cur), 'Parent', ax); hold(ax, 'on');
        hTrail = gobjects(1, K); hHead = gobjects(1, K);
        for j = 1:K
            hTrail(j) = plot(ax, nan, nan, '-', 'Color', cols(j,:), 'LineWidth', 1.3);
            hHead(j)  = plot(ax, nan, nan, 'o', 'MarkerFaceColor', cols(j,:), 'MarkerEdgeColor', 'k', 'MarkerSize', 5);
        end
        % static contact-site outline (px), toggled by the CS checkbox — like the ER/mito overlays
        hCS = gobjects(0);
        haveCS = isfield(R,'csPolyPx') && ~isempty(R.csPolyPx) && size(R.csPolyPx,1) >= 3;
        if haveCS
            hCS = plot(ax, R.csPolyPx(:,1), R.csPolyPx(:,2), '-', 'Color', [1 0.9 0.15], 'LineWidth', 1.6, 'Visible', onoff_(chkCS.Value));
        end
        setPartner();                           % the other colour, if R carries it
        if myGen ~= loadGen, return; end        % a newer load already owns the player
        chkCS.Enable = onoff_(haveCS); if ~haveCS, chkCS.Value = false; end
        hold(ax, 'off');
        % WHICH track, when the caller knows. A player showing one track under a cell's name does
        % not say which of the cell's hundreds it is, and that is the thing being looked at.
        lbl = char(R.base);
        if isfield(R,'trackLabel') && ~isempty(R.trackLabel)
            title(ax, sprintf('%s · %s — span %d–%d of %d frames', char(R.trackLabel), lbl, f0, f1, nfr), 'Interpreter', 'none');
        else
            % 'none': a two-colour cell is named cellA__ch2, and TeX reads '__' as broken subscripts.
            title(ax, sprintf('%s — %d tracks · track span %d–%d of %d frames', lbl, K, f0, f1, nfr), 'Interpreter', 'none');
        end
        % ORDER MATTERS. tick() bails out and STOPS the timer when ~playing (that is what keeps it
        % from drawing into graphics a teardown has deleted). A timer with StartDelay 0 fires its
        % first tick effectively at once, and writing btnP.Text flushes the graphics queue — so
        % startT() before playing=true left a window in which the very first tick saw ~playing and
        % shut the player down. The player then sat on frame 1 with the button reading Pause.
        draw(); applyZoom();
        playing = true; btnP.Text = '⏸ Pause'; startT();
    end

    function computeZoomBox()
        % Frame the contact-site outline (if any) + every played track's localizations, as a square
        % px box with a margin. Static for the load so the view doesn't jitter during playback.
        zoomBox = [];
        xs = []; ys = [];
        for j = 1:K, xs = [xs; S(j).x(:)]; ys = [ys; S(j).y(:)]; end %#ok<AGROW>
        if isfield(R,'csPolyPx') && ~isempty(R.csPolyPx) && size(R.csPolyPx,1) >= 3
            xs = [xs; R.csPolyPx(:,1)]; ys = [ys; R.csPolyPx(:,2)];
        end
        ok = isfinite(xs) & isfinite(ys); xs = xs(ok); ys = ys(ok);
        if isempty(xs), return; end
        cx = (min(xs)+max(xs))/2; cy = (min(ys)+max(ys))/2;
        half = max(max(xs)-min(xs), max(ys)-min(ys)) / 2;   % square, sized by the larger extent
        half = max(half*1.25, 18);                          % 25% margin; floor ~18 px so a tiny site isn't over-zoomed
        zoomBox = [cx-half, cx+half, cy-half, cy+half];
    end

    function applyZoom()
        % Zoom checkbox ON → clamp the axes to zoomBox; OFF → the full frame. (Manual toolbar
        % pan/zoom overrides until the next toggle or load.)
        if isempty(hImg) || ~isvalid(hImg) || ~isvalid(ax), return; end
        full = true;
        if ~isempty(zoomBox) && chkZ.Value
            xl = [max(0.5, zoomBox(1)), min(imgW+0.5, zoomBox(2))];
            yl = [max(0.5, zoomBox(3)), min(imgH+0.5, zoomBox(4))];
            if xl(2) > xl(1) && yl(2) > yl(1), xlim(ax, xl); ylim(ax, yl); full = false; end
        end
        if full, xlim(ax, [0.5, imgW+0.5]); ylim(ax, [0.5, imgH+0.5]); end   % full frame (or a box that clamped to nothing)
    end

    function clearView()
        % Stop the timer HERE too. clearView is the teardown path — it is what runs when a track has
        % no movie to show — and leaving a live timer behind it is what let a tick fire into a
        % cleared R. Setting playing=false alone was not enough: tick did not consult it.
        stopT(); playing = false;
        cla(ax); title(ax, 'run or pick a cell, then Play random tracks'); hCS = gobjects(0); zoomBox = [];
        btnS.Enable = 'off'; btnNR.Enable = 'off'; chkER.Enable = 'off'; chkMi.Enable = 'off'; chkCS.Enable = 'off';
        chkPt.Enable = 'off'; havePt = false; hPt = gobjects(0); hPtTrail = gobjects(0);
        lblF.Text = ''; playing = false; btnP.Text = '▶ Play';
    end

    function tick()
        % A STOPPED TIMER CAN STILL DELIVER ONE QUEUED CALLBACK. stop() prevents future firings; it
        % does not cancel one already in flight. By the time that one runs, load_ may have swapped R
        % for another track, changed the slider's Limits, or cleared the view entirely — so nothing
        % here may assume the world it was started in still exists.
        %
        % Both halves of the crash this guards came from that single tick:
        %   "'Value' must be a double scalar within the range of 'Limits'" — sld.Value was clamped to
        %   the OLD nfr while Limits had already been set from the new movie, and
        %   "Dot indexing is not supported for variables of this type" — draw() reached composite()
        %   with R = [], because the clicked cell had no matched movie and load_ had cleared it.
        if ~playing || isempty(R) || ~isstruct(R), stopT(); return; end
        if ~isvalid(ax) || isempty(sld) || ~isgraphics(sld), stopT(); return; end
        cur = cur + 1; if cur > f1 || cur < f0, cur = f0; end   % playback loops the track span (Play stays useful)
        % Clamp to the slider's CURRENT limits, not to nfr: during a reload the two disagree, and
        % that disagreement is what threw.
        L = sld.Limits;
        sld.Value = min(max(cur, L(1)), L(2));
        draw();
    end

    function toggle()
        if isempty(R), return; end
        if playing, playing = false; stopT(); btnP.Text = '▶ Play';
        else,       playing = true;  btnP.Text = '⏸ Pause'; startT(); end
    end

    function seek(fr), cur = min(max(fr, 1), nfr); draw(); end   % manual scrub across the whole movie

    function draw()
        % Guarded on two fronts, because this runs from a TIMER while the rest of the app is live.
        %
        % RE-ENTRANCY: the drawnow at the end flushes the graphics queue, which lets other callbacks
        % — including the next timer tick — run inside this one. BusyMode='drop' stops ticks queueing
        % but does not stop that.
        %
        % HANDLE VALIDITY: a tick can land in the middle of another callback that is rebuilding
        % graphics. Observed: pressing Compute on the Compare tab calls legend(), and a tick fired
        % during legend's removeAllEntries, touching objects mid-teardown —
        %   "Warning: Error in state of SceneNode. Invalid or deleted object."
        % Checking hImg alone was not enough; draw also writes to hTrail, hHead, hCS, chkT, chkCS,
        % lblF and sld. If ANY of them has gone the player's world no longer exists: stop the timer
        % and leave quietly rather than warn on every tick.
        if inDraw, return; end
        inDraw = true; guard = onCleanup(@() clearInDraw()); %#ok<NASGU>
        if ~liveHandles(), stopT(); return; end
        hImg.CData = composite(cur);
        showTrail = chkT.Value;
        for j = 1:K
            m = S(j).f <= cur;
            if showTrail && any(m), set(hTrail(j), 'XData', S(j).x(m), 'YData', S(j).y(m));
            else,                   set(hTrail(j), 'XData', nan,       'YData', nan); end
            he = find(S(j).f == cur, 1);           % current spot, else last one before now
            if isempty(he), he = find(m, 1, 'last'); end
            if isempty(he), set(hHead(j), 'XData', nan,        'YData', nan);
            else,           set(hHead(j), 'XData', S(j).x(he), 'YData', S(j).y(he)); end
        end
        if ~isempty(hCS) && all(isvalid(hCS)), set(hCS, 'Visible', onoff_(chkCS.Value)); end   % static CS outline toggle
        drawPartner(showTrail);
        lblF.Text = sprintf('frame %d/%d', cur, nfr);
        % TELL WHOEVER ASKED which frame is on screen. The whole-cell panel beside this one draws the
        % same organelle masks and has no way to know the movie moved, so it sat on one page while
        % this player advanced — two views of one cell disagreeing about where the mitochondria are.
        % Fired inside the inDraw guard and wrapped, so a listener that throws cannot stop playback.
        if ~isempty(frameFcn)
            try, frameFcn(cur); catch, end
        end
        drawnow limitrate;
    end

    function setPartner()
        % The other colour, from R.partner: sorted by track and frame so a trail is one polyline with
        % a NaN between tracks. Two line objects whatever the count, so playback stays cheap.
        havePt = false; PT = struct('x',[],'y',[],'f',[],'id',[]); hPt = gobjects(0); hPtTrail = gobjects(0);
        if isfield(R,'partner') && isstruct(R.partner) && isfield(R.partner,'x') && ~isempty(R.partner.x)
            P = R.partner;
            f = double(P.frame(:)) + 1; ok = isfinite(f) & isfinite(P.x(:)) & isfinite(P.y(:));
            id = zeros(size(f)); if isfield(P,'trackId'), id = double(P.trackId(:)); end
            [~, o] = sortrows([id(ok) f(ok)]);
            xs = P.x(ok); ys = P.y(ok); fs = f(ok); is = id(ok);
            PT = struct('x', xs(o), 'y', ys(o), 'f', fs(o), 'id', is(o));
            havePt = ~isempty(PT.f);
        end
        if havePt
            hPtTrail = plot(ax, nan, nan, '-', 'Color', [ptCol 0.6], 'LineWidth', 0.9, 'HitTest', 'off');
            hPt = plot(ax, nan, nan, 'o', 'MarkerEdgeColor', ptCol, 'MarkerFaceColor', 'none', ...
                'MarkerSize', 7, 'LineWidth', 1.4, 'HitTest', 'off');
            key = 'other'; if isfield(R.partner,'key') && ~isempty(R.partner.key), key = char(R.partner.key); end
            chkPt.Text = key;
            if isfield(R.partner,'text'), chkPt.Tooltip = char(R.partner.text); end
        else
            chkPt.Text = 'other';
        end
        chkPt.Enable = onoff_(havePt);
    end

    function drawPartner(showTrail)
        % The other colour at this frame (open circles), and where each of those tracks was over the
        % last PT_TRAIL frames when trails are on.
        if ~havePt || isempty(hPt) || ~isvalid(hPt), return; end
        if ~chkPt.Value
            set(hPt, 'XData', nan, 'YData', nan); set(hPtTrail, 'XData', nan, 'YData', nan); return
        end
        now_ = PT.f == cur;
        set(hPt, 'XData', PT.x(now_), 'YData', PT.y(now_));
        if showTrail
            r = find(PT.f <= cur & PT.f > cur - PT_TRAIL & ismember(PT.id, PT.id(now_)));
            [xx, yy] = breakAt_(PT.x(r), PT.y(r), PT.id(r));
            set(hPtTrail, 'XData', xx, 'YData', yy);
        else
            set(hPtTrail, 'XData', nan, 'YData', nan);
        end
    end

    function setFrameFcn(h)
        % Register a listener called with the 1-based movie frame on every redraw. [] removes it.
        if nargin < 1 || isempty(h) || ~isa(h,'function_handle'), frameFcn = []; else, frameFcn = h; end
    end

    function clearInDraw(), inDraw = false; end

    function ok = liveHandles()
        % Every graphics handle draw() writes to. One dead handle means the panel is being torn down
        % or rebuilt underneath us.
        ok = false;
        if isempty(hImg) || ~all(isvalid(hImg)), return; end
        if isempty(ax)   || ~all(isvalid(ax)),   return; end
        for h = [chkT, chkCS, chkPt, lblF, sld]
            if isempty(h) || ~isgraphics(h), return; end
        end
        if ~isempty(hTrail) && ~all(isvalid(hTrail)), return; end
        if ~isempty(hHead)  && ~all(isvalid(hHead)),  return; end
        if havePt && (isempty(hPt) || ~all(isvalid(hPt)) || ~all(isvalid(hPtTrail))), return; end
        ok = true;
    end

    function rgb = composite(fr)
        % Defensive at the line that actually threw. The generation guard in load_ is the real fix;
        % this makes the failure a blank frame rather than an exception if any other path ever
        % reaches here with R torn down.
        if isempty(R) || ~isstruct(R) || ~isfield(R,'sptPath') || ~isfile(R.sptPath)
            rgb = zeros(2,2,3); return
        end
        I = readPage(fr);
        if viewNR, I = spt_nr_frame(I - offs, detsAt(fr), pxUmP); end
        g0 = mat2gray(I, [lo hi]);
        rgb = repmat(g0, [1 1 3]); [Hh, Ww] = size(g0);
        k = 1; if isfield(R,'segEvery') && isnumeric(R.segEvery) && isscalar(R.segEvery) && R.segEvery >= 1, k = R.segEvery; end
        pg = ceil(fr / k);                    % the run's rule: SPT frame t reads organelle page ceil(t/k)
        if haveEr && chkER.Value && pg <= erNfr
            e = imread(R.erPath, pg) == erFg;
            if isequal(size(e), [Hh Ww]), rgb = tint_(rgb, e, erCol, erA); end
        end
        if haveMi && chkMi.Value && pg <= miNfr
            mm = imread(R.mitoPath, pg) == miFg;
            if isequal(size(mm), [Hh Ww]), rgb = tint_(rgb, mm, miCol, miA); end
        end
    end

    function prepareNR(info)
        % Every detection of the cell, sorted by page, for the noise-reduced view; the pixel size it
        % works in; and the camera offset it subtracts first (0.5th percentile of the first pages).
        infoP = info;
        setDets(R.frame(:), R.x(:), R.y(:));          % the played tracks: what R itself holds
        detsPending = isfield(R,'detFcn') && isa(R.detFcn, 'function_handle');   % every detection, on first need
        pxUmP = NaN;
        if isfield(R,'pxUm') && ~isempty(R.pxUm), pxUmP = R.pxUm; end
        if ~(isfinite(pxUmP) && pxUmP > 0)
            try, c = spt_tiff_calib(R.sptPath); pxUmP = c.pixUm; catch, end
        end
        if ~(isfinite(pxUmP) && pxUmP > 0), pxUmP = 0.1; end
        v = [];
        for p = 1:4:min(40, numel(info)), v = [v; double(reshape(imread(R.sptPath, p, 'Info', info), [], 1))]; end %#ok<AGROW>
        offs = prctile(v, 0.5);
        nrWhite = [];                       % measured the first time the view is shown
    end

    function setDets(fr0, x, y)
        % The detection lists the noise-reduced view keeps, sorted by 1-based page.
        pg = fr0(:) + 1; ok = isfinite(pg) & isfinite(x(:)) & isfinite(y(:));
        xs = x(:); ys = y(:);
        [detPg, o] = sort(pg(ok)); xs = xs(ok); ys = ys(ok); detX = xs(o); detY = ys(o);
    end

    function ensureDets()
        % Swap the played tracks' spots for EVERY detection of the cell, once, the first time the
        % noise-reduced view needs them (R.detFcn). A failure keeps the played tracks: a dimmer view
        % beats an error in the middle of playback.
        if ~detsPending, return; end
        detsPending = false;
        try
            D = R.detFcn();
            if isnumeric(D) && size(D, 2) >= 3 && ~isempty(D), setDets(D(:,1), D(:,2), D(:,3)); end
        catch
        end
    end

    function xy = detsAt(fr)
        ensureDets();
        a = find(detPg >= fr, 1, 'first'); b = find(detPg <= fr, 1, 'last');
        if isempty(a) || isempty(b) || b < a, xy = zeros(0, 2); else, xy = [detX(a:b) detY(a:b)]; end
    end

    function autoLevels()
        % Black and white from the pixels in view, over a few frames of the played tracks.
        if isempty(R) || ~isstruct(R), return; end
        if viewNR
            if isempty(nrWhite)             % one scale for the whole movie, as the Python preview uses
                v = [];
                for fr = unique(round(linspace(1, nfr, min(20, nfr))))
                    o = spt_nr_frame(readPage(fr) - offs, detsAt(fr), pxUmP);
                    v = [v; o(o > 0)]; %#ok<AGROW>
                end
                nrWhite = 1; if ~isempty(v), nrWhite = prctile(v, 99.9); end
            end
            lo = 0; hi = nrWhite;
        else
            rows = 1:imgH; colsP = 1:imgW;
            if chkZ.Value && ~isempty(zoomBox)
                rows = max(1, floor(zoomBox(3))):min(imgH, ceil(zoomBox(4)));
                colsP = max(1, floor(zoomBox(1))):min(imgW, ceil(zoomBox(2)));
            end
            v = [];
            for fr = unique(round(linspace(f0, f1, min(8, f1 - f0 + 1))))
                im = readPage(fr); im = im(rows, colsP); v = [v; im(:)]; %#ok<AGROW>
            end
            lo = median(v); hi = prctile(v, 99.9);   % black = the typical background, so the spots stand out
        end
        if ~(hi > lo), hi = lo + max(1, abs(lo) * 0.01); end
        efLo.Value = round(lo, 4, 'significant'); efHi.Value = round(hi, 4, 'significant');
    end

    function I = readPage(fr)
        % Frame fr (1-based) as double, from its page of the stack (spt_time_base). With the page
        % index from load_ a read does not rescan the whole file, which on a movie of thousands of
        % pages is most of the cost of a frame.
        pg = spt_time_base('page', TBm, fr - 1);
        if ~isempty(infoP), I = double(imread(R.sptPath, pg, 'Info', infoP));
        else,               I = double(imread(R.sptPath, pg)); end
    end

    function v = getLevels(), v = [lo hi]; end

    function onAuto()
        levelsAuto = true; autoLevels(); if ~isempty(hImg) && isvalid(hImg), draw(); end
    end

    function onLevelsTyped()
        setLevels([efLo.Value efHi.Value]);
    end

    function setLevels(v)
        lo = v(1); hi = v(2); if ~(hi > lo), hi = lo + max(1, abs(lo) * 0.01); end
        efLo.Value = lo; efHi.Value = hi; levelsAuto = false;
        if ~isempty(hImg) && isvalid(hImg), draw(); end
    end

    function setView(m)
        viewNR = strcmpi(m, 'nr'); ddView.Value = char(m);
        levelsAuto = true; autoLevels();     % raw counts and noise-reduced values need different ranges
        if ~isempty(hImg) && isvalid(hImg), draw(); end
    end

    function onZoomToggled()
        applyZoom();
        if levelsAuto && ~viewNR, autoLevels(); if ~isempty(hImg) && isvalid(hImg), draw(); end, end
    end

    function okS = saveNR(outDir)
        okS = false;
        if isempty(R), return; end
        if nargin < 1 || isempty(outDir)
            start = fileparts(R.sptPath); if isfield(R,'outDir') && isfolder(R.outDir), start = R.outDir; end
            outDir = uigetdir(start, 'Where to save the noise-reduced movie');
            if isequal(outDir, 0), return; end
        end
        wasPlaying = playing; stopT();
        txt = btnNR.Text; btnNR.Enable = 'off';
        o = struct('pxUm', pxUmP, 'outDir', outDir, 'preview', true, ...
                   'progressFcn', @(i, n) setBtn(sprintf('Saving %d/%d…', i, n)));
        try
            ensureDets();                    % every detection of the cell, not only the played tracks
            % spt_noise_reduction works page by page over the whole stack: give it each detection's
            % page (0-based), which for one colour of an interleaved stack is not its frame.
            pg0 = spt_time_base('page', TBm, detPg - 1) - 1;
            res = spt_noise_reduction(R.sptPath, struct('frame', pg0, 'x', detX, 'y', detY), o);
            msg = sprintf('Saved %s\nand %s\n(white level %.4g; settings in %s)', res.outTif, res.previewFile, ...
                          res.white, res.settingsFile);
            okS = true;
        catch ME
            msg = ME.message; okS = false;
        end
        btnNR.Text = txt; btnNR.Enable = 'on'; if wasPlaying, startT(); end
        try                                  % a notification failure (e.g. headless) must not undo the save
            if okS, uialert(ancestor(ax,'figure'), msg, 'Noise-reduced movie saved', 'Icon', 'success');
            else,   uialert(ancestor(ax,'figure'), msg, 'Save failed'); end
        catch
        end
    end

    function setBtn(t), try, btnNR.Text = t; drawnow limitrate; catch, end, end

    function saveVid(outPath)
        if isempty(R), return; end
        if nargin < 1 || isempty(outPath)
            [fn, pp] = uiputfile({'*.mp4', 'MPEG-4 video'}, 'Save track video', sprintf('%s_tracks.mp4', R.base));
            if isequal(fn, 0), return; end
            outPath = fullfile(pp, fn);
        end
        wasPlaying = playing; stopT();
        out = outPath;
        % WRITE TO A .partial NAME AND RENAME ON SUCCESS. An MP4 has no index until the writer
        % closes — the moov atom is appended last — so a file that is still being written, or one
        % whose export stopped early, is byte-for-byte indistinguishable from a finished one except
        % that no player can open it. Under the final name that reads as "the export is broken";
        % under <name>.partial.mp4 it reads as what it is. The rename happens only after the file
        % has been opened and verified, so anything bearing the real name is playable.
        [oDir, oBase, oExt] = fileparts(out);
        tmpOut = fullfile(oDir, [oBase '.partial' oExt]);
        try,   vw = VideoWriter(tmpOut, 'MPEG-4');
        catch, vw = VideoWriter(fullfile(oDir, [oBase '.partial.avi']), 'Motion JPEG AVI'); end
        vw.FrameRate = 12; open(vw);
        % CLOSE IT HOWEVER THIS FUNCTION EXITS. VideoWriter writes the MP4 index (the moov atom) in
        % close(), and ONLY in close() — a file that never gets one holds every frame it was given
        % and is still unplayable: "Unable to determine the required codec". The close below the
        % try/catch covers an error, but not a Ctrl-C and not the figure being shut while a long
        % save runs, both of which unwind the stack straight past it. Observed in the wild as one
        % 1.7 MB mp4 among four good ones, with mdat present and no moov.
        vwGuard = onCleanup(@() closeVW(vw));
        tmpp = [tempname '.png']; saved = cur; ok = true; sz = []; nF = f1 - f0 + 1;
        sTxt = btnS.Text; btnS.Enable = 'off';
        try
            for fr = f0:f1
                cur = fr; draw();
                btnS.Text = sprintf('Saving %d/%d…', fr-f0+1, nF);
                exportgraphics(ax, tmpp, 'Resolution', 110);
                im = imread(tmpp);
                % Every frame padded to the FIRST frame's size rounded up to a multiple of 16:
                % exportgraphics can drift +-1 px between frames (the "Frame must be W by H" error),
                % and MPEG-4 on a Mac shears a width that is not a multiple of 16 (spt_video_fit).
                [im, sz] = spt_video_fit(im, sz);
                writeVideo(vw, im);
            end
        catch ME
            ok = false; errMsg = ME.message;
        end
        clear vwGuard                                   % closes it now, so the checks below are truthful
        if isfile(tmpp), delete(tmpp); end
        % Verify before promoting the name: open it and confirm it has frames. A writer that was
        % stopped leaves a readable-looking file with no index, and this is what catches that.
        wrote = fullfile(vw.Path, vw.Filename); finalName = out;   % Filename alone has no folder: the check looked in pwd
        if ~strcmpi(oExt, '.mp4'), finalName = fullfile(oDir, [oBase '.avi']); end
        if ok
            nGot = 0;
            try, rr = VideoReader(wrote); nGot = round(rr.Duration*rr.FrameRate); clear rr; catch, nGot = 0; end
            if nGot < 1
                ok = false;
                errMsg = sprintf(['The written file has no readable index, so it was left as %s ' ...
                    'rather than renamed. Its frames are there but unplayable — re-run the save.'], wrote);
            else
                try
                    if isfile(finalName), delete(finalName); end
                    movefile(wrote, finalName); wrote = finalName;
                catch ME2
                    errMsg = sprintf('Saved as %s (could not rename: %s)', wrote, ME2.message);
                end
            end
        end
        btnS.Text = sTxt; btnS.Enable = 'on';
        cur = saved; draw(); if wasPlaying, startT(); end
        % a notification failure (e.g. headless) must not undo a completed save
        if ok, try, uialert(ancestor(ax,'figure'), sprintf('Saved %s', wrote), 'Video saved', 'Icon', 'success'); catch, end
        else,  try, uialert(ancestor(ax,'figure'), errMsg, 'Save failed'); catch, end, end
    end

    function closeVW(v)
        % Idempotent: close() on an already-closed writer throws, and a cleanup that throws masks
        % whatever was really going wrong.
        try, if ~isempty(v) && isvalid(v), close(v); end, catch, end
    end

    function startT()
        if isempty(tmr) || ~isvalid(tmr)
            tmr = timer('ExecutionMode', 'fixedRate', 'Period', 0.08, 'BusyMode', 'drop', 'TimerFcn', @(~,~) tick());
        end
        if strcmp(tmr.Running, 'off'), start(tmr); end
    end

    function stopT()
        try, if ~isempty(tmr) && isvalid(tmr) && strcmp(tmr.Running, 'on'), stop(tmr); end, catch, end
    end

    function stopAll()
        try, if ~isempty(tmr) && isvalid(tmr), stop(tmr); delete(tmr); end, catch, end
        tmr = []; playing = false;
    end
end

% -------------------------------------------------------------------------
function rgb = tint_(rgb, mask, col, a)
if ~any(mask(:)), return; end
for c = 1:3
    ch = rgb(:,:,c); ch(mask) = (1-a)*ch(mask) + a*col(c); rgb(:,:,c) = ch;
end
end

function fg = segFg_(segPath)
% Stack-wide foreground label — reading it from page 1 alone inverts the whole overlay whenever
% that page happens to contain no segmented organelle (it is then entirely the background label).
fg = spt_seg_fg_label(segPath);
end

function s = onoff_(tf), if tf, s = 'on'; else, s = 'off'; end, end

function [xx, yy] = breakAt_(x, y, id)
% One polyline for many tracks: a NaN wherever the track changes.
x = x(:); y = y(:); id = id(:);
if isempty(x), xx = nan; yy = nan; return; end
brk = [false; diff(id) ~= 0];
pos = (1:numel(x))' + cumsum(brk);
xx = nan(numel(x) + nnz(brk), 1); yy = xx;
xx(pos) = x; yy(pos) = y;
end
