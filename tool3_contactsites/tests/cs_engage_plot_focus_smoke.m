function cs_engage_plot_focus_smoke()
%CS_ENGAGE_PLOT_FOCUS_SMOKE  The selected track fills the axes, instead of being squeezed into them.
%
% THE DEFECT THIS PINS. cs_engage_plot drew every member track of the site and then set the x-limits
% from the widest of them. A site's members can be scattered right across a long window, so
% selecting one track in the Dwell table could put a 1-second trace inside a 20-second axis - a red
% smear a few percent wide with empty time either side, which is what "the plot is getting squished"
% meant. The y-limits had the same fault: one far-flung neighbour set the scale for everyone.
%
% Synthetic; draws into an invisible figure and reads the limits back.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

dt = 0.02; nF = 1000;
e = struct();
e.dt = dt;
e.winFrames = [1 nF];
e.tracks = [1 2];
th = linspace(0, 2*pi, 40)';
e.refboundary = 0.20*[cos(th) sin(th)];                  % a 0.2 um circle, relative to the centre

% Two member tracks at OPPOSITE ends of a long window. Track 1 is the one a person selects: it sits
% at the site (small r). Track 2 is far away in both time and distance - the thing that used to set
% the limits for both of them.
M = nan(nF, 2, 3);
f1 = (1:50)';    M(f1,1,1) = f1; M(f1,1,2) = 0.03*sin(f1/6); M(f1,1,3) = 0.03*cos(f1/6);
f2 = (900:nF)';  M(f2,2,1) = f2; M(f2,2,2) = 2.5;           M(f2,2,3) = 2.5;
e.CSmatrix = M;

fig = figure('Visible','off'); cleanup = onCleanup(@() close(fig));
ax = axes(fig); %#ok<LAXES>

%% (1) focused on the highlighted track ------------------------------------------------------------
info = cs_engage_plot(ax, e, struct('highlight', 1, 'label', false));
xl = info.xlim; w = diff(xl);
assert(info.focused, 'highlighting a track should focus the view on it');
tTrue = [min(f1) max(f1)]*dt;
assert(xl(1) <= tTrue(1) && xl(2) >= tTrue(2), ...
    'the selected track must be fully visible: track spans %.2f-%.2f s, axes %.2f-%.2f s', ...
    tTrue(1), tTrue(2), xl(1), xl(2));
assert(w < 3*diff(tTrue), ...
    ['the axes must be framed on the SELECTED track, not on every member: track is %.2f s long but ' ...
     'the axes span %.2f s - that is the squeeze this test exists for'], diff(tTrue), w);
assert(w < 0.25*(nF*dt), 'the whole %.0f s window is still being shown (%.2f s)', nF*dt, w);

yl = ylim(ax);
assert(yl(2) < 1.0, ...
    ['the y-limits must follow the selected track too (max r = %.3f um), not the far neighbour at ' ...
     '3.5 um - got an upper limit of %.2f'], max(hypot(0.03,0.03)), yl(2));

%% (2) the old behaviour is still reachable, and still wide ------------------------------------------
infoAll = cs_engage_plot(ax, e, struct('highlight', 1, 'label', false, 'focus', 'all'));
assert(~infoAll.focused, 'focus=''all'' should report that it did not focus');
assert(diff(infoAll.xlim) > 0.9*(nF*dt), ...
    'focus=''all'' must still span every member track (got %.2f s of %.2f s)', ...
    diff(infoAll.xlim), nF*dt);
assert(diff(infoAll.xlim) > 5*w, 'the two views should differ by a lot; they differ by %.1fx', ...
    diff(infoAll.xlim)/w);

%% (3) with no highlight, nothing changes ------------------------------------------------------------
infoNone = cs_engage_plot(ax, e, struct('label', false));
assert(~infoNone.focused && abs(infoNone.xlim(2) - nF*dt) < 2*dt, ...
    'with no track selected the view must be unchanged: the whole window');

%% (4) the curve is handed back, so a playhead can sit ON it ---------------------------------------
% The Dwell tab plays the same track over the density and marks where on this trace it is. That
% marker is placed with t = frame*dt and r = hypot(x,y) computed from the SAME CSmatrix - so if this
% function ever plotted against something else (frame index, time from window start), the two panels
% would drift apart with nothing on screen to say so. Pin what is drawn.
assert(isfield(info,'t') && isfield(info,'r') && ~isempty(info.t), ...
    'the highlighted track''s own curve should come back, for a caller to track along');
fr = e.CSmatrix(f1,1,1); xr = e.CSmatrix(f1,1,2); yr = e.CSmatrix(f1,1,3);
assert(max(abs(info.t(:) - fr(:)*dt)) < 1e-12, ...
    'the trace must be drawn against frame*dt - a playhead placed that way would otherwise desync');
assert(max(abs(info.r(:) - hypot(xr(:),yr(:)))) < 1e-12, ...
    'and against the distance from the site centre');
assert(numel(info.t) == numel(f1), 'one point per in-window localization (%d vs %d)', ...
    numel(info.t), numel(f1));

%% (5) SUPPLIED EVENTS ARE DRAWN, not re-detected ----------------------------------------------------
% The Dwell tab's table and this plot used to answer with DIFFERENT definitions of a visit: the
% table from cs_window_dwell's 'inside' rule, the plot from cs_engage_detect's hysteresis. On a real
% track the table said 3 visits (0.783 / 0.301 / 0.321 s) and the plot drew ONE bracket labelled
% 1.766 s across all of them, because an exit threshold of 3.5R never saw excursions reaching a
% third of it. The app now hands its events over; this makes sure they are honoured.
own = struct('entryFrame',{5, 25}, 'exitFrame',{12, 40}, 'dwell_s',{0.16, 0.32});
infoE = cs_engage_plot(ax, e, struct('highlight', 1, 'label', false, 'events', own));
assert(infoE.nEvents == 2, ...
    ['supplied events must be drawn as given (%d of 2) — when the plot re-detects, it can ' ...
     'contradict the table printed beside it'], infoE.nEvents);
assert(max(abs(sort(infoE.dwell_s(:)) - [0.16; 0.32])) < 1e-9, ...
    'and with their own durations, not recomputed ones: %s', mat2str(infoE.dwell_s',4));
infoD = cs_engage_plot(ax, e, struct('highlight', 1, 'label', false));
assert(infoD.nEvents ~= 2 || max(abs(sort(infoD.dwell_s(:)) - [0.16;0.32])) > 1e-9, ...
    'the detector should not coincidentally produce the same answer, or this test proves nothing');

fprintf(['engage plot: selected track fills the axes (%.2f s for a %.2f s track, was %.2f s); ' ...
         'y follows it too; focus=''all'' still spans the window; curve returned for the playhead; ' ...
         'supplied events honoured\n'], w, diff(tTrue), diff(infoAll.xlim));
fprintf('\nENGAGE-PLOT-FOCUS SMOKE PASSED.\n');
end
