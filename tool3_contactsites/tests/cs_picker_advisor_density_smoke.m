function cs_picker_advisor_density_smoke()
%CS_PICKER_ADVISOR_DENSITY_SMOKE  The picker can reproduce the density the advisor picked sites on.
%
% WHAT THE ADVISOR ACTUALLY DID, verified against ContactSites_original and confirmed bit-exact
% against a saved Density_<cell>.mat (max|difference| = 0):
%   DensityVisualization.m - the file ContactSiteMapper loads and CSidentifier.ijm opens
%       bins    30 nm over a 27.61 um field  -> 921 x 921
%       smooth  imgaussfilt(counts, [2 2])   -> sigma = 2 px = 60 nm
%       display min-max to 0-255 through turbo  (= contrast 1.00 here)
%       source  TrackStruct(i).matrix - the TRACKED localizations
%       windows none - one map over the whole movie
%   CSidentifier.ijm then had a person click the sites by hand with the multipoint tool.
%
% The picker defaulted to sigma = 8 px - 240 nm, four times wider than his - and contrast 0.5.
% Its density source was also PINNED to the tracked matrix with no way to see or change it, which
% happens to be what his code bins, but a setting nobody can read is not a setting: on a build
% carrying a minimum track length it silently decides most of what the map is made of.
%
% WHAT IS ASSERTED:
%   1. BOTH SETTINGS EXIST AND ARE REACHABLE. A recipe that can only be matched by editing source
%      is not a setting.
%   2. THE STRIP IS STILL ONE ROW. uigridlayout given more children than cells grows a row rather
%      than erroring, and flattens every control in it. The row count is the only signature.
%   3. THE SOURCE IS REALLY USED. A cluster present ONLY in allSpots is invisible to the detector
%      on 'tracked only' and detected on 'all detections'. Reading the dropdown proves nothing;
%      finding the site proves the density changed.
%   4. SIGMA IS REALLY USED, and is the DETECTOR's sigma too: the same cluster peaks higher at
%      sigma 2 than at sigma 8, because narrower smoothing concentrates the same counts.
%   5. THE PRESET SETS ALL FOUR AT ONCE and collapses the movie to a single window.
%
% Synthetic; reads no dataset.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path

proj = fullfile(tempdir, sprintf('spt_advdens_%d', feature('getpid')));
if isfolder(proj), rmdir(proj,'s'); end
mkdir(fullfile(proj,'analysis'));
cleanup = onCleanup(@() rmdir(proj,'s')); %#ok<NASGU>

% ---- one cell, two clusters -----------------------------------------------------------------
% TRACKED cluster at (6,6): in the track matrix, so both sources see it.
% CLOUD-ONLY cluster at (18,18): in allSpots and nowhere else, exactly like a detection the
% tracker dropped. It is the test for (3).
rng(7); nF = 60; nT = 60;
X = nan(nF,nT); Y = nan(nF,nT);
for j = 1:nT
    if j <= 14, c = [6 6]; sd = 0.02; else, c = 3 + 9*rand(1,2); sd = 0.05; end
    X(:,j) = c(1) + sd*cumsum(randn(nF,1))/8;
    Y(:,j) = c(2) + sd*cumsum(randn(nF,1))/8;
end
ok = isfinite(X);
Xc = X(ok); Yc = Y(ok); Fc = repmat((1:nF)', nT, 1); Fc = Fc(ok);
nExtra = 900;
Xc = [Xc; 18 + 0.02*randn(nExtra,1)];
Yc = [Yc; 18 + 0.02*randn(nExtra,1)];
Fc = [Fc; randi(nF, nExtra, 1)];

T = struct('matrix', cat(3, repmat((1:nF)',1,nT), X, Y), 'frameInterval',0.02, 'file','cellA', ...
           'lengths', repmat(nF,nT,1), 'trackIDs',(1:nT)', ...
           'allSpots', struct('X',Xc,'Y',Yc,'FRAME',Fc), ...
           'dist', struct('mito', abs(X-6)));
Tracks = T; %#ok<NASGU>
save(fullfile(proj,'analysis','TrackStruct.mat'),'Tracks','-v7.3');

fig = uifigure('Visible','off','Position',[1 1 1700 950]);
closer = onCleanup(@() close(fig)); %#ok<NASGU>
pn = uipanel(fig);
cs_window_picker(pn, fullfile(proj,'analysis'), ...
    struct('FOV_um',27.61,'binNm',30,'contactUm',0.15,'Tracks',T));
drawnow;
hooks = pn.UserData;
assert(isstruct(hooks) && isfield(hooks,'sitesNow'), ...
    ['the picker should expose where its sites are. The table shows the judgement columns and no ' ...
     'coordinates, so without this nothing can ask whether the density came from the chosen source.']);

%% (1) the controls exist ------------------------------------------------------------------------
eSig = one(findobj(fig,'Tag','sigPx'),  'smoothing sigma spinner');
ddSrc = one(findobj(fig,'Tag','densSrc'),'density source dropdown');
eCon  = one(findobj(fig,'Tag','contrast'),'contrast spinner');
eFpw  = one(findobj(fig,'Tag','framesPerWindow'),'frames/window spinner');
assert(any(strcmp(ddSrc.ItemsData,'all')), ...
    'the source dropdown must offer every detection, which is what the advisor''s density used');

%% (2) the control strip is still ONE row --------------------------------------------------------
rc = eSig.Parent;
assert(isa(rc,'matlab.ui.container.GridLayout'), 'the sigma spinner should sit in a grid layout');
assert(numel(rc.RowHeight) == 1, ...
    ['the control strip reports %d rows. It is declared [1 N]: a child with no cell of its own ' ...
     'makes MATLAB grow a row and halve the height of every control in the strip, with nothing ' ...
     'on screen to say why.'], numel(rc.RowHeight));

%% (3) the source is really used -----------------------------------------------------------------
setSpin(eSig, 8); setSpin(eCon, 1);
setDrop(ddSrc, 'tracked'); press(fig,'Detect win');
trkSites = hooks.sitesNow();
assert(~isempty(trkSites), 'nothing detected at all on the tracked matrix — the fixture is wrong');
assert(~nearAny(trkSites, [18 18], 1.0), ...
    ['a cluster that exists only in allSpots was detected while the source is "tracked only" — ' ...
     'the density is not coming from the tracked matrix.']);

setDrop(ddSrc, 'all'); press(fig,'Detect win');
allSites = hooks.sitesNow();
assert(nearAny(allSites, [18 18], 1.0), ...
    ['switching to "all detections" did not reveal the cloud-only cluster. The source control is ' ...
     'not reaching the density, so the advisor''s recipe cannot be reproduced however the other ' ...
     'settings are set.']);

%% (4) sigma is really used, and the detector uses it too ---------------------------------------
pk8 = peakNear(hooks, [6 6]);
setSpin(eSig, 2); press(fig,'Detect win');
pk2 = peakNear(hooks, [6 6]);
assert(isfinite(pk8) && isfinite(pk2), 'the sites table should report a peak for the tracked cluster');
assert(pk2 > pk8, ...
    ['the same cluster peaks at %.4g with sigma 2 and %.4g with sigma 8. Narrower smoothing ' ...
     'concentrates the same localizations, so it must peak HIGHER — equal values mean the ' ...
     'spinner is not reaching the density the detector thresholds.'], pk2, pk8);

%% (5) the preset sets all four, and one window over the movie -----------------------------------
setSpin(eSig, 8); setSpin(eCon, 0.7); setDrop(ddSrc, 'all'); setSpin(eFpw, 20);
press(fig,'Advisor density');
assert(strcmp(ddSrc.Value,'tracked'), ...
    'his density code bins TrackStruct(i).matrix, so the preset must select the tracked localizations');
assert(eSig.Value == 2, 'the preset should set sigma to 2 px (60 nm at a 30 nm bin), got %g', eSig.Value);
assert(abs(eCon.Value - 1) < 1e-9, ...
    ['the preset should set contrast to 1.00 — min-max IS contrast 1, and anything lower saturates ' ...
     'the top of the range so a moderate peak takes the colour of the brightest site. Got %g'], eCon.Value);
assert(eFpw.Value >= nF, ...
    'the preset should put ONE window over the whole movie; frames/window is %g for %d frames', ...
    eFpw.Value, nF);

%% (6) manual picking: ONE arming, MANY sites ------------------------------------------------------
% This is the workflow his analysis actually used - CSidentifier.ijm put a person on the multipoint
% tool and they clicked every site by hand. A map mode that disarmed after each click would mean a
% button press between every site, ten to fifteen times a cell, and there is nothing on screen that
% would tell you it had disarmed except the site you expected not appearing.
press(fig,'Advisor density');
ax = one(findobj(fig,'Tag','detailAxes'), 'detail axes');
nBefore = size(hooks.sitesNow(),1);
press(fig,'Add site');                       % arm ONCE
st = hooks.stateNow();
for pt = {[6 6], [18 18], [10 4]}
    clickMap(ax, pt{1}(1)/st.SF, pt{1}(2)/st.SF);
end
nAfter = size(hooks.sitesNow(),1);
assert(nAfter == nBefore + 3, ...
    ['three clicks after one arming produced %d site(s), not 3. Add mode must STAY armed: his ' ...
     'picking was a person clicking every site by hand, and re-arming between each is both ' ...
     'silent and wrong-feeling.'], nAfter - nBefore);

% and a manual site carries measurements, not a row of dashes
P = hooks.sitesNow();
assert(size(P,1) >= 3 && all(isfinite(P(end,1:2))), 'a hand-placed site should carry its position');

fprintf('cs_picker_advisor_density_smoke: OK\n');
end

function clickMap(ax, xpx, ypx)
cb = ax.ButtonDownFcn;
assert(~isempty(cb), 'the density map should respond to a click');
cb(ax, struct('IntersectionPoint',[xpx ypx 0]));
drawnow;
end

% ================================ helpers ================================
function h = one(h, what), assert(~isempty(h), 'expected to find the %s', what); h = h(1); end
function setSpin(h, v), h.Value = v; cb = h.ValueChangedFcn; if ~isempty(cb), cb(h, struct('Value',v)); end, drawnow; end
function setDrop(h, v),  h.Value = v; cb = h.ValueChangedFcn; if ~isempty(cb), cb(h, struct('Value',v)); end, drawnow; end

function press(fig, txt)
b = findobj(fig,'Type','uibutton');
for q = 1:numel(b)
    if contains(string(b(q).Text), txt)
        cb = b(q).ButtonPushedFcn; if ~isempty(cb), cb(b(q), []); end, drawnow; return
    end
end
error('no button matching "%s"', txt);
end

function tf = nearAny(P, c, tol)
tf = false; if isempty(P), return, end
tf = any(hypot(P(:,1)-c(1), P(:,2)-c(2)) <= tol);
end

function v = peakNear(hooks, c)
% The SMOOTHED density at the detected site nearest c (microns) - read off the same array the
% detector thresholds, so this is the detector's sigma that is being tested, not a display one.
v = NaN;
P = hooks.sitesNow(); if isempty(P), return, end
[d, k] = min(hypot(P(:,1)-c(1), P(:,2)-c(2)));
if d > 1.0, return, end
st = hooks.stateNow(); D = hooks.densNow();
col = max(1, min(st.grid, round(P(k,1)/st.SF)));
row = max(1, min(st.grid, round(P(k,2)/st.SF)));
v = D(row, col);
end

