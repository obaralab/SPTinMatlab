function L = cs_diffusion_landscape(e, Tracks, TS, opts)
%CS_DIFFUSION_LANDSCAPE  One contact site as the published figure draws it: the localization
%probability, the outline and its ellipse, and every localization coloured by its own 2D D_eff.
%
%   L = cs_diffusion_landscape(e, Tracks, TS)
%   L = cs_diffusion_landscape(e, Tracks, TS, opts)
%
% e      one site-window record from cs_window_mapper (CSW)
% Tracks the active build (for the localization coordinates)
% TS     the tessellation from cs_tessellate, or [] — without it there is no D per localization and
%        .D comes back NaN, which the caller must say rather than draw as zero.
%
% WHAT IT IS FOR. Obara et al., Nature 626:169, Extended Data Fig. 9: a density map of where the
% molecule was, a dashed outline of the contact site with an ellipse fitted to it, and beside it the
% same localizations as points coloured by their local diffusion coefficient — which is where the
% sub-domain structure shows up, as a slow core inside a faster surround.
%
% THE ELLIPSE IS A SECOND-MOMENT FIT to the localizations inside the outline, not to the outline
% polygon. The polygon is a contour of a density estimate and its shape follows the smoothing; the
% localizations are the measurement. Axes are returned as the full lengths of a k-sigma ellipse
% (opts.nSigma, default 2) in NANOMETRES, the unit the paper's axis-length panels use.
%
% THE TESSELLATION HAS TO BE FINER THAN THE SITE, or it measures nothing about it. cs_tessellate
% seeds one tessel per 30 localizations ACROSS THE CELL: on a 27.6 um field with ~38,000
% localizations that is ~1,270 tessels of ~0.6 um each, while a contact site is 0.2-0.4 um across.
% The site then sits inside ONE tessel and its "landscape" is a single flat number — which is not
% what the published figure shows, where the tessels are drawn inside the cluster and D varies
% within one site.
%
% So by default this tessellates the SITE'S OWN localizations (opts.local), seeding one tessel per
% opts.locsPerTessel of them and computing each tessel's D with the same estimator cs_tessellate
% uses: D = (<dr^2> - 4 sigma^2) / (4 dt) over single-frame steps whose first localization is in
% that tessel. opts.local = false falls back to the cell-wide map, which is the right choice when
% you want D on the same footing as the neighbourhood comparison.
%
% opts
%   .local         (true) tessellate this site's own localizations rather than reading the cell map
%   .locsPerTessel (30) target localizations per tessel. Fewer means finer structure and noisier D:
%                  each tessel's D is a mean over that many steps, so the relative error on D goes
%                  as 1/sqrt(n). Below ~10 the map is mostly noise.
%   .sigmaUm       (0.03) localization precision, for the noise subtraction
%   .dtS           (from e.dt) frame interval
%   .nSigma   (2) the ellipse's half-axes in standard deviations of the inside localizations
%   .clim     ([]) colour limits for D; default is the 5th-95th percentile of THIS site's D, which
%             keeps a single hot tessel from flattening the whole map
%   .padUm    (0.35) margin around the outline for the view
%
% OUTPUT L
%   .x .y        localizations inside the outline, in um, relative to the site centre
%   .D           each one's 2D D_eff (um^2/s), NaN where the tessellation has none
%   .bx .by      the outline, um relative to centre
%   .ex .ey      the fitted ellipse, same frame
%   .majorNm .minorNm .angleDeg   the ellipse, as the paper reports it
%   .nLoc .nWithD .medianD .clim .areaUm2
%   .dens .densExtent .centre     the probability map as given, its extent in ABSOLUTE microns, and
%                                 this site's centre — everything else is relative to that centre,
%                                 so add it to draw on the same axes as the map
%   .tess                         the TESSELS overlapping the view: 1xM struct of .xy (the clipped
%                                 polygon in um relative to the site centre, NaN rows separating
%                                 pieces as polyshape writes them) and .D. Drawing these is what
%                                 shows the granularity of the measurement — every localization in
%                                 a tessel carries that tessel's single D, so a "landscape" is a
%                                 piecewise-constant map and the eye should be able to see where
%                                 the pieces are rather than reading the colours as a smooth field.

if nargin < 4 || ~isstruct(opts), opts = struct(); end
nSig = getf(opts,'nSigma',2);
pad  = getf(opts,'padUm',0.35);

L = struct('x',[],'y',[],'D',[],'bx',[],'by',[],'ex',[],'ey',[], ...
           'majorNm',NaN,'minorNm',NaN,'angleDeg',NaN,'nLoc',0,'nWithD',0, ...
           'medianD',NaN,'clim',[NaN NaN],'areaUm2',NaN,'dens',[],'densExtent',[],'centre',[0 0], ...
           'tess',struct('xy',{},'D',{}), 'tessSource','cell-wide');
if isempty(e) || ~isstruct(e), return; end
L.bx = e.refboundary(:,1); L.by = e.refboundary(:,2);
L.areaUm2 = polyarea(L.bx, L.by);

% ---- the localizations this site holds -------------------------------------------------------
i = findCell(Tracks, e.file);
if isempty(i) || isempty(Tracks(i).matrix), return; end
m = Tracks(i).matrix; Am = m(:,:,2); Bm = m(:,:,3);
id = e.LocIDs(:);
id = id(isfinite(id) & id >= 1 & id <= numel(Am));
if isempty(id), return; end
L.x = Am(id) - e.center(1);
L.y = Bm(id) - e.center(2);
g = isfinite(L.x) & isfinite(L.y);
L.x = L.x(g); L.y = L.y(g); id = id(g);
L.nLoc = numel(L.x);
if L.nLoc < 3, return; end

% ---- each one's own D ---------------------------------------------------------------------------
L.D = nan(size(L.x));
useLocal = getf(opts,'local',true);
if useLocal
    sig = getf(opts,'sigmaUm',0.03);
    dtS = getf(opts,'dtS', getf(e,'dt',0.02));
    per = max(4, getf(opts,'locsPerTessel',30));
    [L.D, L.tess] = localTessels(L.x, L.y, id, Am, Bm, m(:,:,1), sig, dtS, per);
    L.tessSource = sprintf('site-local, 1 per %d locs', per);
end
if ~useLocal && ~isempty(TS)
    try
        Dall = cs_tessellate('cell', TS, baseOf(e.file), size(Am));
        if isequal(size(Dall), size(Am)), L.D = Dall(id); end
    catch
    end
end
L.nWithD = nnz(isfinite(L.D));
L.medianD = median(L.D, 'omitnan');
cl = getf(opts,'clim',[]);
if isempty(cl) && L.nWithD >= 5
    cl = [prctile(L.D(isfinite(L.D)),5), prctile(L.D(isfinite(L.D)),95)];
end
if isempty(cl) || ~all(isfinite(cl)) || cl(2) <= cl(1), cl = [0 1]; end
L.clim = cl;

% ---- the ellipse, from the localizations ---------------------------------------------------------
C = cov([L.x L.y]);
[V, Dg] = eig(C);
[lam, ord] = sort(diag(Dg), 'descend'); V = V(:, ord);
lam = max(lam, 0);
a = nSig*sqrt(lam(1)); b = nSig*sqrt(lam(2));          % half-axes
th = linspace(0, 2*pi, 180);
P = V * [a*cos(th); b*sin(th)];
L.ex = P(1,:)' + mean(L.x); L.ey = P(2,:)' + mean(L.y);
L.majorNm = 2000*a; L.minorNm = 2000*b;                % FULL axis length, nm
L.angleDeg = atan2d(V(2,1), V(1,1));

% ---- the cell-wide tessels over this site, when that map is the one in use ----------------------
if ~useLocal && ~isempty(TS)
    j = findTess(TS, e.file);
    if ~isempty(j) && isfield(TS(j),'poly') && ~isempty(TS(j).poly)
        vx = [min(L.bx) max(L.bx)] + e.center(1) + [-pad pad];
        vy = [min(L.by) max(L.by)] + e.center(2) + [-pad pad];
        Pg = TS(j).poly; Dt = TS(j).D;
        for q = 1:numel(Pg)
            v = Pg{q};
            if isempty(v) || size(v,2) < 2, continue; end
            fx = v(:,1); fy = v(:,2);
            ok2 = isfinite(fx) & isfinite(fy);
            if ~any(ok2), continue; end
            if max(fx(ok2)) < vx(1) || min(fx(ok2)) > vx(2) || ...
               max(fy(ok2)) < vy(1) || min(fy(ok2)) > vy(2), continue; end
            L.tess(end+1) = struct('xy', [fx - e.center(1), fy - e.center(2)], ...
                                   'D', Dt(min(q, numel(Dt)))); %#ok<AGROW>
        end
    end
end

% ---- the probability map, when the caller supplies one ---------------------------------------------
% THE DENSITY IS RETURNED AS-IS, WITH ITS EXTENT IN ABSOLUTE MICRONS, and the caller draws it the
% way every other panel in this app already does:
%     imagesc(ax, [SF grid*SF], [SF grid*SF], dens)
% Pixel c is CENTRED at c*SF (cs_tessellate's contract, "matching round(x/SF)"), the array is NOT
% transposed, and the outline is plotted in absolute microns over it. Building a relative axis
% vector here instead — ((1:n)-0.5)*SF minus the centre, with the image transposed — put the site
% in the wrong place twice over: half a pixel from the centring and a transpose from the ordering.
dens = getf(opts,'dens',[]);
if ~isempty(dens) && isnumeric(dens)
    L.dens = dens;
    SF = getf(e,'SF',0.03); gr = getf(e,'grid',size(dens,1));
    L.densExtent = [SF gr*SF];          % both axes; absolute microns
end
L.centre = e.center(:)';                % add this to any of the relative fields to get absolute
% A SQUARE view, centred on the site. The axes are drawn with equal aspect (a contact site is a
% shape, not a plot), so a view box that is wider than it is tall gets padded with empty space
% rather than showing more — on a slide that reads as a tiny site adrift in white.
cx = (min(L.bx)+max(L.bx))/2; cy = (min(L.by)+max(L.by))/2;
h = max(max(L.bx)-min(L.bx), max(L.by)-min(L.by))/2 + pad;
L.view = [cx-h cx+h cy-h cy+h];
end

% =================================================================================================
function [Dloc, tess] = localTessels(x, y, id, Am, Bm, Fm, sig, dt, per)
%LOCALTESSELS  Tessellate this site's own localizations and give each tessel its own D.
% Seeds by k-means on the positions, one per `per` localizations. D uses the SAME estimator as
% cs_tessellate: single-frame steps whose FIRST localization is in the tessel, noise-corrected.
Dloc = nan(size(x));
tess = struct('xy',{},'D',{});
n = numel(x); if n < 8, return; end
k = max(1, min(floor(n/per), n-1));
if k < 2
    d = stepD(id, Am, Bm, Fm, true(n,1), sig, dt);
    Dloc(:) = d; return
end
rng(1);                                    % the same site must give the same map twice
try, lab = kmeans([x y], k, 'Replicates', 3, 'Start','plus');
catch, lab = ones(n,1); end
for t = 1:k
    m = lab == t; if ~any(m), continue; end
    Dloc(m) = stepD(id, Am, Bm, Fm, m, sig, dt);
end
% Voronoi of the seeds, for the overlay. CLIPPED to the site's own extent: with few seeds the
% diagram's outer edges are unbounded and MATLAB returns them as very long segments, which draw as
% rays shooting across the panel and read as structure that is not there.
try
    C = zeros(k,2);
    for t = 1:k, C(t,:) = [mean(x(lab==t)) mean(y(lab==t))]; end
    pad = 0.08;
    lim = [min(x)-pad max(x)+pad min(y)-pad max(y)+pad];
    [vx, vy] = voronoi(C(:,1), C(:,2));
    for q = 1:size(vx,2)
        seg = clipSeg([vx(1,q) vy(1,q)], [vx(2,q) vy(2,q)], lim);
        if ~isempty(seg), tess(end+1) = struct('xy', seg, 'D', NaN); end %#ok<AGROW>
    end
catch
end
end

function seg = clipSeg(p1, p2, lim)
%CLIPSEG  Liang-Barsky clip of one segment to [xmin xmax ymin ymax]; [] when it misses entirely.
seg = [];
d = p2 - p1; t0 = 0; t1 = 1;
P = [-d(1), d(1), -d(2), d(2)];
Q = [p1(1)-lim(1), lim(2)-p1(1), p1(2)-lim(3), lim(4)-p1(2)];
for k = 1:4
    if P(k) == 0
        if Q(k) < 0, return; end
    else
        r = Q(k)/P(k);
        if P(k) < 0
            if r > t1, return; end
            if r > t0, t0 = r; end
        else
            if r < t0, return; end
            if r < t1, t1 = r; end
        end
    end
end
seg = [p1 + t0*d; p1 + t1*d];
end

function d = stepD(id, Am, Bm, Fm, mask, sig, dt)
% D over the single-frame steps starting at the masked localizations.
ii = id(mask); ii = ii(:);
nxt = ii + 1;                               % next ROW, same track: MATLAB is column-major
ok = nxt <= numel(Am);
ii = ii(ok); nxt = nxt(ok);
good = isfinite(Am(ii)) & isfinite(Am(nxt)) & isfinite(Bm(ii)) & isfinite(Bm(nxt)) & ...
       isfinite(Fm(ii)) & isfinite(Fm(nxt)) & (Fm(nxt) - Fm(ii) == 1);   % no step across a gap
if nnz(good) < 4, d = NaN; return; end
dr2 = (Am(nxt(good)) - Am(ii(good))).^2 + (Bm(nxt(good)) - Bm(ii(good))).^2;
d = max(0, (mean(dr2) - 4*sig^2) / (4*dt));
end

function j = findTess(TS, file)
j = [];
if isempty(TS) || ~isfield(TS,'file'), return; end
j = find(strcmp({TS.file}, char(file)), 1);
if isempty(j)
    b = regexprep(char(file), '_spt\d*$', '');
    j = find(contains({TS.file}, b), 1);
end
end

function i = findCell(T, file)
i = [];
if isempty(T) || ~isfield(T,'file'), return; end
i = find(strcmp({T.file}, char(file)), 1);
end
function b = baseOf(f), b = char(f); end
function v = getf(s,f,d), if isstruct(s)&&isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
