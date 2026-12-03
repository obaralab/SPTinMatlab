function [stack, truth, info] = spt_simulate(opts)
%SPT_SIMULATE  A synthetic SPT movie with known tracks, shaped like the RingTIRF split stacks.
%
% IN PLAIN WORDS
%   Makes a fake SPT movie in which the right answer is known. Molecules diffuse, blink and bleach,
%   and every frame is drawn the way a camera would see it: blurred spots, uneven background, noise.
%   It returns the movie AND a table of where every molecule really was in every frame, so detection
%   and tracking can be scored against the truth (spt_track_score). With opts.er = true the molecules
%   move along a random ER network instead, and can bind at contact sites.
%
% HOW TO CALL IT
%   [stack, truth, info] = spt_simulate(opts)
%
% EXAMPLE
%   [stk, truth, info] = spt_simulate(struct('nPages', 200, 'density', 0.3));
%   imagesc(stk(:,:,1)); axis image; colormap gray      % the first frame
%   head(truth)                                         % where each molecule really was
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   [stack, truth, info] = spt_simulate()
%   [stack, truth, info] = spt_simulate(struct('nPages', 420, 'density', 0.4, 'seed', 1))
%
% Ground truth for testing detection and linking. Molecules diffuse (a mix of speeds), blink and
% bleach, new ones arrive at the rate they bleach, and each frame is imaged with a pixel-integrated
% Gaussian spot, motion blur over the exposure, a smooth uneven background, shot noise and camera
% noise. Every illumination cycle ends in BLANK pages: split_register_nd2.py leaves the ER and mito
% slots in the SPT stack as one flat value, so consecutive SPT frames keep their real spacing in time.
% Molecules keep diffusing through the blank pages (no laser on them, so no blinking or bleaching).
%
% OPTIONS (defaults in brackets)
%   .H .W          image size, px                                   [128 128]
%   .nPages        stack pages, blank slots included                [420]
%   .cycle         [nSPT nBlank] pages per illumination cycle       [19 2]   ([n 0] = no blanks)
%   .pxUm .dtS     pixel size (um), page interval (s)              [0.1019 0.012]
%   .density       molecules ON per um^2, steady state              [0.4]
%   .D             diffusion coefficients, um^2/s                    [0.1 0.5 1.5]
%   .pD            their shares                                      [0.3 0.6 0.1]
%   .sigmaPx       spot width (Gaussian sigma), px                   [1.0]
%   .photons       photons per molecule per frame (median)            [400]
%   .brightCV      spread of brightness between molecules (log-normal sd; depth in the evanescent
%                  field, labelling)                                  [0.35]
%   .bg            background photons per px                         [50]
%   .haze          smooth background amplitude, photons               [10]
%   .offset .gain .readNoise   camera: ADU = offset + gain*photons + N(0, readNoise)   [100 1 2]
%   .pBlinkOff .pBlinkOn       per-frame blink probabilities         [0.03 0.3]
%   .pBleach       per-frame bleaching probability (ON molecules)    [0.01]
%   .subSteps      positions per exposure, for motion blur           [5]
%   .seed          random seed                                       [1]
%
% ON AN ER NETWORK (opts.er = true). Molecules no longer wander the whole field: they diffuse in ONE
% dimension along the tubules of a random network (a jittered honeycomb with some edges removed) and
% pick an edge at random each time they pass a junction - the algorithm of Sun et al., Phys. Rev.
% Research 4, 023182 (2022), including the paths that cross a junction and come back within a step.
% Here D is the diffusion coefficient ALONG the tubule: a step has variance 2*D*dt, not 4*D*dt.
%   .er            true = network mode                               [false]
%   .edgeUm        typical tubule length between junctions, um       [1.2]
%   .dilute        share of tubules removed (network stays connected)[0.1]
%   .tubeRadiusUm  tubule radius: molecules sit on its surface, so they are seen up to this far
%                  off the centreline                                 [0.05]
%   .maskHalfPx    the ER mask is the centreline grown by this many px[1]
%   .sites         number of contact sites on the network            [0]
%   .siteUm        half-length of a site along its tubule, um        [0.15]
%   .Dbound        D of a molecule bound at a site, um^2/s           [0.02]
%   .kOn           binding rate of a free molecule inside a site, /s [30]
%   .kOff          unbinding rate, /s (mean bound time 1/kOff)       [3]
% OUTPUT
%   stack : H x W x nPages uint16
%   truth : table, one row per molecule per SPT page it is ON in:
%           id, page (1-based), x, y (1-based px; pixel centres at integers; mean over the exposure),
%           D (um^2/s, the one it had in that page: Dbound while bound), state (0 free, 1 bound),
%           site (0, or which site), edge and u (network mode: tubule and px along it, end of page)
%   info  : .blank (1 x nPages logical), .pxUm, .dtS, .opts (the options used); network mode adds
%           .erMask (H x W logical), .mitoMask (a disc beside each site), .net (.nodes Nx2 px,
%           .edges Ex2 node indices, .len px), .sites (table: x y edge u halfPx)
o = defaults_(); if nargin >= 1 && isstruct(opts), for f = fieldnames(opts)', o.(f{1}) = opts.(f{1}); end, end
rng(o.seed);
H = o.H; W = o.W; nP = o.nPages;
cyc = o.cycle; pos = mod(0:nP-1, sum(cyc)); blank = pos >= cyc(1);
areaUm2 = (H - 6) * (W - 6) * o.pxUm^2;
fOn = o.pBlinkOn / (o.pBlinkOn + o.pBlinkOff);             % share ON at blinking equilibrium
nTot = round(o.density * areaUm2 / fOn);                   % molecules alive, ON or blinked OFF
birth = nTot * fOn * o.pBleach;                            % arrivals per SPT page = bleaching losses

isNet = isequal(o.er, true) || isstruct(o.er);
net = []; S = [];
if isNet, [net, S] = network_(o, H, W); end

% molecules: x y D on alive id (network mode: also edge e, position u along it, angle th round the tubule)
M = newMols_(nTot, o, H, W, 0, net); nextId = nTot + 1;
M.on = rand(nTot,1) < fOn;

% smooth background: two fixed random fields mixed slowly, so it drifts over ~200 pages
[A, B] = deal(smoothField_(H, W), smoothField_(H, W));
stack = zeros(H, W, nP, 'uint16');
blankVal = uint16(o.offset + o.gain * o.bg);
rows = cell(nP, 1);
[cc, rr] = meshgrid(1:W, 1:H); %#ok<ASGLU>
for p = 1:nP
    nS = o.subSteps; dts = o.dtS / nS;
    xs = zeros(numel(M.x), nS); ys = xs;
    for s = 1:nS                                           % diffuse through the exposure
        if isNet
            M = netStep_(M, net, S, o, dts);
        else
            st = sqrt(2 * M.D * dts) / o.pxUm;
            M.x = M.x + st .* randn(size(M.x)); M.y = M.y + st .* randn(size(M.y));
            [M.x, M.y] = reflect_(M.x, M.y, H, W);
        end
        xs(:,s) = M.x; ys(:,s) = M.y;
    end
    if blank(p)
        stack(:,:,p) = blankVal;
        continue
    end
    ph = 2*pi*p/200;
    lam = o.bg + o.haze * max(-1, A*cos(ph) + B*sin(ph));
    on = find(M.on & M.alive);
    for k = on'
        for s = 1:nS
            [ix, iy, w] = spot_(xs(k,s), ys(k,s), o.sigmaPx, H, W);
            lam(iy, ix) = lam(iy, ix) + (o.photons * M.b(k) / nS) * w;
        end
    end
    e = max(0, lam + sqrt(lam) .* randn(H, W));            % shot noise (normal approximation, lam >> 1)
    stack(:,:,p) = uint16(max(0, round(o.offset + o.gain * e + o.readNoise * randn(H, W))));
    if ~isempty(on)
        Dnow = M.D(on); Dnow(M.state(on) == 1) = o.Dbound;
        rows{p} = [M.id(on), repmat(p, numel(on), 1), mean(xs(on,:), 2), mean(ys(on,:), 2), Dnow, ...
                   M.state(on), M.site(on), M.e(on), M.u(on)];
    end
    % photophysics on the illuminated frames only
    a = M.alive;
    off = a & M.on & rand(size(a)) < o.pBlinkOff;
    onAgain = a & ~M.on & rand(size(a)) < o.pBlinkOn;
    M.on(off) = false; M.on(onAgain) = true;
    bl = a & M.on & rand(size(a)) < o.pBleach;
    M.alive(bl) = false;
    nb = poissrnd_(birth);
    if nb > 0
        N = newMols_(nb, o, H, W, nextId - 1, net); nextId = nextId + nb;
        for f = fieldnames(N)', M.(f{1}) = [M.(f{1}); N.(f{1})]; end
    end
    if mod(p, 50) == 0                                     % drop the bleached, keep arrays small
        k = M.alive; for f = fieldnames(M)', M.(f{1}) = M.(f{1})(k); end
    end
end
R = vertcat(rows{:});
if isempty(R), R = zeros(0, 9); end
truth = array2table(R, 'VariableNames', {'id','page','x','y','D','state','site','edge','u'});
info = struct('blank', blank, 'pxUm', o.pxUm, 'dtS', o.dtS, 'opts', o);
if isNet
    info.erMask = net.mask; info.mitoMask = net.mito; info.sites = S.table;
    info.net = struct('nodes', net.nodes, 'edges', net.edges, 'len', net.len);
end
end

% -------------------------------------------------------------------------------------------------
function o = defaults_()
o = struct('H',128, 'W',128, 'nPages',420, 'cycle',[19 2], 'pxUm',0.1019, 'dtS',0.012, ...
    'density',0.4, 'D',[0.1 0.5 1.5], 'pD',[0.3 0.6 0.1], 'sigmaPx',1.0, 'photons',400, 'bg',50, ...
    'haze',10, 'brightCV',0.35, 'offset',100, 'gain',1, 'readNoise',2, 'pBlinkOff',0.03, 'pBlinkOn',0.3, ...
    'pBleach',0.01, 'subSteps',5, 'seed',1, 'er',false, 'edgeUm',1.2, 'dilute',0.1, 'tubeRadiusUm',0.05, ...
    'maskHalfPx',1, 'sites',0, 'siteUm',0.15, 'Dbound',0.02, 'kOn',30, 'kOff',3);
end

function M = newMols_(n, o, H, W, id0, net)
c = cumsum(o.pD(:)') / sum(o.pD);
k = arrayfun(@(u) find(u <= c, 1), rand(n,1));
M = struct('x', 4 + (W - 7) * rand(n,1), 'y', 4 + (H - 7) * rand(n,1), 'D', reshape(o.D(k), [], 1), ...
           'on', true(n,1), 'alive', true(n,1), 'id', (id0 + (1:n))', 'b', exp(o.brightCV * randn(n,1)), ...
           'state', zeros(n,1), 'site', zeros(n,1), 'e', zeros(n,1), 'u', zeros(n,1), 'th', zeros(n,1));
if ~isempty(net)                                           % anywhere on the network, by length
    cl = cumsum(net.len) / sum(net.len);
    M.e = arrayfun(@(r) find(r <= cl, 1), rand(n,1));
    M.u = rand(n,1) .* net.len(M.e);
    M.th = 2 * pi * rand(n,1);
    [M.x, M.y] = netXY_(M, net, o);
end
end

% ------------------------------------------------------------------------------------------------
function [net, S] = network_(o, H, W)
% A random tubular network: the Voronoi edges of a jittered triangular lattice (a honeycomb, every
% junction three-way), cut to the field, with a share of the edges removed while it stays connected.
a = sqrt(3) * o.edgeUm / o.pxUm;                          % seed spacing for that edge length, px
[gx, gy] = meshgrid(-2*a:a:W + 2*a, -2*a:a*sqrt(3)/2:H + 2*a);
gx(2:2:end, :) = gx(2:2:end, :) + a/2;
sx = gx(:) + 0.15 * a * randn(numel(gx), 1); sy = gy(:) + 0.15 * a * randn(numel(gy), 1);
[vx, vy] = voronoi(sx, sy);
in = all(vx > 6 & vx < W - 5, 1) & all(vy > 6 & vy < H - 5, 1);
vx = vx(:, in); vy = vy(:, in);
[nodes, ~, ic] = unique(round([vx(:) vy(:)] * 1e4) / 1e4, 'rows');
edges = reshape(ic, 2, [])';
edges = unique(sort(edges(edges(:,1) ~= edges(:,2), :), 2), 'rows');
G = graph(edges(:,1), edges(:,2), [], size(nodes, 1));
cc = conncomp(G); big = mode(cc);                          % the largest connected piece
edges = edges(cc(edges(:,1)) == big, :);
nDrop = round(o.dilute * size(edges, 1));
for e = randperm(size(edges, 1))
    if nDrop == 0, break; end
    keep = true(size(edges, 1), 1); keep(e) = false;
    if any(edges(e, 1) == 0), continue; end
    used = unique(edges(keep & edges(:,1) > 0, :));
    Gt = graph(edges(keep & edges(:,1) > 0, 1), edges(keep & edges(:,1) > 0, 2), [], size(nodes, 1));
    ct = conncomp(Gt);
    if isscalar(unique(ct(used))) && all(ismember(edges(e,:), used))   % still one piece, no node orphaned
        edges(e, :) = 0; nDrop = nDrop - 1;
    end
end
edges = edges(edges(:,1) > 0, :);
[used, ~, ic] = unique(edges(:)); nodes = nodes(used, :); edges = reshape(ic, [], 2);
len = hypot(nodes(edges(:,1),1) - nodes(edges(:,2),1), nodes(edges(:,1),2) - nodes(edges(:,2),2));
adj = cell(size(nodes, 1), 1);
for e = 1:size(edges, 1), adj{edges(e,1)}(end+1) = e; adj{edges(e,2)}(end+1) = e; end
mask = false(H, W);
for e = 1:size(edges, 1)
    t = linspace(0, 1, ceil(4 * len(e)) + 2)';
    P = nodes(edges(e,1), :) + t .* (nodes(edges(e,2), :) - nodes(edges(e,1), :));
    mask(sub2ind([H W], round(P(:,2)), round(P(:,1)))) = true;
end
if o.maskHalfPx > 0, mask = imdilate(mask, strel('disk', o.maskHalfPx)); end
net = struct('nodes', nodes, 'edges', edges, 'len', len, 'adj', {adj}, 'mask', mask, 'mito', false(H, W));

% contact sites: a stretch of tubule, clear of the junctions, with a mitochondrion (a disc) beside it
h = o.siteUm / o.pxUm;
ok = find(len >= 2 * h + 6);
k = ok(randperm(numel(ok), min(o.sites, numel(ok))));
S = struct('e', k(:), 'u', zeros(numel(k), 1), 'h', h, 'table', table());
x = zeros(numel(k), 1); y = x;
[cc, rr] = meshgrid(1:W, 1:H);
for i = 1:numel(k)
    e = k(i); S.u(i) = h + 3 + rand * (len(e) - 2 * h - 6);
    d = (nodes(edges(e,2), :) - nodes(edges(e,1), :)) / len(e);
    p = nodes(edges(e,1), :) + S.u(i) * d;
    x(i) = p(1); y(i) = p(2);
    c = p + (0.35 / o.pxUm + o.maskHalfPx) * [-d(2) d(1)];   % mito centre, to one side of the tubule
    net.mito = net.mito | hypot(cc - c(1), rr - c(2)) <= 0.3 / o.pxUm;
end
S.table = table(x, y, S.e, S.u, repmat(h, numel(k), 1), 'VariableNames', {'x','y','edge','u','halfPx'});
if o.sites > numel(k)
    warning('spt_simulate:sites', 'only %d of %d contact sites fit on the network', numel(k), o.sites);
end
end

function M = netStep_(M, net, S, o, dts)
% One sub-step of diffusion along the network (Sun et al. 2022, Appendix 1): a 1-D Gaussian step
% along the molecule's tubule; if it runs past a junction, or - with the Brownian-bridge probability
% exp(-x0*x/(D*dt)) - reached the nearer junction and came back, it continues the same distance
% from the junction along any of the tubules meeting there, each as likely as the others.
n = numel(M.x); if n == 0, return; end
if ~isempty(S.e)                                           % bind inside a site, let go at kOff
    [tf, k] = ismember(M.e, S.e);
    inS = zeros(n, 1); inS(tf) = k(tf);
    inS(tf) = inS(tf) .* (abs(M.u(tf) - S.u(k(tf))) <= S.h);
    bind = M.state == 0 & inS > 0 & rand(n,1) < o.kOn * dts;
    unb = M.state == 1 & rand(n,1) < o.kOff * dts;
    M.state(bind) = 1; M.site(bind) = inS(bind);
    M.state(unb) = 0; M.site(unb) = 0;
end
b = M.state == 1;
Deff = M.D; Deff(b) = o.Dbound;
v = 2 * Deff * dts / o.pxUm^2;                             % step variance along the tubule, px^2
L = net.len(M.e);
u1 = M.u + sqrt(v) .* randn(n, 1);
if any(b), c = S.u(M.site(b)); u1(b) = min(max(u1(b), c - S.h), c + S.h); end   % bound: stays in its site
nearA = M.u <= L - M.u;                                    % nearer junction is the edge's first node
a0 = min(M.u, L - M.u); a1 = u1; a1(~nearA) = L(~nearA) - u1(~nearA);
in = u1 >= 0 & u1 <= L;
back = in & ~b & rand(n,1) < exp(-2 * a0 .* a1 ./ v);     % touched the junction and came back
M.u = u1;
for i = find(~in | back)'
    e = M.e(i);
    if back(i), nd = net.edges(e, 2 - nearA(i)); r = a1(i);
    elseif u1(i) < 0, nd = net.edges(e, 1); r = -u1(i);
    else, nd = net.edges(e, 2); r = u1(i) - L(i);
    end
    while true
        ed = net.adj{nd}; e = ed(randi(numel(ed)));
        if r <= net.len(e), break; end
        r = r - net.len(e); nd = sum(net.edges(e, :)) - nd;  % ran the whole tubule: on to its far junction
    end
    M.e(i) = e;
    if net.edges(e, 1) == nd, M.u(i) = r; else, M.u(i) = net.len(e) - r; end
end
M.th = M.th + sqrt(2 * Deff * dts) / max(o.tubeRadiusUm, eps) .* randn(n, 1);   % round the tubule
[M.x, M.y] = netXY_(M, net, o);
end

function [x, y] = netXY_(M, net, o)
A = net.nodes(net.edges(M.e, 1), :); B = net.nodes(net.edges(M.e, 2), :);
d = (B - A) ./ net.len(M.e);
off = (o.tubeRadiusUm / o.pxUm) * cos(M.th);               % seen from above: across the tubule
x = A(:,1) + M.u .* d(:,1) - off .* d(:,2);
y = A(:,2) + M.u .* d(:,2) + off .* d(:,1);
end

function [x, y] = reflect_(x, y, H, W)
lo = 3; hiX = W - 2; hiY = H - 2;                          % keep spots a few px inside the frame
x(x < lo) = 2*lo - x(x < lo); x(x > hiX) = 2*hiX - x(x > hiX);
y(y < lo) = 2*lo - y(y < lo); y(y > hiY) = 2*hiY - y(y > hiY);
x = min(max(x, lo), hiX); y = min(max(y, lo), hiY);
end

function [ix, iy, w] = spot_(x, y, s, H, W)
% pixel-integrated Gaussian around (x, y); pixel c spans [c - 0.5, c + 0.5]
r = ceil(4 * s) + 1;
ix = max(1, floor(x) - r):min(W, ceil(x) + r);
iy = max(1, floor(y) - r):min(H, ceil(y) + r);
k = sqrt(2) * s;
gx = 0.5 * (erf((ix + 0.5 - x) / k) - erf((ix - 0.5 - x) / k));
gy = 0.5 * (erf((iy + 0.5 - y) / k) - erf((iy - 0.5 - y) / k));
w = gy(:) * gx;
end

function F = smoothField_(H, W)
F = imgaussfilt(randn(H, W), 10);
F = F / max(std(F(:)), eps);
end

function n = poissrnd_(lam)
% Poisson count without the Statistics Toolbox (Knuth; lam here is a few per page)
L = exp(-lam); n = 0; p = rand;
while p > L, n = n + 1; p = p * rand; end
end
