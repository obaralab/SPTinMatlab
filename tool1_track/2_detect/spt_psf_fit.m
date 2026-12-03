function F = spt_psf_fit(img, xy, opts)
%SPT_PSF_FIT  Gaussian fit of each spot, one spot or two, all spots of a frame at once.
%
%   F = spt_psf_fit(img, xy)                                       one Gaussian, free width
%   F = spt_psf_fit(img, xy, struct('model', 2, 'sigma', 1.0))     two Gaussians of fixed width
%
% ONE SPOT: b + A exp(-((u-x)^2 + (v-y)^2) / (2 s^2)) on a (2*half+1)^2 window, Levenberg-Marquardt,
% every spot of the frame solved together (pagemldivide). Gives a position better than the 5x5
% centroid (no pull from a neighbour's tail, no bias from an uneven background) and the spot's WIDTH:
% one molecule has the microscope's width; two molecules closer than the detector can separate make a
% wider, longer blob.
%
% TWO SPOTS: b + A1 g(x1,y1) + A2 g(x2,y2) with both widths fixed at the microscope's (opts.sigma).
% Started on the blob's long axis: two spots d apart along it add d^2/4 to the second moment along
% that axis, so d = 2 sqrt(var_major - sigma^2) where the window's moments allow it.
%
% INPUT
%   img  : the frame (double)
%   xy   : Nx2 starting positions, 1-based px (pixel centres at integers)
%   opts : .model 1 | 2        [1]
%          .half  window half-width, px   [3 for model 1, 4 for model 2]
%          .sigma width: start (model 1) or fixed (model 2), px   [1.0]
%          .iters LM iterations   [15]
% OUTPUT  (NaN rows where a window does not fit in the frame or the fit fails)
%   model 1: F Nx7 = [x y A b s rss npx]
%   model 2: F Nx9 = [x1 y1 A1 x2 y2 A2 b rss npx]
if nargin < 3 || ~isstruct(opts), opts = struct(); end
model = getf(opts, 'model', 1);
half = getf(opts, 'half', 3 + (model == 2));
sig = getf(opts, 'sigma', 1.0); iters = getf(opts, 'iters', 15);
[H, W] = size(img);
N = size(xy, 1);
if model == 1, F = nan(N, 7); else, F = nan(N, 9); end
if N == 0, return; end
cx = round(xy(:,1)); cy = round(xy(:,2));
ok = cx > half & cx <= W - half & cy > half & cy <= H - half;
idx = find(ok);
if isempty(idx), return; end
[ou, ov] = meshgrid(-half:half, -half:half); ou = ou(:)'; ov = ov(:)';
P = numel(ou); n = numel(idx);
U = cx(idx) + ou; V = cy(idx) + ov;                         % n x P pixel coordinates
Z = img(sub2ind([H W], V, U));                              % n x P values
b0 = prctile(Z, 20, 2); A0 = max(max(Z, [], 2) - b0, eps);
if model == 1
    p = [xy(idx,1), xy(idx,2), A0, b0, repmat(sig, n, 1)];
    fun = @model1_;
    lo = [-Inf -Inf 0 -Inf 0.4]; hi = [Inf Inf Inf Inf 4];
else
    p = start2_(Z, U, V, b0, A0, sig, xy(idx,:));
    fun = @(p, U, V) model2_(p, U, V, sig);
    lo = [-Inf -Inf 0 -Inf -Inf -Inf 0]; hi = Inf(1, 7);         % p = [x1 y1 A1 b x2 y2 A2]: amplitudes >= 0
end
lam = 1e-2 * ones(n, 1);
[f, J] = fun(p, U, V); r = Z - f; rss = sum(r.^2, 2);
k = size(p, 2);
for it = 1:iters
    Jt = permute(J, [3 2 1]);                               % k x P x n
    JtJ = pagemtimes(Jt, permute(J, [2 3 1]));               % k x k x n
    g = pagemtimes(Jt, permute(r, [2 3 1]));                 % k x 1 x n
    D = JtJ .* eye(k);
    Aaug = JtJ + reshape(lam, 1, 1, n) .* (D + 1e-9 * eye(k));
    dp = squeeze(pagemldivide(Aaug, g))'; if n == 1, dp = dp(:)'; end
    pn = min(max(p + dp, lo), hi);
    [fn, Jn] = fun(pn, U, V); rn = Z - fn; rssn = sum(rn.^2, 2);
    better = rssn < rss & all(isfinite(pn), 2);
    p(better,:) = pn(better,:); J(better,:,:) = Jn(better,:,:); r(better,:) = rn(better,:); rss(better) = rssn(better);
    lam(better) = lam(better) / 3; lam(~better) = lam(~better) * 5;
end
if model == 1
    bad = hypot(p(:,1) - xy(idx,1), p(:,2) - xy(idx,2)) > half;    % ran off the spot
    p(bad, :) = NaN;
    F(idx, :) = [p, rss, repmat(P, n, 1)];
else
    F(idx, :) = [p(:,[1 2 3 5 6 7 4]), rss, repmat(P, n, 1)];
end
end

% -------------------------------------------------------------------------------------------------
function [f, J] = model1_(p, U, V)
x = p(:,1); y = p(:,2); A = p(:,3); b = p(:,4); s = p(:,5);
du = U - x; dv = V - y; q = du.^2 + dv.^2;
g = exp(-q ./ (2 * s.^2));
f = b + A .* g;
J = cat(3, A .* g .* du ./ s.^2, A .* g .* dv ./ s.^2, g, ones(size(g)), A .* g .* q ./ s.^3);
end

function [f, J] = model2_(p, U, V, s)
% p = [x1 y1 A1 b x2 y2 A2]
x1 = p(:,1); y1 = p(:,2); A1 = p(:,3); b = p(:,4); x2 = p(:,5); y2 = p(:,6); A2 = p(:,7);
d1u = U - x1; d1v = V - y1; g1 = exp(-(d1u.^2 + d1v.^2) / (2 * s^2));
d2u = U - x2; d2v = V - y2; g2 = exp(-(d2u.^2 + d2v.^2) / (2 * s^2));
f = b + A1 .* g1 + A2 .* g2;
J = cat(3, A1 .* g1 .* d1u / s^2, A1 .* g1 .* d1v / s^2, g1, ones(size(g1)), ...
           A2 .* g2 .* d2u / s^2, A2 .* g2 .* d2v / s^2, g2);
end

function p = start2_(Z, U, V, b0, A0, s, xy)
% two starts on the blob's long axis, from its second moments
w = max(Z - b0, 0); sw = max(sum(w, 2), eps);
mx = sum(w .* U, 2) ./ sw; my = sum(w .* V, 2) ./ sw;
cxx = sum(w .* (U - mx).^2, 2) ./ sw; cyy = sum(w .* (V - my).^2, 2) ./ sw; cxy = sum(w .* (U - mx) .* (V - my), 2) ./ sw;
tr = cxx + cyy; dt = sqrt(max((cxx - cyy).^2 / 4 + cxy.^2, 0));
lmaj = tr / 2 + dt;
th = 0.5 * atan2(2 * cxy, cxx - cyy);
d = 2 * sqrt(max(lmaj - s^2, 0.25));                          % at least 1 px apart to start
ex = cos(th); ey = sin(th);
mx(~isfinite(mx)) = xy(~isfinite(mx), 1); my(~isfinite(my)) = xy(~isfinite(my), 2);
p = [mx + ex .* d / 2, my + ey .* d / 2, A0 / 2, b0, mx - ex .* d / 2, my - ey .* d / 2, A0 / 2];
end

function v = getf(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
