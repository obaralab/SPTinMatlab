function cs_detect_centre_smoke()
%CS_DETECT_CENTRE_SMOKE  A site's centre sits on its density PEAK, not at the centre of mass of
%whatever shape the threshold happened to cut.
%
% THE DEFECT. cs_detect used regionprops' WeightedCentroid: the centre of mass of the whole
% above-threshold region. An ER contact site is rarely symmetric about its maximum — a bright core
% with a faint tail along the tubule is the normal shape — so the centroid slides down the tail.
% Measured across 120 detected sites on real data, the centre was a median of 20 nm from the local
% density peak but 180 nm at the 90th percentile, and on the mapped set 22% of sites had their
% centre more than half a site RADIUS away. Every distance this pipeline measures from "the centre"
% inherits that: r(t) in the dwell trace, the ellipse fit, the neighbourhood box.
%
% WHAT IS ASSERTED:
%   1. ON AN ASYMMETRIC SITE the centre lands on the peak, where a whole-region centroid does not.
%   2. ON A SYMMETRIC ONE the two agree — the fix must not move centres that were already right.
%   3. A REGION WITH TWO NEAR-EQUAL MAXIMA does not put the centre in the saddle between them.
%      The first version of this fix did exactly that, and measured WORSE than what it replaced.
%   4. CENTRES CLOSER THAN THE SMOOTHING ARE ONE SITE. A Gaussian-smoothed image cannot carry two
%      independent peaks nearer than its own sigma.
%
% Synthetic; reads nothing.

addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the toolkit's top folder (this test is in <tool>/tests)
spt_setup();                                                        % every tool, with its subfolders, on the MATLAB path
N = 200; sig = 6;
ctr = @(a,b) deal(a,b);

%% (1) a bright core with a long faint tail ---------------------------------------------------------
R = zeros(N);
R(100,100) = 400;                                   % the peak
R(100, 101:150) = 12;                               % a tail running right, far more total mass
[xy, dens, ~, st] = cs_detect(R, true(N), sig, 'relative', struct('relFrac',0.35,'minArea',3));
assert(~isempty(xy), 'the site should be detected at all');
[~, q] = max(dens(st(1).pixels));
[pkY, pkX] = ind2sub(size(dens), st(1).pixels(q));
dNew = hypot(xy(1,1)-pkX, xy(1,2)-pkY);

M = false(size(dens)); M(st(1).pixels) = true;
rpw = regionprops(M, dens, 'WeightedCentroid');
dOld = hypot(rpw(1).WeightedCentroid(1)-pkX, rpw(1).WeightedCentroid(2)-pkY);

fprintf('asymmetric site: centre is %.2f px from the peak (whole-region centroid: %.2f px)\n', dNew, dOld);
assert(dNew < 1.5, ...
    'the centre must sit on the peak of an asymmetric site, it is %.2f px away', dNew);
assert(dOld > dNew, ...
    ['and this must actually be an improvement — the whole-region centroid is %.2f px out, the ' ...
     'new centre %.2f px'], dOld, dNew);

%% (2) a symmetric site: nothing should move ---------------------------------------------------------
R2 = zeros(N); R2(100,100) = 400;
[xy2, d2, ~, s2] = cs_detect(R2, true(N), sig, 'relative', struct('relFrac',0.35,'minArea',3));
[~, q2] = max(d2(s2(1).pixels)); [py2, px2] = ind2sub(size(d2), s2(1).pixels(q2));
assert(hypot(xy2(1,1)-px2, xy2(1,2)-py2) < 0.6, ...
    'a symmetric site was already right and must not be moved');

%% (3) two near-equal maxima: not the saddle between them ---------------------------------------------
R3 = zeros(N);
R3(100, 90) = 400; R3(100, 110) = 390;              % 20 px apart, both bright
[xy3, d3, ~, s3] = cs_detect(R3, true(N), sig, 'relative', ...
    struct('relFrac',0.35,'minArea',3,'splitPeaks',false));   % force ONE region
assert(~isempty(xy3), 'the merged region should still be detected');
if size(xy3,1) == 1
    [~, q3] = max(d3(s3(1).pixels)); [py3, px3] = ind2sub(size(d3), s3(1).pixels(q3));
    dd = hypot(xy3(1,1)-px3, xy3(1,2)-py3);
    fprintf('two maxima in one region: centre is %.2f px from the stronger peak (saddle is ~10 px)\n', dd);
    assert(dd < 6, ...
        ['the centre must sit on ONE of the maxima, not in the saddle between them (%.2f px). ' ...
         'Taking every pixel above a fraction of the peak regardless of which lobe it is in is ' ...
         'what put it there, and measured worse than the centroid it replaced'], dd);
end

%% (4) centres closer than the smoothing are one site -------------------------------------------------
R4 = zeros(N); R4(100,100) = 400; R4(100,103) = 380;   % 3 px apart, sigma is 6
[xy4, ~, ~, ~] = cs_detect(R4, true(N), sig, 'relative', ...
    struct('relFrac',0.35,'minArea',3,'splitPeaks',true,'splitProminence',0.02));
assert(size(xy4,1) == 1, ...
    ['two maxima 3 px apart in a sigma=%g image are one feature, not two sites (got %d) — a ' ...
     'smoothed image cannot resolve peaks closer than its own sigma'], sig, size(xy4,1));

fprintf('\nDETECT-CENTRE SMOKE PASSED.\n');
end
