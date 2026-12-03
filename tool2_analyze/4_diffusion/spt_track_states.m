function T = spt_track_states(T, opts)
%SPT_TRACK_STATES  Add diffusive states and confinement, per localization, to one cell's TrackStruct.
%
% IN PLAIN WORDS
%   Adds two things to a cell's TrackStruct, for every localization: which diffusive state the
%   molecule is in (spt_step_states) and how CONFINED it is (whether it gets anywhere: 1 = free,
%   near 0 = held in place).
%
% HOW TO CALL IT
%   T = spt_track_states(T)
%
% EXAMPLE
%   T = spt_track_states(Tracks(1));
%   imagesc(T.state)       % the state of every localization (rows) of every track (columns)
%
% -------------------------------------------------------------------------------------------------
% DETAILS: the inputs and outputs in full, and why it works the way it does
% -------------------------------------------------------------------------------------------------
%   T = spt_track_states(T)
%   T = spt_track_states(T, struct('steps', 'er', 'K', 2))
%
% Two different things a molecule at a contact site can show, measured separately because on real
% VAPB tracks they are only weakly related (Obara dataset: bound vs not, AUC 0.60 for step size,
% 0.77 for confinement):
%   STATE        how big its steps are: spt_step_states on this cell's tracks - D at every step,
%                changepoints, a K-state assignment.
%   CONFINEMENT  whether it gets anywhere: MSD(lag) / (lag * MSD(1)) in a window round each
%                localization. 1 = free diffusion; 1/lag = going nowhere; in between = held in a
%                region. Straight-line positions on purpose: confinement is about place.
%
% opts: .steps 'straight' (default) | 'er' (T.geoStep / T.geoDim from an ER-geodesic Tool 1 run)
%       .dt (default T.frameInterval), .sigmaUm [0.03], .K, .maxK, .minSeg, .penalty, .blur -> spt_step_states
%       .confLag [8], .confWin [24]  (steps)
% ADDS (all [nF x nT], aligned with T.matrix; a localization takes the step INTO it, the first the step out):
%   T.stateD     D of the stretch it is in, um^2/s        T.state     its state, 1 = slowest, 0 = none
%   T.stateCp    logical: a new state begins here          T.confRatio the confinement ratio (NaN near
%   T.stateInfo  .states (table) .K .text .opts .steps                 the ends of short tracks)
if nargin < 2 || ~isstruct(opts), opts = struct(); end
dt = gf(opts, 'dt', gf(T, 'frameInterval', 0.02));
lag = gf(opts, 'confLag', 8); win = gf(opts, 'confWin', 24);
useGeo = strcmpi(gf(opts, 'steps', 'straight'), 'er') && isfield(T, 'geoStep') && ~isempty(T.geoStep);
useT = isfield(T, 'tSec') && ~isempty(T.tSec);
M = T.matrix; [nF, nT, ~] = size(M);
step = cell(1, nT); tau = cell(1, nT); dim = cell(1, nT); rows = cell(1, nT);
T.confRatio = nan(nF, nT);
for j = 1:nT
    rr = find(isfinite(M(:, j, 2)) & isfinite(M(:, j, 3))); rows{j} = rr;
    if numel(rr) < 2, step{j} = zeros(0, 1); tau{j} = zeros(0, 1); dim{j} = zeros(0, 1); continue; end
    x = M(rr, j, 2); y = M(rr, j, 3); tc = M(rr, j, 1);
    step{j} = hypot(diff(x), diff(y)); dim{j} = 2 * ones(numel(rr) - 1, 1);
    if all(abs(tc - round(tc)) < 1e-6), tau{j} = diff(tc) * dt; else, tau{j} = diff(tc); end
    if useT, tr = diff(T.tSec(rr, j)); if all(isfinite(tr) & tr > 0), tau{j} = tr; end, end
    if useGeo
        gs = T.geoStep(rr(2:end), j); k = isfinite(gs);
        step{j}(k) = gs(k); dim{j}(k) = T.geoDim(rr(k_(k) + 1), j);
    end
    T.confRatio(rr, j) = conf_(x, y, lag, win);
end
so = struct('dtS', dt, 'sigmaUm', gf(opts, 'sigmaUm', 0.03));
for f = {'K', 'maxK', 'minSeg', 'penalty', 'blur', 'minRatio'}, if isfield(opts, f{1}), so.(f{1}) = opts.(f{1}); end, end
R = spt_step_states(step, tau, dim, so);
T.stateD = nan(nF, nT); T.state = zeros(nF, nT); T.stateCp = false(nF, nT);
for j = 1:nT
    rr = rows{j}; if numel(rr) < 2, continue; end
    T.stateD(rr, j) = R.D{j}([1 1:end]); T.state(rr, j) = R.state{j}([1 1:end]);
    T.stateCp(rr(R.cp{j} + 1), j) = true;
end
T.stateInfo = struct('states', R.states, 'K', R.K, 'text', R.text, 'opts', R.opts, 'steps', tern_(useGeo, 'er', 'straight'), ...
                     'confLag', lag, 'confWin', win);
end

function i = k_(k), i = find(k); end

function rho = conf_(x, y, lag, win)
% per localization: MSD(lag) / (lag * MSD(1)) over the steps within win/2 of it
n = numel(x); rho = nan(n, 1); h = floor(win / 2);
if n < lag + 6, return; end
s1 = diff(x).^2 + diff(y).^2; sl = (x(1+lag:end) - x(1:end-lag)).^2 + (y(1+lag:end) - y(1:end-lag)).^2;
for i = 1:n
    a = max(1, i - h); b = min(n - 1, i + h);
    if b - a < lag + 4, continue; end
    rho(i) = mean(sl(a:b - lag + 1)) / (lag * mean(s1(a:b)));
end
end

function v = gf(s, f, d), if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end, end
function y = tern_(c, a, b), if c, y = a; else, y = b; end, end
