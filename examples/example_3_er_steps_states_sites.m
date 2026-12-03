%% EXAMPLE 3 - Molecules on the ER: steps along the ER, diffusive states, and contact sites
%
% Molecules in the ER membrane move ALONG the ER's tubules, and at a contact site with a
% mitochondrion they can be held for a while. This example simulates exactly that, then:
%   - measures each step along the ER instead of as a straight line,
%   - finds where each molecule changes speed, and sorts the pieces into slow and fast states,
%   - finds the contact sites from where molecules are held, and checks them against the truth.
% Run it ONE SECTION AT A TIME. About a minute in all.
%
% Before the first run in a MATLAB session:
%     addpath('/path/to/SPTinMatlab'); spt_setup

%% 1. Simulate molecules on an ER network, with 8 contact sites where they bind
opts = struct('er', true, ...             % move along an ER network
              'sites', 8, ...             % 8 contact sites
              'kOff', 3, ...              % a bound molecule lets go after 1/3 s on average
              'Dbound', 0.02, ...         % and moves at D = 0.02 um^2/s while bound
              'D', 1.0, 'pD', 1, ...      % free molecules: D = 1 um^2/s along the tubules
              'density', 0.2, 'nPages', 1260, 'cycle', [1260 0], 'seed', 5);
[movie, truth, info] = spt_simulate(opts);
px = info.pxUm; dt = info.dtS; nFrames = size(movie, 3);
figure; imagesc(info.erMask + 2 * info.mitoMask); axis image; hold on
plot(info.sites.x, info.sites.y, 'r+', 'MarkerSize', 14, 'LineWidth', 2); hold off
title('ER (light), mitochondria (bright), true contact sites (+)')
fprintf('%.0f%% of the time a molecule is bound\n', 100 * mean(truth.state == 1));

%% 2. Detect, and link along the ER
dets = cell(1, nFrames);
for t = 1:nFrames
    dets{t} = spt_detect(double(movie(:, :, t)), 0.5, px, 13);
end
erMasks = repmat({info.erMask}, 1, nFrames);       % the same ER in every frame (it does not move here)
tracks = spt_track_mc(dets, px, dt, struct('linkUm', 0.8, 'maxGap', 2, ...
                                           'geodesic', true, 'supports', {erMasks}));
tracks = tracks(cellfun(@(t) size(t, 1) >= 10, tracks));   % keep tracks of 10+ spots
fprintf('%d tracks of 10+ spots\n', numel(tracks));

%% 3. Step lengths along the ER
% A free molecule here moves in ONE dimension, along a tubule. Its mean squared step is
% 2*D*dt (plus noise), not the 4*D*dt of free 2-D diffusion. Measured as straight lines and put
% through the usual 2-D formula, D comes out about half the true value.
G = spt_geo_steps(tracks, info.erMask, px);
disp(G.text)
straight = vertcat(G.euclidUm{:});                 % all steps of all tracks, one long column
alongER  = vertcat(G.stepUm{:});
dim      = vertcat(G.dim{:});                      % 1 = along a tubule, 2 = not
ok = isfinite(alongER);
sig = 0.03;                                        % localization error, um
blurFix = 1 / (1 - 1/3);                           % positions are averages over the exposure
D2 = (mean(straight(ok).^2) - 4*sig^2) / (4*dt) * blurFix;
D1 = (mean(alongER(ok).^2 ./ dim(ok)) - 2*sig^2) / (2*dt) * blurFix;
fprintf('D, true 1.0 for free molecules (all molecules here, bound ones included):\n');
fprintf('   straight steps, 2-D formula  %.2f um^2/s\n   along the ER, 1-D formula     %.2f um^2/s\n', D2, D1);

%% 4. Where does each molecule change speed? Diffusive states
% spt_step_states cuts each track where its step size changes, then sorts the pieces into states.
tau = cellfun(@(t) diff(t(:, 1)) * dt, tracks, 'UniformOutput', false);   % time of each step
S = spt_step_states(G.stepUm, tau, G.dim, struct('sigmaUm', sig, 'blur', 1));
disp(S.text)
disp(S.states)       % D of each state (slowest first), share of time, mean time in it (dwellS)
% One track that changes state, drawn over time:
k = find(cellfun(@numel, S.cp) > 0, 1);
if ~isempty(k)
    figure; stairs((1:numel(S.D{k})) * dt, S.D{k}, 'LineWidth', 1.5); set(gca, 'YScale', 'log')
    xlabel('time along the track (s)'); ylabel('D of the current state (um^2/s)')
    title(sprintf('track %d: %d change(s) of state', k, numel(S.cp{k})))
end

%% 5. Contact sites from where molecules are HELD
% The analysis tools use a "TrackStruct": T.matrix is (localizations x tracks x 3), the third
% dimension being frame, x (um) and y (um); unused rows are NaN. Build one from our tracks:
n = cellfun(@(t) size(t, 1), tracks);
T = struct('matrix', nan(max(n), numel(tracks), 3), 'frameInterval', dt);
for k = 1:numel(tracks)
    T.matrix(1:n(k), k, :) = reshape([tracks{k}(:, 1) - 1, tracks{k}(:, 2) * px, tracks{k}(:, 3) * px], [], 1, 3);
end
T = spt_track_states(T, struct('sigmaUm', sig));     % adds states and confinement per localization
[sites, episodes] = cs_confine_sites(T);             % episodes of being held -> sites
fprintf('%d confinement episodes, %d sites (sites need 2+ different tracks)\n', height(episodes), height(sites));
disp(sites(:, {'x', 'y', 'nTracks', 'lifeS', 'dwellS'}))

%% 6. Did it find the real sites?
trueXY = [info.sites.x, info.sites.y] * px;          % true sites, um
d = hypot(sites.x - trueXY(:, 1)', sites.y - trueXY(:, 2)');   % distance from each found to each true site
found = min(d, [], 1) <= 0.3;                        % a true site counts as found within 0.3 um
fprintf('%d of %d true sites found; %d found sites are not near a true one\n', ...
    nnz(found), numel(found), nnz(min(d, [], 2) > 0.3));
figure; imagesc(info.erMask); axis image; colormap gray; hold on
plot(trueXY(:, 1) / px, trueXY(:, 2) / px, 'g+', 'MarkerSize', 16, 'LineWidth', 2)
plot(sites.x / px, sites.y / px, 'ro', 'MarkerSize', 12, 'LineWidth', 2); hold off
legend({'true site', 'found site'}); title('contact sites')
