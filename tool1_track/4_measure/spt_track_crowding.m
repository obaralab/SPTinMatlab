function [crowd, nb] = spt_track_crowding(C, rUm)
%SPT_TRACK_CROWDING  How crowded each track was: mean other detections within rUm, same frame.
%
%   crowd = spt_track_crowding(C, rUm)        C from spt_filter_read
%
% The same measure as the curation viewer's "local density" with Statistic = mean (Tool 2,
% track_viewer): every detection in the frame counts as a neighbour, tracked or not, and the radius
% is independent of the linking distance. So a value set here means the same thing there.
% crowd : per track (aligned with C.trackId).   nb : per row of C.spots, its neighbour count.
S = C.spots; V = S.Properties.VariableNames;
F = double(S.FRAME); X = double(S.X_um); Y = double(S.Y_um);
nb = zeros(height(S), 1);
ok = isfinite(F) & isfinite(X) & isfinite(Y);
[fs, of] = sort(F(ok)); idx = find(ok); idx = idx(of);
brk = [0; find(diff(fs) ~= 0); numel(fs)];
for b = 1:numel(brk) - 1
    i = idx(brk(b) + 1:brk(b + 1));
    if numel(i) < 2, continue; end
    nb(i) = sum(hypot(X(i) - X(i)', Y(i) - Y(i)') <= rUm, 2) - 1;
end
crowd = cellfun(@(r) mean(nb(r)), C.rows);
if isempty(V), crowd = zeros(0, 1); end
end
