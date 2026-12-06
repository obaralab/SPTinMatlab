function keys = spt_pair_keys(Tracks)
%SPT_PAIR_KEYS  The other colours a build carries a partner distance to: what a channel list can offer.
%
% IN PLAIN WORDS
%   spt_pair_build gives each colour of a two-colour cell its distance to the other colour, stored
%   under the other colour's key (dist.<key>, with pairing.<key> saying how). This lists those keys.
%   A cell paired without a recorded registration has the key in pairing (with the reason) but no
%   distance, so it offers nothing. The app uses this to offer the other colour wherever it offers
%   an organelle: the engagement zone and the QC "near" filter.
%
% HOW TO CALL IT
%   keys = spt_pair_keys(Tracks)      over every element, sorted; {} for a one-colour build
%   keys = spt_pair_keys(Tracks(k))   one element
%
% EXAMPLE
%   spt_pair_keys(Tracks)             % {'ch1', 'ch2'}: each colour's distance to the other
keys = {};
if ~isstruct(Tracks) || ~isfield(Tracks, 'pairing'), return; end
for k = 1:numel(Tracks)
    p = Tracks(k).pairing;
    if ~isstruct(p) || ~isscalar(p), continue; end
    f = fieldnames(p)';
    keys = union(keys, f(cellfun(@(q) cs_channel_has(Tracks(k), q), f)));
end
keys = reshape(keys, 1, []);
end
