function [Tracks, info] = spt_pair_build(Tracks, projectDir, opts)
%SPT_PAIR_BUILD  Give each colour of a two-colour cell its distance to the other colour(s).
%
% IN PLAIN WORDS
%   Tool 1 tracks each colour on its own and names its files <cell>__<colour>, so a build holds the
%   two colours of one cell as two elements. This finds them (same <cell>, different colour), looks
%   up how the colours were registered for that cell, and runs spt_partner_distance both ways: the
%   ch1 element gets dist.ch2, the ch2 element gets dist.ch1. TrackImporter_direct calls it at the
%   end of every build; on a single-colour project it does nothing.
%
% HOW TO CALL IT
%   [Tracks, info] = spt_pair_build(Tracks, projectDir)
%   [Tracks, info] = spt_pair_build(Tracks, projectDir, opts)    opts go to spt_partner_distance
%   projectDir   the project folder or a folder in it (tracks/): where channel_registration.json is
%
% NO REGISTRATION, NO DISTANCE. A cell whose colours have no registration recorded (none for the
% cell, no project default) gets Tracks(k).pairing.<partner> = struct('ok', false, 'why', ...) and no
% dist.<partner>, and info.missingRegistration lists it — the build goes on. opts.assumeRegistered
% = true computes them anyway and says so in every record.
%
% OUTPUT info
%   .pairs                one row per direction: .cell .self .partner .ok .why .text
%   .missingRegistration  the cells skipped for want of a registration
%   .registrationFile     the file read ('' if none)
%   .text                 one line for a status bar
if nargin < 2, projectDir = ''; end
if nargin < 3 || ~isstruct(opts), opts = struct(); end
info = struct('pairs', struct('cell', {}, 'self', {}, 'partner', {}, 'ok', {}, 'why', {}, 'text', {}), ...
    'missingRegistration', {{}}, 'registrationFile', '', 'text', '');
if isempty(Tracks), return; end
if ~isfield(Tracks, 'pairing'), [Tracks.pairing] = deal(struct()); end

[~, cellOf, keyOf] = spt_pair_cells(Tracks);         % <cell>__<key>, the key in timeBase.channel
cells = unique(cellOf(~cellfun(@isempty, cellOf)), 'stable');
if isempty(cells), return; end

R = spt_channel_registration('load', projectDir);
info.registrationFile = R.file;
assume = isfield(opts, 'assumeRegistered') && isequal(opts.assumeRegistered, true);
for c = 1:numel(cells)
    ks = find(strcmp(cellOf, cells{c}));
    if numel(ks) < 2, continue; end
    rec = spt_channel_registration('get', R, cells{c});
    if isempty(rec) && ~assume, info.missingRegistration{end+1} = cells{c}; end
    for a = ks
        for b = ks
            if a == b, continue; end
            pr = struct('cell', cells{c}, 'self', keyOf{a}, 'partner', keyOf{b}, 'ok', false, 'why', '', 'text', '');
            if isempty(rec) && ~assume
                pr.why = sprintf('%s: no registration recorded between %s and %s', cells{c}, keyOf{a}, keyOf{b});
            else
                try
                    [Tracks(a), P] = spt_partner_distance(Tracks(a), Tracks(b), rec, opts);
                    pr.ok = true; pr.text = P.text;
                catch ME
                    pr.why = sprintf('%s, %s to %s: %s', cells{c}, keyOf{a}, keyOf{b}, ME.message);
                end
            end
            if ~pr.ok, Tracks(a).pairing.(keyOf{b}) = struct('ok', false, 'why', pr.why); end
            info.pairs(end+1) = pr;
        end
    end
end
nOk = nnz([info.pairs.ok]);
info.text = sprintf('%d two-colour cell(s): partner distances for %d of %d directions', ...
    numel(unique({info.pairs.cell})), nOk, numel(info.pairs));
if ~isempty(info.missingRegistration)
    info.text = sprintf(['%s. %d cell(s) have no registration recorded (%s), so they have none: ' ...
        'record one in channel_registration.json with spt_channel_registration (''fromLog'' for a ' ...
        'RingTIRF split log, ''translation'', ''fit'' from bead pairs, or ''assumed'').'], info.text, ...
        numel(info.missingRegistration), strjoin(info.missingRegistration, ', '));
end
end
