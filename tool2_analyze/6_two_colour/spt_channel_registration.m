function varargout = spt_channel_registration(mode, varargin)
%SPT_CHANNEL_REGISTRATION  How the two colours of a project were brought into register — recorded.
%
% IN PLAIN WORDS
%   Two colours go through different filters (often different halves of a camera or different
%   cameras), so the same molecule lands a little apart in each: typically 100-300 nm before any
%   correction. That is the size of the distances a partner analysis measures, so no partner distance
%   is computed until the project says how this was dealt with. This file is where it says so.
%
%   Four answers, each kept with its residual so it can be quoted in a figure legend:
%     upstream     done before tracking — RingTIRF's bead warp of far-red onto red plus its refined
%                  shift, say. Nothing is applied here; the record says what was done and how well.
%     translation  a shift of the moving colour, dx dy in um
%     affine       a 2x3 matrix from bead pairs (fitted by 'fit')
%     assumed      an explicit "taken as registered" with the reason. Allowed, and recorded in
%                  every output, so it can never be the silent default.
%
% HOW TO CALL IT
%   R   = spt_channel_registration('load', projectDir)    the project's record (R.default, R.cells)
%         spt_channel_registration('save', projectDir, R) writes <project>/channel_registration.json
%   rec = spt_channel_registration('get', R, cellName)    this cell's record, else the default ([] if
%                                                         neither)
%   R   = spt_channel_registration('set', R, rec)          make rec the project default
%   R   = spt_channel_registration('set', R, rec, cellName)    or this one cell's
%   rec = spt_channel_registration('upstream', opts)      opts: .method .residualNm .nPoints .source
%                                                               .reference .moving
%   rec = spt_channel_registration('fromLog', logPath)    'upstream', read from a RingTIRF
%                                                         split_register_nd2 log (<movie>_log.txt)
%   rec = spt_channel_registration('translation', dxUm, dyUm, residualNm)
%   [rec, fit] = spt_channel_registration('fit', fixedXY, movingXY, model)
%                                                         model 'translation' (default) | 'affine';
%                                                         points in um, one bead per row
%   rec = spt_channel_registration('assumed', why)
%   [x, y] = spt_channel_registration('apply', rec, x, y) the MOVING colour's coordinates in the
%                                                         reference colour's frame
%   inv = spt_channel_registration('inverse', rec)        the record the other way round: the
%                                                         reference colour onto the moving one (for
%                                                         drawing one colour in the other's movie)
%   s   = spt_channel_registration('text', rec)           one line for a legend
%
% THE RECORD (one shape for all four kinds)
%   .kind        'upstream' | 'translation' | 'affine' | 'assumed'
%   .reference   the colour the other is mapped onto ('' = not stated)
%   .moving      the colour that is moved ('' = not stated; a translation or affine needs it)
%   .A           2x3: x' = A(1,:) * [x; y; 1], y' = A(2,:) * [x; y; 1], in um. Identity for upstream
%                and assumed
%   .residualNm  how far apart a bead still is after the correction, RMS, nm. For a fit, the
%                leave-one-out error (each bead predicted from the others), which is the honest
%                number; NaN where nothing measured it
%   .nPoints     beads behind the fit or the residual (0 if none)
%   .method      in words
%   .source      the file it came from — the NAME only, never a folder
%   .made        when this record was made (yyyy-mm-dd)
%
% PER CELL OR PER PROJECT. A bead transform is one per day; a refined shift is one per movie. So a
% project has a default and may carry a record per cell, which wins for that cell.
%
% EXAMPLE
%   rec = spt_channel_registration('fromLog', fullfile(splitDir, '001_log.txt'));
%   R = spt_channel_registration('load', projectDir);
%   R = spt_channel_registration('set', R, rec, '001');
%   spt_channel_registration('save', projectDir, R);
%   disp(spt_channel_registration('text', rec))
%   %  upstream: poly2 bead warp (84 beads, 12.9 nm RMS leave-one-out) + refined shift (-0.01, +0.34) px
switch lower(char(mode))
    case 'load',        varargout{1} = load_(varargin{1});
    case 'save',        varargout{1} = save_(varargin{1}, varargin{2});
    case 'get',         varargout{1} = get_(varargin{:});
    case 'set',         varargout{1} = set_(varargin{:});
    case 'upstream',    varargout{1} = upstream_(varargin{:});
    case 'fromlog',     varargout{1} = fromLog_(varargin{1});
    case 'translation', varargout{1} = translation_(varargin{:});
    case 'fit',         [varargout{1}, varargout{2}] = fit_(varargin{:});
    case 'assumed',     varargout{1} = assumed_(varargin{:});
    case 'apply',       [varargout{1}, varargout{2}] = apply_(varargin{:});
    case 'inverse',     varargout{1} = inverse_(varargin{1});
    case 'text',        varargout{1} = text_(varargin{1});
    case 'empty',       varargout{1} = empty_();
    otherwise, error('spt_channel_registration:mode', 'Unknown mode "%s".', mode);
end
end

% =================================================================================================
function r = rec_(kind)
r = struct('kind', kind, 'reference', '', 'moving', '', 'A', [1 0 0; 0 1 0], 'residualNm', NaN, ...
    'nPoints', 0, 'method', '', 'source', '', 'made', char(datetime('now', 'Format', 'yyyy-MM-dd')));
end

function R = empty_()
R = struct('default', [], 'cells', {{}}, 'file', '');
end

function f = file_(projectDir)
f = fullfile(char(projectDir), 'channel_registration.json');
end

function R = load_(projectDir)
% The project folder, or a folder inside it (tracks/, analysis/), which is where a build runs from.
R = empty_();
if isempty(projectDir), return; end
f = file_(projectDir);
if ~isfile(f), f = file_(fileparts(char(projectDir))); end
if ~isfile(f), return; end
try
    raw = jsondecode(fileread(f));
catch ME
    error('spt_channel_registration:badJson', '%s is not readable JSON: %s', f, ME.message);
end
R.file = f;
if isfield(raw, 'default') && isstruct(raw.default) && ~isempty(raw.default)
    R.default = check_(raw.default, f);
end
if isfield(raw, 'cells') && ~isempty(raw.cells)
    c = raw.cells; if isstruct(c), c = num2cell(c(:)'); end
    for i = 1:numel(c)
        e = c{i};
        if ~isfield(e, 'cell') || isempty(e.cell)
            error('spt_channel_registration:noCell', '%s: entry %d of "cells" names no cell.', f, i);
        end
        nm = char(e.cell); e = rmfield(e, 'cell');
        R.cells(end+1, :) = {nm, check_(e, f)};
    end
end
end

function p = save_(projectDir, R)
p = file_(projectDir);
s = struct();
if ~isempty(R.default), s.default = R.default; end     % jsonencode writes A as two rows
cells = {};
for i = 1:size(R.cells, 1)
    e = R.cells{i, 2}; e.cell = R.cells{i, 1};
    cells{end+1} = orderfields(e, [{'cell'}, setdiff(fieldnames(e)', {'cell'}, 'stable')]); %#ok<AGROW>
end
s.cells = cells;
fid = fopen(p, 'w');
if fid < 0, error('spt_channel_registration:noWrite', 'Cannot write %s.', p); end
fprintf(fid, '%s\n', jsonencode(s, 'PrettyPrint', true)); fclose(fid);
end

function r = check_(e, f)
% Whatever the file holds, as a record of the one shape — and refuse what cannot be one.
r = rec_('');
for fn = fieldnames(r)'
    if isfield(e, fn{1}) && ~isempty(e.(fn{1})), r.(fn{1}) = e.(fn{1}); end
end
r.kind = lower(char(r.kind));
if ~any(strcmp(r.kind, {'upstream', 'translation', 'affine', 'assumed'}))
    error('spt_channel_registration:badKind', ['%s: registration kind ''%s'' is not one of ' ...
        'upstream, translation, affine, assumed.'], f, r.kind);
end
A = r.A; if iscell(A), A = vertcat(A{:}); end
A = double(A); if isequal(size(A), [3 2]), A = A'; end
if ~isequal(size(A), [2 3]) || any(~isfinite(A(:)))
    error('spt_channel_registration:badA', '%s: A must be a 2x3 matrix of numbers.', f);
end
r.A = A;
if any(strcmp(r.kind, {'translation', 'affine'})) && isempty(r.moving)
    error('spt_channel_registration:noMoving', ['%s: a %s says which colour it moves ' ...
        '("moving": "ch2", say).'], f, r.kind);
end
for fn = {'reference', 'moving', 'method', 'source', 'made'}, r.(fn{1}) = char(r.(fn{1})); end
r.residualNm = double(r.residualNm); r.nPoints = double(r.nPoints);
end

function rec = get_(R, cellName)
rec = [];
if nargin >= 2 && ~isempty(cellName) && ~isempty(R.cells)
    i = find(strcmp(R.cells(:, 1), char(cellName)), 1);
    if ~isempty(i), rec = R.cells{i, 2}; return; end
end
if ~isempty(R.default), rec = R.default; end
end

function R = set_(R, rec, cellName)
rec = check_(rec, 'record');
if nargin < 3 || isempty(cellName), R.default = rec; return; end
cellName = char(cellName);
i = []; if ~isempty(R.cells), i = find(strcmp(R.cells(:, 1), cellName), 1); end
if isempty(i), R.cells(end+1, :) = {cellName, rec}; else, R.cells{i, 2} = rec; end
end

function r = upstream_(o)
if nargin < 1, o = struct(); end
r = rec_('upstream');
for f = {'method', 'source', 'reference', 'moving', 'residualNm', 'nPoints'}
    if isfield(o, f{1}) && ~isempty(o.(f{1})), r.(f{1}) = o.(f{1}); end
end
[~, n, e] = fileparts(char(r.source)); r.source = [n e];
end

function r = translation_(dx, dy, res)
if nargin < 3, res = NaN; end
r = rec_('translation');
r.A = [1 0 dx; 0 1 dy]; r.residualNm = res;
r.method = sprintf('translation (%+.1f, %+.1f) nm', 1e3*dx, 1e3*dy);
end

function r = assumed_(why)
if nargin < 1 || isempty(why), why = 'no correction: the colours are taken as registered'; end
r = rec_('assumed');
r.method = char(why);
end

function [r, fit] = fit_(F, M, model)
% Least squares from bead pairs, and the leave-one-out residual: each bead predicted by the transform
% fitted to all the others. The in-sample residual of an affine fit shrinks with every parameter
% added and says little about the next molecule; the leave-one-out one does not.
if nargin < 3 || isempty(model), model = 'translation'; end
F = double(F); M = double(M);
ok = all(isfinite(F), 2) & all(isfinite(M), 2); F = F(ok, :); M = M(ok, :);
n = size(F, 1);
need = 1 + 2 * strcmpi(model, 'affine');
if n < need + 1
    error('spt_channel_registration:fewPoints', 'A %s fit needs at least %d bead pairs; %d given.', model, need + 1, n);
end
A = solve_(F, M, model);
loo = NaN(n, 1);
for k = 1:n
    keep = true(n, 1); keep(k) = false;
    Ak = solve_(F(keep, :), M(keep, :), model);
    p = (Ak * [M(k, :) 1]')';
    loo(k) = hypot(p(1) - F(k, 1), p(2) - F(k, 2));
end
p = (A * [M ones(n, 1)]')';
r = rec_(lower(model));
r.A = A; r.nPoints = n;
r.residualNm = 1e3 * sqrt(mean(loo .^ 2));
r.method = sprintf('%s fit to %d bead pairs', lower(model), n);
fit = struct('looNm', 1e3 * loo, 'inSampleNm', 1e3 * sqrt(mean(sum((p - F) .^ 2, 2))), ...
    'rawNm', 1e3 * sqrt(mean(sum((M - F) .^ 2, 2))));
end

function A = solve_(F, M, model)
if strcmpi(model, 'affine')
    X = [M ones(size(M, 1), 1)];
    A = (X \ F)';
else
    d = mean(F - M, 1);
    A = [1 0 d(1); 0 1 d(2)];
end
end

function [x, y] = apply_(r, x, y)
if isempty(r) || any(strcmp(r.kind, {'upstream', 'assumed'})), return; end
A = r.A;
x0 = x;
x = A(1, 1) * x0 + A(1, 2) * y + A(1, 3);
y = A(2, 1) * x0 + A(2, 2) * y + A(2, 3);
end

function r = inverse_(r)
% The same correction the other way round. Upstream and assumed records move nothing, so their
% inverse is themselves with the two colours' roles swapped.
if isempty(r), return; end
M = [r.A; 0 0 1];
if any(strcmp(r.kind, {'translation', 'affine'}))
    assert(abs(det(M)) > eps, 'spt_channel_registration:singular', 'This registration cannot be inverted.');
    M = inv(M);
    r.A = M(1:2, :);
end
[r.reference, r.moving] = deal(r.moving, r.reference);
end

function s = text_(r)
if isempty(r), s = 'no registration recorded'; return; end
s = r.method;
if ~startsWith(s, r.kind), s = sprintf('%s: %s', r.kind, s); end
if isfinite(r.residualNm)
    if r.nPoints > 0
        s = sprintf('%s; residual %.1f nm RMS over %d beads', s, r.residualNm, r.nPoints);
    else
        s = sprintf('%s; residual %.1f nm RMS', s, r.residualNm);
    end
end
if ~isempty(r.moving) && any(strcmp(r.kind, {'translation', 'affine'}))
    s = sprintf('%s (%s moved onto %s)', s, r.moving, tern_(isempty(r.reference), 'the other', r.reference));
end
end

function r = fromLog_(p)
% A RingTIRF split_register_nd2 log: its "model" line (the bead warp and its leave-one-out error),
% its "refine shift" line (the extra shift measured from the SPT frames), and the pixel size so the
% shift can be quoted in nm.
if ~isfile(p), error('spt_channel_registration:noLog', 'No such log: %s', p); end
txt = fileread(p);
m = regexp(txt, 'model\s+(\S+)\s*\(bead LOO error\s*([0-9.]+)\s*nm RMS,\s*(\d+)\s*beads\)', 'tokens', 'once');
if isempty(m)
    error('spt_channel_registration:notRingTirf', ['%s does not hold a split_register_nd2 "model" ' ...
        'line (bead model and its LOO error), so it cannot say how the colours were registered.'], p);
end
r = rec_('upstream');
r.residualNm = str2double(m{2}); r.nPoints = str2double(m{3});
r.method = sprintf('%s bead warp of far-red onto red (%s beads, %s nm RMS leave-one-out)', m{1}, m{3}, m{2});
sh = regexp(txt, 'refine shift:.*?\(\s*([-+0-9.]+)\s*,\s*([-+0-9.]+)\s*\)\s*px.*?correlation\s*([0-9.]+)', 'tokens', 'once');
px = regexp(txt, 'pixel_um:\s*([0-9.]+)', 'tokens', 'once');
if ~isempty(sh)
    if ~isempty(px)
        pu = str2double(px{1});
        r.method = sprintf('%s + refined shift (%+.0f, %+.0f) nm, correlation %s', r.method, ...
            1e3 * pu * str2double(sh{1}), 1e3 * pu * str2double(sh{2}), sh{3});
    else
        r.method = sprintf('%s + refined shift (%s, %s) px, correlation %s', r.method, sh{1}, sh{2}, sh{3});
    end
elseif contains(txt, 'refine shift')
    r.method = sprintf('%s; refined shift not applied', r.method);
end
r.reference = 'red'; r.moving = 'farred';
[~, n, e] = fileparts(p); r.source = [n e];
end

function v = tern_(c, a, b), if c, v = a; else, v = b; end, end
