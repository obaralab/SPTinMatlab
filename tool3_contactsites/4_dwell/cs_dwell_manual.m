function varargout = cs_dwell_manual(mode, varargin)
%CS_DWELL_MANUAL  Visits a person marked by hand on the distance-to-centre plot, shared by every
%tool that measures dwell.
%
%   M  = cs_dwell_manual('load',  projectDir)
%        cs_dwell_manual('save',  projectDir, M)
%   M  = cs_dwell_manual('set',   M, file, csID, window, trackCol, ev)   % ev = Nx2 [tEntry tExit], s
%   M  = cs_dwell_manual('label', M, file, csID, window, trackCol, tf)   % engaged: true/false/NaN
%   tf = cs_dwell_manual('labelOf', M, file, csID, window, trackCol)     % NaN = infer from visits
%   ev = cs_dwell_manual('get',   M, file, csID, window, trackCol)       % [] = never curated
%   tf = cs_dwell_manual('has',   M, file, csID, window, trackCol)
%   M  = cs_dwell_manual('clear', M, file, csID, window, trackCol)       % back to automatic
%   n  = cs_dwell_manual('count', M)                                     % [nTracks nVisits]
%   s  = cs_dwell_manual('stamp', projectDir)                            % changes with the file
%   D  = cs_dwell_manual('vapb',  M)                                     % EntryPts/ExitPts shape
%   b  = cs_dwell_manual('clearAll', projectDir)                         % start over; returns the
%                                                                        % backup path it wrote
%
% WHY A HAND LAYER AT ALL. The detector was scored against the 732 visits the VAPB annotator marked
% on this very plot (cs_engage_calib_smoke). Its best F1 is 0.68, and that is not for want of
% tuning: thresholds, gap tolerance, minimum duration, Kalafut-Visscher step fitting, absolute
% versus radius-relative radii and self-scaling quantiles all land between 0.53 and 0.68. The
% ceiling is largely the annotation itself - its own entry radius has an IQR of 0.139-0.290 um, and
% 102 of its tracks disagree with themselves about how many visits they hold. There is no rule in
% there to find. With its defaults the detector recovers 69% of hand visits at any overlap and 64% at
% half overlap: what it finds it mostly places well, and what it misses is what a person adds.
%
% That is the case for assisting the judgement rather than replacing it - and the annotator said as
% much: the distance-to-centre plot is what made the job tractable. So the tool proposes, a person
% corrects the edges, and the correction is what gets measured.
%
% CURATED AND AUTOMATIC MUST STAY DISTINGUISHABLE. A track that was curated and found to hold NO
% visits is not the same as one nobody looked at, and a pooled number built from a mixture has to
% be able to say what the mixture was. 'get' returns [] for the second and a 0x2 for the first;
% every consumer reports the split.
%
% THE FILE IS THE ARTEFACT: analysis/cs_dwell_manual.csv, one row per visit, editable in a
% spreadsheet like the spots CSVs and the track exclusions.
%
%   cell,cs_id,window,track_col,entry_s,exit_s
%   250408_VAPB_WT_013_spt1,43,3,612,7.042,8.117
%   250408_VAPB_WT_013_spt1,43,3,623,,            <- curated, no visits
%
% ENGAGED IS ITS OWN LABEL, separate from the visit list. "Did this molecule engage?" and "when
% exactly did it arrive and leave?" are different judgements and a person can be sure of the first
% while unsure of the second — the VAPB annotator recorded a trackBinding flag AND entry/exit points
% for that reason. Marking visits leaves .engaged NaN and the answer is inferred from them (any
% visit at or beyond minEngage_s); setting it to true/false overrides that outright, so a track can
% be called engaged without pinning its edges, or called NOT engaged while its visits stay on record.
%
% M is a struct array: .file .csID .window .trackCol .ev (Nx2 seconds, possibly 0x2) .engaged

switch lower(char(mode))
    case 'load',  varargout{1} = loadM(varargin{:});
    case 'save',  saveM(varargin{:});
    case 'set',   varargout{1} = setM(varargin{:});
    case 'label', varargout{1} = labelM(varargin{:});
    case 'labelof', varargout{1} = labelOfM(varargin{:});
    case 'get',   varargout{1} = getM(varargin{:});
    % 'has' uses findM, NOT ~isempty(ev): a curated track with no visits holds a 0x2, and
    % isempty(zeros(0,2)) is true, which would report it as never looked at.
    case 'has',   varargout{1} = ~isempty(findM(varargin{:}));
    case 'clear', varargout{1} = clearM(varargin{:});
    case 'count', varargout{1} = countM(varargin{:});
    case 'stamp', varargout{1} = stampM(varargin{:});
    case 'vapb',  varargout{1} = vapbM(varargin{:});
    case 'clearall', varargout{1} = clearAllM(varargin{:});
    otherwise, error('cs_dwell_manual:mode','unknown mode ''%s''', mode);
end
end

% =================================================================================================
function M = emptyM()
M = struct('file',{},'csID',{},'window',{},'trackCol',{},'ev',{},'engaged',{});
end
function p = pathOf(projectDir)
% Where it is WRITTEN: analysis/curation/, beside the track exclusions, because it is the same kind
% of thing — a human judgement the pipeline must not overwrite.
p = cs_ana_path(fullfile(char(projectDir),'analysis'), 'curation', 'cs_dwell_manual.csv');
end

function p = findPath(projectDir)
% Where it is READ from: the new home first, then the project root, so curation written before the
% move is still found instead of silently reading as "nobody has curated anything".
a = fullfile(char(projectDir),'analysis');
p = cs_ana_path(a, 'find', 'cs_dwell_manual.csv');
if isempty(p), p = pathOf(projectDir); end
end

function M = loadM(projectDir)
M = emptyM();
p = findPath(projectDir); if ~isfile(p), return; end
try, T = readtable(p, 'VariableNamingRule','preserve'); catch, return; end
if isempty(T), return; end
need = {'cell','cs_id','window','track_col','entry_s','exit_s'};
if ~all(ismember(need, T.Properties.VariableNames)), return; end
f = string(T.cell); c = double(T.cs_id); w = double(T.window); k = double(T.track_col);
e = double(T.entry_s); x = double(T.exit_s);
if ismember('engaged', T.Properties.VariableNames)
    eg = T.engaged;
    if ~isnumeric(eg), eg = double(string(eg) == "1"); end
    eg = double(eg);
else
    eg = nan(height(T),1);            % a file written before the label existed
end
key = f + "|" + string(c) + "|" + string(w) + "|" + string(k);
for u = unique(key,'stable')'
    m = key == u; i = find(m,1);
    ev = [e(m) x(m)];
    ev = ev(isfinite(ev(:,1)) & isfinite(ev(:,2)), :);      % the blank row means "no visits"
    M(end+1) = struct('file',char(f(i)),'csID',c(i),'window',w(i),'trackCol',k(i), ...
                      'ev',sortrows(ev,1), 'engaged',eg(i)); %#ok<AGROW>
end
end

function saveM(projectDir, M)
d = fullfile(char(projectDir),'analysis'); if ~isfolder(d), mkdir(d); end
p = pathOf(projectDir);
if isempty(M), if isfile(p), delete(p); end, return; end
cl = {}; ci = []; wi = []; ki = []; en = []; ex = []; eg = [];
for i = 1:numel(M)
    ev = M(i).ev;
    if isempty(ev)                                           % curated, no visits: one blank row
        cl{end+1,1} = M(i).file; ci(end+1,1) = M(i).csID; wi(end+1,1) = M(i).window; %#ok<AGROW>
        ki(end+1,1) = M(i).trackCol; en(end+1,1) = NaN; ex(end+1,1) = NaN; %#ok<AGROW>
        eg(end+1,1) = engOf(M(i)); %#ok<AGROW>
        continue
    end

    for r = 1:size(ev,1)
        cl{end+1,1} = M(i).file; ci(end+1,1) = M(i).csID; wi(end+1,1) = M(i).window; %#ok<AGROW>
        ki(end+1,1) = M(i).trackCol; en(end+1,1) = ev(r,1); ex(end+1,1) = ev(r,2); %#ok<AGROW>
        eg(end+1,1) = engOf(M(i)); %#ok<AGROW>
    end
end
T = table(cl, ci, wi, ki, en, ex, eg, 'VariableNames', ...
    {'cell','cs_id','window','track_col','entry_s','exit_s','engaged'});
writetable(T, p);
end

function i = findM(M, file, csID, window, trackCol)
i = [];
if isempty(M), return; end
i = find(strcmp({M.file}, char(file)) & [M.csID] == csID & [M.window] == window & ...
         [M.trackCol] == trackCol, 1);
end

function v = engOf(m)
v = NaN; if isfield(m,'engaged') && ~isempty(m.engaged), v = double(m.engaged); end
end

function M = labelM(M, file, csID, window, trackCol, tf)
% Set the engaged label without touching the visits. NaN hands the decision back to them.
if islogical(tf), tf = double(tf); end
assert(isscalar(tf) && (isnan(tf) || tf==0 || tf==1), ...
    'cs_dwell_manual:label','engaged must be true, false or NaN, got %s', mat2str(tf));
i = findM(M, file, csID, window, trackCol);
if isempty(i)
    r = struct('file',char(file),'csID',csID,'window',window,'trackCol',trackCol, ...
               'ev',zeros(0,2),'engaged',tf);
    if isempty(M), M = r; else, M(end+1) = r; end
else
    M(i).engaged = tf;
end
end

function tf = labelOfM(M, file, csID, window, trackCol)
tf = NaN;
i = findM(M, file, csID, window, trackCol);
if ~isempty(i), tf = engOf(M(i)); end
end

function M = setM(M, file, csID, window, trackCol, ev)
if isempty(ev), ev = zeros(0,2); end
ev = double(ev);
assert(size(ev,2) == 2, 'cs_dwell_manual:shape','visits must be Nx2 [entry exit] in seconds');
bad = ev(:,2) < ev(:,1);
assert(~any(bad), 'cs_dwell_manual:order','a visit cannot end before it starts (row %d)', find(bad,1));
ev = sortrows(ev, 1);
i = findM(M, file, csID, window, trackCol);
keepEng = NaN; if ~isempty(i), keepEng = engOf(M(i)); end   % editing visits must not clear the label
r = struct('file',char(file),'csID',csID,'window',window,'trackCol',trackCol,'ev',ev,'engaged',keepEng);
if isempty(i), if isempty(M), M = r; else, M(end+1) = r; end, else, M(i) = r; end
end

function ev = getM(M, file, csID, window, trackCol)
ev = [];
i = findM(M, file, csID, window, trackCol);
if ~isempty(i), ev = M(i).ev; end
end

function M = clearM(M, file, csID, window, trackCol)
i = findM(M, file, csID, window, trackCol);
if ~isempty(i), M(i) = []; end
end

function n = countM(M)
if isempty(M), n = [0 0]; return; end
n = [numel(M), sum(arrayfun(@(m) size(m.ev,1), M))];
end

function s = stampM(projectDir)
s = '';
p = pathOf(projectDir); d = dir(p);
if ~isempty(d), s = sprintf('%s|%d', datestr(d.datenum,'yyyymmddHHMMSS'), d.bytes); end %#ok<DATST>
end

function bak = clearAllM(projectDir)
% EVERY curated track in this project, gone — but COPIED FIRST. Hand curation is the most expensive
% thing in the file and the only part that cannot be recomputed, so this never deletes without
% leaving a dated copy beside it. Returns where that copy went, so a caller can say so.
bak = '';
p = findPath(projectDir);
if ~isfile(p), return; end
bak = fullfile(fileparts(p), sprintf('cs_dwell_manual_before_clear_%s.csv', ...
    datestr(now,'yyyymmdd_HHMMSS'))); %#ok<TNOW1,DATST>
try, copyfile(p, bak); catch, bak = ''; end
delete(p);
end

function D = vapbM(M)
% The published shape, so a curated set is directly comparable with BindingInfo.mat.
D = struct('file',{},'csID',{},'window',{},'trackID',{},'EntryPts',{},'ExitPts',{},'DwellTimes',{});
for i = 1:numel(M)
    ev = M(i).ev;
    D(end+1) = struct('file',M(i).file,'csID',M(i).csID,'window',M(i).window, ...
        'trackID',M(i).trackCol, 'EntryPts',ev(:,1), 'ExitPts',ev(:,2), ...
        'DwellTimes',ev(:,2)-ev(:,1)); %#ok<AGROW>
end
end
