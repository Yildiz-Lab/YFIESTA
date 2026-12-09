function varargout = fFIONAStepping(action,varargin)
% v1.2.0 BEGIN: lossless Molecule storage and legacy FIONA data adapter.
% pack/unpack are pure conversions; bind/load/save connect a viewer to the
% currently loaded global Molecule without relying on a mutable list index.
global Molecule
switch lower(action)
    case 'session'
        varargout{1} = struct('File','','Stamp',[],'Extra',struct(),'Dirty',false,'Anchor',[]);
    case 'current'
        varargout{1} = currentMolecule(varargin{:});
    case 'collection'
        varargout{1} = loadCollection(varargin{:});
    case 'select'
        varargout{1} = selectMolecule(varargin{:});
    case 'checkpoint'
        varargout{1} = checkpoint(varargin{1});
    case 'leave'
        app = varargin{1}; proceed = true;
        % v1.2.0 BEGIN: linked edits are discarded on navigation, never autosaved.
        if dirty(app) && isempty(app.FIONASource)
            choice = uiconfirm(app.fig,'Save changes to the legacy FIONA file?', ...
                'Unsaved stepping','Options',{'Save','Discard','Cancel'},'CancelOption',3);
            if strcmp(choice,'Save'), app = checkpoint(app); end
            proceed = ~strcmp(choice,'Cancel');
        end
        % v1.2.0 END: legacy file prompts retain their existing behavior.
        varargout = {app,proceed};
    case 'writecollection'
        varargout{1} = writeCollection(varargin{:});
    case 'exportlegacy'
        app = varargin{1}; data = app.data;
        assert(~isempty(data),'FIONAStepping:NoData','Load a trace first.');
        filename = varargin{2}; folder = fileparts(filename);
        if isfile(filename)
            contents = whos('-file',filename);
            assert(~any(strcmp({contents.name},'Molecule')),'FIONAStepping:Destination', ...
                'A legacy export cannot overwrite a molecule collection. Choose another filename.');
        end
        if ~isempty(folder) && ~isfolder(folder), mkdir(folder); end
        save(filename,'data','-v7');
    case 'status'
        varargout{1} = viewerStatus(varargin{1});
    case 'has'
        tracks = varargin{1}; mask = false(size(tracks));
        if isfield(tracks,'FIONAStepping')
            mask = arrayfun(@(m)hasStepping(m.FIONAStepping),tracks);
        end
        varargout{1} = mask;
    case 'eligible'
        varargout{1} = eligibleMolecules(varargin{1});
    case 'index'
        varargout{1} = resolve(varargin{1},Molecule);
    case 'open'
        filename = varargin{1}; index = varargin{2}; data = []; source = [];
        % Only explicit selection links a viewer; manual files stay independent.
        if ~isempty(index)
            source = fFIONAStepping('bind',[],filename,index);
            if isstruct(Molecule(index).FIONAStepping)
                try
                    data = fFIONAStepping('load',source);
                catch exception
                    warning('FIONAStepping:LoadFallback','Using the legacy FIONA file: %s',exception.message);
                end
                if isempty(data) && ~isfile(filename) && ~isfile([filename '.mat'])
                    data = unpack(struct('StepFit',[],'UserChanges',[],'neighbors',[]),Molecule(index));
                end
            else
                source = []; % Non-structure stepping keeps legacy ownership.
            end
        end
        if isempty(data)
            data = load(filename);
            if isfield(data,'data'), data = data.data; end
            assert(isfield(data,'xy'),'FIONAStepping:Format','Expected a legacy FIONA file with xy coordinates.');
            if ~isempty(source), source = fFIONAStepping('bind',data,filename,index); end
        end
        varargout = {data,source};
    case 'pack'
        varargout{1} = pack(varargin{1},varargin{2});
    case 'unpack'
        varargout{1} = unpack(varargin{1},varargin{2});
    case 'bind'
        % Upgrade tracks already in memory when switching to v1.2.0.
        if ~isempty(Molecule) && ~isfield(Molecule,'FIONAStepping')
            [Molecule.FIONAStepping] = deal(struct());
        end
        data = varargin{1}; filename = varargin{2};
        candidates = 1:numel(Molecule);
        explicit = numel(varargin)>2 && ~isempty(varargin{3});
        if explicit, candidates = varargin{3}; end
        matches = []; source = [];
        if ~explicit
            [folder,stem] = fileparts(filename);
            [~,folderStem] = fileparts(folder);
        end
        for i = candidates(candidates>=1 & candidates<=numel(Molecule))
            m = Molecule(i);
            if ~(explicit && isempty(data)) && ...
                    (~isfield(data,'time') || ~isequaln(double(data.time(:)),double(m.Results(:,2))))
                continue;
            end
            % Neighbor files may use another track's projection; leave them
            % standalone unless the caller explicitly supplies a source.
            if ~explicit
                id = strtrim(regexprep(m.Name,'^Molecule\s*',''));
                [~,fileStem] = fileparts(m.File);
                if ~strcmp(strtrim(stem),[id '_fiona']) || isempty(fileStem) || ~startsWith(folderStem,fileStem)
                    continue;
                end
            end
            matches(end+1) = i; %#ok<AGROW>
        end
        if numel(matches)==1, source = identity(Molecule(matches)); end
        varargout{1} = source;
    case 'load'
        data = []; i = resolve(varargin{1},Molecule);
        if ~isempty(i) && isfield(Molecule,'FIONAStepping')
            stored = Molecule(i).FIONAStepping;
            if hasStepping(stored), data = unpack(stored,Molecule(i)); end
        end
        varargout{1} = data;
    case 'save'
        saved = false; source = varargin{1};
        i = resolve(source,Molecule);
        if ~isempty(source) && isempty(i)
            warning('FIONAStepping:SourceChanged', ...
                'Legacy file saved. The source track changed or is no longer uniquely loaded; embedded data was not replaced.');
        elseif ~isempty(i) && isfield(Molecule,'FIONAStepping') && isstruct(Molecule(i).FIONAStepping)
            stored = pack(varargin{2},Molecule(i));
            % Unavailable neighbors are hidden, not erased by a later Save.
            old = Molecule(i).FIONAStepping;
            if isfield(old,'neighbors') && isNeighborReference(old.neighbors)
                stored.neighbors = old.neighbors;
            end
            Molecule(i).FIONAStepping = stored;
            saved = true;
            fprintf('FIONA stepping saved in %s. Use Save Tracks to retain it in the Molecule MAT file.\n',Molecule(i).Name);
        end
        varargout{1} = saved;
    otherwise
        error('FIONAStepping:Action','Unknown adapter action: %s',action);
end
end

% v1.2.0 BEGIN: standalone collection support; metadata stays in the session.
function tf = dirty(app)
tf = ~isempty(app.data) && ~isequaln(app.data,app.FIONACleanData);
end

function tf = hasStepping(s)
tf = isstruct(s) && ~isempty(s) && ~isempty(fieldnames(s));
end

function app = checkpoint(app)
global Molecule
if isempty(app.data), return; end
if isempty(app.FIONASource)
    fFIONAStepping('exportlegacy',app,app.LeftPanelFields.StepsFilename.Text);
else
    i = resolve(app.FIONASource,Molecule);
    assert(~isempty(i),'FIONAStepping:SourceChanged', ...
        'The source molecule changed or is no longer loaded. Reload it before saving.');
    assert(isequaln(Molecule(i).FIONAStepping,app.FIONAStoredAtLoad), ...
        'FIONAStepping:ConcurrentEdit','This molecule was edited elsewhere. Reload it before saving.');
    before = Molecule(i).FIONAStepping;
    if ~dirty(app) && hasStepping(before), return; end
    assert(fFIONAStepping('save',app.FIONASource,app.data),'FIONAStepping:SaveFailed', ...
        'The molecule could not be updated.');
    app.FIONACollection.Dirty = app.FIONACollection.Dirty || ~isequaln(before,Molecule(i).FIONAStepping);
    app.FIONAStoredAtLoad = Molecule(i).FIONAStepping;
end
app.FIONACleanData = app.data;
% Retain a successful memory save even if a subsequent file operation fails.
if isgraphics(app.fig), setappdata(app.fig,'app',app); end
end

function app = loadCollection(app,filename,replace)
global Molecule
if nargin<3, replace = false; end
if strcmp(filename,app.FIONACollection.File), return; end
assert(isempty(Molecule) || replace,'FIONAStepping:LoadedCollection', ...
    'A molecule collection is already loaded. Save it before replacing it.');
input = load(filename);
assert(isfield(input,'Molecule') && isstruct(input.Molecule) && ~isempty(input.Molecule) && ...
    all(isfield(input.Molecule,{'Name','File','Results','PathData','Channel'})), ...
    'FIONAStepping:Format','This MAT file does not contain a usable Molecule collection.');
if ~isfield(input.Molecule,'FIONAStepping'), [input.Molecule.FIONAStepping] = deal(struct()); end
assert(any(eligibleMolecules(input.Molecule)),'FIONAStepping:MissingPath', ...
    'No saved paths or stepping results were found in this collection.');
% A second open viewer must not retain ownership of the replaced collection.
for fig = findall(groot,'Name','FIONAviewer').'
    if fig~=app.fig
        other = getappdata(fig,'app');
        assert(isempty(other) || isempty(other.FIONASource), ...
            'FIONAStepping:OpenViewer','Close other linked FIONAviewers before replacing the collection.');
    end
end
previous = Molecule; Molecule = input.Molecule;
first = find(eligibleMolecules(Molecule),1);
try
    stored = Molecule(first).FIONAStepping;
    if ~hasStepping(stored), stored = struct('StepFit',[],'UserChanges',[],'neighbors',[]); end
    unpack(stored,Molecule(first));
catch exception
    Molecule = previous;
    rethrow(exception);
end
app.FIONACollection = fFIONAStepping('session');
app.FIONACollection.File = filename;
app.FIONACollection.Stamp = fileStamp(filename);
app.FIONACollection.Extra = rmfield(input,'Molecule');
app.FIONACollection.Anchor = identity(Molecule(first));
app.FIONASource = []; app.data = []; app.FIONACleanData = [];
end

function app = selectMolecule(app,index)
global Molecule
assert(isscalar(index) && index>=1 && index<=numel(Molecule), ...
    'FIONAStepping:Selection','Choose a loaded molecule.');
folder = fileparts(app.FIONACollection.File);
if isempty(folder)
    folder = fileparts(app.LeftPanelFields.StepsFilename.Text);
    if isempty(folder), folder = pwd; end
end
app.FIONAIndex = index;
app = LoadMatDataFile(app,folder,[Molecule(index).Name(10:end) '_fiona.mat']);
end

function app = writeCollection(app,filename)
global Molecule Filament
owner = app.FIONACollection.Anchor;
if isempty(owner), owner = app.FIONASource; end
assert(~isempty(resolve(owner,Molecule)), ...
    'FIONAStepping:SourceChanged','Select a molecule from the loaded collection before saving it.');
old = app.FIONACollection.File;
if strcmp(filename,old)
    assert(isequal(fileStamp(old),app.FIONACollection.Stamp), ...
        'FIONAStepping:CollectionChanged','The collection file changed externally. Use Save collection as to keep both versions.');
end
% v1.2.0 BEGIN: collection saves contain only explicitly saved stepping.
payload = app.FIONACollection.Extra;
if isempty(old) && ~isempty(Filament), payload.Filament = Filament; end
payload.Molecule = Molecule;
folder = fileparts(filename); if isempty(folder), folder = pwd; end
temp = [tempname(folder) '.mat']; cleanup = onCleanup(@()deleteTemporary(temp));
save(temp,'-struct','payload','-v7.3');
if strcmp(filename,old)
    assert(isequal(fileStamp(old),app.FIONACollection.Stamp), ...
        'FIONAStepping:CollectionChanged','The collection changed while saving. Use Save collection as.');
end
movefile(temp,filename,'f'); clear cleanup
app.FIONACollection.File = filename;
app.FIONACollection.Stamp = fileStamp(filename);
app.FIONACollection.Extra = rmfield(payload,'Molecule');
app.FIONACollection.Dirty = false;
fprintf('FIONAviewer: saved molecule collection to %s\n',filename);
% v1.2.0 END: pending viewer edits enter Molecule only through Save stepping.
end

function stamp = fileStamp(filename)
d = dir(filename);
stamp = []; if numel(d)==1, stamp = [d.bytes d.datenum]; end
end

function deleteTemporary(filename)
if isfile(filename), delete(filename); end
end

function mask = eligibleMolecules(molecules)
mask = arrayfun(@(m)(isfield(m,'FIONAStepping') && hasStepping(m.FIONAStepping)) || ...
    (size(m.PathData,1)==size(m.Results,1) && ~isempty(m.Results) && size(m.PathData,2)>=5),molecules);
end

function index = currentMolecule(active)
global Molecule Index
index = []; choices = [];
for tag = {'hDataGui','hPathsStatsGui'}
    h = getappdata(0,tag{1});
    if isempty(h) || ~isfield(h,'fig') || ~isgraphics(h.fig), continue; end
    candidate = [];
    if strcmp(tag{1},'hDataGui') && strcmp(h.Type,'Molecule')
        candidate = h.idx;
    elseif strcmp(tag{1},'hPathsStatsGui')
        n = get(h.lAll,'Value');
        if isscalar(n) && n<=numel(Index) && isreal(Index(n)), candidate = Index(n); end
        paths = getappdata(h.fig,'PathStats');
        if ~isempty(candidate) && candidate>=1 && candidate<=numel(Molecule)
            if n>numel(paths) || ~strcmp(paths(n).Name,Molecule(candidate).Name) || ...
                    ~isequaln(paths(n).Results(:,1:5),Molecule(candidate).Results(:,1:5))
                candidate = [];
            end
        end
    end
    if ~isscalar(candidate) || candidate<1 || candidate>numel(Molecule), continue; end
    if ~eligibleMolecules(Molecule(candidate)), continue; end
    if ~isempty(active) && isequal(active,h.fig), index = candidate; return; end
    choices(end+1) = candidate; %#ok<AGROW>
end
if isempty(choices) && ~isempty(Molecule) && isfield(Molecule,'Selected')
    choices = find([Molecule.Selected] & eligibleMolecules(Molecule));
end
choices = unique(choices);
if numel(choices)==1, index = choices; end
end

function app = viewerStatus(app)
global Molecule
if ~isfield(app.LeftPanelFields,'Molecules'), return; end
i = resolve(app.FIONASource,Molecule);
indices = reshape(find(eligibleMolecules(Molecule)),1,[]);
app.LeftPanelFields.Molecules.Items = [{'Choose loaded molecule...'}, ...
    arrayfun(@(j)Molecule(j).Name,indices,'UniformOutput',false)];
app.LeftPanelFields.Molecules.ItemsData = [0 indices];
if ismember(i,indices), app.LeftPanelFields.Molecules.Value = i;
else, app.LeftPanelFields.Molecules.Value = 0; end
if isempty(app.data)
    text = 'Load a molecule collection or legacy FIONA file, or choose a loaded molecule.';
elseif isempty(app.FIONASource)
    text = ['Legacy file: ' app.LeftPanelFields.StepsFilename.Text];
elseif isempty(i)
    text = 'Source molecule changed or was unloaded; reload before saving.';
else
    source = app.FIONACollection.File;
    if isempty(source), source = 'Loaded molecules (use Save collection as or FIESTA Save Tracks)'; end
    text = sprintf('%s | %s',source,Molecule(i).Name);
end
if dirty(app), text = [text ' | Unsaved stepping changes'];
elseif app.FIONACollection.Dirty, text = [text ' | Collection has unsaved changes']; end
app.LeftPanelFields.StepsFilename.Tooltip = text;
if isempty(app.FIONASource), app.LeftPanelFields.BtnSave.Text = 'Save legacy';
else, app.LeftPanelFields.BtnSave.Text = 'Save stepping'; end
end
% v1.2.0 END: session ownership and collection persistence.

function s = pack(data,m)
% Store only fit results; raw positions and time belong to the molecule.
raw = pathCoordinates(m);
xy = data.xy;
if size(xy,1)~=size(raw,1), xy = xy(~isnan(xy(:,1)),:); end
assert(isequaln(double(xy),raw),'FIONAStepping:PathMismatch', ...
    'Save the matching path in Molecule before embedding this stepping analysis. The legacy file is retained.');
if isfield(data,'time')
    assert(isequaln(double(data.time(:)),double(m.Results(:,2))), ...
        'FIONAStepping:SampleMismatch','The FIONA times do not match the molecule.');
end
s = struct('StepFit',[],'UserChanges',[],'neighbors',[]);
if isfield(data,'trace')
    assert(size(data.trace,1)==size(raw,1) && size(data.trace,2)==6 && ...
        isequaln(double(data.trace(:,1:2)),raw),'FIONAStepping:SampleMismatch', ...
        'The fitted samples do not match the saved path.');
    s.StepFit = data.trace(:,3:4); % [long-axis fit, short-axis fit], in nm.
    if ~isequaln(data.trace(:,5:6),stepFlags(s.StepFit))
        s.StepFlags = data.trace(:,5:6); % Retain nonstandard explicit marks.
    end
end
if isfield(data,'UserChanges'), s.UserChanges = data.UserChanges; end
% Preserve other meaningful fields flat, without the old storage wrapper.
names = setdiff(fieldnames(data),{'xy','yx','time','trace','trace_yx','UserChanges','neighbors'});
for j = 1:numel(names), s.(names{j}) = data.(names{j}); end
if isfield(data,'neighbors'), s.neighbors = neighborReferences(data.neighbors); end
end

function data = unpack(s,m)
if isfield(s,'xy')
    data = s; % Also accept a full legacy data structure embedded by hand.
    return;
end
if isfield(s,'Version') && isfield(s,'Extra')
    data = unpackPrevious(s,m); % Read the first v1.2.0 pilot format.
    return;
end
assert(isfield(s,'StepFit'),'FIONAStepping:Format','Unrecognized stepping structure.');
assert(~isfield(s,'NeedsRefit') || ~s.NeedsRefit,'FIONAStepping:PathChanged', ...
    'The saved path changed after this fit. Refit before reusing these stepping results.');
raw = pathCoordinates(m);
data = rmfield(s,intersect(fieldnames(s),{'StepFit','StepFlags','NeedsRefit'}));
frames = double(m.Results(:,1)); rows = frames-frames(1)+1;
assert(all(isfinite(rows)) && all(rows==fix(rows)) && all(diff(rows)>0), ...
    'FIONAStepping:SampleMismatch','Expected increasing localization indices.');
data.xy = nan(rows(end),2); data.xy(rows,:) = raw;
data.yx = data.xy(:,[2 1]);
data.time = m.Results(:,2);
if ~isfield(data,'neighbors'), data.neighbors = []; end
if isNeighborReference(data.neighbors)
    data.neighbors = expandNeighbors(data.neighbors,m);
end
if ~isempty(s.StepFit)
    assert(isequal(size(s.StepFit),[size(raw,1),2]),'FIONAStepping:SampleMismatch', ...
        'The fitted sample count no longer matches the molecule.');
    flags = stepFlags(s.StepFit);
    if isfield(s,'StepFlags'), flags = s.StepFlags; end
    data.trace = [raw s.StepFit flags];
    data.trace_yx = nan(size(data.trace));
    data.trace_yx(:,[1 3 5]) = data.trace(:,[2 4 6]);
end
end

function tf = isNeighborReference(value)
tf = isstruct(value) && all(isfield(value,{'Name','TimeRange'}));
end

function refs = neighborReferences(neighbors)
% v1.2.0 BEGIN: lazy references; no rename/delete callbacks or array indices.
refs = neighbors;
if isempty(neighbors) || isNeighborReference(neighbors), return; end
if ~iscell(neighbors), return; end
converted = repmat(struct('Name','','TimeRange',[]),1,0);
for j = 1:numel(neighbors)
    nb = neighbors{j};
    if isempty(nb), continue; end
    % Older arrays without IDs/times remain self-contained and readable.
    if ~isnumeric(nb) || size(nb,2)<5, return; end
    ids = unique(nb(isfinite(nb(:,4)),4));
    times = nb(isfinite(nb(:,5)),5);
    if numel(ids)~=1 || isempty(times), return; end
    converted(end+1) = struct('Name',sprintf('Molecule %.15g',ids), ...
        'TimeRange',[times(1),times(end)]); %#ok<AGROW>
end
refs = converted;
end

function neighbors = expandNeighbors(refs,parent)
global Molecule Config
neighbors = cell(0,1); skipped = 0; path = [];
% Build the lookup once per load. Restrict it to the parent's dataset.
sameFile = find(arrayfun(@(m)strcmp(m.File,parent.File),Molecule));
names = arrayfun(@(m)canonicalName(m.Name),Molecule(sameFile),'UniformOutput',false);
for j = 1:numel(refs)
    candidates = sameFile(strcmp(names,canonicalName(refs(j).Name)));
    matches = [];
    for i = candidates
        r = Molecule(i).Results;
        if ~isempty(r) && isequal(double(r([1 end],2)).',double(refs(j).TimeRange))
            matches(end+1) = i; %#ok<AGROW>
        end
    end
    if numel(matches)~=1
        skipped = skipped+1;
        continue;
    end
    if isempty(path)
        options = struct('XB',[0 200],'XA',[0 200],'InterpRes',.05,'ShowPathExt',false);
        if isstruct(Config) && isfield(Config,'NeighborStepsOpts')
            for field = {'XB','XA','InterpRes'}
                if isfield(Config.NeighborStepsOpts,field{1})
                    options.(field{1}) = Config.NeighborStepsOpts.(field{1});
                end
            end
        end
        for field = {'XB','XA'}
            if isscalar(options.(field{1})), options.(field{1}) = [0 options.(field{1})]; end
        end
        try
            path = fPathStatsGui('NeighborPath',parent,options);
        catch exception
            fprintf('FIONAviewer: neighbor projection unavailable (%s); main trace retained.\n',exception.message);
            return;
        end
    end
    nb = fPathStatsGui('NeighborTrace',parent,Molecule(matches),path);
    if isempty(nb), skipped = skipped+1; else, neighbors{end+1,1} = nb; end %#ok<AGROW>
end
if skipped>0
    fprintf('FIONAviewer: skipped %d unavailable or ambiguous neighbor reference(s).\n',skipped);
end
end

function name = canonicalName(name)
name = regexprep(strtrim(char(name)),'\s+',' ');
end

% v1.2.0 END: lazy neighbor references and legacy display reconstruction.

function raw = pathCoordinates(m)
assert(isfield(m,'PathData') && size(m.PathData,1)==size(m.Results,1) && ...
    size(m.PathData,2)>=5,'FIONAStepping:MissingPath', ...
    'A saved path matching the molecule is required for embedded stepping.');
raw = double(m.PathData(:,4:5));
end

function flags = stepFlags(fit)
flags = zeros(size(fit),'like',fit);
flags(2:end,:) = diff(fit,1,1)~=0;
flags(:,all(isnan(fit),1)) = NaN;
end

function data = unpackPrevious(s,m)
assert(isfield(s,'Version') && isequal(s.Version,uint32(1)), ...
    'FIONAStepping:Version','Unsupported embedded stepping version.');
assert(isequaln(s.Source,identity(m)),'FIONAStepping:SourceChanged', ...
    'The track no longer matches the samples used for these stepping results.');
data = s.Extra;
if strcmp(s.XY.Kind,'path')
    assert(size(m.PathData,2)>=5 && strcmp(s.XY.Hash,signature(double(m.PathData(:,4:5)))), ...
        'FIONAStepping:PathChanged','The path used for stepping has changed. Reopen the legacy file to recover the original analysis.');
    xy = nan(s.XY.Size,s.XY.Class);
    rows = (1:size(m.PathData,1)).';
    if s.XY.Padded, rows = double(m.Results(:,1)-m.Results(1,1)+1); end
    xy(rows,:) = cast(m.PathData(:,4:5),s.XY.Class);
    data.xy = xy;
end
if isfield(s,'YXFromXY'), data.yx = data.xy(:,[2 1]); end
if isfield(s,'Time'), data.time = reshape(cast(m.Results(:,2),s.Time.Class),s.Time.Size); end
if isfield(s,'Trace')
    raw = data.xy;
    if s.Trace.Count~=size(raw,1), raw = raw(~isnan(raw(:,1)),:); end
    tr = nan(s.Trace.Count,6,s.Trace.Class); tr(:,1:2) = raw;
    for j = 1:4, tr(:,j+2) = decode(s.Trace.Columns{j},s.Trace.Count); end
    data.trace = tr;
end
if isfield(s,'AlternateFromTrace')
    data.trace_yx = nan(size(data.trace),'like',data.trace);
    data.trace_yx(:,[1 3 5]) = data.trace(:,[2 4 6]);
end
end

function x = decode(s,count)
x = repelem(s.Values,diff([double(s.Starts);count+1]));
end

function s = identity(m)
s = struct('Name',m.Name,'File',m.File,'Channel',m.Channel, ...
    'ResultsHash',signature(double(m.Results(:,1:5))));
end

function i = resolve(source,molecules)
i = [];
if isempty(source), return; end
for j = 1:numel(molecules)
    m = molecules(j);
    if strcmp(m.Name,source.Name) && strcmp(m.File,source.File) && isequal(m.Channel,source.Channel) ...
            && strcmp(signature(double(m.Results(:,1:5))),source.ResultsHash)
        i(end+1) = j; %#ok<AGROW>
    end
end
if numel(i)~=1, i = []; end
end

function text = signature(values)
% Hash only source coordinates/sample identities, never graphics handles.
values(isnan(values)) = NaN;
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(values(:),'uint8'));
bytes = typecast(md.digest(),'uint8');
text = lower(reshape(dec2hex(bytes,2).',1,[]));
end
% v1.2.0 END: lossless Molecule storage and legacy FIONA data adapter.
