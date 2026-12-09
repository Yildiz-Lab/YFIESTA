function app = LoadMatDataFile(app, path, filename)
% LoadMatDataFile  (modernized for UIFIGURE app)
%
% app      – struct containing UI handles + application data
% path     – folder path
% filename – file name to load

% v1.2.0 BEGIN: one loader for collection molecules and legacy snapshots.
[app,proceed] = fFIONAStepping('leave',app);
if ~proceed, app.FIONAIndex = []; return; end
DataFilePath = fullfile(path, filename);
if ~isfile(DataFilePath) && isfile([DataFilePath '.mat']), DataFilePath = [DataFilePath '.mat']; end
moleculeIndex = app.FIONAIndex;
if isempty(moleculeIndex) && isfile(DataFilePath)
    contents = whos('-file',DataFilePath);
    if any(strcmp({contents.name},'Molecule'))
        try
            app = fFIONAStepping('collection',app,DataFilePath);
        catch exception
            if ~strcmp(exception.identifier,'FIONAStepping:LoadedCollection'), rethrow(exception); end
            answer = uiconfirm(app.fig,'A collection is already loaded. Save its changes before replacing it.', ...
                'Switch molecule collection','Options',{'Keep loaded','Replace loaded'},'DefaultOption',1,'CancelOption',1);
            if ~strcmp(answer,'Replace loaded'), return; end
            app = fFIONAStepping('collection',app,DataFilePath,true);
        end
        global Molecule
        moleculeIndex = find(fFIONAStepping('eligible',Molecule),1);
        filename = [Molecule(moleculeIndex).Name(10:end) '_fiona.mat'];
        DataFilePath = fullfile(path,filename);
    end
end
app.FIONAIndex = [];
[trace_curr,source] = fFIONAStepping('open',DataFilePath,moleculeIndex);
app.FIONASource = source;
app.FIONAStoredAtLoad = [];
if ~isempty(source)
    global Molecule
    app.FIONAStoredAtLoad = Molecule(moleculeIndex).FIONAStepping;
    if isempty(app.FIONACollection.Anchor), app.FIONACollection.Anchor = source; end
end
app.Data.stepVector = []; app.Data.shortstepVector = [];
app.Data.FilteredFlag = 0;
% v1.2.0 END: collection or legacy load, without automatic cross-linking.
app.data = trace_curr; % just load everything for a template

%% -----------------------------
% Load raw coordinate traces
% ------------------------------
nidx = find(~isnan(trace_curr.xy(:,1)));
app.Data.PSD1Data_Long  = trace_curr.xy(nidx,1)';
app.Data.PSD1Data_Short = trace_curr.xy(nidx,2)';
app.Data.t = 1:length(trace_curr.xy(nidx,1));
% v1.2.0 BEGIN: reset time mode when switching between file types.
app.time_bool = 0;
% v1.2.0 END: reset time mode.
if isfield(trace_curr, 'time')
    app.Data.t = trace_curr.time - trace_curr.time(1);
    app.data.time = trace_curr.time;
    app.time_bool = 1;
end

%% Step/vector data (optional depending on file contents)
if isfield(trace_curr,'trace')
    if length(app.data.trace(:,3)) ~= length(app.data.xy(:,1))
        app.data.trace = trace_curr.trace;
    else
        app.data.trace = trace_curr.trace(nidx,:);
    end
    app.Data.stepVector       = app.data.trace(:,3)';
    app.Data.shortstepVector  = app.data.trace(:,4)';
else
    app.Data.stepVector = [];
    app.Data.shortstepVector = [];
end

%% Neighbors field
if isfield(trace_curr,'neighbors')
    app.data.neighbors = trace_curr.neighbors;
else
    app.data.neighbors = [];
end

%% User Changes Table
if isfield(trace_curr,'UserChanges')
    app.Data.StepChangesTable = trace_curr.UserChanges;
else
    app.Data.StepChangesTable = [];
end

%% -----------------------------
% Update UI labels
% ------------------------------
app.FileName.Text     = filename;
app.FilePath.Text     = path;
app.LeftPanelFields.StepsFilename.Text = fullfile(path,filename);


% v1.2.0 BEGIN: snapshot the normalized viewer data for unsaved-edit detection.
app.FIONACleanData = app.data;
% v1.2.0 END: clean data snapshot.
