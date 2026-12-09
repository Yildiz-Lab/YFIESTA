% v1.2.0 BEGIN: select the next saved molecule or retain legacy folder navigation.
function app = ScrollPrevNext(app, source) %#ok

% --- Executes on button press in Load_Previous.
% Originally from FIONAviewer file, small edits
[path, file, ~] = fileparts(app.LeftPanelFields.StepsFilename.Text);
% Use saved molecules for linked structured stepping data.
global Molecule
current = [];
if isfield(app,'FIONASource')
    current = fFIONAStepping('index',app.FIONASource);
end
forward = strcmp(source.Text, 'Next  →');
if ~isempty(current) && isfield(Molecule,'FIONAStepping') && ...
        isstruct(Molecule(current).FIONAStepping)
    eligible = find(fFIONAStepping('has',Molecule));
    if forward
        target = eligible(find(eligible>current,1,'first'));
    else
        target = eligible(find(eligible<current,1,'last'));
    end
    if isempty(target)
        disp('No further saved FIONA stepping results in this direction.');
        return;
    end
    app.FIONAIndex = target;
    file = [Molecule(target).Name(10:end) '_fiona.mat'];
else
    % Legacy directory search.
    files = dir(fullfile(path, '*_fiona.mat'));
    fileNames = {files.name};

    currentIndex = find(strcmpi(fileNames,[file '.mat']),1);
    newIndex = currentIndex + 2*forward - 1;

    if newIndex > numel(fileNames)
        disp('You''ve reached the end of the directory');
        return;
    elseif newIndex < 1
        disp('You''ve reached the beginning of the directory');
        return;
    else
        file = fileNames{newIndex};
    end
end

% Use the existing loader and plot update for either source.
app = LoadMatDataFile(app, path, file);
app = updateMainPlot(app);
setappdata(app.fig, 'app', app);
% v1.2.0 END: Next/Previous source selection.
