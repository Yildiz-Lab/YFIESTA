function options = fCheckboxGUI_MINFLUX(hMainGui, MFData)
% options = fCheckboxGUI_MINFLUX(hMainGui, MFData)
% Returns:
%   options.itr          - numeric vector of selected itr values
%   options.channelSplit - cell array of selected splits: {} or any subset of {'dcr','thi'}
%   options.dcrThreshold - numeric threshold for dcr (default 0.45)

% UI params
figW = 440; figH = 460; fontSize = 16; margin = 12; panelSpacing = 10; btnH = 44;
defaultDcr = 0.45;

% itr values (MFData optional)
if nargin < 2, MFData = []; end
if nargin < 1, hMainGui = []; end
% Also accept the original converter's single-data-argument call.
if isempty(MFData) && isstruct(hMainGui) && isfield(hMainGui,'itr')
    MFData = hMainGui;
    hMainGui = [];
end
if isempty(MFData)
    itrVals = 0:4;
else
    validateattributes(MFData.itr,{'numeric'},{'vector','real','finite','integer','nonnegative','nonempty'});
    itrVals = unique(double(MFData.itr(:))).';
end
n = numel(itrVals);

% figure position (center on hMainGui if provided)
if isstruct(hMainGui) && isfield(hMainGui,'fig'), hMainGui = hMainGui.fig; end
if ~isempty(hMainGui) && isscalar(hMainGui) && ishghandle(hMainGui)
    mpos = hMainGui.Position;
    x = round(mpos(1) + (mpos(3)-figW)/2);
    y = round(mpos(2) + (mpos(4)-figH)/2);
else
    scr = get(0,'ScreenSize');
    x = round((scr(3)-figW)/2);
    y = round((scr(4)-figH)/2);
end

fig = uifigure('Name','MINFLUX import parameters','Position',[x y figW figH], ...
    'Tag','MINFLUXImportDialog');
try theme(fig,"dark"); catch, end

% compute panel heights
availableH = figH - 2*margin - btnH - panelSpacing;
panelH2 = 128;
panelH1 = availableH - panelH2 - panelSpacing;

% Top panel: itr checkboxes
p1Y = figH - margin - panelH1;
p1 = uipanel(fig, 'Title','Iterations to import', 'Position',[margin p1Y figW-2*margin panelH1], 'FontSize', fontSize);
toggle = uibutton(p1,'Text','Select all','Position',[270 panelH1-59 125 28], ...
    'Tag','MINFLUXToggleIterations','ButtonPushedFcn',@toggleCb);
itrPanel = uipanel(p1,'BorderType','none','Scrollable','on', ...
    'Position',[8 8 p1.Position(3)-16 panelH1-78], 'Tag','MINFLUXIterationPanel');

leftPad = 8; rightPad = 8; itemW = 64; itemH = 24; hSpacing = 8; vSpacing = 5;
x0 = leftPad;
maxRowWidth = itrPanel.Position(3) - leftPad - rightPad - 18;
cols = floor((maxRowWidth + hSpacing) / (itemW + hSpacing));
if cols < 1, cols = 1; end
rows = ceil(n/cols);
y0 = max(itrPanel.Position(4)-itemH-8,(rows-1)*(itemH+vSpacing)+8);

chk = gobjects(n,1);
for k = 1:n
    col = mod(k-1, cols);
    row = floor((k-1)/cols);
    px = x0 + col*(itemW + hSpacing);
    py = y0 - row*(itemH + vSpacing);
    chk(k) = uicheckbox(itrPanel, 'Text', num2str(itrVals(k)), ...
        'Position', [px py itemW itemH], 'FontSize', max(8,fontSize-4), ...
        'Tag','MINFLUXIteration','UserData',itrVals(k),'ValueChangedFcn',@selectionChanged);
end
%set the last iteration to be accepted by default
chk(n).Value = true;
updateSelection();

% Middle panel: channel splitting (multi-select checkboxes) + dcr threshold
p2Y = p1Y - panelSpacing - panelH2;
p2 = uipanel(fig, 'Title','channel splitting', 'Position',[margin p2Y figW-2*margin panelH2], 'FontSize', fontSize);

% Move these controls slightly lower by decreasing their y coordinates.
% Adjust the vertical offset here (increase moveDown to move further down).
moveDown = 12; % pixels to move controls down

% Multi-select checkboxes for channel splitting (default none selected)
cbDcr = uicheckbox(p2, 'Text', 'Split channels by dcr', ...
    'Position',[12 p2.Position(4)-44-moveDown 220 24], 'FontSize', max(8,fontSize-4), 'Value', false);
cbThi = uicheckbox(p2, 'Text', 'Split channels by thi', ...
    'Position',[12 p2.Position(4)-76-moveDown 220 24], 'FontSize', max(8,fontSize-4), 'Value', true);

% dcr threshold label + numeric edit field (placed to the right)
labelW = 110; editW = 80; ctrlH = 28;
lx = p2.Position(3) - rightPad - labelW - editW - 12;
ly = p2.Position(4) - 44 - moveDown;
uilabel(p2, 'Text', 'dcr threshold:', 'Position',[lx ly labelW ctrlH], 'FontSize', max(8,fontSize-6), 'HorizontalAlignment','right');
dcrEdit = uieditfield(p2, 'numeric', 'Value', defaultDcr, 'Limits', [0 inf], ...
    'Position', [lx+labelW+8 ly editW ctrlH], 'FontSize', max(8,fontSize-6));

% Apply button
applyButton = uibutton(fig, 'Text','Apply', 'FontSize', fontSize, ...
    'Position',[margin margin figW-2*margin btnH], 'ButtonPushedFcn',@applyCb, ...
    'Tag','MINFLUXApply');

% default output if closed without Apply
options = struct('itr',[], 'channelSplit',{{}}, 'dcrThreshold', defaultDcr);

% block until Apply or figure closed
uiwait(fig);

% after resume: read stored options if set
if isvalid(fig) && isprop(fig,'UserData') && isstruct(fig.UserData)
    options = fig.UserData;
end
if isvalid(fig)
    close(fig);
end

    function toggleCb(~,~)
        selected = ~all([chk.Value]);
        set(chk,'Value',selected);
        updateSelection();
        applyButton.Enable = matlab.lang.OnOffSwitchState(any([chk.Value]));
    end

    function selectionChanged(~,~)
        updateSelection();
        applyButton.Enable = matlab.lang.OnOffSwitchState(any([chk.Value]));
    end

    function updateSelection()
        if all([chk.Value])
            toggle.Text = 'Deselect all';
        else
            toggle.Text = 'Select all';
        end
    end

    function applyCb(~,~)
        % collect selected itr values
        selected = itrVals([chk.Value]);
        % collect channel split selections into cell array (possibly empty)
        sel = {};
        if cbDcr.Value, sel{end+1} = 'dcr'; end
        if cbThi.Value, sel{end+1} = 'thi'; end
        % read dcr threshold (validate numeric)
        thr = defaultDcr;
        try
            val = dcrEdit.Value;
            if isnumeric(val) && isscalar(val) && ~isnan(val)
                thr = double(val);
            end
        catch
            thr = defaultDcr;
        end
        fig.UserData = struct('itr', selected, 'channelSplit', {sel}, 'dcrThreshold', thr);
        uiresume(fig);
    end
end

