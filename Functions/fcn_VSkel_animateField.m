function [frameOutlines, frameCuts, frameExpansions] = fcn_VSkel_animateField(field, values, options)
% fcn_VSkel_animateField
% Animates a field of shapes (from fcn_VSkel_fieldBuild): one frame per
% value, every member drawn at that value by fcn_VSkel_fieldAtValue, filled,
% over the members' original outlines (thin grey). The frames can be shown
% in a figure and saved as a GIF, built the way
% fcn_VSkel_animateVertexSkeleton builds its frames.
%
% FORMAT:
%
%       [frameOutlines, frameCuts, frameExpansions] = fcn_VSkel_animateField(field, values, ...
%           (Alignment=alignment), (Contact=contact), (ExpansionZeroCut=expansionZeroCut), ...
%           (ShowLeftovers=showLeftovers), (FieldLabels=fieldLabels), (GifFile=gifFile), ...
%           (TotalSeconds=totalSeconds), (EndHold=endHold), (FrameSize=frameSize), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs.
%
% INPUTS:
%
%      field: a field of shapes, as given by fcn_VSkel_fieldBuild.
%
%      values: a vector of values, one frame each, in their order: common
%      cuts (Alignment 'cut') or common expansions (Alignment 'expansion').
%      If empty, the default steps: 41 values from 0 to the largest final
%      cut ('cut'), or from 0 to 1.3 times the largest final cut
%      ('expansion', so every member reaches its original and grows past
%      it, Q175 B).
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      Alignment, Contact, ExpansionZeroCut, ShowLeftovers: passed to
%      fcn_VSkel_fieldAtValue for every frame; see its help. Defaults 'cut',
%      'overlap', [] and false.
%
%      FieldLabels: what is written at each member's centre: 'none' (the
%      default, Q169 A), 'cut' (its c), 'expansion' (its e) or 'both'.
%
%      GifFile: a file name to save the animation in as a GIF; '' (the
%      default) for none.
%
%      TotalSeconds: the length of the whole GIF, in seconds (default 8).
%
%      EndHold: how long the last frame is shown, in seconds (default 1).
%
%      FrameSize: [width height] of each frame, in pixels (default
%      [640 360]).
%
%      FigNum: a figure number to draw the frames in (the last frame stays
%      there). If empty (the default), the frames are drawn in a hidden
%      figure, and only if a GifFile is given. If set to -1, skips the input
%      checks below and debugging, and draws nothing unless a GifFile is
%      given. The checks in the arguments block always run.
%
% OUTPUTS:
%
%      frameOutlines: an Nframes-by-Nmembers cell array: each member's
%      outline in each frame, as fcn_VSkel_fieldAtValue gives it.
%
%      frameCuts, frameExpansions: Nframes-by-Nmembers arrays: each
%      member's cut and expansion in each frame.
%
% DEPENDENCIES:
%
%      fcn_VSkel_checkInput
%      fcn_VSkel_fieldAtValue
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_animateField for a full test suite.
%
% This function was written on 2026_12_17 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write, card #1 (fields of shapes) plan step 2, W035; D069

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - 2D only, as the rest of the library


% Declare the inputs. values and the word options are checked here, every
% call. The other inputs are only named, with the option defaults: the
% rest of the checks are in the gated section below, which can be skipped
% with FigNum=-1 or the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS variable.
arguments
    field
    values {mustBeNumeric, mustBeReal}
    options.Alignment {mustBeMember(options.Alignment,{'cut','expansion'})} = 'cut'
    options.Contact {mustBeMember(options.Contact,{'overlap','merge','mergeSkeleton','stop'})} = 'overlap'
    options.ExpansionZeroCut = []      % The cut at which e = 0 for all; [] for each member's final cut
    options.ShowLeftovers = false      % At or past the final cut: draw the seed
    options.FieldLabels {mustBeMember(options.FieldLabels,{'none','cut','expansion','both'})} = 'none'
    options.GifFile = ''               % File to save the GIF in; '' for none
    options.TotalSeconds = 8           % Length of the whole GIF, s
    options.EndHold = 1                % How long the last frame is shown, s
    options.FrameSize = [640 360]      % Frame size, [width height] in pixels
    options.FigNum = []                % Figure to draw in; [] hidden, -1 for fast mode
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the FigNum option is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(options.FigNum,-1)
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS");
    MATLABFLAG_VSKEL_FLAG_DO_DEBUG = getenv("MATLABFLAG_VSKEL_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VSKEL_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_VSKEL_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug % If debugging is on, print on entry/exit to the function
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    debug_figNum = 999978; %#ok<NASGU>
else
    debug_figNum = []; %#ok<NASGU>
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if 0==flag_max_speed
    if flag_check_inputs
        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the field input: the fields fcn_VSkel_fieldBuild gives
        if ~isstruct(field) || isempty(field) || ~all(isfield(field, {'Stored','FinalCut','FirstOutwardCut','Seed'}))
            error('VSkel:animateFieldBadField', 'The field input must be a field of shapes, as given by fcn_VSkel_fieldBuild.');
        end

        % Check the values: a vector of finite numbers, or empty
        if ~isempty(values) && (~isvector(values) || any(~isfinite(values)))
            error('VSkel:animateFieldBadValues', 'The values input must be a vector of finite numbers, or [] for the default steps.');
        end

        % Check the GIF options
        if ~(ischar(options.GifFile) || isstring(options.GifFile))
            error('The GifFile option must be a file name, or '''' for no file.');
        end
        timeOptions = [options.TotalSeconds options.EndHold];
        if ~isnumeric(timeOptions) || numel(timeOptions)~=2 || any(timeOptions<0)
            error('TotalSeconds and EndHold must each be one number, 0 or more.');
        end
        if ~isnumeric(options.FrameSize) || numel(options.FrameSize)~=2 || any(options.FrameSize<50)
            error('The FrameSize option must be [width height] in pixels, each 50 or more.');
        end
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed)
    temp = options.FigNum;
    if ~isempty(temp) % Did the user NOT give an empty figure number?
        figNum = temp;
        flag_do_plots = 1;
    end
end
flag_save_gif = ~isempty(char(options.GifFile));

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Nmembers = numel(field);
finalCuts = reshape([field.FinalCut], Nmembers, 1);

% The values, one frame each
if isempty(values)
    if strcmp(options.Alignment,'cut')
        values = linspace(0, max(finalCuts), 41)';
    else
        values = linspace(0, 1.3*max(finalCuts), 41)';
    end
end
values = values(:);
Nframes = numel(values);

% Every member at every value. The warning for growing past a first
% outward event would come once per frame; it is given once per member
% at the end instead.
frameOutlines = cell(Nframes, Nmembers);
frameCuts = zeros(Nframes, Nmembers);
frameExpansions = zeros(Nframes, Nmembers);
warningState = warning('off','VSkel:fieldAtValue:pastFirstOutwardEvent');
restoreWarnings = onCleanup(@() warning(warningState));
for ith_frame = 1:Nframes
    [theseOutlines, theseCuts, theseExpansions] = fcn_VSkel_fieldAtValue(field, values(ith_frame), ...
        Alignment=options.Alignment, Contact=options.Contact, ExpansionZeroCut=options.ExpansionZeroCut, ...
        ShowLeftovers=options.ShowLeftovers, FigNum=-1);
    frameOutlines(ith_frame,:) = theseOutlines(:)';
    frameCuts(ith_frame,:) = theseCuts(:)';
    frameExpansions(ith_frame,:) = theseExpansions(:)';
end
warning(warningState);

% One warning for each member that stopped at its first outward event in
% some frame
for ith_member = 1:Nmembers
    flagStopped = any(abs(frameCuts(:,ith_member) - field(ith_member).FirstOutwardCut) < 1E-12) && isfinite(field(ith_member).FirstOutwardCut);
    if flagStopped
        warning('VSkel:animateField:pastFirstOutwardEvent', ...
            'Member %d (%s) stops growing at its first outward event (cut %.4g) in some frames: past it, its outline would cross itself.', ...
            ith_member, field(ith_member).Name, field(ith_member).FirstOutwardCut);
    end
end

%% Draw the frames and save the GIF
% Frames are drawn only if they are needed: for a GIF file, or to show
% them in a figure
if flag_save_gif || flag_do_plots
    if flag_do_plots
        figHandle = figure(figNum);
        clf(figHandle);
    else
        figHandle = figure('Visible','off');
    end
    set(figHandle,'Units','pixels','Color','w');
    figPosition = get(figHandle,'Position');
    set(figHandle,'Position',[figPosition(1:2) options.FrameSize]);
    axesHandle = axes(figHandle);

    % The axis stays the same in every frame: everything drawn in any
    % frame, and the originals, plus a small margin
    allPoints = vertcat(frameOutlines{:});
    for ith_member = 1:Nmembers
        allPoints = [allPoints; field(ith_member).Stored.Base{1}]; %#ok<AGROW>
    end
    allPoints = allPoints(~isnan(allPoints(:,1)),:);
    margin = 0.05*max(max(allPoints,[],1) - min(allPoints,[],1));
    axisLimits = [min(allPoints(:,1))-margin max(allPoints(:,1))+margin min(allPoints(:,2))-margin max(allPoints(:,2))+margin];

    % How long each frame is shown: the last for EndHold, the rest share
    % what is left of the total time
    frameDelays = max(0.03, (options.TotalSeconds - options.EndHold)/max(Nframes-1,1))*ones(Nframes,1);
    frameDelays(end) = options.EndHold;

    frames = cell(Nframes,1);
    polyWarningState = warning('off','MATLAB:polyshape:repairedBySimplify');
    for ith_frame = 1:Nframes
        cla(axesHandle);
        hold(axesHandle,'on');

        % The originals, thin grey
        for ith_member = 1:Nmembers
            startPoints = field(ith_member).Stored.Base{1};
            plot(axesHandle, startPoints(:,1), startPoints(:,2), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 1);
        end

        % Each member's outline at this value (a merged group's one
        % outline is drawn once), or its seed as red dots
        for ith_member = 1:Nmembers
            thisOutline = frameOutlines{ith_frame, ith_member};
            if isempty(thisOutline)
                continue
            end
            flagDrawnBefore = any(cellfun(@(otherOutline) isequaln(otherOutline, thisOutline), frameOutlines(ith_frame, 1:ith_member-1)));
            if flagDrawnBefore
                continue
            end
            if fcn_INTERNAL_hasArea(thisOutline)
                plot(axesHandle, fcn_INTERNAL_outlineShape(thisOutline), 'FaceColor', [0.7 0.82 0.95], 'FaceAlpha', 0.7, ...
                    'EdgeColor', [0 0.25 0.6], 'LineWidth', 1.5);
            else
                plot(axesHandle, thisOutline(:,1), thisOutline(:,2), '.-', 'Color', [0.8 0.1 0.1], 'LineWidth', 2, 'MarkerSize', 14);
            end
        end

        % The labels at the members' centres
        if ~strcmp(options.FieldLabels,'none')
            for ith_member = 1:Nmembers
                thisOutline = frameOutlines{ith_frame, ith_member};
                if isempty(thisOutline)
                    continue
                end
                centrePoint = mean(thisOutline(~isnan(thisOutline(:,1)),:), 1);
                switch options.FieldLabels
                    case 'cut'
                        labelText = sprintf('c = %.2f', frameCuts(ith_frame, ith_member));
                    case 'expansion'
                        labelText = sprintf('e = %.2f', frameExpansions(ith_frame, ith_member));
                    otherwise
                        labelText = sprintf('c = %.2f\ne = %.2f', frameCuts(ith_frame, ith_member), frameExpansions(ith_frame, ith_member));
                end
                text(axesHandle, centrePoint(1), centrePoint(2), labelText, 'HorizontalAlignment','center', ...
                    'VerticalAlignment','middle', 'FontSize', 8, 'Color', [0.1 0.1 0.1]);
            end
        end

        axis(axesHandle,'equal');
        axis(axesHandle,axisLimits);
        axis(axesHandle,'off');
        if strcmp(options.Alignment,'cut')
            title(axesHandle, sprintf('Every shape cut by c = %.2f', values(ith_frame)), 'FontWeight','normal');
        else
            title(axesHandle, sprintf('Every shape grown from its seed by e = %.2f', values(ith_frame)), 'FontWeight','normal');
        end
        drawnow;
        if flag_save_gif
            frames{ith_frame} = print(figHandle,'-RGBImage','-r0');
        end
    end
    warning(polyWarningState);

    if flag_save_gif
        % One colour map for all frames, so that colours do not flicker;
        % the background's own colour is kept exactly (as in
        % fcn_VSkel_animateVertexSkeleton, W020)
        Ncolors = 64;
        if ~strcmp(options.FieldLabels,'none')
            Ncolors = 256;
        end
        [~,colorMap] = rgb2ind(cat(1,frames{:}),Ncolors-1,'nodither');
        backgroundColor = double(reshape(frames{1}(1,1,:),1,3))/255;
        colorMap = [colorMap; backgroundColor];
        for ith_frame = 1:Nframes
            frameImage = rgb2ind(frames{ith_frame},colorMap,'nodither');
            if 1==ith_frame
                imwrite(frameImage,colorMap,options.GifFile,'gif','LoopCount',Inf,'DelayTime',frameDelays(ith_frame));
            else
                imwrite(frameImage,colorMap,options.GifFile,'gif','WriteMode','append','DelayTime',frameDelays(ith_frame));
            end
        end
    end

    % A hidden figure was only for making the frames
    if ~flag_do_plots
        close(figHandle);
    end
end

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_do_plots
    % Nothing more to do: the last frame is left in the figure
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|  |_|\__,_|_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_outlineShape
function shape = fcn_INTERNAL_outlineShape(outlinePoints)
% The area an outline encloses, as a polyshape: its loops with area only
% (loops of a line segment or a point are left out), counter-clockwise
% loops joined, clockwise loops (holes) taken away. (The same rule as in
% fcn_VSkel_fieldAtValue.)
shape = polyshape();
holes = polyshape();
loopBreaks = [0; find(isnan(outlinePoints(:,1))); size(outlinePoints,1)+1];
for ith_loop = 1:numel(loopBreaks)-1
    thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1, :);
    if size(thisLoop,1) < 4
        continue
    end
    loopArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
    if loopArea > 0
        shape = union(shape, polyshape(thisLoop(1:end-1,:)));
    elseif loopArea < 0
        holes = union(holes, polyshape(flipud(thisLoop(1:end-1,:))));
    end
end
if holes.NumRegions > 0
    shape = subtract(shape, holes);
end
end % Ends fcn_INTERNAL_outlineShape

%% fcn_INTERNAL_hasArea
function flagHasArea = fcn_INTERNAL_hasArea(outlinePoints)
% True when an outline has a loop that encloses area (more than 3 rows
% between NaN rows, and a non-zero shoelace area)
flagHasArea = false;
loopBreaks = [0; find(isnan(outlinePoints(:,1))); size(outlinePoints,1)+1];
for ith_loop = 1:numel(loopBreaks)-1
    thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1, :);
    if size(thisLoop,1) >= 4
        loopArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
        if abs(loopArea) > 0
            flagHasArea = true;
            return
        end
    end
end
end % Ends fcn_INTERNAL_hasArea
