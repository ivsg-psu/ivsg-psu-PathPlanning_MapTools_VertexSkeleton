function [canChange, changedWalls] = fcn_VSkel_predictChange(loopsBefore, loopsAfter, points, options)
% fcn_VSkel_predictChange
% When a shape is edited, says where its vertex skeleton can change, without
% finding either skeleton: for each point given, true if the skeleton may be
% different there after the edit, false if it is sure to be the same.
%
% METHOD:
%
%      Each wall sweeps a strip as it moves inward (fcn_VSkel_findInwardPaths,
%      which needs only the skeleton's first step). An edit changes the
%      strips of the walls it touches, and of the few walls whose strips end
%      on the path of an inward corner it touches. A point is swept by
%      whichever wall gets there first. So if a wall whose strip did NOT
%      change gets to a point before every changed strip, old or new, nothing
%      changes there. Everywhere else, something may.
%
%      How far a change goes therefore depends on the edit: along the whole
%      length of the walls it moves, and away from them only as far as the
%      shape is wide there.
%
% FORMAT:
%
%       [canChange, changedWalls] = fcn_VSkel_predictChange(loopsBefore, loopsAfter, points, (FigNum=figNum))
%
%      The optional input is given as a Name=Value pair after the required
%      inputs.
%
% INPUTS:
%
%      loopsBefore, loopsAfter: the shape before and after the edit, each as
%      for fcn_VSkel_polytopeFindVertexSkeleton: a closed loop, or a cell
%      array of closed loops, outer loops counter-clockwise and holes
%      clockwise.
%
%      points: P-by-2, xy points to ask about, inside either shape.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the answer in. If empty (the
%      default), no plot is made. If set to -1, skips the input checks and
%      debugging, makes no plot, and runs as fast as it can.
%
% OUTPUTS:
%
%      canChange: P-by-1, true where the skeleton can change. A point outside
%      either shape is always true.
%
%      changedWalls: the walls whose strips the edit changed, as rows of
%      [x1 y1 x2 y2] of the shape after it.
%
% DEPENDENCIES:
%
%      fcn_VSkel_findFirstStep
%      fcn_VSkel_wallHeights
%
% EXAMPLES:
%
%       % One corner of a square moved: where can its skeleton change?
%       before = [0 0; 9 0; 9 3; 0 3; 0 0];
%       after  = [0 0; 9 0; 9 3; 0 4; 0 0];
%       [x, y] = meshgrid(0.1:0.2:8.9, 0.1:0.2:2.9);
%       canChange = fcn_VSkel_predictChange(before, after, [x(:) y(:)], FigNum=1);
%
%       See the script:
%       script_test_fcn_VSkel_predictChange for a full test suite.
%
% This function was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W061, D085: "whether we can *predict* the
%   % extent(s) of change of the skeleton")

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - walls with different weights are not handled


% Declare the inputs; the checks are in the gated section below
arguments
    loopsBefore
    loopsAfter
    points
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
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
        % (the loops are checked by fcn_VSkel_findFirstStep below)
        % Check the points input: two columns
        if ~isnumeric(points) || size(points,2)~=2
            error('VSkel:badInput','The points input must have two columns, x and y.');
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

if flag_max_speed
    stepBefore = fcn_VSkel_findFirstStep(loopsBefore, FigNum=-1);
    stepAfter  = fcn_VSkel_findFirstStep(loopsAfter, FigNum=-1);
else
    stepBefore = fcn_VSkel_findFirstStep(loopsBefore);
    stepAfter  = fcn_VSkel_findFirstStep(loopsAfter);
end
[heightsBefore, stripsBefore] = fcn_VSkel_wallHeights(stepBefore, points, FigNum=-1);
[heightsAfter,  stripsAfter]  = fcn_VSkel_wallHeights(stepAfter, points, FigNum=-1);

% A wall is unchanged if a wall of the other shape has the same strip, band
% for band
tolerance = 1E-9*max(stepBefore.Size, stepAfter.Size);
textBefore = fcn_INTERNAL_describeStrips(stripsBefore, stepBefore, tolerance);
textAfter  = fcn_INTERNAL_describeStrips(stripsAfter, stepAfter, tolerance);
isSameBefore = fcn_INTERNAL_hasTwin(textBefore, textAfter, tolerance);
isSameAfter  = fcn_INTERNAL_hasTwin(textAfter, textBefore, tolerance);

% Who gets to each point first: a wall that did not change, or one that did?
firstUnchanged = min([heightsAfter(:,isSameAfter) inf(size(points,1),1)],[],2);
firstChanged   = min([heightsBefore(:,~isSameBefore) heightsAfter(:,~isSameAfter) inf(size(points,1),1)],[],2);
canChange = firstChanged <= firstUnchanged + 10*tolerance;
canChange = canChange | ~fcn_INTERNAL_isInside(stepBefore, points) | ~fcn_INTERNAL_isInside(stepAfter, points);
changedWalls = [stepAfter.Start(~isSameAfter,:) stepAfter.End(~isSameAfter,:)];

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
    figHandle = figure(figNum);
    clf(figHandle);
    axesHandle = axes(figHandle);
    hold(axesHandle,'on');
    grid(axesHandle,'on');
    axis(axesHandle,'equal');

    plot(axesHandle, points(canChange,1), points(canChange,2), '.', 'Color', [1 0.65 0.6], 'MarkerSize', 12, 'DisplayName', 'can change');
    plot(axesHandle, points(~canChange,1), points(~canChange,2), '.', 'Color', 0.85*[1 1 1], 'MarkerSize', 12, 'DisplayName', 'stays the same');
    for ith_loop = 1:numel(stepBefore.Loops)
        plot(axesHandle, stepBefore.Loops{ith_loop}(:,1), stepBefore.Loops{ith_loop}(:,2), '-', 'Color', 0.6*[1 1 1], 'LineWidth', 2, 'HandleVisibility', 'off');
    end
    for ith_loop = 1:numel(stepAfter.Loops)
        plot(axesHandle, stepAfter.Loops{ith_loop}(:,1), stepAfter.Loops{ith_loop}(:,2), '-', 'Color', 0.15*[1 1 1], 'LineWidth', 2, 'HandleVisibility', 'off');
    end
    legend(axesHandle, 'Location', 'best');
    title(axesHandle, 'Where the skeleton can change', 'FontWeight','normal');
    xlabel(axesHandle, 'x');
    ylabel(axesHandle, 'y');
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
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_describeStrips
function description = fcn_INTERNAL_describeStrips(strips, firstStep, tolerance)
% Each wall's strip as a list of places: the two ends of each of its bands.
% Two walls with the same list on one line sweep the same strip
description = cell(numel(firstStep.Length),1);
for ith_wall = 1:numel(description)
    rows = strips.Wall==ith_wall;
    lowCuts = strips.LowCut(rows);
    normal = firstStep.Normal(ith_wall,:);
    leftPlaces  = strips.Origin(rows,:) + strips.Left(rows).*strips.Direction(rows,:)  + lowCuts.*normal;
    rightPlaces = strips.Origin(rows,:) + strips.Right(rows).*strips.Direction(rows,:) + lowCuts.*normal;
    list = [leftPlaces rightPlaces];
    keep = [true; max(abs(diff(list,1,1)),[],2) > tolerance];
    description{ith_wall} = [list(keep,:); normal 0 0];
end
end % Ends fcn_INTERNAL_describeStrips

%% fcn_INTERNAL_hasTwin
function hasTwin = fcn_INTERNAL_hasTwin(descriptions, otherDescriptions, tolerance)
% For each wall: does the other shape have a wall with the same strip?
hasTwin = false(numel(descriptions),1);
firstRows = zeros(numel(otherDescriptions),4);
for ith_wall = 1:numel(otherDescriptions)
    firstRows(ith_wall,:) = otherDescriptions{ith_wall}(1,:);
end
for ith_wall = 1:numel(descriptions)
    candidates = find(max(abs(firstRows - descriptions{ith_wall}(1,:)),[],2) <= 10*tolerance);
    for candidate = candidates'
        hasTwin(ith_wall) = hasTwin(ith_wall) || (isequal(size(descriptions{ith_wall}), size(otherDescriptions{candidate})) ...
            && max(abs(descriptions{ith_wall} - otherDescriptions{candidate}),[],'all') <= 10*tolerance);
    end
end
end % Ends fcn_INTERNAL_hasTwin

%% fcn_INTERNAL_isInside
function isInside = fcn_INTERNAL_isInside(firstStep, points)
% Which points are inside the shape (its holes are outside)?
allLoops = zeros(0,2);
for ith_loop = 1:numel(firstStep.Loops)
    allLoops = [allLoops; firstStep.Loops{ith_loop}; nan nan]; %#ok<AGROW>
end
isInside = inpolygon(points(:,1), points(:,2), allLoops(1:end-1,1), allLoops(1:end-1,2));
end % Ends fcn_INTERNAL_isInside
