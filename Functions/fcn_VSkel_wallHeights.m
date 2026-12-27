function [heights, strips] = fcn_VSkel_wallHeights(firstStep, points, options)
% fcn_VSkel_wallHeights
% For any points inside a shape: how far each wall must move inward to reach
% them, or inf where a wall never gets there. The smallest of a point's
% heights is the cut at which the shape's edge sweeps over it, and the wall
% that has it is the wall that does so; along the vertex skeleton, two walls
% share the smallest. No skeleton is found.
%
% FORMAT:
%
%       [heights, strips] = fcn_VSkel_wallHeights(firstStep, points, (FigNum=figNum))
%
%      The optional input is given as a Name=Value pair after the required
%      inputs.
%
% INPUTS:
%
%      firstStep: the output of fcn_VSkel_findFirstStep.
%
%      points: P-by-2, xy points inside the shape. (zeros(0,2) to get only
%      the strips.)
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the points in, coloured by the cut
%      that sweeps them. If empty (the default), no plot is made. If set to
%      -1, skips the input checks and debugging, makes no plot, and runs as
%      fast as it can.
%
% OUTPUTS:
%
%      heights: P-by-W, one row per point, one column per wall of firstStep.
%
%      strips: what each wall sweeps, cut into bands between which the two
%      ends of its strip run straight. One row per band in each field: the
%      Wall; its Origin and Direction; from LowCut to HighCut (inf for the
%      last band of each wall); the band's left end, at
%      Left + LeftSlope*(cut - LowCut) along the wall; and its right end,
%      with Right and RightSlope.
%
% DEPENDENCIES:
%
%      fcn_VSkel_findInwardPaths
%
% EXAMPLES:
%
%       % The cut that sweeps each point of a grid over a floor plan
%       firstStep = fcn_VSkel_findFirstStep(fcn_VSkel_loadTestShape('showcase floor plan'));
%       [x, y] = meshgrid(0:0.2:20, 0:0.2:14);
%       isInside = inpolygon(x, y, firstStep.Loops{1}(:,1), firstStep.Loops{1}(:,2));
%       heights = fcn_VSkel_wallHeights(firstStep, [x(isInside) y(isInside)], FigNum=1);
%
%       See the script:
%       script_test_fcn_VSkel_wallHeights for a full test suite.
%
% This function was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W061, W062)

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - walls with different weights are not handled


% Declare the inputs; the checks are in the gated section below
arguments
    firstStep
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
        % Check the firstStep input: the structure fcn_VSkel_findFirstStep gives
        if ~isstruct(firstStep) || ~isscalar(firstStep) || ~all(isfield(firstStep, {'Start','End','Next','Length','Direction','Normal','CornerVelocity','IsInward','Size'}))
            error('VSkel:badInput','The firstStep input must be the structure that fcn_VSkel_findFirstStep gives.');
        end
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

[~, reach] = fcn_VSkel_findInwardPaths(firstStep, FigNum=-1);
strips = fcn_INTERNAL_findStrips(firstStep, reach);

% How high each point is above each wall's line, and how far along it. A
% wall counts for a point that is inside one of its bands
Nwalls = numel(reach);
Npoints = size(points,1);
tolerance = 1E-9*firstStep.Size;
allHeights = points*firstStep.Normal'    - sum(firstStep.Start.*firstStep.Normal,2)';
allAlong   = points*firstStep.Direction' - sum(firstStep.Start.*firstStep.Direction,2)';
isReached = false(Npoints,Nwalls);
for ith_band = 1:numel(strips.Wall)
    wall = strips.Wall(ith_band);
    aboveLow = allHeights(:,wall) - strips.LowCut(ith_band);
    isReached(:,wall) = isReached(:,wall) | (aboveLow >= -tolerance & allHeights(:,wall) <= strips.HighCut(ith_band) + tolerance ...
        & allAlong(:,wall) >= strips.Left(ith_band)  + strips.LeftSlope(ith_band)*aboveLow  - tolerance*(1 + abs(strips.LeftSlope(ith_band))) ...
        & allAlong(:,wall) <= strips.Right(ith_band) + strips.RightSlope(ith_band)*aboveLow + tolerance*(1 + abs(strips.RightSlope(ith_band))));
end
heights = allHeights;
heights(~isReached) = inf;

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

    scatter(axesHandle, points(:,1), points(:,2), 14, min(heights,[],2), 'filled');
    gaps = nan(Nwalls,1);
    xValues = [firstStep.Start(:,1) firstStep.End(:,1) gaps]';
    yValues = [firstStep.Start(:,2) firstStep.End(:,2) gaps]';
    plot(axesHandle, xValues(:), yValues(:), '-', 'Color', 0.2*[1 1 1], 'LineWidth', 2);
    barHandle = colorbar(axesHandle);
    ylabel(barHandle, 'cut that sweeps the point');
    title(axesHandle, 'When each point is swept', 'FontWeight','normal');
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

%% fcn_INTERNAL_findStrips
function strips = fcn_INTERNAL_findStrips(walls, reach)
% Each wall's strip cut into bands between which its two ends run straight.
% The last band of every wall has no upper end
Nwalls = numel(reach);
bandRows = cell(Nwalls,1);
for ith_wall = 1:Nwalls
    left  = reach(ith_wall).Left;
    right = reach(ith_wall).Right;
    bandCuts = sort([left(:,1); right(:,1)]);
    bandCuts = bandCuts([true; diff(bandCuts) > 1E-12*walls.Size]); % rows a rounding apart are one
    leftEnds  = fcn_INTERNAL_endAtCut(left, bandCuts);
    rightEnds = fcn_INTERNAL_endAtCut(right, bandCuts);
    bandHeights = diff(bandCuts);
    bandRows{ith_wall} = [ith_wall*ones(numel(bandCuts),1), bandCuts, [bandCuts(2:end); inf], ...
        leftEnds, [diff(leftEnds)./bandHeights; 0], rightEnds, [diff(rightEnds)./bandHeights; 0]];
end
bandRows = vertcat(zeros(0,7), bandRows{:});
strips.Wall       = bandRows(:,1);
strips.Origin     = walls.Start(strips.Wall,:);
strips.Direction  = walls.Direction(strips.Wall,:);
strips.LowCut     = bandRows(:,2);
strips.HighCut    = bandRows(:,3);
strips.Left       = bandRows(:,4);
strips.LeftSlope  = bandRows(:,5);
strips.Right      = bandRows(:,6);
strips.RightSlope = bandRows(:,7);
end % Ends fcn_INTERNAL_findStrips

%% fcn_INTERNAL_endAtCut
function endPositions = fcn_INTERNAL_endAtCut(reachRows, someCuts)
% Where one end of a strip is at these cuts: straight between its rows, and
% square to the wall past the last one
if size(reachRows,1)==1
    endPositions = reachRows(1,2)*ones(size(someCuts));
else
    endPositions = interp1(reachRows(:,1), reachRows(:,2), min(someCuts, reachRows(end,1)));
end
end % Ends fcn_INTERNAL_endAtCut
