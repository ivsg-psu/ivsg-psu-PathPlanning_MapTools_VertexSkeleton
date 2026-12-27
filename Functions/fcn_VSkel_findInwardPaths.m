function [paths, reach, dividers] = fcn_VSkel_findInwardPaths(firstStep, options)
% fcn_VSkel_findInwardPaths
% Follows every inward (reflex) corner of a shape along its first direction,
% until it runs into a wall of the starting shape, or into the path of
% another inward corner that got there first. It uses only the first step of
% the vertex skeleton (fcn_VSkel_findFirstStep), and never finds the skeleton
% itself. (In the literature: the motorcycle graph.)
%
% The paths do two jobs:
%    - as cuts, they divide the shape into convex pieces
%      (fcn_VSkel_decomposeToConvex);
%    - they set each wall's reach: how far sideways the strip that a wall
%      sweeps as it moves inward extends. The shape at any cut, and the
%      skeleton, follow from the walls and their reach alone
%      (fcn_VSkel_shapeAtCutDirect, fcn_VSkel_skeletonOfPieces).
% The study behind this, its evidence and its limits: section 6 of
% Documents/Documentation_VertexSkeleton_research_convexPieces.md.
%
% FORMAT:
%
%       [paths, reach, dividers] = fcn_VSkel_findInwardPaths(firstStep, (LastCut=lastCut), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      input, in any order.
%
% INPUTS:
%
%      firstStep: the output of fcn_VSkel_findFirstStep.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      LastCut: follow the paths up to this cut only (quicker when one small
%      cut is wanted). Default is inf: every path to its end.
%
%      FigNum: a figure number to plot the paths in. If empty (the default),
%      no plot is made. If set to -1, skips the input check and debugging,
%      makes no plot, and runs as fast as it can.
%
% OUTPUTS:
%
%      paths: a structure with one row per path in each field:
%         WallIn, WallOut - the walls on its two sides (rows of firstStep):
%                           WallIn runs into the corner, WallOut leaves it
%         Start, End      - where the path starts and stops
%         StartCut        - the cut at which it starts (0, except for a path
%                           that starts where others met)
%         Duration        - the cut it takes from Start to End
%         Velocity        - how it moves for a cut of 1
%
%      reach: one element per wall, with fields Left and Right: the two ends
%      of its strip, as rows of [cut, position along the wall]. Past the
%      last row the strip's end runs square to the wall.
%
%      dividers: D-by-4, rows of [x y directionX directionY]. Where paths
%      met and left more than half a turn without an inward corner, a line
%      from there keeps the pieces convex; it is no path of any corner.
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       % The paths of a floor plan's inward corners
%       firstStep = fcn_VSkel_findFirstStep(fcn_VSkel_loadTestShape('showcase floor plan'));
%       paths = fcn_VSkel_findInwardPaths(firstStep, FigNum=1);
%
%       See the script:
%       script_test_fcn_VSkel_findInwardPaths for a full test suite.
%
% This function was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W062, Q207), moved here from
%   % fcn_VSkel_shapeAtCutDirect, which now calls this. After each stop only
%   % the paths that it can change are worked out again

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - walls with different weights are not handled


% Declare the inputs; the checks are in the gated section below
arguments
    firstStep
    options.LastCut = inf  % Follow the paths up to this cut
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
        % Check the LastCut option: one number, 0 or more
        if ~isnumeric(options.LastCut) || ~isscalar(options.LastCut) || ~(options.LastCut>=0)
            error('VSkel:badInput','The LastCut option must be one number, 0 or more.');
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

lastCut = options.LastCut;
tolerance     = 1E-9*firstStep.Size;  % for places
sameTimeLimit = 1E-10*firstStep.Size; % for cuts: paths that meet closer than this meet at one moment

% At the start each wall's strip is as wide as the wall
Nwalls = size(firstStep.Start,1);
reach = struct('Left',cell(Nwalls,1),'Right',[]);
for ith_wall = 1:Nwalls
    reach(ith_wall).Left  = [0 0];
    reach(ith_wall).Right = [0 firstStep.Length(ith_wall)];
end
dividers = zeros(0,4);

% One row per path. WallHit is how long the path takes to its first wall of
% the starting shape
paths = struct('WallIn',zeros(0,1),'WallOut',zeros(0,1),'Start',zeros(0,2),'End',zeros(0,2),'StartCut',zeros(0,1), ...
    'Velocity',zeros(0,2),'Duration',zeros(0,1),'WallHit',zeros(0,1));
wallsIn = find(firstStep.IsInward);
paths = fcn_INTERNAL_addPaths(paths, firstStep, wallsIn, firstStep.Next(wallsIn), firstStep.End(wallsIn,:), zeros(numel(wallsIn),1), tolerance);
isMoving = true(numel(wallsIn),1);
crossings = fcn_INTERNAL_crossings(paths, tolerance);
[timeToStop, blocker] = fcn_INTERNAL_findStops(paths, crossings, find(isMoving), tolerance, sameTimeLimit);

while any(isMoving)
    stopCut = paths.StartCut + timeToStop;
    stopCut(~isMoving) = inf;
    now = min(stopCut);
    if now >= lastCut
        break % what happens later does not matter for this cut
    end
    stopping = find(stopCut <= now + sameTimeLimit);
    paths.Duration(stopping) = timeToStop(stopping);
    isMoving(stopping) = false;

    % Paths that met at one place may leave a new inward corner there. It
    % lies between two neighbouring paths, on the side where they leave more
    % than half a turn: the wall into the one, and out of the other
    stopPlaces = paths.Start(stopping,:) + paths.Duration(stopping).*paths.Velocity(stopping,:);
    isGrouped = false(numel(stopping),1);
    newIn = zeros(0,1); newOut = zeros(0,1); newStart = zeros(0,2); newCut = zeros(0,1);
    for ith_stop = 1:numel(stopping)
        if isGrouped(ith_stop)
            continue
        end
        isHere = vecnorm(stopPlaces - stopPlaces(ith_stop,:),2,2) < 10*tolerance;
        isGrouped = isGrouped | isHere;
        group = stopping(isHere);
        if isscalar(group) || fcn_INTERNAL_isOnWall(firstStep, stopPlaces(ith_stop,:), 10*tolerance)
            continue % paths that meet on a wall leave nothing behind it
        end
        backAngles = atan2(-paths.Velocity(group,2), -paths.Velocity(group,1));
        for ith_member = 1:numel(group)
            clockwiseTurn = mod(backAngles(ith_member) - backAngles, 2*pi);
            clockwiseTurn(ith_member) = inf;
            [turnToNext, nextMember] = min(clockwiseTurn);
            if turnToNext <= pi + 1E-9
                continue
            end
            wallIn  = paths.WallIn(group(ith_member));
            wallOut = paths.WallOut(group(nextMember));
            if fcn_INTERNAL_cross(firstStep.Direction(wallIn,:), firstStep.Direction(wallOut,:)) < -1E-9
                newIn(end+1,1)    = wallIn; %#ok<AGROW>
                newOut(end+1,1)   = wallOut; %#ok<AGROW>
                newStart(end+1,:) = stopPlaces(ith_stop,:); %#ok<AGROW>
                newCut(end+1,1)   = now; %#ok<AGROW>
            else
                middleAngle = backAngles(ith_member) - turnToNext/2;
                dividers(end+1,:) = [stopPlaces(ith_stop,:) cos(middleAngle) sin(middleAngle)]; %#ok<AGROW>
            end
        end
    end

    if ~isempty(newIn)
        paths = fcn_INTERNAL_addPaths(paths, firstStep, newIn, newOut, newStart, newCut, tolerance);
        isMoving = [isMoving; true(numel(newIn),1)]; %#ok<AGROW>
        crossings = fcn_INTERNAL_crossings(paths, tolerance);
        rows = find(isMoving);
    else
        % A path that has stopped can no longer block the ones it would have
        % blocked further on; nothing else changes
        rows = find(isMoving & ismember(blocker, stopping));
    end
    timeToStop(end+1:numel(isMoving),1) = inf;
    blocker(end+1:numel(isMoving),1) = 0;
    [timeToStop(rows), blocker(rows)] = fcn_INTERNAL_findStops(paths, crossings, rows, tolerance, sameTimeLimit);
end

% Paths still moving are followed to the cut asked for
if isinf(lastCut) && any(isMoving)
    error('VSkel:pathNeverStops','The path of an inward corner runs out of the shape. Please check that no loop crosses itself.');
end
paths.Duration(isMoving) = max(0, lastCut - paths.StartCut(isMoving));
paths.End = paths.Start + paths.Duration.*paths.Velocity;
paths = rmfield(paths,'WallHit');

% The ends of the strips: along each path (a path that starts where others
% met comes after them, so the rows stay in order of the cut)
endCuts = paths.StartCut + paths.Duration;
for ith_path = 1:numel(endCuts)
    if paths.Duration(ith_path) <= 1E-12*firstStep.Size
        continue
    end
    wallIn  = paths.WallIn(ith_path);
    wallOut = paths.WallOut(ith_path);
    reach(wallIn).Right(end+1,:) = [endCuts(ith_path), (paths.End(ith_path,:) - firstStep.Start(wallIn,:))*firstStep.Direction(wallIn,:)'];
    reach(wallOut).Left(end+1,:) = [endCuts(ith_path), (paths.End(ith_path,:) - firstStep.Start(wallOut,:))*firstStep.Direction(wallOut,:)'];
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
    figHandle = figure(figNum);
    clf(figHandle);
    axesHandle = axes(figHandle);
    hold(axesHandle,'on');
    grid(axesHandle,'on');
    axis(axesHandle,'equal');

    % The walls dark, the paths red with a dot where each one stops
    Nrows = nan(Nwalls,1);
    xValues = [firstStep.Start(:,1) firstStep.End(:,1) Nrows]';
    yValues = [firstStep.Start(:,2) firstStep.End(:,2) Nrows]';
    plot(axesHandle, xValues(:), yValues(:), '-', 'Color', 0.2*[1 1 1], 'LineWidth', 2);
    Nrows = nan(numel(endCuts),1);
    xValues = [paths.Start(:,1) paths.End(:,1) Nrows]';
    yValues = [paths.Start(:,2) paths.End(:,2) Nrows]';
    plot(axesHandle, xValues(:), yValues(:), '-', 'Color', [0.85 0.1 0.1], 'LineWidth', 2);
    plot(axesHandle, paths.End(:,1), paths.End(:,2), '.', 'Color', [0.85 0.1 0.1], 'MarkerSize', 16);
    title(axesHandle, sprintf('Paths of the inward corners: %d', numel(endCuts)), 'FontWeight','normal');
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

%% fcn_INTERNAL_addPaths
function paths = fcn_INTERNAL_addPaths(paths, walls, wallIn, wallOut, startPoints, startCuts, tolerance)
% Adds paths of inward corners between the walls wallIn and wallOut. For a
% cut of 1 the corner moves so that it ends 1 away from both walls. WallHit
% is how long the path takes to its first wall of the starting shape
normalsIn  = walls.Normal(wallIn,:);
normalsOut = walls.Normal(wallOut,:);
velocities = (normalsIn + normalsOut)./(1 + sum(normalsIn.*normalsOut,2));
wallHit = inf(numel(wallIn),1);
for ith_path = 1:numel(wallIn)
    towardWall = walls.Normal*velocities(ith_path,:)';
    timeToWall = sum((walls.Start - startPoints(ith_path,:)).*walls.Normal,2)./towardWall;
    alongWall  = sum((startPoints(ith_path,:) + timeToWall.*velocities(ith_path,:) - walls.Start).*walls.Direction,2);
    isHit = abs(towardWall)>1E-12 & timeToWall*norm(velocities(ith_path,:))>tolerance ...
        & alongWall>=-tolerance & alongWall<=walls.Length+tolerance;
    isHit([wallIn(ith_path) wallOut(ith_path)]) = false;
    wallHit(ith_path) = min([timeToWall(isHit); inf]);
end
paths.WallIn   = [paths.WallIn; wallIn];
paths.WallOut  = [paths.WallOut; wallOut];
paths.Start    = [paths.Start; startPoints];
paths.StartCut = [paths.StartCut; startCuts];
paths.Velocity = [paths.Velocity; velocities];
paths.Duration = [paths.Duration; inf(numel(wallIn),1)];
paths.WallHit  = [paths.WallHit; wallHit];
end % Ends fcn_INTERNAL_addPaths

%% fcn_INTERNAL_isOnWall
function isOnWall = fcn_INTERNAL_isOnWall(walls, onePoint, tolerance)
% Is this point on a wall of the starting shape?
fromStart = onePoint - walls.Start;
along = sum(fromStart.*walls.Direction,2);
aside = abs(sum(fromStart.*walls.Normal,2));
isOnWall = any(aside < tolerance & along > -tolerance & along < walls.Length + tolerance);
end % Ends fcn_INTERNAL_isOnWall

%% fcn_INTERNAL_crossings
function crossings = fcn_INTERNAL_crossings(paths, tolerance)
% For every pair of paths: TimeAlong(i,j), how long path i takes to where
% its line crosses that of path j (inf if the lines are parallel);
% IsHeadOn(i,j), true if they run straight at each other; and the Gap
% between their starts
velocityX = paths.Velocity(:,1); velocityY = paths.Velocity(:,2);
gapX = paths.Start(:,1)' - paths.Start(:,1);   % from path i (row) to path j (column)
gapY = paths.Start(:,2)' - paths.Start(:,2);
speeds = vecnorm(paths.Velocity,2,2);
crossVelocity = velocityX.*velocityY' - velocityY.*velocityX';
isParallel = abs(crossVelocity) <= 1E-12*(speeds.*speeds');
timeAlong = (gapX.*velocityY' - gapY.*velocityX')./crossVelocity;
timeAlong(isParallel) = inf;
crossings.TimeAlong = timeAlong;
crossings.Gap = hypot(gapX, gapY);
crossings.IsHeadOn = isParallel & abs(gapX.*velocityY - gapY.*velocityX) < tolerance*speeds ...
    & velocityX.*velocityX' + velocityY.*velocityY' < 0 ...
    & gapX.*velocityX + gapY.*velocityY > 0;
end % Ends fcn_INTERNAL_crossings

%% fcn_INTERNAL_findStops
function [timeToStop, blocker] = fcn_INTERNAL_findStops(paths, crossings, rows, tolerance, sameTimeLimit)
% When would each of these paths stop, as things stand, and which path would
% stop it (0: a wall)?
if isempty(rows)
    timeToStop = zeros(0,1);
    blocker = zeros(0,1);
    return
end
speeds = vecnorm(paths.Velocity,2,2);

% timeMine(i,j) is how long path i takes to its crossing with path j, and
% timeOther(i,j) how long path j takes to it. Paths that run head-on into
% each other meet between them, or where the other one has already stopped
timeMine  = crossings.TimeAlong(rows,:);
timeOther = crossings.TimeAlong(:,rows)';
[ith_row, jth_path] = find(crossings.IsHeadOn(rows,:));
if ~isempty(ith_row)
    ith_row  = ith_row(:);
    jth_path = jth_path(:);
    ith_path = rows(ith_row);
    places = sub2ind(size(timeMine), ith_row, jth_path);
    gap = crossings.Gap(sub2ind(size(crossings.Gap), ith_path, jth_path));
    otherTime = (paths.StartCut(ith_path) - paths.StartCut(jth_path) + gap./speeds(ith_path)) ./ (1 + speeds(jth_path)./speeds(ith_path));
    otherTime = max(0, min(paths.Duration(jth_path), otherTime));
    timeOther(places) = otherTime;
    timeMine(places)  = (gap - otherTime.*speeds(jth_path))./speeds(ith_path);
end
slack = tolerance./speeds';
otherWasThere = timeOther >= -slack & timeOther <= paths.Duration' + slack ...
    & paths.StartCut(rows) + timeMine >= paths.StartCut' + timeOther - sameTimeLimit;
timeMine(~otherWasThere | timeMine.*speeds(rows) <= tolerance) = inf;
[timeToStop, blocker] = min([paths.WallHit(rows) timeMine],[],2);
blocker = blocker - 1;
end % Ends fcn_INTERNAL_findStops

%% fcn_INTERNAL_cross
function crossProducts = fcn_INTERNAL_cross(firstVectors, secondVectors)
% The cross product of each pair of rows: positive when the second turns
% left from the first
crossProducts = firstVectors(:,1).*secondVectors(:,2) - firstVectors(:,2).*secondVectors(:,1);
end % Ends fcn_INTERNAL_cross
