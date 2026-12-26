function outlinePoints = fcn_VSkel_shapeAtCutDirect(loops, thisCut, options)
% fcn_VSkel_shapeAtCutDirect
% The outline of a shape after every wall has moved inward by thisCut,
% worked out straight from the shape's loops, without its vertex skeleton.
% Use it when only a few cuts are wanted. For many cuts of one shape,
% find the skeleton once and use fcn_VSkel_storeSkeleton and
% fcn_VSkel_shapeAtCut: each further cut then costs almost nothing.
%
% METHOD:
%
%      As a wall moves inward it sweeps a strip. The shape at the cut is the
%      starting shape less the strips of all its walls. What matters is where
%      a strip ends sideways (the wall's reach):
%         - at an outward corner, square to the wall;
%         - at an inward (reflex) corner, along the path of that corner,
%           until the path runs into a wall of the starting shape, or into
%           the path of another inward corner that got there first; from
%           there on, square to the wall.
%      When several paths meet at one moment and leave a new inward corner, a
%      new path starts there.
%
%      The outline is found wall by wall: of each moved wall, within its
%      reach, the parts no other strip has swept are kept, and joined end to
%      start. MATLAB's polyshape is not used: subtracting the strips with it
%      lost a hole at the very cut where the hole's corner touches a wall.
%
%      ERRORS: if the parts do not join into closed loops, the function stops
%      with the identifier 'VSkel:shapeAtCutDirectOpen'; it does not return a
%      wrong shape.
%
%      The study behind this method, its evidence and
%      its limits: section 6 of
%      Documents/Documentation_VertexSkeleton_research_convexPieces.md.
%
% FORMAT:
%
%       outlinePoints = fcn_VSkel_shapeAtCutDirect(loops, thisCut, (FigNum=figNum))
%
%      The optional input is given as a Name=Value pair after the required
%      inputs.
%
% INPUTS:
%
%      loops: the shape, as for fcn_VSkel_polytopeFindVertexSkeleton: a
%      closed loop (an (N+1)-by-2 matrix of xy points whose last row repeats
%      the first), or a cell array of closed loops, outer loops
%      counter-clockwise and holes clockwise. The loops are tidied first by
%      fcn_VSkel_polytopeCleanLoops, which warns when it has to clean up.
%
%      thisCut: one number, 0 or more: how far every wall has moved inward.
%      A negative cut (growing the shape outward) is an error, also with
%      FigNum=-1.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the outline in. If empty (the
%      default), no plot is made. If set to -1, skips the check of loops and
%      debugging, makes no plot, and runs as fast as it can. The check of
%      thisCut always runs (in the arguments block).
%
% OUTPUTS:
%
%      outlinePoints: a P-by-2 matrix of xy points, in the form of
%      fcn_VSkel_shapeAtCut: each loop of the shape at the cut, closed (its
%      first point repeated at its end), with a NaN row after each loop;
%      outer loops counter-clockwise, holes clockwise. zeros(0,2) once no
%      area is left. Two differences from fcn_VSkel_shapeAtCut:
%         - parts without area are left out: the line that remains where two
%           parallel walls meet is not given, nor is any part smaller than
%           1e-12 times the square of the shape's size;
%         - a point in the middle of a straight wall is not given.
%
% DEPENDENCIES:
%
%      fcn_VSkel_checkInput
%      fcn_VSkel_polytopeCleanLoops
%
% EXAMPLES:
%
%       % The showcase floor plan with every wall moved in by 0.4
%       loops = fcn_VSkel_loadTestShape('showcase floor plan');
%       outlinePoints = fcn_VSkel_shapeAtCutDirect(loops, 0.4, FigNum=1);
%
%       See the script:
%       script_test_fcn_VSkel_shapeAtCutDirect for a full test suite.
%
% This function was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write, from the study script_study_VSkel_neighbourClipW055
%   % (VertexSkeleton W055, Q197 B)

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - walls with different weights are not handled


% Declare the inputs. thisCut is checked here, every call. The other inputs
% are only named, with the option defaults: the rest of the checks are in
% the gated section below, which can be skipped with FigNum=-1 or the
% MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS variable.
arguments
    loops
    thisCut {fcn_VSkel_checkInput(thisCut,'1column_of_numbers',[1 1])}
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
        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the loops input: one loop, or a cell array of loops, each
        % with two columns
        loopsToCheck = loops;
        if ~iscell(loopsToCheck)
            loopsToCheck = {loopsToCheck};
        end
        if isempty(loopsToCheck) || ~all(cellfun(@(oneLoop) isnumeric(oneLoop) && size(oneLoop,2)==2 && size(oneLoop,1)>=2, loopsToCheck))
            error('VSkel:badInput','The loops input must be a closed loop of xy points (two columns), or a cell array of such loops.');
        end

        % (thisCut is checked by the arguments block above)
    end
end

% A negative cut is always an error (a cheap check, kept in fast mode too)
if thisCut < 0
    error('VSkel:shapeAtCutNegative', ['fcn_VSkel_shapeAtCutDirect was given a negative cut (%g). It only shrinks a shape ' ...
        '(cuts of 0 or more); to grow a shape outward, use fcn_VSkel_openSpaceSkeleton.'], thisCut);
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

% Tidy the loops and group them into pieces: each outer loop with its holes
[cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops(loops, FigNum=-1);

outlinePoints = zeros(0,2);
for ith_piece =1:max([loopInfo.PieceOfLoop; 0])
    pieceLoops = cleanLoops(loopInfo.PieceOfLoop==ith_piece);
    if size(pieceLoops{1},1) < 4
        continue % a point or a line: no area
    end

    % Work with the piece moved to the origin and scaled to a size of 1, so
    % that the tolerances fit any shape
    piecePoints = vertcat(pieceLoops{:});
    pieceOrigin = min(piecePoints,[],1);
    pieceSize   = max(max(piecePoints,[],1) - pieceOrigin);
    unitLoops   = cellfun(@(oneLoop) (oneLoop - pieceOrigin)/pieceSize, pieceLoops, 'UniformOutput', false);

    walls = fcn_INTERNAL_findWalls(unitLoops);
    if thisCut/pieceSize < 1E-11
        % Nothing has moved: the front is the walls themselves
        front = struct('Start',walls.Start,'End',walls.End,'Direction',walls.Direction);
    else
        reach = fcn_INTERNAL_findReach(walls, thisCut/pieceSize);
        front = fcn_INTERNAL_findFront(walls, reach, thisCut/pieceSize, unitLoops);
    end

    outlineOfPiece = fcn_INTERNAL_joinFront(front);
    outlinePoints = [outlinePoints; outlineOfPiece*pieceSize + pieceOrigin]; %#ok<AGROW>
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

    % The outline at the start (cut 0) thin gray, the outline at this cut
    % thick blue (the NaN rows break the line between loops)
    for ith_loop = 1:numel(cleanLoops)
        plot(axesHandle, cleanLoops{ith_loop}(:,1), cleanLoops{ith_loop}(:,2), '-', 'Color', 0.6*[1 1 1], 'LineWidth', 1);
    end
    if ~isempty(outlinePoints)
        plot(axesHandle, outlinePoints(:,1), outlinePoints(:,2), '.-', 'Color', [0 0.25 0.6], 'LineWidth', 2, 'MarkerSize', 12);
    end
    title(axesHandle, sprintf('Shape at a cut of %g', thisCut), 'FontWeight','normal');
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

%% fcn_INTERNAL_findWalls
function walls = fcn_INTERNAL_findWalls(pieceLoops)
% The walls of all the loops of one piece, one row per wall: where it starts
% and ends, its unit direction, its inward unit normal (the inside is on the
% left), its length, and the row of the wall that follows it
walls = struct('Start',zeros(0,2),'End',zeros(0,2),'Next',zeros(0,1));
for ith_loop = 1:numel(pieceLoops)
    corners  = pieceLoops{ith_loop}(1:end-1,:);
    Ncorners = size(corners,1);
    Nbefore  = size(walls.Start,1);
    walls.Start = [walls.Start; corners];
    walls.End   = [walls.End; corners([2:Ncorners 1],:)];
    walls.Next  = [walls.Next; Nbefore + [2:Ncorners 1]'];
end
walls.Length    = vecnorm(walls.End - walls.Start,2,2);
walls.Direction = (walls.End - walls.Start)./walls.Length;
walls.Normal    = [-walls.Direction(:,2) walls.Direction(:,1)];
end % Ends fcn_INTERNAL_findWalls

%% fcn_INTERNAL_findReach
function reach = fcn_INTERNAL_findReach(walls, lastCut)
% How far along itself each wall's strip reaches, at every cut up to
% lastCut. reach(w).Left and reach(w).Right are the two ends of the strip,
% as rows of [cut, position along the wall]; past the last row the strip's
% end runs square to the wall.
%
% The paths of the inward corners are followed in order of time (the cut).
% A path stops at a wall of the starting shape, or where it runs into a path
% whose corner passed there earlier or at the same moment.
tolerance     = 1E-9;  % for places (the piece has a size of 1)
sameTimeLimit = 1E-10; % for cuts: paths that meet closer than this meet at one moment

Nwalls = size(walls.Start,1);
reach = struct('Left',cell(Nwalls,1),'Right',[]);
for ith_wall = 1:Nwalls
    reach(ith_wall).Left  = [0 0];
    reach(ith_wall).Right = [0 walls.Length(ith_wall)];
end

% The inward corners: where the next wall turns to the right
nextDirection = walls.Direction(walls.Next,:);
turnSine = fcn_INTERNAL_cross(walls.Direction, nextDirection);
wallsIn = find(turnSine < -1E-12);
if isempty(wallsIn)
    return
end

% One row per path: the walls on its two sides (WallIn runs into the
% corner, WallOut leaves it), where and when it starts, how far it moves for
% a cut of 1, how long it lasts, and when it would hit a wall
paths = struct('WallIn',zeros(0,1),'WallOut',zeros(0,1),'Start',zeros(0,2),'StartCut',zeros(0,1), ...
    'Velocity',zeros(0,2),'Duration',zeros(0,1),'WallHit',zeros(0,1));
paths = fcn_INTERNAL_addPaths(paths, walls, wallsIn, walls.Next(wallsIn), walls.End(wallsIn,:), zeros(numel(wallsIn),1), tolerance);
isMoving = true(numel(wallsIn),1);
[timeAlong, isHeadOn, gap] = fcn_INTERNAL_crossings(paths, tolerance);

while any(isMoving)
    speeds = vecnorm(paths.Velocity,2,2);

    % When would each path stop? timeAlong(i,j) is how long path i takes to
    % its crossing with path j, so timeAlong' is how long path j takes.
    % Paths that run head-on into each other meet between them, or where the
    % other one has already stopped
    timeMine  = timeAlong;
    timeOther = timeAlong';
    if any(isHeadOn,'all')
        [ith_path, jth_path] = find(isHeadOn);
        rows = sub2ind(size(isHeadOn), ith_path, jth_path);
        otherTime = (paths.StartCut(ith_path) - paths.StartCut(jth_path) + gap(rows)./speeds(ith_path)) ./ (1 + speeds(jth_path)./speeds(ith_path));
        otherTime = max(0, min(paths.Duration(jth_path), otherTime));
        timeOther(rows) = otherTime;
        timeMine(rows)  = (gap(rows) - otherTime.*speeds(jth_path))./speeds(ith_path);
    end
    slack = tolerance./speeds';
    otherWasThere = timeOther >= -slack & timeOther <= paths.Duration' + slack ...
        & paths.StartCut + timeMine >= paths.StartCut' + timeOther - sameTimeLimit;
    timeMine(~otherWasThere | timeMine.*speeds <= tolerance) = inf;
    timeToStop = min([paths.WallHit timeMine],[],2);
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
        if isscalar(group)
            continue
        end
        backAngles = atan2(-paths.Velocity(group,2), -paths.Velocity(group,1));
        for ith_member = 1:numel(group)
            clockwiseTurn = mod(backAngles(ith_member) - backAngles, 2*pi);
            clockwiseTurn(ith_member) = inf;
            [turnToNext, nextMember] = min(clockwiseTurn);
            wallIn  = paths.WallIn(group(ith_member));
            wallOut = paths.WallOut(group(nextMember));
            if turnToNext > pi + 1E-9 && fcn_INTERNAL_cross(walls.Direction(wallIn,:), walls.Direction(wallOut,:)) < -1E-9
                newIn(end+1,1)    = wallIn; %#ok<AGROW>
                newOut(end+1,1)   = wallOut; %#ok<AGROW>
                newStart(end+1,:) = stopPlaces(ith_stop,:); %#ok<AGROW>
                newCut(end+1,1)   = now; %#ok<AGROW>
            end
        end
    end
    if ~isempty(newIn)
        paths = fcn_INTERNAL_addPaths(paths, walls, newIn, newOut, newStart, newCut, tolerance);
        isMoving = [isMoving; true(numel(newIn),1)]; %#ok<AGROW>
        [timeAlong, isHeadOn, gap] = fcn_INTERNAL_crossings(paths, tolerance);
    end
end

% Paths still moving are followed to the cut asked for
paths.Duration(isMoving) = max(0, lastCut - paths.StartCut(isMoving));

% The ends of the strips: along each path (a path that starts where others
% met comes after them, so the rows stay in order of the cut)
pathEnds = paths.Start + paths.Duration.*paths.Velocity;
endCuts  = paths.StartCut + paths.Duration;
for ith_path = 1:numel(endCuts)
    wallIn  = paths.WallIn(ith_path);
    wallOut = paths.WallOut(ith_path);
    if paths.Duration(ith_path) <= 1E-12
        continue
    end
    reach(wallIn).Right(end+1,:) = [endCuts(ith_path), (pathEnds(ith_path,:) - walls.Start(wallIn,:))*walls.Direction(wallIn,:)'];
    reach(wallOut).Left(end+1,:) = [endCuts(ith_path), (pathEnds(ith_path,:) - walls.Start(wallOut,:))*walls.Direction(wallOut,:)'];
end
end % Ends fcn_INTERNAL_findReach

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

%% fcn_INTERNAL_crossings
function [timeAlong, isHeadOn, gap] = fcn_INTERNAL_crossings(paths, tolerance)
% For every pair of paths: timeAlong(i,j), how long path i takes to where
% its line crosses that of path j (inf if the lines are parallel);
% isHeadOn(i,j), true if they run straight at each other; and the gap
% between their starts
velocityX = paths.Velocity(:,1); velocityY = paths.Velocity(:,2);
gapX = paths.Start(:,1)' - paths.Start(:,1);   % from path i (row) to path j (column)
gapY = paths.Start(:,2)' - paths.Start(:,2);
speeds = vecnorm(paths.Velocity,2,2);
crossVelocity = velocityX.*velocityY' - velocityY.*velocityX';
isParallel = abs(crossVelocity) <= 1E-12*(speeds.*speeds');
timeAlong = (gapX.*velocityY' - gapY.*velocityX')./crossVelocity;
timeAlong(isParallel) = inf;
gap = hypot(gapX, gapY);
isHeadOn = isParallel & abs(gapX.*velocityY - gapY.*velocityX) < tolerance*speeds ...
    & velocityX.*velocityX' + velocityY.*velocityY' < 0 ...
    & gapX.*velocityX + gapY.*velocityY > 0;
end % Ends fcn_INTERNAL_crossings

%% fcn_INTERNAL_cutIntoBands
function bands = fcn_INTERNAL_cutIntoBands(reach, thisCut)
% Each wall's strip up to this cut, cut into bands between which its two
% ends run straight. Row k is a band of wall bands.Wall(k), from LowCut to
% HighCut; its left end is at Left + LeftSlope*(cut - LowCut) along the
% wall, and its right end likewise
bands = struct('Wall',zeros(0,1),'LowCut',zeros(0,1),'HighCut',zeros(0,1), ...
    'Left',zeros(0,1),'LeftSlope',zeros(0,1),'Right',zeros(0,1),'RightSlope',zeros(0,1));
for ith_wall = 1:numel(reach)
    allCuts = unique([reach(ith_wall).Left(:,1); reach(ith_wall).Right(:,1); thisCut]);
    allCuts = allCuts(allCuts <= thisCut);
    allCuts([diff(allCuts) < 1E-12; false]) = [];   % rows a rounding apart are one
    allCuts(1) = 0;
    leftEnds  = fcn_INTERNAL_endAtCut(reach(ith_wall).Left,  allCuts);
    rightEnds = fcn_INTERNAL_endAtCut(reach(ith_wall).Right, allCuts);
    heights = diff(allCuts);
    bands.Wall       = [bands.Wall; ith_wall*ones(numel(heights),1)];
    bands.LowCut     = [bands.LowCut; allCuts(1:end-1)];
    bands.HighCut    = [bands.HighCut; allCuts(2:end)];
    bands.Left       = [bands.Left; leftEnds(1:end-1)];
    bands.LeftSlope  = [bands.LeftSlope; diff(leftEnds)./heights];
    bands.Right      = [bands.Right; rightEnds(1:end-1)];
    bands.RightSlope = [bands.RightSlope; diff(rightEnds)./heights];
end
end % Ends fcn_INTERNAL_cutIntoBands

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

%% fcn_INTERNAL_findFront
function front = fcn_INTERNAL_findFront(walls, reach, thisCut, pieceLoops)
% The parts of the moved walls that bound the shape at this cut. On each
% moved wall, within its reach, whatever another wall's strip has already
% swept is taken away; what is left, and lies inside the starting shape, is
% front. front has one row per part: its start, its end and its direction
minimumLength = 1E-11; % shorter parts are rounding (the piece has a size of 1)
sideStep      = 1E-10; % to decide which side of a line a strip is on

bands = fcn_INTERNAL_cutIntoBands(reach, thisCut);
Nwalls = numel(reach);
endLeft  = arrayfun(@(oneReach) fcn_INTERNAL_endAtCut(oneReach.Left,  thisCut), reach);
endRight = arrayfun(@(oneReach) fcn_INTERNAL_endAtCut(oneReach.Right, thisCut), reach);

front = struct('Start',zeros(0,2),'End',zeros(0,2),'Direction',zeros(0,2));
middles = zeros(0,2);
for ith_wall = 1:Nwalls
    if endRight(ith_wall) - endLeft(ith_wall) < minimumLength
        continue
    end
    direction = walls.Direction(ith_wall,:);
    normal    = walls.Normal(ith_wall,:);
    lineStart = walls.Start(ith_wall,:) + thisCut*normal;

    % This moved wall as seen from every wall: a point s along it is at the
    % height h0 + s*hSlope above that wall, and at p0 + s*pSlope along it
    fromWalls = lineStart - walls.Start;
    h0 = sum(fromWalls.*walls.Normal,2);     hSlope = walls.Normal*direction';
    p0 = sum(fromWalls.*walls.Direction,2);  pSlope = walls.Direction*direction';

    % A point of it is in a band when it is above the band's low side, below
    % its high side, right of its left end and left of its right end: four
    % conditions of the form constant + s*slope >= 0
    v = bands.Wall;
    aboveLow = h0(v) - bands.LowCut;
    constants = [aboveLow, bands.HighCut - h0(v), ...
        p0(v) - bands.Left - bands.LeftSlope.*aboveLow, bands.Right + bands.RightSlope.*aboveLow - p0(v)];
    slopes = [hSlope(v), -hSlope(v), pSlope(v) - bands.LeftSlope.*hSlope(v), bands.RightSlope.*hSlope(v) - pSlope(v)];

    % Where the wall runs along a side of a band, the slope is zero and the
    % band counts if it lies just inside the wall (a small step along the
    % normal): then the wall has nothing left in front of it there
    hStep = sideStep*(walls.Normal*normal');  pStep = sideStep*(walls.Direction*normal');
    steps = [hStep(v), -hStep(v), pStep(v) - bands.LeftSlope.*hStep(v), bands.RightSlope.*hStep(v) - pStep(v)];
    isFlat = abs(slopes) <= 1E-12*(1 + abs([zeros(numel(v),2) bands.LeftSlope bands.RightSlope]));
    isOutside = any(isFlat & constants + steps <= 0, 2) | v==ith_wall;

    limits = -constants./slopes;
    lowLimits  = limits;  lowLimits(isFlat | slopes<0)  = -inf;
    highLimits = limits;  highLimits(isFlat | slopes>0) = inf;
    sweptFrom = max(lowLimits,[],2);
    sweptTo   = min(highLimits,[],2);

    % Two moved walls on one line can overlap: the first one keeps the part
    isSameLine = (1:Nwalls)' < ith_wall & abs(h0 - thisCut) < sideStep & pSlope > 0 & abs(hSlope) < 1E-9;
    sweptFrom = [sweptFrom(~isOutside); endLeft(isSameLine)  - p0(isSameLine)];
    sweptTo   = [sweptTo(~isOutside);   endRight(isSameLine) - p0(isSameLine)];

    % Take the swept parts away, in order along the wall
    isReal = sweptTo > sweptFrom;
    sweptParts = sortrows([sweptFrom(isReal) sweptTo(isReal)]);
    position = endLeft(ith_wall);
    for ith_part = 1:size(sweptParts,1)+1
        if ith_part <= size(sweptParts,1)
            partEnd = min(sweptParts(ith_part,1), endRight(ith_wall));
        else
            partEnd = endRight(ith_wall);
        end
        if partEnd - position > minimumLength
            front.Start(end+1,:)     = lineStart + position*direction;
            front.End(end+1,:)       = lineStart + partEnd*direction;
            front.Direction(end+1,:) = direction;
            middles(end+1,:) = lineStart + 0.5*(position+partEnd)*direction + sideStep*normal; %#ok<AGROW>
        end
        if ith_part <= size(sweptParts,1)
            position = max(position, sweptParts(ith_part,2));
        end
    end
end

% A strip can run on past the far side of the shape: those parts are not front
allLoops = zeros(0,2);
for ith_loop = 1:numel(pieceLoops)
    allLoops = [allLoops; pieceLoops{ith_loop}; nan nan]; %#ok<AGROW>
end
isInside = inpolygon(middles(:,1), middles(:,2), allLoops(1:end-1,1), allLoops(1:end-1,2));
front.Start     = front.Start(isInside,:);
front.End       = front.End(isInside,:);
front.Direction = front.Direction(isInside,:);
end % Ends fcn_INTERNAL_findFront

%% fcn_INTERNAL_joinFront
function outlinePoints = fcn_INTERNAL_joinFront(front)
% Joins the parts of the front, end to start, into closed loops with a NaN
% row after each. The inside is on the left of every part, so outer loops
% come out counter-clockwise and holes clockwise. It is an error if the
% parts do not close: better no shape than a wrong one
Nparts = size(front.Start,1);
nextPart = zeros(Nparts,1);
isTaken = false(Nparts,1);
for ith_part = 1:Nparts
    gaps = vecnorm(front.Start - front.End(ith_part,:),2,2);
    gaps(isTaken) = inf;
    nearestGap = min(gaps);
    if nearestGap > 1E-6
        error('VSkel:shapeAtCutDirectOpen','The outline at this cut does not close (a gap of %g of the shape''s size). Please report the shape and the cut.',nearestGap);
    end
    % Several parts can start here, where the shape touches itself: take the
    % one that turns most to the left, which keeps close to the same inside
    candidates = find(gaps <= nearestGap + 1E-9);
    directionNow = repmat(front.Direction(ith_part,:), numel(candidates), 1);
    turns = atan2(fcn_INTERNAL_cross(directionNow, front.Direction(candidates,:)), sum(directionNow.*front.Direction(candidates,:),2));
    [~, best] = max(turns);
    nextPart(ith_part) = candidates(best);
    isTaken(candidates(best)) = true;
end

outlinePoints = zeros(0,2);
isUsed = false(Nparts,1);
for ith_part = 1:Nparts
    if isUsed(ith_part)
        continue
    end
    loopParts = zeros(0,1);
    thisPart = ith_part;
    while ~isUsed(thisPart)
        isUsed(thisPart) = true;
        loopParts(end+1,1) = thisPart; %#ok<AGROW>
        thisPart = nextPart(thisPart);
    end
    % Leave out points in the middle of a straight wall, and loops without area
    directionsIn  = front.Direction(loopParts([end 1:end-1]),:);
    directionsOut = front.Direction(loopParts,:);
    isStraight = abs(fcn_INTERNAL_cross(directionsIn, directionsOut)) < 1E-10 & sum(directionsIn.*directionsOut,2) > 0;
    corners = front.Start(loopParts(~isStraight),:);
    if size(corners,1) < 3
        continue
    end
    corners = corners([1:end 1],:);
    if abs(0.5*sum(corners(1:end-1,1).*corners(2:end,2) - corners(2:end,1).*corners(1:end-1,2))) < 1E-12
        continue
    end
    outlinePoints = [outlinePoints; corners; nan nan]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_joinFront

%% fcn_INTERNAL_cross
function crossProducts = fcn_INTERNAL_cross(firstVectors, secondVectors)
% The cross product of each pair of rows: positive when the second turns
% left from the first
crossProducts = firstVectors(:,1).*secondVectors(:,2) - firstVectors(:,2).*secondVectors(:,1);
end % Ends fcn_INTERNAL_cross
