function [prunedLoops, nodes, edges, keptEdges] = fcn_VSkel_shapeFromPrunedSkeleton(cut_distance, vertexSkeleton, options)
% fcn_VSkel_shapeFromPrunedSkeleton
% The simpler shape that is left when the outer branches of a shape's vertex
% skeleton are pruned, and the shape is built up again from the rest.
%
% Pruning is by whole branches, as in fcn_VSkel_pruneVertexSkeleton: with
% Levels=1, every branch from a corner of the shape to the first junction
% is removed; Levels=2 then removes the branches that have become dead
% ends; and so on.
%
% Building up: each kept path of the skeleton runs between two walls of the
% shape. The strip from the path out to both walls is put back, for every
% kept path. Where branches were pruned at a junction, the walls on either
% side of the gap are run on until they meet, in one sharp corner if they
% turn by about 110 degrees or less. If they turn by more (at the end of a twig
% they turn by about 180 degrees), they would meet far out in a spike, so a
% flat wall closes the end instead, as far out from the junction as the two
% walls beside it are (Sean, Q190 A). The result has straight walls
% and sharp corners. With Levels=0 it is the original shape.
%
% FORMAT:
%
%       [prunedLoops, nodes, edges, keptEdges] = fcn_VSkel_shapeFromPrunedSkeleton(cut_distance, vertexSkeleton, ...
%           (Levels=levels), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs.
%
% INPUTS:
%
%      cut_distance, vertexSkeleton: the shape's vertex skeleton, as given
%      by fcn_VSkel_polytopeFindVertexSkeleton.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      Levels: how many times the outer branches are pruned, a whole number
%      0 or more (default 1). If nothing is left, that is an error
%      (identifier 'VSkel:prunedAway').
%
%      FigNum: a figure number to plot the original outline, the kept and
%      the pruned paths, and the new shape in. If empty (the default), no
%      plot is made. If set to -1, skips the vertexSkeleton check and
%      debugging, makes no plot, and runs as fast as it can.
%
% OUTPUTS:
%
%      prunedLoops: a cell array of closed loops, the new shape: outer loops
%      counter-clockwise, holes clockwise, as
%      fcn_VSkel_polytopeFindVertexSkeleton takes them.
%
%      nodes, edges, keptEdges: the skeleton as a graph and which of its
%      paths were kept, as fcn_VSkel_pruneVertexSkeleton gives them.
%
% DEPENDENCIES:
%
%      fcn_VSkel_checkInput
%      fcn_VSkel_pruneVertexSkeleton
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_shapeFromPrunedSkeleton for a full test suite.
%
% This function was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton Q190 A, W035): Sean's pruning by whole
%   % branches, with flat ends

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - 2D only, as the rest of the library


% Declare the inputs. cut_distance and Levels are checked here, every call.
arguments
    cut_distance {fcn_VSkel_checkInput(cut_distance,'1column_of_numbers')}
    vertexSkeleton
    options.Levels {fcn_VSkel_checkInput(options.Levels,'positive_1column_of_integers',[1 1])} = 1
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
        % (cut_distance and Levels are checked by the arguments block above)

        % Check the vertexSkeleton input: one entry per cut distance
        if ~isstruct(vertexSkeleton) || ~isfield(vertexSkeleton,'polytope') || length(vertexSkeleton)~=length(cut_distance)
            error('vertexSkeleton must be a structure with a polytope field and one entry per cut distance.');
        end
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed)
    if ~isempty(options.FigNum) % Did the user NOT give an empty figure number?
        figNum = options.FigNum;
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

% The skeleton as a graph, and which paths are kept
[nodes, edges, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=options.Levels, FigNum=-1);
if ~any(keptEdges)
    error('VSkel:prunedAway', 'With Levels=%.0f, every branch of the skeleton is pruned away: nothing is left to build a shape from.', options.Levels);
end
Nnodes = size(nodes,1);

% The two walls each path runs between: the directions from the path
% straight out to them, and how far away they are at its two ends
[leftAngle, rightAngle, wallDistances] = fcn_INTERNAL_wallsOfPaths(cut_distance, vertexSkeleton, nodes, edges);

% Collect the pieces of the new shape, each a small convex polygon
warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
restoreWarnings = onCleanup(@() warning(warningState));
shapePieces = {};
unitAt = @(angle) [cos(angle) sin(angle)];

% 1. The strip beside each kept path, out to its two walls
for ith_edge = find(keptEdges)'
    startNode = nodes(edges(ith_edge,1),:);
    endNode   = nodes(edges(ith_edge,2),:);
    startRadius = wallDistances(ith_edge,1);
    endRadius   = wallDistances(ith_edge,2);
    shapePieces{end+1,1} = [startNode + startRadius*unitAt(rightAngle(ith_edge)); endNode + endRadius*unitAt(rightAngle(ith_edge)); ...
        endNode; endNode + endRadius*unitAt(leftAngle(ith_edge)); startNode + startRadius*unitAt(leftAngle(ith_edge)); startNode]; %#ok<AGROW>
end

% 2. At each node, going round it counter-clockwise from one kept path to
% the next: if the wall left of the one is not the wall right of the next,
% branches were pruned between them, and the gap is filled
for ith_node = 1:Nnodes
    leavingEdges  = find(keptEdges & edges(:,1)==ith_node);
    arrivingEdges = find(keptEdges & edges(:,2)==ith_node);
    if isempty(leavingEdges) && isempty(arrivingEdges)
        continue
    end
    % Every path as if it left this node: its direction, its left and right wall
    pathVectors = [nodes(edges(leavingEdges,2),:) - nodes(ith_node,:); nodes(edges(arrivingEdges,1),:) - nodes(ith_node,:)];
    pathAngles = atan2(pathVectors(:,2), pathVectors(:,1));
    leftWalls  = [leftAngle(leavingEdges); rightAngle(arrivingEdges)];
    rightWalls = [rightAngle(leavingEdges); leftAngle(arrivingEdges)];
    pathRadii  = [wallDistances(leavingEdges,1); wallDistances(arrivingEdges,2)];
    [pathAngles, pathOrder] = sort(pathAngles);
    pathRadii = pathRadii(pathOrder);
    leftWalls = leftWalls(pathOrder);
    rightWalls = rightWalls(pathOrder);
    Npaths = numel(pathAngles);
    for ith_path = 1:Npaths
        next_path = mod(ith_path,Npaths) + 1;
        sectorAngle = mod(pathAngles(next_path) - pathAngles(ith_path), 2*pi);
        if 1==Npaths
            sectorAngle = 2*pi;
        end
        % How much the outline turns between the two walls
        turnAngle = sectorAngle - mod(leftWalls(ith_path) - pathAngles(ith_path), 2*pi) - mod(pathAngles(next_path) - rightWalls(next_path), 2*pi);
        if turnAngle <= 1E-6
            continue   % the same wall, or an inward corner: no gap
        end
        % One corner for a turn of up to 90 degrees, two for 180 (a flat wall
        % between them), four for a full turn (a square), with a quarter
        % corner of slack, so a twig whose walls spread a little still gets
        % one flat end. The junction is this far from both walls
        gapRadius = min(pathRadii(ith_path), pathRadii(next_path));
        Nturns = max(1, ceil(turnAngle/(pi/2) - 0.25));
        stepAngle = turnAngle/Nturns;
        cornerAngles = leftWalls(ith_path) + stepAngle*((1:Nturns)' - 0.5);
        cornerPoints = nodes(ith_node,:) + gapRadius/cos(stepAngle/2)*[cos(cornerAngles) sin(cornerAngles)];
        shapePieces{end+1,1} = [nodes(ith_node,:); nodes(ith_node,:) + gapRadius*unitAt(leftWalls(ith_path)); ...
            cornerPoints; nodes(ith_node,:) + gapRadius*unitAt(rightWalls(next_path))]; %#ok<AGROW>
    end
end

% Join them, and give the result as closed loops
allCorners = vertcat(vertexSkeleton(1).polytope.Vertices);
shapeSize = max(max(allCorners,[],1) - min(allCorners,[],1));
prunedLoops = fcn_INTERNAL_joinPieces(shapePieces, shapeSize);
clear restoreWarnings % warnings as they were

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

    for ith_loop = 1:numel(prunedLoops)
        plot(axesHandle, prunedLoops{ith_loop}(:,1), prunedLoops{ith_loop}(:,2), '-', 'Color', [0 0.25 0.6], 'LineWidth', 2.5);
    end
    for ith_piece = 1:numel(vertexSkeleton(1).polytope)
        thisPiece = vertexSkeleton(1).polytope(ith_piece);
        fcn_INTERNAL_plotLines(axesHandle, thisPiece.Vertices, thisPiece.Faces, [0 0 0], 1);
    end
    fcn_INTERNAL_plotLines(axesHandle, nodes, edges(~keptEdges,1:2), [0.85 0.1 0.1], 1);
    fcn_INTERNAL_plotLines(axesHandle, nodes, edges(keptEdges,1:2), [0.6 0.6 0.6], 1.5);
    title(axesHandle, sprintf('Skeleton pruned by %.0f level(s): the new shape (blue), the original (black)', options.Levels), 'FontWeight','normal');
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
%  |_|  |_|\__,_|_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_wallsOfPaths
function [leftAngle, rightAngle, wallDistances] = fcn_INTERNAL_wallsOfPaths(cut_distance, vertexSkeleton, nodes, edges)
% For each edge of the graph, the directions (angles) from the path straight
% out to the two walls it runs between, left and right of the path as it
% goes from its start node to its end node. A corner's path runs between the
% two walls that meet at that corner. wallDistances has, for the path's start
% and end, how far both walls are: the cut, since every wall has moved in by
% it. But where two parallel walls have met, the line they leave stays as far
% from them as they were from it when they met, however far the cut goes on.
Nedges = size(edges,1);
leftAngle = nan(Nedges,1);
rightAngle = nan(Nedges,1);
wallDistances = edges(:,3:4);
linesBefore = zeros(0,5);   % the lines of the depth before: [x1 y1 x2 y2 distance]
for ith_depth = 1:length(cut_distance)-1
    stepThisDepth = cut_distance(ith_depth+1) - cut_distance(ith_depth);
    rowsThisDepth = find(edges(:,3)==cut_distance(ith_depth) & isnan(leftAngle));
    linesNow = zeros(0,5);
    for ith_piece = 1:numel(vertexSkeleton(ith_depth).polytope)
        thisPiece = vertexSkeleton(ith_depth).polytope(ith_piece);
        if isempty(thisPiece.Faces)
            continue
        end
        % A line: has it been a line since an earlier depth? Then it lies on
        % that depth's line, and its walls are as far away as then
        flagIsLine = 2==size(thisPiece.Vertices,1);
        if flagIsLine
            lineDistance = cut_distance(ith_depth);
            middlePoint = mean(thisPiece.Vertices,1);
            for ith_line = 1:size(linesBefore,1)
                lineStart  = linesBefore(ith_line,1:2);
                lineVector = linesBefore(ith_line,3:4) - lineStart;
                lineLength = norm(lineVector);
                offLine   = abs(lineVector(1)*(middlePoint(2)-lineStart(2)) - lineVector(2)*(middlePoint(1)-lineStart(1)))/lineLength;
                alongLine = (middlePoint - lineStart)*lineVector'/lineLength;
                if offLine < 1E-6*lineLength && alongLine > 0 && alongLine < lineLength
                    lineDistance = linesBefore(ith_line,5);
                end
            end
            linesNow = [linesNow; thisPiece.Vertices(1,:) thisPiece.Vertices(2,:) lineDistance]; %#ok<AGROW>
        end

        % Straight out from each wall: its direction turned right (the
        % inside of the shape is on a wall's left)
        wallVectors = thisPiece.Vertices(thisPiece.Faces(:,2),:) - thisPiece.Vertices(thisPiece.Faces(:,1),:);
        outwardAngles = atan2(-wallVectors(:,1), wallVectors(:,2));
        Ncorners = size(thisPiece.Vertices,1);
        wallOut = zeros(Ncorners,1);
        wallIn  = zeros(Ncorners,1);
        wallOut(thisPiece.Faces(:,1)) = 1:size(thisPiece.Faces,1);
        wallIn(thisPiece.Faces(:,2))  = 1:size(thisPiece.Faces,1);

        pathStarts = thisPiece.Vertices;
        pathEnds   = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*stepThisDepth;
        for ith_corner = 1:Ncorners
            % Which edge of the graph this corner's path is: the one whose two
            % nodes are nearest to the path's two ends
            misfit = sum((nodes(edges(rowsThisDepth,1),:) - pathStarts(ith_corner,:)).^2,2) + sum((nodes(edges(rowsThisDepth,2),:) - pathEnds(ith_corner,:)).^2,2);
            [smallestMisfit, nearestRow] = min(misfit);
            pathVector = pathEnds(ith_corner,:) - pathStarts(ith_corner,:);
            if isempty(smallestMisfit) || smallestMisfit > 1E-6*(pathVector*pathVector')
                continue   % a path the graph left out (of no length)
            end
            % The corner's outgoing wall is on the one side of its path, its
            % incoming wall on the other
            anglesOut = [outwardAngles(wallIn(ith_corner)) outwardAngles(wallOut(ith_corner))];
            sideOfPath = pathVector(1)*sin(anglesOut) - pathVector(2)*cos(anglesOut);
            [~, leftOne] = max(sideOfPath);
            leftAngle(rowsThisDepth(nearestRow))  = anglesOut(leftOne);
            rightAngle(rowsThisDepth(nearestRow)) = anglesOut(3-leftOne);
            if flagIsLine
                wallDistances(rowsThisDepth(nearestRow),:) = lineDistance;
            end
        end
    end
    linesBefore = linesNow;
end
if any(isnan(leftAngle))
    error('VSkel:prunedPathWithoutWalls', 'The walls beside %.0f paths of the skeleton were not found. Please report the shape.', sum(isnan(leftAngle)));
end
end % Ends fcn_INTERNAL_wallsOfPaths

%% fcn_INTERNAL_joinPieces
function joinedLoops = fcn_INTERNAL_joinPieces(shapePieces, shapeSize)
% The union of small polygons, as closed loops: outer loops
% counter-clockwise, holes clockwise. Slits and specks that rounding leaves
% between pieces that share a side (area under 1e-7 of the size squared) are
% filled or dropped, and corners on a straight wall are removed.
pieceAreas = cellfun(@(corners) polyarea(corners(:,1), corners(:,2)), shapePieces);
shapePieces = shapePieces(pieceAreas > 1E-13*shapeSize^2);   % pieces with no area add nothing
pieceShapes = repmat(polyshape(), numel(shapePieces), 1);
for ith_piece = 1:numel(shapePieces)
    pieceShapes(ith_piece) = polyshape(shapePieces{ith_piece});
end
joinedShape = union(pieceShapes);
smallestArea = 1E-7*shapeSize^2;
joinedLoops = {};
for ith_boundary = 1:numboundaries(joinedShape)
    [x, y] = boundary(joinedShape, ith_boundary);
    thisLoop = [x y];
    signedArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
    if abs(signedArea) < smallestArea
        continue
    end
    if (signedArea > 0) == ishole(joinedShape, ith_boundary)
        thisLoop = flipud(thisLoop);
    end
    joinedLoops{end+1,1} = fcn_INTERNAL_straightenWalls(thisLoop, 1E-7*shapeSize); %#ok<AGROW>
end
end % Ends fcn_INTERNAL_joinPieces

%% fcn_INTERNAL_straightenWalls
function thisLoop = fcn_INTERNAL_straightenWalls(thisLoop, tolerance)
% Removes the corners of a closed loop that lie on the straight line between
% their two neighbours (within the tolerance), one at a time
openLoop = thisLoop(1:end-1,:);
ith_corner = 1;
while ith_corner <= size(openLoop,1) && size(openLoop,1) > 3
    Ncorners = size(openLoop,1);
    previousCorner = openLoop(mod(ith_corner-2,Ncorners)+1,:);
    nextCorner     = openLoop(mod(ith_corner,Ncorners)+1,:);
    wallVector = nextCorner - previousCorner;
    shareAlong = max(0, min(1, ((openLoop(ith_corner,:) - previousCorner)*wallVector')/max(wallVector*wallVector', realmin)));
    if norm(openLoop(ith_corner,:) - previousCorner - shareAlong*wallVector) <= tolerance
        openLoop(ith_corner,:) = [];
        ith_corner = max(1, ith_corner-1);   % its neighbour may now be straight too
    else
        ith_corner = ith_corner + 1;
    end
end
thisLoop = [openLoop; openLoop(1,:)];
end % Ends fcn_INTERNAL_straightenWalls

%% fcn_INTERNAL_plotLines
function fcn_INTERNAL_plotLines(axesHandle, points, pairs, lineColor, lineWidth)
% Many lines between pairs of points, with one plot call
Npairs = size(pairs,1);
if 0==Npairs
    return
end
lineX = [points(pairs(:,1),1) points(pairs(:,2),1) nan(Npairs,1)]';
lineY = [points(pairs(:,1),2) points(pairs(:,2),2) nan(Npairs,1)]';
plot(axesHandle, lineX(:), lineY(:), '-', 'Color', lineColor, 'LineWidth', lineWidth);
end % Ends fcn_INTERNAL_plotLines
