function skeletonPaths = fcn_VSkel_skeletonOfPieces(decomposition, options)
% fcn_VSkel_skeletonOfPieces
% Finds the vertex skeleton of a shape from its convex pieces: each piece is
% a small problem of its own, solved by itself, and the results are put side
% by side. The GlueStyle option says which walls each piece takes into
% account:
%
%    'reach'     (default) every wall of the shape whose strip can reach into
%                the piece, whether it is a wall of the piece or not. This
%                gives the skeleton of the whole shape, whatever way it was
%                cut.
%    'walls'     only the piece's own walls; its cut edges stay where they
%                are. Right only while no wall sweeps across a cut. It is
%                exact on simple shapes such as an L or a plus, and wrong in
%                places on complicated ones.
%    'separate'  every edge of the piece, cuts included, moves in as if it
%                were a wall: each piece's own skeleton. NOT the skeleton of
%                the whole shape; it is what each piece has as an object by
%                itself.
%
% METHOD:
%
%      Inside a piece, every wall that counts has a height: how far it must
%      move in to reach a point. The skeleton is where the two lowest heights
%      are equal. For each pair of walls that is a straight line; what is
%      kept of it is the part where no third wall is lower. How far sideways
%      a wall counts is its reach (fcn_VSkel_findInwardPaths).
%
%      The pieces do not wait for each other, so on a long shape, where only
%      a few walls reach each piece, the time grows with the number of
%      pieces. On a compact shape with many corners, such as a star, many
%      walls reach each piece, and fcn_VSkel_polytopeFindVertexSkeleton is
%      the faster one. For the evidence and limits: sections 6, 7 and 9 of
%      Documents/Documentation_VertexSkeleton_research_convexPieces.md.
%
% FORMAT:
%
%       skeletonPaths = fcn_VSkel_skeletonOfPieces(decomposition, (GlueStyle=glueStyle), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      input, in any order.
%
% INPUTS:
%
%      decomposition: the output of fcn_VSkel_decomposeToConvex, cut in any
%      style.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      GlueStyle: 'reach', 'walls' or 'separate', as above.
%
%      FigNum: a figure number to plot the paths in. If empty (the default),
%      no plot is made. If set to -1, skips the input check and debugging,
%      makes no plot, and runs as fast as it can.
%
% OUTPUTS:
%
%      skeletonPaths: a structure with one row per path in each field. A path
%      that runs through several pieces is given in parts, one per piece.
%         Start, End         - the two ends of the path, xy
%         StartCut, EndCut   - the cut at which the moving corner is there
%         Walls              - the two walls it lies between (rows of
%                              decomposition.FirstStep; 0 for a cut edge,
%                              only with GlueStyle 'separate')
%         Piece              - the piece it is in
%         NwallsOfPiece      - (one row per piece) how many walls the piece
%                              had to take into account
%
%      This is a list of paths, not the depth-by-depth structure of
%      fcn_VSkel_polytopeFindVertexSkeleton. Where two parallel walls meet,
%      the line they leave is one path at one cut. For that structure, use
%      fcn_VSkel_movingCornersFromLoops and fcn_VSkel_movingCornersToSkeleton.
%
% DEPENDENCIES:
%
%      fcn_VSkel_wallHeights
%
% EXAMPLES:
%
%       % The skeleton of a floor plan, piece by piece
%       loops = fcn_VSkel_loadTestShape('showcase floor plan');
%       decomposition = fcn_VSkel_decomposeToConvex(loops);
%       skeletonPaths = fcn_VSkel_skeletonOfPieces(decomposition, FigNum=1);
%
%       See the script:
%       script_test_fcn_VSkel_skeletonOfPieces for a full test suite.
%
% This function was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W062, Q207), from the study W055 (its rule
%   % R6)
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the to-do note is done, in fcn_VSkel_movingCornersFromLoops and
%   % fcn_VSkel_movingCornersToSkeleton; no code changed (VertexSkeleton W068)

% TO-DO:
%
% (none)


% Declare the inputs; the checks are in the gated section below
arguments
    decomposition
    options.GlueStyle = 'reach'  % Which walls each piece takes into account
    options.FigNum = []          % Figure to plot in; [] for none, -1 for fast mode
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
        % Check the decomposition input: what fcn_VSkel_decomposeToConvex gives
        if ~isstruct(decomposition) || ~isscalar(decomposition) || ~all(isfield(decomposition, {'Pieces','Cuts','FirstStep'}))
            error('VSkel:badInput','The decomposition input must be the structure that fcn_VSkel_decomposeToConvex gives.');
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

glueStyle = lower(char(options.GlueStyle));
if ~any(strcmp(glueStyle, {'reach','walls','separate'}))
    error('VSkel:badInput','There is no GlueStyle "%s". Use ''reach'', ''walls'' or ''separate''.', glueStyle);
end
pieces = decomposition.Pieces;
walls = decomposition.FirstStep;
shapeSize = walls.Size;
Npieces = numel(pieces);

skeletonPaths = struct('Start',zeros(0,2),'End',zeros(0,2),'StartCut',zeros(0,1),'EndCut',zeros(0,1), ...
    'Walls',zeros(0,2),'Piece',zeros(0,1),'NwallsOfPiece',zeros(Npieces,1));

if strcmp(glueStyle,'reach') && Npieces>0
    [~, strips] = fcn_VSkel_wallHeights(walls, zeros(0,2), FigNum=-1);
    highestCuts = fcn_INTERNAL_findHighestCuts(pieces, strips, shapeSize);
end

pathsOfPiece = cell(Npieces,1);
for ith_piece = 1:Npieces
    vertices = pieces(ith_piece).Vertices;
    switch glueStyle
        case 'reach'
            pieceStrips = fcn_INTERNAL_stripsInPiece(strips, vertices, highestCuts(ith_piece), shapeSize);
        case 'walls'
            ownWalls = unique(pieces(ith_piece).EdgeWall(pieces(ith_piece).EdgeWall>0));
            pieceStrips = fcn_INTERNAL_endlessStrips(walls.Start(ownWalls,:), walls.Direction(ownWalls,:), ownWalls);
        case 'separate'
            edgeVectors = diff(vertices,1,1);
            pieceStrips = fcn_INTERNAL_endlessStrips(vertices(1:end-1,:), edgeVectors./vecnorm(edgeVectors,2,2), -(1:size(edgeVectors,1))');
    end
    theseRows = fcn_INTERNAL_solvePiece(vertices, pieceStrips, shapeSize);
    if strcmp(glueStyle,'separate')
        edgeWalls = pieces(ith_piece).EdgeWall;
        theseRows(:,7:8) = reshape(edgeWalls(-theseRows(:,7:8)), [], 2);
    end
    skeletonPaths.NwallsOfPiece(ith_piece) = numel(unique(pieceStrips.Wall));
    pathsOfPiece{ith_piece} = [theseRows ith_piece*ones(size(theseRows,1),1)];
end
allRows = vertcat(zeros(0,9), pathsOfPiece{:});
if strcmp(glueStyle,'walls')
    % With its own walls only, no piece sees a path that runs along a cut
    allRows = [allRows; fcn_INTERNAL_pathsOnCuts(pieces, walls, shapeSize)];
end
skeletonPaths.Start    = allRows(:,1:2);
skeletonPaths.End      = allRows(:,3:4);
skeletonPaths.StartCut = allRows(:,5);
skeletonPaths.EndCut   = allRows(:,6);
skeletonPaths.Walls    = allRows(:,7:8);
skeletonPaths.Piece    = allRows(:,9);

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

    % The pieces in pale colours, the walls dark, the paths blue
    pieceColors = 0.7 + 0.3*lines(max(1,Npieces));
    for ith_piece = 1:Npieces
        vertices = pieces(ith_piece).Vertices;
        fill(axesHandle, vertices(:,1), vertices(:,2), pieceColors(ith_piece,:), 'EdgeColor', 'none');
    end
    gaps = nan(size(allRows,1),1);
    xValues = [allRows(:,[1 3]) gaps]';
    yValues = [allRows(:,[2 4]) gaps]';
    plot(axesHandle, xValues(:), yValues(:), '-', 'Color', [0.1 0.4 0.85], 'LineWidth', 2);
    for ith_loop = 1:numel(walls.Loops)
        plot(axesHandle, walls.Loops{ith_loop}(:,1), walls.Loops{ith_loop}(:,2), '-', 'Color', 0.2*[1 1 1], 'LineWidth', 2);
    end
    title(axesHandle, sprintf('Skeleton from %d convex pieces (GlueStyle ''%s'')', Npieces, glueStyle), 'FontWeight','normal');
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

%% fcn_INTERNAL_endlessStrips
function strips = fcn_INTERNAL_endlessStrips(startPoints, directions, wallNumbers)
% One strip per wall that counts everywhere on its inner side: as wide as
% the whole plane
Nstrips = numel(wallNumbers);
strips.Wall       = wallNumbers(:);
strips.Origin     = startPoints;
strips.Direction  = directions;
strips.LowCut     = zeros(Nstrips,1);
strips.HighCut    = inf(Nstrips,1);
strips.Left       = -inf(Nstrips,1);
strips.LeftSlope  = zeros(Nstrips,1);
strips.Right      = inf(Nstrips,1);
strips.RightSlope = zeros(Nstrips,1);
end % Ends fcn_INTERNAL_endlessStrips

%% fcn_INTERNAL_heights
function [heights, isInside] = fcn_INTERNAL_heights(strips, points, tolerance)
% Each point's height above each strip's wall (points in rows, strips in
% columns), and whether the point is inside the strip
heights = points(:,2)*strips.Direction(:,1)' - points(:,1)*strips.Direction(:,2)' ...
    - (strips.Origin(:,2).*strips.Direction(:,1) - strips.Origin(:,1).*strips.Direction(:,2))';
along = points*strips.Direction' - sum(strips.Origin.*strips.Direction,2)';
aboveLow = heights - strips.LowCut';
isInside = aboveLow >= -tolerance & heights <= strips.HighCut' + tolerance ...
    & along >= strips.Left'  + strips.LeftSlope'.*aboveLow  - tolerance*(1 + abs(strips.LeftSlope')) ...
    & along <= strips.Right' + strips.RightSlope'.*aboveLow + tolerance*(1 + abs(strips.RightSlope'));
end % Ends fcn_INTERNAL_heights

%% fcn_INTERNAL_findHighestCuts
function highestCuts = fcn_INTERNAL_findHighestCuts(pieces, strips, shapeSize)
% No point of a piece is swept later than this. The cut that sweeps a point
% changes by at most 1 per unit of distance, so it is at most the one at the
% piece's middle plus the distance from there to the farthest corner
middles = zeros(numel(pieces),2);
farthest = zeros(numel(pieces),1);
for ith_piece = 1:numel(pieces)
    corners = pieces(ith_piece).Vertices(1:end-1,:);
    middles(ith_piece,:) = mean(corners,1);
    farthest(ith_piece) = max(vecnorm(corners - middles(ith_piece,:),2,2));
end
[heights, isInside] = fcn_INTERNAL_heights(strips, middles, 1E-9*shapeSize);
heights(~isInside) = inf;
highestCuts = min(heights,[],2) + farthest;
end % Ends fcn_INTERNAL_findHighestCuts

%% fcn_INTERNAL_stripsInPiece
function pieceStrips = fcn_INTERNAL_stripsInPiece(strips, vertices, highestCut, shapeSize)
% The strips that can reach into this piece before it is all swept. A strip
% is kept in doubt: one too many costs a little time, one too few would be
% an error
tolerance = 1E-9*shapeSize;
corners = vertices(1:end-1,:);
heights = corners(:,2)*strips.Direction(:,1)' - corners(:,1)*strips.Direction(:,2)' ...
    - (strips.Origin(:,2).*strips.Direction(:,1) - strips.Origin(:,1).*strips.Direction(:,2))';
along = corners*strips.Direction' - sum(strips.Origin.*strips.Direction,2)';
lowest  = max(min(heights,[],1)', strips.LowCut);
highest = min(min(max(heights,[],1)', strips.HighCut), highestCut);
farLeft  = min(strips.Left  + strips.LeftSlope.*(lowest - strips.LowCut),  strips.Left  + strips.LeftSlope.*(highest - strips.LowCut));
farRight = max(strips.Right + strips.RightSlope.*(lowest - strips.LowCut), strips.Right + strips.RightSlope.*(highest - strips.LowCut));
canReach = lowest <= highest + tolerance ...
    & max(along,[],1)' >= farLeft  - tolerance*(1 + abs(strips.LeftSlope)) ...
    & min(along,[],1)' <= farRight + tolerance*(1 + abs(strips.RightSlope));
for fieldName = fieldnames(strips)'
    pieceStrips.(fieldName{1}) = strips.(fieldName{1})(canReach,:);
end
end % Ends fcn_INTERNAL_stripsInPiece

%% fcn_INTERNAL_pathsOnCuts
function pathRows = fcn_INTERNAL_pathsOnCuts(pieces, walls, shapeSize)
% The paths that run along the cuts, when each piece has only its own walls:
% where the two sides of a cut are swept at the same moment, by two walls
% that face different ways. Rows as in the main function
tolerance = 1E-9*shapeSize;
pathRows = zeros(0,9);
for ith_piece = 1:numel(pieces)
    for jth_piece = pieces(ith_piece).Neighbors(pieces(ith_piece).Neighbors > ith_piece)'
        ownWalls   = unique(pieces(ith_piece).EdgeWall(pieces(ith_piece).EdgeWall>0));
        otherWalls = unique(pieces(jth_piece).EdgeWall(pieces(jth_piece).EdgeWall>0));
        if isempty(ownWalls) || isempty(otherWalls)
            continue
        end
        bothWalls = [ownWalls; otherWalls];
        otherSteps = diff(pieces(jth_piece).Vertices,1,1);
        otherNormals = [-otherSteps(:,2) otherSteps(:,1)]./vecnorm(otherSteps,2,2);
        for ith_edge = find(pieces(ith_piece).EdgeWall==0)'
            edgeStart = pieces(ith_piece).Vertices(ith_edge,:);
            edgeStep  = pieces(ith_piece).Vertices(ith_edge+1,:) - edgeStart;
            edgeLength = norm(edgeStep);
            edgeStep = edgeStep/edgeLength;

            % Along the edge, every wall's height is a straight line; what
            % holds can change only where two of them cross, or at an end
            % of the other piece's side of the cut
            heightStart = sum((edgeStart - walls.Start(bothWalls,:)).*walls.Normal(bothWalls,:),2);
            heightRate  = walls.Normal(bothWalls,:)*edgeStep';
            crossings = -(heightStart - heightStart')./(heightRate - heightRate');
            ends = (pieces(jth_piece).Vertices - edgeStart)*edgeStep';
            changes = [crossings(:); ends];
            changes = unique([0; changes(changes>0 & changes<edgeLength); edgeLength]);
            for ith_part = find(diff(changes) > tolerance)'
                middle = mean(changes(ith_part:ith_part+1));
                heights = heightStart + middle*heightRate;
                [ownHeight, ownRow]     = min(heights(1:numel(ownWalls)));
                [otherHeight, otherRow] = min(heights(numel(ownWalls)+1:end));
                wallPair = [ownWalls(ownRow) otherWalls(otherRow)];
                isInOther = all(sum((edgeStart + middle*edgeStep - pieces(jth_piece).Vertices(1:end-1,:)).*otherNormals,2) > -10*tolerance);
                if isInOther && abs(ownHeight - otherHeight) < 10*tolerance && norm(diff(walls.Normal(wallPair,:))) > 1E-9
                    partEnds = edgeStart + changes(ith_part:ith_part+1).*edgeStep;
                    partCuts = heightStart(ownRow) + changes(ith_part:ith_part+1)*heightRate(ownRow);
                    pathRows(end+1,:) = [partEnds(1,:) partEnds(2,:) partCuts' wallPair ith_piece]; %#ok<AGROW>
                end
            end
        end
    end
end
end % Ends fcn_INTERNAL_pathsOnCuts

%% fcn_INTERNAL_solvePiece
function pathRows = fcn_INTERNAL_solvePiece(vertices, strips, shapeSize)
% The skeleton's paths inside one convex piece, as rows of
% [x1 y1 x2 y2 cut1 cut2 wallA wallB]: where two walls are equally high and
% no third one is lower
tolerance = 1E-9*shapeSize;
pathRows = zeros(0,8);
[wallNumbers, firstRow, wallOfStrip] = unique(strips.Wall);
Nwalls = numel(wallNumbers);
if Nwalls<2
    return
end
origins    = strips.Origin(firstRow,:);
directions = strips.Direction(firstRow,:);
normals    = [-directions(:,2) directions(:,1)];
offsets    = sum(origins.*normals,2);

% The line of every pair of walls: point + s*lineDirection
[wallA, wallB] = find(triu(true(Nwalls),1));
wallA = wallA(:); wallB = wallB(:);
normalGap = normals(wallA,:) - normals(wallB,:);
gapLength = vecnorm(normalGap,2,2);
isUsable = gapLength > 1E-9; % walls that face the same way have no such line
wallA = wallA(isUsable); wallB = wallB(isUsable);
normalGap = normalGap(isUsable,:)./gapLength(isUsable);
lineOffset = (offsets(wallA) - offsets(wallB))./gapLength(isUsable);
lineDirection = [-normalGap(:,2) normalGap(:,1)];
middle = mean(vertices(1:end-1,:),1);
linePoint = middle + (lineOffset - normalGap*middle').*normalGap;

% Keep the lines that cross the piece: from sLow to sHigh
edgeVectors = diff(vertices,1,1);
edgeVectors = edgeVectors./vecnorm(edgeVectors,2,2);
edgeNormals = [-edgeVectors(:,2) edgeVectors(:,1)];
insideNow  = linePoint*edgeNormals' - sum(vertices(1:end-1,:).*edgeNormals,2)';
insideRate = lineDirection*edgeNormals';
limits = -insideNow./insideRate;
isFlat = abs(insideRate) < 1E-12;
lowLimits  = limits; lowLimits(isFlat | insideRate<0)  = -inf;
highLimits = limits; highLimits(isFlat | insideRate>0) = inf;
sLow  = max(lowLimits,[],2);
sHigh = min(highLimits,[],2);
isUsable = sHigh - sLow > 10*tolerance & all(~isFlat | insideNow >= -tolerance, 2);
wallA = wallA(isUsable); wallB = wallB(isUsable);
linePoint = linePoint(isUsable,:); lineDirection = lineDirection(isUsable,:);
sLow = sLow(isUsable); sHigh = sHigh(isUsable);
Nlines = numel(wallA);
if Nlines==0
    return
end

% Along a line, what holds can change only where it crosses the side of a
% strip, or where another wall is as high as the two of the line
stripNormals = [-strips.Direction(:,2) strips.Direction(:,1)];
heightNow  = linePoint*stripNormals' - sum(strips.Origin.*stripNormals,2)';
heightRate = lineDirection*stripNormals';
alongNow   = linePoint*strips.Direction' - sum(strips.Origin.*strips.Direction,2)';
alongRate  = lineDirection*strips.Direction';
heightNowA  = sum(linePoint.*normals(wallA,:),2) - offsets(wallA);
heightRateA = sum(lineDirection.*normals(wallA,:),2);
aboveLow = heightNow - strips.LowCut';
changes = [ ...
    -(alongNow - strips.Left'  - strips.LeftSlope'.*aboveLow) ./(alongRate - strips.LeftSlope'.*heightRate), ...
    -(alongNow - strips.Right' - strips.RightSlope'.*aboveLow)./(alongRate - strips.RightSlope'.*heightRate), ...
    -aboveLow./heightRate, ...
    (strips.HighCut' - heightNow)./heightRate, ...
    -(heightNow(:,firstRow) - heightNowA)./(heightRate(:,firstRow) - heightRateA)];
isOnLine = isfinite(changes) & changes > sLow & changes < sHigh;
changes(~isOnLine) = inf;
changes = sort([sLow changes],2);
changes = changes(:, 1:max(sum(isOnLine,2))+1);
changes = min([changes inf(Nlines,1)], sHigh); % the rest of each row: no length

% Between two changes, the middle tells for all of the part
partStart = changes(:,1:end-1);
partEnd   = changes(:,2:end);
hasLength = partEnd - partStart > tolerance;
[lineOfPart, ~] = find(hasLength);
lineOfPart = lineOfPart(:);
sMiddle = 0.5*(partStart(hasLength) + partEnd(hasLength));
sMiddle = sMiddle(:);
testPoints = linePoint(lineOfPart,:) + sMiddle.*lineDirection(lineOfPart,:);
[heights, isInside] = fcn_INTERNAL_heights(strips, testPoints, tolerance);
heights(~isInside) = inf;
lineHeight = heightNowA(lineOfPart) + sMiddle.*heightRateA(lineOfPart);
wallReaches = double(isInside)*sparse(1:numel(wallOfStrip), wallOfStrip, 1, numel(wallOfStrip), Nwalls) > 0;
Nparts = numel(sMiddle);
isPath = lineHeight > -tolerance & min(heights,[],2) >= lineHeight - tolerance ...
    & wallReaches(sub2ind([Nparts Nwalls], (1:Nparts)', wallA(lineOfPart))) ...
    & wallReaches(sub2ind([Nparts Nwalls], (1:Nparts)', wallB(lineOfPart)));
if ~any(isPath)
    return
end

% Join the parts that follow each other on one line
% (a single line gives rows, not columns, hence reshape)
firstS = reshape(partStart(hasLength),[],1); firstS = firstS(isPath);
lastS  = reshape(partEnd(hasLength),[],1);   lastS  = lastS(isPath);
lineOfPart = lineOfPart(isPath);
[~, order] = sortrows([lineOfPart firstS]);
lineOfPart = lineOfPart(order); firstS = firstS(order); lastS = lastS(order);
startsNew = [true; lineOfPart(2:end)~=lineOfPart(1:end-1) | firstS(2:end) - lastS(1:end-1) > 10*tolerance];
endsHere  = [startsNew(2:end); true];
firstS = firstS(startsNew); lastS = lastS(endsHere); rows = lineOfPart(startsNew);
pathRows = [linePoint(rows,:) + firstS.*lineDirection(rows,:), linePoint(rows,:) + lastS.*lineDirection(rows,:), ...
    heightNowA(rows) + firstS.*heightRateA(rows), heightNowA(rows) + lastS.*heightRateA(rows), wallNumbers(wallA(rows)), wallNumbers(wallB(rows))];
end % Ends fcn_INTERNAL_solvePiece
