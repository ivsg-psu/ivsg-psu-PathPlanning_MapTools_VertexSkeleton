function [outwardCuts, outwardSkeleton, exactToCut] = fcn_VSkel_outwardSkeleton(vertexSkeleton, maxGrowth, options)
% fcn_VSkel_outwardSkeleton
% The skeleton of a shape for cuts BELOW 0, that is, how its corners move as
% the shape grows outward, in the same form as the skeleton for cuts above 0.
% So a plotting tool can draw, label and colour a grown shape with the code
% it has for a shrunk one.
%
% Its first depth is the original shape, unchanged: from a cut of 0 to the
% first outward event, each corner moves outward along its own unit-cut
% vector. Past that event (a wall has vanished, or two parts of the outline
% have met) the corners are those of the skeleton of the open space around
% the shape (fcn_VSkel_openSpaceSkeleton), for as far as asked.
%
% FORMAT:
%
%       [outwardCuts, outwardSkeleton, exactToCut] = fcn_VSkel_outwardSkeleton(vertexSkeleton, maxGrowth, (FigNum=figNum))
%
%      The optional input is given as a Name=Value pair after the required
%      inputs.
%
% INPUTS:
%
%      vertexSkeleton: the skeleton structure, as given by
%      fcn_VSkel_polytopeFindVertexSkeleton. Only its first depth (the
%      original shape) is used: vertexSkeleton(1).polytope(k) with the
%      fields Vertices, Faces and vector_direction_of_unit_cut, and
%      wallIndex and wallWeight if it has them.
%
%      maxGrowth: how far the shape is to be grown, one number above 0 (to
%      draw it at a cut of -2, give 2).
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the original shape (black) and its
%      outline at each outward event and at maxGrowth. If empty (the
%      default), no plot is made. If set to -1, skips the input checks and
%      debugging, makes no plot, and runs as fast as it can.
%
% OUTPUTS:
%
%      outwardCuts: an M-by-1 array of the cuts at which the grown outline
%      changes: 0, then every outward event down to -maxGrowth, each lower
%      than the one before. (Where an outline touches itself at a point, its
%      parts can move apart at once: 0 is then listed twice, and the second
%      depth is the one for cuts below 0.)
%
%      outwardSkeleton: the skeleton structure, one entry per cut in
%      outwardCuts, each outwardSkeleton(depth).polytope(k) with the fields
%      of vertexSkeleton(1).polytope. At a cut c, from outwardCuts(depth)
%      down to the next entry, the corners are at
%         Vertices + vector_direction_of_unit_cut*(c - outwardCuts(depth))
%      (c - outwardCuts(depth) is 0 or below, so the corners move outward).
%      Each piece is one outer loop with its holes. A hole, or a gap closed
%      off as the shape grows, shrinks until it is gone. Separate pieces
%      that grow into each other become one piece.
%
%      exactToCut: the lowest cut for which the result is the exact outline
%      (-Inf: no limit). It is -maxGrowth or lower, except for a weighted
%      skeleton (its walls do not all move at a speed of 1): then only the
%      first depth is given, and exactToCut is the first outward event
%      (fcn_VSkel_polytopeFirstOutwardCut). A piece with no area (a point or
%      a line segment) does not grow into a shape: with one, too, only the
%      first depth is given.
%
% DEPENDENCIES:
%
%      fcn_VSkel_openSpaceSkeleton
%      fcn_VSkel_polytopeFirstOutwardCut
%      fcn_VSkel_polytopeLoopsFromFaces
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_outwardSkeleton for a full test suite.
%
% This function was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write, so that fcn_VSkel_animateVertexSkeleton and
%   % fcn_VSkel_plotLabels draw a shape grown any amount (VertexSkeleton W070)

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - 2D only, as the rest of the library
% - a weighted skeleton is exact only up to its first outward event:
%   % fcn_VSkel_openSpaceSkeleton moves every wall at a speed of 1


% Declare the inputs. This block only names the inputs and sets the option
% default. The input checks are in the gated section below, which can be
% skipped with FigNum=-1 or the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS variable.
arguments
    vertexSkeleton
    maxGrowth
    options.FigNum = []   % Figure to plot in; [] for none, -1 for fast mode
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
        % Check the vertexSkeleton input: a structure whose first depth has
        % the three fields
        if ~isstruct(vertexSkeleton) || ~isfield(vertexSkeleton,'polytope') || isempty(vertexSkeleton) ...
                || ~all(isfield(vertexSkeleton(1).polytope,{'Vertices','Faces','vector_direction_of_unit_cut'}))
            error('VSkel:outwardSkeleton:badSkeleton', ['vertexSkeleton must be a structure with a polytope field whose first ' ...
                'depth has the fields Vertices, Faces and vector_direction_of_unit_cut, as given by fcn_VSkel_polytopeFindVertexSkeleton.']);
        end

        % Check the maxGrowth input: one finite number above 0
        if ~isnumeric(maxGrowth) || ~isscalar(maxGrowth) || ~isreal(maxGrowth) || ~isfinite(maxGrowth) || maxGrowth<=0
            error('VSkel:outwardSkeleton:badMaxGrowth', 'The maxGrowth input must be one finite number above 0.');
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

% The first depth is the original shape itself, so nothing changes up to the
% first outward event
startPieces = vertexSkeleton(1).polytope;
outwardCuts = 0;
outwardSkeleton = struct('polytope', {startPieces});
exactToCut = fcn_VSkel_polytopeFirstOutwardCut(vertexSkeleton, FigNum=-1);

% The first outward event is looked for within each piece, so separate pieces
% may meet before it: with more than one, the open space is always needed.
% It is also needed where the outline touches itself (two corners at one
% place): inward, its parts are joined there, but outward they can part.
% A weighted shape, or one with no area, stays with the first depth only
[wallStarts, wallEnds, wallNormals, wallSpeeds] = fcn_INTERNAL_wallsOf(startPieces);
startCorners = vertcat(startPieces.Vertices);
startDirections = vertcat(startPieces.vector_direction_of_unit_cut);
sameTolerance = 1E-9*max(max(startCorners,[],1) - min(startCorners,[],1));
flagTouchesItself = size(uniquetol(startCorners, sameTolerance, 'ByRows',true, 'DataScale',1), 1) < size(startCorners,1);
flagHasArea = all(arrayfun(@(onePiece) size(onePiece.Faces,1)>=3, startPieces));
flagUnitSpeeds = all(abs(wallSpeeds - 1) < 1E-6);
flagNeedsOpenSpace = -maxGrowth <= exactToCut || numel(startPieces) > 1 || flagTouchesItself;

if flagNeedsOpenSpace && flagHasArea && flagUnitSpeeds
    startLoops = cell(0,1);
    for ith_piece = 1:numel(startPieces)
        pieceLoops = fcn_VSkel_polytopeLoopsFromFaces(startPieces(ith_piece).Vertices, startPieces(ith_piece).Faces, FigNum=-1);
        startLoops = [startLoops; pieceLoops(:)]; %#ok<AGROW>
    end
    % (An outline that touches itself is cleaned up again there. That is
    % expected, and was warned about when its skeleton was found)
    warningState = warning;
    restoreWarnings = onCleanup(@() warning(warningState));
    if flagTouchesItself
        warning('off','VSkel:loopSelfIntersects');
        warning('off','VSkel:holeNotInside');
        warning('off','MATLAB:polyshape:repairedBySimplify');
    end
    storedGrowth = fcn_VSkel_openSpaceSkeleton(startLoops, MaxGrowth=maxGrowth, FigNum=-1);
    clear restoreWarnings
    exactToCut = -storedGrowth.GrowthLimit;

    % Every event after the start, down to -maxGrowth: a growth of g is a cut
    % of -g, so the directions for a cut of 1 are those of the growth turned
    % round
    eventDepths = find(storedGrowth.Cuts > 0 & storedGrowth.Cuts <= maxGrowth*(1 + 1E-12));
    if flagTouchesItself && fcn_INTERNAL_startsOtherwise(storedGrowth, startCorners, startDirections)
        eventDepths = [1; eventDepths]; % the parts that touch move apart at once
    end
    outwardCuts = [0; -storedGrowth.Cuts(eventDepths)];
    for ith_event = 1:numel(eventDepths)
        thisDepth = eventDepths(ith_event);
        thesePieces = fcn_INTERNAL_piecesFromOutline(storedGrowth.Base{thisDepth}, -storedGrowth.Direction{thisDepth});
        if isfield(startPieces,'wallIndex')
            thesePieces = fcn_INTERNAL_addWallIndex(thesePieces, outwardCuts(ith_event+1), wallStarts, wallEnds, wallNormals, vertcat(startPieces.wallIndex));
            if isfield(startPieces,'wallWeight')
                for ith_piece = 1:numel(thesePieces)
                    thesePieces(ith_piece).wallWeight = ones(size(thesePieces(ith_piece).wallIndex)); % every wall moves at a speed of 1 here
                end
            end
        end
        outwardSkeleton(ith_event+1).polytope = thesePieces;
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
    figHandle = figure(figNum);
    clf(figHandle);
    axesHandle = axes(figHandle);
    hold(axesHandle,'on');
    grid(axesHandle,'on');
    axis(axesHandle,'equal');

    % The outline at every event and at maxGrowth, from dark to light, then
    % the original shape in black on top
    shownCuts = unique([outwardCuts(2:end); -maxGrowth],'stable');
    lineColors = parula(numel(shownCuts)+1);
    for ith_cut = 1:numel(shownCuts)
        thisDepth = find(outwardCuts >= shownCuts(ith_cut), 1, 'last');
        fcn_INTERNAL_plotOutline(axesHandle, outwardSkeleton(thisDepth).polytope, shownCuts(ith_cut) - outwardCuts(thisDepth), lineColors(ith_cut,:), 1);
    end
    fcn_INTERNAL_plotOutline(axesHandle, startPieces, 0, [0 0 0], 2);
    title(axesHandle, sprintf('Grown outward by up to %.3g: the outline at each event', maxGrowth), 'FontWeight','normal');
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

%% fcn_INTERNAL_wallsOf
function [wallStarts, wallEnds, wallNormals, wallSpeeds] = fcn_INTERNAL_wallsOf(pieces)
% One row per wall, piece by piece: its two ends, its unit normal pointing
% into the shape, and the speed it moves along that normal for a cut of 1. A
% wall with no length has a normal of 0 and is given the speed 1
wallStarts = zeros(0,2);
wallEnds = zeros(0,2);
wallNormals = zeros(0,2);
wallSpeeds = zeros(0,1);
for ith_piece = 1:numel(pieces)
    thisPiece = pieces(ith_piece);
    startPoints = thisPiece.Vertices(thisPiece.Faces(:,1),:);
    endPoints = thisPiece.Vertices(thisPiece.Faces(:,2),:);
    wallVectors = endPoints - startPoints;
    wallLengths = sqrt(sum(wallVectors.^2,2));
    flagNoLength = wallLengths==0;
    wallLengths(flagNoLength) = 1;
    normals = [-wallVectors(:,2) wallVectors(:,1)]./wallLengths;
    speeds = sum(normals.*thisPiece.vector_direction_of_unit_cut(thisPiece.Faces(:,1),:),2);
    speeds(flagNoLength) = 1;
    wallStarts = [wallStarts; startPoints]; %#ok<AGROW>
    wallEnds = [wallEnds; endPoints]; %#ok<AGROW>
    wallNormals = [wallNormals; normals]; %#ok<AGROW>
    wallSpeeds = [wallSpeeds; speeds]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_wallsOf

%% fcn_INTERNAL_startsOtherwise
function flagOtherwise = fcn_INTERNAL_startsOtherwise(storedGrowth, startCorners, startDirections)
% True if the corners of the grown outline start in other directions than the
% shape's own corners: some corner there has no corner of the shape at its
% place that moves the same way
flagCorner = ~isnan(storedGrowth.Base{1}(:,1));
grownCorners = storedGrowth.Base{1}(flagCorner,:);
grownDirections = -storedGrowth.Direction{1}(flagCorner,:);
placeTolerance = 1E-6*max(max(startCorners,[],1) - min(startCorners,[],1));
flagOtherwise = false;
for ith_corner = 1:size(grownCorners,1)
    flagSame = max(abs(startCorners - grownCorners(ith_corner,:)),[],2) <= placeTolerance ...
        & max(abs(startDirections - grownDirections(ith_corner,:)),[],2) <= 1E-6*max(1,norm(grownDirections(ith_corner,:)));
    flagOtherwise = flagOtherwise || ~any(flagSame);
end
end % Ends fcn_INTERNAL_startsOtherwise

%% fcn_INTERNAL_piecesFromOutline
function pieces = fcn_INTERNAL_piecesFromOutline(outlinePoints, directions)
% The pieces of an outline (closed loops, a NaN row after each): every
% counter-clockwise loop is a piece, with the clockwise loops (holes) that
% lie in it. A hole belongs to the smallest loop around it.
loopBreaks = [0; find(isnan(outlinePoints(:,1)))];
Nloops = numel(loopBreaks) - 1;
loopRows = cell(Nloops,1);
signedAreas = zeros(Nloops,1);
for ith_loop = 1:Nloops
    % Without the last point, which repeats the first
    loopRows{ith_loop} = (loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-2)';
    thisLoop = outlinePoints(loopRows{ith_loop},:);
    signedAreas(ith_loop) = 0.5*sum(thisLoop(:,1).*thisLoop([2:end 1],2) - thisLoop([2:end 1],1).*thisLoop(:,2));
end
outerLoops = find(signedAreas>0);
holeLoops = find(signedAreas<0);
outerOfHole = zeros(numel(holeLoops),1);
for ith_hole = 1:numel(holeLoops)
    holePoints = outlinePoints(loopRows{holeLoops(ith_hole)},:);
    smallestArea = inf;
    for ith_outer = 1:numel(outerLoops)
        outerPoints = outlinePoints(loopRows{outerLoops(ith_outer)},:);
        outerArea = signedAreas(outerLoops(ith_outer));
        if outerArea < smallestArea && outerArea > -signedAreas(holeLoops(ith_hole)) ...
                && mean(inpolygon(holePoints(:,1), holePoints(:,2), outerPoints(:,1), outerPoints(:,2))) > 0.5
            smallestArea = outerArea;
            outerOfHole(ith_hole) = ith_outer;
        end
    end
end

pieces = struct('Vertices',cell(1,numel(outerLoops)),'Faces',[],'vector_direction_of_unit_cut',[]);
for ith_outer = 1:numel(outerLoops)
    theseLoops = [outerLoops(ith_outer); holeLoops(outerOfHole==ith_outer)];
    pieceRows = vertcat(loopRows{theseLoops});
    pieceFaces = zeros(0,2);
    for ith_loop = 1:numel(theseLoops)
        Ncorners = numel(loopRows{theseLoops(ith_loop)});
        pieceFaces = [pieceFaces; size(pieceFaces,1) + [(1:Ncorners)' [2:Ncorners 1]']]; %#ok<AGROW>
    end
    pieces(ith_outer).Vertices = outlinePoints(pieceRows,:);
    pieces(ith_outer).Faces = pieceFaces;
    pieces(ith_outer).vector_direction_of_unit_cut = directions(pieceRows,:);
end
end % Ends fcn_INTERNAL_piecesFromOutline

%% fcn_INTERNAL_addWallIndex
function pieces = fcn_INTERNAL_addWallIndex(pieces, thisCut, wallStarts, wallEnds, wallNormals, startWallIndex)
% Gives every face the wallIndex of the original wall it lies on. Every wall
% moves at a speed of 1, so at the cut c the line of wall w is
% wallNormals(w,:)*x = wallNormals(w,:)*wallStarts(w,:)' + c: the wall is one
% whose line passes closest to both ends of the face, facing the same way. If
% there are several (the two parts of a U's top), it is the one that was
% nearest to the face's middle, measured along the line
wallOffsets = sum(wallNormals.*wallStarts,2) + thisCut;
sizeTolerance = 1E-9*max(max(wallStarts,[],1) - min(wallStarts,[],1));
alongWalls = [wallNormals(:,2) -wallNormals(:,1)];
wallLengths = sum((wallEnds - wallStarts).*alongWalls,2);
for ith_piece = 1:numel(pieces)
    thisPiece = pieces(ith_piece);
    Nfaces = size(thisPiece.Faces,1);
    pieces(ith_piece).wallIndex = zeros(Nfaces,1);
    for ith_face = 1:Nfaces
        faceEnds = thisPiece.Vertices(thisPiece.Faces(ith_face,:),:);
        faceVector = faceEnds(2,:) - faceEnds(1,:);
        distances = max(abs(wallNormals*faceEnds' - wallOffsets),[],2);
        distances(wallNormals*[-faceVector(2); faceVector(1)] <= 0) = inf;
        middleAlong = sum((mean(faceEnds,1) - wallStarts).*alongWalls,2);
        pastItsEnds = max([zeros(size(middleAlong)) -middleAlong middleAlong-wallLengths],[],2);
        pastItsEnds(distances > min(distances) + sizeTolerance) = inf;
        [~, closestWall] = min(pastItsEnds);
        pieces(ith_piece).wallIndex(ith_face) = startWallIndex(closestWall);
    end
end
end % Ends fcn_INTERNAL_addWallIndex

%% fcn_INTERNAL_plotOutline
function fcn_INTERNAL_plotOutline(axesHandle, pieces, cutStep, lineColor, lineWidth)
% Draws the loops of every piece, its corners moved on by cutStep
for ith_piece = 1:numel(pieces)
    movedCorners = pieces(ith_piece).Vertices + pieces(ith_piece).vector_direction_of_unit_cut*cutStep;
    movedLoops = fcn_VSkel_polytopeLoopsFromFaces(movedCorners, pieces(ith_piece).Faces, FigNum=-1);
    for ith_loop = 1:numel(movedLoops)
        plot(axesHandle, movedLoops{ith_loop}(:,1), movedLoops{ith_loop}(:,2), '-', 'Color', lineColor, 'LineWidth', lineWidth);
    end
end
end % Ends fcn_INTERNAL_plotOutline
