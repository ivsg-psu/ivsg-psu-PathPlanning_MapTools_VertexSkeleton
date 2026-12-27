function [cut_distance, vertexSkeleton, flatCut] = fcn_VSkel_movingCornersToSkeleton(movingCorners, options)
% fcn_VSkel_movingCornersToSkeleton
% Turns the list of moving corners (fcn_VSkel_movingCornersFromLoops) into the
% depth-by-depth structure of fcn_VSkel_polytopeFindVertexSkeleton, so that
% the library's other functions can use it: routes, pruning, storing, plots
% and animations. On long shapes, such as a building's map, the two steps
% together are several times faster than fcn_VSkel_polytopeFindVertexSkeleton.
%
% It is the same skeleton: the same cuts, corners, segments and paths, though
% the pieces and their corners can be listed in another order.
%
% FORMAT:
%
%       [cut_distance, vertexSkeleton, flatCut] = fcn_VSkel_movingCornersToSkeleton(movingCorners, (MaxGigabytes=maxGigabytes), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      input, in any order.
%
% INPUTS:
%
%      movingCorners: the output of fcn_VSkel_movingCornersFromLoops.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      MaxGigabytes: the structure lists every piece at every event, so it
%      grows about with the square of the number of corners. If its corners
%      would need more memory than this (default 4), the function stops with
%      the error 'VSkel:movingCorners:tooLarge' before it starts. For such a
%      shape, use fcn_VSkel_movingCornersAtCut.
%
%      FigNum: a figure number to plot the skeleton in. If empty (the
%      default), no plot is made. If set to -1, skips the input check and
%      debugging, makes no plot, and runs as fast as it can.
%
% OUTPUTS:
%
%      cut_distance, vertexSkeleton, flatCut: as given by
%      fcn_VSkel_polytopeFindVertexSkeleton. Of the fields it keeps for
%      debugging, only min_cut is here:
%         vertexSkeleton(depth).polytope(k).Vertices, Faces,
%         vector_direction_of_unit_cut, min_cut
%
%      The area just before and just after every event is checked to be the
%      same. If not, or if corners do not pair up into walls, the function
%      stops with an error ('VSkel:movingCorners:areaJump' or
%      'VSkel:movingCorners:notPaired'). Rounding can cause this on almost
%      symmetric shapes; fcn_VSkel_polytopeFindVertexSkeleton repairs it.
%
% DEPENDENCIES:
%
%      fcn_VSkel_plotVertexSkeleton (only to plot)
%
% EXAMPLES:
%
%       % The skeleton of a map, for the functions that take a skeleton
%       loops = fcn_VSkel_loadTestShape('rooms and hallways', Seed=1, NumRooms=20);
%       movingCorners = fcn_VSkel_movingCornersFromLoops(loops);
%       [cut_distance, vertexSkeleton] = fcn_VSkel_movingCornersToSkeleton(movingCorners);
%       storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton);
%
%       See the script:
%       script_test_fcn_VSkel_movingCornersToSkeleton for a full test suite.
%
% This function was written on 2026_12_27 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W068, Q224), from the study of section 10 of
%   % the convex-pieces document

% TO-DO:
%
% (none)


% Declare the inputs; the checks are in the gated section below
arguments
    movingCorners
    options.MaxGigabytes = 4  % Stop if the corners alone need more memory
    options.FigNum = []       % Figure to plot in; [] for none, -1 for fast mode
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
        % Check the movingCorners input: what fcn_VSkel_movingCornersFromLoops gives
        if ~isstruct(movingCorners) || ~isscalar(movingCorners) || ~all(isfield(movingCorners, {'Start','StartCut','EndCut','Direction','Lines','Line','Segment'}))
            error('VSkel:badInput','The movingCorners input must be the structure that fcn_VSkel_movingCornersFromLoops gives.');
        end

        % Check the MaxGigabytes option: one number above 0 (inf: no limit)
        if ~isnumeric(options.MaxGigabytes) || ~isscalar(options.MaxGigabytes) || ~(options.MaxGigabytes>0)
            error('VSkel:badInput','The MaxGigabytes option must be one number above 0.');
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

shapeSize  = movingCorners.Size;
tolerance  = 1E-9*shapeSize;
starts     = movingCorners.Start;
startCuts  = movingCorners.StartCut;
directions = movingCorners.Direction;
segments   = movingCorners.Segment;
segmentDirections = segments.End - segments.Start;
segmentDirections = segmentDirections./vecnorm(segmentDirections,2,2);
Ncorners   = numel(startCuts);
Nsegments  = numel(segments.StartCut);

% The events: every cut at which a corner or a segment starts or ends. Cuts
% that agree to within rounding are one event
allCuts = [0; startCuts; movingCorners.EndCut; segments.StartCut; segments.EndCut];
[sortedCuts, order] = sort(allCuts);
isNew = [true; diff(sortedCuts) > tolerance];
cut_distance = sortedCuts(isNew);
eventNumbers = zeros(size(allCuts));
eventNumbers(order) = cumsum(isNew);
startEvents        = eventNumbers(1 + (1:Ncorners));
endEvents          = eventNumbers(1 + Ncorners + (1:Ncorners));
segmentStartEvents = eventNumbers(1 + 2*Ncorners + (1:Nsegments));
segmentEndEvents   = eventNumbers(1 + 2*Ncorners + Nsegments + (1:Nsegments));
Ndepths = numel(cut_distance);
flatCut = cut_distance(max([1; endEvents(:)]));

% Every corner is written again at each depth it lives through: its place, its
% direction and its wall, two numbers of 8 bytes each
gigabytesNeeded = sum(endEvents - startEvents)*48/1E9;
if gigabytesNeeded > options.MaxGigabytes
    error('VSkel:movingCorners:tooLarge', ['This skeleton has %d depths and would need over %.3g GB (MaxGigabytes is %.3g). ' ...
        'For a shape this large, use fcn_VSkel_movingCornersAtCut, which gives the outline at any one cut.'], Ndepths, gigabytesNeeded, options.MaxGigabytes);
end

cornersStarting  = fcn_INTERNAL_groupRows(startEvents, Ndepths);
segmentsStarting = fcn_INTERNAL_groupRows(segmentStartEvents, Ndepths);
areaTolerance = 1E-7*shapeSize*sum(cellfun(@(oneLoop) sum(vecnorm(diff(oneLoop,1,1),2,2)), movingCorners.Loops));

% Depth by depth. The pieces that lose a corner at an event are joined up
% again; all others only move on
vertexSkeleton = struct('polytope', cell(1,Ndepths));
pieces = struct('Vertices',{},'Faces',{},'vector_direction_of_unit_cut',{},'min_cut',{});
cornersOfPiece = cell(1,0);   % the rows of movingCorners in each piece
endOfPiece     = zeros(1,0);  % the event at which each piece changes
for ith_depth = 1:Ndepths
    thisCut = cut_distance(ith_depth);
    if ith_depth>1
        thisStep = thisCut - cut_distance(ith_depth-1);
        for ith_piece = 1:numel(pieces)
            pieces(ith_piece).Vertices = pieces(ith_piece).Vertices + pieces(ith_piece).vector_direction_of_unit_cut*thisStep;
            pieces(ith_piece).min_cut  = pieces(ith_piece).min_cut - thisStep;
        end
    end
    isChanged = endOfPiece==ith_depth;
    newPieces  = cell(1,0);
    newCorners = cell(1,0);
    newEnds    = zeros(1,0);

    % A piece that shrinks to one place leaves a point, for this depth only
    for ith_piece = find(isChanged)
        places = pieces(ith_piece).Vertices;
        if size(places,1)>1 && all(endEvents(cornersOfPiece{ith_piece})<=ith_depth) && max(max(places,[],1) - min(places,[],1)) < 1E-7*shapeSize
            newPieces{end+1}  = {mean(places,1), zeros(0,2), [0 0]}; %#ok<AGROW>
            newCorners{end+1} = zeros(0,1); %#ok<AGROW>
            newEnds(end+1)    = ith_depth + 1; %#ok<AGROW>
        end
    end

    % The segments that start here
    for ith_segment = segmentsStarting{ith_depth}'
        thisDirection = segmentDirections(ith_segment,:);
        newPieces{end+1}  = {[segments.Start(ith_segment,:); segments.End(ith_segment,:)], [1 2; 2 1], [thisDirection; -thisDirection]}; %#ok<AGROW>
        newCorners{end+1} = zeros(0,1); %#ok<AGROW>
        newEnds(end+1)    = segmentEndEvents(ith_segment); %#ok<AGROW>
    end

    % The corners of the pieces that changed, and those that start here
    corners = vertcat(zeros(0,1), cornersOfPiece{isChanged});
    corners = [corners(endEvents(corners)>ith_depth); cornersStarting{ith_depth}(endEvents(cornersStarting{ith_depth})>ith_depth)];
    areaBefore = fcn_INTERNAL_areaOf({pieces(isChanged).Vertices}, {pieces(isChanged).Faces});
    areaAfter = 0;
    if ~isempty(corners)
        % Exactly at the event two corners can be at one place, so the order
        % along a line, and what is inside what, are taken halfway to the next
        laterPlaces = starts(corners,:) + directions(corners,:).*(0.5*(thisCut + cut_distance(ith_depth+1)) - startCuts(corners));
        groups = fcn_INTERNAL_joinUp(laterPlaces, movingCorners.Lines(corners,:), movingCorners.Line.Direction, thisCut);
        for ith_group = 1:numel(groups)
            theseCorners = corners(vertcat(groups{ith_group}{:}));
            faces = zeros(numel(theseCorners),2);
            Nbefore = 0;
            for ith_loop = 1:numel(groups{ith_group})
                Nloop = numel(groups{ith_group}{ith_loop});
                faces(Nbefore+(1:Nloop),:) = Nbefore + [1:Nloop; 2:Nloop 1]';
                Nbefore = Nbefore + Nloop;
            end
            places = starts(theseCorners,:) + directions(theseCorners,:).*(thisCut - startCuts(theseCorners));
            areaAfter = areaAfter + fcn_INTERNAL_areaOf({places}, {faces});
            newPieces{end+1}  = {places, faces, directions(theseCorners,:)}; %#ok<AGROW>
            newCorners{end+1} = theseCorners; %#ok<AGROW>
            newEnds(end+1)    = min(endEvents(theseCorners)); %#ok<AGROW>
        end
    end
    if ith_depth>1 && abs(areaAfter - areaBefore) > areaTolerance
        error('VSkel:movingCorners:areaJump', ['The area jumps from %.6g to %.6g at a cut of %.6g. Rounding can cause this on almost ' ...
            'symmetric shapes; fcn_VSkel_polytopeFindVertexSkeleton checks and repairs its own result.'], areaBefore, areaAfter, thisCut);
    end

    % How much further each new piece can be cut before it changes
    cutsLeft = zeros(1,numel(newEnds));
    isLasting = newEnds<=Ndepths & ~cellfun(@(onePiece) isempty(onePiece{2}), newPieces);
    cutsLeft(isLasting) = cut_distance(newEnds(isLasting)) - thisCut;
    addedPieces = repmat(struct('Vertices',[],'Faces',[],'vector_direction_of_unit_cut',[],'min_cut',[]), 1, numel(newPieces));
    for ith_new = 1:numel(newPieces)
        addedPieces(ith_new).Vertices = newPieces{ith_new}{1};
        addedPieces(ith_new).Faces    = newPieces{ith_new}{2};
        addedPieces(ith_new).vector_direction_of_unit_cut = newPieces{ith_new}{3};
        addedPieces(ith_new).min_cut  = cutsLeft(ith_new);
    end
    pieces         = [pieces(~isChanged) addedPieces];
    cornersOfPiece = [cornersOfPiece(~isChanged) newCorners];
    endOfPiece     = [endOfPiece(~isChanged) newEnds];
    vertexSkeleton(ith_depth).polytope = pieces;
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
    fcn_VSkel_plotVertexSkeleton(cut_distance, vertexSkeleton, FigNum=figNum);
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

%% fcn_INTERNAL_groupRows
function groups = fcn_INTERNAL_groupRows(groupNumbers, Ngroups)
% groups{k}: the rows whose group number is k
[sortedNumbers, order] = sort(groupNumbers(:));
groups = mat2cell(order, accumarray(sortedNumbers, 1, [Ngroups 1]), 1);
end % Ends fcn_INTERNAL_groupRows

%% fcn_INTERNAL_areaOf
function totalArea = fcn_INTERNAL_areaOf(places, faces)
% The area of these pieces together, holes taken off. Measured from each
% piece's first corner, so that a shape far from the origin loses no digits
totalArea = 0;
for ith_piece = 1:numel(places)
    if size(faces{ith_piece},1)>2
        fromFirst  = places{ith_piece} - places{ith_piece}(1,:);
        faceStarts = fromFirst(faces{ith_piece}(:,1),:);
        faceEnds   = fromFirst(faces{ith_piece}(:,2),:);
        totalArea = totalArea + 0.5*sum(faceStarts(:,1).*faceEnds(:,2) - faceEnds(:,1).*faceStarts(:,2));
    end
end
end % Ends fcn_INTERNAL_areaOf

%% fcn_INTERNAL_joinUp
function groups = fcn_INTERNAL_joinUp(places, linesOfCorners, lineDirections, thisCut)
% Joins corners up into loops, and loops into pieces. groups{k}: the loops of
% one piece, the outer one first, each a column of rows of places. Along each
% line, the corners in order are the start of a wall, its end, the next start...
Ncorners = size(places,1);
lineNumbers   = linesOfCorners(:);
cornerNumbers = [1:Ncorners 1:Ncorners]';
[sortedRows, order] = sortrows([lineNumbers sum(places(cornerNumbers,:).*lineDirections(lineNumbers,:),2)]);
cornerNumbers = cornerNumbers(order);
if any(sortedRows(1:2:end,1) ~= sortedRows(2:2:end,1))
    error('VSkel:movingCorners:notPaired', ['At a cut of %g the corners do not pair up into walls. Rounding can cause this on ' ...
        'almost symmetric shapes; fcn_VSkel_polytopeFindVertexSkeleton checks and repairs its own result.'], thisCut);
end
nextCorner = zeros(Ncorners,1);
nextCorner(cornerNumbers(1:2:end)) = cornerNumbers(2:2:end);

% Follow the walls round, loop by loop
loops = cell(1,0);
areas = zeros(1,0);
isLeft = true(Ncorners,1);
for ith_corner = 1:Ncorners
    if isLeft(ith_corner)
        thisLoop = zeros(Ncorners,1);
        Nfound = 0;
        thisCorner = ith_corner;
        while isLeft(thisCorner)
            Nfound = Nfound + 1;
            thisLoop(Nfound) = thisCorner;
            isLeft(thisCorner) = false;
            thisCorner = nextCorner(thisCorner);
        end
        thisLoop = thisLoop(1:Nfound);
        loops{end+1} = thisLoop; %#ok<AGROW>
        areas(end+1) = fcn_INTERNAL_areaOf({places(thisLoop,:)}, {[1:Nfound; 2:Nfound 1]'}); %#ok<AGROW>
    end
end

% A hole goes with the smallest outer loop around it
outerLoops = find(areas>0);
groups = arrayfun(@(ith_loop) loops(ith_loop), outerLoops, 'UniformOutput', false);
for ith_hole = find(areas<=0)
    testPoint = places(loops{ith_hole}(1),:);
    areasAround = areas(outerLoops);
    for ith_outer = 1:numel(outerLoops)
        outerPlaces = places(loops{outerLoops(ith_outer)},:);
        if ~inpolygon(testPoint(1), testPoint(2), outerPlaces(:,1), outerPlaces(:,2))
            areasAround(ith_outer) = inf;
        end
    end
    [smallestArea, thisOuter] = min(areasAround);
    if isempty(smallestArea) || isinf(smallestArea)
        error('VSkel:movingCorners:notPaired', 'At a cut of %g a hole lies in no piece.', thisCut);
    end
    groups{thisOuter}{end+1} = loops{ith_hole};
end
end % Ends fcn_INTERNAL_joinUp
