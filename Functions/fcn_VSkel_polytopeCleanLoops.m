function [cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops(loops, options)
% fcn_VSkel_polytopeCleanLoops
% Checks the loops of a shape with holes before its vertex skeleton is
% found, groups them into pieces, and cleans them up when a hole is not
% wholly inside the shape.
%
% A shape is given as closed loops: outer loops run counter-clockwise and
% holes clockwise, and each hole lies inside the outer loop it belongs to
% (VertexSkeleton D015). This function:
%
%   0. always tidies each loop (Q036 A): repeated consecutive vertices (an
%      edge of length 0) are dropped, and vertices on a straight wall (in
%      line with their two neighbours, and between them, to within 1e-10
%      times the shape's size) are removed, so a straight wall is one
%      edge. A single loop given clockwise is turned counter-clockwise,
%      with a warning ('VSkel:loopClockwise'): as the only loop, it must
%      be an outer loop. A loop with none of these is not changed;
%
%   0b. if a loop crosses or touches itself (two of its edges that are not
%      neighbours meet, for example a simplified outline traced from a
%      picture), cleans all the loops up with polyshape, as in step 3,
%      which splits such a loop into simple loops (separate pieces where it
%      pinches), with a warning ('VSkel:loopSelfIntersects') naming the
%      loop and the edges that meet (VertexSkeleton Q062 A, B026);
%
%   1. stops with an error if a counter-clockwise loop lies inside an outer
%      loop, as a hole would: a hole must run clockwise (Q023 A);
%
%   2. leaves the loops untouched if every hole lies wholly inside an outer
%      loop and no two loops touch or cross: the usual case;
%
%   3. otherwise cleans them up with MATLAB's polyshape: the shape becomes
%      the union of the outer loops minus the union of the holes, and its
%      loops are read back from that (Q026 A). This handles a hole that
%      crosses the outline (it becomes a notch), a hole that cuts right
%      through (the shape becomes two pieces), a hole outside the shape (it
%      is ignored), holes that overlap (they become one hole), a hole that
%      touches the outline (it becomes a notch), and outer loops that
%      overlap. A warning with the identifier 'VSkel:holeNotInside' names
%      each loop that caused the clean-up; it can be turned off with
%         warning('off','VSkel:holeNotInside')
%
% polyshape is slow, so step 3 runs only when it is needed; a faster
% hand-coded clean-up may replace it later (VertexSkeleton W012).
%
% FORMAT:
%
%       [cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops(loops, (FigNum=figNum))
%
%      The optional input is given as a Name=Value pair after the required
%      input.
%
% INPUTS:
%
%      loops: a cell array of closed loops. A closed loop is an (N+1)-by-2
%      matrix of xy points whose last row repeats the first. Outer loops
%      run counter-clockwise, holes clockwise. A single matrix is taken as
%      a cell array with one loop.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the loops given (dashed) and the
%      loops returned (solid: outer loops blue, holes red). If empty (the
%      default), no plot is made. If set to -1, skips any input checking or
%      debugging, and makes no plot.
%
% OUTPUTS:
%
%      cleanLoops: an L-by-1 cell array of closed loops, piece by piece:
%      each piece's outer loop (counter-clockwise) first, then its holes
%      (clockwise). When nothing needed cleaning, these are the loops given,
%      unchanged, only put in this order.
%
%      loopInfo: a structure with the fields
%         PieceOfLoop - an L-by-1 column: the number of the piece each loop
%                       of cleanLoops belongs to (pieces are numbered in
%                       the order of their outer loops)
%         IsHole      - an L-by-1 logical column: true for holes
%         FlagCleaned - true if the loops were cleaned up with polyshape
%                       (step 0b or step 3)
%         FlagTidied  - true if step 0 changed a loop (a vertex removed,
%                       or a single loop turned around)
%
% DEPENDENCIES:
%
%      (none; uses MATLAB's polyshape)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_VSkel_polytopeCleanLoops for a full test suite.
%
% This function was written on 2026_12_13 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the code, for shapes with holes (VertexSkeleton W010 part 2,
%   % Q023 A, Q026 A, D016)
% - step 0, done always: repeated vertices and vertices on a straight wall
%   % removed, a single clockwise loop turned around with a warning
%   % (VertexSkeleton Q036 A, D021, B021); a hole that touches the outline
%   % at one point is joined to it, which polyshape does not do
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - step 0b: a loop that crosses or touches itself is cleaned up with
%   % polyshape, with the warning 'VSkel:loopSelfIntersects'; before, it got
%   % through and the skeleton stopped deep inside with "NaN or Inf"
%   % (VertexSkeleton B026, Q062 A)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1 line; the plot already gave its axes
%   % handle to every plotting call, so nothing else changed
%   % (VertexSkeleton W030, Q090 A)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed

% TO-DO:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu
% - replace polyshape with a faster hand-coded clean-up (VertexSkeleton
%   % W012), checked against it
% - Not run by any test (coverage 2026-12-15, W014): lines 164-166, 323 (debug printing), 635 (polyshape gives its loops closed already), 717 (a hole's corner on a corner of another loop, met at that corner's own edge; no test shape found); left as they are


% Declare the inputs. This block only names the inputs and sets the
% option defaults: it has no class, size, or validator checks, so it
% adds little time to each call. The real input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with
% the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    loops
    options.FigNum = []   % Figure to plot in; [] for no plot, -1 for fast mode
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

% A single loop is taken as a cell array with one loop
if ~iscell(loops)
    loops = {loops};
end

if 0==flag_max_speed
    if flag_check_inputs
        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check each loop: xy points, 2 columns, closed
        for ith_loop = 1:numel(loops)
            thisLoop = loops{ith_loop};
            if ~isnumeric(thisLoop) || size(thisLoop,2)~=2 || size(thisLoop,1)<2
                error('Loop %.0f must be a matrix of xy points with 2 columns and at least 2 rows.', ith_loop);
            end
            if ~isequal(thisLoop(1,:), thisLoop(end,:))
                error('Loop %.0f must be closed: its last row must repeat its first.', ith_loop);
            end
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

loops = loops(:);
Nloops = numel(loops);

% The size of the shape, for the tolerance of "touching": the largest
% extent of all its vertices
allVertices = vertcat(loops{:});
shapeSize = max(max(allVertices,[],1) - min(allVertices,[],1));
touchTolerance = 1E-10*shapeSize;

% STEP 0: quick checks, done always (Q036 A): in every loop, repeated
% consecutive vertices (an edge of length 0) are dropped, and vertices on
% a straight wall (in line with their two neighbours, and between them)
% are removed, so that a straight wall is one edge. A loop with none of
% these is not changed at all.
flagTidied = false;
for ith_loop = 1:Nloops
    [loops{ith_loop}, flagChanged] = fcn_INTERNAL_quickCleanLoop(loops{ith_loop}, touchTolerance);
    flagTidied = flagTidied || flagChanged;
end

% STEP 0b: a loop that crosses or touches itself (VertexSkeleton Q062 A,
% B026). Such a loop has no clear inside, and the skeleton cannot work on
% it, so the loops are cleaned up with polyshape, which splits a loop that
% crosses itself into simple loops, with a warning that names where it
% crosses. (A simplified outline traced from a picture can do this.)
crossingTexts = {};
for ith_loop = 1:Nloops
    edgePairs = fcn_INTERNAL_selfCrossings(loops{ith_loop}, touchTolerance);
    if ~isempty(edgePairs)
        pairTexts = arrayfun(@(k) sprintf('%.0f and %.0f', edgePairs(k,1), edgePairs(k,2)), 1:min(3,size(edgePairs,1)), 'UniformOutput', false);
        if size(edgePairs,1) > 3
            pairTexts{end+1} = sprintf('%.0f more', size(edgePairs,1)-3); %#ok<AGROW>
        end
        crossingTexts{end+1} = sprintf('loop %.0f (its edges %s)', ith_loop, strjoin(pairTexts, ', ')); %#ok<AGROW>
    end
end

if ~isempty(crossingTexts)
    % A single loop is the outline, whichever way it runs; with several
    % loops, the direction says outline or hole, as in step 1
    if 1==Nloops
        flagIsOuter = true;
    else
        flagIsOuter = cellfun(@(oneLoop) fcn_INTERNAL_signedArea(oneLoop)>0, loops);
    end
    [cleanLoops, pieceOfLoop, isHole] = fcn_INTERNAL_cleanWithPolyshape(loops, flagIsOuter);
    flagNeedsCleaning = true;
    % The warning comes after polyshape's work, so that it is the last
    % warning (lastwarn records polyshape's own warnings even while they
    % are switched off)
    warning('VSkel:loopSelfIntersects', ...
        ['A loop crosses or touches itself: %s. The loops were cleaned up with polyshape, which splits a loop that ' ...
        'crosses itself into simple loops (separate pieces where it pinches). ' ...
        'To turn this warning off: warning(''off'',''VSkel:loopSelfIntersects'')'], ...
        strjoin(crossingTexts, '; '));
elseif 1==Nloops
    % One loop is the outer loop of one piece. Given clockwise, it is
    % turned counter-clockwise, with a warning (Q036 A).
    if fcn_INTERNAL_signedArea(loops{1})<0
        loops{1} = flipud(loops{1});
        flagTidied = true;
        warning('VSkel:loopClockwise', ...
            ['The shape''s only loop runs clockwise; it was turned counter-clockwise, as an outer loop must run. ' ...
            '(With several loops, a clockwise loop is a hole.) To turn this warning off: warning(''off'',''VSkel:loopClockwise'')']);
    end
    cleanLoops = loops;
    pieceOfLoop = 1;
    isHole = false;
    flagNeedsCleaning = false;
else
    % STEPS 1 to 3, below
    [cleanLoops, pieceOfLoop, isHole, flagNeedsCleaning] = fcn_INTERNAL_checkAndGroupLoops(loops, touchTolerance);
end

loopInfo = struct;
loopInfo.PieceOfLoop = pieceOfLoop;
loopInfo.IsHole      = isHole;
loopInfo.FlagCleaned = flagNeedsCleaning;
loopInfo.FlagTidied  = flagTidied;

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
    fcn_INTERNAL_plotLoops(figNum, loops, cleanLoops, isHole);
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

%% fcn_INTERNAL_quickCleanLoop
function [cleanLoop, flagChanged] = fcn_INTERNAL_quickCleanLoop(closedLoop, tolerance)
% Removes repeated consecutive vertices (an edge of length 0) and vertices
% on a straight wall (on the line between their two neighbours, and
% between them, to within tolerance), so that a straight wall is one edge.
% A vertex where the outline turns back (a thin spike) is kept. A loop of
% two vertices or fewer (a point or a line segment) is left as it is.
openLoop = closedLoop(1:end-1,:);
Nstart = size(openLoop,1);

% Repeated consecutive vertices (the last is checked against the first)
if Nstart>1
    nextPoints = openLoop([2:end 1],:);
    flagKeep = sum((openLoop - nextPoints).^2,2).^0.5 > tolerance;
    if ~any(flagKeep)
        flagKeep(1) = true; % all at one place: a point
    end
    openLoop = openLoop(flagKeep,:);
end

% Vertices on a straight wall, one at a time, until none is left
flagRemoved = true;
while flagRemoved && size(openLoop,1)>=3
    flagRemoved = false;
    Nvertices = size(openLoop,1);
    for ith_vertex = 1:Nvertices
        previousPoint = openLoop(mod(ith_vertex-2,Nvertices)+1,:);
        thisPoint     = openLoop(ith_vertex,:);
        nextPoint     = openLoop(mod(ith_vertex,Nvertices)+1,:);
        wallVector = nextPoint - previousPoint;
        wallLength = norm(wallVector);
        if wallLength<=tolerance
            continue
        end
        % How far the vertex is from the line through its neighbours, and
        % how far along that line it is
        offLine   = abs(wallVector(1)*(thisPoint(2)-previousPoint(2)) - wallVector(2)*(thisPoint(1)-previousPoint(1)))/wallLength;
        alongWall = sum((thisPoint-previousPoint).*wallVector)/wallLength;
        if offLine<=tolerance && alongWall>tolerance && alongWall<wallLength-tolerance
            openLoop(ith_vertex,:) = [];
            flagRemoved = true;
            break
        end
    end
end

if size(openLoop,1)==Nstart
    cleanLoop = closedLoop; % not changed at all
    flagChanged = false;
else
    cleanLoop = [openLoop; openLoop(1,:)];
    flagChanged = true;
end
end % Ends fcn_INTERNAL_quickCleanLoop

%% fcn_INTERNAL_checkAndGroupLoops
function [cleanLoops, pieceOfLoop, isHole, flagNeedsCleaning] = fcn_INTERNAL_checkAndGroupLoops(loops, touchTolerance)
% STEPS 1 to 3 of the main function, for two loops or more: the Q023
% error, the check that every hole is wholly inside an outer loop, and the
% grouping into pieces (or the clean-up with polyshape)
Nloops = numel(loops);

% The direction of each loop, from the sign of its area: positive for
% counter-clockwise (an outer loop), negative for clockwise (a hole)
signedAreas = zeros(Nloops,1);
for ith_loop = 1:Nloops
    signedAreas(ith_loop) = fcn_INTERNAL_signedArea(loops{ith_loop});
end
flagIsOuter = signedAreas>0;

% Which loops touch or cross each other, and which lie inside which.
% loopIsInside(i,j) is true when loop i lies wholly inside loop j (they do
% not touch, and a vertex of loop i is inside loop j).
flagLoopsTouch = false(Nloops,Nloops);
loopIsInside   = false(Nloops,Nloops);
for ith_loop = 1:Nloops
    for jth_loop = (ith_loop+1):Nloops
        if fcn_INTERNAL_loopsTouch(loops{ith_loop}, loops{jth_loop}, touchTolerance)
            flagLoopsTouch(ith_loop,jth_loop) = true;
            flagLoopsTouch(jth_loop,ith_loop) = true;
        else
            loopIsInside(ith_loop,jth_loop) = inpolygon(loops{ith_loop}(1,1), loops{ith_loop}(1,2), loops{jth_loop}(:,1), loops{jth_loop}(:,2));
            loopIsInside(jth_loop,ith_loop) = inpolygon(loops{jth_loop}(1,1), loops{jth_loop}(1,2), loops{ith_loop}(:,1), loops{ith_loop}(:,2));
        end
    end
end

% The loop each loop lies directly inside (its parent): of the loops
% around it, the smallest. 0 if it lies inside no loop.
parentOfLoop = zeros(Nloops,1);
for ith_loop = 1:Nloops
    loopsAround = find(loopIsInside(ith_loop,:));
    if ~isempty(loopsAround)
        [~,smallest] = min(abs(signedAreas(loopsAround)));
        parentOfLoop(ith_loop) = loopsAround(smallest);
    end
end

% STEP 1: a counter-clockwise loop directly inside an outer loop runs the
% wrong way for a hole (Q023 A)
for ith_loop = 1:Nloops
    thisParent = parentOfLoop(ith_loop);
    if flagIsOuter(ith_loop) && thisParent>0 && flagIsOuter(thisParent)
        error('VSkel:holeWrongDirection', ...
            ['Loop %.0f runs counter-clockwise, but it lies inside loop %.0f, an outer loop. ' ...
            'A hole must run clockwise: reverse the order of its vertices (for example with flipud) to make it a hole.'], ...
            ith_loop, thisParent);
    end
end

% STEP 2: is every hole wholly inside an outer loop, with no two loops
% touching? Then nothing needs cleaning. Otherwise, note why each loop
% needs it, for the warning.
reasons = {};
for ith_loop = 1:Nloops
    touchingLoops = find(flagLoopsTouch(ith_loop,:));
    thisParent = parentOfLoop(ith_loop);
    if ~isempty(touchingLoops)
        reasons{end+1} = sprintf('loop %.0f touches or crosses loop %s', ith_loop, fcn_INTERNAL_listOfNumbers(touchingLoops)); %#ok<AGROW>
    elseif ~flagIsOuter(ith_loop) && 0==thisParent
        reasons{end+1} = sprintf('loop %.0f (a hole) lies outside every outer loop', ith_loop); %#ok<AGROW>
    elseif ~flagIsOuter(ith_loop) && ~flagIsOuter(thisParent)
        reasons{end+1} = sprintf('loop %.0f (a hole) lies inside loop %.0f, another hole', ith_loop, thisParent); %#ok<AGROW>
    end
end
flagNeedsCleaning = ~isempty(reasons);

if ~flagNeedsCleaning
    % The loops stay as given. Each outer loop starts a piece, in the
    % order given; each hole joins the piece of its parent.
    outerLoops = find(flagIsOuter);
    cleanLoops = cell(0,1);
    pieceOfLoop = zeros(0,1);
    isHole = false(0,1);
    for ith_piece = 1:length(outerLoops)
        holesHere = find(parentOfLoop==outerLoops(ith_piece) & ~flagIsOuter);
        loopsHere = [outerLoops(ith_piece); holesHere];
        cleanLoops = [cleanLoops; loops(loopsHere)]; %#ok<AGROW>
        pieceOfLoop = [pieceOfLoop; ith_piece*ones(length(loopsHere),1)]; %#ok<AGROW>
        isHole = [isHole; false; true(length(holesHere),1)]; %#ok<AGROW>
    end
else
    % STEP 3: clean up with polyshape, and say so
    warning('VSkel:holeNotInside', ...
        ['Not every hole lies wholly inside the shape: %s. The loops were cleaned up with polyshape ' ...
        '(the outer loops joined, minus the holes), so a hole that crosses or touches the outline ' ...
        'becomes a notch, a hole outside the shape is ignored, and holes that overlap become one. ' ...
        'To turn this warning off: warning(''off'',''VSkel:holeNotInside'')'], ...
        strjoin(reasons,'; '));
    [cleanLoops, pieceOfLoop, isHole] = fcn_INTERNAL_cleanWithPolyshape(loops, flagIsOuter);
end
end % Ends fcn_INTERNAL_checkAndGroupLoops

%% fcn_INTERNAL_signedArea
function signedArea = fcn_INTERNAL_signedArea(closedLoop)
% The signed area of a closed loop (last row repeats the first): positive
% if it runs counter-clockwise, negative if clockwise
signedArea = 0.5*sum(closedLoop(1:end-1,1).*closedLoop(2:end,2) - closedLoop(2:end,1).*closedLoop(1:end-1,2));
end % Ends fcn_INTERNAL_signedArea

%% fcn_INTERNAL_loopsTouch
function flagTouch = fcn_INTERNAL_loopsTouch(loopA, loopB, touchTolerance)
% True if any edge of loopA crosses, or comes within touchTolerance of, any
% edge of loopB. Two edges come closest either where they cross, or at an
% end of one of them, so it is enough to check for crossings and the four
% distances from each end to the other edge.
startA = loopA(1:end-1,:); endA = loopA(2:end,:);
startB = loopB(1:end-1,:); endB = loopB(2:end,:);
[indexA, indexB] = ndgrid(1:size(startA,1), 1:size(startB,1));
indexA = indexA(:); indexB = indexB(:);
P1 = startA(indexA,:); P2 = endA(indexA,:);
Q1 = startB(indexB,:); Q2 = endB(indexB,:);

% Proper crossings: each edge's ends lie strictly on opposite sides of the
% other edge
crossZ = @(u,v) u(:,1).*v(:,2) - u(:,2).*v(:,1);
side1 = crossZ(P2-P1, Q1-P1);
side2 = crossZ(P2-P1, Q2-P1);
side3 = crossZ(Q2-Q1, P1-Q1);
side4 = crossZ(Q2-Q1, P2-Q1);
flagCross = (side1.*side2<0) & (side3.*side4<0);

% Ends that come within the tolerance of the other edge
closestDistance = min([ ...
    fcn_INTERNAL_pointToSegmentDistance(P1, Q1, Q2), ...
    fcn_INTERNAL_pointToSegmentDistance(P2, Q1, Q2), ...
    fcn_INTERNAL_pointToSegmentDistance(Q1, P1, P2), ...
    fcn_INTERNAL_pointToSegmentDistance(Q2, P1, P2)],[],2);

flagTouch = any(flagCross | closestDistance<=touchTolerance);
end % Ends fcn_INTERNAL_loopsTouch

%% fcn_INTERNAL_selfCrossings
function edgePairs = fcn_INTERNAL_selfCrossings(closedLoop, touchTolerance)
% The pairs of edges of one closed loop that cross, or come within
% touchTolerance of each other, leaving out neighbouring edges (which
% always share a corner). Edge k runs from vertex k to vertex k+1. Returns
% one row [k m] per pair, k < m; empty if the loop is simple.
edgeStarts = closedLoop(1:end-1,:);
edgeEnds   = closedLoop(2:end,:);
Nedges = size(edgeStarts,1);
edgePairs = zeros(0,2);
if Nedges < 4
    return % a triangle (or less) cannot cross itself
end
[indexA, indexB] = ndgrid(1:Nedges, 1:Nedges);
flagPair = indexB > indexA + 1 & ~(indexA==1 & indexB==Nedges);
indexA = indexA(flagPair); indexB = indexB(flagPair);
P1 = edgeStarts(indexA,:); P2 = edgeEnds(indexA,:);
Q1 = edgeStarts(indexB,:); Q2 = edgeEnds(indexB,:);

% Proper crossings: each edge's ends lie strictly on opposite sides of the
% other edge
crossZ = @(u,v) u(:,1).*v(:,2) - u(:,2).*v(:,1);
side1 = crossZ(P2-P1, Q1-P1);
side2 = crossZ(P2-P1, Q2-P1);
side3 = crossZ(Q2-Q1, P1-Q1);
side4 = crossZ(Q2-Q1, P2-Q1);
flagCross = (side1.*side2<0) & (side3.*side4<0);

% Ends that come within the tolerance of the other edge (touching)
closestDistance = min([ ...
    fcn_INTERNAL_pointToSegmentDistance(P1, Q1, Q2), ...
    fcn_INTERNAL_pointToSegmentDistance(P2, Q1, Q2), ...
    fcn_INTERNAL_pointToSegmentDistance(Q1, P1, P2), ...
    fcn_INTERNAL_pointToSegmentDistance(Q2, P1, P2)],[],2);

flagMeet = flagCross | closestDistance<=touchTolerance;
edgePairs = [indexA(flagMeet) indexB(flagMeet)];
end % Ends fcn_INTERNAL_selfCrossings

%% fcn_INTERNAL_pointToSegmentDistance
function distances = fcn_INTERNAL_pointToSegmentDistance(points, segmentStarts, segmentEnds)
% The distance from each point to the segment in the same row
segmentVectors = segmentEnds - segmentStarts;
segmentLengthsSquared = sum(segmentVectors.^2,2);
fractionAlong = sum((points - segmentStarts).*segmentVectors,2)./segmentLengthsSquared;
fractionAlong(segmentLengthsSquared==0) = 0; % an edge of length 0 is a point
fractionAlong = min(max(fractionAlong,0),1);
closestPoints = segmentStarts + fractionAlong.*segmentVectors;
distances = sum((points - closestPoints).^2,2).^0.5;
end % Ends fcn_INTERNAL_pointToSegmentDistance

%% fcn_INTERNAL_listOfNumbers
function listText = fcn_INTERNAL_listOfNumbers(numbers)
% Numbers as text: "2", "2 and 3", "2, 3 and 4"
numberTexts = arrayfun(@(n) sprintf('%.0f',n), numbers, 'UniformOutput', false);
if isscalar(numberTexts)
    listText = numberTexts{1};
else
    listText = [strjoin(numberTexts(1:end-1),', ') ' and ' numberTexts{end}];
end
end % Ends fcn_INTERNAL_listOfNumbers

%% fcn_INTERNAL_cleanWithPolyshape
function [cleanLoops, pieceOfLoop, isHole] = fcn_INTERNAL_cleanWithPolyshape(loops, flagIsOuter)
% The shape as polyshape sees it: the union of the outer loops minus the
% union of the holes. Each region of the result is one piece; its loops
% are read back and turned to run the way this library expects (polyshape
% itself gives outer boundaries clockwise).

% polyshape warns when it has to repair a loop (for example, two holes that
% overlap); here that is expected, so its warnings are switched off, and
% switched back as they were at the end
warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
restoreWarnings = onCleanup(@() warning(warningState));
warningState2 = warning('off','MATLAB:polyshape:boundary3Points');
restoreWarnings2 = onCleanup(@() warning(warningState2));

outerShape = polyshape();
holeShape  = polyshape();
for ith_loop = 1:numel(loops)
    openLoop = loops{ith_loop}(1:end-1,:);
    if flagIsOuter(ith_loop)
        outerShape = union(outerShape, polyshape(openLoop));
    else
        holeShape = union(holeShape, polyshape(openLoop));
    end
end
cleanShape = subtract(outerShape, holeShape);

% Read the loops back, region by region
cleanLoops = cell(0,1);
pieceOfLoop = zeros(0,1);
isHole = false(0,1);
shapeRegions = regions(cleanShape);
for ith_region = 1:numel(shapeRegions)
    thisRegion = shapeRegions(ith_region);
    outerHere = cell(0,1);
    holesHere = cell(0,1);
    for ith_boundary = 1:numboundaries(thisRegion)
        [xBoundary, yBoundary] = boundary(thisRegion, ith_boundary);
        thisLoop = [xBoundary(:) yBoundary(:)];
        thisLoop = thisLoop(all(isfinite(thisLoop),2),:);
        if ~isequal(thisLoop(1,:), thisLoop(end,:))
            thisLoop = [thisLoop; thisLoop(1,:)]; %#ok<AGROW>
        end

        % Outer loops counter-clockwise, holes clockwise
        if ishole(thisRegion, ith_boundary)
            if fcn_INTERNAL_signedArea(thisLoop)>0
                thisLoop = flipud(thisLoop);
            end
            holesHere{end+1,1} = thisLoop; %#ok<AGROW>
        else
            if fcn_INTERNAL_signedArea(thisLoop)<0
                thisLoop = flipud(thisLoop);
            end
            outerHere{end+1,1} = thisLoop; %#ok<AGROW>
        end
    end
    loopsHere = [outerHere; holesHere];

    % polyshape keeps a hole that touches the outline (or another hole) at
    % one point as a separate loop. Join such loops into one at that point,
    % so that the hole becomes a notch, as for a hole that touches along an
    % edge
    regionSize = max(max(vertcat(loopsHere{:}),[],1) - min(vertcat(loopsHere{:}),[],1));
    loopsHere = fcn_INTERNAL_joinLoopsTouchingAtAPoint(loopsHere, 1E-10*regionSize);
    Nouter = numel(outerHere);
    Nholes = numel(loopsHere) - Nouter;

    cleanLoops = [cleanLoops; loopsHere]; %#ok<AGROW>
    pieceOfLoop = [pieceOfLoop; ith_region*ones(numel(loopsHere),1)]; %#ok<AGROW>
    isHole = [isHole; false(Nouter,1); true(Nholes,1)]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_cleanWithPolyshape

%% fcn_INTERNAL_joinLoopsTouchingAtAPoint
function loopsHere = fcn_INTERNAL_joinLoopsTouchingAtAPoint(loopsHere, touchTolerance)
% Joins loops of one region that touch at a point: a vertex of one loop
% lies on an edge (or a vertex) of another. The two loops become one: walk
% the first loop up to the point, go once around the second loop from that
% point back to it, then go on along the first loop. The point is then two
% vertices at one place. The first loop keeps its place in the list (so
% the outer loop stays first); the second is removed.
flagJoined = true;
while flagJoined
    flagJoined = false;
    for ith_loop = 1:numel(loopsHere)
        for jth_loop = (ith_loop+1):numel(loopsHere)
            [flagFound, joinedLoop] = fcn_INTERNAL_joinTwoLoops(loopsHere{ith_loop}, loopsHere{jth_loop}, touchTolerance);
            if ~flagFound
                [flagFound, joinedLoop] = fcn_INTERNAL_joinTwoLoops(loopsHere{jth_loop}, loopsHere{ith_loop}, touchTolerance);
            end
            if flagFound
                loopsHere{ith_loop} = joinedLoop;
                loopsHere(jth_loop) = [];
                flagJoined = true;
                break
            end
        end
        if flagJoined
            break
        end
    end
end
end % Ends fcn_INTERNAL_joinLoopsTouchingAtAPoint

%% fcn_INTERNAL_joinTwoLoops
function [flagFound, joinedLoop] = fcn_INTERNAL_joinTwoLoops(loopA, loopB, touchTolerance)
% If a vertex of loopB lies on an edge of loopA (within touchTolerance),
% joins the two closed loops there into one closed loop, in loopA's order
flagFound = false;
joinedLoop = [];
openA = loopA(1:end-1,:);
openB = loopB(1:end-1,:);
NA = size(openA,1);
for ith_vertexB = 1:size(openB,1)
    thisPoint = openB(ith_vertexB,:);
    for ith_edgeA = 1:NA
        edgeStart = openA(ith_edgeA,:);
        edgeEnd   = openA(mod(ith_edgeA,NA)+1,:);
        if fcn_INTERNAL_pointToSegmentDistance(thisPoint, edgeStart, edgeEnd)<=touchTolerance
            % Where along loopA the point is: at the edge's start, at its
            % end, or in between (then it is added as a vertex of loopA)
            if norm(thisPoint-edgeStart)<=touchTolerance
                walkA = [openA(ith_edgeA:end,:); openA(1:ith_edgeA-1,:)];
            elseif norm(thisPoint-edgeEnd)<=touchTolerance
                nextVertex = mod(ith_edgeA,NA)+1;
                walkA = [openA(nextVertex:end,:); openA(1:nextVertex-1,:)];
            else
                walkA = [thisPoint; openA(ith_edgeA+1:end,:); openA(1:ith_edgeA,:)];
            end
            walkA(1,:) = thisPoint; % the same point, exactly, in both loops
            walkB = [openB(ith_vertexB:end,:); openB(1:ith_vertexB-1,:)];
            joinedOpen = [walkA; walkB];
            joinedLoop = [joinedOpen; joinedOpen(1,:)];
            flagFound = true;
            return
        end
    end
end
end % Ends fcn_INTERNAL_joinTwoLoops

%% fcn_INTERNAL_plotLoops
function fcn_INTERNAL_plotLoops(figNum, loopsGiven, cleanLoops, isHole)
% Draws the loops given (dashed, grey) and the loops returned (solid:
% outer loops blue, holes red)
figHandle = figure(figNum);
axesHandle = get(figHandle,'CurrentAxes');
if isempty(axesHandle)
    axesHandle = axes('Parent',figHandle);
end
hold(axesHandle,'on');
grid(axesHandle,'on');
axis(axesHandle,'equal');

for ith_loop = 1:numel(loopsGiven)
    plot(axesHandle, loopsGiven{ith_loop}(:,1), loopsGiven{ith_loop}(:,2), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
end
for ith_loop = 1:numel(cleanLoops)
    if isHole(ith_loop)
        thisColor = [1 0 0];
    else
        thisColor = [0 0 1];
    end
    plot(axesHandle, cleanLoops{ith_loop}(:,1), cleanLoops{ith_loop}(:,2), '.-', 'Color', thisColor, 'LineWidth', 2, 'MarkerSize', 15);
end
xlabel(axesHandle,'X [m]');
ylabel(axesHandle,'Y [m]');
end % Ends fcn_INTERNAL_plotLoops
