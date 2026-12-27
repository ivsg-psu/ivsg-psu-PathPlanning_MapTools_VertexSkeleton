% script_test_fcn_VSkel_outwardSkeleton.m
% tests fcn_VSkel_outwardSkeleton.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W070)

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1
%
% Each DEMO case is written to be copied: the call is on its own line,
% exactly as a person would type it, with a comment explaining each input.
% Anything only the test needs is marked "For automatic testing only".

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: A U grown until its gap has closed
figNum = 10001;
titleString = sprintf('DEMO case: A U grown until its gap has closed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape, a U 3 x 3 with a gap 1 wide, and its skeleton
vertices = [0 0; 3 0; 3 3; 2 3; 2 1; 1 1; 1 3; 0 3; 0 0];
[~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);

% The call, exactly as you would type it:
%   vertexSkeleton - the skeleton found above
%   1              - how far to grow the shape (to a cut of -1)
%   FigNum         - the figure to plot its growth in
[outwardCuts, outwardSkeleton, exactToCut] = fcn_VSkel_outwardSkeleton(vertexSkeleton, 1, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types and sizes
assert(iscolumn(outwardCuts) && isstruct(outwardSkeleton));
assert(numel(outwardSkeleton)==numel(outwardCuts));

% Check variable values. By hand: the gap closes at -0.5, the only event;
% then the shape is a square from -0.5 to 3.5, with a fifth corner in the
% middle of its top, where the two parts of the top meet
assert(max(abs(outwardCuts - [0; -0.5])) < 1E-10);
assert(exactToCut <= -1);
assert(isequal(outwardSkeleton(1).polytope, vertexSkeleton(1).polytope));
closedShape = outwardSkeleton(2).polytope;
assert(isscalar(closedShape) && isequal(size(closedShape.Faces), [5 2]));
assert(max(max(abs(sortrows(closedShape.Vertices) - [-0.5 -0.5; -0.5 3.5; 1.5 3.5; 3.5 -0.5; 3.5 3.5]))) < 1E-9);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% Test cases start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _______        _
%  |__   __|      | |
%     | | ___  ___| |_    ___ __ _ ___  ___  ___
%     | |/ _ \/ __| __|  / __/ _` / __|/ _ \/ __|
%     | |  __/\__ \ |_  | (_| (_| \__ \  __/\__ \
%     |_|\___||___/\__|  \___\__,_|___/\___||___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Test%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: Worked by hand: convex, a hole, an island, two shapes
figNum = 20001;
titleString = sprintf('TEST case: Worked by hand: convex, a hole, an island, two shapes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A convex shape has no outward event: only the first depth, with no limit
[~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 2 0; 2 2; 0 2; 0 0], FigNum=-1);
[outwardCuts, outwardSkeleton, exactToCut] = fcn_VSkel_outwardSkeleton(vertexSkeleton, 100);
assert(isequal(outwardCuts, 0) && isscalar(outwardSkeleton) && exactToCut==-Inf);

% A U, grown less than its first outward event: only the first depth
[~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 3 0; 3 3; 2 3; 2 1; 1 1; 1 3; 0 3; 0 0], FigNum=-1);
[outwardCuts, outwardSkeleton, exactToCut] = fcn_VSkel_outwardSkeleton(vertexSkeleton, 0.4);
assert(isequal(outwardCuts, 0) && isscalar(outwardSkeleton) && abs(exactToCut + 0.5) < 1E-12);

% A 10 x 10 square with a 6 x 6 hole: the hole fills at -3. With a 2 x 2
% island in the hole, two pieces; the gap round it, 2 wide, closes at -1
squareWithHole = {[0 0; 10 0; 10 10; 0 10; 0 0], [2 2; 2 8; 8 8; 8 2; 2 2]};
[~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(squareWithHole, FigNum=-1);
[outwardCuts, outwardSkeleton] = fcn_VSkel_outwardSkeleton(vertexSkeleton, 4);
assert(max(abs(outwardCuts - [0; -3])) < 1E-10);
assert(abs(fcn_INTERNAL_grownArea(outwardCuts, outwardSkeleton, -2.5) - (15^2 - 1)) < 1E-9);
assert(abs(fcn_INTERNAL_grownArea(outwardCuts, outwardSkeleton, -4) - 18^2) < 1E-9);
[~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([squareWithHole, {[4 4; 6 4; 6 6; 4 6; 4 4]}], FigNum=-1);
[outwardCuts, outwardSkeleton] = fcn_VSkel_outwardSkeleton(vertexSkeleton, 1.5);
assert(numel(vertexSkeleton(1).polytope)==2 && max(abs(outwardCuts - [0; -1])) < 1E-10);
assert(abs(fcn_INTERNAL_grownArea(outwardCuts, outwardSkeleton, -0.5) - (11^2 - 5^2 + 3^2)) < 1E-9);
assert(abs(fcn_INTERNAL_grownArea(outwardCuts, outwardSkeleton, -1.5) - 13^2) < 1E-9);

% Two 2 x 2 squares 1 apart, both convex: they meet at -0.5 and are one piece
[~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton({[0 0; 2 0; 2 2; 0 2; 0 0], [3 0; 5 0; 5 2; 3 2; 3 0]}, FigNum=-1);
[outwardCuts, outwardSkeleton] = fcn_VSkel_outwardSkeleton(vertexSkeleton, 1);
assert(max(abs(outwardCuts - [0; -0.5])) < 1E-10);
assert(isscalar(outwardSkeleton(2).polytope));
assert(abs(fcn_INTERNAL_grownArea(outwardCuts, outwardSkeleton, -1) - 7*4) < 1E-9);

% A closed-off pocket is a hole of its piece: a 6 x 6 block with a 2 x 3 room
% in it whose doorway, 1 wide, closes at -0.5 and leaves a 1 x 2 pocket
vertices = [0 0; 6 0; 6 6; 3.5 6; 3.5 5; 4 5; 4 2; 2 2; 2 5; 2.5 5; 2.5 6; 0 6; 0 0];
[~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
[outwardCuts, outwardSkeleton] = fcn_VSkel_outwardSkeleton(vertexSkeleton, 2);
closedDoor = find(abs(outwardCuts + 0.5) < 1E-9);
assert(isscalar(closedDoor) && isscalar(outwardSkeleton(closedDoor).polytope));
assert(numel(fcn_VSkel_polytopeLoopsFromFaces(outwardSkeleton(closedDoor).polytope.Vertices, outwardSkeleton(closedDoor).polytope.Faces, FigNum=-1))==2);
assert(abs(fcn_INTERNAL_grownArea(outwardCuts, outwardSkeleton, -0.5) - (7^2 - 1*2)) < 1E-9);
assert(abs(fcn_INTERNAL_grownArea(outwardCuts, outwardSkeleton, -1.5) - 9^2) < 1E-9);

% A hole that touches the outline at one point, (5,0): shrinking the shape, the
% two are one loop there; growing it, they part at once, so 0 is listed twice.
% The hole is a triangle, base 2 and height 2: an area of 2, a perimeter of
% p = 2 + 2*sqrt(5), an inner radius of r = 2*2/p, so it fills at -r, and
% before that its area is 2*(1 - g/r)^2 at a growth of g
loops = fcn_VSkel_loadTestShape('hole touching outline, point', FigNum=-1);
warningState = warning('off','VSkel:holeNotInside');   % expected: the hole touches the outline
[~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
innerRadius = 4/(2 + 2*sqrt(5));
[outwardCuts, outwardSkeleton] = fcn_VSkel_outwardSkeleton(vertexSkeleton, 1);
assert(max(abs(outwardCuts - [0; 0; -innerRadius])) < 1E-9);
assert(abs(fcn_INTERNAL_grownArea(outwardCuts, outwardSkeleton, -0.2) - (10.4*6.4 - 2*(1 - 0.2/innerRadius)^2)) < 1E-9);
assert(abs(fcn_INTERNAL_grownArea(outwardCuts, outwardSkeleton, -1) - 12*8) < 1E-9);
[outwardCuts, outwardSkeleton] = fcn_VSkel_outwardSkeleton(vertexSkeleton, 0.2); % also when grown only a little
warning(warningState);
assert(isequal(outwardCuts, [0; 0]) && abs(fcn_INTERNAL_grownArea(outwardCuts, outwardSkeleton, -0.2) - (10.4*6.4 - 2*(1 - 0.2/innerRadius)^2)) < 1E-9);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Drawn shapes: area against polybuffer, and no jump at an event
figNum = 20002;
titleString = sprintf('TEST case: Drawn shapes: area against polybuffer, and no jump at an event');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% At a size of 1000, since polybuffer's rounding is a fixed length.
% polybuffer grows a shape with sharp corners in 50 small steps (one large
% step can go wrong where parts meet)
for shapeName = {'U','two rooms','drawn horse'}
    loops = fcn_VSkel_loadTestShape(shapeName{1}, FigNum=-1);
    scaleUp = 1000/max(max(loops{1}) - min(loops{1}));
    [~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops{1}*scaleUp, FigNum=-1);
    [outwardCuts, outwardSkeleton, exactToCut] = fcn_VSkel_outwardSkeleton(vertexSkeleton, 1000, FigNum=-1);
    assert(numel(outwardCuts) > 1 && all(diff(outwardCuts) < 0) && exactToCut <= -1000);
    for growth = [60 300 1000]
        stepShape = polyshape(loops{1}(1:end-1,:)*scaleUp);
        for ith_step = 1:50
            stepShape = polybuffer(stepShape, growth/50, 'JointType','miter','MiterLimit',1000);
        end
        grownArea = fcn_INTERNAL_grownArea(outwardCuts, outwardSkeleton, -growth);
        assert(abs(grownArea - area(stepShape)) < 1E-7*grownArea, '%s grown by %g: %.6f, polybuffer %.6f', shapeName{1}, growth, grownArea, area(stepShape));
    end
    % An event takes away only corners and gaps with no width: the area at it
    % is the same from the depth before and the depth after
    for ith_depth = 2:numel(outwardCuts)
        areaBefore = fcn_INTERNAL_areaOf(outwardSkeleton(ith_depth-1).polytope, outwardCuts(ith_depth) - outwardCuts(ith_depth-1));
        areaAfter = fcn_INTERNAL_areaOf(outwardSkeleton(ith_depth).polytope, 0);
        assert(abs(areaBefore - areaAfter) < 1E-9*areaAfter);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Weighted skeletons and pieces with no area
figNum = 20003;
titleString = sprintf('TEST case: Weighted skeletons and pieces with no area');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% With all weights 2, the walls of the U move twice as fast: its gap closes at
% -0.25. Only the first depth is given, and exactToCut says how far it holds
vertices = [0 0; 3 0; 3 3; 2 3; 2 1; 1 1; 1 3; 0 3; 0 0];
[~, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(vertices, Weights=2*ones(1,8), FigNum=-1);
[outwardCuts, outwardSkeleton, exactToCut] = fcn_VSkel_outwardSkeleton(vertexSkeleton, 1);
assert(isequal(outwardCuts, 0) && isscalar(outwardSkeleton) && abs(exactToCut + 0.25) < 1E-12);

% With all weights 1, grown past the event: each face keeps its wall. Walls 4
% to 6 (the gap) are gone, wall 1 is still the bottom, now at y = -0.5, and the
% two parts of the top, on one line now, are walls 3 (right) and 7 (left)
[~, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(vertices, FigNum=-1);
[~, outwardSkeleton] = fcn_VSkel_outwardSkeleton(vertexSkeleton, 1);
closedShape = outwardSkeleton(2).polytope;
assert(isequal(sort(closedShape.wallIndex), [1; 2; 3; 7; 8]));
assert(isequal(closedShape.wallWeight, ones(5,1)));
bottomEnds = closedShape.Vertices(closedShape.Faces(closedShape.wallIndex==1,:),:);
assert(max(abs(bottomEnds(:,2) + 0.5)) < 1E-9);
leftTopEnds = closedShape.Vertices(closedShape.Faces(closedShape.wallIndex==7,:),:);
assert(max(max(abs(sortrows(leftTopEnds) - [-0.5 3.5; 1.5 3.5]))) < 1E-9);

% Two points: nothing to grow, and no error
pointSkeleton = struct('polytope', struct('Vertices',{[0 0],[1 0]}, 'Faces',zeros(0,2), 'vector_direction_of_unit_cut',[0 0]));
[outwardCuts, outwardSkeleton] = fcn_VSkel_outwardSkeleton(pointSkeleton, 1);
assert(isequal(outwardCuts, 0) && isequal(outwardSkeleton(1).polytope, pointSkeleton(1).polytope));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Wrong inputs are errors
figNum = 20004;
titleString = sprintf('TEST case: Wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 2 0; 2 2; 0 2; 0 0], FigNum=-1);
badCases = {
    {5, 1},                       'VSkel:outwardSkeleton:badSkeleton';
    {vertexSkeleton, 0},          'VSkel:outwardSkeleton:badMaxGrowth';
    {vertexSkeleton, -1},         'VSkel:outwardSkeleton:badMaxGrowth';
    {vertexSkeleton, Inf},        'VSkel:outwardSkeleton:badMaxGrowth';
    {vertexSkeleton, [1 2]},      'VSkel:outwardSkeleton:badMaxGrowth'};
for ith_case = 1:size(badCases,1)
    errorID = '';
    try
        fcn_VSkel_outwardSkeleton(badCases{ith_case,1}{:});
    catch errorInfo
        errorID = errorInfo.identifier;
    end
    assert(strcmp(errorID, badCases{ith_case,2}));
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Normal mode without a figure and fast mode give the same
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=[] and FigNum=-1\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 3 0; 3 3; 2 3; 2 1; 1 1; 1 3; 0 3; 0 0];
[~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
[slowCuts, slowSkeleton, slowExact] = fcn_VSkel_outwardSkeleton(vertexSkeleton, 1, FigNum=[]);
[fastCuts, fastSkeleton, fastExact] = fcn_VSkel_outwardSkeleton(vertexSkeleton, 1, FigNum=-1);
assert(isequal(slowCuts, fastCuts) && isequal(slowSkeleton, fastSkeleton) && isequal(slowExact, fastExact));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

%% BUG
% (none yet)

%% Fail conditions
if 1==0

    %% Fails because maxGrowth is not above 0
    [~, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 2 0; 2 2; 0 2; 0 0], FigNum=-1);
    fcn_VSkel_outwardSkeleton(vertexSkeleton, 0);

end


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

%% fcn_INTERNAL_grownArea
function totalArea = fcn_INTERNAL_grownArea(outwardCuts, outwardSkeleton, thisCut)
% The area of the shape grown to the cut thisCut (below 0)
thisDepth = find(outwardCuts >= thisCut - 1E-12, 1, 'last');
totalArea = fcn_INTERNAL_areaOf(outwardSkeleton(thisDepth).polytope, thisCut - outwardCuts(thisDepth));
end % Ends fcn_INTERNAL_grownArea

%% fcn_INTERNAL_areaOf
function totalArea = fcn_INTERNAL_areaOf(pieces, cutStep)
% The area of all pieces, their corners moved on by cutStep: the inside is on
% the left of every face, so holes count below 0
totalArea = 0;
for ith_piece = 1:numel(pieces)
    corners = pieces(ith_piece).Vertices + pieces(ith_piece).vector_direction_of_unit_cut*cutStep;
    starts = corners(pieces(ith_piece).Faces(:,1),:);
    ends = corners(pieces(ith_piece).Faces(:,2),:);
    totalArea = totalArea + 0.5*sum(starts(:,1).*ends(:,2) - ends(:,1).*starts(:,2));
end
end % Ends fcn_INTERNAL_areaOf
