% script_test_fcn_VSkel_polytopeFindWeightedSkeleton.m
% tests fcn_VSkel_polytopeFindWeightedSkeleton.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code (VertexSkeleton W015, D023)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - added TEST case 20014: the new wallIndex field names the input edge
%   % each face lies on (VertexSkeleton W018)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20015 for error lines no test ran (coverage,
%   % VertexSkeleton W014): wrong weights, and a spike of zero width, are
%   % errors
% - TEST case 20008 switches the VSkel:loopClockwise warning on around its
%   % evalc call: under the coverage runner, which turns all warnings off,
%   % nothing was printed and the case failed (its checks are unchanged)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the gating of VertexSkeleton W017 (Q092, Q094, Q120 A): TEST cases
%   % 20010 and 20013 now expect parallel walls of different weights to be
%   % merged by each ParallelWeightRule (hand-worked times and speeds),
%   % not an error; 20006 and 20014 count merged runs instead of checking
%   % them; 20015 adds a weight of 0 and a wrong rule; new TEST cases
%   % 20016 (inside the known-to-work zone: Zone 'works', no warning),
%   % 20017 (nearly parallel walls warned) and 20018 (an unequal head-on
%   % squeeze marks the run uncertain); the fail condition for parallel
%   % walls is now one for a wrong rule; FAST case 80003 switches the
%   % head-on squeeze warning off around its 40 timed calls
%
% 2026_12_16 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TEST and FAST cases whose shapes give the expected head-on squeeze
%   % warning now run through fcn_INTERNAL_quiet, so a test run prints a
%   % warning only when something unexpected happens (VertexSkeleton
%   % W044); their checks are unchanged. The two DEMO cases still print
%   % their one warning each, and say so in a comment
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the two DEMO cases switch the expected head-on squeeze warning off
%   % around their calls (lines marked for automatic testing only); menu
%   % demo 6 still shows it (Q144 C, VertexSkeleton card #5)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - holes (VertexSkeleton card #3): TEST case 20011 now compares every
%   % holed test shape with the library (weights 1); new TEST cases 20019
%   % (a weighted ring worked by hand), 20020 (random weights on holed
%   % shapes, checked face by face), 20021 (a wall's front split around a
%   % heavy hole) and 20022 (wrong holes are errors)

% TO-DO:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu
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
% Checks that need captured output (evalc) or hidden setup go in the TEST
% cases below, never here.

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: A rectangle with one dangerous wall
figNum = 10001;
titleString = sprintf('DEMO case: A rectangle with one dangerous wall');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: its corners in order, counter-clockwise, with the first corner
% repeated at the end. Edge 1 is the bottom wall (row 1 to row 2), edge 2
% the right wall, edge 3 the top, edge 4 the left.
vertices = [0 0; 10 0; 10 5; 0 5; 0 0];

% One weight per edge: the bottom wall moves in 3 times as fast as the
% others, so the shrunk shape keeps further away from it
weights = [3 1 1 1];

% On this shape the bottom wall (weight 3) and the top wall (weight 1) meet
% head-on, a case no source settles for different weights, so the run is
% marked uncertain and the function warns (TEST case 20018 checks it; menu
% demo 6 shows the warning). Typed by itself, the call prints it.

% For automatic testing only: the expected warning is switched off here
warningState = warning('off','VSkel:weightedUnequalSqueeze');

% The call, exactly as you would type it:
%   vertices - the corners of the shape, found above
%   Weights  - the speed of each edge
%   FigNum   - the figure to plot the skeleton in
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(vertices, Weights=weights, FigNum=figNum);

% For automatic testing only: the warning back as it was
warning(warningState);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types and sizes
assert(isnumeric(cut_distance));
assert(size(cut_distance,2)==1);
assert(isstruct(vertexSkeleton));
assert(length(vertexSkeleton)==length(cut_distance));

% Check variable values. Worked by hand: the bottom wall (y = 3t) meets the
% top wall (y = 5 - t) at t = 1.25, at y = 3.75, while the side walls have
% moved in only 1.25 each: a line from x = 1.25 to 8.75. Its ends move in
% at the speed of the side walls that capped them (1 each), so it becomes
% a point at 1.25 + 7.5/2 = 5, at (5, 3.75).
assert(max(abs(cut_distance - [0; 1.25; 5]))<1E-10);
assert(max(abs(vertexSkeleton(end).polytope(1).Vertices - [5 3.75]))<1E-10);

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: Two rooms whose corridor has a dangerous wall
figNum = 10002;
titleString = sprintf('DEMO case: Two rooms whose corridor has a dangerous wall');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: two 4 x 4 rooms joined by a corridor 1 wide (y from 1.5 to
% 2.5), counter-clockwise, first corner repeated at the end. Edge 3, from
% (4,1.5) to (8,1.5), is the corridor's bottom wall.
vertices = [0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4; 0 0];

% The corridor's bottom wall moves in 3 times as fast as the others
weights = ones(12,1);
weights(3) = 3;

% On this shape the corridor's two walls (weights 3 and 1) meet head-on, so
% the run is marked uncertain and the function warns. Typed by itself, the
% call prints it.

% For automatic testing only: the expected warning is switched off here
warningState = warning('off','VSkel:weightedUnequalSqueeze');

% The call, exactly as you would type it:
%   vertices - the corners of the shape, found above
%   Weights  - the speed of each edge
%   FigNum   - the figure to plot the skeleton in
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(vertices, Weights=weights, FigNum=figNum);

% For automatic testing only: the warning back as it was
warning(warningState);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(length(vertexSkeleton)==length(cut_distance));
assert(abs(cut_distance(2) - 0.25)<1E-10);   % the corridor closes (worked out in TEST case 20005)

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: With all weights 1, the same skeleton as the library
figNum = 20001;
titleString = sprintf('TEST case: With all weights 1, the same skeleton as the library');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Every test shape of fcn_VSkel_loadTestShape with one loop (no holes, not
% a clean-up case), convex and non-convex, through both functions. The cut
% distances must agree, and so must the pieces at every depth: the same
% vertices and the same vertex velocities (to 1e-9 times the shape's
% size), in any order of pieces and from any starting vertex. Left out:
% 'single point' and 'single line', which have no area (this function
% stops with an error for them, TEST case 20012).
fprintf(1,'Comparing with the library on every test shape (about 10 s)...\n');
[shapeNames, shapeInfo] = fcn_VSkel_loadTestShape('list');
shapesLeftOut = {'single point','single line'};
Ncompared = 0;
for ith_shape = 1:numel(shapeNames)
    if shapeInfo(ith_shape).HasHoles || shapeInfo(ith_shape).IsCleanupCase || any(strcmp(shapeNames{ith_shape},shapesLeftOut))
        continue
    end
    loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
    shapeSize = max(max(loops{1},[],1) - min(loops{1},[],1));
    [libraryCuts, librarySkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindVertexSkeleton(loops{1}, FigNum=-1));
    [weightedCuts, weightedSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(loops{1}, FigNum=-1));
    [flagSame, whyDifferent] = fcn_INTERNAL_compareSkeletons(libraryCuts, librarySkeleton, weightedCuts, weightedSkeleton, 1E-9*max(1,shapeSize));
    fprintf(1,'   %-34s %s\n', shapeNames{ith_shape}, whyDifferent);
    assert(flagSame, 'Shape ''%s'': %s', shapeNames{ith_shape}, whyDifferent);
    Ncompared = Ncompared + 1;
end
assert(Ncompared>=40);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Weights left out are all 1
figNum = 20002;
titleString = sprintf('TEST case: Weights left out are all 1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

loops = fcn_VSkel_loadTestShape('showcase floor plan');
[cutsDefault, skeletonDefault] = fcn_VSkel_polytopeFindWeightedSkeleton(loops{1});
[cutsOnes, skeletonOnes] = fcn_VSkel_polytopeFindWeightedSkeleton(loops{1}, Weights=ones(size(loops{1},1)-1,1));
assert(isequal(cutsDefault, cutsOnes));
assert(isequal(skeletonDefault, skeletonOnes));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Rectangles, worked by hand
figNum = 20003;
titleString = sprintf('TEST case: Rectangles, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Bottom wall weight 3 (see DEMO case 10001): events at 0, 1.25, 5. At
% 1.25 the shape is the line from (1.25,3.75) to (8.75,3.75), its ends
% moving in at speed 1; the end is the point (5, 3.75).
rectangleVertices = [0 0; 10 0; 10 5; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(rectangleVertices, Weights=[3 1 1 1]));
assert(max(abs(cut_distance - [0; 1.25; 5]))<1E-10);
% The corners at the start move with velocity d solving [n_a; n_b] d = [w_a; w_b]:
% the bottom-left corner, between the left wall (normal (1,0), weight 1)
% and the bottom wall (normal (0,1), weight 3), moves with (1,3)
firstPiece = vertexSkeleton(1).polytope(1);
assert(max(max(abs(firstPiece.vector_direction_of_unit_cut - [1 3; -1 3; -1 -1; 1 -1])))<1E-12);
linePiece = vertexSkeleton(2).polytope(1);
assert(isequal(linePiece.Faces,[1 2; 2 1]));
assert(max(max(abs(sortrows(linePiece.Vertices) - [1.25 3.75; 8.75 3.75])))<1E-10);
assert(max(abs(vertexSkeleton(3).polytope(1).Vertices - [5 3.75]))<1E-10);
assert(isempty(vertexSkeleton(3).polytope(1).Faces));

% Bottom weight 3, right wall weight 2: top and bottom still meet at 1.25,
% now on the line from x = 1.25 to x = 10 - 2*1.25 = 7.5. Its left end
% moves right at 1 (the left wall's weight), its right end left at 2 (the
% right wall's): they meet after 6.25/3, at t = 1.25 + 6.25/3 = 10/3 and
% x = 1.25 + 6.25/3 = 10/3.
[cut_distance, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(rectangleVertices, Weights=[3 2 1 1]));
assert(max(abs(cut_distance - [0; 1.25; 10/3]))<1E-10);
assert(max(abs(vertexSkeleton(end).polytope(1).Vertices - [10/3 3.75]))<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: An L with a dangerous wall, worked by hand
figNum = 20004;
titleString = sprintf('TEST case: An L with a dangerous wall, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The L of fcn_VSkel_loadTestShape('L, unequal widths'): a thin arm 1
% high (y from 0 to 1, x from 2 to 6) and a thick arm 2 wide (x from 0 to
% 2, y up to 5). The bottom wall (edge 1, y = 0) has weight 3. Worked by
% hand:
%  - t = 0.25: the thin arm closes. Its bottom wall is at y = 3t and its top
%    wall at y = 1 - t, so they meet at t = 0.25, y = 0.75. The inward
%    corner (2,1) moves with velocity (-1,-1), so it lands at (1.75,0.75),
%    inside the bottom wall (which then runs from x = 0.25 to 5.75): the
%    first split. The arm's end wall (edge 2, length 1 - 4t) vanishes at
%    the same time. Left: the line from (1.75,0.75) to (5.75,0.75), and the
%    thick arm, x from 0.25 to 1.75, y from 0.75 to 4.75.
%  - t = 1: the thick arm's side walls (x = t and x = 2 - t) meet at x = 1;
%    its bottom (y = 3t) and top (y = 5 - t) walls shrink to length 0 at the
%    same time. Left: the line x = 1 from y = 3 to y = 4.
%  - t = 1.25: that line's ends meet: the bottom end moves up at 3 (capped
%    by the bottom wall), the top end down at 1, so after 1/4, at (1, 3.75).
%  - t = 2.25: the thin arm's line (length 4, both ends moving in at 1,
%    capped by walls of weight 1) becomes the point (3.75, 0.75).
loops = fcn_VSkel_loadTestShape('L, unequal widths');
weights = [3 1 1 1 1 1];
[cut_distance, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(loops{1}, Weights=weights));
assert(max(abs(cut_distance - [0; 0.25; 1; 1.25; 2.25]))<1E-10);
depthTwoPieces = vertexSkeleton(2).polytope;
assert(numel(depthTwoPieces)==2);
assert(any(arrayfun(@(onePiece) any(vecnorm(onePiece.Vertices - [1.75 0.75],2,2)<1E-10), depthTwoPieces)));
lastPoints = vertcat(vertexSkeleton(4).polytope(cellfun(@isempty,{vertexSkeleton(4).polytope.Faces})).Vertices);
assert(max(abs(lastPoints - [1 3.75]))<1E-10);
assert(max(abs(vertexSkeleton(5).polytope(1).Vertices - [3.75 0.75]))<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Two rooms with a dangerous corridor wall, worked by hand
figNum = 20005;
titleString = sprintf('TEST case: Two rooms with a dangerous corridor wall, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The two rooms of DEMO case 10002, the corridor's bottom wall (edge 3)
% with weight 3. Worked by hand:
%  - t = 0.25: the corridor closes. Its inward corner (4,1.5) moves with
%    (-1,3) and the corner (4,2.5) with (-1,-1); they meet where
%    1.5 + 3t = 2.5 - t, at t = 0.25, at (3.75, 2.25), and the same on the
%    right at (8.25, 2.25). Left: the two rooms, each 3.5 x 3.5, and the
%    corridor's line from x = 3.75 to 8.25, at y = 2.25.
%  - t = 1.75: each room keeps a vertex at (3.75, 2.25) (and (8.25, 2.25))
%    in the middle of its straight wall, moving straight in, as the
%    library keeps such vertices. The room's top corner, moving down the
%    wall from y = 3.75, reaches it after 1.5: an event, though the room's
%    shape does not change.
%  - t = 2: the rooms (3.5 wide at t = 0.25) become points (2,2) and
%    (10,2).
%  - t = 2.5: the corridor's line (length 4.5, ends moving in at 1) becomes
%    the point (6, 2.25).
loops = fcn_VSkel_loadTestShape('two rooms');
weights = ones(12,1);
weights(3) = 3;
[cut_distance, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(loops{1}, Weights=weights));
assert(max(abs(cut_distance - [0; 0.25; 1.75; 2; 2.5]))<1E-10);
depthTwoVertices = vertcat(vertexSkeleton(2).polytope.Vertices);
assert(any(vecnorm(depthTwoVertices - [3.75 2.25],2,2)<1E-10));
assert(any(vecnorm(depthTwoVertices - [8.25 2.25],2,2)<1E-10));
assert(numel(vertexSkeleton(2).polytope)==3);
roomPoints = vertcat(vertexSkeleton(4).polytope(cellfun(@isempty,{vertexSkeleton(4).polytope.Faces})).Vertices);
assert(max(max(abs(sortrows(roomPoints) - [2 2; 10 2])))<1E-10);
assert(max(abs(vertexSkeleton(5).polytope(1).Vertices - [6 2.25]))<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Edges stay on their walls' moved lines, and the area shrinks as it should
figNum = 20006;
titleString = sprintf('TEST case: Edges stay on their walls'' moved lines, and the area shrinks as it should');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% For every test shape with one loop, with weights drawn at random between
% 1 and 3 (from a fixed seed, so a failure can be repeated), checked at
% several times t within each depth:
%   1) every edge of every piece with area lies on the moved line of an
%      input wall i, n_i.x = n_i.p_i + w_i*t, and points the same way as
%      that wall (to 1e-9 times the shape's size);
%   2) the area changes at the rate dA/dt = -(sum over edges of w_i times
%      the edge's length) (the area is a quadratic in t within a depth, so
%      a centred difference gives its rate exactly, up to rounding);
%   3) the shape only shrinks: the shape later in a depth lies inside the
%      shape earlier (polyshape, to 1e-9 of the area);
%   4) every piece is a simple polygon (its edges do not cross).
% (Line segments and points have no area and no longer move with walls:
% they are left out of 1) to 4).) Shapes left out: those without area.
%
% Two parallel walls facing the same way, with different weights, that
% come to lie on one line are merged into one wall of a new weight (TEST
% cases 20010 and 20013); the merged wall lies on no input wall's moved
% line, so checks 1) and 2) do not apply. Such runs must finish without
% an error, and are counted, not checked; each one is listed. A merge can
% happen only for a shape that has such a pair of walls in its input.
fprintf(1,'Checking random weights on every test shape (about 20 s)...\n');
[shapeNames, shapeInfo] = fcn_VSkel_loadTestShape('list');
shapesLeftOut = {'single point','single line','vertex on a wall','three in a line'};
randomWeights = RandStream('mt19937ar','Seed',7);
Nchecked = 0;
Nmerged = 0;
for ith_shape = 1:numel(shapeNames)
    if shapeInfo(ith_shape).HasHoles || shapeInfo(ith_shape).IsCleanupCase || any(strcmp(shapeNames{ith_shape},shapesLeftOut))
        continue
    end
    loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
    Nedges = size(loops{1},1)-1;
    for ith_trial = 1:2
        weights = 1 + 2*rand(randomWeights, Nedges, 1);
        [cut_distance, vertexSkeleton, skeletonInfo] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(loops{1}, Weights=weights, FigNum=-1));
        if ~isempty(skeletonInfo.Merges)
            assert(fcn_INTERNAL_hasParallelWallsWithDifferentWeights(loops{1}, weights), 'Shape ''%s'' has no parallel walls with different weights, yet walls were merged.', shapeNames{ith_shape});
            assert(strcmp(skeletonInfo.Zone,'uncertain'));
            fprintf(1,'   %-34s merged %.0f pair(s) of parallel walls (not checked)\n', shapeNames{ith_shape}, size(skeletonInfo.Merges,1));
            Nmerged = Nmerged + 1;
            continue
        end
        fcn_INTERNAL_checkWeightedSkeleton(loops{1}, weights, cut_distance, vertexSkeleton, shapeNames{ith_shape});
        Nchecked = Nchecked + 1;
    end
end
fprintf(1,'   %.0f weighted skeletons checked, %.0f with merged walls finished\n', Nchecked, Nmerged);
assert(Nchecked>=70);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The convex prototype's cases
figNum = 20007;
titleString = sprintf('TEST case: The convex prototype''s cases');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A six-sided shape, symmetric about x = 5, its bottom wall with weight 2.
% The prototype (VertexSkeleton W015, checked there against a weighted
% erosion on a pixel grid) found the corners at the bottom vanish at 2.5
% and the slanted walls next to them at 10/3, when the shape becomes a
% line at y = 20/3. By symmetry the line's end is the point (5, 20/3).
% (The prototype moved the line's ends at the speed their slanted walls
% cross the line, 1.1662; here they move at the walls' weight, 1, as the
% library does with all weights 1, so the last time differs.)
hexagonVertices = [0 0; 10 0; 13 5; 10 10; 0 10; -3 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(hexagonVertices, Weights=[2 1 1 1 1 1]));
assert(length(cut_distance)==4);
assert(max(abs(cut_distance(1:3) - [0; 2.5; 10/3]))<1E-10);
assert(max(abs(vertexSkeleton(end).polytope(1).Vertices - [5 20/3]))<1E-10);

% The line at 10/3 runs between the slanted walls' lines at y = 20/3; its
% ends then move in at 1 each
linePiece = vertexSkeleton(3).polytope(1);
lineLength = abs(diff(linePiece.Vertices(:,1)));
assert(abs(cut_distance(4) - (10/3 + lineLength/2))<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A clockwise loop is turned around, its weights following their edges
figNum = 20008;
titleString = sprintf('TEST case: A clockwise loop is turned around, its weights following their edges');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The rectangle given clockwise: edge 4, from (10,0) to (0,0), is the
% bottom wall, with weight 3. It must give the skeleton of DEMO case 10001,
% with a warning that the loop was turned around.
clockwiseVertices = [0 0; 0 5; 10 5; 10 0; 0 0];
% The warning is switched on for this call, then put back: a test runner
% may have switched warnings off, and then nothing is printed for evalc
% to catch (this case failed under the coverage runner, W014)
% (The unequal head-on squeeze of its bottom and top walls also warns,
% after it, TEST case 20018; so the clockwise warning's identifier is
% checked with equal weights, where it is the only warning. A warning
% that is switched off still sets lastwarn, so switching the other off
% would not do.)
warningState = warning('on','VSkel:loopClockwise');
[printedText, cut_distance] = evalc('fcn_VSkel_polytopeFindWeightedSkeleton(clockwiseVertices, Weights=[1 1 1 3])');
assert(contains(printedText,'turned counter-clockwise'));
assert(max(abs(cut_distance - [0; 1.25; 5]))<1E-10);
lastwarn('','');
evalc('fcn_VSkel_polytopeFindWeightedSkeleton(clockwiseVertices)');
warning(warningState);
[~, warningID] = lastwarn;
assert(strcmp(warningID,'VSkel:loopClockwise'));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A 1x1 cell array holding one loop is accepted
figNum = 20009;
titleString = sprintf('TEST case: A 1x1 cell array holding one loop is accepted');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

loops = fcn_VSkel_loadTestShape('comb');
[cutsFromCell, skeletonFromCell] = fcn_VSkel_polytopeFindWeightedSkeleton(loops);
[cutsFromMatrix, skeletonFromMatrix] = fcn_VSkel_polytopeFindWeightedSkeleton(loops{1});
assert(isequal(cutsFromCell, cutsFromMatrix));
assert(isequal(skeletonFromCell, skeletonFromMatrix));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Two edges on one straight line
figNum = 20010;
titleString = sprintf('TEST case: Two edges on one straight line');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A rectangle whose bottom wall is given as two edges, (0,0)-(4,0) and
% (4,0)-(10,0). With the same weight, they are one wall: the skeleton is
% that of the rectangle with that weight on its bottom wall.
splitBottomVertices = [0 0; 4 0; 10 0; 10 5; 0 5; 0 0];
cut_distance = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(splitBottomVertices, Weights=[3 3 1 1 1]));
assert(max(abs(cut_distance - [0; 1.25; 5]))<1E-10);

% With different weights, 3 and 1, the skeleton is not uniquely defined
% there, so the two edges are merged into one wall, with a warning; its
% weight follows ParallelWeightRule (Q120 A). Worked by hand: a bottom
% wall of weight w meets the top wall (weight 1) at t = 5/(w+1), when the
% side walls vanish too; the line left, from x = t to 10 - t, then
% shrinks to its middle at speed 1 from each end, ending at t = 5.
%   'average' (the default): w = 2, so t = 5/3
[results, warningID] = fcn_INTERNAL_lastWarningOf(@() fcn_VSkel_polytopeFindWeightedSkeleton(splitBottomVertices, Weights=[3 1 1 1 1]), 3);
[cut_distance, ~, skeletonInfo] = results{:};
assert(max(abs(cut_distance - [0; 5/3; 5]))<1E-10);
assert(strcmp(skeletonInfo.Zone,'uncertain'));
assert(max(abs(skeletonInfo.Merges - [0 1 2 2]))<1E-12);
assert(any(skeletonInfo.Reasons=="Parallel walls of different weights merged (ParallelWeightRule)"));
assert(~isempty(warningID));
%   'max': w = 3, as in DEMO case 10001 (t = 1.25)
[cut_distance, ~, skeletonInfo] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(splitBottomVertices, Weights=[3 1 1 1 1], ParallelWeightRule='max'));
assert(max(abs(cut_distance - [0; 1.25; 5]))<1E-10);
assert(max(abs(skeletonInfo.Merges - [0 1 2 3]))<1E-12);
%   'min': w = 1, the plain rectangle (t = 2.5)
cut_distance = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(splitBottomVertices, Weights=[3 1 1 1 1], ParallelWeightRule='min'));
assert(max(abs(cut_distance - [0; 2.5; 5]))<1E-10);
% The merge warning, alone: with equal weights on the top and bottom
% walls after the merge ('min'), it is the only uncertain case
[~, warningID] = fcn_INTERNAL_lastWarningOf(@() fcn_VSkel_polytopeFindWeightedSkeleton(splitBottomVertices, Weights=[3 1 1 1 1], ParallelWeightRule='min'), 1);
assert(strcmp(warningID,'VSkel:weightedParallelMerged'));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Shapes with holes: with all weights 1, the same skeleton as the library
figNum = 20011;
titleString = sprintf('TEST case: Shapes with holes: with all weights 1, the same skeleton as the library');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Every test shape with holes that is not a clean-up case, through both
% functions: the same events (cut distances), and the same shape at seven
% cuts (its area, read from each stored skeleton; vertex order may
% differ). Holes alone keep the run in the known-to-work zone (Q190's
% default).
[shapeNames, shapeInfo] = fcn_VSkel_loadTestShape('list');
Ncompared = 0;
for ith_shape = find([shapeInfo.HasHoles] & ~[shapeInfo.IsCleanupCase])
    loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
    [libraryCuts, librarySkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1));
    [weightedCuts, weightedSkeleton, skeletonInfo] = fcn_VSkel_polytopeFindWeightedSkeleton(loops, FigNum=-1);
    finalCut = libraryCuts(end);
    assert(numel(libraryCuts)==numel(weightedCuts) && max(abs(libraryCuts - weightedCuts)) <= 1E-8*max(1,finalCut), ...
        'Shape ''%s'': the events differ', shapeNames{ith_shape});
    libraryStored = fcn_VSkel_storeSkeleton(libraryCuts, librarySkeleton, FigNum=-1);
    weightedStored = fcn_VSkel_storeSkeleton(weightedCuts, weightedSkeleton, FigNum=-1);
    for cutShare = [0 0.1 0.25 0.4 0.6 0.8 0.95]
        libraryArea = fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCut(libraryStored, cutShare*finalCut));
        weightedArea = fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCut(weightedStored, cutShare*finalCut));
        assert(abs(libraryArea - weightedArea) <= 1E-9*max(1,abs(libraryArea)), ...
            'Shape ''%s'' at %.0f%% of the final cut: areas %.12g and %.12g', shapeNames{ith_shape}, 100*cutShare, libraryArea, weightedArea);
    end
    assert(strcmp(skeletonInfo.Zone,'works'));
    Ncompared = Ncompared + 1;
end
assert(Ncompared>=11);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A ring with weighted walls, worked by hand
figNum = 20019;
titleString = sprintf('TEST case: A ring with weighted walls, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A 10 x 10 square with a centred 4 x 4 square hole (clockwise): a gap of
% 3 all round. With the hole's walls at weight 3 and the outline's at 1,
% at time t the outline is the square from t to 10 - t and the hole the
% square from 3 - 3t to 7 + 3t: the gap closes when t + 3t = 3, t = 0.75,
% and the area is (10 - 2t)^2 - (4 + 6t)^2 until then (at t = 0.5: 81 - 49
% = 32). With the weights the other way round, the gap closes at the same
% time, but nearer the hole: area (10 - 6t)^2 - (4 + 2t)^2 (at 0.5: 49 - 25
% = 24).
outline = [0 0; 10 0; 10 10; 0 10; 0 0];
hole = [3 3; 3 7; 7 7; 7 3; 3 3];
for ith_case = 1:2
    if 1==ith_case
        weights = [1 1 1 1 3 3 3 3];
        expectedArea = 32;
    else
        weights = [3 3 3 3 1 1 1 1];
        expectedArea = 24;
    end
    [cut_distance, vertexSkeleton, skeletonInfo] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton({outline, hole}, Weights=weights, FigNum=-1));
    assert(abs(cut_distance(2) - 0.75) < 1E-10);
    storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
    assert(abs(fcn_INTERNAL_outlineArea(fcn_VSkel_shapeAtCut(storedSkeleton, 0.5)) - expectedArea) < 1E-9);
    % One piece with a hole in it until the gap closes
    assert(numel(vertexSkeleton(1).polytope)==1 && size(vertexSkeleton(1).polytope.Faces,1)==8);
    fcn_INTERNAL_checkHoledSkeleton({outline, hole}, weights, cut_distance, vertexSkeleton, sprintf('ring, case %d', ith_case));
    assert(any(strcmp(skeletonInfo.Zone, {'works','uncertain'})));
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Random weights on shapes with holes: faces on their walls, the area rate right
figNum = 20020;
titleString = sprintf('TEST case: Random weights on shapes with holes: faces on their walls, the area rate right');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Every holed test shape that is not a clean-up case, with random weights
% from 1 to 3 (two trials each): every face of every piece with area lies
% on the moved line of the input wall its wallIndex names, and the area
% changes at minus the sum of weight times face length. Runs that merged
% parallel walls (their merged wall lies on no input wall's line) are
% counted, not checked.
[shapeNames, shapeInfo] = fcn_VSkel_loadTestShape('list');
randomWeights = RandStream('mt19937ar','Seed',11);
Nchecked = 0;
Nmerged = 0;
for ith_shape = find([shapeInfo.HasHoles] & ~[shapeInfo.IsCleanupCase])
    loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
    Nedges = sum(cellfun(@(oneLoop) size(oneLoop,1)-1, loops));
    for ith_trial = 1:2
        weights = 1 + 2*rand(randomWeights, Nedges, 1);
        [cut_distance, vertexSkeleton, skeletonInfo] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(loops, Weights=weights, FigNum=-1));
        if ~isempty(skeletonInfo.Merges)
            Nmerged = Nmerged + 1;
            continue
        end
        fcn_INTERNAL_checkHoledSkeleton(loops, weights, cut_distance, vertexSkeleton, shapeNames{ith_shape});
        Nchecked = Nchecked + 1;
    end
end
fprintf(1,'   %.0f weighted skeletons with holes checked, %.0f with merged walls finished\n', Nchecked, Nmerged);
assert(Nchecked>=15);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A wall's front split around a heavy hole: one wall, two faces
figNum = 20021;
titleString = sprintf('TEST case: A wall''s front split around a heavy hole: one wall, two faces');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A 20 x 6 rectangle with a small square hole near its long bottom wall,
% the hole's walls 4 times as heavy. The hole grows fast and reaches the
% bottom wall's front, which then runs on either side of it: one input wall
% (edge 1) on two faces of one piece at once (Biedl et al. 2015, Lemma 8).
outline = [0 0; 20 0; 20 6; 0 6; 0 0];
hole = [9.5 1.5; 9.5 2.5; 10.5 2.5; 10.5 1.5; 9.5 1.5];
weights = [1 1 1 1 4 4 4 4];
[cut_distance, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton({outline, hole}, Weights=weights, FigNum=-1));
flagSplitFace = false;
for ith_depth = 1:numel(cut_distance)
    for ith_piece = 1:numel(vertexSkeleton(ith_depth).polytope)
        if sum(vertexSkeleton(ith_depth).polytope(ith_piece).wallIndex==1) >= 2
            flagSplitFace = true;
        end
    end
end
assert(flagSplitFace);
fcn_INTERNAL_checkHoledSkeleton({outline, hole}, weights, cut_distance, vertexSkeleton, 'split face');

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Wrong holes are errors
figNum = 20022;
titleString = sprintf('TEST case: Wrong holes are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

outline = [0 0; 10 0; 10 10; 0 10; 0 0];
% A hole running counter-clockwise
flag_errored = false;
try
    fcn_VSkel_polytopeFindWeightedSkeleton({outline, [3 3; 7 3; 7 7; 3 7; 3 3]});
catch ME
    flag_errored = true;
    assert(strcmp(ME.identifier,'VSkel:holeWrongDirection'));
end
assert(flag_errored);
% A hole outside the outline
flag_errored = false;
try
    fcn_VSkel_polytopeFindWeightedSkeleton({outline, [12 3; 12 7; 16 7; 16 3; 12 3]});
catch ME
    flag_errored = true;
    assert(strcmp(ME.identifier,'VSkel:weightedHoleOutside'));
end
assert(flag_errored);
% One weight too few (the outline's 4 and the hole's 4 edges are 8)
flag_errored = false;
try
    fcn_VSkel_polytopeFindWeightedSkeleton({outline, [3 3; 3 7; 7 7; 7 3; 3 3]}, Weights=ones(7,1));
catch ME
    flag_errored = true;
    assert(contains(ME.message, 'with holes'));
end
assert(flag_errored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Shapes without area are an error
figNum = 20012;
titleString = sprintf('TEST case: Shapes without area are an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% 'single line' (three points on a line, closed) and 'single point' have
% no area; the library returns them as a line or a point, but this function
% needs at least 3 corners that are not on one line
for thisName = {'single line','single point'}
    loops = fcn_VSkel_loadTestShape(thisName{1});
    flag_errored = false;
    try
        fcn_VSkel_polytopeFindWeightedSkeleton(loops{1}, FigNum=-1);
    catch ME
        flag_errored = true;
        assert(any(strcmp(ME.identifier,{'VSkel:weightedTooFewPoints','VSkel:weightedUnsupported'})));
    end
    assert(flag_errored);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Two parallel walls with different weights that meet are merged
figNum = 20013;
titleString = sprintf('TEST case: Two parallel walls with different weights that meet are merged');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A rectangle with a step in its right side: the lower right wall (edge 2,
% x = 10) has weight 3, the upper right wall (edge 4, x = 9) weight 1, and
% the step between them (edge 3, at y = 4) has length 1. The lower wall,
% at x = 10 - 3t, catches up with the upper one, at x = 9 - t, at t = 0.5,
% when the step vanishes. The two walls then lie on one line, x = 8.5,
% facing the same way, with different weights; the skeleton is not
% uniquely defined there (Biedl et al. 2015). They are merged into one
% wall (Q120 A), with a warning, which from then on moves in at the merged
% weight: x = 8.5 - w*(t - 0.5).
stepVertices = [0 0; 10 0; 10 4; 9 4; 9 8; 0 8; 0 0];
for ruleAndWeight = {'average', 2; 'max', 3; 'min', 1}'
    thisRule = ruleAndWeight{1};
    mergedWeight = ruleAndWeight{2};
    [results, warningID, printedText] = fcn_INTERNAL_lastWarningOf(@() fcn_VSkel_polytopeFindWeightedSkeleton(stepVertices, Weights=[1 3 1 1 1 1], ParallelWeightRule=thisRule), 3);
    [cut_distance, vertexSkeleton, skeletonInfo] = results{:};
    assert(~isempty(warningID));
    assert(contains(printedText,'At time 0.5, edges 2 and 4'), 'Rule %s: %s', thisRule, printedText);
    assert(strcmp(skeletonInfo.Zone,'uncertain'));
    assert(max(abs(skeletonInfo.Merges - [0.5 2 4 mergedWeight]))<1E-10);

    % The depth that starts at t = 0.5: its right wall is at x = 8.5, and
    % its two corners move left at the merged weight
    mergeDepth = find(abs(cut_distance - 0.5)<1E-10);
    assert(isscalar(mergeDepth));
    thisPiece = vertexSkeleton(mergeDepth).polytope(1);
    rightCorners = abs(thisPiece.Vertices(:,1) - 8.5)<1E-10;
    assert(nnz(rightCorners)==2, 'Rule %s: %.0f corners at x = 8.5', thisRule, nnz(rightCorners));
    assert(max(abs(thisPiece.vector_direction_of_unit_cut(rightCorners,1) + mergedWeight))<1E-10);
    % Its face on the merged wall gives the first of the two edges, 2
    rightFace = all(rightCorners(thisPiece.Faces),2);
    assert(isequal(thisPiece.wallIndex(rightFace), 2));
    % It finishes: the last piece is a point
    assert(size(vertexSkeleton(end).polytope(1).Vertices,1)==1);
end

% With the same weight on both, the two walls move in together and never
% meet: the skeleton is found (the same as the library's, TEST case 20001
% style)
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(stepVertices, Weights=[1 1 1 1 1 1]);
[libraryCuts, librarySkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(stepVertices, FigNum=-1);
assert(fcn_INTERNAL_compareSkeletons(libraryCuts, librarySkeleton, cut_distance, vertexSkeleton, 1E-8));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: wallIndex names the input edge each face lies on
figNum = 20014;
titleString = sprintf('TEST case: wallIndex names the input edge each face lies on');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Worked by hand, the rectangle with bottom weight 3 (DEMO case 10001):
% at the start, face i is edge i. At 1.25 the shape is a line at y = 3.75
% lying on the bottom wall (edge 1, pointing in +x) and the top wall (edge
% 3, pointing in -x): the face pointing in +x is on edge 1, the other on 3.
rectangleVertices = [0 0; 10 0; 10 5; 0 5; 0 0];
[~, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(rectangleVertices, Weights=[3 1 1 1]));
assert(isequal(vertexSkeleton(1).polytope(1).wallIndex, [1; 2; 3; 4]));
linePiece = vertexSkeleton(2).polytope(1);
faceDirectionX = linePiece.Vertices(linePiece.Faces(:,2),1) - linePiece.Vertices(linePiece.Faces(:,1),1);
assert(isequal(linePiece.wallIndex(faceDirectionX>0), 1));
assert(isequal(linePiece.wallIndex(faceDirectionX<0), 3));
assert(isequal(size(vertexSkeleton(3).polytope(1).wallIndex), [0 1]));   % the final point
% Given clockwise, the bottom wall is edge 4 (from (10,0) to (0,0)): its
% face, along y = 0, is still called edge 4
[~, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 0 5; 10 5; 10 0; 0 0], Weights=[1 1 1 3]));
firstPiece = vertexSkeleton(1).polytope(1);
faceStartY = firstPiece.Vertices(firstPiece.Faces(:,1),2);
faceEndY   = firstPiece.Vertices(firstPiece.Faces(:,2),2);
flagBottomFace = abs(faceStartY)<1E-12 & abs(faceEndY)<1E-12;
assert(isequal(firstPiece.wallIndex(flagBottomFace), 4));
% A bottom wall given as two edges of the same weight is one wall: the
% first of the two edges
[~, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 4 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 3 1 1 1]));
assert(isequal(vertexSkeleton(1).polytope(1).wallIndex, [1; 3; 4; 5]));

% Every test shape with one loop, with weights drawn at random between 1
% and 3 (fixed seed): every face lies on the moved line of the input edge
% wallIndex names, and points the same way (pieces with area: at several
% times in each depth; line segments: on the line the edge had at the
% time the segment was made, since a segment's line then stops moving)
fprintf(1,'Checking wallIndex on every test shape (about 5 s)...\n');
[shapeNames, shapeInfo] = fcn_VSkel_loadTestShape('list');
shapesLeftOut = {'single point','single line','vertex on a wall','three in a line'};
randomWeights = RandStream('mt19937ar','Seed',11);
Nchecked = 0;
for ith_shape = 1:numel(shapeNames)
    if shapeInfo(ith_shape).HasHoles || shapeInfo(ith_shape).IsCleanupCase || any(strcmp(shapeNames{ith_shape},shapesLeftOut))
        continue
    end
    loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
    weights = 1 + 2*rand(randomWeights, size(loops{1},1)-1, 1);
    [cut_distance, vertexSkeleton, skeletonInfo] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(loops{1}, Weights=weights, FigNum=-1));
    if ~isempty(skeletonInfo.Merges)
        % A merged wall lies on no input edge's moved line (TEST case
        % 20013); such runs are counted in TEST case 20006
        continue
    end
    fcn_INTERNAL_checkWallIndex(loops{1}, weights, cut_distance, vertexSkeleton, shapeNames{ith_shape});
    Nchecked = Nchecked + 1;
end
fprintf(1,'   wallIndex checked on %.0f weighted skeletons\n', Nchecked);
assert(Nchecked>=35);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Wrong weights, and a spike of zero width, are errors
% (VertexSkeleton W014: the checks no case reached.) A 2 x 2 square given
% with an extra point at (4,0): the loop runs out to (4,0) and straight
% back to (2,0), a spike of zero width at its second point.
figNum = 20015;
titleString = sprintf('TEST case: Wrong weights, and a spike of zero width, are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

rectangleVertices = [0 0; 10 0; 10 5; 0 5; 0 0];
% Each case: the vertices, the weights, and the text the error message
% must contain
badCases = {
    rectangleVertices,                     [3 1 1],     'must be 4 positive numbers';  % one too few
    rectangleVertices,                     [3 1 -1 1],  'must be 4 positive numbers';  % one below 0
    rectangleVertices,                     [3 1 0 1],   'must be 4 positive numbers';  % one of 0 (design section 4.2)
    [0 0; 4 0; 2 0; 2 2; 0 2; 0 0],        [],          'doubles back on itself at point 2'};
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_VSkel_polytopeFindWeightedSkeleton(badCases{ith_case,1}, Weights=badCases{ith_case,2});
    catch ME
        flag_errored = true;
        assert(contains(ME.message, badCases{ith_case,3}), 'Case %.0f: the message was: %s', ith_case, ME.message);
    end
    assert(flag_errored);
end

% A ParallelWeightRule that is not one of the three words
flag_errored = false;
try
    fcn_VSkel_polytopeFindWeightedSkeleton(rectangleVertices, Weights=[3 1 1 1], ParallelWeightRule='mean');
catch ME
    flag_errored = true;
    assert(contains(ME.message,'ParallelWeightRule'));
end
assert(flag_errored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A run inside the known-to-work zone says so, with no warning
% (VertexSkeleton W017, design section 4.1.) A rectangle whose right wall
% is heavy (weight 2): the top and bottom walls (both weight 1) meet
% head-on at t = 2.5, so the squeeze is between equal weights; the line
% left, from x = 2.5 to 5, then shrinks from its ends at 1 and 2, ending at
% t = 2.5 + 2.5/3. No two walls of different weights are nearly parallel.
% And a triangle with three different weights, which ends in a point. Both
% are in the zone known to work.
figNum = 20016;
titleString = sprintf('TEST case: A run inside the known-to-work zone says so, with no warning');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[cut_distance, ~, skeletonInfo] = fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], Weights=[1 2 1 1]);
assert(max(abs(cut_distance - [0; 2.5; 2.5 + 2.5/3]))<1E-10);
assert(strcmp(skeletonInfo.Zone,'works'));

insideCases = {[0 0; 10 0; 10 5; 0 5; 0 0], [1 2 1 1];
               [0 0; 6 0; 2 4; 0 0],        [1 2 3]};
for ith_case = 1:size(insideCases,1)
    [results, warningID] = fcn_INTERNAL_lastWarningOf(@() fcn_VSkel_polytopeFindWeightedSkeleton(insideCases{ith_case,1}, Weights=insideCases{ith_case,2}), 3);
    skeletonInfo = results{3};
    assert(strcmp(skeletonInfo.Zone,'works'), 'Case %.0f: %s', ith_case, strjoin(skeletonInfo.Reasons,'; '));
    assert(isempty(skeletonInfo.Reasons));
    assert(isempty(skeletonInfo.Merges) && isempty(skeletonInfo.NearlyParallel) && isempty(skeletonInfo.UnequalSqueezes));
    assert(isempty(warningID), 'Case %.0f warned: %s', ith_case, warningID);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Nearly parallel walls of different weights are warned about
% (Q092 A.) The bottom of a rectangle is two edges that meet at 0.5
% degrees, with weights 1 and 2. The corner between them moves at
% (2 - cos(0.5 degrees))/sin(0.5 degrees), about 115, since its speed
% grows like 1 over the sine of the angle; its place is then less
% accurate. A warning names the edges, and the run is marked uncertain.
% With equal weights there, no warning.
figNum = 20017;
titleString = sprintf('TEST case: Nearly parallel walls of different weights are warned about');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

bentBottomVertices = [0 0; 5 0; 10 5*tand(0.5); 10 5; 0 5; 0 0];
[results, warningID, printedText] = fcn_INTERNAL_lastWarningOf(@() fcn_VSkel_polytopeFindWeightedSkeleton(bentBottomVertices, Weights=[1 2 1 1 1]), 3);
skeletonInfo = results{3};
assert(strcmp(skeletonInfo.Zone,'uncertain'));
assert(contains(printedText,'Edges 1 and 2, of different weights, meet at 0.5 degrees'), printedText);
assert(size(skeletonInfo.NearlyParallel,1)>=1);
assert(isequal(skeletonInfo.NearlyParallel(1,1:2), [1 2]));
assert(abs(skeletonInfo.NearlyParallel(1,3) - 0.5)<1E-9);
assert(skeletonInfo.NearlyParallel(1,4) > 57);   % over 57 times its walls' speed (1/sin(1 degree) = 57.3)
assert(~isempty(warningID));
% Equal weights at that corner: nothing to warn about
[results, warningID] = fcn_INTERNAL_lastWarningOf(@() fcn_VSkel_polytopeFindWeightedSkeleton(bentBottomVertices, Weights=[1 1 1 1 1]), 3);
assert(isempty(results{3}.NearlyParallel));
assert(~strcmp(warningID,'VSkel:weightedNearlyParallel'));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Walls of different weights meeting head-on mark the run uncertain
% (Design section 4.3, Q094 A.) DEMO case 10001's rectangle: its bottom
% wall (weight 3) and top wall (weight 1) meet head-on at t = 1.25. How
% the ends of the line left then move is defined here (each at its capping
% wall's weight) but confirmed by no source for unequal weights, so the run
% is marked uncertain, with a warning, and the case is listed.
figNum = 20018;
titleString = sprintf('TEST case: Walls of different weights meeting head-on mark the run uncertain');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[results, warningID] = fcn_INTERNAL_lastWarningOf(@() fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 1 1 1]), 3);
[cut_distance, ~, skeletonInfo] = results{:};
assert(max(abs(cut_distance - [0; 1.25; 5]))<1E-10);   % the skeleton itself is unchanged
assert(strcmp(warningID,'VSkel:weightedUnequalSqueeze'));
assert(strcmp(skeletonInfo.Zone,'uncertain'));
assert(isequal(skeletonInfo.Reasons, "Walls of different weights met head-on"));
assert(max(abs(skeletonInfo.UnequalSqueezes - [1.25 1 3]))<1E-10);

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

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 10 0; 10 5; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(vertices, Weights=[3 1 1 1], FigNum=[]));

assert(max(abs(cut_distance - [0; 1.25; 5]))<1E-10);
assert(length(vertexSkeleton)==3);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 10 0; 10 5; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(vertices, Weights=[3 1 1 1], FigNum=-1));

assert(max(abs(cut_distance - [0; 1.25; 5]))<1E-10);
assert(length(vertexSkeleton)==3);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 20;
loops = fcn_VSkel_loadTestShape('two rooms');
weights = ones(12,1);
weights(3) = 3;

% The corridor's walls (weights 3 and 1) meet head-on, which warns once
% per call (TEST case 20018 checks that warning); switched off here so
% the 40 timed calls do not print it 40 times, then put back
warningState = warning('off','VSkel:weightedUnequalSqueeze');

tic;
for ith_test = 1:Niterations
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(loops{1}, Weights=weights, FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(loops{1}, Weights=weights, FigNum=-1);
end
fast_method = toc;

warning(warningState);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;
barLabels = {'Normal mode','Fast mode (FigNum=-1)'};
X = categorical(barLabels);
X = reordercats(X,barLabels); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method]*1000/Niterations;
bar(X,Y)
ylabel('Execution time (Milliseconds)')
fprintf(1,'Average time per call (ms): normal %.3f, fast mode %.3f\n',Y(1),Y(2));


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

% close all;

%% BUG
% (none yet)

%% Fail conditions
if 1==0

    %% Fails because the number of weights is not the number of edges
    fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 1 1]);

    %% Fails because a weight is not positive
    fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 1 0 1]);

    %% Fails because ParallelWeightRule is not 'average', 'max' or 'min'
    fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 4 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 1 1 1 1], ParallelWeightRule='mean');

    %% Fails because the shape has a hole (not supported yet)
    fcn_VSkel_polytopeFindWeightedSkeleton({[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]});

    %% Fails because the option name is misspelled
    fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], Wieghts=[3 1 1 1]);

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

%% fcn_INTERNAL_quiet
function varargout = fcn_INTERNAL_quiet(skeletonCall)
% Runs a skeleton call with its expected warnings kept off the screen (a
% test shape given clockwise is turned around with a warning, as it
% should be, TEST case 20008 checks that warning; random weights often
% meet the uncertain cases, whose warnings TEST cases 20010, 20013, 20017
% and 20018 check)
warningState = warning;
restoreWarnings = onCleanup(@() warning(warningState));
warning('off','VSkel:loopClockwise');
warning('off','VSkel:weightedParallelMerged');
warning('off','VSkel:weightedNearlyParallel');
warning('off','VSkel:weightedUnequalSqueeze');
% As many outputs as the caller asks for (the library's skeleton function,
% also run through here, has only two)
varargout = cell(1,max(nargout,1));
[varargout{:}] = skeletonCall();
end % Ends fcn_INTERNAL_quiet

%% fcn_INTERNAL_lastWarningOf
function [results, warningID, printedText] = fcn_INTERNAL_lastWarningOf(skeletonCall, Noutputs)
% Runs a skeleton call with every warning on (a test runner may have
% switched them off) but nothing printed to the screen, and returns its
% outputs (as a cell array), the identifier of the last warning it gave
% ('' for none) and all it printed (the warnings' text)
warningState = warning;
restoreWarnings = onCleanup(@() warning(warningState));
warning('on','all');
lastwarn('','');
results = cell(1,Noutputs);
printedText = evalc('[results{:}] = skeletonCall();');
[~, warningID] = lastwarn;
end % Ends fcn_INTERNAL_lastWarningOf

%% fcn_INTERNAL_compareSkeletons
function [flagSame, whyDifferent] = fcn_INTERNAL_compareSkeletons(cutsA, skeletonA, cutsB, skeletonB, tolerance)
% True if two skeletons have the same cut distances and, at every depth,
% the same pieces (same vertices and vertex velocities, in any order of
% pieces and from any starting vertex). whyDifferent says what differs.
flagSame = false;
if numel(cutsA)~=numel(cutsB)
    whyDifferent = sprintf('%.0f depths in the library, %.0f here', numel(cutsA), numel(cutsB));
    return
end
if max(abs(cutsA - cutsB)) > tolerance
    whyDifferent = sprintf('cut distances differ by up to %.3g', max(abs(cutsA - cutsB)));
    return
end
for ith_depth = 1:numel(cutsA)
    piecesA = skeletonA(ith_depth).polytope;
    piecesB = skeletonB(ith_depth).polytope;
    if numel(piecesA)~=numel(piecesB)
        whyDifferent = sprintf('depth %.0f: %.0f pieces in the library, %.0f here', ith_depth, numel(piecesA), numel(piecesB));
        return
    end
    flagUsed = false(1,numel(piecesB));
    for ith_piece = 1:numel(piecesA)
        flagFound = false;
        for jth_piece = find(~flagUsed)
            if fcn_INTERNAL_samePiece(piecesA(ith_piece), piecesB(jth_piece), tolerance)
                flagUsed(jth_piece) = true;
                flagFound = true;
                break
            end
        end
        if ~flagFound
            whyDifferent = sprintf('depth %.0f: the library''s piece %.0f (vertices %s) is not found here', ith_depth, ith_piece, mat2str(piecesA(ith_piece).Vertices,5));
            return
        end
    end
end
flagSame = true;
whyDifferent = sprintf('same (%.0f depths)', numel(cutsA));
end % Ends fcn_INTERNAL_compareSkeletons

%% fcn_INTERNAL_samePiece
function flagSame = fcn_INTERNAL_samePiece(pieceA, pieceB, tolerance)
% True if two pieces have the same vertices and velocities, the same
% faces, starting from any vertex
flagSame = false;
Nvertices = size(pieceA.Vertices,1);
if size(pieceB.Vertices,1)~=Nvertices || ~isequal(size(pieceA.Faces),size(pieceB.Faces))
    return
end
for ith_shift = 0:Nvertices-1
    shiftedVertices   = circshift(pieceA.Vertices, ith_shift, 1);
    shiftedVelocities = circshift(pieceA.vector_direction_of_unit_cut, ith_shift, 1);
    velocityTolerance = 1E-9*max(1,max(abs(shiftedVelocities(:))));
    if max(abs(shiftedVertices(:) - pieceB.Vertices(:)))<=tolerance && ...
            max(abs(shiftedVelocities(:) - pieceB.vector_direction_of_unit_cut(:)))<=velocityTolerance
        flagSame = true;
        return
    end
end
end % Ends fcn_INTERNAL_samePiece

%% fcn_INTERNAL_checkWeightedSkeleton
function fcn_INTERNAL_checkWeightedSkeleton(loopVertices, weights, cut_distance, vertexSkeleton, shapeName)
% The checks of TEST case 20006 on one weighted skeleton (see there)

% The input walls: counter-clockwise, each with its inward normal n, its
% offset n.p and its weight w. (A clockwise loop is turned around, and its
% weights with it, as the function does.)
openLoop = loopVertices(1:end-1,:);
weights = weights(:);
signedArea = 0.5*sum(openLoop(:,1).*openLoop([2:end 1],2) - openLoop([2:end 1],1).*openLoop(:,2));
if signedArea<0
    openLoop = [openLoop(1,:); flipud(openLoop(2:end,:))];
    weights = flipud(weights);
end
edgeVectors = openLoop([2:end 1],:) - openLoop;
edgeLengths = sqrt(sum(edgeVectors.^2,2));
keepEdges = edgeLengths>0;
wallDirections = edgeVectors(keepEdges,:)./edgeLengths(keepEdges);
wallNormals = [-wallDirections(:,2) wallDirections(:,1)];
wallOffsets = sum(wallNormals.*openLoop(keepEdges,:),2);
wallWeights = weights(keepEdges);
shapeSize = max(max(openLoop,[],1) - min(openLoop,[],1));
lineTolerance = 1E-9*max(1,shapeSize);

warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
restoreWarnings = onCleanup(@() warning(warningState));

for ith_depth = 1:numel(cut_distance)-1
    depthStart = cut_distance(ith_depth);
    depthLength = cut_distance(ith_depth+1) - depthStart;
    pieces = vertexSkeleton(ith_depth).polytope;
    sampleTimes = depthStart + depthLength*[0 0.25 0.5 0.75];
    previousShape = [];
    for thisTime = sampleTimes
        thisShape = polyshape();
        for ith_piece = 1:numel(pieces)
            onePiece = pieces(ith_piece);
            if size(onePiece.Vertices,1)<3
                continue % a line segment or a point
            end
            movedVertices = onePiece.Vertices + onePiece.vector_direction_of_unit_cut*(thisTime - depthStart);
            % 1) each edge on the moved line of an input wall, same direction
            for ith_face = 1:size(onePiece.Faces,1)
                edgeStart = movedVertices(onePiece.Faces(ith_face,1),:);
                edgeEnd   = movedVertices(onePiece.Faces(ith_face,2),:);
                [distanceToWall, ~] = fcn_INTERNAL_nearestWall(edgeStart, edgeEnd, thisTime, wallNormals, wallOffsets, wallWeights, wallDirections, lineTolerance);
                assert(distanceToWall<=lineTolerance, 'Shape ''%s'', depth %.0f, t = %.6g: an edge is %.3g from every wall''s moved line.', shapeName, ith_depth, thisTime, distanceToWall);
            end
            % 4) a simple polygon (checked after the depth's start: at
            % its start, an edge just made by an event can have length 0)
            if thisTime>depthStart
                assert(issimplified(polyshape(movedVertices,'Simplify',false)), 'Shape ''%s'', depth %.0f: a piece crosses itself.', shapeName, ith_depth);
                thisShape = union(thisShape, polyshape(movedVertices));
            end
        end
        % 3) the shape only shrinks
        if ~isempty(previousShape) && previousShape.NumRegions>0
            areaOutside = area(subtract(thisShape, previousShape));
            assert(areaOutside <= 1E-9*max(1,area(previousShape)), 'Shape ''%s'', depth %.0f: the shape grew by %.3g.', shapeName, ith_depth, areaOutside);
        end
        if thisTime>depthStart
            previousShape = thisShape;
        end
    end

    % 2) the area rate, at the middle of the depth
    if depthLength<=0
        continue
    end
    middleTime = depthStart + depthLength/2;
    halfStep = depthLength/4;
    areaBefore = fcn_INTERNAL_areaOfPieces(pieces, middleTime - halfStep - depthStart);
    areaAfter  = fcn_INTERNAL_areaOfPieces(pieces, middleTime + halfStep - depthStart);
    rateMeasured = (areaAfter - areaBefore)/(2*halfStep);
    rateFormula = 0;
    for ith_piece = 1:numel(pieces)
        onePiece = pieces(ith_piece);
        if size(onePiece.Vertices,1)<3
            continue
        end
        movedVertices = onePiece.Vertices + onePiece.vector_direction_of_unit_cut*(middleTime - depthStart);
        for ith_face = 1:size(onePiece.Faces,1)
            edgeStart = movedVertices(onePiece.Faces(ith_face,1),:);
            edgeEnd   = movedVertices(onePiece.Faces(ith_face,2),:);
            [~, thisWeight] = fcn_INTERNAL_nearestWall(edgeStart, edgeEnd, middleTime, wallNormals, wallOffsets, wallWeights, wallDirections, lineTolerance);
            rateFormula = rateFormula - thisWeight*norm(edgeEnd - edgeStart);
        end
    end
    assert(abs(rateMeasured - rateFormula) <= 1E-8*max(1,abs(rateFormula)), 'Shape ''%s'', depth %.0f: area rate %.10g, but the edges give %.10g.', shapeName, ith_depth, rateMeasured, rateFormula);
end
end % Ends fcn_INTERNAL_checkWeightedSkeleton

%% fcn_INTERNAL_checkHoledSkeleton
function fcn_INTERNAL_checkHoledSkeleton(inputLoops, weights, cut_distance, vertexSkeleton, shapeName)
% Exact checks for a weighted skeleton with holes, face by face, using
% wallIndex: in the middle of every depth, each face of each piece with
% area lies on the moved line of the input wall its wallIndex names (both
% ends, to 1e-9 of the shape's size) and points the same way; and the
% pieces' area (summed over faces, so holes count negative) changes at
% minus the sum of weight times face length. Input walls are numbered
% over all loops in order, the outline first (as the function numbers them).
wallStarts = zeros(0,2);
wallEnds = zeros(0,2);
for ith_loop = 1:numel(inputLoops)
    oneLoop = inputLoops{ith_loop};
    wallStarts = [wallStarts; oneLoop(1:end-1,:)]; %#ok<AGROW>
    wallEnds = [wallEnds; oneLoop(2:end,:)]; %#ok<AGROW>
end
weights = weights(:);
wallDirections = (wallEnds - wallStarts)./vecnorm(wallEnds - wallStarts, 2, 2);
wallNormals = [-wallDirections(:,2) wallDirections(:,1)];
wallOffsets = sum(wallNormals.*wallStarts, 2);
shapeSize = max(max(inputLoops{1},[],1) - min(inputLoops{1},[],1));
lineTolerance = 1E-9*max(1,shapeSize);
for ith_depth = 1:numel(cut_distance)-1
    depthStart = cut_distance(ith_depth);
    depthLength = cut_distance(ith_depth+1) - depthStart;
    if depthLength <= 0
        continue
    end
    middleTime = depthStart + depthLength/2;
    halfStep = depthLength/4;
    rateFormula = 0;
    areaBefore = 0;
    areaAfter = 0;
    for onePiece = vertexSkeleton(ith_depth).polytope
        if size(onePiece.Vertices,1) < 3
            continue % a line segment or a point
        end
        for ith_face = 1:size(onePiece.Faces,1)
            thisWall = onePiece.wallIndex(ith_face);
            faceRows = onePiece.Faces(ith_face,:);
            endsNow = onePiece.Vertices(faceRows,:) + onePiece.vector_direction_of_unit_cut(faceRows,:)*(middleTime - depthStart);
            distanceToLine = max(abs(endsNow*wallNormals(thisWall,:)' - (wallOffsets(thisWall) + weights(thisWall)*middleTime)));
            assert(distanceToLine <= lineTolerance, 'Shape ''%s'', depth %.0f: a face is %.3g from its wall''s moved line.', shapeName, ith_depth, distanceToLine);
            assert((endsNow(2,:) - endsNow(1,:))*wallDirections(thisWall,:)' >= -lineTolerance, 'Shape ''%s'', depth %.0f: a face points against its wall.', shapeName, ith_depth);
            rateFormula = rateFormula - weights(thisWall)*norm(endsNow(2,:) - endsNow(1,:));
            endsBefore = onePiece.Vertices(faceRows,:) + onePiece.vector_direction_of_unit_cut(faceRows,:)*(middleTime - halfStep - depthStart);
            endsAfter  = onePiece.Vertices(faceRows,:) + onePiece.vector_direction_of_unit_cut(faceRows,:)*(middleTime + halfStep - depthStart);
            areaBefore = areaBefore + 0.5*(endsBefore(1,1)*endsBefore(2,2) - endsBefore(2,1)*endsBefore(1,2));
            areaAfter  = areaAfter  + 0.5*(endsAfter(1,1)*endsAfter(2,2) - endsAfter(2,1)*endsAfter(1,2));
        end
    end
    rateMeasured = (areaAfter - areaBefore)/(2*halfStep);
    assert(abs(rateMeasured - rateFormula) <= 1E-8*max(1,abs(rateFormula)), 'Shape ''%s'', depth %.0f: area rate %.10g, but the faces give %.10g.', shapeName, ith_depth, rateMeasured, rateFormula);
end
end % Ends fcn_INTERNAL_checkHoledSkeleton

%% fcn_INTERNAL_outlineArea
function totalArea = fcn_INTERNAL_outlineArea(outlinePoints)
% The area inside an outline's loops (NaN rows between loops): the signed
% areas added up (holes, clockwise, count minus)
totalArea = 0;
loopBreaks = [0; find(isnan(outlinePoints(:,1))); size(outlinePoints,1)+1];
for ith_loop = 1:numel(loopBreaks)-1
    thisLoop = outlinePoints(loopBreaks(ith_loop)+1:loopBreaks(ith_loop+1)-1, :);
    if size(thisLoop,1) >= 4
        totalArea = totalArea + 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
    end
end
end % Ends fcn_INTERNAL_outlineArea

%% fcn_INTERNAL_hasParallelWallsWithDifferentWeights
function flagHas = fcn_INTERNAL_hasParallelWallsWithDifferentWeights(loopVertices, weights)
% True if two edges of the loop point the same way (parallel, not
% opposite) and have different weights
edgeVectors = diff(loopVertices,1,1);
edgeLengths = sqrt(sum(edgeVectors.^2,2));
keepEdges = edgeLengths>0;
edgeDirections = edgeVectors(keepEdges,:)./edgeLengths(keepEdges);
weights = weights(keepEdges);
flagHas = false;
for ith_edge = 1:numel(weights)
    for jth_edge = ith_edge+1:numel(weights)
        crossValue = edgeDirections(ith_edge,1)*edgeDirections(jth_edge,2) - edgeDirections(ith_edge,2)*edgeDirections(jth_edge,1);
        if abs(crossValue)<1E-10 && edgeDirections(ith_edge,:)*edgeDirections(jth_edge,:)'>0 && weights(ith_edge)~=weights(jth_edge)
            flagHas = true;
            return
        end
    end
end
end % Ends fcn_INTERNAL_hasParallelWallsWithDifferentWeights

%% fcn_INTERNAL_nearestWall
function [distanceToWall, wallWeight] = fcn_INTERNAL_nearestWall(edgeStart, edgeEnd, thisTime, wallNormals, wallOffsets, wallWeights, wallDirections, lineTolerance)
% The input wall whose moved line (at thisTime) is nearest to both ends of
% the edge, among walls pointing the same way as the edge; its distance
% and weight
distances = max(abs([wallNormals*edgeStart' wallNormals*edgeEnd'] - (wallOffsets + wallWeights*thisTime)),[],2);
flagSameWay = wallDirections*(edgeEnd - edgeStart)' >= -lineTolerance;
distances(~flagSameWay) = inf;
[distanceToWall, nearest] = min(distances);
wallWeight = wallWeights(nearest);
end % Ends fcn_INTERNAL_nearestWall

%% fcn_INTERNAL_areaOfPieces
function totalArea = fcn_INTERNAL_areaOfPieces(pieces, timeStep)
% The total area of the pieces with area, moved on by timeStep
totalArea = 0;
for ith_piece = 1:numel(pieces)
    onePiece = pieces(ith_piece);
    if size(onePiece.Vertices,1)<3
        continue
    end
    movedVertices = onePiece.Vertices + onePiece.vector_direction_of_unit_cut*timeStep;
    totalArea = totalArea + polyarea(movedVertices(:,1), movedVertices(:,2));
end
end % Ends fcn_INTERNAL_areaOfPieces

%% fcn_INTERNAL_checkWallIndex
function fcn_INTERNAL_checkWallIndex(loopVertices, weights, cut_distance, vertexSkeleton, shapeName)
% The checks of TEST case 20014 on one weighted skeleton: every face lies
% on the moved line of the input edge its wallIndex names, and points the
% same way as that edge (as walked counter-clockwise)

% The input edges, numbered as in the input. A clockwise loop is walked
% the other way round, so each edge then points the other way.
openLoop = loopVertices(1:end-1,:);
Nedges = size(openLoop,1);
edgeVectors = openLoop([2:end 1],:) - openLoop;
signedArea = 0.5*sum(openLoop(:,1).*openLoop([2:end 1],2) - openLoop([2:end 1],1).*openLoop(:,2));
if signedArea<0
    edgeVectors = -edgeVectors;
end
edgeLengths = sqrt(sum(edgeVectors.^2,2));
edgeDirections = edgeVectors./max(edgeLengths,realmin);
edgeNormals = [-edgeDirections(:,2) edgeDirections(:,1)];
edgeOffsets = sum(edgeNormals.*openLoop,2);
weights = weights(:);
shapeSize = max(max(openLoop,[],1) - min(openLoop,[],1));
lineTolerance = 1E-9*max(1,shapeSize);

for ith_depth = 1:numel(cut_distance)
    depthStart = cut_distance(ith_depth);
    if ith_depth<numel(cut_distance)
        depthLength = cut_distance(ith_depth+1) - depthStart;
    else
        depthLength = 0;
    end
    pieces = vertexSkeleton(ith_depth).polytope;
    for ith_piece = 1:numel(pieces)
        onePiece = pieces(ith_piece);
        assert(isequal(size(onePiece.wallIndex), [size(onePiece.Faces,1) 1]), 'Shape ''%s'', depth %.0f: wallIndex has the wrong size.', shapeName, ith_depth);
        assert(all(onePiece.wallIndex>=1 & onePiece.wallIndex<=Nedges & edgeLengths(onePiece.wallIndex)>0), 'Shape ''%s'', depth %.0f: wallIndex names an edge that is not there.', shapeName, ith_depth);
        if size(onePiece.Vertices,1)~=2
            % A piece with area: each face on its edge's line as it is now,
            % at several times in the depth
            for thisTime = depthStart + depthLength*[0 0.25 0.5 0.75]
                movedVertices = onePiece.Vertices + onePiece.vector_direction_of_unit_cut*(thisTime - depthStart);
                for ith_face = 1:size(onePiece.Faces,1)
                    thisEdge = onePiece.wallIndex(ith_face);
                    faceStart = movedVertices(onePiece.Faces(ith_face,1),:);
                    faceEnd   = movedVertices(onePiece.Faces(ith_face,2),:);
                    movedOffset = edgeOffsets(thisEdge) + weights(thisEdge)*thisTime;
                    distanceFromLine = max(abs([faceStart; faceEnd]*edgeNormals(thisEdge,:)' - movedOffset));
                    assert(distanceFromLine<=lineTolerance, 'Shape ''%s'', depth %.0f, t = %.6g: a face is %.3g from the moved line of edge %.0f.', shapeName, ith_depth, thisTime, distanceFromLine, thisEdge);
                    assert((faceEnd - faceStart)*edgeDirections(thisEdge,:)' >= -lineTolerance, 'Shape ''%s'', depth %.0f: a face points the other way from edge %.0f.', shapeName, ith_depth, thisEdge);
                end
            end
        else
            % A line segment: its line stops moving once it is made, so each
            % face lies on its edge's line as it was at some time s between 0
            % and now (the time the segment was made), the same s at both
            % ends, and points the same way
            for ith_face = 1:2
                thisEdge = onePiece.wallIndex(ith_face);
                faceStart = onePiece.Vertices(onePiece.Faces(ith_face,1),:);
                faceEnd   = onePiece.Vertices(onePiece.Faces(ith_face,2),:);
                timesOnLine = ([faceStart; faceEnd]*edgeNormals(thisEdge,:)' - edgeOffsets(thisEdge))/weights(thisEdge);
                timeTolerance = lineTolerance/weights(thisEdge);
                assert(abs(diff(timesOnLine))<=timeTolerance && all(timesOnLine>=-timeTolerance) && all(timesOnLine<=depthStart+timeTolerance), ...
                    'Shape ''%s'', depth %.0f: a line segment''s face is not on any earlier line of edge %.0f.', shapeName, ith_depth, thisEdge);
                assert((faceEnd - faceStart)*edgeDirections(thisEdge,:)' >= -lineTolerance, 'Shape ''%s'', depth %.0f: a face points the other way from edge %.0f.', shapeName, ith_depth, thisEdge);
            end
        end
    end
end
end % Ends fcn_INTERNAL_checkWallIndex
