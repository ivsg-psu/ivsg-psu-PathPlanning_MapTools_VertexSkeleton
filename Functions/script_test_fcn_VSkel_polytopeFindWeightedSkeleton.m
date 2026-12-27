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
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the two DEMO cases no longer print that expected warning either (Q144 C)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - shapes with holes (VertexSkeleton W042, design
%   % Documentation_VertexSkeleton_weightedLimits.md section 6.3): new DEMO
%   % case 10003; TEST case 20011 (which expected an error for holes) now
%   % compares every test shape with holes with the library; new TEST cases
%   % 20019 to 20029
% - BUG cases 90001 (B044) and 90002 (B042)
% - new TEST case 20030: the new field wallWeight gives each face's own
%   % weight, also for a merged wall (VertexSkeleton W071)

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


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

% Typed by hand, this call prints one warning, on purpose:
% the bottom wall (weight 3) and
% the top wall (weight 1) meet head-on, a case no source settles for
% different weights, so the run is marked uncertain (TEST case 20018).

% The call, exactly as you would type it:
%   vertices - the corners of the shape, found above
%   Weights  - the speed of each edge
%   FigNum   - the figure to plot the skeleton in
warningState = warning('off','VSkel:weightedUnequalSqueeze'); % For automatic testing only: do not print the expected warning
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(vertices, Weights=weights, FigNum=figNum);
warning(warningState); % For automatic testing only: warnings as they were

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

% Typed by hand, this call prints one warning, on purpose:
% the corridor's two walls
% (weights 3 and 1) meet head-on, so the run is marked uncertain.

% The call, exactly as you would type it:
%   vertices - the corners of the shape, found above
%   Weights  - the speed of each edge
%   FigNum   - the figure to plot the skeleton in
warningState = warning('off','VSkel:weightedUnequalSqueeze'); % For automatic testing only: do not print the expected warning
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(vertices, Weights=weights, FigNum=figNum);
warning(warningState); % For automatic testing only: warnings as they were

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(length(vertexSkeleton)==length(cut_distance));
assert(abs(cut_distance(2) - 0.25)<1E-10);   % the corridor closes (worked out in TEST case 20005)

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% DEMO case: A room with a dangerous pillar (a hole)
figNum = 10003;
titleString = sprintf('DEMO case: A room with a dangerous pillar (a hole)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: a cell array of loops, each with its first corner repeated at
% the end. The outer loop runs counter-clockwise, the hole CLOCKWISE.
room   = [0 0; 12 0; 12 8; 0 8; 0 0];
pillar = [5 3; 5 5; 7 5; 7 3; 5 3];
vertices = {room, pillar};

% One list of weights per loop, in the same order, with one weight per edge
% of that loop: the pillar's walls move out twice as fast as the room's
% walls move in, so the middle line keeps further away from the pillar
weights = {[1 1 1 1], [2 2 2 2]};

% The call, exactly as you would type it:
%   vertices - the loops of the shape, found above
%   Weights  - the speed of each edge, loop by loop
%   FigNum   - the figure to plot the skeleton in
warningState = warning('off','VSkel:weightedUnequalSqueeze'); % For automatic testing only: do not print the expected warning
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(vertices, Weights=weights, FigNum=figNum);
warning(warningState); % For automatic testing only: warnings as they were

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results. The first event is the
% pillar's bottom wall (y = 3 - 2t) meeting the room's (y = t), at t = 1;
% its top wall (y = 5 + 2t) meets the room's (y = 8 - t) at the same time
assert(length(vertexSkeleton)==length(cut_distance));
assert(abs(cut_distance(2) - 1)<1E-10);
assert(isequal(vertexSkeleton(1).polytope(1).wallIndex, (1:8)'));

% Make sure plot opened up, with the four walls of weight 2 in red
assert(~isempty(findobj(figHandle,'Type','axes')));
assert(numel(findobj(figHandle,'Type','line','Color',[1 0 0],'LineWidth',4))==4);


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

%% TEST case: Shapes with holes, all weights 1, the same skeleton as the library
% (VertexSkeleton W042.) Every test shape with holes or several loops, the
% clean-up cases too (a hole across the outline, holes that overlap...),
% and shapes made here, compared as in TEST case 20001: the same events,
% and at every depth the same pieces, loops, vertices and velocities. An
% area comparison would miss a small shift of level walls, so corners are
% compared, and a control shows the comparison sees a shift of 1e-6: the
% library's skeleton of a shape 1e-6 larger must NOT be the same.
figNum = 20011;
titleString = sprintf('TEST case: Shapes with holes, all weights 1, the same skeleton as the library');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

fprintf(1,'Comparing with the library on every test shape with holes (about 5 s)...\n');
[holedNames, holedShapes] = fcn_INTERNAL_holedShapes(4);
for ith_shape = 1:numel(holedShapes)
    loops = holedShapes{ith_shape};
    if strcmp(holedNames{ith_shape},'four tips')
        % The library itself stops on this shape (2026-12-26, with
        % 'VSkel:noNextEvent'), so here it gets the exact checks of TEST
        % case 20021 instead. By symmetry it must give the same points if
        % turned by 90 degrees about (10,10)
        [weightedCuts, weightedSkeleton, skeletonInfo] = fcn_VSkel_polytopeFindWeightedSkeleton(loops, FigNum=-1);
        fcn_INTERNAL_checkHoledSkeleton(loops, cellfun(@(oneLoop) ones(size(oneLoop,1)-1,1), loops, 'UniformOutput', false), ...
            weightedCuts, weightedSkeleton, skeletonInfo, 'four tips');
        lastPoints = vertcat(weightedSkeleton(end).polytope.Vertices) - 10;
        turnedPoints = [-lastPoints(:,2) lastPoints(:,1)];
        assert(max(max(abs(sortrows(round(lastPoints,7)) - sortrows(round(turnedPoints,7)))))<1E-6);
        continue
    end
    allPoints = vertcat(loops{:});
    tolerance = 1E-9*max(1,max(max(allPoints,[],1) - min(allPoints,[],1)));
    [libraryCuts, librarySkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1));
    [weightedCuts, weightedSkeleton, skeletonInfo] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(loops, FigNum=-1));
    [flagSame, whyDifferent] = fcn_INTERNAL_compareSkeletons(libraryCuts, librarySkeleton, weightedCuts, weightedSkeleton, tolerance);
    assert(flagSame, 'Shape ''%s'': %s', holedNames{ith_shape}, whyDifferent);
    % Holes alone are in the zone known to work
    assert(strcmp(skeletonInfo.Zone,'works'), 'Shape ''%s'': %s', holedNames{ith_shape}, strjoin(skeletonInfo.Reasons,'; '));

    % The control
    largerLoops = cellfun(@(oneLoop) oneLoop*(1+1E-6), loops, 'UniformOutput', false);
    [largerCuts, largerSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindVertexSkeleton(largerLoops, FigNum=-1));
    assert(~fcn_INTERNAL_compareSkeletons(largerCuts, largerSkeleton, weightedCuts, weightedSkeleton, tolerance), ...
        'Shape ''%s'': the comparison does not see a shift of 1e-6.', holedNames{ith_shape});
end
fprintf(1,'   %.0f shapes the same as the library''s, and ''four tips'' checked on its own\n', numel(holedShapes)-1);
assert(numel(holedShapes)>=22);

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

%% TEST case: A square ring, worked by hand
% (Design section 6.3.) A 10 x 10 square with a centred 4 x 4 hole: gaps of
% 3 all round. The hole's walls have weight 3, the outline's 1, so every
% gap closes at t = 3/(1+3) = 0.75, with the outline and the hole both at
% the square from 0.75 to 9.25. Left are its four sides, line segments of
% length 8.5. The corners that landed were the hole's, so each end is
% capped by a hole wall and moves at 3: they meet after 8.5/6, at
% t = 0.75 + 8.5/6 = 13/6, at the middle of each side.
% With the weights the other way round, the gaps close at the same time, on
% the square from 2.25 to 7.75; the ends (hole walls again) move at 1, and
% meet at t = 0.75 + 5.5/2 = 3.5.
% The answer must not depend on the corner the hole's list starts from.
figNum = 20019;
titleString = sprintf('TEST case: A square ring, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

outline  = [0 0; 10 0; 10 10; 0 10; 0 0];
openHole = [3 3; 3 7; 7 7; 7 3];
% Each case: outline weight, hole weight, last time, the square's low side
ringCases = [1 3 13/6 0.75; 3 1 3.5 2.25];
for ith_case = 1:size(ringCases,1)
    lowSide  = ringCases(ith_case,4);
    highSide = 10 - lowSide;
    for ith_start = 0:3
        turnedHole = circshift(openHole,ith_start,1);
        ringLoops = {outline, [turnedHole; turnedHole(1,:)]};
        ringWeights = {ringCases(ith_case,1)*ones(1,4), ringCases(ith_case,2)*ones(1,4)};
        [cut_distance, vertexSkeleton, skeletonInfo] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(ringLoops, Weights=ringWeights));
        assert(max(abs(cut_distance - [0; 0.75; ringCases(ith_case,3)]))<1E-10);
        assert(isscalar(vertexSkeleton(1).polytope));   % the ring is one piece, hole included
        segments = vertexSkeleton(2).polytope;
        assert(numel(segments)==4);
        for ith_segment = 1:4
            assert(isequal(segments(ith_segment).Faces,[1 2; 2 1]));
            assert(max(abs(min(abs(segments(ith_segment).Vertices(:) - [lowSide highSide]),[],2)))<1E-10);
            assert(max(abs(vecnorm(segments(ith_segment).vector_direction_of_unit_cut,2,2) - ringCases(ith_case,2)))<1E-10);
            % One face is on an outline edge (1 to 4), one on a hole edge (5 to 8)
            assert(isequal(sort(segments(ith_segment).wallIndex>4), [false; true]));
        end
        lastPoints = sortrows(round(vertcat(vertexSkeleton(3).polytope.Vertices),9));
        assert(max(max(abs(lastPoints - [lowSide 5; 5 lowSide; 5 highSide; highSide 5])))<1E-8);
        % Walls of weights 1 and 3 met head-on, four times: uncertain
        assert(strcmp(skeletonInfo.Zone,'uncertain'));
        assert(size(skeletonInfo.UnequalSqueezes,1)==4);
        assert(isequal(skeletonInfo.Reasons, "Walls of different weights met head-on"));
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: An off-centre ring, worked by hand
% The hole (weight 3) is from 2 to 6 in x and 2.5 to 6.5 in y, so the gaps
% are 2 (left), 2.5 (bottom), 3.5 (top) and 4 (right). Each closes at gap/4:
%  - t = 0.5, left: the ring is joined to the outline, one piece, no hole;
%    its line at x = 0.5 runs from y = 1 to 8, both ends capped by hole
%    walls (3 each), so it ends at 0.5 + 7/6 = 5/3;
%  - t = 0.625, bottom: at y = 0.625, from the outline's left wall
%    (x = 0.625, weight 1) to the hole's right wall (x = 7.875, weight 3),
%    ending at 0.625 + 7.25/4 = 2.4375;
%  - t = 0.875, top: at y = 9.125, from 0.875 to 8.625, ending at
%    0.875 + 7.75/4 = 2.8125;
%  - t = 1, right: what is left closes at x = 9, from y = 1 to 9, capped by
%    outline walls (1 each), ending at 1 + 8/2 = 5.
figNum = 20020;
titleString = sprintf('TEST case: An off-centre ring, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

ringLoops = {[0 0; 10 0; 10 10; 0 10; 0 0], [2 2.5; 2 6.5; 6 6.5; 6 2.5; 2 2.5]};
[cut_distance, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(ringLoops, Weights={ones(4,1), 3*ones(4,1)}));
assert(max(abs(cut_distance - [0; 0.5; 0.625; 0.875; 1; 5/3; 2.4375; 2.8125; 5]))<1E-10);
assert(max(abs(vertexSkeleton(end).polytope(1).Vertices - [9 5]))<1E-10);
% After the join, the left wall (edge 4) is on two faces, above and below
joinedPieces = vertexSkeleton(2).polytope;
areaPiece = joinedPieces(arrayfun(@(onePiece) size(onePiece.Vertices,1)>2, joinedPieces));
assert(isscalar(areaPiece));
assert(sum(areaPiece.wallIndex==4)==2);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Shapes with holes and mixed weights
% Every shape of TEST case 20011, with weights drawn from 0.5 to 2, and
% with whole-number weights 1 to 3 (which bring parallel walls of
% different weights together), checked at every depth
% (fcn_INTERNAL_checkHoledSkeleton): no pieces overlap, no event changes
% the area, the shape only shrinks, everything ends in points; and, in
% runs without merged walls, every face is on the moved line of the edge
% its wallIndex names, and the area shrinks at the rate the weighted edge
% lengths give.
figNum = 20021;
titleString = sprintf('TEST case: Shapes with holes and mixed weights');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

fprintf(1,'Checking mixed weights on every test shape with holes (about 10 s)...\n');
randomWeights = RandStream('mt19937ar','Seed',42);
[holedNames, holedShapes] = fcn_INTERNAL_holedShapes(3);
Nmerged = 0;
for ith_shape = 1:numel(holedShapes)
    loops = holedShapes{ith_shape};
    for ith_trial = 1:3
        if ith_trial<3
            weights = cellfun(@(oneLoop) 0.5 + 1.5*rand(randomWeights,size(oneLoop,1)-1,1), loops, 'UniformOutput', false);
        else
            weights = cellfun(@(oneLoop) randi(randomWeights,3,size(oneLoop,1)-1,1), loops, 'UniformOutput', false);
        end
        [cut_distance, vertexSkeleton, skeletonInfo] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(loops, Weights=weights, FigNum=-1));
        fcn_INTERNAL_checkHoledSkeleton(loops, weights, cut_distance, vertexSkeleton, skeletonInfo, holedNames{ith_shape});
        Nmerged = Nmerged + ~isempty(skeletonInfo.Merges);
    end
end
fprintf(1,'   %.0f weighted skeletons checked, %.0f of them with merged walls\n', 3*numel(holedShapes), Nmerged);

% The checks themselves must be able to fail: a skeleton checked against
% weights that are 1e-6 off, and one with a piece missing after an event
loops = holedShapes{1};
weights = cellfun(@(oneLoop) 0.5 + 1.5*rand(randomWeights,size(oneLoop,1)-1,1), loops, 'UniformOutput', false);
[cut_distance, vertexSkeleton, skeletonInfo] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(loops, Weights=weights, FigNum=-1));
fcn_INTERNAL_checkHoledSkeleton(loops, weights, cut_distance, vertexSkeleton, skeletonInfo, 'control');
offWeights = weights;
offWeights{1}(1) = offWeights{1}(1)*(1+1E-6);
spoiledSkeleton = vertexSkeleton;
flagHasArea = arrayfun(@(onePiece) size(onePiece.Faces,1)>2, spoiledSkeleton(2).polytope);
spoiledSkeleton(2).polytope(find(flagHasArea,1)) = [];
controls = {offWeights, vertexSkeleton, 'from the moved line'; weights, spoiledSkeleton, 'the area jumps'};
for ith_control = 1:size(controls,1)
    flag_errored = false;
    try
        fcn_INTERNAL_checkHoledSkeleton(loops, controls{ith_control,1}, cut_distance, controls{ith_control,2}, skeletonInfo, 'control');
    catch ME
        flag_errored = true;
        assert(contains(ME.message, controls{ith_control,3}), ME.message);
    end
    assert(flag_errored);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: One wall split round a hole, whole again behind it
% (Lemma 8 of Biedl et al. 2015.) A 20 x 20 square whose bottom wall (edge
% 1) has weight 3, and a small diamond hole of weight 1 just above it,
% corners (9,3), (10,4), (11,3), (10,2). Its bottom corner moves down at
% sqrt(2) and its top corner up at sqrt(2) (their walls are at 45 degrees).
%  - 3t = 2 - sqrt(2)*t, at t = 2/(3+sqrt(2)): the bottom wall reaches the
%    hole: a join. The wall goes on in two parts, left and right of it;
%  - 3t = 4 + sqrt(2)*t, at t = 4/(3-sqrt(2)): it passes the hole's top
%    corner, and its two parts meet again: one straight wall (with a vertex
%    in it, as the library keeps such vertices).
% In between, one input edge is on two faces with a gap between them.
figNum = 20022;
titleString = sprintf('TEST case: One wall split round a hole, whole again behind it');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

diamondLoops = {[0 0; 20 0; 20 20; 0 20; 0 0], [9 3; 10 4; 11 3; 10 2; 9 3]};
diamondWeights = {[3 1 1 1], [1 1 1 1]};
[cut_distance, vertexSkeleton, skeletonInfo] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(diamondLoops, Weights=diamondWeights));
fcn_INTERNAL_checkHoledSkeleton(diamondLoops, diamondWeights, cut_distance, vertexSkeleton, skeletonInfo, 'diamond');
joinTime  = 2/(3+sqrt(2));
wholeTime = 4/(3-sqrt(2));
% (Also t = 1, where the bottom wall passes the diamond's side corners,
% and t = 5 and 6.25, the end: the bottom and top walls meet at y = 15,
% from x = 5 to 15, a line in two parts of 5, each ending after 5/(1+3):
% one end capped by a side wall (1), the other by the vertex in the
% bottom wall (3).)
assert(max(abs(cut_distance - [0; joinTime; 1; wholeTime; 5; 6.25]))<1E-10);
assert(sum(vertexSkeleton(1).polytope(1).wallIndex==1)==1);
for ith_depth = 2:4
    thisPiece = vertexSkeleton(ith_depth).polytope(1);
    assert(isscalar(vertexSkeleton(ith_depth).polytope));
    bottomFaces = thisPiece.Faces(thisPiece.wallIndex==1,:);
    assert(size(bottomFaces,1)==2);
    halfway = (cut_distance(ith_depth+1) - cut_distance(ith_depth))/2;
    movedVertices = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*halfway;
    bottomX = sort(movedVertices(bottomFaces(:),1));
    gapWidth = bottomX(3) - bottomX(2);
    if ith_depth<4
        assert(gapWidth>0.1);
    else
        assert(abs(gapWidth)<1E-10);
        assert(abs(polyarea(movedVertices(:,1),movedVertices(:,2)) - (20-2*(wholeTime+halfway))*(20-4*(wholeTime+halfway)))<1E-8);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A pointed hole joins the wall it reaches, and does not cut the next arm
% (Why the join cannot be skipped, design section 6.) A U whose left arm
% holds a thin hole pointing at the U's inner wall. The hole's sharp tip
% moves at about 14.7 times the cut: grown alone, it would go through the gap
% between the arms and cut into the right arm. All weights 1; compared
% with the library. At a cut of 0.3, the right arm is still whole.
figNum = 20023;
titleString = sprintf('TEST case: A pointed hole joins the wall it reaches, and does not cut the next arm');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

pointedLoops = {[0 0; 9 0; 9 8; 5 8; 5 1; 4 1; 4 8; 0 8; 0 0], [1 5; 1 5.3; 3.2 5.15; 1 5]};
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(pointedLoops);
[libraryCuts, librarySkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(pointedLoops, FigNum=-1);
[flagSame, whyDifferent] = fcn_INTERNAL_compareSkeletons(libraryCuts, librarySkeleton, cut_distance, vertexSkeleton, 1E-8);
assert(flagSame, whyDifferent);
% The tip moves at 1/sin of half its angle; the wall x = 4 comes to meet it
tipSpeed = 1/sin(atan(0.15/2.2));
assert(abs(cut_distance(2) - 0.8/(tipSpeed+1))<1E-10);
shapeAtCut = fcn_INTERNAL_shapeAt(cut_distance, vertexSkeleton, 0.3);
assert(3.2 + tipSpeed*0.3 > 7);   % grown alone, the tip would be well inside the right arm
assert(all(isinterior(shapeAtCut, [5.4 5.15; 6 5.15; 7 5.15])));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A hole that closes on itself shuts in a part of the shape
% A hole shaped like a ring with a slit 1 wide in it, and a small hole
% inside the ring. At t = 0.5 the slit closes: the shape is then two
% pieces, each with one hole: outside the ring, and inside it. (Each hole
% must stay with its own piece.)
figNum = 20024;
titleString = sprintf('TEST case: A hole that closes on itself shuts in a part of the shape');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

slitLoops = fcn_INTERNAL_slitRing;
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(slitLoops);
assert(abs(cut_distance(2) - 0.5)<1E-10);
pieces = vertexSkeleton(2).polytope;
pieces = pieces(arrayfun(@(onePiece) size(onePiece.Vertices,1)>2, pieces));
assert(numel(pieces)==2);
for ith_piece = 1:2
    pieceLoops = fcn_VSkel_polytopeLoopsFromFaces(pieces(ith_piece).Vertices, pieces(ith_piece).Faces, FigNum=-1);
    assert(numel(pieceLoops)==2, 'Piece %.0f has %.0f loops, not 2.', ith_piece, numel(pieceLoops));
end
fcn_INTERNAL_checkHoledSkeleton(slitLoops, cellfun(@(oneLoop) ones(size(oneLoop,1)-1,1), slitLoops, 'UniformOutput', false), ...
    cut_distance, vertexSkeleton, struct('Merges',zeros(0,4)), 'slit ring');

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A hole's wall that comes to lie on the outline's line is merged
% (The gate of design section 4.2, with holes.) As TEST case 20022, with a
% hole that has a level top: from (8,2) to (12,4). The bottom wall (weight
% 3, y = 3t) passes the hole's top wall (weight 1, y = 4 + t) at t = 2,
% where the two are on one line, y = 6, facing the same way, with different
% weights. They are merged by ParallelWeightRule, from left to right: part
% of the bottom wall, the hole's top, the other part of the bottom wall.
%  'average': (3+1)/2 = 2, then (2+3)/2 = 2.5; 'max': 3; 'min': 1.
figNum = 20025;
titleString = sprintf('TEST case: A hole''s wall that comes to lie on the outline''s line is merged');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

gateLoops = {[0 0; 20 0; 20 20; 0 20; 0 0], [8 2; 8 4; 12 4; 12 2; 8 2]};
for ruleAndWeight = {'average', 2.5; 'max', 3; 'min', 1}'
    thisRule = ruleAndWeight{1};
    [results, ~, printedText] = fcn_INTERNAL_lastWarningOf(@() fcn_VSkel_polytopeFindWeightedSkeleton(gateLoops, Weights={[3 1 1 1],[1 1 1 1]}, ParallelWeightRule=thisRule), 3);
    [cut_distance, vertexSkeleton, skeletonInfo] = results{:};
    assert(contains(printedText,'edges 1 and 6') || contains(printedText,'edges 6 and 1'), printedText); % the hole's top is its second edge: 4 + 2
    assert(strcmp(skeletonInfo.Zone,'uncertain'));
    assert(all(abs(skeletonInfo.Merges(:,1) - 2)<1E-10));
    assert(abs(skeletonInfo.Merges(end,4) - ruleAndWeight{2})<1E-10);
    mergeDepth = find(abs(cut_distance - 2)<1E-10);
    assert(isscalar(mergeDepth));
    pieces = vertexSkeleton(mergeDepth).polytope;
    thisPiece = pieces(arrayfun(@(onePiece) size(onePiece.Vertices,1)>2, pieces));
    flagBottom = abs(thisPiece.Vertices(:,2) - 6)<1E-10;
    % Its two corners; with 'max', also a vertex between the merged wall
    % and the last part of the bottom wall, now both of weight 3
    assert(sum(flagBottom)==2 + strcmp(thisRule,'max'));
    assert(max(abs(thisPiece.vector_direction_of_unit_cut(flagBottom,2) - ruleAndWeight{2}))<1E-10);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Weights stay with their edges when the loops are cleaned up
% A hole across the bottom wall (edges 5 to 8, weight 2) becomes a notch:
% the outline then has four parts of input edges 5 to 7, moving at 2, and
% the bottom wall (edge 1) in two parts. And a straight wall of the hole
% given as two edges of different weights is merged by the rule, with the
% edges counted over all loops.
figNum = 20026;
titleString = sprintf('TEST case: Weights stay with their edges when the loops are cleaned up');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

cutawayLoops = {[0 0; 10 0; 10 6; 0 6; 0 0], [4 -1; 4 2; 6 2; 6 -1; 4 -1]};
[results, ~, printedText] = fcn_INTERNAL_lastWarningOf(@() fcn_VSkel_polytopeFindWeightedSkeleton(cutawayLoops, Weights={[1 1 1 1],[2 2 2 2]}), 3);
vertexSkeleton = results{2};
assert(contains(printedText,'Not every hole lies wholly inside'));
firstPiece = vertexSkeleton(1).polytope(1);
faceMiddles = (firstPiece.Vertices(firstPiece.Faces(:,1),:) + firstPiece.Vertices(firstPiece.Faces(:,2),:))/2;
expectedFaces = [2 0 1; 4 1 5; 5 2 6; 6 1 7; 8 0 1; 10 3 2; 5 6 3; 0 3 4]; % [middle x, middle y, input edge]
assert(max(max(abs(sortrows([faceMiddles firstPiece.wallIndex]) - sortrows(expectedFaces))))<1E-10);
% The notch's top (edge 6, weight 2) moves up at 2
topVertices = firstPiece.Faces(firstPiece.wallIndex==6,:);
assert(max(abs(firstPiece.vector_direction_of_unit_cut(topVertices,2) - 2))<1E-10);

twoPartLoops = {[0 0; 20 0; 20 20; 0 20; 0 0], [8 8; 8 12; 10 12; 12 12; 12 8; 8 8]};
[~, vertexSkeleton, skeletonInfo] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(twoPartLoops, Weights={[1 1 1 1],[1 1 3 1 1]}));
assert(max(abs(skeletonInfo.Merges(1,:) - [0 6 7 2]))<1E-12);
assert(isequal(vertexSkeleton(1).polytope(1).wallIndex, [1;2;3;4;5;6;8;9]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Wrong weight lists for a shape with holes are refused
figNum = 20027;
titleString = sprintf('TEST case: Wrong weight lists for a shape with holes are refused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

ringLoops = fcn_VSkel_loadTestShape('ring');
% Each case: the weights, and the text the error message must contain
badLists = {
    ones(1,8),                    'must be a cell array with 2 lists';   % one list for two loops
    {ones(1,4)},                  'must be a cell array with 2 lists';   % a list missing
    {ones(1,4), ones(1,4), 1},    'must be a cell array with 2 lists';   % a list too many
    {ones(1,4), ones(1,3)},       'Weights{2} must be 4 positive numbers';
    {[1 1 0 1], ones(1,4)},       'Weights{1} must be 4 positive numbers';
    {ones(1,4), [1 -2 1 1]},      'Weights{2} must be 4 positive numbers';
    {ones(1,4), [1 NaN 1 1]},     'Weights{2} must be 4 positive numbers';
    {ones(1,4), 'four'},          'Weights{2} must be 4 positive numbers'};
for ith_case = 1:size(badLists,1)
    flag_errored = false;
    try
        fcn_VSkel_polytopeFindWeightedSkeleton(ringLoops, Weights=badLists{ith_case,1});
    catch ME
        flag_errored = true;
        assert(strcmp(ME.identifier,'VSkel:weightedBadWeights'));
        assert(contains(ME.message, badLists{ith_case,2}), 'Case %.0f: the message was: %s', ith_case, ME.message);
    end
    assert(flag_errored, 'Case %.0f gave no error.', ith_case);
end
% The library's rule: a hole must run clockwise
flag_errored = false;
try
    fcn_VSkel_polytopeFindWeightedSkeleton({ringLoops{1}, flipud(ringLoops{2})});
catch ME
    flag_errored = true;
    assert(strcmp(ME.identifier,'VSkel:holeWrongDirection'));
end
assert(flag_errored);
% One loop in a cell array takes its weights as a plain list or in a cell
rectangleLoop = {[0 0; 10 0; 10 5; 0 5; 0 0]};
cutsFromList = fcn_VSkel_polytopeFindWeightedSkeleton(rectangleLoop, Weights=[1 2 1 1]);
cutsFromCell = fcn_VSkel_polytopeFindWeightedSkeleton(rectangleLoop, Weights={[1 2 1 1]});
assert(isequal(cutsFromList, cutsFromCell));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Several separate shapes with holes in one call
% Two of the squares of TEST case 20019 side by side, each with its hole;
% the second pair has all weights 1 (its gaps of 3 close at t = 1.5, the
% sides, 7 long, end at 1.5 + 7/2 = 5). Neither changes the other.
figNum = 20028;
titleString = sprintf('TEST case: Several separate shapes with holes in one call');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

outline = [0 0; 10 0; 10 10; 0 10; 0 0];
oneHole = [3 3; 3 7; 7 7; 7 3; 3 3];
twoRings = {outline, outline + [20 0], oneHole + [20 0], oneHole};
[cut_distance, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(twoRings, Weights={ones(1,4), ones(1,4), ones(1,4), 3*ones(1,4)}));
assert(max(abs(cut_distance - [0; 0.75; 1.5; 13/6; 5]))<1E-10);
assert(numel(vertexSkeleton(1).polytope)==2);
assert(isequal(vertexSkeleton(1).polytope(1).wallIndex, [1:4 13:16]')); % loops counted as given: the first ring is loops 1 and 4
assert(isequal(vertexSkeleton(1).polytope(2).wallIndex, (5:12)'));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Far from the origin
% A shape's corners are rounded when it is far from the origin, so walls
% meant to be parallel, and events meant to be at one time, no longer are.
%  - Moved by 1e3 (about 1e2 times the size), every answer is right.
%  - Moved by 1e6 (about 1e5 to 1e6 times the size), an answer can be
%    wrong. With several loops the function warns
%    ('VSkel:weightedFarFromOrigin'); a run whose area is spoiled stops
%    with 'VSkel:weightedAreaChanged'. Nothing more can be asked of it:
%    the digits are lost in the input.
%  - Two walls that meet head-on along only PART of a loop: a split event
%    at the same time usually cuts that part off, so the function meets
%    this case only when rounding sets the two apart. The comb, turned by
%    37 degrees and moved by 1e6, used to stop there with an error ('in
%    one part while it still has area elsewhere'). Now that part is closed
%    up into a line, and the run goes on to the right last time. (On a
%    computer that rounds differently, the area check may stop it instead.)
figNum = 20029;
titleString = sprintf('TEST case: Far from the origin');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

turnMatrix = [cosd(37) sind(37); -sind(37) cosd(37)];
for thisName = {'comb','two rooms','ring','off-center hole'}
    loops = fcn_VSkel_loadTestShape(thisName{1});
    nearCuts = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(loops));
    for shiftSize = [1E3 1E6]
        farLoops = cellfun(@(oneLoop) oneLoop*turnMatrix + [3 7]*shiftSize, loops, 'UniformOutput', false);
        try
            [results, warningID] = fcn_INTERNAL_lastWarningOf(@() fcn_VSkel_polytopeFindWeightedSkeleton(farLoops), 1);
            if abs(results{1}(end) - nearCuts(end))<1E-6
                outcome = 'right';
            else
                outcome = 'wrong';
            end
        catch ME
            assert(strcmp(ME.identifier,'VSkel:weightedAreaChanged'), ME.message);
            warningID = '';
            outcome = 'stopped';
        end
        fprintf(1,'   %-20s moved by %.0e: %s\n', thisName{1}, shiftSize, outcome);
        if shiftSize==1E3
            assert(strcmp(outcome,'right'));
            assert(isempty(warningID));
        elseif ~isscalar(loops) && ~strcmp(outcome,'stopped')
            assert(strcmp(warningID,'VSkel:weightedFarFromOrigin'));
        elseif strcmp(thisName{1},'comb')
            assert(~strcmp(outcome,'wrong'));
        end
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% TEST case: wallWeight gives each face the weight it moves at, merged walls too
% (VertexSkeleton W071.) The field wallIndex gives a merged wall its first
% input edge, so Weights(wallIndex) is not its weight; wallWeight is
figNum = 20030;
titleString = sprintf('TEST case: wallWeight gives each face the weight it moves at, merged walls too');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% By hand, the step of TEST case 20013: its walls 2 and 4, of weights 3 and
% 1, are merged at t = 0.5 into a wall of weight 2 (the average), 3 ('max')
% or 1 ('min'), at x = 8.5. Before that, every face has its own weight
stepVertices = [0 0; 10 0; 10 4; 9 4; 9 8; 0 8; 0 0];
stepWeights = [1; 3; 1; 1; 1; 1];
for ruleAndWeight = {'average', 2; 'max', 3; 'min', 1}'
    [cut_distance, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(stepVertices, Weights=stepWeights, ParallelWeightRule=ruleAndWeight{1}));
    assert(isequal(vertexSkeleton(1).polytope(1).wallWeight, stepWeights));
    thisPiece = vertexSkeleton(abs(cut_distance - 0.5)<1E-10).polytope(1);
    rightFace = all(reshape(abs(thisPiece.Vertices(thisPiece.Faces,1) - 8.5)<1E-10, [], 2),2);
    assert(isequal(thisPiece.wallIndex(rightFace), 2));   % as before: the first of the two edges
    assert(abs(thisPiece.wallWeight(rightFace) - ruleAndWeight{2})<1E-12);
    assert(all(thisPiece.wallWeight(~rightFace)==1));
end
% Two edges on one line in the input, weights 3 and 1: merged from the start
[~, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 4 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 1 1 1 1]));
assert(isequal(vertexSkeleton(1).polytope(1).wallWeight, [2; 1; 1; 1]));
% A line segment gives the weights of its two walls; a point has none
[~, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 1 1 1]));
assert(isequal(sortrows([vertexSkeleton(2).polytope(1).wallIndex vertexSkeleton(2).polytope(1).wallWeight]), [1 3; 3 1]));
assert(isequal(size(vertexSkeleton(3).polytope(1).wallWeight), [0 1]));

% Every test shape, holes too, with whole-number weights 1 to 3 (fixed seed;
% two of these runs merge walls): at every depth, both ends of each face of a piece with
% area move along the face's inward normal at its wallWeight. This is worked
% out from the corners alone, so it does not depend on wallIndex or Merges
fprintf(1,'Checking wallWeight on every test shape (about 10 s)...\n');
[shapeNames, shapeInfo] = fcn_VSkel_loadTestShape('list');
shapesLeftOut = {'single point','single line','vertex on a wall','three in a line'};
randomWeights = RandStream('mt19937ar','Seed',71);
Nchecked = 0;
Nmerged = 0;
NmergedFaces = 0;
for ith_shape = 1:numel(shapeNames)
    if shapeInfo(ith_shape).IsCleanupCase || any(strcmp(shapeNames{ith_shape},shapesLeftOut))
        continue
    end
    loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
    weights = cellfun(@(oneLoop) randi(randomWeights, 3, size(oneLoop,1)-1, 1), loops, 'UniformOutput', false);
    [~, vertexSkeleton, skeletonInfo] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(loops, Weights=weights, FigNum=-1));
    Nchecked = Nchecked + 1;
    Nmerged = Nmerged + ~isempty(skeletonInfo.Merges);
    allWeights = vertcat(weights{:});
    for ith_depth = 1:numel(vertexSkeleton)
        for onePiece = reshape(vertexSkeleton(ith_depth).polytope,1,[])
            assert(isequal(size(onePiece.wallWeight), size(onePiece.wallIndex)));
            if size(onePiece.Vertices,1)<3
                continue
            end
            faceVectors = onePiece.Vertices(onePiece.Faces(:,2),:) - onePiece.Vertices(onePiece.Faces(:,1),:);
            faceLengths = sqrt(sum(faceVectors.^2,2));
            flagLong = faceLengths > 1E-5*max(faceLengths); % the direction of a very short face is not accurate
            inwardNormals = [-faceVectors(:,2) faceVectors(:,1)]./faceLengths;
            startSpeeds = sum(inwardNormals.*onePiece.vector_direction_of_unit_cut(onePiece.Faces(:,1),:),2);
            endSpeeds = sum(inwardNormals.*onePiece.vector_direction_of_unit_cut(onePiece.Faces(:,2),:),2);
            largestError = max(abs([startSpeeds(flagLong) endSpeeds(flagLong)] - onePiece.wallWeight(flagLong)),[],'all');
            assert(largestError < 1E-6, 'Shape ''%s'', depth %.0f: a face moves at a speed %.3g away from its wallWeight', shapeNames{ith_shape}, ith_depth, largestError);
            NmergedFaces = NmergedFaces + sum(abs(onePiece.wallWeight - allWeights(onePiece.wallIndex))>1E-9);
        end
    end
end
fprintf(1,'   wallWeight checked on %.0f weighted skeletons, %.0f of them with merged walls (%.0f faces)\n', Nchecked, Nmerged, NmergedFaces);
assert(Nchecked>=45 && Nmerged>=2 && NmergedFaces>=100);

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

%% BUG case 90001: rooms with several pillars that meet at one point (VertexSkeleton B044)
figNum = 90001;
titleString = sprintf('BUG case 90001: rooms with several pillars that meet at one point (VertexSkeleton B044)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Three pillars whose grown corners all meet at (15,14), at t = 3. One was cut
% off again from the other two, grew on alone, and the function stopped with
% VSkel:weightedNoEvent. With all weights 1 it must be the library's skeleton
pillarAt = @(x, y, width, height) flipud([x y; x+width y; x+width y+height; x y+height; x y]);
loops = {[3.5 3.5; 27.5 3.5; 27.5 25.5; 3.5 25.5; 3.5 3.5], pillarAt(10,10,2,1), pillarAt(18,10,3,1), pillarAt(18,17,3,1)};
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(loops, FigNum=-1);
[cutsLibrary, skeletonLibrary] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
fcn_INTERNAL_checkAreasAgree(cut_distance, vertexSkeleton, cutsLibrary, skeletonLibrary);

% Random rooms with 2 to 9 pillars, some turned: weights 1 against the
% library, and mixed weights run to the end
rng(90001);
for ith_room = 1:40
    spacing = 7 + randi(5);
    loops = cell(1,0);
    for ith_column = 1:randi([2 3])
        for ith_row = 1:randi([1 3])
            loops{end+1} = pillarAt(spacing*ith_column, spacing*ith_row, 1+randi(2), 1+randi(2)); %#ok<SAGROW>
        end
    end
    pillarCorners = vertcat(loops{:});
    lowCorner = min(pillarCorners,[],1) - randi([2 10]);
    highCorner = max(pillarCorners,[],1) + randi([2 10]);
    loops = [{[lowCorner; highCorner(1) lowCorner(2); highCorner; lowCorner(1) highCorner(2); lowCorner]} loops]; %#ok<AGROW>
    if mod(ith_room,2)==0
        turnAngle = rand;
        loops = cellfun(@(thisLoop) thisLoop*[cos(turnAngle) sin(turnAngle); -sin(turnAngle) cos(turnAngle)], loops, 'UniformOutput', false);
    end
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindWeightedSkeleton(loops, FigNum=-1);
    [cutsLibrary, skeletonLibrary] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
    fcn_INTERNAL_checkAreasAgree(cut_distance, vertexSkeleton, cutsLibrary, skeletonLibrary);
    mixedWeights = cellfun(@(thisLoop) 0.5 + 1.5*rand(1,size(thisLoop,1)-1), loops, 'UniformOutput', false);
    [cut_distance, vertexSkeleton] = fcn_INTERNAL_quiet(@() fcn_VSkel_polytopeFindWeightedSkeleton(loops, Weights=mixedWeights, FigNum=-1));
    assert(numel(cut_distance)==numel(vertexSkeleton) && numel(cut_distance)>2);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG case 90002: one loop very far from the origin gives a warning (VertexSkeleton B042)
figNum = 90002;
titleString = sprintf('BUG case 90002: one loop very far from the origin gives a warning (VertexSkeleton B042)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A 4 x 2 rectangle at the origin gives no such warning; 200000 away it does
rectangle = [0 0; 4 0; 4 2; 0 2; 0 0];
[~, warningID] = fcn_INTERNAL_lastWarningOf(@() fcn_VSkel_polytopeFindWeightedSkeleton(rectangle), 1);
assert(~strcmp(warningID, 'VSkel:weightedFarFromOrigin'));
[~, warningID] = fcn_INTERNAL_lastWarningOf(@() fcn_VSkel_polytopeFindWeightedSkeleton(rectangle + 200000), 1);
assert(strcmp(warningID, 'VSkel:weightedFarFromOrigin'));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Fail conditions
if 1==0

    %% Fails because the number of weights is not the number of edges
    fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 1 1]);

    %% Fails because a weight is not positive
    fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 1 0 1]);

    %% Fails because ParallelWeightRule is not 'average', 'max' or 'min'
    fcn_VSkel_polytopeFindWeightedSkeleton([0 0; 4 0; 10 0; 10 5; 0 5; 0 0], Weights=[3 1 1 1 1], ParallelWeightRule='mean');

    %% Fails because a shape with a hole needs one list of weights per loop
    fcn_VSkel_polytopeFindWeightedSkeleton({[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]}, Weights=[1 1 1 1 2 2 2 2]);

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

%% fcn_INTERNAL_checkAreasAgree
function fcn_INTERNAL_checkAreasAgree(cutsA, skeletonA, cutsB, skeletonB)
% Two skeletons of one shape: the same last cut, and the same area left at
% cuts all through
assert(abs(cutsA(end) - cutsB(end))<1E-9*max(1,cutsB(end)));
for thisCut = cutsB(end)*[0.05 0.2 0.35 0.5 0.65 0.8 0.95]
    areas = zeros(1,2);
    for ith_skeleton = 1:2
        if 1==ith_skeleton
            cuts = cutsA;
            skeleton = skeletonA;
        else
            cuts = cutsB;
            skeleton = skeletonB;
        end
        thisDepth = find(cuts<=thisCut,1,'last');
        for thisPiece = reshape(skeleton(thisDepth).polytope,1,[])
            if isempty(thisPiece.Faces)
                continue
            end
            moved = thisPiece.Vertices + thisPiece.vector_direction_of_unit_cut*(thisCut - cuts(thisDepth));
            starts = moved(thisPiece.Faces(:,1),:);
            ends = moved(thisPiece.Faces(:,2),:);
            areas(ith_skeleton) = areas(ith_skeleton) + 0.5*sum(starts(:,1).*ends(:,2) - ends(:,1).*starts(:,2));
        end
    end
    assert(abs(diff(areas))<1E-6);
end
end % Ends fcn_INTERNAL_checkAreasAgree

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
warning('off','VSkel:holeNotInside');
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
% True if two pieces have the same loops (an outer loop and any holes, in
% any order), each with the same vertices and velocities, starting from any
% vertex
flagSame = false;
if ~isequal(size(pieceA.Vertices),size(pieceB.Vertices)) || ~isequal(size(pieceA.Faces),size(pieceB.Faces))
    return
end
rowsOfLoopsA = fcn_INTERNAL_rowsOfLoops(pieceA);
rowsOfLoopsB = fcn_INTERNAL_rowsOfLoops(pieceB);
if numel(rowsOfLoopsA)~=numel(rowsOfLoopsB)
    return
end
flagUsed = false(1,numel(rowsOfLoopsB));
for ith_loop = 1:numel(rowsOfLoopsA)
    flagFound = false;
    for jth_loop = find(~flagUsed)
        if fcn_INTERNAL_sameLoop(pieceA, rowsOfLoopsA{ith_loop}, pieceB, rowsOfLoopsB{jth_loop}, tolerance)
            flagUsed(jth_loop) = true;
            flagFound = true;
            break
        end
    end
    if ~flagFound
        return
    end
end
flagSame = true;
end % Ends fcn_INTERNAL_samePiece

%% fcn_INTERNAL_rowsOfLoops
function rowsOfLoops = fcn_INTERNAL_rowsOfLoops(onePiece)
% The vertices (rows) of each loop of a piece, in order, found by walking
% along its faces. A point is one loop of one row.
Nvertices = size(onePiece.Vertices,1);
nextRow = (1:Nvertices)';
nextRow(onePiece.Faces(:,1)) = onePiece.Faces(:,2);
flagLeft = true(Nvertices,1);
rowsOfLoops = cell(1,0);
while any(flagLeft)
    thisRow = find(flagLeft,1);
    theseRows = zeros(1,0);
    while flagLeft(thisRow)
        theseRows(end+1) = thisRow; %#ok<AGROW>
        flagLeft(thisRow) = false;
        thisRow = nextRow(thisRow);
    end
    rowsOfLoops{end+1} = theseRows; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_rowsOfLoops

%% fcn_INTERNAL_sameLoop
function flagSame = fcn_INTERNAL_sameLoop(pieceA, rowsA, pieceB, rowsB, tolerance)
% True if two loops have the same vertices and velocities, starting from
% any vertex
flagSame = false;
if numel(rowsA)~=numel(rowsB)
    return
end
verticesB   = pieceB.Vertices(rowsB,:);
velocitiesB = pieceB.vector_direction_of_unit_cut(rowsB,:);
for ith_shift = 0:numel(rowsA)-1
    shiftedRows = circshift(rowsA, ith_shift);
    shiftedVertices   = pieceA.Vertices(shiftedRows,:);
    shiftedVelocities = pieceA.vector_direction_of_unit_cut(shiftedRows,:);
    velocityTolerance = 1E-9*max(1,max(abs(shiftedVelocities(:))));
    if max(abs(shiftedVertices(:) - verticesB(:)))<=tolerance && ...
            max(abs(shiftedVelocities(:) - velocitiesB(:)))<=velocityTolerance
        flagSame = true;
        return
    end
end
end % Ends fcn_INTERNAL_sameLoop

%% fcn_INTERNAL_slitRing
function loops = fcn_INTERNAL_slitRing
% A 20 x 20 square; a hole shaped like a thick square ring with a slit 1
% wide at the top, which opens into a pocket 8 x 8; and a small 2 x 2 hole
% inside the pocket
loops = {[0 0; 20 0; 20 20; 0 20; 0 0], ...
    [4 4; 4 16; 9.5 16; 9.5 14; 6 14; 6 6; 14 6; 14 14; 10.5 14; 10.5 16; 16 16; 16 4; 4 4], ...
    [9 9; 9 11; 11 11; 11 9; 9 9]};
end % Ends fcn_INTERNAL_slitRing

%% fcn_INTERNAL_holedShapes
function [shapeNames, shapes] = fcn_INTERNAL_holedShapes(Nseeds)
% The shapes with several loops that TEST cases 20011 and 20021 use: every
% test shape with holes (the clean-up cases too), 'random with holes' from
% Nseeds seeds, and some made here
[allNames, shapeInfo] = fcn_VSkel_loadTestShape('list');
shapeNames = cell(1,0);
shapes = cell(1,0);
for ith_shape = find([shapeInfo.HasHoles])
    if strcmp(allNames{ith_shape},'random with holes')
        for ith_seed = 1:Nseeds
            shapeNames{end+1} = sprintf('random with holes, seed %.0f',ith_seed); %#ok<AGROW>
            shapes{end+1} = fcn_VSkel_loadTestShape(allNames{ith_shape}, Seed=ith_seed); %#ok<AGROW>
        end
    else
        shapeNames{end+1} = allNames{ith_shape}; %#ok<AGROW>
        shapes{end+1} = fcn_VSkel_loadTestShape(allNames{ith_shape}); %#ok<AGROW>
    end
end
square = [0 0; 10 0; 10 10; 0 10; 0 0];
madeHere = {
    'square ring',             {square, [3 3; 3 7; 7 7; 7 3; 3 3]};
    'off-centre square ring',  {square, [2 2.5; 2 6.5; 6 6.5; 6 2.5; 2 2.5]};
    'slanted, triangle hole',  {[0 0; 10 0; 11 7; 4 10; -1 6; 0 0], [3 3; 4 5; 5 3.3; 3 3]};
    'slit ring',               fcn_INTERNAL_slitRing;
    % Four diamonds whose tips meet at the middle, at one time
    'four tips',               {[0 0; 20 0; 20 20; 0 20; 0 0], ...
        [10 11; 9 14; 10 17; 11 14; 10 11], [9 10; 6 9; 3 10; 6 11; 9 10], ...
        [10 9; 11 6; 10 3; 9 6; 10 9], [11 10; 14 11; 17 10; 14 9; 11 10]};
    'two separate squares',    fcn_VSkel_loadTestShape('two equal rooms')};
shapeNames = [shapeNames madeHere(:,1)'];
shapes = [shapes madeHere(:,2)'];
end % Ends fcn_INTERNAL_holedShapes

%% fcn_INTERNAL_shapeAt
function thisShape = fcn_INTERNAL_shapeAt(cut_distance, vertexSkeleton, thisTime)
% The shape at a time, as a polyshape: its pieces with area, less their
% holes
thisDepth = find(cut_distance<=thisTime,1,'last');
thisShape = polyshape();
for onePiece = vertexSkeleton(thisDepth).polytope(:)'
    thisShape = union(thisShape, fcn_INTERNAL_pieceShape(onePiece, thisTime - cut_distance(thisDepth)));
end
end % Ends fcn_INTERNAL_shapeAt

%% fcn_INTERNAL_pieceShape
function pieceShape = fcn_INTERNAL_pieceShape(onePiece, timeStep)
% One piece as a polyshape, moved on by timeStep: its outer loop less its
% holes (empty for a line segment or a point)
pieceShape = polyshape();
holesHere  = polyshape();
if size(onePiece.Faces,1)<3
    return
end
movedVertices = onePiece.Vertices + onePiece.vector_direction_of_unit_cut*timeStep;
pieceLoops = fcn_VSkel_polytopeLoopsFromFaces(movedVertices, onePiece.Faces, FigNum=-1);
Nouter = 0;
for ith_loop = 1:numel(pieceLoops)
    openLoop = pieceLoops{ith_loop}(1:end-1,:);
    signedArea = 0.5*sum(openLoop(:,1).*openLoop([2:end 1],2) - openLoop([2:end 1],1).*openLoop(:,2));
    if signedArea>0
        pieceShape = union(pieceShape, polyshape(openLoop));
        Nouter = Nouter + 1;
    else
        holesHere = union(holesHere, polyshape(openLoop));
    end
end
assert(Nouter==1, 'A piece has %.0f outer loops, not 1.', Nouter);
pieceShape = subtract(pieceShape, holesHere);
end % Ends fcn_INTERNAL_pieceShape

%% fcn_INTERNAL_signedAreaOfPieces
function totalArea = fcn_INTERNAL_signedAreaOfPieces(pieces, timeStep)
% The area of the pieces moved on by timeStep, summed edge by edge (holes
% count as negative). It equals the area polyshape finds only if no parts
% overlap
totalArea = 0;
for onePiece = pieces(:)'
    if size(onePiece.Faces,1)<3
        continue
    end
    movedVertices = onePiece.Vertices + onePiece.vector_direction_of_unit_cut*timeStep;
    edgeStarts = movedVertices(onePiece.Faces(:,1),:);
    edgeEnds   = movedVertices(onePiece.Faces(:,2),:);
    totalArea = totalArea + 0.5*sum(edgeStarts(:,1).*edgeEnds(:,2) - edgeEnds(:,1).*edgeStarts(:,2));
end
end % Ends fcn_INTERNAL_signedAreaOfPieces

%% fcn_INTERNAL_checkHoledSkeleton
function fcn_INTERNAL_checkHoledSkeleton(loops, weights, cut_distance, vertexSkeleton, skeletonInfo, shapeName)
% The checks of TEST case 20021 on one weighted skeleton (see there)
warningState = warning('off','MATLAB:polyshape:repairedBySimplify');
restoreWarnings = onCleanup(@() warning(warningState));

% The input edges, counted over all loops: direction, inward normal,
% offset, weight
edgeStarts = zeros(0,2);
edgeVectors = zeros(0,2);
for ith_loop = 1:numel(loops)
    edgeStarts  = [edgeStarts; loops{ith_loop}(1:end-1,:)]; %#ok<AGROW>
    edgeVectors = [edgeVectors; diff(loops{ith_loop},1,1)]; %#ok<AGROW>
end
weightColumns = cellfun(@(oneList) oneList(:), weights(:), 'UniformOutput', false);
edgeWeights    = vertcat(weightColumns{:});
edgeDirections = edgeVectors./vecnorm(edgeVectors,2,2);
edgeNormals    = [-edgeDirections(:,2) edgeDirections(:,1)];
edgeOffsets    = sum(edgeNormals.*edgeStarts,2);
shapeSize = max(max(edgeStarts,[],1) - min(edgeStarts,[],1));
startArea = fcn_INTERNAL_signedAreaOfPieces(vertexSkeleton(1).polytope, 0);
areaTolerance = 1E-8*startArea;

assert(all(diff(cut_distance)>0), 'Shape ''%s'': the times do not increase.', shapeName);
previousShape = [];
for ith_depth = 1:numel(cut_distance)-1
    depthLength = cut_distance(ith_depth+1) - cut_distance(ith_depth);
    pieces = vertexSkeleton(ith_depth).polytope;
    middleTime = cut_distance(ith_depth) + depthLength/2;

    % No event changes the area
    areaJump = fcn_INTERNAL_signedAreaOfPieces(vertexSkeleton(ith_depth+1).polytope, 0) - fcn_INTERNAL_signedAreaOfPieces(pieces, depthLength);
    assert(abs(areaJump)<=areaTolerance, 'Shape ''%s'': the area jumps by %.3g at t = %.6g.', shapeName, areaJump, cut_distance(ith_depth+1));

    % No parts overlap, and the shape only shrinks
    thisShape = fcn_INTERNAL_shapeAt(cut_distance, vertexSkeleton, middleTime);
    areaBySum = fcn_INTERNAL_signedAreaOfPieces(pieces, depthLength/2);
    assert(abs(area(thisShape) - areaBySum)<=areaTolerance, 'Shape ''%s'': parts overlap by %.3g at t = %.6g.', shapeName, abs(area(thisShape) - areaBySum), middleTime);
    if ~isempty(previousShape)
        assert(area(subtract(thisShape, previousShape))<=areaTolerance, 'Shape ''%s'': the shape grew at t = %.6g.', shapeName, middleTime);
    end
    previousShape = thisShape;

    if ~isempty(skeletonInfo.Merges)
        continue % a merged wall is on no input edge's moved line
    end
    rateFormula = 0;
    for onePiece = pieces(:)'
        if size(onePiece.Faces,1)<3
            continue
        end
        % Each face on the moved line of its input edge, pointing its way
        movedVertices = onePiece.Vertices + onePiece.vector_direction_of_unit_cut*depthLength/2;
        faceStarts = movedVertices(onePiece.Faces(:,1),:);
        faceEnds   = movedVertices(onePiece.Faces(:,2),:);
        edgesHere  = onePiece.wallIndex;
        offsetsNow = edgeOffsets(edgesHere) + edgeWeights(edgesHere)*middleTime;
        distances  = abs([sum(edgeNormals(edgesHere,:).*faceStarts,2) sum(edgeNormals(edgesHere,:).*faceEnds,2)] - offsetsNow);
        assert(max(distances(:))<=1E-8*shapeSize, 'Shape ''%s'': a face is %.3g from the moved line of its edge at t = %.6g.', shapeName, max(distances(:)), middleTime);
        faceLengths = sum((faceEnds - faceStarts).*edgeDirections(edgesHere,:),2);
        assert(all(faceLengths>=-1E-8*shapeSize), 'Shape ''%s'': a face points the wrong way at t = %.6g.', shapeName, middleTime);
        rateFormula = rateFormula - sum(edgeWeights(edgesHere).*faceLengths);
    end
    % The area's rate: a centred difference is exact, up to rounding
    rateMeasured = (fcn_INTERNAL_signedAreaOfPieces(pieces, 0.75*depthLength) - fcn_INTERNAL_signedAreaOfPieces(pieces, 0.25*depthLength))/(depthLength/2);
    assert(abs(rateMeasured - rateFormula)<=1E-6*max(1,abs(rateFormula)) + 1E-10*startArea/depthLength, ...
        'Shape ''%s'': the area rate is %.8g, but the faces give %.8g, at t = %.6g.', shapeName, rateMeasured, rateFormula, middleTime);
end
assert(all(arrayfun(@(onePiece) isempty(onePiece.Faces), vertexSkeleton(end).polytope)), 'Shape ''%s'' does not end in points.', shapeName);
end % Ends fcn_INTERNAL_checkHoledSkeleton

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
