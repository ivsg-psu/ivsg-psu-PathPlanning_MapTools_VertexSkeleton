% script_test_fcn_VSkel_polytopeMergeIntersectingVertices.m
% tests fcn_VSkel_polytopeMergeIntersectingVertices.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2025_05_03 by Sean Brennan
% - first written by S. Brennan
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - added BUG case 90001: a shape that splits in several places at once
%   % (VertexSkeleton B009)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, D019): DEMO,
%   % TEST, FAST, BUG and fail sections; 5-digit figure numbers; plots
%   % checked in the case's own figure, not gcf
%   % * All 15 old cases are kept with their inputs and checks: the
%   %   % demonstration case 0001 is DEMO 10001; the basic testing cases
%   %   % 1001 to 1009 are TEST 20001 to 20010 (two old cases both used
%   %   % 1009; they are now 20009 and 20010); the fast mode cases 9901 to
%   %   % 9903 are FAST 80001 to 80003 (they were numbered in the BUG range
%   %   % before); BUG case 90001 keeps its number, inputs and checks
%   % * Some cases also pass their figure number to
%   %   % fcn_VSkel_polytopeFindMinimumEnclosedSphere and some pass -1, as
%   %   % before; this is kept
%   % * The speed comparison's unused outputs are marked %#ok<NASGU>
%   % * Nothing dropped
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function takes Name=Value options (VertexSkeleton W006, D020): the
%   % DEMO case and FAST cases 80001 and 80002 use FigNum=...; new TEST
%   % cases 20011 (the old positional and new Name=Value calls give the
%   % same results) and 20012 (giving the figure number both ways is an
%   % error)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - several loops, shapes with holes (VertexSkeleton W010 part 2): new
%   % TEST cases 20013 (a ring: a join and a split at the same cut, four
%   % pieces worked out by hand), 20014 (a hole's tip lands on the outer
%   % wall: one loop, with two vertices at the point touched), 20015 (two
%   % holes, one joins, one stays a hole) and 20016 (one loop as a one-cell
%   % array gives the same loops as a matrix); new local function
%   % fcn_INTERNAL_mergeInputs
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20017 for an error line no test ran (coverage,
%   % VertexSkeleton W014): 3D points are an error
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 2D only (VertexSkeleton W043, D060): no case passed 3D input and
%   % expected it to work, so none is removed (nothing to keep in
%   % Archive3D/Functions/); case 20017 now expects the identifier
%   % VSkel:badInput (input check) and, in fast mode, VSkel:only2D

% TO-DO:
%
% (none)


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

%% DEMO case: Merge the vertices that meet at the smallest cut, 2D polytope
figNum = 10001;
titleString = sprintf('DEMO case: Merge the vertices that meet at the smallest cut, 2D polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: its corners in order, one row per corner, columns x and y,
% with the first corner repeated at the end to close it
vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;

% The inputs this function needs come from four other VSkel functions:
% the directions each edge and vertex move, the largest cut each edge
% allows, the spheres that fit at each vertex, and the smallest cut before
% a vertex disappears (that last one also plots into this figure)
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (figNum)); %#ok<ASGLU>

% The call, exactly as you would type it:
%   vertices                - the corners of the shape, defined above
%   flag_vertexIsNonConvex  - marks the vertices where the shape is not convex
%   boundaryEngagedAtMinCut - which edge limits each vertex at the smallest cut
%   indices_repeated        - the vertices that disappear at the smallest cut
%   intersection_points     - where every vertex is after the smallest cut
%   FigNum                  - the figure to plot into (leave it out for no plot)
vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isstruct(vertexSkeletonStartingPolytopes));

% Check lengths
assert(length(vertexSkeletonStartingPolytopes)>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(:,1))>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(1,:))==2);

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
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

%% TEST case: Random 2D polytope
figNum = 20001;
titleString = sprintf('TEST case: Random 2D polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (-1)); %#ok<ASGLU>

vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(vertexSkeletonStartingPolytopes));

% Check lengths
assert(length(vertexSkeletonStartingPolytopes)>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(:,1))>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(1,:))==2);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Square
figNum = 20002;
titleString = sprintf('TEST case: Square');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*10;
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (figNum)); %#ok<ASGLU>

vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(vertexSkeletonStartingPolytopes));

% Check lengths
assert(length(vertexSkeletonStartingPolytopes)>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(:,1))>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(1,:))==2);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Wide rectangle
figNum = 20003;
titleString = sprintf('TEST case: Wide rectangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 1 0; 1 0.5; 0 0.5; 0 0]*10;
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (figNum)); %#ok<ASGLU>

vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(vertexSkeletonStartingPolytopes));

% Check lengths
assert(length(vertexSkeletonStartingPolytopes)>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(:,1))>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(1,:))==2);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Tall rectangle
figNum = 20004;
titleString = sprintf('TEST case: Tall rectangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 0.5 0; 0.5 1; 0 1; 0 0]*10;
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (figNum)); %#ok<ASGLU>

vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(vertexSkeletonStartingPolytopes));

% Check lengths
assert(length(vertexSkeletonStartingPolytopes)>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(:,1))>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(1,:))==2);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Goofy polytope
figNum = 20005;
titleString = sprintf('TEST case: Goofy polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 10 0; 5 15; 4 17; 1 13; 0 5; 0 0];
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (-1)); %#ok<ASGLU>

vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(vertexSkeletonStartingPolytopes));

% Check lengths
assert(length(vertexSkeletonStartingPolytopes)>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(:,1))>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(1,:))==2);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Non-convex 2D polytope
figNum = 20006;
titleString = sprintf('TEST case: Non-convex 2D polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has a vertical wall
vertices = [0 0; 3/5 0; 1 1; 7/5 0; 2 0; 1 2; 0 1; 0 0]*5;
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (figNum)); %#ok<ASGLU>

vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(vertexSkeletonStartingPolytopes));

% Check lengths
assert(length(vertexSkeletonStartingPolytopes)>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(:,1))>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(1,:))==2);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Hard non-convex 2D polytope
figNum = 20007;
titleString = sprintf('TEST case: Hard non-convex 2D polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has a vertical wall
vertices = [0 0; 5 0; 6 4; 7 0; 10 0; 10 10; 4 10; 4 5; 0 5; 0 0];
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (figNum)); %#ok<ASGLU>

vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(vertexSkeletonStartingPolytopes));

% Check lengths
assert(length(vertexSkeletonStartingPolytopes)>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(:,1))>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(1,:))==2);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Symmetric non-convex vertices
figNum = 20008;
titleString = sprintf('TEST case: Symmetric non-convex vertices');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has two nonconvex vertices facing each other
vertices = [5 4; 6 0; 10 0; 10 10; 6 10; 5 6; 4 10; 0 10; 0 0; 4 0; 5 4];
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (figNum)); %#ok<ASGLU>

vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(vertexSkeletonStartingPolytopes));

% Check lengths
assert(length(vertexSkeletonStartingPolytopes)>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(:,1))>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(1,:))==2);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Non-symmetric non-convex vertices
figNum = 20009;
titleString = sprintf('TEST case: Non-symmetric non-convex vertices');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has two nonconvex vertices facing each other
vertices = [5 4; 6 0; 10 0; 10 7; 8 8; 10 9; 10 15; 0 15; 0 0; 4 0; 5 4];
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (figNum)); %#ok<ASGLU>

vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(vertexSkeletonStartingPolytopes));

% Check lengths
assert(length(vertexSkeletonStartingPolytopes)>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(:,1))>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(1,:))==2);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Non-symmetric non-convex vertices, slanted upper right corner
figNum = 20010;
titleString = sprintf('TEST case: Non-symmetric non-convex vertices, slanted upper right corner');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has two nonconvex vertices facing each other
vertices = [5 4; 6 0; 10 0; 10 7; 8 8; 10 9; 15 15; 0 15; 0 0; 4 0; 5 4];
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (figNum)); %#ok<ASGLU>

vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isstruct(vertexSkeletonStartingPolytopes));

% Check lengths
assert(length(vertexSkeletonStartingPolytopes)>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(:,1))>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(1,:))==2);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

% Calling forms: the older positional form and the Name=Value form

%% TEST case: Old positional and new Name=Value calls give the same results
figNum = 20011;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Two rooms joined by a neck: the shape splits into three pieces
vertices = [0 0; 4 0; 4 1; 8 1; 8 0; 13 0; 13 5; 8 5; 8 2; 4 2; 4 4; 0 4; 0 0];
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (-1)); %#ok<ASGLU>

% Without the optional input
polytopesOld = fcn_VSkel_polytopeMergeIntersectingVertices(vertices, flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points);
polytopesNew = fcn_VSkel_polytopeMergeIntersectingVertices(vertices, flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points, FigNum=[]);
assert(isequal(polytopesOld,polytopesNew));

% Empty figure number, positional form
polytopesOld = fcn_VSkel_polytopeMergeIntersectingVertices(vertices, flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points, []);
assert(isequal(polytopesOld,polytopesNew));

% Fast mode, both forms
polytopesOld = fcn_VSkel_polytopeMergeIntersectingVertices(vertices, flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points, -1);
polytopesNew = fcn_VSkel_polytopeMergeIntersectingVertices(vertices, flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points, FigNum=-1);
assert(isequal(polytopesOld,polytopesNew));

% With a figure, both forms
polytopesOld = fcn_VSkel_polytopeMergeIntersectingVertices(vertices, flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points, figNum);
polytopesNew = fcn_VSkel_polytopeMergeIntersectingVertices(vertices, flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points, FigNum=figNum);
assert(isequal(polytopesOld,polytopesNew));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: An input given both ways is an error
figNum = 20012;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (-1)); %#ok<ASGLU>

% The figure number given both as the positional fig_num and as FigNum
flagErrored = false;
try
    fcn_VSkel_polytopeMergeIntersectingVertices(vertices, flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points, figNum, FigNum=figNum);
catch
    flagErrored = true;
end
assert(flagErrored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Several loops: shapes with holes (VertexSkeleton W010)

%% TEST case: A ring, a join and a split at the same cut
figNum = 20013;
titleString = sprintf('TEST case: A ring, a join and a split at the same cut');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The 10 x 5 rectangle with a hole from 4 to 6 in x and 1 to 4 in y
% (design section 2). Worked out by hand: at a cut of 0.5 the hole's four
% corners land on the bottom and top walls. Four pieces are left: the 3 x
% 4 rectangles left and right of the hole, and the line segments where the
% hole's bottom and top walls met the outer walls.
loops = {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]};
[flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points, min_cut] = fcn_INTERNAL_mergeInputs(loops);
assert(abs(min_cut-0.5)<1E-10);

vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    loops, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Each piece is a cell array of closed loops, here one loop each
expectedLoops = {
    [0.5 0.5; 3.5 0.5; 3.5 4.5; 0.5 4.5; 0.5 0.5];
    [9.5 0.5; 9.5 4.5; 6.5 4.5; 6.5 0.5; 9.5 0.5];
    [3.5 0.5; 6.5 0.5; 3.5 0.5];
    [3.5 4.5; 6.5 4.5; 3.5 4.5]};
assert(length(vertexSkeletonStartingPolytopes.polytope)==4);
for ith_polytope = 1:4
    theseLoops = vertexSkeletonStartingPolytopes.polytope(ith_polytope).vertices;
    assert(iscell(theseLoops) && isscalar(theseLoops));
    assert(isequal(size(theseLoops{1}),size(expectedLoops{ith_polytope})));
    assert(max(abs(theseLoops{1}-expectedLoops{ith_polytope}),[],'all')<1E-10);
end

% Make sure the plot was drawn in this figure
fh = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(findall(fh,'Type','line')));

%% TEST case: A hole's tip lands on the outer wall: the two loops join into one
figNum = 20014;
titleString = sprintf('TEST case: A hole''s tip lands on the outer wall: the two loops join into one');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A square hole turned 45 degrees, its bottom tip 1 above the bottom wall.
% Worked out by hand: the tip moves down sqrt(2) per unit of cut and the
% wall moves up 1, so they meet at a cut of c = 1/(1+sqrt(2)), at (5, c).
% The loops join into one, in which the point touched is two vertices at
% one place (rows 2 and 6), which move apart as the walls move on.
loops = {[0 0; 10 0; 10 8; 0 8; 0 0], [5 1; 4 2; 5 3; 6 2; 5 1]};
[flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points, min_cut] = fcn_INTERNAL_mergeInputs(loops);
c = 1/(1+sqrt(2));
assert(abs(min_cut-c)<1E-10);

vertexSkeletonStartingPolytopes = fcn_VSkel_polytopeMergeIntersectingVertices( ...
    loops, flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points, FigNum=-1);

assert(isscalar(vertexSkeletonStartingPolytopes.polytope));
theseLoops = vertexSkeletonStartingPolytopes.polytope(1).vertices;
assert(iscell(theseLoops) && isscalar(theseLoops));
expectedLoop = [c c; 5 c; 4-sqrt(2)*c 2; 5 3+sqrt(2)*c; 6+sqrt(2)*c 2; 5 c; 10-c c; 10-c 8-c; c 8-c; c c];
assert(isequal(size(theseLoops{1}),size(expectedLoop)));
assert(max(abs(theseLoops{1}-expectedLoop),[],'all')<1E-10);

% Its area: the outer rectangle, less the grown diamond (half-diagonals
% 1 + sqrt(2)*c)
thisLoop = theseLoops{1};
signedLoopArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
assert(abs(signedLoopArea - ((10-2*c)*(8-2*c) - 2*(1+sqrt(2)*c)^2))<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Two holes, one joins the outer wall, the other stays a hole
figNum = 20015;
titleString = sprintf('TEST case: Two holes, one joins the outer wall, the other stays a hole');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The turned square hole of the case before, and a square hole 2 from
% every wall, which nothing touches at the first cut
loops = {[0 0; 12 0; 12 6; 0 6; 0 0], [3 1; 2 2; 3 3; 4 2; 3 1], [7 2; 7 4; 9 4; 9 2; 7 2]};
[flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points, min_cut] = fcn_INTERNAL_mergeInputs(loops);
c = 1/(1+sqrt(2));
assert(abs(min_cut-c)<1E-10);

vertexSkeletonStartingPolytopes = fcn_VSkel_polytopeMergeIntersectingVertices( ...
    loops, flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points, FigNum=-1);

% One piece: the outer loop (with the first hole joined to it), then the
% second hole, grown by c on every side and still clockwise
assert(isscalar(vertexSkeletonStartingPolytopes.polytope));
theseLoops = vertexSkeletonStartingPolytopes.polytope(1).vertices;
assert(iscell(theseLoops) && numel(theseLoops)==2);
assert(size(theseLoops{1},1)==10);
assert(max(abs(theseLoops{2} - [7-c 2-c; 7-c 4+c; 9+c 4+c; 9+c 2-c; 7-c 2-c]),[],'all')<1E-10);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: One loop given as a one-cell array gives the same loops as a matrix
figNum = 20016;
titleString = sprintf('TEST case: One loop given as a one-cell array gives the same loops as a matrix');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The shape of BUG case 90001, which splits into three
vertices = [0 0; 4 0; 4 1; 8 1; 8 0; 13 0; 13 5; 8 5; 8 2; 4 2; 4 4; 0 4; 0 0];
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[~, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (-1));
startingAsMatrix = fcn_VSkel_polytopeMergeIntersectingVertices(vertices, flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points, FigNum=-1);

[flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_INTERNAL_mergeInputs({vertices});
startingAsCell = fcn_VSkel_polytopeMergeIntersectingVertices({vertices}, flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points, FigNum=-1);

assert(length(startingAsCell.polytope)==length(startingAsMatrix.polytope));
for ith_polytope = 1:length(startingAsMatrix.polytope)
    assert(isequal(startingAsCell.polytope(ith_polytope).vertices, {startingAsMatrix.polytope(ith_polytope).vertices}));
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: 3D points are an error
% Only 2D is written: the input checks refuse 3 columns (VSkel:badInput),
% and in fast mode, where the checks are skipped, the function itself does
% (VSkel:only2D) (VertexSkeleton W014)
figNum = 20017;
titleString = sprintf('TEST case: 3D points are an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A closed triangle in 3D (four rows, the first repeated), with inputs of
% the right sizes (their values do not matter here)
vertices3D = [0 0 0; 1 0 0; 0 1 0; 0 0 0];
flagErrored = false;
try
    fcn_VSkel_polytopeMergeIntersectingVertices(vertices3D, false(4,1), 1, 1, vertices3D, FigNum=[]);
catch ME
    flagErrored = true;
    assert(any(strcmp(ME.identifier, {'VSkel:badInput','VSkel:only2D'}))); % the input check, or the function if checks are off
end
assert(flagErrored);

% Fast mode: no input checks, so the function's own refusal is reached
flagErrored = false;
try
    fcn_VSkel_polytopeMergeIntersectingVertices(vertices3D, false(4,1), 1, 1, vertices3D, FigNum=-1);
catch ME
    flagErrored = true;
    assert(strcmp(ME.identifier, 'VSkel:only2D'));
end
assert(flagErrored);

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

vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (-1)); %#ok<ASGLU>

vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    FigNum=[]);

% Check variable types
assert(isstruct(vertexSkeletonStartingPolytopes));

% Check lengths
assert(length(vertexSkeletonStartingPolytopes)>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(:,1))>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(1,:))==2);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (-1)); %#ok<ASGLU>

vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    FigNum=-1);

% Check variable types
assert(isstruct(vertexSkeletonStartingPolytopes));

% Check lengths
assert(length(vertexSkeletonStartingPolytopes)>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(:,1))>=1);
assert(length(vertexSkeletonStartingPolytopes.polytope(1).vertices(1,:))==2);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 100;

vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (-1)); %#ok<ASGLU>

% Normal mode
tic;
for ith_test = 1:Niterations
    vertexSkeletonStartingPolytopes = ...
        fcn_VSkel_polytopeMergeIntersectingVertices( ...
        vertices, ...
        flag_vertexIsNonConvex,...
        boundaryEngagedAtMinCut, ...
        indices_repeated, ...
        intersection_points, ...
        ([])); %#ok<NASGU>
end
slow_method = toc;

% Fast mode, figNum=-1
tic;
for ith_test = 1:Niterations
    vertexSkeletonStartingPolytopes = ...
        fcn_VSkel_polytopeMergeIntersectingVertices( ...
        vertices, ...
        flag_vertexIsNonConvex,...
        boundaryEngagedAtMinCut, ...
        indices_repeated, ...
        intersection_points, ...
        (-1)); %#ok<NASGU>
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;
barLabels = {'Normal mode','Fast mode (figNum=-1)'};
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
%
% Cases that once failed, kept so the bug cannot come back unseen.

% close all;

%% BUG case 90001: a shape that splits in several places at once (VertexSkeleton B009)
figNum = 90001;
titleString = sprintf('BUG case 90001: a shape that splits in several places at once (VertexSkeleton B009)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% Two rooms joined by a neck off the rooms' center lines. The neck is 1 wide
% and closes at a cut of 0.5. Worked out by hand, three polytopes are left:
% the two rooms, 0.5 smaller on each side, each with one more vertex where
% the neck ended (on a straight wall), and the line between those vertices.
vertices = [0 0; 4 0; 4 1; 8 1; 8 0; 13 0; 13 5; 8 5; 8 2; 4 2; 4 4; 0 4; 0 0];
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (-1));
assert(abs(min_cut-0.5)<1E-10);

vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

expectedVertices = {
    [0.5 0.5; 3.5 0.5; 3.5 1.5; 3.5 3.5; 0.5 3.5; 0.5 0.5];
    [3.5 1.5; 8.5 1.5; 3.5 1.5];
    [8.5 1.5; 8.5 0.5; 12.5 0.5; 12.5 4.5; 8.5 4.5; 8.5 1.5]};
assert(length(vertexSkeletonStartingPolytopes.polytope)==3);
for ith_polytope = 1:3
    theseVertices = vertexSkeletonStartingPolytopes.polytope(ith_polytope).vertices;
    assert(isequal(size(theseVertices),size(expectedVertices{ith_polytope})));
    assert(max(abs(theseVertices-expectedVertices{ith_polytope}),[],'all')<1E-10);
end

% Make sure the plot was drawn in this figure (found by its number, not by
% gcf, which can move in hidden runs)
fh = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(findall(fh,'Type','line')));

%% Fail conditions
if 1==0

    % (none yet)

end


%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_mergeInputs
function [flag_vertexIsNonConvex, boundaryEngagedAtMinCut, indices_repeated, intersection_points, min_cut] = fcn_INTERNAL_mergeInputs(loops)
% The inputs of the merge for a cell array of loops (an outer loop and its
% holes), from the other VSkel step functions in their cell array form
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(loops,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(loops, unit_normal_vectors, unit_vertex_projection_vectors, FigNum=-1);
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(loops, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, FigNum=-1);
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(loops, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, FigNum=-1);
end % Ends fcn_INTERNAL_mergeInputs
