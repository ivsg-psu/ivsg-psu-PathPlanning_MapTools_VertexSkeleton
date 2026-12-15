% script_test_fcn_VSkel_polytopeFindMinimumEnclosedSphere.m
% tests fcn_VSkel_polytopeFindMinimumEnclosedSphere.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2025_05_03 by Sean Brennan
% - first written by S. Brennan
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, D019): DEMO,
%   % TEST, FAST, BUG and fail sections; 5-digit figure numbers; plots
%   % checked in the case's own figure, not gcf
%   % * All 15 old cases are kept with their inputs and checks: the
%   %   % demonstration case 0001 is DEMO 10001; the basic testing cases
%   %   % 1001 to 1011 are TEST 20001 to 20011 (20001 repeats the DEMO
%   %   % shape, as the old 1001 repeated 0001); the fast mode cases 9901
%   %   % to 9903 are FAST 80001 to 80003 (they were numbered in the BUG
%   %   % range before)
%   % * The check length(indices_repeated(1,:))==1 is written as
%   %   % isscalar(indices_repeated(1,:)), the same test (Code Analyzer)
%   % * Nothing dropped
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function takes Name=Value options (VertexSkeleton W006, D020): the
%   % DEMO call and FAST cases 80001, 80002 use FigNum=...; new TEST cases
%   % 20012 (old and new forms give the same results) and 20013 (the
%   % figure number given both ways is an error)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - several loops (VertexSkeleton W010 part 2): new TEST cases 20014 (a
%   % ring: the smallest cut over the outer loop and the hole, and which
%   % vertex lands on which edge) and 20015 (one loop: the new fifth output
%   % touchingInfo, and a one-cell array gives the same as a matrix)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20016 for an error line no test ran (coverage,
%   % VertexSkeleton W014): 3D vertices are an error
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 2D only (VertexSkeleton W043, D060): no case passed 3D input and
%   % expected it to work, so none is removed (nothing to keep in
%   % Archive3D/Functions/); case 20016 now expects the identifier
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

%% DEMO case: Smallest cut before a vertex disappears, 2D polytope
figNum = 10001;
titleString = sprintf('DEMO case: Smallest cut before a vertex disappears, 2D polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: its corners in order, one row per corner, columns x and y,
% with the first corner repeated at the end to close it
vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;

% The inputs this function needs come from three other VSkel functions,
% each called in fast mode (figure number -1, no plot): the directions each
% edge and vertex move, the largest cut each edge allows, and the spheres
% that fit at each vertex
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, FigNum=-1);
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, FigNum=-1);

% The call, exactly as you would type it:
%   vertices                       - the corners of the shape, defined above
%   sphereRadii                    - the radii of the spheres at each vertex
%   definingBoundaries             - which edges touch each of those spheres
%   unit_normal_vectors            - inward unit vectors, one per edge
%   unit_vertex_projection_vectors - unit directions each vertex moves
%   vector_direction_of_unit_cut   - how far each vertex moves for a cut of 1
%   FigNum=figNum                  - the figure to plot into (omit it for no plot)
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isscalar(min_cut));
assert(isnumeric(min_cut));
assert(isnumeric(boundaryEngagedAtMinCut));
assert(isnumeric(indices_repeated));
assert(isnumeric(intersection_points));

% Check lengths
assert(isequal(size(min_cut),[1 1]));
assert(length(boundaryEngagedAtMinCut) == length(indices_repeated(:,1)));
assert(isscalar(indices_repeated(1,:)));
assert(length(indices_repeated(:,1))>=1);
assert(length(intersection_points(1,:))==2);
assert(length(intersection_points(:,1))==length(vertices(:,1)));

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
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isscalar(min_cut));
assert(isnumeric(min_cut));
assert(isnumeric(boundaryEngagedAtMinCut));
assert(isnumeric(indices_repeated));
assert(isnumeric(intersection_points));

% Check lengths
assert(isequal(size(min_cut),[1 1]));
assert(length(boundaryEngagedAtMinCut) == length(indices_repeated(:,1)));
assert(isscalar(indices_repeated(1,:)));
assert(length(indices_repeated(:,1))>=1);
assert(length(intersection_points(1,:))==2);
assert(length(intersection_points(:,1))==length(vertices(:,1)));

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
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isscalar(min_cut));
assert(isnumeric(min_cut));
assert(isnumeric(boundaryEngagedAtMinCut));
assert(isnumeric(indices_repeated));
assert(isnumeric(intersection_points));

% Check lengths
assert(isequal(size(min_cut),[1 1]));
assert(length(boundaryEngagedAtMinCut) == length(indices_repeated(:,1)));
assert(isscalar(indices_repeated(1,:)));
assert(length(indices_repeated(:,1))>=1);
assert(length(intersection_points(1,:))==2);
assert(length(intersection_points(:,1))==length(vertices(:,1)));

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

[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isscalar(min_cut));
assert(isnumeric(min_cut));
assert(isnumeric(boundaryEngagedAtMinCut));
assert(isnumeric(indices_repeated));
assert(isnumeric(intersection_points));

% Check lengths
assert(isequal(size(min_cut),[1 1]));
assert(length(boundaryEngagedAtMinCut) == length(indices_repeated(:,1)));
assert(isscalar(indices_repeated(1,:)));
assert(length(indices_repeated(:,1))>=1);
assert(length(intersection_points(1,:))==2);
assert(length(intersection_points(:,1))==length(vertices(:,1)));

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

[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isscalar(min_cut));
assert(isnumeric(min_cut));
assert(isnumeric(boundaryEngagedAtMinCut));
assert(isnumeric(indices_repeated));
assert(isnumeric(intersection_points));

% Check lengths
assert(isequal(size(min_cut),[1 1]));
assert(length(boundaryEngagedAtMinCut) == length(indices_repeated(:,1)));
assert(isscalar(indices_repeated(1,:)));
assert(length(indices_repeated(:,1))>=1);
assert(length(intersection_points(1,:))==2);
assert(length(intersection_points(:,1))==length(vertices(:,1)));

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

[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isscalar(min_cut));
assert(isnumeric(min_cut));
assert(isnumeric(boundaryEngagedAtMinCut));
assert(isnumeric(indices_repeated));
assert(isnumeric(intersection_points));

% Check lengths
assert(isequal(size(min_cut),[1 1]));
assert(length(boundaryEngagedAtMinCut) == length(indices_repeated(:,1)));
assert(isscalar(indices_repeated(1,:)));
assert(length(indices_repeated(:,1))>=1);
assert(length(intersection_points(1,:))==2);
assert(length(intersection_points(:,1))==length(vertices(:,1)));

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

[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isscalar(min_cut));
assert(isnumeric(min_cut));
assert(isnumeric(boundaryEngagedAtMinCut));
assert(isnumeric(indices_repeated));
assert(isnumeric(intersection_points));

% Check lengths
assert(isequal(size(min_cut),[1 1]));
assert(length(boundaryEngagedAtMinCut) == length(indices_repeated(:,1)));
assert(isscalar(indices_repeated(1,:)));
assert(length(indices_repeated(:,1))>=1);
assert(length(intersection_points(1,:))==2);
assert(length(intersection_points(:,1))==length(vertices(:,1)));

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

[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isscalar(min_cut));
assert(isnumeric(min_cut));
assert(isnumeric(boundaryEngagedAtMinCut));
assert(isnumeric(indices_repeated));
assert(isnumeric(intersection_points));

% Check lengths
assert(isequal(size(min_cut),[1 1]));
assert(length(boundaryEngagedAtMinCut) == length(indices_repeated(:,1)));
assert(isscalar(indices_repeated(1,:)));
assert(length(indices_repeated(:,1))>=1);
assert(length(intersection_points(1,:))==2);
assert(length(intersection_points(:,1))==length(vertices(:,1)));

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

[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isscalar(min_cut));
assert(isnumeric(min_cut));
assert(isnumeric(boundaryEngagedAtMinCut));
assert(isnumeric(indices_repeated));
assert(isnumeric(intersection_points));

% Check lengths
assert(isequal(size(min_cut),[1 1]));
assert(length(boundaryEngagedAtMinCut) == length(indices_repeated(:,1)));
assert(isscalar(indices_repeated(1,:)));
assert(length(indices_repeated(:,1))>=1);
assert(length(intersection_points(1,:))==2);
assert(length(intersection_points(:,1))==length(vertices(:,1)));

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

[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isscalar(min_cut));
assert(isnumeric(min_cut));
assert(isnumeric(boundaryEngagedAtMinCut));
assert(isnumeric(indices_repeated));
assert(isnumeric(intersection_points));

% Check lengths
assert(isequal(size(min_cut),[1 1]));
assert(length(boundaryEngagedAtMinCut) == length(indices_repeated(:,1)));
assert(isscalar(indices_repeated(1,:)));
assert(length(indices_repeated(:,1))>=1);
assert(length(intersection_points(1,:))==2);
assert(length(intersection_points(:,1))==length(vertices(:,1)));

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

[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isscalar(min_cut));
assert(isnumeric(min_cut));
assert(isnumeric(boundaryEngagedAtMinCut));
assert(isnumeric(indices_repeated));
assert(isnumeric(intersection_points));

% Check lengths
assert(isequal(size(min_cut),[1 1]));
assert(length(boundaryEngagedAtMinCut) == length(indices_repeated(:,1)));
assert(isscalar(indices_repeated(1,:)));
assert(length(indices_repeated(:,1))>=1);
assert(length(intersection_points(1,:))==2);
assert(length(intersection_points(:,1))==length(vertices(:,1)));

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Simple non-convex 2D polytope
figNum = 20011;
titleString = sprintf('TEST case: Simple non-convex 2D polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has a vertical wall
vertices = [0 0; 3 0; 5 5; 7 0; 10 0; 10 6; 0 6; 0 0];
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));

[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isscalar(min_cut));
assert(isnumeric(min_cut));
assert(isnumeric(boundaryEngagedAtMinCut));
assert(isnumeric(indices_repeated));
assert(isnumeric(intersection_points));

% Check lengths
assert(isequal(size(min_cut),[1 1]));
assert(length(boundaryEngagedAtMinCut) == length(indices_repeated(:,1)));
assert(isscalar(indices_repeated(1,:)));
assert(length(indices_repeated(:,1))>=1);
assert(length(intersection_points(1,:))==2);
assert(length(intersection_points(:,1))==length(vertices(:,1)));

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Old positional and new Name=Value calls give the same results
figNum = 20012;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [5 4; 6 0; 10 0; 10 7; 8 8; 10 9; 10 15; 0 15; 0 0; 4 0; 5 4];
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
allInputs = {vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut};

% No optional input, fast mode, empty figure number, and a plot. Each call
% keeps all four outputs in one cell array, to compare them all at once.
outNone  = cell(1,4); outOldFast  = cell(1,4); outNewFast = cell(1,4);
outOldEmpty = cell(1,4); outNewEmpty = cell(1,4); outOldPlot = cell(1,4); outNewPlot = cell(1,4);
[outNone{:}]     = fcn_VSkel_polytopeFindMinimumEnclosedSphere(allInputs{:});
[outOldFast{:}]  = fcn_VSkel_polytopeFindMinimumEnclosedSphere(allInputs{:}, -1);
[outNewFast{:}]  = fcn_VSkel_polytopeFindMinimumEnclosedSphere(allInputs{:}, 'FigNum', -1);
[outOldEmpty{:}] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(allInputs{:}, []);
[outNewEmpty{:}] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(allInputs{:}, 'FigNum', []);
[outOldPlot{:}]  = fcn_VSkel_polytopeFindMinimumEnclosedSphere(allInputs{:}, figNum);
[outNewPlot{:}]  = fcn_VSkel_polytopeFindMinimumEnclosedSphere(allInputs{:}, 'FigNum', figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Every output is the same both ways
assert(isequal(outOldFast, outNewFast));
assert(isequal(outOldEmpty, outNewEmpty));
assert(isequal(outOldPlot, outNewPlot));
assert(isequal(outNone, outNewFast));

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: An input given both ways is an error
figNum = 20013;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*10;
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));

% The figure number given as fig_num and as FigNum at once
flagErrored = false;
try
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
        sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
        vector_direction_of_unit_cut, -1, FigNum=-1);
catch
    flagErrored = true;
end
assert(flagErrored);

% Make sure no plot opened up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Several loops: a shape with a hole (VertexSkeleton W010)

%% TEST case: A ring, the smallest cut over the outer loop and the hole
figNum = 20014;
titleString = sprintf('TEST case: A ring, the smallest cut over the outer loop and the hole');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The 10 x 5 rectangle with a hole from 4 to 6 in x and 1 to 4 in y
% (design section 2): the hole's corners land on the bottom and top walls
% at a cut of 0.5, worked out by hand
loops = {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]};
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(loops,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(loops, unit_normal_vectors, unit_vertex_projection_vectors, FigNum=-1);
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(loops, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, FigNum=-1);

[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points, touchingInfo] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(loops, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% The smallest cut, and which vertices touch which edges. Vertices and
% edges of both loops are numbered one after the other: the hole's
% corners are vertices 5 to 8; the bottom wall is edge 1, the top wall 3
assert(abs(min_cut-0.5)<1E-10);
assert(isequal(indices_repeated, (5:8)'));
assert(isequal(boundaryEngagedAtMinCut, [1; 3; 3; 1]));
assert(isequal(touchingInfo, [2 1 1 1; 2 2 1 3; 2 3 1 3; 2 4 1 1]));

% Where each loop is at that cut: one cell per loop
assert(iscell(intersection_points) && numel(intersection_points)==2);
assert(max(abs(intersection_points{1} - [0.5 0.5; 9.5 0.5; 9.5 4.5; 0.5 4.5; 0.5 0.5]),[],'all')<1E-10);
assert(max(abs(intersection_points{2} - [3.5 0.5; 3.5 4.5; 6.5 4.5; 6.5 0.5; 3.5 0.5]),[],'all')<1E-10);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: One loop, the fifth output gives loop 1 and the same numbers
figNum = 20015;
titleString = sprintf('TEST case: One loop, the fifth output gives loop 1 and the same numbers');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [5 4; 6 0; 10 0; 10 10; 6 10; 5 6; 4 10; 0 10; 0 0; 4 0; 5 4];
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
allInputs = {vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut};

% Four outputs, and five: the first four are the same
outFour = cell(1,4); outFive = cell(1,5);
[outFour{:}] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(allInputs{:}, FigNum=-1);
[outFive{:}] = fcn_VSkel_polytopeFindMinimumEnclosedSphere(allInputs{:}, FigNum=-1);
assert(isequal(outFour, outFive(1:4)));
Ntouching = length(outFive{3});
assert(isequal(outFive{5}, [ones(Ntouching,1) outFive{3} ones(Ntouching,1) outFive{2}]));

% The same loop given as a one-cell array gives the same cut and numbers
[unit_normal_vectorsC, unit_vertex_projection_vectorsC, vector_direction_of_unit_cutC, flag_vertexIsNonConvexC]  = fcn_VSkel_polytopeFindUnitDirectionVectors({vertices},-1);
max_edge_cutsC = fcn_VSkel_polytopeFindMaxEdgeCut({vertices}, unit_normal_vectorsC, unit_vertex_projection_vectorsC, FigNum=-1);
[sphereRadiiC, definingBoundariesC] = fcn_VSkel_polytopeFindEnclosedSpheres({vertices}, unit_normal_vectorsC, unit_vertex_projection_vectorsC, vector_direction_of_unit_cutC, flag_vertexIsNonConvexC, max_edge_cutsC, FigNum=-1);
outCell = cell(1,5);
[outCell{:}] = fcn_VSkel_polytopeFindMinimumEnclosedSphere({vertices}, sphereRadiiC, definingBoundariesC, unit_normal_vectorsC, unit_vertex_projection_vectorsC, vector_direction_of_unit_cutC, FigNum=-1);
assert(isequal(outCell{1}, outFive{1}));
assert(isequal(outCell{2}, outFive{2}));
assert(isequal(outCell{3}, outFive{3}));
assert(isequal(outCell{4}{1}, outFive{4}));
assert(isequal(outCell{5}, outFive{5}));

% Make sure no plot opened up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: 3D vertices are an error
% Only 2D is written: the input checks refuse 3 columns (VSkel:badInput),
% and in fast mode, where the checks are skipped, the function itself does
% (VSkel:only2D)
figNum = 20016;
titleString = sprintf('TEST case: 3D vertices are an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A closed triangle in 3D (four rows, the first repeated), with inputs of
% the right sizes (their values do not matter here)
vertices3D = [0 0 0; 1 0 0; 0 1 0; 0 0 0];
vectors3D = zeros(4,3);
oneCellPerRow = {1; 1; 1; 1};
flagErrored = false;
try
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices3D, oneCellPerRow, oneCellPerRow, vectors3D, vectors3D, vectors3D, FigNum=[]);
catch ME
    flagErrored = true;
    assert(any(strcmp(ME.identifier, {'VSkel:badInput','VSkel:only2D'}))); % the input check, or the function if checks are off
end
assert(flagErrored);

% Fast mode: no input checks, so the function's own refusal is reached
flagErrored = false;
try
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices3D, oneCellPerRow, oneCellPerRow, vectors3D, vectors3D, vectors3D, FigNum=-1);
catch ME
    flagErrored = true;
    assert(strcmp(ME.identifier, 'VSkel:only2D'));
end
assert(flagErrored);

% Make sure no plot opened up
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

[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, FigNum=[]);

% Check variable types
assert(isscalar(min_cut));
assert(isnumeric(min_cut));
assert(isnumeric(boundaryEngagedAtMinCut));
assert(isnumeric(indices_repeated));
assert(isnumeric(intersection_points));

% Check lengths
assert(isequal(size(min_cut),[1 1]));
assert(length(boundaryEngagedAtMinCut) == length(indices_repeated(:,1)));
assert(isscalar(indices_repeated(1,:)));
assert(length(indices_repeated(:,1))>=1);
assert(length(intersection_points(1,:))==2);
assert(length(intersection_points(:,1))==length(vertices(:,1)));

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

[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, FigNum=-1);

% Check variable types
assert(isscalar(min_cut));
assert(isnumeric(min_cut));
assert(isnumeric(boundaryEngagedAtMinCut));
assert(isnumeric(indices_repeated));
assert(isnumeric(intersection_points));

% Check lengths
assert(isequal(size(min_cut),[1 1]));
assert(length(boundaryEngagedAtMinCut) == length(indices_repeated(:,1)));
assert(isscalar(indices_repeated(1,:)));
assert(length(indices_repeated(:,1))>=1);
assert(length(intersection_points(1,:))==2);
assert(length(intersection_points(:,1))==length(vertices(:,1)));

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

% Normal mode
tic;
for ith_test = 1:Niterations
    [min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
        fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
        sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
        vector_direction_of_unit_cut, ([]));
end
slow_method = toc;

% Fast mode, figNum=-1
tic;
for ith_test = 1:Niterations
    [min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
        fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
        sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
        vector_direction_of_unit_cut, (-1));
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

% close all;

%% BUG
% (none yet)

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
