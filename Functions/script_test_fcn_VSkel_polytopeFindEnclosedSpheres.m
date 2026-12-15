% script_test_fcn_VSkel_polytopeFindEnclosedSpheres.m
% tests fcn_VSkel_polytopeFindEnclosedSpheres.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2025_05_03 by Sean Brennan
% - first written by S. Brennan
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - case 2001 (rectangle with a hole) checks each polytope's own cell, and
%   % the smallest radii against values worked out by hand; it took the
%   % size of the cell array itself (VertexSkeleton B014)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, D019): DEMO,
%   % TEST, FAST, BUG and fail sections; 5-digit figure numbers; plots
%   % checked in the case's own figure, not gcf
%   % * All 14 old cases are kept with their inputs and checks: the
%   %   % demonstration case 0001 is DEMO 10001; the basic testing cases
%   %   % 1001 to 1009 are TEST 20001 to 20009; the enclosing case 2001
%   %   % (rectangle with a hole, with its hand-worked radii) is TEST
%   %   % 20010; the fast mode cases 9901 to 9903 are FAST 80001 to 80003
%   %   % (they were numbered in the BUG range before)
%   % * The checks length(x(1,:))==1 are written as isscalar(x(1,:)), the
%   %   % same test (Code Analyzer)
%   % * Nothing dropped

% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - added BUG case 90001: nothing is printed unless debugging (W009)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function takes Name=Value options (VertexSkeleton W006, D020): the
%   % DEMO call and FAST cases 80001, 80002 use FigNum=...; new TEST cases
%   % 20011 (old and new forms give the same results) and 20012 (the
%   % figure number given both ways is an error)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20013 for an error line no test ran (coverage,
%   % VertexSkeleton W014): 3D vertices are an error

% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 2D only (VertexSkeleton W043, D060): no case passed 3D input and
%   % expected it to work, so none is removed (nothing to keep in
%   % Archive3D/Functions/); case 20013 now expects the identifier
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

%% DEMO case: Spheres that fit at each vertex of a 2D polytope
figNum = 10001;
titleString = sprintf('DEMO case: Spheres that fit at each vertex of a 2D polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: its corners in order, one row per corner, columns x and y,
% with the first corner repeated at the end to close it
vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;

% The inputs this function needs come from two other VSkel functions, each
% called in fast mode (figure number -1, no plot): the directions each edge
% and vertex move, and the largest cut each edge allows
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, FigNum=-1);

% The call, exactly as you would type it:
%   vertices                       - the corners of the shape, defined above
%   unit_normal_vectors            - inward unit vectors, one per edge
%   unit_vertex_projection_vectors - unit directions each vertex moves
%   vector_direction_of_unit_cut   - how far each vertex moves for a cut of 1
%   flag_vertexIsNonConvex         - marks the vertices where the shape is not convex
%   max_edge_cuts                  - the largest cut each edge allows
%   FigNum=figNum                  - the figure to plot into (omit it for no plot)
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(iscell(sphereRadii));
assert(iscell(definingBoundaries));

% Check lengths
Nverticies = length(vertices(:,1));
assert(length(sphereRadii)   == Nverticies);
assert(length(definingBoundaries) == Nverticies);

% Check lengths of all contents
for ith_vertex = 1:Nverticies
    assert(isscalar(sphereRadii{ith_vertex}(1,:)))
    assert(length(sphereRadii{ith_vertex}(:,1))==Nverticies-3)
    assert(isscalar(definingBoundaries{ith_vertex}(1,:)))
    assert(length(definingBoundaries{ith_vertex}(:,1))==Nverticies-3)

    % Make sure values are reasonable
    assert(~any(sphereRadii{ith_vertex}<=0)); % No negative radii
    assert(~all(isnan(sphereRadii{ith_vertex}))); % At least one hit

end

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

% Single 2D polytopes (20001 to 20009)

%% TEST case: Random 2D polytope
figNum = 20001;
titleString = sprintf('TEST case: Random 2D polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));

[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(iscell(sphereRadii));
assert(iscell(definingBoundaries));

% Check lengths
Nverticies = length(vertices(:,1));
assert(length(sphereRadii)   == Nverticies);
assert(length(definingBoundaries) == Nverticies);

% Check lengths of all contents
for ith_vertex = 1:Nverticies
    assert(isscalar(sphereRadii{ith_vertex}(1,:)))
    assert(length(sphereRadii{ith_vertex}(:,1))==Nverticies-3)
    assert(isscalar(definingBoundaries{ith_vertex}(1,:)))
    assert(length(definingBoundaries{ith_vertex}(:,1))==Nverticies-3)

    % Make sure values are reasonable
    assert(~any(sphereRadii{ith_vertex}<=0)); % No negative radii
    assert(~all(isnan(sphereRadii{ith_vertex}))); % At least one hit

end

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

[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(iscell(sphereRadii));
assert(iscell(definingBoundaries));

% Check lengths
Nverticies = length(vertices(:,1));
assert(length(sphereRadii)   == Nverticies);
assert(length(definingBoundaries) == Nverticies);

% Check lengths of all contents
for ith_vertex = 1:Nverticies
    assert(isscalar(sphereRadii{ith_vertex}(1,:)))
    assert(length(sphereRadii{ith_vertex}(:,1))==Nverticies-3)
    assert(isscalar(definingBoundaries{ith_vertex}(1,:)))
    assert(length(definingBoundaries{ith_vertex}(:,1))==Nverticies-3)

    % Make sure values are reasonable
    assert(~any(sphereRadii{ith_vertex}<=0)); % No negative radii
    assert(~all(isnan(sphereRadii{ith_vertex}))); % At least one hit

end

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

[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(iscell(sphereRadii));
assert(iscell(definingBoundaries));

% Check lengths
Nverticies = length(vertices(:,1));
assert(length(sphereRadii)   == Nverticies);
assert(length(definingBoundaries) == Nverticies);

% Check lengths of all contents
for ith_vertex = 1:Nverticies
    assert(isscalar(sphereRadii{ith_vertex}(1,:)))
    assert(length(sphereRadii{ith_vertex}(:,1))==Nverticies-3)
    assert(isscalar(definingBoundaries{ith_vertex}(1,:)))
    assert(length(definingBoundaries{ith_vertex}(:,1))==Nverticies-3)

    % Make sure values are reasonable
    assert(~any(sphereRadii{ith_vertex}<=0)); % No negative radii
    assert(~all(isnan(sphereRadii{ith_vertex}))); % At least one hit

end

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

[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(iscell(sphereRadii));
assert(iscell(definingBoundaries));

% Check lengths
Nverticies = length(vertices(:,1));
assert(length(sphereRadii)   == Nverticies);
assert(length(definingBoundaries) == Nverticies);

% Check lengths of all contents
for ith_vertex = 1:Nverticies
    assert(isscalar(sphereRadii{ith_vertex}(1,:)))
    assert(length(sphereRadii{ith_vertex}(:,1))==Nverticies-3)
    assert(isscalar(definingBoundaries{ith_vertex}(1,:)))
    assert(length(definingBoundaries{ith_vertex}(:,1))==Nverticies-3)

    % Make sure values are reasonable
    assert(~any(sphereRadii{ith_vertex}<=0)); % No negative radii
    assert(~all(isnan(sphereRadii{ith_vertex}))); % At least one hit

end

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

[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(iscell(sphereRadii));
assert(iscell(definingBoundaries));

% Check lengths
Nverticies = length(vertices(:,1));
assert(length(sphereRadii)   == Nverticies);
assert(length(definingBoundaries) == Nverticies);

% Check lengths of all contents
for ith_vertex = 1:Nverticies
    assert(isscalar(sphereRadii{ith_vertex}(1,:)))
    assert(length(sphereRadii{ith_vertex}(:,1))==Nverticies-3)
    assert(isscalar(definingBoundaries{ith_vertex}(1,:)))
    assert(length(definingBoundaries{ith_vertex}(:,1))==Nverticies-3)

    % Make sure values are reasonable
    assert(~any(sphereRadii{ith_vertex}<=0)); % No negative radii
    assert(~all(isnan(sphereRadii{ith_vertex}))); % At least one hit

end

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Non-convex 2D polytope
figNum = 20006;
titleString = sprintf('TEST case: Non-convex 2D polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has a vertical wall
vertices = [0 0; 3 0; 5 5; 7 0; 10 0; 5 10; 0 5; 0 0];
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));

[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(iscell(sphereRadii));
assert(iscell(definingBoundaries));

% Check lengths
Nverticies = length(vertices(:,1));
assert(length(sphereRadii)   == Nverticies);
assert(length(definingBoundaries) == Nverticies);

% Check lengths of all contents
for ith_vertex = 1:Nverticies
    assert(isscalar(sphereRadii{ith_vertex}(1,:)))
    assert(length(sphereRadii{ith_vertex}(:,1))==Nverticies-3)
    assert(isscalar(definingBoundaries{ith_vertex}(1,:)))
    assert(length(definingBoundaries{ith_vertex}(:,1))==Nverticies-3)

    % Make sure values are reasonable
    assert(~any(sphereRadii{ith_vertex}<=0)); % No negative radii
    assert(~all(isnan(sphereRadii{ith_vertex}))); % At least one hit

end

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

[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(iscell(sphereRadii));
assert(iscell(definingBoundaries));

% Check lengths
Nverticies = length(vertices(:,1));
assert(length(sphereRadii)   == Nverticies);
assert(length(definingBoundaries) == Nverticies);

% Check lengths of all contents
for ith_vertex = 1:Nverticies
    assert(isscalar(sphereRadii{ith_vertex}(1,:)))
    assert(length(sphereRadii{ith_vertex}(:,1))==Nverticies-3)
    assert(isscalar(definingBoundaries{ith_vertex}(1,:)))
    assert(length(definingBoundaries{ith_vertex}(:,1))==Nverticies-3)

    % Make sure values are reasonable
    assert(~any(sphereRadii{ith_vertex}<=0)); % No negative radii
    assert(~all(isnan(sphereRadii{ith_vertex}))); % At least one hit

end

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

[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(iscell(sphereRadii));
assert(iscell(definingBoundaries));

% Check lengths
Nverticies = length(vertices(:,1));
assert(length(sphereRadii)   == Nverticies);
assert(length(definingBoundaries) == Nverticies);

% Check lengths of all contents
for ith_vertex = 1:Nverticies
    assert(isscalar(sphereRadii{ith_vertex}(1,:)))
    assert(length(sphereRadii{ith_vertex}(:,1))==Nverticies-3)
    assert(isscalar(definingBoundaries{ith_vertex}(1,:)))
    assert(length(definingBoundaries{ith_vertex}(:,1))==Nverticies-3)

    % Make sure values are reasonable
    assert(~any(sphereRadii{ith_vertex}<=0)); % No negative radii
    assert(~all(isnan(sphereRadii{ith_vertex}))); % At least one hit

end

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

[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(iscell(sphereRadii));
assert(iscell(definingBoundaries));

% Check lengths
Nverticies = length(vertices(:,1));
assert(length(sphereRadii)   == Nverticies);
assert(length(definingBoundaries) == Nverticies);

% Check lengths of all contents
for ith_vertex = 1:Nverticies
    assert(isscalar(sphereRadii{ith_vertex}(1,:)))
    assert(length(sphereRadii{ith_vertex}(:,1))==Nverticies-3)
    assert(isscalar(definingBoundaries{ith_vertex}(1,:)))
    assert(length(definingBoundaries{ith_vertex}(:,1))==Nverticies-3)

    % Make sure values are reasonable
    assert(~any(sphereRadii{ith_vertex}<=0)); % No negative radii
    assert(~all(isnan(sphereRadii{ith_vertex}))); % At least one hit

end

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

% Enclosing 2D polytopes: a shape with a hole, given as a cell array of
% polytopes (20010)

%% TEST case: Rectangle with a rectangular hole
figNum = 20010;
titleString = sprintf('TEST case: Rectangle with a rectangular hole');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope is a rectangle embedded within a rectangle
clear vertices
vertices{1} = [0 0; 10 0; 10 5; 0 5; 0 0];
vertices{2} = flipud([4 1; 6 1; 6 4; 4 4; 4 1]);

[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));

[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (figNum));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types: one cell per polytope
assert(iscell(max_edge_cuts));
assert(iscell(sphereRadii));
assert(iscell(definingBoundaries));
assert(length(sphereRadii)==length(vertices));
assert(length(definingBoundaries)==length(vertices));

% Each vertex is tested against all 8 edges, except the 2 that meet there
NedgesTotal = 8;

% The smallest radius at each vertex, worked out by hand. A corner of the
% outer rectangle moves inward along a 45 degree line, and meets the nearer
% side of the hole (4 away, both moving) at a cut of 2. A corner of the hole
% moves outward, and meets the outer wall 1 above or below it at 0.5.
expectedSmallestRadius = [2; 0.5];

for ith_poly = 1:length(vertices)

    % Check lengths
    Nverticies = length(vertices{ith_poly}(:,1));
    assert(length(sphereRadii{ith_poly})   == Nverticies);
    assert(length(definingBoundaries{ith_poly}) == Nverticies);

    % Check lengths of all contents
    for ith_vertex = 1:Nverticies
        radiiThisVertex = sphereRadii{ith_poly}{ith_vertex};
        edgesThisVertex = definingBoundaries{ith_poly}{ith_vertex};
        assert(isequal(size(radiiThisVertex),[NedgesTotal-2 1]));
        assert(isequal(size(edgesThisVertex),[NedgesTotal-2 1]));

        % No edge is listed twice
        assert(length(unique(edgesThisVertex))==NedgesTotal-2);

        % Make sure values are reasonable
        assert(~any(radiiThisVertex<=0)); % No negative radii
        assert(abs(min(radiiThisVertex)-expectedSmallestRadius(ith_poly))<1E-10);

    end

end

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

% Both forms of the call (20011 to 20012)

%% TEST case: Old positional and new Name=Value calls give the same results
figNum = 20011;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% One polytope, and a cell array of two polytopes (a rectangle with a hole)
vertices = [5 4; 6 0; 10 0; 10 7; 8 8; 10 9; 10 15; 0 15; 0 0; 4 0; 5 4];
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
cellVertices = {[0 0; 10 0; 10 5; 0 5; 0 0], flipud([4 1; 6 1; 6 4; 4 4; 4 1])};
[cellNormals, cellProjections, cellCuts, cellNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(cellVertices,-1);
cellMaxEdgeCuts = fcn_VSkel_polytopeFindMaxEdgeCut(cellVertices, cellNormals, cellProjections, (-1));

% No optional input, fast mode, empty figure number, and a plot
[oldRadiiNone,  oldBoundsNone ] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts);
[oldRadiiFast,  oldBoundsFast ] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, -1);
[newRadiiFast,  newBoundsFast ] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, FigNum=-1);
[oldRadiiEmpty, oldBoundsEmpty] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, []);
[newRadiiEmpty, newBoundsEmpty] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, FigNum=[]);
[oldRadiiPlot,  oldBoundsPlot ] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, figNum);
[newRadiiPlot,  newBoundsPlot ] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, FigNum=figNum);
[oldRadiiCell,  oldBoundsCell ] = fcn_VSkel_polytopeFindEnclosedSpheres(cellVertices, cellNormals, cellProjections, cellCuts, cellNonConvex, cellMaxEdgeCuts, -1);
[newRadiiCell,  newBoundsCell ] = fcn_VSkel_polytopeFindEnclosedSpheres(cellVertices, cellNormals, cellProjections, cellCuts, cellNonConvex, cellMaxEdgeCuts, FigNum=-1);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Every output is the same both ways. The radii hold NaN where a vertex
% never meets an edge, so they are compared with isequaln (NaN equals NaN)
assert(isequaln(oldRadiiFast, newRadiiFast));
assert(isequal(oldBoundsFast, newBoundsFast));
assert(isequaln(oldRadiiEmpty, newRadiiEmpty));
assert(isequal(oldBoundsEmpty, newBoundsEmpty));
assert(isequaln(oldRadiiPlot, newRadiiPlot));
assert(isequal(oldBoundsPlot, newBoundsPlot));
assert(isequaln(oldRadiiNone, newRadiiFast));
assert(isequal(oldBoundsNone, newBoundsFast));
assert(isequaln(oldRadiiCell, newRadiiCell));
assert(isequal(oldBoundsCell, newBoundsCell));
assert(iscell(newRadiiCell) && length(newRadiiCell)==2);

% Make sure plot opened up: this case's figure has axes in it
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: An input given both ways is an error
figNum = 20012;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vertices = [0 0; 1 0; 1 1; 0 1; 0 0]*10;
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));

% The figure number given as fig_num and as FigNum at once
flagErrored = false;
try
    fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, -1, FigNum=-1);
catch
    flagErrored = true;
end
assert(flagErrored);

% Make sure no plot opened up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: 3D vertices are an error
% Only 2D is written: the input checks refuse 3 columns (VSkel:badInput),
% and in fast mode, where the checks are skipped, the function itself does
% (VSkel:only2D)
figNum = 20013;
titleString = sprintf('TEST case: 3D vertices are an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A closed triangle in 3D (four rows, the first repeated), with vectors of
% the right sizes (their values do not matter here)
vertices3D = [0 0 0; 1 0 0; 0 1 0; 0 0 0];
vectors3D = zeros(4,3);
flagErrored = false;
try
    fcn_VSkel_polytopeFindEnclosedSpheres(vertices3D, vectors3D, vectors3D, vectors3D, false(4,1), ones(4,1), FigNum=[]);
catch ME
    flagErrored = true;
    assert(any(strcmp(ME.identifier, {'VSkel:badInput','VSkel:only2D'}))); % the input check, or the function if checks are off
end
assert(flagErrored);

% Fast mode: no input checks, so the function's own refusal is reached
flagErrored = false;
try
    fcn_VSkel_polytopeFindEnclosedSpheres(vertices3D, vectors3D, vectors3D, vectors3D, false(4,1), ones(4,1), FigNum=-1);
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

[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(...
    vertices, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, FigNum=[]);

% Check variable types
assert(iscell(sphereRadii));
assert(iscell(definingBoundaries));

% Check lengths
Nverticies = length(vertices(:,1));
assert(length(sphereRadii)   == Nverticies);
assert(length(definingBoundaries) == Nverticies);

% Check lengths of all contents
for ith_vertex = 1:Nverticies
    assert(isscalar(sphereRadii{ith_vertex}(1,:)))
    assert(length(sphereRadii{ith_vertex}(:,1))==Nverticies-3)
    assert(isscalar(definingBoundaries{ith_vertex}(1,:)))
    assert(length(definingBoundaries{ith_vertex}(:,1))==Nverticies-3)

    % Make sure values are reasonable
    assert(~any(sphereRadii{ith_vertex}<=0)); % No negative radii
    assert(~all(isnan(sphereRadii{ith_vertex}))); % At least one hit

end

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

[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(...
    vertices, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, FigNum=-1);

% Check variable types
assert(iscell(sphereRadii));
assert(iscell(definingBoundaries));

% Check lengths
Nverticies = length(vertices(:,1));
assert(length(sphereRadii)   == Nverticies);
assert(length(definingBoundaries) == Nverticies);

% Check lengths of all contents
for ith_vertex = 1:Nverticies
    assert(isscalar(sphereRadii{ith_vertex}(1,:)))
    assert(length(sphereRadii{ith_vertex}(:,1))==Nverticies-3)
    assert(isscalar(definingBoundaries{ith_vertex}(1,:)))
    assert(length(definingBoundaries{ith_vertex}(:,1))==Nverticies-3)

    % Make sure values are reasonable
    assert(~any(sphereRadii{ith_vertex}<=0)); % No negative radii
    assert(~all(isnan(sphereRadii{ith_vertex}))); % At least one hit

end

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

% Normal mode
tic;
for ith_test = 1:Niterations
    [sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(...
        vertices, unit_normal_vectors, unit_vertex_projection_vectors, ...
        vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, ([]));
end
slow_method = toc;

% Fast mode, figNum=-1
tic;
for ith_test = 1:Niterations
    [sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(...
        vertices, unit_normal_vectors, unit_vertex_projection_vectors, ...
        vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (-1));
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

%% BUG case 90001: nothing is printed unless debugging (VertexSkeleton W009)
% The table comparing the two methods printed on every call, fast mode
% included.
figNum = 90001;
titleString = sprintf('BUG case 90001: nothing is printed unless debugging');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 2 0; 1 2; 0 1; 0 0]*5;
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (-1));
printedNormal = evalc('fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, []);');
printedFast   = evalc('fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, -1);');
assert(isempty(printedNormal));
assert(isempty(printedFast));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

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
