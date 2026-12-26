% script_test_fcn_VSkel_polytopeFindVertexSkeleton.m
% tests fcn_VSkel_polytopeFindVertexSkeleton.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2022_02_15 by Sean Brennan
% - first written by S. Brennan
%
% 2025_04_29 by Sean Brennan
% - updated main script for VSkel library implementation
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - added BUG cases 90001 and 90002: shapes that split in several places,
%   % with the cut distances worked out by hand, and the area left at each
%   % cut checked against MATLAB's polybuffer (VertexSkeleton B009, B013)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, D019): DEMO,
%   % TEST, FAST, BUG and fail sections; 5-digit figure numbers; plots
%   % checked in the case's own figure, not gcf
%   % * Demonstration case 1 (old figure 9001) is DEMO 10001
%   % * TEST cases, in the old order: line segments (old 1001 to 1003) are
%   %   % 20001 to 20003; symmetric shapes (old 2001 to 2004) are 20004 to
%   %   % 20007; asymmetric convex shapes (old 3001, 3002) are 20008 and
%   %   % 20009; non-convex shapes (old 4001 to 4005) are 20010 to 20014;
%   %   % the enclosing case (old 5001) is 20015. BUG case 90002's comment
%   %   % now names 20013 and 20014 in place of old cases 4004 and 4005
%   % * The fast mode cases (old 9901 to 9903) are FAST 80001 to 80003
%   % * BUG cases 90001 and 90002 keep their numbers, inputs and checks;
%   %   % they now have the standard first lines (figure number, title)
%   % * The "nested cuts" plots of three cases all drew into figure 4747;
%   %   % each now draws into its own figure (the case's number plus 1000)
%   %   % with explicit handles
%   % * No case is dropped; the speed loops mark their unused outputs for
%   %   % the Code Analyzer
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function takes Name=Value options (VertexSkeleton W006, D020): the
%   % DEMO case and FAST cases 80001 and 80002 use FigNum=...; new TEST
%   % cases 20016 (the old positional and new Name=Value calls give the
%   % same results) and 20017 (giving the figure number both ways is an
%   % error)
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the skeleton's pieces are now Vertices, Faces and
%   % vector_direction_of_unit_cut (VertexSkeleton W010, Q025 A, D016):
%   % the field checks of every case read Vertices (the debugging fields
%   % keep one row more, for the closed loop); the nested-cut plots and
%   % BUG case 90002's areas chain the faces into loops with
%   % fcn_VSkel_polytopeLoopsFromFaces; BUG case 90001 also checks that
%   % the last piece is a point (one vertex, no edge); new TEST case 20018
%   % checks the output form
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - shapes with holes (VertexSkeleton W010 part 2, D015, D016):
%   % * TEST case 20015 is now the ring of the design's section 2, with its
%   %   % cut distances and pieces worked out by hand; the old "enclosing"
%   %   % case (a counter-clockwise rectangle inside another) is an error
%   %   % now (Q023 A): it moved to the fail conditions, and TEST case 20020
%   %   % checks the error
%   % * new TEST case 20019: shapes with holes, the area left at each cut
%   %   % against polybuffer (as BUG case 90002)
%   % * new TEST case 20021: a hole that crosses the outline is cleaned up,
%   %   % with the warning VSkel:holeNotInside (Q026 A)
%   % * new TEST case 20022: every shape of fcn_VSkel_loadTestShape with
%   %   % holes (or needing the clean-up), and 10 random shapes with
%   %   % holes, against polybuffer
%   % * new BUG cases 90003 (a repeated vertex and a clockwise loop,
%   %   % B021, Q036 A) and 90004 (tolerances that scale with the shape,
%   %   % B022, B023, Q037 A), with shapes from fcn_VSkel_loadTestShape
%   % * new local functions fcn_INTERNAL_signedArea and
%   %   % fcn_INTERNAL_polyshapeFromLoops
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new BUG case 90005: the skeleton is the true wavefront; where it and a
%   % single polybuffer call differ, polybuffer in small steps agrees with
%   % the skeleton (VertexSkeleton B025, B027, W029; Sean's scaling test)
% - new TEST cases 20023 (against erosion by a disk: polybuffer with round
%   % corners, exact for convex shapes and off by the known corner area
%   % otherwise) and 20024 (against an eroded image of pixels)
%   % (VertexSkeleton W014, holes design section 5)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST cases for lines no test ran (coverage, VertexSkeleton W014):
%   % 20025 (an empty cell array is an error) and 20026 (a ring moves
%   % inward while a separate square shrinks to a point, worked out by hand)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new BUG cases 90006 (almost symmetric shapes looped forever or gave
%   % points outside the shape) and 90007 (the same with holes)
%   % (VertexSkeleton B037, found by MapGenClassLibrary)
% - TEST case 20024 keeps the pixels exactly on the cut line, which rounding
%   % decided before
% - new local functions fcn_INTERNAL_turnAndRound and
%   % fcn_INTERNAL_checkAgainstExact
% - new TEST case 20027: the flatCut output (VertexSkeleton Q178 A)
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TEST 20028 and 20029: the skeleton that keeps each vertex's next landing
%   % between events is the same as the one that does not (VertexSkeleton W054)
% - BUG case 90008: rooms with pillars that meet each other first (VertexSkeleton B043)
% - BUG case 90009: almost symmetric stars (VertexSkeleton B039)
% - BUG case 90010: almost symmetric plus shapes (VertexSkeleton B045)
% - BUG case 90011: rooms found again with corners moved (VertexSkeleton B046)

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

%% DEMO case: Vertex skeleton of a shape with a slanted wall
figNum = 10001;
titleString = sprintf('DEMO case: Vertex skeleton of a shape with a slanted wall');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: its corners in order, one row per corner, columns x and y,
% with the first corner repeated at the end to close it
vertices = [0 0; 10 0; 5 10; 0 5; 0 0];

% The call, exactly as you would type it:
%   vertices - the corners of the shape, defined above
%   FigNum   - the figure to plot into (leave it out for no plot)
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1); %#ok<*ISCL>
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

% Make a plot of nested cuts, in a second figure
if 1==1
    nestedHandle = figure(figNum+1000); clf(nestedHandle);
    nestedAxes = axes(nestedHandle);
    grid(nestedAxes,'on');
    grid(nestedAxes,'minor');
    hold(nestedAxes,'on');
    axis(nestedAxes,'equal');

    for cut = 0:0.5:cut_distance(end)

        % Find the shape that is less than or equal to the cut
        shape_index = find(cut_distance<=cut,1,'last');

        % Grab vertices to start from, cut to start from
        starting_vertices = vertexSkeleton(shape_index).polytope(1).Vertices;
        new_projection_vectors = vertexSkeleton(shape_index).polytope(1).vector_direction_of_unit_cut;
        starting_cut      = cut_distance(shape_index);

        % Calculate projection distance
        projection_distance = cut - starting_cut;

        % Determine final vertices, chained by the faces into a closed
        % loop for plotting
        final_vertices = starting_vertices + new_projection_vectors*projection_distance;
        final_loops = fcn_VSkel_polytopeLoopsFromFaces(final_vertices, vertexSkeleton(shape_index).polytope(1).Faces, FigNum=-1);
        final_vertices = vertcat(final_loops{:});

        % Plot results
        plot(nestedAxes,final_vertices(:,1),final_vertices(:,2),'.-','Linewidth',2,'Markersize',20);
    end
end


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

% Basic testing examples: line segments

%% TEST case: Three point test, horizontal line segment
figNum = 20001;
titleString = sprintf('TEST case: Three point test, horizontal line segment');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 2 0; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Three point test, vertical line segment
figNum = 20002;
titleString = sprintf('TEST case: Three point test, vertical line segment');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 0 2; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Three point test, arbitrary line segment
figNum = 20003;
titleString = sprintf('TEST case: Three point test, arbitrary line segment');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [-1 2; 3 4; -1 2];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

% Basic testing examples: symmetric 2D polytopes

%% TEST case: Symmetric tall triangle
figNum = 20004;
titleString = sprintf('TEST case: Symmetric tall triangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 10 0; 5 10; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Square - will have 2 nested solutions
figNum = 20005;
titleString = sprintf('TEST case: Square - will have 2 nested solutions');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 10 0; 10 10; 0 10; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Wide rectangle
figNum = 20006;
titleString = sprintf('TEST case: Wide rectangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 10 0; 10 5; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Tall rectangle
figNum = 20007;
titleString = sprintf('TEST case: Tall rectangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 0.5 0; 0.5 1; 0 1; 0 0]*10;
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

% Basic testing examples: asymmetric 2D convex polytopes

%% TEST case: Goofy polytope
figNum = 20008;
titleString = sprintf('TEST case: Goofy polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 10 0; 5 15; 4 17; 1 13; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Random polytope
figNum = 20009;
titleString = sprintf('TEST case: Random polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

rng(1); % Set the random number generator

% Set up polytopes
load('testData_fcn_VSkel_plotPolytopes.mat','polytopes','polytopes2');

% Pick a random polytope
Npolys = length(polytopes);
rand_poly = 1+floor(rand*Npolys);
shrinker = polytopes(rand_poly);
vertices = shrinker.vertices;

[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

% Make a plot of nested cuts, in a second figure
if 1==1
    nestedHandle = figure(figNum+1000); clf(nestedHandle);
    nestedAxes = axes(nestedHandle);
    C = colororder(nestedHandle);
    Ncolors = length(C(:,1));

    grid(nestedAxes,'on');
    grid(nestedAxes,'minor');
    hold(nestedAxes,'on');
    axis(nestedAxes,'equal');

    edge_cut_step = 0.002;
    for cut = edge_cut_step:edge_cut_step:(shrinker.max_radius+edge_cut_step)

        % Find the shape that is less than or equal to the cut
        shape_index = find(cut_distance<=cut,1,'last');

        % Grab vertices to start from, cut to start from
        starting_vertices = vertexSkeleton(shape_index).polytope(1).Vertices;
        new_projection_vectors = vertexSkeleton(shape_index).polytope(1).vector_direction_of_unit_cut;
        starting_cut      = cut_distance(shape_index);

        % Calculate projection distance
        projection_distance = cut - starting_cut;

        % Determine final vertices, chained by the faces into a closed
        % loop for plotting
        final_vertices = starting_vertices + new_projection_vectors*projection_distance;
        final_loops = fcn_VSkel_polytopeLoopsFromFaces(final_vertices, vertexSkeleton(shape_index).polytope(1).Faces, FigNum=-1);
        final_vertices = vertcat(final_loops{:});

        % Find the plotting color

        current_cut_color_index = mod(shape_index-1,Ncolors)+1;
        current_cut_base_color = C(current_cut_color_index,:);
        if 1 == 0
            % Blend colors?
            next_color_index = mod(shape_index,Ncolors)+1;
            next_cut_base_color    = C(next_color_index,:);

            next_cut_index    = min(shape_index+1,length(cut_distance(:,1)));
            next_cut = cut_distance(next_cut_index);

            percent_mix = projection_distance/(next_cut-starting_cut);
            if percent_mix>1
                percent_mix = 1;
            end

            current_color = current_cut_base_color*(1-percent_mix) + next_cut_base_color*(percent_mix);
        else
            current_color = current_cut_base_color;
        end

        % Plot results
        plot(nestedAxes,final_vertices(:,1),final_vertices(:,2),'.-','Linewidth',2,'Markersize',20, 'Color',current_color);
    end
end

% Basic testing examples: asymmetric 2D non-convex polytopes

%% TEST case: Non-convex 2D polytope
figNum = 20010;
titleString = sprintf('TEST case: Non-convex 2D polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has a vertical wall
vertices = [0 0; 3 0; 5 5; 7 0; 10 0; 5 10; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

% Make a plot of nested cuts, in a second figure
if 1==1
    nestedHandle = figure(figNum+1000); clf(nestedHandle);
    nestedAxes = axes(nestedHandle);
    C = colororder(nestedHandle);
    Ncolors = length(C(:,1));

    grid(nestedAxes,'on');
    grid(nestedAxes,'minor');
    hold(nestedAxes,'on');
    axis(nestedAxes,'equal');

    edge_cut_step = 0.05;
    for cut = 0:edge_cut_step:cut_distance(end)

        % Find the shape that is less than or equal to the cut
        shape_index = find(cut_distance<=cut,1,'last');

        Npolys = length(vertexSkeleton(shape_index).polytope);
        for ith_polytope = 1:Npolys
            % Grab vertices to start from, cut to start from
            starting_vertices = vertexSkeleton(shape_index).polytope(ith_polytope).Vertices;
            new_projection_vectors = vertexSkeleton(shape_index).polytope(ith_polytope).vector_direction_of_unit_cut;
            starting_cut      = cut_distance(shape_index);

            % Calculate projection distance
            projection_distance = cut - starting_cut;

            % Determine final vertices, chained by the faces into a
            % closed loop for plotting
            final_vertices = starting_vertices + new_projection_vectors*projection_distance;
            final_loops = fcn_VSkel_polytopeLoopsFromFaces(final_vertices, vertexSkeleton(shape_index).polytope(ith_polytope).Faces, FigNum=-1);
            final_vertices = vertcat(final_loops{:});

            % Find the plotting color

            current_cut_color_index = mod(shape_index-1,Ncolors)+1;
            current_cut_base_color = C(current_cut_color_index,:);
            if 1 == 0
                % Blend colors?
                next_color_index = mod(shape_index,Ncolors)+1;
                next_cut_base_color    = C(next_color_index,:);

                next_cut_index    = min(shape_index+1,length(cut_distance(:,1)));
                next_cut = cut_distance(next_cut_index);

                percent_mix = projection_distance/(next_cut-starting_cut);
                if percent_mix>1
                    percent_mix = 1;
                end

                current_color = current_cut_base_color*(1-percent_mix) + next_cut_base_color*(percent_mix);
            else
                current_color = current_cut_base_color;
            end

            % Plot results
            plot(nestedAxes,final_vertices(:,1),final_vertices(:,2),'-','Linewidth',2,'Markersize',20, 'Color',current_color);
        end
    end
end

%% TEST case: Hard non-convex 2D polytope
figNum = 20011;
titleString = sprintf('TEST case: Hard non-convex 2D polytope');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has a vertical wall
vertices = [0 0; 5 0; 6 4; 7 0; 10 0; 10 10; 4 10; 4 5; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Symmetric non-convex vertices
figNum = 20012;
titleString = sprintf('TEST case: Symmetric non-convex vertices');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has two nonconvex vertices facing each other
vertices = [5 4; 6 0; 10 0; 10 10; 6 10; 5 6; 4 10; 0 10; 0 0; 4 0; 5 4];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Non-symmetric non-convex vertices, straight right wall
figNum = 20013;
titleString = sprintf('TEST case: Non-symmetric non-convex vertices, straight right wall');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has two nonconvex vertices facing each other
vertices = [5 4; 6 0; 10 0; 10 7; 8 8; 10 9; 10 15; 0 15; 0 0; 4 0; 5 4];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: Non-symmetric non-convex vertices, slanted top corner
figNum = 20014;
titleString = sprintf('TEST case: Non-symmetric non-convex vertices, slanted top corner');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% this polytope has two nonconvex vertices facing each other
vertices = [5 4; 6 0; 10 0; 10 7; 8 8; 10 9; 15 15; 0 15; 0 0; 4 0; 5 4];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

% Basic testing examples: shapes with holes (VertexSkeleton W010)

%% TEST case: A ring, the 10 x 5 rectangle with a hole (design section 2)
% (This case replaces the old "enclosing" case, a counter-clockwise
% rectangle inside another, which is now an error: see TEST case 20020 and
% the fail conditions; Q023 A.)
% Worked out by hand: the hole runs from 4 to 6 in x and from 1 to 4 in y,
% clockwise. Its corners move outward 1 in x and 1 in y per unit of cut, so
% at a cut of 0.5 all four land on the bottom and top walls at once (a join
% and a split at the same cut). What is left: two 3 x 4 rectangles, from
% 0.5 to 3.5 and from 6.5 to 9.5 in x, and 0.5 to 4.5 in y, and two line
% segments of length 3 where the hole's bottom and top walls met the outer
% walls (as the neck of BUG case 90001 leaves a line). The rectangles become
% lines of length 1 at 0.5 + 1.5 = 2, and points at 2 + 0.5 = 2.5; the two
% line segments become points at 0.5 + 1.5 = 2.
figNum = 20015;
titleString = sprintf('TEST case: A ring, the 10 x 5 rectangle with a hole (design section 2)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear vertices
vertices{1} = [0 0; 10 0; 10 5; 0 5; 0 0];   % outer loop, counter-clockwise
vertices{2} = [4 1; 4 4; 6 4; 6 1; 4 1];     % hole, clockwise
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));
assert(length(vertexSkeleton)==length(cut_distance));

% The cut distances, worked out by hand
assert(isequal(size(cut_distance),[4 1]));
assert(max(abs(cut_distance - [0; 0.5; 2; 2.5]))<1E-10);

% Depth 1: one piece, the outer loop and the hole: 8 vertices, 8 edges
assert(length(vertexSkeleton(1).polytope)==1);
firstPiece = vertexSkeleton(1).polytope(1);
assert(isequal(firstPiece.Vertices, [0 0; 10 0; 10 5; 0 5; 4 1; 4 4; 6 4; 6 1]));
assert(isequal(firstPiece.Faces, [1 2; 2 3; 3 4; 4 1; 5 6; 6 7; 7 8; 8 5]));
assert(max(abs(firstPiece.vector_direction_of_unit_cut - [1 1; -1 1; -1 -1; 1 -1; -1 -1; -1 1; 1 1; 1 -1]),[],'all')<1E-10);

% Depth 2: two 3 x 4 rectangles without holes, and two line segments
piecesWithArea = [];
for ith_polytope = 1:length(vertexSkeleton(2).polytope)
    piece = vertexSkeleton(2).polytope(ith_polytope);
    if size(piece.Vertices,1)>2
        piecesWithArea = [piecesWithArea; ith_polytope]; %#ok<AGROW>
    end
end
assert(length(piecesWithArea)==2);
assert(length(vertexSkeleton(2).polytope)==4);
leftEdges = zeros(2,1);
for ith_piece = 1:2
    piece = vertexSkeleton(2).polytope(piecesWithArea(ith_piece));
    pieceLoops = fcn_VSkel_polytopeLoopsFromFaces(piece.Vertices, piece.Faces, FigNum=-1);
    assert(numel(pieceLoops)==1);  % no hole left
    assert(size(piece.Vertices,1)==4);
    assert(abs(fcn_INTERNAL_signedArea(piece, 0) - 12)<1E-10);
    assert(max(abs([min(piece.Vertices(:,2)) max(piece.Vertices(:,2))] - [0.5 4.5]))<1E-10);
    assert(abs(max(piece.Vertices(:,1)) - min(piece.Vertices(:,1)) - 3)<1E-10);
    leftEdges(ith_piece) = min(piece.Vertices(:,1));
end
assert(max(abs(sort(leftEdges) - [0.5; 6.5]))<1E-10);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

% Calling forms: the older positional form and the Name=Value form

%% TEST case: Old positional and new Name=Value calls give the same results
figNum = 20016;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% A shape that splits, so the skeleton has several depths and pieces
vertices = [0 0; 3 0; 5 5; 7 0; 10 0; 5 10; 0 5; 0 0];

% Without the optional input
[cutOld, skeletonOld] = fcn_VSkel_polytopeFindVertexSkeleton(vertices);
[cutNew, skeletonNew] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=[]);
assert(isequal(cutOld,cutNew));
assert(isequal(skeletonOld,skeletonNew));

% Empty figure number, both forms
[cutOld, skeletonOld] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, []);
assert(isequal(cutOld,cutNew));
assert(isequal(skeletonOld,skeletonNew));

% Fast mode, both forms
[cutOld, skeletonOld] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, -1);
[cutNew, skeletonNew] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
assert(isequal(cutOld,cutNew));
assert(isequal(skeletonOld,skeletonNew));

% With a figure, both forms
[cutOld, skeletonOld] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, figNum);
[cutNew, skeletonNew] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=figNum);
assert(isequal(cutOld,cutNew));
assert(isequal(skeletonOld,skeletonNew));

sgtitle(figHandle, titleString, 'Interpreter','none');

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: An input given both ways is an error
figNum = 20017;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 10 0; 5 10; 0 5; 0 0];

% The figure number given both as the positional fig_num and as FigNum
flagErrored = false;
try
    fcn_VSkel_polytopeFindVertexSkeleton(vertices, figNum, FigNum=figNum);
catch
    flagErrored = true;
end
assert(flagErrored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% The output form: vertices and faces

%% TEST case: Each piece is given as Vertices, Faces and cut vectors
figNum = 20018;
titleString = sprintf('TEST case: Each piece is given as Vertices, Faces and cut vectors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A shape that splits, then shrinks to points (Q025 A, D016)
vertices = [0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);

% The old lower-case vertices field is gone, so old code fails loudly
assert(~isfield(vertexSkeleton(1).polytope,'vertices'));

% The first depth is the shape given: each vertex once, edges in order
firstPiece = vertexSkeleton(1).polytope(1);
assert(isequal(firstPiece.Vertices, vertices(1:end-1,:)));
assert(isequal(firstPiece.Faces, [(1:12)' [2:12 1]']));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        piece = vertexSkeleton(ith_depth).polytope(ith_polytope);

        % One cut vector per vertex; Faces name rows of Vertices
        assert(isequal(size(piece.vector_direction_of_unit_cut), size(piece.Vertices)));
        assert(size(piece.Faces,2)==2);
        assert(all(piece.Faces(:)>=1 & piece.Faces(:)<=size(piece.Vertices,1)));

        % A point has no edge; anything else has one edge per vertex
        if size(piece.Vertices,1)==1
            assert(isempty(piece.Faces));
        else
            assert(size(piece.Faces,1)==size(piece.Vertices,1));
        end

        % The faces chain into closed loops, and back to the same faces
        pieceLoops = fcn_VSkel_polytopeLoopsFromFaces(piece.Vertices, piece.Faces);
        [verticesAgain, facesAgain] = fcn_VSkel_polytopeFacesFromLoops(pieceLoops);
        assert(isequal(verticesAgain, piece.Vertices));
        assert(isequal(facesAgain, piece.Faces));
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Shapes with holes (VertexSkeleton W010)

%% TEST case: Shapes with holes, the area left at each cut against polybuffer
% As BUG case 90002, for shapes with holes (design section 4.1): at 3 cuts
% between each pair of cut distances, the area of all pieces (the signed
% area of their edges, so holes count as negative) must equal the area
% MATLAB's polybuffer leaves, with mitered corners.
figNum = 20019;
titleString = sprintf('TEST case: Shapes with holes, the area left at each cut against polybuffer');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Each shape: its name, then its loops (closed): the outer loop
% counter-clockwise first, then the holes, clockwise
shapesWithHoles = {
    'ring (design section 2)',     {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]};
    'hole off center',             {[0 0; 12 0; 12 7; 0 7; 0 0], [4 1; 4 2.5; 7 2.5; 7 1; 4 1]};
    'two holes',                   {[0 0; 14 0; 14 6; 0 6; 0 0], [3 2; 3 4; 5 4; 5 2; 3 2], [8 1.5; 8 4; 11 4; 11 1.5; 8 1.5]};
    'hole in an L',                {[0 0; 10 0; 10 4; 4 4; 4 10; 0 10; 0 0], [1.5 1; 1.5 2.5; 3 2.5; 3 1; 1.5 1]};
    'hole with a sharp corner',    {[0 0; 10 0; 10 6; 0 6; 0 0], [4 2; 5 4.5; 6 2; 4 2]};
    'diamond hole, tip to a wall', {[0 0; 10 0; 10 8; 0 8; 0 0], [5 1; 3 4; 5 7.5; 7 4; 5 1]}};

for ith_shape = 1:length(shapesWithHoles(:,1))
    theseLoops = shapesWithHoles{ith_shape,2};
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(theseLoops,-1);
    assert(length(vertexSkeleton)==length(cut_distance));
    assert(length(cut_distance)>=2);

    % The shape, as a polyshape: the outer loop minus the holes
    shapeToBuffer = fcn_INTERNAL_polyshapeFromLoops(theseLoops);

    % Test 3 cuts between each pair of cut distances
    for ith_depth = 1:length(cut_distance)-1
        for fraction = [0.1 0.5 0.9]
            cutSinceDepth = fraction*(cut_distance(ith_depth+1)-cut_distance(ith_depth));

            % Add up the signed areas of all pieces of this depth
            areaSkeleton = 0;
            for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
                areaSkeleton = areaSkeleton + fcn_INTERNAL_signedArea(vertexSkeleton(ith_depth).polytope(ith_polytope), cutSinceDepth);
            end

            areaPolybuffer = area(polybuffer(shapeToBuffer,-(cut_distance(ith_depth)+cutSinceDepth),'JointType','miter','MiterLimit',50));
            assert(abs(areaSkeleton-areaPolybuffer)<1E-5, ...
                'Shape "%s", depth %.0d: area %.6f, polybuffer gives %.6f', ...
                shapesWithHoles{ith_shape,1}, ith_depth, areaSkeleton, areaPolybuffer);
        end
    end

    % At the end, nothing is left with area
    areaAtEnd = 0;
    for ith_polytope = 1:length(vertexSkeleton(end).polytope)
        areaAtEnd = areaAtEnd + fcn_INTERNAL_signedArea(vertexSkeleton(end).polytope(ith_polytope), 0);
    end
    assert(abs(areaAtEnd)<1E-8);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A counter-clockwise loop inside another is an error (Q023 A)
figNum = 20020;
titleString = sprintf('TEST case: A counter-clockwise loop inside another is an error (Q023 A)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The old "enclosing" case: the inner rectangle runs counter-clockwise, so
% it is not a hole (holes run clockwise)
clear vertices
vertices{1} = [0 0; 10 0; 10 5; 0 5; 0 0];
vertices{2} = [2 2; 8 2; 8 3; 2 3; 2 2];
errorIdentifier = '';
errorMessage = '';
try
    fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
catch thisError
    errorIdentifier = thisError.identifier;
    errorMessage = thisError.message;
end
assert(strcmp(errorIdentifier,'VSkel:holeWrongDirection'));
assert(contains(errorMessage,'clockwise'));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A hole that crosses the outline is cleaned up, with a warning (Q026 A)
figNum = 20021;
titleString = sprintf('TEST case: A hole that crosses the outline is cleaned up, with a warning (Q026 A)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A cutaway: the "hole" crosses the bottom wall, so it is really a notch
clear vertices
vertices{1} = [0 0; 10 0; 10 6; 0 6; 0 0];
vertices{2} = [4 -1; 4 3; 6 3; 6 -1; 4 -1];
lastwarn('');
warningState = warning('off','VSkel:holeNotInside'); % keep the test output clean
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
[~, warningIdentifier] = lastwarn;
warning(warningState);
assert(strcmp(warningIdentifier,'VSkel:holeNotInside'));

% The shape is now a U: one loop, no hole, area 60 - 2*3 = 54
firstPiece = vertexSkeleton(1).polytope(1);
assert(length(vertexSkeleton(1).polytope)==1);
assert(numel(fcn_VSkel_polytopeLoopsFromFaces(firstPiece.Vertices, firstPiece.Faces, FigNum=-1))==1);
assert(abs(fcn_INTERNAL_signedArea(firstPiece, 0) - 54)<1E-10);

% The area left at each cut agrees with polybuffer
shapeToBuffer = fcn_INTERNAL_polyshapeFromLoops(vertices);
for ith_depth = 1:length(cut_distance)-1
    cutSinceDepth = 0.5*(cut_distance(ith_depth+1)-cut_distance(ith_depth));
    areaSkeleton = 0;
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        areaSkeleton = areaSkeleton + fcn_INTERNAL_signedArea(vertexSkeleton(ith_depth).polytope(ith_polytope), cutSinceDepth);
    end
    areaPolybuffer = area(polybuffer(shapeToBuffer,-(cut_distance(ith_depth)+cutSinceDepth),'JointType','miter','MiterLimit',50));
    assert(abs(areaSkeleton-areaPolybuffer)<1E-5);
end

% Ordinary inputs give no such warning
lastwarn('');
fcn_VSkel_polytopeFindVertexSkeleton({[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]}, FigNum=-1);
[~, warningIdentifier] = lastwarn;
assert(~strcmp(warningIdentifier,'VSkel:holeNotInside'));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Every test shape with holes, and random ones, against polybuffer
% The shapes of fcn_VSkel_loadTestShape that have holes or need the
% clean-up, and random shapes with holes (seeds 1 to 10): the area left at
% 3 cuts between each pair of cut distances must equal polybuffer's
figNum = 20022;
titleString = sprintf('TEST case: Every test shape with holes, and random ones, against polybuffer');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[shapeNames, shapeInfos] = fcn_VSkel_loadTestShape('list');
shapesToRun = shapeNames([shapeInfos.HasHoles] | [shapeInfos.IsCleanupCase]);
shapesToRun = [shapesToRun(:), num2cell(ones(numel(shapesToRun),1))];
shapesToRun = [shapesToRun; repmat({'random with holes'},10,1), num2cell((1:10)')];

warningState = warning('off','VSkel:holeNotInside'); % some shapes need the clean-up
for ith_shape = 1:length(shapesToRun(:,1))
    theseLoops = fcn_VSkel_loadTestShape(shapesToRun{ith_shape,1}, Seed=shapesToRun{ith_shape,2}, FigNum=-1);
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(theseLoops,-1);
    shapeToBuffer = fcn_INTERNAL_polyshapeFromLoops(theseLoops);
    for ith_depth = 1:length(cut_distance)-1
        for fraction = [0.1 0.5 0.9]
            cutSinceDepth = fraction*(cut_distance(ith_depth+1)-cut_distance(ith_depth));
            areaSkeleton = 0;
            for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
                areaSkeleton = areaSkeleton + fcn_INTERNAL_signedArea(vertexSkeleton(ith_depth).polytope(ith_polytope), cutSinceDepth);
            end
            areaPolybuffer = area(polybuffer(shapeToBuffer,-(cut_distance(ith_depth)+cutSinceDepth),'JointType','miter','MiterLimit',50));
            assert(abs(areaSkeleton-areaPolybuffer)<1E-5, ...
                'Shape "%s" (seed %.0f), depth %.0d: area %.6f, polybuffer gives %.6f', ...
                shapesToRun{ith_shape,1}, shapesToRun{ith_shape,2}, ith_depth, areaSkeleton, areaPolybuffer);
        end
    end
end
warning(warningState);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Against erosion by a disk (polybuffer with round corners)
% An outside check (holes design, section 5 item 2; W014). Eroding a shape
% by a disk of radius c keeps every point at least c from every wall: for
% a convex shape that is exactly the skeleton's shape at a cut of c (the
% walls simply move in). For a non-convex shape, before its first event,
% erosion rounds each inward corner instead of keeping it sharp, so it
% keeps a known extra area at each one: c^2*(tan(b) - b), with b = (the
% corner's inside angle - 180 degrees)/2, in radians. polybuffer with round
% corners computes the erosion exactly (its arcs drawn as short segments).
figNum = 20023;
titleString = sprintf('TEST case: Against erosion by a disk (polybuffer with round corners)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Convex shapes: the same area at every cut
for seed = 1:10
    theseLoops = fcn_VSkel_loadTestShape('random convex', Seed=seed, FigNum=-1);
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(theseLoops, FigNum=-1);
    shapeToBuffer = fcn_INTERNAL_polyshapeFromLoops(theseLoops);
    for thisCut = [0.2 0.5 0.8]*cut_distance(end)
        thisDepth = find(cut_distance <= thisCut, 1, 'last');
        areaSkeleton = 0;
        for ith_polytope = 1:length(vertexSkeleton(thisDepth).polytope)
            areaSkeleton = areaSkeleton + fcn_INTERNAL_signedArea(vertexSkeleton(thisDepth).polytope(ith_polytope), thisCut - cut_distance(thisDepth));
        end
        areaRound = area(polybuffer(shapeToBuffer, -thisCut, 'JointType','round'));
        assert(abs(areaSkeleton - areaRound) < 1E-6*max(1,area(shapeToBuffer)), 'Random convex seed %.0f at cut %.4f: skeleton %.8f, round polybuffer %.8f', seed, thisCut, areaSkeleton, areaRound);
    end
end

% Non-convex shapes, before their first event: the erosion's extra area
% is the sum over inward corners of c^2*(tan(b) - b)
for shapeName = {'L shape', 'showcase floor plan'}
    if strcmp(shapeName{1}, 'L shape')
        theseLoops = {[0 0; 4 0; 4 1.5; 1.5 1.5; 1.5 3; 0 3; 0 0]};
    else
        theseLoops = fcn_VSkel_loadTestShape(shapeName{1}, FigNum=-1);
    end
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(theseLoops, FigNum=-1);
    shapeToBuffer = fcn_INTERNAL_polyshapeFromLoops(theseLoops);
    corners = theseLoops{1}(1:end-1,:);
    edgeIn = corners - corners([end 1:end-1],:);
    edgeOut = corners([2:end 1],:) - corners;
    turn = atan2(edgeIn(:,1).*edgeOut(:,2) - edgeIn(:,2).*edgeOut(:,1), sum(edgeIn.*edgeOut,2)); % left turn > 0 (counter-clockwise loop)
    halfExcess = -turn(turn < 0)/2; % b for each inward corner: inside angle 180 + 2b degrees
    for thisCut = [0.3 0.6]*cut_distance(2)
        areaSkeleton = 0;
        for ith_polytope = 1:length(vertexSkeleton(1).polytope)
            areaSkeleton = areaSkeleton + fcn_INTERNAL_signedArea(vertexSkeleton(1).polytope(ith_polytope), thisCut);
        end
        areaRound = area(polybuffer(shapeToBuffer, -thisCut, 'JointType','round'));
        expectedExtra = sum(thisCut^2*(tan(halfExcess) - halfExcess));
        assert(abs((areaRound - areaSkeleton) - expectedExtra) < 0.01*expectedExtra + 1E-7, ...
            '%s at cut %.4f: erosion keeps %.3e more than the skeleton; expected %.3e', shapeName{1}, thisCut, areaRound - areaSkeleton, expectedExtra);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Against an eroded image (pixels), which checks the round polybuffer
% The other outside check (holes design, section 5 item 1; W014; Sean,
% 2026-12-13: "treat the polytope essentially as an image ... a numerical
% method and inexact. But it does give outside validation"). The shape is
% drawn on a grid of 1 cm pixels; a pixel is kept at cut c if its center is
% inside the shape and at least c from every wall (computed directly, no
% toolbox). Its area must match polybuffer's round erosion to within one
% pixel's width along the outline, and every point of the skeleton's shape
% must be kept (the skeleton cuts at least as much as the erosion).
figNum = 20024;
titleString = sprintf('TEST case: Against an eroded image (pixels), which checks the round polybuffer');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

pixelSize = 0.01;
for shapeName = {'L shape', 'square'}
    if strcmp(shapeName{1}, 'L shape')
        thisLoop = [0 0; 4 0; 4 1.5; 1.5 1.5; 1.5 3; 0 3; 0 0];
    else
        thisLoop = [0 0; 2 0; 2 2; 0 2; 0 0];
    end
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(thisLoop, FigNum=-1);
    thisCut = 0.5*cut_distance(2);
    [xGrid, yGrid] = meshgrid(min(thisLoop(:,1))+pixelSize/2:pixelSize:max(thisLoop(:,1)), min(thisLoop(:,2))+pixelSize/2:pixelSize:max(thisLoop(:,2)));
    flagKept = inpolygon(xGrid, yGrid, thisLoop(:,1), thisLoop(:,2));
    for ith_wall = 1:size(thisLoop,1)-1
        wallStart = thisLoop(ith_wall,:);
        wallVector = thisLoop(ith_wall+1,:) - wallStart;
        along = max(0, min(1, ((xGrid - wallStart(1))*wallVector(1) + (yGrid - wallStart(2))*wallVector(2))/sum(wallVector.^2)));
        distanceToWall = hypot(xGrid - wallStart(1) - along*wallVector(1), yGrid - wallStart(2) - along*wallVector(2));
        % (some pixel centers are exactly on the cut line; 1e-12 keeps them,
        % whichever way rounding goes)
        flagKept = flagKept & distanceToWall >= thisCut - 1E-12;
    end
    areaImage = sum(flagKept(:))*pixelSize^2;
    roundShape = polybuffer(polyshape(thisLoop(1:end-1,:)), -thisCut, 'JointType','round');
    assert(abs(areaImage - area(roundShape)) < perimeter(roundShape)*pixelSize, ...
        '%s: eroded image %.5f, round polybuffer %.5f', shapeName{1}, areaImage, area(roundShape));
    % The skeleton's shape lies inside the eroded image: its pixels are all kept
    movedCorners = vertexSkeleton(1).polytope(1).Vertices + vertexSkeleton(1).polytope(1).vector_direction_of_unit_cut*thisCut;
    flagInSkeleton = inpolygon(xGrid, yGrid, movedCorners(:,1), movedCorners(:,2));
    assert(~any(flagInSkeleton(:) & ~flagKept(:)), '%s: a pixel of the skeleton''s shape is not in the eroded image', shapeName{1});
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: An empty cell array is an error
figNum = 20025;
titleString = sprintf('TEST case: An empty cell array is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

flagErrored = false;
try
    fcn_VSkel_polytopeFindVertexSkeleton({}, FigNum=[]);
catch ME
    flagErrored = true;
    assert(contains(ME.message, 'empty cell array'));
end
assert(flagErrored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The cut at which the shape is flat (Q178 A)
figNum = 20027;
titleString = sprintf('TEST case: The cut at which the shape is flat (Q178 A)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% By hand: a 2 x 1 box is a line at 0.5 and a point at 1; a square is a point
% at once; the ring's rooms are lines at 2 and points at 2.5; the 4 x 4 rooms
% are points at 2, while the neck's line goes on to 3; a line segment is flat
% from the start
flatCases = {
    [0 0; 2 0; 2 1; 0 1; 0 0], 0.5, 1;
    [0 0; 2 0; 2 2; 0 2; 0 0], 1, 1;
    {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]}, 2, 2.5;
    [0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4; 0 0], 2, 3;
    [0 0; 1 0; 0 0], 0, 0.5};
for ith_case = 1:size(flatCases,1)
    [cut_distance, ~, flatCut] = fcn_VSkel_polytopeFindVertexSkeleton(flatCases{ith_case,1}, FigNum=-1);
    assert(abs(flatCut - flatCases{ith_case,2})<1E-10, 'Case %.0f: flat at %.6f', ith_case, flatCut);
    assert(abs(cut_distance(end) - flatCases{ith_case,3})<1E-10);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A ring moves inward while a separate square shrinks to a point
% Worked out by hand (VertexSkeleton W014). Two pieces: a 10 x 10 square
% with a 4 x 4 hole in its middle (walls 3 thick), and a separate 1 x 1
% square at x = 20. The small square shrinks to its middle, (20.5, 0.5), at
% a cut of 0.5. At that cut the ring has no event of its own (it has one
% at 1.5, when its walls meet), so it simply moves inward by 0.5: its
% outer loop to the square from 0.5 to 9.5, its hole to the square from
% 2.5 to 7.5.
figNum = 20026;
titleString = sprintf('TEST case: A ring moves inward while a separate square shrinks to a point');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

clear vertices
vertices{1} = [0 0; 10 0; 10 10; 0 10; 0 0];       % outer loop, counter-clockwise
vertices{2} = [3 3; 3 7; 7 7; 7 3; 3 3];           % its hole, clockwise
vertices{3} = [20 0; 21 0; 21 1; 20 1; 20 0];      % a separate square
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=[]);

% The first two cuts: the start, and the small square's point
assert(max(abs(cut_distance(1:2) - [0; 0.5]))<1E-10);

% Depth 2: the ring, moved in by 0.5 (8 vertices: outer loop and hole),
% and the small square's point
expectedRing = sortrows([0.5 0.5; 9.5 0.5; 9.5 9.5; 0.5 9.5; 2.5 2.5; 2.5 7.5; 7.5 7.5; 7.5 2.5]);
flagFoundRing = false;
flagFoundPoint = false;
for ith_polytope = 1:length(vertexSkeleton(2).polytope)
    pieceVertices = vertexSkeleton(2).polytope(ith_polytope).Vertices;
    if size(pieceVertices,1)==8
        flagFoundRing = max(abs(sortrows(pieceVertices) - expectedRing),[],'all')<1E-10;
    elseif max(abs(pieceVertices - [20.5 0.5]),[],'all')<1E-10
        flagFoundPoint = true;
    end
end
assert(flagFoundRing);
assert(flagFoundPoint);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% TEST case: Keeping each vertex's next landing gives the same skeleton (W054)
figNum = 20028;
titleString = sprintf('TEST case: Keeping each vertex''s next landing gives the same skeleton (W054)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% ReuseHitsFrom=0: every piece keeps, from event to event, where each vertex
% lands next, and works out only what changed. ReuseHitsFrom=inf: everything
% is worked out at every event. Every test shape, holes included, must give
% the same events, pieces and places both ways
warningState = warning('off','all'); % shapes that need cleaning up warn; tested elsewhere
shapeNames = cellstr(fcn_VSkel_loadTestShape('list'));
Nchecked = 0;
for ith_shape = 1:numel(shapeNames)
    loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
    [cutsKept, skeletonKept] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1, ReuseHitsFrom=0);
    [cutsAll, skeletonAll] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1, ReuseHitsFrom=inf);
    fcn_INTERNAL_checkSameSkeleton(cutsKept, skeletonKept, cutsAll, skeletonAll);
    Nchecked = Nchecked + 1;
end
warning(warningState);
fprintf(1,'   %.0f shapes checked\n',Nchecked);
assert(Nchecked>=60);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A detailed outline, with and without holes, both ways (W054)
figNum = 20029;
titleString = sprintf('TEST case: A detailed outline, with and without holes, both ways (W054)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Larger than the default limit, so this is what a user gets
rng(20029);
Ncorners = 160;
angles = (0:Ncorners-1)'*2*pi/Ncorners;
radii = 10*(1 + 0.2*sin(3*angles) + 0.1*(rand(Ncorners,1)-0.5));
outline = radii.*[cos(angles) sin(angles)];
outline = [outline; outline(1,:)];
hole = flipud([1 1; 3 1.2; 2.8 3; 0.9 2.7; 1 1]);
for flagHole = [false true]
    if flagHole
        loops = {outline; hole; hole - [4 4]};
    else
        loops = outline;
    end
    [cutsDefault, skeletonDefault] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
    [cutsAll, skeletonAll] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1, ReuseHitsFrom=inf);
    fcn_INTERNAL_checkSameSkeleton(cutsDefault, skeletonDefault, cutsAll, skeletonAll);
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

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 10 0; 5 10; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=[]);

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

vertices = [0 0; 10 0; 5 10; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);

% Check variable types
assert(isnumeric(cut_distance));
assert(isstruct(vertexSkeleton));

% Check variable sizes
assert(length(vertexSkeleton)==length(cut_distance));

for ith_depth = 1:length(cut_distance)
    for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
        Nvertices = length(vertexSkeleton(ith_depth).polytope(ith_polytope).Vertices(:,1));
        NloopRows = Nvertices + 1; % the debugging fields use the closed loop (first vertex repeated)
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).vector_direction_of_unit_cut(:,1))==Nvertices);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).unit_vertex_projection_vectors(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).flag_vertexIsNonConvex(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).intersection_points(:,1))==NloopRows);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).min_cut(:,1))==1);
        assert(length(vertexSkeleton(ith_depth).polytope(ith_polytope).indices_repeated(:,1))==length(vertexSkeleton(ith_depth).polytope(ith_polytope).boundaryEngagedAtMinCut(:,1)));

    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 20;

vertices = [0 0; 10 0; 5 10; 0 5; 0 0];

% Normal mode
tic;
for ith_test = 1:Niterations
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,[]); %#ok<ASGLU>
end
slow_method = toc;

% Fast mode, figNum=-1
tic;
for ith_test = 1:Niterations
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,-1); %#ok<ASGLU>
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
% Cases that once failed, kept so the bug cannot come back unseen.

% close all;

%% BUG case 90001: two rooms joined by a neck (VertexSkeleton B009, B013)
% The shape splits in several places at the same cut distance. This used to
% end in "Too many vertices encountered". Worked out by hand: the neck is 1
% wide, so it closes at a cut of 0.5; the rooms are 4 by 4, so they close at
% 2; what is left of the neck is a line of length 5 from (3.5,2) to
% (8.5,2), whose ends move at speed 1, so it closes at 0.5 + 2.5 = 3.
figNum = 90001;
titleString = sprintf('BUG case: two rooms joined by a neck (VertexSkeleton B009, B013)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

vertices = [0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

assert(isequal(size(cut_distance),[4 1]));
assert(max(abs(cut_distance - [0; 0.5; 2; 3]))<1E-10);

% Number of polytopes at each depth: the shape; 2 rooms and the neck; the
% same with the rooms shrunk to points; the neck's end point
assert(length(vertexSkeleton(1).polytope)==1);
assert(length(vertexSkeleton(2).polytope)==3);
assert(length(vertexSkeleton(3).polytope)==3);
assert(length(vertexSkeleton(4).polytope)==1);
assert(max(abs(vertexSkeleton(4).polytope(1).Vertices(1,:) - [6 2]))<1E-10);
assert(isequal(size(vertexSkeleton(4).polytope(1).Vertices),[1 2]));  % a point: one vertex,
assert(isequal(size(vertexSkeleton(4).polytope(1).Faces),[0 2]));     % and no edge

% Make sure the plot was drawn in this figure (found by its number, not by
% gcf, which can move in hidden runs)
fh = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(findall(fh,'Type','quiver')));

%% BUG case 90002: the area left at each cut, against polybuffer (VertexSkeleton B009, B013)
% polybuffer is MATLAB's own function for moving all walls of a shape
% inward. The skeleton's polytopes must leave the same area at any cut.
% (The shapes of TEST cases 20013 and 20014 are not in this list: there a sharp
% inward tip hits a wall, and polybuffer lets the tip go on through it,
% while a skeleton splits there. So their areas differ on purpose.)
figNum = 90002;
titleString = sprintf('BUG case: the area left at each cut, against polybuffer (VertexSkeleton B009, B013)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

shapesToTest = {
    'rectangle',                 [0 0; 10 0; 10 5; 0 5];
    'one tip',                   [0 0; 3 0; 5 5; 7 0; 10 0; 5 10; 0 5];
    'two tips that meet',        [5 4; 6 0; 10 0; 10 10; 6 10; 5 6; 4 10; 0 10; 0 0; 4 0];
    'two rooms',                 [0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4];
    'two rooms, start at neck',  [4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4; 0 0; 4 0];
    'two rooms, neck off center',[0 0; 4 0; 4 1; 8 1; 8 0; 13 0; 13 5; 8 5; 8 2; 4 2; 4 4; 0 4];
    'two rooms, one flat wall',  [0 0; 12 0; 12 4; 8 4; 8 1; 4 1; 4 4; 0 4];
    'three rooms',               [0 0; 4 0; 5 3; 6 0; 10 0; 11 3; 12 0; 16 0; 16 5; 0 5];
    'L, equal widths',           [0 0; 4 0; 4 1; 1 1; 1 4; 0 4];
    'L, unequal widths',         [0 0; 6 0; 6 1; 2 1; 2 5; 0 5];
    'T',                         [0 0; 6 0; 6 1; 3.5 1; 3.5 5; 2.5 5; 2.5 1; 0 1];
    'plus',                      [1 0; 2 0; 2 1; 3 1; 3 2; 2 2; 2 3; 1 3; 1 2; 0 2; 0 1; 1 1];
    'comb, three teeth',         [0 0; 9 0; 9 5; 8 5; 8 2; 5 2; 5 5; 4 5; 4 2; 1 2; 1 5; 0 5];
    'star, four tips inward',    [0 0; 5 3; 10 0; 7 5; 10 10; 5 7; 0 10; 3 5];
    'U',                         [0 0; 6 0; 6 5; 4 5; 4 2; 2 2; 2 5; 0 5]};

for ith_shape = 1:length(shapesToTest(:,1))
    openVertices = shapesToTest{ith_shape,2};
    vertices = [openVertices; openVertices(1,:)];
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices,-1);
    assert(length(vertexSkeleton)==length(cut_distance));

    % Test 3 cuts between each pair of cut distances
    for ith_depth = 1:length(cut_distance)-1
        for fraction = [0.1 0.5 0.9]
            cutSinceDepth = fraction*(cut_distance(ith_depth+1)-cut_distance(ith_depth));

            % Add up the areas of all polytopes of this depth
            areaSkeleton = 0;
            for ith_polytope = 1:length(vertexSkeleton(ith_depth).polytope)
                thisPolytope = vertexSkeleton(ith_depth).polytope(ith_polytope);
                if length(thisPolytope.Vertices(:,1))>2 % points and line segments have no area
                    movedVertices = thisPolytope.Vertices + thisPolytope.vector_direction_of_unit_cut*cutSinceDepth;
                    movedLoops = fcn_VSkel_polytopeLoopsFromFaces(movedVertices, thisPolytope.Faces, FigNum=-1);
                    for ith_loop = 1:numel(movedLoops)
                        areaSkeleton = areaSkeleton + polyarea(movedLoops{ith_loop}(:,1),movedLoops{ith_loop}(:,2));
                    end
                end
            end

            areaPolybuffer = area(polybuffer(polyshape(openVertices),-(cut_distance(ith_depth)+cutSinceDepth),'JointType','miter','MiterLimit',50));
            assert(abs(areaSkeleton-areaPolybuffer)<1E-5, ...
                'Shape "%s", depth %.0d: area %.6f, polybuffer gives %.6f', ...
                shapesToTest{ith_shape,1}, ith_depth, areaSkeleton, areaPolybuffer);
        end
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG case 90003: a repeated vertex, and a loop given clockwise (VertexSkeleton B021, Q036 A)
% Both used to stop with "Input matrix must not contain NaN or Inf
% values" (in rank). The repeated vertex is now dropped, and the clockwise
% loop turned counter-clockwise with a warning, so both give the cuts of
% the shape without the fault, worked out by hand in
% fcn_VSkel_loadTestShape ('square, one corner cut': 3 and 5)
figNum = 90003;
titleString = sprintf('BUG case: a repeated vertex, and a loop given clockwise (VertexSkeleton B021, Q036 A)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

warningState = warning('off','VSkel:loopClockwise'); % keep the test output clean
for shapeName = {'repeated vertex','clockwise input','square, one corner cut'}
    [theseLoops, shapeInfo] = fcn_VSkel_loadTestShape(shapeName{1}, FigNum=-1);
    lastwarn('');
    cut_distance = fcn_VSkel_polytopeFindVertexSkeleton(theseLoops{1}, FigNum=-1);
    [~, warningIdentifier] = lastwarn;
    assert(isequal(size(cut_distance),size(shapeInfo.ExpectedCuts)), 'Shape "%s": %s', shapeName{1}, mat2str(cut_distance'));
    assert(max(abs(cut_distance - shapeInfo.ExpectedCuts))<1E-10, 'Shape "%s": %s', shapeName{1}, mat2str(cut_distance'));
    assert(strcmp(warningIdentifier,'VSkel:loopClockwise')==strcmp(shapeName{1},'clockwise input'));
end
warning(warningState);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG case 90004: tolerances that grow and shrink with the shape (VertexSkeleton B022, B023, Q037 A)
% Two events are one when their cuts differ by at most 1e-10 times the
% shape's size. The two rooms scaled by 1e-6 lost their last event with a
% fixed tolerance of 1E-8 (B022); scaled by 1e5 they must also keep all
% four cuts. Two rooms of size about 12 whose events are 1e-9 apart: these
% stay one event, as Sean expects for a shape this size (B023).
figNum = 90004;
titleString = sprintf('BUG case: tolerances that grow and shrink with the shape (VertexSkeleton B022, B023, Q037 A)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

for shapeName = {'small coordinates, scaled','large coordinates, scaled','large coordinates, shifted'}
    [theseLoops, shapeInfo] = fcn_VSkel_loadTestShape(shapeName{1}, FigNum=-1);
    cut_distance = fcn_VSkel_polytopeFindVertexSkeleton(theseLoops{1}, FigNum=-1);
    assert(isequal(size(cut_distance),size(shapeInfo.ExpectedCuts)), 'Shape "%s": %s', shapeName{1}, mat2str(cut_distance'));
    assert(max(abs(cut_distance - shapeInfo.ExpectedCuts))<=1E-9*max(shapeInfo.ExpectedCuts), 'Shape "%s": %s', shapeName{1}, mat2str(cut_distance'));
end

theseLoops = fcn_VSkel_loadTestShape('two rooms, 1e-9 apart', FigNum=-1);
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(theseLoops{1}, FigNum=-1);
assert(isequal(size(cut_distance),[4 1]));
assert(max(abs(cut_distance - [0; 0.5; 2; 3]))<1E-8);

% The same pieces as the two rooms of BUG case 90001: at depth 3, the two
% rooms' points and the neck's line
assert(isequal(arrayfun(@(onePiece) size(onePiece.Vertices,1), vertexSkeleton(3).polytope), [1 2 1]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG case 90005: the skeleton is the true wavefront; one polybuffer call is not (VertexSkeleton B025, B027, W029)
% On some bushes, the skeleton's shape at a cut and a single mitered
% polybuffer call differ by up to 2e-3 m^2, and the skeleton finds a split
% polybuffer misses. Sean's scaling test (2026-12-15) showed the skeleton
% exact at any scale (1e-14). The skeleton's offset is a wavefront:
% offsetting by a, then by b, equals offsetting by a + b. A single
% polybuffer call offsets every wall at once and merges the overlaps, so a
% region that survives only step by step is lost. Polybuffer applied in
% many small steps agrees with the skeleton, so the skeleton is right.
% Scaled by 1000, where polybuffer's own rounding is smallest.
figNum = 90005;
titleString = sprintf('BUG case: the skeleton is the true wavefront; one polybuffer call is not (VertexSkeleton B025, B027, W029)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

scaleUp = 1000;
theseLoops = fcn_VSkel_loadTestShape('random bush', Seed=4, FigNum=-1);
bushOutline = theseLoops{1}*scaleUp;
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(bushOutline, FigNum=-1);
worstOneStep = 0;
worstSteps = 0;
for thisCut = linspace(0.01, 0.99, 25)*cut_distance(end)
    thisDepth = find(cut_distance <= thisCut, 1, 'last');
    skeletonArea = 0;
    for ith_piece = 1:numel(vertexSkeleton(thisDepth).polytope)
        skeletonArea = skeletonArea + fcn_INTERNAL_signedArea(vertexSkeleton(thisDepth).polytope(ith_piece), thisCut - cut_distance(thisDepth));
    end
    oneStepShape = polybuffer(polyshape(bushOutline(1:end-1,:)), -thisCut, 'JointType','miter','MiterLimit',1000);
    stepShape = polyshape(bushOutline(1:end-1,:));
    for ith_step = 1:20
        stepShape = polybuffer(stepShape, -thisCut/20, 'JointType','miter','MiterLimit',1000);
    end
    worstOneStep = max(worstOneStep, abs(skeletonArea - area(oneStepShape))/scaleUp^2);
    worstSteps = max(worstSteps, abs(skeletonArea - area(stepShape))/scaleUp^2);
end
% In 20 steps polybuffer agrees with the skeleton (measured 8.8e-10 m^2);
% in one step it does not (measured up to 2.1e-3 m^2 over 50 cuts)
assert(worstSteps < 1E-8);
assert(worstOneStep > 1E-4);

% Seed 3: a tiny piece (3.8e-6 m^2) pinches off at 0.426766 m and is gone
% 0.23 mm later; polybuffer in 400 steps of about 1 mm sees it too
theseLoops = fcn_VSkel_loadTestShape('random bush', Seed=3, FigNum=-1);
bushOutline = theseLoops{1}*scaleUp;
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(bushOutline, FigNum=-1);
splitDepth = find(abs(cut_distance/scaleUp - 0.426766) < 1E-6);
assert(isscalar(splitDepth));
assert(isequal(sort(arrayfun(@(onePiece) size(onePiece.Vertices,1), vertexSkeleton(splitDepth).polytope)), [3 10]));
stepShape = polyshape(bushOutline(1:end-1,:));
for ith_step = 1:400
    stepShape = polybuffer(stepShape, -0.4268*scaleUp/400, 'JointType','miter','MiterLimit',1000);
end
assert(stepShape.NumRegions==2);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG case 90006: almost symmetric shapes looped forever or left the shape (VertexSkeleton B037)
% A symmetric shape, turned and with its corners rounded to a few decimals,
% has events that are almost, but not quite, at the same cut, and leaves
% slivers about as wide as the rounding. Their numbers were lost, and the
% main loop never ended, or points came out far outside the shape. Each
% result is checked against the exact shape: no point outside the shape, the
% same area left at each cut, and no later end.
figNum = 90006;
titleString = sprintf('BUG case: almost symmetric shapes looped forever or left the shape (VertexSkeleton B037)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The shape MapGenClassLibrary reported: an L turned by 0.2 radians. Both
% arms are 1 wide, so their walls meet at a cut of 0.5
vertices = [0 0;1.960133 0.397339;1.761464 1.377405;0.781397 1.178736;0.582728 2.158802;-0.397339 1.960133;0 0];
cut_distance = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
assert(abs(cut_distance(2)-0.5)<1E-5);
assert(all(isfinite(cut_distance)) && all(diff(cut_distance)>0));
assert(cut_distance(end)<=1+1E-5); % the exact L ends at 1: 0.5, then half of a line of length 1

shapesToTest = {
    'L, equal widths', [0 0; 2 0; 2 1; 1 1; 1 2; 0 2; 0 0];
    'plus',            [1 0; 2 0; 2 1; 3 1; 3 2; 2 2; 2 3; 1 3; 1 2; 0 2; 0 1; 1 1; 1 0];
    'T',               [0 0; 6 0; 6 1; 3.5 1; 3.5 5; 2.5 5; 2.5 1; 0 1; 0 0];
    'two rooms',       [0 0; 4 0; 4 1.5; 8 1.5; 8 0; 12 0; 12 4; 8 4; 8 2.5; 4 2.5; 4 4; 0 4; 0 0];
    'U',               [0 0; 6 0; 6 5; 4 5; 4 2; 2 2; 2 5; 0 5; 0 0]};
for ith_shape = 1:size(shapesToTest,1)
    for decimals = [6 7 8 9]
        for turnAngle = 0.0123 + (0:2:8)*pi/18
            turnedLoops = fcn_INTERNAL_turnAndRound(shapesToTest(ith_shape,2), turnAngle, decimals);
            fcn_INTERNAL_checkAgainstExact(shapesToTest(ith_shape,2), turnedLoops, decimals, ...
                sprintf('%s, %.0f decimals, turned by %.4f',shapesToTest{ith_shape,1},decimals,turnAngle));
        end
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG case 90007: almost symmetric shapes with holes (VertexSkeleton B037)
% As BUG case 90006, for the 10 x 5 rectangle with a hole, and a rectangle
% with two holes. The second also stopped with VSkel:holeWithoutOuter, when a
% hole came within the rounding of the wall beside it.
figNum = 90007;
titleString = sprintf('BUG case: almost symmetric shapes with holes (VertexSkeleton B037)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

shapesToTest = {
    'one hole',  {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]};
    'two holes', {[0 0; 12 0; 12 6; 0 6; 0 0], [2 2; 2 4; 4 4; 4 2; 2 2], [8 2; 8 4; 10 4; 10 2; 8 2]}};
for ith_shape = 1:size(shapesToTest,1)
    for decimals = [5 6 7 8 9]
        for turnAngle = 0.0123 + (0:3)*pi/18
            turnedLoops = fcn_INTERNAL_turnAndRound(shapesToTest{ith_shape,2}, turnAngle, decimals);
            fcn_INTERNAL_checkAgainstExact(shapesToTest{ith_shape,2}, turnedLoops, decimals, ...
                sprintf('%s, %.0f decimals, turned by %.4f',shapesToTest{ith_shape,1},decimals,turnAngle));
        end
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG case 90008: rooms with pillars that meet each other first (VertexSkeleton B043)
figNum = 90008;
titleString = sprintf('BUG case 90008: rooms with pillars that meet each other first (VertexSkeleton B043)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Four 2 x 2 pillars, 6 apart, in a 30 x 30 room, worked by hand. This stopped
% with VSkel:holeWithoutOuter. At a cut of 3 the pillars, grown to 8 x 8, meet
% and fill the 16 x 16 square from (3,3) to (19,19). At a cut of 4 that square
% is 18 x 18 and the room 22 x 22, so 22^2 - 18^2 = 160 is left. The walkway
% around it is 10 wide, so it closes at a cut of 5
pillar = flipud([6 6; 8 6; 8 8; 6 8; 6 6]);
loops = {[-4 -4; 26 -4; 26 26; -4 26; -4 -4]; pillar; pillar + [8 0]; pillar + [0 8]; pillar + [8 8]};
[cut_distance, vertexSkeleton, flatCut] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
assert(abs(flatCut - 5) < 1E-9);
assert(any(abs(cut_distance - 3) < 1E-9));
assert(abs(fcn_INTERNAL_areaAtCut(cut_distance, vertexSkeleton, 4) - 160) < 1E-9);

% Random rooms with 2 to 9 rectangular pillars. A rectangle grown by a cut is a
% larger rectangle, so the area left can be found another way: the room shrunk
% by the cut, less all the grown rectangles
rng(90008);
for ith_room = 1:60
    spacing = 6 + randi(4);
    [columns, rows] = meshgrid(1:randi([2 3]), 1:randi([1 3]));
    lowCorners = spacing*[columns(:) rows(:)] + randi([-1 1],numel(rows),2);
    pillarSizes = randi(3,numel(rows),2);
    roomLow = min(lowCorners,[],1) - randi([2 12]);
    roomHigh = max(lowCorners + pillarSizes,[],1) + randi([2 12]);
    loops = {fcn_INTERNAL_rectangle(roomLow, roomHigh)};
    for ith_pillar = 1:numel(rows)
        loops{end+1,1} = flipud(fcn_INTERNAL_rectangle(lowCorners(ith_pillar,:), lowCorners(ith_pillar,:) + pillarSizes(ith_pillar,:))); %#ok<SAGROW>
    end
    [cut_distance, vertexSkeleton, flatCut] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
    for thisCut = flatCut*[0.1 0.35 0.6 0.85 0.97]
        cornersLeft = fcn_INTERNAL_rectangle(roomLow + thisCut, roomHigh - thisCut);
        areaLeft = polyshape(cornersLeft(1:4,:));
        for ith_pillar = 1:numel(rows)
            grownPillar = fcn_INTERNAL_rectangle(lowCorners(ith_pillar,:) - thisCut, lowCorners(ith_pillar,:) + pillarSizes(ith_pillar,:) + thisCut);
            areaLeft = subtract(areaLeft, polyshape(grownPillar(1:4,:)));
        end
        assert(abs(fcn_INTERNAL_areaAtCut(cut_distance, vertexSkeleton, thisCut) - area(areaLeft)) < 1E-6);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG case 90009: almost symmetric stars, and rooms with diamonds (VertexSkeleton B039)
figNum = 90009;
titleString = sprintf('BUG case 90009: almost symmetric stars (VertexSkeleton B039)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Stars whose corners are off by up to 1e-9. Their inward corners all meet in
% the middle to within rounding, and some stopped with VSkel:noNextEvent. The
% exact star, without the errors, shows what must come out: the same cut at
% which no area is left, and the same area on the way
rng(90009);
for ith_star = 1:120
    Npoints = 2*randi([3 8]);
    angles = (0:Npoints-1)'*2*pi/Npoints;
    radii = repmat([10; 4+4*rand], Npoints/2, 1);
    exactStar = radii.*[cos(angles) sin(angles)];
    almostStar = exactStar + 1E-9*rand(Npoints,2);
    [exactCuts, exactSkeleton, exactFlatCut] = fcn_VSkel_polytopeFindVertexSkeleton([exactStar; exactStar(1,:)], FigNum=-1);
    [almostCuts, almostSkeleton, almostFlatCut] = fcn_VSkel_polytopeFindVertexSkeleton([almostStar; almostStar(1,:)], FigNum=-1);
    assert(abs(almostFlatCut - exactFlatCut) < 1E-6);
    for thisCut = exactFlatCut*[0.3 0.6 0.9]
        assert(abs(fcn_INTERNAL_areaAtCut(almostCuts, almostSkeleton, thisCut) - fcn_INTERNAL_areaAtCut(exactCuts, exactSkeleton, thisCut)) < 1E-5);
    end
end

% Plus shapes: their four arms and the middle square all lose their width at
% one cut, and strips about 1e-9 wide are left
exactPlus = [1 0; 2 0; 2 1; 3 1; 3 2; 2 2; 2 3; 1 3; 1 2; 0 2; 0 1; 1 1]/3;
for ith_plus = 1:400
    turnAngle = 2*pi*rand;
    turnedPlus = exactPlus*[cos(turnAngle) sin(turnAngle); -sin(turnAngle) cos(turnAngle)];
    almostPlus = turnedPlus + 1E-9*(rand(12,2) - 0.5);
    [almostCuts, almostSkeleton, almostFlatCut] = fcn_VSkel_polytopeFindVertexSkeleton([almostPlus; almostPlus(1,:)], FigNum=-1);
    assert(abs(almostFlatCut - 1/6) < 1E-7);
    assert(abs(fcn_INTERNAL_areaAtCut(almostCuts, almostSkeleton, 0.1) - (5/9 - 0.4 + 0.04)) < 1E-7); % area - perimeter*cut + 4*cut^2
end

% Rooms with thin diamonds set round the middle, each corner off by about
% 1e-9. Their tips reach each other, and then the outer walls, at almost the
% same cut; some stopped with VSkel:noNextEvent
roomAngles = (0:8)'*2*pi/8;
room = 20*[cos(roomAngles) sin(roomAngles)];
room(end,:) = room(1,:);
for ith_room = 1:150
    Ndiamonds = randi([3 6]);
    halfWidth = 0.2 + rand;
    exactLoops = {room};
    almostLoops = {room};
    for ith_diamond = 1:Ndiamonds
        turnAngle = ith_diamond*2*pi/Ndiamonds;
        diamond = [4 0; 8 halfWidth; 12 0; 8 -halfWidth]*[cos(turnAngle) sin(turnAngle); -sin(turnAngle) cos(turnAngle)];
        almostDiamond = diamond + 1E-9*randn(4,2);
        exactLoops{end+1,1} = [diamond; diamond(1,:)]; %#ok<SAGROW>
        almostLoops{end+1,1} = [almostDiamond; almostDiamond(1,:)]; %#ok<SAGROW>
    end
    [exactCuts, exactSkeleton, exactFlatCut] = fcn_VSkel_polytopeFindVertexSkeleton(exactLoops, FigNum=-1);
    [almostCuts, almostSkeleton, almostFlatCut] = fcn_VSkel_polytopeFindVertexSkeleton(almostLoops, FigNum=-1);
    assert(abs(almostFlatCut - exactFlatCut) < 1E-5);
    for thisCut = exactFlatCut*[0.02 0.3 0.6 0.9]
        assert(abs(fcn_INTERNAL_areaAtCut(almostCuts, almostSkeleton, thisCut) - fcn_INTERNAL_areaAtCut(exactCuts, exactSkeleton, thisCut)) < 1E-4);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG case 90010: plus shapes that are almost symmetric (VertexSkeleton B045)
figNum = 90010;
titleString = sprintf('BUG case 90010: plus shapes that are almost symmetric (VertexSkeleton B045)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% About 1 in 400 plus shapes with corners off by 1e-9 to 1e-6 stopped with an
% error, or gave a flat cut up to 0.09 too large with no message. These seeds
% gave each kind: a needle's tip was put on a wall it had not reached yet;
% pieces narrower than their corners are known went on with crossed walls; and
% a needle's tip pulled two corners together that are not at one place
exactPlus = [1 0; 2 0; 2 1; 3 1; 3 2; 2 2; 2 3; 1 3; 1 2; 0 2; 0 1; 1 1]/3;
for thisSeed = [5 380 915 1136 2141 3495 3759 4924 5456 13459 13651 17713 18110 25349 25630 29343]
    rng(thisSeed,'twister');
    turnAngle = 2*pi*rand;
    errorSize = 10^(-9+3*rand);
    almostPlus = exactPlus*[cos(turnAngle) sin(turnAngle); -sin(turnAngle) cos(turnAngle)] + errorSize*(rand(12,2) - 0.5);
    [almostCuts, almostSkeleton, almostFlatCut] = fcn_VSkel_polytopeFindVertexSkeleton([almostPlus; almostPlus(1,:)], FigNum=-1);
    assert(abs(almostFlatCut - 1/6) < 10*errorSize);
    for thisCut = [0.05 0.1 0.15]
        assert(abs(fcn_INTERNAL_areaAtCut(almostCuts, almostSkeleton, thisCut) - (5/9 - 4*thisCut + 4*thisCut^2)) < 10*errorSize); % area - perimeter*cut + 4*cut^2
    end
end

% Rooms with diamonds whose tips almost meet in the middle: a corner was moved
% through a spike of another diamond, thinner than that move, and the area
% jumped by up to 1 percent at that event, or the function stopped. A tip that
% just misses the others runs on past them, so the exact room is no guide here;
% the area just before and just after every event must be the same
roomAngles = (0:7)'*2*pi/8;
for thisSeed = [4000370 4000453 4000545 4000813 4000903 4000940 4001008]
    rng(thisSeed,'twister');
    rand; % (one number not used, so that the seeds give the rooms that went wrong)
    errorSize = 40*10^(-13+10*rand);
    randi(7);
    Ndiamonds = randi([3 6]);
    halfWidth = 0.2 + rand;
    almostLoops = {20*[cos(roomAngles) sin(roomAngles)]};
    for ith_diamond = 1:Ndiamonds
        turnAngle = ith_diamond*2*pi/Ndiamonds;
        almostLoops{ith_diamond+1,1} = [4 0; 8 halfWidth; 12 0; 8 -halfWidth]*[cos(turnAngle) sin(turnAngle); -sin(turnAngle) cos(turnAngle)];
    end
    for ith_loop = 1:Ndiamonds+1
        almostLoops{ith_loop} = almostLoops{ith_loop} + errorSize*(rand(size(almostLoops{ith_loop})) - 0.5);
        almostLoops{ith_loop} = almostLoops{ith_loop}([1:end 1],:);
    end
    [roomCuts, roomSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(almostLoops, FigNum=-1);
    for ith_event = 1:length(roomCuts)-1
        cutUntilEvent = roomCuts(ith_event+1) - roomCuts(ith_event);
        areaBefore = sum(arrayfun(@(thisPiece) fcn_INTERNAL_signedArea(thisPiece, cutUntilEvent), roomSkeleton(ith_event).polytope));
        areaAfter  = sum(arrayfun(@(thisPiece) fcn_INTERNAL_signedArea(thisPiece, 0), roomSkeleton(ith_event+1).polytope));
        assert(abs(areaBefore - areaAfter) < 1E-4, 'Room of seed %.0f: the area jumps from %.6f to %.6f at event %.0f.', thisSeed, areaBefore, areaAfter, ith_event);
    end
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG case 90011: rooms that rounding spoils are found again (VertexSkeleton B046)
figNum = 90011;
titleString = sprintf('BUG case 90011: rooms that rounding spoils are found again (VertexSkeleton B046)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Rooms with thin diamonds whose tips all but meet at one point. The first three
% stopped with VSkel:holeWithoutOuter; the last lost area at one event, with no
% message. Each must now come out with its area kept, a warning, the same result
% every time, and the user's own random numbers left as they were
roomAngles = (0:7)'*2*pi/8;
oldWarnings = warning('off','VSkel:cornersMoved'); % (lastwarn still tells that it came)
for thisSeed = [5000145 5000337 8000045 8001580]
    rng(thisSeed,'twister');
    errorSize = 40*10^(-10+2*rand);
    Ndiamonds = randi([3 6]);
    halfWidth = 0.2 + rand;
    almostLoops = {20*[cos(roomAngles) sin(roomAngles)]};
    for ith_diamond = 1:Ndiamonds
        turnAngle = ith_diamond*2*pi/Ndiamonds;
        almostLoops{ith_diamond+1,1} = [4 0; 8 halfWidth; 12 0; 8 -halfWidth]*[cos(turnAngle) sin(turnAngle); -sin(turnAngle) cos(turnAngle)];
    end
    for ith_loop = 1:Ndiamonds+1
        almostLoops{ith_loop} = almostLoops{ith_loop} + errorSize*(rand(size(almostLoops{ith_loop})) - 0.5);
        almostLoops{ith_loop} = almostLoops{ith_loop}([1:end 1],:);
    end
    randomNumbersBefore = rng;
    lastwarn('','');
    [roomCuts, roomSkeleton, roomFlatCut] = fcn_VSkel_polytopeFindVertexSkeleton(almostLoops, FigNum=-1);
    [~, warningIdentifier] = lastwarn;
    assert(strcmp(warningIdentifier,'VSkel:cornersMoved'));
    assert(isequal(rng, randomNumbersBefore));
    [cutsAgain, skeletonAgain, flatCutAgain] = fcn_VSkel_polytopeFindVertexSkeleton(almostLoops, FigNum=-1);
    assert(isequaln({roomCuts, roomSkeleton, roomFlatCut}, {cutsAgain, skeletonAgain, flatCutAgain}));
    givenPoints = cell2mat(cellfun(@(thisLoop) thisLoop(1:end-1,:), almostLoops, 'UniformOutput', false));
    assert(max(abs(roomSkeleton(1).polytope(1).Vertices - givenPoints),[],'all') <= 1.0001E-9*40); % the room is 40 wide
    for ith_event = 1:length(roomCuts)-1
        cutUntilEvent = roomCuts(ith_event+1) - roomCuts(ith_event);
        areaBefore = sum(arrayfun(@(thisPiece) fcn_INTERNAL_signedArea(thisPiece, cutUntilEvent), roomSkeleton(ith_event).polytope));
        areaAfter  = sum(arrayfun(@(thisPiece) fcn_INTERNAL_signedArea(thisPiece, 0), roomSkeleton(ith_event+1).polytope));
        assert(abs(areaBefore - areaAfter) < 1E-4, 'Room of seed %.0f: the area jumps from %.6f to %.6f at event %.0f.', thisSeed, areaBefore, areaAfter, ith_event);
    end
end
warning(oldWarnings);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Fail conditions
if 1==0

    %% FAIL case: a counter-clockwise loop inside another (the old
    % "enclosing" case, old 5001 and TEST 20015): an error that says the
    % inner loop runs the wrong way for a hole (Q023 A; checked by TEST
    % case 20020)
    clear vertices
    vertices{1} = [0 0; 10 0; 10 5; 0 5; 0 0];
    vertices{2} = [2 2; 8 2; 8 3; 2 3; 2 2];
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices);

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

%% fcn_INTERNAL_checkSameSkeleton
function fcn_INTERNAL_checkSameSkeleton(cutsA, skeletonA, cutsB, skeletonB)
% Two skeletons of one shape are the same: the same events, pieces and faces,
% and every cut and place within 1e-9 of the shape's size
startCorners = vertcat(skeletonB(1).polytope.Vertices);
tolerance = 1E-9*max(max(startCorners,[],1) - min(startCorners,[],1));
assert(isequal(size(cutsA), size(cutsB)));
assert(max(abs(cutsA - cutsB)) <= tolerance);
for ith_depth = 1:numel(cutsB)
    piecesA = skeletonA(ith_depth).polytope;
    piecesB = skeletonB(ith_depth).polytope;
    assert(numel(piecesA)==numel(piecesB));
    for ith_piece = 1:numel(piecesB)
        assert(isequal(piecesA(ith_piece).Faces, piecesB(ith_piece).Faces));
        assert(isequal(size(piecesA(ith_piece).Vertices), size(piecesB(ith_piece).Vertices)));
        assert(max(max(abs(piecesA(ith_piece).Vertices - piecesB(ith_piece).Vertices))) <= tolerance);
    end
end
end % Ends fcn_INTERNAL_checkSameSkeleton

%% fcn_INTERNAL_rectangle
function corners = fcn_INTERNAL_rectangle(lowCorner, highCorner)
% A closed rectangle, counter-clockwise, from its low and high corners
corners = [lowCorner; highCorner(1) lowCorner(2); highCorner; lowCorner(1) highCorner(2); lowCorner];
end % Ends fcn_INTERNAL_rectangle

%% fcn_INTERNAL_turnAndRound
function turnedLoops = fcn_INTERNAL_turnAndRound(loops, turnAngle, decimals)
% Turns closed loops about the origin and rounds their corners, so that a
% symmetric shape is only almost symmetric
turnMatrix = [cos(turnAngle) sin(turnAngle); -sin(turnAngle) cos(turnAngle)];
turnedLoops = cellfun(@(thisLoop) round(thisLoop*turnMatrix, decimals), loops, 'UniformOutput', false);
end % Ends fcn_INTERNAL_turnAndRound

%% fcn_INTERNAL_checkAgainstExact
function fcn_INTERNAL_checkAgainstExact(exactLoops, turnedLoops, decimals, caseName)
% Checks the skeleton of a turned, rounded shape against the exact shape:
% every point inside the starting shape's box, the same area left at six cuts
% (within what the rounding of the corners can change), and no later end
[exactCuts, exactSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(exactLoops, FigNum=-1);
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(turnedLoops, FigNum=-1);
allPieces = [vertexSkeleton.polytope];
allSkeletonPoints = vertcat(allPieces.Vertices);
allCorners = vertcat(turnedLoops{:});
assert(all(isfinite(allSkeletonPoints),'all'), '%s: a skeleton point is not finite', caseName);
assert(all(allSkeletonPoints<=max(allCorners)+1E-6 & allSkeletonPoints>=min(allCorners)-1E-6,'all'), ...
    '%s: a skeleton point is outside the shape', caseName);
assert(cut_distance(end)<=exactCuts(end)+1E-3, '%s: ends at %.6f, the exact shape at %.6f', caseName, cut_distance(end), exactCuts(end));
for thisCut = [0.07 0.22 0.38 0.43 0.61 0.83]*exactCuts(end)
    exactArea = fcn_INTERNAL_areaAtCut(exactCuts, exactSkeleton, thisCut);
    turnedArea = fcn_INTERNAL_areaAtCut(cut_distance, vertexSkeleton, thisCut);
    assert(abs(turnedArea-exactArea)<=100*max(10^(-decimals),1E-8), ...
        '%s: area %.8f at cut %.4f, the exact shape has %.8f', caseName, turnedArea, thisCut, exactArea);
end
end % Ends fcn_INTERNAL_checkAgainstExact

%% fcn_INTERNAL_areaAtCut
function areaLeft = fcn_INTERNAL_areaAtCut(cut_distance, vertexSkeleton, thisCut)
% The area of all pieces of a skeleton at one cut (0 after its last cut)
areaLeft = 0;
if thisCut>=cut_distance(end)
    return
end
thisDepth = find(cut_distance<=thisCut,1,'last');
for ith_piece = 1:numel(vertexSkeleton(thisDepth).polytope)
    areaLeft = areaLeft + fcn_INTERNAL_signedArea(vertexSkeleton(thisDepth).polytope(ith_piece), thisCut - cut_distance(thisDepth));
end
end % Ends fcn_INTERNAL_areaAtCut

%% fcn_INTERNAL_signedArea
function pieceArea = fcn_INTERNAL_signedArea(piece, cutSinceDepth)
% The area of one piece of a vertex skeleton, after its vertices have
% moved by cutSinceDepth: half the sum, over its edges, of
% (x_start*y_end - x_end*y_start). Edges of outer loops (counter-clockwise)
% add area, edges of holes (clockwise) take it away; points and line
% segments give 0.
movedVertices = piece.Vertices + piece.vector_direction_of_unit_cut*cutSinceDepth;
if isempty(piece.Faces)
    pieceArea = 0;
    return
end
startPoints = movedVertices(piece.Faces(:,1),:);
endPoints   = movedVertices(piece.Faces(:,2),:);
pieceArea = 0.5*sum(startPoints(:,1).*endPoints(:,2) - endPoints(:,1).*startPoints(:,2));
end % Ends fcn_INTERNAL_signedArea

%% fcn_INTERNAL_polyshapeFromLoops
function shapeAsPolyshape = fcn_INTERNAL_polyshapeFromLoops(loops)
% A polyshape of closed loops: the union of the counter-clockwise loops
% minus the union of the clockwise ones (the holes). The repeated last row
% of each loop is left out, as polyshape wants.
shapeAsPolyshape = polyshape();
holesAsPolyshape = polyshape();
for ith_loop = 1:numel(loops)
    openLoop = loops{ith_loop}(1:end-1,:);
    signedLoopArea = 0.5*sum(openLoop(:,1).*openLoop([2:end 1],2) - openLoop([2:end 1],1).*openLoop(:,2));
    if signedLoopArea>0
        shapeAsPolyshape = union(shapeAsPolyshape, polyshape(openLoop));
    else
        holesAsPolyshape = union(holesAsPolyshape, polyshape(openLoop));
    end
end
shapeAsPolyshape = subtract(shapeAsPolyshape, holesAsPolyshape);
end % Ends fcn_INTERNAL_polyshapeFromLoops
