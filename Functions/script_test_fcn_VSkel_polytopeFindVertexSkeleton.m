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

% Basic testing examples: enclosing 2D polytopes

%% TEST case: A rectangle inside a wide rectangle
figNum = 20015;
titleString = sprintf('TEST case: A rectangle inside a wide rectangle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

clear vertices
vertices{1} = [0 0; 10 0; 10 5; 0 5; 0 0];
vertices{2} = [2 2; 8 2; 8 3; 2 3; 2 2];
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
%  |_|  |_|\__,_|_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
