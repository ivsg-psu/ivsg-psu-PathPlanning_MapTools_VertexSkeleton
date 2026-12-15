% script_test_fcn_VSkel_findEdgePermutations.m
% tests fcn_VSkel_findEdgePermutations.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2025_05_18 by Sean Brennan
% - first written by S. Brennan
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - B010: added BUG case 90001 (edge IDs as columns or rows, same answer)
% - B011: case 7001 now calculates the edge normals it uses, and no
%   % longer wraps four variables it never had
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - moved to test script template v1.2 (VertexSkeleton W003, D019): DEMO,
%   % TEST, FAST, BUG and fail sections; 5-digit figure numbers; plots
%   % checked in the case's own figure, not gcf
%   % * Old case 0001 (the 2D polytope with 7 edges; its old title said 5)
%   %   % is DEMO 10001
%   % * The 2D cases 1002, 1003, 1004, 1005 and 7001 (the old "BREAKING
%   %   % case", which passes) are TEST 20001 to 20005; the 3D cases 2001,
%   %   % 2002, 2003 and the second 2003 (the triangular pyramid, which
%   %   % shared its number) are TEST 20006 to 20009
%   % * The fast mode cases 9901, 9902, 9903 are FAST 80001 to 80003
%   % * BUG case 90001 is kept as it was
%   % * The function never plots, so every case checks that no figure
%   %   % opened, as before
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the function takes Name=Value options (VertexSkeleton W006, D020): the
%   % DEMO call and FAST cases 80001, 80002 use FigNum=...; new TEST cases
%   % 20010 (old and new forms give the same results) and 20011 (the
%   % figure number given both ways is an error)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20012 for error lines no test ran (coverage,
%   % VertexSkeleton W014): one edge per vertex, and a 3D vertex with no
%   % other face to test against, are errors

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

%% DEMO case: 2D polytope with 7 edges and 7 vertices
figNum = 10001;
titleString = sprintf('DEMO case: 2D polytope with 7 edges and 7 vertices');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Fill some vertices with edges. Each vertex is created by its own edge and
% the one prior to it
Nvertices = 7;
cell_array_edges_in_vertices = cell(Nvertices,1);
for ith_vertex = 1:Nvertices
    raw_edges = [ith_vertex-1; ith_vertex];
    cell_array_edges_in_vertices{ith_vertex,1} = mod(raw_edges,Nvertices)+1;
end

NE = Nvertices;

% The call, exactly as you would type it:
%   cell_array_edges_in_vertices - for each vertex, the IDs of the edges
%                                  that meet at that vertex, defined above
%   NE                           - the number of edges in the polytope
%   FigNum=figNum                - a figure number (this function draws
%                                  no plot; it prints its results)
edge_permutations = fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, NE, FigNum=figNum);

% For automatic testing only: check the results
% Check variable types
assert(isnumeric(edge_permutations));

% Check lengths
assert(length(edge_permutations(:,1))   <= Nvertices*(Nvertices-2));
assert(length(edge_permutations(1,:))   == 3);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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

% Cases in 2D: 20001 to 20005

%% TEST case: 2D polytope with 2 edges and 2 vertices (produces empty matrix)
figNum = 20001;
titleString = sprintf('TEST case: 2D polytope with 2 edges and 2 vertices (produces empty matrix)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Fill some vertices with edges. Each vertex is created by its own edge and
% the one prior to it
Nvertices = 2;
cell_array_edges_in_vertices = cell(Nvertices,1);
for ith_vertex = 1:Nvertices
    raw_edges = [ith_vertex-1; ith_vertex];
    cell_array_edges_in_vertices{ith_vertex,1} = mod(raw_edges,Nvertices)+1;
end

NE = Nvertices;

% Call the function
edge_permutations = fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, NE, (figNum));

% Check variable types
assert(isnumeric(edge_permutations));

% Check lengths
assert(isempty(edge_permutations))

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: 2D polytope with 3 edges and 3 vertices (gives only 1 permutation)
figNum = 20002;
titleString = sprintf('TEST case: 2D polytope with 3 edges and 3 vertices (gives only 1 permutation)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Fill some vertices with edges. Each vertex is created by its own edge and
% the one prior to it
Nvertices = 3;
cell_array_edges_in_vertices = cell(Nvertices,1);
for ith_vertex = 1:Nvertices
    raw_edges = [ith_vertex-1; ith_vertex];
    cell_array_edges_in_vertices{ith_vertex,1} = mod(raw_edges,Nvertices)+1;
end

NE = Nvertices;

% Call the function
edge_permutations = fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, NE, (figNum));

% Check variable types
assert(isnumeric(edge_permutations));

% Check lengths
assert(length(edge_permutations(:,1))   <= Nvertices*(Nvertices-2));
assert(length(edge_permutations(1,:))   == 3);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: 2D polytope with 4 edges and 4 vertices
figNum = 20003;
titleString = sprintf('TEST case: 2D polytope with 4 edges and 4 vertices');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Fill some vertices with edges. Each vertex is created by its own edge and
% the one prior to it
Nvertices = 4;
cell_array_edges_in_vertices = cell(Nvertices,1);
for ith_vertex = 1:Nvertices
    raw_edges = [ith_vertex-1; ith_vertex];
    cell_array_edges_in_vertices{ith_vertex,1} = mod(raw_edges,Nvertices)+1;
end

NE = Nvertices;

% Call the function
edge_permutations = fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, NE, (figNum));

% Check variable types
assert(isnumeric(edge_permutations));

% Check lengths
assert(length(edge_permutations(:,1))   <= Nvertices*(Nvertices-2));
assert(length(edge_permutations(1,:))   == 3);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: 2D polytope with 30 edges and 30 vertices
figNum = 20004;
titleString = sprintf('TEST case: 2D polytope with 30 edges and 30 vertices');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Fill some vertices with edges. Each vertex is created by its own edge and
% the one prior to it
Nvertices = 30;
cell_array_edges_in_vertices = cell(Nvertices,1);
for ith_vertex = 1:Nvertices
    raw_edges = [ith_vertex-1; ith_vertex];
    cell_array_edges_in_vertices{ith_vertex,1} = mod(raw_edges,Nvertices)+1;
end

NE = Nvertices;

% Call the function
edge_permutations = fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, NE, (figNum));

% Check variable types
assert(isnumeric(edge_permutations));

% Check lengths
assert(length(edge_permutations(:,1))   <= Nvertices*(Nvertices-2));
assert(length(edge_permutations(1,:))   == 3);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: 2D non-convex polytope with 7 vertices, edges built as in the vertex skeleton code
% (This was the old "BREAKING case" 7001.)
figNum = 20005;
titleString = sprintf('TEST case: 2D non-convex polytope with 7 vertices, edges built as in the vertex skeleton code');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Fill some vertices with edges. Each vertex is created by its own edge and
% the one prior to it
vertices = [0 0; 3 0; 5 5; 7 0; 10 0; 5 10; 0 5; 0 0];

% The edge normals, used below (B011: this case used them without
% calculating them first)
unit_normal_vectors = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices, -1);

%%%%%%%%%%%%%%%%%%%%%%%%%%
% FUNCTIONALIZE STARTING HERE

if iscell(vertices)
    % Npolytopes = length(vertices);
    %flag_useCells = 1;
else
    % Need to typecast all variables as cell arrays, so methods for cells
    % can be used concurrently whether or not cell array data was given as
    % input. (B011: only the normals are used in this test case, so the
    % other variables copied from fcn_VSkel_polytopeFindEnclosedSpheres,
    % which this case never had, are not wrapped here.)

    Npolytopes = 1;
    vertices = {vertices};
    unit_normal_vectors = {unit_normal_vectors};
end

% Is this 2D or 3D?
dimension_of_points = length(vertices{1}(1,:));


% Make a list of all vertices, all vertices in edges, and all edges in
% vertices
all_vertex_positions = []; % The XY(Z) positions of all vertices
all_vertex_polyIDs   = []; % Which polytope each vertex came from
all_vertex_vertexIDs = []; % Which vertex, in the polytope, this vertex came from
cell_array_vertices_in_edges = cell(1,1); % Which vertices are in each edge
cell_array_edges_in_vertices = cell(1,1); % Which edges/faces define a vertex
all_edge_normals = [];

% Create a counting variable to keep track of how many rows were filled by
% previous polytopes, so that rows in current polytope are offset correctly
previous_vertex_offset = 0;

for ith_polytope = 1:Npolytopes

    %%%%%
    % Fill in vertices
    verticesInThisPolytope = vertices{ith_polytope};
    if 2==dimension_of_points
        % If in 2D, need to remove the last point because it's a repeat of
        % the first
        uniqueVerticesThisPolytope = verticesInThisPolytope(1:end-1,:);
    else
        uniqueVerticesThisPolytope = verticesInThisPolytope;
    end
    all_vertex_positions = [all_vertex_positions; uniqueVerticesThisPolytope]; %#ok<AGROW>

    NuniqueVerticesThisPolytope = length(uniqueVerticesThisPolytope);

    all_vertex_polyIDs = [all_vertex_polyIDs; ones(NuniqueVerticesThisPolytope,1)*ith_polytope]; %#ok<AGROW>
    thisPolyVertexNumbering = (1:NuniqueVerticesThisPolytope)';
    all_vertex_vertexIDs = [all_vertex_vertexIDs; thisPolyVertexNumbering]; %#ok<AGROW>

    %%%%%
    % Fill in edge definitions and edge normals
    if 2==dimension_of_points
        nextEdge = (1:NuniqueVerticesThisPolytope)';
        previousEdge = mod(nextEdge-2,NuniqueVerticesThisPolytope)+1;
        thisVertex = nextEdge;
        nextVertex = mod(thisVertex,NuniqueVerticesThisPolytope)+1;
        for ith_vertex = 1:NuniqueVerticesThisPolytope
            cell_array_edges_in_vertices{ith_vertex + previous_vertex_offset,1} = [previousEdge(ith_vertex,1) nextEdge(ith_vertex,1)]+previous_vertex_offset;
            cell_array_vertices_in_edges{ith_vertex + previous_vertex_offset,1} = [thisVertex(ith_vertex,1) nextVertex(ith_vertex,1)]+previous_vertex_offset;
        end
        all_edge_normals = [all_edge_normals; unit_normal_vectors{ith_polytope}]; %#ok<AGROW>
    else
        error('3D case not yet coded for filling in edges');
    end

    previous_vertex_offset = previous_vertex_offset + NuniqueVerticesThisPolytope;
end % Ends loop through polytopes
%%%%%%%%%%%%%%%%%%%%%

edge_permutations = fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, length(cell_array_vertices_in_edges), (figNum));

Nvertices = length(cell_array_edges_in_vertices);

% Check variable types
assert(isnumeric(edge_permutations));

% Check lengths
assert(length(edge_permutations(:,1))   <= Nvertices*(Nvertices-2));
assert(length(edge_permutations(1,:))   == 3);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


% Cases in 3D: 20006 to 20009

%% TEST case: 3D polytope (square diamond)
figNum = 20006;
titleString = sprintf('TEST case: 3D polytope (square diamond)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The following is motivated by a diamond shape in 3D, e.g. a square
% pyramid stacked atop another square pyramid. It has 6 vertices, 4 in the
% middle in a square pattern, and one on each side of the square. It has 8
% external faces, and each vertex connects 4 faces.
clear cell_array_edges_in_vertices
Nvertices = 6;
cell_array_edges_in_vertices{1,1} = [1 2 3 4];
cell_array_edges_in_vertices{2,1} = [1 2 5 6];
cell_array_edges_in_vertices{3,1} = [2 3 6 7];
cell_array_edges_in_vertices{4,1} = [3 4 7 8];
cell_array_edges_in_vertices{5,1} = [4 1 8 5];
cell_array_edges_in_vertices{6,1} = [5 6 7 8];

Nfaces = 8;

% Call the function
edge_permutations = fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, Nfaces, (figNum));

% Check variable types
assert(isnumeric(edge_permutations));

% Check lengths
assert(length(edge_permutations(:,1))   <= (Nfaces-3)*(nchoosek(4,3))*Nvertices);
assert(length(edge_permutations(1,:))   == 4);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: 3D polytope (square bottom pyramid)
%                    V1
%                   /=\\
%                  /===\ \
%                 /=====\' \
%                /=======\'' \
%               /=========\ ' '\
%              /===========\''   \
%             /=============\ ' '  \
%            /===============\  F2'  \
%           /=======F1 =======\' ' ' ' \
%          /===================\' ' '  ' \
%         /=====================\' '   ' ' V3
%        /=======================\  '   ' /
%       /=========================\   ' /
%      /===========================\'  /
%     V5============================V2
%
% Correct answer should be:
% 1     2     3     5
% 1     2     4     5
% 1     3     4     5
% 2     3     4     5

figNum = 20007;
titleString = sprintf('TEST case: 3D polytope (square bottom pyramid)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The following is motivated by a diamond shape in 3D, e.g. a square
% pyramid stacked atop another square pyramid. It has 6 vertices, 4 in the
% middle in a square pattern, and one on each side of the square. It has 8
% external faces, and each vertex connects 4 faces.
clear cell_array_edges_in_vertices
Nvertices = 5;
cell_array_edges_in_vertices{1,1} = [1 2 3 4];
cell_array_edges_in_vertices{2,1} = [1 2 5];
cell_array_edges_in_vertices{3,1} = [2 3 5];
cell_array_edges_in_vertices{4,1} = [3 4 5];
cell_array_edges_in_vertices{5,1} = [4 1 5];

Nfaces = 5;

% Call the function
edge_permutations = fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, Nfaces, (figNum));

% Check variable types
assert(isnumeric(edge_permutations));

% Check lengths
assert(length(edge_permutations(:,1))   <= (Nfaces-3)*(nchoosek(4,3))*Nvertices);
assert(length(edge_permutations(1,:))   == 4);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: 3D polytope (square cube)
%             3-------4
%            /  1    / |
%           /       /  |
%          2-------1 3 |8
%          |       |  /
%          |   2   | /
%          |       |/
%          6-------5   (4 on left, 5 on back, 6 on bottom)
%
% Correct answer should be:
% 1     2     3     4
% 1     2     3     5
% 1     2     3     6
% 1     2     4     5
% 1     2     4     6
% 1     3     4     5
% 1     3     5     6
% 1     4     5     6
% 2     3     4     6
% 2     3     5     6
% 2     4     5     6
% 3     4     5     6

figNum = 20008;
titleString = sprintf('TEST case: 3D polytope (square cube)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The following is motivated by a diamond shape in 3D, e.g. a square
% pyramid stacked atop another square pyramid. It has 6 vertices, 4 in the
% middle in a square pattern, and one on each side of the square. It has 8
% external faces, and each vertex connects 4 faces.
clear cell_array_edges_in_vertices
Nvertices = 6;
cell_array_edges_in_vertices{1,1} = [1 2 3];
cell_array_edges_in_vertices{2,1} = [1 2 4];
cell_array_edges_in_vertices{3,1} = [1 4 5];
cell_array_edges_in_vertices{4,1} = [1 3 5];
cell_array_edges_in_vertices{5,1} = [2 3 6];
cell_array_edges_in_vertices{6,1} = [2 4 6];
cell_array_edges_in_vertices{7,1} = [4 5 6];
cell_array_edges_in_vertices{8,1} = [3 5 6];

Nfaces = 6;

% Call the function
edge_permutations = fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, Nfaces, (figNum));

% Check variable types
assert(isnumeric(edge_permutations));

% Check lengths
assert(length(edge_permutations(:,1))   <= (Nfaces-3)*(nchoosek(4,3))*Nvertices);
assert(length(edge_permutations(1,:))   == 4);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: 3D polytope (triangular base pyramid)
%                  1
%                 / \ >
%                /   \  >
%               / (3) \   >
%              /    1  \ 2 < > 4
%             /      <  \   /
%            /   <  (4)  \ /
%           2-<-----------3
%
%
% Correct answer should be:
% 1     2     3     4

figNum = 20009;
titleString = sprintf('TEST case: 3D polytope (triangular base pyramid)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The following is motivated by a diamond shape in 3D, e.g. a square
% pyramid stacked atop another square pyramid. It has 6 vertices, 4 in the
% middle in a square pattern, and one on each side of the square. It has 8
% external faces, and each vertex connects 4 faces.
clear cell_array_edges_in_vertices
Nvertices = 4;
cell_array_edges_in_vertices{1,1} = [1 2 3];
cell_array_edges_in_vertices{2,1} = [1 3 4];
cell_array_edges_in_vertices{3,1} = [1 2 4];
cell_array_edges_in_vertices{4,1} = [2 3 4];

Nfaces = 4;

% Call the function
edge_permutations = fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, Nfaces, (figNum));

% Check variable types
assert(isnumeric(edge_permutations));

% Check lengths
assert(length(edge_permutations(:,1))   <= (Nfaces-3)*(nchoosek(4,3))*Nvertices);
assert(length(edge_permutations(1,:))   == 4);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


% Both forms of the call: 20010 to 20011

%% TEST case: Old positional and new Name=Value calls give the same results
figNum = 20010;
titleString = sprintf('TEST case: Old positional and new Name=Value calls give the same results');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A 2D polytope with 7 edges, and the 3D square-bottomed pyramid
Nvertices = 7;
edges2D = cell(Nvertices,1);
for ith_vertex = 1:Nvertices
    edges2D{ith_vertex,1} = mod([ith_vertex-1; ith_vertex],Nvertices)+1;
end
edges3D = {[1 2 3 4]; [1 2 5]; [2 3 5]; [3 4 5]; [4 1 5]};

% No optional input, fast mode, and empty figure number
[oldPermsNone,  oldNotInNone ] = fcn_VSkel_findEdgePermutations(edges2D, Nvertices);
[oldPermsFast,  oldNotInFast ] = fcn_VSkel_findEdgePermutations(edges2D, Nvertices, -1);
[newPermsFast,  newNotInFast ] = fcn_VSkel_findEdgePermutations(edges2D, Nvertices, FigNum=-1);
[oldPermsEmpty, oldNotInEmpty] = fcn_VSkel_findEdgePermutations(edges2D, Nvertices, []);
[newPermsEmpty, newNotInEmpty] = fcn_VSkel_findEdgePermutations(edges2D, Nvertices, FigNum=[]);
[old3DPerms,    old3DNotIn   ] = fcn_VSkel_findEdgePermutations(edges3D, 5, -1);
[new3DPerms,    new3DNotIn   ] = fcn_VSkel_findEdgePermutations(edges3D, 5, FigNum=-1);

% With a figure number the results are printed: compare the printed text too
printedOld = evalc('[oldPermsShown, oldNotInShown] = fcn_VSkel_findEdgePermutations(edges2D, Nvertices, figNum);');
printedNew = evalc('[newPermsShown, newNotInShown] = fcn_VSkel_findEdgePermutations(edges2D, Nvertices, FigNum=figNum);');

% Every output is the same both ways
assert(isequal(oldPermsFast, newPermsFast));
assert(isequal(oldNotInFast, newNotInFast));
assert(isequal(oldPermsEmpty, newPermsEmpty));
assert(isequal(oldNotInEmpty, newNotInEmpty));
assert(isequal(oldPermsNone, newPermsFast));
assert(isequal(oldNotInNone, newNotInFast));
assert(isequal(old3DPerms, new3DPerms));
assert(isequal(old3DNotIn, new3DNotIn));
assert(isequal(oldPermsShown, newPermsShown, newPermsFast));
assert(isequal(oldNotInShown, newNotInShown, newNotInFast));
assert(~isempty(printedOld));
assert(strcmp(printedOld, printedNew));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: An input given both ways is an error
figNum = 20011;
titleString = sprintf('TEST case: An input given both ways is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

edgesSquare = {[4 1]; [1 2]; [2 3]; [3 4]};

% The figure number given as fig_num and as FigNum at once
flagErrored = false;
try
    fcn_VSkel_findEdgePermutations(edgesSquare, 4, -1, FigNum=-1);
catch
    flagErrored = true;
end
assert(flagErrored);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Too few edges at a vertex, or in all, are errors
figNum = 20012;
titleString = sprintf('TEST case: Too few edges at a vertex, or in all, are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Each bad input (the edges at each vertex, and the number of edges), and
% the text its error message must contain
badCases = {
    {1; 2},         2, 'Dimension 0 or 1';                 % one edge per vertex
    {[1 2 3]},      3, 'must be greater than 1'};          % 3D: no other face to test against
for ith_case = 1:size(badCases,1)
    flagErrored = false;
    try
        fcn_VSkel_findEdgePermutations(badCases{ith_case,1}, badCases{ith_case,2}, FigNum=[]);
    catch ME
        flagErrored = true;
        assert(contains(ME.message, badCases{ith_case,3}));
    end
    assert(flagErrored);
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

% Fill some vertices with edges. Each vertex is created by its own edge and
% the one prior to it
Nvertices = 30;
cell_array_edges_in_vertices = cell(Nvertices,1);
for ith_vertex = 1:Nvertices
    raw_edges = [ith_vertex-1; ith_vertex];
    cell_array_edges_in_vertices{ith_vertex,1} = mod(raw_edges,Nvertices)+1;
end

NE = Nvertices;

% Call the function
edge_permutations = fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, NE, FigNum=[]);

% Check variable types
assert(isnumeric(edge_permutations));

% Check lengths
assert(length(edge_permutations(:,1))   <= Nvertices*(Nvertices-2));
assert(length(edge_permutations(1,:))   == 3);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fill some vertices with edges. Each vertex is created by its own edge and
% the one prior to it
Nvertices = 30;
cell_array_edges_in_vertices = cell(Nvertices,1);
for ith_vertex = 1:Nvertices
    raw_edges = [ith_vertex-1; ith_vertex];
    cell_array_edges_in_vertices{ith_vertex,1} = mod(raw_edges,Nvertices)+1;
end

NE = Nvertices;

% Call the function
edge_permutations = fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, NE, FigNum=-1);

% Check variable types
assert(isnumeric(edge_permutations));

% Check lengths
assert(length(edge_permutations(:,1))   <= Nvertices*(Nvertices-2));
assert(length(edge_permutations(1,:))   == 3);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 100;

% Fill some vertices with edges. Each vertex is created by its own edge and
% the one prior to it
Nvertices = 30;
cell_array_edges_in_vertices = cell(Nvertices,1);
for ith_vertex = 1:Nvertices
    raw_edges = [ith_vertex-1; ith_vertex];
    cell_array_edges_in_vertices{ith_vertex,1} = mod(raw_edges,Nvertices)+1;
end

NE = Nvertices;

% Normal mode
tic;
for ith_test = 1:Niterations
    % Call the function
    edge_permutations = fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, NE, ([]));
end
slow_method = toc;

% Fast mode, figNum=-1
tic;
for ith_test = 1:Niterations
    % Call the function
    edge_permutations = fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, NE, (-1));
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
X = categorical({'Normal mode','Fast mode'});
X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method ]*1000/Niterations;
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

%% BUG case 90001: B010, edge IDs given as columns or as rows
% Before B010, edge IDs given as columns (the form the header described)
% failed with a size mismatch; only rows worked. Both forms must give the
% same answer. A square: vertex 1 joins edges 4 and 1, vertex 2 edges 1
% and 2, and so on. Each pair of edges at a vertex is tested against the
% two other edges, so by hand the unique sorted permutations are every
% choice of 3 of the 4 edges.
figNum = 90001;
titleString = sprintf('BUG case: B010, edge IDs given as columns or as rows');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

edgesAsColumns = {[4; 1]; [1; 2]; [2; 3]; [3; 4]};
edgesAsRows    = {[4 1]; [1 2]; [2 3]; [3 4]};
expectedPermutations = [1 2 3; 1 2 4; 1 3 4; 2 3 4];

permutationsFromColumns = fcn_VSkel_findEdgePermutations(edgesAsColumns, 4, -1);
permutationsFromRows    = fcn_VSkel_findEdgePermutations(edgesAsRows, 4, -1);

assert(isequal(permutationsFromColumns, expectedPermutations));
assert(isequal(permutationsFromRows, expectedPermutations));

% Make sure plot did NOT open up
assert(isempty(findall(groot,'Type','figure','Number',figNum)));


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
