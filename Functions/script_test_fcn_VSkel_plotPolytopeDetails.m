% script_test_fcn_VSkel_plotPolytopeDetails
% Tests function: fcn_VSkel_plotPolytopeDetails

% REVISION HISTORY:
% 2025_05_04 by Sean Brennan
% -- first written by S. Brennan
% 2025_05_15 by Sean Brennan
% -- added case where vertices can be only one point
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- added BUG case 90001: a closed 2D vertex matrix with every option on
%    % (VertexSkeleton B002, B003, B006)
% -- added BUG case 90002: two polytopes plotted into one figure
%    % (VertexSkeleton B005)
% -- cases 1 and 3 give one face vector per edge, as a 2D face is an edge
%    % (VertexSkeleton B012, D012); they gave one per polygon
% -- added BUG case 90003: one face vector per edge for polygons that
%    % share vertices (VertexSkeleton B012)
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- added BUG case 90004: vertex vectors given as a cell array in 2D
%    % (VertexSkeleton B015)

close all;


%% Demonstration Examples
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  _____                                 _             _   _               ______                           _
% |  __ \                               | |           | | (_)             |  ____|                         | |
% | |  | | ___ _ __ ___   ___  _ __  ___| |_ _ __ __ _| |_ _  ___  _ __   | |__  __  ____ _ _ __ ___  _ __ | | ___  ___
% | |  | |/ _ \ '_ ` _ \ / _ \| '_ \/ __| __| '__/ _` | __| |/ _ \| '_ \  |  __| \ \/ / _` | '_ ` _ \| '_ \| |/ _ \/ __|
% | |__| |  __/ | | | | | (_) | | | \__ \ |_| | | (_| | |_| | (_) | | | | | |____ >  < (_| | | | | | | |_) | |  __/\__ \
% |_____/ \___|_| |_| |_|\___/|_| |_|___/\__|_|  \__,_|\__|_|\___/|_| |_| |______/_/\_\__,_|_| |_| |_| .__/|_|\___||___/
%                                                                                                    | |
%                                                                                                    |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Demonstration%20Examples
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Demonstration example 1: no merged edges
fig_num = 0001;
figure(fig_num);
clf;

clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [2 2; 3 4; 1 5];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
% In 2D, a "face" is an edge (D012): one vector per edge, and the edges
% are the rows of the subPolyPatch faces
Nfaces = sum(arrayfun(@(onePatch) size(onePatch.Faces,1), polytopeStructure.subPolyPatch));
randAngles = rand(Nfaces,1)*2*pi;
randomFaceVectors = [cos(randAngles) sin(randAngles)];
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));
randAngles = rand(Nvertices,1)*2*pi;
randomVertexVectors = [cos(randAngles) sin(randAngles)];



clear plot_formatting
plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
plot_formatting.vertices_plot.faceLabels_flagOn = 1;

h_fig =  fcn_VSkel_plotPolytopeDetails(...
       polytopeStructure,...
       (randomFaceVectors), ...  % unit_normal_vectors
       (randomVertexVectors), ...  % unit_vertex_projection_vectors
       (plot_formatting),... % plot_formatting
       (fig_num));  % fig_num

% Check variable types
assert(ishandle(h_fig));

% Check that it is the correct figure
assert(isequal(h_fig.Number,fig_num));


%% Demonstration case 2: plotting as in fcn_VSkel_polytopeFindUnitDirectionVectors
fig_num = 0002;
figure(fig_num);
clf;

vertices = [0 0; 2 0; 1 2; 0 1]*5;
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
[unit_normal_vectors, vector_direction_of_unit_cut, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,-1);
clear plot_formatting
plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
plot_formatting.vertices_plot.faceLabels_flagOn = 1;

h_fig =  fcn_VSkel_plotPolytopeDetails(...
       polytopeStructure,...
       (unit_normal_vectors), ...  % unit_normal_vectors
       (vector_direction_of_unit_cut), ... % vector_direction_of_unit_cut
       (plot_formatting),... % plot_formatting
       (fig_num));  % fig_num


% Check variable types
assert(ishandle(h_fig));

% Check that it is the correct figure
assert(isequal(h_fig.Number,fig_num));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),fig_num));

%% Demonstration case 3: merged edges in 2D
fig_num = 0003;
figure(fig_num);
clf;

clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [0 0; 1 1; 0 1];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
% In 2D, a "face" is an edge (D012): one vector per edge, and the edges
% are the rows of the subPolyPatch faces
Nfaces = sum(arrayfun(@(onePatch) size(onePatch.Faces,1), polytopeStructure.subPolyPatch));
randAngles = rand(Nfaces,1)*2*pi;
randomFaceVectors = [cos(randAngles) sin(randAngles)];
Nvertices = length(polytopeStructure.polyPatch.Vertices(:,1));
randAngles = rand(Nvertices,1)*2*pi;
randomVertexVectors = [cos(randAngles) sin(randAngles)];



clear plot_formatting
plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
plot_formatting.vertices_plot.faceLabels_flagOn = 1;

h_fig =  fcn_VSkel_plotPolytopeDetails(...
       polytopeStructure,...
       (randomFaceVectors), ...  % unit_normal_vectors
       (randomVertexVectors), ...  % unit_vertex_projection_vectors
       (plot_formatting),... % plot_formatting
       (fig_num));  % fig_num

% Check variable types
assert(ishandle(h_fig));

% Check that it is the correct figure
assert(isequal(h_fig.Number,fig_num));

%% Basic testing examples
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____            _        _______        _   _                ______                           _
% |  _ \          (_)      |__   __|      | | (_)              |  ____|                         | |
% | |_) | __ _ ___ _  ___     | | ___  ___| |_ _ _ __   __ _   | |__  __  ____ _ _ __ ___  _ __ | | ___  ___
% |  _ < / _` / __| |/ __|    | |/ _ \/ __| __| | '_ \ / _` |  |  __| \ \/ / _` | '_ ` _ \| '_ \| |/ _ \/ __|
% | |_) | (_| \__ \ | (__     | |  __/\__ \ |_| | | | | (_| |  | |____ >  < (_| | | | | | | |_) | |  __/\__ \
% |____/ \__,_|___/_|\___|    |_|\___||___/\__|_|_| |_|\__, |  |______/_/\_\__,_|_| |_| |_| .__/|_|\___||___/
%                                                       __/ |                             | |
%                                                      |___/                              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Basic%20Testing%20%20Examples
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Setting plot styles
fig_num = 1001;
figure(fig_num);
clf;

vertices = [0 0; 2 0; 1 2; 0 1]*5;
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
[unit_normal_vectors, vector_direction_of_unit_cut, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,-1);
clear plot_formatting
plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
plot_formatting.vertices_plot.faceLabels_flagOn = 1;


plot_formatting.vertices_plot.faceLabels_Color = [0 0 0]; % Change text to black


h_fig =  fcn_VSkel_plotPolytopeDetails(...
       polytopeStructure,...
       (unit_normal_vectors), ...  % unit_normal_vectors
       (vector_direction_of_unit_cut), ... % vector_direction_of_unit_cut
       (plot_formatting),... % plot_formatting
       (fig_num));  % fig_num


% Check variable types
assert(ishandle(h_fig));

% Check that it is the correct figure
assert(isequal(h_fig.Number,fig_num));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),fig_num));


%% Demonstration case 2: one point
fig_num = 1002;
figure(fig_num);
clf;

vertices = [0 2; 0 2]; % A single point
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
[unit_normal_vectors, vector_direction_of_unit_cut, ~] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,-1);
clear plot_formatting
plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
plot_formatting.vertices_plot.faceLabels_flagOn = 1;


plot_formatting.vertices_plot.faceLabels_Color = [0 0 0]; % Change text to black


h_fig =  fcn_VSkel_plotPolytopeDetails(...
       polytopeStructure,...
       (unit_normal_vectors), ...  % unit_normal_vectors
       (vector_direction_of_unit_cut), ... % vector_direction_of_unit_cut
       (plot_formatting),... % plot_formatting
       (fig_num));  % fig_num


% Check variable types
assert(ishandle(h_fig));

% Check that it is the correct figure
assert(isequal(h_fig.Number,fig_num));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),fig_num));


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

% None - cannot do fast mode on plotting routines

%% BUG cases
% Cases that once failed, kept so the bug cannot come back unseen.

%% BUG case 90001: a closed 2D vertex matrix, all options on (VertexSkeleton B002, B003)
% The 2D vertex skeleton functions plot a closed vertex matrix (first row
% repeated at the end), not a polytope structure. In 2025 this path broke
% (B002), and the non-convex markers read the wrong output (B003).
% Non-convex polytope: vertex 4, at (1,1), points inward.
fig_num = 90001;
figure(fig_num);
clf;

vertices = [0 0; 2 0; 2 2; 1 1; 0 2; 0 0];
[unit_normal_vectors, ~, vector_direction_of_unit_cut] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,-1);

plot_formatting = struct;
plot_formatting.edgeGhostLines_flagOn = 1;
plot_formatting.vertexProjectionGhostLines_flagOn = 1;
plot_formatting.vertexIsNonConvex_flagOn = 1;
plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
plot_formatting.vertices_plot.faceLabels_flagOn = 1;

h_fig =  fcn_VSkel_plotPolytopeDetails(...
       vertices,...
       (unit_normal_vectors), ...  % faceVectorsToPlot
       (vector_direction_of_unit_cut), ... % vertexVectorsToPlot
       (plot_formatting),... % plot_formatting
       (fig_num));  % fig_num

% Check the figure by its handle (gcf can move in hidden runs)
assert(isequal(h_fig.Number,fig_num));
assert(numel(findall(h_fig,'Type','quiver'))>=2);

% The non-convex vertex is marked: some line has exactly the point (1,1)
lineHandles = findall(h_fig,'Type','line');
flag_markedNonConvex = false;
for ith_line = 1:numel(lineHandles)
    if isequal(lineHandles(ith_line).XData,1) && isequal(lineHandles(ith_line).YData,1)
        flag_markedNonConvex = true;
    end
end
assert(flag_markedNonConvex);

%% BUG case 90002: plotting a second polytope into the same figure (VertexSkeleton B005)
% The 2D functions draw several polytopes into one figure. The second
% call used to error, asking the existing axes for TileArrangement.
fig_num = 90002;
figure(fig_num);
clf;

vertices1 = [0 0; 1 0; 1 1; 0 1; 0 0];
vertices2 = vertices1 + 2;
fcn_VSkel_plotPolytopeDetails(vertices1, [], [], [], fig_num);
h_fig = fcn_VSkel_plotPolytopeDetails(vertices2, [], [], [], fig_num);

% Both polytopes are drawn in the one figure
assert(isequal(h_fig.Number,fig_num));
lineHandles = findall(h_fig,'Type','line');
assert(numel(lineHandles)>=2);

%% BUG case 90003: one face vector per edge for 2D polygons that share vertices (VertexSkeleton B012)
% In 2D, a "face" is an edge (D012). Two triangles that share an edge have
% 6 edges but only 4 vertices; the function used to size the edge
% midpoints by the vertex count, so quiver failed with a size mismatch.
fig_num = 90003;
figure(fig_num);
clf;

clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [0 0; 1 1; 0 1];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));

% One vector per edge: the edges are the rows of the subPolyPatch faces
Nedges = sum(arrayfun(@(onePatch) size(onePatch.Faces,1), polytopeStructure.subPolyPatch));
assert(Nedges==6);
edgeVectors = repmat([0 1], Nedges, 1);

h_fig = fcn_VSkel_plotPolytopeDetails(polytopeStructure, edgeVectors, [], [], fig_num);

% One arrow per edge, drawn in this figure
assert(isequal(h_fig.Number,fig_num));
quiverHandles = findall(h_fig,'Type','quiver');
assert(isscalar(quiverHandles));
assert(numel(quiverHandles.XData)==Nedges);

%% BUG case 90004: vertex vectors as a cell array, in 2D (VertexSkeleton B015)
% Where polygons share a vertex, it has one vector per polygon, so the
% vectors come as a cell array. The two triangles have 4 vertices, 2 of them
% shared, so there are 6 vectors.
fig_num = 90004;
figure(fig_num);
clf;

clear vertices
vertices{1} = [0 0; 1 0; 1 1];
vertices{2} = [0 0; 1 1; 0 1];
polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (-1));
[~, ~, vector_direction_of_unit_cut] = fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure,-1);
assert(iscell(vector_direction_of_unit_cut));

plot_formatting = struct;
plot_formatting.vertexProjectionGhostLines_flagOn = 1;
h_fig = fcn_VSkel_plotPolytopeDetails(polytopeStructure, [], vector_direction_of_unit_cut, plot_formatting, fig_num);

assert(isequal(h_fig.Number,fig_num));
quiverHandles = findall(h_fig,'Type','quiver');
assert(isscalar(quiverHandles));
assert(numel(quiverHandles.XData)==6);
