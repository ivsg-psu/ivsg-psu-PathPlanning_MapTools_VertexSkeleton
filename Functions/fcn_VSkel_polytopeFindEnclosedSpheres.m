function [sphereEdgeRadii, definingBoundaries] = ...
    fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, figNumPositional, options)
%% fcn_VSkel_polytopeFindEnclosedSpheres
% finds the enclosed sphere radii for each vertex point, to each other edge
%
% FORMAT:
%
% [sphereEdgeRadii, definingBoundaries] = ...
%     fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, ...
%     unit_vertex_projection_vectors, vector_direction_of_unit_cut, ...
%     flag_vertexIsNonConvex, max_edge_cuts, (FigNum=figNum))
%
% The older positional form (..., max_edge_cuts, fig_num) still works, for
% existing callers; it will be removed once no caller uses it. Giving the
% figure number both ways at once is an error.
%
% Old name -> new name of the optional inputs:
%     fig_num (positional; figNumPositional inside the code) -> FigNum
%
% INPUTS:
%
%     2D (N x 2) only. 3D code: set aside in Archive3D/ for a future 3D
%     repo (VertexSkeleton W043, D060).
%
%     vertices: a (M+1)-by-2 matrix of xy points with row1 = rowm+1, where
%     M is the number of the individual polytope vertices. The verticies
%     input can also be a cell array of vertex sequences, where each cell
%     array represents a different polytope. If a cell array is given as a
%     vertices input, the outputs are grouped as cell arrays corresponding
%     to the same polytopes. As well, the unit_normal_vectors, 
%     unit_vertex_projection_vectors, etc. are assumed to be cell arrays also.
%
%     unit_normal_vectors: a cell array of dimension M, where
%     each index 1:M stores a N x 2 array of the unit vectors that point
%     inward as measured from one vertex to the next.
%
%     unit_vertex_projection_vectors: a cell array of M, where each index 1:M
%     stores a N x 2 array of the unit vectors that point
%     away from the vertices into the nested shape inside, with M = 1 being
%     the starting unit vectors and N being smaller and smaller for each M value.
%
%     vector_direction_of_unit_cut: an (M+1)-by-2 matrix of the unit
%     vectors that define the magnitude and diretion of the vertices
%     movement into the nested shape inside, assuming a unit magnitude cut.
%     The vector is assumed to be attached to the start of the edge given
%     by vertex M.
%
%     flag_vertexIsNonConvex: an N x 1 array of flags (true or false) that
%     indicate whether the vertex is not convex (1 = NOT convex)
%
%     max_edge_cuts: a (M+1)-by-1 matrix of distances, for each vertex,
%     that can be cut from the edges before the edge "self-intersects",
%     e.g. the projection from each side of the edges meet. If there is not
%     any intersection, the distance is infinite.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. Default is [] (no plot). (Old positional
%     name: fig_num.)
%
% OUTPUTS:
%
%     sphereEdgeRadii: a cell array of dimension N containing, in each
%     cell, an array of radii that cause that vertex projection to contact
%     an edge. In each cell array, the are Mx1 radii vectors, where M is =
%     N-2 and N is the number of vertices. The radii are ordered so that
%     the first radii cell array corresponds to the first vertex, etc.
%
%     definingBoundaries: a cell array of dimension N containing, in each cell,
%     an array of which edges constrain each radius of each vertex. In each
%     cell array, there are Mx1 defining edges, where M is = N-2 and N is
%     the number of vertices. The defining edges match the radii ordering,
%     e.g. vertex 2's 3rd sphereRadii edge interaction ID will be in cell
%     array 2, in the 3rd row.
%
%     If vertices is a cell array of polytopes, each output has one cell per
%     polytope, holding the cell array described above. Each vertex is then
%     tested against the edges of all polytopes (for example, a corner of a
%     hole against the wall around it), so M is the total number of edges
%     minus 2. Edge numbers continue from one polytope to the next: with 4
%     edges in the first polytope, edge 1 of the second is edge 5.
%
% DEPENDENCIES:
%
%     fcn_VSkel_checkInput
%
% % EXAMPLES:
% For additional examples, see: script_test_fcn_VSkel_polytopeFindEnclosedSpheres
%
% This function was written on 2025_05_02 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% Revision History:
% 2022_02_13 - S. Brennan
% -- first write of code
% -- pulled the function out of edge shrinking code
% 2025_04_25 by Sean Brennan
% -- added global debugging options
% -- switched input checking to fcn_DebugTools_checkInputsToFunctions
% 2025_05_02 by Sean Brennan
% -- pulled code out of polytopeFindVertexSkeleton to allow stand-alone
% testings
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- the two calls to fcn_VSkel_plotPolytopeDetails use its five-input
%    % form, with the ghostline and non-convex flags in plot_formatting
%    % (VertexSkeleton B002, D009)
% -- the call to fcn_VSkel_findEdgePermutations passes debug_fig_num;
%    % fig_num exists only when plotting (VertexSkeleton B004)
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- several polytopes (cell array input) work: each vertex is tested
%    % against the edges of all polytopes, and the vectors of the second
%    % and later polytopes are no longer read one row off (VertexSkeleton
%    % B014)
% -- the table comparing the two methods is printed only when debugging;
%    % it printed on every call, fast mode included (VertexSkeleton W009)
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- a faster path behind the environment variable
%    % MATLABFLAG_VSKEL_FAST_EVENTS (off by default): '1' skips the
%    % permutation method, which only feeds the debugging table (results
%    % unchanged, checked on 53 shapes); '2' also tests convex corners only
%    % against the walls beyond their neighbours: EXPERIMENTAL, it misses
%    % events on three test shapes (B037), kept only to test the skeleton's
%    % step limit (VertexSkeleton card #4, Q155 B, Q179 A, Q192 A)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (FigNum last), as in the IVSG template; the
%   % older positional form still works (VertexSkeleton W006, D020)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1: the plot keeps its figure, tiled layout
%   % and axes handles and gives them to every plotting call; so do the
%   % debugging plots in the internal functions, through the new helper
%   % fcn_INTERNAL_figureAxes. fcn_geometry_plotCircle still takes the
%   % figure number (VertexSkeleton W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the old positional figure-number input is now called figNumPositional
%   % (it was fig_num), without the underscore the template asks to avoid;
%   % callers are unchanged (VertexSkeleton W036, Q108)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - circles drawn by the new internal fcn_INTERNAL_plotCircle into the given
%   % axes, not GeometryClass's fcn_geometry_plotCircle (VertexSkeleton W040)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - inputs checked by fcn_VSkel_checkInput, not DebugTools; the debug table
%   % is printed by a plain fprintf loop, not DebugTools; the library needs
%   % no other repo (VertexSkeleton W041, D053)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 2D only: the 3D code is cut out (whole copies of the file as it was are
%   % in Archive3D/Functions/); 3-column input is refused (VertexSkeleton
%   % W043, D060)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - every permutation of three walls is solved at once by Cramer's rule
%   % (new fcn_INTERNAL_det3), instead of a loop calling rank and A\y per
%   % permutation; same skeletons on 165 shapes, all skeletons of the test
%   % shapes about 32% faster (VertexSkeleton W038, Q122 A)



% TO DO
% - Not run by any test (coverage 2026-12-15, W014): lines 213-215, 273-275, 513-519, 644 (debug printing and figure), 708-734, 770-805, 829-833, 866-870, 882-884 (debug plots, switched off in code), 856-861 (the second on-edge method, switched off), 498-500 (cannot be reached: a permutation always exists); left as they are
% -- speed up by checking off which edges were checked previously, and not
% repeating the calculations again for these. For example, in a 4-sided 2D
% polytope, vertex 1 contains edges 41. If this hits edge 3, the result
% will be the same as vertex 4 which is edges 34 hitting edge 1. They all
% contain edges 134.

% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call. The real input checks are in the gated section
% below, which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    vertices
    unit_normal_vectors
    unit_vertex_projection_vectors
    vector_direction_of_unit_cut
    flag_vertexIsNonConvex
    max_edge_cuts
    figNumPositional = []  % old positional form, kept for existing callers
    options.FigNum = []    % new Name=Value form: figure to plot into; [] for no plot, -1 for fast mode
end

% Merge the two forms of the figure number: giving it both ways is an
% error; otherwise use the one that was given ([] if neither)
if ~isempty(figNumPositional) &&~isempty(options.FigNum)
    error('The figure number was given both as a positional input (fig_num) and as FigNum=...; give it only one way.');
end
if isempty(options.FigNum)
    figNum = figNumPositional;
else
    figNum = options.FigNum;
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figure number is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0;
if isequal(figNum,-1)
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS");
    MATLABFLAG_VSKEL_FLAG_DO_DEBUG = getenv("MATLABFLAG_VSKEL_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VSKEL_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_VSKEL_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    debug_fig_num = 999978;
else
    debug_fig_num = [];
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if 0==flag_max_speed
    if flag_check_inputs
        % The number of inputs and the option names are checked by the
        % arguments block above

        if ~iscell(vertices)
            % Check the vertices input
            fcn_VSkel_checkInput(...
                vertices, '2column_of_numbers');

            NumUniqueVerticies = length(vertices(:,1));

            % Check the unit_normal_vectors input
            fcn_VSkel_checkInput(...
                unit_normal_vectors, '2column_of_numbers',NumUniqueVerticies);

            % Check the unit_vertex_projection_vectors input
            fcn_VSkel_checkInput(...
                unit_vertex_projection_vectors, '2column_of_numbers',NumUniqueVerticies);

            % Check the unit_vertex_projection_vectors input
            fcn_VSkel_checkInput(...
                vector_direction_of_unit_cut, '2column_of_numbers',NumUniqueVerticies);

            % Check the flag_vertexIsNonConvex input
            fcn_VSkel_checkInput(...
                flag_vertexIsNonConvex*1.00, '1column_of_numbers',NumUniqueVerticies);

            % Check the max_edge_cuts input
            fcn_VSkel_checkInput(...
                max_edge_cuts, '1column_of_numbers',NumUniqueVerticies);
        end
    end
end

% Does user want to show the plots?
flag_do_plot = 0; % Default is no plotting
if ~isempty(figNum) && (0==flag_max_speed) % Only create a figure if NOT maximizing speed
    flag_do_plot = 1; % Set flag to do plotting
else
    if flag_do_debug % If in debug mode, do plotting but to an arbitrary figure number
        fig = figure;
        figNum = fig.Number;
        flag_do_plot = 1;
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%
% FUNCTIONALIZE STARTING HERE

if iscell(vertices)
    Npolytopes = length(vertices);
    flag_useCells = 1;
else
    % Need to typecast all variables as cell arrays, so methods for cells
    % can be used concurrently whether or not cell array data was given as
    % input.

    Npolytopes = 1;
    vertices = {vertices};
    unit_normal_vectors = {unit_normal_vectors};
    unit_vertex_projection_vectors = {unit_vertex_projection_vectors};
    vector_direction_of_unit_cut = {vector_direction_of_unit_cut};
    flag_vertexIsNonConvex = {flag_vertexIsNonConvex};
    max_edge_cuts = {max_edge_cuts};
    flag_useCells = 0;
end

% Only 2D is coded
dimension_of_points = length(vertices{1}(1,:));
if 2~=dimension_of_points
    error('VSkel:only2D', '%s works on 2D shapes only (N x 2 vertices). The 3D code is set aside in Archive3D/ for a future 3D repo.', mfilename);
end


% Make a list of all vertices, all vertices in edges, and all edges in
% vertices
all_vertex_positions = []; % The XY(Z) positions of all vertices
all_vertex_polyIDs   = []; % Which polytope each vertex came from
all_vertex_vertexIDs = []; % Which vertex, in the polytope, this vertex came from
cell_array_vertices_in_edges = cell(1,1); % Which vertices are in each edge
cell_array_edges_in_vertices = cell(1,1); % Which edges/faces define a vertex
all_edge_normals = [];
all_vector_direction_of_unit_cut = [];
all_max_edge_cuts = [];

% Create a counting variable to keep track of how many rows were filled by
% previous polytopes, so that rows in current polytope are offset correctly
previous_vertex_offset = 0;

for ith_polytope = 1:Npolytopes

    %%%%%
    % Fill in vertices and vertex projections
    verticesInThisPolytope = vertices{ith_polytope};
    % Need to remove the last point because it's a repeat of the first
    uniqueVerticesThisPolytope = verticesInThisPolytope(1:end-1,:);
    all_vertex_positions = [all_vertex_positions; uniqueVerticesThisPolytope]; %#ok<AGROW>

    NuniqueVerticesThisPolytope = length(uniqueVerticesThisPolytope);

    all_vertex_polyIDs = [all_vertex_polyIDs; ones(NuniqueVerticesThisPolytope,1)*ith_polytope]; %#ok<AGROW>
    thisPolyVertexNumbering = (1:NuniqueVerticesThisPolytope)';
    all_vertex_vertexIDs = [all_vertex_vertexIDs; thisPolyVertexNumbering]; %#ok<AGROW>

    % The rows kept from each polytope's vectors are its unique vertices and
    % edges, so that row numbers match the vertex and edge numbering below,
    % which continues from one polytope to the next (VertexSkeleton B014)
    rowsToKeep = 1:NuniqueVerticesThisPolytope;
    all_vector_direction_of_unit_cut = [all_vector_direction_of_unit_cut; vector_direction_of_unit_cut{ith_polytope}(rowsToKeep,:)]; %#ok<AGROW>

    %%%%%
    % Fill in edge definitions and edge normals
    nextEdge = (1:NuniqueVerticesThisPolytope)';
    previousEdge = mod(nextEdge-2,NuniqueVerticesThisPolytope)+1;
    thisVertex = nextEdge;
    nextVertex = mod(thisVertex,NuniqueVerticesThisPolytope)+1;
    for ith_vertex = 1:NuniqueVerticesThisPolytope
        cell_array_edges_in_vertices{ith_vertex + previous_vertex_offset,1} = [previousEdge(ith_vertex,1) nextEdge(ith_vertex,1)]+previous_vertex_offset;
        cell_array_vertices_in_edges{ith_vertex + previous_vertex_offset,1} = [thisVertex(ith_vertex,1) nextVertex(ith_vertex,1)]+previous_vertex_offset;
    end
    all_edge_normals = [all_edge_normals; unit_normal_vectors{ith_polytope}(rowsToKeep,:)]; %#ok<AGROW>
    all_max_edge_cuts = [all_max_edge_cuts; max_edge_cuts{ith_polytope}(rowsToKeep,:)]; %#ok<AGROW>

    previous_vertex_offset = previous_vertex_offset + NuniqueVerticesThisPolytope;
end % Ends loop through polytopes
%%%%%%%%%%%%%%%%%%%%%

% The faster path (VertexSkeleton card #4, Q155 B, Q179 A), switched on by
% the environment variable MATLABFLAG_VSKEL_FAST_EVENTS (off by default;
% Sean decides whether it becomes the default):
%  '1': the permutation method below gives only the comparison table
%     printed when debugging (the outputs come from the projection method),
%     so it is skipped unless debugging. The results cannot change.
%  '2' (EXPERIMENTAL, known to fail): also test a convex corner only
%     against the wall just beyond each of its neighbours (where an edge
%     collapse is found), since only a reflex corner can reach a wall that
%     is not next to it. On 2026-12-17 this missed events on three test
%     shapes ('comb', 'two holes', 'showcase floor plan with loop'), whose
%     skeletons then never finished (one run filled 12 GB before the step
%     limit of fcn_VSkel_polytopeFindVertexSkeleton was added; bug B037).
fastEventsSetting = getenv('MATLABFLAG_VSKEL_FAST_EVENTS');
flag_fastEvents = any(strcmp(fastEventsSetting, {'1','2'}));
flag_convexNearOnly = strcmp(fastEventsSetting, '2');
flag_doPermutations = ~flag_fastEvents || flag_do_debug;

if flag_doPermutations
[edge_permutations, edge_not_in_vertex] = fcn_VSkel_findEdgePermutations(cell_array_edges_in_vertices, length(cell_array_vertices_in_edges), (debug_fig_num));

% For each of the permutations, solve for distances and centers. A
% permutation is three walls; its circle's centre (cx, cy) and radius r
% meet, for each wall i (normal n_i, a point v_i on it),
%     n_i . (centre - v_i) = r,  that is  [n_ix n_iy -1]*[cx; cy; r] = n_i . v_i
% All permutations are solved at once, by Cramer's rule (VertexSkeleton
% W038: this replaces a loop that called rank and A\y once per
% permutation, tens of thousands of times for a detailed shape). The
% equations have no single solution when the three normals, seen as
% points, lie on one line (the determinant is zero); such a permutation
% gets NaN, as before.
detTolerance = 1E-13; % the normals are unit vectors, so the determinant is of order 1
normalsA = all_edge_normals(edge_permutations(:,1),:);
normalsB = all_edge_normals(edge_permutations(:,2),:);
normalsC = all_edge_normals(edge_permutations(:,3),:);
rightSideA = sum(all_vertex_positions(edge_permutations(:,1),:).*normalsA,2);
rightSideB = sum(all_vertex_positions(edge_permutations(:,2),:).*normalsB,2);
rightSideC = sum(all_vertex_positions(edge_permutations(:,3),:).*normalsC,2);
minusOnes = -ones(size(rightSideA));
detMatrix = fcn_INTERNAL_det3(normalsA(:,1), normalsA(:,2), minusOnes, normalsB(:,1), normalsB(:,2), minusOnes, normalsC(:,1), normalsC(:,2), minusOnes);
detCx     = fcn_INTERNAL_det3(rightSideA, normalsA(:,2), minusOnes, rightSideB, normalsB(:,2), minusOnes, rightSideC, normalsC(:,2), minusOnes);
detCy     = fcn_INTERNAL_det3(normalsA(:,1), rightSideA, minusOnes, normalsB(:,1), rightSideB, minusOnes, normalsC(:,1), rightSideC, minusOnes);
detRadius = fcn_INTERNAL_det3(normalsA(:,1), normalsA(:,2), rightSideA, normalsB(:,1), normalsB(:,2), rightSideB, normalsC(:,1), normalsC(:,2), rightSideC);
edge_solutions = [detCx detCy detRadius]./detMatrix;
edge_solutions(~(abs(detMatrix) > detTolerance),:) = nan;

% Remove solutions with negative radii
bad_indicies = find(edge_solutions(:,3)<=0);
if ~isempty(bad_indicies)
    edge_solutions(bad_indicies,:) = nan; 
end

% Remove solutions where radius calculated is larger than the edge will
% project. The minumum cut over the entire column is the minimum allowed.
max_cut_each_permutation = min(all_max_edge_cuts(edge_permutations),[],2); 
bad_indicies = find(edge_solutions(:,3)>(max_cut_each_permutation+eps*1E4));
if ~isempty(bad_indicies)
    edge_solutions(bad_indicies,:) = nan; 
end


% Check if sphereCenter is valid by checking if it is on the edge
% created by projecting each non-vertex edge "inward" by the cut distance
index_of_vertices_of_each_edge = reshape([cell_array_vertices_in_edges{edge_not_in_vertex}], 2,length(edge_not_in_vertex(:,1)))';
edgePointStart = all_vertex_positions(index_of_vertices_of_each_edge(:,1),:);
edgePointEnd   = all_vertex_positions(index_of_vertices_of_each_edge(:,2),:);
edge_vector_direction_of_unit_cut_start = all_vector_direction_of_unit_cut(index_of_vertices_of_each_edge(:,1),:);
edge_vector_direction_of_unit_cut_end   = all_vector_direction_of_unit_cut(index_of_vertices_of_each_edge(:,2),:);

new_edgePointStart = edgePointStart + edge_solutions(:,3).*edge_vector_direction_of_unit_cut_start;
new_edgePointEnd   = edgePointEnd   + edge_solutions(:,3).*edge_vector_direction_of_unit_cut_end;
isOnEdge = fcn_INTERNAL_isPointOnEdge(new_edgePointStart,new_edgePointEnd,edge_solutions(:,1:2), flag_do_debug, debug_fig_num);
bad_indicies = find(isOnEdge==0);
if ~isempty(bad_indicies)
    edge_solutions(bad_indicies,:) = nan;
end
end % Ends if flag_doPermutations


% Initialize outputs
sphereEdgeRadii_allPolytopes    = cell(Npolytopes, 1);
sphereEdgeCenters_allPolytopes  = cell(Npolytopes, 1);
definingBoundaries_allPolytopes = cell(Npolytopes, 1);

% List every edge of every polytope: a vertex can be stopped by an edge of
% another polytope, for example the wall around a hole
verticesOfEachEdge = vertcat(cell_array_vertices_in_edges{:});
all_edges.startPoints         = all_vertex_positions(verticesOfEachEdge(:,1),:);
all_edges.endPoints           = all_vertex_positions(verticesOfEachEdge(:,2),:);
all_edges.normals             = all_edge_normals;
all_edges.cutDirectionsStart  = all_vector_direction_of_unit_cut(verticesOfEachEdge(:,1),:);
all_edges.cutDirectionsEnd    = all_vector_direction_of_unit_cut(verticesOfEachEdge(:,2),:);
all_edges.maxCuts             = all_max_edge_cuts;
NedgesTotal = length(all_edge_normals(:,1));

for ith_polytope = 1:Npolytopes

    % The first vertex and edge of this polytope have this number, minus 1,
    % in the lists of all vertices and edges
    this_vertex_offset = find(all_vertex_polyIDs==ith_polytope,1) - 1;

    thisPolytopeVertices = vertices{ith_polytope};
    NumUniqueVerticies = length(thisPolytopeVertices(:,1))-1;

    % Initialize variables
    sphereEdgeRadii_thisPoly      = cell(NumUniqueVerticies+1,1);
    sphereEdgeCenters_thisPoly    = cell(NumUniqueVerticies+1,1);
    definingBoundaries_thisPoly   = cell(NumUniqueVerticies+1,1);

    % For each vertex, solve for the radii to all the non-participating
    % edges. Non-participating edges are those that are not to either side
    % of this vertex.
    for ith_vertex = 1:NumUniqueVerticies

        % The edges to test start with the edge ahead of this vertex's
        % edge (which is the one to the right of the vertex), and move
        % up until the one before this vertex, to the left. This omits
        % the 2 edges that meet at the vertex. For example, if there
        % are 4 edges, edge 5 is really edge 1, edge 6 is really edge
        % 2, etc. The mod function winds the numbering back.
        edgesToTest = (ith_vertex:(ith_vertex+NumUniqueVerticies-3))';
        edgesToTest = mod(edgesToTest,NumUniqueVerticies)+1 + this_vertex_offset;

        % Then all edges of the other polytopes, if there are any
        edgesOtherPolytopes = find(all_vertex_polyIDs(1:NedgesTotal)~=ith_polytope);
        edgesToTest = [edgesToTest; edgesOtherPolytopes]; %#ok<AGROW>

        % The experimental path ('2', known to fail, B037): a convex corner
        % only against the wall just beyond each neighbour (the first and
        % last of its own loop's edges above)
        if flag_convexNearOnly && ~flag_vertexIsNonConvex{ith_polytope}(ith_vertex)
            ownEdges = mod((ith_vertex:(ith_vertex+NumUniqueVerticies-3))',NumUniqueVerticies)+1 + this_vertex_offset;
            edgesToTest = unique(ownEdges([1 end]));
        end

        % Find which edges are intersecting with the current vertex
        [radiiFromVertexToEdge, sphereEdgeCenterArray, edgesConstrainingRadii] = ...
            fcn_INTERNAL_checkVertexProjectionsOntoEdges(thisPolytopeVertices, ith_vertex, unit_normal_vectors{ith_polytope}, unit_vertex_projection_vectors{ith_polytope}, edgesToTest, all_edges);

        % sort results so we can compare them next
        [sorted_edgesConstrainingRadii, index_sorted_order] = sort(edgesConstrainingRadii);
        sorted_sphereEdgeCenterArray = sphereEdgeCenterArray(index_sorted_order,:);
        sorted_radiiFromVertexToEdge = radiiFromVertexToEdge(index_sorted_order,:);

        %%%%
        % Compare to linear matrix solution (not on the faster path: it
        % only feeds the comparison table printed when debugging)
        if flag_doPermutations
        % Find edges for this vertex
        edgesThisVertex = cell_array_edges_in_vertices{ith_vertex + this_vertex_offset}; % Which edges are in this vertex?

        % Find matching permutation
        flag_hasFirstIndex = edge_permutations==edgesThisVertex(1,1);
        flag_hasSecondIndex = edge_permutations==edgesThisVertex(1,2);
        flag_permutationsContainEdges = sum(flag_hasFirstIndex,2).*sum(flag_hasSecondIndex,2);
        permutation_indices = find(flag_permutationsContainEdges);
        if isempty(permutation_indices)
            warning('on','backtrace');
            warning('A permutation was not found?. Throwing an error.');
            error('Query permutation not found?');
        end
        constrainingEdge = edge_permutations(permutation_indices,:);
        constrainingEdge(flag_hasFirstIndex(permutation_indices,:)) = 0;
        constrainingEdge(flag_hasSecondIndex(permutation_indices,:)) = 0;
        constrainingEdge = sum(constrainingEdge,2);

        this_solution = edge_solutions(permutation_indices,:);

        % Print the two methods side by side, when debugging only
        % (VertexSkeleton W009: this printed on every call, fast mode
        % included)
        if flag_do_debug
            fprintf(1,'\n\nVERTEX: %.0d\n',ith_vertex);
            fprintf(1,'Permutation method versus projection method:')
            table_data = [constrainingEdge, sorted_edgesConstrainingRadii, this_solution(:,3), sorted_radiiFromVertexToEdge, this_solution(:,1), sorted_sphereEdgeCenterArray(:,1), this_solution(:,2), sorted_sphereEdgeCenterArray(:,2)];
            fprintf(1,'\n%10s %10s %10s %10s %10s %10s %10s %10s\n','Perm Indx','Proj Indx','Perm R','Proj R','Perm Cx','Proj Cx','Perm Cy','Proj Cy'); % Headers for each column
            for ith_row = 1:size(table_data,1) % One row per line
                fprintf(1,'%10.0f %10.0f %10.3f %10.3f %10.3f %10.3f %10.3f %10.3f\n',table_data(ith_row,:));
            end
        end
        end % Ends if flag_doPermutations

        % Save matricies to cell arrays for this vertex
        sphereEdgeRadii_thisPoly{ith_vertex}     = radiiFromVertexToEdge;
        sphereEdgeCenters_thisPoly{ith_vertex}   = sphereEdgeCenterArray;
        definingBoundaries_thisPoly{ith_vertex}  = edgesConstrainingRadii;

    end

    % Repeat last value as first, since this is the repeated 1st vertex

    sphereEdgeRadii_thisPoly{end}     = sphereEdgeRadii_thisPoly{1};
    sphereEdgeCenters_thisPoly{end}   = sphereEdgeCenters_thisPoly{1};
    definingBoundaries_thisPoly{end}  = definingBoundaries_thisPoly{1};

    % Save results into all polytope structure
    sphereEdgeRadii_allPolytopes{ith_polytope}    = sphereEdgeRadii_thisPoly;
    sphereEdgeCenters_allPolytopes{ith_polytope}  = sphereEdgeCenters_thisPoly;
    definingBoundaries_allPolytopes{ith_polytope} = definingBoundaries_thisPoly;

end % Ends loop through polytopes

% Save results
if 0==flag_useCells
    sphereEdgeRadii    = sphereEdgeRadii_allPolytopes{1};
    sphereEdgeCenters  = sphereEdgeCenters_allPolytopes{1}; %#ok<NASGU> % kept for a future output
    definingBoundaries = definingBoundaries_allPolytopes{1};
else
    sphereEdgeRadii    = sphereEdgeRadii_allPolytopes;
    sphereEdgeCenters  = sphereEdgeCenters_allPolytopes; %#ok<NASGU> % kept for a future output
    definingBoundaries = definingBoundaries_allPolytopes;
end


%% Plot results?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if flag_do_plot

    % Prep the figure. Every plotting call below is given the figure,
    % layout or axes handle, so nothing can land in another figure, even
    % if MATLAB makes another figure current part way through (it can, in
    % hidden runs)
    figHandle = figure(figNum);
    clf(figHandle);

    layoutHandle = tiledlayout(figHandle,'flow');

    % Find size of vertex domain
    max_XY = max(all_vertex_positions);
    min_XY = min(all_vertex_positions);
    sizePlot = max(max_XY) - min(min_XY);
    nudge = sizePlot*0.006;


    for this_vertex = 1:length(all_vertex_positions(:,1))
        thisPoly   = all_vertex_polyIDs(this_vertex,1);
        thisVertex = all_vertex_vertexIDs(this_vertex,1);

        radiiFromVertexToEdge  = sphereEdgeRadii_allPolytopes{thisPoly}{thisVertex};
        sphereEdgeCenterArray  = sphereEdgeCenters_allPolytopes{thisPoly}{thisVertex};
        edgesConstrainingRadii = definingBoundaries_allPolytopes{thisPoly}{thisVertex};
     
        % A new tile; nexttile also makes it the figure's current axes,
        % which fcn_VSkel_plotPolytopeDetails plots into
        axesHandle = nexttile(layoutHandle);

        % Plot all the polytopes, with edge and vertex ghostlines and the
        % non-convex vertices marked
        plot_formatting = struct;
        plot_formatting.edgeGhostLines_flagOn = 1;
        plot_formatting.vertexProjectionGhostLines_flagOn = 1;
        plot_formatting.vertexIsNonConvex_flagOn = 1;
        for ith_polytope = 1:Npolytopes
            fcn_VSkel_plotPolytopeDetails(...
                vertices{ith_polytope},...
                (unit_normal_vectors{ith_polytope}), ...  % faceVectorsToPlot
                ([]), ...  % vertexVectorsToPlot
                (plot_formatting),...  % plot_formatting
                (figNum));  % fig_num

        end % Ends loop through polytopes


        % Keep the axis from this standard plot, so that all subplots are
        % same
        goodAxis = axis(axesHandle);

        % Plot the current vertex with a red circle
        plot(axesHandle,all_vertex_positions(this_vertex,1), all_vertex_positions(this_vertex,2),'ro','MarkerSize',3);

        % Plot the edge spheres, and label their centers
        for ith_sphere = 1:length(radiiFromVertexToEdge)
            circleCenter = sphereEdgeCenterArray(ith_sphere,:);
            circleRadius = radiiFromVertexToEdge(ith_sphere,1);
            circleEdge   = edgesConstrainingRadii(ith_sphere);

            % Plot the circle center as a large dot, and store the color
            h_fig = plot(axesHandle,circleCenter(1,1),circleCenter(1,2),'.','MarkerSize',20);
            colorUsed = get(h_fig,'Color');

            % Plot the circle boundary in same color
            fcn_INTERNAL_plotCircle(axesHandle, circleCenter, circleRadius, colorUsed);

            text(axesHandle,circleCenter(1,1)+nudge, circleCenter(1,2),...
                sprintf('%.0dto %.0d',thisVertex,circleEdge), 'Color',colorUsed);
        end

        % Make axis back to before
        axis(axesHandle,goodAxis);
        title(axesHandle,sprintf('Poly: %.0d, Vertex: %.0d', thisPoly, thisVertex));
    end
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends INTERNAL_fcn_findUnitDirectionVectors



%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§

%% fcn_INTERNAL_checkVertexProjectionsOntoEdges
function [radiiFromVertexToEdge, sphereCenterArray, edgesConstrainingRadii] = ...
            fcn_INTERNAL_checkVertexProjectionsOntoEdges(vertices, ith_vertex, unit_normal_vectors, unit_vertex_projection_vectors, edgesToTest, all_edges)

% This function loops through edges and checks to see if the test vertex,
% given by vertexPoint, would ever be tangent to each edge. The vertices and
% vectors are those of the vertex's own polytope; edgesToTest are row
% numbers in all_edges, which lists the edges of all polytopes.

flag_do_debug = 0;
debug_fig_num = 67676;

vertexPoint = vertices(ith_vertex,:);
vertexNormal = unit_normal_vectors(ith_vertex,:);
vertexProjection = unit_vertex_projection_vectors(ith_vertex,:);
NedgesToTest = length(edgesToTest);

% Initialize arrays for outputs
radiiFromVertexToEdge  = zeros(NedgesToTest,1);
edgesConstrainingRadii = zeros(NedgesToTest,1);
sphereCenterArray      = zeros(NedgesToTest,2);

% % What is the maximum vertex distance? This is the most the vertex can move
% % before its edge disappears. It will be the minimum of all the edges to
% % which it belongs.
% previousEdge = mod(ith_vertex-2,NumUniqueVerticies)+1;
% maxAllowableVertexDistance = min(max_edge_cuts(ith_vertex),max_edge_cuts(previousEdge));

% Loop through non-participating edges.
for ith_edge = 1:length(edgesToTest)
    current_edge   = edgesToTest(ith_edge,1);
    edgePointStart = all_edges.startPoints(current_edge,:);
    edgePointEnd   = all_edges.endPoints(current_edge,:);
    edgeNormal     = all_edges.normals(current_edge,:);
    edge_vector_direction_of_unit_cut_start = all_edges.cutDirectionsStart(current_edge,:);
    edge_vector_direction_of_unit_cut_end   = all_edges.cutDirectionsEnd(current_edge,:);

    % Keep the minimum of the current vertex allowable cut distance, and the
    % test edge's minimum distance.
    % maxAllowableDistance = min(maxAllowableVertexDistance,max_edge_cuts(current_edge));
    maxAllowableDistance = all_edges.maxCuts(current_edge);


    % For debugging
    if 1==flag_do_debug
        debugFigHandle = figure(debug_fig_num);
        clf(debugFigHandle);

        plot_formatting = struct;
        plot_formatting.edgeGhostLines_flagOn = 1;
        plot_formatting.vertexProjectionGhostLines_flagOn = 1;
        fcn_VSkel_plotPolytopeDetails(...
            vertices,...
            (unit_normal_vectors), ...  % faceVectorsToPlot
            (unit_vertex_projection_vectors), ...  % vertexVectorsToPlot
            (plot_formatting),...  % plot_formatting
            (debug_fig_num));  % fig_num

        % The axes just drawn into, given to every plotting call below
        debugAxesHandle = fcn_INTERNAL_figureAxes(debugFigHandle);
        goodAxis = axis(debugAxesHandle);

        title(debugAxesHandle,sprintf('Vertex: %.0d, Edge: %.0d',ith_vertex, current_edge));

        % Plot the current vertex with a red circle
        plot(debugAxesHandle,vertices(ith_vertex,1),vertices(ith_vertex,2),'ro','Linewidth',2, 'MarkerSize',10);

        % Plot the edge being tested in some color, and save the color for
        % later
        edgeData = [edgePointStart; edgePointEnd];
        h_fig = plot(debugAxesHandle,edgeData(:,1),edgeData(:,2),'-','Linewidth',5);
        colorUsed = get(h_fig,'Color');


    end


    % See derivation in PPT documentation for the equations below.
    % Requires diagrams to explain where they come from
    denominator = sum(((vertexNormal - edgeNormal).*vertexProjection),2);
    if abs(denominator)<1E-10
        d = nan;
    else
        d = sum((vertexPoint - edgePointStart).*(edgeNormal),2) / denominator;
    end

    r = d*sum(vertexProjection.*vertexNormal,2);

    % If cut size (radius) is greater than max, set to NaN
    if r>(maxAllowableDistance+eps*1E4) || r<=(0+eps*1E4)
        d = nan;
        r = nan;
    end

    % The sphere's center will be the projection from the vertex
    % point by distance d
    sphereCenter = vertexPoint + vertexProjection*d;

    % Do we need to check if the radius (e.g. the cut distance) is valid?
    if ~isnan(r)
        % Check to see if point is on edge by projecting it back toward
        % the edge by the radius times the edgeNormal
        contactPoint = sphereCenter - edgeNormal*r;


        % For debugging
        if 1==flag_do_debug
            debugAxesHandle = fcn_INTERNAL_figureAxes(figure(debug_fig_num));

            % Plot the circle center as a large dot, and store the color
            plot(debugAxesHandle,sphereCenter(1,1),sphereCenter(1,2),'.','MarkerSize',20,'Color',colorUsed);

            % Plot the circle boundary in same color
            fcn_INTERNAL_plotCircle(debugAxesHandle, sphereCenter, r, colorUsed);

            % Plot the contact point
            plot(debugAxesHandle,contactPoint(1,1),contactPoint(1,2),'.','MarkerSize',30, 'Color',colorUsed);
        end


        % Check if sphereCenter is valid by checking if it is on the edge
        % created by projecting the edge "inward" by the cut distance
        new_edgePointStart = edgePointStart + r*edge_vector_direction_of_unit_cut_start;
        new_edgePointEnd   = edgePointEnd   + r*edge_vector_direction_of_unit_cut_end;

        isOnEdge = fcn_INTERNAL_isPointOnEdge(new_edgePointStart,new_edgePointEnd,sphereCenter, flag_do_debug, debug_fig_num);
        if 1==flag_do_debug
            debugAxesHandle = fcn_INTERNAL_figureAxes(figure(debug_fig_num));
            axis(debugAxesHandle,goodAxis);
            title(debugAxesHandle,sprintf('Vertex: %.0d, Edge: %.0d, isOnEdge: %.0f',ith_vertex, current_edge,  isOnEdge));
        end
        if ~isOnEdge
            r = nan;
            sphereCenter = [nan nan];
        end

    else
        isOnEdge = 0;
    end

    if 1==flag_do_debug
        debugAxesHandle = fcn_INTERNAL_figureAxes(figure(debug_fig_num));
        title(debugAxesHandle,sprintf('Vertex: %.0d, Edge: %.0d, isOnEdge: %.0f',ith_vertex, current_edge,  isOnEdge));
    end

    % Save results to matricies
    radiiFromVertexToEdge(ith_edge,1)  = r;
    sphereCenterArray(ith_edge,:) = sphereCenter;
    edgesConstrainingRadii(ith_edge,1) = current_edge;
end

end % Ends fcn_INTERNAL_checkVertexProjectionsOntoEdges

%% fcn_INTERNAL_isPointOnEdge
function isOnEdge = fcn_INTERNAL_isPointOnEdge(edgeStart,edgeEnd,testPoint, flag_do_debug, debug_fig_num)
NtestPoints = length(testPoint(:,1));
isOnEdge = ones(NtestPoints,1);

methodToCheck = 1;
tolerance = 1E-5;

edgeLength     = real(sum((edgeEnd - edgeStart).^2,2).^0.5);

% For debugging

if 1==flag_do_debug && 1==NtestPoints
    debugAxesHandle = fcn_INTERNAL_figureAxes(figure(debug_fig_num));

    inputdata = [edgeStart; edgeEnd];
    h_fig = plot(debugAxesHandle,inputdata(:,1),inputdata(:,2),'.-','MarkerSize',10,'LineWidth',3);
    colorUsed = get(h_fig,'Color');
end

if methodToCheck==1
    % Use vector projection
    edgeVector = edgeEnd - edgeStart;
    testVector = testPoint - edgeStart;
    unit_edgeVector = edgeVector./edgeLength;


    % Do dot product to see if within length
    dotProduct = sum(unit_edgeVector.*testVector,2);
    flags_notInLength =  (dotProduct<(0-tolerance)) + (dotProduct>(edgeLength+tolerance));
    isOnEdge(find(flags_notInLength>0)) = 0; %#ok<FNDSB>

    % Do dot product to see if not orthogonal
    ortho_edgeVector = unit_edgeVector*[0 1; -1 0];
    dotProduct = sum(ortho_edgeVector.*testVector,2);
    flags_notOrthogonal = (dotProduct<(0-tolerance)) + (dotProduct>(0+tolerance));
    isOnEdge(find(flags_notOrthogonal>0)) = 0; %#ok<FNDSB>
else

    % Use the triangle inequality to check if test point is on edge
    pointDistances = sum((testPoint - edgeStart).^2,2).^0.5 + sum((testPoint - edgeEnd).^2,2).^0.5;
    offsetError = abs(edgeLength - pointDistances);
    if offsetError>tolerance
        isOnEdge = 0;
    else
        isOnEdge = 1;
    end
end

if 1==flag_do_debug && 1==NtestPoints
    debugAxesHandle = fcn_INTERNAL_figureAxes(figure(debug_fig_num));
    if 1==isOnEdge
        plot(debugAxesHandle,testPoint(:,1),testPoint(:,2),'o','MarkerSize',20,'Color',colorUsed);
    else
        plot(debugAxesHandle,testPoint(:,1),testPoint(:,2),'x','MarkerSize',20,'Color',[1 0 0]);
    end
end

end % Ends fcn_INTERNAL_isPointOnEdge

%% fcn_INTERNAL_figureAxes
function axesHandle = fcn_INTERNAL_figureAxes(figHandle)
% The figure's current axes, so that a plot goes over what is already
% drawn there; if the figure has no axes yet, new axes are made in it.
% Used by the debugging plots, so each plotting call can be given the
% axes handle.
axesHandle = get(figHandle,'CurrentAxes');
if isempty(axesHandle)
    axesHandle = axes('Parent',figHandle);
end
end % Ends fcn_INTERNAL_figureAxes

%% fcn_INTERNAL_det3
function detValues = fcn_INTERNAL_det3(a1, b1, c1, a2, b2, c2, a3, b3, c3)
% The determinants of many 3 x 3 matrices at once: row k of the inputs
% holds one matrix, whose rows are [a1 b1 c1], [a2 b2 c2], [a3 b3 c3]
% (expansion along the first row)
detValues = a1.*(b2.*c3 - b3.*c2) - b1.*(a2.*c3 - a3.*c2) + c1.*(a2.*b3 - a3.*b2);
end % Ends fcn_INTERNAL_det3

%% fcn_INTERNAL_plotCircle
function fcn_INTERNAL_plotCircle(axesHandle, circleCenter, circleRadius, circleColor)
% Draws one circle's boundary as a line in the given axes and colour.
% Replaces the GeometryClass call fcn_geometry_plotCircle, so this library
% needs no other repo for its plots (VertexSkeleton W040).
angles = linspace(0, 2*pi, 629)';
plot(axesHandle, circleCenter(1,1) + circleRadius*cos(angles), ...
    circleCenter(1,2) + circleRadius*sin(angles), '-', 'Color', circleColor);
end % Ends fcn_INTERNAL_plotCircle

