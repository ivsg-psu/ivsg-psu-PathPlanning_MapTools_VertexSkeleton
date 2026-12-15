function [unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure, figNumPositional, options)
%% fcn_VSkel_polytopeFindUnitDirectionVectors
% finds the vector_direction_of_unit_cut to use out of each vertex point,
% e.g. the direction and distance needed to move each point, given a
% unit edge cut
%
% FORMAT:
%
% [unit_normal_vectors, unit_vertex_projection_vectors,...
%     vector_direction_of_unit_cut, flag_vertexIsNonConvex] = ...
%     fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeStructure, (FigNum=figNum))
%
% The older positional form (polytopeStructure, fig_num) still works, for
% existing callers; it will be removed once no caller uses it. Either form
% takes any of the three kinds of polytopeStructure below.
%
% Old input name -> new option name: fig_num (positional; figNumPositional inside the code) -> FigNum
%
% INPUTS:
%
%     polytopeStructure: EITHER (2D form) a (M+1)-by-2 matrix of xy
%     points with row 1 = row M+1, where M is the number of vertices of one
%     closed polytope. All outputs are then (M+1)-by-2 (or (M+1)-by-1),
%     one row per row of the matrix. This is the form the 2D vertex
%     skeleton functions use.
%
%     OR (2D form, several polytopes) a cell array with one such matrix per
%     polytope. Each output is then a cell array with one cell per polytope,
%     in the same order.
%
%     OR (structure form) a structure containing the vertices and faces in
%     the MATLAB "patch" format, saved in a subfield called polyPatch, e.g.
%          allVertices = polytopeStructure.polyPatch.Vertices;
%          allFaces    = polytopeStructure.polyPatch.Faces;
%
%     There are 2 required substructures that contain the above format:
%
%          polytopeStructure.polyPatch: contains a patch representation for
%          all polytopes together, which includes in 3D all faces
%
%          polytopeStructure.subPolyPatch(ith_face): for each face,
%          contains a patch representation using vertices for just that
%          face. In 2D, this corresponds to each object.
%
%    (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot results. If set to -1, skips any
%      input checking or debugging, no figures will be generated, and sets
%      up code to maximize speed. Default is [] (no plot).
%
% OUTPUTS:
%
%     unit_normal_vectors: an (M+1)-by-2 matrix of the unit vectors that
%     point inward as measured from one vertex to the next. The vector is
%     assumed to be attached to the start of the edge given by vertex M.
%
%     unit_vertex_projection_vectors: a cell array of M, where each index 1:M
%     stores a N x 2 array of the unit vectors that point
%     away from the vertices into the nested shape inside, with M = 1 being
%     the starting unit vectors and N being smaller and smaller for each M value.
%
%     unit_vertex_projection_vectors: an (M+1)-by-2 matrix of the unit
%     vectors that project in the direction that each of the M verticies
%     will move. The vector is assumed to be attached to the start of the
%     edge given by vertex M.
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
%     For a structure, unit_normal_vectors has one row per edge (2D) or face
%     (3D), and the vertex outputs have one row per unique vertex. Where
%     polygons or faces share a vertex, it can move in a different direction
%     for each of them. Then the two vertex vector outputs are cell arrays,
%     one cell per vertex, with one row per direction; and, in 2D,
%     flag_vertexIsNonConvex is true if the vertex is not convex in any of
%     the polygons that use it.
%
% DEPENDENCIES:
%
%     fcn_VSkel_checkInput
%
% % EXAMPLES:
% For additional examples, see: script_test_fcn_VSkel_polytopeFindUnitDirectionVectors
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
% 2025_05_14 by Sean Brennan
% -- added case where calcualtions can include line segments
% 2025_05_14 by Sean Brennan
% -- added case where calcualtions can include one point
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- both-form input (VertexSkeleton D008, bug B001): a vertex matrix
%    % runs the 2D calculation of 2025_05_16 (commit d183829), now in
%    % fcn_INTERNAL_findUnitDirectionVectors2D, so the 2D vertex skeleton
%    % functions work again; a polytope structure runs the newer code
% -- the debug plot at the start is drawn only for a structure input
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- a cell array of vertex matrices works again, as it did up to 2025_05_24
%    % (VertexSkeleton B014)
% -- a 2D structure works when polygons share vertices (VertexSkeleton
%    % B015), when it is only one point (B016), and when a vertex lies on a
%    % straight wall (B017)
% -- for a structure, unit_vertex_projection_vectors have length 1; they
%    % were equal to the cut vectors (W009)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (FigNum last), as in the IVSG template; the
%   % older positional form still works (VertexSkeleton W006, D020). The
%   % first input still takes a vertex matrix, a cell array of them, or a
%   % polytope structure
% - two unused inputs of fcn_INTERNAL_calcUnitCuts are marked ~, and an
%   % unused check value is marked, so the Code Analyzer is clean
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1: the plots keep their figure and axes
%   % handles and give them to every plotting call (no more gca; the
%   % view calls name their axes) (VertexSkeleton W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the old positional figure-number input is now called figNumPositional
%   % (it was fig_num), without the underscore the template asks to avoid;
%   % callers are unchanged (VertexSkeleton W036, Q108)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the 3D face normal comes from the new internal fcn_INTERNAL_findPlaneNormal
%   % (the same arithmetic), not GeometryClass (VertexSkeleton W040)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - inputs checked by fcn_VSkel_checkInput (in the arguments block where the
%   % input is required), not DebugTools; the library needs no other repo
%   % (VertexSkeleton W041, D053)


% TO DO
% - Not run by any test (coverage 2026-12-15, W014): lines 201-203, 239-241, 267, 290, 296-311, 379 (debug printing and plots), 436-438 and 449-451 (cannot be reached: fewer than one vertex fails earlier), 536, 539, 601, 661, 744-745, 893 (3D errors), 670-672 (neither 2D nor 3D), 757-820 (old 3D code, if 1==0); fcn_INTERNAL_findPlaneNormal (3D only, not reached); left as they are


% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call, and the first input can still be a matrix, a cell
% array, or a structure. The real input checks are in the gated section
% below, which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    polytopeStructure
    figNumPositional = [] % old positional form, kept for existing callers
    options.FigNum = []   % new Name=Value form; figure to plot in, -1 for fast mode
end

% Merge the two forms of the figure number. Giving it both ways is an
% error; otherwise use the one given (an empty one counts as not given).
if isempty(options.FigNum)
    figNum = figNumPositional;
elseif isempty(figNumPositional)
    figNum = options.FigNum;
else
    error('The figure number was given twice: give either the positional fig_num or FigNum=..., not both.');
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figure number is given a
% value of -1, which is not a valid figure number.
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
    debug_fig_num = 999978; %#ok<NASGU>
else
    debug_fig_num = []; %#ok<NASGU>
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

        % Check the polytopeStructure input
        if ~iscell(polytopeStructure) && ~isstruct(polytopeStructure)
            fcn_VSkel_checkInput(...
                polytopeStructure, '2or3column_of_numbers');
        end

    end
end

% Does user want to show the plots?
flag_do_plot = 0; % Default is no plotting
if ~isempty(figNum) && (0==flag_max_speed) % Only create a figure if NOT maximizing speed
    flag_do_plot = 1; % Set flag to do plotting
elseif flag_do_debug % If in debug mode, do plotting but to an arbitrary figure number
    fig = figure;
    figNum = fig.Number; % the plot at the end draws into figNum
    flag_do_plot = 1;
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

% 2D form: a vertex matrix (not a structure) uses the 2D calculation of
% 2025_05_16, which the 2D vertex skeleton functions are built on. Its
% outputs have one row per row of the vertex matrix.
if isnumeric(polytopeStructure)
    vertices = polytopeStructure;
    [unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex] = ...
        fcn_INTERNAL_findUnitDirectionVectors2D(vertices);

    if flag_do_plot
        fcn_INTERNAL_plot2D(vertices, unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, figNum);
    end
    if flag_do_debug
        fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
    end
    return
end

% 2D form with several polytopes: the same calculation for each cell
if iscell(polytopeStructure)
    Npolytopes = length(polytopeStructure);
    unit_normal_vectors            = cell(Npolytopes,1);
    unit_vertex_projection_vectors = cell(Npolytopes,1);
    vector_direction_of_unit_cut   = cell(Npolytopes,1);
    flag_vertexIsNonConvex         = cell(Npolytopes,1);
    for ith_polytope = 1:Npolytopes
        vertices = polytopeStructure{ith_polytope};
        [unit_normal_vectors{ith_polytope}, unit_vertex_projection_vectors{ith_polytope}, ...
            vector_direction_of_unit_cut{ith_polytope}, flag_vertexIsNonConvex{ith_polytope}] = ...
            fcn_INTERNAL_findUnitDirectionVectors2D(vertices);

        if flag_do_plot
            fcn_INTERNAL_plot2D(vertices, unit_normal_vectors{ith_polytope}, vector_direction_of_unit_cut{ith_polytope}, flag_vertexIsNonConvex{ith_polytope}, figNum);
        end
    end
    if flag_do_debug
        fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
    end
    return
end

if 1==flag_do_debug
    debug_fig_temp = 8575;
    debugFigHandle = figure(debug_fig_temp);
    clf(debugFigHandle);

    plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
    plot_formatting.vertices_plot.faceLabels_flagOn   = 1;

    fcn_VSkel_plotPolytopeDetails(...
        polytopeStructure,...
        ([]), ...  % unit_normal_vectors
        ([]), ...  % unit_vertex_projection_vectors
        (plot_formatting),... % plot_formatting
        (debug_fig_temp));  % fig_num

    % Turn the axes just drawn into (by handle) to the 3D view
    view(get(debugFigHandle,'CurrentAxes'),3)
end

% Calculate the faces for each vertex
[allVertices, allEdges, allFaces, facesForEachVertex, edgesTouchingEachVertex_intoVertex, edgesTouchingEachVertex_outofVertex, facesEachEdge] = fcn_INTERNAL_findFacesForEachVertex(polytopeStructure);

% Calculate the unit vectors for each edge/face
[unit_normal_vectors_allFaces, base_points] = fcn_INTERNAL_calcNormalVectors(allVertices, allEdges, allFaces); %#ok<ASGLU>

% Calculate the vector cut directions from unit vector
vector_direction_of_unit_cut_allVertices = fcn_INTERNAL_calcUnitCuts(allVertices, allEdges, allFaces, unit_normal_vectors_allFaces, facesForEachVertex, facesEachEdge, edgesTouchingEachVertex_intoVertex, edgesTouchingEachVertex_outofVertex);

% The unit projection vectors point the same way as the cut vectors, but
% have length 1 (VertexSkeleton W009: they were the cut vectors themselves)
if iscell(vector_direction_of_unit_cut_allVertices)
    unit_vertex_projection_vectors = cellfun(@(theseCuts) theseCuts./sum(theseCuts.^2,2).^0.5, ...
        vector_direction_of_unit_cut_allVertices, 'UniformOutput', false);
else
    unit_vertex_projection_vectors = vector_direction_of_unit_cut_allVertices./sum(vector_direction_of_unit_cut_allVertices.^2,2).^0.5;
end

% Calculate if the vertex is convex
flag_vertexIsNonConvex_allPolys = fcn_INTERNAL_calcNonConvexVertex(edgesTouchingEachVertex_intoVertex, edgesTouchingEachVertex_outofVertex, unit_normal_vectors_allFaces);


% Save results
unit_normal_vectors            = unit_normal_vectors_allFaces;
vector_direction_of_unit_cut   = vector_direction_of_unit_cut_allVertices;
flag_vertexIsNonConvex         = flag_vertexIsNonConvex_allPolys;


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

    plot_formatting.vertices_plot.vertexLabels_flagOn = 1;
    plot_formatting.vertices_plot.faceLabels_flagOn   = 1;
    plot_formatting.vertexIsNonConvex_flagOn          = 1;

    % The plotting function gives back its figure; its current axes are
    % the ones just drawn into, and are given to the view call below
    figHandle = fcn_VSkel_plotPolytopeDetails(...
       polytopeStructure,...
       (unit_normal_vectors), ...  % unit_normal_vectors
       (vector_direction_of_unit_cut), ...  % unit_vertex_projection_vectors
       (plot_formatting),... % plot_formatting
       (figNum));  % fig_num
    axesHandle = get(figHandle,'CurrentAxes');

    allVertices = polytopeStructure.polyPatch.Vertices;
    dimension_of_points = length(allVertices(1,:));
    if 3==dimension_of_points
        view(axesHandle,3)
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

%% fcn_INTERNAL_findUnitDirectionVectors2D
function [unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex] = ...
    fcn_INTERNAL_findUnitDirectionVectors2D(vertices)
% The 2D calculation from 2025_05_16 (commit d183829), unchanged. The
% input is a closed (M+1)-by-2 vertex matrix (row 1 = row M+1); every
% output has one row per row of that matrix.

% Is this 2D or 3D
dimension_of_points = length(vertices(1,:));
NumUniqueVerticies = length(vertices(:,1))-1;

% Calculate the unit vectors for each edge
if 2==dimension_of_points
    % find distances and unit vectors from vertex to vertex
    difference_vertex_to_vertex = vertices(2:end,:)-vertices(1:end-1,:);
    distances_vertex_to_vertex = sum(difference_vertex_to_vertex.^2,2).^0.5;
    unit_vectors_vertex_to_vertex = difference_vertex_to_vertex./distances_vertex_to_vertex;

    % Repeat last vector so it has same length as points
    unit_vectors_vertex_to_vertex = [unit_vectors_vertex_to_vertex; unit_vectors_vertex_to_vertex(1,:)];

    % Rotate by 90 degrees to get unit normal vectors
    unit_normal_vectors = unit_vectors_vertex_to_vertex*[0 1; -1 0];

    % Find the unit_vertex_projection_vectors
    if NumUniqueVerticies>2
        pseudo_vertex_projection_vectors = (unit_normal_vectors(2:end,:) + unit_normal_vectors(1:end-1,:))/2;
        pseudo_vertex_projection_vectors = [pseudo_vertex_projection_vectors(end,:);pseudo_vertex_projection_vectors];  % vector 1 is the same as the last one
        pseudo_vertex_projection_vector_lengths = sum(pseudo_vertex_projection_vectors.^2,2).^0.5;
        unit_vertex_projection_vectors = pseudo_vertex_projection_vectors./pseudo_vertex_projection_vector_lengths;
    elseif NumUniqueVerticies==2 % Line segment
        pseudo_vertex_projection_vectors = unit_vectors_vertex_to_vertex;
        pseudo_vertex_projection_vector_lengths = sum(pseudo_vertex_projection_vectors.^2,2).^0.5;
        unit_vertex_projection_vectors = pseudo_vertex_projection_vectors./pseudo_vertex_projection_vector_lengths;
    elseif NumUniqueVerticies==1 % Point
        pseudo_vertex_projection_vectors = zeros(size(unit_vectors_vertex_to_vertex));
        unit_vertex_projection_vectors = pseudo_vertex_projection_vectors;
    else
        warning('on','backtrace');
        warning('Expecting 1 or more points, but no vertices are available for vertex projection calculations! Throwing an error');
        error('Do not know how to calculate vertex projection for one point!')
    end

    % Find the vector direction of unit cuts
    % See the documentation.
    if NumUniqueVerticies>2
        vector_sums = sum(unit_normal_vectors.*unit_vertex_projection_vectors,2);
        d = 1./vector_sums;
    elseif NumUniqueVerticies==2 || NumUniqueVerticies==1 % Line segment or point
        d = 1;
    else
        warning('on','backtrace');
        warning('Expecting 2 or more points, but less than 2 are available for vertex projection calculations! Throwing an error');
        error('Do not know how to calculate vertex projection for one point!')
    end
    vector_direction_of_unit_cut = d.*unit_vertex_projection_vectors;

    % Check which ones are NOT convex. This is done by doing cross product of
    % vectors in sequence to see if their unit normals are in same or
    % opposite directions
    cross_products = cross([unit_normal_vectors(1:end-1,:) zeros(NumUniqueVerticies,1)],[unit_normal_vectors(2:end,:) zeros(NumUniqueVerticies,1)],2);
    cross_products = [cross_products(end,:); cross_products];
    cross_product_results = cross_products(:,3);
    flag_vertexIsNonConvex = cross_product_results<0;
else
    warning('on','backtrace');
    warning('A vector was given that has dimension: %.0d, where 2D was expected',dimension_of_points);
    error('Function not yet coded for anything other than 2D');
end

end % Ends fcn_INTERNAL_findUnitDirectionVectors2D

%% fcn_INTERNAL_plot2D
function fcn_INTERNAL_plot2D(vertices, unit_normal_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, fig_num)
% Plots the 2D form's results: the polytope, the inward unit normal of
% each edge (drawn at the edge's middle), and the direction each vertex
% moves for a unit cut. Non-convex vertices are circled.
% (The 2025_05_16 code called an older form of fcn_VSkel_plotPolytopeDetails
% that no longer exists, so the 2D form draws its own plot.)
% The figure's current axes (new axes if it has none), given to every
% plotting call below; never gca, which can point to another figure in
% hidden runs
figHandle = figure(fig_num);
ah = get(figHandle,'CurrentAxes');
if isempty(ah)
    ah = axes('Parent',figHandle);
end
hold(ah,'on');
grid(ah,'on');
axis(ah,'equal');
plot(ah, vertices(:,1), vertices(:,2), 'k.-', 'LineWidth', 2, 'MarkerSize', 20);
edgeMiddles = (vertices(1:end-1,:) + vertices(2:end,:))/2;
quiver(ah, edgeMiddles(:,1), edgeMiddles(:,2), unit_normal_vectors(1:end-1,1), unit_normal_vectors(1:end-1,2), 0, 'b');
quiver(ah, vertices(:,1), vertices(:,2), vector_direction_of_unit_cut(:,1), vector_direction_of_unit_cut(:,2), 0, 'r');
nonConvex = logical(flag_vertexIsNonConvex);
plot(ah, vertices(nonConvex,1), vertices(nonConvex,2), 'mo', 'MarkerSize', 12, 'LineWidth', 2);
end % Ends fcn_INTERNAL_plot2D

%% fcn_INTERNAL_findFacesForEachVertex
function [allVertices, allEdges, allFaces, ...
    facesTouchingEachVertex, edgesTouchingEachVertex_intoVertex, edgesTouchingEachVertex_outofVertex, facesEachEdge] = fcn_INTERNAL_findFacesForEachVertex(polytopeStructure)
% Finds which faces each vertex belongs to so that, in subsequent steps,
% one can find the projection vectors. 
% 
% In 2D, the "faces" are the edges that are defined from each vertex.
% In 3D, the faces are the true faces of the 3D object

% Define commonly used variables
allVertices = polytopeStructure.polyPatch.Vertices;
allFaces    = polytopeStructure.polyPatch.Faces;
dimension_of_points = length(allVertices(1,:));
Nvertices = length(allVertices(:,1));

% Fill in all the edges. Each edge is a list of indices as 2 columns, where
% the index in column 1 is the point index the edge starts, and the index
% in column 2 is the point index where the edge ends. 
%
% The faces_each_edge is a listing of the face in which the edge came from.

% In 2D, the "faces" structure is really the edges. We need to build this
% from the saved faces
allEdges = []; % Initialize output
sourceFaceForEdge = []; % Initialize output
for ith_subFace = 1:length(polytopeStructure.subPolyPatch)
    thisFace = polytopeStructure.subPolyPatch(ith_subFace).Faces;
    allEdges = [allEdges; thisFace];        %#ok<AGROW>
    sourceFaceForEdge = [sourceFaceForEdge; ith_subFace*ones(length(thisFace(:,1)),1)]; %#ok<AGROW>
end

facesEachEdge = nan(length(allEdges(:,1)),2);
if 3==dimension_of_points
    % Find matching faces, since each edge has 2
    for ith_edge = 1:length(allEdges(:,1))
        thisEdge = allEdges(ith_edge,:);
        facesEachEdge(ith_edge,1) = sourceFaceForEdge(ith_edge,1);
        edgeBackwards = fliplr(thisEdge);
        [~,rowIndex] = intersect(allEdges,edgeBackwards,'rows');
        if isempty(rowIndex)
            error('Edge found in 3D that has no matching reverse traversal.')
        end
        if length(rowIndex)>2
            error('More than two faces in 3D found that share the same edge.');
        end
        facesEachEdge(ith_edge,2) = sourceFaceForEdge(rowIndex,1);
    
    end
else
    
end

if 2==dimension_of_points
    % Each polygon that uses a vertex has one edge into it and one edge out
    % of it. Polygons can share vertices, so find how many polygons use the
    % most-used vertex (this is 1 if no vertices are shared)
    allFaces = allEdges;
    NpolygonsEachVertex = accumarray(allEdges(:,1),1,[Nvertices 1]);
    mostPolygons = max(NpolygonsEachVertex);
    % Initialize outputs. Column k of the edge lists is for the k-th polygon
    % that uses the vertex; unused columns stay NaN.
    facesTouchingEachVertex      = nan(Nvertices, 2*mostPolygons);
    edgesTouchingEachVertex_intoVertex = nan(Nvertices, mostPolygons);
    edgesTouchingEachVertex_outofVertex   = nan(Nvertices, mostPolygons);
else
    % Use group counts to figure out how many times each vertex appears 
    [GC,~] = groupcounts(reshape(allFaces,[],1));
    LongestFace = max(GC);

    % Initialize outputs
    facesTouchingEachVertex      = nan(Nvertices, LongestFace);
    edgesTouchingEachVertex_intoVertex = nan(Nvertices, LongestFace);
    edgesTouchingEachVertex_outofVertex   = nan(Nvertices, LongestFace);
end


% Loop through vertices, finding which faces are involved
for ith_vertex = 1:Nvertices
    % Find all faces that use this vertex
    flag_facesWithThisVertex      = allFaces==ith_vertex;
    flag_edgesWithThisVertex_atStart = allEdges(:,1)==ith_vertex;
    flag_edgesWithThisVertex_atEnd   = allEdges(:,2)==ith_vertex;
    
    summedFlags = sum(flag_facesWithThisVertex,2);
    facesWithThisVertex         = (find(summedFlags))';
    edgesWithThisVertex_atStart = (find(flag_edgesWithThisVertex_atStart))';
    edgesWithThisVertex_atEnd   = (find(flag_edgesWithThisVertex_atEnd))';
    
    if 2==dimension_of_points
        NpolygonsThisVertex = length(edgesWithThisVertex_atStart);
        if 0==NpolygonsThisVertex || NpolygonsThisVertex~=length(edgesWithThisVertex_atEnd)
            error('Vertex %.0d is not part of a closed polygon: it has %.0d edges into it and %.0d edges out of it.',...
                ith_vertex, length(edgesWithThisVertex_atEnd), NpolygonsThisVertex);
        end

        % The edges are listed polygon by polygon, so the k-th edge into the
        % vertex and the k-th edge out of it belong to the same polygon
        facesTouchingEachVertex(ith_vertex,1:length(facesWithThisVertex)) = facesWithThisVertex;
        edgesTouchingEachVertex_intoVertex(ith_vertex,1:NpolygonsThisVertex) = edgesWithThisVertex_atEnd;
        edgesTouchingEachVertex_outofVertex(ith_vertex,1:NpolygonsThisVertex)   = edgesWithThisVertex_atStart;
    else
        NfacesThisVertex = length(facesWithThisVertex);
        facesTouchingEachVertex(ith_vertex,1:NfacesThisVertex)      = facesWithThisVertex;
        NedgesThisVertex = length(edgesWithThisVertex_atEnd);
        if NedgesThisVertex~=length(edgesWithThisVertex_atStart)
            error('Incompatible number of edges into and out of a vertex');
        end
        edgesTouchingEachVertex_intoVertex(ith_vertex,1:NedgesThisVertex) = edgesWithThisVertex_atEnd;
        edgesTouchingEachVertex_outofVertex(ith_vertex,1:NedgesThisVertex)   = edgesWithThisVertex_atStart;

    end


end % Ends for loop

end % Ends fcn_INTERNAL_findFacesForEachVertex


%% fcn_INTERNAL_calcNormalVectors
function [unit_normal_vectors_allFaces, base_points] = fcn_INTERNAL_calcNormalVectors(allVertices, allEdges, allFaces)
% Calculates the unit normal vectors.
% In 2D, this is the unit normal vector to each edge
% In 3D, this is the unit normal vector to the plane


debug_fig = [];

% Is this 2D or 3D?
dimension_of_points = length(allVertices(1,:));

% Is this a 2D (edge) or 3D (face) calculation?
if 2==dimension_of_points
    % Calculate the unit vectors for each edge
    % Get all the indicies for all faces
    startPointIndices = allEdges(:,1);
    endPointIndicies  = allEdges(:,2);
    startVerticies = allVertices(startPointIndices,:);
    endVerticies   = allVertices(endPointIndicies,:);
    base_points = (startVerticies + endVerticies)./2;

    % find distances and unit vectors from vertex to vertex
    difference_vertex_to_vertex = endVerticies - startVerticies;
    distances_vertex_to_vertex = sum(difference_vertex_to_vertex.^2,2).^0.5;
    unit_vectors_vertex_to_vertex = difference_vertex_to_vertex./distances_vertex_to_vertex;

    % Rotate by 90 degrees to get unit normal vectors
    unit_normal_vectors_allFaces = unit_vectors_vertex_to_vertex*[0 1; -1 0];

elseif 3==dimension_of_points
    % Initialize outputs
    Nfaces    = length(allFaces(:,1));
    unit_normal_vectors_allFaces = nan(Nfaces, 3);
    base_points = nan(Nfaces,3);

    % If 3D, have to loop through faces
    % Loop through faces
    for ith_face = 1:Nfaces
        thisFace = allFaces(ith_face,:);
        thisFace = thisFace(~isnan(thisFace));
        thisFaceVertices = allVertices(thisFace,:);

        % Find normal vector for this face
        % (all ones in flags_in_magnitude_agreement: the face is flat)
        [unit_normal_vector, base_point, flags_in_magnitude_agreement] = fcn_INTERNAL_findPlaneNormal(thisFaceVertices);
        if ~all(flags_in_magnitude_agreement==1)
            error('Face specification given where all the points were not in the same planar face. Unable to proceed.');
        end
        unit_normal_vectors_allFaces(ith_face,:) = unit_normal_vector;
        base_points(ith_face,:) = base_point;



    end
else
    warning('on','backtrace');
    warning('A vector was given that has dimension: %.0d, where 2D was expected',dimension_of_points);
    error('Function not yet coded for anything other than 2D');
end


end % Ends fcn_INTERNAL_calcNormalVectors

%% fcn_INTERNAL_calcUnitCuts
function vector_direction_of_unit_cut_allVertices = fcn_INTERNAL_calcUnitCuts(allVertices, ~, allFaces, unit_normal_vectors_allFaces, facesForEachVertex, ~, edgesTouchingEachVertex_intoVertex, edgesTouchingEachVertex_outofVertex)
% The 2nd input (allEdges) and the 6th (facesEachEdge) are not used now:
% only the switched-off older 3D code below mentions them

% Is this 2D or 3D?
dimension_of_points = length(allVertices(1,:));

Nvertices = length(allVertices(:,1));
Nfaces    = length(allFaces(:,1));

% The method of finding unit cuts is different for 2D versus 3D
if 2==dimension_of_points
    % In 2D, the vector projection for a vertex is defined by the 2 edges, one
    % leading into the vertex, and one leading out of the vertex.  

    % Initialize outputs. The vector directions are arranged so that each row
    % is one vertex's direction vector.

    directionsEachVertex = cell(Nvertices,1);
    for ith_vertex = 1:Nvertices
        % One direction for each polygon that uses this vertex, from that
        % polygon's edge into the vertex and its edge out of the vertex
        NpolygonsThisVertex = sum(~isnan(edgesTouchingEachVertex_outofVertex(ith_vertex,:)));
        theseDirections = nan(NpolygonsThisVertex,dimension_of_points);
        for ith_polygon = 1:NpolygonsThisVertex
            edgeIn  = edgesTouchingEachVertex_intoVertex(ith_vertex,ith_polygon);
            edgeOut = edgesTouchingEachVertex_outofVertex(ith_vertex,ith_polygon);
            theseDirections(ith_polygon,:) = fcn_INTERNAL_calculateUnitCutDirectionGivenFaces(unit_normal_vectors_allFaces,  edgeOut, [edgeIn; edgeOut], 2);
        end
        directionsEachVertex{ith_vertex,1} = theseDirections;
    end % Ends for loop for 2D vertices

    % If no vertices are shared, there is one direction per vertex: give a
    % matrix. Otherwise give the cell array, as the 3D calculation does.
    if all(cellfun(@(theseDirections) size(theseDirections,1), directionsEachVertex)==1)
        vector_direction_of_unit_cut_allVertices = vertcat(directionsEachVertex{:});
    else
        vector_direction_of_unit_cut_allVertices = directionsEachVertex;
    end

else % This is 3D, so need to loop through it accordingly

    % In 3D, the vector projection for a vertex is defined by 3 planes:
    % 1) the plane defining the current face
    % 2) the plane defining the edge within the current face leading into the vertex
    % 3) the plane defining the edge within the current face leaving the vertex
    % Of note: a vertex can have more than one vertex projection,
    % depending on the face to which it belongs. The maximum number of
    % vertex projections is therefore always less than or equal to the
    % number of faces.
    % Thus, to find the vertex projection, one can loop through faces
    % and, for each vertex in the face, find the edges leading in and
    % out of them. For each edge, find the other faces that share that
    % edge. These define the 3 planes in 3D.

    % Initialize outputs. The vector directions are arranged so that each
    % cell row is one vertex's direction vector.

    vector_direction_of_unit_cut_allVertices = cell(Nvertices,1);
    totalNVectors = 0;
    for ith_vertex = 1:length(allVertices)
        flags_facesWithThisVertexEdges = (facesForEachVertex(ith_vertex,:))';
        flags_facesWithThisVertexEdges = flags_facesWithThisVertexEdges(~isnan(flags_facesWithThisVertexEdges));
        try
            thisDirection = fcn_INTERNAL_calculateUnitCutDirectionGivenFaces(unit_normal_vectors_allFaces,  ith_vertex, flags_facesWithThisVertexEdges, 3);
        catch
            disp('debug here');
        end

        totalNVectors = totalNVectors + length(thisDirection(:,1));

        currentDirections =  vector_direction_of_unit_cut_allVertices{ith_vertex,1};
        currentDirections = [currentDirections; thisDirection] ; %#ok<AGROW>

        vector_direction_of_unit_cut_allVertices{ith_vertex,1} = currentDirections;
    end

    if 1==0
        for ith_face = 1:Nfaces
            thisFace = allFaces(ith_face,:);
            thisFace = thisFace(~isnan(thisFace));
            NverticesThisFace = length(thisFace);
            for ith_vertex = 1:NverticesThisFace

                % Pull out the vertex numbers for the previous, current, and
                % next vertex in this face
                previousIndex = mod(ith_vertex-2,NverticesThisFace)+1;
                previousVertexIndex = thisFace(1,previousIndex);
                currentVertexIndex = thisFace(1,ith_vertex);
                nextIndex = mod(ith_vertex,NverticesThisFace)+1;
                nextVertexIndex = thisFace(1,nextIndex);

                % Find all the faces that contain the current vertex
                flags_facesWithCurrentVertex = 1.0*(allFaces==currentVertexIndex);
                facesWithThisVertex = find(sum(flags_facesWithCurrentVertex,2)>0);


                % Find all the faces that contain any of these three verticies
                flags_facesWithThisVertexEdges = 1.0*(allFaces==previousVertexIndex) + 1.0*(allFaces==currentVertexIndex) + 1.0*(allFaces==nextVertexIndex);
                thisVertexFaceEdges = find(sum(flags_facesWithThisVertexEdges,2)>1);

                thisVertexFaces = intersect(facesWithThisVertex,thisVertexFaceEdges);

                % % Find which edges match this sequence
                % previousEdgeRow = [previousVertexIndex currentVertexIndex];
                % nextEdgeRow     = [currentVertexIndex nextVertexIndex];
                % [~,previousEdgeIndex] = intersect(allEdges,previousEdgeRow,'rows');
                % [~,nextEdgeIndex] = intersect(allEdges,nextEdgeRow,'rows');
                % if isempty(previousEdgeIndex) || isempty(nextEdgeIndex)
                %     error('Edge not found');
                % end
                %
                % % Pull out the faces for previous and next edge
                % facesPrevious = facesEachEdge(previousEdgeIndex,:);
                % facesNext = facesEachEdge(nextEdgeIndex,:);
                % thisVertexFaces= unique([facesPrevious facesNext]);
                if length(thisVertexFaces)<3
                    error('Insufficient number of faces found');
                end

                % Solve for the unit cut direction
                thisDirection = fcn_INTERNAL_calculateUnitCutDirectionGivenFaces(unit_normal_vectors_allFaces, [],  thisVertexFaces, 3);

                currentDirections =  vector_direction_of_unit_cut_allVertices{currentVertexIndex,1};
                currentDirections = [currentDirections; thisDirection] ; %#ok<AGROW>

                vector_direction_of_unit_cut_allVertices{currentVertexIndex,1} = currentDirections;

            end

        end % Ends looping through faces in 3D

        % Loop through the vectors, keeping only unique ones
        totalNVectors = 0;
        unique_vector_direction_of_unit_cut_allVertices = cell(Nvertices,1);
        for ith_vector = 1:Nvertices
            thisVertexVectors = vector_direction_of_unit_cut_allVertices{ith_vector,1};
            uniqueVectors = unique(thisVertexVectors,'rows','legacy');
            unique_vector_direction_of_unit_cut_allVertices{ith_vector,1} = uniqueVectors;
            totalNVectors = totalNVectors + length(uniqueVectors(:,1));
        end
        vector_direction_of_unit_cut_allVertices = unique_vector_direction_of_unit_cut_allVertices;

    end


    % Convert to matrix?
    if totalNVectors == Nvertices
        temp_vector_direction_of_unit_cut_allVertices = nan(Nvertices,dimension_of_points);
        for ith_vector = 1:Nvertices
            thisVertexVectors = vector_direction_of_unit_cut_allVertices{ith_vector,1};
            temp_vector_direction_of_unit_cut_allVertices(ith_vector,:) = thisVertexVectors;
        end
        vector_direction_of_unit_cut_allVertices = temp_vector_direction_of_unit_cut_allVertices;
    end

end % Ends if statement checking if 2D or 3D



end % Ends fcn_INTERNAL_calcUnitCuts

%% fcn_INTERNAL_calcNonConvexVertex
function flag_vertexIsNonConvex = fcn_INTERNAL_calcNonConvexVertex(edgesTouchingEachVertex_intoVertex, edgesTouchingEachVertex_outofVertex, unit_normal_vectors_allFaces)

% Is this 2D or 3D?
dimension_of_points = length(unit_normal_vectors_allFaces(1,:));
Nvertices = length(edgesTouchingEachVertex_intoVertex(:,1));

if 2==dimension_of_points
    % Each column of the edge lists is for one of the polygons that use the
    % vertex. A shared vertex is marked if it is non-convex in any of them.
    flag_vertexIsNonConvex = false(Nvertices,1);
    for ith_polygon = 1:length(edgesTouchingEachVertex_intoVertex(1,:))
        % Find the vertices with this many polygons, and their edges
        verticesToCheck = find(~isnan(edgesTouchingEachVertex_outofVertex(:,ith_polygon)));
        startFaces = edgesTouchingEachVertex_intoVertex(verticesToCheck,ith_polygon);
        endFaces   = edgesTouchingEachVertex_outofVertex(verticesToCheck,ith_polygon);
        NtoCheck   = length(verticesToCheck);

        % Find their cross product
        cross_products = cross([unit_normal_vectors_allFaces(startFaces,:) zeros(NtoCheck,1)],[unit_normal_vectors_allFaces(endFaces,:) zeros(NtoCheck,1)],2);
        cross_product_results = cross_products(:,3);

        % Vertex is non convex if cross product less than zero
        flag_vertexIsNonConvex(verticesToCheck) = flag_vertexIsNonConvex(verticesToCheck) | cross_product_results<0;
    end

else
    % Unclear if nonconvex labels needed for 3D? Solve this later if so.
    flag_vertexIsNonConvex = zeros(Nvertices,1);
end



end % Ends fcn_INTERNAL_calcNonConvexVertex

%% fcn_INTERNAL_calculateUnitCutDirectionGivenFaces
function vector_solution = fcn_INTERNAL_calculateUnitCutDirectionGivenFaces(unit_normal_vectors_allFaces, index_edgeOut, facesWithThisVertex, dimension_of_points)
% Finds how far, and in which direction, a vertex moves for a unit cut, given
% the edges (2D) or faces (3D) that meet there. index_edgeOut is the edge
% that leaves the vertex; it is used only in 2D, for a line segment, whose
% ends move along that edge.

% Set up A matrix for linear equation solution
Amatrix = unit_normal_vectors_allFaces(facesWithThisVertex,:);

if any(isnan(Amatrix),'all') || any(isinf(Amatrix),'all') || rank(Amatrix)<dimension_of_points
    % Check the line segment case. Do the vector directions point
    % in opposite directions? If so, use this direction.
    if isequal(Amatrix(1,:),-1*Amatrix(2,:))
        if 2==dimension_of_points
            vector_solution = unit_normal_vectors_allFaces(index_edgeOut,:)*[0 -1; 1 0];
        else
            error('not coded yet');
        end
    elseif 2==dimension_of_points && all(abs(Amatrix(1,:)-Amatrix(2,:))<1E-10)
        % A vertex on a straight wall: both edges have the same normal, and
        % the vertex moves along it
        vector_solution = Amatrix(1,:);
    else
        % Check the point case - return all nans
        if all(isnan(Amatrix))
            % Do nothing - returns NaN 
            vector_solution = nan(1,dimension_of_points);
        else
            error('Degenerate A matrix found');
        end
    end
else
    % Solve linear equation
    Npoints = length(facesWithThisVertex);
    vector_solution = (Amatrix\ones(Npoints,1))';

    % Check if the vector solution makes sense - all the dot products
    % should be positive
    % (Not acted on yet: nothing is done when one is negative)
    dot_products = sum((ones(Npoints,1)*vector_solution).*Amatrix,2); %#ok<NASGU>
end

end % Ends fcn_INTERNAL_calculateUnitCutDirectionGivenFaces

%% fcn_INTERNAL_findPlaneNormal
function [firstUnitNormal, basePoint, flagsInMagnitudeAgreement] = fcn_INTERNAL_findPlaneNormal(points)
% The unit normal of a flat 3D face, from the cross product of its first
% two edges; the face's centre (the mean of its points); and, for each
% point, 1 if the normal there (from the edges before and after it) is
% parallel to the first normal, either way round, so that all 1s means the
% points lie in one plane. The same arithmetic as GeometryClass's
% fcn_geometry_findPlaneNormal (release v2026_06_01), copied so that this
% library needs no other repo (VertexSkeleton W040). 3D only; not reached
% by any 2D call.
basePoint = mean(points,1);
edgeVectors = diff(points,1,1);
normalVectors = cross(edgeVectors(1:end-1,:), edgeVectors(2:end,:), 2);
unitNormals = normalVectors./sqrt(sum(normalVectors.^2,2));
firstUnitNormal = unitNormals(1,:);
% One normal per point: the first and last points take their neighbours'
unitNormals = [firstUnitNormal; unitNormals; unitNormals(end,:)];
dotProducts = unitNormals*firstUnitNormal';
flagsInMagnitudeAgreement = round(abs(dotProducts),6)==1;
end % Ends fcn_INTERNAL_findPlaneNormal