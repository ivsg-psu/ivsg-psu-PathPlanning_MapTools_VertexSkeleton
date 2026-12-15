function polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, figNumPositional, options)

%% fcn_VSkel_polytopeFillStructureFromVertices
% given a set of vertices, fills key details for a 2D polytope in a
% polytopeStructure format, where the subfields of polytopeStructure are
% compatible with MATLAB "patch" formats.
%
% 2D (N x 2) only. 3D code: set aside in Archive3D/ for a future 3D repo
% (VertexSkeleton W043, D060).
%
% FORMAT:
%
% polytopeStructure = fcn_VSkel_polytopeFillStructureFromVertices(vertices, (FigNum=figNum))
%
%     The older positional form (vertices, fig_num) still works, for
%     existing callers; it will be removed once no caller uses it. Giving
%     the figure number both ways at once is an error.
%     Old name -> new name: fig_num (positional; figNumPositional inside the code) -> FigNum
%
% INPUTS:
%
%     vertices: a (M+1)-by-2 matrix of xy points with row1 = rowm+1, where
%     M is the number of the individual polytope vertices. The verticies
%     input can also be a cell array of vertex sequences, where each cell
%     array represents a different polytope. If a cell array is given as a
%     vertices input, the outputs are grouped as cell arrays corresponding
%     to the same polytopes. As well, the unit_normal_vectors, 
%     unit_vertex_projection_vectors, etc. are assumed to be cell arrays also.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. If empty (the default), no
%     figure is drawn. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. As well, if given, this forces the
%     variable types to be displayed as output and as well makes the input
%     check process verbose.
%
% OUTPUTS:
%
%     polytopeStructure: a structure containing the vertices and faces in
%     the MATLAB "patch" format, saved in a subfield called polyPatch, e.g.
%          allVertices = polytopeStructure.polyPatch.Vertices;
%          allFaces    = polytopeStructure.polyPatch.Faces;
%     There are 2 required substructures that contain the above format:
%
%          polytopeStructure.polyPatch: contains a patch representation for
%          all polytopes together. The
%          vertices and faces of polyPatch represent the object field
%
%          polytopeStructure.subPolyPatch(ith_face): for each face,
%          contains a patch representation using vertices for just that
%          face. This corresponds to each object. The vertices and
%          faces correspond, respectively, to the vertices of only one face
%          and the edges that define that face.
%
% DEPENDENCIES:
%
%     fcn_VSkel_checkInput
%
% % EXAMPLES:
% For additional examples, see: script_test_fcn_VSkel_polytopeFillStructureFromVertices
%
% This function was written on 2025_05_02 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% Revision History:
% 2025_05_02 - S. Brennan
% -- first write of code
% -- pulled code out of polytopeFindVertexSkeleton to allow stand-alone
%    testings
% 2025_06_01 - S. Brennan
% -- updated docstrings
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- when the first polygon repeats its first vertex at the end (as the
%    % header asks), the repeat is no longer kept as an extra vertex that no
%    % face uses (VertexSkeleton B016)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (FigNum last), as in the IVSG template; the
%   % older positional form still works (VertexSkeleton W006, D020)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1: the plot keeps its figure, tiled layout
%   % and axes handles and gives them to every plotting call
%   % (VertexSkeleton W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the face colours no longer depend on the current figure: lines(256),
%   % not lines (VertexSkeleton B031, Q099 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the old positional figure-number input is now called figNumPositional
%   % (it was fig_num), without the underscore the template asks to avoid;
%   % callers are unchanged (VertexSkeleton W036, Q108)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - inputs checked by fcn_VSkel_checkInput (in the arguments block where the
%   % input is required), not DebugTools; the library needs no other repo
%   % (VertexSkeleton W041, D053)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 2D only: the 3D branches are cut out (whole copies of the file as it was
%   % are in Archive3D/Functions/); 3-column input stops with VSkel:only2D
%   % (VertexSkeleton W043, D060)

% TO DO
% - Not run by any test (coverage 2026-12-15, W014): lines 154-156, 193-195, 449 (debug printing and debug figure); left as they are


% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call. The real input checks are in the gated section
% below, which can be skipped with FigNum=-1.
arguments
    vertices
    figNumPositional = [] % old positional form, kept for existing callers
    options.FigNum = [] % new Name=Value form; figure to plot in, -1 for fast mode
end

% Merge the two forms of the figure number: giving it both ways is an
% error; otherwise use the one given. (An empty value counts as not
% given.)
figNum = options.FigNum;
if ~isempty(figNumPositional)
    if ~isempty(figNum)
        error('The figure number was given twice: as the old positional input and as FigNum. Give only FigNum.');
    end
    figNum = figNumPositional;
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

        if ~iscell(vertices)
            % Check the vertices input
            fcn_VSkel_checkInput(...
                vertices, '2column_of_numbers');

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

if iscell(vertices)
    Npolytopes = length(vertices);
else
    % Need to typecast all variables as cell arrays, so methods for cells
    % can be used concurrently whether or not cell array data was given as
    % input.

    Npolytopes = 1;
    vertices = {vertices};
end

% This function works on 2D shapes only (checked on the first polytope)
dimension_of_points = length(vertices{1}(1,:));
if 2~=dimension_of_points
    error('VSkel:only2D', '%s works on 2D shapes only (N x 2 vertices). The 3D code is set aside in Archive3D/ for a future 3D repo.', mfilename);
end



% Initialize outputs
polytopeStructure = struct;
polyPatch = struct;


% Initialize a list of all vertices, all vertices in edges, and all edges
% in vertices


cell_array_unique_vertices_in_faces = cell(Npolytopes,1); % Which vertices are in each edge
longestFace = 0; % How many columns are needed to represent a face?


all_vertex_positions = []; % Lists all the vertices given by the user, including repeats
all_vertex_faceIDs   = []; % For each user-given vertex, lists which face it was used in
all_vertex_vertexIDs = []; % For each vertex, lists the vertex numbering in the original face



%%%%%
% Loop through faces, and for each, fill in vertices, finding for each
% added face which vertices are unique
for ith_face = 1:Npolytopes
 
    verticesInThisPolytope = vertices{ith_face};
    NuniqueVerticesThisPolytope = length(verticesInThisPolytope);

    if ith_face ==1
        % The XY(Z) positions of all vertices. Repeats are removed: the
        % first vertex is often given again at the end, to close the polygon
        % (VertexSkeleton B016)
        unique_vertex_positions = unique(verticesInThisPolytope,'rows','stable');
    end

    % Find which vertices are new
    [new_vertices,~] = setdiff(verticesInThisPolytope,unique_vertex_positions,'rows','stable');
    unique_vertex_positions = [unique_vertex_positions; new_vertices]; %#ok<AGROW>
    all_vertex_positions = [all_vertex_positions; verticesInThisPolytope]; %#ok<AGROW>

    all_vertex_faceIDs = [all_vertex_faceIDs; ones(NuniqueVerticesThisPolytope,1)*ith_face]; %#ok<AGROW>

    [~, ~, thisPolyVertexNumbering] = intersect(verticesInThisPolytope, unique_vertex_positions,'rows','stable');
    all_vertex_vertexIDs = [all_vertex_vertexIDs; thisPolyVertexNumbering]; %#ok<AGROW>

    % How many vertices are in this face?
    longestFace = max(longestFace,length(thisPolyVertexNumbering));

    % Fill in faces
    cell_array_unique_vertices_in_faces{ith_face} = thisPolyVertexNumbering;
end


% Transfer cell array to matrix form, which is required for the Faces field
array_vertices_in_faces = nan(Npolytopes,longestFace); % Which vertices define a face. Each row is a different face. Each row contains the vertices that define the face, in order
for ith_cell = 1:Npolytopes
    thisFaceVertices = cell_array_unique_vertices_in_faces{ith_cell}';
    Nvertices = length(thisFaceVertices);
    array_vertices_in_faces(ith_cell, 1:Nvertices) = thisFaceVertices; % Which vertices define a face
end

%%%%%
% Check if any vertices from one face are embedded within another face
for ith_vertex = 1:length(unique_vertex_positions)
    indicesFaceContainsVertex = array_vertices_in_faces == ith_vertex;
    flag_facesWithoutThisVertex = sum(indicesFaceContainsVertex,2)==0;
    facesToTest = find(flag_facesWithoutThisVertex);
    for ith_test = 1:length(facesToTest)
        faceToTest = facesToTest(ith_test); %#ok<NASGU> % for the unfinished check below

        % URHERE
        % flag_containsVertex = fcn_INTERNAL_checkFaceContainsVertex(array_vertices_in_faces, unique_vertex_positions, ith_vertex, faceToTest);
    end
end



% %%%
% % Find which faces touch each vertex
% NtotalVertices = length(unique_vertex_positions(:,1));
% array_faces_in_vertices = nan(NtotalVertices,Npolytopes); % Which faces touch a vertex. Each row is a vertex. Each column is one of the faces. 
% for ith_vertex = 1:NtotalVertices
%     % Find the vertex in the list
%     faces_flagged = sum(array_vertices_in_faces==ith_vertex,2)>0;
%     array_faces_in_vertices(ith_vertex,faces_flagged) = 1;
% 
% end


% Get the color ordering. The number of colours is given, so the result
% does not depend on (or open) the current figure: lines with no input
% takes its length from the current figure's colour map (VertexSkeleton
% B031). 256 rows is what lines gives with no figure open, so the colours
% are the same as before in that case.
colorOrdering = lines(256);

%%%%%%%
% Fill in the structure information for polytopeStructure.polyPatch
polyPatch.Vertices = unique_vertex_positions;
polyPatch.Faces = array_vertices_in_faces;

% Set face coloring
polyPatch.FaceColor = 'flat';
all_faceNumbers = (1:Npolytopes)';
colorIndicesAllFaces = mod(all_faceNumbers-1,length(colorOrdering(:,1)))+1;
polyPatch.FaceVertexCData = colorOrdering(colorIndicesAllFaces,:);
polyPatch.FaceAlpha = 0.3;

% Set edge line style
% polyPatch.LineWidth = 2;

polytopeStructure.polyPatch = polyPatch;

%%%%
% Fill in patch information for each
% polytopeStructure.subPolyPatch(ith_face). This fills in edge definitions
% for each face

for ith_face = 1:Npolytopes

    indicesUsedThisFace_withNaNs = array_vertices_in_faces(ith_face,:);
    indicesUsedThisFace = indicesUsedThisFace_withNaNs(~isnan(indicesUsedThisFace_withNaNs));

    NuniqueVerticesThisPolytope = length(indicesUsedThisFace);
    ordinatesThisFace = (1:NuniqueVerticesThisPolytope)';
    nextOrdinatesThisFace = [ordinatesThisFace(2:end); ordinatesThisFace(1)];

    % Convert ordinates to indices
    vertexIndicesThisFace = indicesUsedThisFace(ordinatesThisFace);
    vertexIndicesNextThisFace = indicesUsedThisFace(nextOrdinatesThisFace);

    facesThisVertex = [vertexIndicesThisFace' vertexIndicesNextThisFace'];
    
    % Save faces for all edges in this polytope
    polyPatch.Vertices = unique_vertex_positions;
    polyPatch.Faces = facesThisVertex;    

    % Set face colorings
    thisFaceColorIndex = colorIndicesAllFaces(ith_face);
    polyPatch.FaceColor = colorOrdering(thisFaceColorIndex,:);
    polyPatch.FaceAlpha = 0.5;
    polyPatch.FaceVertexCData = colorOrdering(ordinatesThisFace,:);

    % Set edge properties
    %polyPatch.EdgeColor = 'flat';
    polyPatch.LineWidth = 1;
    
    polytopeStructure.subPolyPatch(ith_face) = polyPatch;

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

    % The first tile; nexttile also makes it the figure's current axes,
    % which fcn_VSkel_plotPolytopeDetails plots into
    axesHandle = nexttile(layoutHandle);

    % Plot all the polytopes with shading
    fcn_VSkel_plotPolytopeDetails(...
        polytopeStructure,...
        ([]), ...  % unit_normal_vectors
        ([]), ...  % unit_vertex_projection_vectors
        ([]),...   % plot_formatting
        (figNum));  % fig_num

    goodAxis = axis(axesHandle);
    title(axesHandle,'All faces');

    for ith_face = 1:Npolytopes

        axesHandle = nexttile(layoutHandle);

        clear tempPatch
        tempPatch = struct;
        tempPatch.Vertices = unique_vertex_positions;
        tempPatch.Faces = array_vertices_in_faces(ith_face,:);

        % Set face coloring
        tempPatch.FaceColor = 'flat';
        tempPatch.FaceVertexCData = colorOrdering(ith_face,:);
        tempPatch.FaceAlpha = 0.3;


        patch(axesHandle,tempPatch);
        title(axesHandle,sprintf('Face: %.0d',ith_face));

        xlabel(axesHandle,'X');
        ylabel(axesHandle,'Y');


        % Make axis back to before
        axis(axesHandle,goodAxis);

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
