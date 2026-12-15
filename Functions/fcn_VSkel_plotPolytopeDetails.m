function h_fig = fcn_VSkel_plotPolytopeDetails(vertices, faceVectorsToPlot, vertexVectorsToPlot, userPlotFormatting, figNumPositional, options)

%% fcn_VSkel_plotPolytopeDetails
% plots a single poloytpe allowing added user-defined details
%
% FORMAT:
%
%       h_fig = fcn_VSkel_plotPolytopeDetails(vertices, ...
%           (FaceVectorsToPlot=faceVectorsToPlot), ...
%           (VertexVectorsToPlot=vertexVectorsToPlot), ...
%           (PlotFormatting=plot_formatting), FigNum=figNum)
%
%      Optional inputs are given as Name=Value pairs after the required
%      input, in any order. Any option not given takes its default. The
%      function only plots, so FigNum is needed.
%
%      The older positional form (vertices, faceVectorsToPlot,
%      vertexVectorsToPlot, plot_formatting, fig_num) still works, for
%      existing callers; it will be removed once no caller uses it. Old
%      name -> new name: faceVectorsToPlot -> FaceVectorsToPlot,
%      vertexVectorsToPlot -> VertexVectorsToPlot, plot_formatting ->
%      PlotFormatting, fig_num (positional; figNumPositional inside the code) -> FigNum.
%
% INPUTS:
%
%     vertices: a (M+1)-by-2 matrix of xy points with row1 = rowm+1, where
%     M is the number of the individual polytope vertices. If a
%     polytopeStructure type is given for vertices, it is plotted using
%     polytopeStructure formatting (see polytopeFillStructureFromVertices
%     for details
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FaceVectorsToPlot: an F-by-2 or F-by-3 matrix of user-defined vectors
%     that are anchored to the midpoint of each face, where F is the number
%     of faces and 2 or 3 refer to either 2D or 3D points. In 2D, a "face"
%     is an edge: one vector per edge, anchored at the edge's midpoint, in
%     the order of the rows of the subPolyPatch faces (for example, the
%     edge normals from fcn_VSkel_polytopeFindUnitDirectionVectors).
%     Default is [] (no face vectors).
%
%     VertexVectorsToPlot: a V-by-2 or V-by-3 matrix of user-defined
%     vectors that are anchored at each vertex, where V is the number of
%     verticies and 2 or 3 refer to either 2D or 3D points. In 2D, it may
%     be a cell array, one cell per vertex, for vertices that polygons
%     share. Default is [] (no vertex vectors).
%
%     PlotFormatting: a structure specifying the plot style. For any
%     fields left empty, defaults are used. The defaults are
%
%         plot_formatting.vertices_plot.style = '.-';
%         plot_formatting.vertices_plot.LineWidth = 2;
%         plot_formatting.vertices_plot.MarkerSize = 20;
%         plot_formatting.vertices_plot.Color = [0 0 1];
%         plot_formatting.vertices_plot.vertexLabels_Color = 0*[1 1 1];
%         plot_formatting.vertices_plot.faceLabels_Color = [0 0 1];
%         
%         plot_formatting.faceVectorsToPlot_plot.style = '-';
%         plot_formatting.faceVectorsToPlot_plot.LineWidth = 0.5;
%         plot_formatting.faceVectorsToPlot_plot.MarkerSize = 0.1;
%         plot_formatting.faceVectorsToPlot_plot.Color = [1 0 0];
%         
%         plot_formatting.vertexVectorsToPlot_plot.style = '-';
%         plot_formatting.vertexVectorsToPlot_plot.LineWidth = 3;
%         plot_formatting.vertexVectorsToPlot_plot.MarkerSize = 0.1;
%         plot_formatting.vertexVectorsToPlot_plot.Color = [0 1 0];
%         
%         plot_formatting.edgeGhostLines_flagOn = 0; % Flag to indicate that edgeGhostLines should be plotted
%         plot_formatting.edgeGhostLines_plot.style = '-';
%         plot_formatting.edgeGhostLines_plot.LineWidth = 0.5;
%         plot_formatting.edgeGhostLines_plot.MarkerSize = 0.1;
%         plot_formatting.edgeGhostLines_plot.Color = 0.7*[1 1 1];
%         
%         plot_formatting.vertexProjectionGhostLines_flagOn = 0; % Flag to indicate that vertexProjectionGhostLines should be plotted
%         plot_formatting.vertexProjectionGhostLines_plot.style = '-';
%         plot_formatting.vertexProjectionGhostLines_plot.LineWidth = 0.5;
%         plot_formatting.vertexProjectionGhostLines_plot.MarkerSize = 0.1;
%         plot_formatting.vertexProjectionGhostLines_plot.Color = 0.7*[0 1 0];
%         
%         plot_formatting.vertexIsNonConvex_flagOn = 0; % Flag to indicate that non-convex points should be plotted
%         plot_formatting.vertexIsNonConvex_plot.Marker  = '.';
%         plot_formatting.vertexIsNonConvex_plot.LineWidth = 2;
%         plot_formatting.vertexIsNonConvex_plot.MarkerSize = 20;
%         plot_formatting.vertexIsNonConvex_plot.Color = [1 0 0];
%
%     FigNum: a figure number to plot results into. The function only
%     plots, so a figure number is needed: without one (the default,
%     empty) it has no figure to plot into and stops with an error. With
%     -1 (fast mode) it skips the input checks and plots into the current
%     figure (making one if none is open); fast mode is never an error.
%
% OUTPUTS:
%
%     h_fig: the figure handle
%
% DEPENDENCIES:
%
%     fcn_VSkel_checkInput
%
% % EXAMPLES:
% For additional examples, see: script_test_fcn_VSkel_plotPolytopeDetails
%
% This function was written on 2025_05_04 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% Revision History:
% 2025_05_04 - S. Brennan
% -- first write of code
% 2025_05_15 by Sean Brennan
% -- added case where vertices can be only one point
% 2025_05_27 by Sean Brennan
% -- merged flags and plot details for simplicity
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- asks fcn_VSkel_polytopeFindUnitDirectionVectors for its four outputs;
%    % with three, the cut vectors were taken as the non-convex flags and
%    % the non-convex markers errored (VertexSkeleton B003)
% -- a vertex matrix input works again (VertexSkeleton B002, D009): the
%    % structure-only lines are skipped for it, its face midpoints are the
%    % edge midpoints (first repeated at the end, one per matrix row), and
%    % its direction vectors come from the 2D form of
%    % fcn_VSkel_polytopeFindUnitDirectionVectors
% -- plotting into a figure that already has axes works: the check for a
%    % tiled layout no longer asks ordinary axes for TileArrangement
%    % (VertexSkeleton B005)
% -- a vertex matrix is drawn with its style split into LineStyle and
%    % Marker; '.-' is not a valid LineStyle (VertexSkeleton B006)
% -- a 2D structure has one face vector per edge, and the edge midpoints
%    % are counted by edges, not vertices, which differ when polygons
%    % share vertices; the header says a 2D face is an edge
%    % (VertexSkeleton B012, D012)
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- in 2D, vertex vectors can be a cell array, as for polygons that share
%    % vertices (VertexSkeleton B015)
% -- a structure with only one vertex can be plotted (VertexSkeleton B016)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- 2D arrows take their formatting (color, width...), as 3D arrows did;
%    % a structure's last vertex gets its ghostline (VertexSkeleton W009)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (FaceVectorsToPlot, VertexVectorsToPlot,
%   % PlotFormatting, FigNum last), as in the IVSG template; the older
%   % positional form still works (VertexSkeleton W006, D020)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - fast mode (FigNum=-1) skips the input checks and plots into the current
%   % figure; it stopped with an error (VertexSkeleton W013)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1: the plot gives its axes handle to every
%   % plotting call, also inside the plotND, quiverND and textND helpers
%   % (VertexSkeleton W030, Q090 A). It still plots into the figure's
%   % current axes, as before
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - fcn_INTERNAL_plotND gives plot3 its z values too (VertexSkeleton B030,
%   % Q099 A). Fixed by reading: no 3D call reaches it yet (see TO DO)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the old positional figure-number input is now called figNumPositional
%   % (it was fig_num), without the underscore the template asks to avoid;
%   % callers are unchanged (VertexSkeleton W036, Q108)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - inputs checked by fcn_VSkel_checkInput, not DebugTools; the library
%   % needs no other repo (VertexSkeleton W041, D053)


% TO DO
% - Not run by any test (coverage 2026-12-15, W014): lines 224-226, 629 (debug printing), 498, 532, 688, 770-781 (3D paths); left as they are
% - No test can reach the 3D plot3 call (line 688) yet: 3D vertices stop
%   % at the "Need to fix this." error (line 532), and a 3D structure with
%   % the non-convex marker on stops in
%   % fcn_VSkel_polytopeFindUnitDirectionVectors ("Edge found in 3D that
%   % has no matching reverse traversal", for a cube). For the 3D folder
%   % work (VertexSkeleton W036, B030)


% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call. The real input checks are in the gated section below,
% which can be skipped with the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS
% environment variable.
arguments
    vertices
    faceVectorsToPlot = []            % old positional form, kept for existing callers
    vertexVectorsToPlot = []          % old positional form
    userPlotFormatting = []           % old positional form (plot_formatting)
    figNumPositional = []             % old positional form (fig_num)
    options.FaceVectorsToPlot = []    % Vectors drawn at the middle of each face (edge in 2D)
    options.VertexVectorsToPlot = []  % Vectors drawn at each vertex
    options.PlotFormatting = []       % Plot style; fields left out use defaults
    options.FigNum = []               % Figure to plot into
end

% Merge the two forms: an input given both ways is an error; otherwise use
% the one given (an empty input counts as not given)
faceVectorsToPlot   = fcn_INTERNAL_mergeForms(faceVectorsToPlot,   options.FaceVectorsToPlot,   'faceVectorsToPlot',   'FaceVectorsToPlot');
vertexVectorsToPlot = fcn_INTERNAL_mergeForms(vertexVectorsToPlot, options.VertexVectorsToPlot, 'vertexVectorsToPlot', 'VertexVectorsToPlot');
userPlotFormatting  = fcn_INTERNAL_mergeForms(userPlotFormatting,  options.PlotFormatting,      'plot_formatting',     'PlotFormatting');
figNum              = fcn_INTERNAL_mergeForms(figNumPositional,    options.FigNum,              'fig_num',             'FigNum');

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the FigNum option is given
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

        % Check the vertices input
        if ~isstruct(vertices)
            fcn_VSkel_checkInput(...
                vertices, '2or3column_of_numbers');
        end
    end
end

% Is the user entering a polytopeStructure?
if isstruct(vertices)
    polytopeStructure = vertices;
else
    polytopeStructure = [];
end

% The face vectors and vertex vectors to plot, if any, were merged from
% the two forms above (empty for none)


% Fill in defaults
plot_formatting.vertices_plot.style = '.-';
plot_formatting.vertices_plot.LineWidth = 2;
plot_formatting.vertices_plot.MarkerSize = 20;
plot_formatting.vertices_plot.Color = [0 0 1];
plot_formatting.vertices_plot.vertexLabels_flagOn = 0; % Flag to indicate that vertexLabels should be shown
plot_formatting.vertices_plot.edgeLabels_flagOn = 0; % Flag to indicate that edgeLabels should be shown
plot_formatting.vertices_plot.vertexLabels_Color = 0*[1 1 1];
plot_formatting.vertices_plot.edgeLabels_Color = 0*[1 0 0];
plot_formatting.vertices_plot.faceLabels_Color = [0 0 1];
plot_formatting.vertices_plot.faceLabels_flagOn = 0; % Flag to indicate that faceLabels should be shown

plot_formatting.faceVectorsToPlot_plot.style = '-';
plot_formatting.faceVectorsToPlot_plot.LineWidth = 0.5;
plot_formatting.faceVectorsToPlot_plot.MarkerSize = 0.1;
plot_formatting.faceVectorsToPlot_plot.Color = [1 0 0];

plot_formatting.vertexVectorsToPlot_plot.style = '-';
plot_formatting.vertexVectorsToPlot_plot.LineWidth = 3;
plot_formatting.vertexVectorsToPlot_plot.MarkerSize = 0.1;
plot_formatting.vertexVectorsToPlot_plot.Color = [0 1 0];

plot_formatting.edgeGhostLines_flagOn = 0; % Flag to indicate that edgeGhostLines should be plotted
plot_formatting.edgeGhostLines_plot.style = '-';
plot_formatting.edgeGhostLines_plot.LineWidth = 0.5;
plot_formatting.edgeGhostLines_plot.MarkerSize = 0.1;
plot_formatting.edgeGhostLines_plot.Color = 0.7*[1 1 1];

plot_formatting.vertexProjectionGhostLines_flagOn = 0; % Flag to indicate that vertexProjectionGhostLines should be plotted
plot_formatting.vertexProjectionGhostLines_plot.style = '-';
plot_formatting.vertexProjectionGhostLines_plot.LineWidth = 0.5;
plot_formatting.vertexProjectionGhostLines_plot.MarkerSize = 0.1;
plot_formatting.vertexProjectionGhostLines_plot.Color = 0.7*[0 1 0];

plot_formatting.vertexIsNonConvex_flagOn = 0; % Flag to indicate that non-convex points should be plotted
plot_formatting.vertexIsNonConvex_plot.Marker  = '.';
plot_formatting.vertexIsNonConvex_plot.LineWidth = 2;
plot_formatting.vertexIsNonConvex_plot.MarkerSize = 20;
plot_formatting.vertexIsNonConvex_plot.Color = [1 0 0];

% Does user want to specify plot_formatting?
if ~isempty(userPlotFormatting)
    plot_formatting = fcn_INTERNAL_copyStructIntoStruct(plot_formatting,userPlotFormatting);
end

% Does user want to show the plots?
flag_do_plot = 1; % Default is ALWAYS plotting

% The function only plots: into the figure given, or in fast mode (-1)
% into the current figure. Without a figure number it has no figure to
% plot into, so it stops here. (Before 2026_12_13 fast mode stopped too;
% VertexSkeleton W013.)
if isempty(figNum)
    error('fcn_VSkel_plotPolytopeDetails only plots, so it needs a figure number: FigNum=figNum (or FigNum=-1 for the current figure).');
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

% Preliminary calculations go here, before plotting

if ~isempty(polytopeStructure)
    vertices = polytopeStructure.polyPatch.Vertices;
end

% Is this 2D or 3D?
dimension_of_points = length(vertices(1,:));

% How many things are there?
Nvertices  = length(vertices(:,1));
if ~isempty(polytopeStructure)
    Nfaces = length(polytopeStructure.polyPatch.Faces(:,1));
end

% Find size of vertex domain
% (down the columns, also when there is only one vertex; VertexSkeleton B016)
max_vertexValues = max(vertices,[],1);
min_vertexValues = min(vertices,[],1);
sizePlot = max(max_vertexValues) - min(min_vertexValues);
nudge = sizePlot*0.006;

% % Find the modpoints for each Edge
% if 3==dimension_of_points
%     midpointsEdges = zeros(Nfaces,dimension_of_points);
%     Nmidpoints = Nfaces;
%     facesOrEdges = polytopeStructure.polyPatch.Faces;
% else
%     midpointsFaces = zeros(Nvertices,dimension_of_points);
%     Nmidpoints = Nvertices;
%     facesOrEdges = [];
%     for ith_face = 1:length(polytopeStructure.subPolyPatch)
%         facesOrEdges = [facesOrEdges; polytopeStructure.subPolyPatch(ith_face).Faces]; %#ok<AGROW>
%     end
% end


% Find the modpoints for each Face
if isempty(polytopeStructure)
    % Vertex matrix (2D form, first row repeated at the end): the "faces"
    % are the edges from each vertex to the next. One midpoint per row of
    % the matrix, the first repeated at the end, as the 2D vectors are.
    midpointsFaces = (vertices(2:end,:)+vertices(1:end-1,:))/2;
    midpointsFaces = [midpointsFaces; midpointsFaces(1,:)];
    Nmidpoints = Nvertices;
elseif 3==dimension_of_points
    midpointsFaces = zeros(Nfaces,dimension_of_points);
    Nmidpoints = Nfaces;
    facesOrEdges = polytopeStructure.polyPatch.Faces;
else
    % 2D structure: a "face" here is an edge (VertexSkeleton D012). The
    % edges are the rows of the subPolyPatch faces, one patch per polygon.
    % Count the edges, not the vertices: they differ when polygons share
    % vertices (B012).
    facesOrEdges = [];
    for ith_face = 1:length(polytopeStructure.subPolyPatch)
        facesOrEdges = [facesOrEdges; polytopeStructure.subPolyPatch(ith_face).Faces]; %#ok<AGROW>
    end
    Nmidpoints = length(facesOrEdges(:,1));
    midpointsFaces = zeros(Nmidpoints,dimension_of_points);
end

if ~isempty(polytopeStructure)
    for ith_face = 1:Nmidpoints
        indicesPointsInFace   = (facesOrEdges(ith_face,:))';
        realIndices           = indicesPointsInFace(~isnan(indicesPointsInFace));
        pointsInFace          = vertices(realIndices,:);
        midpointsFaces(ith_face,:) = mean(pointsInFace,1,'omitmissing');
    end
end

% Find the projection vectors?
if plot_formatting.edgeGhostLines_flagOn == 1 || plot_formatting.vertexProjectionGhostLines_flagOn == 1  ||  plot_formatting.vertexIsNonConvex_flagOn == 1 
    % Four outputs: the second, unit_vertex_projection_vectors, was added
    % in 2026_03 (VertexSkeleton B003)
    % A vertex matrix uses the function's 2D form (B002)
    if isempty(polytopeStructure)
        polytopeOrVertices = vertices;
    else
        polytopeOrVertices = polytopeStructure;
    end
    [INTERNAL_unit_normal_vectors, ~, INTERNAL_vector_direction_of_unit_cut, INTERNAL_flag_vertexIsNonConvex] = ...
        fcn_VSkel_polytopeFindUnitDirectionVectors(polytopeOrVertices,-1);

    if ~iscell(INTERNAL_vector_direction_of_unit_cut)
        lengths = sum(INTERNAL_vector_direction_of_unit_cut.^2,2).^0.5;
        INTERNAL_unit_vertex_vectors = INTERNAL_vector_direction_of_unit_cut./lengths;
        if isempty(polytopeStructure)
            % A closed vertex matrix: the last row repeats the first
            ghostLineStarts = vertices(1:end-1,:);
        else
            % A structure lists each vertex once, so every row has a
            % ghostline (VertexSkeleton W009: the last vertex had none)
            ghostLineStarts = vertices;
        end
    else
        % Polygons share vertices: one ghostline per vertex and direction
        % (VertexSkeleton B015)
        [ghostLineStarts, allVectors] = fcn_INTERNAL_listOneRowPerVector(vertices, INTERNAL_vector_direction_of_unit_cut);
        lengths = sum(allVectors.^2,2).^0.5;
        INTERNAL_unit_vertex_vectors = allVectors./lengths;
    end

end

%% Plot results?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if flag_do_plot
    % The figure to plot into: the one given, or in fast mode the current
    % figure (gcf makes one if none is open; VertexSkeleton W013)
    if 1==flag_max_speed
        h_fig = gcf;
    else
        h_fig = figure(figNum);
    end

    % check whether the figure already has data
    flag_rescale_axis = 0; 
    % Rescale when the figure is empty, or holds only a tiled layout that
    % adds tiles as needed. Only a tiled layout has TileArrangement; asking
    % ordinary axes for it is an error (VertexSkeleton B005)
    figureChildren = get(h_fig,'Children');
    if isempty(figureChildren) || ...
            (isscalar(figureChildren) && isprop(figureChildren,'TileArrangement') && strcmp(figureChildren.TileArrangement,'flow'))
        flag_rescale_axis = 1;
    end

    % The axes to plot into: the figure's current axes, so the plot goes
    % over anything already drawn there; new axes if it has none (found
    % after the check above, which looks at what was there before). Every
    % plotting call below is given this axes handle, so nothing can land
    % in another figure, even if MATLAB makes another figure current part
    % way through (it can, in hidden runs)
    axesHandle = get(h_fig,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes('Parent',h_fig);
    end

    % grid(axesHandle,'on');
    % grid(axesHandle,'minor');
    hold(axesHandle,'on');


    % Find size of plotting domain
    if flag_rescale_axis
        percent_larger = 0.3;
        axis_range = max_vertexValues - min_vertexValues;
        if (0==axis_range(1,1))
            axis_range(1,1) = 2/percent_larger;
        end
        if (0==axis_range(1,2))
            axis_range(1,2) = 2/percent_larger;
        end
        if dimension_of_points==3 && (0==axis_range(1,3))
            axis_range(1,3) = 2/percent_larger;
        end

        
        % Force the axis to be equal
        min_vertexValuesInPlot = min(min_vertexValues);
        max_vertexValuesInPlot = max(max_vertexValues);

        % Stretch the axes
        stretched_min_vertexValues = min_vertexValuesInPlot - percent_larger.*axis_range;
        stretched_max_vertexValues = max_vertexValuesInPlot + percent_larger.*axis_range;
        axesTogether = [stretched_min_vertexValues; stretched_max_vertexValues];
        newAxis = reshape(axesTogether, 1, []);
        axis(axesHandle,newAxis);

    end
    goodAxis = axis(axesHandle);


    if ~isempty(polytopeStructure)
        patch(axesHandle,polytopeStructure.polyPatch);

        % % Plot all the polytopes with shading
        % for ith_polytope = 1:Npolytopes
        %     patch(axesHandle,polytopeStructure.subPolyPatch(ith_polytope));
        % end

        xlabel(axesHandle,'X');
        ylabel(axesHandle,'Y');
        zlabel(axesHandle,'Z');

    else

        if dimension_of_points==3 
            error('Need to fix this.');
        end
        % Plot the polytope in dots connected by lines. The style (e.g.
        % '.-') holds both a marker and a line style, so it is split into
        % the two properties (VertexSkeleton B006)
        [lineStyle, markerStyle] = fcn_INTERNAL_splitLineSpec(plot_formatting.vertices_plot.style);
        fcn_INTERNAL_plotND(axesHandle, vertices,...
            'LineStyle', lineStyle, 'Marker', markerStyle, 'Linewidth',plot_formatting.vertices_plot.LineWidth, 'MarkerSize',plot_formatting.vertices_plot.MarkerSize, 'Color',plot_formatting.vertices_plot.Color);
    end

    % Label the vertices with their numbers?
    if plot_formatting.vertices_plot.vertexLabels_flagOn == 1
        nudgedVertices = vertices;
        nudgedVertices(:,1) = nudgedVertices(:,1)+nudge;
        for ith_vertex = 1:Nvertices
            fcn_INTERNAL_textND(axesHandle, nudgedVertices(ith_vertex,:),...
                sprintf('V%.0d',ith_vertex),'Color',plot_formatting.vertices_plot.vertexLabels_Color);

        end
    end

    % % Label the edges with their numbers?
    % if plot_formatting.vertices_plot.edgeLabels_flagOn == 1
    %     nudgedEdges = vertices;
    %     nudgedEdges(:,1) = nudgedEdges(:,1)+nudge;
    %     for ith_vertex = 1:Nvertices
    %         fcn_INTERNAL_textND(axesHandle, nudgedVertices(ith_vertex,:),...
    %             sprintf('%.0d',ith_vertex),'Color',plot_formatting.vertices_plot.vertexLabels_Color);
    % 
    %     end
    % end


    % Label the faces with their numbers?    
    if plot_formatting.vertices_plot.faceLabels_flagOn == 1
        nudgedMidpoints = midpointsFaces;
        nudgedMidpoints(:,1) = nudgedMidpoints(:,1) + nudge;
        for ith_edge = 1:Nmidpoints
            fcn_INTERNAL_textND(axesHandle, nudgedMidpoints(ith_edge,:),...
                sprintf('F%.0d',ith_edge),'Color',plot_formatting.vertices_plot.faceLabels_Color);
        end
    end

    % Plot the edge "ghostlines"?
    if plot_formatting.edgeGhostLines_flagOn == 1
        unit_tangent_vectors = INTERNAL_unit_normal_vectors*[0 1; -1 0];
        for ith_vertex = 1:length(vertices(:,1))-1
            ghostEnds = [...
                vertices(ith_vertex,:)+2*sizePlot*unit_tangent_vectors(ith_vertex,:);
                vertices(ith_vertex,:)-2*sizePlot*unit_tangent_vectors(ith_vertex,:);
                ];
            fcn_INTERNAL_plotND(axesHandle, ghostEnds, ...
                'LineStyle',plot_formatting.edgeGhostLines_plot.style,'Linewidth',plot_formatting.edgeGhostLines_plot.LineWidth, 'MarkerSize',plot_formatting.edgeGhostLines_plot.MarkerSize, 'Color',plot_formatting.edgeGhostLines_plot.Color);

        end
    end

    % Plot the vertex "ghostlines"?
    if  plot_formatting.vertexProjectionGhostLines_flagOn == 1
        for ith_vertex = 1:length(ghostLineStarts(:,1))
            ghostEnds = [...
                ghostLineStarts(ith_vertex,:)+0*sizePlot*INTERNAL_unit_vertex_vectors(ith_vertex,:);
                ghostLineStarts(ith_vertex,:)+2*sizePlot*INTERNAL_unit_vertex_vectors(ith_vertex,:);
                ];
            fcn_INTERNAL_plotND(axesHandle, ghostEnds, ...
                'LineStyle', plot_formatting.vertexProjectionGhostLines_plot.style,'Linewidth',plot_formatting.vertexProjectionGhostLines_plot.LineWidth, 'MarkerSize',plot_formatting.vertexProjectionGhostLines_plot.MarkerSize, 'Color',plot_formatting.vertexProjectionGhostLines_plot.Color);

        end
    end

    % Draw the face vectors?
    if ~isempty(faceVectorsToPlot)
        fcn_INTERNAL_quiverND(axesHandle, midpointsFaces,faceVectorsToPlot, ...
            'LineStyle', plot_formatting.faceVectorsToPlot_plot.style,'Linewidth',plot_formatting.faceVectorsToPlot_plot.LineWidth, 'MarkerSize',plot_formatting.faceVectorsToPlot_plot.MarkerSize, 'Color',plot_formatting.faceVectorsToPlot_plot.Color);
    end

    % Draw the vertex vectors?
    if ~isempty(vertexVectorsToPlot)
        fcn_INTERNAL_quiverND(axesHandle, vertices, vertexVectorsToPlot, ...
            'LineStyle', plot_formatting.vertexVectorsToPlot_plot.style,'Linewidth',plot_formatting.vertexVectorsToPlot_plot.LineWidth, 'MarkerSize',plot_formatting.vertexVectorsToPlot_plot.MarkerSize, 'Color',plot_formatting.vertexVectorsToPlot_plot.Color);
    end

    % Label any non-convex verticies?
    if plot_formatting.vertexIsNonConvex_flagOn == 1 
        bad_verticies = INTERNAL_flag_vertexIsNonConvex;
        if any(bad_verticies~=0)
            fcn_INTERNAL_plotND(axesHandle, vertices(bad_verticies,:),...
                'Marker', plot_formatting.vertexIsNonConvex_plot.Marker ,'Linewidth',plot_formatting.vertexIsNonConvex_plot.LineWidth, 'MarkerSize',plot_formatting.vertexIsNonConvex_plot.MarkerSize, 'Color',plot_formatting.vertexIsNonConvex_plot.Color);
        end
    end

    axis(axesHandle,goodAxis);
    axis(axesHandle,'square');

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
%% fcn_INTERNAL_mergeForms
function mergedValue = fcn_INTERNAL_mergeForms(positionalValue, optionValue, positionalName, optionName)
% Merges one input that can be given in the old positional form or as a
% Name=Value option. Giving it both ways is an error; otherwise the one
% given is used. An empty input counts as not given.
if ~isempty(positionalValue) && ~isempty(optionValue)
    error('The input %s was given twice, as the positional %s and as %s=...; give it one way only.', optionName, positionalName, optionName);
end
if isempty(optionValue)
    mergedValue = positionalValue;
else
    mergedValue = optionValue;
end
end % Ends fcn_INTERNAL_mergeForms

%% fcn_INTERNAL_copyStructIntoStruct
function output_struct = fcn_INTERNAL_copyStructIntoStruct(input_struct,temp)
output_struct = input_struct;
if isstruct(temp)
    names_to_copy = fieldnames(temp);
    for ith_field = 1:length(names_to_copy)
        fieldname = names_to_copy{ith_field};
        output_struct.(fieldname) = fcn_INTERNAL_copyStructIntoStruct(input_struct.(fieldname),temp.(fieldname));
    end
else
    output_struct = temp;
end

end % Ends fcn_INTERNAL_copyStructIntoStruct


%% fcn_INTERNAL_plotND
function fcn_INTERNAL_plotND(axesHandle, vertices, varargin)
% Plots the points into the axes given, then applies the settings given
% as name/value pairs

% Is this 2D or 3D?
dimension_of_points = length(vertices(1,:));
if 2==dimension_of_points
    h_plot = plot(axesHandle, vertices(:,1), vertices(:,2));
else
    h_plot = plot3(axesHandle, vertices(:,1), vertices(:,2), vertices(:,3));
end
assert(mod(length(varargin),2)==0);
Narguments = length(varargin)/2;
for ith_argument = 1:Narguments
    first_argument_index = (ith_argument-1)*2 + 1;
    second_argument_index = (ith_argument-1)*2 + 2;
    field_to_set = varargin{first_argument_index};
    setting = varargin{second_argument_index};
    set(h_plot,field_to_set,setting);
end


end % End fcn_INTERNAL_plotNDS

%% fcn_INTERNAL_splitLineSpec
function [lineStyle, markerStyle] = fcn_INTERNAL_splitLineSpec(lineSpec)
% Splits a MATLAB line spec such as '.-' or 'o--' into its line style
% ('-', '--', ':', '-.' or 'none') and its marker ('.', 'o', ... or
% 'none'). Colour letters in the spec are ignored; the Color setting is
% used instead.
lineStyle = 'none';
remainder = lineSpec;
lineStyleOptions = {'--','-.',':','-'}; % two-character styles first
for ith_style = 1:length(lineStyleOptions)
    if contains(remainder, lineStyleOptions{ith_style})
        lineStyle = lineStyleOptions{ith_style};
        remainder = strrep(remainder, lineStyleOptions{ith_style}, '');
        break
    end
end
markerStyle = 'none';
markerCharacters = '.ox+*sdv^<>ph';
for ith_char = 1:length(remainder)
    if any(remainder(ith_char)==markerCharacters)
        markerStyle = remainder(ith_char);
        break
    end
end
end % Ends fcn_INTERNAL_splitLineSpec

%% fcn_INTERNAL_listOneRowPerVector
function [startPoints, vectorRows] = fcn_INTERNAL_listOneRowPerVector(vertices, vectorsEachVertex)
% Turns a cell array of vectors (one cell per vertex, one row per vector)
% into two matrices with one row per vector: where it starts, and the vector
Nvectors    = cellfun(@(theseVectors) size(theseVectors,1), vectorsEachVertex(:));
startPoints = repelem(vertices, Nvectors, 1);
vectorRows  = vertcat(vectorsEachVertex{:});
end % Ends fcn_INTERNAL_listOneRowPerVector

%% fcn_INTERNAL_quiverND
function fcn_INTERNAL_quiverND(axesHandle, vertices, vectors, varargin)
% Draws the vectors as arrows from the points, into the axes given, then
% applies the settings given as name/value pairs

% Is this 2D or 3D?
dimension_of_points = length(vertices(1,:));
if 2==dimension_of_points
    % A cell array holds several vectors for a vertex that polygons share
    if iscell(vectors)
        [vertices, vectors] = fcn_INTERNAL_listOneRowPerVector(vertices, vectors);
    end
    h_quiver = quiver(axesHandle, vertices(:,1),vertices(:,2), vectors(:,1), vectors(:,2), 0);
    % Apply the formatting, as in 3D (VertexSkeleton W009: 2D arrows
    % ignored it)
    assert(mod(length(varargin),2)==0);
    for ith_argument = 1:length(varargin)/2
        set(h_quiver,varargin{2*ith_argument-1},varargin{2*ith_argument});
    end
else
    if ~iscell(vectors)
        h_quiver = quiver3(axesHandle, vertices(:,1),vertices(:,2), vertices(:,3), vectors(:,1), vectors(:,2), vectors(:,3), 0);
        assert(mod(length(varargin),2)==0);
        Narguments = length(varargin)/2;
        for ith_argument = 1:Narguments
            first_argument_index = (ith_argument-1)*2 + 1;
            second_argument_index = (ith_argument-1)*2 + 2;
            field_to_set = varargin{first_argument_index};
            setting = varargin{second_argument_index};
            set(h_quiver,field_to_set,setting);
        end
    else
        for ith_vertex = 1:length(vertices(:,1))
            theseVectors = vectors{ith_vertex};
            for ith_vector = 1:length(theseVectors(:,1))
                h_quiver = quiver3(axesHandle, vertices(ith_vertex,1),vertices(ith_vertex,2), vertices(ith_vertex,3), theseVectors(ith_vector,1), theseVectors(ith_vector,2), theseVectors(ith_vector,3), 0);
                assert(mod(length(varargin),2)==0);
                Narguments = length(varargin)/2;
                for ith_argument = 1:Narguments
                    first_argument_index = (ith_argument-1)*2 + 1;
                    second_argument_index = (ith_argument-1)*2 + 2;
                    field_to_set = varargin{first_argument_index};
                    setting = varargin{second_argument_index};
                    set(h_quiver,field_to_set,setting);
                end
            end
        end

    end        
end

end % End fcn_INTERNAL_quiverND


%% fcn_INTERNAL_textND
function fcn_INTERNAL_textND(axesHandle, vertices, string, varargin)
% Writes the text at the points, into the axes given, then applies the
% settings given as name/value pairs

% Is this 2D or 3D?
dimension_of_points = length(vertices(1,:));
if 2==dimension_of_points
    h_text = text(axesHandle, vertices(:,1),vertices(:,2), string);
else
    h_text = text(axesHandle, vertices(:,1),vertices(:,2), vertices(:,3), string);
end

assert(mod(length(varargin),2)==0);
Narguments = length(varargin)/2;
for ith_argument = 1:Narguments
    first_argument_index = (ith_argument-1)*2 + 1;
    second_argument_index = (ith_argument-1)*2 + 2;
    field_to_set = varargin{first_argument_index};
    setting = varargin{second_argument_index};
    set(h_text,field_to_set,setting);
end

end % End fcn_INTERNAL_quiverND

