function [h_fig] = ...
    fcn_VSkel_plotVertexSkeleton(cut_distance, vertexSkeleton, figNumPositional, options)
% plots the vertex skelton of a polytope, e.g. where the polytope will move if
% the edges are all cut with exactly the same rates.
%
% FORMAT:
%
%       h_fig = fcn_VSkel_plotVertexSkeleton(cut_distance, vertexSkeleton, ...
%           (VertexLabels=vertexLabels), (EdgeLabels=edgeLabels), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
%      The older positional form (cut_distance, vertexSkeleton, fig_num)
%      still works, for existing callers; it will be removed once no caller
%      uses it. Old name -> new name: fig_num (positional; figNumPositional inside the code) -> FigNum.
%
% INPUTS:
%
%     cut_distance: an array of M x 1, starting from 0 for M(1) to the
%     maximum cut distance that can be used, at M(end)
%
%     vertexSkeleton: a listing of the vertices for each cut distance,
%     using the following structure:
%
%        vertexSkeleton(depth_index).FIELDS
%
%     where depth_index refers to the index of the depth of cut. For
%     example, if the cut_distance is [0; 0.4; 0.7; 1], and the vertex
%     skeleton is requested for a cut distance of 0.2, then 0.2 lies
%     between the first depth (0) and the second depth (0.4). It will
%     correspond to the smallest of these (0), which is at index 1.
%     Therefore, the depth_index for these vertices is 1.
%
%     The subfields are indexed by the polytope_index, which counts the
%     pieces of the shape at this cut depth:
%
%        vertexSkeleton(depth_index).polytope(polytope_index).SUBFIELDS
%
%     where the required subfields are (as given by
%     fcn_VSkel_polytopeFindVertexSkeleton; see its header):
%
%        Vertices: V-by-2, one row per vertex (first vertex not repeated)
%        Faces: E-by-2, one row per edge, [start end] vertex numbers,
%           inside on the left; zeros(0,2) for a point
%        vector_direction_of_unit_cut: V-by-2, one row per vertex
%
%     For example, a triangle: Vertices = [0 0; 1 0; 0 1], Faces = [1 2;
%     2 3; 3 1], vector_direction_of_unit_cut = [1 1; -2.41 1; 1 -2.41]
%     (rounded).
%
%    (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      VertexLabels: false (the default) for no corner labels; true to
%      label the original shape's corners V_1, V_2, ... in the default
%      style; or a style structure (Form 'subscripted' or 'plain', Offset,
%      and any text property, such as FontSize or Color). Drawn by
%      fcn_VSkel_plotLabels: see its help for every field.
%
%      EdgeLabels: as VertexLabels, for the original shape's edges (E_1,
%      E_2, ...), with one more field, Side: 'outside' (default) or
%      'inside'.
%
%      Only the original shape is labelled (D043): the inner depths are
%      drawn without labels.
%
%      FigNum: a figure number to plot results into. This function always
%      plots: if FigNum is empty (the default), it plots into the current
%      figure (making one if none is open). If set to -1, skips any input
%      checking or debugging to maximize speed, and plots into the current
%      figure.
%
% OUTPUTS:
%
%     h_fig: a handle to the resulting figure
%
% DEPENDENCIES:
%
%     fcn_DebugTools_checkInputsToFunctions
%     fcn_VSkel_polytopeLoopsFromFaces
%     fcn_VSkel_plotLabels
%
% % EXAMPLES:
% For additional examples, see: script_test_fcn_VSkel_plotVertexSkeleton
%
% This function was written on 2022_02_15 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% Revision History:
% 2022_02_16 - S. Brennan
% -- first write of code
% 2025_04_25 by Sean Brennan
% -- added global debugging options
% -- switched input checking to fcn_DebugTools_checkInputsToFunctions
% 2025_04_29 by Sean Brennan
% -- first written by S. Brennan by pulling function out of MapGen_polytopeFindVertexSkeleton
% 2025_05_15 by Sean Brennan
% -- modified to use the new vertexSkeleton structure
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (FigNum last), as in the IVSG template; the
%   % older positional form still works (VertexSkeleton W006, D020)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - reads the skeleton's new form, Vertices, Faces and
%   % vector_direction_of_unit_cut, in place of the closed-loop vertices
%   % field; each piece's outline is drawn by chaining its faces into
%   % loops with fcn_VSkel_polytopeLoopsFromFaces (VertexSkeleton W010,
%   % Q025 A, D016)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new options VertexLabels and EdgeLabels, which label the original
%   % shape through fcn_VSkel_plotLabels; the vertex numbers that were
%   % always printed at every depth are gone (VertexSkeleton W020, D040,
%   % D043)
% - the vertex paths thinner (1.5 points, was 3); the shape at each event
%   % thin, dashed and light; a legend (Sean's review T010, Q085 A, D044)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1: the plot keeps the figure's axes handle
%   % and gives it to every plotting call, the labels' Axes option
%   % included (no more gca). It still plots into the figure given, or
%   % the current figure, over what is there (VertexSkeleton W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the old positional figure-number input is now called figNumPositional
%   % (it was fig_num), without the underscore the template asks to avoid;
%   % callers are unchanged (VertexSkeleton W036, Q108)

% TO DO
% - Not run by any test (coverage 2026-12-15, W014): lines 181-183, 223-224, 402 (debug printing and debug figure); left as they are


% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call. The real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    cut_distance
    vertexSkeleton
    figNumPositional = []  % old positional form, kept for existing callers
    options.VertexLabels = false % Corner labels on the original shape: false, true or a style structure
    options.EdgeLabels = false   % Edge labels on the original shape: false, true or a style structure
    options.FigNum = []    % Figure to plot into; [] for the current figure, -1 for fast mode
end

% Merge the two forms of the figure number: giving it both ways is an
% error; otherwise use the one given
if ~isempty(figNumPositional) &&~isempty(options.FigNum)
    error('The figure number was given twice, as fig_num and as FigNum=...; give it one way only.');
end
figNum = options.FigNum;
if isempty(figNum)
    figNum = figNumPositional;
end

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
if (0==flag_max_speed)
    if flag_check_inputs
        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the cut_distance input
        fcn_DebugTools_checkInputsToFunctions(...
            cut_distance, '1column_of_numbers');

    end
end


% Does user want to show the plots? This function always plots: into the
% figure given, or else into the current figure
flag_do_plot = 1; % Default is for plotting
if ~isempty(figNum) && (0==flag_max_speed) % Use the figure given, if NOT maximizing speed
    plotFigNum = figNum;
else
    fig = gcf; % Get current figure number
    plotFigNum = fig.Number;

    if flag_do_debug % If in debug mode, do plotting but to an arbitrary figure number
        fig_for_debug = 454654; %#ok<NASGU>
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

% check whether the figure already has data
h_fig = figure(plotFigNum);
flag_rescale_axis = 0;
if isempty(get(h_fig,'Children'))
    flag_rescale_axis = 1;
end

% The axes to plot into: the figure's current axes, so the plot goes over
% anything already drawn there; new axes if it has none (found after the
% check above, which looks at what was there before). Every plotting call
% below is given this axes handle, so nothing can land in another figure,
% even if MATLAB makes another figure current part way through (it can,
% in hidden runs)
axesHandle = get(h_fig,'CurrentAxes');
if isempty(axesHandle)
    axesHandle = axes('Parent',h_fig);
end

grid(axesHandle,'on');
grid(axesHandle,'minor');
hold(axesHandle,'on');
% axis(axesHandle,'equal');



NoriginalPoloytopes = length(vertexSkeleton(1).polytope);

all_original_vertices = [];
for ith_polytope = 1:NoriginalPoloytopes
    % Grab the original vertices
    original_vertices = vertexSkeleton(1).polytope(ith_polytope).Vertices;

    % Save vertices
    all_original_vertices = [all_original_vertices; original_vertices]; %#ok<AGROW>
end

% Find size of vertex domain
max_XY = max(all_original_vertices);
min_XY = min(all_original_vertices);

% Make axis bigger
if flag_rescale_axis
    percent_larger = 0.3;

    axis_range_x = max_XY(1,1)-min_XY(1,1);
    axis_range_y = max_XY(1,2)-min_XY(1,2);

    if (0==axis_range_x)
        axis_range_x = 2/percent_larger;
    end
    if (0==axis_range_y)
        axis_range_y = 2/percent_larger;
    end
    axis(axesHandle,[min_XY(1,1)-percent_larger*axis_range_x, max_XY(1,1)+percent_larger*axis_range_x,  min_XY(1,2)-percent_larger*axis_range_y, max_XY(1,2)+percent_larger*axis_range_y]);
end
goodAxis = axis(axesHandle);



% Plot each contraction. The first line of each kind goes in the legend.
legendHandles = struct('original', [], 'event', [], 'paths', []);
Ncontractions = length(cut_distance(:,1));
for ith_contraction = 1:Ncontractions

    % Do calculations to determine vector start points, length of vectors,
    % and vectors themselves
    if ith_contraction~=Ncontractions
        cut_length = cut_distance(ith_contraction+1)-cut_distance(ith_contraction);
    else
        cut_length = 0;
    end
    
    Npolytopes = length(vertexSkeleton(ith_contraction).polytope);
    last_color = zeros(Npolytopes,3);
    for ith_polytope = 1:Npolytopes

        % Grab the starting_points: one row per vertex
        starting_points = vertexSkeleton(ith_contraction).polytope(ith_polytope).Vertices;

        % Plot the outline: the faces (edges) chained into closed loops,
        % all loops of a piece in the piece's colour. The original shape
        % is solid, with its corners as dots; the shape at each later
        % event is a snapshot, so it is thin, dashed and light (Sean,
        % T010, Q085 A), while its paths keep the piece's full colour.
        outlineLoops = fcn_VSkel_polytopeLoopsFromFaces(starting_points, ...
            vertexSkeleton(ith_contraction).polytope(ith_polytope).Faces, FigNum=-1);
        for ith_loop = 1:numel(outlineLoops)
            thisLoop = outlineLoops{ith_loop};
            if 1==ith_contraction
                lineArguments = {'.-','Linewidth',0.5,'MarkerSize',20};
            else
                lineArguments = {'--','Linewidth',0.75};
            end
            if 1==ith_loop
                h_plot = plot(axesHandle,thisLoop(:,1),thisLoop(:,2),lineArguments{:});
                last_color(ith_polytope,:) = get(h_plot,'Color');
            else
                h_plot = plot(axesHandle,thisLoop(:,1),thisLoop(:,2),lineArguments{:}, 'Color',last_color(ith_polytope,:));
            end
            set(h_plot,'HandleVisibility','off');
            if 1~=ith_contraction
                set(h_plot,'Color',0.5*last_color(ith_polytope,:) + 0.5);
            end
            % One legend entry of each kind
            if 1==ith_contraction && isempty(legendHandles.original)
                legendHandles.original = h_plot;
                set(h_plot,'HandleVisibility','on','DisplayName','Original shape');
            elseif 1~=ith_contraction && isempty(legendHandles.event)
                legendHandles.event = h_plot;
                set(h_plot,'HandleVisibility','on','DisplayName','Shape at each event');
            end
        end


        vectors_from_starting_points = ...
            vertexSkeleton(ith_contraction).polytope(ith_polytope).vector_direction_of_unit_cut * cut_length;

        % Plot the vectors as arrows going out from the starting point to
        % ending point. Use the color from the previous plot of the points, so
        % the vectors are same color as the points they originate from.
        h_quiver = quiver(axesHandle,starting_points(:,1),starting_points(:,2),vectors_from_starting_points(:,1),vectors_from_starting_points(:,2),0, ...
            'Color',last_color(ith_polytope,:), 'LineWidth',1.5,'MaxHeadSize',0.05,'HandleVisibility','off');
        if isempty(legendHandles.paths)
            legendHandles.paths = h_quiver;
            set(h_quiver,'HandleVisibility','on','DisplayName','Vertex paths, to the next event');
        end
    end

end

% Labels on the original shape, if asked for (fcn_VSkel_plotLabels; its
% own checks run unless this call is in fast mode)
if ~isequal(options.VertexLabels,false) || ~isequal(options.EdgeLabels,false)
    labelFigNum = [];
    if flag_max_speed
        labelFigNum = -1;
    end
    fcn_VSkel_plotLabels(cut_distance, vertexSkeleton, 0, VertexLabels=options.VertexLabels, ...
        EdgeLabels=options.EdgeLabels, LabelTracking='original', Axes=axesHandle, FigNum=labelFigNum);
end
legendList = [legendHandles.original legendHandles.event legendHandles.paths];
if ~isempty(legendList)
    legend(axesHandle, legendList, 'Location', 'southoutside', 'Orientation', 'horizontal');
end
axis(axesHandle,goodAxis);
axis(axesHandle,'equal');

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
    % Nothing to do here - it's a plotting function
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends fcn_VSkel_plotVertexSkeleton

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