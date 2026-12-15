function [h_fig] = ...
    fcn_VSkel_plotVertexSkeleton_2DConvex(vertices, projection_vectors, cut_distance, figNumPositional, options)
% plots the skelton of a polytope, e.g. where the polytope will shrink if
% the edges are all brought in at exactly the same rate.
%
% FORMAT:
%
%       h_fig = fcn_VSkel_plotVertexSkeleton_2DConvex(vertices, projection_vectors, cut_distance, ...
%           FigNum=figNum)
%
%      The figure number is given as a Name=Value pair after the required
%      inputs.
%
%      The older positional form (vertices, projection_vectors,
%      cut_distance, fig_num) still works, for existing callers; it will be
%      removed once no caller uses it. Old name -> new name: fig_num
%      (positional; figNumPositional inside the code) -> FigNum.
%
% INPUTS:
%
%     vertices: a cell array of dimension M, where each index 1:M
%     stores a N x 2 array of the coordinates of the nested shape inside,
%     with M = 1 being the starting shape (and with dimension K+1, where K
%     is number of vertices given), and N being smaller and smaller for
%     each M value.
%
%     projection_vectors: a cell array of M, where each index 1:M
%     stores a N x 2 array of the unit vectors that point
%     away from the vertices of the nested shape inside, with M = 1 being
%     the starting unit vectors and N being smaller and smaller for each M value.
%
%     cut_distance: an array of 1 x M, starting from 0 for M(1) to the
%     maximum cut distance that can be used, at M(end)
%
%    (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results into. The function only
%     plots, so a figure number is needed: without one (the default,
%     empty) it has no figure to plot into and stops with an error. With
%     -1 (fast mode) it skips the input checks and plots into the current
%     figure (making one if none is open); fast mode is never an error.
%
% OUTPUTS:
%
%     h_fig: a handle to the resulting figure
%
% DEPENDENCIES:
%
%     fcn_DebugTools_checkInputsToFunctions
%
% % EXAMPLES:
% For additional examples, see: script_test_fcn_VSkel_plotVertexSkeleton_2DConvex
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
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (FigNum last), as in the IVSG template; the
%   % older positional form still works (VertexSkeleton W006, D020)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - fast mode (FigNum=-1) skips the input checks and plots into the current
%   % figure; it stopped with an error (VertexSkeleton W013)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1: the plot keeps the figure's axes handle
%   % and gives it to every plotting call; it still plots over what is
%   % in the figure (VertexSkeleton W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the old positional figure-number input is now called figNumPositional
%   % (it was fig_num), without the underscore the template asks to avoid;
%   % callers are unchanged (VertexSkeleton W036, Q108)

% TO DO
% - Not run by any test (coverage 2026-12-15, W014): lines 135-137, 267 (debug printing); left as they are


% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call. The real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    vertices
    projection_vectors
    cut_distance
    figNumPositional = []  % old positional form, kept for existing callers
    options.FigNum = []    % Figure to plot into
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


% Does user want to show the plots? The function only plots: into the
% figure given, or in fast mode (-1) into the current figure. Without a
% figure number it has no figure to plot into, so it stops here. (Before
% 2026_12_13 fast mode stopped too; VertexSkeleton W013.)
flag_do_plot = 1; % This function always plots
if isempty(figNum)
    error('fcn_VSkel_plotVertexSkeleton_2DConvex only plots, so it needs a figure number: FigNum=figNum (or FigNum=-1 for the current figure).');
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

% The figure to plot into: the one given, or in fast mode the current
% figure (gcf makes one if none is open; VertexSkeleton W013)
if 1==flag_max_speed
    h_fig = gcf;
else
    h_fig = figure(figNum);
end

% The axes to plot into: the figure's current axes, so the plot goes over
% anything already drawn there; new axes if it has none. Every plotting
% call below is given this axes handle, so nothing can land in another
% figure, even if MATLAB makes another figure current part way through
% (it can, in hidden runs)
axesHandle = get(h_fig,'CurrentAxes');
if isempty(axesHandle)
    axesHandle = axes('Parent',h_fig);
end
grid(axesHandle,'on');
grid(axesHandle,'minor');
hold(axesHandle,'on');
axis(axesHandle,'equal');

% Grab the original vertices
original_vertices = vertices{1};

% Plot the original polytope in red using the vertices
h_plot = plot(axesHandle,original_vertices(:,1),original_vertices(:,2),'r-','Linewidth',2);
last_color = get(h_plot,'Color');

% Find size of vertices so we can figure out nudging
size = max(max(original_vertices)) - min(min(original_vertices));
nudge = size*0.003;

% Number the original vertices with labels, nudging a litte so they don't
% land right on top of the points
for ith_vertex = 1:(length(original_vertices(:,1))-1)
    text(axesHandle,original_vertices(ith_vertex,1)+nudge,original_vertices(ith_vertex,2),...
        sprintf('%.0d',ith_vertex));
end

% Plot each contraction
Ncontractions = length(cut_distance);
for ith_contraction = 2:Ncontractions

    % Do calculations to determine vector start points, length of vectors,
    % and vectors themselves
    cut_length = cut_distance(ith_contraction)-cut_distance(ith_contraction-1);
    starting_points = vertices{ith_contraction-1}(1:end-1,:);
    vectors_from_starting_points = ...
        projection_vectors{ith_contraction-1}(1:end-1,:)*cut_length;

    % Plot the vectors as arrows going out from the starting point to
    % ending point. Use the color from the previous plot of the points, so
    % the vectors are same color as the points they originate from.
    quiver(axesHandle,starting_points(:,1),starting_points(:,2),vectors_from_starting_points(:,1),vectors_from_starting_points(:,2),0,'Color',last_color);

    % Plot the ending points, and save the color since they will be the new
    % start points on the next iteration.
    ending_points = vertices{ith_contraction}(1:end-1,:);
    h_plot = plot(axesHandle,ending_points(:,1),ending_points(:,2),'.','Markersize',20);
    last_color = get(h_plot,'Color');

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
    % Nothing to do here - it's a plotting function
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends fcn_VSkel_plotVertexSkeleton_2DConvex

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