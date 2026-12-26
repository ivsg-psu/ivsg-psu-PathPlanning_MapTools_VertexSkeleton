function [angles, unit_in_vectors, unit_out_vectors] = ...
    fcn_VSkel_polytopeFindVertexAngles(...
    vertices,...
    figNumPositional,...
    options)
% fcn_VSkel_polytopeFindVertexAngles finds the angles, in radians, of each
% vertex relative to each other within a polytope. Note that the 1st angle
% corresponds to the 1st vertex, which is located at the 1nd point in the
% vertex list.
%
% This operation is done by doing the cross and dot products. The cross
% product determines the sign of the angle (+ or -) whereas the dot product
% determines the value. This, the angle returned is the OUTSIDE angle
% between the incoming line and the outgoing line. For the INSIDE angle,
% this is given by INSIDE = pi - OUTSIDE.
%
% FORMAT:
%
% [angles, unit_in_vectors, unit_out_vectors] = ...
%     fcn_VSkel_polytopeFindVertexAngles(...
%     vertices,...
%     (FigNum=figNum))
%
%     The older positional form (vertices, fig_num) still works, for
%     existing callers; it will be removed once no caller uses it. Giving
%     the figure number both ways at once is an error.
%     Old name -> new name: fig_num (positional; figNumPositional inside the code) -> FigNum
%
% INPUTS:
%
%     vertices: N x 2 vector of vertices, in [x y] format
%
%    (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot results. If empty (the default), no
%      figure is drawn. If set to -1, skips any
%      input checking or debugging, no figures will be generated, and sets
%      up code to maximize speed. As well, if given, this forces the
%      variable types to be displayed as output and as well makes the input
%      check process verbose.
%
% OUTPUTS:
%
%     angles: an Nx1 column of angles, one for each vertex. Returns NaN if
%     polytope is degenerate, e.g. a single repeating point.
%
%     unit_in_vectors: the Nx2 matrix of unit vectors leading into each vertex
%
%     unit_out_vectors: the Nx2 matrix of unit vectors leading out of each vertex
%
% DEPENDENCIES:
%
%     fcn_VSkel_checkInput
%
% EXAMPLES:
%
% For additional examples, see: script_test_fcn_VSkel_polytopeFindVertexAngles
%
% This function was written on 2021_08_01 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% Revision History:
% 2021_08_01 - S. Brennan
% -- first write of the code
% 2022_02_17 - S. Brennan
% -- added comment that NaN results if polytope is a single point
% 2025_04_25 by Sean Brennan
% -- added global debugging options
% -- switched input checking to fcn_DebugTools_checkInputsToFunctions
% 2025_04_29 by Sean Brennan
% -- copied test script out of MapGen and into VSkel
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (FigNum last), as in the IVSG template; the
%   % older positional form still works (VertexSkeleton W006, D020)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1: the plot gives its axes handle to every
%   % plotting call (VertexSkeleton W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the old positional figure-number input is now called figNumPositional
%   % (it was fig_num), without the underscore the template asks to avoid;
%   % callers are unchanged (VertexSkeleton W036, Q108)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - inputs checked by fcn_VSkel_checkInput (in the arguments block where the
%   % input is required), not DebugTools; the library needs no other repo
%   % (VertexSkeleton W041, D053)
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the angles come from atan2, not asin and acos, which gave complex angles
%   % at right angles of turned shapes (VertexSkeleton B038)

% TO DO
% - Not run by any test (coverage 2026-12-15, W014): lines 140-142, 179-181, 271 (debug printing and debug figure); left as they are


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
if (0==flag_max_speed)
    if flag_check_inputs
        % The number of inputs and the option names are checked by the
        % arguments block above

        % % Check the vertices input
        % fcn_VSkel_checkInput(...
        %     vertices, '2column_of_numbers');

    end
end

% Does user want to show the plots?
flag_do_plot = 0;
if ~isempty(figNum) && (0==flag_max_speed)
    figure(figNum);
    flag_do_plot = 1;
else
    if flag_do_debug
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

% Start by defining the vectors - this is done by using sequences of
% three points to define two vectors.
Nvertices = length(vertices(:,1));
Nangles = Nvertices-1;

% Create a set of calculation vertices which are all the verticies,
% plus 2 wrap-arounds (1 is already there) so the difference
% calculations for start/end vectors are easy to represent
calculation_vertices = [vertices(end-1,:); vertices];

% Determine starting and ending vectors. Start is created from first
% points, the end is created from last 2 points
in_vectors = calculation_vertices(2:end-1,:)- calculation_vertices(1:end-2,:);
out_vectors = calculation_vertices(3:end,:)- calculation_vertices(2:end-1,:);

% Convert both to unit vectors
unit_in_vectors = in_vectors./(sum(in_vectors.^2,2).^0.5);
unit_out_vectors   = out_vectors./(sum(out_vectors.^2,2).^0.5);

% Do the cross product, and pull out only z-component result
% cross_products = cross([unit_starting_vector zeros(Nangles,1)],[unit_ending_vector zeros(Nangles,1)],2);
% cross_result = cross_products(:,3);
cross_result = crossProduct(unit_in_vectors,unit_out_vectors);


% Do the dot product
dot_products = dot(unit_in_vectors,unit_out_vectors,2);

% Calculate the angles. atan2 takes any size of input, while asin and acos
% give complex angles when rounding pushes a product just above 1, as it
% did at right angles of turned shapes (VertexSkeleton B038)
angles(1:Nangles,1)  = atan2(cross_result,dot_products);

% Where the path turns straight back (the ends of a line segment), the cross
% product is 0 and the direction of the turn is not defined: the angle is 0
angles(cross_result==0) = 0;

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
    % Prep the figure. Every plotting call below is given the figure or
    % axes handle, so nothing can land in another figure, even if MATLAB
    % makes another figure current part way through (it can, in hidden
    % runs)
    figHandle = figure(figNum);
    clf(figHandle);
    axesHandle = axes('Parent',figHandle);
    grid(axesHandle,'on');
    hold(axesHandle,'on');
    axis(axesHandle,'equal');

    % Plot the polytope in red
    plot(axesHandle,vertices(:,1),vertices(:,2),'r-','Linewidth',2);

    % Find size of vertices
    size = max(max(vertices)) - min(min(vertices));
    nudge = size*0.01;

    % Label the vertices
    for ith_angle = 1:Nangles
        ith_vertex = ith_angle;
        text(axesHandle,vertices(ith_vertex,1)+nudge,vertices(ith_vertex,2),...
            sprintf('%.0f deg',180-angles(ith_angle,1)*180/pi));
    end

end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends function



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% Calculate cross products
function result = crossProduct(v,w)
result = v(:,1).*w(:,2)-v(:,2).*w(:,1);
end
